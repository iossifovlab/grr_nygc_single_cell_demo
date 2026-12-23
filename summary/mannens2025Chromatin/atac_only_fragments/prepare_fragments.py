"""Rebuild the atlas-filtered ATAC fragment table from its exact native inputs."""

import argparse
import concurrent.futures
from contextlib import contextmanager
import hashlib
import json
import shutil
from pathlib import Path
import subprocess
import sys
import tempfile

import csv
import h5py
import pysam

from index_fragments import build_tabix, concatenate


ROOT = Path(__file__).resolve().parent
PROVENANCE = ROOT / "provenance"
TOOLS = ROOT.parent / "tools"
sys.path.insert(0, str(TOOLS))
from download_inputs import acquire, expand_loom, verify_file
from fragment_tools import compile_htslib
WINDOW_SIZE = 8_000_000
OUTPUT = "atac_only_fragments.tsv.bgz"


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def download_native(entries, work, input_dir, workers):
    def download(entry):
        return acquire(entry, work, input_dir, f"atac_only_fragments/{entry['path']}")
    with concurrent.futures.ThreadPoolExecutor(max_workers=min(8, workers)) as pool:
        for i, _ in enumerate(pool.map(download, entries), 1):
            if i % 20 == 0 or i == len(entries):
                print(f"Verified {i}/{len(entries)} native inputs", flush=True)
    return work / "atac_only_fragments"


@contextmanager
def open_atlas_loom(work, input_dir, loom_copy):
    provenance = json.loads((PROVENANCE / "atlas_map_provenance.json").read_text())
    source = provenance["loom_source"]
    if loom_copy is not None:
        yield verify_file(loom_copy, source["loom"])
        return
    with tempfile.TemporaryDirectory(prefix="atlas-", dir=work) as directory:
        directory = Path(directory)
        compressed = acquire(source["gzip"], directory, input_dir)
        yield expand_loom(compressed, directory / "Pool_peaks.loom", source["loom"])


def build_atlas(work, input_dir, scope, loom_copy=None):
    # The exact mapping comes from the original atlas annotations.
    with open_atlas_loom(work, input_dir, loom_copy) as loom, h5py.File(loom, "r") as handle:
        cols = handle["col_attrs"]
        rows = [
            (library, barcode, cell)
            for library, barcode, cell, assay in zip(
                cols["Name"].asstr()[:], cols["barcode"].asstr()[:],
                cols["CellID"].asstr()[:], cols["Method"].asstr()[:], strict=True
            )
            if assay == "atac-seq"
        ]
    if (len(rows) != scope["atlas_barcodes"] or
            len({cell for _, _, cell in rows}) != len(rows) or
            len({(library, barcode) for library, barcode, _ in rows}) != len(rows) or
            any(cell != f"{library}:{barcode.removesuffix('-1')}" or not barcode.endswith("-1")
                for library, barcode, cell in rows)):
        raise ValueError("Unexpected atlas barcode mapping")
    atlas = work / "atlas_barcodes.tsv"
    with atlas.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["library_id", "atac_barcode", "CellID"])
        writer.writerows(sorted(rows))
    return atlas


def build_contigs(native, work, entries):
    provenance = json.loads((PROVENANCE / "atlas_map_provenance.json").read_text())
    reference = next(entry for entry in provenance["local_parent_inputs"] if entry["path"].endswith(".fai"))
    fai = verify_file(ROOT.parents[2] / reference["path"], reference)
    names = set()
    for entry in entries:
        if entry["format"] == "BGZF TSV":
            with pysam.TabixFile(str(native / entry["path"])) as table:
                names.update(table.contigs)
    table = work / "contigs.tsv"
    with fai.open() as source, table.open("w") as output:
        for line in source:
            chrom, length, *_ = line.split("\t")
            if chrom in names:
                output.write(f"{chrom}\t{length}\n")
                names.remove(chrom)
    if names:
        raise ValueError(f"Native contigs missing from the reference index: {names}")
    previous = json.loads((PROVENANCE / "derived_inputs_manifest.json").read_text())
    return verify_file(table, next(entry for entry in previous if entry["path"] == "contigs.tsv"))


def build_windows(executable, atlas, contigs, native, work, workers):
    windows = []
    with contigs.open() as handle:
        for line in handle:
            contig, length = line.rstrip("\n").split("\t")
            for start in range(0, int(length), WINDOW_SIZE):
                windows.append((contig, start, min(start + WINDOW_SIZE, int(length))))

    def build_window(index, region):
        contig, start, end = region
        path = work / f"{index:04}.bgz"
        run = subprocess.run(
            [executable, atlas, native, contig, str(start), str(end), path],
            check=False, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        )
        if run.returncode:
            raise RuntimeError(f"Failed on {contig}:{start}-{end}\n{run.stderr}")
        rows, support, maximum = (int(value) for value in run.stdout.split())
        return index, path, rows, support, maximum, contig

    finished = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        active = {
            pool.submit(build_window, i, region)
            for i, region in enumerate(windows)
        }
        for future in concurrent.futures.as_completed(active):
            finished.append(future.result())
            if len(finished) % 20 == 0 or len(finished) == len(windows):
                print(f"Merged {len(finished)}/{len(windows)} windows", flush=True)
    return sorted(finished)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=16, help="Parallel genomic windows")
    parser.add_argument("--scratch-dir", type=Path, default=Path("/tmp"), help="Space for downloaded inputs and temporary BGZF shards")
    parser.add_argument("--input-dir", type=Path, help="Optional verified downloads in their original staging layout")
    parser.add_argument("--loom-copy", type=Path, help="Optional verified decompressed atlas Loom")
    parser.add_argument("--output-dir", type=Path, default=ROOT, help="Directory for the new data and build manifest")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    output_names = (OUTPUT, f"{OUTPUT}.tbi", "build_manifest.json")
    existing = [name for name in output_names if (args.output_dir / name).exists()]
    if existing:
        parser.error(f"Choose a fresh output directory. Paths already exist: {', '.join(existing)}")

    entries = json.loads((PROVENANCE / "native_manifest.json").read_text())
    scope = json.loads((PROVENANCE / "validated_scope.json").read_text())
    with (
        tempfile.TemporaryDirectory(prefix="mannens-fragment-windows-", dir=args.scratch_dir) as scratch,
        tempfile.TemporaryDirectory(prefix=".prepare-", dir=args.output_dir) as stage,
    ):
        scratch = Path(scratch)
        stage = Path(stage)
        executable = compile_htslib(ROOT / "merge_fragments.cc", scratch / "merge_fragments")
        atlas = build_atlas(scratch, args.input_dir, scope, args.loom_copy)
        native = download_native(entries, scratch, args.input_dir, args.workers)
        contigs = build_contigs(native, scratch, entries)
        windows = build_windows(executable, atlas, contigs, native, scratch, args.workers)
        rows = sum(entry[2] for entry in windows)
        if rows != scope["atlas_fragment_rows"]:
            raise ValueError(f"Merged {rows:,} rows, expected {scope['atlas_fragment_rows']:,}")
        shutil.rmtree(native)
        print(f"Concatenating {rows:,} fragment records", flush=True)
        output = stage / OUTPUT
        index = stage / f"{OUTPUT}.tbi"
        concatenate([entry[1] for entry in windows], output)
        print(f"Building the Tabix index for {output.stat().st_size:,} bytes", flush=True)
        shards = [(entry[5], entry[1]) for entry in windows]
        build_tabix(executable, shards, scratch, index, args.workers)
        with pysam.TabixFile(str(output), index=str(index)) as tabix:
            first = next(tabix.fetch(tabix.contigs[0], 0, WINDOW_SIZE))
            if len(first.split("\t")) != 5:
                raise ValueError("Merged index does not resolve a five-column fragment")
        manifest = {
            "fragment_rows": rows,
            "read_pair_support_sum": sum(entry[3] for entry in windows),
            "maximum_read_pair_support": max(entry[4] for entry in windows),
            "atlas_nuclei": scope["atlas_barcodes"],
            "native_libraries": scope["library_count"],
            "window_size": WINDOW_SIZE,
            "python_version": sys.version.split()[0],
            "pysam_version": pysam.__version__,
            "outputs": [
                {"path": path.name, "bytes": path.stat().st_size, "sha256": sha256(path)}
                for path in (output, index)
            ],
        }
        (stage / "build_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        for name in output_names:
            (stage / name).rename(args.output_dir / name)
        print(json.dumps(manifest, indent=2), flush=True)


if __name__ == "__main__":
    main()
