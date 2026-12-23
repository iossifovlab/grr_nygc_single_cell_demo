"""Combine CATlas nucleus annotations with the additional deposited SNAP barcodes."""

import argparse
import csv
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import gzip
import io
import json
import sys
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

import h5py
import pandas as pd


RESOURCE = Path(__file__).resolve().parent
sys.path.insert(0, str(RESOURCE.parents[0] / "tools"))
from download_inputs import download_file, read_manifest
PILOT = "QY_1470"
QC_FIELDS = ("TN", "UM", "PP", "UQ", "CM")
ATLAS_FIELDS = ("TSSe", "doublet_scores", "log10UQ", "cellclass", "subclass", "celltype")
PUBLISHED_FIELDS = (*QC_FIELDS, *ATLAS_FIELDS)
OUTPUT_FIELDS = ("cell_id", "sample_id", "barcode", "in_published_atlas", *PUBLISHED_FIELDS)


def read_library_ids(workbook):
    sample_ids = pd.read_excel(
        workbook,
        sheet_name="hba.dataset.list",
        usecols=["Sample"],
        keep_default_na=False,
    )["Sample"]
    if not sample_ids.is_unique or sample_ids.eq("").any() or sample_ids.str.contains(":").any():
        raise ValueError("Expected unique CATlas sample IDs without a colon")
    return set(sample_ids)


def read_snap_qc(library, entry):
    with TemporaryDirectory(prefix="li2023Comparative-cell-snap-") as scratch:
        source = download_file(entry, scratch)
        path = Path(scratch) / "library.snap"
        with gzip.open(source, "rb") as compressed, path.open("wb") as expanded:
            shutil.copyfileobj(compressed, expanded, length=8 * 2**20)
        with h5py.File(path, "r") as snap:
            if library.encode() not in snap["HD/CL"][()]:
                raise ValueError(f"Expected {library} in the SNAP header")
            barcode_data = snap["BD"]
            barcodes = barcode_data["name"].asstr()[:]
            values = zip(*(map(int, barcode_data[field][:]) for field in QC_FIELDS), strict=True)
            snap_qc = dict(zip(barcodes, values, strict=True))
    if len(snap_qc) != len(barcodes) or any(not key or ":" in key for key in snap_qc):
        raise ValueError("Expected unique SNAP barcodes without a colon")
    return snap_qc


def write_nuclei(atlas_path, sample_ids, snap_qc, writer):
    writer.writerow(OUTPUT_FIELDS)
    seen_cells = set()
    by_library = Counter()
    joined = {library: set() for library in snap_qc}
    differences = {library: Counter() for library in snap_qc}
    with gzip.open(atlas_path, "rt", encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            library, barcode = row["sample"], row["barcode"]
            if library not in sample_ids or not barcode or ":" in barcode:
                raise ValueError(f"Invalid published cell key: {(library, barcode)!r}")
            cell_id = f"{library}:{barcode}"
            if cell_id in seen_cells:
                raise ValueError(f"Duplicate CATlas cell ID: {cell_id}")
            seen_cells.add(cell_id)
            by_library[library] += 1
            if library in snap_qc and barcode in snap_qc[library]:
                joined[library].add(barcode)
                for field, value in zip(QC_FIELDS, snap_qc[library][barcode], strict=True):
                    if float(row[field]) != value:
                        differences[library][field] += 1
            source_fields = (row[field] for field in PUBLISHED_FIELDS)
            writer.writerow((cell_id, library, barcode, True, *source_fields))
    if set(by_library) != sample_ids:
        raise ValueError("The CATlas nucleus table must cover all sample IDs")
    counts = {}
    blank_annotations = ("",) * len(ATLAS_FIELDS)
    for library, barcodes in snap_qc.items():
        shared = len(joined[library])
        for barcode, values in barcodes.items():
            if barcode not in joined[library]:
                writer.writerow((f"{library}:{barcode}", library, barcode, False, *values, *blank_annotations))
        counts[library] = {
            "snap": len(barcodes), "s3": by_library[library], "shared": shared,
            "snap_only": len(barcodes) - shared, "s3_only": by_library[library] - shared,
            "qc_differences": dict(differences[library]),
        }
    return len(seen_cells), counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=RESOURCE / "nuclei.tsv.gz")
    parser.add_argument("--report", type=Path, help="Optional output path for join counts")
    args = parser.parse_args()
    output = args.output.absolute()
    if output.exists() or output.is_symlink() or output.with_name(output.name + ".dvc").exists():
        raise FileExistsError(f"Choose a new output path: {output}")

    with TemporaryDirectory(prefix="li2023Comparative-cell-annotations-") as inputs:
        manifest = read_manifest(RESOURCE)
        entries = {entry["role"]: entry for entry in manifest["files"]}
        libraries = read_library_ids(download_file(entries["libraries"], inputs))
        atlas = download_file(entries["atlas"], inputs)
        snap_paths = {PILOT if role == "snap" else role.removeprefix("snap_"): entry
                      for role, entry in entries.items() if role == "snap" or role.startswith("snap_")}
        with ThreadPoolExecutor(max_workers=3) as pool:
            snap_qc = dict(zip(snap_paths, pool.map(read_snap_qc, snap_paths, snap_paths.values()), strict=True))
        with TemporaryDirectory(prefix=".prepare-cells-", dir=output.parent) as scratch:
            staging = Path(scratch) / output.name
            with staging.open("wb") as dest, gzip.GzipFile(
                filename="", fileobj=dest, mode="wb", mtime=0, compresslevel=6,
            ) as compressed, io.TextIOWrapper(compressed, encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
                atlas_count, counts = write_nuclei(atlas, libraries, snap_qc, writer)
            output.hardlink_to(staging)
    additions = sum(result["snap_only"] for result in counts.values())
    print(f"Wrote {atlas_count + additions:,} rows including {additions:,} additional SNAP barcodes.", flush=True)
    if args.report:
        with args.report.open("x", encoding="utf-8") as stream:
            json.dump({"atlas_count": atlas_count, "total": atlas_count + additions, "libraries": counts}, stream, indent=2)
            stream.write("\n")


if __name__ == "__main__":
    main()
