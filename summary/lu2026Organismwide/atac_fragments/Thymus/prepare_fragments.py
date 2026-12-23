"""Coordinate-sort the authors' five-column ATAC fragments and build a BED tabix index."""

import argparse
from contextlib import ExitStack
from ctypes import CDLL, c_char_p, c_int, c_size_t, c_ssize_t, c_void_p
import json
import os
from pathlib import Path
import shutil
import sys
import subprocess
from tempfile import TemporaryDirectory

import pysam
import pysam.libchtslib


ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parents[1] / "tools"))
from download_inputs import acquire
VALIDATE = r"""
BEGIN { FS = "\t" }
{
    if (NF != 5 || $1 == "" || $2 !~ /^[0-9]+$/ || $3 !~ /^[0-9]+$/ ||
        $3+0 <= $2+0 || $4 == "" || $5 !~ /^[1-9][0-9]*$/) {
        printf "Invalid fragment record at %.0f\n", NR > "/dev/stderr"
        bad = 1
        exit 1
    }
    if ($4 != barcode) {
        if (n > 0) counts[barcode] += n
        barcode = $4
        n = 0
    }
    n++
    if ($5 != 1) extra += $5-1
    print
}
END {
    if (bad) exit 1
    if (n > 0) counts[barcode] += n
    for (cell in counts) printf "%s\t%.0f\n", cell, counts[cell] > countsfile
    printf "%.0f\t%.0f\n", NR, NR+extra > summaryfile
}
"""


def compress_bgzf(stream, output, threads, level):
    """Use the BGZF writer and compression threads from the installed pysam HTSlib."""
    hts = CDLL(pysam.libchtslib.__file__)
    hts.bgzf_open.argtypes = [c_char_p, c_char_p]
    hts.bgzf_open.restype = c_void_p
    hts.bgzf_mt.argtypes = [c_void_p, c_int, c_int]
    hts.bgzf_mt.restype = c_int
    hts.bgzf_write.argtypes = [c_void_p, c_char_p, c_size_t]
    hts.bgzf_write.restype = c_ssize_t
    hts.bgzf_close.argtypes = [c_void_p]
    hts.bgzf_close.restype = c_int

    handle = hts.bgzf_open(os.fsencode(output), f"w{level}".encode())
    if not handle:
        raise OSError(f"Could not open {output} for BGZF")
    try:
        if threads > 1 and hts.bgzf_mt(handle, threads, 128) != 0:
            raise OSError("Could not start BGZF compression workers")
        for chunk in iter(lambda: stream.read(2 * 1024 * 1024), b""):
            if hts.bgzf_write(handle, chunk, len(chunk)) != len(chunk):
                raise OSError(f"Incomplete BGZF write to {output}")
    finally:
        if hts.bgzf_close(handle) != 0:
            raise OSError(f"Could not finish BGZF output {output}")


def sort_fragments(origin, output, scratch, barcodes, counts, threads, memory, level):
    inflater = ["pigz", "-dc", "-p", str(min(threads, 6)), str(origin)]
    check = ["awk", "-v", f"countsfile={barcodes}", "-v", f"summaryfile={counts}", VALIDATE]
    # Locale-independent, stable coordinate order preserves all ties and duplicate rows.
    sorter = [
        "sort", "--stable", f"--parallel={threads}", f"--buffer-size={memory}",
        f"--temporary-directory={scratch}", "--compress-program=zstd",
        "-t", "\t", "-k1,1", "-k2,2n",
    ]
    environment = dict(os.environ, LC_ALL="C")
    with ExitStack() as stack:
        unzip = stack.enter_context(subprocess.Popen(inflater, stdout=subprocess.PIPE, env=environment))
        valid = stack.enter_context(subprocess.Popen(check, stdin=unzip.stdout, stdout=subprocess.PIPE, env=environment))
        unzip.stdout.close()
        ordered = stack.enter_context(subprocess.Popen(sorter, stdin=valid.stdout, stdout=subprocess.PIPE, env=environment))
        valid.stdout.close()
        with ordered.stdout as rows:
            compress_bgzf(rows, output, threads, level)
        for process in (ordered, valid, unzip):
            status = process.wait()
            if status:
                raise subprocess.CalledProcessError(status, process.args)


def compact_sort_fragments(origin, output, scratch, barcodes, counts, threads, level):
    binary = scratch / "sort_fragments"
    subprocess.run(
        ["g++", "-O3", "-std=c++17", str(ROOT / "sort_fragments.cpp"), "-o", str(binary)],
        check=True,
    )
    with ExitStack() as stack:
        unzip = stack.enter_context(subprocess.Popen(
            ["pigz", "-dc", "-p", str(min(threads, 6)), str(origin)], stdout=subprocess.PIPE
        ))
        ordered = stack.enter_context(subprocess.Popen(
            [str(binary), str(scratch), str(barcodes), str(counts)],
            stdin=unzip.stdout, stdout=subprocess.PIPE,
        ))
        unzip.stdout.close()
        with ordered.stdout as rows:
            compress_bgzf(rows, output, threads, level)
        for process in (ordered, unzip):
            status = process.wait()
            if status:
                raise subprocess.CalledProcessError(status, process.args)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT)
    parser.add_argument("--scratch", type=Path, default=Path("/tmp"))
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--sort-memory", default="5G")
    parser.add_argument("--compression-level", type=int, choices=range(1, 10), default=9)
    parser.add_argument("--input-dir", type=Path, help="Optional directory of previously downloaded originals")
    args = parser.parse_args()

    manifest = json.loads((ROOT / "source_manifest.json").read_text())
    record = manifest["files"][0]
    name = f'{manifest["tissue"]}.fragments.tsv.gz'
    compact = (ROOT / "sort_fragments.cpp").is_file()
    for tool in (("pigz", "g++") if compact else ("pigz", "awk", "sort", "zstd")):
        if shutil.which(tool) is None:
            raise RuntimeError(f"{tool} is required")

    with (
        TemporaryDirectory(prefix="lu2026_fragment_sort.", dir=args.scratch) as scratch_name,
        TemporaryDirectory(prefix=".building.", dir=args.output_dir) as temp_name,
    ):
        scratch, temp = Path(scratch_name), Path(temp_name)
        origin = acquire(record, scratch, args.input_dir)
        bed = temp / name
        bars = scratch / "barcodes.tsv"
        counts = scratch / "counts.tsv"
        if compact:
            compact_sort_fragments(origin, bed, scratch, bars, counts, args.threads, args.compression_level)
        else:
            sort_fragments(origin, bed, scratch, bars, counts, args.threads, args.sort_memory, args.compression_level)
        pysam.tabix_index(str(bed), preset="bed", keep_original=True)
        with pysam.TabixFile(str(bed)) as indexed:
            example = next(indexed.fetch(), None)
            if example is None or len(example.split("\t")) != 5:
                raise ValueError("The sorted fragments failed their first indexed interval query")
            contig, start, end, *_ = example.split("\t")
            assert example in indexed.fetch(contig, int(start), int(end))
            n_contigs = len(indexed.contigs)
        n_rows, support = map(int, counts.read_text().split())
        n_barcodes = 0
        barcoded_rows = 0
        with bars.open() as stream:
            for line in stream:
                _, rows = line.rstrip("\n").split("\t")
                n_barcodes += 1
                barcoded_rows += int(rows)
        assert n_rows == barcoded_rows
        report = {
            "fragment_rows": n_rows, "read_support": support, "unique_barcodes": n_barcodes,
            "contigs": n_contigs, "published_gzip_bytes": record["size_bytes"],
            "indexed_bgzf_bytes": bed.stat().st_size,
        }
        (temp / "fragment_file_qc.json").write_text(json.dumps(report, indent=2) + "\n")
        for path in temp.iterdir():
            path.replace(args.output_dir / path.name)
    print(json.dumps(report), flush=True)


if __name__ == "__main__":
    main()
