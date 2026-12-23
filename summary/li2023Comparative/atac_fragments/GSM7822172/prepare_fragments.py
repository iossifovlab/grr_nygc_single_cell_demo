"""Export the GEO SNAP interval records as a coordinate-sorted, indexed BED file."""

import argparse
import gzip
import hashlib
import json
import sys
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

import h5py
import numpy as np
import pysam


RESOURCE = Path(__file__).resolve().parent
sys.path.insert(0, str(RESOURCE.parents[1] / "tools"))
from download_inputs import download_file, read_manifest
BLOCK_SIZE = 250_000


def fetch_snap(scratch):
    manifest = read_manifest(RESOURCE)
    entry, = (item for item in manifest["files"] if item["role"] == "snap")
    return download_file(entry, scratch)

def read_fragments(snap):
    if b"GRCh38.p12" not in snap["HD/AL/CL"][()]:
        raise ValueError("Expected GRCh38.p12 in the SNAP alignment header")
    contig_sizes = dict(zip(snap["HD/SQ/SN"][:], snap["HD/SQ/SL"][:], strict=True))
    names = sorted(contig_sizes)
    chrom_index = {name: rank for rank, name in enumerate(names)}
    chrom_lengths = np.array([contig_sizes[name] for name in names], dtype=np.int64)
    barcodes = snap["BD/name"].asstr()[:]
    if len(set(barcodes)) != len(barcodes):
        raise ValueError("Expected unique fragment barcodes")

    fragments = snap["FM"]
    per_barcode = fragments["barcodeLen"][:].astype(np.int64)
    expected_offsets = 1 + np.r_[0, np.cumsum(per_barcode[:-1])]
    present = per_barcode > 0
    np.testing.assert_array_equal(fragments["barcodePos"][:][present], expected_offsets[present])
    np.testing.assert_array_equal(per_barcode, snap["BD/UQ"][:])
    ncells = len(barcodes)
    nrows = int(per_barcode.sum())
    if len(per_barcode) != ncells or (per_barcode < 0).any() or not nrows:
        raise ValueError("Fragment offsets, barcodes, or counts are inconsistent")
    if any(len(fragments[key]) != nrows for key in ("fragChrom", "fragStart", "fragLen")):
        raise ValueError("Fragment arrays do not agree with the SNAP barcode offsets")

    contig = np.empty(nrows, dtype=np.int32)
    start = fragments["fragStart"][:]
    end = np.empty_like(start)
    cell = np.repeat(np.arange(ncells, dtype=np.int32), per_barcode)
    for left in range(0, nrows, BLOCK_SIZE):
        right = min(left + BLOCK_SIZE, nrows)
        codes = np.fromiter(
            (chrom_index[chrom] for chrom in fragments["fragChrom"][left:right]),
            dtype=np.int32,
            count=right - left,
        )
        lengths = fragments["fragLen"][left:right]
        stops = start[left:right].astype(np.int64) + lengths
        if (lengths <= 0).any() or (stops > chrom_lengths[codes]).any():
            raise ValueError("Found a fragment outside its reference sequence")
        contig[left:right] = codes
        end[left:right] = stops

    return [name.decode("ascii") for name in names], barcodes, contig, start, end, cell


def write_sorted_bed(path, names, barcodes, contig, start, end, cell):
    order = np.lexsort((cell, end, start, contig))
    digest = hashlib.sha256()
    with path.open("wb") as stream:
        for left in range(0, len(order), BLOCK_SIZE):
            ids = order[left:left + BLOCK_SIZE]
            rows = zip(contig[ids], start[ids], end[ids], cell[ids], strict=True)
            block = "".join(f"{names[c]}\t{s}\t{e}\t{barcodes[b]}\t1\n" for c, s, e, b in rows)
            payload = block.encode("ascii")
            stream.write(payload)
            digest.update(payload)
    first = order[0]
    first_contig = names[contig[first]]
    first_start = int(start[first])
    first_record = f"{first_contig}\t{first_start}\t{end[first]}\t{barcodes[cell[first]]}\t1"
    return digest.hexdigest(), (first_contig, first_start, first_record)


def export_fragments(snap, output, scratch):
    """Write and verify sorted fragments from an open SNAP file."""
    index = output.with_name(output.name + ".tbi")
    names, barcodes, contig, start, end, cell = read_fragments(snap)
    bed = Path(scratch) / "fragments.bed"
    digest, (chrom, begin, first_record) = write_sorted_bed(
        bed, names, barcodes, contig, start, end, cell,
    )
    contigs_with_records = [names[i] for i in np.unique(contig)]
    with TemporaryDirectory(prefix=".prepare-fragments-", dir=output.parent) as staging:
        compressed_bed = Path(staging) / output.name
        pysam.tabix_compress(str(bed), str(compressed_bed))
        pysam.tabix_index(str(compressed_bed), preset="bed")
        with gzip.open(compressed_bed, "rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != digest:
                raise ValueError("The compressed BED differs from the sorted interval records")
        with pysam.TabixFile(str(compressed_bed)) as tabix:
            if tabix.contigs != contigs_with_records:
                raise ValueError("The tabix index has a different contig list")
            if not any(row == first_record for row in tabix.fetch(chrom, begin, begin + 1)):
                raise ValueError("The tabix query did not recover the first source record")
        index.hardlink_to(Path(staging) / index.name)
        try:
            output.hardlink_to(compressed_bed)
        except BaseException:
            index.unlink()
            raise
    return len(contig), len(np.unique(cell)), len(contigs_with_records)


def main():
    manifest = json.loads((RESOURCE / "source_manifest.json").read_text(encoding="utf-8"))
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=RESOURCE / f"{manifest['sample_id']}.fragments.bed.gz")
    output = parser.parse_args().output.absolute()
    if not output.name.endswith(".bed.gz"):
        raise ValueError("The output path must end in .bed.gz")
    index = output.with_name(output.name + ".tbi")
    for path in (output, index):
        if path.exists() or path.is_symlink() or path.with_name(path.name + ".dvc").exists():
            raise FileExistsError(f"Choose a new output path: {path}")

    with TemporaryDirectory(prefix="li2023Comparative-frag-") as scratch:
        source = fetch_snap(scratch)
        unpacked = Path(scratch) / "pilot.snap"
        with gzip.open(source, "rb") as compressed, unpacked.open("wb") as expanded:
            shutil.copyfileobj(compressed, expanded, length=8 * 2**20)
        with h5py.File(unpacked, "r") as snap:
            rows, barcodes, contigs = export_fragments(snap, output, scratch)

    print(f"Verified {rows:,} fragment rows across {barcodes:,} barcodes and {contigs} contigs.")


if __name__ == "__main__":
    main()
