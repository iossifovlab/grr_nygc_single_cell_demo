"""Rebuild this atlas sample’s fragments and verify the resulting tabix file."""

from collections import Counter
import csv
import gzip
from itertools import groupby
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

import pysam


ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent.parent / "tools"))
from download_inputs import acquire_inputs, preparation_arguments

MANIFEST = json.loads((ROOT / "source_manifest.json").read_text())
SAMPLE = MANIFEST["sample_id"]
EXPECTED_ATLAS_BARCODES = MANIFEST["atlas_barcodes"]
OUTPUT = f"{SAMPLE}.fragments.tsv.gz"
BARCODE = re.compile(r"[ACGT]{36}:.+")
MM9_LENGTHS = {
    "chr1": 197195432, "chr2": 181748087, "chr3": 159599783, "chr4": 155630120,
    "chr5": 152537259, "chr6": 149517037, "chr7": 152524553, "chr8": 131738871,
    "chr9": 124076172, "chr10": 129993255, "chr11": 121843856, "chr12": 121257530,
    "chr13": 120284312, "chr14": 125194864, "chr15": 103494974, "chr16": 98319150,
    "chr17": 95272651, "chr18": 90772031, "chr19": 61342430, "chrX": 166650296,
    "chrY": 15902555, "chrM": 16299,
}
QUERY_REGIONS = [
    ("chr1", 0, 1000),
    ("chr1", 3_100_000, 3_110_000),
    ("chr2", 3_100_000, 3_110_000),
    ("chrX", 10_000_000, 10_010_000),
]


def atlas_barcodes(source_dir):
    with (source_dir / "cell_metadata.txt").open() as handle:
        barcodes = [
            row["cell"]
            for row in csv.DictReader(handle, delimiter="\t")
            if row["tissue.replicate"] == SAMPLE
        ]
    if len(barcodes) != EXPECTED_ATLAS_BARCODES or len(set(barcodes)) != len(barcodes):
        raise ValueError(f"Expected {EXPECTED_ATLAS_BARCODES:,} unique atlas barcodes for {SAMPLE}")
    return set(barcodes)


def inspect_indexed_bam(bam_path):
    pysam.quickcheck(str(bam_path))
    with pysam.AlignmentFile(bam_path, "rb", require_index=True) as bam:
        lengths = dict(zip(bam.references, bam.lengths, strict=True))
        if any(lengths.get(chrom) != length for chrom, length in MM9_LENGTHS.items()):
            raise ValueError("BAM chromosome lengths do not agree with mm9")
        if next(bam.fetch("chr1", 3_000_000, 10_000_000), None) is None:
            raise ValueError("Expected mapped reads in the indexed BAM test region")
        indexed_alignments = bam.nocoordinate + sum(
            entry.mapped + entry.unmapped for entry in bam.get_index_statistics()
        )
    return lengths, indexed_alignments


def pair_bounds(records):
    primary = [record for record in records if not (record.is_secondary or record.is_supplementary)]
    if len(primary) != 2:
        return "primary_alignment_count", None
    first, second = primary
    if not (first.is_paired and second.is_paired):
        return "unpaired", None
    roles = {(first.is_read1, first.is_read2), (second.is_read1, second.is_read2)}
    if roles != {(True, False), (False, True)}:
        return "invalid_mate_flags", None
    if first.is_unmapped or second.is_unmapped:
        return "unmapped", None
    if first.reference_id != second.reference_id:
        return "different_contigs", None
    if first.reference_end is None or second.reference_end is None:
        return "missing_alignment_end", None
    start = min(first.reference_start, second.reference_start)
    end = max(first.reference_end, second.reference_end)
    if start < 0 or start >= end:
        return "invalid_span", None
    return None, (first.reference_name, start, end)


def extract(name_sorted_bam, raw_tsv, atlas):
    outcomes, per_cell = Counter(), Counter()
    input_cells = set()
    alignment_count = 0
    with pysam.AlignmentFile(name_sorted_bam, "rb", threads=3) as bam, raw_tsv.open("w") as out:
        for name, group in groupby(bam.fetch(until_eof=True), key=lambda record: record.query_name):
            records = list(group)
            alignment_count += len(records)
            if not name or not BARCODE.fullmatch(name):
                outcomes["invalid_barcode"] += 1
                continue
            barcode = name.split(":", 1)[0]
            input_cells.add(barcode)
            reason, span = pair_bounds(records)
            if reason is not None:
                outcomes[reason] += 1
                continue
            if barcode not in atlas:
                outcomes["barcode_outside_atlas"] += 1
                continue
            chrom, start, end = span
            out.write(f"{chrom}\t{start}\t{end}\t{barcode}\t1\n")
            per_cell[barcode] += 1
            outcomes["retained"] += 1
    if not per_cell:
        raise ValueError("The BAM did not yield any fragments for the atlas nuclei")
    return outcomes, per_cell, input_cells, alignment_count


def validate_fragments(path, reference, expected_cells):
    expected_regions = {region: [] for region in QUERY_REGIONS}
    queries_by_contig = {chrom: [r for r in QUERY_REGIONS if r[0] == chrom] for chrom in {r[0] for r in QUERY_REGIONS}}
    per_cell, per_contig = Counter(), Counter()
    previous = None
    with gzip.open(path, "rt") as handle:
        for line in handle:
            chrom, start_text, end_text, barcode, count = line.rstrip("\n").split("\t")
            start, end = int(start_text), int(end_text)
            key = (chrom, start, end, barcode)
            if not (count == "1" and 0 <= start < end <= reference[chrom]):
                raise ValueError(f"Invalid output record: {line}")
            if previous is not None and key < previous:
                raise ValueError(f"Out-of-order output record: {line}")
            previous = key
            per_cell[barcode] += 1
            per_contig[chrom] += 1
            for region in queries_by_contig.get(chrom, ()):
                _, begin, stop = region
                if start < stop and end > begin:
                    expected_regions[region].append(line.rstrip("\n"))
    if per_cell != expected_cells:
        raise ValueError("Output barcode counts differ from the retained BAM pair counts")
    results = {}
    with pysam.TabixFile(str(path)) as tabix:
        if set(tabix.contigs) != set(per_contig):
            raise ValueError("Tabix and output contigs differ")
        for (chrom, start, end), expected in expected_regions.items():
            observed = list(tabix.fetch(chrom, start, end)) if chrom in per_contig else []
            if observed != expected:
                raise ValueError(f"Tabix query differed from sequential scan for {(chrom, start, end)}")
            results[f"{chrom}:{start}-{end}"] = len(expected)
    if not any(results.values()):
        raise ValueError("Expected at least one nonempty test query")
    return per_contig, results


def prepare(source_dir, output_dir):
    atlas = atlas_barcodes(source_dir)
    bam_path = source_dir / f"{SAMPLE}.bam"
    reference, indexed_alignments = inspect_indexed_bam(bam_path)
    with TemporaryDirectory(prefix="cusanovich-fragments-") as scratch, TemporaryDirectory(
        prefix=".fragments-stage-", dir=output_dir
    ) as stage:
        scratch_path, stage_path = Path(scratch), Path(stage)
        name_sorted_bam = scratch_path / "name_sorted.bam"
        raw_tsv = scratch_path / "unsorted.tsv"
        sorted_tsv = scratch_path / "fragments.tsv"
        output = stage_path / OUTPUT

        print("Grouping BAM alignments by read name", flush=True)
        pysam.sort("-N", "-l", "1", "-@", "3", "-m", "512M", "-o", str(name_sorted_bam), str(bam_path))
        outcomes, per_cell, input_cells, alignments = extract(name_sorted_bam, raw_tsv, atlas)
        if indexed_alignments and alignments != indexed_alignments:
            raise ValueError("Full alignment count differs from the author BAM index")
        print(f"Retained {outcomes['retained']:,} pairs across {len(per_cell):,} atlas nuclei", flush=True)
        with sorted_tsv.open("wb") as handle:
            subprocess.run(
                ["sort", "-T", scratch, "-S", "512M", "--parallel=4", "-t", "\t",
                 "-k1,1", "-k2,2n", "-k3,3n", "-k4,4", raw_tsv],
                env={**os.environ, "LC_ALL": "C"}, stdout=handle, check=True,
            )
        pysam.tabix_compress(str(sorted_tsv), str(output))
        pysam.tabix_index(str(output), preset="bed")
        per_contig, queries = validate_fragments(output, reference, per_cell)

        report = {
            "sample_id": SAMPLE,
            "assembly": "mm9",
            "atlas_barcodes": len(atlas),
            "atlas_barcodes_in_bam": len(atlas & input_cells),
            "atlas_barcodes_with_output": len(per_cell),
            "atlas_barcodes_without_output": sorted(atlas - per_cell.keys()),
            "input_barcodes": len(input_cells),
            "input_barcodes_outside_atlas": len(input_cells - atlas),
            "bam_alignments": alignments,
            "bam_alignments_in_author_index": indexed_alignments,
            "bam_read_name_groups": sum(outcomes.values()),
            "read_name_group_outcomes": dict(outcomes),
            "output_rows_by_contig": dict(per_contig),
            "tabix_query_rows_zero_based_half_open": queries,
        }
        report_path = stage_path / "fragment_qc.json"
        report_path.write_text(json.dumps(report, indent=2) + "\n")
        for path in (output, output.with_suffix(".gz.tbi"), report_path):
            path.replace(output_dir / path.name)
        print(json.dumps(report, indent=2), flush=True)


def main():
    args = preparation_arguments(ROOT)
    with TemporaryDirectory(prefix="cusanovich-inputs-") as directory:
        source_dir = Path(directory)
        acquire_inputs(ROOT / "source_manifest.json", source_dir, args.input_dir)
        prepare(source_dir, args.output_dir)


if __name__ == "__main__":
    main()
