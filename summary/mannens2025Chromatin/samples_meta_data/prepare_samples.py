"""Build the library table from the published workbook and archive inventory."""

import argparse
import csv
import gzip
import io
import json
from pathlib import Path
import re
import sys
import tempfile

from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parent


sys.path.insert(0, str(ROOT.parent / "tools"))
from download_inputs import acquire


def fill_key(cell):
    color = cell.fill.fgColor
    return cell.fill.patternType, color.type, color.value


def build(directory, output):
    inventory = {}
    for filename in (directory / "10X_output_samples.txt").read_text().splitlines():
        match = re.fullmatch(r"10X(\d+_\d+)_[^.]+\.tar\.gz", filename)
        if match is None or match[1] in inventory:
            raise ValueError(f"Invalid or duplicated archive key for {filename}")
        inventory[match[1]] = filename
    workbook = load_workbook(directory / "41586_2024_7234_MOESM3_ESM.xlsx", data_only=True)
    sheet = workbook["Sheet1"]
    wd_rows = list(sheet.iter_rows())
    headers = [cell.value for cell in wd_rows[0][:12]]
    legend = {str(row[12].value).strip(): fill_key(row[12]) for row in wd_rows[1:] if row[12].value}
    passed, failed = legend["Passed"], legend["Failed"]
    records = {}
    for row in wd_rows[1:]:
        if row[0].value is None:
            continue
        sample_id = str(row[0].value)
        style = fill_key(row[0])
        if sample_id in records or style not in (passed, failed):
            raise ValueError(f"Duplicate sample or unrecognized inclusion color for {sample_id}")
        include = style == passed
        archive = inventory.get(sample_id, "")
        if include != bool(archive):
            raise ValueError(f"Workbook inclusion and archive inventory disagree on {sample_id}")
        values = [cell.value for cell in row[:12]]
        records[sample_id] = [sample_id, f"10X{sample_id}" if include else "", include, archive, *values]
    workbook.close()
    if len(records) != 147 or len(inventory) != 116 or set(inventory) - records.keys():
        raise ValueError("Unexpected sample or archive coverage")
    temporary = output.with_suffix(output.suffix + ".tmp")
    with temporary.open("wb") as raw, gzip.GzipFile(fileobj=raw, filename="", mode="wb", mtime=0) as zipped:
        with io.TextIOWrapper(zipped, encoding="utf-8", newline="") as text:
            writer = csv.writer(text, delimiter="\t", lineterminator="\n")
            writer.writerow(["sample_id", "library_id", "included", "archive_filename", *headers])
            writer.writerows(records.values())
    temporary.replace(output)
    print(f"Retained {len(records)} libraries, {len(inventory)} included")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", type=Path)
    parser.add_argument("--input-dir", type=Path, help="Optional verified downloads in their original staging layout")
    parser.add_argument("--output", type=Path, default=ROOT / "samples.tsv.gz")
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    manifest = json.loads((ROOT / "source_manifest.json").read_text())
    with tempfile.TemporaryDirectory(prefix="mannens-samples-", dir=args.scratch) as temporary:
        work = Path(temporary)
        for entry in manifest:
            acquire(entry, work, args.input_dir)
        with tempfile.TemporaryDirectory(prefix=".prepare-samples-", dir=args.output.parent) as stage:
            staged = Path(stage) / args.output.name
            build(work, staged)
            staged.rename(args.output)


if __name__ == "__main__":
    main()
