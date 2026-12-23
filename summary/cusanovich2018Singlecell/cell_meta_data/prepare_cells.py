"""Copy the published ATAC cell annotations and add the GRR sample key."""

import csv
from pathlib import Path
import sys
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "tools"))
from download_inputs import acquire_inputs, preparation_arguments


def write_cells(source_path, output):
    seen = set()
    with source_path.open(encoding="utf-8", newline="") as source, output.open(
        "w", encoding="utf-8", newline="",
    ) as target:
        rows = csv.reader(source, delimiter="\t")
        columns = next(rows)
        cell_index = columns.index("cell")
        replicate_index = columns.index("tissue.replicate")
        writer = csv.writer(target, delimiter="\t", lineterminator="\n")
        writer.writerow([*columns, "sample_id"])
        for row in rows:
            if len(row) != len(columns):
                raise ValueError(f"Wrong number of fields on source line {rows.line_num}")
            cell, replicate = row[cell_index], row[replicate_index]
            if not cell or not replicate or cell in seen:
                raise ValueError(f"Missing or duplicate identifier on source line {rows.line_num}")
            seen.add(cell)
            writer.writerow([*row, replicate])
    return len(seen)


def prepare(source_dir, output_dir):
    output = output_dir / "cells.tsv"
    with TemporaryDirectory(prefix=".prepare-", dir=output_dir) as directory:
        staging = Path(directory) / output.name
        n_cells = write_cells(source_dir / "cell_metadata.txt", staging)
        staging.replace(output)
    print(f"Wrote {n_cells:,} cells to {output.name}")


def main():
    args = preparation_arguments(ROOT)
    with TemporaryDirectory(prefix="cusanovich-inputs-") as directory:
        source_dir = Path(directory)
        acquire_inputs(ROOT / "source_manifest.json", source_dir, args.input_dir)
        prepare(source_dir, args.output_dir)


if __name__ == "__main__":
    main()
