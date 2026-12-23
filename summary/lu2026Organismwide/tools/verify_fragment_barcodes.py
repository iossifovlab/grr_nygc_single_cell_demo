"""Verify or reproduce a tissue's fragment barcode join report."""

import argparse
import gzip
import json
from pathlib import Path

import pandas as pd
import pysam


def barcode_report(resource, crosswalk):
    tissue = resource.name
    with gzip.open(resource / "statistics/histogram_cell.json.gz", "rt") as stream:
        values = json.load(stream)["values"]
    counts = pd.DataFrame(values.items(), columns=["drive_index", "n_fragment_rows"])
    with pd.read_csv(
        crosswalk,
        sep="\t",
        usecols=["tissue", "drive_index", "drive_main_cell_type", "drive_match_count"],
        keep_default_na=False,
        chunksize=350_000,
    ) as chunks:
        aliases = pd.concat(
            (chunk.loc[chunk["tissue"].eq(tissue)] for chunk in chunks),
            ignore_index=True,
        )
    if not counts["drive_index"].is_unique or not aliases["drive_index"].is_unique:
        raise ValueError(f"Duplicate published barcode within {tissue}")
    if aliases.empty:
        raise ValueError(f"No crosswalk entries for {tissue}")
    joined = counts.merge(aliases, on="drive_index", how="inner", validate="one_to_one")
    with pysam.TabixFile(str(resource / f"{tissue}.fragments.tsv.gz")) as fragments:
        contigs = list(fragments.contigs)
    return {
        "tissue": tissue,
        "published_barcode_join_field": "drive_index",
        "fragment_distinct_barcodes": len(counts),
        "crosswalk_distinct_barcodes": len(aliases),
        "fragment_crosswalk_exact_matches": len(joined),
        "fragment_barcodes_without_crosswalk_row": len(counts) - len(joined),
        "crosswalk_barcodes_without_fragment_rows": len(aliases) - len(joined),
        "matched_barcodes_with_usable_drive_main_label": int(joined["drive_main_cell_type"].ne("").sum()),
        "matched_barcodes_with_multiple_candidates_for_geo_id": int(joined["drive_match_count"].gt(1).sum()),
        "max_fragment_rows_per_barcode": int(counts["n_fragment_rows"].max()),
        "contigs": contigs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Write the report to a new path")
    args = parser.parse_args()
    resource = Path.cwd()
    study = Path(__file__).resolve().parents[1]
    crosswalk = study / "cell_meta_data" / "drive_barcode_crosswalk.tsv.gz"
    report = barcode_report(resource, crosswalk)
    if args.output is not None:
        with args.output.open("x") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
    else:
        stored = json.loads((resource / "fragment_barcode_join.json").read_text())
        if report != stored:
            raise ValueError(f"The stored barcode join report differs for {resource.name}")
        print(f"{resource.name}: verified {report['fragment_crosswalk_exact_matches']:,} barcode matches")


if __name__ == "__main__":
    main()
