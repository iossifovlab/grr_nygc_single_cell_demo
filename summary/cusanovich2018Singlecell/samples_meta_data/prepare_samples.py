"""Join the Mouse ATAC Atlas tissue replicates to their GEO sample records."""

from collections import defaultdict
import gzip
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import pandas as pd


ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "tools"))
from download_inputs import acquire_inputs, preparation_arguments


def read_atlas_samples(source_dir):
    atlas = pd.read_csv(
        source_dir / "cell_metadata.txt",
        sep="\t",
        usecols=["cell", "tissue", "tissue.replicate"],
        dtype=str,
        keep_default_na=False,
    )
    if atlas.eq("").any().any() or not atlas["cell"].is_unique:
        raise ValueError("Atlas cell records must have unique barcodes and complete sample fields")
    samples = (
        atlas.groupby(["tissue.replicate", "tissue"], as_index=False)
        .size()
        .rename(columns={"size": "n_cells"})
    )
    if not samples["tissue.replicate"].is_unique:
        raise ValueError("A tissue replicate is associated with multiple tissues")
    samples.insert(0, "sample_id", samples["tissue.replicate"])
    return samples


def geo_sample(accession, fields):
    characteristics = dict(value.split(": ", 1) for value in fields["!Sample_characteristics_ch1"])
    relations = dict(value.split(": ", 1) for value in fields["!Sample_relation"])
    prefix = f"{accession}_"
    suffix = ".peakmatrix.txt.gz"
    [peak_file] = [
        value.rsplit("/", 1)[-1]
        for field, values in fields.items() if field.startswith("!Sample_supplementary_file")
        for value in values if value.endswith(suffix)
    ]
    if not peak_file.startswith(prefix) or len(peak_file) <= len(prefix) + len(suffix):
        raise ValueError(f"Unexpected peak matrix filename for {accession}: {peak_file}")
    [title] = fields["!Sample_title"]
    [assembly] = [
        value.removeprefix("Genome_build: ")
        for value in fields["!Sample_data_processing"] if value.startswith("Genome_build: ")
    ]
    return {
        "sample_id": peak_file.removeprefix(prefix).removesuffix(suffix),
        "geo_sample_accession": accession,
        "geo_sample_title": title,
        "geo_peak_matrix_filename": peak_file,
        "biosample_accession": relations["BioSample"].rsplit("/", 1)[-1],
        "sra_experiment_accession": relations["SRA"].rsplit("=", 1)[-1],
        "geo_tissue": characteristics["tissue"],
        "strain": characteristics["strain/background"],
        "sex": characteristics["gender"],
        "age": characteristics["age"],
        "assembly": assembly,
    }


def read_geo_samples(source_dir):
    rows = []
    accession = None
    fields = defaultdict(list)
    with gzip.open(source_dir / "GSE111586_family.soft.gz", "rt") as stream:
        for line in stream:
            field, _, value = line.rstrip("\n").partition(" = ")
            if field.startswith("^"):
                if accession is not None:
                    rows.append(geo_sample(accession, fields))
                accession = value if field == "^SAMPLE" else None
                fields.clear()
            elif accession is not None:
                fields[field].append(value)
    if accession is not None:
        rows.append(geo_sample(accession, fields))

    samples = pd.DataFrame(rows)
    for column in ("geo_sample_accession", "biosample_accession", "sra_experiment_accession"):
        if not samples[column].is_unique or samples[column].eq("").any():
            raise ValueError(f"GEO records must have unique, nonempty identifiers in {column}")
    return samples


def prepare(source_dir, output_dir):
    samples = read_atlas_samples(source_dir).merge(
        read_geo_samples(source_dir), on="sample_id", how="outer", validate="one_to_one", indicator=True,
    )
    unmatched = samples.loc[samples["_merge"].ne("both"), "sample_id"].tolist()
    if unmatched:
        raise ValueError(f"Unmatched atlas or GEO sample IDs: {unmatched}")

    samples = samples.drop(columns="_merge").sort_values("geo_sample_accession")
    output = output_dir / "samples.tsv"
    with TemporaryDirectory(prefix=".prepare-", dir=output_dir) as directory:
        staging = Path(directory) / output.name
        samples.to_csv(staging, sep="\t", index=False)
        staging.replace(output)
    print(f"Wrote {len(samples)} samples with {samples['n_cells'].sum():,} QC-passing nuclei")


def main():
    args = preparation_arguments(ROOT)
    with TemporaryDirectory(prefix="cusanovich-inputs-") as directory:
        source_dir = Path(directory)
        acquire_inputs(ROOT / "source_manifest.json", source_dir, args.input_dir)
        prepare(source_dir, args.output_dir)


if __name__ == "__main__":
    main()
