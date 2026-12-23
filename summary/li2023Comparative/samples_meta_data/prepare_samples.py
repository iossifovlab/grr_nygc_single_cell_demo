"""Join the published CATlas library and dissection metadata with the downloaded GEO records."""

import argparse
from collections import defaultdict
import sys
from pathlib import Path, PurePosixPath
from tempfile import TemporaryDirectory
from urllib.parse import parse_qs, urlsplit

import pandas as pd


RESOURCE = Path(__file__).resolve().parent
sys.path.insert(0, str(RESOURCE.parents[0] / "tools"))
from download_inputs import download_sources, read_manifest
LIBRARY_COLUMNS = {
    "Sample": "sample_id",
    "Brain dissetion ID": "brain_dissection_id",
    "Donor": "donor_id",
    "Technical replicates": "technical_replicate",
    "Tn5 batch": "tn5_batch",
    "Brain structure": "brain_structure",
    "Brain region": "brain_region",
    "Library type": "library_type",
    "TSSe threshold": "tsse_threshold",
    "Unique fragments threshold": "unique_fragments_threshold",
    "Sample quality": "sample_quality",
}
REGION_COLUMNS = {
    "Brain structure": "brain_structure",
    "Brain structure name": "brain_structure_name",
    "Brain structure color": "brain_structure_color",
    "Brain region": "brain_region",
    "Brain region name": "brain_region_name",
    "Brain region color": "brain_region_color",
}
REGION_KEY = ["brain_structure", "brain_region"]


def fetch_sources(scratch):
    manifest = read_manifest(RESOURCE)
    paths = download_sources(manifest, scratch)
    return {entry["role"]: (paths[entry["role"]], entry.get("worksheet"))
            for entry in manifest["files"]}

def join_catalog(sources):
    library_path, library_sheet = sources["libraries"]
    dissection_path, dissection_sheet = sources["dissections"]
    libraries = pd.read_excel(
        library_path, sheet_name=library_sheet, keep_default_na=False,
        usecols=list(LIBRARY_COLUMNS),
    ).rename(columns=LIBRARY_COLUMNS)
    regions = pd.read_excel(
        dissection_path, sheet_name=dissection_sheet, keep_default_na=False,
        usecols=list(REGION_COLUMNS),
    ).rename(columns=REGION_COLUMNS)
    if libraries["sample_id"].eq("").any() or libraries["sample_id"].duplicated().any():
        raise ValueError("Expected one nonempty CATlas sample ID per library")
    if libraries.duplicated(["brain_dissection_id", "technical_replicate"]).any():
        raise ValueError("Repeated CATlas dissection and technical replicate")
    if set(libraries[REGION_KEY].itertuples(index=False, name=None)) != set(
        regions[REGION_KEY].itertuples(index=False, name=None)
    ):
        raise ValueError("The CATlas library and dissection tables cover different regions")
    libraries["tn5_batch"] = pd.to_datetime(libraries["tn5_batch"]).dt.strftime("%Y-%m-%d")
    return libraries.merge(regions, on=REGION_KEY, how="left", sort=False, validate="many_to_one")


def attach_geo_record(samples, soft_path):
    soft = defaultdict(list)
    for line in soft_path.read_text(encoding="utf-8").splitlines():
        field, separator, value = line.partition(" = ")
        if separator and (field == "^SAMPLE" or field.startswith("!Sample_")):
            soft[field].append(value)
    accession, = soft["!Sample_geo_accession"]
    if accession != soft_path.stem or soft["^SAMPLE"] != [accession]:
        raise ValueError("The GEO accession differs from its expected filename")
    if soft["!Sample_series_id"] != ["GSE244618"]:
        raise ValueError("The sample record must belong to GEO series GSE244618")

    snap_name, = (
        PurePosixPath(urlsplit(url).path).name
        for field, urls in soft.items()
        if field.startswith("!Sample_supplementary_file_")
        for url in urls
        if url.endswith(".snap.gz")
    )
    if not snap_name.startswith(accession + "_"):
        raise ValueError("The deposited SNAP filename does not start with its GEO accession")
    sample_id = snap_name.removeprefix(accession + "_").removesuffix(".snap.gz")
    pilot = samples["sample_id"].eq(sample_id)
    if pilot.sum() != 1:
        raise ValueError(f"Expected exactly one CATlas library for {snap_name}")
    library = samples.loc[pilot].iloc[0]
    characteristics = dict(item.split(": ", 1) for item in soft["!Sample_characteristics_ch1"])
    geo_region = characteristics["tissue"]
    catalog_region = library["brain_region"]
    aliases = {"A44-A45": "A44-45", "CMN-CN": "CMN"}
    dissection_tokens = library["brain_dissection_id"].split(".")
    region_matches = (geo_region == catalog_region
                      or (aliases.get(geo_region) == catalog_region
                          and (geo_region in dissection_tokens or catalog_region in dissection_tokens)))
    if (
        not region_matches
        or soft["!Sample_source_name_ch1"] != [geo_region]
        or characteristics["genotype"] != f"Donor {library['donor_id']}"
    ):
        raise ValueError("GEO tissue or donor disagrees with the CATlas library")

    relations = dict(item.split(": ", 1) for item in soft["!Sample_relation"])
    biosample = PurePosixPath(urlsplit(relations["BioSample"]).path).name
    sra_experiment, = parse_qs(urlsplit(relations["SRA"]).query)["term"]
    assembly, = (
        item.removeprefix("Assembly: ")
        for item in soft["!Sample_data_processing"]
        if item.startswith("Assembly: ")
    )
    for column, value in {
        "geo_accession": accession,
        "geo_snap_filename": snap_name,
        "biosample_accession": biosample,
        "sra_experiment_accession": sra_experiment,
        "geo_assembly": assembly,
        "geo_brain_region": geo_region,
    }.items():
        if column not in samples:
            samples[column] = ""
        samples.loc[pilot, column] = value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=RESOURCE / "samples.tsv")
    output = parser.parse_args().output.absolute()
    if output.exists() or output.is_symlink() or output.with_name(output.name + ".dvc").exists():
        raise FileExistsError(f"Choose a new output path: {output}")
    with TemporaryDirectory(prefix="li2023Comparative-samples-") as scratch:
        sources = fetch_sources(scratch)
        samples = join_catalog(sources)
        for role, (path, _) in sources.items():
            if role == "pilot_geo" or role.startswith("geo_"):
                attach_geo_record(samples, path)
    with TemporaryDirectory(prefix=".prepare-samples-", dir=output.parent) as scratch:
        staging = Path(scratch) / output.name
        samples.to_csv(staging, index=False, sep="\t", lineterminator="\n", encoding="utf-8")
        output.hardlink_to(staging)
    print(
        f"Wrote {len(samples)} libraries from {samples['brain_dissection_id'].nunique()} "
        f"dissections, {samples['brain_region'].nunique()} regions and "
        f"{samples['donor_id'].nunique()} donors and {samples['geo_accession'].ne('').sum()} verified GEO accessions."
    )


if __name__ == "__main__":
    main()
