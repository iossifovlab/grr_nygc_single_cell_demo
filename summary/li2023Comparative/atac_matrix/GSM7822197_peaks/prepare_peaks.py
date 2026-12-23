"""Convert the deposited GEO SNAP peak counts to H5AD with CATlas annotations."""

import argparse
import gzip
import sys
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix


ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parents[1] / "tools"))
from download_inputs import download_sources, read_manifest
OUTPUT = ROOT / "QY_1470.peaks.h5ad"
LIBRARY = "QY_1470"
GEO_SAMPLE = "GSM7822197"
ASSEMBLY = "GRCh38.p12"
QC_FIELDS = ("TN", "UM", "PP", "UQ", "CM")
SCORES = ("TSSe", "doublet_scores", "log10UQ")
LABELS = ("cellclass", "subclass", "celltype")


def fetch_sources(scratch):
    manifest = read_manifest(ROOT)
    return download_sources(manifest, scratch)

def read_observations(snap, annotations):
    barcodes = pd.Index(snap["BD/name"].asstr()[:], dtype=object, name="barcode")
    if not barcodes.is_unique:
        raise ValueError("The SNAP barcode axis contains duplicates")
    obs = pd.DataFrame(
        {field: snap[f"BD/{field}"][:] for field in QC_FIELDS},
        index=barcodes,
    )
    obs["sample_id"] = pd.Categorical([LIBRARY] * len(obs))
    obs["geo_accession"] = pd.Categorical([GEO_SAMPLE] * len(obs))

    chunks = pd.read_csv(
        annotations,
        sep="\t",
        usecols=["sample", "barcode", *QC_FIELDS, *SCORES, *LABELS],
        dtype={field: object for field in ("sample", "barcode", *SCORES)},
        chunksize=100_000,
    )
    with chunks:
        selected = pd.concat(chunk.loc[chunk["sample"].eq(LIBRARY)] for chunk in chunks)
    selected = selected.set_index("barcode")
    if selected.empty or not selected.index.is_unique:
        raise ValueError(f"Expected unique CATlas barcodes for {LIBRARY}")
    if not selected.index.difference(barcodes).empty:
        raise ValueError("The CATlas pilot table contains barcodes absent from SNAP")
    for field in QC_FIELDS:
        np.testing.assert_array_equal(obs.loc[selected.index, field], selected[field])

    obs["in_published_atlas"] = barcodes.isin(selected.index)
    ordered = selected.reindex(barcodes)
    for field in SCORES:
        obs[field] = ordered[field].astype(np.float64)
    for field in LABELS:
        obs[field] = pd.Categorical(ordered[field])
    return obs


def read_features(snap, catalog):
    var = pd.read_csv(
        catalog,
        sep="\t",
        header=None,
        names=["chromosome", "start", "end", "peak_id"],
        dtype={"chromosome": object, "peak_id": object},
    ).set_index("peak_id")
    if not var.index.is_unique or var.index.hasnans:
        raise ValueError("CATlas peak IDs must be nonmissing and unique")
    peak = snap["PM"]
    for column, values in (
        ("chromosome", peak["peakChrom"].asstr()[:]),
        ("start", peak["peakStart"][:]),
        ("end", peak["peakEnd"][:]),
    ):
        np.testing.assert_array_equal(var[column].to_numpy(), values)
    if (var["start"] < 0).any() or (var["start"] >= var["end"]).any():
        raise ValueError("Invalid BED coordinates in the peak axis")
    var["chromosome"] = var["chromosome"].astype("category")
    var["assembly"] = pd.Categorical([ASSEMBLY] * len(var))
    return var


def read_matrix(peak, shape):
    rows = peak["idx"][:]
    columns = peak["idy"][:]
    counts = peak["count"][:]
    if len(rows) != len(columns) or len(rows) != len(counts) or not len(counts):
        raise ValueError("Incomplete SNAP peak matrix arrays")
    if (
        rows[0] < 1
        or rows[-1] > shape[0]
        or (rows[1:] < rows[:-1]).any()
        or columns.min() < 1
        or columns.max() > shape[1]
    ):
        raise ValueError("SNAP peak matrix indices do not agree with the source axes")
    if counts.dtype != np.uint8 or (counts == 0).any():
        raise ValueError("Expected positive uint8 counts in the deposited sparse matrix")

    # SNAP stores one-based row and column indices, grouped by nucleus.
    indptr = np.searchsorted(rows, np.arange(1, shape[0] + 2)).astype(np.int32)
    matrix = csr_matrix((counts, columns.astype(np.int32) - 1, indptr), shape=shape)
    matrix.sort_indices()
    if not matrix.has_canonical_format:
        raise ValueError("The SNAP matrix has repeated cell–peak coordinates")
    return matrix


def verify_output(path, data):
    backed = ad.read_h5ad(path, backed="r")
    try:
        if backed.shape != data.shape or backed.raw is not None or backed.layers:
            raise ValueError("Unexpected shape, raw matrix, or layers in the H5AD")
        for axis in ("obs", "var"):
            pd.testing.assert_frame_equal(
                getattr(backed, axis),
                getattr(data, axis),
                check_dtype=False,
                check_categorical=False,
                check_index_type=False,
            )
    finally:
        backed.file.close()

    with h5py.File(path, "r") as handle:
        group = handle["X"]
        if group.attrs["encoding-type"] != "csr_matrix":
            raise ValueError("Expected CSR encoding for the H5AD matrix")
        for field in ("indptr", "indices", "data"):
            stored = group[field]
            expected = getattr(data.X, field)
            if stored.shape != expected.shape or stored.dtype != expected.dtype:
                raise ValueError(f"Unexpected shape or dtype for X/{field}")
            for start in range(0, len(expected), 2_000_000):
                stop = start + 2_000_000
                np.testing.assert_array_equal(stored[start:stop], expected[start:stop])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUTPUT, help="Path for a new H5AD")
    output = parser.parse_args().output.absolute()
    if output.exists() or output.is_symlink() or output.with_name(output.name + ".dvc").exists():
        raise FileExistsError(f"Choose a new output path: {output}")

    with TemporaryDirectory(prefix="li2023Comparative-snap-") as scratch:
        sources = fetch_sources(scratch)
        path = Path(scratch) / "pilot.snap"
        with gzip.open(sources["snap"], "rb") as src, path.open("wb") as dst:
            shutil.copyfileobj(src, dst, length=8 * 2**20)
        with h5py.File(path, "r") as snap:
            if b"GRCh38.p12" not in snap["HD/AL/CL"][()]:
                raise ValueError("Expected a GRCh38.p12 alignment in the SNAP header")
            obs = read_observations(snap, sources["nucleus_annotations"])
            var = read_features(snap, sources["peak_catalog"])
            matrix = read_matrix(snap["PM"], (len(obs), len(var)))

    data = ad.AnnData(
        X=matrix,
        obs=obs,
        var=var,
        uns={"reference_assembly": ASSEMBLY, "peak_coordinates": "zero-based, half-open"},
    )
    with TemporaryDirectory(prefix=".prepare-peaks-", dir=output.parent) as scratch:
        staging = Path(scratch) / output.name
        data.write_h5ad(staging, compression="gzip")
        verify_output(staging, data)
        output.hardlink_to(staging)
    matched = int(obs["in_published_atlas"].sum())
    print(
        f"Verified {output.name}: {data.n_obs:,} nuclei, {data.n_vars:,} peaks, "
        f"{matrix.nnz:,} nonzero counts, {matched:,} CATlas matches, "
        f"{output.stat().st_size:,} bytes"
    )


if __name__ == "__main__":
    main()
