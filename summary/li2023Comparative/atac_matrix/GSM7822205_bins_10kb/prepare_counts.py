"""Convert a deposited GEO SNAP count matrix to H5AD with CATlas annotations."""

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
ASSEMBLY = "GRCh38.p12"
QC_FIELDS = ("TN", "UM", "PP", "UQ", "CM")
SCORES = ("TSSe", "doublet_scores", "log10UQ")
LABELS = ("cellclass", "subclass", "celltype")


def read_observations(snap, annotations, library, accession):
    barcodes = pd.Index(snap["BD/name"].asstr()[:], dtype=object, name="barcode")
    if not barcodes.is_unique or (barcodes == "").any():
        raise ValueError("The SNAP barcode axis must contain unique, nonempty barcodes")

    obs = pd.DataFrame({field: snap[f"BD/{field}"][:] for field in QC_FIELDS}, index=barcodes)
    obs["sample_id"] = pd.Categorical([library] * len(obs))
    obs["geo_accession"] = pd.Categorical([accession] * len(obs))

    chunks = pd.read_csv(
        annotations, sep="\t", usecols=["sample", "barcode", *QC_FIELDS, *SCORES, *LABELS],
        dtype={field: object for field in ("sample", "barcode", *SCORES)}, chunksize=150_000,
    )
    with chunks:
        selected = pd.concat(chunk.loc[chunk["sample"].eq(library)] for chunk in chunks)
    selected = selected.set_index("barcode")
    if selected.empty or not selected.index.is_unique:
        raise ValueError(f"Expected unique CATlas barcodes for {library}")

    obs["in_published_atlas"] = barcodes.isin(selected.index)
    ordered = selected.reindex(barcodes)
    for field in SCORES:
        obs[field] = ordered[field].astype(np.float64)
    for field in LABELS:
        obs[field] = pd.Categorical(ordered[field])

    matched = obs["in_published_atlas"].to_numpy()
    shared = int(matched.sum())
    evidence = {
        "snap_barcodes": len(barcodes),
        "s3_barcodes": len(selected),
        "shared_barcodes": shared,
        "snap_only": len(barcodes) - shared,
        "s3_only": len(selected) - shared,
        "shared_with_labels": int(ordered.loc[matched, list(LABELS)].notna().all(axis=1).sum()),
        "qc_differences": {
            field: int((obs.loc[matched, field] != ordered.loc[matched, field]).sum())
            for field in QC_FIELDS
        },
    }
    return obs, evidence


def read_peaks(group, catalog_path):
    chrom = group["peakChrom"].asstr()[:]
    starts = group["peakStart"][:]
    ends = group["peakEnd"][:]
    if (starts >= ends).any():
        raise ValueError("Invalid SNAP peak intervals")
    columns = ["chromosome", "start", "end"]
    var = pd.DataFrame(dict(zip(columns,(chrom, starts, ends),strict=True)))
    peak_keys = pd.MultiIndex.from_frame(var)
    if not peak_keys.is_unique:
        raise ValueError("The published SNAP peak coordinates are not unique")
    catlas = pd.read_csv(catalog_path, sep="\t", header=None, names=[*columns, "id"])
    ids = catlas.set_index(columns)["id"].reindex(peak_keys)
    present = ids.notna()
    if not present.all():
        ids = ids.astype(object)
        ids.loc[~present] = [f"{c}:{a}-{b}" for c,a,b in peak_keys[~present]]
    var.index = pd.Index(ids.to_numpy(), dtype=object, name="peak_id")
    if not var.index.is_unique:
        raise ValueError("Expected unique peak identifiers")
    var["chromosome"] = var["chromosome"].astype("category")
    var["assembly"] = pd.Categorical([ASSEMBLY] * len(var))
    return var, int(present.sum())


def read_features(snap, group_name):
    group = snap[group_name]
    if group_name == "GM":
        names = pd.Index(group["name"].asstr()[:], dtype=object, name="gene")
        if not names.is_unique or (names == "").any():
            raise ValueError("Expected unique published gene names in the SNAP axis")
        return pd.DataFrame({
            "gene_name": names,
            "assembly": pd.Categorical([ASSEMBLY] * len(names)),
        }, index=names)

    width = int(group_name.split("/")[1])
    chrom = group["binChrom"].asstr()[:]
    snap_start = group["binStart"][:].astype(np.int64)
    sizes = dict(zip(snap["HD/SQ/SN"].asstr()[:], snap["HD/SQ/SL"][:], strict=True))
    start = snap_start - 1
    end = np.empty_like(start)
    edges = np.r_[0, np.flatnonzero(chrom[1:] != chrom[:-1]) + 1, len(chrom)]
    if len(edges) - 1 != len(sizes) or set(chrom[edges[:-1]]) != set(sizes):
        raise ValueError("Expected one ordered block of bins per reference contig")
    for left, right in zip(edges[:-1], edges[1:], strict=True):
        length = sizes[chrom[left]]
        np.testing.assert_array_equal(snap_start[left:right], np.arange(1, length + 1, width))
        end[left:right] = np.minimum(start[left:right] + width, length)

    terminal = np.zeros(len(start), dtype=bool)
    terminal[edges[1:] - 1] = True
    names = pd.Index(
        [f"{seq}:{left}-{right}" for seq, left, right in zip(chrom, start, end, strict=True)],
        dtype=object, name="bin",
    )
    return pd.DataFrame({
        "chromosome": pd.Categorical(chrom),
        "start": start,
        "end": end,
        "snap_start": snap_start,
        "bin_size": width,
        "is_terminal_bin": terminal,
        "assembly": pd.Categorical([ASSEMBLY] * len(names)),
    }, index=names)


def read_matrix(group, shape):
    rows = group["idx"][:]
    columns = group["idy"][:]
    counts = group["count"][:]
    if len(rows) != len(columns) or len(rows) != len(counts) or not len(counts):
        raise ValueError("Incomplete SNAP matrix arrays")
    if (
        rows[0] < 1
        or rows[-1] > shape[0]
        or (rows[1:] < rows[:-1]).any()
        or columns.min() < 1
        or columns.max() > shape[1]
    ):
        raise ValueError("SNAP matrix indices do not agree with the source axes")
    if counts.dtype != np.uint8 or (counts == 0).any():
        raise ValueError("Expected positive uint8 counts in the deposited sparse matrix")

    # SNAP stores one-based row and column indices, grouped by nucleus.
    indptr = np.searchsorted(rows, np.arange(1, shape[0] + 2)).astype(np.int32)
    matrix = csr_matrix((counts, columns.astype(np.int32) - 1, indptr), shape=shape)
    matrix.sort_indices()
    if not matrix.has_canonical_format:
        raise ValueError("The SNAP matrix has repeated cell–feature coordinates")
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


def build_matrix(snap, group_name, obs, output, catalog_path=None):
    peak_matches = None
    if group_name == "PM":
        var, peak_matches = read_peaks(snap[group_name], catalog_path)
    else:
        var = read_features(snap, group_name)
    matrix = read_matrix(snap[group_name], (len(obs), len(var)))
    data = ad.AnnData(
        X=matrix, obs=obs, var=var,
        uns={"reference_assembly": ASSEMBLY, "snap_group": group_name},
    )
    if output.is_file():
        verify_output(output, data)
    else:
        with TemporaryDirectory(prefix=".prepare-matrix-", dir=output.parent) as scratch:
            staging = Path(scratch) / output.name
            data.write_h5ad(staging, compression="gzip")
            verify_output(staging, data)
            output.hardlink_to(staging)
    result = {
        "shape": list(data.shape), "nnz": matrix.nnz,
        "stored_min": int(matrix.data.min()), "stored_max": int(matrix.data.max()),
    }
    if peak_matches is not None:
        result["catalog_peak_matches"] = peak_matches
    if "is_terminal_bin" in var:
        result["terminal_bin_nonzeros"] = int(np.count_nonzero(var["is_terminal_bin"].to_numpy()[matrix.indices]))
    return result


def main():
    manifest = read_manifest(ROOT)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / manifest["output"])
    output = parser.parse_args().output.absolute()
    if output.exists() or output.is_symlink() or output.with_name(output.name + ".dvc").exists():
        raise FileExistsError(f"Choose a new output path: {output}")

    with TemporaryDirectory(prefix="li2023Comparative-matrix-") as scratch:
        sources = download_sources(manifest, scratch)
        path = Path(scratch) / "library.snap"
        with gzip.open(sources["snap"], "rb") as src, path.open("wb") as dst:
            shutil.copyfileobj(src, dst, length=8 * 2**20)
        with h5py.File(path, "r") as snap:
            if b"GRCh38.p12" not in snap["HD/AL/CL"][()]:
                raise ValueError("Expected a GRCh38.p12 alignment in the SNAP header")
            obs, _ = read_observations(snap, sources["nucleus_annotations"], manifest["sample_id"], manifest["geo_sample"])
            result = build_matrix(snap, manifest["snap_group"], obs, output, sources.get("peak_catalog"))
    print(f"Verified {output.name}: {result}", flush=True)


if __name__ == "__main__":
    main()
