"""Convert the published quantitative Cicero scores to a cell-by-gene H5AD."""

from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy.io import mminfo, mmread


ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "tools"))
from download_inputs import acquire_inputs, preparation_arguments

PREFIX = "activity_scores.quantitative"
BLOCK_SIZE = 4_000_000


def read_annotations(source_dir):
    cells = pd.Index(
        (source_dir / f"{PREFIX}.cells.txt").read_text().splitlines(),
        dtype=object,
        name="cell",
    )
    genes = pd.Index(
        (source_dir / f"{PREFIX}.genes.txt").read_text().splitlines(),
        dtype=object,
        name="gene",
    )
    if not cells.is_unique or not genes.is_unique or "" in cells or "" in genes:
        raise ValueError("Matrix axes must contain unique, nonempty identifiers")

    obs = pd.read_csv(
        source_dir / "cell_metadata.txt",
        sep="\t",
        dtype={
            "cell": object,
            "tissue": object,
            "tissue.replicate": object,
            "id": object,
            "cell_label": object,
        },
    ).set_index("cell")
    if not obs.index.is_unique:
        raise ValueError("Cell metadata barcodes must be unique")
    if not cells.difference(obs.index).empty or not obs.index.difference(cells).empty:
        raise ValueError("Gene activity matrix cells and metadata cells do not match")
    obs = obs.loc[cells]
    obs["sample_id"] = obs["tissue.replicate"]
    var = pd.DataFrame({"gene_symbol": genes.to_numpy()}, index=genes)
    return obs, var


def read_scores(source_dir, shape):
    path = source_dir / f"{PREFIX}.mtx.gz"
    rows, columns, entries, storage, field, symmetry = mminfo(path)
    if (storage, field, symmetry) != ("coordinate", "integer", "general"):
        raise ValueError("Expected a general Matrix Market integer coordinate matrix")
    if (rows, columns) != shape[::-1]:
        raise ValueError("Matrix dimensions do not match the published axes")

    source = mmread(path, spmatrix=False)
    if source.nnz != entries:
        raise ValueError("Matrix entry count differs from its header")
    if source.data.min() < 0 or source.data.max() > np.iinfo(np.int32).max:
        raise ValueError("Published scores must fit in a nonnegative 32-bit integer")
    # The published file is gene by cell. Transpose to AnnData's cell by gene.
    matrix = source.transpose().astype(np.int32, copy=False).tocsr()
    if matrix.nnz != entries:
        raise ValueError("The published matrix contains duplicate coordinates")
    return matrix


def verify_output(path, matrix, obs, var):
    backed = ad.read_h5ad(path, backed="r")
    try:
        if backed.shape != matrix.shape or backed.raw is not None or backed.layers:
            raise ValueError("Unexpected shape, raw matrix, or layers in the H5AD")
        for saved, original in ((backed.obs, obs), (backed.var, var)):
            pd.testing.assert_frame_equal(
                saved, original, check_dtype=False, check_categorical=False, check_index_type=False,
            )
    finally:
        backed.file.close()

    with h5py.File(path, "r") as handle:
        group = handle["X"]
        if group.attrs["encoding-type"] != "csr_matrix":
            raise ValueError("H5AD X is not encoded as CSR")
        for name in ("indptr", "indices", "data"):
            saved = group[name]
            values = getattr(matrix, name)
            if saved.shape != values.shape or saved.dtype != values.dtype:
                raise ValueError(f"H5AD X/{name} changed shape or dtype")
            for start in range(0, len(values), BLOCK_SIZE):
                stop = start + BLOCK_SIZE
                np.testing.assert_array_equal(saved[start:stop], values[start:stop])


def prepare(source_dir, output_dir):
    obs, var = read_annotations(source_dir)
    print(f"Reading scores for {len(obs):,} cells and {len(var):,} genes", flush=True)
    matrix = read_scores(source_dir, (len(obs), len(var)))
    data = ad.AnnData(X=matrix, obs=obs, var=var)
    output = output_dir / "cicero_gene_activity.h5ad"
    with TemporaryDirectory(prefix=".prepare-", dir=output_dir) as tmp:
        staging = Path(tmp) / output.name
        print(f"Writing {matrix.nnz:,} entries with stored scores "
              f"{matrix.data.min():,} to {matrix.data.max():,}", flush=True)
        data.write_h5ad(staging, compression="gzip")
        verify_output(staging, matrix, obs, var)
        staging.replace(output)
    print(f"Verified and wrote {output.name} ({output.stat().st_size:,} bytes)")


def main():
    args = preparation_arguments(ROOT)
    with TemporaryDirectory(prefix="cusanovich-inputs-") as directory:
        source_dir = Path(directory)
        acquire_inputs(ROOT / "source_manifest.json", source_dir, args.input_dir)
        prepare(source_dir, args.output_dir)


if __name__ == "__main__":
    main()
