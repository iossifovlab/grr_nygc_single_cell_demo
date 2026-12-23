#!/usr/bin/env python
"""Download verified study inputs and rebuild the final annotated H5AD."""

from __future__ import annotations

import argparse
from collections import defaultdict
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
from urllib.request import urlopen
import subprocess
import tempfile
import uuid

import anndata as ad
from anndata.io import read_elem
import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix


RESOURCE = Path(__file__).resolve().parent
PEAK_ID = re.compile(r"(?P<prefix>[^_]+)_(?P<chromosome>[^:]+):(?P<start>[0-9]+)-(?P<end>[0-9]+)")
CHUNK_SIZE = 1_000_000
GTF_ATTRIBUTE = re.compile(r'([a-z_]+) "([^"]*)"')


def read_ids(path: Path) -> list[str]:
    return path.read_text(encoding="utf-8").splitlines()


def read_metadata(export_dir: Path, prefix: str, index: list[str], sentinel: str) -> pd.DataFrame:
    schema_path = export_dir / f"{prefix}_schema.json"
    schema = json.loads(schema_path.read_text(encoding="utf-8"))
    csv_path = export_dir / f"{prefix}.csv"
    if not schema:
        return pd.DataFrame(index=pd.Index(index))

    frame = pd.read_csv(csv_path, dtype=str, keep_default_na=False, na_filter=False)
    if len(frame) != len(index):
        raise ValueError(f"{prefix} metadata has {len(frame)} rows; expected {len(index)}")
    if list(frame.columns) != list(schema):
        raise ValueError(f"{prefix} metadata columns differ from its schema")

    for column, spec in schema.items():
        values = frame[column].mask(frame[column].eq(sentinel), pd.NA)
        kind = spec["type"]
        if kind == "factor":
            frame[column] = pd.Categorical(
                values,
                categories=spec.get("levels", []),
                ordered=bool(spec.get("ordered", False)),
            )
        elif kind == "integer":
            frame[column] = values.astype("Int32" if values.isna().any() else "int32")
        elif kind == "number":
            frame[column] = values.to_numpy(dtype=np.float64, na_value=np.nan)
        elif kind == "boolean":
            normalized = values.map({"TRUE": True, "FALSE": False})
            if normalized.notna().sum() != values.notna().sum():
                raise ValueError(f"Unexpected logical value in {prefix}.{column}")
            frame[column] = normalized.astype("boolean" if values.isna().any() else "bool")
        else:
            frame[column] = values.astype("str")

    frame.index = pd.Index(index)
    return frame


def memory_map(path: Path, dtype: np.dtype, count: int) -> np.ndarray:
    if path.stat().st_size != np.dtype(dtype).itemsize * count:
        raise ValueError(f"Unexpected byte size for {path.name}")
    if count == 0:
        return np.empty(0, dtype=dtype)
    return np.memmap(path, dtype=dtype, mode="r", shape=(count,))


def load_gene_names(path, expected_sha256):
    with path.open("rb") as source:
        sha256 = hashlib.file_digest(source, "sha256").hexdigest()
    if sha256 != expected_sha256:
        raise ValueError(f"Unexpected SHA-256 for {path.name}: {sha256}")

    names = defaultdict(set)
    with gzip.open(path, "rt", encoding="utf-8") as source:
        for line in source:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t", 8)
            if fields[2] != "gene":
                continue
            attributes = dict(GTF_ATTRIBUTE.findall(fields[8]))
            symbols = names[attributes["gene_id"]]
            if attributes.get("gene_name"):
                symbols.add(attributes["gene_name"])
    return names


def annotate_genes(original, gene_names):
    if not original.index.is_unique or original.index.hasnans:
        raise ValueError("The source H5AD must have unique, populated feature IDs")
    if any(column in original for column in ("gene_id", "gene_symbol", "annotation_status")):
        raise ValueError("The source H5AD already has RNA feature annotations")

    symbols = []
    statuses = []
    for gene_id in original.index:
        names = gene_names.get(gene_id)
        symbol = None
        if names is None:
            status = "unmatched_gene_id"
        elif not names:
            status = "missing_gene_symbol"
        elif len(names) > 1:
            status = "ambiguous_gene_symbol"
        else:
            symbol, = names
            status = "exact_match"
        symbols.append(symbol)
        statuses.append(status)

    annotations = original.copy()
    annotations["gene_id"] = original.index.astype(str)
    annotations["gene_symbol"] = pd.Categorical(symbols)
    annotations["annotation_status"] = pd.Categorical(statuses)
    return annotations


def annotate_features(var: pd.DataFrame, manifest: dict, gtf: Path | None) -> pd.DataFrame:
    if manifest["modality"] == "RNA":
        return annotate_genes(var, load_gene_names(gtf, manifest["gene_annotation"]["sha256"]))

    peaks = var.index.to_series().str.extract(PEAK_ID)
    complete = var.index.to_series().str.fullmatch(PEAK_ID)
    if not complete.all() or not peaks["prefix"].eq(manifest["peak_id_prefix"]).all():
        raise ValueError("Peak identifiers do not match the documented assembly prefix and interval format")
    annotations = var.copy()
    annotations["assembly"] = pd.Categorical([manifest["assembly"]] * len(var))
    annotations["chromosome"] = pd.Categorical(peaks["chromosome"])
    for column in ("start", "end"):
        annotations[column] = peaks[column].astype("int64")
    if not annotations["start"].lt(annotations["end"]).all():
        raise ValueError("Expected each peak to begin before its end")
    return annotations


def apply_observation_categories(obs: pd.DataFrame, categories: dict) -> None:
    for column in obs:
        values = obs[column]
        if column in categories:
            spec = categories[column]
            encoded = pd.Categorical(values, categories=spec["levels"], ordered=spec["ordered"])
            if not np.array_equal(pd.isna(encoded), values.isna().to_numpy()):
                raise ValueError(f"Observation category definitions exclude source values in {column}")
            obs[column] = encoded
        elif isinstance(values.dtype, pd.CategoricalDtype):
            obs[column] = values.astype("str")


def obtain_source(entry: dict, work: Path, source_dir: Path | None) -> Path:
    """Download the recorded input, or verify an explicitly supplied local copy."""
    if source_dir is None:
        source = work / entry["file"]
        print(f"Downloading {entry['url']}", flush=True)
        with urlopen(entry["url"], timeout=120) as response, source.open("xb") as handle:
            shutil.copyfileobj(response, handle, length=1024 * 1024)
    else:
        source = source_dir / entry["file"]
        print(f"Verifying local input {source}", flush=True)
    with source.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if source.stat().st_size != entry["bytes"] or digest != entry["sha256"]:
        raise ValueError(f"Source size or SHA-256 differs from the manifest for {source.name}")
    return source


def verify_reference(output: Path, reference: Path) -> None:
    with h5py.File(output) as rebuilt, h5py.File(reference) as existing:
        for group in ("obs", "var"):
            pd.testing.assert_frame_equal(read_elem(rebuilt[group]), read_elem(existing[group]), check_exact=True)

        left, right = rebuilt["X"], existing["X"]
        np.testing.assert_equal(dict(left.attrs), dict(right.attrs))
        for name in ("data", "indices", "indptr"):
            first, second = left[name], right[name]
            if (first.dtype, first.shape) != (second.dtype, second.shape):
                raise ValueError(f"Existing H5AD X/{name} has a different data type or length")
            for begin in range(0, len(first), CHUNK_SIZE):
                end = min(len(first), begin + CHUNK_SIZE)
                if not np.array_equal(first[begin:end], second[begin:end], equal_nan=True):
                    raise ValueError(f"Existing H5AD X/{name} differs at entries {begin}–{end - 1}")


def compare_sparse_arrays(h5ad_path: Path, export_dir: Path, shape: tuple[int, int]) -> None:
    specs = (("data", "data.bin", np.dtype("<f8")),
             ("indices", "indices.bin", np.dtype("<i4")),
             ("indptr", "indptr.bin", np.dtype("<i4")))
    with h5py.File(h5ad_path, "r") as h5:
        x = h5["X"]
        encoding = x.attrs.get("encoding-type", "")
        if isinstance(encoding, bytes):
            encoding = encoding.decode("utf-8")
        if encoding != "csr_matrix" or tuple(x.attrs["shape"]) != shape:
            raise ValueError("H5AD X is not the expected cell-by-feature CSR matrix")
        for dataset_name, source_name, dtype in specs:
            source_path = export_dir / source_name
            dataset = x[dataset_name]
            count = source_path.stat().st_size // dtype.itemsize
            source = memory_map(source_path, dtype, count)
            if dataset.shape[0] != count:
                raise ValueError(f"H5AD X/{dataset_name} length differs from source")
            for start in range(0, count, CHUNK_SIZE):
                stop = min(start + CHUNK_SIZE, count)
                if not np.array_equal(dataset[start:stop], source[start:stop], equal_nan=True):
                    raise ValueError(f"H5AD round-trip changed sparse X/{dataset_name}")


def convert(args: argparse.Namespace) -> None:
    manifest = json.loads((RESOURCE / "source_manifest.json").read_text(encoding="utf-8"))
    output = args.output.resolve()
    if output.exists():
        raise FileExistsError(f"Output already exists: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    if args.scratch_dir:
        args.scratch_dir.mkdir(parents=True, exist_ok=True)
        scratch = args.scratch_dir.resolve()
    else:
        scratch = None

    helper = RESOURCE / "export_sce_rds_for_h5ad.R"
    sentinel = f"__RDS_H5AD_MISSING_{uuid.uuid4().hex}__"
    temp_output: Path | None = None
    with tempfile.TemporaryDirectory(prefix="sce_h5ad_export_", dir=scratch) as temp_name:
        work = Path(temp_name)
        source = obtain_source(manifest["rds"], work, args.source_dir)
        gtf = None
        if "gene_annotation" in manifest:
            gtf = obtain_source(manifest["gene_annotation"], work, args.source_dir)
        export_dir = work / "export"
        export_dir.mkdir()
        subprocess.run(
            [args.rscript, "--vanilla", str(helper), str(source), str(export_dir), manifest["assay"], sentinel],
            check=True,
        )

        shape_values = [int(value) for value in (export_dir / "shape.txt").read_text().splitlines()]
        if len(shape_values) != 2:
            raise ValueError("R export did not provide a two-dimensional matrix shape")
        shape = (shape_values[0], shape_values[1])
        obs_ids = read_ids(export_dir / "obs_ids.txt")
        var_ids = read_ids(export_dir / "var_ids.txt")
        if shape != (len(obs_ids), len(var_ids)):
            raise ValueError("Exported shape does not match cell and feature identifier counts")

        data = memory_map(export_dir / "data.bin", np.dtype("<f8"),
                          (export_dir / "data.bin").stat().st_size // 8)
        indices = memory_map(export_dir / "indices.bin", np.dtype("<i4"),
                             (export_dir / "indices.bin").stat().st_size // 4)
        indptr = memory_map(export_dir / "indptr.bin", np.dtype("<i4"), shape[0] + 1)
        if len(indices) != len(data):
            raise ValueError("Sparse data and index lengths differ")
        if len(indptr) != shape[0] + 1 or indptr[-1] != len(data):
            raise ValueError("Sparse row pointers are inconsistent with the matrix")

        obs = read_metadata(export_dir, "obs", obs_ids, sentinel)
        apply_observation_categories(obs, manifest["observation_categories"])
        var = annotate_features(read_metadata(export_dir, "var", var_ids, sentinel), manifest, gtf)
        matrix = csr_matrix((data, indices, indptr), shape=shape, copy=False)
        adata = ad.AnnData(X=matrix, obs=obs, var=var)
        adata.obs_names = pd.Index(obs_ids)
        adata.var_names = pd.Index(var_ids)

        fd, tmp_name = tempfile.mkstemp(
            prefix=f".{output.stem}.", suffix=".tmp.h5ad", dir=output.parent
        )
        os.close(fd)
        temp_output = Path(tmp_name)
        try:
            with ad.settings.override(allow_write_nullable_strings=True):
                adata.write_h5ad(temp_output, compression="gzip", convert_strings_to_categoricals=False)
            compare_sparse_arrays(temp_output, export_dir, shape)
            with h5py.File(temp_output) as roundtrip:
                pd.testing.assert_frame_equal(obs, read_elem(roundtrip["obs"]), check_exact=True)
                pd.testing.assert_frame_equal(var, read_elem(roundtrip["var"]), check_exact=True)
            if args.compare_to:
                verify_reference(temp_output, args.compare_to)
                print(f"Counts, identifiers and annotations match {args.compare_to}")

            # Install the verified output without overwriting any existing file.
            os.link(temp_output, output)
            temp_output.unlink()
            temp_output = None
        finally:
            if temp_output is not None:
                temp_output.unlink(missing_ok=True)

    print(f"Wrote and validated {output}")
    print(f"Shape (cells x features): {shape[0]} x {shape[1]}")
    print(f"Nonzero matrix values: {len(data):,}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=RESOURCE / "marmoset_rna_sce.annotated_with_gene_ids.h5ad",
                        help="Path for the regenerated H5AD (must not exist)")
    parser.add_argument("--source-dir", type=Path, help="Use existing checksum-verified inputs from this directory instead of downloading")
    parser.add_argument("--compare-to", type=Path, help="Check the rebuild against an existing H5AD")
    parser.add_argument("--rscript", default="Rscript", help="Rscript executable")
    parser.add_argument("--scratch-dir", type=Path,
                        help="Directory for temporary binary exports (defaults to system temp)")
    convert(parser.parse_args())


if __name__ == "__main__":
    main()
