"""Convert the published peak-by-nucleus Loom to a verified nucleus-by-peak H5AD."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
import hashlib
import json
import multiprocessing
from pathlib import Path
import tempfile
import sys

import anndata
import h5py
import numpy as np
import pandas as pd

RESOURCE = Path(__file__).resolve().parent
sys.path.insert(0, str(RESOURCE.parent / "tools"))
from download_inputs import acquire, expand_loom, verify_file

BLOCK_NUCLEI = 512
HASH_CHUNK = 4 * 1024 * 1024
DATASETS = (("matrix", "X"), ("layers/Counts", "layers/Counts"))
_worker_loom = None


def file_sha256(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


@contextmanager
def open_source(verified_copy, scratch, input_dir=None):
    manifest = json.loads((RESOURCE / "source_manifest.json").read_text())
    if verified_copy is not None:
        yield verify_file(verified_copy, manifest["loom"])
        return
    with tempfile.TemporaryDirectory(prefix="mannens-loom-", dir=scratch) as temporary:
        work = Path(temporary)
        compressed = acquire(manifest["gzip"], work, input_dir)
        yield expand_loom(compressed, work / "Pool_peaks.loom", manifest["loom"])


def read_attribute(dataset):
    if h5py.check_string_dtype(dataset.dtype):
        return dataset.asstr()[()]
    return dataset[()]


def axis_attributes(group, key):
    values = {name: read_attribute(dataset) for name, dataset in group.items()}
    frame = pd.DataFrame({name: value for name, value in values.items() if value.ndim == 1})
    index = pd.Index(frame.pop(key), name=key)
    if not index.is_unique or index.hasnans:
        raise ValueError(f"{key} contains missing or duplicate values")
    frame.index = index
    arrays = {name: value for name, value in values.items() if value.ndim > 1}
    return frame, arrays


def write_annotations(loom, path):
    with h5py.File(loom, "r") as source:
        obs, obsm = axis_attributes(source["col_attrs"], "CellID")
        var, varm = axis_attributes(source["row_attrs"], "ID")
        coordinates = var.index.to_series().str.extract(r"^(.*):(\d+)-(\d+)$")
        if coordinates.isna().any().any():
            raise ValueError("A peak ID lacks coordinates")
        var["chromosome"] = coordinates[0]
        var["start"] = coordinates[1].astype("int64")
        var["end"] = coordinates[2].astype("int64")
        if not (
            var["chromosome"].eq(var["Chr"])
            & var["start"].add(1).eq(var["Start"].astype("int64"))
            & var["end"].eq(var["End"].astype("int64"))
        ).all():
            raise ValueError("The published peak IDs and Loom annotation coordinates disagree")
        attributes = {name: read_attribute(value) for name, value in source["attrs"].items()}
        attributes.update({name: value for name, value in source.attrs.items()})
        uns = {"loom_attributes": attributes}
        for group in ("col_graphs", "row_graphs"):
            if len(source[group]):
                uns[f"loom_{group}"] = {
                    name: {key: read_attribute(value) for key, value in graph.items()}
                    for name, graph in source[group].items()
                }
        expected = (len(var), len(obs))
        if any(source[loom_key].shape != expected for loom_key, _ in DATASETS):
            raise ValueError("A source matrix shape differs from its annotated axes")
    # Write axis metadata using AnnData itself, then stream the sparse arrays into
    # the same encodings without constructing a many-billion-entry object in RAM.
    anndata.AnnData(obs=obs, var=var, obsm=obsm, varm=varm, uns=uns).write_h5ad(
        path, compression="lzf"
    )
    return obs.index, var.index, var["NCells"].to_numpy(dtype="int64")


def init_worker(loom):
    global _worker_loom
    _worker_loom = h5py.File(loom, "r")


def pack(dataset, first, last, binary):
    # Copy the transpose into C order so the nonzeros are enumerated by nucleus,
    # with increasing peak positions inside each row.
    values = np.ascontiguousarray(dataset[:, first:last].T)
    row, column = values.nonzero()
    data = values[row, column]
    if binary:
        if np.any(data != 1):
            raise ValueError(f"Nonbinary values in the Loom base matrix at nuclei {first}–{last}")
        data = data.astype("uint8")
    indptr = np.empty(last - first + 1, dtype="int64")
    indptr[0] = 0
    np.cumsum(np.bincount(row, minlength=last - first), out=indptr[1:])
    return data, column.astype("int32"), indptr


def convert_block(bounds):
    first, last = bounds
    binary = pack(_worker_loom["matrix"], first, last, binary=True)
    counts = pack(_worker_loom["layers/Counts"], first, last, binary=False)
    return first, last, binary, counts


def initialize_csr(group, shape, dtype):
    group.attrs["encoding-type"] = "csr_matrix"
    group.attrs["encoding-version"] = "0.1.0"
    group.attrs["shape"] = shape
    options = {"compression": "lzf", "shuffle": True, "fletcher32": True}
    for key, array_dtype in (("data", dtype), ("indices", "int32")):
        group.create_dataset(key, shape=(0,), maxshape=(None,), chunks=(262144,), dtype=array_dtype, **options)
    group.create_dataset("indptr", shape=(shape[0] + 1,), dtype="int64", **options)


def append_csr(group, first, last, encoded, offset, digests):
    data, indices, pointers = encoded
    stop = offset + len(data)
    for name, values in (("data", data), ("indices", indices)):
        group[name].resize(stop, axis=0)
        group[name][offset:stop] = values
        digests[name].update(values.view("uint8"))
    pointers = pointers[1:] + offset
    group["indptr"][first + 1:last + 1] = pointers
    digests["indptr"].update(pointers.view("uint8"))
    return stop


def verify_csr(group, shape, expected):
    if tuple(group.attrs["shape"]) != shape:
        raise ValueError(f"Incorrect shape for {group.name}")
    for name, digest in expected.items():
        obj = group[name]
        stride = max(1, HASH_CHUNK // obj.dtype.itemsize)
        actual = hashlib.sha256()
        for offset in range(0, len(obj), stride):
            actual.update(obj[offset:offset + stride].view("uint8"))
        if actual.digest() != digest.digest():
            raise ValueError(f"Sparse encoding read-back disagrees for {obj.name}")
    if group["indptr"][0] != 0 or group["indptr"][-1] != len(group["indices"]) or len(group["data"]) != len(group["indices"]):
        raise ValueError(f"Inconsistent sparse dimensions in {group.name}")


def convert(loom, output, workers):
    obs_ids, peak_ids, expected_coverage = write_annotations(loom, output)
    shape = len(obs_ids), len(peak_ids)
    blocks = [(start, min(start + BLOCK_NUCLEI, shape[0])) for start in range(0, shape[0], BLOCK_NUCLEI)]
    digests = [{name: hashlib.sha256() for name in ("data", "indices", "indptr")} for _ in DATASETS]
    for digest in digests:
        digest["indptr"].update(np.zeros(1, dtype="int64").view("uint8"))
    offsets = [0, 0]
    coverage = np.zeros(shape[1], dtype="int64")
    negative = support_mismatch = 0
    peak_min, peak_max = 0, 0
    with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("fork"),
                             initializer=init_worker, initargs=(loom,)) as executor:
        # Start the workers before opening the writable HDF5 handle in the parent.
        ready = iter(executor.map(convert_block, blocks, buffersize=workers * 2))
        with h5py.File(output, "r+") as target:
            groups = [target.create_group("X"), target["layers"].create_group("Counts")]
            for group, dtype in zip(groups, ("uint8", "int8")):
                initialize_csr(group, shape, dtype)
            for first, last, binary, counts in ready:
                for index, encoded in enumerate((binary, counts)):
                    offsets[index] = append_csr(groups[index], first, last, encoded, offsets[index], digests[index])
                coverage += np.bincount(binary[1], minlength=shape[1])
                negative += int(np.count_nonzero(counts[0] < 0))
                if counts[0].size:
                    peak_min = min(peak_min, int(counts[0].min()))
                    peak_max = max(peak_max, int(counts[0].max()))
                if not (np.array_equal(binary[1], counts[1]) and np.array_equal(binary[2], counts[2])):
                    for row in range(last - first):
                        xs = binary[1][binary[2][row]:binary[2][row + 1]]
                        cs = counts[1][counts[2][row]:counts[2][row + 1]]
                        support_mismatch += len(xs) + len(cs) - 2 * len(np.intersect1d(xs, cs, assume_unique=True))
                if first == 0 or last % (32 * BLOCK_NUCLEI) == 0 or last == shape[0]:
                    print(f"Converted {last:,}/{shape[0]:,} nuclei, {offsets[0]:,} accessible entries", flush=True)
    print("Verifying the full sparse arrays from disk", flush=True)
    with h5py.File(output, "r") as target:
        for (_, key), expected in zip(DATASETS, digests):
            verify_csr(target[key], shape, expected)
        from anndata.io import read_elem
        if not read_elem(target["obs"]).index.equals(obs_ids) or not read_elem(target["var"]).index.equals(peak_ids):
            raise ValueError("H5AD axis IDs or order differ from the Loom source")
    return {
        "shape": list(shape),
        "obs_order_sha256": hashlib.sha256("".join(f"{name}\n" for name in obs_ids).encode()).hexdigest(),
        "var_order_sha256": hashlib.sha256("".join(f"{name}\n" for name in peak_ids).encode()).hexdigest(),
        "nonzero_entries": {"X": offsets[0], "Counts": offsets[1]},
        "counts_range": [peak_min, peak_max],
        "negative_count_entries": negative,
        "positions_with_different_nonzero_support": support_mismatch,
        "peak_coverage_agrees_with_loom_NCells": int(np.count_nonzero(coverage == expected_coverage)),
        "sparse_array_sha256": {key: {name: digest.hexdigest() for name, digest in checks.items()}
                                for (_, key), checks in zip(DATASETS, digests)},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--scratch", type=Path)
    parser.add_argument("--input-dir", type=Path, help="Optional verified downloads in their original staging layout")
    parser.add_argument("--loom-copy", type=Path, help="Reuse an already decompressed copy after verifying its SHA-256")
    parser.add_argument("--output", type=Path, default=RESOURCE / "atac_peaks.h5ad")
    args = parser.parse_args()
    output = args.output.resolve()
    report = output.with_suffix(".validation.json")
    if output.exists() or report.exists():
        raise FileExistsError(f"Choose a fresh output path: {output}")
    with tempfile.TemporaryDirectory(dir=output.parent, prefix=".prepare-atac-") as temporary:
        staged = Path(temporary) / output.name
        with open_source(args.loom_copy, args.scratch, args.input_dir) as loom:
            findings = convert(loom, staged, args.workers)
        findings["output"] = {"bytes": staged.stat().st_size, "sha256": file_sha256(staged)}
        staged.rename(output)
    report.write_text(json.dumps(findings, indent=2) + "\n")
    print(json.dumps(findings, indent=2), flush=True)


if __name__ == "__main__":
    main()
