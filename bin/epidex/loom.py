"""Minimal Loom v3 reader/writer built directly on h5py.

Loom is a documented HDF5 layout, and h5py is already required by the pipeline.
Using it directly avoids depending on ``loompy``, which pulls in numba and
llvmlite -- 187 MB of LLVM toolchain for what is fundamentally a file format.

Layout (Loom v3)::

    /matrix                 2-D dataset, rows = features, cols = cells
    /layers/<name>          additional matrices with the same shape
    /row_attrs/<name>       length == n_rows
    /col_attrs/<name>       length == n_cols
    /row_graphs, /col_graphs  present but unused here
    /attrs/                 global attributes
"""

from __future__ import annotations

import zlib
from concurrent.futures import Executor, ThreadPoolExecutor
from contextlib import nullcontext
from typing import Any
from collections.abc import Mapping

import h5py
import numpy as np

LOOM_SPEC_VERSION = "3.0.0"


#: Loom v3 requires variable-length UTF-8 for string attributes. Fixed-width
#: bytes (|S) are rejected by the spec validator.
STRING_DTYPE = h5py.string_dtype(encoding="utf-8")


def _is_string(values: Any) -> bool:
    return np.asarray(values).dtype.kind in ("U", "O", "S")


def _decode(dataset: np.ndarray) -> np.ndarray:
    if dataset.dtype.kind in ("S", "O"):
        return np.array(
            [v.decode("utf-8") if isinstance(v, bytes) else str(v) for v in dataset.ravel()]
        ).reshape(dataset.shape)
    return dataset


def _create_attr(group: "h5py.Group", name: str, values: Any) -> None:
    array = np.asarray(values)
    if _is_string(array):
        group.create_dataset(
            name,
            shape=array.shape,
            dtype=STRING_DTYPE,
            data=[str(v) for v in array.ravel()],
        )
    else:
        group.create_dataset(name, data=array)


#: Rough size of one densified block, in bytes. A Loom is dense on disk, so
#: the matrix has to be materialised to be written -- but only a block of rows
#: at a time, which is what keeps peak memory independent of the cell count.
BLOCK_BYTES = 64 * 1024 * 1024


def _block_rows(n_cols: int, itemsize: int) -> int:
    return max(1, BLOCK_BYTES // max(1, n_cols * itemsize))


def _compressed_chunk(data, start: int, rows: int, level: int) -> bytes:
    """One chunk of a sparse matrix, densified and deflated as HDF5 would.

    The block is always a whole chunk: HDF5 pads the edge chunk with the fill
    value (0) before filtering it, so the last block is zero-padded the same
    way. ``zlib.compress`` makes the same call HDF5's deflate filter makes
    (``compress2`` at the dataset's level), against the same libz, so the bytes
    are the ones ``dataset[...] = block`` would have stored -- and it releases
    the GIL, which is what lets chunks compress in parallel threads.
    """
    block = np.zeros((rows, data.shape[1]), dtype=data.dtype)
    stop = min(start + rows, data.shape[0])
    data[start:stop].toarray(out=block[:stop - start])
    return zlib.compress(block, level)


def _write_matrix(group, name: str, data, shape, compression: str | None,
                  pool: Executor | None = None, window: int = 1,
                  chunks: list[bytes] | None = None, keep: bool = False):
    """Write one (features x cells) matrix, densifying a block at a time.

    A sparse input is never densified whole. At 10 kb bins on a mammalian
    genome a single dense layer is ~300k x cells x 4 bytes, and the epitope
    loom holds one per epitope plus their sum -- densifying them together is
    what made this step the pipeline's memory ceiling.

    The dense write is the step's whole cost: gzip of a matrix that is mostly
    zeros, ~180 MB/s on one core. With ``pool`` the chunks are compressed in
    its threads, at most ``window`` ahead of the writer, and written in order
    with ``write_direct_chunk``, so the file is byte-identical to the serial
    write. ``chunks`` passes in the compressed chunks of a matrix already
    written that this one equals, which are then stored again without
    recompressing; ``keep`` returns this matrix's chunks for that purpose
    (None otherwise, or without ``pool``).
    """
    if not hasattr(data, "toarray"):
        group.create_dataset(name, data=np.asarray(data), compression=compression)
        return None
    dtype = data.dtype
    rows = min(shape[0], _block_rows(shape[1], dtype.itemsize))
    dataset = group.create_dataset(name, shape=shape, dtype=dtype,
                                   compression=compression, chunks=(rows, shape[1]))
    starts = range(0, shape[0], rows)
    if pool is None or compression != "gzip":
        for start in starts:
            stop = min(start + rows, shape[0])
            dataset[start:stop, :] = data[start:stop, :].toarray()
        return None
    if chunks is not None:
        for start, chunk in zip(starts, chunks, strict=True):
            dataset.id.write_direct_chunk((start, 0), chunk)
        return chunks if keep else None

    level = dataset.compression_opts
    kept: list[bytes] = []
    pending: dict[int, Any] = {}

    def store(first: int) -> None:
        chunk = pending.pop(first).result()
        dataset.id.write_direct_chunk((first, 0), chunk)
        if keep:
            kept.append(chunk)

    for start in starts:
        pending[start] = pool.submit(_compressed_chunk, data, start, rows, level)
        if len(pending) > window:
            store(min(pending))
    for first in sorted(pending):
        store(first)
    return kept if keep else None


def write_loom(
    path: str,
    matrix,
    row_attrs: Mapping[str, Any],
    col_attrs: Mapping[str, Any],
    layers: Mapping[str, Any] | None = None,
    global_attrs: Mapping[str, str] | None = None,
    compression: str | None = "gzip",
    threads: int = 1,
) -> None:
    """Write a Loom v3 file. ``matrix`` is (features x cells), dense or sparse.

    ``threads`` compresses sparse matrices' chunks in parallel; the file is the
    same either way. A layer that *is* ``matrix`` (the same object: a loom
    with one layer, whose ``/matrix`` is that layer) reuses its compressed
    chunks instead of compressing them a second time.
    """
    n_rows, n_cols = matrix.shape

    for name, values in row_attrs.items():
        if len(np.asarray(values)) != n_rows:
            raise ValueError(f"row attribute {name!r} has length {len(values)}, expected {n_rows}")
    for name, values in col_attrs.items():
        if len(np.asarray(values)) != n_cols:
            raise ValueError(f"col attribute {name!r} has length {len(values)}, expected {n_cols}")

    layers = layers or {}
    for name, layer in layers.items():
        if layer.shape != (n_rows, n_cols):
            raise ValueError(
                f"layer {name!r} has shape {layer.shape}, expected {(n_rows, n_cols)}"
            )
    shared = any(layer is matrix for layer in layers.values())

    pool_context = ThreadPoolExecutor(threads) if threads > 1 else nullcontext()
    with pool_context as pool, h5py.File(path, "w") as handle:
        write = {"compression": compression, "pool": pool, "window": 2 * threads}
        # Serial, _write_matrix keeps no chunks and the duplicate is written again.
        matrix_chunks = _write_matrix(handle, "matrix", matrix, (n_rows, n_cols),
                                      keep=shared, **write)

        layer_group = handle.create_group("layers")
        for name, layer in layers.items():
            _write_matrix(layer_group, name, layer, (n_rows, n_cols),
                          chunks=matrix_chunks if layer is matrix else None, **write)

        row_group = handle.create_group("row_attrs")
        for name, values in row_attrs.items():
            _create_attr(row_group, name, values)

        col_group = handle.create_group("col_attrs")
        for name, values in col_attrs.items():
            _create_attr(col_group, name, values)

        handle.create_group("row_graphs")
        handle.create_group("col_graphs")

        attrs = handle.create_group("attrs")
        attrs.create_dataset("LOOM_SPEC_VERSION", data=LOOM_SPEC_VERSION, dtype=STRING_DTYPE)
        for name, value in (global_attrs or {}).items():
            attrs.create_dataset(name, data=str(value), dtype=STRING_DTYPE)


def read_loom(path: str) -> dict[str, Any]:
    """Read a Loom file into a plain dict. Mirrors :func:`write_loom`."""
    with h5py.File(path, "r") as handle:
        return {
            "matrix": handle["matrix"][:],
            "layers": {name: handle["layers"][name][:] for name in handle.get("layers", {})},
            "row_attrs": {n: _decode(handle["row_attrs"][n][:]) for n in handle.get("row_attrs", {})},
            "col_attrs": {n: _decode(handle["col_attrs"][n][:]) for n in handle.get("col_attrs", {})},
            "attrs": {
                n: handle["attrs"][n][()].decode("utf-8")
                if isinstance(handle["attrs"][n][()], bytes)
                else handle["attrs"][n][()]
                for n in handle.get("attrs", {})
            },
        }
