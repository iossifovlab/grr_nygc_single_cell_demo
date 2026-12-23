"""Build a Tabix index for concatenated, chromosome-ordered BGZF shards."""

from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import gzip
from itertools import groupby
from pathlib import Path
import struct
import subprocess

import pysam


# In a TBI index the reserved bin contains two pairs. The first stores
# virtual bounds and the second stores counts of mapped and unmapped rows.
METADATA_BIN = 37450
BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
HEADER = struct.Struct("<8i")
U32 = struct.Struct("<I")
U64 = struct.Struct("<Q")
BIN = struct.Struct("<II")
CHUNK = struct.Struct("<QQ")


@dataclass
class ReferenceIndex:
    name: bytes
    settings: tuple[int, ...]
    data: bytes
    unmapped: int


def concatenate(shards, output_path):
    """Join data blocks without intermediate BGZF EOF markers."""
    with output_path.open("wb") as output:
        for path in shards:
            with path.open("rb") as shard:
                remaining = shard.seek(-len(BGZF_EOF), 2)
                if shard.read() != BGZF_EOF:
                    raise ValueError(f"Incorrect BGZF EOF marker in {path}")
                shard.seek(0)
                while remaining:
                    chunk = shard.read(min(remaining, 8 * 1024 * 1024))
                    if not chunk:
                        raise ValueError(f"Truncated data in {path}")
                    output.write(chunk)
                    remaining -= len(chunk)
        output.write(BGZF_EOF)


def relocate_index(index, chrom, byte_offset):
    """Adjust a one-chromosome TBI payload to its location in the full BGZF."""
    payload = bytearray(gzip.decompress(index.read_bytes()))
    if payload[:4] != b"TBI\x01":
        raise ValueError(f"Invalid TBI signature in {index}")
    n_ref, *settings, names_len = HEADER.unpack_from(payload, 4)
    if n_ref == 0:
        return None
    name_start = 4 + HEADER.size
    name = payload[name_start : name_start + names_len]
    if n_ref != 1 or name != chrom.encode() + b"\0":
        raise ValueError(f"Index did not contain exactly {chrom}: {index}")

    start = name_start + names_len
    n_bin, = U32.unpack_from(payload, start)
    cursor = start + U32.size
    shift = byte_offset << 16
    for _ in range(n_bin):
        bin_id, n_chunk = BIN.unpack_from(payload, cursor)
        cursor += BIN.size
        n_offsets = 1 if bin_id == METADATA_BIN else n_chunk
        if bin_id == METADATA_BIN and n_chunk != 2:
            raise ValueError(f"Unexpected metadata bin size in {index}")
        for j in range(n_offsets):
            position = cursor + j * CHUNK.size
            left, right = CHUNK.unpack_from(payload, position)
            CHUNK.pack_into(payload, position, left + shift, right + shift)
        cursor += n_chunk * CHUNK.size
    n_intv, = U32.unpack_from(payload, cursor)
    cursor += U32.size
    for _ in range(n_intv):
        offset, = U64.unpack_from(payload, cursor)
        # A zero virtual offset in a stand-alone index is a lower bound at
        # the start of its chromosome. The same bound moves with the data.
        U64.pack_into(payload, cursor, offset + shift)
        cursor += U64.size
    tail = len(payload) - cursor
    if tail not in (0, U64.size):
        raise ValueError(f"Unexpected bytes after the TBI payload in {index}")
    unmapped = U64.unpack_from(payload, cursor)[0] if tail else 0
    return ReferenceIndex(bytes(name), tuple(settings), bytes(payload[start:cursor]), unmapped)


def build_tabix(executable, shards, work, index, workers):
    """Index independent contigs in parallel and assemble their TBI payloads."""
    # Shards must arrive in the order used by concatenate().
    groups = []
    offset = 0
    for ordinal, (chrom, entries) in enumerate(groupby(shards, key=lambda item: item[0])):
        files = [path for _, path in entries]
        size = sum(path.stat().st_size - len(BGZF_EOF) for path in files)
        if size:
            groups.append((ordinal, chrom, files, offset, size))
        offset += size

    def build(group):
        ordinal, chrom, files, byte_offset, _ = group
        bgz = work / f"index-{ordinal:04}.bgz"
        tbi = work / f"index-{ordinal:04}.tbi"
        concatenate(files, bgz)
        try:
            subprocess.run(
                [executable, "index", bgz, tbi, "2"],
                check=True,
            )
            return ordinal, relocate_index(tbi, chrom, byte_offset)
        finally:
            bgz.unlink(missing_ok=True)
            tbi.unlink(missing_ok=True)

    completed = []
    with ThreadPoolExecutor(max_workers=max(1, workers // 3)) as pool:
        # Start the large chromosomes early, then write them in data order.
        for result in pool.map(build, sorted(groups, key=lambda group: group[-1], reverse=True)):
            completed.append(result)
            if len(completed) % 5 == 0 or len(completed) == len(groups):
                print(f"Indexed {len(completed)}/{len(groups)} contigs", flush=True)
    refs = [ref for _, ref in sorted(completed) if ref is not None]
    if not refs or any(ref.settings != refs[0].settings for ref in refs):
        raise ValueError("Tabix inputs have inconsistent or missing column settings")
    names = b"".join(ref.name for ref in refs)
    with pysam.BGZFile(str(index), "wb") as output:
        output.write(b"TBI\x01" + HEADER.pack(len(refs), *refs[0].settings, len(names)))
        output.write(names)
        for ref in refs:
            output.write(ref.data)
        output.write(U64.pack(sum(ref.unmapped for ref in refs)))
