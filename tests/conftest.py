"""Configuration for the pytest test suite."""

from __future__ import annotations

import re
import struct
from typing import TYPE_CHECKING

import py2bit
import pytest

if TYPE_CHECKING:
    from collections.abc import Callable, Iterator
    from pathlib import Path

_BASE_CODES = {"T": 0, "C": 1, "A": 2, "G": 3}


def write_2bit(path: Path, seqs: dict[str, str]) -> None:
    """Write sequences to a 2bit file (py2bit can only read them).

    N runs are stored as N blocks. Soft-masking is not supported.
    """
    names = list(seqs)
    records = []
    for name in names:
        seq = seqs[name].upper()
        n_blocks = [(m.start(), m.end() - m.start()) for m in re.finditer("N+", seq)]
        record = struct.pack("<II", len(seq), len(n_blocks))
        record += b"".join(struct.pack("<I", start) for start, _ in n_blocks)
        record += b"".join(struct.pack("<I", size) for _, size in n_blocks)
        record += struct.pack("<II", 0, 0)  # no mask blocks, reserved
        packed = bytearray()
        for i in range(0, len(seq), 4):
            byte = 0
            for base in seq[i : i + 4].replace("N", "T").ljust(4, "T"):
                byte = (byte << 2) | _BASE_CODES[base]
            packed.append(byte)
        records.append(record + bytes(packed))

    header = struct.pack("<IIII", 0x1A412743, 0, len(names), 0)
    offset = len(header) + sum(1 + len(name.encode()) + 4 for name in names)
    index = b""
    for name, record in zip(names, records, strict=True):
        index += struct.pack("<B", len(name.encode())) + name.encode() + struct.pack("<I", offset)
        offset += len(record)
    # lib2bit reads slightly past the end of the last record, so pad the file.
    path.write_bytes(header + index + b"".join(records) + b"\0" * 4)


@pytest.fixture
def make_genome(tmp_path: Path) -> Callable[[dict[str, str]], str]:
    """Return a function that writes sequences to a 2bit file and returns its path."""

    def make(seqs: dict[str, str]) -> str:
        path = tmp_path / "genome.2bit"
        write_2bit(path, seqs)
        return str(path)

    return make


@pytest.fixture
def open_genome(make_genome: Callable[[dict[str, str]], str]) -> Iterator[Callable[[dict[str, str]], object]]:
    """Return a function that writes sequences to a 2bit file and opens it with py2bit."""
    opened = []

    def open_(seqs: dict[str, str]) -> object:
        tb = py2bit.open(make_genome(seqs))
        opened.append(tb)
        return tb

    yield open_
    for tb in opened:
        tb.close()
