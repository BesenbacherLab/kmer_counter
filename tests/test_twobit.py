"""Tests that 2bit files are read correctly, including the cases that py2bit 1.0.2 gets wrong."""

import py2bit
import pytest

from tests import TEST_2BIT, TEST_2BIT_LAST_BASES, TEST_2BIT_LAST_CHROM


def test_reads_end_of_last_sequence():
    tb = py2bit.open(TEST_2BIT)
    try:
        assert tb.sequence(TEST_2BIT_LAST_CHROM, 90, 100) == TEST_2BIT_LAST_BASES
        assert tb.sequence(TEST_2BIT_LAST_CHROM, 99, 100) == TEST_2BIT_LAST_BASES[-1]
    finally:
        tb.close()


@pytest.mark.parametrize("long", [False, True], ids=["standard", "long"])
def test_reads_generated_2bit_files(make_genome, long):
    seqs = {"chr1": "ACGTNNNNACGTA", "chr2": "GATTACA", "chr3": "TTTTGGGGCCCCAAAAC"}
    path = make_genome(seqs, long=long)
    with open(path, "rb") as f:  # noqa: PTH123
        assert f.read(8)[4:] == (b"\x01" if long else b"\x00") + b"\x00\x00\x00"  # 2bit version
    tb = py2bit.open(path)
    try:
        assert tb.chroms() == {name: len(seq) for name, seq in seqs.items()}
        for name, seq in seqs.items():
            assert tb.sequence(name, 0, len(seq)) == seq
            assert tb.sequence(name, len(seq) - 1, len(seq)) == seq[-1]
    finally:
        tb.close()
