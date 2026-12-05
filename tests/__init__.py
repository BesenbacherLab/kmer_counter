"""Tests suite for `kmer_counter`."""

from pathlib import Path

TESTS_DIR = Path(__file__).parent
DATA_DIR = TESTS_DIR / "data"
TEST_2BIT = str(DATA_DIR / "test.2bit")

# The last 10 bases (positions 90-100) of the last sequence in test.2bit, which was made with faToTwoBit.
# Read with an independent 2bit reader (pyTwobit), as py2bit 1.0.2 can't read them.
TEST_2BIT_LAST_CHROM = "chr1:40884100-40884200"
TEST_2BIT_LAST_BASES = "CGCCGCTGTC"
