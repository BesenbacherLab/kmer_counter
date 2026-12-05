"""Tests for the `utils` module."""

import random

import py2bit
import pytest

from kmer_counter import utils
from tests import TEST_2BIT


def test_indels():
    tb = py2bit.open(TEST_2BIT)

    # test insertion
    possible_pos = utils.get_possible_indel_pos("chr1:1012200-1012400", 106, "C", "CCT", tb, 1)
    assert possible_pos == [(106, "CT"), (107, "TC"), (108, "CT")]
    kmers = []
    for rpos, _ in possible_pos:
        c1, _ = utils.get_indel_contexts("chr1:1012200-1012400", rpos, 2, tb)
        kmers.append(c1)
    assert kmers == ["ACCT", "CCTT", "CTTA"]

    # test deletion start
    possible_pos = utils.get_possible_indel_pos("chr1:40884100-40884200", 43, "TCG", "T", tb, 1)
    assert possible_pos == [(43, "CG"), (44, "GC"), (45, "CG"), (46, "GC"), (47, "CG")]
    kmers = []
    for rpos, _ in possible_pos:
        c1, _ = utils.get_indel_contexts("chr1:40884100-40884200", rpos, 2, tb)
        kmers.append(c1)
    assert kmers == ["CTCG", "TCGC", "CGCG", "GCGC", "CGCG"]

    # test deletion end
    kmers = []
    for rpos, _ in possible_pos:
        c1, _ = utils.get_indel_contexts("chr1:40884100-40884200", rpos + (len("TCG") - len("T")), 2, tb)
        kmers.append(c1)
    assert kmers == ["CGCG", "GCGC", "CGCG", "GCGT", "CGTT"]
    tb.close()


def test_reverse_complement():
    s = "ACCCGTTGA"
    res = "TCAACGGGT"
    assert utils.reverse_complement(s) == res


def test_reverse_complement_keeps_case_and_n():
    assert utils.reverse_complement("acgtN") == "Nacgt"
    assert utils.reverse_complement("") == ""


def test_reverse_complement_twice_is_identity():
    rng = random.Random(1)  # noqa: S311
    for _ in range(100):
        s = "".join(rng.choice("ACGTNacgtn") for _ in range(rng.randint(0, 20)))
        assert utils.reverse_complement(utils.reverse_complement(s)) == s


def test_get_indel_contexts_at_chromosome_edges(open_genome):
    tb = open_genome({"chr1": "ACGTACGTAC", "chr2": "ACGNACGT"})
    assert utils.get_indel_contexts("chr1", 2, 2, tb) == ("ACGT", "ACGT")
    assert utils.get_indel_contexts("chr1", 8, 2, tb) == ("GTAC", "GTAC")
    for pos in (0, 1, 9, 10):
        with pytest.raises(utils.BadContextError):
            utils.get_indel_contexts("chr1", pos, 2, tb)


def test_get_indel_contexts_rejects_n_unknown_chrom_and_zero_radius(open_genome):
    tb = open_genome({"chr1": "ACGNACGT"})
    with pytest.raises(utils.BadContextError):
        utils.get_indel_contexts("chr1", 3, 2, tb)
    with pytest.raises(utils.BadContextError):
        utils.get_indel_contexts("chrZ", 3, 2, tb)
    with pytest.raises(ValueError, match="radius"):
        utils.get_indel_contexts("chr1", 3, 0, tb)


def test_get_possible_indel_pos_unique_context(open_genome):
    tb = open_genome({"chr1": "ACGTTGCA"})
    # Deleting the T at position 4 (1-based) is ambiguous with deleting the T at position 5.
    assert utils.get_possible_indel_pos("chr1", 3, "GT", "G", tb) == [(3, "T"), (4, "T")]
    # Inserting an A after the G at position 3 is not ambiguous.
    assert utils.get_possible_indel_pos("chr1", 3, "G", "GA", tb) == [(3, "A")]


def test_get_possible_indel_pos_repeat_longer_than_buffer(open_genome):
    tb = open_genome({"chr1": "C" + "A" * 120 + "GTGT"})
    positions = utils.get_possible_indel_pos("chr1", 1, "CA", "C", tb)
    assert len(positions) == 120
    assert positions[0] == (1, "A")
    assert positions[-1] == (120, "A")


def test_get_possible_indel_pos_repeat_at_chromosome_end(open_genome):
    tb = open_genome({"chr1": "CCCCGTAAAAAAAA"})
    assert utils.get_possible_indel_pos("chr1", 6, "TA", "T", tb) == [(i, "A") for i in range(6, 14)]
    assert utils.get_possible_indel_pos("chr1", 6, "T", "TA", tb) == [(i, "A") for i in range(6, 15)]
    # Insertion after the last base of the chromosome.
    assert utils.get_possible_indel_pos("chr1", 14, "A", "AC", tb) == [(14, "C")]


def test_get_possible_indel_pos_reference_mismatch(open_genome, capsys):
    tb = open_genome({"chr1": "ACGTTGCA"})
    assert utils.get_possible_indel_pos("chr1", 3, "GCC", "G", tb) is None
    assert "Reference does not match" in capsys.readouterr().err


@pytest.mark.parametrize(("ref", "alt"), [("AC", "AT"), ("A", "G"), ("G", "TAC"), ("GAC", "TA")])
def test_get_possible_indel_pos_rejects_non_indels(open_genome, ref, alt):
    tb = open_genome({"chr1": "ACGTTGCA"})
    with pytest.raises(ValueError, match="indel"):
        utils.get_possible_indel_pos("chr1", 3, ref, alt, tb)


def test_possible_kmers():
    assert len(list(utils.possible_kmers(2))) == 16
    assert len(list(utils.possible_kmers(2, "both"))) == 16
    middle = list(utils.possible_kmers(3, "middle", focal=1))
    assert len(middle) == 32
    assert all(kmer[1] in "AC" for kmer in middle)
    lexicographic = list(utils.possible_kmers(2, "lexicographic"))
    assert len(lexicographic) == 10  # 6 non-palindromic pairs + 4 palindromes
    assert all(kmer <= utils.reverse_complement(kmer) for kmer in lexicographic)
    assert lexicographic == sorted(lexicographic)
