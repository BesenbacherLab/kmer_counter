"""Tests for the `counters` module."""

import io
import random
from collections import Counter

import pytest

from kmer_counter.counters import count_indels, count_non_indels
from kmer_counter.readers import BedGraphReader, BedReader
from kmer_counter.utils import reverse_complement

# chr1: a CA repeat after the G at position 5 (1-based), so insertions and deletions of AC are ambiguous.
REPEAT_GENOME = {"chr1": "TTTTGACACACAGTTTTTCCCCGGGGATCGATCGTTAGC"}


def naive_count(seqs, intervals, before, after, method):
    """Count k-mers by slicing the sequences directly."""
    counts = Counter()
    for chrom, start, end in intervals:
        seq = seqs[chrom]
        for pos in range(start, end):
            if pos - before < 0 or pos + after + 1 > len(seq):
                continue
            kmer = seq[pos - before : pos + after + 1]
            if "N" in kmer:
                continue
            if method == "middle" and kmer[before] in "GT":
                kmer = reverse_complement(kmer)
            elif method == "lexicographic":
                kmer = min(kmer, reverse_complement(kmer))
            elif method == "both":
                counts[reverse_complement(kmer)] += 1
            counts[kmer] += 1
    return dict(counts)


@pytest.mark.parametrize("method", ["none", "middle", "lexicographic", "both"])
@pytest.mark.parametrize(("before", "after"), [(0, 0), (1, 1), (2, 1), (0, 3)])
def test_count_non_indels_matches_naive_count(open_genome, method, before, after):
    rng = random.Random(f"{method}{before}{after}")  # noqa: S311
    seqs = {f"chr{i}": "".join(rng.choice("ACGTN" if i == 2 else "ACGT") for _ in range(60)) for i in (1, 2)}
    tb = open_genome(seqs)
    # Whole chromosomes, so the chromosome ends are included.
    intervals = [("chr1", 0, 60), ("chr2", 0, 30), ("chr2", 30, 60)]
    reader = BedReader(io.StringIO("".join(f"{c} {s} {e}\n" for c, s, e in intervals)))
    result = count_non_indels(tb, reader, before, after, method)
    assert result == naive_count(seqs, intervals, before, after, method)
    assert all(len(kmer) == before + after + 1 for kmer in result)


@pytest.mark.parametrize("method", ["none", "middle", "lexicographic", "both"])
def test_count_non_indels_with_bedgraph_weights_matches_naive_count(open_genome, method):
    rng = random.Random(method)  # noqa: S311
    seqs = {f"chr{i}": "".join(rng.choice("ACGTN" if i == 2 else "ACGT") for _ in range(60)) for i in (1, 2)}
    tb = open_genome(seqs)
    intervals = [("chr1", 0, 7, 3), ("chr1", 7, 20, 0), ("chr1", 25, 60, 2), ("chr2", 0, 60, 5)]
    reader = BedGraphReader(io.StringIO("".join(f"{c} {s} {e} {v}\n" for c, s, e, v in intervals)))
    expected = Counter()
    for chrom, start, end, value in intervals:
        for kmer, count in naive_count(seqs, [(chrom, start, end)], 1, 1, method).items():
            expected[kmer] += count * value
    assert count_non_indels(tb, reader, 1, 1, method) == {k: v for k, v in expected.items() if v}


def test_count_non_indels_warns_once_per_unknown_chromosome(open_genome, capsys):
    tb = open_genome({"chr1": "ACGTACGT"})
    reader = BedReader(io.StringIO("chrZ 0 5\nchr1 1 3\n"))
    assert count_non_indels(tb, reader, 1, 1, "none") == {"ACG": 1, "CGT": 1}
    assert capsys.readouterr().err.count("Chromosome chrZ is not in the 2bit file") == 1


def test_count_non_indels_rejects_bad_arguments(open_genome):
    tb = open_genome({"chr1": "ACGT"})
    with pytest.raises(ValueError, match="reverse complement method"):
        count_non_indels(tb, [], 1, 1, "middel")
    with pytest.raises(ValueError, match="negative"):
        count_non_indels(tb, [], -1, 1, "none")


def test_count_indels_insertion(open_genome):
    tb = open_genome(REPEAT_GENOME)
    result = count_indels(io.StringIO("chr1 5 G GAC\n"), tb, "ins", 1, sample_breakpoints=False)
    # 8 possible positions, 2 k-mers (forward and reverse complement) per position.
    assert sum(result.values()) == pytest.approx(1.0)
    assert result == pytest.approx(
        {
            "GA": 1 / 16,
            "TC": 1 / 16,
            "AC": 3 / 16,
            "GT": 3 / 16,
            "CA": 3 / 16,
            "TG": 3 / 16,
            "AG": 1 / 16,
            "CT": 1 / 16,
        },
    )


def test_count_indels_skips_headers_blank_lines_and_non_indels(open_genome, capsys):
    tb = open_genome(REPEAT_GENOME)
    plain = count_indels(io.StringIO("chr1 5 G GAC\n"), tb, "all", 2, sample_breakpoints=False)
    text = "##some header\n#chrom pos ref alt\n\nchr1 5 G GAC\nchr1 6 A G\nchr1 6 AC AT\n"
    assert count_indels(io.StringIO(text), tb, "all", 2, sample_breakpoints=False) == pytest.approx(plain)
    err = capsys.readouterr().err
    assert "Non-indel variant ignored: chr1 6 A G" in err
    assert "Non-indel variant ignored: chr1 6 AC AT" in err


def test_count_indels_trims_shared_suffix(open_genome):
    tb = open_genome(REPEAT_GENOME)
    trimmed = count_indels(io.StringIO("chr1 5 GAC G\n"), tb, "del", 2, sample_breakpoints=False)
    untrimmed = count_indels(io.StringIO("chr1 5 GACA GA\n"), tb, "del", 2, sample_breakpoints=False)
    assert untrimmed == pytest.approx(trimmed)
    trimmed = count_indels(io.StringIO("chr1 5 G GAC\n"), tb, "ins", 2, sample_breakpoints=False)
    untrimmed = count_indels(io.StringIO("chr1 5 GA GACA\n"), tb, "ins", 2, sample_breakpoints=False)
    assert untrimmed == pytest.approx(trimmed)


def test_count_indels_skips_reference_mismatches_and_unknown_chromosomes(open_genome, capsys):
    tb = open_genome(REPEAT_GENOME)
    text = "chr1 5 T TAC\nchr1 5 GTT G\nchrZ 5 G GAC\nchrZ 6 G GAC\nchr1 40 C CA\n"
    assert count_indels(io.StringIO(text), tb, "all", 1, sample_breakpoints=False) == {}
    err = capsys.readouterr().err
    assert "Reference allele doesn't match 2bit file: chr1 5 T TAC ref: G" in err
    assert "Reference allele doesn't match 2bit file: chr1 5 GTT G ref: GAC" in err
    assert err.count("Chromosome chrZ is not in the 2bit file") == 1
    assert "Position outside the chromosome ignored: chr1 40 C CA" in err


def test_count_indels_skips_complex_variants(open_genome, capsys):
    tb = open_genome(REPEAT_GENOME)
    text = "chr1 5 GAC TA\nchr1 5 GACA GT\nchr1 5 GA GTCT\nchr1 5 G TAC\n"
    assert count_indels(io.StringIO(text), tb, "all", 1, sample_breakpoints=False) == {}
    assert capsys.readouterr().err.count("Complex variant ignored") == 4


def test_count_indels_deletion_at_chromosome_end_is_not_partially_counted(open_genome):
    # The start breakpoint context fits, the end breakpoint context extends beyond the chromosome.
    tb = open_genome({"chr1": "ACGTACGTAG"})
    assert count_indels(io.StringIO("chr1 8 TAG T\n"), tb, "del", 2, sample_breakpoints=False) == {}


def test_count_indels_sampling_is_reproducible_with_seed(open_genome):
    tb = open_genome(REPEAT_GENOME)
    text = "chr1 5 G GAC\nchr1 5 GAC G\n" * 5

    def run(seed):
        return dict(count_indels(io.StringIO(text), tb, "all", 2, sample_breakpoints=True, rng=random.Random(seed)))  # noqa: S311

    assert run(42) == run(42)
    assert all(isinstance(count, int) for count in run(42).values())


def test_count_indels_rejects_bad_arguments(open_genome):
    tb = open_genome(REPEAT_GENOME)
    with pytest.raises(ValueError, match="breakpoint type"):
        count_indels(io.StringIO(""), tb, "insertion", 1)
    with pytest.raises(ValueError, match="radius"):
        count_indels(io.StringIO(""), tb, "ins", 0)
