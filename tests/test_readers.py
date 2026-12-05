"""Tests for the `readers` module."""

import io

import pytest

from kmer_counter.readers import (
    AllAutoReader,
    BedReader,
    InputFormatError,
    PosReader,
    read_bed_intervals,
    read_variants,
)


def bed(text):
    return read_bed_intervals(io.StringIO(text))


def test_bed_ignores_headers_and_blank_lines():
    text = "browser position chr1\ntrack name=test\n#chrom start end\n\nchr1\t0\t3\tname\nchr2 5 7\n"
    assert bed(text) == [("chr1", 0, 3), ("chr2", 5, 7)]


def test_bed_reader_yields_every_position():
    assert list(BedReader(io.StringIO("chr1 2 4\nchr2 0 1\n"))) == [("chr1", 2, 1), ("chr1", 3, 1), ("chr2", 0, 1)]


def test_bed_allows_adjacent_intervals_and_same_coordinates_on_other_chromosomes():
    assert bed("chr1 0 5\nchr1 5 10\nchr2 0 5\n") == [("chr1", 0, 5), ("chr1", 5, 10), ("chr2", 0, 5)]


def test_bed_keeps_file_order():
    assert bed("chr2 0 5\nchr1 10 20\nchr1 0 5\n") == [("chr2", 0, 5), ("chr1", 10, 20), ("chr1", 0, 5)]


@pytest.mark.parametrize(
    "text",
    [
        "chr1 0 10\nchr1 9 20\n",  # sorted
        "chr1 50 60\nchr2 0 100\nchr1 0 51\n",  # unsorted
        "chr1 0 100\nchr1 10 20\n",  # contained
        "chr1 0 10\nchr1 0 10\n",  # duplicated
    ],
)
def test_bed_rejects_overlapping_intervals(text):
    with pytest.raises(InputFormatError, match="overlap"):
        bed(text)


def test_bed_overlap_error_names_the_lines():
    with pytest.raises(InputFormatError, match=r"chr1 0 10 \(line 1\) and chr1 5 20 \(line 3\)"):
        bed("chr1 0 10\nchr2 0 10\nchr1 5 20\n")


@pytest.mark.parametrize("text", ["chr1 5 3\n", "chr1 -1 3\n", "chr1 a 3\n", "chr1 3\n"])
def test_bed_rejects_malformed_lines(text):
    with pytest.raises(InputFormatError, match="line 1"):
        bed(text)


def test_read_variants_skips_comments_and_blank_lines_and_uppercases():
    text = "##header\n#chrom pos ref alt\n\nchr1 5 a gt extra columns\n"
    assert list(read_variants(io.StringIO(text))) == [("chr1 5 a gt extra columns", "chr1", 5, "A", "GT")]


def test_read_variants_rejects_vcf():
    vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t5\t.\tA\tG\t.\t.\t.\n"
    with pytest.raises(InputFormatError, match="VCF"):
        list(read_variants(io.StringIO(vcf)))


@pytest.mark.parametrize(("text", "message"), [("chr1 5 A\n", "4 columns"), ("chr1 five A G\n", "integer")])
def test_read_variants_rejects_malformed_lines(text, message):
    with pytest.raises(InputFormatError, match=message):
        list(read_variants(io.StringIO(text)))


def test_pos_reader(open_genome, capsys):
    tb = open_genome({"chr1": "ACGTACGTAC"})
    text = (
        "chr1 1 A T\n"  # first base
        "chr1 6 c g\n"  # lowercase alleles
        "chr1 10 C A\n"  # last base
        "chr1 3 A T\n"  # reference mismatch
        "chr1 3 GT G\n"  # not an SNV
        "chr1 11 A T\n"  # outside the chromosome
        "chrZ 1 A T\n"  # unknown chromosome, warned once
        "chrZ 2 A T\n"
    )
    assert list(PosReader(io.StringIO(text), tb)) == [("chr1", 0, 1), ("chr1", 5, 1), ("chr1", 9, 1)]
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "Reference allele doesn't match 2bit file: chr1 3 A T ref: G" in captured.err
    assert "Non-SNV variant ignored: chr1 3 GT G" in captured.err
    assert "Position outside the chromosome ignored: chr1 11 A T" in captured.err
    assert captured.err.count("Chromosome chrZ is not in the 2bit file") == 1


def test_all_auto_reader_finds_numbered_chromosomes(open_genome):
    tb = open_genome({"chr10": "A", "chrX": "C", "chr2": "G", "chr1_random": "T", "chr1": "A", "chrM": "C"})
    assert AllAutoReader(tb).autosomes == ["chr1", "chr2", "chr10"]


def test_all_auto_reader_without_chr_prefix(open_genome):
    tb = open_genome({"2": "AC", "1": "G", "X": "T", "MT": "A"})
    reader = AllAutoReader(tb)
    assert reader.autosomes == ["1", "2"]
    assert list(reader) == [("1", 0, 1), ("2", 0, 1), ("2", 1, 1)]


def test_all_auto_reader_without_autosomes(open_genome):
    tb = open_genome({"chrX": "ACGT"})
    with pytest.raises(InputFormatError, match="no autosomes"):
        AllAutoReader(tb)
