"""Tests for the `readers` module."""

import io

import pytest

from kmer_counter.readers import (
    AllAutoReader,
    BedGraphReader,
    BedReader,
    InputFormatError,
    PosReader,
    RegionFilter,
    read_bed_intervals,
    read_bedgraph_intervals,
    read_variants,
)


def bed(text):
    return list(read_bed_intervals(io.StringIO(text)))


def test_bed_ignores_headers_and_blank_lines():
    text = "browser position chr1\ntrack name=test\n#chrom start end\n\nchr1\t0\t3\tname\nchr2 5 7\n"
    assert bed(text) == [("chr1", 0, 3), ("chr2", 5, 7)]


def test_bed_reader_yields_every_position():
    assert list(BedReader(io.StringIO("chr1 2 4\nchr2 0 1\n"))) == [("chr1", 2, 1), ("chr1", 3, 1), ("chr2", 0, 1)]


def test_bed_allows_adjacent_intervals_and_same_coordinates_on_other_chromosomes():
    assert bed("chr1 0 5\nchr1 5 10\nchr2 0 5\n") == [("chr1", 0, 5), ("chr1", 5, 10), ("chr2", 0, 5)]


def test_bed_allows_any_chromosome_order():
    assert bed("chr2 0 5\nchr10 3 4\nchr1 0 5\nchr1 10 20\n") == [
        ("chr2", 0, 5),
        ("chr10", 3, 4),
        ("chr1", 0, 5),
        ("chr1", 10, 20),
    ]


@pytest.mark.parametrize(
    "text",
    [
        "chr1 0 10\nchr1 9 20\n",  # partial overlap
        "chr1 0 100\nchr1 10 20\n",  # contained
        "chr1 0 10\nchr1 0 10\n",  # duplicated
    ],
)
def test_bed_rejects_overlapping_intervals(text):
    with pytest.raises(InputFormatError, match="overlap"):
        bed(text)


def test_bed_overlap_error_names_the_lines():
    with pytest.raises(
        InputFormatError,
        match=r"chr1 0 10 \(line 2\) and chr1 5 20 \(line 3\) overlap.*bedtools merge",
    ):
        bed("track name=test\nchr1 0 10\nchr1 5 20\n")


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("chr1 10 20\nchr1 0 5\n", "line 2: the intervals on chr1 are not sorted by start"),
        ("chr1 0 5\nchr2 0 5\nchr1 10 20\n", "line 3: the intervals on chr1 are not all together"),
    ],
)
def test_bed_rejects_unsorted_files(text, message):
    with pytest.raises(InputFormatError, match=message):
        bed(text)


def test_bed_is_read_lazily():
    # Intervals before an error are yielded before the error is raised, so nothing is held in memory.
    intervals = read_bed_intervals(io.StringIO("chr1 0 5\nchr1 3 8\n"))
    assert next(intervals) == ("chr1", 0, 5)
    with pytest.raises(InputFormatError, match="overlap"):
        next(intervals)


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


def bedgraph(text):
    return list(read_bedgraph_intervals(io.StringIO(text)))


def test_bedgraph_parses_values_and_ignores_headers():
    text = "track type=bedGraph\n#comment\n\nchr1 0 5 3\nchr1 5 5 7\nchr1 5 9 0\nchr1 12 15 2.0\nchr2 0 3 1 extra\n"
    assert bedgraph(text) == [
        ("chr1", 0, 5, 3),
        ("chr1", 5, 5, 7),
        ("chr1", 5, 9, 0),
        ("chr1", 12, 15, 2),
        ("chr2", 0, 3, 1),
    ]


def test_bedgraph_reader_weights_positions_and_skips_zeros():
    reader = BedGraphReader(io.StringIO("chr1 0 2 3\nchr1 2 4 0\nchr1 4 5 1\n"))
    assert list(reader) == [("chr1", 0, 3), ("chr1", 1, 3), ("chr1", 4, 1)]


@pytest.mark.parametrize("value", ["2.5", "-1", "-1.0", "x", "nan", "inf", "1e400"])
def test_bedgraph_rejects_values_that_are_not_non_negative_integers(value):
    with pytest.raises(InputFormatError, match="line 1: the value must be a non-negative integer"):
        bedgraph(f"chr1 0 5 {value}\n")


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("chr1 0 5\n", "4 columns"),
        ("chr1 5 3 1\n", "invalid interval"),
        ("chr1 0 10 1\nchr1 5 20 1\n", r"chr1 0 10 \(line 1\) and chr1 5 20 \(line 2\) overlap"),
        ("chr1 0 10 1\nchr1 0 10 1\n", "overlap"),
        ("chr1 10 20 1\nchr1 0 5 1\n", "not sorted"),
        ("chr1 0 5 1\nchr2 0 5 1\nchr1 10 20 1\n", "not all together"),
    ],
)
def test_bedgraph_rejects_malformed_unsorted_and_overlapping_files(text, message):
    with pytest.raises(InputFormatError, match=message):
        bedgraph(text)


def region_filter(text, *, bedgraph=False):
    f = io.StringIO(text)
    return RegionFilter.from_bedgraph(f, "regions") if bedgraph else RegionFilter.from_bed(f, "regions")


def test_region_filter_streams_sorted_variants():
    regions = region_filter("chr1 2 4\nchr1 10 11\nchr3 0 5\n")
    queries = [
        ("chr1", 0),
        ("chr1", 2),
        ("chr1", 3),
        ("chr1", 3),
        ("chr1", 4),
        ("chr1", 10),
        ("chr1", 11),
        ("chr2", 1),
        ("chr3", 4),
        ("chr3", 5),
        ("chr4", 0),
    ]
    inside = [regions.contains(chrom, pos) for chrom, pos in queries]
    assert inside == [False, True, True, True, False, True, False, False, True, False, False]
    assert (regions.n_inside, regions.n_outside) == (5, 6)


def test_region_filter_bedgraph_value_zero_is_outside():
    regions = region_filter("chr1 0 2 3\nchr1 2 4 0\nchr1 4 6 1\n", bedgraph=True)
    assert [regions.contains("chr1", pos) for pos in range(7)] == [True, True, False, False, True, True, False]


def test_region_filter_byte_order_of_chromosomes():
    # "chr10" sorts before "chr2" in byte order.
    regions = region_filter("chr10 0 5\nchr2 0 5\n")
    assert regions.contains("chr10", 1)
    assert regions.contains("chr2", 1)


@pytest.mark.parametrize(
    ("queries", "message"),
    [
        ([("chr1", 5), ("chr1", 3)], "position 4 comes after position 6"),
        ([("chr2", 5), ("chr10", 3)], "chr10 comes after chr2"),
    ],
)
def test_region_filter_rejects_unsorted_variants(queries, message):
    regions = region_filter("chr1 0 10\nchr2 0 10\n")
    first, second = queries
    regions.contains(*first)
    with pytest.raises(InputFormatError, match=message):
        regions.contains(*second)


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("chr2 0 5\nchr10 0 5\n", "chr2 comes before chr10"),
        ("chr1 0 5\nchr1 3 8\n", "overlap"),
        ("chr1 5 3\n", "invalid interval"),
    ],
)
def test_region_filter_errors_name_the_region_file(text, message):
    regions = region_filter(text)
    with pytest.raises(InputFormatError, match=message) as error:
        regions.finish()
    assert error.value.source == "regions"


def test_region_filter_finish_checks_the_rest_of_the_file():
    regions = region_filter("chr1 0 5\nchr2 0 5\nchr10 0 5\n")
    assert regions.contains("chr1", 1)
    with pytest.raises(InputFormatError, match="chr2 comes before chr10"):
        regions.finish()
    assert region_filter("").finish() is None
