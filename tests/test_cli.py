"""Tests for the `cli` module."""

import gzip
import io
from collections import Counter
from pathlib import Path

import pytest

from kmer_counter import cli
from kmer_counter.utils import reverse_complement
from tests import DATA_DIR, TEST_2BIT, TEST_2BIT_LAST_BASES, TEST_2BIT_LAST_CHROM

POS_FILE = str(DATA_DIR / "pos_test.txt")
BED_FILE = str(DATA_DIR / "bg_test.bed")


def parse_output(out):
    """Parse `kmer count` lines into a dict, checking that they are sorted."""
    lines = out.splitlines()
    kmers = [line.split(" ")[0] for line in lines]
    assert kmers == sorted(kmers)
    return {kmer: float(count) for kmer, count in (line.split(" ") for line in lines)}


def run(capsys, args):
    """Run the CLI and return (exit code, stdout, stderr)."""
    try:
        code = cli.main(args)
    except SystemExit as exit_:
        code = exit_.code
    captured = capsys.readouterr()
    return code, captured.out, captured.err


def test_no_command_is_an_error(capsys):
    code, _, err = run(capsys, [])
    assert code == 2
    assert "a command is required" in err


def test_show_help(capsys):
    """
    Show help.

    Arguments:
        capsys: Pytest fixture to capture output.
    """
    with pytest.raises(SystemExit):
        cli.main(["-h"])
    captured = capsys.readouterr()
    assert "kmer_counter" in captured.out


def test_version(capsys):
    code, out, _ = run(capsys, ["-V"])
    assert code == 0
    assert out.startswith("version:")


def test_snv(capsys):
    res = {
        "GAT": 1,
        "CCC": 1,
        "CAA": 1,
        "TCC": 1,
        "AAA": 1,
        "GCG": 2,
        "CCA": 2,
        "GCA": 1,
        "ACC": 2,
        "CCG": 1,
    }
    code, out, _ = run(capsys, ["snv", TEST_2BIT, POS_FILE, "-r1"])
    assert code == 0
    assert parse_output(out) == res


# 3-mer counts in tests/data/bg_test.bed, counted independently by slicing the sequence of the intervals.
BACKGROUND_COUNTS = {
    "AAA": 7, "AAC": 3, "AAG": 3, "AAT": 4, "ACA": 1, "ACC": 8, "ACG": 2, "ACT": 3,
    "CAA": 4, "CAC": 8, "CAG": 6, "CAT": 1, "CCA": 9, "CCC": 7, "CCG": 5, "CCT": 8,
    "GAA": 1, "GAC": 2, "GAG": 6, "GAT": 4, "GCA": 4, "GCC": 11, "GCG": 5, "GCT": 5,
    "TAA": 4, "TAC": 1, "TAG": 5, "TAT": 1, "TCA": 5, "TCC": 4, "TCT": 4,
}  # fmt: skip


def test_background(capsys):
    code, out, _ = run(capsys, ["background", TEST_2BIT, "--bed", BED_FILE, "-r1"])
    assert code == 0
    assert parse_output(out) == BACKGROUND_COUNTS


def test_background_bedgraph(capsys, tmp_path):
    bed_lines = (DATA_DIR / "bg_test.bed").read_text().splitlines()
    bedgraph = tmp_path / "weights.bedgraph"
    # The same intervals as bg_test.bed: with value 1 the counts are the same, with value 3 three times higher.
    for value, factor in [("1", 1), ("3", 3)]:
        bedgraph.write_text("track type=bedGraph\n" + "".join(f"{line} {value}\n" for line in bed_lines))
        code, out, _ = run(capsys, ["background", TEST_2BIT, "--bedgraph", str(bedgraph), "-r1"])
        assert code == 0
        assert parse_output(out) == {kmer: count * factor for kmer, count in BACKGROUND_COUNTS.items()}


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("chr1:1012200-1012400 10 20 1.5\n", "non-negative integer"),
        ("chr1:1012200-1012400 50 60 1\nchr1:1012200-1012400 10 20 1\n", "not sorted"),
    ],
)
def test_background_rejects_bad_bedgraph(capsys, tmp_path, text, message):
    bedgraph = tmp_path / "bad.bedgraph"
    bedgraph.write_text(text)
    code, out, err = run(capsys, ["background", TEST_2BIT, "--bedgraph", str(bedgraph), "-r1"])
    assert code == 1
    assert out == ""
    assert message in err


def test_background_to_end_of_last_sequence(capsys, tmp_path):
    # py2bit 1.0.2 fails to read the last bases of the last sequence in a 2bit file.
    bed = tmp_path / "end.bed"
    bed.write_text(f"{TEST_2BIT_LAST_CHROM} 91 100\n")
    code, out, err = run(capsys, ["background", TEST_2BIT, "--bed", str(bed), "-r1"])
    assert code == 0, err
    expected = Counter()
    for i in range(1, 9):  # positions 91-98; position 99 is the last base, so it has no 3-mer
        kmer = TEST_2BIT_LAST_BASES[i - 1 : i + 2]
        expected[kmer if kmer[1] in "AC" else reverse_complement(kmer)] += 1
    assert parse_output(out) == expected


def test_long_2bit_file_gives_the_same_counts(capsys, make_genome, tmp_path):
    seqs = {"ctg1": "ACGTTGCAAGGCTTANNNNACGTACGGT", "ctg2": "GATTACAGATTACA"}
    bed = tmp_path / "all.bed"
    bed.write_text("ctg1 0 28\nctg2 0 14\n")
    positions = tmp_path / "snvs.txt"
    positions.write_text("ctg1 5 T A\nctg2 14 A G\n")
    for args in (["background", "{genome}", "--bed", str(bed), "-r1"], ["snv", "{genome}", str(positions)]):
        outputs = []
        for long in (False, True):
            genome = make_genome(seqs, long=long)
            code, out, err = run(capsys, [genome if a == "{genome}" else a for a in args])
            assert code == 0, err
            outputs.append(out)
        assert outputs[0]
        assert outputs[0] == outputs[1]


def test_background_gzipped_bed_and_stdin(capsys, tmp_path, monkeypatch):
    _, expected, _ = run(capsys, ["background", TEST_2BIT, "--bed", BED_FILE, "-r1"])
    bed_text = (DATA_DIR / "bg_test.bed").read_text()
    gz_path = tmp_path / "regions.bed.gz"
    with gzip.open(gz_path, "wt", encoding="utf-8") as f:
        f.write(bed_text)
    assert run(capsys, ["background", TEST_2BIT, "--bed", str(gz_path), "-r1"])[1] == expected
    monkeypatch.setattr("sys.stdin", io.StringIO(bed_text))
    assert run(capsys, ["background", TEST_2BIT, "--bed", "-", "-r1"])[1] == expected


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("chr1:1012200-1012400 10 20\nchr1:1012200-1012400 15 30\n", "overlap"),
        ("chr1:1012200-1012400 50 60\nchr1:1012200-1012400 10 20\n", "not sorted"),
    ],
)
def test_background_rejects_overlapping_or_unsorted_bed(capsys, tmp_path, text, message):
    bed = tmp_path / "bad.bed"
    bed.write_text(text)
    code, out, err = run(capsys, ["background", TEST_2BIT, "--bed", str(bed), "-r1"])
    assert code == 1
    assert out == ""
    assert message in err


@pytest.mark.parametrize(
    "options",
    [
        ["--bed", BED_FILE],  # neither --radius nor --before_after
        ["--bed", BED_FILE, "-r1", "--before_after", "1", "1"],  # both
        ["-r1"],  # neither --bed nor --all_autosomes
        ["-r1", "--bed", BED_FILE, "--all_autosomes"],  # both
        ["-r1", "--bed", BED_FILE, "--bedgraph", BED_FILE],
        ["--bed", BED_FILE, "-r", "-1"],
        ["--bed", BED_FILE, "--before_after", "1", "-1"],
    ],
)
def test_background_usage_errors(capsys, options):
    assert run(capsys, ["background", TEST_2BIT, *options])[0] == 2


def test_missing_files_are_usage_errors(capsys, tmp_path):
    code, _, err = run(capsys, ["snv", str(tmp_path / "missing.2bit"), POS_FILE])
    assert code == 2
    assert "2bit file not found" in err
    code, _, err = run(capsys, ["snv", TEST_2BIT, str(tmp_path / "missing.txt")])
    assert code == 2
    assert "can't open" in err


def test_unreadable_2bit_and_bad_integer_are_usage_errors(capsys, tmp_path):
    bad = tmp_path / "bad.2bit"
    bad.write_text("not a 2bit file")
    code, _, err = run(capsys, ["snv", str(bad), POS_FILE])
    assert code == 2
    assert "can't read 2bit file" in err
    code, _, err = run(capsys, ["snv", TEST_2BIT, POS_FILE, "-r", "x"])
    assert code == 2
    assert "invalid integer" in err


def test_background_all_autosomes(capsys, make_genome):
    genome = make_genome({"chr1": "ACGTA", "chr2": "TTT", "chrX": "GGGGG"})
    code, out, _ = run(capsys, ["background", genome, "--all_autosomes", "--before_after", "0", "0"])
    assert code == 0
    assert parse_output(out) == {"A": 2, "C": 1, "G": 1, "T": 4}


def test_all_autosomes_without_autosomes_is_an_error(capsys, make_genome):
    genome = make_genome({"chrX": "ACGT"})
    code, _, err = run(capsys, ["background", genome, "--all_autosomes", "-r1"])
    assert code == 1
    assert "no autosomes" in err


def test_snv_rejects_vcf(capsys, tmp_path):
    vcf = tmp_path / "variants.vcf"
    vcf.write_text("#CHROM\tPOS\tID\tREF\tALT\nchr1:1012200-1012400\t28\t.\tG\tT\n")
    code, out, err = run(capsys, ["snv", TEST_2BIT, str(vcf)])
    assert code == 1
    assert out == ""
    assert "VCF" in err


def test_indel(capsys, tmp_path):
    variants = tmp_path / "indels.txt"
    variants.write_text("chr1:1012200-1012400 106 C CCT\n")
    code, out, _ = run(capsys, ["indel", TEST_2BIT, str(variants), "ins", "-r2"])
    assert code == 0
    # Three possible positions (see test_utils.test_indels), each k-mer and its reverse complement get 1/6.
    expected = dict.fromkeys(["ACCT", "CCTT", "CTTA", "AGGT", "AAGG", "TAAG"], 1 / 6)
    assert parse_output(out) == pytest.approx(expected)


def test_indel_sample_with_seed_is_reproducible(capsys, tmp_path):
    variants = tmp_path / "indels.txt"
    variants.write_text("chr1:1012200-1012400 106 C CCT\nchr1:40884100-40884200 43 TCG T\n" * 10)
    args = ["indel", TEST_2BIT, str(variants), "all", "-r2", "--sample", "--seed", "7"]
    first = run(capsys, args)
    assert first[0] == 0
    assert run(capsys, args) == first


def test_indel_radius_must_be_positive(capsys):
    assert run(capsys, ["indel", TEST_2BIT, POS_FILE, "ins", "-r0"])[0] == 2


@pytest.mark.parametrize(
    ("args", "n_kmers"),
    [
        (["snv", TEST_2BIT, POS_FILE, "-r1"], 32),  # A or C in the middle
        (["background", TEST_2BIT, "--bed", BED_FILE, "--before_after", "1", "0"], 16),
        (["background", TEST_2BIT, "--bed", BED_FILE, "-r1", "--reverse_complement_method", "lexicographic"], 32),
        (["indel", TEST_2BIT, POS_FILE, "ins", "-r1"], 16),
    ],
)
def test_include_zeros(capsys, args, n_kmers):
    _, without_zeros, _ = run(capsys, args)
    code, out, _ = run(capsys, [*args, "--include_zeros"])
    assert code == 0
    counts = parse_output(out)
    assert len(counts) == n_kmers
    assert {k: v for k, v in counts.items() if v} == parse_output(without_zeros)


def test_snv_region_filter(capsys, tmp_path):
    chrom = "chr1:1012200-1012400"
    bed = tmp_path / "regions.bed"
    bed.write_text(f"{chrom} 18 38\n{chrom} 100 187\n")  # 1-based positions 19-38 and 101-187
    variants = Path(POS_FILE).read_text().splitlines()
    in_bed = [v for v in variants if 18 < int(v.split()[1]) <= 38 or 100 < int(v.split()[1]) <= 187]
    inside = tmp_path / "inside.txt"
    inside.write_text("".join(f"{v}\n" for v in in_bed))
    assert 0 < len(in_bed) < len(variants)
    code, expected, _ = run(capsys, ["snv", TEST_2BIT, str(inside), "-r1"])
    assert code == 0
    code, out, err = run(capsys, ["snv", TEST_2BIT, POS_FILE, "-r1", "--bed", str(bed)])
    assert code == 0
    assert out == expected
    assert f"{len(in_bed)} variants inside and {len(variants) - len(in_bed)} outside" in err


def test_snv_region_filter_bedgraph_zero_means_outside(capsys, tmp_path):
    bedgraph = tmp_path / "regions.bedgraph"
    bedgraph.write_text("chr1:1012200-1012400 0 100 0\nchr1:1012200-1012400 100 200 7\n")
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1:1012200-1012400 100 200\n")
    code, expected, _ = run(capsys, ["snv", TEST_2BIT, POS_FILE, "-r1", "--bed", str(bed)])
    assert code == 0
    code, out, _ = run(capsys, ["snv", TEST_2BIT, POS_FILE, "-r1", "--bedgraph", str(bedgraph)])
    assert code == 0
    assert out == expected
    assert out != run(capsys, ["snv", TEST_2BIT, POS_FILE, "-r1"])[1]


def test_indel_region_filter_uses_the_anchor_base(capsys, tmp_path):
    variants = tmp_path / "indels.txt"
    variants.write_text("chr1:1012200-1012400 106 C CCT\n")
    args = ["indel", TEST_2BIT, str(variants), "ins", "-r2"]
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1:1012200-1012400 105 106\n")  # the anchor base, 1-based position 106
    assert run(capsys, [*args, "--bed", str(bed)])[1] == run(capsys, args)[1]
    bed.write_text("chr1:1012200-1012400 106 120\n")  # the bases after it
    code, out, err = run(capsys, [*args, "--bed", str(bed)])
    assert code == 0
    assert out == ""
    assert "0 variants inside and 1 outside" in err


@pytest.mark.parametrize(
    "case",
    [
        {"variants": "chr1 5 A T\nchr1 3 A T\n", "regions": "chr1 0 10\n", "bad": "variants", "error": "not sorted"},
        {"variants": "chr1 5 A T\n", "regions": "chr2 0 9\nchr10 0 9\n", "bad": "regions", "error": "byte order"},
    ],
)
def test_region_filter_sort_errors(capsys, make_genome, tmp_path, case):
    genome = make_genome({"chr1": "ACGTACGTAC" * 2, "chr2": "ACGTACGTAC", "chr10": "ACGTACGTAC"})
    (tmp_path / "variants").write_text(case["variants"])
    (tmp_path / "regions").write_text(case["regions"])
    code, out, err = run(capsys, ["snv", genome, str(tmp_path / "variants"), "--bed", str(tmp_path / "regions")])
    assert code == 1
    assert out == ""
    assert f"error: {tmp_path / case['bad']}: " in err
    assert case["error"] in err


def test_region_filter_and_variants_cannot_both_be_stdin(capsys):
    assert run(capsys, ["snv", TEST_2BIT, "-", "--bed", "-"])[0] == 2
