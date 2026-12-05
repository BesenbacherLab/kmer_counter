"""Readers that turn input files into `(chromosome, 0-based position, weight)` tuples."""

from __future__ import annotations

import re
from itertools import pairwise
from typing import TYPE_CHECKING, TextIO

from kmer_counter.utils import warn

if TYPE_CHECKING:
    from collections.abc import Iterable, Iterator

_AUTOSOME = re.compile(r"(chr)?(\d+)", flags=re.IGNORECASE)


class InputFormatError(ValueError):
    """Raised when an input file is malformed."""


def read_variants(f: Iterable[str]) -> Iterator[tuple[str, str, int, str, str]]:
    """Read variants from a positions file.

    The first four whitespace-separated columns must be chromosome, 1-based
    position, reference allele and alternative allele. Other columns, empty
    lines and lines starting with "#" are ignored. Alleles are uppercased.

    Args:
        f: Open text file (or any iterable of lines).

    Raises:
        InputFormatError: If a line is malformed or the file is a VCF file.

    Yields:
        `(line, chrom, pos, ref, alt)` tuples, where `line` is the input line
        without the trailing newline and `pos` is the 1-based position.
    """
    for line_number, line in enumerate(f, start=1):
        if line.startswith("#"):
            header = line[1:].split()
            if len(header) >= 5 and header[0].upper() == "CHROM" and header[2].upper() == "ID":  # noqa: PLR2004
                raise InputFormatError(
                    "this looks like a VCF file, whose third column is ID. The first four columns must be "
                    "chromosome, position, ref and alt. Extract them with: "
                    "bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' file.vcf.gz",
                )
            continue
        fields = line.split()
        if not fields:
            continue
        if len(fields) < 4:  # noqa: PLR2004
            raise InputFormatError(
                f"line {line_number}: expected at least 4 columns (chromosome, position, ref, alt), "
                f"found {len(fields)}",
            )
        chrom, pos, ref, alt = fields[:4]
        try:
            pos_int = int(pos)
        except ValueError:
            raise InputFormatError(f"line {line_number}: position must be an integer, found {pos!r}") from None
        yield line.rstrip("\r\n"), chrom, pos_int, ref.upper(), alt.upper()


def read_bed_intervals(f: Iterable[str]) -> list[tuple[str, int, int]]:
    """Read and validate the intervals in a BED file.

    Empty lines and lines starting with "#", "track" or "browser" are ignored.

    Args:
        f: Open text file (or any iterable of lines).

    Raises:
        InputFormatError: If a line is malformed or two intervals overlap.

    Returns:
        `(chrom, start, end)` tuples (0-based, half-open) in file order.
    """
    intervals = []
    line_numbers = []
    for line_number, line in enumerate(f, start=1):
        fields = line.split()
        if not fields or fields[0].startswith("#") or fields[0] in {"track", "browser"}:
            continue
        if len(fields) < 3:  # noqa: PLR2004
            raise InputFormatError(f"line {line_number}: expected at least 3 columns (chromosome, start, end)")
        chrom, start, end = fields[:3]
        try:
            start_int, end_int = int(start), int(end)
        except ValueError:
            raise InputFormatError(f"line {line_number}: start and end must be integers") from None
        if start_int < 0 or start_int > end_int:
            raise InputFormatError(f"line {line_number}: invalid interval {chrom} {start} {end}")
        intervals.append((chrom, start_int, end_int))
        line_numbers.append(line_number)

    # Two intervals overlap if one starts before the previous one (in sorted order) ends.
    order = sorted(range(len(intervals)), key=lambda i: intervals[i])
    for prev, cur in pairwise(order):
        prev_chrom, prev_start, prev_end = intervals[prev]
        chrom, start, end = intervals[cur]
        if chrom == prev_chrom and start < prev_end:
            raise InputFormatError(
                f"intervals {chrom} {prev_start} {prev_end} (line {line_numbers[prev]}) and "
                f"{chrom} {start} {end} (line {line_numbers[cur]}) overlap. "
                "Intervals must not overlap; merge them first, e.g. with bedtools merge.",
            )
    return intervals


class PosReader:
    """Read SNVs from a positions file and yield their 0-based positions.

    Non-SNVs, variants on chromosomes that are not in the 2bit file, positions
    outside the chromosome and variants whose reference allele doesn't match the
    2bit file are skipped with a warning.
    """

    def __init__(self, f: TextIO, tb: object) -> None:
        """Create the reader.

        Args:
            f: Open positions file (see `read_variants`).
            tb: py2bit TwoBit object.
        """
        self.f = f
        self.tb = tb

    def __iter__(self) -> Iterator[tuple[str, int, int]]:
        chroms = self.tb.chroms()
        unknown_chroms = set()
        for line, chrom, pos, ref, alt in read_variants(self.f):
            if len(ref) != 1 or len(alt) != 1:
                warn("Non-SNV variant ignored:", line)
                continue
            if chrom not in chroms:
                if chrom not in unknown_chroms:
                    warn(f"Chromosome {chrom} is not in the 2bit file. Variants on it are ignored.")
                    unknown_chroms.add(chrom)
                continue
            if not 1 <= pos <= chroms[chrom]:
                warn("Position outside the chromosome ignored:", line)
                continue
            genome_ref = self.tb.sequence(chrom, pos - 1, pos)
            if ref != genome_ref:
                warn("Reference allele doesn't match 2bit file:", line, "ref:", genome_ref)
                continue
            yield chrom, pos - 1, 1


class BedReader:
    """Yield every position in the intervals of a BED file.

    The intervals are read and validated (see `read_bed_intervals`) before the
    first position is yielded, so an overlap is reported before any counting.
    """

    def __init__(self, f: TextIO) -> None:
        """Create the reader.

        Args:
            f: Open BED file.
        """
        self.f = f

    def __iter__(self) -> Iterator[tuple[str, int, int]]:
        for chrom, start, end in read_bed_intervals(self.f):
            for pos in range(start, end):
                yield chrom, pos, 1


class AllAutoReader:
    """Yield every position on the autosomes of a genome.

    Autosomes are the chromosomes whose name is a number, optionally prefixed
    by "chr" (for example 1, 2, ... or chr1, chr2, ...).
    """

    def __init__(self, tb: object) -> None:
        """Create the reader.

        Args:
            tb: py2bit TwoBit object.

        Raises:
            InputFormatError: If the genome has no chromosomes with numeric names.
        """
        self.tb = tb
        matches = [_AUTOSOME.fullmatch(chrom) for chrom in tb.chroms()]
        autosomes = sorted((int(m.group(2)), m.group(0)) for m in matches if m)
        if not autosomes:
            raise InputFormatError(
                "found no autosomes in the 2bit file (expected chromosomes named 1, 2, ... or chr1, chr2, ...)",
            )
        self.autosomes = [chrom for _, chrom in autosomes]

    def __iter__(self) -> Iterator[tuple[str, int, int]]:
        chroms = self.tb.chroms()
        for chrom in self.autosomes:
            for pos in range(chroms[chrom]):
                yield chrom, pos, 1
