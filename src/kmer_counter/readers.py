"""Readers that turn input files into `(chromosome, 0-based position, weight)` tuples."""

from __future__ import annotations

import re
from typing import TYPE_CHECKING, TextIO

from kmer_counter.utils import warn

if TYPE_CHECKING:
    from collections.abc import Iterable, Iterator

_AUTOSOME = re.compile(r"(chr)?(\d+)", flags=re.IGNORECASE)


class InputFormatError(ValueError):
    """Raised when an input file is malformed.

    `source` is the name of the file, when it differs from the one being read
    by the command (as for the region file of `RegionFilter`).
    """

    source: str | None = None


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


def _read_interval_lines(
    f: Iterable[str],
    columns: list[str],
) -> Iterator[tuple[int, str, int, int, list[str]]]:
    """Parse the lines of a BED-like file.

    Empty lines and lines starting with "#", "track" or "browser" are ignored.

    Args:
        f: Open text file (or any iterable of lines).
        columns: Names of the required columns, starting with chromosome, start and end.

    Raises:
        InputFormatError: If a line has too few columns or an invalid interval.

    Yields:
        `(line_number, chrom, start, end, fields)` tuples.
    """
    for line_number, line in enumerate(f, start=1):
        fields = line.split()
        if not fields or fields[0].startswith("#") or fields[0] in {"track", "browser"}:
            continue
        if len(fields) < len(columns):
            raise InputFormatError(
                f"line {line_number}: expected at least {len(columns)} columns ({', '.join(columns)})",
            )
        chrom, start, end = fields[:3]
        try:
            start_int, end_int = int(start), int(end)
        except ValueError:
            raise InputFormatError(f"line {line_number}: start and end must be integers") from None
        if start_int < 0 or start_int > end_int:
            raise InputFormatError(f"line {line_number}: invalid interval {chrom} {start} {end}")
        yield line_number, chrom, start_int, end_int, fields


def _parse_count(value: str, line_number: int) -> int:
    """Parse a non-negative integer bedGraph value (integral decimals like "3.0" are accepted)."""
    error = InputFormatError(f"line {line_number}: the value must be a non-negative integer, found {value!r}")
    try:
        number = int(value)
    except ValueError:
        try:
            as_float = float(value)
        except ValueError:
            raise error from None
        if not as_float.is_integer():
            raise error from None
        number = int(as_float)
    if number < 0:
        raise error
    return number


def _check_sorted_without_overlaps(
    lines: Iterable[tuple[int, str, int, int, list[str]]],
    file_type: str,
    overlap_hint: str = "",
) -> Iterator[tuple[int, str, int, int, list[str]]]:
    """Check, while streaming, that intervals are sorted and don't overlap.

    Sorted means that all intervals on a chromosome are together and ordered by
    start (as `sort -k1,1 -k2,2n` does). The order of the chromosomes doesn't
    matter. Only the previous interval is kept in memory.

    Args:
        lines: Parsed lines from `_read_interval_lines`.
        file_type: File type used in error messages, e.g. "BED".
        overlap_hint: Advice added to the error message when two intervals overlap.

    Raises:
        InputFormatError: If the intervals are not sorted or two intervals overlap.

    Yields:
        The parsed lines, unchanged.
    """
    sort_hint = f"The {file_type} file must be sorted, e.g. with: sort -k1,1 -k2,2n"
    finished_chroms = set()
    current_chrom = None
    prev_start = prev_end = prev_line = 0
    for line in lines:
        line_number, chrom, start, end, _ = line
        if chrom != current_chrom:
            if chrom in finished_chroms:
                raise InputFormatError(
                    f"line {line_number}: the intervals on {chrom} are not all together. {sort_hint}",
                )
            if current_chrom is not None:
                finished_chroms.add(current_chrom)
            current_chrom = chrom
        elif start < prev_start:
            raise InputFormatError(f"line {line_number}: the intervals on {chrom} are not sorted by start. {sort_hint}")
        elif start < prev_end:
            raise InputFormatError(
                f"intervals {chrom} {prev_start} {prev_end} (line {prev_line}) and "
                f"{chrom} {start} {end} (line {line_number}) overlap. Intervals must not overlap{overlap_hint}.",
            )
        prev_start, prev_end, prev_line = start, end, line_number
        yield line


def read_bed_intervals(f: Iterable[str]) -> Iterator[tuple[str, int, int]]:
    """Read and validate the intervals in a BED file, line by line.

    Empty lines and lines starting with "#", "track" or "browser" are ignored.
    The file must be sorted: all intervals on a chromosome together and ordered
    by start (as `sort -k1,1 -k2,2n` does). Errors are raised when the offending
    line is reached.

    Args:
        f: Open text file (or any iterable of lines).

    Raises:
        InputFormatError: If a line is malformed, the file is not sorted or two
            intervals overlap.

    Yields:
        `(chrom, start, end)` tuples (0-based, half-open) in file order.
    """
    lines = _read_interval_lines(f, ["chromosome", "start", "end"])
    for _, chrom, start, end, _ in _check_sorted_without_overlaps(
        lines,
        "BED",
        "; merge them first, e.g. with bedtools merge",
    ):
        yield chrom, start, end


def read_bedgraph_intervals(f: Iterable[str]) -> Iterator[tuple[str, int, int, int]]:
    """Read and validate the intervals in a bedGraph file with integer values, line by line.

    The columns are chromosome, start, end (0-based, half-open) and value.
    Empty lines and lines starting with "#", "track" or "browser" are ignored.
    The file must be sorted: all intervals on a chromosome together and ordered
    by start (as `sort -k1,1 -k2,2n` does). Errors are raised when the offending
    line is reached.

    Args:
        f: Open text file (or any iterable of lines).

    Raises:
        InputFormatError: If a line is malformed, a value is not a non-negative
            integer, the file is not sorted or two intervals overlap.

    Yields:
        `(chrom, start, end, value)` tuples in file order.
    """
    lines = _read_interval_lines(f, ["chromosome", "start", "end", "value"])
    for line_number, chrom, start, end, fields in _check_sorted_without_overlaps(lines, "bedGraph"):
        yield chrom, start, end, _parse_count(fields[3], line_number)


_SORT_HINT = "sort with: LC_ALL=C sort -k1,1 -k2,2n"


class RegionFilter:
    """Tell whether variants lie inside the intervals of a BED or bedGraph file, reading both as streams.

    Only the current interval is kept in memory, so the variants must come in the
    same order as the intervals: sorted by chromosome name in byte order and
    then by position, as `LC_ALL=C sort -k1,1 -k2,2n` sorts both files. Both
    orders are checked while reading; call `finish` after the last variant to
    check the rest of the interval file. bedGraph intervals with value 0 count
    as outside.

    Errors in the interval file are raised with the attribute `source` set to its
    name, so the caller can name the right file.
    """

    def __init__(self, intervals: Iterable[tuple[str, int, int]], name: str) -> None:
        """Create the filter.

        Args:
            intervals: `(chrom, start, end)` tuples (0-based, half-open), such as
                from `read_bed_intervals`.
            name: Name of the interval file, used in error messages.
        """
        self._intervals = iter(intervals)
        self.name = name
        self._current: tuple[str, int, int] | None = None
        self._started = False
        self._chrom: str | None = None
        self._pos = -1
        self.n_inside = 0
        self.n_outside = 0

    @classmethod
    def from_bed(cls, f: Iterable[str], name: str) -> RegionFilter:
        """Make a filter from an open BED file (see `read_bed_intervals`)."""
        return cls(read_bed_intervals(f), name)

    @classmethod
    def from_bedgraph(cls, f: Iterable[str], name: str) -> RegionFilter:
        """Make a filter from an open bedGraph file; intervals with value 0 are left out."""
        return cls(((c, s, e) for c, s, e, v in read_bedgraph_intervals(f) if v > 0), name)

    def _next_interval(self) -> tuple[str, int, int] | None:
        try:
            interval = next(self._intervals, None)
        except InputFormatError as error:
            error.source = self.name
            raise
        previous = self._current
        if interval is not None and previous is not None and interval[0] < previous[0]:
            error = InputFormatError(
                f"{previous[0]} comes before {interval[0]}, but the chromosomes must be sorted by name in "
                f"byte order to filter variants; {_SORT_HINT}",
            )
            error.source = self.name
            raise error
        return interval

    def finish(self) -> None:
        """Read the rest of the interval file, so its order is checked to the end.

        Variants on a chromosome that comes too early in the interval file would
        otherwise be skipped silently when no later variant makes the filter read
        past it.

        Raises:
            InputFormatError: If the intervals are not sorted or the file is malformed.
        """
        if not self._started:
            self._current = self._next_interval()
            self._started = True
        while self._current is not None:
            self._current = self._next_interval()

    def contains(self, chrom: str, pos: int) -> bool:
        """Tell whether a position is inside an interval.

        Args:
            chrom: Chromosome.
            pos: 0-based position. Successive calls must be sorted (see the class
                description).

        Raises:
            InputFormatError: If the positions or the intervals are not sorted, or
                the interval file is malformed.

        Returns:
            True if the position is inside an interval (with a value above 0).
        """
        if chrom != self._chrom:
            if self._chrom is not None and chrom < self._chrom:
                raise InputFormatError(
                    f"the variants are not sorted: {chrom} comes after {self._chrom}, but the chromosomes must be "
                    f"sorted by name in byte order to filter variants by region; {_SORT_HINT}",
                )
            self._chrom = chrom
        elif pos < self._pos:
            raise InputFormatError(
                f"the variants are not sorted: {chrom} position {pos + 1} comes after position {self._pos + 1}; "
                f"{_SORT_HINT}",
            )
        self._pos = pos
        if not self._started:
            self._current = self._next_interval()
            self._started = True
        while self._current is not None and (
            self._current[0] < chrom or (self._current[0] == chrom and self._current[2] <= pos)
        ):
            self._current = self._next_interval()
        current = self._current
        inside = current is not None and current[0] == chrom and current[1] <= pos
        if inside:
            self.n_inside += 1
        else:
            self.n_outside += 1
        return inside


class PosReader:
    """Read SNVs from a positions file and yield their 0-based positions.

    With a region filter, variants outside the regions are skipped first,
    without a warning. Non-SNVs, variants on chromosomes that are not in the
    2bit file, positions outside the chromosome and variants whose reference
    allele doesn't match the 2bit file are skipped with a warning.
    """

    def __init__(self, f: TextIO, tb: object, regions: RegionFilter | None = None) -> None:
        """Create the reader.

        Args:
            f: Open positions file (see `read_variants`).
            tb: py2bit TwoBit object.
            regions: Optional filter; only variants inside its regions are read.
        """
        self.f = f
        self.tb = tb
        self.regions = regions

    def __iter__(self) -> Iterator[tuple[str, int, int]]:
        chroms = self.tb.chroms()
        unknown_chroms = set()
        for line, chrom, pos, ref, alt in read_variants(self.f):
            if self.regions is not None and not self.regions.contains(chrom, pos - 1):
                continue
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

    The file is read and validated line by line (see `read_bed_intervals`), so it
    must be sorted. An error stops the counting before any output is written.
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


class BedGraphReader:
    """Yield every position in a bedGraph file, weighted by its value.

    Each position is yielded with the value of its interval as the weight, so it
    is counted that many times. Positions with value 0 are not yielded. The file
    is validated while it is read (see `read_bedgraph_intervals`); an error stops
    the counting before any output is written.
    """

    def __init__(self, f: TextIO) -> None:
        """Create the reader.

        Args:
            f: Open bedGraph file.
        """
        self.f = f

    def __iter__(self) -> Iterator[tuple[str, int, int]]:
        for chrom, start, end, value in read_bedgraph_intervals(self.f):
            if value == 0:
                continue
            for pos in range(start, end):
                yield chrom, pos, value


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
