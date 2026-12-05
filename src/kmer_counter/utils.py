"""Helper functions for DNA sequences, indel breakpoints and warnings."""

from __future__ import annotations

import itertools
import sys
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from collections.abc import Iterator

complement = str.maketrans("ACGTNacgtn", "TGCANtgcan")


class BadContextError(ValueError):
    """Raised when the sequence context around a position can't be used."""


def warn(*args: object) -> None:
    """Print a warning to standard error.

    Args:
        *args: Objects to print after the word "Warning.".
    """
    print("Warning.", *args, file=sys.stderr)  # noqa: T201


def reverse_complement(s: str) -> str:
    """Reverse complement a DNA sequence.

    Args:
        s: DNA sequence. Upper- and lowercase A, C, G, T and N are complemented
            (the case is kept); other characters are left unchanged.

    Returns:
        The reverse complement of `s`.
    """
    return s.translate(complement)[::-1]


def possible_kmers(k: int, reverse_complement_method: str = "none", focal: int = 0) -> Iterator[str]:
    """Generate all k-mers that can occur in the output for a reverse complement method.

    Args:
        k: Length of the k-mers.
        reverse_complement_method: "none", "both", "middle" or "lexicographic"
            (see `count_non_indels`).
        focal: Index of the focal base, used by the "middle" method.

    Yields:
        The k-mers in lexicographic order.
    """
    for bases in itertools.product("ACGT", repeat=k):
        kmer = "".join(bases)
        if reverse_complement_method == "middle" and kmer[focal] not in "AC":
            continue
        if reverse_complement_method == "lexicographic" and kmer > reverse_complement(kmer):
            continue
        yield kmer


def get_indel_contexts(chrom: str, pos: int, radius: int, tb: object) -> tuple[str, str]:
    """Get the sequence context around an indel breakpoint.

    Args:
        chrom: Chromosome.
        pos: 0-based position of the breakpoint. The breakpoint lies between
            base `pos - 1` and base `pos`.
        radius: Number of bases to include on each side of the breakpoint.
            Must be at least 1.
        tb: py2bit TwoBit object.

    Raises:
        ValueError: If `radius` is smaller than 1.
        BadContextError: If the context extends beyond the chromosome or contains N.

    Returns:
        The context (of length `2 * radius`) and its reverse complement.
    """
    if radius < 1:
        raise ValueError(f"radius must be at least 1, got {radius}")
    chrom_length = tb.chroms(chrom)
    if chrom_length is None:
        raise BadContextError(f"chromosome {chrom} is not in the 2bit file")
    if pos - radius < 0 or pos + radius > chrom_length:
        raise BadContextError("context extends beyond the chromosome")
    context = tb.sequence(chrom, pos - radius, pos + radius)
    if "N" in context:
        raise BadContextError("context contains N")
    return context, reverse_complement(context)


def get_possible_indel_pos(  # noqa: PLR0917
    chrom: str,
    pos: int,
    ref: str,
    alt: str,
    tb: object,
    buffer: int = 50,
) -> list[tuple[int, str]] | None:
    """Get all possible positions of an ambiguously aligned indel.

    The indel must be left-aligned and written with one anchor base, so either
    `ref` or `alt` has length 1 and they start with the same base. Left
    alignment is assumed, not checked.

    Args:
        chrom: Chromosome.
        pos: 1-based position of the anchor base (as in VCF files).
        ref: Reference allele.
        alt: Alternative allele.
        tb: py2bit TwoBit object.
        buffer: Number of downstream bases to read. It is increased
            automatically if it turns out to be too small.

    Raises:
        ValueError: If the variant is not an indel with a single shared anchor base,
            or the chromosome is not in the 2bit file.

    Returns:
        A list of `(breakpoint, inserted_or_deleted_sequence)` tuples, one for each
        possible position, where `breakpoint` is the 0-based position of the first
        base after the breakpoint. `None` if the deleted bases don't match the
        reference genome.
    """
    if len(ref) == len(alt):
        raise ValueError(f"not an indel: {ref} > {alt}")
    if min(len(ref), len(alt)) != 1 or ref[0] != alt[0]:
        raise ValueError(f"indel must have a single shared anchor base: {ref} > {alt}")
    if buffer <= len(alt) + len(ref):
        return get_possible_indel_pos(chrom, pos, ref, alt, tb, buffer * 2)

    chrom_length = tb.chroms(chrom)
    if chrom_length is None:
        raise ValueError(f"chromosome {chrom} is not in the 2bit file")
    # Reference sequence after the anchor base (shorter at the end of the chromosome).
    end = min(pos + buffer, chrom_length)
    downstream = tb.sequence(chrom, pos, end) if end > pos else ""

    # long_seq and short_seq start at the first position not shared between alt and ref.
    if len(ref) > len(alt):  # Deletion
        long_seq = downstream  # Reference sequence
        if long_seq[: len(ref) - 1] != ref[1:]:
            oref = tb.sequence(chrom, pos - 1, min(pos + len(ref) - 1, chrom_length))
            warn(f"Reference does not match 2bit file: {chrom} {pos} {ref} {alt}. Ref according to 2bit file: {oref}")
            return None
        short_seq = long_seq[len(ref) - 1 :]  # Alternative sequence
    else:  # Insertion
        short_seq = downstream  # Reference sequence
        long_seq = alt[1:] + short_seq  # Alternative sequence

    positions = []
    len_diff = len(long_seq) - len(short_seq)
    i = 0
    while short_seq[:i] == long_seq[:i] and short_seq[i:] == long_seq[i + len_diff :]:
        positions.append((i + pos, long_seq[i : i + len_diff]))
        i += 1
        if i + len_diff >= buffer:
            return get_possible_indel_pos(chrom, pos, ref, alt, tb, buffer * 2)
    return positions
