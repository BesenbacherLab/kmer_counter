"""Functions that count k-mers at indel breakpoints and at single positions."""

from __future__ import annotations

import random
from collections import defaultdict
from typing import TYPE_CHECKING

from kmer_counter.readers import read_variants
from kmer_counter.utils import BadContextError, get_indel_contexts, get_possible_indel_pos, reverse_complement, warn

if TYPE_CHECKING:
    from collections.abc import Iterable

    from kmer_counter.readers import RegionFilter

BREAKPOINT_TYPES = ("ins", "del_start", "del_end", "del", "all")
REVERSE_COMPLEMENT_METHODS = ("none", "middle", "lexicographic", "both")


def count_indels(
    mutations: Iterable[str],
    tb: object,
    break_point_type: str,
    radius: int,
    sample_breakpoints: bool = True,  # noqa: FBT001, FBT002
    *,
    rng: random.Random | None = None,
    regions: RegionFilter | None = None,
) -> defaultdict[str, float]:
    """Count k-mers at indel breakpoints.

    Args:
        mutations: Open positions file with left-aligned indels (see
            `kmer_counter.readers.read_variants`). Variants that are not indels,
            complex variants, variants on chromosomes that are not in the 2bit
            file and variants whose reference allele doesn't match the 2bit file
            are skipped with a warning.
        tb: py2bit TwoBit object.
        break_point_type: Type of breakpoints to count: "ins", "del_start",
            "del_end", "del" (both deletion breakpoints) or "all".
        radius: Number of bases on each side of the breakpoint, so the k-mers
            have length `2 * radius`.
        sample_breakpoints: If True, one of the possible positions of an
            ambiguously aligned indel is chosen at random. Otherwise every
            possible position gets a fraction of the count.
        rng: Random number generator used when `sample_breakpoints` is True.
            Pass `random.Random(seed)` for reproducible results.
        regions: Optional filter: only indels whose anchor base (the position
            in the file) is inside its regions are counted. The others are
            skipped first, without a warning.

    Raises:
        ValueError: If `break_point_type` is unknown or `radius` is smaller than 1.

    Returns:
        A dict mapping k-mers to counts. The counts are ints if
        `sample_breakpoints` is True and floats otherwise.
    """
    if break_point_type not in BREAKPOINT_TYPES:
        raise ValueError(f"unknown breakpoint type {break_point_type!r}, must be one of {BREAKPOINT_TYPES}")
    if radius < 1:
        raise ValueError(f"radius must be at least 1, got {radius}")
    if rng is None:
        rng = random.Random()  # noqa: S311
    kmer_count = defaultdict(int) if sample_breakpoints else defaultdict(float)
    chroms = tb.chroms()
    unknown_chroms = set()

    for line, chrom, pos, orig_ref, orig_alt in read_variants(mutations):
        if regions is not None and not regions.contains(chrom, pos - 1):
            continue
        ref, alt = orig_ref, orig_alt
        if len(ref) == len(alt):
            warn("Non-indel variant ignored:", line)
            continue
        if chrom not in chroms:
            if chrom not in unknown_chroms:
                warn(f"Chromosome {chrom} is not in the 2bit file. Variants on it are ignored.")
                unknown_chroms.add(chrom)
            continue
        if pos < 1 or pos - 1 + len(ref) > chroms[chrom]:
            warn("Position outside the chromosome ignored:", line)
            continue
        genome_ref = tb.sequence(chrom, pos - 1, pos - 1 + len(ref))
        if ref != genome_ref:
            warn("Reference allele doesn't match 2bit file:", line, "ref:", genome_ref)
            continue

        # Remove bases shared at the end of ref and alt, so one allele is a single anchor base.
        if len(ref) > len(alt) and len(alt) != 1:
            if ref[-(len(alt) - 1) :] != alt[1:]:
                warn("Complex variant ignored:", line)
                continue
            ref = ref[: -(len(alt) - 1)]
            alt = alt[:1]
        elif len(alt) > len(ref) and len(ref) != 1:
            if ref[1:] != alt[-(len(ref) - 1) :]:
                warn("Complex variant ignored:", line)
                continue
            alt = alt[: -(len(ref) - 1)]
            ref = ref[:1]
        if alt[0] != ref[0]:
            warn("Complex variant ignored (ref and alt start with different bases):", line)
            continue

        positions = get_possible_indel_pos(chrom, pos, ref, alt, tb)
        if positions is None:
            continue
        n_positions = len(positions)
        if sample_breakpoints:
            positions = [rng.choice(positions)]
        is_insertion = len(alt) > len(ref)

        for rpos, _ in positions:
            # Get every context first, so a position is either counted fully or skipped.
            try:
                start_fwd, start_rc = get_indel_contexts(chrom, rpos, radius, tb)
                if not is_insertion:
                    end_fwd, end_rc = get_indel_contexts(chrom, rpos + (len(ref) - len(alt)), radius, tb)
            except BadContextError:
                continue
            if is_insertion:
                if break_point_type in {"ins", "all"}:
                    weight = 1 if sample_breakpoints else 1.0 / (n_positions * 2)
                    kmer_count[start_fwd] += weight
                    kmer_count[start_rc] += weight
            else:
                weight = 1 if sample_breakpoints else 1.0 / (n_positions * 4)
                if break_point_type in {"del_start", "all", "del"}:
                    kmer_count[start_fwd] += weight
                    kmer_count[end_rc] += weight
                if break_point_type in {"del_end", "all", "del"}:
                    kmer_count[start_rc] += weight
                    kmer_count[end_fwd] += weight
    return kmer_count


def count_non_indels(
    tb: object,
    dreader: Iterable[tuple[str, int, int]],
    before: int,
    after: int,
    reverse_complement_method: str,
) -> defaultdict[str, int]:
    """Count the k-mers around single positions.

    Each position is counted as many times as its weight. Positions whose k-mer
    would extend beyond the chromosome, or contains N,
    are skipped. Positions on chromosomes that are not in the 2bit file are
    skipped with one warning per chromosome.

    Args:
        tb: py2bit TwoBit object.
        dreader: Iterable of `(chrom, 0-based position, weight)` tuples, such as
            `PosReader`, `BedReader`, `BedGraphReader` or `AllAutoReader`. The
            weight is the number of times the position is counted.
        before: Number of bases before the position to include.
        after: Number of bases after the position to include.
        reverse_complement_method: "none" counts every k-mer unchanged. "middle"
            counts the reverse complement if the base at the position is G or T.
            "lexicographic" counts the lexicographically smaller of the k-mer and
            its reverse complement. "both" counts both the k-mer and its reverse
            complement.

    Raises:
        ValueError: If `reverse_complement_method` is unknown or `before` or `after` is negative.

    Returns:
        A dict mapping k-mers (of length `before + after + 1`) to counts.
    """
    if reverse_complement_method not in REVERSE_COMPLEMENT_METHODS:
        raise ValueError(
            f"unknown reverse complement method {reverse_complement_method!r}, "
            f"must be one of {REVERSE_COMPLEMENT_METHODS}",
        )
    if before < 0 or after < 0:
        raise ValueError("before and after must not be negative")
    kmer_count = defaultdict(int)
    chroms = tb.chroms()
    unknown_chroms = set()
    for chrom, pos, weight in dreader:
        if chrom not in chroms:
            if chrom not in unknown_chroms:
                warn(f"Chromosome {chrom} is not in the 2bit file. Positions on it are ignored.")
                unknown_chroms.add(chrom)
            continue
        if pos < before or pos + after >= chroms[chrom]:
            continue
        context = tb.sequence(chrom, pos - before, pos + after + 1)
        if "N" in context:
            continue
        if reverse_complement_method == "middle" and context[before] in {"T", "G"}:
            context = reverse_complement(context)
        elif reverse_complement_method == "lexicographic":
            context = min(context, reverse_complement(context))
        elif reverse_complement_method == "both":
            kmer_count[reverse_complement(context)] += weight
        kmer_count[context] += weight
    return kmer_count
