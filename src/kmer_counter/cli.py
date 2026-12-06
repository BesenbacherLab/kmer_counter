"""Module that contains the command line application."""

from __future__ import annotations

import argparse
import gzip
import os
import random
import sys
from contextlib import ExitStack
from typing import TYPE_CHECKING, TextIO

import py2bit

from kmer_counter.counters import BREAKPOINT_TYPES, REVERSE_COMPLEMENT_METHODS, count_indels, count_non_indels
from kmer_counter.readers import (
    AllAutoReader,
    BedGraphReader,
    BedReader,
    InputFormatError,
    PosReader,
    RegionFilter,
)
from kmer_counter.utils import possible_kmers

if TYPE_CHECKING:
    from collections.abc import Callable

POSITIONS_HELP = (
    "Text file with variants (- for standard input; may be gzipped). The first four whitespace-separated "
    "columns must be: chromosome, position (1-based), reference allele, alternative allele. "
    "Other columns, empty lines and lines starting with '#' are ignored."
)
INCLUDE_ZEROS_HELP = "Also output the possible k-mers that were not seen, with count 0."
FILTER_SORT_HELP = (
    "The file must not have overlapping intervals, and it and the variants must both be sorted by chromosome "
    "name in byte order and then by position, as `LC_ALL=C sort -k1,1 -k2,2n` does, because both are read as "
    "streams."
)


def _add_region_filter(parser: argparse.ArgumentParser, what: str) -> None:
    """Add the mutually exclusive --bed and --bedgraph options that filter variants by region."""
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--bed",
        metavar="FILE",
        help=f"Only count {what} that lie inside the intervals of this BED file (may be gzipped). {FILTER_SORT_HELP}",
    )
    group.add_argument(
        "--bedgraph",
        metavar="FILE",
        help=f"Only count {what} that lie inside the intervals of this bedGraph file whose value is above 0 "
        f"(may be gzipped). {FILTER_SORT_HELP}",
    )


def _int_at_least(minimum: int) -> Callable[[str], int]:
    """Make an argparse type that accepts integers greater than or equal to `minimum`."""

    def parse(value: str) -> int:
        try:
            number = int(value)
        except ValueError:
            raise argparse.ArgumentTypeError(f"invalid integer: {value!r}") from None
        if number < minimum:
            raise argparse.ArgumentTypeError(f"must be at least {minimum}, got {number}")
        return number

    return parse


def get_parser() -> argparse.ArgumentParser:
    """Return the command line parser.

    Returns:
        The argument parser.
    """
    parser = argparse.ArgumentParser(
        prog="kmer_counter",
        description="Count k-mers at SNVs, indel breakpoints or in genomic regions.",
    )
    parser.add_argument("-V", "--version", action="store_true", help="Show the version number and exit.")
    subparsers = parser.add_subparsers(dest="command", help="What to count.")

    snv_parser = subparsers.add_parser(
        "snv",
        help="Count k-mers at SNVs.",
        description="Count k-mers at SNVs. The k-mer is centered on the SNV, and if the reference base is G or T "
        "the reverse complement of the reference k-mer is counted instead.",
    )
    snv_parser.add_argument("ref_genome", help="Reference genome in 2bit format.")
    snv_parser.add_argument(
        "mutations",
        help=f"{POSITIONS_HELP} Variants that are not SNVs are ignored with a warning.",
    )
    snv_parser.add_argument(
        "-r",
        "--radius",
        type=_int_at_least(0),
        metavar="R",
        default=1,
        help="Count the k-mer from R bases before to R bases after each SNV, i.e. k-mers of length 2R+1 (default: 1).",
    )
    _add_region_filter(snv_parser, "SNVs")
    snv_parser.add_argument("--include_zeros", action="store_true", help=INCLUDE_ZEROS_HELP)

    indel_parser = subparsers.add_parser(
        "indel",
        help="Count k-mers at indel breakpoints.",
        description="Count k-mers at indel breakpoints. For each breakpoint, both the k-mer and its reverse "
        "complement are counted.",
    )
    indel_parser.add_argument("ref_genome", help="Reference genome in 2bit format.")
    indel_parser.add_argument(
        "mutations",
        help=f"{POSITIONS_HELP} Indels must be left-aligned. Variants that are not indels are ignored with a warning.",
    )
    indel_parser.add_argument(
        "type",
        choices=BREAKPOINT_TYPES,
        help="Breakpoints to count: ins (insertions), del_start or del_end (the start or end breakpoint of "
        "deletions), del (both deletion breakpoints) or all.",
    )
    indel_parser.add_argument(
        "-r",
        "--radius",
        type=_int_at_least(1),
        metavar="R",
        default=1,
        help="Number of bases to include on each side of the breakpoint, i.e. k-mers of length 2R (default: 1).",
    )
    indel_parser.add_argument(
        "--sample",
        action="store_true",
        help="Randomly choose one of the possible positions of an ambiguously aligned indel, instead of giving "
        "each possible position a fraction of the count (which gives non-integer counts).",
    )
    indel_parser.add_argument(
        "--seed",
        type=int,
        help="Seed for the random choices made by --sample, to get reproducible results.",
    )
    _add_region_filter(indel_parser, "indels (by their anchor base, the position in the file)")
    indel_parser.add_argument("--include_zeros", action="store_true", help=INCLUDE_ZEROS_HELP)

    bg_parser = subparsers.add_parser(
        "background",
        help="Count k-mers in (regions of) a genome.",
        description="Count k-mers in (regions of) a genome. Choose the regions with --bed, --bedgraph or "
        "--all_autosomes, and the k-mer size with --radius or --before_after.",
    )
    bg_parser.add_argument("ref_genome", help="Reference genome in 2bit format.")
    regions = bg_parser.add_mutually_exclusive_group(required=True)
    regions.add_argument(
        "--bed",
        help="BED file with the regions to count (- for standard input; may be gzipped). Coordinates are "
        "0-based and half-open. The intervals must not overlap and the file must be sorted "
        "(sort -k1,1 -k2,2n). Empty lines and lines starting with '#', 'track' or 'browser' are ignored.",
    )
    regions.add_argument(
        "--bedgraph",
        help="bedGraph file (chromosome, start, end, value) with non-negative integer values (- for standard "
        "input; may be gzipped). Each position is counted as many times as its value, and positions that are "
        "not in the file are not counted. Coordinates are 0-based and half-open. The intervals must not "
        "overlap and the file must be sorted (sort -k1,1 -k2,2n). Empty lines and lines starting with '#', "
        "'track' or 'browser' are ignored.",
    )
    regions.add_argument(
        "--all_autosomes",
        action="store_true",
        help="Count all autosomes: the chromosomes whose name is a number, optionally prefixed by 'chr' "
        "(1, 2, ... or chr1, chr2, ...).",
    )
    size = bg_parser.add_mutually_exclusive_group(required=True)
    size.add_argument(
        "-r",
        "--radius",
        type=_int_at_least(0),
        metavar="R",
        help="Count the k-mer from R bases before to R bases after each position, i.e. k-mers of length 2R+1.",
    )
    size.add_argument(
        "--before_after",
        type=_int_at_least(0),
        nargs=2,
        metavar=("X", "Y"),
        help="Count the k-mer from X bases before to Y bases after each position, i.e. k-mers of length X+Y+1.",
    )
    bg_parser.add_argument(
        "--reverse_complement_method",
        choices=REVERSE_COMPLEMENT_METHODS,
        help='"none": count every k-mer unchanged. "middle": count the reverse complement if the base at the '
        "position (the middle base with --radius, base X+1 with --before_after) is G or T. "
        '"lexicographic": count the lexicographically smaller of the k-mer and its reverse complement. '
        '"both": count both the k-mer and its reverse complement. '
        'Default: "middle" with --radius and "none" with --before_after.',
    )
    bg_parser.add_argument("--include_zeros", action="store_true", help=INCLUDE_ZEROS_HELP)
    return parser


def _open_input(path: str, stack: ExitStack, parser: argparse.ArgumentParser) -> TextIO:
    """Open an input file for reading: `-` is standard input and `.gz` files are decompressed."""
    if path == "-":
        return sys.stdin
    try:
        if path.endswith(".gz"):
            return stack.enter_context(gzip.open(path, "rt", encoding="utf-8"))
        return stack.enter_context(open(path, encoding="utf-8"))  # noqa: PTH123
    except OSError as error:
        parser.error(f"can't open {path}: {error.strerror}")


def _open_region_filter(
    opts: argparse.Namespace,
    stack: ExitStack,
    parser: argparse.ArgumentParser,
) -> RegionFilter | None:
    """Open the region filter given with --bed or --bedgraph, if any."""
    if opts.bed is not None:
        return RegionFilter.from_bed(_open_input(opts.bed, stack, parser), opts.bed)
    if opts.bedgraph is not None:
        return RegionFilter.from_bedgraph(_open_input(opts.bedgraph, stack, parser), opts.bedgraph)
    return None


def main(args: list[str] | None = None) -> int:
    """Run the main program.

    This function is executed when you type `kmer_counter` or `python -m kmer_counter`.

    Arguments:
        args: Arguments passed from the command line.

    Returns:
        An exit code: 0 on success and 1 if an input file is malformed. Usage
        errors exit with code 2.
    """
    parser = get_parser()
    opts = parser.parse_args(args)

    if opts.version:
        from kmer_counter import __version__  # noqa: PLC0415

        print("version:", __version__)
        print()
        return 0

    if opts.command is None:
        parser.error("a command is required: snv, indel or background")

    if not os.path.isfile(opts.ref_genome):  # noqa: PTH113
        parser.error(f"2bit file not found: {opts.ref_genome}")
    try:
        tb = py2bit.open(opts.ref_genome)
    except RuntimeError:
        parser.error(f"can't read 2bit file: {opts.ref_genome}")

    source = opts.ref_genome  # the file named in error messages
    regions = None
    with ExitStack() as stack:
        stack.callback(tb.close)
        try:
            if opts.command in {"indel", "snv"}:
                if opts.mutations == "-" and "-" in {opts.bed, opts.bedgraph}:
                    parser.error("the variants and the regions can't both be read from standard input")
                regions = _open_region_filter(opts, stack, parser)
                source = opts.mutations
                mutations = _open_input(opts.mutations, stack, parser)
            if opts.command == "indel":
                rng = random.Random(opts.seed)  # noqa: S311
                kmer_count = count_indels(mutations, tb, opts.type, opts.radius, opts.sample, rng=rng, regions=regions)
                kmer_length, method, focal = 2 * opts.radius, "none", 0
            elif opts.command == "snv":
                dreader = PosReader(mutations, tb, regions)
                kmer_count = count_non_indels(tb, dreader, opts.radius, opts.radius, "middle")
                kmer_length, method, focal = 2 * opts.radius + 1, "middle", opts.radius
            else:  # background
                if opts.radius is not None:
                    before = after = opts.radius
                    method = opts.reverse_complement_method or "middle"
                else:
                    before, after = opts.before_after
                    method = opts.reverse_complement_method or "none"
                if opts.bed is not None:
                    source = opts.bed
                    dreader = BedReader(_open_input(opts.bed, stack, parser))
                elif opts.bedgraph is not None:
                    source = opts.bedgraph
                    dreader = BedGraphReader(_open_input(opts.bedgraph, stack, parser))
                else:
                    dreader = AllAutoReader(tb)
                kmer_count = count_non_indels(tb, dreader, before, after, method)
                kmer_length, focal = before + after + 1, before
            if regions is not None:
                regions.finish()
        except InputFormatError as error:
            print(f"kmer_counter: error: {error.source or source}: {error}", file=sys.stderr)
            return 1

    if regions is not None:
        print(
            f"kmer_counter: {regions.n_inside} variants inside and {regions.n_outside} outside the regions "
            f"of {regions.name}",
            file=sys.stderr,
        )

    if opts.include_zeros:
        for kmer in possible_kmers(kmer_length, method, focal):
            kmer_count[kmer] += 0
    for kmer in sorted(kmer_count):
        print(kmer, kmer_count[kmer])
    return 0
