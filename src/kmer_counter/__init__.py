"""
kmer_counter package.

Count kmers in regions or at SNVs or at indel breakpoints.
"""

from importlib.metadata import PackageNotFoundError
from importlib.metadata import version as _installed_version

from kmer_counter.utils import get_indel_contexts, get_possible_indel_pos, reverse_complement

__all__ = ["get_indel_contexts", "get_possible_indel_pos", "reverse_complement"]

# The version is set in pyproject.toml (change it with `uv version`); read it from the installed package.
try:
    __version__ = _installed_version("kmer_counter")
except PackageNotFoundError:  # source tree that has not been installed
    __version__ = "unknown"
