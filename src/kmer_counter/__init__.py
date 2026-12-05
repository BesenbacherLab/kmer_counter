"""
kmer_counter package.

Count kmers in regions or at SNVs or at indel breakpoints.
"""

from importlib.metadata import PackageNotFoundError
from importlib.metadata import version as _installed_version

from kmer_counter.utils import *

__all__: [reverse_complement, get_indel_contexts, get_possible_indel_pos]

# The version is set in pyproject.toml (change it with `uv version`); read it from the installed package.
try:
    __version__ = _installed_version("kmer_counter")
except PackageNotFoundError:  # source tree that has not been installed
    __version__ = "unknown"
