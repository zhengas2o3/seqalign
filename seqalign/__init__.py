"""seqalign — pairwise sequence alignment for the command line.

Pure Python standard library. Provides global (Needleman-Wunsch),
local (Smith-Waterman) and semi-global (overlap / fitting) alignment,
FASTA parsing, ASCII dotplots and random DNA generation.
"""

from .align import Alignment, align, align_global, align_local, align_semiglobal
from .dotplot import dotplot
from .fasta import parse_fasta, read_fasta, read_sequence
from .generate import generate_dna

__version__ = "0.1.0"

__all__ = [
    "Alignment",
    "align",
    "align_global",
    "align_local",
    "align_semiglobal",
    "dotplot",
    "parse_fasta",
    "read_fasta",
    "read_sequence",
    "generate_dna",
    "__version__",
]
