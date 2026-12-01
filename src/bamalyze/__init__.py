"""Export an interactive sequencing depth plot from an indexed BAM.

The package exposes the CLI entry point `main` and the bin limit `MAX_BINS`.
"""

from .cli import main as main
from .depth import MAX_BINS as MAX_BINS
