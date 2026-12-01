"""BAMalyze: sequencing depth and coverage reports from an indexed BAM file.

The package is organised by responsibility:

* :mod:`bamalyze.cli` – command-line interface (argument parsing, console output).
* :mod:`bamalyze.pipeline` – orchestrates one analysis run from configuration to results.
* :mod:`bamalyze.bam` – BAM header/index access and SAM flag handling.
* :mod:`bamalyze.regions` – BED parsing and interval utilities.
* :mod:`bamalyze.depth` – per-base depth calculation (optionally in parallel).
* :mod:`bamalyze.stats` – pure statistics (depth summaries, N50/N90).
* :mod:`bamalyze.reference` – reference FASTA helpers (GC content).
* :mod:`bamalyze.qcwatch` – species thresholds from qc.watch / QualiBact.
* :mod:`bamalyze.visualization` – chart data preparation for the report.
* :mod:`bamalyze.igv` – slimmed-down alignments embedded for the genome viewer.
* :mod:`bamalyze.report` – HTML report assembly and rendering.
* :mod:`bamalyze.tsv` – tab-separated exports.
"""

__version__ = "1.3.0"

__all__ = ["__version__", "main"]


def main(argv: list[str] | None = None) -> int:
    """Run the command-line interface (entry point for the ``bamalyze`` script)."""
    from bamalyze.cli import main as cli_main

    return cli_main(argv)
