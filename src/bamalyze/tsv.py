"""Tab-separated exports of the analysis results (``--tsv-prefix``)."""

import logging
from collections.abc import Iterable, Mapping, Sequence
from typing import Any

from bamalyze.pipeline import AnalysisResult

logger = logging.getLogger(__name__)

ASSEMBLY_KEYS = ("size", "n_contigs", "longest", "n50", "l50", "n90", "l90", "gc")
READ_KEYS = ("n", "bases", "mean", "n50", "n90", "min", "max")


def _threshold_columns(thresholds: Sequence[int]) -> list[str]:
    return [f"pct_ge_{t}x" for t in thresholds]


def _write_rows(path: str, header: Sequence[str], rows: Iterable[Sequence[Any]]) -> None:
    """Write a header and rows; values are written with ``str()``."""
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join(map(str, row)) + "\n")


def write_contig_table(path: str, contig_rows: Sequence[Mapping[str, Any]], thresholds: Sequence[int]) -> None:
    """One row per contig with its depth statistics."""
    header = [
        "contig", "length", "analysed_bp", "mapped_reads", "mean_depth",
        "median_depth", "sd", "max_depth", "pct_ge_0.2xmean",
        *_threshold_columns(thresholds),
    ]  # fmt: skip
    rows = (
        [c["name"], c["length"], c["bases"], c["mapped"], c["mean"], c["median"], c["sd"], c["max"], c["uniformity"],
         *c["pct_ge"]]
        for c in contig_rows
    )  # fmt: skip
    _write_rows(path, header, rows)


def write_region_table(path: str, region_rows: Sequence[Mapping[str, Any]], thresholds: Sequence[int]) -> None:
    """One row per BED region, in genomic order."""
    header = ["contig", "start", "end", "name", "length", "mean_depth", "min_depth", *_threshold_columns(thresholds)]
    ordered = sorted(region_rows, key=lambda r: (r["contig"], r["start"]))
    rows = (
        [r["contig"], r["start"], r["end"], r["name"], r["length"], r["mean"], r["min"], *r["pct_ge"]] for r in ordered
    )
    _write_rows(path, header, rows)


def write_summary_table(path: str, assembly: Mapping[str, Any], read_stats: Mapping[str, Any]) -> None:
    """Assembly and read statistics as ``metric``/``value`` pairs."""
    rows = [(f"assembly_{k}", assembly[k]) for k in ASSEMBLY_KEYS] + [(f"reads_{k}", read_stats[k]) for k in READ_KEYS]
    _write_rows(path, ["metric", "value"], rows)


def write_qc_table(path: str, qc: Mapping[str, Any]) -> None:
    """The qc.watch comparison: one row per metric, followed by the coverage figures."""
    header = [
        "species", "metric", "value", "species_median",
        "fail_below", "warn_below", "warn_above", "fail_above", "status",
    ]  # fmt: skip
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for row in qc["rows"]:
            values = (
                qc["species"],
                row["metric"],
                row["value"],
                row["median"],
                row.get("fail_lo"),
                row.get("warn_lo"),
                row.get("warn_hi"),
                row.get("fail_hi"),
                row["status"],
            )
            fh.write("\t".join("" if v is None else str(v) for v in values) + "\n")
        if qc["coverage"]:
            for key, value in qc["coverage"].items():
                fh.write(f"{qc['species']}\t{key}\t{value}\t\t\t\t\t\t\n")


def write_tsv_files(prefix: str, result: AnalysisResult) -> list[str]:
    """Write all TSV exports for *result* and return the paths written.

    Always writes ``<prefix>.contigs.tsv`` and ``<prefix>.summary.tsv``; adds
    ``<prefix>.regions.tsv`` with a BED file and ``<prefix>.qcwatch.tsv`` with a species.
    """
    thresholds = result.config.thresholds
    write_contig_table(prefix + ".contigs.tsv", result.contig_rows, thresholds)
    if result.region_rows:
        write_region_table(prefix + ".regions.tsv", result.region_rows, thresholds)
    write_summary_table(prefix + ".summary.tsv", result.assembly, result.read_stats)
    if result.qc:
        write_qc_table(prefix + ".qcwatch.tsv", result.qc)

    suffixes = [".contigs.tsv", ".summary.tsv"]
    suffixes += [".regions.tsv"] if result.region_rows else []
    suffixes += [".qcwatch.tsv"] if result.qc else []
    paths = [prefix + suffix for suffix in suffixes]
    logger.info("TSV geschreven: %s", ", ".join(paths))
    return paths
