"""One analysis run: from an :class:`AnalysisConfig` to an :class:`AnalysisResult`.

This module wires the components together (BAM access, regions, depth calculation,
statistics, reference and qc.watch comparison). It does no argument parsing and
writes no output files, so it can be driven from the CLI, a notebook or a test.
Progress and warnings are reported through :mod:`logging` (logger ``bamalyze``).
"""

import csv
import logging
import math
import os
import time
import urllib.error
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from typing import Any

import numpy as np

from bamalyze import qcwatch
from bamalyze.bam import BamInfo, find_index, read_bam_info
from bamalyze.depth import ContigResult, ContigTask, DepthOptions, run_depth_analysis
from bamalyze.errors import BamalyzeError
from bamalyze.reference import compare_with_header, fasta_gc
from bamalyze.regions import Region, merge_intervals, read_bed
from bamalyze.stats import add_padded, assembly_stats, depth_summary, read_length_stats, round_or_none

logger = logging.getLogger(__name__)

ProgressCallback = Callable[[int, int, float, str], None]
"""``(done_contigs, total_contigs, percent_of_bases, contig_name)``."""


@dataclass(frozen=True)
class AnalysisConfig:
    """All settings for one analysis (mirrors the command-line options).

    Attributes:
        bam: Path to the coordinate-sorted BAM file.
        index: Path to the index; ``None`` = look next to the BAM.
        bed: Optional BED file; statistics are then restricted to its regions.
        contigs: Contigs to analyse; ``None`` = all.
        min_contig_length: Skip shorter contigs.
        min_mapq: Minimum mapping quality of a read.
        exclude_flags: SAM flag bits that exclude a read.
        thresholds: Sorted depth thresholds for coverage percentages.
        bins: Bins per contig in the depth profile.
        max_plot_contigs: Number of (largest) contigs that get a depth profile.
        max_depth: Histogram cap.
        processes: Number of worker processes.
        window: Window size in bp (bounds memory use).
        title: Report title; ``None`` = derived from the BAM name.
        species: qc.watch species to compare with.
        qc_scheme: qc.watch QC scheme.
        qc_dir: Local directory with qc.watch CSVs (offline use).
        reference: Reference FASTA for the GC content.
    """

    bam: str
    index: str | None = None
    bed: str | None = None
    contigs: tuple[str, ...] | None = None
    min_contig_length: int = 0
    min_mapq: int = 0
    exclude_flags: int = 0x704
    thresholds: tuple[int, ...] = (1, 5, 10, 20, 30, 50, 100)
    bins: int = 1000
    max_plot_contigs: int = 50
    max_depth: int = 10000
    processes: int = 1
    window: int = 5_000_000
    title: str | None = None
    species: str | None = None
    qc_scheme: str = qcwatch.DEFAULT_SCHEME
    qc_dir: str | None = None
    reference: str | None = None

    def depth_options(self) -> DepthOptions:
        """The subset of settings used by the depth calculation."""
        return DepthOptions(
            thresholds=self.thresholds,
            exclude_flags=self.exclude_flags,
            min_mapq=self.min_mapq,
            max_depth=self.max_depth,
            bins=self.bins,
            window=self.window,
        )


@dataclass
class AnalysisResult:
    """Everything computed in one run; input for the report and TSV writers.

    Dict-valued attributes are JSON-ready and are embedded in the report unchanged.
    """

    config: AnalysisConfig
    index_path: str
    bam_info: BamInfo
    contigs: list[str]
    contig_results: dict[str, ContigResult]
    depth_hist: np.ndarray
    depth_sum: float
    genome_summary: dict[str, Any]
    contig_rows: list[dict[str, Any]]
    read_stats: dict[str, Any]
    assembly: dict[str, Any]
    qc: dict[str, Any] | None = None
    qc_error: str | None = None
    region_rows: list[dict[str, Any]] = field(default_factory=list)
    region_summary: dict[str, Any] | None = None
    started_at: float = field(default_factory=time.time)

    @property
    def bed_mode(self) -> bool:
        """Whether the analysis was restricted to BED regions."""
        return self.config.bed is not None


def load_species_reference(config: AnalysisConfig) -> tuple[qcwatch.QcReference | None, str | None]:
    """Load the qc.watch reference for ``config.species``.

    Failures are not fatal: the report is still produced, with the error shown.

    Returns:
        ``(reference, None)`` on success, ``(None, error_message)`` on failure, and
        ``(None, None)`` when no species was requested.
    """
    if not config.species:
        return None, None
    try:
        reference = qcwatch.load_qc_reference(config.species, config.qc_scheme, config.qc_dir)
    except urllib.error.HTTPError as exc:
        error = (
            f"Soort '{config.species}' niet gevonden op qc.watch (HTTP {exc.code}). "
            f"Bekijk de geldige namen met --list-species."
        )
    except (urllib.error.URLError, OSError, KeyError, csv.Error) as exc:
        error = f"Kon qc.watch-gegevens voor '{config.species}' niet laden: {exc}"
    else:
        logger.info("qc.watch-referentie geladen: %s (%s)", reference.species, config.qc_scheme)
        return reference, None
    logger.warning("Waarschuwing: %s", error)
    return None, error


def select_contigs(contig_lengths: Mapping[str, int], requested: Sequence[str] | None, min_length: int) -> list[str]:
    """Contigs to analyse: *requested* (or all) that are at least *min_length* long.

    Raises:
        BamalyzeError: a requested contig is not in the header, or nothing remains.
    """
    contigs = list(contig_lengths)
    if requested:
        missing = [c for c in requested if c not in contig_lengths]
        if missing:
            raise BamalyzeError(f"Contig(s) niet in BAM-header: {', '.join(missing)}")
        contigs = list(requested)
    contigs = [c for c in contigs if contig_lengths[c] >= min_length]
    if not contigs:
        raise BamalyzeError("Geen contigs over na filtering.")
    return contigs


def build_tasks(
    contigs: Sequence[str], bam_info: BamInfo, regions_by_contig: Mapping[str, list[Region]] | None
) -> list[ContigTask]:
    """One depth task per contig: the whole contig, or its merged BED regions."""
    tasks = []
    for contig in contigs:
        length = bam_info.contig_lengths[contig]
        if regions_by_contig is not None:
            regions = regions_by_contig[contig]
            intervals = merge_intervals(regions)
        else:
            regions, intervals = [], [(0, length)]
        tasks.append(ContigTask(contig, length, bam_info.mapped_reads(contig), intervals, regions))
    return tasks


def contig_row(contig: str, result: ContigResult, bam_info: BamInfo, thresholds: Sequence[int]) -> dict[str, Any]:
    """Per-contig statistics row for the report and the contigs TSV."""
    summary = depth_summary(result.depth_hist, result.depth_sum, result.depth_sumsq, result.depth_max, thresholds)
    assert summary is not None, "every analysed contig has at least one position"
    mapped, unmapped = bam_info.index_stats.get(contig, (0, 0))
    return {
        "name": contig,
        "length": bam_info.contig_lengths[contig],
        "bases": summary["bases"],
        "mapped": mapped,
        "unmapped": unmapped,
        "mean": round_or_none(summary["mean"]),
        "median": summary["median"],
        "sd": round_or_none(summary["sd"]),
        "max": summary["max"],
        "pct_ge": [round_or_none(x) for x in summary["pct_ge"]],
        "uniformity": round_or_none(summary["uniformity"]),
    }


def region_rows_and_summary(
    contigs: Sequence[str],
    regions_by_contig: Mapping[str, list[Region]],
    results: Mapping[str, ContigResult],
    thresholds: Sequence[int],
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Per-region statistics (sorted by mean depth, lowest first) and an overall summary."""
    rows: list[dict[str, Any]] = []
    for contig in contigs:
        result = results[contig]
        for j, (start, end, name) in enumerate(regions_by_contig[contig]):
            length = end - start
            rows.append(
                {
                    "contig": contig,
                    "start": start,
                    "end": end,
                    "name": name,
                    "length": length,
                    "mean": round_or_none(result.region_sum[j] / length),
                    "min": int(result.region_min[j]),
                    "pct_ge": [round_or_none(100.0 * x / length) for x in result.region_ge[j]],
                }
            )
    rows.sort(key=lambda row: (row["mean"], row["contig"], row["start"]))
    summary: dict[str, Any] = {
        "n": len(rows),
        "bp": sum(row["length"] for row in rows),
        "full_at": [sum(1 for row in rows if row["pct_ge"][k] >= 100.0) for k in range(len(thresholds))],
        "zero": sum(1 for row in rows if row["mean"] == 0),
    }
    return rows, summary


def reference_gc(fasta_path: str, contig_lengths: Mapping[str, int]) -> tuple[float | None, str | None]:
    """GC percentage of the reference FASTA and a warning if it does not match the BAM header."""
    logger.info("GC-gehalte bepalen uit %s…", fasta_path)
    gc_pct, fasta_lengths = fasta_gc(fasta_path)
    note = compare_with_header(fasta_lengths, contig_lengths)
    if note:
        logger.warning("Waarschuwing: %s", note)
    return gc_pct, note


def run_analysis(config: AnalysisConfig, on_progress: ProgressCallback | None = None) -> AnalysisResult:
    """Run a complete analysis.

    Args:
        config: Analysis settings.
        on_progress: Called after each contig with progress information.

    Raises:
        BamalyzeError: for invalid input (missing files, unknown contigs, bad BED, ...).
    """
    started_at = time.time()
    if not os.path.exists(config.bam):
        raise BamalyzeError(f"BAM niet gevonden: {config.bam}")
    if config.reference and not os.path.exists(config.reference):
        raise BamalyzeError(f"Referentie-FASTA niet gevonden: {config.reference}")

    # Load the species reference first, so a typo in the species name shows up immediately.
    qc_reference, qc_error = load_species_reference(config)

    index_path = find_index(config.bam, config.index)
    bam_info = read_bam_info(config.bam, index_path)
    lengths = bam_info.contig_lengths
    contigs = select_contigs(lengths, config.contigs, config.min_contig_length)

    regions_by_contig = None
    if config.bed:
        regions_by_contig = read_bed(config.bed, {c: lengths[c] for c in contigs})
        contigs = [c for c in contigs if c in regions_by_contig]

    # ---- Depth -------------------------------------------------------------------
    tasks = build_tasks(contigs, bam_info, regions_by_contig)
    genome_bin_size = max(1, math.ceil(sum(task.length for task in tasks) / config.bins))
    offset = 0
    for i, task in enumerate(tasks):
        tasks[i] = replace(task, genome_offset=offset, genome_bin_size=genome_bin_size)
        offset += task.length
    total_bp = sum(task.target_bp for task in tasks)
    logger.info("Analyse van %d contig(s), %s bp, met %d proces(sen)…", len(tasks), f"{total_bp:,}", config.processes)

    done = {"contigs": 0, "bp": 0}

    def report_progress(result: ContigResult) -> None:
        done["contigs"] += 1
        done["bp"] += result.analysed_bp
        if on_progress is not None:
            pct = 100 * done["bp"] / total_bp if total_bp else 100
            on_progress(done["contigs"], len(tasks), pct, result.name)

    results = run_depth_analysis(
        config.bam, index_path, tasks, config.depth_options(), config.processes, report_progress
    )

    # ---- Depth statistics per contig and genome-wide ------------------------------
    depth_hist = np.zeros(config.max_depth + 1, dtype=np.int64)
    depth_sum = depth_sumsq = 0.0
    depth_max = 0
    contig_rows = []
    for contig in contigs:
        result = results[contig]
        depth_hist += result.depth_hist
        depth_sum += result.depth_sum
        depth_sumsq += result.depth_sumsq
        depth_max = max(depth_max, result.depth_max)
        contig_rows.append(contig_row(contig, result, bam_info, config.thresholds))
    genome_summary = depth_summary(depth_hist, depth_sum, depth_sumsq, depth_max, config.thresholds)
    assert genome_summary is not None, "at least one contig was analysed"

    # ---- Reads and reference/assembly ------------------------------------------------
    read_length_hist = np.zeros(1, dtype=np.int64)
    for contig in contigs:
        read_length_hist = add_padded(read_length_hist, results[contig].read_length_hist)
    read_stats = read_length_stats(read_length_hist)

    gc_pct, gc_note = reference_gc(config.reference, lengths) if config.reference else (None, None)
    assembly: dict[str, Any] = {
        **assembly_stats(list(lengths.values())),
        "gc": round_or_none(gc_pct, 2),
        "gc_note": gc_note,
    }

    # ---- qc.watch comparison -----------------------------------------------------------
    qc = None
    if qc_reference:
        covered_bp = genome_summary["bases"] - int(depth_hist[0])
        qc = qcwatch.build_comparison(qc_reference, assembly, covered_bp, depth_sum, config.bed is not None)
        for warning in qc["warnings"]:
            logger.warning("Waarschuwing: %s", warning)

    # ---- BED regions --------------------------------------------------------------------
    region_rows: list[dict[str, Any]] = []
    region_summary = None
    if regions_by_contig is not None:
        region_rows, region_summary = region_rows_and_summary(contigs, regions_by_contig, results, config.thresholds)

    return AnalysisResult(
        config=config,
        index_path=index_path,
        bam_info=bam_info,
        contigs=contigs,
        contig_results=results,
        depth_hist=depth_hist,
        depth_sum=depth_sum,
        genome_summary=genome_summary,
        contig_rows=contig_rows,
        read_stats=read_stats,
        assembly=assembly,
        qc=qc,
        qc_error=qc_error,
        region_rows=region_rows,
        region_summary=region_summary,
        started_at=started_at,
    )
