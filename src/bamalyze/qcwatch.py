"""Species reference values from qc.watch (QualiBact) and comparison against them.

qc.watch publishes, per bacterial species, the distribution of assembly metrics over
many public genomes together with PASS/WARN/FAIL thresholds. This module downloads the
two public CSV files per species (or reads them from a local directory), and compares
the assembly/reference statistics of a BAM file against them.

Network access goes through a ``fetch`` callable (default :func:`fetch_text`) so the
parsing and comparison logic can be tested offline.
"""

import csv
import io
import math
import os
import re
import urllib.request
from collections.abc import Callable, Mapping
from dataclasses import asdict, dataclass, replace
from typing import Any

from bamalyze import __version__
from bamalyze.stats import round_or_none

SPECIES_INDEX_URL = "https://www.qc.watch/species/"
SPECIES_PAGE_URL = "https://www.qc.watch/{genus}/{species}/"
DATA_BASE_URL = "https://static.qualibact.org/static/species/{species}/{scheme}/"
DEFAULT_SCHEME = "qualibact-v1.0"

STATUSES: tuple[str, ...] = ("PASS", "WARN", "FAIL")

QC_METRICS: tuple[tuple[str, str, str], ...] = (
    # (metric name on qc.watch, Dutch label, unit)
    ("Genome_Size", "Genoomgrootte (referentie)", "bp"),
    ("N50", "N50 contigs", "bp"),
    ("no_of_contigs", "Aantal contigs", "n"),
    ("longest", "Langste contig", "bp"),
    ("GC_Content", "GC-gehalte", "%"),
)
"""Metrics compared against qc.watch, in report order."""

LOWER_BOUND_ONLY: frozenset[str] = frozenset({"longest"})
"""Metrics judged only on their lower limits.

qc.watch publishes no threshold for the longest contig, so the two-sided outlier limits
from ``summary.csv`` are used. Those describe mostly fragmented short-read assemblies;
a longer longest contig (up to a complete chromosome) means a *better* assembly, so only
a too-short longest contig is flagged. qc.watch itself treats N50 the same way.
"""

Fetch = Callable[[str], str]


def fetch_text(url: str, timeout: float = 30) -> str:
    """Download *url* and return its body as text (raises ``urllib.error`` exceptions)."""
    request = urllib.request.Request(url, headers={"User-Agent": f"BAMalyze/{__version__}"})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return response.read().decode("utf-8")


def species_key(name: str) -> str:
    """Normalise a species name to qc.watch's form: ``"escherichia coli"`` -> ``"Escherichia_coli"``."""
    key = re.sub(r"\s+", "_", name.strip())
    return key[:1].upper() + key[1:]


def parse_species_index(page_html: str) -> list[str]:
    """Extract the sorted species names (``"Genus species"``) from the qc.watch species page."""
    keys = re.findall(r'href="/[A-Z][a-z]+/([A-Z][A-Za-z]+_[^"/]+)/"', page_html)
    return sorted({key.replace("_", " ") for key in keys})


def list_species(fetch: Fetch = fetch_text) -> list[str]:
    """Return all species available on qc.watch."""
    return parse_species_index(fetch(SPECIES_INDEX_URL))


@dataclass(frozen=True)
class Thresholds:
    """PASS/WARN/FAIL limits for one metric; ``None`` means no limit on that side."""

    fail_lo: float | None = None
    fail_hi: float | None = None
    warn_lo: float | None = None
    warn_hi: float | None = None

    def status(self, value: float | None) -> str | None:
        """Classify *value* as ``"PASS"``, ``"WARN"`` or ``"FAIL"`` (``None`` if no value)."""
        if value is None:
            return None
        if self.fail_lo is not None and value < self.fail_lo:
            return "FAIL"
        if self.fail_hi is not None and value > self.fail_hi:
            return "FAIL"
        if self.warn_lo is not None and value < self.warn_lo:
            return "WARN"
        if self.warn_hi is not None and value > self.warn_hi:
            return "WARN"
        return "PASS"

    def lower_only(self) -> "Thresholds":
        """The same thresholds without the upper limits."""
        return replace(self, fail_hi=None, warn_hi=None)


@dataclass(frozen=True)
class MetricDistribution:
    """Distribution of one metric over the species' genomes (from ``summary.csv``)."""

    median: float | None
    mean: float | None
    min: float | None
    max: float | None
    q1: float | None
    q3: float | None
    thresholds: Thresholds


@dataclass(frozen=True)
class QcReference:
    """Reference values for one species.

    Attributes:
        species: Species name with spaces (``"Escherichia coli"``).
        scheme: QC scheme, e.g. ``"qualibact-v1.0"``.
        url: Species page on qc.watch.
        data_url: Directory the CSVs were downloaded from (``None`` when read locally).
        n_genomes: Number of genomes the distributions are based on.
        thresholds: Metric -> suggested thresholds (``<Species>_metrics.csv``).
        distributions: Metric -> distribution (``summary.csv``).
    """

    species: str
    scheme: str
    url: str
    data_url: str | None
    n_genomes: int | None
    thresholds: dict[str, Thresholds]
    distributions: dict[str, MetricDistribution]

    def thresholds_for(self, metric: str) -> Thresholds | None:
        """Suggested thresholds, falling back to the distribution-derived limits."""
        if metric in self.thresholds:
            return self.thresholds[metric]
        distribution = self.distributions.get(metric)
        return distribution.thresholds if distribution else None

    @property
    def expected_genome_size(self) -> float | None:
        """Median genome size of the species."""
        distribution = self.distributions.get("Genome_Size")
        return distribution.median if distribution else None


def _number(text: str | None) -> float | None:
    """Parse a CSV cell as a finite float; empty or invalid cells give ``None``."""
    try:
        value = float(text)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def parse_metrics_csv(text: str) -> dict[str, Thresholds]:
    """Parse ``<Species>_metrics.csv`` (columns ``metric, FINAL_lower, FINAL_upper, WARN_lower, WARN_upper``)."""
    return {
        row["metric"]: Thresholds(
            fail_lo=_number(row.get("FINAL_lower")),
            fail_hi=_number(row.get("FINAL_upper")),
            warn_lo=_number(row.get("WARN_lower")),
            warn_hi=_number(row.get("WARN_upper")),
        )
        for row in csv.DictReader(io.StringIO(text))
    }


def parse_summary_csv(text: str) -> tuple[dict[str, MetricDistribution], int | None]:
    """Parse ``summary.csv``.

    The metric ``number`` is renamed to ``no_of_contigs`` to match ``metrics.csv``.

    Returns:
        Metric -> distribution, and the number of genomes (from the first row with a count).
    """
    distributions: dict[str, MetricDistribution] = {}
    n_genomes: float | None = None
    for row in csv.DictReader(io.StringIO(text)):
        metric = "no_of_contigs" if row["metric"] == "number" else row["metric"]
        distributions[metric] = MetricDistribution(
            median=_number(row.get("median")),
            mean=_number(row.get("mean")),
            min=_number(row.get("min")),
            max=_number(row.get("max")),
            q1=_number(row.get("q1")),
            q3=_number(row.get("q3")),
            thresholds=Thresholds(
                fail_lo=_number(row.get("FINAL_LOWER")),
                fail_hi=_number(row.get("FINAL_UPPER")),
                warn_lo=_number(row.get("WARN_LOWER")),
                warn_hi=_number(row.get("WARN_UPPER")),
            ),
        )
        n_genomes = n_genomes or _number(row.get("count"))
    return distributions, int(n_genomes) if n_genomes else None


def load_qc_reference(
    species: str,
    scheme: str = DEFAULT_SCHEME,
    qc_dir: str | None = None,
    fetch: Fetch = fetch_text,
) -> QcReference:
    """Load the reference values for *species*.

    Args:
        species: Species name, with spaces or underscores.
        scheme: QC scheme on qc.watch.
        qc_dir: Directory with ``<Species>_metrics.csv`` and ``summary.csv``; when given,
            nothing is downloaded.
        fetch: Function used to download a URL.

    Raises:
        FileNotFoundError: a local file is missing.
        urllib.error.HTTPError / URLError: download failed (HTTP 404 = unknown species).
        KeyError, csv.Error: unexpected CSV contents.
    """
    key = species_key(species)
    base_url = DATA_BASE_URL.format(species=key, scheme=scheme)
    texts: dict[str, str] = {}
    for kind, filename in (("metrics", f"{key}_metrics.csv"), ("summary", "summary.csv")):
        if qc_dir:
            path = os.path.join(qc_dir, filename)
            if not os.path.exists(path):
                raise FileNotFoundError(f"{path} niet gevonden")
            with open(path, encoding="utf-8") as fh:
                texts[kind] = fh.read()
        else:
            texts[kind] = fetch(base_url + filename)

    distributions, n_genomes = parse_summary_csv(texts["summary"])
    return QcReference(
        species=key.replace("_", " "),
        scheme=scheme,
        url=SPECIES_PAGE_URL.format(genus=key.split("_")[0], species=key),
        data_url=None if qc_dir else base_url,
        n_genomes=n_genomes,
        thresholds=parse_metrics_csv(texts["metrics"]),
        distributions=distributions,
    )


def compare_metrics(reference: QcReference, assembly: Mapping[str, Any], gc_pct: float | None) -> list[dict[str, Any]]:
    """Compare assembly statistics with the species reference.

    Args:
        reference: Species reference values.
        assembly: Output of :func:`bamalyze.stats.assembly_stats`.
        gc_pct: GC percentage of the reference, or ``None`` when unknown.

    Returns:
        One row per metric in :data:`QC_METRICS` that qc.watch knows, with the sample
        value, the species median/min/max, the thresholds and the status. For metrics in
        :data:`LOWER_BOUND_ONLY` the upper thresholds are omitted.
    """
    values = {
        "Genome_Size": assembly["size"],
        "N50": assembly["n50"],
        "no_of_contigs": assembly["n_contigs"],
        "longest": assembly["longest"],
        "GC_Content": gc_pct,
    }
    rows = []
    for metric, label, unit in QC_METRICS:
        distribution = reference.distributions.get(metric)
        thresholds = reference.thresholds_for(metric)
        if thresholds is None and distribution is None:
            continue
        thresholds = thresholds or Thresholds()
        if metric in LOWER_BOUND_ONLY:
            thresholds = thresholds.lower_only()
        value = values.get(metric)
        rows.append(
            {
                "metric": metric,
                "label": label,
                "unit": unit,
                "value": value,
                "median": distribution.median if distribution else None,
                "min": distribution.min if distribution else None,
                "max": distribution.max if distribution else None,
                **asdict(thresholds),
                "status": thresholds.status(value),
                "note": "geef --reference op" if value is None and metric == "GC_Content" else None,
            }
        )
    return rows


def coverage_vs_expected(
    expected_size: float, covered_bp: int, aligned_bases: float, reference_size: int
) -> dict[str, Any]:
    """Express coverage relative to the species' expected genome size.

    Args:
        expected_size: Median genome size of the species.
        covered_bp: Positions with depth >= 1.
        aligned_bases: Sum of depth over all positions.
        reference_size: Total length of the reference.
    """
    return {
        "expected_size": expected_size,
        "covered_bp": covered_bp,
        "breadth_vs_expected": round_or_none(100.0 * covered_bp / expected_size),
        "depth_vs_expected": round_or_none(aligned_bases / expected_size),
        "ref_vs_expected": round_or_none(100.0 * reference_size / expected_size),
    }


def build_comparison(
    reference: QcReference,
    assembly: Mapping[str, Any],
    covered_bp: int,
    aligned_bases: float,
    bed_mode: bool,
) -> dict[str, Any]:
    """Build the complete qc.watch comparison shown in the report.

    Args:
        reference: Species reference values.
        assembly: Output of :func:`bamalyze.stats.assembly_stats` plus ``gc``.
        covered_bp: Positions with depth >= 1 (whole genome).
        aligned_bases: Sum of depth over all positions (whole genome).
        bed_mode: Whether only BED regions were analysed (coverage comparison is skipped).

    Returns:
        A dict with species metadata, ``rows``, ``coverage``, ``warnings`` and ``counts``.
    """
    rows = compare_metrics(reference, assembly, assembly["gc"])
    expected_size = reference.expected_genome_size
    coverage = None
    if expected_size and not bed_mode:
        coverage = coverage_vs_expected(expected_size, covered_bp, aligned_bases, assembly["size"])

    warnings = []
    if expected_size and not 0.5 <= assembly["size"] / expected_size <= 2:
        warnings.append(
            f"De referentie ({assembly['size']:,} bp) is veel groter of kleiner dan de verwachte "
            f"genoomgrootte van {reference.species} ({expected_size:,.0f} bp). "
            f"Klopt de soort, en is de referentie een bacterieel genoom?"
        )
    if bed_mode:
        warnings.append("Met --bed wordt de coverage t.o.v. het verwachte genoom niet berekend.")

    return {
        "species": reference.species,
        "scheme": reference.scheme,
        "url": reference.url,
        "data_url": reference.data_url,
        "n_genomes": reference.n_genomes,
        "rows": rows,
        "coverage": coverage,
        "warnings": warnings,
        "counts": {status: sum(1 for row in rows if row["status"] == status) for status in STATUSES},
    }
