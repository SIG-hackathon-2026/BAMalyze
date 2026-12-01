"""HTML report: assembles the report data and renders the self-contained HTML page.

The page layout, styling and charts live in ``templates/report.html``. Python only
injects a JSON payload (built by :func:`build_report_data`), the page title and the
bundled igv.js (``vendor/igv.min.js``, MIT) for the genome viewer and the logo
(``assets/logo.png``), so the report stays a single offline file.
"""

import base64
import datetime
import html
import json
import os
import re
import time
from functools import cache
from importlib.resources import files
from typing import Any

from bamalyze import __version__
from bamalyze.bam import describe_flags
from bamalyze.errors import BamalyzeError
from bamalyze.pipeline import AnalysisResult
from bamalyze.stats import round_or_none
from bamalyze.visualization import (
    contig_details,
    depth_profiles,
    quality_profiles,
    select_plot_contigs,
    trim_histogram,
)

MAX_REGIONS_IN_HTML = 1000
"""The report lists only the lowest-coverage regions; the TSV export has all of them."""


def default_output_path(bam_path: str) -> str:
    """Default report file name: ``<bam stem>.coverage.html`` in the working directory."""
    return os.path.splitext(os.path.basename(bam_path))[0] + ".coverage.html"


def build_report_data(result: AnalysisResult, now: datetime.datetime | None = None, igv: bool = True) -> dict[str, Any]:
    """Build the JSON payload consumed by the report template.

    Args:
        result: The analysis result.
        now: Timestamp shown as generation time (defaults to the current time).
        igv: Include the genome viewer. Without it the report has no IGV card and no igv.js.
    """
    config = result.config
    summary = result.genome_summary
    plot_contigs = select_plot_contigs(result.contig_results, result.contigs, config.max_plot_contigs)
    plotted = set(plot_contigs)

    data: dict[str, Any] = {
        "meta": {
            "title": config.title or f"Statistieken voor {os.path.basename(config.bam)}",
            "bam": os.path.abspath(config.bam),
            "index": os.path.abspath(result.index_path),
            "bed": os.path.abspath(config.bed) if config.bed else None,
            "generated": (now or datetime.datetime.now()).strftime("%Y-%m-%d %H:%M"),
            "runtime_s": None,
            "version": __version__,
            "mode": "bed" if result.bed_mode else "genome",
            "min_mapq": config.min_mapq,
            "exclude_flags": f"0x{config.exclude_flags:X}",
            "exclude_names": describe_flags(config.exclude_flags),
            "max_depth": config.max_depth,
            "n_contigs_header": len(result.bam_info.contig_lengths),
        },
        "thresholds": list(config.thresholds),
        "summary": {
            "bases": summary["bases"],
            "mean": round_or_none(summary["mean"]),
            "median": summary["median"],
            "sd": round_or_none(summary["sd"]),
            "max": summary["max"],
            "pct_ge": [round_or_none(x) for x in summary["pct_ge"]],
            "mapped_reads": result.bam_info.total_mapped,
            "unmapped_reads": result.bam_info.total_unmapped,
            "n_contigs": len(result.contigs),
        },
        "hist": trim_histogram(result.depth_hist),
        "contigs": [{**row, "plot": row["name"] in plotted} for row in result.contig_rows],
        "plot_contigs": plot_contigs,
        "tracks": depth_profiles(result.contig_results, plot_contigs),
        "contig_detail": contig_details(result.contig_results, plot_contigs),
        "quality": quality_profiles(
            result.contig_results, result.bam_info.contig_lengths, result.contigs, plot_contigs, config.bins
        ),
        "regions": result.region_rows[:MAX_REGIONS_IN_HTML],
        "region_summary": result.region_summary,
        "assembly": result.assembly,
        "reads": result.read_stats,
        "qc": result.qc,
        "qc_error": result.qc_error,
        # File names the genome viewer asks the user to choose (a page on disk cannot open them itself);
        # None leaves the viewer out of the report entirely.
        "igv": {"bam": os.path.basename(config.bam), "index": os.path.basename(result.index_path)} if igv else None,
    }
    data["meta"]["runtime_s"] = round(time.time() - result.started_at, 1)
    return data


@cache
def load_template() -> str:
    """The HTML template shipped with the package."""
    return files("bamalyze").joinpath("templates/report.html").read_text(encoding="utf-8")


@cache
def load_igv_js() -> str:
    """The bundled igv.js; ``</script`` is escaped so it can be inlined in a ``<script>`` element."""
    js = files("bamalyze").joinpath("vendor/igv.min.js").read_text(encoding="utf-8")
    return js.replace("</script", "<\\/script")


@cache
def load_logo() -> str:
    """The BAMalyze logo as a ``data:`` URI, so the report needs no separate image file."""
    png = files("bamalyze").joinpath("assets/logo.png").read_bytes()
    return "data:image/png;base64," + base64.b64encode(png).decode("ascii")


def render_html(data: dict[str, Any]) -> str:
    """Render the report: embed *data* as JSON and set the page title.

    ``<``, ``>`` and ``&`` are escaped inside the JSON so that values such as contig
    names cannot close the ``<script>`` element.
    """
    payload = json.dumps(data, separators=(",", ":"), allow_nan=False)
    payload = payload.replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")
    values = {
        "__TITLE__": html.escape(data["meta"]["title"]),
        "__DATA__": payload,
        "__IGV_JS__": load_igv_js() if data["igv"] else "",
        "__LOGO__": load_logo(),
    }
    # One pass, so text inserted for one placeholder is never scanned for another.
    return re.sub(r"__(?:TITLE|DATA|IGV_JS|LOGO)__", lambda m: values[m.group(0)], load_template())


def write_report(path: str, data: dict[str, Any]) -> None:
    """Render and write the report to *path*.

    Raises:
        BamalyzeError: when *path* is not writable.
    """
    try:
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(render_html(data))
    except PermissionError:
        raise BamalyzeError(
            f"Geen schrijfrechten voor {path}. In Docker: start de container met "
            f"--user $(id -u):$(id -g) of kies met -o een schrijfbare map."
        ) from None
