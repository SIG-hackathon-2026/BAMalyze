"""Command-line interface: argument parsing, console output and exit codes.

All user-visible behaviour of the original ``bam_depth_report.py`` script is kept:
the same options, messages (in Dutch), output files and exit codes (1 for input
errors, 2 for invalid arguments).
"""

import argparse
import logging
import sys
import urllib.error
from typing import Any

try:
    from bamalyze import __version__, igv, pipeline, qcwatch, report, tsv
    from bamalyze.bam import default_exclude_flags
except ModuleNotFoundError as exc:  # pragma: no cover - depends on the environment
    if exc.name in ("pysam", "numpy"):
        sys.exit("pysam is niet geïnstalleerd. Installeer met:  pip install pysam numpy")
    raise
from bamalyze.errors import BamalyzeError

logger = logging.getLogger("bamalyze")

MIN_BINS = 10
DEFAULT_IGV_MAX_MB = 25.0
MIN_WINDOW = 10_000


def build_parser() -> argparse.ArgumentParser:
    """Create the argument parser (options and help texts are part of the public interface)."""
    p = argparse.ArgumentParser(
        description="Maak een HTML-rapport met depth en coverage uit een BAM + index.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("bam", nargs="?", help="Gesorteerd BAM-bestand")
    p.add_argument("-i", "--index", help="BAM-index (.bai/.csi). Standaard wordt naast de BAM gezocht.")
    p.add_argument("-o", "--output", help="Uitvoer HTML (standaard: <bam>.coverage.html)")
    p.add_argument(
        "-b",
        "--bed",
        help="BED-bestand met doelregio's (bv. exoom/panel). "
        "Statistieken worden dan alleen over deze regio's berekend.",
    )
    p.add_argument("-c", "--contigs", help="Komma-gescheiden lijst van contigs om te analyseren (standaard: alle)")
    p.add_argument("--min-contig-length", type=int, default=0, help="Sla contigs korter dan dit over")
    p.add_argument("-q", "--min-mapq", type=int, default=0, help="Minimale mapping quality van een read")
    p.add_argument(
        "--include-duplicates", action="store_true", help="Tel ook reads mee die als duplicaat gemarkeerd zijn"
    )
    p.add_argument(
        "--exclude-flags",
        type=lambda x: int(x, 0),
        default=None,
        help="SAM-flags om uit te sluiten (overschrijft standaard 0x704; bv. 0x704 of 1796)",
    )
    p.add_argument(
        "-t",
        "--thresholds",
        default="1,5,10,20,30,50,100",
        help="Depth-drempels voor het coverage-percentage (komma-gescheiden)",
    )
    p.add_argument("--bins", type=int, default=1000, help="Aantal bins per contig in de 'depth langs contig'-grafiek")
    p.add_argument(
        "--max-plot-contigs",
        type=int,
        default=50,
        help="Maximaal aantal (langste) contigs met een depth-profiel in het rapport",
    )
    p.add_argument(
        "--max-depth",
        type=int,
        default=10000,
        help="Depths boven deze waarde worden in het histogram samengevoegd (gemiddelde blijft exact)",
    )
    p.add_argument("-p", "--processes", type=int, default=1, help="Aantal parallelle processen (per contig)")
    p.add_argument(
        "--window", type=int, default=5_000_000, help="Venstergrootte (bp) voor het verwerken; bepaalt geheugengebruik"
    )
    p.add_argument("--tsv-prefix", help="Schrijf ook TSV-tabellen: <prefix>.contigs.tsv (+ .regions.tsv bij --bed)")
    p.add_argument("--title", help="Titel van het rapport")
    qc = p.add_argument_group("vergelijking met qc.watch (bacteriële genomen)")
    qc.add_argument("-s", "--species", help='Soortnaam zoals op qc.watch, bv. "Escherichia coli" of Escherichia_coli')
    qc.add_argument("--qc-scheme", default=qcwatch.DEFAULT_SCHEME, help="QC-schema van qc.watch")
    qc.add_argument(
        "--qc-dir", help="Map met lokaal opgeslagen <Soort>_metrics.csv en summary.csv (voor gebruik zonder internet)"
    )
    qc.add_argument("-r", "--reference", help="Referentie-FASTA (optioneel, .gz mag) om het GC-percentage te bepalen")
    qc.add_argument("--list-species", action="store_true", help="Toon de soorten op qc.watch en stop")
    p.add_argument(
        "--no-igv",
        action="store_true",
        help="Laat de genoomviewer (IGV) weg, bv. als de ontvanger de BAM niet heeft; "
        "het rapport is dan ~1,5 MB kleiner",
    )
    p.add_argument(
        "--igv-max-mb",
        type=float,
        default=DEFAULT_IGV_MAX_MB,
        help="Bouw de alignments (zonder sequenties) in het rapport in, zodat de genoomviewer direct reads toont, "
        "zolang dat niet groter wordt dan dit aantal MB; anders of bij 0 sleep je de BAM zelf in de viewer",
    )
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    return p


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse and validate the command line.

    ``thresholds`` is converted to a sorted list of unique integers and ``exclude_flags``
    always holds the effective mask. Invalid values exit with status 2 (argparse).
    """
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.list_species:
        return args
    if not args.bam:
        parser.error("geef een BAM-bestand op")

    try:
        thresholds = sorted({int(x) for x in args.thresholds.split(",") if x.strip()})
    except ValueError:
        parser.error("--thresholds moet een lijst gehele getallen zijn, bv. 1,10,30")
    if not thresholds or thresholds[0] < 0:
        parser.error("--thresholds moet minstens één niet-negatieve waarde bevatten")
    args.thresholds = thresholds
    if args.exclude_flags is None:
        args.exclude_flags = default_exclude_flags(args.include_duplicates)
    if args.bins < MIN_BINS:
        parser.error(f"--bins moet minstens {MIN_BINS} zijn")
    if args.window < MIN_WINDOW:
        parser.error(f"--window moet minstens {MIN_WINDOW} zijn")
    if args.igv_max_mb < 0:
        parser.error("--igv-max-mb mag niet negatief zijn")
    return args


def config_from_args(args: argparse.Namespace) -> pipeline.AnalysisConfig:
    """Translate parsed arguments into an :class:`~bamalyze.pipeline.AnalysisConfig`."""
    contigs = tuple(c.strip() for c in args.contigs.split(",") if c.strip()) if args.contigs else None
    return pipeline.AnalysisConfig(
        bam=args.bam,
        index=args.index,
        bed=args.bed,
        contigs=contigs or None,
        min_contig_length=args.min_contig_length,
        min_mapq=args.min_mapq,
        exclude_flags=args.exclude_flags,
        thresholds=tuple(args.thresholds),
        bins=args.bins,
        max_plot_contigs=args.max_plot_contigs,
        max_depth=args.max_depth,
        processes=args.processes,
        window=args.window,
        title=args.title,
        species=args.species,
        qc_scheme=args.qc_scheme,
        qc_dir=args.qc_dir,
        reference=args.reference,
    )


def configure_logging() -> None:
    """Send the package's log messages to stderr, unformatted (as plain console output)."""
    if not logger.handlers:
        handler = logging.StreamHandler(sys.stderr)
        handler.setFormatter(logging.Formatter("%(message)s"))
        logger.addHandler(handler)
    logger.setLevel(logging.INFO)
    logger.propagate = False


def viewer_alignments(
    args: argparse.Namespace, result: pipeline.AnalysisResult
) -> tuple[igv.ViewerAlignments | None, str | None]:
    """Build the alignments embedded in the genome viewer, within the ``--igv-max-mb`` limit.

    Returns:
        The alignments (or ``None``) and, when nothing is embedded, a note for the viewer.
    """
    if args.no_igv or args.igv_max_mb == 0:
        return None, None
    limit = args.igv_max_mb
    config = result.config
    alignments = igv.build_viewer_alignments(
        config.bam, result.index_path, result.contigs, config.exclude_flags, config.min_mapq, int(limit * 1e6)
    )
    if alignments is None:
        note = f"De alignments zijn groter dan {limit:g} MB en zitten daarom niet in dit rapport (zie --igv-max-mb)."
        logger.info("Genoomviewer: %s", note)
        return None, note
    logger.info(
        "Genoomviewer: %s reads ingebouwd (%.1f MB, zonder sequenties)", f"{alignments.reads:,}", alignments.size / 1e6
    )
    return alignments, None


def print_progress(done: int, total: int, pct: float, contig: str) -> None:
    """Overwrite a single progress line on stderr; end it after the last contig."""
    print(f"\r  {done}/{total} contigs  ({pct:5.1f}%)  {contig[:30]:<30}", end="", file=sys.stderr, flush=True)
    if done == total:
        print(file=sys.stderr)


def print_species() -> int:
    """Handle ``--list-species``: print one species per line on stdout."""
    try:
        names = qcwatch.list_species()
    except (urllib.error.URLError, OSError) as exc:
        sys.exit(f"Kon de soortenlijst van {qcwatch.SPECIES_INDEX_URL} niet ophalen: {exc}")
    print("\n".join(names))
    print(f"{len(names)} soorten op {qcwatch.SPECIES_INDEX_URL}", file=sys.stderr)
    return 0


def print_summary(data: dict[str, Any], output_path: str) -> None:
    """Print the key results of a finished run to stderr."""
    summary, assembly, reads, qc = data["summary"], data["assembly"], data["reads"], data["qc"]
    err = sys.stderr
    print(f"Gemiddelde depth: {summary['mean']}x   mediaan: {summary['median']}x", file=err)
    for threshold, pct in zip(data["thresholds"], summary["pct_ge"], strict=True):
        print(f"  ≥{threshold}x: {pct:.2f}%", file=err)
    print(
        f"Referentie: {assembly['size']:,} bp in {assembly['n_contigs']} contigs, "
        f"N50 {assembly['n50']:,} bp, N90 {assembly['n90']:,} bp",
        file=err,
    )
    if reads["n"]:
        print(f"Reads: {reads['n']:,}, leeslengte N50 {reads['n50']:,} bp, N90 {reads['n90']:,} bp", file=err)
    if qc:
        print(f"qc.watch ({qc['species']}):", file=err)
        for row in qc["rows"]:
            value = "–" if row["value"] is None else f"{row['value']:,}"
            print(f"  {row['label']:<28} {value:>14}   {row['status'] or 'n.v.t.'}", file=err)
        if qc["coverage"]:
            coverage = qc["coverage"]
            print(
                f"  Coverage t.o.v. verwacht genoom: {coverage['breadth_vs_expected']}% gedekt, "
                f"~{coverage['depth_vs_expected']}x depth",
                file=err,
            )
    print(f"Rapport geschreven naar: {output_path}  ({data['meta']['runtime_s']} s)", file=err)


def main(argv: list[str] | None = None) -> int:
    """Entry point: parse arguments, run the analysis and write the report.

    Returns:
        0 on success. Input errors exit with status 1, argument errors with status 2.
    """
    args = parse_args(argv)
    configure_logging()
    if args.list_species:
        return print_species()

    try:
        result = pipeline.run_analysis(config_from_args(args), on_progress=print_progress)
        if args.tsv_prefix:
            tsv.write_tsv_files(args.tsv_prefix, result)
        alignments, alignments_note = viewer_alignments(args, result)
        data = report.build_report_data(
            result, igv=not args.no_igv, alignments=alignments, alignments_note=alignments_note
        )
        output_path = args.output or report.default_output_path(args.bam)
        report.write_report(output_path, data)
    except BamalyzeError as exc:
        sys.exit(str(exc))

    print_summary(data, output_path)
    return 0
