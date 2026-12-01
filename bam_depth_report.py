#!/usr/bin/env python3
"""
BAMalyze (bam_depth_report.py) - Depth & coverage rapport (HTML) uit een BAM-bestand + index.

Berekent per base de sequencing depth (zoals `samtools depth -a`), en vat die samen
per contig, genoombreed en optioneel per doelregio (BED). Het resultaat is één
zelfstandig HTML-bestand met interactieve grafieken (werkt offline, geen CDN nodig).

Voorbeelden
-----------
    python bam_depth_report.py sample.bam
    python bam_depth_report.py sample.bam -i sample.bam.bai -o rapport.html
    python bam_depth_report.py sample.bam --bed targets.bed -q 20 -p 8
    python bam_depth_report.py sample.bam --contigs chr1,chr2,chrX --thresholds 1,10,30,100
    python bam_depth_report.py sample.bam --species "Escherichia coli" --reference ref.fasta
    python bam_depth_report.py --list-species

Vereisten: Python 3.8+, pysam, numpy   (pip install pysam numpy)
"""

import argparse
import csv
import gzip
import io
import re
import urllib.error
import urllib.request
import datetime
import html
import json
import math
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

try:
    import pysam
except ImportError:  # pragma: no cover
    sys.exit("pysam is niet geïnstalleerd. Installeer met:  pip install pysam numpy")

__version__ = "1.1.0"

# Zelfde standaardfilter als `samtools depth`: unmapped, secondary, QC-fail, duplicate
FLAG_UNMAP, FLAG_SECONDARY, FLAG_QCFAIL, FLAG_DUP = 0x4, 0x100, 0x200, 0x400
DEFAULT_EXCLUDE = FLAG_UNMAP | FLAG_SECONDARY | FLAG_QCFAIL | FLAG_DUP
FLAG_SUPPLEMENTARY = 0x800
MAX_REGIONS_IN_HTML = 1000

# qc.watch / QualiBact: drempels per bacteriesoort
QC_SPECIES_INDEX = "https://www.qc.watch/species/"
QC_SPECIES_PAGE = "https://www.qc.watch/{genus}/{sp}/"
QC_DATA_BASE = "https://static.qualibact.org/static/species/{sp}/{scheme}/"


# --------------------------------------------------------------------------- #
# Argumenten
# --------------------------------------------------------------------------- #
def parse_args(argv=None):
    p = argparse.ArgumentParser(
        description="Maak een HTML-rapport met depth en coverage uit een BAM + index.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("bam", nargs="?", help="Gesorteerd BAM-bestand")
    p.add_argument("-i", "--index", help="BAM-index (.bai/.csi). Standaard wordt naast de BAM gezocht.")
    p.add_argument("-o", "--output", help="Uitvoer HTML (standaard: <bam>.coverage.html)")
    p.add_argument("-b", "--bed", help="BED-bestand met doelregio's (bv. exoom/panel). "
                                       "Statistieken worden dan alleen over deze regio's berekend.")
    p.add_argument("-c", "--contigs", help="Komma-gescheiden lijst van contigs om te analyseren (standaard: alle)")
    p.add_argument("--min-contig-length", type=int, default=0,
                   help="Sla contigs korter dan dit over")
    p.add_argument("-q", "--min-mapq", type=int, default=0, help="Minimale mapping quality van een read")
    p.add_argument("--include-duplicates", action="store_true",
                   help="Tel ook reads mee die als duplicaat gemarkeerd zijn")
    p.add_argument("--exclude-flags", type=lambda x: int(x, 0), default=None,
                   help="SAM-flags om uit te sluiten (overschrijft standaard 0x704; bv. 0x704 of 1796)")
    p.add_argument("-t", "--thresholds", default="1,5,10,20,30,50,100",
                   help="Depth-drempels voor het coverage-percentage (komma-gescheiden)")
    p.add_argument("--bins", type=int, default=1000,
                   help="Aantal bins per contig in de 'depth langs contig'-grafiek")
    p.add_argument("--max-plot-contigs", type=int, default=50,
                   help="Maximaal aantal (langste) contigs met een depth-profiel in het rapport")
    p.add_argument("--max-depth", type=int, default=10000,
                   help="Depths boven deze waarde worden in het histogram samengevoegd (gemiddelde blijft exact)")
    p.add_argument("-p", "--processes", type=int, default=1, help="Aantal parallelle processen (per contig)")
    p.add_argument("--window", type=int, default=5_000_000,
                   help="Venstergrootte (bp) voor het verwerken; bepaalt geheugengebruik")
    p.add_argument("--tsv-prefix", help="Schrijf ook TSV-tabellen: <prefix>.contigs.tsv (+ .regions.tsv bij --bed)")
    p.add_argument("--title", help="Titel van het rapport")
    qc = p.add_argument_group("vergelijking met qc.watch (bacteriële genomen)")
    qc.add_argument("-s", "--species",
                    help='Soortnaam zoals op qc.watch, bv. "Escherichia coli" of Escherichia_coli')
    qc.add_argument("--qc-scheme", default="qualibact-v1.0", help="QC-schema van qc.watch")
    qc.add_argument("--qc-dir", help="Map met lokaal opgeslagen <Soort>_metrics.csv en summary.csv "
                                     "(voor gebruik zonder internet)")
    qc.add_argument("-r", "--reference", help="Referentie-FASTA (optioneel, .gz mag) om het GC-percentage te bepalen")
    qc.add_argument("--list-species", action="store_true", help="Toon de soorten op qc.watch en stop")
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    args = p.parse_args(argv)
    if args.list_species:
        return args
    if not args.bam:
        p.error("geef een BAM-bestand op")

    try:
        thr = sorted({int(x) for x in args.thresholds.split(",") if x.strip()})
    except ValueError:
        p.error("--thresholds moet een lijst gehele getallen zijn, bv. 1,10,30")
    if not thr or thr[0] < 0:
        p.error("--thresholds moet minstens één niet-negatieve waarde bevatten")
    args.thresholds = thr
    if args.exclude_flags is None:
        args.exclude_flags = DEFAULT_EXCLUDE & ~FLAG_DUP if args.include_duplicates else DEFAULT_EXCLUDE
    if args.bins < 10:
        p.error("--bins moet minstens 10 zijn")
    if args.window < 10_000:
        p.error("--window moet minstens 10000 zijn")
    return args


# --------------------------------------------------------------------------- #
# Invoer
# --------------------------------------------------------------------------- #
def find_index(bam_path, index_path):
    if index_path:
        if not os.path.exists(index_path):
            sys.exit(f"Index niet gevonden: {index_path}")
        return index_path
    root = bam_path[:-4] if bam_path.lower().endswith(".bam") else bam_path
    for cand in (bam_path + ".bai", bam_path + ".csi", root + ".bai", root + ".csi"):
        if os.path.exists(cand):
            return cand
    sys.exit(f"Geen index gevonden voor {bam_path}. Geef hem op met --index, "
             f"of maak er een met:  samtools index {bam_path}")


def read_bed(path, contig_lengths):
    """Lees BED; retourneert {contig: [(start, end, naam), ...]} gesorteerd op start."""
    regions, unknown, n = {}, set(), 0
    opener = open
    if path.endswith(".gz"):
        import gzip
        opener = gzip.open
    with opener(path, "rt") as fh:
        for line_no, line in enumerate(fh, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                f = line.split()
            if len(f) < 3:
                sys.exit(f"{path}:{line_no}: verwacht minstens 3 kolommen (chrom start end)")
            chrom = f[0]
            try:
                start, end = int(f[1]), int(f[2])
            except ValueError:
                sys.exit(f"{path}:{line_no}: start/end zijn geen gehele getallen")
            if chrom not in contig_lengths:
                unknown.add(chrom)
                continue
            start, end = max(0, start), min(end, contig_lengths[chrom])
            if end <= start:
                continue
            name = f[3] if len(f) > 3 and f[3] else f"{chrom}:{start + 1}-{end}"
            regions.setdefault(chrom, []).append((start, end, name))
            n += 1
    if unknown:
        ex = ", ".join(sorted(unknown)[:5])
        hint = ""
        some = next(iter(contig_lengths))
        if any(u.startswith("chr") for u in unknown) != some.startswith("chr"):
            hint = " (let op: 'chr'-prefix verschilt tussen BED en BAM)"
        print(f"Waarschuwing: {len(unknown)} contig(s) uit BED komen niet voor in de BAM: {ex}{hint}",
              file=sys.stderr)
    if n == 0:
        sys.exit("Geen bruikbare regio's in het BED-bestand voor de geselecteerde contigs.")
    for c in regions:
        regions[c].sort()
    return regions


def merge_intervals(regs):
    merged = []
    for s, e, _ in regs:
        if merged and s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return [tuple(m) for m in merged]


# --------------------------------------------------------------------------- #
# Depth-berekening (draait in worker-processen)
# --------------------------------------------------------------------------- #
_W = {}


def _init_worker(bam_path, index_path, opts):
    _W["bam"] = pysam.AlignmentFile(bam_path, "rb", index_filename=index_path)
    _W["opts"] = opts


def window_depth(bam, contig, ws, we, excl, minq, count_from):
    """Depth per positie in [ws, we) op basis van de aligned blocks (M/=/X) van reads.

    Geeft ook de leeslengtes terug van reads die op of na `count_from` beginnen,
    zodat elke read maar één keer wordt geteld (supplementary alignments niet).
    """
    n = we - ws
    starts, ends, lens = [], [], []
    for r in bam.fetch(contig, ws, we):
        if r.flag & excl or r.mapping_quality < minq:
            continue
        if r.reference_start >= count_from and not r.flag & FLAG_SUPPLEMENTARY:
            lens.append(r.infer_read_length() or 0)
        for s, e in r.get_blocks():
            if e <= ws or s >= we:
                continue
            starts.append(s if s > ws else ws)
            ends.append(e if e < we else we)
    if not starts:
        return np.zeros(n, dtype=np.int64), lens
    diff = (np.bincount(np.asarray(starts, dtype=np.int64) - ws, minlength=n + 1)
            - np.bincount(np.asarray(ends, dtype=np.int64) - ws, minlength=n + 1))
    return np.cumsum(diff[:n]), lens


def process_contig(task):
    name, length, mapped, intervals, regions = task
    o = _W["opts"]
    bam = _W["bam"]
    maxd, win, thr = o["max_depth"], o["window"], o["thresholds"]

    hist = np.zeros(maxd + 1, dtype=np.int64)
    binsize = max(1, math.ceil(length / o["bins"]))
    nbins = math.ceil(length / binsize)
    bin_sum = np.zeros(nbins, dtype=np.float64)
    bin_cnt = np.zeros(nbins, dtype=np.int64)
    dsum = dsq = 0.0
    dmax = 0
    rl_hist = np.zeros(1, dtype=np.int64)  # histogram van leeslengtes

    nreg = len(regions)
    reg_sum = np.zeros(nreg, dtype=np.float64)
    reg_min = np.full(nreg, np.iinfo(np.int64).max, dtype=np.int64)
    reg_ge = np.zeros((nreg, len(thr)), dtype=np.int64)
    reg_starts = [r[0] for r in regions]

    for istart, iend in intervals:
        # regio's binnen dit (samengevoegde) interval: aaneengesloten stuk van de gesorteerde lijst
        lo = np.searchsorted(reg_starts, istart, side="left") if nreg else 0
        hi = np.searchsorted(reg_starts, iend, side="left") if nreg else 0
        for ws in range(istart, iend, win):
            we = min(ws + win, iend)
            if mapped == 0:
                depth = np.zeros(we - ws, dtype=np.int64)
            else:
                count_from = -1 if ws == istart else ws
                depth, lens = window_depth(bam, name, ws, we, o["exclude_flags"], o["min_mapq"], count_from)
                if lens:
                    b = np.bincount(np.asarray(lens, dtype=np.int64))
                    if b.size > rl_hist.size:
                        rl_hist = np.pad(rl_hist, (0, b.size - rl_hist.size))
                    rl_hist[:b.size] += b

            hist += np.bincount(np.minimum(depth, maxd), minlength=maxd + 1)
            df = depth.astype(np.float64)
            dsum += df.sum()
            dsq += np.dot(df, df)
            if depth.size:
                dmax = max(dmax, int(depth.max()))

            b0, b1 = ws // binsize, (we - 1) // binsize
            idx = np.arange(ws, we, dtype=np.int64) // binsize - b0
            bin_sum[b0:b1 + 1] += np.bincount(idx, weights=df, minlength=b1 - b0 + 1)
            bin_cnt[b0:b1 + 1] += np.bincount(idx, minlength=b1 - b0 + 1)

            for j in range(lo, hi):
                rs, re_, _ = regions[j]
                if re_ <= ws or rs >= we:
                    continue
                seg = depth[max(rs, ws) - ws:min(re_, we) - ws]
                reg_sum[j] += seg.sum()
                reg_min[j] = min(reg_min[j], int(seg.min()))
                for k, t in enumerate(thr):
                    reg_ge[j, k] += int(np.count_nonzero(seg >= t))

    return {
        "name": name, "hist": hist, "sum": dsum, "sumsq": dsq, "max": dmax,
        "binsize": binsize, "bin_sum": bin_sum, "bin_cnt": bin_cnt,
        "reg_sum": reg_sum, "reg_min": reg_min, "reg_ge": reg_ge, "rl_hist": rl_hist,
    }


# --------------------------------------------------------------------------- #
# Statistiek
# --------------------------------------------------------------------------- #
def hist_stats(hist, dsum, dsq, dmax, thresholds):
    total = int(hist.sum())
    if total == 0:
        return None
    mean = dsum / total
    var = max(0.0, dsq / total - mean * mean)
    cum = np.cumsum(hist)
    median = int(np.searchsorted(cum, (total + 1) / 2))
    ge = np.cumsum(hist[::-1])[::-1]  # ge[d] = #posities met depth >= d
    def pct_ge(t):
        return 100.0 * ge[t] / total if t < len(ge) else 0.0
    uni_cut = math.ceil(0.2 * mean)
    return {
        "bases": total,
        "mean": mean,
        "median": median,
        "sd": math.sqrt(var),
        "max": dmax,
        "pct_ge": [pct_ge(t) for t in thresholds],
        "uniformity": pct_ge(uni_cut) if mean > 0 else 0.0,
    }


def nx_lengths(lengths, fractions=(0.5, 0.9)):
    """N50/N90 en L50/L90 van een lijst lengtes (bv. contigs)."""
    ls = sorted((int(x) for x in lengths if x > 0), reverse=True)
    total = sum(ls)
    out = {}
    for f in fractions:
        acc, n_val, l_val = 0, 0, 0
        for i, x in enumerate(ls, 1):
            acc += x
            if acc >= f * total:
                n_val, l_val = x, i
                break
        out[f] = (n_val, l_val)
    return out


def nx_hist(hist, fractions=(0.5, 0.9)):
    """N50/N90 uit een histogram van leeslengtes (index = lengte)."""
    lengths = np.arange(hist.size, dtype=np.float64)
    bases = lengths * hist
    total = bases.sum()
    out = {}
    if total <= 0:
        return {f: 0 for f in fractions}
    cum_from_top = np.cumsum(bases[::-1])[::-1]  # basen in reads met lengte >= L
    for f in fractions:
        idx = np.nonzero(cum_from_top >= f * total)[0]
        out[f] = int(idx[-1]) if idx.size else 0
    return out


def fasta_gc(path, wanted=None):
    """GC-percentage (over A/C/G/T) en lengtes per sequentie uit een FASTA-bestand."""
    opener = gzip.open if path.endswith(".gz") else open
    gc = at = 0
    seq_len, name, lens = 0, None, {}
    tab = bytes.maketrans(b"acgtn", b"ACGTN")
    with opener(path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    lens[name] = seq_len
                name = line[1:].split()[0].decode() if line[1:].split() else ""
                seq_len = 0
                continue
            if wanted is not None and name not in wanted:
                continue
            line = line.strip().translate(tab)
            seq_len += len(line)
            g, c = line.count(b"G"), line.count(b"C")
            gc += g + c
            at += line.count(b"A") + line.count(b"T")
    if name is not None:
        lens[name] = seq_len
    return (100.0 * gc / (gc + at) if gc + at else None), lens


# --------------------------------------------------------------------------- #
# qc.watch (QualiBact)
# --------------------------------------------------------------------------- #
def _http_get(url, timeout=30):
    req = urllib.request.Request(url, headers={"User-Agent": f"BAMalyze/{__version__}"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8")


def species_key(name):
    sp = re.sub(r"\s+", "_", name.strip())
    return sp[:1].upper() + sp[1:]


def list_species():
    page = _http_get(QC_SPECIES_INDEX)
    names = sorted(set(m.replace("_", " ") for m in re.findall(r'href="/[A-Z][a-z]+/([A-Z][A-Za-z]+_[^"/]+)/"', page)))
    return names


def _num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def load_qc_reference(species, scheme, qc_dir=None):
    """Haal drempels (metrics.csv) en verdelingen (summary.csv) op voor een soort."""
    sp = species_key(species)
    files = {"metrics": f"{sp}_metrics.csv", "summary": "summary.csv"}
    texts = {}
    for key, fname in files.items():
        if qc_dir:
            path = os.path.join(qc_dir, fname)
            if not os.path.exists(path):
                raise FileNotFoundError(f"{path} niet gevonden")
            with open(path, encoding="utf-8") as fh:
                texts[key] = fh.read()
        else:
            texts[key] = _http_get(QC_DATA_BASE.format(sp=sp, scheme=scheme) + fname)

    thresholds = {}
    for row in csv.DictReader(io.StringIO(texts["metrics"])):
        thresholds[row["metric"]] = {
            "fail_lo": _num(row.get("FINAL_lower")), "fail_hi": _num(row.get("FINAL_upper")),
            "warn_lo": _num(row.get("WARN_lower")), "warn_hi": _num(row.get("WARN_upper")),
        }
    summary, n_genomes = {}, None
    for row in csv.DictReader(io.StringIO(texts["summary"])):
        metric = "no_of_contigs" if row["metric"] == "number" else row["metric"]
        summary[metric] = {k: _num(row.get(k)) for k in ("median", "mean", "min", "max", "q1", "q3")}
        summary[metric]["thr"] = {
            "fail_lo": _num(row.get("FINAL_LOWER")), "fail_hi": _num(row.get("FINAL_UPPER")),
            "warn_lo": _num(row.get("WARN_LOWER")), "warn_hi": _num(row.get("WARN_UPPER")),
        }
        n_genomes = n_genomes or _num(row.get("count"))
    return {
        "species": sp.replace("_", " "), "scheme": scheme,
        "url": QC_SPECIES_PAGE.format(genus=sp.split("_")[0], sp=sp),
        "data_url": None if qc_dir else QC_DATA_BASE.format(sp=sp, scheme=scheme),
        "n_genomes": int(n_genomes) if n_genomes else None,
        "thresholds": thresholds, "summary": summary,
    }


def qc_status(v, t):
    if v is None:
        return None
    if t.get("fail_lo") is not None and v < t["fail_lo"]:
        return "FAIL"
    if t.get("fail_hi") is not None and v > t["fail_hi"]:
        return "FAIL"
    if t.get("warn_lo") is not None and v < t["warn_lo"]:
        return "WARN"
    if t.get("warn_hi") is not None and v > t["warn_hi"]:
        return "WARN"
    return "PASS"


QC_METRICS = [  # (metric op qc.watch, label, eenheid)
    ("Genome_Size", "Genoomgrootte (referentie)", "bp"),
    ("N50", "N50 contigs", "bp"),
    ("no_of_contigs", "Aantal contigs", "n"),
    ("longest", "Langste contig", "bp"),
    ("GC_Content", "GC-gehalte", "%"),
]


def compare_qc(ref, assembly, gc_pct):
    values = {"Genome_Size": assembly["size"], "N50": assembly["n50"], "no_of_contigs": assembly["n_contigs"],
              "longest": assembly["longest"], "GC_Content": gc_pct}
    rows = []
    for metric, label, unit in QC_METRICS:
        summ = ref["summary"].get(metric, {})
        thr = ref["thresholds"].get(metric) or summ.get("thr")
        if not thr and not summ:
            continue
        v = values.get(metric)
        rows.append({
            "metric": metric, "label": label, "unit": unit, "value": v,
            "median": summ.get("median"), "min": summ.get("min"), "max": summ.get("max"),
            **(thr or {}), "status": qc_status(v, thr or {}),
            "note": "geef --reference op" if v is None and metric == "GC_Content" else None,
        })
    return rows


def r(x, nd=2):
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return None
    return round(float(x), nd)


# --------------------------------------------------------------------------- #
# Hoofdprogramma
# --------------------------------------------------------------------------- #
def main(argv=None):
    args = parse_args(argv)
    if args.list_species:
        try:
            names = list_species()
        except (urllib.error.URLError, OSError) as e:
            sys.exit(f"Kon de soortenlijst van {QC_SPECIES_INDEX} niet ophalen: {e}")
        print("\n".join(names))
        print(f"{len(names)} soorten op {QC_SPECIES_INDEX}", file=sys.stderr)
        return 0
    t0 = time.time()
    if not os.path.exists(args.bam):
        sys.exit(f"BAM niet gevonden: {args.bam}")
    if args.reference and not os.path.exists(args.reference):
        sys.exit(f"Referentie-FASTA niet gevonden: {args.reference}")

    # Referentiewaarden van qc.watch eerst ophalen, zodat een tikfout in de soortnaam direct opvalt
    qc_ref, qc_error = None, None
    if args.species:
        try:
            qc_ref = load_qc_reference(args.species, args.qc_scheme, args.qc_dir)
            print(f"qc.watch-referentie geladen: {qc_ref['species']} ({args.qc_scheme})", file=sys.stderr)
        except urllib.error.HTTPError as e:
            qc_error = (f"Soort '{args.species}' niet gevonden op qc.watch (HTTP {e.code}). "
                        f"Bekijk de geldige namen met --list-species.")
        except (urllib.error.URLError, OSError, KeyError, csv.Error) as e:
            qc_error = f"Kon qc.watch-gegevens voor '{args.species}' niet laden: {e}"
        if qc_error:
            print("Waarschuwing: " + qc_error, file=sys.stderr)
    index = find_index(args.bam, args.index)

    bam = pysam.AlignmentFile(args.bam, "rb", index_filename=index)
    if not bam.has_index():
        sys.exit("Index kon niet geladen worden.")
    lengths = dict(zip(bam.references, bam.lengths))

    idx_stats = {s.contig: (s.mapped, s.unmapped) for s in bam.get_index_statistics()}
    unplaced_unmapped = bam.nocoordinate
    try:
        sort_order = bam.header.to_dict().get("HD", {}).get("SO", "onbekend")
    except Exception:
        sort_order = "onbekend"
    bam.close()

    contigs = list(lengths)
    if args.contigs:
        wanted = [c.strip() for c in args.contigs.split(",") if c.strip()]
        missing = [c for c in wanted if c not in lengths]
        if missing:
            sys.exit(f"Contig(s) niet in BAM-header: {', '.join(missing)}")
        contigs = wanted
    contigs = [c for c in contigs if lengths[c] >= args.min_contig_length]
    if not contigs:
        sys.exit("Geen contigs over na filtering.")

    regions_by_contig = None
    if args.bed:
        regions_by_contig = read_bed(args.bed, {c: lengths[c] for c in contigs})
        contigs = [c for c in contigs if c in regions_by_contig]

    tasks = []
    for c in contigs:
        mapped = idx_stats.get(c, (0, 0))[0]
        if regions_by_contig is not None:
            regs = regions_by_contig[c]
            intervals = merge_intervals(regs)
        else:
            regs, intervals = [], [(0, lengths[c])]
        tasks.append((c, lengths[c], mapped, intervals, regs))
    tasks_sorted = sorted(tasks, key=lambda t: -sum(e - s for s, e in t[3]))

    opts = {
        "max_depth": args.max_depth, "window": args.window, "thresholds": args.thresholds,
        "bins": args.bins, "exclude_flags": args.exclude_flags, "min_mapq": args.min_mapq,
    }
    total_bp = sum(sum(e - s for s, e in t[3]) for t in tasks)
    print(f"Analyse van {len(tasks)} contig(s), {total_bp:,} bp, met {args.processes} proces(sen)…",
          file=sys.stderr)

    results = {}
    done_bp = 0
    def progress(res):
        nonlocal done_bp
        results[res["name"]] = res
        done_bp += int(res["hist"].sum())
        pct = 100 * done_bp / total_bp if total_bp else 100
        print(f"\r  {len(results)}/{len(tasks)} contigs  ({pct:5.1f}%)  {res['name'][:30]:<30}",
              end="", file=sys.stderr, flush=True)

    if args.processes > 1:
        with Pool(args.processes, initializer=_init_worker, initargs=(args.bam, index, opts)) as pool:
            for res in pool.imap_unordered(process_contig, tasks_sorted):
                progress(res)
    else:
        _init_worker(args.bam, index, opts)
        for t in tasks_sorted:
            progress(process_contig(t))
    print(file=sys.stderr)

    # ---- Aggregeren ---------------------------------------------------------
    thr = args.thresholds
    g_hist = np.zeros(args.max_depth + 1, dtype=np.int64)
    g_sum = g_sq = 0.0
    g_max = 0
    contig_rows = []
    for c in contigs:
        res = results[c]
        g_hist += res["hist"]
        g_sum += res["sum"]
        g_sq += res["sumsq"]
        g_max = max(g_max, res["max"])
        st = hist_stats(res["hist"], res["sum"], res["sumsq"], res["max"], thr)
        mapped, unmapped = idx_stats.get(c, (0, 0))
        contig_rows.append({
            "name": c, "length": lengths[c], "bases": st["bases"], "mapped": mapped, "unmapped": unmapped,
            "mean": r(st["mean"]), "median": st["median"], "sd": r(st["sd"]), "max": st["max"],
            "pct_ge": [r(x) for x in st["pct_ge"]], "uniformity": r(st["uniformity"]),
        })
    g = hist_stats(g_hist, g_sum, g_sq, g_max, thr)

    # ---- Leeslengte (N50/N90) ---------------------------------------------------
    rl = np.zeros(1, dtype=np.int64)
    for c in contigs:
        h = results[c]["rl_hist"]
        if h.size > rl.size:
            rl = np.pad(rl, (0, h.size - rl.size))
        rl[:h.size] += h
    n_reads = int(rl.sum())
    read_bases = float((np.arange(rl.size) * rl).sum())
    rnx = nx_hist(rl)
    read_stats = {
        "n": n_reads, "bases": read_bases,
        "mean": r(read_bases / n_reads, 1) if n_reads else None,
        "n50": rnx[0.5], "n90": rnx[0.9],
        "max": int(np.nonzero(rl)[0][-1]) if n_reads else 0,
        "min": int(np.nonzero(rl)[0][0]) if n_reads else 0,
    }

    # ---- Referentie / assemblage uit de BAM-header ---------------------------------
    all_lengths = list(lengths.values())
    anx = nx_lengths(all_lengths)
    gc_pct, gc_note = None, None
    if args.reference:
        print(f"GC-gehalte bepalen uit {args.reference}…", file=sys.stderr)
        gc_pct, fa_lens = fasta_gc(args.reference)
        common = set(fa_lens) & set(lengths)
        if not common:
            gc_note = "Geen enkele sequentienaam uit de FASTA komt voor in de BAM-header; controleer de referentie."
        elif any(fa_lens[c] != lengths[c] for c in common) or len(common) < len(lengths):
            gc_note = "De FASTA wijkt af van de BAM-header (andere namen of lengtes); GC is berekend over de hele FASTA."
        if gc_note:
            print("Waarschuwing: " + gc_note, file=sys.stderr)
    assembly = {
        "size": int(sum(all_lengths)), "n_contigs": len(all_lengths), "longest": int(max(all_lengths)),
        "n50": anx[0.5][0], "l50": anx[0.5][1], "n90": anx[0.9][0], "l90": anx[0.9][1],
        "gc": r(gc_pct, 2), "gc_note": gc_note,
    }

    # ---- Vergelijking met qc.watch ------------------------------------------------------
    qc = None
    if qc_ref:
        rows = compare_qc(qc_ref, assembly, assembly["gc"])
        exp_size = (qc_ref["summary"].get("Genome_Size") or {}).get("median")
        cov = None
        if exp_size and args.bed is None:
            covered = g["bases"] - int(g_hist[0])
            cov = {
                "expected_size": exp_size,
                "covered_bp": covered,
                "breadth_vs_expected": r(100.0 * covered / exp_size),
                "depth_vs_expected": r(g_sum / exp_size),
                "ref_vs_expected": r(100.0 * assembly["size"] / exp_size),
            }
        warnings = []
        if exp_size and not 0.5 <= assembly["size"] / exp_size <= 2:
            warnings.append(f"De referentie ({assembly['size']:,} bp) is veel groter of kleiner dan de verwachte "
                            f"genoomgrootte van {qc_ref['species']} ({exp_size:,.0f} bp). "
                            f"Klopt de soort, en is de referentie een bacterieel genoom?")
        if args.bed:
            warnings.append("Met --bed wordt de coverage t.o.v. het verwachte genoom niet berekend.")
        qc = {k: qc_ref[k] for k in ("species", "scheme", "url", "data_url", "n_genomes")}
        qc.update({"rows": rows, "coverage": cov, "warnings": warnings})
        for w in warnings:
            print("Waarschuwing: " + w, file=sys.stderr)
        qc["counts"] = {st: sum(1 for x in rows if x["status"] == st) for st in ("PASS", "WARN", "FAIL")}

    # Depth-profielen voor de langste contigs
    plot_contigs = sorted(contigs, key=lambda c: -results[c]["hist"].sum())[:args.max_plot_contigs]
    plot_set = set(plot_contigs)
    tracks = {}
    for c in contigs:
        if c not in plot_set:
            continue
        res = results[c]
        with np.errstate(invalid="ignore", divide="ignore"):
            means = res["bin_sum"] / res["bin_cnt"]
        tracks[c] = {
            "binsize": res["binsize"],
            "mean": [None if not math.isfinite(v) else round(float(v), 2) for v in means],
        }
    for row in contig_rows:
        row["plot"] = row["name"] in plot_set

    # Regio's (BED)
    region_rows, region_summary = [], None
    if regions_by_contig is not None:
        for c in contigs:
            res = results[c]
            for j, (s, e, nm) in enumerate(regions_by_contig[c]):
                ln = e - s
                region_rows.append({
                    "contig": c, "start": s, "end": e, "name": nm, "length": ln,
                    "mean": r(res["reg_sum"][j] / ln), "min": int(res["reg_min"][j]),
                    "pct_ge": [r(100.0 * x / ln) for x in res["reg_ge"][j]],
                })
        region_rows.sort(key=lambda x: (x["mean"], x["contig"], x["start"]))
        region_summary = {
            "n": len(region_rows),
            "bp": sum(x["length"] for x in region_rows),
            "full_at": [sum(1 for x in region_rows if x["pct_ge"][k] >= 100.0) for k in range(len(thr))],
            "zero": sum(1 for x in region_rows if x["mean"] == 0),
        }

    if args.tsv_prefix:
        write_tsv(args.tsv_prefix, thr, contig_rows, region_rows, assembly, read_stats, qc)

    # Histogram inkorten tot de laatste niet-lege depth
    nz = np.nonzero(g_hist)[0]
    hist_list = g_hist[: (nz[-1] + 1 if nz.size else 1)].tolist()

    total_mapped = sum(v[0] for v in idx_stats.values())
    total_unmapped = sum(v[1] for v in idx_stats.values()) + unplaced_unmapped
    flag_names = [n for bit, n in ((FLAG_UNMAP, "unmapped"), (FLAG_SECONDARY, "secondary"),
                                   (FLAG_QCFAIL, "QC-fail"), (FLAG_DUP, "duplicaten"),
                                   (0x800, "supplementary"), (0x1, "paired"), (0x2, "proper pair"))
                  if args.exclude_flags & bit]

    data = {
        "meta": {
            "title": args.title or f"Depth & coverage – {os.path.basename(args.bam)}",
            "bam": os.path.abspath(args.bam),
            "index": os.path.abspath(index),
            "bed": os.path.abspath(args.bed) if args.bed else None,
            "generated": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
            "runtime_s": None,
            "version": __version__,
            "mode": "bed" if args.bed else "genome",
            "min_mapq": args.min_mapq,
            "exclude_flags": f"0x{args.exclude_flags:X}",
            "exclude_names": flag_names,
            "max_depth": args.max_depth,
            "sort_order": sort_order,
            "n_contigs_header": len(lengths),
        },
        "thresholds": thr,
        "summary": {
            "bases": g["bases"], "mean": r(g["mean"]), "median": g["median"], "sd": r(g["sd"]),
            "max": g["max"], "pct_ge": [r(x) for x in g["pct_ge"]], "uniformity": r(g["uniformity"]),
            "mapped_reads": total_mapped, "unmapped_reads": total_unmapped,
            "n_contigs": len(contigs),
        },
        "hist": hist_list,
        "contigs": contig_rows,
        "plot_contigs": [c for c in contigs if c in plot_set],
        "tracks": tracks,
        "regions": region_rows[:MAX_REGIONS_IN_HTML],
        "region_summary": region_summary,
        "assembly": assembly,
        "reads": read_stats,
        "qc": qc,
        "qc_error": qc_error,
    }
    data["meta"]["runtime_s"] = round(time.time() - t0, 1)

    out = args.output or (os.path.splitext(os.path.basename(args.bam))[0] + ".coverage.html")
    try:
        with open(out, "w", encoding="utf-8") as fh:
            fh.write(render_html(data))
    except PermissionError:
        sys.exit(f"Geen schrijfrechten voor {out}. In Docker: start de container met "
                 f"--user $(id -u):$(id -g) of kies met -o een schrijfbare map.")

    s = data["summary"]
    print(f"Gemiddelde depth: {s['mean']}x   mediaan: {s['median']}x", file=sys.stderr)
    for t, pc in zip(thr, s["pct_ge"]):
        print(f"  ≥{t}x: {pc:.2f}%", file=sys.stderr)
    print(f"Referentie: {assembly['size']:,} bp in {assembly['n_contigs']} contigs, "
          f"N50 {assembly['n50']:,} bp, N90 {assembly['n90']:,} bp", file=sys.stderr)
    if read_stats["n"]:
        print(f"Reads: {read_stats['n']:,}, leeslengte N50 {read_stats['n50']:,} bp, N90 {read_stats['n90']:,} bp",
              file=sys.stderr)
    if qc:
        print(f"qc.watch ({qc['species']}):", file=sys.stderr)
        for row in qc["rows"]:
            v = "–" if row["value"] is None else f"{row['value']:,}"
            print(f"  {row['label']:<28} {v:>14}   {row['status'] or 'n.v.t.'}", file=sys.stderr)
        if qc["coverage"]:
            c = qc["coverage"]
            print(f"  Coverage t.o.v. verwacht genoom: {c['breadth_vs_expected']}% gedekt, "
                  f"~{c['depth_vs_expected']}x depth", file=sys.stderr)
    print(f"Rapport geschreven naar: {out}  ({data['meta']['runtime_s']} s)", file=sys.stderr)
    return 0


def write_tsv(prefix, thr, contig_rows, region_rows, assembly, read_stats, qc):
    thr_cols = [f"pct_ge_{t}x" for t in thr]
    with open(prefix + ".contigs.tsv", "w") as fh:
        fh.write("\t".join(["contig", "length", "analysed_bp", "mapped_reads", "mean_depth",
                            "median_depth", "sd", "max_depth", "pct_ge_0.2xmean"] + thr_cols) + "\n")
        for c in contig_rows:
            fh.write("\t".join(map(str, [c["name"], c["length"], c["bases"], c["mapped"], c["mean"],
                                         c["median"], c["sd"], c["max"], c["uniformity"]] + c["pct_ge"])) + "\n")
    if region_rows:
        with open(prefix + ".regions.tsv", "w") as fh:
            fh.write("\t".join(["contig", "start", "end", "name", "length", "mean_depth", "min_depth"]
                               + thr_cols) + "\n")
            for x in sorted(region_rows, key=lambda x: (x["contig"], x["start"])):
                fh.write("\t".join(map(str, [x["contig"], x["start"], x["end"], x["name"], x["length"],
                                             x["mean"], x["min"]] + x["pct_ge"])) + "\n")
    with open(prefix + ".summary.tsv", "w") as fh:
        fh.write("metric\tvalue\n")
        for k in ("size", "n_contigs", "longest", "n50", "l50", "n90", "l90", "gc"):
            fh.write(f"assembly_{k}\t{assembly[k]}\n")
        for k in ("n", "bases", "mean", "n50", "n90", "min", "max"):
            fh.write(f"reads_{k}\t{read_stats[k]}\n")
    if qc:
        with open(prefix + ".qcwatch.tsv", "w") as fh:
            fh.write("species\tmetric\tvalue\tspecies_median\tfail_below\twarn_below\twarn_above\tfail_above\tstatus\n")
            for x in qc["rows"]:
                fh.write("\t".join("" if v is None else str(v) for v in (
                    qc["species"], x["metric"], x["value"], x["median"], x.get("fail_lo"), x.get("warn_lo"),
                    x.get("warn_hi"), x.get("fail_hi"), x["status"])) + "\n")
            if qc["coverage"]:
                for k, v in qc["coverage"].items():
                    fh.write(f"{qc['species']}\t{k}\t{v}\t\t\t\t\t\t\n")
    names = [".contigs.tsv", ".summary.tsv"] + ([".regions.tsv"] if region_rows else []) + ([".qcwatch.tsv"] if qc else [])
    print("TSV geschreven: " + ", ".join(prefix + n for n in names), file=sys.stderr)


# --------------------------------------------------------------------------- #
# HTML
# --------------------------------------------------------------------------- #
def render_html(data):
    payload = json.dumps(data, separators=(",", ":"), allow_nan=False)
    payload = payload.replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")
    return (HTML_TEMPLATE
            .replace("__TITLE__", html.escape(data["meta"]["title"]))
            .replace("__DATA__", payload))


HTML_TEMPLATE = r"""<!doctype html>
<html lang="nl">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
:root {
  color-scheme: light;
  --page: #f9f9f9; --surface: #ffffff;
  --ink: #191919; --ink-2: #666666;
  --grid: #e7e7e7; --axis: #c2c2c2; --border: rgba(11,11,11,0.10);
  --series: #257de0; --series-fill: rgba(37,125,224,0.14); --series-hover: #1b64be;
  --ref: #f47230;
  --good: #006c10; --warn-bg: #fff4d6; --bad: #c22e2f;
  --st-good: #0aac23; --st-warn: #fbb315; --st-crit: #dc3c3d;
  --z-pass: rgba(10,172,35,0.16); --z-warn: rgba(251,179,21,0.30); --z-fail: rgba(220,60,61,0.18);
}
@media (prefers-color-scheme: dark) {
  :root:not([data-theme="light"]) {
    color-scheme: dark;
    --page: #0b0b0b; --surface: #191919;
    --ink: #efefef; --ink-2: #9c9c9c;
    --grid: #303030; --axis: #474747; --border: rgba(255,255,255,0.10);
    --series: #338ced; --series-fill: rgba(51,140,237,0.20); --series-hover: #6aabf1;
    --ref: #e76624;
    --good: #53c556; --warn-bg: #3a2f10; --bad: #eb6263;
    --z-pass: rgba(10,172,35,0.22); --z-warn: rgba(251,179,21,0.26); --z-fail: rgba(220,60,61,0.26);
  }
}
:root[data-theme="dark"] {
  color-scheme: dark;
  --page: #0b0b0b; --surface: #191919;
  --ink: #efefef; --ink-2: #9c9c9c;
  --grid: #303030; --axis: #474747; --border: rgba(255,255,255,0.10);
  --series: #338ced; --series-fill: rgba(51,140,237,0.20); --series-hover: #6aabf1;
  --ref: #e76624;
  --good: #53c556; --warn-bg: #3a2f10; --bad: #eb6263;
  --z-pass: rgba(10,172,35,0.22); --z-warn: rgba(251,179,21,0.26); --z-fail: rgba(220,60,61,0.26);
}
* { box-sizing: border-box; }
[hidden] { display: none !important; }
body { margin: 0; background: var(--page); color: var(--ink);
  font: 14px/1.45 system-ui, -apple-system, "Segoe UI", sans-serif; }
main { max-width: 1180px; margin: 0 auto; padding: 28px 16px 48px; }
header h1 { font-size: 22px; margin: 0 0 4px; font-weight: 650; overflow-wrap: anywhere; }
header .sub { color: var(--ink-2); font-size: 13px; overflow-wrap: anywhere; }
.tiles { display: grid; grid-template-columns: repeat(auto-fit, minmax(150px, 1fr)); gap: 12px; margin: 22px 0; }
.tile { background: var(--surface); border: 1px solid var(--border); border-radius: 10px; padding: 14px 16px; }
.tile .k { color: var(--ink-2); font-size: 12px; }
.tile .v { font-size: 26px; font-weight: 650; margin-top: 2px; }
.tile .s { font-size: 12px; color: var(--ink-2); margin-top: 2px; }
.grid2 { display: grid; grid-template-columns: 1fr 1fr; gap: 16px; }
@media (max-width: 860px) { .grid2 { grid-template-columns: 1fr; } }
.card { background: var(--surface); border: 1px solid var(--border); border-radius: 10px;
  padding: 16px 18px; margin-bottom: 16px; min-width: 0; }
.card h2 { font-size: 15px; margin: 0; font-weight: 650; }
.card .desc { color: var(--ink-2); font-size: 12.5px; margin: 2px 0 10px; }
.controls { display: flex; flex-wrap: wrap; gap: 10px 18px; align-items: center; margin-bottom: 8px;
  font-size: 13px; color: var(--ink-2); }
.controls select { font: inherit; color: var(--ink); background: var(--surface);
  border: 1px solid var(--axis); border-radius: 6px; padding: 4px 8px; max-width: 100%; }
.controls label { display: inline-flex; gap: 6px; align-items: center; cursor: pointer; }
.chart { width: 100%; position: relative; }
.chart svg { display: block; width: 100%; overflow: visible; }
.chart text { fill: var(--ink-2); font-size: 11px; font-variant-numeric: tabular-nums; }
.chart .gridl { stroke: var(--grid); stroke-width: 1; }
.chart .axisl { stroke: var(--axis); stroke-width: 1; }
.chart .line { fill: none; stroke: var(--series); stroke-width: 2; stroke-linejoin: round; }
.chart .area { fill: var(--series-fill); stroke: none; }
.chart .bar { fill: var(--series); }
.chart .bar.hl { fill: var(--series-hover); }
.chart .ref { stroke: var(--ref); stroke-width: 1.5; stroke-dasharray: 5 4; }
.chart .reflabel { fill: var(--ink); font-weight: 600; }
.chart .cross { stroke: var(--ink-2); stroke-width: 1; }
.chart .dot { fill: var(--series); stroke: var(--surface); stroke-width: 2; }
.chart .lbl { fill: var(--ink); font-weight: 600; }
.chart .lbl, .chart .reflabel { paint-order: stroke; stroke: var(--surface); stroke-width: 4px; stroke-linejoin: round; }
.legend { display: flex; gap: 16px; flex-wrap: wrap; font-size: 12px; color: var(--ink-2); margin-top: 6px; }
.legend i { display: inline-block; width: 16px; height: 0; border-top: 2px solid var(--series);
  vertical-align: middle; margin-right: 6px; }
.legend i.ref { border-top: 2px dashed var(--ref); }
#tip { position: fixed; pointer-events: none; z-index: 10; background: var(--surface); color: var(--ink);
  border: 1px solid var(--border); box-shadow: 0 4px 16px rgba(0,0,0,.14); border-radius: 8px;
  padding: 8px 10px; font-size: 12px; display: none; max-width: 280px; }
#tip .tv { font-weight: 650; font-size: 14px; }
#tip .tl { color: var(--ink-2); }
.tablewrap { overflow-x: auto; max-height: 560px; overflow-y: auto; border: 1px solid var(--border); border-radius: 8px; }
table { border-collapse: collapse; width: 100%; font-size: 12.5px; font-variant-numeric: tabular-nums; }
th, td { padding: 6px 10px; text-align: right; white-space: nowrap; border-bottom: 1px solid var(--grid); }
th:first-child, td:first-child { text-align: left; position: sticky; left: 0; background: var(--surface); }
thead th { position: sticky; top: 0; background: var(--surface); color: var(--ink-2); font-weight: 600;
  cursor: pointer; user-select: none; z-index: 1; }
thead th:first-child { z-index: 2; }
thead th:hover { color: var(--ink); }
thead th[aria-sort="ascending"]::after { content: " ▲"; }
thead th[aria-sort="descending"]::after { content: " ▼"; }
td.lo { color: var(--bad); font-weight: 600; }
td.thr { color: var(--ink-2); white-space: normal; min-width: 180px; max-width: 300px; text-align: left; font-size: 12px; }
td.full { color: var(--good); }
.note { color: var(--ink-2); font-size: 12px; margin-top: 8px; }
dl.meta { display: grid; grid-template-columns: max-content 1fr; gap: 4px 16px; margin: 0; font-size: 12.5px; }
dl.meta dt { color: var(--ink-2); }
dl.meta dd { margin: 0; overflow-wrap: anywhere; }
.mini { display: grid; grid-template-columns: repeat(auto-fit, minmax(118px, 1fr)); gap: 14px 16px; }
.mini .k { color: var(--ink-2); font-size: 12px; }
.mini .v { font-size: 19px; font-weight: 650; }
.mini .s { color: var(--ink-2); font-size: 11.5px; }
.st { display: inline-flex; gap: 6px; align-items: center; font-weight: 600; }
.st .ic { width: 18px; height: 18px; border-radius: 50%; display: inline-grid; place-items: center;
  font-size: 11px; font-weight: 800; color: #fff; }
.st.PASS .ic { background: var(--st-good); }
.st.WARN .ic { background: var(--st-warn); color: #0b0b0b; }
.st.FAIL .ic { background: var(--st-crit); }
.st.NA { color: var(--ink-2); font-weight: 500; }
.qcsum { display: flex; flex-wrap: wrap; gap: 8px 20px; margin: 4px 0 12px; font-size: 13px; }
.alert { background: var(--warn-bg); border-radius: 8px; padding: 8px 12px; margin: 0 0 12px; font-size: 13px; }
.zone-pass { fill: var(--z-pass); } .zone-warn { fill: var(--z-warn); } .zone-fail { fill: var(--z-fail); }
.bullet { display: block; }
.bullet .val { fill: var(--ink); }
.bullet .med { stroke: var(--ink-2); stroke-width: 1.5; stroke-dasharray: 2 2; }
.zlegend { display: flex; gap: 14px; flex-wrap: wrap; font-size: 12px; color: var(--ink-2); margin-top: 8px; }
.zlegend i { display: inline-block; width: 14px; height: 10px; border-radius: 2px; vertical-align: middle; margin-right: 5px; }
.zlegend i.val { width: 3px; height: 14px; background: var(--ink); border-radius: 0; }
.zlegend i.med { width: 0; height: 14px; border-left: 1.5px dashed var(--ink-2); border-radius: 0; }
a { color: var(--series); }
.btn { font: inherit; font-size: 12px; color: var(--ink); background: var(--surface); border: 1px solid var(--axis);
  border-radius: 6px; padding: 4px 10px; cursor: pointer; }
</style>
</head>
<body>
<main>
<header>
  <h1 id="title"></h1>
  <div class="sub" id="subtitle"></div>
</header>

<section class="tiles" id="tiles"></section>

<section class="card" id="qcCard" hidden>
  <h2 id="qcTitle"></h2>
  <p class="desc" id="qcDesc"></p>
  <div id="qcAlerts"></div>
  <div class="qcsum" id="qcSum"></div>
  <div class="mini" id="qcCov" style="margin-bottom:14px"></div>
  <div class="tablewrap"><table id="qcTable"></table></div>
  <div class="zlegend" id="qcLegend">
    <span><i class="zone-pass" style="background:var(--z-pass)"></i>PASS</span>
    <span><i style="background:var(--z-warn)"></i>WARN</span>
    <span><i style="background:var(--z-fail)"></i>FAIL</span>
    <span><i class="val"></i>Dit sample</span>
    <span><i class="med"></i>Mediaan van de soort</span>
  </div>
  <p class="note" id="qcNote"></p>
</section>

<div class="grid2">
  <section class="card">
    <h2>Referentie (BAM-header)</h2>
    <p class="desc">De contigs waarop gemapt is. Is dat een assemblage van dit sample, dan zijn dit de assemblage-statistieken.</p>
    <div class="mini" id="asmStats"></div>
  </section>
  <section class="card">
    <h2>Reads</h2>
    <p class="desc">Primaire reads die door de filters komen (geen supplementary alignments).</p>
    <div class="mini" id="readStats"></div>
  </section>
</div>

<div class="grid2">
  <section class="card">
    <h2>Coverage-breedte</h2>
    <p class="desc">Percentage van de <span class="scope"></span> met minstens X reads diep.</p>
    <div class="chart" id="cumChart"></div>
  </section>
  <section class="card">
    <h2>Depth-verdeling</h2>
    <p class="desc">Aandeel van de <span class="scope"></span> per depth.</p>
    <div class="controls"><label><input type="checkbox" id="histZero"> 0× meetellen</label></div>
    <div class="chart" id="histChart"></div>
  </section>
</div>

<section class="card">
  <h2>Depth langs het contig</h2>
  <p class="desc">Gemiddelde depth per bin. De stippellijn is de gemiddelde depth van het contig.</p>
  <div class="controls">
    <label>Contig <select id="trackSel"></select></label>
    <label><input type="checkbox" id="trackClip" checked> Pieken afkappen (p99)</label>
  </div>
  <div class="chart" id="trackChart"></div>
  <div class="legend"><span><i></i>Gemiddelde depth per bin</span><span><i class="ref"></i>Contig-gemiddelde</span></div>
</section>

<section class="card" id="contigBarCard">
  <h2>Gemiddelde depth per contig</h2>
  <p class="desc">Klik op een balk om het depth-profiel van dat contig te bekijken.</p>
  <div class="chart" id="contigChart"></div>
</section>

<section class="card">
  <h2>Statistieken per contig</h2>
  <p class="desc">Klik op een kolomkop om te sorteren.</p>
  <div class="tablewrap"><table id="contigTable"></table></div>
</section>

<section class="card" id="regionCard" hidden>
  <h2>Doelregio's met de laagste depth</h2>
  <p class="desc" id="regionDesc"></p>
  <div class="tablewrap"><table id="regionTable"></table></div>
</section>

<section class="card">
  <h2>Instellingen</h2>
  <dl class="meta" id="meta"></dl>
</section>
</main>
<div id="tip" role="status"></div>

<script type="application/json" id="data">__DATA__</script>
<script>
(function () {
"use strict";
const D = JSON.parse(document.getElementById("data").textContent);
const S = D.summary, T = D.thresholds, M = D.meta;
const NS = "http://www.w3.org/2000/svg";
const nf = (v, d = 0) => v == null ? "–" : Number(v).toLocaleString("nl-NL", {minimumFractionDigits: d, maximumFractionDigits: d});
const pf = v => v == null ? "–" : nf(v, v >= 99.995 || v === 0 ? 0 : 2) + "%";
const bp = v => v >= 1e9 ? nf(v / 1e9, 2) + " Gb" : v >= 1e6 ? nf(v / 1e6, 2) + " Mb" : v >= 1e3 ? nf(v / 1e3, 1) + " kb" : nf(v) + " bp";
const scopeWord = M.mode === "bed" ? "doelregio-basen" : "genoombasen";
document.querySelectorAll(".scope").forEach(e => e.textContent = scopeWord);

function el(tag, attrs, parent) {
  const e = document.createElementNS(NS, tag);
  for (const k in attrs || {}) e.setAttribute(k, attrs[k]);
  if (parent) parent.appendChild(e);
  return e;
}
function txt(parent, x, y, s, attrs) {
  const t = el("text", Object.assign({x, y}, attrs || {}), parent);
  t.textContent = s;
  return t;
}
function niceTicks(lo, hi, n) {
  if (hi <= lo) hi = lo + 1;
  const raw = (hi - lo) / n, mag = Math.pow(10, Math.floor(Math.log10(raw)));
  const step = [1, 2, 2.5, 5, 10].map(m => m * mag).find(s => s >= raw);
  const out = [];
  const end = Math.ceil(hi / step - 1e-9) * step;
  for (let v = Math.ceil(lo / step) * step; v <= end + 1e-9; v += step) out.push(+v.toFixed(10));
  return {ticks: out, step};
}

// ---- Tooltip --------------------------------------------------------------
const tip = document.getElementById("tip");
function showTip(ev, value, lines) {
  tip.replaceChildren();
  const v = document.createElement("div"); v.className = "tv"; v.textContent = value; tip.appendChild(v);
  for (const l of lines) { const d = document.createElement("div"); d.className = "tl"; d.textContent = l; tip.appendChild(d); }
  tip.style.display = "block";
  const r = tip.getBoundingClientRect();
  let x = ev.clientX + 14, y = ev.clientY + 14;
  if (x + r.width > innerWidth - 8) x = ev.clientX - r.width - 14;
  if (y + r.height > innerHeight - 8) y = ev.clientY - r.height - 14;
  tip.style.left = Math.max(8, x) + "px"; tip.style.top = Math.max(8, y) + "px";
}
function hideTip() { tip.style.display = "none"; }

// ---- Generieke XY-grafiek (lijn/area of staven) ---------------------------
// o: {x:[], y:[], type:"line"|"bar", xMin, xMax, yMax, xFmt, yFmt, xTitle, yTitle,
//     tip:(i)=>[value, ...lines], ref:{y,label}, marks:[{x,y,label}], height, barW, onClick}
function xyChart(host, o) {
  host.replaceChildren();
  const W = Math.max(280, host.clientWidth), H = o.height || 260;
  const m = {l: 52, r: 16, t: 14, b: 40};
  const pw = W - m.l - m.r, ph = H - m.t - m.b;
  const svg = el("svg", {viewBox: `0 0 ${W} ${H}`, height: H, role: "img", "aria-label": o.aria || ""}, host);
  const xMin = o.xMin ?? 0, xMax = o.xMax;
  let yMax = o.yMax;
  if (yMax == null) yMax = Math.max(1e-9, ...o.y.filter(v => v != null));
  const yt = niceTicks(0, yMax, 5); yMax = yt.ticks[yt.ticks.length - 1] || yMax;
  const X = v => m.l + (v - xMin) / (xMax - xMin || 1) * pw;
  const Y = v => m.t + ph - Math.min(v, yMax) / yMax * ph;
  const g = el("g", {}, svg);
  for (const t of yt.ticks) {
    el("line", {x1: m.l, x2: m.l + pw, y1: Y(t), y2: Y(t), class: t === 0 ? "axisl" : "gridl"}, g);
    txt(g, m.l - 8, Y(t) + 4, o.yFmt ? o.yFmt(t) : nf(t), {"text-anchor": "end"});
  }
  const xt = niceTicks(xMin, xMax, Math.max(2, Math.floor(pw / 90)));
  for (const t of xt.ticks) {
    if (t < xMin || t > xMax) continue;
    el("line", {x1: X(t), x2: X(t), y1: m.t + ph, y2: m.t + ph + 4, class: "axisl"}, g);
    txt(g, X(t), m.t + ph + 16, o.xFmt ? o.xFmt(t, xt.step) : nf(t), {"text-anchor": "middle"});
  }
  if (o.xTitle) txt(g, m.l + pw / 2, H - 4, o.xTitle, {"text-anchor": "middle"});
  if (o.yTitle) txt(g, 12, m.t + ph / 2, o.yTitle, {"text-anchor": "middle", transform: `rotate(-90 12 ${m.t + ph / 2})`});

  const n = o.x.length;
  let bars = [];
  if (o.type === "bar") {
    const bw = Math.max(1, (o.barW || 1) / (xMax - xMin) * pw - (pw / n > 4 ? 2 : 0));
    const rad = Math.min(4, bw / 2);
    for (let i = 0; i < n; i++) {
      const v = o.y[i]; if (!v) { bars.push(null); continue; }
      const x0 = X(o.x[i]) + (pw / n > 4 ? 1 : 0), y0 = Y(v), h = m.t + ph - y0;
      const r = Math.min(rad, h);
      const d = `M${x0},${m.t + ph}V${y0 + r}Q${x0},${y0} ${x0 + r},${y0}H${x0 + bw - r}Q${x0 + bw},${y0} ${x0 + bw},${y0 + r}V${m.t + ph}Z`;
      bars.push(el("path", {d, class: "bar"}, g));
    }
  } else {
    let dl = "", da = "", seg = [];
    const singles = [];
    const flush = () => {
      if (!seg.length) return;
      if (seg.length === 1) singles.push(seg[0]);
      dl += "M" + seg.map(p => p.join(",")).join("L");
      da += `M${seg[0][0]},${m.t + ph}L` + seg.map(p => p.join(",")).join("L") + `L${seg[seg.length - 1][0]},${m.t + ph}Z`;
      seg = [];
    };
    for (let i = 0; i < n; i++) {
      if (o.y[i] == null) { flush(); continue; }
      seg.push([X(o.x[i]).toFixed(1), Y(o.y[i]).toFixed(1)]);
    }
    flush();
    el("path", {d: da, class: "area"}, g);
    el("path", {d: dl, class: "line"}, g);
    for (const [cx, cy] of singles) el("circle", {cx, cy, r: 2, fill: "var(--series)"}, g);
  }
  if (o.ref && o.ref.y != null && o.ref.y <= yMax) {
    el("line", {x1: m.l, x2: m.l + pw, y1: Y(o.ref.y), y2: Y(o.ref.y), class: "ref"}, g);
    txt(g, m.l + pw - 4, Y(o.ref.y) - 6, o.ref.label, {"text-anchor": "end", class: "reflabel"});
  }
  for (const mk of o.marks || []) {
    if (mk.x < xMin || mk.x > xMax) continue;
    el("circle", {cx: X(mk.x), cy: Y(mk.y), r: 4, class: "dot"}, g);
    if (mk.label) {
      const right = X(mk.x) > m.l + pw - 90;
      txt(g, X(mk.x) + (right ? -8 : 8), Y(mk.y) - 8, mk.label, {class: "lbl", "text-anchor": right ? "end" : "start"});
    }
  }
  // Hover-laag
  const cross = el("line", {y1: m.t, y2: m.t + ph, class: "cross", visibility: "hidden"}, g);
  const dot = el("circle", {r: 4, class: "dot", visibility: "hidden"}, g);
  const hit = el("rect", {x: m.l, y: m.t, width: pw, height: ph, fill: "transparent", tabindex: 0}, svg);
  let last = null;
  function nearest(px) {
    const xv = xMin + (px - m.l) / pw * (xMax - xMin);
    let lo = 0, hi = n - 1;
    while (lo < hi) { const mid = (lo + hi) >> 1; if (o.x[mid] < xv) lo = mid + 1; else hi = mid; }
    if (o.type === "bar") { while (lo > 0 && o.x[lo] > xv) lo--; return lo; }
    if (lo > 0 && Math.abs(o.x[lo - 1] - xv) < Math.abs(o.x[lo] - xv)) lo--;
    return lo;
  }
  function move(ev) {
    const r = svg.getBoundingClientRect();
    const px = (ev.clientX - r.left) * W / r.width;
    const i = nearest(px);
    if (last != null && bars[last]) bars[last].classList.remove("hl");
    last = i;
    if (o.type === "bar") { if (bars[i]) bars[i].classList.add("hl"); }
    else if (o.y[i] != null) {
      cross.setAttribute("x1", X(o.x[i])); cross.setAttribute("x2", X(o.x[i])); cross.setAttribute("visibility", "visible");
      dot.setAttribute("cx", X(o.x[i])); dot.setAttribute("cy", Y(o.y[i])); dot.setAttribute("visibility", "visible");
    } else { cross.setAttribute("visibility", "hidden"); dot.setAttribute("visibility", "hidden"); }
    const [v, ...lines] = o.tip(i);
    showTip(ev, v, lines);
  }
  function leave() {
    hideTip(); cross.setAttribute("visibility", "hidden"); dot.setAttribute("visibility", "hidden");
    if (last != null && bars[last]) bars[last].classList.remove("hl");
  }
  hit.addEventListener("pointermove", move);
  hit.addEventListener("pointerleave", leave);
  hit.addEventListener("blur", leave);
}

// ---- Kerncijfers ---------------------------------------------------------
document.getElementById("title").textContent = M.title;
document.getElementById("subtitle").textContent =
  `${M.bam}  ·  ${M.mode === "bed" ? "doelregio's: " + M.bed.split(/[\\/]/).pop() + "  ·  " : ""}gegenereerd ${M.generated}`;
document.title = M.title;
const tiles = document.getElementById("tiles");
function tile(k, v, small) {
  const d = document.createElement("div"); d.className = "tile";
  const a = document.createElement("div"); a.className = "k"; a.textContent = k;
  const b = document.createElement("div"); b.className = "v"; b.textContent = v;
  d.append(a, b);
  if (small) { const s = document.createElement("div"); s.className = "s"; s.textContent = small; d.appendChild(s); }
  tiles.appendChild(d);
}
tile("Gemiddelde depth", nf(S.mean, 1) + "×", "SD " + nf(S.sd, 1));
tile("Mediane depth", nf(S.median) + "×");
const shownT = T.filter(t => [1, 10, 20, 30].includes(t));
for (const t of (shownT.length ? shownT : T.slice(0, 4))) tile(`Coverage ≥ ${t}×`, pf(S.pct_ge[T.indexOf(t)]));
tile("Uniformiteit", pf(S.uniformity), "basen ≥ 0,2× gemiddelde");
tile(M.mode === "bed" ? "Doelregio" : "Geanalyseerd", bp(S.bases), `${nf(S.n_contigs)} contig${S.n_contigs === 1 ? "" : "s"}`);
tile("Gemapte reads", nf(S.mapped_reads), S.unmapped_reads ? `+ ${nf(S.unmapped_reads)} unmapped` : "");

// ---- Histogram & cumulatief -----------------------------------------------
const H = D.hist, total = H.reduce((a, b) => a + b, 0);
const ge = new Array(H.length + 1).fill(0);
for (let d = H.length - 1; d >= 0; d--) ge[d] = ge[d + 1] + H[d];
function quant(q) { let c = 0; for (let d = 0; d < H.length; d++) { c += H[d]; if (c >= q * total) return d; } return H.length - 1; }
const xCap = Math.max(10, Math.min(Math.ceil(quant(0.99) * 1.1), Math.ceil(S.median * 4 + 10)));
const capped = H.length - 1 > xCap;

function drawCum() {
  const xs = [], ys = [];
  const step = Math.max(1, Math.ceil(xCap / 600));
  for (let d = 0; d <= xCap; d += step) { xs.push(d); ys.push(100 * (ge[d] || 0) / total); }
  const marks = T.filter(t => t > 0 && t <= xCap).map((t, k, arr) => ({
    x: t, y: 100 * (ge[t] || 0) / total,
    label: arr.length <= 5 || [1, 10, 30, 100].includes(t) ? `≥${t}×  ${pf(100 * (ge[t] || 0) / total)}` : ""
  }));
  // Labels die te dicht op elkaar staan weglaten
  let lastX = -1e9;
  const pxPer = (document.getElementById("cumChart").clientWidth - 68) / xCap;
  for (const mk of marks) { if (mk.label && (mk.x - lastX) * pxPer < 110) mk.label = ""; if (mk.label) lastX = mk.x; }
  xyChart(document.getElementById("cumChart"), {
    x: xs, y: ys, xMax: xs[xs.length - 1], yMax: 100, marks,
    yFmt: v => v + "%", xFmt: v => v + "×", xTitle: "Depth (≥ X)",
    aria: "Cumulatieve coverage",
    tip: i => [pf(ys[i]), `van de ${scopeWord} heeft ≥ ${xs[i]}× depth`]
  });
}

const zeroBox = document.getElementById("histZero");
zeroBox.checked = total > 0 && H[0] / total < 0.3;
function drawHist() {
  const withZero = zeroBox.checked;
  const start = withZero ? 0 : 1;
  const span = xCap - start + 1;
  const w = Math.max(1, Math.ceil(span / 120));
  const xs = [], ys = [], lab = [], cnt = [];
  const denom = withZero ? total : total - H[0];
  for (let d = start; d <= xCap; d += w) {
    let c = 0;
    const hiEdge = d + w - 1;
    const last = hiEdge >= xCap;
    for (let k = d; k < (last ? H.length : hiEdge + 1); k++) c += H[k] || 0;
    xs.push(d); cnt.push(c); ys.push(denom ? 100 * c / denom : 0);
    lab.push(last && capped ? `≥ ${d}×` : w === 1 ? `${d}×` : `${d}–${Math.min(hiEdge, xCap)}×`);
    if (last) break;
  }
  xyChart(document.getElementById("histChart"), {
    type: "bar", x: xs, y: ys, xMin: start, xMax: xs[xs.length - 1] + w, barW: w,
    yFmt: v => nf(v, v < 1 && v > 0 ? 1 : 0) + "%", xFmt: v => v + "×", xTitle: "Depth",
    ref: {y: null}, aria: "Depth-histogram",
    tip: i => [pf(ys[i]), `${lab[i]} · ${nf(cnt[i])} basen`]
  });
}
zeroBox.addEventListener("change", drawHist);

// ---- Depth langs contig ----------------------------------------------------
const sel = document.getElementById("trackSel"), clipBox = document.getElementById("trackClip");
const byName = Object.fromEntries(D.contigs.map(c => [c.name, c]));
for (const c of D.plot_contigs) {
  const op = document.createElement("option"); op.value = c; op.textContent = `${c} (${bp(byName[c].length)})`; sel.appendChild(op);
}
function posFmt(v, step) {
  if (step >= 1e6 || v >= 1e7) return nf(v / 1e6, step < 1e6 ? 1 : 0) + " Mb";
  if (step >= 1e3) return nf(v / 1e3, step < 1e3 ? 1 : 0) + " kb";
  return nf(v);
}
function drawTrack() {
  const c = sel.value; if (!c) return;
  const tr = D.tracks[c], bs = tr.binsize, len = byName[c].length;
  const xs = tr.mean.map((_, i) => Math.min(len, i * bs + bs / 2));
  const vals = tr.mean.filter(v => v != null).sort((a, b) => a - b);
  let yMax = null;
  if (clipBox.checked && vals.length) {
    const p99 = vals[Math.floor(0.99 * (vals.length - 1))];
    if (vals[vals.length - 1] > p99 * 1.3) yMax = Math.max(p99 * 1.15, byName[c].mean * 1.5, 1);
  }
  xyChart(document.getElementById("trackChart"), {
    x: xs, y: tr.mean, xMin: 0, xMax: len, yMax, height: 280,
    xFmt: posFmt, yFmt: v => v + "×", xTitle: `Positie op ${c}`,
    ref: {y: byName[c].mean, label: `gem. ${nf(byName[c].mean, 1)}×`}, aria: `Depth langs ${c}`,
    tip: i => {
      const s = i * bs + 1, e = Math.min(len, (i + 1) * bs), v = tr.mean[i];
      return [v == null ? "geen doelregio" : nf(v, 1) + "×", `${c}:${nf(s)}–${nf(e)}`,
              v != null && yMax != null && v > yMax ? "(afgekapt in grafiek)" : ""].filter(Boolean);
    }
  });
}
sel.addEventListener("change", drawTrack);
clipBox.addEventListener("change", drawTrack);

// ---- Staven per contig -------------------------------------------------------
function drawContigBars() {
  const host = document.getElementById("contigChart");
  host.replaceChildren();
  const rows = D.contigs.filter(c => c.plot);
  if (rows.length < 2) { document.getElementById("contigBarCard").hidden = true; return; }
  const W = Math.max(280, host.clientWidth), rowH = 20;
  const labW = Math.min(140, Math.max(...rows.map(r => r.name.length)) * 7 + 12);
  const m = {l: labW, r: 64, t: 8, b: 26}, pw = W - m.l - m.r, H = m.t + m.b + rows.length * rowH;
  const svg = el("svg", {viewBox: `0 0 ${W} ${H}`, height: H, role: "img", "aria-label": "Gemiddelde depth per contig"}, host);
  const xMaxRaw = Math.max(1e-9, ...rows.map(r => r.mean));
  const xt = niceTicks(0, xMaxRaw, Math.max(2, Math.floor(pw / 90)));
  const xMax = xt.ticks[xt.ticks.length - 1];
  const X = v => m.l + v / xMax * pw;
  for (const t of xt.ticks) {
    el("line", {x1: X(t), x2: X(t), y1: m.t, y2: H - m.b, class: t === 0 ? "axisl" : "gridl"}, svg);
    txt(svg, X(t), H - m.b + 16, nf(t) + "×", {"text-anchor": "middle"});
  }
  rows.forEach((r, i) => {
    const y = m.t + i * rowH, bh = rowH - 6, w = Math.max(0, X(r.mean) - m.l);
    const lab = r.name.length > 18 ? r.name.slice(0, 17) + "…" : r.name;
    txt(svg, m.l - 8, y + bh / 2 + 7, lab, {"text-anchor": "end"});
    const rad = Math.min(4, w / 2, bh / 2);
    const bar = el("path", {class: "bar", d: w > 0 ?
      `M${m.l},${y + 3}H${m.l + w - rad}Q${m.l + w},${y + 3} ${m.l + w},${y + 3 + rad}V${y + 3 + bh - rad}Q${m.l + w},${y + 3 + bh} ${m.l + w - rad},${y + 3 + bh}H${m.l}Z` : ""}, svg);
    txt(svg, m.l + w + 6, y + bh / 2 + 7, nf(r.mean, 1) + "×", {class: "lbl"});
    const hit = el("rect", {x: 0, y, width: W, height: rowH, fill: "transparent", tabindex: 0, style: "cursor:pointer"}, svg);
    const on = ev => { bar.classList.add("hl"); showTip(ev, nf(r.mean, 1) + "×", [r.name, `mediaan ${nf(r.median)}× · ≥1×: ${pf(r.pct_ge[T.indexOf(1)] ?? null)}`]); };
    hit.addEventListener("pointermove", on);
    hit.addEventListener("pointerleave", () => { bar.classList.remove("hl"); hideTip(); });
    hit.addEventListener("click", () => { sel.value = r.name; drawTrack(); document.getElementById("trackChart").scrollIntoView({behavior: "smooth", block: "center"}); });
  });
}

// ---- Tabellen ----------------------------------------------------------------
function makeTable(table, cols, rows, initialSort) {
  const thead = document.createElement("thead"), tbody = document.createElement("tbody");
  const tr = document.createElement("tr");
  let sortKey = initialSort ? initialSort[0] : null, dir = initialSort ? initialSort[1] : 1;
  cols.forEach((c, ci) => {
    const th = document.createElement("th"); th.textContent = c.h; th.title = c.title || "";
    th.addEventListener("click", () => { if (sortKey === ci) dir = -dir; else { sortKey = ci; dir = c.num ? -1 : 1; } render(); });
    tr.appendChild(th);
  });
  thead.appendChild(tr); table.replaceChildren(thead, tbody);
  function render() {
    [...tr.children].forEach((th, i) => th.setAttribute("aria-sort", i === sortKey ? (dir > 0 ? "ascending" : "descending") : "none"));
    const data = rows.slice();
    if (sortKey != null) {
      const get = cols[sortKey].v;
      data.sort((a, b) => { const x = get(a), y = get(b); return (x < y ? -1 : x > y ? 1 : 0) * dir; });
    }
    tbody.replaceChildren(...data.map(r => {
      const row = document.createElement("tr");
      for (const c of cols) {
        const td = document.createElement("td");
        td.textContent = c.f ? c.f(c.v(r), r) : c.v(r);
        if (c.cls) { const k = c.cls(c.v(r), r); if (k) td.className = k; }
        row.appendChild(td);
      }
      return row;
    }));
  }
  render();
}
const pctCls = v => v == null ? "" : v >= 99.995 ? "full" : v < 90 ? "lo" : "";
const thrCols = T.map((t, k) => ({h: `≥${t}×`, num: true, v: r => r.pct_ge[k], f: pf, cls: pctCls,
  title: `Percentage basen met depth ≥ ${t}`}));
makeTable(document.getElementById("contigTable"), [
  {h: "Contig", v: r => r.name},
  {h: "Lengte", num: true, v: r => r.length, f: v => nf(v)},
  ...(M.mode === "bed" ? [{h: "Doel-bp", num: true, v: r => r.bases, f: v => nf(v)}] : []),
  {h: "Gemapte reads", num: true, v: r => r.mapped, f: v => nf(v)},
  {h: "Gem. depth", num: true, v: r => r.mean, f: v => nf(v, 2)},
  {h: "Mediaan", num: true, v: r => r.median, f: v => nf(v)},
  {h: "SD", num: true, v: r => r.sd, f: v => nf(v, 2)},
  {h: "Max", num: true, v: r => r.max, f: v => nf(v)},
  ...thrCols,
], D.contigs, null);

if (D.region_summary) {
  const R = D.region_summary;
  document.getElementById("regionCard").hidden = false;
  const k10 = T.indexOf(10) >= 0 ? T.indexOf(10) : 0;
  document.getElementById("regionDesc").textContent =
    `${nf(R.n)} regio's (${bp(R.bp)}). ${nf(R.full_at[k10])} regio's zijn volledig ≥${T[k10]}× gedekt; ` +
    `${nf(R.zero)} regio's hebben geen enkele read. ` +
    (R.n > D.regions.length ? `Hieronder de ${nf(D.regions.length)} regio's met de laagste gemiddelde depth (alle regio's: gebruik --tsv-prefix).` : "");
  makeTable(document.getElementById("regionTable"), [
    {h: "Regio", v: r => r.name},
    {h: "Contig", v: r => r.contig},
    {h: "Start", num: true, v: r => r.start + 1, f: v => nf(v)},
    {h: "Eind", num: true, v: r => r.end, f: v => nf(v)},
    {h: "Lengte", num: true, v: r => r.length, f: v => nf(v)},
    {h: "Gem. depth", num: true, v: r => r.mean, f: v => nf(v, 2)},
    {h: "Min", num: true, v: r => r.min, f: v => nf(v)},
    ...thrCols,
  ], D.regions, [5, 1]);
}

// ---- Referentie & reads ---------------------------------------------------------
function miniStats(host, items) {
  for (const [k, v, sub] of items) {
    const d = document.createElement("div");
    const a = document.createElement("div"); a.className = "k"; a.textContent = k;
    const b = document.createElement("div"); b.className = "v"; b.textContent = v;
    d.append(a, b);
    if (sub) { const c = document.createElement("div"); c.className = "s"; c.textContent = sub; d.appendChild(c); }
    host.appendChild(d);
  }
}
const A = D.assembly, RS = D.reads;
miniStats(document.getElementById("asmStats"), [
  ["Genoomgrootte", bp(A.size), nf(A.size) + " bp"],
  ["Contigs", nf(A.n_contigs)],
  ["N50", bp(A.n50), `L50: ${nf(A.l50)} contig${A.l50 === 1 ? "" : "s"}`],
  ["N90", bp(A.n90), `L90: ${nf(A.l90)} contig${A.l90 === 1 ? "" : "s"}`],
  ["Langste contig", bp(A.longest)],
  ["GC-gehalte", A.gc == null ? "–" : nf(A.gc, 2) + "%", A.gc == null ? "geef --reference op" : (A.gc_note ? "zie waarschuwing" : "")],
]);
miniStats(document.getElementById("readStats"), [
  ["Reads", nf(RS.n)],
  ["Basen in reads", bp(RS.bases)],
  ["Gem. leeslengte", RS.mean == null ? "–" : nf(RS.mean, 1) + " bp"],
  ["Leeslengte N50", nf(RS.n50) + " bp"],
  ["Leeslengte N90", nf(RS.n90) + " bp"],
  ["Langste read", nf(RS.max) + " bp", `kortste: ${nf(RS.min)} bp`],
]);

// ---- Vergelijking met qc.watch ----------------------------------------------------
function fmtMetric(unit, v) {
  if (v == null) return "–";
  if (unit === "bp") return bp(v);
  if (unit === "%") return nf(v, 2) + "%";
  return nf(v);
}
function statusChip(st) {
  const s = document.createElement("span");
  if (!st) { s.className = "st NA"; s.textContent = "n.v.t."; return s; }
  s.className = "st " + st;
  const ic = document.createElement("span"); ic.className = "ic";
  ic.textContent = st === "PASS" ? "✓" : st === "WARN" ? "!" : "✕";
  ic.setAttribute("aria-hidden", "true");
  s.append(ic, document.createTextNode(st));
  return s;
}
function bullet(row) {
  const W = 240, H = 26;
  const vals = [row.fail_lo, row.warn_lo, row.warn_hi, row.fail_hi, row.value, row.median, row.min, row.max]
    .filter(v => v != null && isFinite(v));
  let lo = Math.min(...vals), hi = Math.max(...vals);
  const pad = (hi - lo) * 0.06 || Math.abs(hi) * 0.05 || 1;
  lo = Math.max(0, lo - pad); hi = hi + pad;
  const X = v => (Math.min(hi, Math.max(lo, v)) - lo) / (hi - lo) * W;
  const svg = el("svg", {width: W, height: H, viewBox: `0 0 ${W} ${H}`, class: "bullet", role: "img",
    "aria-label": `${row.label}: bereik van de soort`});
  const zones = [
    [lo, row.fail_lo, "fail"], [row.fail_lo, row.warn_lo, "warn"],
    [row.warn_lo ?? row.fail_lo, row.warn_hi ?? row.fail_hi, "pass"],
    [row.warn_hi, row.fail_hi, "warn"], [row.fail_hi, hi, "fail"],
  ];
  for (const [a, b, z] of zones) {
    const a2 = a == null ? (z === "pass" ? lo : null) : a, b2 = b == null ? (z === "pass" ? hi : null) : b;
    if (a2 == null || b2 == null || b2 <= a2) continue;
    el("rect", {x: X(a2), y: 6, width: Math.max(0, X(b2) - X(a2)), height: 14, class: "zone-" + z}, svg);
  }
  if (row.median != null) el("line", {x1: X(row.median), x2: X(row.median), y1: 3, y2: 23, class: "med"}, svg);
  if (row.value != null) el("rect", {x: X(row.value) - 1.5, y: 2, width: 3, height: 22, rx: 1, class: "val"}, svg);
  return svg;
}
function thrText(row) {
  const f = v => fmtMetric(row.unit, v), parts = [];
  if (row.fail_lo != null) parts.push(`FAIL < ${f(row.fail_lo)}`);
  if (row.warn_lo != null) parts.push(`WARN < ${f(row.warn_lo)}`);
  if (row.warn_hi != null) parts.push(`WARN > ${f(row.warn_hi)}`);
  if (row.fail_hi != null) parts.push(`FAIL > ${f(row.fail_hi)}`);
  return parts.join(" · ") || "–";
}
if (D.qc || D.qc_error) {
  const card = document.getElementById("qcCard"); card.hidden = false;
  const alerts = document.getElementById("qcAlerts");
  const addAlert = t => { const d = document.createElement("div"); d.className = "alert"; d.textContent = t; alerts.appendChild(d); };
  if (!D.qc) {
    document.getElementById("qcTitle").textContent = "Vergelijking met qc.watch";
    addAlert(D.qc_error);
    document.getElementById("qcLegend").hidden = true;
    document.getElementById("qcTable").parentElement.hidden = true;
  } else {
    const Q = D.qc;
    const title = document.getElementById("qcTitle");
    title.textContent = "Vergelijking met qc.watch: ";
    const em = document.createElement("em"); em.textContent = Q.species; title.appendChild(em);
    const desc = document.getElementById("qcDesc");
    desc.textContent = `Drempels uit ${Q.scheme}` + (Q.n_genomes ? `, gebaseerd op ${nf(Q.n_genomes)} genomen van deze soort. ` : ". ");
    const a = document.createElement("a"); a.href = Q.url; a.target = "_blank"; a.rel = "noopener"; a.textContent = "Bekijk op qc.watch";
    desc.appendChild(a);
    for (const w of Q.warnings || []) addAlert(w);
    if (A.gc_note) addAlert(A.gc_note);
    const sum = document.getElementById("qcSum");
    for (const st of ["PASS", "WARN", "FAIL"]) {
      const sp = statusChip(st); sp.appendChild(document.createTextNode(`: ${Q.counts[st]}`)); sum.appendChild(sp);
    }
    const C = Q.coverage;
    if (C) {
      miniStats(document.getElementById("qcCov"), [
        ["Verwachte genoomgrootte", bp(C.expected_size), "mediaan van de soort"],
        ["Referentie t.o.v. verwacht", nf(C.ref_vs_expected, 1) + "%", bp(A.size) + " referentie"],
        ["Gedekt t.o.v. verwacht", nf(C.breadth_vs_expected, 1) + "%", bp(C.covered_bp) + " met ≥ 1×"],
        ["Depth t.o.v. verwacht", nf(C.depth_vs_expected, 1) + "×", "uitgelijnde basen ÷ verwachte grootte"],
      ]);
    }
    const table = document.getElementById("qcTable");
    const thead = document.createElement("thead"), htr = document.createElement("tr");
    for (const h of ["Meting", "Status", "Dit sample", "Mediaan soort", "Bereik", "Drempels"]) {
      const th = document.createElement("th"); th.textContent = h; th.style.cursor = "default"; htr.appendChild(th);
    }
    thead.appendChild(htr);
    const tbody = document.createElement("tbody");
    for (const row of Q.rows) {
      const tr = document.createElement("tr");
      const cells = [row.label, null, row.value == null ? (row.note || "–") : fmtMetric(row.unit, row.value),
                     fmtMetric(row.unit, row.median), null, thrText(row)];
      cells.forEach((c, i) => {
        const td = document.createElement("td");
        if (i === 4) td.appendChild(bullet(row));
        else if (i === 1) { td.appendChild(statusChip(row.status)); td.style.textAlign = "left"; }
        else td.textContent = c;
        if (i === 5) td.className = "thr";
        tr.appendChild(td);
      });
      tr.addEventListener("pointermove", ev => showTip(ev, row.value == null ? "–" : fmtMetric(row.unit, row.value),
        [row.label, `mediaan soort ${fmtMetric(row.unit, row.median)} (min ${fmtMetric(row.unit, row.min)}, max ${fmtMetric(row.unit, row.max)})`, thrText(row)]));
      tr.addEventListener("pointerleave", hideTip);
      tbody.appendChild(tr);
    }
    table.replaceChildren(thead, tbody);
    document.getElementById("qcNote").textContent =
      "Genoomgrootte, N50, aantal contigs en langste contig komen uit de contigs in de BAM-header. Die vergelijking is alleen zinvol " +
      "als de reads gemapt zijn op een assemblage van dit sample (de-novo). Bij mapping op een externe referentie beoordeel je " +
      "vooral de coverage t.o.v. het verwachte genoom.";
  }
}

// ---- Meta ----------------------------------------------------------------------
const meta = document.getElementById("meta");
const metaRows = [
  ["BAM", M.bam], ["Index", M.index], ...(M.bed ? [["BED", M.bed]] : []),
  ["Sorteervolgorde", M.sort_order],
  ["Contigs", `${nf(S.n_contigs)} geanalyseerd van ${nf(M.n_contigs_header)} in header`],
  ["Read-filters", `MAPQ ≥ ${M.min_mapq}; uitgesloten flags ${M.exclude_flags} (${M.exclude_names.join(", ") || "geen"})`],
  ["Depth-definitie", "Aantal reads waarvan een aligned base (CIGAR M/=/X) de positie dekt; deleties en introns (D/N) tellen niet mee, zoals samtools depth."],
  ["Uniformiteit", "Percentage basen met depth ≥ 0,2 × de gemiddelde depth."],
  ["Maximale depth", `${nf(S.max)}× (histogram samengevoegd boven ${nf(M.max_depth)}×)`],
  ...(D.qc ? [["qc.watch", `${D.qc.species} · ${D.qc.scheme} · ${D.qc.data_url || "lokale bestanden (--qc-dir)"}`]] : []),
  ["N50 / N90", "Lengte waarbij de contigs (of reads) van die lengte en langer samen 50% / 90% van alle basen bevatten. L50/L90: het aantal contigs dat daarvoor nodig is."],
  ["Rekentijd", `${nf(M.runtime_s, 1)} s · BAMalyze v${M.version}`],
];
for (const [k, v] of metaRows) {
  const dt = document.createElement("dt"); dt.textContent = k;
  const dd = document.createElement("dd"); dd.textContent = v;
  meta.append(dt, dd);
}

// ---- Render & resize -------------------------------------------------------------
function drawAll() { drawCum(); drawHist(); drawTrack(); drawContigBars(); }
drawAll();
let rt; addEventListener("resize", () => { clearTimeout(rt); rt = setTimeout(drawAll, 120); });
})();
</script>
</body>
</html>
"""


if __name__ == "__main__":
    sys.exit(main())
