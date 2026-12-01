#!/usr/bin/env python3
"""
Maak een kleine synthetische BAM (+ index) en BED om BAMalyze mee te testen.

    python tests/make_test_data.py [uitvoermap]      (standaard: tests/data)

Inhoud:
  chr1  2 Mb    ~27x, met een gat zonder reads rond 500-520 kb
  chr2  1,2 Mb  ~30x in de eerste helft, ~12x in de tweede helft
  chrM  16,6 kb ~2800x
  chrUn_empty   geen reads
5% van de reads heeft een deletie, ~8% is als duplicaat gemarkeerd, ~10% heeft MAPQ 0.

Daarnaast ecoli_like.bam + ecoli_like.fasta: een nagebootste E. coli-assemblage met
long reads, om N50/N90 en de vergelijking met qc.watch te testen.
"""

import os
import random
import sys

import pysam

out_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "data")
os.makedirs(out_dir, exist_ok=True)
random.seed(1)

READ_LEN = 150
contigs = [("chr1", 2_000_000), ("chr2", 1_200_000), ("chrM", 16_569), ("chrUn_empty", 50_000)]
header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": n, "LN": ln} for n, ln in contigs]}

unsorted = os.path.join(out_dir, "unsorted.bam")
bam = os.path.join(out_dir, "test.bam")
quals = pysam.qualitystring_to_array("I" * READ_LEN)

with pysam.AlignmentFile(unsorted, "wb", header=header) as out:
    for tid, (name, length) in enumerate(contigs):
        if name == "chrUn_empty":
            continue
        target_depth = 3000 if name == "chrM" else 30
        for i in range(int(length * target_depth / READ_LEN)):
            pos = random.randint(0, length - READ_LEN - 1)
            if name == "chr2" and pos > 600_000 and random.random() < 0.6:
                continue
            if name == "chr1" and 500_000 < pos < 520_000:
                continue
            a = pysam.AlignedSegment()
            a.query_name = f"r{tid}_{i}"
            a.reference_id = tid
            a.reference_start = pos
            a.mapping_quality = random.choice([60] * 9 + [0])
            a.cigarstring = "70M5D80M" if random.random() < 0.05 else f"{READ_LEN}M"
            a.query_sequence = "A" * READ_LEN
            a.query_qualities = quals
            flag = 0
            if random.random() < 0.08:
                flag |= 0x400
            if random.random() < 0.16:
                flag |= 0x10
            a.flag = flag
            out.write(a)

pysam.sort("-o", bam, unsorted)
pysam.index(bam)
os.remove(unsorted)

with open(os.path.join(out_dir, "targets.bed"), "w") as fh:
    fh.write("track name=test_targets\n")
    for i in range(300):
        s = random.randint(0, 1_990_000)
        fh.write(f"chr1\t{s}\t{s + random.randint(100, 400)}\tgen{i}\n")
    fh.write("chr1\t505000\t506000\tgap_region\n")
    fh.write("chr2\t100000\t100500\tR2\n")

print(f"Testdata geschreven naar {out_dir}: test.bam, test.bam.bai, targets.bed")

# --------------------------------------------------------------------------- #
# Tweede dataset: nagebootste E. coli-assemblage (~5,1 Mb, ~60 contigs, GC ~50,6%)
# met long reads van variabele lengte (~25x). Bedoeld voor N50/N90 en de
# vergelijking met qc.watch:  --species "Escherichia coli" --reference ecoli_like.fasta
# --------------------------------------------------------------------------- #
rng = random.Random(7)
target, sizes = 5_100_000, []
while sum(sizes) < target:
    sizes.append(max(2_000, int(rng.expovariate(1 / 85_000))))
sizes[-1] -= sum(sizes) - target
sizes = [x for x in sizes if x > 1_000]
sizes.sort(reverse=True)
names = [f"contig_{i + 1}" for i in range(len(sizes))]

fasta = os.path.join(out_dir, "ecoli_like.fasta")
with open(fasta, "w") as fh:
    for name, ln in zip(names, sizes, strict=True):
        seq = "".join(rng.choices("ACGT", weights=(24.7, 25.3, 25.3, 24.7), k=ln))
        fh.write(f">{name}\n")
        for i in range(0, ln, 80):
            fh.write(seq[i : i + 80] + "\n")

hdr2 = {
    "HD": {"VN": "1.6", "SO": "coordinate"},
    "SQ": [{"SN": n, "LN": ln} for n, ln in zip(names, sizes, strict=True)],
}
unsorted2 = os.path.join(out_dir, "unsorted2.bam")
bam2 = os.path.join(out_dir, "ecoli_like.bam")
with pysam.AlignmentFile(unsorted2, "wb", header=hdr2) as out:
    i = 0
    for tid, ln in enumerate(sizes):
        produced = 0
        while produced < 25 * ln:
            rl = min(ln, max(200, int(rng.lognormvariate(8.6, 0.7))))  # mediaan ~5,4 kb
            pos = rng.randint(0, ln - rl)
            a = pysam.AlignedSegment()
            a.query_name = f"lr{i}"
            a.reference_id = tid
            a.reference_start = pos
            a.mapping_quality = 60
            a.cigarstring = f"{rl}M"
            a.query_sequence = "A" * rl
            a.flag = 0x10 if rng.random() < 0.5 else 0
            out.write(a)
            produced += rl
            i += 1
pysam.sort("-o", bam2, unsorted2)
pysam.index(bam2)
os.remove(unsorted2)
print(f"Testdata geschreven naar {out_dir}: ecoli_like.bam, ecoli_like.bam.bai, ecoli_like.fasta")
