# Bacterial Genome Quality Control

## Depth visualization

The current proof of concept exports an interactive sequencing depth plot from
a coordinate-sorted BAM and its matching BAI. Use [uv](https://docs.astral.sh/uv/)
with Python 3.12 or later:

```sh
uv run bamalyze data/Ecoli.bam data/Ecoli.bai --output depth.html
```

See [example data](data/README.md) to unpack the sample. Open the HTML file in a
browser, choose a contig, and pan or zoom. The file works offline. Choose a new
output path for each run or move the previous report.

Positions start at 1 on each contig. The plot includes uncovered positions and
contigs with no reads. Contigs up to 5,000 bases show exact per-base depth.
Longer contigs show the minimum and maximum depth for each group of adjacent
bases, with at most 5,000 groups per contig. Hover over the plot to see the
position range and values. Zooming keeps the exported resolution.

Depth follows the bundled SAMtools defaults. Reads marked unmapped, secondary,
duplicate, or failed QC are excluded. Deletions and reference skips add no
depth. Overlapping paired reads each contribute depth. The BAM supplies the
contig names and lengths, so a separate FASTA is unnecessary.

## Overview

The broader project aims to provide an integrated quality control tool for bacterial genomes that automatically calculates, visualizes, and evaluates quality metrics from BAM files.

The tool combines quality statistics into a single, comprehensive HTML report, including a quality assessment and recommendations based on configurable thresholds.

## Features

- BAM file as input.
- Automated calculation of quality metrics.
- Configurable quality thresholds.
- Genome-wide sequencing depth visualization.
- Automated quality assessment and recommendations.
- Integrated HTML report.

## Quality metrics

| Metric | Description |
|---|---|
| Depth | Mean sequencing depth (default threshold: ≥40×). |
| Coverage | Percentage of the genome covered by sequencing reads. |
| Contig count | Number of contigs in the assembly. |
| N50 | Measure of assembly contiguity. |
| Circularity | Assessment of genome circularity, where possible. |

## Input requirements

The primary input is a BAM file. Contig count and N50 require reads to be aligned against the complete assembly. Circularity may require additional information.

## Project status

Currently under development as part of a hackathon focused on bacterial sequencing and genome quality assessment.
