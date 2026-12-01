# Bacterial Genome Quality Control

## Overview

An integrated quality control tool for bacterial genomes that automatically calculates, visualizes, and evaluates quality metrics from BAM files.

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