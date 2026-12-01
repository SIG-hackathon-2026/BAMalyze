"""Test helpers: synthetic BAM files and qc.watch CSV excerpts with hand-checkable contents."""

from collections.abc import Sequence
from pathlib import Path
from typing import NamedTuple

import pysam


class Read(NamedTuple):
    """A synthetic alignment for :func:`write_bam`."""

    contig: int
    start: int
    cigar: str
    flag: int = 0
    mapq: int = 60


def write_bam(path: Path, contigs: Sequence[tuple[str, int]], reads: Sequence[Read]) -> Path:
    """Write a coordinate-sorted, indexed BAM with the given contigs and reads."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": n, "LN": ln} for n, ln in contigs]}
    unsorted = path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for i, read in enumerate(reads):
            segment = pysam.AlignedSegment()
            segment.query_name = f"read{i}"
            segment.reference_id = read.contig
            segment.reference_start = read.start
            segment.cigarstring = read.cigar
            segment.flag = read.flag
            segment.mapping_quality = read.mapq
            query_len = segment.query_length or segment.infer_query_length()
            segment.query_sequence = "A" * query_len
            out.write(segment)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    unsorted.unlink()
    return path


# Two contigs. Expected depth on chr1 (length 100), counting default-filtered reads:
#   read A: 10M  at 0   -> [0, 10)
#   read B: 5M5D5M at 5 -> [5, 10) and [15, 20); the deletion [10, 15) is not covered
#   read C: 10M at 50, duplicate -> excluded by default
#   read D: 10M at 60, MAPQ 5    -> excluded with --min-mapq >= 6
#   read E: 10M at 70, supplementary -> counts for depth, not as a read
# chr2 (length 50) has no reads.
SMALL_CONTIGS = [("chr1", 100), ("chr2", 50)]
SMALL_READS = [
    Read(0, 0, "10M"),
    Read(0, 5, "5M5D5M"),
    Read(0, 50, "10M", flag=0x400),
    Read(0, 60, "10M", mapq=5),
    Read(0, 70, "10M", flag=0x800),
]


METRICS_CSV = """metric,FINAL_lower,FINAL_upper,WARN_lower,WARN_upper,source
N50,20000,,23000,,computed
no_of_contigs,,670,,600,computed
GC_Content,50.09,51.13,50.25,50.88,computed
Genome_Size,4100000,6300000,4400000,5700000,computed
"""

SUMMARY_CSV = """metric,distribution,mean,std,median,q1,q3,iqr,min,max,FINAL_LOWER,FINAL_UPPER,WARN_LOWER,WARN_UPPER,species,count
N50,non-normal,131118.3,1,124344.0,84292.0,173827.0,1,12543.0,527395.0,20626.0,370002.96,23301.0,309404.35,Escherichia coli,371627
number,non-normal,286.06,1,240.0,149.0,411.0,1,29.0,1184.0,68.0,669.0,86.0,598.0,Escherichia coli,371627
longest,non-normal,356089.4,1,347604.0,237219.0,457626.0,1,39742.0,1130336.0,76416.13,842642.61,86643.0,725546.35,Escherichia coli,371627
GC_Content,non-normal,50.58,1,50.5925,50.46,50.72,1,49.37,52.09,50.09,51.12,50.25,50.87,Escherichia coli,371627
Genome_Size,non-normal,5071676.2,1,5108717.0,4824002.0,5334353.0,1,4061665.0,6273067.0,4165587.0,6250413.0,4434826.3,5618220.35,Escherichia coli,371627
"""
"""Excerpts of the real qc.watch files for Escherichia coli (qualibact-v1.0)."""
