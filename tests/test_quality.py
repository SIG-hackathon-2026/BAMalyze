import pysam

from bamalyze.pipeline import AnalysisConfig, run_analysis
from bamalyze.report import build_report_data


def test_quality_profiles_follow_alignments_and_filters(tmp_path):
    path = tmp_path / "quality.bam"
    header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": n, "LN": 10} for n in ("a", "b", "c")]}
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for name, contig, start, cigar, scores, flag, mapq in [
            ("gaps", 0, 0, "2S1=1X1M1I2M1D2M1N1M", [99, 99, 0, 10, 20, 99, 30, 40, 50, 60, 70], 0, 60),
            ("missing", 0, 0, "10M", None, 0, 60),
            ("duplicate", 0, 0, "10M", [90] * 10, 1024, 60),
            ("lowmapq", 0, 0, "10M", [90] * 10, 0, 1),
            ("reverse", 0, 1, "4M", [20] * 4, 16, 60),
            ("other", 2, 0, "2M", [12, 14], 0, 60),
            ("partial", 2, 0, "2M", [10, 255], 0, 60),
        ]:
            read = pysam.AlignedSegment()
            read.query_name, read.reference_id, read.reference_start = name, contig, start
            read.cigarstring, read.flag, read.mapping_quality = cigar, flag, mapq
            read.query_sequence = "A" * read.infer_query_length()
            if scores is not None:
                read.query_qualities = scores
            out.write(read)
    pysam.index(str(path))
    config = dict(bam=str(path), bins=10, window=3, min_mapq=10, max_plot_contigs=1)
    serial = run_analysis(AnalysisConfig(**config))
    parallel = run_analysis(AnalysisConfig(**config, processes=2))
    data = build_report_data(serial)
    assert data["quality"] == build_report_data(parallel)["quality"]
    assert [row[2] for row in data["quality"]["tracks"]["a"]] == [0, 12.6, 20, 22.6, 22.97, None, 50, 60, None, 70]
    assert {row[3] for row in data["quality"]["genome"]} == {"a", "b", "c"}
    assert [row[:3] for row in data["quality"]["genome"] if row[3] == "a"] == [
        [0, 3, 6.46],
        [3, 6, 22.78],
        [6, 9, 52.6],
        [9, 10, 70.0],
    ]
    assert next(row[:3] for row in data["quality"]["genome"] if row[3] == "c") == [20, 21, 10.89]
    assert serial.depth_hist.tolist() == parallel.depth_hist.tolist()
    assert serial.contig_rows == parallel.contig_rows

    bed = tmp_path / "targets.bed"
    bed.write_text("a\t1\t3\na\t2\t4\na\t6\t10\n")
    targeted = build_report_data(run_analysis(AnalysisConfig(**config, bed=str(bed))))
    assert [row[2] for row in targeted["quality"]["tracks"]["a"]] == [
        None,
        12.6,
        20,
        22.6,
        None,
        None,
        50,
        60,
        None,
        70,
    ]
