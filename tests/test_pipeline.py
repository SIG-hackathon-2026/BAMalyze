import logging

import pytest

from bamalyze.bam import BamInfo
from bamalyze.errors import BamalyzeError
from bamalyze.pipeline import AnalysisConfig, build_tasks, run_analysis, select_contigs
from bamalyze.regions import Region

LENGTHS = {"chr1": 100, "chr2": 50, "chrM": 16}


def test_select_contigs():
    assert select_contigs(LENGTHS, None, 0) == ["chr1", "chr2", "chrM"]
    assert select_contigs(LENGTHS, ("chr2", "chr1"), 0) == ["chr2", "chr1"]
    assert select_contigs(LENGTHS, None, 20) == ["chr1", "chr2"]
    with pytest.raises(BamalyzeError, match="niet in BAM-header: chrX"):
        select_contigs(LENGTHS, ("chr1", "chrX"), 0)
    with pytest.raises(BamalyzeError, match="Geen contigs over"):
        select_contigs(LENGTHS, None, 1000)


def test_build_tasks_whole_contigs_and_bed_regions():
    info = BamInfo(LENGTHS, {"chr1": (7, 0)}, 0, "coordinate")
    whole = build_tasks(["chr1", "chr2"], info, None)
    assert [(t.name, t.intervals, t.mapped_reads) for t in whole] == [("chr1", [(0, 100)], 7), ("chr2", [(0, 50)], 0)]

    regions = {"chr1": [Region(0, 10, "a"), Region(5, 20, "b")]}
    (task,) = build_tasks(["chr1"], info, regions)
    assert task.intervals == [(0, 20)]
    assert task.regions == regions["chr1"]
    assert task.target_bp == 20


def test_run_analysis_genome_mode(small_bam):
    result = run_analysis(AnalysisConfig(bam=str(small_bam), thresholds=(1, 2)))

    assert result.contigs == ["chr1", "chr2"]
    assert not result.bed_mode
    # chr1 depth (see helpers.py): 30 positions at 1x, 5 at 2x; chr2 empty -> 150 positions in total
    assert result.genome_summary["bases"] == 150
    assert result.depth_sum == 40
    assert result.genome_summary["pct_ge"] == pytest.approx([100 * 35 / 150, 100 * 5 / 150])
    rows = {row["name"]: row for row in result.contig_rows}
    assert rows["chr1"]["mean"] == 0.4 and rows["chr1"]["mapped"] == 5
    assert rows["chr2"]["mean"] == 0.0
    assert result.read_stats["n"] == 3
    assert result.assembly["size"] == 150 and result.assembly["gc"] is None
    assert result.qc is None and result.qc_error is None
    assert result.region_rows == [] and result.region_summary is None


def test_run_analysis_bed_mode(small_bam, tmp_path):
    bed = tmp_path / "t.bed"
    bed.write_text("chr1\t0\t10\tfirst\nchr1\t40\t45\tempty\n")
    result = run_analysis(AnalysisConfig(bam=str(small_bam), bed=str(bed), thresholds=(1,)))

    assert result.bed_mode
    assert result.contigs == ["chr1"]  # chr2 has no regions
    assert result.genome_summary["bases"] == 15
    assert [row["name"] for row in result.region_rows] == ["empty", "first"]  # lowest mean first
    assert result.region_rows[1]["mean"] == 1.5
    assert result.region_summary == {"n": 2, "bp": 15, "full_at": [1], "zero": 1}


def test_run_analysis_with_species_and_reference(small_bam, qc_dir, tmp_path, caplog):
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chr1\n" + "GC" * 50 + "\n>chr2\n" + "AT" * 25 + "\n")
    config = AnalysisConfig(bam=str(small_bam), species="Escherichia coli", qc_dir=str(qc_dir), reference=str(fasta))
    with caplog.at_level(logging.INFO, logger="bamalyze"):
        result = run_analysis(config)

    assert result.assembly["gc"] == pytest.approx(66.67)
    assert result.assembly["gc_note"] is None
    assert result.qc["species"] == "Escherichia coli"
    assert result.qc["counts"]["FAIL"] >= 1  # a 150 bp "genome" is far too small
    assert "veel groter of kleiner" in caplog.text


def test_run_analysis_reports_unknown_species_without_failing(small_bam, qc_dir):
    result = run_analysis(AnalysisConfig(bam=str(small_bam), species="Escherichia colli", qc_dir=str(qc_dir)))
    assert result.qc is None
    assert "Kon qc.watch-gegevens voor 'Escherichia colli' niet laden" in result.qc_error


@pytest.mark.parametrize(
    ("overrides", "message"),
    [
        ({"bam": "missing.bam"}, "BAM niet gevonden"),
        ({"reference": "missing.fa"}, "Referentie-FASTA niet gevonden"),
        ({"index": "missing.bai"}, "Index niet gevonden"),
    ],
)
def test_run_analysis_input_errors(small_bam, overrides, message):
    config = AnalysisConfig(**{"bam": str(small_bam), **overrides})
    with pytest.raises(BamalyzeError, match=message):
        run_analysis(config)


def test_progress_callback(small_bam):
    calls = []
    run_analysis(AnalysisConfig(bam=str(small_bam)), on_progress=lambda *args: calls.append(args))
    assert [(done, total) for done, total, _, _ in calls] == [(1, 2), (2, 2)]
    assert calls[-1][2] == 100
