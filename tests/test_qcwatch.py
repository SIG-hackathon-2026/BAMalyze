import pytest

from bamalyze import qcwatch
from bamalyze.qcwatch import Thresholds
from helpers import METRICS_CSV, SUMMARY_CSV

ASSEMBLY = {"size": 5_100_000, "n_contigs": 72, "longest": 333_268, "n50": 111_118, "gc": 50.61}


@pytest.mark.parametrize(
    ("name", "key"),
    [("Escherichia coli", "Escherichia_coli"), ("  escherichia   coli ", "Escherichia_coli"), ("E_coli", "E_coli")],
)
def test_species_key(name, key):
    assert qcwatch.species_key(name) == key


def test_parse_species_index():
    page = (
        '<a href="/Escherichia/">Escherichia</a>'
        '<a href="/Escherichia/Escherichia_coli/">E. coli</a>'
        '<a href="/Bacillus/Bacillus_subtilis/">B. subtilis</a>'
        '<a href="/Escherichia/Escherichia_coli/">duplicate</a>'
    )
    assert qcwatch.parse_species_index(page) == ["Bacillus subtilis", "Escherichia coli"]


def test_list_species_uses_fetch():
    urls = []

    def fake_fetch(url):
        urls.append(url)
        return '<a href="/Vibrio/Vibrio_cholerae/">x</a>'

    assert qcwatch.list_species(fetch=fake_fetch) == ["Vibrio cholerae"]
    assert urls == [qcwatch.SPECIES_INDEX_URL]


@pytest.mark.parametrize(
    ("value", "status"),
    [(None, None), (5, "FAIL"), (15, "WARN"), (50, "PASS"), (85, "WARN"), (95, "FAIL"), (10, "WARN"), (90, "WARN")],
)
def test_threshold_status(value, status):
    assert Thresholds(fail_lo=10, warn_lo=20, warn_hi=80, fail_hi=90).status(value) == status


def test_one_sided_thresholds():
    assert Thresholds(fail_lo=20_000, warn_lo=23_000).status(5_000_000) == "PASS"
    assert Thresholds(warn_hi=600, fail_hi=670).status(2) == "PASS"


def test_parse_metrics_csv():
    thresholds = qcwatch.parse_metrics_csv(METRICS_CSV)
    assert thresholds["N50"] == Thresholds(fail_lo=20000, fail_hi=None, warn_lo=23000, warn_hi=None)
    assert thresholds["no_of_contigs"] == Thresholds(fail_hi=670, warn_hi=600)


def test_parse_summary_csv_renames_number():
    distributions, n_genomes = qcwatch.parse_summary_csv(SUMMARY_CSV)
    assert n_genomes == 371627
    assert "no_of_contigs" in distributions and "number" not in distributions
    assert distributions["Genome_Size"].median == 5108717.0
    assert distributions["longest"].thresholds.fail_hi == pytest.approx(842642.61)


def test_load_qc_reference_from_directory(qc_dir):
    reference = qcwatch.load_qc_reference("escherichia coli", qc_dir=str(qc_dir))
    assert reference.species == "Escherichia coli"
    assert reference.url == "https://www.qc.watch/Escherichia/Escherichia_coli/"
    assert reference.data_url is None
    assert reference.expected_genome_size == 5108717.0
    # "longest" is not in metrics.csv: the distribution limits are used instead.
    assert reference.thresholds_for("longest").warn_hi == pytest.approx(725546.35)
    assert reference.thresholds_for("unknown") is None


def test_load_qc_reference_downloads_both_files():
    urls = []

    def fake_fetch(url):
        urls.append(url)
        return METRICS_CSV if url.endswith("_metrics.csv") else SUMMARY_CSV

    reference = qcwatch.load_qc_reference("Escherichia coli", "qualibact-v1.0", fetch=fake_fetch)
    base = "https://static.qualibact.org/static/species/Escherichia_coli/qualibact-v1.0/"
    assert urls == [base + "Escherichia_coli_metrics.csv", base + "summary.csv"]
    assert reference.data_url == base


def test_load_qc_reference_missing_local_file(tmp_path):
    with pytest.raises(FileNotFoundError, match="niet gevonden"):
        qcwatch.load_qc_reference("Escherichia coli", qc_dir=str(tmp_path))


def test_compare_metrics(qc_dir):
    reference = qcwatch.load_qc_reference("Escherichia coli", qc_dir=str(qc_dir))
    rows = {row["metric"]: row for row in qcwatch.compare_metrics(reference, ASSEMBLY, gc_pct=None)}

    assert list(rows) == ["Genome_Size", "N50", "no_of_contigs", "longest", "GC_Content"]
    assert rows["Genome_Size"]["status"] == "PASS"
    assert rows["Genome_Size"]["median"] == 5108717.0
    assert rows["Genome_Size"]["fail_lo"] == 4100000
    assert rows["GC_Content"]["value"] is None
    assert rows["GC_Content"]["status"] is None
    assert rows["GC_Content"]["note"] == "geef --reference op"


def test_build_comparison_genome_mode(qc_dir):
    reference = qcwatch.load_qc_reference("Escherichia coli", qc_dir=str(qc_dir))
    qc = qcwatch.build_comparison(reference, ASSEMBLY, covered_bp=5_000_000, aligned_bases=127_718_000, bed_mode=False)

    assert qc["counts"] == {"PASS": 5, "WARN": 0, "FAIL": 0}
    assert qc["warnings"] == []
    assert qc["coverage"] == {
        "expected_size": 5108717.0,
        "covered_bp": 5_000_000,
        "breadth_vs_expected": 97.87,
        "depth_vs_expected": 25.0,
        "ref_vs_expected": 99.83,
    }


def test_build_comparison_warns_about_size_and_bed_mode(qc_dir):
    reference = qcwatch.load_qc_reference("Escherichia coli", qc_dir=str(qc_dir))
    tiny = {**ASSEMBLY, "size": 1_000_000}
    qc = qcwatch.build_comparison(reference, tiny, covered_bp=1, aligned_bases=1, bed_mode=True)
    assert qc["coverage"] is None
    assert len(qc["warnings"]) == 2
    assert "veel groter of kleiner" in qc["warnings"][0]
    assert "--bed" in qc["warnings"][1]


def test_lower_only_drops_upper_limits():
    thresholds = Thresholds(fail_lo=1, warn_lo=2, warn_hi=8, fail_hi=9).lower_only()
    assert thresholds == Thresholds(fail_lo=1, warn_lo=2, warn_hi=None, fail_hi=None)
    assert thresholds.status(1_000) == "PASS"
    assert thresholds.status(0) == "FAIL"


@pytest.mark.parametrize(
    ("longest", "status"),
    [
        (5_078_532, "PASS"),  # complete chromosome: far above the old upper FAIL limit
        (347_604, "PASS"),  # species median
        (80_000, "WARN"),  # below WARN_LOWER (86,643)
        (50_000, "FAIL"),  # below FINAL_LOWER (76,416.13)
    ],
)
def test_longest_contig_is_judged_on_lower_limits_only(qc_dir, longest, status):
    reference = qcwatch.load_qc_reference("Escherichia coli", qc_dir=str(qc_dir))
    rows = {row["metric"]: row for row in qcwatch.compare_metrics(reference, {**ASSEMBLY, "longest": longest}, None)}
    row = rows["longest"]
    assert row["status"] == status
    assert row["fail_hi"] is None and row["warn_hi"] is None
    assert row["fail_lo"] == pytest.approx(76416.13) and row["warn_lo"] == 86643.0
    # other metrics keep both limits
    assert rows["Genome_Size"]["fail_hi"] == 6300000
