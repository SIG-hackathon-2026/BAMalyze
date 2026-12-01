import datetime
import json
import re

import pytest

from bamalyze import __version__
from bamalyze.errors import BamalyzeError
from bamalyze.pipeline import AnalysisConfig, run_analysis
from bamalyze.report import (
    build_report_data,
    default_output_path,
    load_igv_js,
    load_template,
    render_html,
    write_report,
)
from bamalyze.tsv import write_tsv_files


def embedded_data(page: str) -> dict:
    match = re.search(r'<script type="application/json" id="data">(.*?)</script>', page, re.S)
    return json.loads(match.group(1))


@pytest.fixture
def result(small_bam):
    return run_analysis(AnalysisConfig(bam=str(small_bam), thresholds=(1, 2), max_plot_contigs=1))


def test_default_output_path():
    assert default_output_path("/data/sample.bam") == "sample.coverage.html"


def test_template_has_placeholders():
    template = load_template()
    assert template.count("__DATA__") == 1 and template.count("__TITLE__") == 1
    assert template.count("__IGV_JS__") == 1


def test_render_html_inlines_igv_and_fills_every_placeholder(result):
    data = build_report_data(result)
    data["meta"]["title"] = "__DATA__ __IGV_JS__"  # placeholders in values are not expanded again
    page = render_html(data)
    igv_js = load_igv_js()
    assert len(igv_js) > 1_000_000 and "</script" not in igv_js
    assert f"<script>{igv_js}</script>" in page  # igv.js is inlined in full ...
    assert 'src="http' not in page  # ... and nothing is loaded from a CDN
    assert "<title>__DATA__ __IGV_JS__</title>" in page
    assert embedded_data(page)["meta"]["title"] == "__DATA__ __IGV_JS__"
    assert embedded_data(page)["igv"] == {"bam": "small.bam", "index": "small.bam.bai", "embedded": None, "note": None}


def test_report_without_igv_has_no_viewer(result):
    data = build_report_data(result, igv=False)
    assert data["igv"] is None
    page = render_html(data)
    assert load_igv_js() not in page and "<script></script>" in page
    # the card starts hidden; the template's JS only unhides it when data["igv"] is set
    assert '<section class="card" id="igvCard" hidden>' in page
    assert len(page) < len(render_html(build_report_data(result))) - 1_000_000


def test_build_report_data(result):
    data = build_report_data(result, now=datetime.datetime(2026, 1, 2, 3, 4))
    assert data["meta"]["generated"] == "2026-01-02 03:04"
    assert data["meta"]["version"] == __version__
    assert data["meta"]["mode"] == "genome"
    assert data["meta"]["exclude_flags"] == "0x704"
    assert data["meta"]["title"] == "Depth & coverage – small.bam"
    assert data["thresholds"] == [1, 2]
    assert data["summary"]["mapped_reads"] == 5
    assert data["plot_contigs"] == ["chr1"]
    assert [c["plot"] for c in data["contigs"]] == [True, False]
    assert list(data["tracks"]) == ["chr1"]
    assert data["hist"] == [115, 30, 5]
    # the analysis result itself is not modified
    assert "plot" not in result.contig_rows[0]


def test_render_html_escapes_script_breaking_characters(result):
    data = build_report_data(result)
    data["meta"]["title"] = "</script><b>&"
    page = render_html(data)
    assert "<title>&lt;/script&gt;&lt;b&gt;&amp;</title>" in page
    assert "</script><b>" not in page.split('id="data">')[1].split("</script>")[0]
    assert embedded_data(page)["meta"]["title"] == "</script><b>&"


def test_write_report(result, tmp_path):
    path = tmp_path / "out.html"
    write_report(str(path), build_report_data(result))
    assert embedded_data(path.read_text(encoding="utf-8"))["summary"]["bases"] == 150


def test_write_report_permission_error(result, tmp_path, monkeypatch):
    def deny(*args, **kwargs):
        raise PermissionError

    monkeypatch.setattr("builtins.open", deny)
    with pytest.raises(BamalyzeError, match="Geen schrijfrechten"):
        write_report(str(tmp_path / "out.html"), build_report_data(result))


def test_write_tsv_files(result, tmp_path):
    prefix = str(tmp_path / "s")
    paths = write_tsv_files(prefix, result)
    assert paths == [prefix + ".contigs.tsv", prefix + ".summary.tsv"]
    contigs = (tmp_path / "s.contigs.tsv").read_text().splitlines()
    assert contigs[0].split("\t")[-2:] == ["pct_ge_1x", "pct_ge_2x"]
    assert contigs[1].startswith("chr1\t100\t100\t5\t0.4\t")
    summary = dict(line.split("\t") for line in (tmp_path / "s.summary.tsv").read_text().splitlines()[1:])
    assert summary["assembly_size"] == "150" and summary["reads_n"] == "3"


def test_report_with_embedded_alignments(result, small_bam):
    import base64

    from bamalyze.igv import build_viewer_alignments

    alignments = build_viewer_alignments(str(small_bam), str(small_bam) + ".bai", ["chr1"], 0x704, 0, 10_000_000)
    data = build_report_data(result, alignments=alignments)
    embedded = embedded_data(render_html(data))["igv"]["embedded"]
    assert base64.b64decode(embedded["bam"]) == alignments.bam
    assert base64.b64decode(embedded["index"]) == alignments.index
    assert embedded["reads"] == 4 and embedded["index_format"] == "bai" and embedded["bytes"] == alignments.size


def test_report_explains_why_nothing_is_embedded(result):
    data = build_report_data(result, alignments_note="te groot")
    assert data["igv"]["embedded"] is None and data["igv"]["note"] == "te groot"


def test_viewer_stays_offline():
    # igv.js otherwise fetches genome lists from igv.org when the report opens.
    assert "loadDefaultGenomes: false" in load_template()
