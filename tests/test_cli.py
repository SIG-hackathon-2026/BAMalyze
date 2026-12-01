import json
import re
import urllib.error

import pytest

from bamalyze import __version__, cli


def test_parse_args_normalises_thresholds_and_flags():
    args = cli.parse_args(["x.bam", "-t", "30, 1,10,10"])
    assert args.thresholds == [1, 10, 30]
    assert args.exclude_flags == 0x704
    assert cli.parse_args(["x.bam", "--include-duplicates"]).exclude_flags == 0x304
    assert cli.parse_args(["x.bam", "--exclude-flags", "0x4", "--include-duplicates"]).exclude_flags == 0x4


@pytest.mark.parametrize(
    ("argv", "message"),
    [
        ([], "geef een BAM-bestand op"),
        (["x.bam", "-t", "a"], "--thresholds moet een lijst gehele getallen zijn"),
        (["x.bam", "--thresholds=-1,5"], "--thresholds moet minstens één niet-negatieve waarde bevatten"),
        (["x.bam", "--bins", "5"], "--bins moet minstens 10 zijn"),
        (["x.bam", "--window", "10"], "--window moet minstens 10000 zijn"),
    ],
)
def test_parse_args_errors_exit_with_status_2(argv, message, capsys):
    with pytest.raises(SystemExit) as exc:
        cli.parse_args(argv)
    assert exc.value.code == 2
    assert message in capsys.readouterr().err


def test_no_igv_flag():
    assert cli.parse_args(["x.bam"]).no_igv is False
    assert cli.parse_args(["x.bam", "--no-igv"]).no_igv is True


def test_igv_max_mb_option():
    assert cli.parse_args(["x.bam"]).igv_max_mb == 25.0
    assert cli.parse_args(["x.bam", "--igv-max-mb", "0"]).igv_max_mb == 0


def test_igv_max_mb_must_not_be_negative(capsys):
    with pytest.raises(SystemExit):
        cli.parse_args(["x.bam", "--igv-max-mb", "-1"])
    assert "--igv-max-mb mag niet negatief zijn" in capsys.readouterr().err


@pytest.mark.parametrize(
    ("extra", "embedded", "note"),
    [
        ([], True, None),
        (["--igv-max-mb", "0"], False, None),
        (["--igv-max-mb", "0.0001"], False, "groter dan 0.0001 MB"),
        (["--no-igv"], None, None),
    ],
)
def test_main_embeds_alignments_for_the_viewer(small_bam, tmp_path, capsys, extra, embedded, note):
    out = tmp_path / "r.html"
    assert cli.main([str(small_bam), "-o", str(out), *extra]) == 0
    igv = json.loads(re.search(r'id="data">(.*?)</script>', out.read_text(encoding="utf-8"), re.S).group(1))["igv"]
    err = capsys.readouterr().err
    if embedded is None:
        assert igv is None
        return
    assert (igv["embedded"] is not None) == embedded
    if embedded:
        assert igv["embedded"]["reads"] == 4
        assert "Genoomviewer: 4 reads ingebouwd" in err
    if note:
        assert note in igv["note"] and note in err


def test_list_species_does_not_need_a_bam():
    assert cli.parse_args(["--list-species"]).list_species


def test_version(capsys):
    with pytest.raises(SystemExit):
        cli.main(["--version"])
    assert __version__ in capsys.readouterr().out


def test_config_from_args():
    config = cli.config_from_args(cli.parse_args(["x.bam", "-c", "chr1, chr2,", "-t", "5,1", "-q", "20"]))
    assert config.contigs == ("chr1", "chr2")
    assert config.thresholds == (1, 5)
    assert config.min_mapq == 20
    assert cli.config_from_args(cli.parse_args(["x.bam"])).contigs is None


def test_main_end_to_end(small_bam, qc_dir, tmp_path, capsys):
    out = tmp_path / "report.html"
    code = cli.main(
        [
            str(small_bam),
            "-o",
            str(out),
            "--tsv-prefix",
            str(tmp_path / "t"),
            "-s",
            "Escherichia coli",
            "--qc-dir",
            str(qc_dir),
        ]
    )
    assert code == 0
    err = capsys.readouterr().err
    assert "Analyse van 2 contig(s), 150 bp, met 1 proces(sen)…" in err
    assert "\r  2/2 contigs" in err
    assert "Gemiddelde depth: 0.27x   mediaan: 0x" in err
    assert "qc.watch (Escherichia coli):" in err
    assert f"Rapport geschreven naar: {out}" in err
    data = json.loads(re.search(r'id="data">(.*?)</script>', out.read_text(encoding="utf-8"), re.S).group(1))
    assert data["qc"]["species"] == "Escherichia coli"
    assert (tmp_path / "t.qcwatch.tsv").exists()


def test_main_input_error_exits_with_message(tmp_path):
    with pytest.raises(SystemExit) as exc:
        cli.main([str(tmp_path / "missing.bam")])
    assert exc.value.code == f"BAM niet gevonden: {tmp_path / 'missing.bam'}"


def test_main_list_species(monkeypatch, capsys):
    monkeypatch.setattr(cli.qcwatch, "list_species", lambda: ["Bacillus subtilis", "Escherichia coli"])
    assert cli.main(["--list-species"]) == 0
    captured = capsys.readouterr()
    assert captured.out == "Bacillus subtilis\nEscherichia coli\n"
    assert "2 soorten op https://www.qc.watch/species/" in captured.err


def test_main_list_species_network_error(monkeypatch):
    def fail():
        raise urllib.error.URLError("offline")

    monkeypatch.setattr(cli.qcwatch, "list_species", fail)
    with pytest.raises(SystemExit) as exc:
        cli.main(["--list-species"])
    assert "Kon de soortenlijst" in str(exc.value.code)
