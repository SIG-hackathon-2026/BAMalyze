import subprocess
import sys
import tomllib
from pathlib import Path

import bamalyze

ROOT = Path(__file__).resolve().parents[1]


def test_version_matches_pyproject():
    project = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]
    assert project["version"] == bamalyze.__version__


def test_legacy_script_still_works():
    completed = subprocess.run(
        [sys.executable, str(ROOT / "bam_depth_report.py"), "--version"], capture_output=True, text=True, check=True
    )
    assert completed.stdout.strip() == f"bam_depth_report.py {bamalyze.__version__}"


def test_module_entry_point():
    completed = subprocess.run(
        [sys.executable, "-m", "bamalyze", "--help"],
        capture_output=True,
        text=True,
        check=True,
        env={"PYTHONPATH": str(ROOT / "src")},
    )
    assert "Maak een HTML-rapport met depth en coverage" in completed.stdout
