"""Shared pytest fixtures (helpers live in ``helpers.py``)."""

import logging
from collections.abc import Callable, Iterator, Sequence
from pathlib import Path

import pytest

from helpers import METRICS_CSV, SMALL_CONTIGS, SMALL_READS, SUMMARY_CSV, Read, write_bam


@pytest.fixture(autouse=True)
def reset_bamalyze_logger() -> Iterator[None]:
    """Undo ``cli.configure_logging`` after each test.

    Its handler holds on to the ``sys.stderr`` of the test that called ``main()``,
    which pytest closes afterwards.
    """
    yield
    logger = logging.getLogger("bamalyze")
    for handler in list(logger.handlers):
        logger.removeHandler(handler)
    logger.propagate = True
    logger.setLevel(logging.NOTSET)


@pytest.fixture
def small_bam(tmp_path: Path) -> Path:
    """A small indexed BAM; its reads and expected depths are described in ``helpers.py``."""
    return write_bam(tmp_path / "small.bam", SMALL_CONTIGS, SMALL_READS)


@pytest.fixture
def bam_factory(tmp_path: Path) -> Callable[..., Path]:
    """Create custom BAM files: ``bam_factory(contigs, reads, name="x.bam")``."""

    def factory(contigs: Sequence[tuple[str, int]], reads: Sequence[Read], name: str = "custom.bam") -> Path:
        return write_bam(tmp_path / name, contigs, reads)

    return factory


@pytest.fixture
def qc_dir(tmp_path: Path) -> Path:
    """A directory with qc.watch CSVs for Escherichia coli, for offline tests."""
    directory = tmp_path / "qc"
    directory.mkdir()
    (directory / "Escherichia_coli_metrics.csv").write_text(METRICS_CSV)
    (directory / "summary.csv").write_text(SUMMARY_CSV)
    return directory
