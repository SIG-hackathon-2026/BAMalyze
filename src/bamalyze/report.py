"""Render a Bokeh layout as offline HTML and save it to a new file."""

from contextlib import suppress
from pathlib import Path

from bokeh.embed import file_html
from bokeh.models import LayoutDOM
from bokeh.resources import INLINE


def render_html(layout: LayoutDOM) -> str:
    """Return the depth report with the required JavaScript embedded."""
    return file_html(layout, INLINE, "Sequencing depth")


def validate_output_path(path: Path) -> None:
    """Reject unavailable destinations before depth is calculated.

    Raises:
        FileExistsError: If the destination already exists or is a symlink.
        FileNotFoundError: If the parent is missing or is not a directory.
    """
    if path.exists() or path.is_symlink():
        raise FileExistsError(f"Output already exists: {path}")
    if not path.parent.is_dir():
        raise FileNotFoundError(f"Output directory does not exist for: {path}")


def write_html(path: Path, html: str) -> None:
    """Write UTF-8 HTML to a new file and attempt cleanup if writing fails.

    Raises:
        FileExistsError: If the destination was already taken.
        OSError: If the file cannot be created or written.
    """
    output = path.open("x", encoding="utf-8")
    try:
        with output:
            output.write(html)
    except OSError:
        with suppress(OSError):
            path.unlink()
        raise
