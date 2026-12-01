"""Build an interactive Bokeh layout from reference metadata and depth bins."""

from collections.abc import Sequence

from bokeh.layouts import column
from bokeh.models import Column, ColumnDataSource, CustomJS, HoverTool, Range1d, Span
from bokeh.models.widgets import Select
from bokeh.plotting import figure

from .bam import Reference
from .depth import MAX_BINS, bin_width
from .model import DepthBins


def build_depth_layout(
    references: Sequence[Reference],
    depth_bins: Sequence[DepthBins],
    depth: int | None = None,
) -> Column:
    """Build the plot and contig selector for references in BAM order.

    Args:
        references: One or more reference names and their lengths.
        depth_bins: Nonempty bins for each reference, in the same order.
        depth: Optional nonnegative depth threshold to show on every contig.

    Returns:
        A Bokeh layout that switches contigs in the browser.
    """
    # Position each bin's edges halfway between the adjacent base centers.
    datasets = [
        {
            "start": bins.start,
            "end": bins.end,
            "left": [start - 0.5 for start in bins.start],
            "right": [end + 0.5 for end in bins.end],
            "minimum": bins.minimum,
            "maximum": bins.maximum,
        }
        for bins in depth_bins
    ]
    ends = [length + 0.5 for _, length in references]
    depth_ends = [
        max(1, max(bins.maximum) * 1.05, depth * 1.05 if depth is not None else 0)
        for bins in depth_bins
    ]
    titles = [
        f"{contig} · "
        + (
            "Per-base depth"
            if length <= MAX_BINS
            else f"Depth range per {bin_width(length):,} bases"
        )
        for contig, length in references
    ]
    source = ColumnDataSource(data=datasets[0], name="depth-data")
    plot = figure(
        name="depth-plot",
        title=titles[0],
        x_axis_label="Genomic position",
        y_axis_label="Sequencing depth",
        x_range=Range1d(start=0.5, end=ends[0]),
        y_range=Range1d(start=-0.02 * depth_ends[0], end=depth_ends[0]),
        height=450,
        sizing_mode="stretch_width",
        tools="pan,wheel_zoom,box_zoom,reset",
        active_scroll="wheel_zoom",
    )
    depth_range = plot.quad(
        left="left",
        right="right",
        bottom="minimum",
        top="maximum",
        source=source,
        fill_color="#8ecae6",
        line_color="#12648a",
    )
    if depth is not None:
        plot.add_layout(
            Span(
                location=depth,
                dimension="width",
                line_color="red",
                line_width=2,
                name="depth-threshold",
            )
        )
    plot.add_tools(
        HoverTool(
            renderers=[depth_range],
            mode="vline",
            tooltips=[
                ("First position", "@start{0,0}"),
                ("Last position", "@end{0,0}"),
                ("Minimum depth", "@minimum{0,0}"),
                ("Maximum depth", "@maximum{0,0}"),
            ],
        )
    )
    options: list[str | tuple[str, str]] = [contig for contig, _ in references]
    selector = Select(title="Contig", value=references[0][0], options=options)
    selector.js_on_change(
        "value",
        CustomJS(
            args={
                "source": source,
                "datasets": datasets,
                "plot": plot,
                "ends": ends,
                "depth_ends": depth_ends,
                "titles": titles,
            },
            code="""
            const index = cb_obj.options.indexOf(cb_obj.value);
            source.data = datasets[index];
            plot.title.text = titles[index];
            plot.x_range.setv({
                start: 0.5, end: ends[index], reset_start: 0.5, reset_end: ends[index],
            });
            const top = depth_ends[index];
            plot.y_range.setv({
                start: -0.02 * top, end: top, reset_start: -0.02 * top, reset_end: top,
            });
        """,
        ),
    )
    return column(selector, plot, sizing_mode="stretch_width")
