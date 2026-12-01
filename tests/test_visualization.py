import unittest

from bokeh.models import ColumnDataSource, Range1d, Select, Span

from bamalyze.model import DepthBins
from bamalyze.visualization import build_depth_layout


class VisualizationTests(unittest.TestCase):
    def test_layout_uses_depth_bins_and_reference_order(self) -> None:
        layout = build_depth_layout(
            [("first", 2), ("uncovered", 1)],
            [
                DepthBins(start=[1, 2], end=[1, 2], minimum=[0, 6], maximum=[0, 6]),
                DepthBins(start=[1], end=[1], minimum=[0], maximum=[0]),
            ],
        )

        selector, plot = layout.children
        assert isinstance(selector, Select)
        self.assertEqual(selector.options, ["first", "uncovered"])
        self.assertEqual(selector.value, "first")
        self.assertEqual(plot.title.text, "first · Per-base depth")
        assert isinstance(plot.x_range, Range1d)
        self.assertEqual((plot.x_range.start, plot.x_range.end), (0.5, 2.5))

        source = layout.select_one({"name": "depth-data"})
        assert isinstance(source, ColumnDataSource)
        self.assertEqual(source.data["left"], [0.5, 1.5])
        self.assertEqual(source.data["right"], [1.5, 2.5])
        self.assertEqual(source.data["maximum"], [0, 6])
        self.assertIn("change:value", selector.js_property_callbacks)
        self.assertEqual(plot.select({"name": "depth-threshold"}), [])

    def test_depth_threshold_is_shown_and_extends_each_contig_range(self) -> None:
        layout = build_depth_layout(
            [("first", 2), ("second", 2)],
            [
                DepthBins(start=[1], end=[1], minimum=[0], maximum=[6]),
                DepthBins(start=[1], end=[1], minimum=[0], maximum=[2]),
            ],
            depth=100,
        )

        _, plot = layout.children
        assert isinstance(plot.y_range, Range1d)
        self.assertGreaterEqual(plot.y_range.end, 105)
        span = plot.select_one({"name": "depth-threshold"})
        assert isinstance(span, Span)
        self.assertEqual((span.location, span.dimension, span.line_color), (100, "width", "red"))

        selector = layout.children[0]
        callback = selector.js_property_callbacks["change:value"][0]
        self.assertEqual(callback.args["depth_ends"], [105, 105])

    def test_threshold_at_or_below_existing_range_does_not_change_it(self) -> None:
        bins = [DepthBins(start=[1], end=[1], minimum=[0], maximum=[6])]
        for depth in (0, 5):
            with self.subTest(depth=depth):
                _, plot = build_depth_layout([("first", 1)], bins, depth=depth).children
                assert isinstance(plot.y_range, Range1d)
                self.assertAlmostEqual(plot.y_range.end, 6.3)
                self.assertEqual(plot.select_one({"name": "depth-threshold"}).location, depth)
