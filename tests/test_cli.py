import sys
import unittest
from unittest.mock import patch

from bamalyze import cli


class CliTests(unittest.TestCase):
    def test_invalid_depth_is_an_argparse_error(self) -> None:
        for value in ("-1", "abc"):
            with self.subTest(value=value), patch.object(
                sys, "argv", ["bamalyze", "input.bam", "input.bai", "--output", "out.html", "--depth", value]
            ), self.assertRaises(SystemExit) as error:
                cli.main()
            self.assertEqual(error.exception.code, 2)

    def test_valid_depth_is_passed_to_layout(self) -> None:
        with (
            patch.object(
                sys,
                "argv",
                ["bamalyze", "input.bam", "input.bai", "--output", "out.html", "--depth", "30"],
            ),
            patch.object(cli, "read_references", return_value=[("contig", 1)]),
            patch.object(
                cli,
                "calculate_depth",
                return_value=[
                    {"start": [1], "end": [1], "minimum": [0], "maximum": [0]}
                ],
            ),
            patch("bamalyze.visualization.build_depth_layout", return_value="layout") as build,
            patch("bamalyze.report.validate_output_path"),
            patch("bamalyze.report.render_html", return_value="html"),
            patch("bamalyze.report.write_html"),
        ):
            cli.main()

        build.assert_called_once_with(
            [("contig", 1)],
            [{"start": [1], "end": [1], "minimum": [0], "maximum": [0]}],
            depth=30,
        )
