#!/usr/bin/env python3
"""Backwards-compatible entry point for BAMalyze.

The implementation lives in the ``bamalyze`` package (``src/bamalyze``). This script
keeps ``python bam_depth_report.py ...`` working without installing the package;
after ``pip install .`` the same command is available as ``bamalyze``.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))

from bamalyze.cli import main

if __name__ == "__main__":
    sys.exit(main())
