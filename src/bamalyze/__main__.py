"""Allow ``python -m bamalyze``."""

import sys

from bamalyze.cli import main

if __name__ == "__main__":
    sys.exit(main())
