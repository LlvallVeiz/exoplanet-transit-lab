"""Entry point for ``python -m exoplanet_transit_lab``."""

import sys

from .cli import main

if __name__ == "__main__":
    sys.exit(main())
