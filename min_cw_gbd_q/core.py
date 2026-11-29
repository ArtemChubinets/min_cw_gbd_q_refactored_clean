"""Compatibility import for the Sage/Python qGBD core."""

import sys

from .src.python import qgbd

sys.modules[__name__] = qgbd
