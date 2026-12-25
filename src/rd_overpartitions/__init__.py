"""Exact computations with simultaneously s-regular and t-distinct overpartitions.

Reproduces the results of arXiv:2612.39548v1. See :mod:`rd_overpartitions.core` for
counting and enumeration, :mod:`rd_overpartitions.bijections` for the explicit maps, and
:mod:`rd_overpartitions.reproduce` for the verification of the theorems.
"""

from .core import (
    Overpartition,
    format_overpartition,
    make_overpartition,
    overpartitions,
    rd,
    rd_overpartitions,
    series_rd,
)

__version__ = "0.1.0"

__all__ = [
    "Overpartition",
    "__version__",
    "format_overpartition",
    "make_overpartition",
    "overpartitions",
    "rd",
    "rd_overpartitions",
    "series_rd",
]
