"""FATK: FRAGMENTOMICS Analysis Toolkit."""

from fatk.features import compute_features
from fatk.filters import FilterConfig
from fatk.io import Fragment, collect_fragments
from fatk.presets import load_preset
from fatk.qc import compute_qc

__version__ = "0.1.0"

__all__ = [
    "Fragment",
    "FilterConfig",
    "collect_fragments",
    "compute_features",
    "compute_qc",
    "load_preset",
    "__version__",
]
