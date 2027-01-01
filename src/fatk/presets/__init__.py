"""Load saliva, plasma, and generic analysis presets."""

from __future__ import annotations

from importlib.resources import files
from pathlib import Path
from typing import Any

import yaml

PRESET_NAMES = ("saliva", "plasma", "generic")


def load_preset(name_or_path: str) -> dict[str, Any]:
    """Load a built-in preset name or a YAML file path."""
    path = Path(name_or_path)
    if path.is_file():
        data = yaml.safe_load(path.read_text())
    else:
        key = name_or_path.lower()
        if key not in PRESET_NAMES:
            known = ", ".join(PRESET_NAMES)
            raise ValueError(f"Unknown preset '{name_or_path}'. Choose one of: {known}")
        resource = files("fatk.presets").joinpath(f"{key}.yaml")
        data = yaml.safe_load(resource.read_text())
    if not isinstance(data, dict):
        raise ValueError(f"Preset '{name_or_path}' is not a mapping")
    data.setdefault("name", name_or_path)
    data.setdefault("filters", {})
    data.setdefault("size_bins", {})
    data.setdefault("extras", {})
    return data
