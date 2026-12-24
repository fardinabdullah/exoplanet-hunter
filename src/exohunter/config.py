"""Load pipeline settings from YAML files."""

from pathlib import Path
from typing import Any

import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]
CONFIG_DIR = PROJECT_ROOT / "configs"


def load_config(name: str = "default") -> dict[str, Any]:
    """Return the settings in ``configs/<name>.yaml`` as a dictionary."""
    with open(CONFIG_DIR / f"{name}.yaml", encoding="utf-8") as file:
        return yaml.safe_load(file)


def resolve_path(path: str | Path) -> Path:
    """Return an absolute path; relative paths start at the project folder."""
    path = Path(path)
    return path if path.is_absolute() else PROJECT_ROOT / path
