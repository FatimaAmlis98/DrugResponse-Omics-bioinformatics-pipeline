"""Configuration loading and logging set-up."""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml

LOG_FORMAT = "%(asctime)s | %(levelname)-7s | %(name)s | %(message)s"


def setup_logging(level: int = logging.INFO, log_file: Path | None = None) -> None:
    """Configure root logging to stderr and, optionally, a log file."""
    handlers: list[logging.Handler] = [logging.StreamHandler()]
    if log_file is not None:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        handlers.append(logging.FileHandler(log_file))
    logging.basicConfig(level=level, format=LOG_FORMAT, handlers=handlers, force=True)


def load_yaml(path: Path) -> dict[str, Any]:
    """Load a YAML file into a dict, raising a clear error if it is missing or empty."""
    if not path.exists():
        raise FileNotFoundError(f"Configuration file not found: {path}")
    with path.open() as fh:
        data = yaml.safe_load(fh)
    if not isinstance(data, dict):
        raise ValueError(f"Configuration file {path} is empty or not a mapping")
    return data


@dataclass
class ProjectConfig:
    """Resolved project configuration (project + drugs + datasets)."""

    root: Path
    project: dict[str, Any]
    drugs: dict[str, Any]
    datasets: dict[str, Any]

    def path(self, key: str) -> Path:
        """Absolute path for an entry of the ``paths`` section."""
        return self.root / self.project["paths"][key]

    @property
    def seed(self) -> int:
        return int(self.project["project"]["random_seed"])


def load_config(config_file: Path) -> ProjectConfig:
    """Load ``project.yaml`` and the drug/dataset files it references.

    The project root is the parent of the ``config/`` directory holding ``config_file``.
    """
    config_file = Path(config_file).resolve()
    project = load_yaml(config_file)
    root = config_file.parent.parent
    files = project.get("config_files", {})
    drugs = load_yaml(root / files.get("drugs", "config/drugs.yaml"))
    datasets = load_yaml(root / files.get("datasets", "config/datasets.yaml"))
    return ProjectConfig(root=root, project=project, drugs=drugs, datasets=datasets)
