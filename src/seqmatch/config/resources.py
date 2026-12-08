"""Resource utilities for seqmatch."""

from __future__ import annotations

from importlib import resources
from pathlib import Path

from loguru import logger

from seqmatch.config.automaton import AutomatonConfig
from seqmatch.core.automaton import AutomatonManager


def get_resource_dir() -> Path:
    """Return the path to the package resource directory."""
    try:
        return Path(str(resources.files("seqmatch") / "resources"))
    except (TypeError, AttributeError):
        return Path(__file__).parent.parent / "resources"


def initialize_resources() -> None:
    """Verify and warm up the built-in REBASE restriction enzyme automaton."""
    try:
        config = AutomatonConfig()
        path = config.get_automaton_path("rebase_commercial_expanded")
        AutomatonManager.load_automaton(path)
        logger.info("seqmatch resources ready")
    except Exception as exc:
        logger.error(f"Error during resource initialization: {exc}")
        raise
