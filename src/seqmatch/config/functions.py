"""Module-level convenience functions for accessing automaton configurations."""

from __future__ import annotations

from pathlib import Path
from typing import Union

from .automaton import AutomatonConfig


def get_standard_automaton_path(name: str = "rebase_commercial_expanded") -> Path:
    """Get the path to a standard automaton or built-in JSON pattern table."""
    config = AutomatonConfig()
    return config.get_automaton_path(name)


def register_custom_automaton(name: str, path: Union[str, Path]) -> None:
    """Register a custom automaton or JSON pattern file path."""
    config = AutomatonConfig()
    config.register_automaton(name, path)
