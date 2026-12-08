"""Validation helpers for loaded pattern dictionaries."""

from __future__ import annotations

from typing import Any, Dict, List


def validate_patterns(patterns: Any) -> Dict[str, List[str]]:
    """Validate that ``patterns`` maps pattern strings to lists of feature name strings."""
    if isinstance(patterns, tuple) and patterns:
        patterns = patterns[0]

    if not isinstance(patterns, dict):
        raise ValueError(f"Patterns must be a dictionary, got: {type(patterns).__name__}")

    validated: Dict[str, List[str]] = {}
    for pattern, names in patterns.items():
        if not isinstance(pattern, str):
            raise ValueError(f"Pattern must be string, got: {pattern!r}")
        if not isinstance(names, list) or not all(isinstance(name, str) for name in names):
            raise ValueError(f"Names must be list of strings for pattern {pattern!r}")
        validated[pattern] = names

    return validated
