"""Fixtures isolating CLI tests inside temporary directories."""

from __future__ import annotations

from pathlib import Path
from typing import Iterator

import pytest

from seqmatch.config.automaton import AutomatonConfig
from seqmatch.core.automaton import AutomatonManager


@pytest.fixture
def isolated_package_root(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Iterator[Path]:
    """Redirect AutomatonConfig package root to ``tmp_path`` and restore afterward."""
    package_root = tmp_path / "pkg_root"
    (package_root / AutomatonConfig.PATTERN_DIR).mkdir(parents=True, exist_ok=True)
    (package_root / AutomatonConfig.AUTOMATON_DIR).mkdir(parents=True, exist_ok=True)

    prev_instance = AutomatonConfig._instance
    AutomatonConfig._instance = None
    AutomatonManager.clear_cache()

    monkeypatch.setattr(AutomatonConfig, "get_package_root_dir", classmethod(lambda cls: package_root))
    try:
        yield package_root
    finally:
        AutomatonConfig._instance = prev_instance
        AutomatonManager.clear_cache()
