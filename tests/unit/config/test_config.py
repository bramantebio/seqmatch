"""Unit tests for AutomatonConfig, config convenience functions, and resources."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Iterator
from unittest.mock import patch

import pytest

from seqmatch.config.automaton import AutomatonConfig
from seqmatch.config.functions import get_standard_automaton_path, register_custom_automaton
from seqmatch.config.resources import get_resource_dir, initialize_resources
from seqmatch.core.automaton import AutomatonManager


@pytest.fixture
def isolated_config(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Iterator[Path]:
    """Isolate AutomatonConfig singleton and package root directory inside tmp_path."""
    pkg_root = tmp_path / "pkg"
    (pkg_root / AutomatonConfig.PATTERN_DIR).mkdir(parents=True, exist_ok=True)
    (pkg_root / AutomatonConfig.AUTOMATON_DIR).mkdir(parents=True, exist_ok=True)

    prev_instance = AutomatonConfig._instance
    AutomatonConfig._instance = None
    AutomatonManager.clear_cache()

    monkeypatch.setattr(AutomatonConfig, "get_package_root_dir", classmethod(lambda cls: pkg_root))
    try:
        yield pkg_root
    finally:
        AutomatonConfig._instance = prev_instance
        AutomatonManager.clear_cache()


@pytest.mark.unit
class TestAutomatonConfig:
    def test_singleton_behavior(self, isolated_config: Path) -> None:
        cfg1 = AutomatonConfig()
        cfg2 = AutomatonConfig()
        assert cfg1 is cfg2

    def test_get_package_root_dir_error(self) -> None:
        with patch("seqmatch.config.automaton.resources.files", side_effect=OSError("missing pkg")):
            with pytest.raises(RuntimeError, match="Could not access package data directory"):
                AutomatonConfig.get_package_root_dir()

    def test_get_automaton_path_lookup_order(self, isolated_config: Path, tmp_path: Path) -> None:
        cfg = AutomatonConfig()
        auto_dir = isolated_config / AutomatonConfig.AUTOMATON_DIR
        pat_dir = isolated_config / AutomatonConfig.PATTERN_DIR

        # 1. Unknown name raises ValueError
        with pytest.raises(ValueError, match="Unknown automaton name: missing"):
            cfg.get_automaton_path("missing")

        # 2. Built-in alias lookup
        rebase_json = pat_dir / "rebase_commercial.json"
        rebase_json.write_text(json.dumps({"GAATTC": ["EcoRI"]}), encoding="utf-8")
        assert cfg.get_automaton_path("rebase_commercial_expanded") == rebase_json

        # 3. Pattern dir direct match
        custom_pat = pat_dir / "my_pat.json"
        custom_pat.write_text(json.dumps({"GGATCC": ["BamHI"]}), encoding="utf-8")
        assert cfg.get_automaton_path("my_pat") == custom_pat

        # 4. Automaton dir overrides pattern dir
        built_auto = auto_dir / "my_pat.pkl.gz"
        built_auto.write_bytes(b"placeholder")
        assert cfg.get_automaton_path("my_pat") == built_auto

        # 5. Registered custom path overrides everything
        registered = tmp_path / "registered.json"
        registered.write_text(json.dumps({"AAGCTT": ["HindIII"]}), encoding="utf-8")
        cfg.register_automaton("my_pat", registered)
        assert cfg.get_automaton_path("my_pat") == registered

    def test_metadata_get_and_update(self, isolated_config: Path) -> None:
        # Missing metadata.json returns {}
        assert AutomatonConfig.get_automaton_metadata("alpha") == {}

        # Create new metadata.json
        AutomatonConfig.update_automaton_metadata("alpha", {"version": "1.0.0", "description": "Alpha"})
        assert AutomatonConfig.get_automaton_metadata("alpha") == {"version": "1.0.0", "description": "Alpha"}
        assert AutomatonConfig.get_automaton_metadata("unknown") == {}

        # Update existing metadata.json preserves prior entries
        AutomatonConfig.update_automaton_metadata("beta", {"version": "2.0.0"})
        assert AutomatonConfig.get_automaton_metadata("alpha")["version"] == "1.0.0"
        assert AutomatonConfig.get_automaton_metadata("beta")["version"] == "2.0.0"

    def test_discover_automatons(self, isolated_config: Path) -> None:
        pat_dir = isolated_config / AutomatonConfig.PATTERN_DIR
        auto_dir = isolated_config / AutomatonConfig.AUTOMATON_DIR

        (pat_dir / "table.json").write_text("{}", encoding="utf-8")
        (pat_dir / "table.properties.json").write_text("{}", encoding="utf-8")
        (pat_dir / "table.info.json").write_text("{}", encoding="utf-8")

        (auto_dir / "built_gz.pkl.gz").write_bytes(b"x")
        (auto_dir / "built_raw.pkl").write_bytes(b"y")
        AutomatonConfig.update_automaton_metadata("built_gz", {"description": "GZ automaton"})

        discovered = AutomatonConfig.discover_automatons()
        assert set(discovered.keys()) == {"table", "built_gz", "built_raw"}
        assert discovered["table"]["format"] == "json"
        assert discovered["table"]["compressed"] is False
        assert discovered["built_gz"]["format"] == "pickle"
        assert discovered["built_gz"]["compressed"] is True
        assert discovered["built_gz"]["description"] == "GZ automaton"
        assert discovered["built_raw"]["format"] == "pickle"
        assert discovered["built_raw"]["compressed"] is False


@pytest.mark.unit
class TestConfigFunctionsAndResources:
    def test_register_and_get_standard_automaton_path(self, isolated_config: Path, tmp_path: Path) -> None:
        custom = tmp_path / "custom.json"
        custom.write_text(json.dumps({"GAATTC": ["EcoRI"]}), encoding="utf-8")
        register_custom_automaton("custom_fn", custom)
        assert get_standard_automaton_path("custom_fn") == custom

    def test_get_resource_dir_normal_and_fallback(self) -> None:
        res_dir = get_resource_dir()
        assert res_dir.name == "resources"
        assert res_dir.exists()

        with patch("seqmatch.config.resources.resources.files", side_effect=TypeError("fallback")):
            fallback_dir = get_resource_dir()
            assert fallback_dir.name == "resources"
            assert fallback_dir.exists()

    def test_initialize_resources_success_and_error(self) -> None:
        initialize_resources()

        with patch("seqmatch.config.resources.AutomatonManager.load_automaton", side_effect=RuntimeError("load fail")):
            with pytest.raises(RuntimeError, match="load fail"):
                initialize_resources()
