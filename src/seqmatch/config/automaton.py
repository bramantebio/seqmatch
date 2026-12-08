"""Configuration management for seqmatch automatons and pattern tables."""

from __future__ import annotations

import json
from importlib import resources
from pathlib import Path
from typing import Any, Dict, Optional, Union, cast


class AutomatonConfig:
    """Manages automaton and pattern resource paths for seqmatch."""

    PACKAGE_NAME = "seqmatch"
    AUTOMATON_DIR = "resources/restriction/automatons"
    PATTERN_DIR = "resources/restriction/patterns"
    METADATA_FILE = "metadata.json"

    #: Backward-compatible aliases mapping legacy automaton names to built-in JSON tables.
    BUILTIN_ALIASES: Dict[str, str] = {
        "rebase_commercial_expanded": "rebase_commercial.json",
        "rebase_commercial": "rebase_commercial.json",
    }

    _instance: Optional["AutomatonConfig"] = None
    _initialized: bool

    def __new__(cls) -> "AutomatonConfig":
        if cls._instance is None:
            cls._instance = super().__new__(cls)
            cls._instance._initialized = False
        return cls._instance

    def __init__(self) -> None:
        if self._initialized:
            return

        self._initialized = True
        self._custom_paths: Dict[str, Path] = {}
        self._base_path = self.get_package_root_dir()

    @classmethod
    def get_package_root_dir(cls) -> Path:
        """Return the package root directory containing resources."""
        try:
            traversable = resources.files(cls.PACKAGE_NAME)
            return Path(str(traversable))
        except (TypeError, OSError) as exc:
            raise RuntimeError(f"Could not access package data directory: {exc}") from exc

    def get_automaton_path(self, name: str) -> Path:
        """Resolve an automaton or pattern table path by name.

        Lookup order:
        1. Custom registered paths (:meth:`register_automaton`).
        2. Built automatons in ``resources/restriction/automatons`` (``.json``, ``.json.gz``, ``.pkl.gz``, ``.pkl``).
        3. Built-in JSON pattern tables in ``resources/restriction/patterns`` (including ``rebase_commercial``).
        """
        if name in self._custom_paths:
            return self._custom_paths[name]

        automaton_dir = self._base_path / self.AUTOMATON_DIR
        for suffix in (".json", ".json.gz", ".pkl.gz", ".pkl"):
            candidate = automaton_dir / f"{name}{suffix}"
            if candidate.exists():
                return candidate

        pattern_dir = self._base_path / self.PATTERN_DIR
        for suffix in (".json", ".json.gz"):
            candidate = pattern_dir / f"{name}{suffix}"
            if candidate.exists():
                return candidate

        alias_filename = self.BUILTIN_ALIASES.get(name)
        if alias_filename is not None:
            candidate = pattern_dir / alias_filename
            if candidate.exists():
                return candidate

        raise ValueError(f"Unknown automaton name: {name}")

    def register_automaton(self, name: str, path: Union[str, Path]) -> None:
        """Register a custom automaton or JSON pattern file path."""
        self._custom_paths[name] = Path(path)

    @classmethod
    def get_automaton_metadata(cls, name: str) -> Dict[str, Any]:
        """Get metadata for an automaton."""
        metadata_path = cls.get_package_root_dir() / cls.AUTOMATON_DIR / cls.METADATA_FILE
        if metadata_path.exists():
            with metadata_path.open(encoding="utf-8") as fh:
                metadata = cast(Dict[str, Dict[str, Any]], json.load(fh))
                return metadata.get(name, {})
        return {}

    @classmethod
    def update_automaton_metadata(cls, name: str, metadata: Dict[str, Any]) -> None:
        """Update metadata for an automaton."""
        metadata_path = cls.get_package_root_dir() / cls.AUTOMATON_DIR / cls.METADATA_FILE
        current: Dict[str, Any] = {}
        if metadata_path.exists():
            with metadata_path.open(encoding="utf-8") as fh:
                current = cast(Dict[str, Any], json.load(fh))

        current[name] = metadata
        metadata_path.parent.mkdir(parents=True, exist_ok=True)

        with metadata_path.open("w", encoding="utf-8") as fh:
            json.dump(current, fh, indent=2)

    @classmethod
    def discover_automatons(cls) -> Dict[str, Dict[str, Any]]:
        """Discover all available built-in and prebuilt automatons."""
        root = cls.get_package_root_dir()
        automatons: Dict[str, Dict[str, Any]] = {}

        pattern_dir = root / cls.PATTERN_DIR
        if pattern_dir.exists():
            for path in sorted(pattern_dir.glob("*.json")):
                if ".properties." in path.name or ".info." in path.name:
                    continue
                name = path.stem
                automatons[name] = {
                    "path": path.relative_to(root),
                    "compressed": False,
                    "format": "json",
                }

        automaton_dir = root / cls.AUTOMATON_DIR
        if automaton_dir.exists():
            for path in sorted(automaton_dir.glob("*.pkl*")):
                name = path.stem
                if name.endswith(".pkl"):
                    name = name[:-4]
                metadata = cls.get_automaton_metadata(name)
                automatons[name] = {
                    "path": path.relative_to(root),
                    "compressed": path.suffix == ".gz",
                    "format": "pickle",
                    **metadata,
                }

        return automatons
