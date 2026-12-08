"""Functions for creating and updating automaton metadata."""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Optional, cast

from seqmatch.config import AutomatonConfig

from .file_utils import calculate_file_hash


def create_metadata(
    name: str,
    pattern_file: Path,
    output_path: Path,
    description: Optional[str] = None,
    version: str = "1.0.0",
    info_file: Optional[Path] = None,
    properties: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Create metadata dictionary for a built automaton."""
    _ = name
    pattern_file_name = pattern_file.name
    pattern_hash = calculate_file_hash(pattern_file)
    automaton_hash = calculate_file_hash(output_path)

    files: Dict[str, Any] = {
        "automaton": {
            "path": output_path.name,
            "hash": f"sha256:{automaton_hash}",
            "size_bytes": output_path.stat().st_size,
        },
        "pattern": {
            "path": pattern_file_name,
            "hash": f"sha256:{pattern_hash}",
            "size_bytes": pattern_file.stat().st_size,
        },
    }

    if info_file is not None:
        info_hash = calculate_file_hash(info_file)
        files["info"] = {
            "path": info_file.name,
            "hash": f"sha256:{info_hash}",
            "size_bytes": info_file.stat().st_size,
        }

    return {
        "description": description or f"Automaton built from {pattern_file_name}",
        "version": version,
        "date_created": datetime.now(timezone.utc).isoformat(),
        "files": files,
        "properties": properties or {},
    }


def update_automaton_metadata(
    name: str,
    metadata: Dict[str, Any],
    metadata_dir: Optional[Path] = None,
) -> None:
    """Update persisted metadata for a named automaton.

    When ``metadata_dir`` is provided, updates ``metadata.json`` in that directory
    rather than mutating the installed package's resource directory.
    """
    if metadata_dir is not None:
        metadata_path = metadata_dir / AutomatonConfig.METADATA_FILE
        current: Dict[str, Any] = {}
        if metadata_path.exists():
            with metadata_path.open(encoding="utf-8") as fh:
                current = cast(Dict[str, Any], json.load(fh))
        current[name] = metadata
        metadata_path.parent.mkdir(parents=True, exist_ok=True)
        with metadata_path.open("w", encoding="utf-8") as fh:
            json.dump(current, fh, indent=2)
        return

    config = AutomatonConfig()
    config.update_automaton_metadata(name, metadata)
