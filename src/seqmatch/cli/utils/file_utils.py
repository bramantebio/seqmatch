"""File hashing and metadata loading utilities."""

from __future__ import annotations

import gzip
import hashlib
import json
import pickle
from pathlib import Path
from typing import Any, Dict, cast


def calculate_file_hash(file_path: Path) -> str:
    """Calculate the SHA-256 hex digest of a file."""
    sha256_hash = hashlib.sha256()
    with file_path.open("rb") as fh:
        for byte_block in iter(lambda: fh.read(4096), b""):
            sha256_hash.update(byte_block)
    return sha256_hash.hexdigest()


def load_info_file(info_file: Path, allow_pickle: bool = False) -> Dict[str, Any]:
    """Load additional metadata from a JSON or (opt-in) pickle info file.

    Security:
        Pickle files (``.pkl``, ``.pkl.gz``) can execute arbitrary code when
        deserialized and are rejected unless ``allow_pickle=True`` is explicitly
        passed for trusted local files.
    """
    name_lower = info_file.name.lower()
    suffix = info_file.suffix.lower()

    if name_lower.endswith(".json.gz"):
        with gzip.open(info_file, "rt", encoding="utf-8") as fh:
            return cast(Dict[str, Any], json.load(fh))
    if suffix == ".json":
        with info_file.open(encoding="utf-8") as fh:
            return cast(Dict[str, Any], json.load(fh))

    if name_lower.endswith(".pkl.gz") or suffix == ".pkl":
        if not allow_pickle:
            raise ValueError(
                f"Refusing to deserialize pickle info file '{info_file}' without allow_pickle=True. "
                "Pickle deserialization can execute arbitrary code; pass allow_pickle=True only "
                "for trusted local files, or use JSON format instead."
            )
        if name_lower.endswith(".pkl.gz"):
            with gzip.open(info_file, "rb") as fh:
                return cast(Dict[str, Any], pickle.load(fh))
        with info_file.open("rb") as fh:
            return cast(Dict[str, Any], pickle.load(fh))

    raise ValueError(f"Unsupported info file format: {info_file.suffix}. Use .json, .pkl, .json.gz, or .pkl.gz")
