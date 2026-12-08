"""Functions for loading pattern dictionaries from JSON, TSV, or pickle files."""

from __future__ import annotations

import csv
import gzip
import json
import pickle
from pathlib import Path
from typing import Dict, List

from seqmatch.cli.utils.validation import validate_patterns


def load_patterns(pattern_file: Path, allow_pickle: bool = False) -> Dict[str, List[str]]:
    """Load patterns from ``.json``, ``.json.gz``, ``.tsv``, ``.txt``, ``.pkl``, or ``.pkl.gz``.

    Security:
        Pickle files (``.pkl``, ``.pkl.gz``) can execute arbitrary code during
        deserialization and are rejected by default. Pass ``allow_pickle=True``
        only for trusted local files, or use JSON/TSV format instead.
    """
    name_lower = pattern_file.name.lower()
    if name_lower.endswith(".json.gz"):
        return load_gzipped_json_patterns(pattern_file)
    if name_lower.endswith(".pkl.gz"):
        return load_gzipped_pickle_patterns(pattern_file, allow_pickle=allow_pickle)
    if pattern_file.suffix.lower() == ".json":
        return load_json_patterns(pattern_file)
    if pattern_file.suffix.lower() in (".tsv", ".txt"):
        return load_tsv_patterns(pattern_file)
    if pattern_file.suffix.lower() == ".pkl":
        return load_pickle_patterns(pattern_file, allow_pickle=allow_pickle)
    raise ValueError(
        f"Unsupported file format: {pattern_file.suffix}. Use .json, .tsv, .txt, .pkl, .json.gz, or .pkl.gz"
    )


def _extract_patterns_from_json(raw: object) -> Dict[str, List[str]]:
    if isinstance(raw, dict) and "enzymes" in raw and isinstance(raw["enzymes"], dict):
        site_to_names: Dict[str, List[str]] = {}
        for enz_name, entry in raw["enzymes"].items():
            if isinstance(entry, dict) and isinstance(entry.get("site"), str):
                site_to_names.setdefault(entry["site"].upper(), []).append(str(enz_name))
        return validate_patterns(site_to_names)
    return validate_patterns(raw)


def load_json_patterns(pattern_file: Path) -> Dict[str, List[str]]:
    """Load and validate patterns from a JSON file."""
    with pattern_file.open(encoding="utf-8") as fh:
        raw = json.load(fh)
    return _extract_patterns_from_json(raw)


def load_gzipped_json_patterns(pattern_file: Path) -> Dict[str, List[str]]:
    """Load and validate patterns from a gzipped JSON file."""
    with gzip.open(pattern_file, "rt", encoding="utf-8") as fh:
        raw = json.load(fh)
    return _extract_patterns_from_json(raw)


def _require_allow_pickle(pattern_file: Path, allow_pickle: bool) -> None:
    if not allow_pickle:
        raise ValueError(
            f"Refusing to deserialize pickle file '{pattern_file}' without allow_pickle=True. "
            "Pickle deserialization can execute arbitrary code; pass allow_pickle=True only "
            "for trusted local files, or use JSON/TSV format instead."
        )


def load_pickle_patterns(pattern_file: Path, allow_pickle: bool = False) -> Dict[str, List[str]]:
    """Load and validate patterns from a pickle file.

    Security:
        Pickle files can execute arbitrary code when deserialized. ``allow_pickle=True``
        must be passed explicitly to opt in for trusted local files.
    """
    _require_allow_pickle(pattern_file, allow_pickle)
    with pattern_file.open("rb") as fh:
        raw = pickle.load(fh)
    return validate_patterns(raw)


def load_gzipped_pickle_patterns(pattern_file: Path, allow_pickle: bool = False) -> Dict[str, List[str]]:
    """Load and validate patterns from a gzipped pickle file.

    Security:
        Pickle files can execute arbitrary code when deserialized. ``allow_pickle=True``
        must be passed explicitly to opt in for trusted local files.
    """
    _require_allow_pickle(pattern_file, allow_pickle)
    with gzip.open(pattern_file, "rb") as fh:
        raw = pickle.load(fh)
    return validate_patterns(raw)


def load_tsv_patterns(pattern_file: Path) -> Dict[str, List[str]]:
    """Load patterns from a TSV file (``pattern<tab>name1,name2,...``)."""
    patterns: Dict[str, List[str]] = {}
    with pattern_file.open(encoding="utf-8") as fh:
        reader = csv.reader(fh, delimiter="\t")
        for row in reader:
            if not row or row[0].startswith("#"):
                continue
            if len(row) < 2:
                continue
            pattern = row[0].strip().upper()
            if not pattern:
                continue
            names = [name.strip() for name in row[1].split(",") if name.strip()]
            patterns.setdefault(pattern, []).extend(names)

    if not patterns:
        raise ValueError("No valid patterns found in TSV file")

    return validate_patterns(patterns)
