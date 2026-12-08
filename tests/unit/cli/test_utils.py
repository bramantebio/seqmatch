"""Unit tests for seqmatch CLI utility modules."""

from __future__ import annotations

import gzip
import hashlib
import json
import pickle
from pathlib import Path

import pytest

from seqmatch.cli.utils.file_utils import calculate_file_hash, load_info_file
from seqmatch.cli.utils.metadata import create_metadata, update_automaton_metadata
from seqmatch.cli.utils.pattern_loader import (
    load_gzipped_json_patterns,
    load_gzipped_pickle_patterns,
    load_json_patterns,
    load_patterns,
    load_pickle_patterns,
    load_tsv_patterns,
)
from seqmatch.cli.utils.validation import validate_patterns
from seqmatch.config.automaton import AutomatonConfig


@pytest.mark.unit
class TestFileUtils:
    def test_calculate_file_hash(self, tmp_path: Path) -> None:
        sample = tmp_path / "sample.bin"
        payload = b"GAATTCGGATCC" * 500
        sample.write_bytes(payload)

        expected = hashlib.sha256(payload).hexdigest()
        assert calculate_file_hash(sample) == expected

    def test_load_info_file_formats(self, tmp_path: Path) -> None:
        data = {"source": "rebase", "count": 42}

        json_path = tmp_path / "info.json"
        json_path.write_text(json.dumps(data), encoding="utf-8")
        assert load_info_file(json_path) == data

        json_gz_path = tmp_path / "info.JSON.GZ"
        with gzip.open(json_gz_path, "wt", encoding="utf-8") as fh:
            json.dump(data, fh)
        assert load_info_file(json_gz_path) == data

        pkl_path = tmp_path / "info.pkl"
        with pkl_path.open("wb") as fh:
            pickle.dump(data, fh)
        with pytest.raises(ValueError, match="allow_pickle=True"):
            load_info_file(pkl_path)
        assert load_info_file(pkl_path, allow_pickle=True) == data

        pkl_gz_path = tmp_path / "info.PKL.GZ"
        with gzip.open(pkl_gz_path, "wb") as fh:
            pickle.dump(data, fh)
        with pytest.raises(ValueError, match="allow_pickle=True"):
            load_info_file(pkl_gz_path)
        assert load_info_file(pkl_gz_path, allow_pickle=True) == data

    def test_load_info_file_unsupported_format(self, tmp_path: Path) -> None:
        bad = tmp_path / "info.yaml"
        bad.write_text("source: rebase\n", encoding="utf-8")
        with pytest.raises(ValueError, match="Unsupported info file format"):
            load_info_file(bad)


@pytest.mark.unit
class TestValidation:
    def test_validate_patterns_valid_dict(self) -> None:
        patterns = {"GAATTC": ["EcoRI"], "GGATCC": ["BamHI", "BstI"]}
        assert validate_patterns(patterns) == patterns

    def test_validate_patterns_tuple_unwrapping(self) -> None:
        patterns = {"GAATTC": ["EcoRI"]}
        assert validate_patterns((patterns, {"extra": True})) == patterns

    def test_validate_patterns_invalid_root_type(self) -> None:
        with pytest.raises(ValueError, match="Patterns must be a dictionary"):
            validate_patterns(["GAATTC"])

    def test_validate_patterns_non_string_key(self) -> None:
        with pytest.raises(ValueError, match="Pattern must be string"):
            validate_patterns({123: ["EcoRI"]})

    def test_validate_patterns_invalid_names_value(self) -> None:
        with pytest.raises(ValueError, match="Names must be list of strings"):
            validate_patterns({"GAATTC": "EcoRI"})

        with pytest.raises(ValueError, match="Names must be list of strings"):
            validate_patterns({"GAATTC": ["EcoRI", 42]})


@pytest.mark.unit
class TestPatternLoader:
    def test_load_json_plain_and_rebase_schema(self, tmp_path: Path) -> None:
        plain = {"GAATTC": ["EcoRI"], "GGATCC": ["BamHI"]}
        plain_path = tmp_path / "plain.json"
        plain_path.write_text(json.dumps(plain), encoding="utf-8")
        assert load_patterns(plain_path) == plain
        assert load_json_patterns(plain_path) == plain

        rebase = {
            "enzymes": {
                "EcoRI": {"site": "gaattc", "fst5": 1, "fst3": -5},
                "EcoRI_iso": {"site": "GAATTC", "fst5": 1, "fst3": -5},
                "InvalidEntry": "not_a_dict",
            }
        }
        rebase_path = tmp_path / "rebase.json"
        rebase_path.write_text(json.dumps(rebase), encoding="utf-8")
        assert load_patterns(rebase_path) == {"GAATTC": ["EcoRI", "EcoRI_iso"]}

    def test_load_gzipped_json_patterns(self, tmp_path: Path) -> None:
        plain = {"AAGCTT": ["HindIII"]}
        gz_path = tmp_path / "patterns.json.gz"
        with gzip.open(gz_path, "wt", encoding="utf-8") as fh:
            json.dump(plain, fh)
        assert load_patterns(gz_path) == plain
        assert load_gzipped_json_patterns(gz_path) == plain

    def test_load_pickle_and_gzipped_pickle_patterns(self, tmp_path: Path) -> None:
        plain = {"CTGCAG": ["PstI"]}
        pkl_path = tmp_path / "patterns.pkl"
        with pkl_path.open("wb") as fh:
            pickle.dump(plain, fh)
        with pytest.raises(ValueError, match="allow_pickle=True"):
            load_patterns(pkl_path)
        with pytest.raises(ValueError, match="allow_pickle=True"):
            load_pickle_patterns(pkl_path)
        assert load_patterns(pkl_path, allow_pickle=True) == plain
        assert load_pickle_patterns(pkl_path, allow_pickle=True) == plain

        pkl_gz_path = tmp_path / "patterns.pkl.gz"
        with gzip.open(pkl_gz_path, "wb") as fh:
            pickle.dump((plain, {"meta": 1}), fh)
        with pytest.raises(ValueError, match="allow_pickle=True"):
            load_patterns(pkl_gz_path)
        with pytest.raises(ValueError, match="allow_pickle=True"):
            load_gzipped_pickle_patterns(pkl_gz_path)
        assert load_patterns(pkl_gz_path, allow_pickle=True) == plain
        assert load_gzipped_pickle_patterns(pkl_gz_path, allow_pickle=True) == plain

    def test_load_tsv_and_txt_patterns(self, tmp_path: Path) -> None:
        content = "\n".join(
            [
                "# Header comment",
                "",
                "malformed_single_column",
                "   \tEmptyPattern",
                "gaattc\tEcoRI, EcoRI_HF",
                "GAATTC\tEcoRI_alt",
                "ggatcc\tBamHI",
            ]
        )
        tsv_path = tmp_path / "patterns.tsv"
        tsv_path.write_text(content, encoding="utf-8")
        assert load_patterns(tsv_path) == {
            "GAATTC": ["EcoRI", "EcoRI_HF", "EcoRI_alt"],
            "GGATCC": ["BamHI"],
        }

        txt_path = tmp_path / "patterns.txt"
        txt_path.write_text("AAGCTT\tHindIII\n", encoding="utf-8")
        assert load_patterns(txt_path) == {"AAGCTT": ["HindIII"]}

    def test_load_tsv_empty_raises(self, tmp_path: Path) -> None:
        empty_tsv = tmp_path / "empty.tsv"
        empty_tsv.write_text("# only comments\n\nonly_one_col\n", encoding="utf-8")
        with pytest.raises(ValueError, match="No valid patterns found in TSV file"):
            load_tsv_patterns(empty_tsv)

    def test_load_patterns_unsupported_extension(self, tmp_path: Path) -> None:
        bad = tmp_path / "patterns.csv"
        bad.write_text("GAATTC,EcoRI\n", encoding="utf-8")
        with pytest.raises(ValueError, match="Unsupported file format"):
            load_patterns(bad)


@pytest.mark.unit
class TestMetadataUtils:
    def test_create_metadata_with_and_without_info_file(self, tmp_path: Path) -> None:
        pattern_file = tmp_path / "custom.json"
        pattern_file.write_text('{"GAATTC": ["EcoRI"]}', encoding="utf-8")
        output_file = tmp_path / "custom.pkl.gz"
        output_file.write_bytes(b"compressed-bytes")
        info_file = tmp_path / "custom.info.json"
        info_file.write_text('{"author": "test"}', encoding="utf-8")

        meta = create_metadata(
            name="custom",
            pattern_file=pattern_file,
            output_path=output_file,
            info_file=info_file,
            properties={"source": "unit"},
        )
        assert meta["description"] == "Automaton built from custom.json"
        assert meta["version"] == "1.0.0"
        assert meta["properties"] == {"source": "unit"}
        assert meta["files"]["automaton"]["path"] == "custom.pkl.gz"
        assert meta["files"]["automaton"]["hash"].startswith("sha256:")
        assert meta["files"]["pattern"]["path"] == "custom.json"
        assert meta["files"]["info"]["path"] == "custom.info.json"

        meta_custom = create_metadata(
            name="custom",
            pattern_file=pattern_file,
            output_path=output_file,
            description="Custom description",
            version="2.1.0",
        )
        assert meta_custom["description"] == "Custom description"
        assert meta_custom["version"] == "2.1.0"
        assert "info" not in meta_custom["files"]
        assert meta_custom["properties"] == {}

    def test_update_automaton_metadata(self, isolated_package_root: Path) -> None:
        update_automaton_metadata("test_auto", {"description": "Test", "version": "1.0.0"})
        stored = AutomatonConfig.get_automaton_metadata("test_auto")
        assert stored == {"description": "Test", "version": "1.0.0"}

        metadata_path = isolated_package_root / AutomatonConfig.AUTOMATON_DIR / AutomatonConfig.METADATA_FILE
        assert metadata_path.exists()
