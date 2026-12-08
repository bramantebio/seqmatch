"""Unit tests for seqmatch CLI commands using Typer's CliRunner."""

from __future__ import annotations

import gzip
import json
import pickle
from pathlib import Path
from unittest.mock import patch

import ahocorasick
import pytest
from typer.testing import CliRunner

from seqmatch.cli.build_automaton import app
from seqmatch.config.automaton import AutomatonConfig
from seqmatch.core.automaton import AutomatonManager, HybridAutomaton

runner = CliRunner()


@pytest.mark.unit
class TestBuildCommand:
    def test_build_from_json_compressed_and_metadata(self, isolated_package_root: Path, tmp_path: Path) -> None:
        pattern_file = tmp_path / "enzymes.json"
        pattern_file.write_text(json.dumps({"GAATTC": ["EcoRI"], "GGATCC": ["BamHI"]}), encoding="utf-8")

        props_file = tmp_path / "extra_props.json"
        props_file.write_text(json.dumps({"source": "file", "tier": "base"}), encoding="utf-8")

        sidecar_props = tmp_path / "my_auto.properties.json"
        sidecar_props.write_text(
            json.dumps({"sidecar": "yes", "source": "sidecar", "tier": "sidecar"}), encoding="utf-8"
        )

        result = runner.invoke(
            app,
            [
                "build",
                str(pattern_file),
                "my_auto",
                "--desc",
                "My custom automaton",
                "--version",
                "2.0.0",
                "--props-file",
                str(props_file),
                "--prop",
                "source=cli",
                "--prop",
                "ignored_no_equals",
                "--debug",
            ],
        )

        assert result.exit_code == 0, result.output
        assert "Built automaton my_auto" in result.output

        out_path = isolated_package_root / AutomatonConfig.AUTOMATON_DIR / "my_auto.pkl.gz"
        assert out_path.exists()

        loaded = AutomatonManager.load_automaton(out_path, allow_pickle=True)
        assert isinstance(loaded, ahocorasick.Automaton)
        assert "GAATTC" in loaded

        copied_pattern = isolated_package_root / AutomatonConfig.PATTERN_DIR / "enzymes.json"
        assert copied_pattern.exists()

        meta = AutomatonConfig.get_automaton_metadata("my_auto")
        assert meta["description"] == "My custom automaton"
        assert meta["version"] == "2.0.0"
        # Precedence: sidecar < --props-file < --prop
        assert meta["properties"]["source"] == "cli"
        assert meta["properties"]["tier"] == "base"
        assert meta["properties"]["sidecar"] == "yes"

    def test_build_no_compress_custom_output_and_force(self, isolated_package_root: Path, tmp_path: Path) -> None:
        pattern_file = tmp_path / "sites.tsv"
        pattern_file.write_text("GAATTC\tEcoRI\nAAGCTT\tHindIII\n", encoding="utf-8")
        custom_out = tmp_path / "custom_out"

        first = runner.invoke(
            app,
            ["build", str(pattern_file), "plain_auto", "--output-dir", str(custom_out), "--no-compress"],
        )
        assert first.exit_code == 0, first.output
        assert (custom_out / "plain_auto.pkl").exists()
        assert (custom_out / AutomatonConfig.METADATA_FILE).exists()
        # --output-dir must NOT mutate the installed package's resource directory
        assert not (isolated_package_root / AutomatonConfig.AUTOMATON_DIR / AutomatonConfig.METADATA_FILE).exists()
        assert not (isolated_package_root / AutomatonConfig.PATTERN_DIR / "sites.tsv").exists()

        # Re-running without --force exits 1
        second = runner.invoke(
            app,
            ["build", str(pattern_file), "plain_auto", "--output-dir", str(custom_out), "--no-compress"],
        )
        assert second.exit_code == 1
        assert "already exists" in second.output

        # Re-running with --force overwrites cleanly
        third = runner.invoke(
            app,
            ["build", str(pattern_file), "plain_auto", "--output-dir", str(custom_out), "--no-compress", "--force"],
        )
        assert third.exit_code == 0, third.output

    def test_build_non_ahocorasick_automaton_errors(self, isolated_package_root: Path, tmp_path: Path) -> None:
        pattern_file = tmp_path / "sites.json"
        pattern_file.write_text(json.dumps({"GAATTC": ["EcoRI"]}), encoding="utf-8")
        hybrid = HybridAutomaton.from_iupac_patterns({"GAATTC": ["EcoRI"]})

        with patch("seqmatch.cli.commands.build.AutomatonManager.build_automaton", return_value=hybrid):
            result = runner.invoke(app, ["build", str(pattern_file), "bad_type"])

        assert result.exit_code == 1
        assert "Cannot serialize non-Aho-Corasick automaton" in result.output

    def test_build_invalid_pattern_file_errors(self, isolated_package_root: Path, tmp_path: Path) -> None:
        bad_file = tmp_path / "sites.csv"
        bad_file.write_text("GAATTC,EcoRI\n", encoding="utf-8")

        result = runner.invoke(app, ["build", str(bad_file), "bad_ext"])
        assert result.exit_code == 1
        assert "Error:" in result.output


@pytest.mark.unit
class TestBuildDefaultsCommand:
    def test_build_defaults_empty_dir(self, isolated_package_root: Path, tmp_path: Path) -> None:
        empty_dir = tmp_path / "empty_patterns"
        empty_dir.mkdir()
        out_dir = tmp_path / "out_autos"

        result = runner.invoke(app, ["build-defaults", "--pattern-dir", str(empty_dir), "--output-dir", str(out_dir)])
        assert result.exit_code == 0, result.output
        assert "No pattern files found!" in result.output

    def test_build_defaults_verifies_json_and_builds_pickles(self, isolated_package_root: Path, tmp_path: Path) -> None:
        pattern_dir = tmp_path / "patterns"
        pattern_dir.mkdir()
        out_dir = tmp_path / "autos"
        props_file = tmp_path / "defaults_props.json"
        props_file.write_text(json.dumps({"origin": "defaults"}), encoding="utf-8")

        # JSON table (verified, not converted to pickle)
        (pattern_dir / "table1.json").write_text(json.dumps({"GAATTC": ["EcoRI"]}), encoding="utf-8")
        # Sidecar files should be skipped
        (pattern_dir / "table1.properties.json").write_text(json.dumps({"k": "v"}), encoding="utf-8")
        (pattern_dir / "table1.info.json").write_text(json.dumps({"k": "v"}), encoding="utf-8")

        # Gzipped JSON table (verified)
        with gzip.open(pattern_dir / "table2.json.gz", "wt", encoding="utf-8") as fh:
            json.dump({"GGATCC": ["BamHI"]}, fh)

        # Pickle pattern file (built into output_dir)
        with (pattern_dir / "legacy.pkl").open("wb") as fh:
            pickle.dump({"AAGCTT": ["HindIII"]}, fh)

        # Gzipped pickle pattern file (built into output_dir)
        with gzip.open(pattern_dir / "legacy_gz.pkl.gz", "wb") as fh:
            pickle.dump({"CTGCAG": ["PstI"]}, fh)

        # Without --allow-pickle, pickle pattern files are rejected
        rejected = runner.invoke(
            app,
            ["build-defaults", "--pattern-dir", str(pattern_dir), "--output-dir", str(out_dir)],
        )
        assert rejected.exit_code == 1
        assert "allow_pickle=True" in rejected.output

        first = runner.invoke(
            app,
            [
                "build-defaults",
                "--pattern-dir",
                str(pattern_dir),
                "--output-dir",
                str(out_dir),
                "--desc",
                "Default batch",
                "--version",
                "1.2.3",
                "--props-file",
                str(props_file),
                "--prop",
                "env=test",
                "--prop",
                "no_equals_ignored",
                "--allow-pickle",
            ],
        )
        assert first.exit_code == 0, first.output
        assert "Verified JSON pattern table table1" in first.output
        assert "Verified JSON pattern table table2" in first.output
        assert "Built legacy -> legacy.pkl.gz" in first.output
        assert "Built legacy_gz -> legacy_gz.pkl.gz" in first.output
        assert (out_dir / "legacy.pkl.gz").exists()
        assert (out_dir / "legacy_gz.pkl.gz").exists()

        # Metadata is written to --output-dir without mutating installed package resources
        assert not (isolated_package_root / AutomatonConfig.AUTOMATON_DIR / AutomatonConfig.METADATA_FILE).exists()
        out_meta = json.loads((out_dir / AutomatonConfig.METADATA_FILE).read_text(encoding="utf-8"))
        meta = out_meta["legacy"]
        assert meta["description"] == "Default batch"
        assert meta["version"] == "1.2.3"
        assert meta["properties"] == {"origin": "defaults", "env": "test"}

        # Re-run without --force and with --debug skips existing pickles
        second = runner.invoke(
            app,
            [
                "build-defaults",
                "--pattern-dir",
                str(pattern_dir),
                "--output-dir",
                str(out_dir),
                "--debug",
                "--allow-pickle",
            ],
        )
        assert second.exit_code == 0, second.output
        assert "Skipping legacy" in second.output

        # Re-run with --force and --no-compress builds uncompressed .pkl
        third = runner.invoke(
            app,
            [
                "build-defaults",
                "--pattern-dir",
                str(pattern_dir),
                "--output-dir",
                str(out_dir),
                "--force",
                "--no-compress",
                "--allow-pickle",
            ],
        )
        assert third.exit_code == 0, third.output
        assert (out_dir / "legacy.pkl").exists()

    def test_build_defaults_error_handling(self, isolated_package_root: Path, tmp_path: Path) -> None:
        pattern_dir = tmp_path / "bad_patterns"
        pattern_dir.mkdir()
        (pattern_dir / "broken.json").write_text("not valid json{{{", encoding="utf-8")

        result = runner.invoke(app, ["build-defaults", "--pattern-dir", str(pattern_dir)])
        assert result.exit_code == 1
        assert "Error:" in result.output


@pytest.mark.unit
class TestListCommand:
    def test_list_empty(self, isolated_package_root: Path) -> None:
        result = runner.invoke(app, ["list"])
        assert result.exit_code == 0, result.output
        assert "No automatons found" in result.output

    def test_list_discovered_filter_properties_and_broken(self, isolated_package_root: Path) -> None:
        pattern_dir = isolated_package_root / AutomatonConfig.PATTERN_DIR
        automaton_dir = isolated_package_root / AutomatonConfig.AUTOMATON_DIR

        # Valid JSON table
        (pattern_dir / "alpha.json").write_text(json.dumps({"GAATTC": ["EcoRI"]}), encoding="utf-8")

        # Valid pickled automaton with metadata + properties
        ac = AutomatonManager.build_automaton({"GGATCC": ["BamHI"], "AAGCTT": ["HindIII"]})
        assert isinstance(ac, ahocorasick.Automaton)
        AutomatonManager.serialize_automaton(ac, automaton_dir / "beta.pkl.gz", compress=True)
        AutomatonConfig.update_automaton_metadata(
            "beta",
            {"description": "Beta enzymes", "properties": {"source": "custom", "count": 2}},
        )

        # Broken pickle file so load_automaton fails and renders '?'
        (automaton_dir / "corrupt.pkl").write_bytes(b"not a pickle")

        all_res = runner.invoke(app, ["list", "--properties", "--allow-pickle"])
        assert all_res.exit_code == 0, all_res.output
        assert "alpha" in all_res.output
        assert "beta" in all_res.output
        assert "corrupt" in all_res.output
        assert "?" in all_res.output
        assert "Beta enzymes" in all_res.output
        assert "source: custom" in all_res.output

        # Filter matching only beta
        filtered = runner.invoke(app, ["list", "--pattern", "BET"])
        assert filtered.exit_code == 0, filtered.output
        assert "beta" in filtered.output
        assert "alpha" not in filtered.output

        # Filter matching nothing
        none_res = runner.invoke(app, ["list", "--pattern", "zzz_nonexistent"])
        assert none_res.exit_code == 0, none_res.output
        assert "No automatons found" in none_res.output

    def test_list_error_handling(self, isolated_package_root: Path) -> None:
        with patch.object(AutomatonConfig, "discover_automatons", side_effect=RuntimeError("boom")):
            result = runner.invoke(app, ["list"])
        assert result.exit_code == 1
        assert "Error: boom" in result.output
