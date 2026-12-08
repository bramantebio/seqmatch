"""
Tests for the Aho-Corasick automaton manager.
"""

import gzip
import json
import pickle

import ahocorasick
import pytest

from seqmatch.core.automaton import AutomatonManager, HybridAutomaton


@pytest.mark.unit
class TestAutomatonManager:
    def test_build_automaton_from_dict(self, test_patterns):
        """Test that an automaton can be built from a pattern dictionary."""
        automaton = AutomatonManager.build_automaton(test_patterns)

        # Verify automaton type
        assert isinstance(automaton, ahocorasick.Automaton)

        # Verify patterns are in the automaton
        for pattern in test_patterns:
            assert pattern in automaton

    def test_build_automaton_from_file_formats(self, tmp_path, test_patterns):
        """Test that an automaton can be loaded from legacy pickle formats when allow_pickle=True."""
        dict_path = tmp_path / "dict_automaton.pkl.gz"
        with gzip.open(dict_path, "wb") as f:
            pickle.dump(test_patterns, f)

        # Rejected by default without allow_pickle=True
        with pytest.raises(ValueError, match="allow_pickle=True"):
            AutomatonManager.build_automaton(dict_path)

        automaton1 = AutomatonManager.build_automaton(dict_path, allow_pickle=True)
        assert isinstance(automaton1, ahocorasick.Automaton)

        tuple_path = tmp_path / "tuple_automaton.pkl.gz"
        with gzip.open(tuple_path, "wb") as f:
            pickle.dump((test_patterns, {"info": "test"}), f)

        automaton2 = AutomatonManager.build_automaton(tuple_path, allow_pickle=True)
        assert isinstance(automaton2, ahocorasick.Automaton)

        for pattern in test_patterns:
            assert pattern in automaton1
            assert pattern in automaton2

    def test_build_automaton_empty_patterns(self):
        """Test that building an automaton with empty patterns raises a ValueError."""
        with pytest.raises(ValueError):
            AutomatonManager.build_automaton({})

    def test_build_automaton_invalid_file(self, tmp_path):
        """Test that building an automaton with an invalid pickle file raises an error."""
        invalid_file = tmp_path / "invalid.pkl.gz"
        invalid_file.touch()

        with pytest.raises((pickle.UnpicklingError, EOFError)):
            AutomatonManager.build_automaton(invalid_file, allow_pickle=True)

    def test_round_trip_serialization(self, test_patterns, tmp_path):
        """Test that an automaton can be serialized and reloaded via AutomatonManager."""
        automaton = AutomatonManager.build_automaton(test_patterns)
        assert isinstance(automaton, ahocorasick.Automaton)

        output_path = tmp_path / "saved_automaton.pkl.gz"
        AutomatonManager.serialize_automaton(automaton, output_path, compress=True)

        automaton2 = AutomatonManager.build_automaton(output_path, allow_pickle=True)

        test_seq = "ATGCCGTATGC"  # Contains ATGC and CGT

        results1 = []
        for end_idx, (pattern, names) in automaton.iter(test_seq):
            start_idx = end_idx - len(pattern) + 1
            results1.append((pattern, start_idx, end_idx + 1, 1, names))

        results2 = []
        for end_idx, (pattern, names) in automaton2.iter(test_seq):
            start_idx = end_idx - len(pattern) + 1
            results2.append((pattern, start_idx, end_idx + 1, 1, names))

        results1.sort()
        results2.sort()
        assert results1 == results2

    def test_hybrid_automaton_len_contains_and_gapped_iupac(self):
        """Test HybridAutomaton length, membership checks (trie, gapped site, and concrete match), and validation."""
        hybrid = HybridAutomaton.from_iupac_patterns(
            {
                "GAATTC": ["EcoRI", "EcoRI"],  # duplicate name deduplicated
                "GCCNNNNNGGC": ["BglI"],  # 1024 expansions > 256 -> gapped regex
                "GGATCC": [],  # empty names skipped
            }
        )

        # 1 trie word (GAATTC) + 1 gapped pattern (GCCNNNNNGGC)
        assert len(hybrid) == 2
        assert "GAATTC" in hybrid
        assert "gaattc" in hybrid
        assert "GCCNNNNNGGC" in hybrid
        assert "GCCAAAAAGGC" in hybrid
        assert "gccacgtgggc" in hybrid
        assert "GCCAAAAAGGCT" not in hybrid  # wrong length must not match prefix
        assert "TTTTTTTTTTT" not in hybrid
        assert "GGATCC" not in hybrid

        # Iterating finds both trie and gapped regex hits
        hits = list(hybrid.iter("GAATTCAAAGCCACGTGGGC"))
        matched_names = [names for _end, (_pat, names) in hits]
        assert ["EcoRI"] in matched_names
        assert ["BglI"] in matched_names

    def test_hybrid_automaton_validation_errors(self):
        """Test HybridAutomaton raises ValueError on empty patterns or invalid REBASE JSON."""
        with pytest.raises(ValueError, match="Patterns are empty"):
            HybridAutomaton.from_iupac_patterns({})

        with pytest.raises(ValueError, match="Invalid REBASE JSON"):
            HybridAutomaton.from_rebase_dict({})

        with pytest.raises(ValueError, match="Invalid REBASE JSON"):
            HybridAutomaton.from_rebase_dict({"enzymes": {}})

    def test_build_automaton_passthrough_and_all_file_formats(self, tmp_path, test_patterns):
        """Test AutomatonManager.build_automaton with existing automatons, JSON, JSON.gz, and uncompressed pickle."""
        ac = AutomatonManager.build_automaton(test_patterns)
        assert AutomatonManager.build_automaton(ac) is ac

        hybrid = HybridAutomaton.from_iupac_patterns({"GAATTC": ["EcoRI"]})
        assert AutomatonManager.build_automaton(hybrid) is hybrid

        # Plain JSON
        plain_json = tmp_path / "plain.json"
        plain_json.write_text(json.dumps({"GAATTC": ["EcoRI"]}), encoding="utf-8")
        built_json = AutomatonManager.build_automaton(plain_json)
        assert isinstance(built_json, HybridAutomaton)
        assert "GAATTC" in built_json

        # Gzipped REBASE JSON
        rebase_gz = tmp_path / "rebase.json.gz"
        rebase_data = {
            "enzymes": {
                "EcoRI": {"site": "GAATTC", "fst5": 1, "fst3": -5, "ovhg": -4, "is_palindromic": True},
            }
        }
        with gzip.open(rebase_gz, "wt", encoding="utf-8") as fh:
            json.dump(rebase_data, fh)
        built_rebase = AutomatonManager.build_automaton(rebase_gz)
        assert isinstance(built_rebase, HybridAutomaton)
        assert built_rebase.enzyme_metadata is not None
        assert "EcoRI" in built_rebase.enzyme_metadata

        # Invalid JSON (not a dict)
        bad_json = tmp_path / "bad.json"
        bad_json.write_text(json.dumps(["GAATTC"]), encoding="utf-8")
        with pytest.raises(ValueError, match="Invalid JSON pattern format"):
            AutomatonManager.build_automaton(bad_json)

        # Uncompressed pickle containing a dict
        raw_pkl = tmp_path / "raw.pkl"
        with raw_pkl.open("wb") as fh:
            pickle.dump({"GAATTC": ["EcoRI"]}, fh)
        with pytest.raises(ValueError, match="allow_pickle=True"):
            AutomatonManager.build_automaton(raw_pkl)
        built_pkl = AutomatonManager.build_automaton(raw_pkl, allow_pickle=True)
        assert isinstance(built_pkl, ahocorasick.Automaton)
        assert "GAATTC" in built_pkl

        # Invalid non-dict pickle
        bad_pkl = tmp_path / "bad.pkl"
        with bad_pkl.open("wb") as fh:
            pickle.dump(["not_a_dict"], fh)
        with pytest.raises(ValueError, match="Invalid pattern format"):
            AutomatonManager.build_automaton(bad_pkl, allow_pickle=True)

    def test_serialize_load_and_cache_clear(self, tmp_path, test_patterns):
        """Test serialize_automaton (compressed & uncompressed), load_automaton formats, and clear_cache."""
        AutomatonManager.clear_cache()
        ac = AutomatonManager.build_automaton(test_patterns)
        assert isinstance(ac, ahocorasick.Automaton)

        # Compressed without .gz suffix auto-appends .gz
        no_gz_target = tmp_path / "auto.pkl"
        AutomatonManager.serialize_automaton(ac, no_gz_target, compress=True)
        gz_path = tmp_path / "auto.pkl.gz"
        assert gz_path.exists()
        with pytest.raises(ValueError, match="allow_pickle=True"):
            AutomatonManager.load_automaton(gz_path)
        loaded_gz = AutomatonManager.load_automaton(gz_path, allow_pickle=True)
        assert isinstance(loaded_gz, ahocorasick.Automaton)
        assert "ATGC" in loaded_gz

        # Uncompressed pickle
        raw_path = tmp_path / "raw_auto.pkl"
        AutomatonManager.serialize_automaton(ac, raw_path, compress=False)
        assert raw_path.exists()
        loaded_raw = AutomatonManager.load_automaton(raw_path, allow_pickle=True)
        assert isinstance(loaded_raw, ahocorasick.Automaton)
        assert "ATGC" in loaded_raw

        # Load JSON plain dict (no allow_pickle required)
        plain_json = tmp_path / "plain_load.json"
        plain_json.write_text(json.dumps({"GAATTC": ["EcoRI"]}), encoding="utf-8")
        loaded_plain = AutomatonManager.load_automaton(plain_json)
        assert isinstance(loaded_plain, HybridAutomaton)

        # Load invalid JSON (list)
        bad_json = tmp_path / "bad_load.json"
        bad_json.write_text(json.dumps([1, 2, 3]), encoding="utf-8")
        with pytest.raises(ValueError, match="Invalid JSON pattern format"):
            AutomatonManager.load_automaton(bad_json)

        # Load pickled dict and tuple
        dict_pkl = tmp_path / "dict_load.pkl"
        with dict_pkl.open("wb") as fh:
            pickle.dump({"GAATTC": ["EcoRI"]}, fh)
        assert isinstance(AutomatonManager.load_automaton(dict_pkl, allow_pickle=True), ahocorasick.Automaton)

        tuple_pkl = tmp_path / "tuple_load.pkl"
        with tuple_pkl.open("wb") as fh:
            pickle.dump(({"GGATCC": ["BamHI"]}, {"meta": 1}), fh)
        assert isinstance(AutomatonManager.load_automaton(tuple_pkl, allow_pickle=True), ahocorasick.Automaton)

        # Load unsupported pickled object
        bad_pkl = tmp_path / "bad_load.pkl"
        with bad_pkl.open("wb") as fh:
            pickle.dump(12345, fh)
        with pytest.raises(ValueError, match="Unsupported serialized automaton object"):
            AutomatonManager.load_automaton(bad_pkl, allow_pickle=True)

        AutomatonManager.clear_cache()
