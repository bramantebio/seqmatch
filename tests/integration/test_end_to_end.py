"""
Integration tests for seqmatch functionality.
"""

import json
import tempfile
from pathlib import Path
from unittest.mock import patch

import pytest

from seqmatch.core.api import count_matches, find_patterns
from seqmatch.restriction.sites import find_restriction_sites
from seqmatch.utils.dna import reverse_complement


@pytest.mark.integration
class TestSeqMatchIntegration:
    @pytest.fixture
    def test_sequence(self):
        """A test sequence with known patterns."""
        # This sequence contains:
        # - EcoRI site (GAATTC) at position 5
        # - BamHI site (GGATCC) at position 19
        # - EcoRI site again at position 29
        return "ACGTGGAATTCACGTACGTGGATCCATCGGAATTCTAGCATCG"

    @patch("seqmatch.config.resources.get_resource_dir")
    def test_find_restriction_sites_integration(self, mock_resource_dir, test_sequence, test_automaton_file, tmp_path):
        """Test end-to-end restriction site finding with a custom JSON automaton table."""
        # Create a mock resource directory structure
        automaton_dir = tmp_path / "restriction"
        automaton_dir.mkdir(parents=True)

        # Copy the test automaton JSON to the mock resource directory
        test_file_path = automaton_dir / "rebase_commercial_expanded.json"
        test_file_path.write_bytes(test_automaton_file.read_bytes())

        # Set the mock resource directory
        mock_resource_dir.return_value = tmp_path

        # Call the function to find restriction sites
        with patch("seqmatch.config.functions.get_standard_automaton_path", return_value=test_file_path):
            results = find_restriction_sites(sequence=test_sequence, topology="linear")

            # Verify we got at least one result
            assert len(results) > 0

            # Verify the result format
            for site in results:
                assert 0 <= site.start < site.end <= len(test_sequence)
                if site.strand == 1:
                    assert test_sequence[site.start : site.end] == site.recognition_sequence
                else:
                    assert reverse_complement(test_sequence[site.start : site.end]) == site.recognition_sequence

    def test_integration_workflow(self, test_sequence, test_patterns):
        """Test a common workflow of pattern finding and counting."""
        with tempfile.TemporaryDirectory() as tmp_dir:
            automaton_path = Path(tmp_dir) / "test_automaton.json"
            automaton_path.write_text(json.dumps(test_patterns), encoding="utf-8")

            with patch("seqmatch.config.functions.get_standard_automaton_path", return_value=automaton_path):
                matches = find_patterns(sequence=test_sequence, topology="linear")

                assert len(matches) > 0

                pattern_counts = count_matches(matches)

                assert isinstance(pattern_counts, dict)
                assert len(pattern_counts) > 0

                pattern = list(test_patterns.keys())[0]
                if pattern in test_sequence:
                    assert pattern in pattern_counts or any(
                        p in pattern_counts for p in test_patterns.keys() if p in test_sequence
                    )

    @patch("seqmatch.config.functions.get_standard_automaton_path")
    def test_circular_vs_linear(self, mock_get_path, test_automaton_file):
        """Test differences between circular and linear searches."""
        mock_get_path.return_value = test_automaton_file

        # Sequence where "ATGC" spans the origin ("AT" at end + "GC" at start)
        sequence = "GCTACGTACGATCGTAGCTAGCTGCTAGCTAGCTAT"

        linear_matches = find_patterns(sequence=sequence, topology="linear")
        circular_matches = find_patterns(sequence=sequence, topology="circular")

        origin_spanning = [match for match in circular_matches if match.start > match.end]
        assert len(origin_spanning) > 0

        for span_match in origin_spanning:
            assert span_match not in linear_matches

    def test_real_restriction_automaton_workflow(self, puc19_sequence):
        """
        Test a complete restriction enzyme workflow using the real REBASE automaton.

        This test intentionally avoids any mocking to provide a true end-to-end test
        with the production automaton.
        """
        common_enzymes = ["EcoRI", "BamHI", "HindIII", "NdeI", "XhoI", "SalI", "PstI", "XbaI"]

        matches = find_restriction_sites(sequence=puc19_sequence, topology="circular", names=common_enzymes)

        assert len(matches) > 0, "No restriction sites found in pUC19 with real automaton"

        name_counts = {}
        for match in matches:
            enzyme = match.enzyme_name
            name_counts[enzyme] = name_counts.get(enzyme, 0) + 1

        assert any(enzyme in name_counts for enzyme in common_enzymes), "No common enzymes found"

        for match in matches:
            assert 0 <= match.start < len(puc19_sequence), f"Invalid start position: {match.start}"
            assert 0 < match.end <= len(puc19_sequence), f"Invalid end position: {match.end}"

            if match.start < match.end:
                matched_seq = puc19_sequence[match.start : match.end]
            else:
                # Origin-spanning circular match wraps across position 0 (start > end)
                matched_seq = puc19_sequence[match.start :] + puc19_sequence[: match.end]

            if match.strand == 1:
                assert matched_seq == match.recognition_sequence, f"Pattern mismatch at {match.start}:{match.end}"
            else:
                assert reverse_complement(matched_seq) == match.recognition_sequence, (
                    f"Reverse complement pattern mismatch at {match.start}:{match.end}"
                )
