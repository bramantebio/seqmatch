"""
Tests for the seqmatch core API functions.
"""

from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest

from seqmatch.core.api import count_matches, find_patterns, group_by_count
from seqmatch.core.models import SequenceMatch
from seqmatch.core.search import CountBy


@pytest.mark.unit
class TestCoreApi:
    @patch("seqmatch.core.api.AutomatonManager")
    @patch("seqmatch.core.api.SequenceMatcher")
    @patch("seqmatch.core.api.get_standard_automaton_path")
    def test_find_patterns(
        self, mock_get_path, mock_matcher_cls, mock_automaton_mgr, sample_dna_sequence, test_automaton
    ):
        """Test the find_patterns API function."""
        # Mock the automaton path and loading
        mock_path = MagicMock(spec=Path)
        mock_path.exists.return_value = True
        mock_get_path.return_value = mock_path
        mock_automaton_mgr.load_automaton.return_value = test_automaton

        # Mock expected return value with SequenceMatch objects
        expected_matches = [
            SequenceMatch(pattern="ATGC", start=0, end=4, strand=1, names=["pattern1"]),
            SequenceMatch(pattern="CGT", start=5, end=8, strand=1, names=["pattern2"]),
        ]
        mock_matcher_cls.find_matches.return_value = expected_matches

        # Call the API function
        result = find_patterns(
            sequence=sample_dna_sequence, automaton_name="test", topology="linear", min_length=3, max_length=5
        )

        # Verify the result
        assert result == expected_matches

        # Verify correct calls were made
        mock_get_path.assert_called_once_with("test")
        mock_automaton_mgr.load_automaton.assert_called_once_with(mock_path)
        mock_matcher_cls.find_matches.assert_called_once()

    def test_count_matches(self):
        """Test the count_matches API function."""
        # Sample matches using SequenceMatch objects
        matches = [
            SequenceMatch(pattern="ATGC", start=0, end=4, strand=1, names=["pattern1"]),
            SequenceMatch(pattern="CGT", start=5, end=8, strand=1, names=["pattern2"]),
            SequenceMatch(pattern="ATGC", start=10, end=14, strand=1, names=["pattern1"]),
        ]

        # Test count by pattern
        expected_pattern_counts = {"ATGC": 2, "CGT": 1}
        result = count_matches(matches, by=CountBy.PATTERN)
        assert result == expected_pattern_counts

        # Test count by name
        expected_name_counts = {"pattern1": 2, "pattern2": 1}
        result = count_matches(matches, by=CountBy.NAME)
        assert result == expected_name_counts

    def test_group_by_count(self):
        """Test the group_by_count API function."""
        # Sample matches using SequenceMatch objects
        matches = [
            SequenceMatch(pattern="ATGC", start=0, end=4, strand=1, names=["pattern1"]),
            SequenceMatch(pattern="CGT", start=5, end=8, strand=1, names=["pattern2"]),
            SequenceMatch(pattern="ATGC", start=10, end=14, strand=1, names=["pattern1"]),
            SequenceMatch(pattern="GATC", start=15, end=19, strand=1, names=["pattern3"]),
            SequenceMatch(pattern="GATC", start=20, end=24, strand=1, names=["pattern3"]),
            SequenceMatch(pattern="TACG", start=25, end=29, strand=1, names=["pattern4"]),
        ]

        # Group by name
        result = group_by_count(matches, by="name")

        # Expected counts
        expected_counts = {"pattern1": 2, "pattern2": 1, "pattern3": 2, "pattern4": 1}

        # Verify result structure (values should be lists of patterns)
        for count, patterns in result.items():
            assert isinstance(count, int)
            assert isinstance(patterns, list)
            for pattern in patterns:
                assert expected_counts[pattern] == count

        # Verify sorting (keys should be in descending order)
        keys = list(result.keys())
        assert all(keys[i] >= keys[i + 1] for i in range(len(keys) - 1))

    def test_find_patterns_invalid_topology(self):
        """Test find_patterns raises ValueError on invalid topology."""
        with pytest.raises(ValueError, match="Invalid topology"):
            find_patterns(sequence="GAATTC", topology="helix")

    @patch("seqmatch.core.api.get_standard_automaton_path")
    def test_find_patterns_missing_automaton_file(self, mock_get_path):
        """Test find_patterns raises FileNotFoundError when automaton path does not exist."""
        mock_path = MagicMock(spec=Path)
        mock_path.exists.return_value = False
        mock_get_path.return_value = mock_path

        with pytest.raises(FileNotFoundError, match="Automaton file not found"):
            find_patterns(sequence="GAATTC", automaton_name="missing")

    @patch("seqmatch.core.api.AutomatonManager")
    @patch("seqmatch.core.api.SequenceMatcher")
    @patch("seqmatch.core.api.get_standard_automaton_path")
    def test_find_patterns_filters_by_patterns_and_names(
        self, mock_get_path, mock_matcher_cls, mock_automaton_mgr, test_automaton
    ):
        """Test pattern and name filtering including partial name subsetting."""
        mock_path = MagicMock(spec=Path)
        mock_path.exists.return_value = True
        mock_get_path.return_value = mock_path
        mock_automaton_mgr.load_automaton.return_value = test_automaton

        raw_matches = [
            SequenceMatch(pattern="GAATTC", start=0, end=6, strand=1, names=["EcoRI", "EcoRI_HF"]),
            SequenceMatch(pattern="GGATCC", start=10, end=16, strand=1, names=["BamHI"]),
            SequenceMatch(pattern="AAGCTT", start=20, end=26, strand=1, names=["HindIII"]),
        ]
        mock_matcher_cls.find_matches.return_value = raw_matches

        # Filter by pattern (case-insensitive)
        by_pat = find_patterns(sequence="X" * 30, patterns=["gaattc"])
        assert len(by_pat) == 1
        assert by_pat[0].pattern == "GAATTC"
        assert by_pat[0].names == ["EcoRI", "EcoRI_HF"]

        # Filter by partial name subset keeps match with narrowed names list
        by_partial_name = find_patterns(sequence="X" * 30, names=["EcoRI"])
        assert len(by_partial_name) == 1
        assert by_partial_name[0].names == ["EcoRI"]

        # Filter by full name match keeps original match without dropping names
        by_full_name = find_patterns(sequence="X" * 30, names=["BamHI"])
        assert len(by_full_name) == 1
        assert by_full_name[0].names == ["BamHI"]

        # Filter by both pattern and non-matching name returns empty
        by_both_empty = find_patterns(sequence="X" * 30, patterns={"GAATTC"}, names={"BamHI"})
        assert by_both_empty == []

    def test_count_matches_and_group_by_count_invalid_by(self):
        """Test invalid 'by' parameter raises ValueError in count_matches and group_by_count."""
        matches = [SequenceMatch(pattern="ATGC", start=0, end=4, strand=1, names=["p1"])]

        assert count_matches(matches, by="pattern") == {"ATGC": 1}
        assert group_by_count(matches, by=CountBy.PATTERN) == {1: ["ATGC"]}

        with pytest.raises(ValueError, match="'by' must be either 'name' or 'pattern'"):
            count_matches(matches, by="invalid")

        with pytest.raises(ValueError, match="'by' must be either 'name' or 'pattern'"):
            group_by_count(matches, by="invalid")
