"""
Tests for the restriction site finding functionality.
"""

from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest
from ahocorasick import Automaton

from seqmatch.core.automaton import EnzymeMetadata
from seqmatch.core.enum import SequenceTopology
from seqmatch.core.exceptions import RestrictionSiteError
from seqmatch.core.models import SequenceMatch
from seqmatch.restriction.models import RestrictionSite
from seqmatch.restriction.sites import (
    compute_cut_positions,
    convert_to_reference_format,
    count_unique_positions_by_enzyme,
    filter_sites_by_cut_frequency,
    filter_sites_by_region,
    filter_sites_by_size,
    find_enzymes_cutting_between,
    find_non_cutters,
    find_restriction_sites,
    find_unique_cutters,
    get_cut_frequency_map,
    group_sites_by_enzyme,
    group_sites_by_unique_positions,
)


@pytest.mark.unit
class TestRestrictionSites:
    @patch("seqmatch.restriction.sites.SequenceMatcher")
    @patch("seqmatch.restriction.sites.AutomatonManager")
    @patch("seqmatch.restriction.sites.get_standard_automaton_path")
    def test_find_restriction_sites(self, mock_get_path, mock_automaton_mgr, mock_matcher_cls, sample_dna_sequence):
        """Test that restriction sites are found correctly."""
        # Set up the mocks
        mock_automaton = MagicMock(spec=Automaton)
        mock_automaton_mgr.load_automaton.return_value = mock_automaton

        # Mock the pattern matching results
        mock_patterns = [
            SequenceMatch(pattern="GGATCC", start=10, end=16, strand=1, names=["BamHI"]),  # BamHI site
            SequenceMatch(pattern="GAATTC", start=20, end=26, strand=1, names=["EcoRI"]),  # EcoRI site
            SequenceMatch(pattern="CTGCAG", start=30, end=36, strand=1, names=["PstI"]),  # PstI site
        ]
        mock_matcher_cls.find_matches.return_value = mock_patterns

        # Create expected restriction sites
        expected_sites = [
            RestrictionSite(enzyme_name="BamHI", recognition_sequence="GGATCC", start=10, end=16, strand=1),
            RestrictionSite(enzyme_name="EcoRI", recognition_sequence="GAATTC", start=20, end=26, strand=1),
            RestrictionSite(enzyme_name="PstI", recognition_sequence="CTGCAG", start=30, end=36, strand=1),
        ]

        # Call the function
        result = find_restriction_sites(
            sequence=sample_dna_sequence, topology="linear", names=["BamHI", "EcoRI", "PstI"]
        )

        # Verify the result
        assert len(result) == len(expected_sites)
        for i, site in enumerate(result):
            assert site.enzyme_name == expected_sites[i].enzyme_name
            assert site.recognition_sequence == expected_sites[i].recognition_sequence
            assert site.start == expected_sites[i].start
            assert site.end == expected_sites[i].end
            assert site.strand == expected_sites[i].strand

        # Verify the automaton was loaded correctly
        mock_get_path.assert_called_once_with("rebase_commercial_expanded")
        mock_automaton_mgr.load_automaton.assert_called_once()

        # Verify the matcher was used correctly as a static method
        mock_matcher_cls.find_matches.assert_called_once()

    @patch("seqmatch.restriction.sites.SequenceMatcher")
    @patch("seqmatch.restriction.sites.AutomatonManager")
    @patch("seqmatch.restriction.sites.get_standard_automaton_path")
    def test_find_restriction_sites_with_custom_automaton(
        self, mock_get_path, mock_automaton_mgr, mock_matcher_cls, sample_dna_sequence
    ):
        """Test that restriction sites can be found with a custom automaton."""
        # Set up the mocks
        mock_automaton = MagicMock(spec=Automaton)
        mock_automaton_mgr.load_automaton.return_value = mock_automaton

        # Mock the pattern matching results
        mock_patterns = [
            SequenceMatch(pattern="GGATCC", start=10, end=16, strand=1, names=["BamHI"]),  # BamHI site
        ]
        mock_matcher_cls.find_matches.return_value = mock_patterns

        # Create expected restriction sites
        expected_sites = [
            RestrictionSite(enzyme_name="BamHI", recognition_sequence="GGATCC", start=10, end=16, strand=1),
        ]

        # Call the function with a custom automaton name
        result = find_restriction_sites(
            sequence=sample_dna_sequence, topology="circular", names=["BamHI"], automaton_name="custom_automaton"
        )

        # Verify the result
        assert len(result) == len(expected_sites)
        assert result[0].enzyme_name == expected_sites[0].enzyme_name
        assert result[0].recognition_sequence == expected_sites[0].recognition_sequence
        assert result[0].start == expected_sites[0].start
        assert result[0].end == expected_sites[0].end
        assert result[0].strand == expected_sites[0].strand

        # Verify the custom automaton was loaded
        mock_get_path.assert_called_once_with("custom_automaton")
        mock_automaton_mgr.load_automaton.assert_called_once()

        # Verify the matcher was used correctly as a static method with circular topology
        mock_matcher_cls.find_matches.assert_called_once()

    @patch("seqmatch.restriction.sites.SequenceMatcher")
    @patch("seqmatch.restriction.sites.AutomatonManager")
    @patch("seqmatch.restriction.sites.get_standard_automaton_path")
    def test_find_restriction_sites_no_enzymes(
        self, mock_get_path, mock_automaton_mgr, mock_matcher_cls, sample_dna_sequence
    ):
        """Test that all restriction sites are found when no enzymes are specified."""
        # Set up the mocks
        mock_automaton = MagicMock(spec=Automaton)
        mock_automaton_mgr.load_automaton.return_value = mock_automaton

        # Mock the pattern matching results
        mock_patterns = [
            SequenceMatch(pattern="GGATCC", start=10, end=16, strand=1, names=["BamHI"]),  # BamHI site
            SequenceMatch(pattern="GAATTC", start=20, end=26, strand=1, names=["EcoRI"]),  # EcoRI site
        ]
        mock_matcher_cls.find_matches.return_value = mock_patterns

        # Create expected restriction sites
        expected_sites = [
            RestrictionSite(enzyme_name="BamHI", recognition_sequence="GGATCC", start=10, end=16, strand=1),
            RestrictionSite(enzyme_name="EcoRI", recognition_sequence="GAATTC", start=20, end=26, strand=1),
        ]

        # Call the function without specifying enzymes
        result = find_restriction_sites(sequence=sample_dna_sequence, topology="linear")

        # Verify the result
        assert len(result) == len(expected_sites)
        for i, site in enumerate(result):
            assert site.enzyme_name == expected_sites[i].enzyme_name
            assert site.recognition_sequence == expected_sites[i].recognition_sequence
            assert site.start == expected_sites[i].start
            assert site.end == expected_sites[i].end
            assert site.strand == expected_sites[i].strand

        # Verify the automaton was loaded correctly
        mock_get_path.assert_called_once_with("rebase_commercial_expanded")
        mock_automaton_mgr.load_automaton.assert_called_once()

        # Verify the matcher was used correctly as a static method without enzyme filters
        mock_matcher_cls.find_matches.assert_called_once()

    @patch("seqmatch.restriction.sites.SequenceMatcher")
    @patch("seqmatch.restriction.sites.AutomatonManager")
    @patch("seqmatch.restriction.sites.get_standard_automaton_path")
    def test_empty_sequence(self, mock_get_path, mock_automaton_mgr, mock_matcher_cls):
        """Test behavior with an empty sequence."""
        # Set up the mocks
        mock_automaton = MagicMock(spec=Automaton)
        mock_automaton_mgr.load_automaton.return_value = mock_automaton

        # Mock the pattern matching results for empty sequence
        mock_matcher_cls.find_matches.return_value = []

        # Call the function with an empty sequence
        result = find_restriction_sites(sequence="", topology="linear")

        # Should return empty list, not error
        assert result == []

        # Verify the automaton was loaded correctly
        mock_get_path.assert_called_once()
        mock_automaton_mgr.load_automaton.assert_called_once()

        # Verify the matcher was used correctly as a static method with empty sequence
        mock_matcher_cls.find_matches.assert_called_once()

    def test_invalid_topology(self):
        """Test error handling for invalid topology."""
        # Should raise ValueError for invalid topology
        with pytest.raises(ValueError, match="Invalid topology"):
            find_restriction_sites(sequence="ATGC", topology="invalid")

    @patch("seqmatch.restriction.sites.SequenceMatcher")
    @patch("seqmatch.restriction.sites.AutomatonManager")
    @patch("seqmatch.restriction.sites.get_standard_automaton_path")
    def test_very_short_sequence(self, mock_get_path, mock_automaton_mgr, mock_matcher_cls):
        """Test with sequence shorter than any recognition site."""
        # Set up the mocks
        mock_automaton = MagicMock(spec=Automaton)
        mock_automaton_mgr.load_automaton.return_value = mock_automaton

        # Mock the pattern matching results for short sequence
        mock_matcher_cls.find_matches.return_value = []

        # Most restriction sites are at least 4bp, test with shorter
        result = find_restriction_sites(sequence="AT", topology="linear")

        # Should return empty list
        assert result == []

        # Verify the matcher was used correctly as a static method with short sequence
        mock_matcher_cls.find_matches.assert_called_once()

    @patch("seqmatch.restriction.sites.SequenceMatcher")
    @patch("seqmatch.restriction.sites.AutomatonManager")
    @patch("seqmatch.restriction.sites.get_standard_automaton_path")
    def test_exception_handling(self, mock_get_path, mock_automaton_mgr, mock_matcher_cls):
        """Test that exceptions during pattern matching are properly handled."""
        # Set up the mocks
        mock_automaton = MagicMock(spec=Automaton)
        mock_automaton_mgr.load_automaton.return_value = mock_automaton

        # Make matcher raise an exception
        mock_matcher_cls.find_matches.side_effect = Exception("Test error")

        # Should wrap the exception in a RestrictionSiteError
        with pytest.raises(RestrictionSiteError, match="Error finding restriction sites"):
            find_restriction_sites(sequence="ATGC", topology="linear")

    def test_filter_sites_by_size(self):
        """Test filtering restriction sites by size."""
        # Create test sites
        sites = [
            RestrictionSite(enzyme_name="TestEnzyme1", recognition_sequence="AT", start=0, end=2, strand=1),  # 2bp
            RestrictionSite(enzyme_name="TestEnzyme2", recognition_sequence="ATGC", start=5, end=9, strand=1),  # 4bp
            RestrictionSite(
                enzyme_name="TestEnzyme3", recognition_sequence="ATGCAT", start=10, end=16, strand=1
            ),  # 6bp
            RestrictionSite(
                enzyme_name="TestEnzyme4", recognition_sequence="ATGCATGC", start=20, end=28, strand=1
            ),  # 8bp
        ]

        # Test min_size filter
        min_filtered = filter_sites_by_size(sites, min_size=4)
        assert len(min_filtered) == 3  # Should exclude the 2bp site
        assert min_filtered[0].recognition_sequence == "ATGC"

        # Test max_size filter
        max_filtered = filter_sites_by_size(sites, max_size=6)
        assert len(max_filtered) == 3  # Should exclude the 8bp site

        # Test min and max size filter
        range_filtered = filter_sites_by_size(sites, min_size=4, max_size=6)
        assert len(range_filtered) == 2  # Should include only 4bp and 6bp sites
        assert set(site.recognition_sequence for site in range_filtered) == {"ATGC", "ATGCAT"}

        # Test no filter
        no_filter = filter_sites_by_size(sites)
        assert no_filter == sites  # Should return all sites

    def test_filter_sites_no_matches(self):
        """Test filtering when no sites match the criteria."""
        sites = [
            RestrictionSite(enzyme_name="TestEnzyme1", recognition_sequence="AT", start=0, end=2, strand=1),
            RestrictionSite(enzyme_name="TestEnzyme2", recognition_sequence="ATGC", start=5, end=9, strand=1),
        ]

        # Filter with impossible criteria
        filtered = filter_sites_by_size(sites, min_size=10)
        assert filtered == []  # Should return empty list

        # Filter empty list
        empty_filtered = filter_sites_by_size([], min_size=4)
        assert empty_filtered == []

    def test_filter_sites_by_cut_frequency(self):
        """Test filtering sites by cut frequency."""
        sites = [
            RestrictionSite(enzyme_name="EcoRI", recognition_sequence="GAATTC", start=10, end=16, strand=1),
            RestrictionSite(enzyme_name="BamHI", recognition_sequence="GGATCC", start=20, end=26, strand=1),
            RestrictionSite(enzyme_name="HindIII", recognition_sequence="AAGCTT", start=30, end=36, strand=1),
            RestrictionSite(
                enzyme_name="BamHI", recognition_sequence="GGATCC", start=40, end=46, strand=1
            ),  # BamHI cuts twice
            RestrictionSite(enzyme_name="PstI", recognition_sequence="CTGCAG", start=50, end=56, strand=1),
            RestrictionSite(
                enzyme_name="EcoRI", recognition_sequence="GAATTC", start=60, end=66, strand=1
            ),  # EcoRI cuts twice
        ]

        # Test exact frequency
        result_exact = filter_sites_by_cut_frequency(sites, frequency=2)
        assert set(result_exact.keys()) == {"EcoRI", "BamHI"}
        assert len(result_exact["EcoRI"]) == 2
        assert len(result_exact["BamHI"]) == 2

        # Test minimum frequency
        result_min = filter_sites_by_cut_frequency(sites, min_frequency=2)
        assert set(result_min.keys()) == {"EcoRI", "BamHI"}

        # Test maximum frequency
        result_max = filter_sites_by_cut_frequency(sites, max_frequency=1)
        assert set(result_max.keys()) == {"HindIII", "PstI"}
        assert len(result_max["HindIII"]) == 1
        assert len(result_max["PstI"]) == 1

        # Test min and max combined
        result_range = filter_sites_by_cut_frequency(sites, min_frequency=1, max_frequency=1)
        assert set(result_range.keys()) == {"HindIII", "PstI"}

    def test_filter_sites_by_region(self):
        """Test filtering sites by region."""
        sites = [
            RestrictionSite(enzyme_name="EcoRI", recognition_sequence="GAATTC", start=10, end=16, strand=1),
            RestrictionSite(enzyme_name="BamHI", recognition_sequence="GGATCC", start=20, end=26, strand=1),
            RestrictionSite(enzyme_name="HindIII", recognition_sequence="AAGCTT", start=30, end=36, strand=1),
            RestrictionSite(enzyme_name="BamHI", recognition_sequence="GGATCC", start=40, end=46, strand=1),
            RestrictionSite(enzyme_name="PstI", recognition_sequence="CTGCAG", start=50, end=56, strand=1),
        ]

        # Test exact region (end is exclusive)
        result = filter_sites_by_region(sites, 20, 40)
        assert len(result) == 2
        assert sites[1] in result  # BamHI at 20
        assert sites[2] in result  # HindIII at 30
        assert sites[3] not in result  # BamHI at 40 is excluded

        # Test region that includes boundaries
        result = filter_sites_by_region(sites, 10, 26)
        assert len(result) == 2
        assert sites[0] in result  # EcoRI at 10
        assert sites[1] in result  # BamHI at 20

        # Test region with no sites
        result = filter_sites_by_region(sites, 57, 59)
        assert len(result) == 0

        # Test region with invalid parameters
        with pytest.raises(ValueError):
            filter_sites_by_region(sites, -1, 40)  # Negative start

        with pytest.raises(ValueError):
            filter_sites_by_region(sites, 50, 40)  # End before start

    def test_find_unique_cutters(self):
        """Test finding enzymes that cut exactly once."""
        sites = [
            RestrictionSite(enzyme_name="EcoRI", recognition_sequence="GAATTC", start=10, end=16, strand=1),
            RestrictionSite(enzyme_name="BamHI", recognition_sequence="GGATCC", start=20, end=26, strand=1),
            RestrictionSite(enzyme_name="HindIII", recognition_sequence="AAGCTT", start=30, end=36, strand=1),
            RestrictionSite(
                enzyme_name="BamHI", recognition_sequence="GGATCC", start=40, end=46, strand=1
            ),  # BamHI cuts twice
            RestrictionSite(enzyme_name="PstI", recognition_sequence="CTGCAG", start=50, end=56, strand=1),
        ]

        result = find_unique_cutters(sites)
        assert set(result.keys()) == {"EcoRI", "HindIII", "PstI"}
        assert len(result["EcoRI"]) == 1
        assert len(result["HindIII"]) == 1
        assert len(result["PstI"]) == 1

        # Test with empty sites
        result_empty = find_unique_cutters([])
        assert result_empty == {}

    def test_find_non_cutters(self):
        """Test finding enzymes that don't cut the sequence."""
        sites = [
            RestrictionSite(enzyme_name="EcoRI", recognition_sequence="GAATTC", start=10, end=16, strand=1),
            RestrictionSite(enzyme_name="BamHI", recognition_sequence="GGATCC", start=20, end=26, strand=1),
            RestrictionSite(enzyme_name="HindIII", recognition_sequence="AAGCTT", start=30, end=36, strand=1),
        ]

        all_enzymes = {"EcoRI", "BamHI", "HindIII", "PstI", "SalI", "XhoI"}
        result = find_non_cutters(sites, all_enzymes)

        assert result == {"PstI", "SalI", "XhoI"}

    def test_group_sites_by_enzyme(self):
        """Test grouping sites by enzyme."""
        sites = [
            RestrictionSite(enzyme_name="EcoRI", recognition_sequence="GAATTC", start=10, end=16, strand=1),
            RestrictionSite(enzyme_name="BamHI", recognition_sequence="GGATCC", start=20, end=26, strand=1),
            RestrictionSite(enzyme_name="BamHI", recognition_sequence="GGATCC", start=30, end=36, strand=1),
        ]

        result = group_sites_by_enzyme(sites)

        assert "EcoRI" in result
        assert "BamHI" in result

        assert len(result["EcoRI"]) == 1
        assert len(result["BamHI"]) == 2

        # Check structure of grouped items
        assert isinstance(result["EcoRI"], list)
        assert isinstance(result["EcoRI"][0], RestrictionSite)

    def test_get_cut_frequency_map(self):
        """Test getting a map of enzymes to their cut frequencies."""
        sites = [
            RestrictionSite(enzyme_name="EcoRI", recognition_sequence="GAATTC", start=10, end=16, strand=1),
            RestrictionSite(enzyme_name="BamHI", recognition_sequence="GGATCC", start=20, end=26, strand=1),
            RestrictionSite(enzyme_name="HindIII", recognition_sequence="AAGCTT", start=30, end=36, strand=1),
            RestrictionSite(
                enzyme_name="BamHI", recognition_sequence="GGATCC", start=40, end=46, strand=1
            ),  # BamHI cuts twice
            RestrictionSite(enzyme_name="PstI", recognition_sequence="CTGCAG", start=50, end=56, strand=1),
            RestrictionSite(
                enzyme_name="PstI", recognition_sequence="CTGCAG", start=60, end=66, strand=1
            ),  # PstI cuts twice
        ]

        result = get_cut_frequency_map(sites)

        assert result["EcoRI"] == 1
        assert result["BamHI"] == 2
        assert result["HindIII"] == 1
        assert result["PstI"] == 2

    def test_find_enzymes_cutting_between(self):
        """Test finding enzymes that cut between specific positions."""
        sites = [
            RestrictionSite(enzyme_name="EcoRI", recognition_sequence="GAATTC", start=10, end=16, strand=1),
            RestrictionSite(enzyme_name="BamHI", recognition_sequence="GGATCC", start=20, end=26, strand=1),
            RestrictionSite(enzyme_name="HindIII", recognition_sequence="AAGCTT", start=30, end=36, strand=1),
            RestrictionSite(
                enzyme_name="BamHI", recognition_sequence="GGATCC", start=40, end=46, strand=1
            ),  # BamHI cuts inside and outside
            RestrictionSite(
                enzyme_name="PstI", recognition_sequence="CTGCAG", start=50, end=56, strand=1
            ),  # PstI only cuts outside
            RestrictionSite(
                enzyme_name="EcoRI", recognition_sequence="GAATTC", start=60, end=66, strand=1
            ),  # EcoRI cuts outside [15, 40)
        ]

        # Region [15, 40) (end is exclusive): EcoRI at 10 and 60 are both outside
        result_inside = find_enzymes_cutting_between(sites, 15, 40, cut_outside=False)
        assert "HindIII" in result_inside  # HindIII only cuts inside
        assert "BamHI" not in result_inside  # BamHI cuts both inside and outside
        assert "EcoRI" not in result_inside  # EcoRI cuts outside
        assert "PstI" not in result_inside  # PstI cuts outside

        # In region [15, 40), only BamHI cuts both inside and outside
        result_both = find_enzymes_cutting_between(sites, 15, 40, cut_outside=True)
        assert "BamHI" in result_both  # BamHI cuts both inside and outside
        assert len(result_both) == 1  # Only BamHI should match

        # Additional test with a different region to include EcoRI
        result_both_wider = find_enzymes_cutting_between(sites, 10, 65, cut_outside=False)
        assert "EcoRI" in result_both_wider  # EcoRI cuts at 10 and 60, both inside this wider region

        # Test with empty region
        result_empty = find_enzymes_cutting_between(sites, 70, 80, cut_outside=False)
        assert len(result_empty) == 0

    def test_invalid_parameters_for_find_restriction_sites(self):
        """Test that invalid parameters for find_restriction_sites raise appropriate errors."""
        # Should raise ValueError for invalid topology
        with pytest.raises(ValueError, match="Invalid topology"):
            find_restriction_sites(sequence="ATGC", topology="invalid_topology")

        # Test string handling for names and patterns
        with (
            patch("seqmatch.restriction.sites.SequenceMatcher") as mock_matcher_cls,
            patch("seqmatch.restriction.sites.AutomatonManager") as mock_automaton_mgr,
        ):
            mock_automaton = MagicMock()
            mock_automaton_mgr.load_automaton.return_value = mock_automaton
            mock_matcher_cls.find_matches.return_value = [
                SequenceMatch(pattern="GAATTC", start=10, end=16, strand=1, names=["EcoRI"]),
                SequenceMatch(pattern="GGATCC", start=20, end=26, strand=1, names=["BamHI"]),
            ]

            # When a string is passed as 'names', it should be treated as a single name
            result = find_restriction_sites(sequence="ATGC", topology="linear", names="EcoRI")

            # Check if filtering was applied correctly with the name as a single-item set
            # We need to produce a mock scenario where filtering occurred
            # This is testing that "EcoRI" was used as a full enzyme name, not split into characters
            assert len(result) == 1, "Should have filtered to only the EcoRI enzyme"
            assert result[0].enzyme_name == "EcoRI", "Should have kept only the EcoRI enzyme"

            # Similarly for patterns
            mock_matcher_cls.find_matches.reset_mock()
            mock_matcher_cls.find_matches.return_value = [
                SequenceMatch(pattern="GAATTC", start=10, end=16, strand=1, names=["EcoRI"]),
                SequenceMatch(pattern="GGATCC", start=20, end=26, strand=1, names=["BamHI"]),
            ]

            # When a string is passed as 'patterns', it should be treated as a single pattern
            result = find_restriction_sites(sequence="ATGC", topology="linear", patterns="GAATTC")

            # Check if filtering was applied correctly with the pattern as a single-item set
            assert len(result) == 1, "Should have filtered to only the GAATTC pattern"
            assert result[0].recognition_sequence == "GAATTC", "Should have kept only the GAATTC pattern"

    @patch("seqmatch.restriction.sites.SequenceMatcher")
    @patch("seqmatch.restriction.sites.AutomatonManager")
    def test_find_restriction_sites_with_circular_topology(self, mock_automaton_mgr, mock_matcher_cls):
        """Test that circular topology is properly passed to the matcher."""
        # Set up the mocks
        mock_automaton = MagicMock(spec=Automaton)
        mock_automaton_mgr.load_automaton.return_value = mock_automaton
        mock_matcher_cls.find_matches.return_value = []

        # Call the function with circular topology
        find_restriction_sites(sequence="ATGCATGC", topology="circular")

        # Verify the matcher was called with the correct parameters
        # The topology string is converted to enum in the implementation
        mock_matcher_cls.find_matches.assert_called_once()
        args, kwargs = mock_matcher_cls.find_matches.call_args
        assert args[0] == "ATGCATGC"  # First positional arg is sequence
        assert args[1] == mock_automaton  # Second positional arg is automaton
        from seqmatch.core.enum import SequenceTopology

        assert args[2] == SequenceTopology.CIRCULAR  # Third positional arg is topology enum

    def test_find_restriction_sites_with_lowercase_sequence(self):
        """Test that lowercase sequences are handled properly."""

        # This is mostly a test setup to ensure the function handles lowercase
        # The actual conversion is handled by the SequenceMatcher, which is mocked in our tests
        @patch("seqmatch.restriction.sites.SequenceMatcher")
        @patch("seqmatch.restriction.sites.AutomatonManager")
        def _test_case(mock_automaton_mgr, mock_matcher_cls):
            mock_automaton = MagicMock(spec=Automaton)
            mock_automaton_mgr.load_automaton.return_value = mock_automaton
            mock_matcher_cls.find_matches.return_value = []

            # Lowercase sequence
            find_restriction_sites(sequence="atgcatgc", topology="linear")

            # Verify the sequence was passed unchanged (conversion happens in SequenceMatcher)
            mock_matcher_cls.find_matches.assert_called_once()
            args, kwargs = mock_matcher_cls.find_matches.call_args
            assert args[0] == "atgcatgc"  # First positional arg is sequence
            assert args[1] == mock_automaton  # Second positional arg is automaton
            from seqmatch.core.enum import SequenceTopology

            assert args[2] == SequenceTopology.LINEAR  # Third positional arg is topology enum

        _test_case()

    def test_compute_cut_positions_non_positive_length(self):
        """compute_cut_positions returns empty tuple for zero or negative sequence length."""
        meta = EnzymeMetadata(
            site="GAATTC", size=6, fst5=1, fst3=-5, scd5=None, scd3=None, ovhg=-4, is_palindromic=True
        )
        assert compute_cut_positions(0, 1, meta, 0, SequenceTopology.LINEAR) == ()
        assert compute_cut_positions(0, 1, meta, -5, SequenceTopology.CIRCULAR) == ()

    @patch("seqmatch.restriction.sites.SequenceMatcher")
    @patch("seqmatch.restriction.sites.AutomatonManager")
    @patch("seqmatch.restriction.sites.get_standard_automaton_path")
    def test_find_restriction_sites_iterable_patterns_and_missing_file(
        self, mock_get_path, mock_automaton_mgr, mock_matcher_cls
    ):
        """Test iterable patterns filtering and missing automaton file error wrapping."""
        mock_path = MagicMock(spec=Path)
        mock_path.exists.return_value = True
        mock_get_path.return_value = mock_path
        mock_automaton_mgr.load_automaton.return_value = MagicMock(spec=Automaton)
        mock_matcher_cls.find_matches.return_value = [
            SequenceMatch(pattern="GAATTC", start=0, end=6, strand=1, names=["EcoRI"]),
            SequenceMatch(pattern="GGATCC", start=10, end=16, strand=1, names=["BamHI"]),
        ]

        result = find_restriction_sites(sequence="GAATTCAAAAGGATCC", topology="linear", patterns=["gaattc"])
        assert len(result) == 1
        assert result[0].enzyme_name == "EcoRI"

        # Non-existent automaton path raises RestrictionSiteError
        missing_path = MagicMock(spec=Path)
        missing_path.exists.return_value = False
        mock_get_path.return_value = missing_path
        with pytest.raises(RestrictionSiteError, match="Automaton file not found"):
            find_restriction_sites(sequence="GAATTC", topology="linear")

    def test_unique_position_counting_grouping_and_reference_format(self):
        """Test count_unique_positions_by_enzyme, group_sites_by_unique_positions, and convert_to_reference_format."""
        sites = [
            RestrictionSite(enzyme_name="EcoRI", recognition_sequence="GAATTC", start=10, end=16, strand=-1),
            RestrictionSite(enzyme_name="EcoRI", recognition_sequence="GAATTC", start=10, end=16, strand=1),
            RestrictionSite(enzyme_name="EcoRI", recognition_sequence="GAATTC", start=50, end=56, strand=1),
            RestrictionSite(enzyme_name="BamHI", recognition_sequence="GGATCC", start=20, end=26, strand=1),
        ]

        assert count_unique_positions_by_enzyme(sites) == {"EcoRI": 2, "BamHI": 1}

        grouped = group_sites_by_unique_positions(sites)
        assert len(grouped["EcoRI"]) == 2
        assert grouped["EcoRI"][0].strand == 1
        assert len(grouped["BamHI"]) == 1

        ref_linear = convert_to_reference_format(sites)
        assert ref_linear == {
            "BamHI": {"sequence": "GGATCC", "frequency": 1, "locations": [21]},
            "EcoRI": {"sequence": "GAATTC", "frequency": 2, "locations": [11, 51]},
        }

        ref_wrapped = convert_to_reference_format(sites, sequence_length=40)
        # 11 % 40 -> 11, 51 -> ((50 % 40) + 1) = 11
        assert ref_wrapped["EcoRI"]["locations"] == [11, 11]
        assert ref_wrapped["BamHI"]["locations"] == [21]
