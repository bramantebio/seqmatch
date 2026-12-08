"""
Tests for the RestrictionSite model.
"""

import pytest

from seqmatch.core.models import SequenceMatch
from seqmatch.restriction.models import RestrictionSite


@pytest.mark.unit
class TestRestrictionSite:
    def test_restriction_site_creation(self):
        """Test basic creation of a RestrictionSite object."""
        site = RestrictionSite(
            enzyme_name="EcoRI",
            recognition_sequence="GAATTC",
            start=100,
            end=106,
            strand=1,
        )

        assert site.enzyme_name == "EcoRI"
        assert site.recognition_sequence == "GAATTC"
        assert site.start == 100
        assert site.end == 106
        assert site.strand == 1

    def test_is_palindromic_property(self):
        """Test the is_palindromic property for exact and degenerate IUPAC motifs."""
        # Palindromic site (EcoRI)
        palindromic_site = RestrictionSite(
            enzyme_name="EcoRI", recognition_sequence="GAATTC", start=100, end=106, strand=1
        )

        # Non-palindromic site
        non_palindromic_site = RestrictionSite(
            enzyme_name="BsrI", recognition_sequence="ACTGG", start=200, end=205, strand=1
        )

        # Degenerate palindromic enzymes (concrete match is non-palindromic, but IUPAC motif is palindromic)
        bgli_site = RestrictionSite(
            enzyme_name="BglI",
            recognition_sequence="GCCAAAAAGGC",
            recognition_motif="GCCNNNNNGGC",
            start=0,
            end=11,
            strand=1,
        )
        avai_site = RestrictionSite(
            enzyme_name="AvaI",
            recognition_sequence="CCCGAG",
            recognition_motif="CYCGRG",
            start=0,
            end=6,
            strand=1,
        )

        assert palindromic_site.is_palindromic is True
        assert non_palindromic_site.is_palindromic is False
        assert bgli_site.is_palindromic is True
        assert avai_site.is_palindromic is True

    def test_from_sequence_match(self):
        """Test creation of RestrictionSite from SequenceMatch."""
        match = SequenceMatch(pattern="GAATTC", start=100, end=106, strand=1, names=["EcoRI"])
        site = RestrictionSite.from_sequence_match(match, "EcoRI")

        assert site.enzyme_name == "EcoRI"
        assert site.recognition_sequence == "GAATTC"
        assert site.start == 100
        assert site.end == 106
        assert site.strand == 1

    def test_from_sequence_match_multiple_enzymes(self):
        """Test working with SequenceMatch with multiple enzymes."""
        match = SequenceMatch(pattern="GATC", start=50, end=54, strand=1, names=["MboI", "DpnII"])

        # Create site for first enzyme
        site1 = RestrictionSite.from_sequence_match(match, "MboI")
        assert site1.enzyme_name == "MboI"
        assert site1.recognition_sequence == "GATC"
        assert site1.start == 50
        assert site1.end == 54
        assert site1.strand == 1

        # Create site for second enzyme
        site2 = RestrictionSite.from_sequence_match(match, "DpnII")
        assert site2.enzyme_name == "DpnII"
        assert site2.recognition_sequence == "GATC"
        assert site2.start == 50
        assert site2.end == 54
        assert site2.strand == 1

    def test_from_sequence_matches(self):
        """Test conversion of multiple SequenceMatch objects to RestrictionSite objects."""
        matches = [
            SequenceMatch(pattern="GAATTC", start=100, end=106, strand=1, names=["EcoRI"]),
            SequenceMatch(pattern="GGATCC", start=200, end=206, strand=1, names=["BamHI"]),
            SequenceMatch(pattern="GATC", start=300, end=304, strand=-1, names=["MboI", "DpnII"]),
        ]

        sites = RestrictionSite.from_sequence_matches(matches)

        assert len(sites) == 4  # 3 matches but one has 2 enzymes

        # Check EcoRI site
        ecori_site = next(site for site in sites if site.enzyme_name == "EcoRI")
        assert ecori_site.recognition_sequence == "GAATTC"
        assert ecori_site.start == 100
        assert ecori_site.end == 106
        assert ecori_site.strand == 1

        # Check BamHI site
        bamhi_site = next(site for site in sites if site.enzyme_name == "BamHI")
        assert bamhi_site.recognition_sequence == "GGATCC"
        assert bamhi_site.start == 200
        assert bamhi_site.end == 206
        assert bamhi_site.strand == 1

        # Check sites from the match with multiple enzymes
        mbo_site = next(site for site in sites if site.enzyme_name == "MboI")
        assert mbo_site.recognition_sequence == "GATC"
        assert mbo_site.start == 300
        assert mbo_site.end == 304
        assert mbo_site.strand == -1

        dpnii_site = next(site for site in sites if site.enzyme_name == "DpnII")
        assert dpnii_site.recognition_sequence == "GATC"
        assert dpnii_site.start == 300
        assert dpnii_site.end == 304
        assert dpnii_site.strand == -1

    def test_from_sequence_matches_empty_list(self):
        """Test conversion of empty matches list to RestrictionSite objects."""
        sites = RestrictionSite.from_sequence_matches([])
        assert sites == []

    def test_equality_with_non_restriction_site(self):
        """Comparing RestrictionSite to another type returns False."""
        site = RestrictionSite(enzyme_name="EcoRI", recognition_sequence="GAATTC", start=0, end=6, strand=1)
        assert (site == "EcoRI") is False
        assert site.position_strand_key == (0, 6, 1)
        assert site.full_identity_key == ("EcoRI", "GAATTC", 0, 6, 1)
