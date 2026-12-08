"""
Unit tests for the seqmatch.primers.models module.
"""

import pytest

from seqmatch.primers.models import PrimerBindingSite, PrimerPair


class TestPrimerBindingSite:
    """Tests for the PrimerBindingSite class."""

    @pytest.fixture
    def sample_binding_site(self):
        """Create a sample PrimerBindingSite for testing."""
        return PrimerBindingSite(
            primer_id="primer_1",
            primer_sequence="ATGCTAGCTAGCTAGCTAGT",
            binding_sequence="ATGCTAGCTAGCTAGCTAGT",
            reference_sequence_match="ATGCTAGCTAGCTAGCTAGT",
            reference_id="ref1",
            primer_start=0,
            primer_end=19,
            reference_start=100,
            reference_end=119,
            mismatches=0,
            gaps=0,
            identity_percent=100.0,
            five_prime_extension=0,
            has_perfect_3prime=True,
            is_reverse=False,
        )

    @pytest.fixture
    def partial_binding_site(self):
        """Create a PrimerBindingSite with 5' extension for testing."""
        return PrimerBindingSite(
            primer_id="primer_2",
            primer_sequence="ATGCTAGCTAGCTAGCTAGT",
            binding_sequence="TAGCTAGCTAGT",
            reference_sequence_match="TAGCTAGCTAGT",
            reference_id="ref1",
            primer_start=8,
            primer_end=19,
            reference_start=200,
            reference_end=211,
            mismatches=0,
            gaps=0,
            identity_percent=100.0,
            five_prime_extension=8,
            has_perfect_3prime=True,
            is_reverse=False,
        )

    @pytest.fixture
    def reverse_binding_site(self):
        """Create a PrimerBindingSite on the reverse strand for testing."""
        return PrimerBindingSite(
            primer_id="primer_3",
            primer_sequence="ATGCTAGCTAGCTAGCTAGT",
            binding_sequence="ATGCTAGCTAGCTAGCTAGT",
            reference_sequence_match="ACTAGCTAGCTAGCTAGCAT",  # Reverse complement
            reference_id="ref1",
            primer_start=0,
            primer_end=19,
            reference_start=300,
            reference_end=319,
            mismatches=0,
            gaps=0,
            identity_percent=100.0,
            five_prime_extension=0,
            has_perfect_3prime=True,
            is_reverse=True,
        )

    def test_primer_length(self, sample_binding_site):
        """Test the primer_length property."""
        assert sample_binding_site.primer_length == 20

    def test_binding_length(self, sample_binding_site, partial_binding_site):
        """Test the binding_length property."""
        assert sample_binding_site.binding_length == 20
        assert partial_binding_site.binding_length == 12

    def test_match_position(self, sample_binding_site):
        """Test the match_position property."""
        assert sample_binding_site.match_position == 100

    def test_match_position_1_based(self, sample_binding_site):
        """Test the match_position_1_based property."""
        assert sample_binding_site.match_position_1_based == 101

    def test_strand(self, sample_binding_site, reverse_binding_site):
        """Test the strand property."""
        assert sample_binding_site.strand == 1
        assert reverse_binding_site.strand == -1

    def test_location(self, sample_binding_site):
        """Test the location property."""
        assert sample_binding_site.location == (100, 119)


class TestPrimerPair:
    """Tests for the PrimerPair class."""

    @pytest.fixture
    def forward_primer(self):
        """Create a forward primer binding site for testing."""
        return PrimerBindingSite(
            primer_id="forward",
            primer_sequence="ATGCTAGCTAGCTAGCTAGT",
            binding_sequence="ATGCTAGCTAGCTAGCTAGT",
            reference_sequence_match="ATGCTAGCTAGCTAGCTAGT",
            reference_id="ref1",
            primer_start=0,
            primer_end=19,
            reference_start=100,
            reference_end=119,
            mismatches=0,
            gaps=0,
            identity_percent=100.0,
            five_prime_extension=0,
            has_perfect_3prime=True,
            is_reverse=False,
        )

    @pytest.fixture
    def reverse_primer(self):
        """Create a reverse primer binding site for testing."""
        return PrimerBindingSite(
            primer_id="reverse",
            primer_sequence="ACTAGCTAGCTAGCTAGCAT",
            binding_sequence="ACTAGCTAGCTAGCTAGCAT",
            reference_sequence_match="ATGCTAGCTAGCTAGCTAGT",
            reference_id="ref1",
            primer_start=0,
            primer_end=19,
            reference_start=300,
            reference_end=319,
            mismatches=0,
            gaps=0,
            identity_percent=100.0,
            five_prime_extension=0,
            has_perfect_3prime=True,
            is_reverse=True,
        )

    def test_primer_pair_creation(self, forward_primer, reverse_primer):
        """Test creating a PrimerPair."""
        primer_pair = PrimerPair(
            forward_primer=forward_primer,
            reverse_primer=reverse_primer,
            product_size=220,  # 320 - 100
            reference_id="ref1",
        )

        assert primer_pair.forward_primer == forward_primer
        assert primer_pair.reverse_primer == reverse_primer
        assert primer_pair.product_size == 220
        assert primer_pair.reference_id == "ref1"
        assert primer_pair.product_range == (100, 319)
