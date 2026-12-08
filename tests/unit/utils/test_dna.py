"""
Tests for the DNA utility functions.
"""

import random

import pytest

from seqmatch.utils.dna import expand_iupac, is_palindromic, iupac_expansion_size, reverse_complement


@pytest.mark.unit
class TestDnaUtils:
    @pytest.mark.parametrize(
        "sequence,expected",
        [
            ("ATGC", "GCAT"),
            ("AAAGGGTTT", "AAACCCTTT"),
            ("ACGT", "ACGT"),
            ("", ""),
            ("N", "N"),
            ("ATGCRYMKWSBDHVN", "NBDHVSWMKRYGCAT"),
            ("atgcrymkwsbdhvn", "NBDHVSWMKRYGCAT"),
            ("CYCGRG", "CYCGRG"),
            ("GCCNNNNNGGC", "GCCNNNNNGGC"),
            ("GTMKAC", "GTMKAC"),
            ("GGTCTC", "GAGACC"),
        ],
    )
    def test_reverse_complement(self, sequence, expected):
        """Test that reverse complementing works correctly for various sequences."""
        assert reverse_complement(sequence) == expected

    def test_reverse_complement_matches_biopython_all_iupac(self):
        """Cross-check full IUPAC reverse complement against Biopython."""
        from Bio.Seq import Seq

        all_iupac = "ATGCRYMKWSBDHVN"
        assert reverse_complement(all_iupac) == str(Seq(all_iupac).reverse_complement())

    def test_is_palindromic_iupac(self):
        """Verify IUPAC palindromes (degenerate restriction sites) and non-palindromes."""
        assert is_palindromic("CYCGRG") is True  # AvaI
        assert is_palindromic("GCCNNNNNGGC") is True  # BglI
        assert is_palindromic("GTMKAC") is True  # AccI
        assert is_palindromic("RGATCY") is True  # BstYI
        assert is_palindromic("WCGNNNNNNNCGW") is True  # PcsI
        assert is_palindromic("GGTCTC") is False  # BsaI
        assert is_palindromic("CNNR") is False  # MspJI
        assert is_palindromic("CCDG") is False  # LpnPI

    def test_reverse_complement_involution(self):
        """Test that reverse_complement is an involution (applying it twice returns the original sequence)."""
        # Test with random sequences
        for _ in range(10):
            length = random.randint(10, 100)
            # Generate random DNA
            bases = "ACGT"
            sequence = "".join(random.choice(bases) for _ in range(length))

            # Reverse complement twice should return original
            assert reverse_complement(reverse_complement(sequence)) == sequence

    @pytest.mark.parametrize(
        "sequence,expected",
        [
            ("ATGC", False),
            ("ACGT", True),
            ("ACCGGT", True),
            ("AACGTT", True),
            ("CCCGGG", True),
            ("AAAGGG", False),
            ("", True),  # Empty sequence equals its reverse complement
            ("N", True),  # 'N' is a self-complementary IUPAC ambiguity code
            ("A", False),  # Single canonical base complements to 'T', not itself
            ("ATGCAT", True),
            ("ATGCTA", False),
        ],
    )
    def test_is_palindromic(self, sequence, expected):
        """Test correct identification of palindromic sequences."""
        assert is_palindromic(sequence) == expected

    def test_is_palindromic_property(self):
        """Test that a sequence is palindromic if and only if it equals its reverse complement."""
        # Test with random sequences
        for _ in range(20):
            length = random.randint(1, 20)
            # Generate random DNA
            bases = "ACGT"
            sequence = "".join(random.choice(bases) for _ in range(length))

            # A sequence is palindromic if and only if it equals its reverse complement
            assert is_palindromic(sequence) == (sequence == reverse_complement(sequence))

    def test_random_dna_sequence_fixture(self, random_dna_sequence):
        """Verify the shared random_dna_sequence fixture produces a valid 1000 bp DNA string."""
        assert len(random_dna_sequence) == 1000
        assert set(random_dna_sequence) <= {"A", "T", "G", "C"}
        assert reverse_complement(reverse_complement(random_dna_sequence)) == random_dna_sequence

    def test_iupac_expansion_and_invalid_bases(self):
        """Test iupac_expansion_size and expand_iupac for valid and invalid bases."""
        assert iupac_expansion_size("GRC") == 2
        assert iupac_expansion_size("grc") == 2
        assert expand_iupac("grc") == ["GAC", "GGC"]

        with pytest.raises(ValueError, match="Unsupported IUPAC nucleotide base"):
            iupac_expansion_size("ATZ")

        with pytest.raises(ValueError, match="Unsupported IUPAC nucleotide base"):
            expand_iupac("ATZ")
