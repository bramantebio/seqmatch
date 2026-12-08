"""
Unit tests for the seqmatch.primers.common module.
"""

import math
import sys
from types import SimpleNamespace
from unittest.mock import MagicMock, patch

import pytest

from seqmatch.primers.common import (
    AlignmentData,
    _import_primer3,
    _try_thermodynamics,
    calculate_end_stability,
    calculate_tm,
    check_3prime_perfection,
    filter_primer_alignments,
    load_reference_fasta,
    write_primers_to_fasta,
)


class TestCheck3PrimePerfection:
    """Tests for the check_3prime_perfection function."""

    def test_perfect_match(self):
        """Test with a perfect match."""
        ref_seq = "ATGCTAGC"
        primer_seq = "ATGCTAGC"
        assert check_3prime_perfection(ref_seq, primer_seq, 3) is True

    def test_mismatch_outside_critical_region(self):
        """Test with mismatches outside the 3' critical region."""
        ref_seq = "ATGCTAGC"
        assert check_3prime_perfection(ref_seq, "ATGCTAGC", 2) is True

        # Mismatch at index 4 (5' of the last 3 bases) is allowed
        assert check_3prime_perfection(ref_seq, "ATGCAAGC", 3) is True

        # Reverse-strand inputs are already in primer 5'->3' orientation:
        # a mismatch at the 5' end (index 0) is outside the 3' critical region
        assert check_3prime_perfection(ref_seq, "TTGCTAGC", 3, is_reverse=True) is True

    def test_mismatch_in_critical_region(self):
        """Test with mismatches inside the 3' critical region on forward and reverse strands."""
        ref_seq = "ATGCTAGC"
        assert check_3prime_perfection(ref_seq, "ATGCTAGA", 3) is False
        assert check_3prime_perfection(ref_seq, "ATGCTAGG", 1) is False

        # Reverse-strand 3' end is still the trailing critical_3prime_region bases
        assert check_3prime_perfection(ref_seq, "ATGCTAGA", 3, is_reverse=True) is False
        assert check_3prime_perfection(ref_seq, "ATGCTAGA", 3, is_reverse=True, verbose=True) is False

    def test_case_insensitive_soft_masked_sequences(self):
        """Test that check_3prime_perfection compares bases case-insensitively."""
        assert check_3prime_perfection("atgctagc", "ATGCTAGC", 3) is True
        assert check_3prime_perfection("ATGCTagc", "atgctAGC", 3, is_reverse=True) is True
        assert check_3prime_perfection("atgctagc", "atgctagA", 3) is False

    def test_different_lengths(self):
        """Test with sequences of different lengths."""
        ref_seq = "ATGCTAGC"
        primer_seq = "ATGCTAG"  # One base shorter
        assert check_3prime_perfection(ref_seq, primer_seq, 3) is False
        assert check_3prime_perfection(ref_seq, primer_seq, 3, verbose=True) is False

    def test_critical_region_longer_than_sequence(self):
        """Test with critical region longer than the sequence."""
        ref_seq = "ATGC"
        primer_seq = "ATGC"
        assert check_3prime_perfection(ref_seq, primer_seq, 5) is True
        assert check_3prime_perfection(ref_seq, primer_seq, 0) is True


class TestFilterPrimerAlignments:
    """Tests for the filter_primer_alignments function."""

    # Custom test alignments using the standardized primer sequences
    @pytest.fixture
    def custom_test_alignments(self, primer_map):
        """Create sample alignment data for testing using the shared primers."""
        return [
            # Perfect alignment
            AlignmentData(
                primer_id="primer_1",
                reference_id="ref1_primer1",
                primer_start=0,
                primer_end=19,
                reference_start=0,
                reference_end=19,
                mismatches=0,
                gaps=0,
                is_reverse=False,
                primer_length=20,
            ),
            # Alignment with mismatches but not in 3' region
            AlignmentData(
                primer_id="primer_2",
                reference_id="ref1_primer2",
                primer_start=0,
                primer_end=19,
                reference_start=0,
                reference_end=19,
                mismatches=2,  # Will have 2 mismatches at positions 11-12
                gaps=0,
                is_reverse=False,
                primer_length=20,
            ),
            # Alignment with gaps (should be filtered)
            AlignmentData(
                primer_id="primer_5",
                reference_id="ref1_primer5",
                primer_start=0,
                primer_end=19,
                reference_start=0,
                reference_end=20,  # Reference is 1bp longer due to gap
                mismatches=0,
                gaps=1,
                is_reverse=False,
                primer_length=20,
            ),
            # Alignment with 5' extension/soft clipping
            AlignmentData(
                primer_id="primer_4",
                reference_id="ref1_primer4",
                primer_start=5,  # Skip first 5bp
                primer_end=19,
                reference_start=0,
                reference_end=14,
                mismatches=0,
                gaps=0,
                is_reverse=False,
                primer_length=20,
            ),
            # Alignment on reverse strand
            AlignmentData(
                primer_id="primer_3",
                reference_id="ref1_primer3",
                primer_start=0,
                primer_end=19,
                reference_start=0,
                reference_end=19,
                mismatches=0,
                gaps=0,
                is_reverse=True,
                primer_length=20,
            ),
            # Short alignment (should be filtered)
            AlignmentData(
                primer_id="primer_6",
                reference_id="ref1_primer6",
                primer_start=0,
                primer_end=9,  # Only aligns to first 10bp
                reference_start=0,
                reference_end=9,
                mismatches=0,
                gaps=0,
                is_reverse=False,
                primer_length=20,
            ),
        ]

    # Custom test references
    @pytest.fixture
    def custom_test_references(self, primer_map):
        """Create custom test references for the filter_primer_alignments test."""
        from seqmatch.utils.dna import reverse_complement

        references = {}

        # For primer_1 (perfect match)
        references["ref1_primer1"] = primer_map["primer_1"]

        # For primer_2 (match with 2 mismatches not in 3' region)
        references["ref1_primer2"] = "ATGCTAGCTAGAACGCTAGT"  # Same as in shared reference

        # For primer_3 (reverse match)
        references["ref1_primer3"] = reverse_complement(primer_map["primer_3"])

        # For primer_4 (soft-clipped, use last 15 bases)
        references["ref1_primer4"] = primer_map["primer_4"][5:]

        # For primer_5 (match with gaps)
        references["ref1_primer5"] = "ATGCTAGCTAG-TAGCTAGT"  # Same as in shared reference

        # For primer_6 (short match)
        references["ref1_primer6"] = primer_map["primer_6"][:10]

        return references

    def test_filter_alignments(self, custom_test_alignments, primer_map, custom_test_references):
        """Test filtering of alignments."""
        results, stats = filter_primer_alignments(
            custom_test_alignments,
            primer_map,
            custom_test_references,
            critical_3prime_region=3,
            min_alignment_length=15,
            min_identity_percent=85.0,
        )

        # Check statistics
        assert stats["total"] == 6
        assert stats["filtered"] == 2  # Alignment with gaps and short alignment should be filtered

        # Check results
        assert len(results) == 4

        # Check that the correct alignments were kept
        primer_ids = [result.primer_id for result in results]
        assert "primer_1" in primer_ids  # Perfect alignment
        assert "primer_2" in primer_ids  # Alignment with mismatches but not in 3' region
        assert "primer_5" not in primer_ids  # Alignment with gaps (should be filtered)
        assert "primer_4" in primer_ids  # Alignment with 5' extension/soft clipping
        assert "primer_3" in primer_ids  # Alignment on reverse strand
        assert "primer_6" not in primer_ids  # Short alignment (should be filtered)

    def test_filter_alignments_with_high_identity_threshold(
        self, custom_test_alignments, primer_map, custom_test_references
    ):
        """Test filtering with high identity threshold."""
        # Create a primer with low identity (75%)
        primer_7 = primer_map["primer_1"]  # Use primer_1 as base

        # Add a reference sequence for primer_7
        references = dict(custom_test_references)  # Create a copy to avoid modifying the fixture
        references["ref1_primer7"] = primer_7  # Reference matches primer exactly

        # Add an alignment with low identity (5 mismatches = 75% identity)
        low_identity_alignment = AlignmentData(
            primer_id="primer_7",
            reference_id="ref1_primer7",
            primer_start=0,
            primer_end=19,
            reference_start=0,
            reference_end=19,
            mismatches=5,  # 5 mismatches out of 20 = 75% identity
            gaps=0,
            is_reverse=False,
            primer_length=20,
        )
        primer_map_copy = dict(primer_map)
        primer_map_copy["primer_7"] = primer_7

        alignments = custom_test_alignments + [low_identity_alignment]

        results, stats = filter_primer_alignments(
            alignments,
            primer_map_copy,
            references,
            critical_3prime_region=3,
            min_alignment_length=15,
            min_identity_percent=90.0,  # Higher threshold
        )

        # Check that low identity alignment was filtered
        primer_ids = [result.primer_id for result in results]
        assert "primer_7" not in primer_ids


class TestFastaFunctions:
    """Tests for FASTA file handling functions."""

    def test_write_and_load_fasta(self, tmp_path):
        """Test writing primers to FASTA and loading reference FASTA."""
        # Create test primers
        primers = ["ATGCTAGC", "GCTAGCAT", "TAGCATGC"]

        # Create a temporary FASTA file
        primer_fasta = tmp_path / "primers.fasta"
        write_primers_to_fasta(primers, primer_fasta)

        # Check that the file was created
        assert primer_fasta.exists()

        # Check file contents
        with open(primer_fasta) as f:
            content = f.read()
            assert ">primer_1" in content
            assert "ATGCTAGC" in content
            assert ">primer_2" in content
            assert "GCTAGCAT" in content
            assert ">primer_3" in content
            assert "TAGCATGC" in content

        # Create a reference FASTA file
        ref_fasta = tmp_path / "reference.fasta"
        with open(ref_fasta, "w") as f:
            f.write(">ref1\nATGCTAGCATGCTAGCATGC\n>ref2\nGCATGCTAGCATGCTAGCAT\n")

        # Load the reference FASTA
        references = load_reference_fasta(ref_fasta)

        # Check the loaded references
        assert len(references) == 2
        assert references["ref1"] == "ATGCTAGCATGCTAGCATGC"
        assert references["ref2"] == "GCATGCTAGCATGCTAGCAT"


class TestPrepareReferenceFasta:
    """Tests for prepare_reference_fasta function."""

    def test_fasta_file_path(self, tmp_path):
        """Test with a FASTA file path."""
        from seqmatch.primers.common import prepare_reference_fasta

        # Create a test FASTA file
        fasta_path = tmp_path / "reference.fasta"
        with open(fasta_path, "w") as f:
            f.write(">ref1\nATGCTAGCATGCTAGCATGC\n")

        # Test with a string path
        result_path, is_temp = prepare_reference_fasta(str(fasta_path))
        assert result_path == str(fasta_path)
        assert is_temp is False

        # Test with a Path object
        result_path, is_temp = prepare_reference_fasta(fasta_path)
        assert result_path == str(fasta_path)
        assert is_temp is False

    def test_sequence_string(self):
        """Test with a sequence string."""
        import os

        from seqmatch.primers.common import prepare_reference_fasta

        # Test with a simple sequence
        sequence = "ATGCTAGCATGCTAGCATGC"
        result_path, is_temp = prepare_reference_fasta(sequence)

        # Verify the result
        assert os.path.exists(result_path)
        assert is_temp is True

        # Check file contents
        with open(result_path) as f:
            content = f.read()
            assert ">seq1" in content
            assert sequence in content

        # Clean up
        os.unlink(result_path)

    def test_sequence_dict(self):
        """Test with a dictionary of sequences."""
        import os

        from seqmatch.primers.common import prepare_reference_fasta

        # Test with a dictionary
        sequences = {"seq1": "ATGCTAGCATGC", "seq2": "GCTAGCATGCTA"}
        result_path, is_temp = prepare_reference_fasta(sequences)

        # Verify the result
        assert os.path.exists(result_path)
        assert is_temp is True

        # Check file contents
        with open(result_path) as f:
            content = f.read()
            assert ">seq1" in content
            assert "ATGCTAGCATGC" in content
            assert ">seq2" in content
            assert "GCTAGCATGCTA" in content

        # Clean up
        os.unlink(result_path)

    def test_seqrecord(self):
        """Test with a Biopython SeqRecord."""
        import os

        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord

        from seqmatch.primers.common import prepare_reference_fasta

        # Test with a single SeqRecord
        record = SeqRecord(Seq("ATGCTAGCATGC"), id="test_seq")
        result_path, is_temp = prepare_reference_fasta(record)

        # Verify the result
        assert os.path.exists(result_path)
        assert is_temp is True

        # Check file contents
        with open(result_path) as f:
            content = f.read()
            assert ">test_seq" in content
            assert "ATGCTAGCATGC" in content

        # Clean up
        os.unlink(result_path)

    def test_seqrecord_list(self):
        """Test with a list of Biopython SeqRecords."""
        import os

        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord

        from seqmatch.primers.common import prepare_reference_fasta

        # Test with a list of SeqRecords
        records = [SeqRecord(Seq("ATGCTAGCATGC"), id="seq1"), SeqRecord(Seq("GCTAGCATGCTA"), id="seq2")]
        result_path, is_temp = prepare_reference_fasta(records)

        # Verify the result
        assert os.path.exists(result_path)
        assert is_temp is True

        # Check file contents
        with open(result_path) as f:
            content = f.read()
            assert ">seq1" in content
            assert "ATGCTAGCATGC" in content
            assert ">seq2" in content
            assert "GCTAGCATGCTA" in content

        # Clean up
        os.unlink(result_path)

    def test_seqrecord_without_id(self):
        """Test with a SeqRecord that has no ID."""
        import os

        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord

        from seqmatch.primers.common import prepare_reference_fasta

        # Test with a SeqRecord without an ID
        record = SeqRecord(Seq("ATGCTAGCATGC"))
        result_path, is_temp = prepare_reference_fasta(record)

        # Verify the result
        assert os.path.exists(result_path)
        assert is_temp is True

        # Check file contents
        with open(result_path) as f:
            content = f.read()
            assert "><unknown id>" in content
            assert "ATGCTAGCATGC" in content

        # Clean up
        os.unlink(result_path)

    def test_invalid_input(self):
        """Test with invalid input."""
        import pytest

        from seqmatch.primers.common import prepare_reference_fasta

        # Test with invalid input
        with pytest.raises(ValueError):
            prepare_reference_fasta(123)  # Integer is not a valid input

    def test_cleanup(self):
        """Test proper cleanup of temporary files."""
        import os

        from seqmatch.primers.common import prepare_reference_fasta

        # Create a temporary file
        sequence = "ATGCTAGCATGC"
        result_path, is_temp = prepare_reference_fasta(sequence)

        # Verify the file exists
        assert os.path.exists(result_path)

        # Clean up
        if is_temp:
            os.unlink(result_path)

        # Verify the file was removed
        assert not os.path.exists(result_path)


class TestCommonEdgeCasesAndMockedThermodynamics:
    """Mocked unit tests covering thermodynamics, alignment edge cases, and FASTA helpers."""

    def test_mocked_primer3_tm_end_stability_and_try_thermodynamics(self):
        fake_primer3 = MagicMock()
        fake_primer3.calc_tm.return_value = 58.4
        fake_primer3.calc_end_stability.return_value = SimpleNamespace(dg=-7200.0)

        with patch.dict(sys.modules, {"primer3": fake_primer3}):
            assert _import_primer3() is fake_primer3
            assert calculate_tm("ATGCTAGCATGCTAGCATGC") == pytest.approx(58.4)
            assert calculate_end_stability("ATGCTAGCATGCTAGCATGC", "ATGCTAGCATGCTAGCATGC") == pytest.approx(-7.2)

            tm, dg = _try_thermodynamics("ATGCTAGCATGCTAGCATGC", "ATGCTAGCATGCTAGCATGC")
            assert tm == pytest.approx(58.4)
            assert dg == pytest.approx(-7.2)

            # Too short (<5bp) returns NaN
            assert math.isnan(calculate_end_stability("ATGC", "ATGC"))

            # Invalid nucleotide base returns NaN
            assert math.isnan(calculate_end_stability("ATGCTAGZ", "ATGCTAGZ"))

            # Unexpected result without .dg attribute returns NaN
            fake_primer3.calc_end_stability.return_value = object()
            assert math.isnan(calculate_end_stability("ATGCTAGCATGC", "ATGCTAGCATGC"))

            # Exceptions inside primer3 return NaN
            fake_primer3.calc_tm.side_effect = RuntimeError("tm fail")
            assert math.isnan(calculate_tm("ATGCTAGCATGC"))

            fake_primer3.calc_end_stability.side_effect = RuntimeError("dg fail")
            assert math.isnan(calculate_end_stability("ATGCTAGCATGC", "ATGCTAGCATGC"))

    def test_filter_alignments_edge_cases(self):
        primer = "ATGCTAGCTAGCTAGCTAGT"  # 20bp
        from seqmatch.utils.dna import reverse_complement

        rev_ref = reverse_complement(primer)
        primer_map = {"p1": primer}

        # 1. Forward alignment with 5' extension where matches_aligned + ext != primer_length -> filtered
        aln_bad_ext = AlignmentData(
            primer_id="p1",
            reference_id="ref1",
            primer_start=2,
            primer_end=17,  # matches_aligned=16, 16+2=18 != 20
            reference_start=0,
            reference_end=15,
            mismatches=0,
            primer_length=20,
            is_reverse=False,
        )
        # 2. Forward alignment without 5' extension where matches_aligned != primer_length -> filtered
        aln_partial_3prime = AlignmentData(
            primer_id="p1",
            reference_id="ref1",
            primer_start=0,
            primer_end=16,  # 17 != 20
            reference_start=0,
            reference_end=16,
            mismatches=0,
            primer_length=20,
            is_reverse=False,
        )
        # 3. Reverse alignment with 5' extension not reaching end -> filtered
        aln_rev_bad = AlignmentData(
            primer_id="p1",
            reference_id="ref1",
            primer_start=2,
            primer_end=17,  # primer_end != 19
            reference_start=0,
            reference_end=15,
            mismatches=0,
            primer_length=20,
            is_reverse=True,
        )
        # 4. Missing primer_id in primer_map -> filtered
        aln_missing_primer = AlignmentData(
            primer_id="unknown_p",
            reference_id="ref1",
            primer_start=0,
            primer_end=19,
            reference_start=0,
            reference_end=19,
            mismatches=0,
            primer_length=20,
            is_reverse=False,
        )
        # 5. Unknown reference_id when multiple references exist -> filtered
        aln_unknown_ref = AlignmentData(
            primer_id="p1",
            reference_id="missing_ref",
            primer_start=0,
            primer_end=19,
            reference_start=0,
            reference_end=19,
            mismatches=0,
            primer_length=20,
            is_reverse=False,
        )
        # 6. Mismatch in 3' critical region -> filtered
        aln_bad_3prime = AlignmentData(
            primer_id="p1",
            reference_id="ref_bad_3p",
            primer_start=0,
            primer_end=19,
            reference_start=0,
            reference_end=19,
            mismatches=1,
            primer_length=20,
            is_reverse=False,
        )

        refs_multi = {
            "ref1": primer,
            "ref_bad_3p": primer[:-1] + "A",  # last base differs
        }
        res, stats = filter_primer_alignments(
            [aln_bad_ext, aln_partial_3prime, aln_rev_bad, aln_missing_primer, aln_unknown_ref, aln_bad_3prime],
            primer_map,
            refs_multi,
        )
        assert res == []
        assert stats == {"total": 6, "filtered": 6}

        # 7. Unknown reference_id falls back to sole reference when len(reference_sequences) == 1
        #    AND exercises length trimming when ref_sub is shorter than aligned_primer_segment (forward)
        aln_fallback_fwd = AlignmentData(
            primer_id="p1",
            reference_id="different_id",
            primer_start=0,
            primer_end=19,
            reference_start=0,
            reference_end=19,
            mismatches=0,
            primer_length=20,
            is_reverse=False,
        )
        res_fwd, _ = filter_primer_alignments(
            [aln_fallback_fwd],
            primer_map,
            {"only_ref": primer[2:]},  # 18bp vs 20bp triggers forward suffix trim
        )
        assert len(res_fwd) == 1
        assert res_fwd[0].reference_id == "only_ref"
        assert len(res_fwd[0].binding_sequence) == 18

        # 8. Length trimming on reverse strand when ref_sub is shorter than aligned_primer_segment
        aln_trim_rev = AlignmentData(
            primer_id="p1",
            reference_id="only_rev",
            primer_start=0,
            primer_end=19,
            reference_start=0,
            reference_end=19,
            mismatches=0,
            primer_length=20,
            is_reverse=True,
        )
        # Keep the last 18bp of rev_ref so reverse_complement(ref_sub) matches primer[:18]
        res_rev, _ = filter_primer_alignments(
            [aln_trim_rev],
            primer_map,
            {"only_rev": rev_ref[2:]},
        )
        assert len(res_rev) == 1
        assert res_rev[0].is_reverse is True
        assert len(res_rev[0].binding_sequence) == 18

        # 9. Reverse-strand primer with 3'-end mismatch must be rejected,
        #    while reverse-strand primer with 5'-end mismatch must be accepted
        rev_primer_3p_mm = reverse_complement(primer[:-1] + "A")
        rev_primer_5p_mm = reverse_complement("C" + primer[1:])
        aln_rev_3p_mm = AlignmentData(
            primer_id="p1",
            reference_id="rev_3p_mm",
            primer_start=0,
            primer_end=19,
            reference_start=0,
            reference_end=19,
            mismatches=1,
            primer_length=20,
            is_reverse=True,
        )
        aln_rev_5p_mm = AlignmentData(
            primer_id="p1",
            reference_id="rev_5p_mm",
            primer_start=0,
            primer_end=19,
            reference_start=0,
            reference_end=19,
            mismatches=1,
            primer_length=20,
            is_reverse=True,
        )
        res_strand_mm, _ = filter_primer_alignments(
            [aln_rev_3p_mm, aln_rev_5p_mm],
            primer_map,
            {"rev_3p_mm": rev_primer_3p_mm, "rev_5p_mm": rev_primer_5p_mm},
            critical_3prime_region=3,
        )
        assert [r.reference_id for r in res_strand_mm] == ["rev_5p_mm"]

    def test_load_fasta_blank_lines_and_write_primers_with_ids(self, tmp_path):
        ref_fasta = tmp_path / "with_blanks.fasta"
        ref_fasta.write_text("\n>seqA desc\nATGC\n\nGCTA\n\n>seqB\nTTTT\n", encoding="utf-8")
        loaded = load_reference_fasta(ref_fasta)
        assert loaded == {"seqA": "ATGCGCTA", "seqB": "TTTT"}

        primer_fasta = tmp_path / "custom_ids.fasta"
        write_primers_to_fasta(["ATGCTAGCATGC", "GCTAGCATGCTA"], primer_fasta, primer_ids=["fwd_1", "rev_1"])
        content = primer_fasta.read_text(encoding="utf-8")
        assert ">fwd_1\nATGCTAGCATGC\n" in content
        assert ">rev_1\nGCTAGCATGCTA\n" in content
