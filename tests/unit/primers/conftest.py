"""
Shared fixtures for primer-related unit tests.
"""

import pytest

from seqmatch.primers.common import AlignmentData
from seqmatch.utils.dna import reverse_complement


@pytest.fixture
def primer_map():
    """Create standardized primer sequences for all tests."""
    return {
        "primer_1": "ATGCTAGCTAGCTAGCTAGT",  # Perfect match
        "primer_2": "ATGCTAGCTAGCTAGCTAGT",  # Match with mismatches not in 3' region
        "primer_3": "ATGCTAGCTAGCTAGCTAGT",  # Reverse match
        "primer_4": "ATGCTAGCTAGCTAGCTAGT",  # 5' soft-clipped/extension (5bp)
        "primer_5": "ATGCTAGCTAGCTAGCTAGT",  # Match with gaps (should be filtered)
        "primer_6": "ATGCTAGCTAGCTAGCTAGT",  # Short alignment or unmapped
    }


@pytest.fixture
def reference_sequences(primer_map):
    """Create standardized reference sequences for all tests."""
    ref_seq = "A" * 1000  # Base padding

    # For primer_1 (perfect match at position 101-120)
    ref_seq = ref_seq[:100] + primer_map["primer_1"] + ref_seq[120:]

    # For primer_2 (match with 2 mismatches at position 201-220)
    # Mismatches at positions 11-12, not in the critical 3' region
    ref_seq = ref_seq[:200] + "ATGCTAGCTAGAACGCTAGT" + ref_seq[220:]

    # For primer_3 (reverse match at position 301-320)
    ref_seq = ref_seq[:300] + reverse_complement(primer_map["primer_3"]) + ref_seq[320:]

    # For primer_4 (match with 5' soft clipping at position 401-415)
    # Include only last 15bp that should match after 5bp soft clipping
    ref_seq = ref_seq[:400] + primer_map["primer_4"][5:] + ref_seq[415:]

    # For primer_5 (match with gaps at position 501-520)
    ref_seq = ref_seq[:500] + "ATGCTAGCTAG-TAGCTAGT" + ref_seq[520:]

    # For primer_6 (short alignment at position 601-610, only matches first 10bp)
    ref_seq = ref_seq[:600] + primer_map["primer_6"][:10] + ref_seq[610:]

    return {"ref1": ref_seq}


@pytest.fixture
def sample_alignments(primer_map):
    """Create standardized alignment data objects for all tests."""
    return [
        # Perfect alignment (primer_1)
        AlignmentData(
            primer_id="primer_1",
            reference_id="ref1",
            primer_start=0,
            primer_end=19,
            reference_start=100,
            reference_end=119,
            mismatches=0,
            gaps=0,
            is_reverse=False,
            primer_length=20,
        ),
        # Alignment with mismatches but not in 3' region (primer_2)
        AlignmentData(
            primer_id="primer_2",
            reference_id="ref1",
            primer_start=0,
            primer_end=19,
            reference_start=200,
            reference_end=219,
            mismatches=2,
            gaps=0,
            is_reverse=False,
            primer_length=20,
        ),
        # Alignment on reverse strand (primer_3)
        AlignmentData(
            primer_id="primer_3",
            reference_id="ref1",
            primer_start=0,
            primer_end=19,
            reference_start=300,
            reference_end=319,
            mismatches=0,
            gaps=0,
            is_reverse=True,
            primer_length=20,
        ),
        # Alignment with 5' extension/soft clipping (primer_4)
        AlignmentData(
            primer_id="primer_4",
            reference_id="ref1",
            primer_start=5,  # Skip first 5bp (soft clipped)
            primer_end=19,
            reference_start=400,
            reference_end=414,
            mismatches=0,
            gaps=0,
            is_reverse=False,
            primer_length=20,
        ),
        # Alignment with gaps (primer_5)
        AlignmentData(
            primer_id="primer_5",
            reference_id="ref1",
            primer_start=0,
            primer_end=19,
            reference_start=500,
            reference_end=520,  # Reference is 1bp longer due to gap
            mismatches=0,
            gaps=1,
            is_reverse=False,
            primer_length=20,
        ),
        # Short alignment or unmapped (primer_6)
        AlignmentData(
            primer_id="primer_6",
            reference_id="ref1",
            primer_start=0,
            primer_end=9,  # Only aligns to first 10bp
            reference_start=600,
            reference_end=609,
            mismatches=0,
            gaps=0,
            is_reverse=False,
            primer_length=20,
        ),
    ]
