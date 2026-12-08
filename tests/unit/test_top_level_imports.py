"""Tests for top-level public API imports from the ``seqmatch`` package."""


def test_core_imports():
    """Test importing core functionality directly from seqmatch."""
    from seqmatch import SequenceTopology, count_matches, find_patterns, group_by_count

    # Simple verification that imports worked
    assert callable(count_matches)
    assert callable(find_patterns)
    assert callable(group_by_count)
    assert hasattr(SequenceTopology, "LINEAR")
    assert hasattr(SequenceTopology, "CIRCULAR")


def test_primers_imports():
    """Test importing primers functionality directly from seqmatch."""
    from seqmatch import (
        PrimerBindingSite,
        PrimerPair,
        find_primer_binding_sites,
        find_primer_binding_sites_blastn,
        find_primer_binding_sites_bowtie,
        load_reference_fasta,
        write_primers_to_fasta,
    )

    # Simple verification that imports worked
    assert PrimerBindingSite is not None
    assert PrimerPair is not None
    assert callable(find_primer_binding_sites)
    assert callable(find_primer_binding_sites_blastn)
    assert callable(find_primer_binding_sites_bowtie)
    assert callable(load_reference_fasta)
    assert callable(write_primers_to_fasta)


def test_restriction_imports():
    """Test importing restriction functionality directly from seqmatch."""
    from seqmatch import (
        RestrictionSite,
        analyze_sites,
        find_restriction_sites,
        find_sites,
        get_common_enzymes,
        get_unique_cutters,
    )

    # Simple verification that imports worked
    assert RestrictionSite is not None
    assert callable(find_restriction_sites)
    assert callable(find_sites)
    assert callable(analyze_sites)
    assert callable(get_common_enzymes)
    assert callable(get_unique_cutters)
