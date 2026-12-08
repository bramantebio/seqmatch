"""Tests for public API exports from ``seqmatch.primers``."""

import pytest

import seqmatch.primers as primers_pkg


def test_imports_from_primers():
    """Verify all public symbols listed in ``seqmatch.primers.__all__`` are importable."""
    from seqmatch.primers import (
        PrimerBindingSite,
        PrimerPair,
        find_primer_binding_sites,
        find_primer_binding_sites_blastn,
        find_primer_binding_sites_bowtie,
        load_reference_fasta,
        prepare_reference_fasta,
        reverse_complement,
        validate_primers,
        write_primers_to_fasta,
    )

    exported = {
        "PrimerBindingSite": PrimerBindingSite,
        "PrimerPair": PrimerPair,
        "reverse_complement": reverse_complement,
        "find_primer_binding_sites": find_primer_binding_sites,
        "find_primer_binding_sites_bowtie": find_primer_binding_sites_bowtie,
        "find_primer_binding_sites_blastn": find_primer_binding_sites_blastn,
        "load_reference_fasta": load_reference_fasta,
        "write_primers_to_fasta": write_primers_to_fasta,
        "prepare_reference_fasta": prepare_reference_fasta,
        "validate_primers": validate_primers,
    }

    assert set(primers_pkg.__all__) == set(exported.keys())
    assert isinstance(PrimerBindingSite, type)
    assert isinstance(PrimerPair, type)
    for name, obj in exported.items():
        if name not in ("PrimerBindingSite", "PrimerPair"):
            assert callable(obj), f"{name} should be callable"


def test_find_primer_binding_sites_invalid_method():
    """Verify ``find_primer_binding_sites`` rejects unsupported alignment methods."""
    from seqmatch.primers import find_primer_binding_sites

    sequence = "ATGCTAGCATGCTAGCATGCTAGC"
    primers = ["ATGCTAGCATGCTAGC"]

    with pytest.raises(ValueError, match="Invalid method"):
        find_primer_binding_sites(
            reference=sequence,
            primers=primers,
            method="invalid_method",
        )
