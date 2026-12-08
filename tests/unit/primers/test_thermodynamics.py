"""Tests for thermodynamic calculations in optional primer binding site analysis."""

import shutil

import pytest

from seqmatch.primers import find_primer_binding_sites
from seqmatch.primers.common import calculate_end_stability, calculate_gc_content, calculate_tm
from seqmatch.utils.dna import reverse_complement


class TestThermodynamicCalculations:
    """Test functionality for primer thermodynamic calculations."""

    def test_gc_content_calculation(self):
        """Test GC content calculation function (works without primer3)."""
        assert calculate_gc_content("ACGT") == 50.0
        assert calculate_gc_content("AAAAA") == 0.0
        assert calculate_gc_content("GCGCG") == 100.0
        assert calculate_gc_content("ACGTACGTACGT") == 50.0
        assert calculate_gc_content("acgtACGT") == 50.0
        assert calculate_gc_content("") == 0.0

    def test_melting_temperature_calculation(self):
        """Test the melting temperature calculation function (requires seqmatch[primers])."""
        pytest.importorskip("primer3")

        tm1 = calculate_tm("ACGTACGTACGT")
        tm2 = calculate_tm("GCGCGCGCGCGC")
        tm3 = calculate_tm("ATATAT")

        assert tm2 > tm1 > tm3

        tm_standard = calculate_tm("ACGTACGTACGT")
        tm_high_salt = calculate_tm("ACGTACGTACGT", mv_conc=100.0)
        assert tm_high_salt > tm_standard

    def test_end_stability_calculation(self):
        """Test the end stability calculation (requires seqmatch[primers])."""
        pytest.importorskip("primer3")

        primer1 = "ACGTACGTACGT"
        primer2 = "ACGTACGTGCGC"
        primer3 = "ACGTACGTATAT"

        target1 = reverse_complement(primer1)
        target2 = reverse_complement(primer2)
        target3 = reverse_complement(primer3)

        stability1 = calculate_end_stability(primer1, target1)
        stability2 = calculate_end_stability(primer2, target2)
        stability3 = calculate_end_stability(primer3, target3)

        assert isinstance(stability1, float)
        assert stability2 < stability1 < stability3

    @pytest.mark.external_binaries
    @pytest.mark.skipif(shutil.which("bowtie2") is None, reason="bowtie2 binary not installed")
    def test_binding_site_thermodynamics(self):
        """Test that thermodynamic properties are calculated for primer binding sites."""
        pytest.importorskip("primer3")

        reference = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"
        primers = ["ACGTACGTACGT", "GCGCGCGCGCGC"]

        binding_sites = find_primer_binding_sites(
            reference=reference,
            primers=primers,
            method="bowtie",
        )

        for site in binding_sites:
            assert site.tm > 0
            assert isinstance(site.end_stability, float)
            assert 0 <= site.gc_content <= 100
