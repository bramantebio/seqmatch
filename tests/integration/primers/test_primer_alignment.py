"""Integration tests for optional external-binary primer alignment modules."""

import shutil

import pytest

from seqmatch.primers.blastn import find_primer_binding_sites_blastn
from seqmatch.primers.bowtie import find_primer_binding_sites_bowtie

HAS_BLASTN = shutil.which("blastn") is not None and shutil.which("makeblastdb") is not None
HAS_BOWTIE2 = shutil.which("bowtie2") is not None and shutil.which("bowtie2-build") is not None


@pytest.mark.integration
@pytest.mark.external_binaries
class TestPrimerAlignmentIntegration:
    """Integration tests for primer alignment methods (skipped if external binaries are absent)."""

    @pytest.fixture
    def reference_fasta(self, puc19_sequence, tmp_path):
        fasta_path = tmp_path / "puc19.fasta"
        fasta_path.write_text(f">puc19\n{puc19_sequence}\n", encoding="utf-8")
        return fasta_path

    @pytest.fixture
    def test_primers(self):
        return [
            "GCGCAACGCAATTAATGTGA",
            "TGCCTAATGAGTGAGCTAAC",
            "GTTGGGAAGGGCGATCGGTG",
            "CCGATTTCGGCCTATTGGTT",
            "NNNNNNNNNNNNNNNNNNN",
            "GCTAGCTAGCTAGCTAGCT",
        ]

    @pytest.mark.skipif(not HAS_BLASTN, reason="blastn/makeblastdb binaries not installed")
    def test_blastn_primer_binding(self, reference_fasta, test_primers):
        results = find_primer_binding_sites_blastn(
            reference_fasta_path=str(reference_fasta),
            primers=test_primers,
            critical_3prime_region=3,
            threads=1,
        )
        assert len(results) > 0
        for result in results:
            assert result.identity_percent >= 85.0
            assert result.has_perfect_3prime is True
            assert result.gaps == 0

    @pytest.mark.skipif(not HAS_BOWTIE2, reason="bowtie2/bowtie2-build binaries not installed")
    def test_bowtie2_primer_binding(self, reference_fasta, test_primers):
        results = find_primer_binding_sites_bowtie(
            reference_fasta_path=str(reference_fasta),
            primers=test_primers,
            critical_3prime_region=3,
            threads=1,
        )
        assert len(results) > 0
        for result in results:
            assert result.identity_percent >= 85.0
            assert result.has_perfect_3prime is True
            assert result.gaps == 0

    @pytest.mark.skipif(not (HAS_BLASTN and HAS_BOWTIE2), reason="blastn or bowtie2 binaries not installed")
    def test_compare_alignment_methods(self, reference_fasta, test_primers):
        blastn_results = find_primer_binding_sites_blastn(
            reference_fasta_path=str(reference_fasta),
            primers=test_primers,
            critical_3prime_region=3,
            threads=1,
        )
        bowtie_results = find_primer_binding_sites_bowtie(
            reference_fasta_path=str(reference_fasta),
            primers=test_primers,
            critical_3prime_region=3,
            threads=1,
        )
        blastn_sites = {(r.primer_id, r.reference_start, r.is_reverse) for r in blastn_results}
        bowtie_sites = {(r.primer_id, r.reference_start, r.is_reverse) for r in bowtie_results}
        assert len(blastn_sites.intersection(bowtie_sites)) > 0
