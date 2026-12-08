"""Unit tests for the high-level primers API."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

import pytest

from seqmatch.primers.api import find_primer_binding_sites, validate_primers
from seqmatch.primers.models import PrimerBindingSite


@pytest.mark.unit
class TestPrimersApi:
    def test_validate_primers(self) -> None:
        ok, errs = validate_primers(["ATGCTAGCATGC", "GCTAGCATGCTA"], min_length=10, max_length=25)
        assert ok is True
        assert errs == []

        ok_short, errs_short = validate_primers(["ATGC"], min_length=10, max_length=25)
        assert ok_short is False
        assert "too short" in errs_short[0]

        ok_long, errs_long = validate_primers(["A" * 30], min_length=10, max_length=25)
        assert ok_long is False
        assert "too long" in errs_long[0]

    def test_find_primer_binding_sites_validation_errors(self) -> None:
        with pytest.raises(ValueError, match="Invalid primers"):
            find_primer_binding_sites("ATGCTAGCATGCTAGCATGC", ["ATG"])

        with pytest.raises(ValueError, match="Number of primer IDs"):
            find_primer_binding_sites(
                "ATGCTAGCATGCTAGCATGC",
                ["ATGCTAGCATGC", "GCTAGCATGCTA"],
                primer_ids=["only_one"],
            )

    def test_find_primer_binding_sites_blastn_dispatch_and_cleanup(self) -> None:
        captured: list[Path] = []
        expected = [
            PrimerBindingSite(
                primer_id="p1",
                primer_sequence="ATGCTAGCATGC",
                binding_sequence="ATGCTAGCATGC",
                reference_sequence_match="ATGCTAGCATGC",
                reference_id="seq1",
                reference_start=0,
                reference_end=11,
            )
        ]

        def fake_blastn(reference_fasta_path: str, **_kwargs: object) -> list[PrimerBindingSite]:
            p = Path(reference_fasta_path)
            assert p.exists()
            captured.append(p)
            return expected

        with patch("seqmatch.primers.api.find_primer_binding_sites_blastn", side_effect=fake_blastn):
            result = find_primer_binding_sites(
                reference="ATGCTAGCATGCTAGCATGC",
                primers=["ATGCTAGCATGC"],
                method="blastn",
                primer_ids=["p1"],
            )

        assert result == expected
        assert len(captured) == 1
        assert not captured[0].exists()

    def test_find_primer_binding_sites_invalid_method_cleans_up(self) -> None:
        with pytest.raises(ValueError, match="Invalid method: unknown"):
            find_primer_binding_sites(
                reference="ATGCTAGCATGCTAGCATGC",
                primers=["ATGCTAGCATGC"],
                method="unknown",
            )
