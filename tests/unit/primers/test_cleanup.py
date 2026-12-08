"""Tests verifying temporary FASTA files are properly cleaned up by the primer API."""

from pathlib import Path
from unittest.mock import patch

import pytest

from seqmatch.primers.api import find_primer_binding_sites


class TestTempFileCleanup:
    """Tests for temporary file cleanup in the primer binding site detection API."""

    def test_temp_file_cleanup_with_sequence(self):
        """Test temporary reference FASTA cleanup with a sequence string input."""
        sequence = "ATGCTAGCATGCTAGCATGC" * 5
        primers = ["ATGCTAGCAT", "GCTAGCATGC"]
        captured_paths: list[Path] = []

        def fake_bowtie(reference_fasta_path: str, **_kwargs: object) -> list[object]:
            path = Path(reference_fasta_path)
            assert path.exists()
            captured_paths.append(path)
            return []

        with patch("seqmatch.primers.api.find_primer_binding_sites_bowtie", side_effect=fake_bowtie):
            find_primer_binding_sites(reference=sequence, primers=primers, method="bowtie")

        assert len(captured_paths) == 1
        assert not captured_paths[0].exists()

    def test_temp_file_cleanup_with_dict(self):
        """Test temporary reference FASTA cleanup with a dictionary of sequences."""
        sequences = {
            "seq_1": "ATGCTAGCATGCTAGCATGC" * 5,
            "seq_2": "GCTAGCATGCTAGCATGCTA" * 5,
        }
        primers = ["ATGCTAGCAT", "GCTAGCATGC"]
        captured_paths: list[Path] = []

        def fake_bowtie(reference_fasta_path: str, **_kwargs: object) -> list[object]:
            path = Path(reference_fasta_path)
            assert path.exists()
            captured_paths.append(path)
            return []

        with patch("seqmatch.primers.api.find_primer_binding_sites_bowtie", side_effect=fake_bowtie):
            find_primer_binding_sites(reference=sequences, primers=primers, method="bowtie")

        assert len(captured_paths) == 1
        assert not captured_paths[0].exists()

    def test_temp_file_cleanup_with_exception(self):
        """Test temporary reference FASTA cleanup when an exception is raised."""
        sequence = "ATGCTAGCATGCTAGCATGC" * 5
        primers = ["ATGCTAGCAT", "GCTAGCATGC"]
        captured_paths: list[Path] = []

        def failing_bowtie(reference_fasta_path: str, **_kwargs: object) -> list[object]:
            captured_paths.append(Path(reference_fasta_path))
            raise RuntimeError("simulated aligner failure")

        with (
            patch("seqmatch.primers.api.find_primer_binding_sites_bowtie", side_effect=failing_bowtie),
            pytest.raises(RuntimeError, match="simulated aligner failure"),
        ):
            find_primer_binding_sites(reference=sequence, primers=primers, method="bowtie")

        assert len(captured_paths) == 1
        assert not captured_paths[0].exists()
