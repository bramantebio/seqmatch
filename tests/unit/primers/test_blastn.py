"""
Unit tests for the seqmatch.primers.blastn module.
"""

import subprocess
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest

from seqmatch.primers.blastn import (
    build_blast_database,
    check_blastn_installed,
    find_primer_binding_sites_blastn,
    parse_blast_output,
    run_blastn_alignment,
)
from seqmatch.primers.models import PrimerBindingSite


class TestBlastnFunctions:
    """Tests for the blastn module functions."""

    def test_check_blastn_installed_success(self):
        """Test check_blastn_installed when blastn is installed."""
        with patch("subprocess.run") as mock_run:
            mock_run.return_value = MagicMock(returncode=0)
            # Should not raise an exception
            check_blastn_installed()
            mock_run.assert_called_once()

    def test_check_blastn_installed_failure(self):
        """Test check_blastn_installed when blastn is not installed."""
        with patch("subprocess.run") as mock_run:
            mock_run.side_effect = FileNotFoundError("No such file or directory: 'blastn'")
            with pytest.raises(RuntimeError, match="blastn is required but not found in PATH"):
                check_blastn_installed()

    def test_build_blast_database(self):
        """Test build_blast_database passes paths safely as argv elements (including spaces)."""
        with patch("subprocess.run") as mock_run:
            mock_run.return_value = MagicMock(returncode=0, stdout="", stderr="")

            build_blast_database(
                reference_fasta=Path("/path/with spaces/reference.fasta"),
                db_prefix=Path("/path/with spaces/db_prefix"),
            )

            mock_run.assert_called_once()
            cmd_args = mock_run.call_args[0][0]
            assert cmd_args[0] == "makeblastdb"
            assert "-in" in cmd_args
            assert "/path/with spaces/reference.fasta" in cmd_args
            assert "-dbtype" in cmd_args
            assert "nucl" in cmd_args
            assert "-out" in cmd_args
            assert "/path/with spaces/db_prefix" in cmd_args
            assert "-parse_seqids" in cmd_args

    def test_run_blastn_alignment(self):
        """Test run_blastn_alignment passes paths and outfmt safely as argv elements."""
        with patch("subprocess.run") as mock_run:
            mock_run.return_value = MagicMock(returncode=0, stdout="", stderr="")

            run_blastn_alignment(
                db_prefix=Path("/path/with spaces/db_prefix"),
                primer_fasta=Path("/path/with spaces/primers.fasta"),
                output_file=Path("/path/with spaces/output.tsv"),
                threads=2,
            )

            mock_run.assert_called_once()
            cmd_args = mock_run.call_args[0][0]
            assert cmd_args[0] == "blastn"
            assert "-task" in cmd_args
            assert "blastn-short" in cmd_args
            assert "/path/with spaces/primers.fasta" in cmd_args
            assert "/path/with spaces/db_prefix" in cmd_args
            assert "/path/with spaces/output.tsv" in cmd_args
            assert "-outfmt" in cmd_args
            assert "-num_threads" in cmd_args
            assert "2" in cmd_args

    @pytest.fixture
    def mock_blast_output(self, tmp_path, primer_map):
        """Create a mock BLAST output file for testing."""
        blast_output = tmp_path / "blast_output.tsv"

        # Create a mock BLAST output file with some sample alignments
        # Format: qseqid sseqid qstart qend sstart send pident length mismatch gapopen evalue bitscore qlen
        with open(blast_output, "w") as f:
            # Perfect match
            f.write("primer_1\tref1\t1\t20\t101\t120\t100.00\t20\t0\t0\t1e-10\t40.1\t20\n")
            # Match with mismatches
            f.write("primer_2\tref1\t1\t20\t201\t220\t90.00\t20\t2\t0\t1e-8\t36.2\t20\n")
            # Reverse match
            f.write("primer_3\tref1\t1\t20\t320\t301\t100.00\t20\t0\t0\t1e-10\t40.1\t20\n")
            # Match with gaps (should be filtered)
            f.write("primer_5\tref1\t1\t20\t501\t520\t95.00\t20\t0\t1\t1e-9\t38.2\t20\n")

        return blast_output

    @pytest.fixture
    def mock_primers(self, primer_map):
        """Create mock primers for testing, using shared primer_map fixture."""
        return [
            primer_map["primer_1"],
            primer_map["primer_2"],
            primer_map["primer_3"],
            primer_map["primer_5"],  # Using primer_5 (with gaps) instead of primer_4
        ]

    def test_parse_blast_output(self, mock_blast_output, mock_primers, reference_sequences):
        """Test parse_blast_output function using the shared reference_sequences fixture."""
        # Call the function
        results = parse_blast_output(
            blast_tsv=mock_blast_output,
            primers=mock_primers,
            reference_sequences=reference_sequences,
            critical_3prime_region=3,
        )

        # Check the results
        assert len(results) == 3  # The alignment with gaps should be filtered out

        # Check that the results are PrimerBindingSite objects
        assert all(isinstance(result, PrimerBindingSite) for result in results)

        # Check specific properties of the results
        primer_ids = [result.primer_id for result in results]
        assert "primer_1" in primer_ids
        assert "primer_2" in primer_ids
        assert "primer_3" in primer_ids
        assert "primer_5" not in primer_ids  # Should be filtered out due to gaps

        # Check that the reverse match is correctly identified
        reverse_match = next(result for result in results if result.primer_id == "primer_3")
        assert reverse_match.is_reverse is True

    @patch("seqmatch.primers.blastn.check_blastn_installed")
    @patch("seqmatch.primers.blastn.build_blast_database")
    @patch("seqmatch.primers.blastn.run_blastn_alignment")
    @patch("seqmatch.primers.blastn.parse_blast_output")
    @patch("seqmatch.primers.blastn.load_reference_fasta")
    @patch("seqmatch.primers.blastn.write_primers_to_fasta")
    @patch("tempfile.NamedTemporaryFile")
    @patch("tempfile.TemporaryDirectory")
    @patch("pathlib.Path.exists")
    @patch("pathlib.Path.read_bytes")
    def test_find_primer_binding_sites_blastn(
        self,
        mock_read_bytes,
        mock_exists,
        mock_temp_dir,
        mock_temp_file,
        mock_write_primers,
        mock_load_reference,
        mock_parse_blast,
        mock_run_blastn,
        mock_build_db,
        mock_check_blastn,
    ):
        """Test find_primer_binding_sites_blastn function with mocks."""
        # Setup mocks
        mock_exists.return_value = True
        mock_read_bytes.return_value = b">ref1\nATGC\n"

        # Mock the temporary file and directory context managers
        mock_ref_copy = MagicMock()
        mock_primer_fasta = MagicMock()
        mock_blast_output = MagicMock()
        mock_db_dir = MagicMock()

        mock_temp_file.side_effect = [
            MagicMock(__enter__=lambda *args: mock_ref_copy, __exit__=lambda *args: None),
            MagicMock(__enter__=lambda *args: mock_primer_fasta, __exit__=lambda *args: None),
            MagicMock(__enter__=lambda *args: mock_blast_output, __exit__=lambda *args: None),
        ]

        mock_temp_dir.return_value.__enter__.return_value = mock_db_dir

        # Mock the reference sequences and parse_blast_output results
        mock_reference = {"ref1": "ATGC"}
        mock_load_reference.return_value = mock_reference

        expected_results = [
            PrimerBindingSite(
                primer_id="primer_1",
                primer_sequence="ATGC",
                binding_sequence="ATGC",
                reference_sequence_match="ATGC",
                reference_id="ref1",
                reference_start=0,
                reference_end=3,
            )
        ]
        mock_parse_blast.return_value = expected_results

        # Call the function
        results = find_primer_binding_sites_blastn(
            reference_fasta_path="/path/to/reference.fasta",
            primers=["ATGC"],
            critical_3prime_region=3,
            threads=2,
        )

        # Check that all the necessary functions were called
        mock_check_blastn.assert_called_once()
        mock_build_db.assert_called_once()
        mock_run_blastn.assert_called_once()
        mock_load_reference.assert_called_once()
        mock_parse_blast.assert_called_once()

        # Check the results
        assert results == expected_results

    def test_build_blast_database_failure(self):
        """Test build_blast_database raises RuntimeError on CalledProcessError."""
        with patch("subprocess.run") as mock_run:
            mock_run.side_effect = subprocess.CalledProcessError(1, ["makeblastdb"], stderr="bad fasta")
            with pytest.raises(RuntimeError, match="Failed to build BLAST database: bad fasta"):
                build_blast_database(Path("/tmp/ref.fa"), Path("/tmp/db"))

    def test_run_blastn_alignment_failure(self):
        """Test run_blastn_alignment raises RuntimeError on CalledProcessError."""
        with patch("subprocess.run") as mock_run:
            mock_run.side_effect = subprocess.CalledProcessError(1, ["blastn"], stderr="blast fail")
            with pytest.raises(RuntimeError, match="Failed to run blastn alignment: blast fail"):
                run_blastn_alignment(Path("/tmp/db"), Path("/tmp/p.fa"), Path("/tmp/out.tsv"))

    def test_parse_blast_output_custom_ids_and_malformed_lines(self, tmp_path, primer_map, reference_sequences):
        """Test parse_blast_output with explicit primer_ids and skipping malformed lines."""
        blast_tsv = tmp_path / "custom.tsv"
        blast_tsv.write_text(
            "malformed\tline\tshort\nfwd_custom\tref1\t1\t20\t101\t120\t100.00\t20\t0\t0\t1e-10\t40.1\t20\n",
            encoding="utf-8",
        )
        results = parse_blast_output(
            blast_tsv=blast_tsv,
            primers=[primer_map["primer_1"]],
            reference_sequences=reference_sequences,
            primer_ids=["fwd_custom"],
        )
        assert len(results) == 1
        assert results[0].primer_id == "fwd_custom"

    @patch("seqmatch.primers.blastn.check_blastn_installed")
    def test_find_primer_binding_sites_blastn_missing_reference(self, mock_check, tmp_path):
        """Test missing reference FASTA raises FileNotFoundError."""
        missing = tmp_path / "does_not_exist.fasta"
        with pytest.raises(FileNotFoundError, match="Reference FASTA not found"):
            find_primer_binding_sites_blastn(str(missing), ["ATGCTAGCATGC"])
        mock_check.assert_called_once()
