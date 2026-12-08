"""
Unit tests for the seqmatch.primers.bowtie module.
"""

import subprocess
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest

from seqmatch.primers.bowtie import (
    build_bowtie2_index,
    check_bowtie2_installed,
    find_primer_binding_sites_bowtie,
    parse_sam_file,
    run_bowtie2_alignment,
)
from seqmatch.primers.models import PrimerBindingSite


class TestBowtie2Functions:
    """Tests for the bowtie2 module functions."""

    def test_check_bowtie2_installed_success(self):
        """Test check_bowtie2_installed when bowtie2 is installed."""
        with patch("subprocess.run") as mock_run:
            mock_run.return_value = MagicMock(returncode=0)
            # Should not raise an exception
            check_bowtie2_installed()
            mock_run.assert_called_once()

    def test_check_bowtie2_installed_failure(self):
        """Test check_bowtie2_installed when bowtie2 is not installed."""
        with patch("subprocess.run") as mock_run:
            mock_run.side_effect = FileNotFoundError("No such file or directory: 'bowtie2'")
            with pytest.raises(RuntimeError, match="bowtie2 is required but not found in PATH"):
                check_bowtie2_installed()

    def test_build_bowtie2_index(self):
        """Test build_bowtie2_index passes paths safely as argv elements (including spaces)."""
        with patch("subprocess.run") as mock_run:
            mock_run.return_value = MagicMock(returncode=0, stdout="", stderr="")

            build_bowtie2_index(
                reference_fasta=Path("/path/with spaces/reference.fasta"),
                index_prefix=Path("/path/with spaces/index_prefix"),
                threads=2,
            )

            mock_run.assert_called_once()
            cmd_args = mock_run.call_args[0][0]
            assert cmd_args[0] == "bowtie2-build"
            assert "--threads" in cmd_args
            assert "2" in cmd_args
            assert "/path/with spaces/reference.fasta" in cmd_args
            assert "/path/with spaces/index_prefix" in cmd_args

    def test_run_bowtie2_alignment(self):
        """Test run_bowtie2_alignment honors min_seed_length, preset order, and local_alignment."""
        with patch("subprocess.run") as mock_run:
            mock_run.return_value = MagicMock(returncode=0)

            run_bowtie2_alignment(
                index_prefix=Path("/path/with spaces/index_prefix"),
                primer_fasta=Path("/path/with spaces/primers.fasta"),
                output_sam=Path("/path/with spaces/output.sam"),
                threads=2,
                local_alignment=True,
                very_sensitive=True,
                report_all=True,
                min_seed_length=12,
            )

            mock_run.assert_called_once()
            cmd_args = mock_run.call_args[0][0]
            assert cmd_args[0] == "bowtie2"
            assert "/path/with spaces/index_prefix" in cmd_args
            assert "/path/with spaces/primers.fasta" in cmd_args
            assert "/path/with spaces/output.sam" in cmd_args
            assert "-p" in cmd_args
            assert "2" in cmd_args
            assert "--local" in cmd_args
            assert "--very-sensitive-local" in cmd_args
            assert "-a" in cmd_args
            # Preset must precede custom seed/sensitivity flags (-L, -N)
            l_idx = cmd_args.index("-L")
            assert cmd_args[l_idx + 1] == "12"
            assert cmd_args.index("--very-sensitive-local") < l_idx
            assert cmd_args.index("--very-sensitive-local") < cmd_args.index("-N")

        # End-to-end mode (local_alignment=False) must use --very-sensitive, not --very-sensitive-local
        with patch("subprocess.run") as mock_run:
            mock_run.return_value = MagicMock(returncode=0)
            run_bowtie2_alignment(
                index_prefix=Path("/idx"),
                primer_fasta=Path("/p.fa"),
                output_sam=Path("/out.sam"),
                local_alignment=False,
                very_sensitive=True,
                report_all=False,
                min_seed_length=15,
            )
            cmd_args = mock_run.call_args[0][0]
            assert "--very-sensitive" in cmd_args
            assert "--very-sensitive-local" not in cmd_args
            assert "--local" not in cmd_args
            assert "-a" not in cmd_args
            assert cmd_args.index("--very-sensitive") < cmd_args.index("-L")

    @pytest.fixture
    def mock_sam_file(self, tmp_path, primer_map):
        """Create a mock SAM file for testing."""
        sam_file = tmp_path / "output.sam"

        # Create a mock SAM file with some sample alignments
        with open(sam_file, "w") as f:
            # Header lines
            f.write("@HD\tVN:1.0\tSO:unsorted\n")
            f.write("@SQ\tSN:ref1\tLN:1000\n")

            # Perfect match
            f.write("primer_1\t0\tref1\t101\t42\t20M\t*\t0\t0\tATGCTAGCTAGCTAGCTAGT\t*\tNM:i:0\n")

            # Match with mismatches
            f.write("primer_2\t0\tref1\t201\t40\t20M\t*\t0\t0\tATGCTAGCTAGCTAGCTAGT\t*\tNM:i:2\n")

            # Reverse match
            f.write("primer_3\t16\tref1\t301\t42\t20M\t*\t0\t0\tATGCTAGCTAGCTAGCTAGT\t*\tNM:i:0\n")

            # Match with soft clipping at 5' end
            # The primer is ATGCTAGCTAGCTAGCTAGT, and we want 5bp soft-clipped from start
            # So 5S15M means only GCTAGCTAGCTAGT will align (last 15 bases)
            f.write("primer_4\t0\tref1\t401\t40\t5S15M\t*\t0\t0\tATGCTAGCTAGCTAGCTAGT\t*\tNM:i:0\n")

            # Match with gaps (should be filtered)
            f.write("primer_5\t0\tref1\t501\t38\t10M1D10M\t*\t0\t0\tATGCTAGCTAGCTAGCTAGT\t*\tNM:i:1\n")

            # Unmapped read
            f.write("primer_6\t4\t*\t0\t0\t*\t*\t0\t0\tATGCTAGCTAGCTAGCTAGT\t*\n")

        return sam_file

    @pytest.fixture
    def mock_primers(self, primer_map):
        """Create mock primers for testing using shared primer_map fixture."""
        return [
            primer_map["primer_1"],
            primer_map["primer_2"],
            primer_map["primer_3"],
            primer_map["primer_4"],
            primer_map["primer_5"],
            primer_map["primer_6"],
        ]

    def test_parse_sam_file(self, mock_sam_file, mock_primers, reference_sequences):
        """Test parse_sam_file function using shared reference_sequences fixture."""
        # Call the function
        results = parse_sam_file(
            sam_path=mock_sam_file,
            primers=mock_primers,
            reference_sequences=reference_sequences,
            critical_3prime_region=3,
        )

        # Check the results
        assert (
            len(results) == 4
        )  # primer_1, primer_2, primer_3, and primer_4 (soft clipping) should pass; primer_5 (gaps) and primer_6 (unmapped) are filtered

        # Check that the alignments are correct
        primer_ids = [result.primer_id for result in results]
        assert "primer_1" in primer_ids  # Perfect alignment
        assert "primer_2" in primer_ids  # Alignment with mismatches but not in 3' region
        assert "primer_3" in primer_ids  # Reverse alignment
        assert "primer_4" in primer_ids  # Soft-clipped alignment
        assert "primer_5" not in primer_ids  # Alignment with gaps (should be filtered)
        assert "primer_6" not in primer_ids  # Unmapped (should be filtered)

    @patch("seqmatch.primers.bowtie.check_bowtie2_installed")
    @patch("seqmatch.primers.bowtie.build_bowtie2_index")
    @patch("seqmatch.primers.bowtie.run_bowtie2_alignment")
    @patch("seqmatch.primers.bowtie.parse_sam_file")
    @patch("seqmatch.primers.bowtie.load_reference_fasta")
    @patch("seqmatch.primers.bowtie.write_primers_to_fasta")
    @patch("tempfile.NamedTemporaryFile")
    @patch("tempfile.TemporaryDirectory")
    @patch("pathlib.Path.exists")
    @patch("pathlib.Path.read_bytes")
    def test_find_primer_binding_sites_bowtie(
        self,
        mock_read_bytes,
        mock_exists,
        mock_temp_dir,
        mock_temp_file,
        mock_write_primers,
        mock_load_reference,
        mock_parse_sam,
        mock_run_bowtie2,
        mock_build_index,
        mock_check_bowtie2,
    ):
        """Test find_primer_binding_sites_bowtie function with mocks."""
        # Setup mocks
        mock_exists.return_value = True
        mock_read_bytes.return_value = b">ref1\nATGC\n"

        # Mock the temporary file and directory context managers
        mock_ref_copy = MagicMock()
        mock_primer_fasta = MagicMock()
        mock_output_sam = MagicMock()
        mock_index_dir = MagicMock()

        mock_temp_file.side_effect = [
            MagicMock(__enter__=lambda *args: mock_ref_copy, __exit__=lambda *args: None),
            MagicMock(__enter__=lambda *args: mock_primer_fasta, __exit__=lambda *args: None),
            MagicMock(__enter__=lambda *args: mock_output_sam, __exit__=lambda *args: None),
        ]

        mock_temp_dir.return_value.__enter__.return_value = mock_index_dir

        # Mock the reference sequences and parse_sam_file results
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
        mock_parse_sam.return_value = expected_results

        # Call the function
        results = find_primer_binding_sites_bowtie(
            reference_fasta_path="/path/to/reference.fasta",
            primers=["ATGC"],
            critical_3prime_region=3,
            threads=2,
            min_seed_length=15,
        )

        # Check that all the necessary functions were called
        mock_check_bowtie2.assert_called_once()
        mock_build_index.assert_called_once()
        mock_run_bowtie2.assert_called_once()
        mock_load_reference.assert_called_once()
        mock_parse_sam.assert_called_once()

        # Check the results
        assert results == expected_results

    def test_build_bowtie2_index_failure(self):
        """Test build_bowtie2_index raises RuntimeError on CalledProcessError."""
        with patch("subprocess.run") as mock_run:
            mock_run.side_effect = subprocess.CalledProcessError(1, ["bowtie2-build"], stderr="index error")
            with pytest.raises(RuntimeError, match="Failed to build bowtie2 index: index error"):
                build_bowtie2_index(Path("/tmp/ref.fa"), Path("/tmp/idx"))

    def test_parse_sam_file_custom_ids_malformed_and_insertion(self, tmp_path, primer_map, reference_sequences):
        """Test parse_sam_file with custom primer_ids, malformed line skipping, and CIGAR insertion op."""
        sam_path = tmp_path / "custom.sam"
        sam_path.write_text(
            "@HD\tVN:1.0\n"
            "short\tmalformed\tline\n"
            "p_ok\t0\tref1\t101\t42\t20M\t*\t0\t0\tATGCTAGCTAGCTAGCTAGT\t*\tNM:i:0\n"
            "p_ins\t0\tref1\t101\t42\t10M1I9M\t*\t0\t0\tATGCTAGCTAGCTAGCTAGT\t*\tNM:i:1\n",
            encoding="utf-8",
        )
        results = parse_sam_file(
            sam_path=sam_path,
            primers=[primer_map["primer_1"], primer_map["primer_1"]],
            reference_sequences=reference_sequences,
            primer_ids=["p_ok", "p_ins"],
        )
        assert [r.primer_id for r in results] == ["p_ok"]

    def test_parse_sam_file_reverse_soft_clipping_orientation(self, tmp_path):
        """Reverse-strand SAM CIGAR stores 5' tail as trailing S (15M5S) and 3' overhang as leading S (5S15M)."""
        from seqmatch.utils.dna import reverse_complement

        # Primer (5'->3', 20bp): 5bp 5' tail "TTTTT" + 15bp binding sequence "GCTAGCTAGCTAGCT"
        rev_primer_with_5p_tail = "TTTTTGCTAGCTAGCTAGCT"
        # Primer (5'->3', 20bp): 15bp binding sequence + 5bp unaligned 3' overhang "CCCCC"
        rev_primer_with_3p_overhang = "GCTAGCTAGCTAGCTCCCCC"

        binding_ref = reverse_complement("GCTAGCTAGCTAGCT")  # 15bp on forward ref
        ref_seq = "A" * 50 + binding_ref + "A" * 50

        sam_path = tmp_path / "rev_clips.sam"
        sam_path.write_text(
            "@HD\tVN:1.0\n"
            # Valid reverse primer with 5bp 5' tail: SAM SEQ is RC(primer) = binding_ref + AAAAA, CIGAR = 15M5S
            f"rev_5p_tail\t16\tref1\t51\t42\t15M5S\t*\t0\t0\t{reverse_complement(rev_primer_with_5p_tail)}\t*\tNM:i:0\n"
            # Invalid reverse primer with 5bp 3' overhang: SAM SEQ is RC(primer) = GGGGG + binding_ref, CIGAR = 5S15M
            f"rev_3p_overhang\t16\tref1\t51\t42\t5S15M\t*\t0\t0\t{reverse_complement(rev_primer_with_3p_overhang)}\t*\tNM:i:0\n",
            encoding="utf-8",
        )

        results = parse_sam_file(
            sam_path=sam_path,
            primers=[rev_primer_with_5p_tail, rev_primer_with_3p_overhang],
            reference_sequences={"ref1": ref_seq},
            critical_3prime_region=3,
            primer_ids=["rev_5p_tail", "rev_3p_overhang"],
        )

        assert [r.primer_id for r in results] == ["rev_5p_tail"]
        site = results[0]
        assert site.is_reverse is True
        assert site.five_prime_extension == 5
        assert site.primer_start == 5
        assert site.primer_end == 19
        assert site.binding_sequence == "GCTAGCTAGCTAGCT"
        assert site.reference_sequence_match == "GCTAGCTAGCTAGCT"

    @patch("seqmatch.primers.bowtie.check_bowtie2_installed")
    def test_find_primer_binding_sites_bowtie_missing_reference(self, mock_check, tmp_path):
        """Test missing reference FASTA raises FileNotFoundError."""
        missing = tmp_path / "does_not_exist.fasta"
        with pytest.raises(FileNotFoundError, match="Reference FASTA not found"):
            find_primer_binding_sites_bowtie(str(missing), ["ATGCTAGCATGC"])
        mock_check.assert_called_once()
