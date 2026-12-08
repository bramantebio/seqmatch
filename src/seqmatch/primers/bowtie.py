"""Optional Bowtie2-based primer binding site detection."""

from __future__ import annotations

import re
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, List, Optional

from loguru import logger

from seqmatch.primers.common import (
    AlignmentData,
    filter_primer_alignments,
    load_reference_fasta,
    write_primers_to_fasta,
)
from seqmatch.primers.models import PrimerBindingSite


def check_bowtie2_installed() -> None:
    """Raise ``RuntimeError`` if ``bowtie2`` is not found in ``PATH``."""
    try:
        subprocess.run(["bowtie2", "--version"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    except (FileNotFoundError, subprocess.CalledProcessError) as exc:
        raise RuntimeError(
            "bowtie2 is required but not found in PATH. Please install bowtie2 to use method='bowtie'."
        ) from exc


def build_bowtie2_index(reference_fasta: Path, index_prefix: Path, threads: int = 1) -> None:
    """Build a Bowtie2 index for ``reference_fasta``."""
    cmd = [
        "bowtie2-build",
        "--wrapper",
        "basic-0",
        "-q",
        "--threads",
        str(threads),
        str(reference_fasta),
        str(index_prefix),
    ]
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as exc:
        logger.error(f"bowtie2-build failed (exit {exc.returncode}): {exc.stderr}")
        raise RuntimeError(f"Failed to build bowtie2 index: {exc.stderr}") from exc


def run_bowtie2_alignment(
    index_prefix: Path,
    primer_fasta: Path,
    output_sam: Path,
    threads: int = 1,
    local_alignment: bool = True,
    very_sensitive: bool = True,
    report_all: bool = True,
    min_seed_length: int = 15,
) -> None:
    """Run Bowtie2 alignment of primers against a reference index."""
    cmd: List[str] = ["bowtie2"]
    # Place alignment mode and presets before custom seed/sensitivity flags so
    # explicit flags (-N, -L, -i, -R) override preset defaults rather than vice versa.
    if local_alignment:
        cmd.append("--local")
    if very_sensitive:
        cmd.append("--very-sensitive-local" if local_alignment else "--very-sensitive")

    cmd.extend(
        [
            "-x",
            str(index_prefix),
            "-f",
            str(primer_fasta),
            "-S",
            str(output_sam),
            "-p",
            str(threads),
            "-N",
            "1",
            "-L",
            str(min_seed_length),
            "-i",
            "S,1,0.25",
            "-R",
            "5",
            "--ma",
            "1",
            "--mp",
            "2,2",
            "--score-min",
            "G,1,4",
            "--rdg",
            "5,3",
            "--rfg",
            "5,3",
            "--no-unal",
            "--no-1mm-upfront",
            "--ignore-quals",
        ]
    )
    if report_all:
        cmd.append("-a")

    subprocess.run(cmd, check=True)


def parse_sam_file(
    sam_path: Path,
    primers: List[str],
    reference_sequences: Dict[str, str],
    critical_3prime_region: int = 3,
    primer_ids: Optional[List[str]] = None,
) -> List[PrimerBindingSite]:
    """Parse a Bowtie2 SAM output file and filter valid primer binding sites."""
    primer_map: Dict[str, str] = {}
    if primer_ids is not None and len(primer_ids) == len(primers):
        for primer_id, seq in zip(primer_ids, primers):
            primer_map[primer_id] = seq
    else:
        for i, seq in enumerate(primers, 1):
            primer_map[f"primer_{i}"] = seq

    cigar_pattern = re.compile(r"(\d+)([MIDNSHP=X])")
    alignment_data: List[AlignmentData] = []

    with open(sam_path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("@"):
                continue

            fields = line.rstrip().split("\t")
            if len(fields) < 11:
                logger.warning(f"Skipping malformed SAM line: {line.strip()}")
                continue

            qname = fields[0]
            flag = int(fields[1])
            rname = fields[2]
            pos_0_based = int(fields[3]) - 1
            cigar = fields[5]
            seq = fields[9]

            if rname == "*" or cigar == "*":
                continue

            mismatches_tag = 0
            for field in fields[11:]:
                if field.startswith("NM:i:"):
                    mismatches_tag = int(field.split(":")[-1])

            is_reverse = (flag & 16) != 0
            ref_length = 0
            soft_clipped_left = 0
            soft_clipped_right = 0
            matches_aligned = 0
            gaps = 0

            for length_str, op in cigar_pattern.findall(cigar):
                length = int(length_str)
                if op in ("M", "=", "X"):
                    ref_length += length
                    matches_aligned += length
                elif op in ("D", "N"):
                    ref_length += length
                    gaps += 1
                elif op == "I":
                    gaps += 1
                elif op == "S":
                    if ref_length == 0:
                        soft_clipped_left += length
                    else:
                        soft_clipped_right += length

            # In SAM format, reverse-strand SEQ and CIGAR are stored in forward-reference
            # (reverse-complemented) orientation: leading soft-clipping is at the primer's
            # 3' end, whereas trailing soft-clipping is at the primer's 5' end.
            five_prime_clip = soft_clipped_right if is_reverse else soft_clipped_left

            alignment_data.append(
                AlignmentData(
                    primer_id=qname,
                    reference_id=rname,
                    primer_start=five_prime_clip,
                    primer_end=five_prime_clip + matches_aligned - 1,
                    reference_start=pos_0_based,
                    reference_end=pos_0_based + ref_length - 1,
                    mismatches=mismatches_tag,
                    gaps=gaps,
                    is_reverse=is_reverse,
                    primer_length=len(seq),
                )
            )

    binding_sites, _stats = filter_primer_alignments(
        alignment_data,
        primer_map,
        reference_sequences,
        critical_3prime_region=critical_3prime_region,
    )
    return binding_sites


def find_primer_binding_sites_bowtie(
    reference_fasta_path: str,
    primers: List[str],
    critical_3prime_region: int = 3,
    threads: int = 1,
    min_seed_length: int = 15,
    primer_ids: Optional[List[str]] = None,
) -> List[PrimerBindingSite]:
    """Find primer binding sites by aligning primers with Bowtie2."""
    check_bowtie2_installed()

    reference_path = Path(reference_fasta_path).resolve()
    if not reference_path.exists():
        raise FileNotFoundError(f"Reference FASTA not found: {reference_path}")

    with (
        tempfile.NamedTemporaryFile(suffix=".fasta", delete=True) as ref_copy,
        tempfile.NamedTemporaryFile(suffix=".fasta", delete=True) as primer_fasta,
        tempfile.NamedTemporaryFile(suffix=".sam", delete=True) as output_sam,
        tempfile.TemporaryDirectory() as index_dir,
    ):
        index_prefix = Path(index_dir) / "bowtie2_index"

        ref_copy.write(reference_path.read_bytes())
        ref_copy.flush()

        build_bowtie2_index(Path(ref_copy.name), index_prefix, threads=threads)
        write_primers_to_fasta(primers, Path(primer_fasta.name), primer_ids=primer_ids)
        primer_fasta.flush()

        run_bowtie2_alignment(
            index_prefix=index_prefix,
            primer_fasta=Path(primer_fasta.name),
            output_sam=Path(output_sam.name),
            threads=threads,
            local_alignment=True,
            very_sensitive=True,
            report_all=True,
            min_seed_length=min_seed_length,
        )

        reference_dict = load_reference_fasta(Path(ref_copy.name))
        return parse_sam_file(
            Path(output_sam.name),
            primers,
            reference_dict,
            critical_3prime_region=critical_3prime_region,
            primer_ids=primer_ids,
        )
