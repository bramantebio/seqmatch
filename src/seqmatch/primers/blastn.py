"""Optional NCBI BLAST+ (blastn) primer binding site detection."""

from __future__ import annotations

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


def check_blastn_installed() -> None:
    """Raise ``RuntimeError`` if ``blastn`` is not found in ``PATH``."""
    try:
        subprocess.run(
            ["blastn", "-version"],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            check=True,
        )
    except (FileNotFoundError, subprocess.CalledProcessError) as exc:
        raise RuntimeError(
            "blastn is required but not found in PATH. Please install NCBI BLAST+ to use method='blastn'."
        ) from exc


def build_blast_database(reference_fasta: Path, db_prefix: Path) -> None:
    """Build a BLAST nucleotide database for ``reference_fasta``."""
    cmd = [
        "makeblastdb",
        "-in",
        str(reference_fasta),
        "-dbtype",
        "nucl",
        "-out",
        str(db_prefix),
        "-parse_seqids",
    ]
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as exc:
        logger.error(f"makeblastdb failed (exit {exc.returncode}): {exc.stderr}")
        raise RuntimeError(f"Failed to build BLAST database: {exc.stderr}") from exc


def run_blastn_alignment(
    db_prefix: Path,
    primer_fasta: Path,
    output_file: Path,
    threads: int = 1,
) -> None:
    """Run ``blastn -task blastn-short`` to align primers to a BLAST database."""
    outfmt = "6 qseqid sseqid qstart qend sstart send pident length mismatch gapopen evalue bitscore qlen"
    cmd = [
        "blastn",
        "-task",
        "blastn-short",
        "-query",
        str(primer_fasta),
        "-db",
        str(db_prefix),
        "-out",
        str(output_file),
        "-outfmt",
        outfmt,
        "-num_threads",
        str(threads),
        "-dust",
        "no",
        "-word_size",
        "7",
        "-max_target_seqs",
        "1000000",
        "-ungapped",
        "-penalty",
        "-1",
        "-reward",
        "1",
        "-perc_identity",
        "70",
        "-evalue",
        "30000",
    ]
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as exc:
        logger.error(f"blastn failed (exit {exc.returncode}): {exc.stderr}")
        raise RuntimeError(f"Failed to run blastn alignment: {exc.stderr}") from exc


def parse_blast_output(
    blast_tsv: Path,
    primers: List[str],
    reference_sequences: Dict[str, str],
    critical_3prime_region: int = 3,
    primer_ids: Optional[List[str]] = None,
) -> List[PrimerBindingSite]:
    """Parse tabular BLAST output (``outfmt 6``) and filter valid primer binding sites."""
    primer_map: Dict[str, str] = {}
    if primer_ids is not None and len(primer_ids) == len(primers):
        for primer_id, seq in zip(primer_ids, primers):
            primer_map[primer_id] = seq
    else:
        for i, seq in enumerate(primers, 1):
            primer_map[f"primer_{i}"] = seq

    alignment_data: List[AlignmentData] = []
    with open(blast_tsv, encoding="utf-8") as fh:
        for line in fh:
            fields = line.strip().split("\t")
            if len(fields) < 13:
                logger.warning(f"Skipping malformed BLAST line: {line.strip()}")
                continue

            (
                qseqid,
                sseqid,
                qstart,
                qend,
                sstart,
                send,
                _pident,
                _length,
                mismatch,
                gapopen,
                _evalue,
                _bitscore,
                qlen,
            ) = fields[:13]

            qstart_0 = int(qstart) - 1
            qend_0 = int(qend) - 1
            sstart_0 = int(sstart) - 1
            send_0 = int(send) - 1

            alignment_data.append(
                AlignmentData(
                    primer_id=qseqid,
                    reference_id=sseqid,
                    primer_start=qstart_0,
                    primer_end=qend_0,
                    reference_start=sstart_0,
                    reference_end=send_0,
                    mismatches=int(mismatch),
                    gaps=int(gapopen),
                    is_reverse=sstart_0 > send_0,
                    primer_length=int(qlen),
                )
            )

    results, _stats = filter_primer_alignments(
        alignment_data,
        primer_map,
        reference_sequences,
        critical_3prime_region=critical_3prime_region,
    )
    return results


def find_primer_binding_sites_blastn(
    reference_fasta_path: str,
    primers: List[str],
    critical_3prime_region: int = 3,
    threads: int = 1,
    primer_ids: Optional[List[str]] = None,
) -> List[PrimerBindingSite]:
    """Find primer binding sites using NCBI ``blastn``."""
    check_blastn_installed()

    reference_path = Path(reference_fasta_path).resolve()
    if not reference_path.exists():
        raise FileNotFoundError(f"Reference FASTA not found: {reference_path}")

    with (
        tempfile.NamedTemporaryFile(suffix=".fasta", delete=True) as ref_copy,
        tempfile.NamedTemporaryFile(suffix=".fasta", delete=True) as primer_fasta,
        tempfile.NamedTemporaryFile(suffix=".tsv", delete=True) as output_file,
        tempfile.TemporaryDirectory() as db_dir,
    ):
        ref_copy.write(reference_path.read_bytes())
        ref_copy.flush()

        db_prefix = Path(db_dir) / "blastdb"
        build_blast_database(Path(ref_copy.name), db_prefix)

        write_primers_to_fasta(primers, Path(primer_fasta.name), primer_ids=primer_ids)
        primer_fasta.flush()

        run_blastn_alignment(
            db_prefix=db_prefix,
            primer_fasta=Path(primer_fasta.name),
            output_file=Path(output_file.name),
            threads=threads,
        )

        reference_dict = load_reference_fasta(Path(ref_copy.name))
        return parse_blast_output(
            Path(output_file.name),
            primers,
            reference_dict,
            critical_3prime_region=critical_3prime_region,
            primer_ids=primer_ids,
        )
