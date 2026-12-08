"""High-level API for optional primer binding analysis."""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional, Tuple, Union

from Bio.SeqRecord import SeqRecord

from seqmatch.primers.blastn import find_primer_binding_sites_blastn
from seqmatch.primers.bowtie import find_primer_binding_sites_bowtie
from seqmatch.primers.common import (
    load_reference_fasta,
    prepare_reference_fasta,
    write_primers_to_fasta,
)
from seqmatch.primers.models import PrimerBindingSite, PrimerPair
from seqmatch.utils.dna import reverse_complement


def validate_primers(
    primers: List[str],
    min_length: int = 10,
    max_length: int = 200,
) -> Tuple[bool, List[str]]:
    """Validate primer sequences against length constraints."""
    errors: List[str] = []
    for i, primer in enumerate(primers):
        if len(primer) < min_length:
            errors.append(
                f"Primer {i + 1} ('{primer}') is too short ({len(primer)} bp). Minimum length is {min_length} bp."
            )
        elif len(primer) > max_length:
            errors.append(
                f"Primer {i + 1} ('{primer}') is too long ({len(primer)} bp). Maximum length is {max_length} bp."
            )
    return len(errors) == 0, errors


def find_primer_binding_sites(
    reference: Union[str, Path, Dict[str, str], SeqRecord, List[SeqRecord]],
    primers: List[str],
    method: str = "bowtie",
    critical_3prime_region: int = 3,
    threads: int = 1,
    min_seed_length: int = 15,
    min_primer_length: int = 10,
    max_primer_length: int = 200,
    primer_ids: Optional[List[str]] = None,
) -> List[PrimerBindingSite]:
    """Find primer binding sites in a reference sequence using Bowtie2 or BLASTN.

    Requires external ``bowtie2`` or ``blastn`` binaries on ``PATH``. Install optional
    thermodynamic dependencies with ``pip install 'seqmatch[primers]'``.
    """
    valid_primers, errors = validate_primers(primers, min_length=min_primer_length, max_length=max_primer_length)
    if not valid_primers:
        raise ValueError(f"Invalid primers: {', '.join(errors)}")

    if primer_ids is not None and len(primer_ids) != len(primers):
        raise ValueError(f"Number of primer IDs ({len(primer_ids)}) must match number of primers ({len(primers)})")

    reference_fasta_path, is_temp_file = prepare_reference_fasta(reference)

    try:
        if method.lower() == "bowtie":
            return find_primer_binding_sites_bowtie(
                reference_fasta_path=reference_fasta_path,
                primers=primers,
                critical_3prime_region=critical_3prime_region,
                threads=threads,
                min_seed_length=min_seed_length,
                primer_ids=primer_ids,
            )
        if method.lower() == "blastn":
            return find_primer_binding_sites_blastn(
                reference_fasta_path=reference_fasta_path,
                primers=primers,
                critical_3prime_region=critical_3prime_region,
                threads=threads,
                primer_ids=primer_ids,
            )
        raise ValueError(f"Invalid method: {method}. Choose 'bowtie' or 'blastn'.")
    finally:
        if is_temp_file:
            Path(reference_fasta_path).unlink(missing_ok=True)


__all__ = [
    "PrimerBindingSite",
    "PrimerPair",
    "reverse_complement",
    "find_primer_binding_sites",
    "find_primer_binding_sites_bowtie",
    "find_primer_binding_sites_blastn",
    "load_reference_fasta",
    "write_primers_to_fasta",
    "prepare_reference_fasta",
    "validate_primers",
]
