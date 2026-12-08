"""Common utilities for optional primer binding analysis."""

from __future__ import annotations

import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple, Union

from Bio.SeqRecord import SeqRecord
from loguru import logger

from seqmatch.primers.models import PrimerBindingSite
from seqmatch.utils.dna import reverse_complement


def _import_primer3() -> Any:
    """Lazily import optional ``primer3`` dependency."""
    try:
        import primer3
    except ImportError as exc:
        raise ImportError(
            "primer3-py is required for primer thermodynamic calculations. "
            "Install optional primer dependencies with: pip install 'seqmatch[primers]'"
        ) from exc
    return primer3


@dataclass
class AlignmentData:
    """Standardized representation of a primer alignment."""

    primer_id: str
    reference_id: str
    primer_start: int
    primer_end: int
    reference_start: int
    reference_end: int
    mismatches: int
    primer_length: int
    is_reverse: bool = False
    gaps: int = 0


def check_3prime_perfection(
    ref_sub: str,
    primer_sub: str,
    critical_3prime_region: int,
    is_reverse: bool = False,
    verbose: bool = False,
) -> bool:
    """Ensure no mismatches occur within the last ``critical_3prime_region`` bases of the primer's 3' end.

    Both ``ref_sub`` and ``primer_sub`` must be provided in the primer's 5'->3' orientation
    (for reverse-strand alignments, ``ref_sub`` is already reverse-complemented to match the
    primer's 5'->3' sequence). Accordingly, the primer's 3' end is always the trailing
    ``critical_3prime_region`` bases of both strings. Comparison is case-insensitive.
    """
    if len(ref_sub) != len(primer_sub):
        if verbose:
            logger.debug(
                f"3' perfection check failed (strand={'reverse' if is_reverse else 'forward'}): "
                f"length mismatch ({len(ref_sub)} vs {len(primer_sub)})"
            )
        return False

    if critical_3prime_region <= 0:
        return True

    ref_upper = ref_sub.upper()
    primer_upper = primer_sub.upper()
    length = len(ref_upper)
    start_idx = max(0, length - critical_3prime_region)

    for i in range(start_idx, length):
        if ref_upper[i] != primer_upper[i]:
            if verbose:
                logger.debug(
                    f"3' mismatch at primer position {i} (strand={'reverse' if is_reverse else 'forward'}): "
                    f"ref={ref_upper[i]} vs primer={primer_upper[i]}"
                )
            return False
    return True


def calculate_gc_content(sequence: str) -> float:
    """Calculate GC content of a DNA sequence as a percentage (0–100)."""
    if not sequence:
        return 0.0
    upper_seq = sequence.upper()
    gc_count = upper_seq.count("G") + upper_seq.count("C")
    return (gc_count / len(sequence)) * 100.0


def calculate_tm(sequence: str, **kwargs: Any) -> float:
    """Calculate DNA melting temperature (°C) using ``primer3-py`` (requires ``seqmatch[primers]``)."""
    primer3 = _import_primer3()
    try:
        params: Dict[str, Any] = {
            "mv_conc": 50.0,
            "dv_conc": 1.5,
            "dntp_conc": 0.2,
            "dna_conc": 50.0,
            "tm_method": "santalucia",
            "salt_corrections_method": "santalucia",
        }
        params.update(kwargs)
        return float(primer3.calc_tm(sequence, **params))
    except Exception as exc:
        logger.error(f"Error calculating Tm for sequence {sequence}: {exc}")
        return float("nan")


def calculate_end_stability(sequence: str, target_sequence: str, **kwargs: Any) -> float:
    """Calculate 3' end stability (ΔG, kcal/mol) using ``primer3-py`` (requires ``seqmatch[primers]``)."""
    primer3 = _import_primer3()
    if len(sequence) < 5:
        logger.warning(f"Sequence too short for end stability calculation: {sequence}")
        return float("nan")

    valid_bases = set("ATGCRYSWKMBDHVN")
    if not all(base.upper() in valid_bases for base in sequence):
        logger.warning(f"Sequence contains invalid bases for end stability calculation: {sequence}")
        return float("nan")

    try:
        params: Dict[str, Any] = {
            "mv_conc": 50.0,
            "dv_conc": 1.5,
            "dntp_conc": 0.2,
            "dna_conc": 50.0,
        }
        params.update(kwargs)
        result = primer3.calc_end_stability(sequence, target_sequence, **params)
        if hasattr(result, "dg"):
            return float(result.dg) / 1000.0
        logger.warning(f"End stability calculation returned unexpected result: {result}")
        return float("nan")
    except Exception as exc:
        logger.error(f"Error calculating end stability for sequence {sequence}: {exc}")
        return float("nan")


def _try_thermodynamics(aligned_primer_segment: str, ref_sub: str) -> Tuple[float, float]:
    """Compute (tm, end_stability) if ``primer3`` is installed, else ``(nan, nan)``."""
    try:
        tm = calculate_tm(aligned_primer_segment)
        end_stability = calculate_end_stability(sequence=aligned_primer_segment, target_sequence=ref_sub)
        return tm, end_stability
    except ImportError:
        logger.debug("primer3-py not installed; skipping Tm and end-stability calculation")
        return float("nan"), float("nan")


def filter_primer_alignments(
    alignment_data: List[AlignmentData],
    primer_map: Dict[str, str],
    reference_sequences: Dict[str, str],
    critical_3prime_region: int = 3,
    min_alignment_length: int = 15,
    min_identity_percent: float = 85.0,
) -> Tuple[List[PrimerBindingSite], Dict[str, int]]:
    """Filter primer alignments using PCR-relevant criteria."""
    results: List[PrimerBindingSite] = []
    filtered_hits = 0
    total_hits = 0

    for aln in alignment_data:
        total_hits += 1
        matches_aligned = aln.primer_end - aln.primer_start + 1

        if matches_aligned < min_alignment_length:
            filtered_hits += 1
            continue

        primer_seq = primer_map.get(aln.primer_id, "")
        if not primer_seq:
            filtered_hits += 1
            continue

        five_prime_extension = aln.primer_start
        # For both forward and reverse primers, alignment coordinates are in the primer's 5'->3'
        # orientation: 5' tails (primer_start > 0) are permitted, but the alignment must extend
        # all the way to the primer's 3' end (no unaligned 3' overhang).
        soft_clip_failed = five_prime_extension < 0 or (matches_aligned + five_prime_extension != aln.primer_length)

        if soft_clip_failed:
            filtered_hits += 1
            continue

        if aln.gaps > 0:
            filtered_hits += 1
            continue

        ref_seq = reference_sequences.get(aln.reference_id, "")
        ref_id = aln.reference_id
        if not ref_seq:
            if len(reference_sequences) == 1:
                ref_id, ref_seq = next(iter(reference_sequences.items()))
            else:
                filtered_hits += 1
                continue

        ref_start_0_based = max(0, min(aln.reference_start, aln.reference_end))
        ref_end_0_based = min(len(ref_seq), max(aln.reference_start, aln.reference_end) + 1)

        ref_sub = ref_seq[ref_start_0_based:ref_end_0_based]
        if aln.is_reverse:
            ref_sub = reverse_complement(ref_sub)

        if aln.is_reverse:
            aligned_primer_segment = primer_seq[-matches_aligned:]
        else:
            aligned_primer_segment = primer_seq[five_prime_extension:]

        if len(aligned_primer_segment) != len(ref_sub):
            min_len = min(len(aligned_primer_segment), len(ref_sub))
            if aln.is_reverse:
                aligned_primer_segment = aligned_primer_segment[:min_len]
                ref_sub = ref_sub[:min_len]
            else:
                aligned_primer_segment = aligned_primer_segment[-min_len:]
                ref_sub = ref_sub[-min_len:]

        has_perfect_3prime = check_3prime_perfection(
            ref_sub, aligned_primer_segment, critical_3prime_region, is_reverse=aln.is_reverse
        )
        if not has_perfect_3prime:
            filtered_hits += 1
            continue

        binding_identity = 100.0 - (aln.mismatches * 100.0 / matches_aligned if matches_aligned else 1.0)
        if binding_identity < min_identity_percent:
            filtered_hits += 1
            continue

        tm, end_stability = _try_thermodynamics(aligned_primer_segment, ref_sub)
        gc_content = calculate_gc_content(aligned_primer_segment)

        results.append(
            PrimerBindingSite(
                primer_id=aln.primer_id,
                primer_sequence=primer_seq,
                binding_sequence=aligned_primer_segment,
                reference_sequence_match=ref_sub,
                reference_id=ref_id,
                primer_start=aln.primer_start,
                primer_end=aln.primer_end,
                reference_start=ref_start_0_based,
                reference_end=ref_end_0_based - 1,
                mismatches=aln.mismatches,
                gaps=aln.gaps,
                identity_percent=binding_identity,
                five_prime_extension=five_prime_extension,
                has_perfect_3prime=has_perfect_3prime,
                is_reverse=aln.is_reverse,
                tm=tm,
                end_stability=end_stability,
                gc_content=gc_content,
            )
        )

    return results, {"total": total_hits, "filtered": filtered_hits}


def load_reference_fasta(fasta_path: Union[str, Path]) -> Dict[str, str]:
    """Load a FASTA file into a dictionary mapping sequence IDs to sequences."""
    sequences: Dict[str, str] = {}
    current_id: Optional[str] = None
    current_seq: List[str] = []

    with open(fasta_path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    sequences[current_id] = "".join(current_seq)
                current_id = line[1:].split()[0]
                current_seq = []
            else:
                current_seq.append(line)

    if current_id is not None:
        sequences[current_id] = "".join(current_seq)

    return sequences


def write_primers_to_fasta(
    primers: List[str],
    fasta_path: Union[str, Path],
    primer_ids: Optional[List[str]] = None,
) -> None:
    """Write primer sequences to a FASTA file."""
    with open(fasta_path, "w", encoding="utf-8") as fh:
        if primer_ids is not None and len(primer_ids) == len(primers):
            for primer_id, primer in zip(primer_ids, primers):
                fh.write(f">{primer_id}\n{primer}\n")
        else:
            for i, primer in enumerate(primers):
                fh.write(f">primer_{i + 1}\n{primer}\n")


def write_sequence_to_fasta(sequences: Dict[str, str], fasta_path: Union[str, Path]) -> None:
    """Write a dictionary of sequences to a FASTA file."""
    with open(fasta_path, "w", encoding="utf-8") as fh:
        for seq_id, sequence in sequences.items():
            fh.write(f">{seq_id}\n{sequence}\n")


def prepare_reference_fasta(
    reference: Union[str, Path, Dict[str, str], SeqRecord, List[SeqRecord]],
) -> Tuple[str, bool]:
    """Prepare a FASTA path from a path, sequence string, dict, or Biopython SeqRecord(s)."""
    if isinstance(reference, (str, Path)) and str(reference).endswith((".fa", ".fasta", ".fna")):
        return str(reference), False

    if isinstance(reference, str):
        with tempfile.NamedTemporaryFile(suffix=".fasta", delete=False) as tmp_fasta:
            temp_fasta_path = tmp_fasta.name
        write_sequence_to_fasta({"seq1": reference}, Path(temp_fasta_path))
        return temp_fasta_path, True

    if isinstance(reference, dict):
        with tempfile.NamedTemporaryFile(suffix=".fasta", delete=False) as tmp_fasta:
            temp_fasta_path = tmp_fasta.name
        write_sequence_to_fasta(reference, Path(temp_fasta_path))
        return temp_fasta_path, True

    if isinstance(reference, SeqRecord) or (
        isinstance(reference, list) and all(isinstance(item, SeqRecord) for item in reference)
    ):
        sequences: Dict[str, str] = {}
        if isinstance(reference, SeqRecord):
            seq_id = reference.id if reference.id else "seq1"
            sequences[seq_id] = str(reference.seq)
        else:
            for i, record in enumerate(reference):
                seq_id = record.id if record.id else f"seq{i + 1}"
                sequences[seq_id] = str(record.seq)

        with tempfile.NamedTemporaryFile(suffix=".fasta", delete=False) as tmp_fasta:
            temp_fasta_path = tmp_fasta.name
        write_sequence_to_fasta(sequences, Path(temp_fasta_path))
        return temp_fasta_path, True

    raise ValueError(
        "Unsupported reference type. Must be a path to a FASTA file, a sequence string, "
        "a dictionary of sequences, a Biopython SeqRecord, or a list of SeqRecords."
    )
