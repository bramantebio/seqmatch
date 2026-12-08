"""DNA sequence utilities with full IUPAC ambiguity code support."""

from __future__ import annotations

import itertools

#: Standard IUPAC nucleotide ambiguity code expansions.
IUPAC_BASES: dict[str, str] = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "R": "AG",
    "Y": "CT",
    "S": "GC",
    "W": "AT",
    "K": "GT",
    "M": "AC",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
    "N": "ACGT",
}

# Full IUPAC complementation table (uppercase; reverse_complement normalizes to uppercase).
_TRANSLATION_TABLE = str.maketrans("ATCGRYSWKMBDHVN", "TAGCYRSWMKVHDBN")


def reverse_complement(seq: str) -> str:
    """Return the uppercase reverse complement of a DNA sequence (supporting IUPAC codes)."""
    return seq.upper().translate(_TRANSLATION_TABLE)[::-1]


def is_palindromic(seq: str) -> bool:
    """Return True if ``seq`` equals its IUPAC reverse complement."""
    upper = seq.upper()
    return upper == reverse_complement(upper)


def iupac_expansion_size(pattern: str) -> int:
    """Return the number of concrete A/C/G/T strings represented by an IUPAC pattern."""
    total = 1
    for base in pattern.upper():
        bases = IUPAC_BASES.get(base)
        if bases is None:
            raise ValueError(f"Unsupported IUPAC nucleotide base: {base!r}")
        total *= len(bases)
    return total


def expand_iupac(pattern: str) -> list[str]:
    """Expand an IUPAC DNA pattern into all concrete A/C/G/T strings."""
    upper = pattern.upper()
    choices: list[str] = []
    for base in upper:
        bases = IUPAC_BASES.get(base)
        if bases is None:
            raise ValueError(f"Unsupported IUPAC nucleotide base: {base!r}")
        choices.append(bases)
    return ["".join(combo) for combo in itertools.product(*choices)]
