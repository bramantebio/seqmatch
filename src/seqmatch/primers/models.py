"""Primer binding analysis models."""

from __future__ import annotations

from typing import Optional, Tuple

from pydantic import BaseModel, ConfigDict, Field, computed_field


class PrimerBindingSite(BaseModel):
    """Represents a primer binding site in a reference sequence."""

    primer_id: str = Field(description="Identifier for the primer (e.g., 'primer_1')")
    primer_sequence: str = Field(description="The complete sequence of the primer")
    binding_sequence: str = Field(description="The actual binding portion of the primer (excluding extensions)")
    reference_sequence_match: str = Field(description="The matching sequence in the reference")
    reference_id: Optional[str] = Field(None, description="ID of the reference sequence")

    primer_start: int = Field(0, description="Start position in primer (0-based, inclusive)")
    primer_end: int = Field(0, description="End position in primer (0-based, inclusive)")
    reference_start: int = Field(0, description="Start position in reference (0-based)")
    reference_end: int = Field(0, description="End position in reference (0-based)")

    mismatches: int = Field(0, description="Number of mismatches between primer and reference")
    gaps: int = Field(0, description="Number of gaps in the alignment")
    identity_percent: float = Field(100.0, description="Percentage of identical matches")

    five_prime_extension: int = Field(0, description="Number of bases at the 5' end not binding to reference")
    has_perfect_3prime: bool = Field(True, description="Whether the 3' end has perfect complementarity")

    is_reverse: bool = Field(False, description="Whether the primer binds to the reverse strand")

    tm: float = Field(0.0, description="Melting temperature of the binding sequence (°C)")
    end_stability: float = Field(0.0, description="3' end stability (ΔG) in kcal/mol")
    gc_content: float = Field(0.0, description="Percentage of G and C bases in the binding sequence")

    model_config = ConfigDict(frozen=True)

    @computed_field  # type: ignore[prop-decorator]
    @property
    def primer_length(self) -> int:
        """Total length of the primer."""
        return len(self.primer_sequence)

    @computed_field  # type: ignore[prop-decorator]
    @property
    def binding_length(self) -> int:
        """Length of the binding region."""
        return self.primer_end - self.primer_start + 1

    @computed_field  # type: ignore[prop-decorator]
    @property
    def match_position(self) -> int:
        """Alias for ``reference_start`` (0-based)."""
        return self.reference_start

    @computed_field  # type: ignore[prop-decorator]
    @property
    def match_position_1_based(self) -> int:
        """Reference start position in 1-based coordinates."""
        return self.reference_start + 1

    @computed_field  # type: ignore[prop-decorator]
    @property
    def strand(self) -> int:
        """Return ``1`` for forward strand, ``-1`` for reverse strand."""
        return -1 if self.is_reverse else 1

    @computed_field  # type: ignore[prop-decorator]
    @property
    def location(self) -> Tuple[int, int]:
        """Return ``(reference_start, reference_end)``."""
        return (self.reference_start, self.reference_end)


class PrimerPair(BaseModel):
    """Represents a pair of forward and reverse primers for PCR."""

    forward_primer: PrimerBindingSite = Field(description="The forward primer binding site")
    reverse_primer: PrimerBindingSite = Field(description="The reverse primer binding site")
    product_size: int = Field(description="Size of the PCR product in base pairs")
    reference_id: str = Field(description="ID of the reference sequence")

    model_config = ConfigDict(frozen=True)

    @computed_field  # type: ignore[prop-decorator]
    @property
    def product_range(self) -> Tuple[int, int]:
        """Return the reference span covered by the PCR product."""
        start = min(self.forward_primer.reference_start, self.reverse_primer.reference_start)
        end = max(self.forward_primer.reference_end, self.reverse_primer.reference_end)
        return (start, end)
