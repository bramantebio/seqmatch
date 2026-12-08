"""Data models for restriction enzyme sites."""

from __future__ import annotations

from typing import List, Optional, Tuple

from pydantic import BaseModel, ConfigDict, Field, computed_field

from seqmatch.core.models import SequenceMatch


class RestrictionSite(BaseModel):
    """Represents a restriction enzyme recognition and cleavage site."""

    model_config = ConfigDict(
        frozen=True,
        validate_default=True,
        extra="forbid",
        str_strip_whitespace=True,
    )

    enzyme_name: str = Field(description="Name of the restriction enzyme")
    recognition_sequence: str = Field(description="Matched recognition sequence")
    start: int = Field(description="0-based, inclusive start position of the recognition site")
    end: int = Field(description="0-based, exclusive end position of the recognition site")
    strand: int = Field(description="1 for forward strand, -1 for reverse strand")
    cut_positions: Tuple[int, ...] = Field(
        default=(),
        description="1-based top-strand (Watson) cleavage positions matching REBASE / Bio.Restriction",
    )
    recognition_motif: Optional[str] = Field(
        default=None,
        description="IUPAC recognition motif of the enzyme (defaults to recognition_sequence when omitted)",
    )

    @property
    def is_palindromic(self) -> bool:
        """Return True if the enzyme's IUPAC recognition motif (or matched sequence if unset) is palindromic."""
        from seqmatch.utils.dna import is_palindromic

        return is_palindromic(self.recognition_motif or self.recognition_sequence)

    @computed_field  # type: ignore[prop-decorator]
    @property
    def location(self) -> Tuple[int, int]:
        """Return the recognition site span as ``(start, end)``."""
        return (self.start, self.end)

    @computed_field  # type: ignore[prop-decorator]
    @property
    def position_strand_key(self) -> Tuple[int, int, int]:
        """Return ``(start, end, strand)`` key."""
        return (self.start, self.end, self.strand)

    @computed_field  # type: ignore[prop-decorator]
    @property
    def full_identity_key(self) -> Tuple[str, str, int, int, int]:
        """Return ``(enzyme_name, recognition_sequence, start, end, strand)`` key."""
        return (self.enzyme_name, self.recognition_sequence, self.start, self.end, self.strand)

    def __hash__(self) -> int:
        """Hash by enzyme, recognition sequence, and position (ignoring strand)."""
        return hash((self.enzyme_name, self.recognition_sequence, self.start, self.end))

    def __eq__(self, other: object) -> bool:
        """Compare equality by enzyme, recognition sequence, and position (ignoring strand)."""
        if not isinstance(other, RestrictionSite):
            return NotImplemented
        return (
            self.enzyme_name == other.enzyme_name
            and self.recognition_sequence == other.recognition_sequence
            and self.start == other.start
            and self.end == other.end
        )

    @classmethod
    def from_sequence_match(
        cls,
        match: SequenceMatch,
        enzyme_name: str,
        cut_positions: Tuple[int, ...] = (),
        recognition_motif: Optional[str] = None,
    ) -> "RestrictionSite":
        """Create a :class:`RestrictionSite` from a :class:`~seqmatch.core.models.SequenceMatch`."""
        return cls(
            enzyme_name=enzyme_name,
            recognition_sequence=match.pattern,
            start=match.start,
            end=match.end,
            strand=match.strand,
            cut_positions=cut_positions,
            recognition_motif=recognition_motif,
        )

    @classmethod
    def from_sequence_matches(cls, sequence_matches: List[SequenceMatch]) -> List["RestrictionSite"]:
        """Convert a list of :class:`~seqmatch.core.models.SequenceMatch` objects to unique sites."""
        seen: set[RestrictionSite] = set()
        result: List[RestrictionSite] = []

        for match in sequence_matches:
            for enzyme_name in match.names:
                site = cls(
                    enzyme_name=enzyme_name,
                    recognition_sequence=match.pattern,
                    start=match.start,
                    end=match.end,
                    strand=match.strand,
                )
                if site not in seen:
                    seen.add(site)
                    result.append(site)

        return result
