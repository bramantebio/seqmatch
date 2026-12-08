"""Core data models for sequence pattern matching."""

from __future__ import annotations

from typing import List, Tuple

from pydantic import BaseModel, ConfigDict, Field, computed_field


class SequenceMatch(BaseModel):
    """Represents a match of a pattern in a DNA sequence."""

    model_config = ConfigDict(
        frozen=True,
        validate_default=True,
        extra="forbid",
        str_strip_whitespace=True,
    )

    pattern: str = Field(description="The matched pattern sequence")
    start: int = Field(description="0-based inclusive start position")
    end: int = Field(description="0-based exclusive end position")
    strand: int = Field(description="1 for forward, -1 for reverse")
    names: List[str] = Field(default_factory=list, description="Names associated with this pattern")

    @computed_field  # type: ignore[prop-decorator]
    @property
    def location(self) -> Tuple[int, int]:
        """Return the location of this match as a tuple of (start, end)."""
        return (self.start, self.end)

    def __hash__(self) -> int:
        """Hash based on pattern, position, and strand."""
        return hash((self.pattern, self.start, self.end, self.strand))

    def __eq__(self, other: object) -> bool:
        """Two matches are equal if they share pattern, start, end, and strand."""
        if not isinstance(other, SequenceMatch):
            return NotImplemented
        return (
            self.pattern == other.pattern
            and self.start == other.start
            and self.end == other.end
            and self.strand == other.strand
        )
