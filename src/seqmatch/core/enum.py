"""Common enum types used across seqmatch."""

from enum import Enum


class SequenceTopology(str, Enum):
    """Enum representing DNA sequence topology types."""

    LINEAR = "linear"
    CIRCULAR = "circular"

    @property
    def is_linear(self) -> bool:
        """Check if the sequence topology is linear."""
        return self == SequenceTopology.LINEAR
