"""Core pattern matching components for seqmatch."""

from seqmatch.core.api import count_matches, find_patterns, group_by_count
from seqmatch.core.automaton import AutomatonManager, EnzymeMetadata, HybridAutomaton
from seqmatch.core.enum import SequenceTopology
from seqmatch.core.exceptions import (
    AutomatonError,
    PrimerBindingError,
    RestrictionSiteError,
    SeqMatchError,
)
from seqmatch.core.models import SequenceMatch

__all__ = [
    "find_patterns",
    "count_matches",
    "group_by_count",
    "AutomatonManager",
    "EnzymeMetadata",
    "HybridAutomaton",
    "SequenceMatch",
    "SequenceTopology",
    "SeqMatchError",
    "AutomatonError",
    "PrimerBindingError",
    "RestrictionSiteError",
]
