"""High-level core pattern matching API functions."""

from __future__ import annotations

from typing import Dict, List, Optional, Set, Union

from seqmatch.config import get_standard_automaton_path
from seqmatch.core.automaton import AutomatonManager
from seqmatch.core.enum import SequenceTopology
from seqmatch.core.models import SequenceMatch
from seqmatch.core.search import CountBy, SequenceMatcher


def find_patterns(
    sequence: str,
    automaton_name: str = "rebase_commercial_expanded",
    topology: str = "linear",
    min_length: Optional[int] = None,
    max_length: Optional[int] = None,
    *,
    patterns: Optional[Union[List[str], Set[str]]] = None,
    names: Optional[Union[List[str], Set[str]]] = None,
) -> List[SequenceMatch]:
    """Find pattern matches in a DNA sequence using a named automaton.

    For restriction enzyme analysis, prefer :func:`seqmatch.find_restriction_sites`.

    Args:
        sequence: DNA sequence to search.
        automaton_name: Name of the automaton to load (default: ``"rebase_commercial_expanded"``).
        topology: Sequence topology (``"linear"`` or ``"circular"``).
        min_length: Optional minimum pattern length.
        max_length: Optional maximum pattern length.
        patterns: Optional subset of pattern sequences to keep.
        names: Optional subset of feature/enzyme names to keep.

    Returns:
        List of :class:`~seqmatch.core.models.SequenceMatch` objects.

    Raises:
        FileNotFoundError: If the automaton file does not exist.
        ValueError: If ``topology`` is invalid.
    """
    pattern_set = {p.upper() for p in patterns} if patterns is not None else None
    name_set = set(names) if names is not None else None

    try:
        topology_enum = SequenceTopology(topology.lower())
    except ValueError as exc:
        raise ValueError(f"Invalid topology. Must be one of: {', '.join(t.value for t in SequenceTopology)}") from exc

    automaton_path = get_standard_automaton_path(automaton_name)
    if not automaton_path.exists():
        raise FileNotFoundError(f"Automaton file not found: {automaton_path}")

    automaton = AutomatonManager.load_automaton(automaton_path)

    matches = SequenceMatcher.find_matches(
        sequence=sequence,
        automaton=automaton,
        topology=topology_enum,
        min_length=min_length,
        max_length=max_length,
    )

    if pattern_set is not None or name_set is not None:
        filtered_matches: List[SequenceMatch] = []
        for match in matches:
            if pattern_set is not None and match.pattern.upper() not in pattern_set:
                continue
            if name_set is not None:
                kept_names = [name for name in match.names if name in name_set]
                if not kept_names:
                    continue
                if len(kept_names) != len(match.names):
                    match = SequenceMatch(
                        pattern=match.pattern,
                        start=match.start,
                        end=match.end,
                        strand=match.strand,
                        names=kept_names,
                    )
            filtered_matches.append(match)
        matches = filtered_matches

    return matches


def count_matches(matches: List[SequenceMatch], by: Union[str, CountBy] = "name") -> Dict[str, int]:
    """Count occurrences of patterns or names in matches."""
    try:
        count_by = by if isinstance(by, CountBy) else CountBy(by)
    except ValueError as exc:
        raise ValueError("'by' must be either 'name' or 'pattern'") from exc

    return SequenceMatcher.count_matches(matches, by=count_by)


def group_by_count(matches: List[SequenceMatch], by: Union[str, CountBy] = "name") -> Dict[int, List[str]]:
    """Group patterns or names by occurrence count (descending by count)."""
    try:
        count_by = by if isinstance(by, CountBy) else CountBy(by)
    except ValueError as exc:
        raise ValueError("'by' must be either 'name' or 'pattern'") from exc

    return SequenceMatcher.group_by_count(matches, by=count_by)
