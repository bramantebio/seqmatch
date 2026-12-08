"""Core DNA sequence pattern matching engine."""

from __future__ import annotations

from collections import defaultdict
from enum import Enum
from typing import Callable, Dict, List, Optional, Tuple

from seqmatch.core.automaton import AutomatonLike, EnzymeMetadata, HybridAutomaton
from seqmatch.core.enum import SequenceTopology
from seqmatch.core.models import SequenceMatch
from seqmatch.utils.dna import is_palindromic, reverse_complement


class CountBy(str, Enum):
    """Grouping key for counting sequence matches."""

    NAME = "name"
    PATTERN = "pattern"


class SequenceMatcher:
    """Performs DNA sequence pattern matching on linear and circular sequences."""

    @staticmethod
    def _convert_forward_coordinates(start_idx: int, end_idx: int, seq_len: int) -> Tuple[int, int]:
        """Convert 0-based inclusive ``[start_idx, end_idx]`` in ``seq + seq`` to half-open coordinates.

        Matches ending exactly at ``seq_len`` preserve ``orig_end == seq_len`` rather than
        wrapping to ``0``, so only genuinely origin-spanning matches satisfy ``orig_end <= orig_start``.
        """
        orig_start = start_idx % seq_len
        pattern_len = end_idx - start_idx + 1
        raw_end = orig_start + pattern_len
        orig_end = raw_end if raw_end <= seq_len else raw_end - seq_len
        return orig_start, orig_end

    @staticmethod
    def _convert_reverse_coordinates(end_idx: int, start_idx: int, seq_len: int) -> Tuple[int, int]:
        """Convert 0-based inclusive ``[start_idx, end_idx]`` in ``RC(seq + seq)`` to forward half-open coordinates."""
        fwd_start = (2 * seq_len - 1 - end_idx) % seq_len
        pattern_len = end_idx - start_idx + 1
        raw_end = fwd_start + pattern_len
        fwd_end = raw_end if raw_end <= seq_len else raw_end - seq_len
        return fwd_start, fwd_end

    @staticmethod
    def _is_origin_spanning(start: int, end: int, pattern_len: int, seq_len: int) -> bool:
        """Return True if a match wraps across position 0 of a circular sequence."""
        return end <= start and pattern_len != seq_len

    @staticmethod
    def _should_skip_by_length(
        pattern_len: int,
        min_length: Optional[int],
        max_length: Optional[int],
    ) -> bool:
        """Return True if ``pattern_len`` falls outside ``[min_length, max_length]``."""
        if min_length is not None and pattern_len < min_length:
            return True
        if max_length is not None and pattern_len > max_length:
            return True
        return False

    @staticmethod
    def find_matches(
        sequence: str,
        automaton: AutomatonLike,
        topology: SequenceTopology,
        min_length: Optional[int] = None,
        max_length: Optional[int] = None,
    ) -> List[SequenceMatch]:
        """Find all pattern matches on both strands of a linear or circular DNA sequence.

        Args:
            sequence: DNA sequence to search (case-insensitive).
            automaton: Aho-Corasick or :class:`~seqmatch.core.automaton.HybridAutomaton` instance.
            topology: ``SequenceTopology.LINEAR`` or ``SequenceTopology.CIRCULAR``.
            min_length: Optional minimum pattern length.
            max_length: Optional maximum pattern length.

        Returns:
            List of :class:`~seqmatch.core.models.SequenceMatch` objects sorted by start position.

        Raises:
            ValueError: If ``topology`` is not a :class:`~seqmatch.core.enum.SequenceTopology`.
        """
        if not isinstance(topology, SequenceTopology):
            raise ValueError(f"Invalid topology. Must be one of: {', '.join(t.value for t in SequenceTopology)}")

        sequence = sequence.upper()
        seq_len = len(sequence)
        if seq_len == 0:
            return []

        is_circular = topology == SequenceTopology.CIRCULAR
        extended_sequence = sequence + sequence if is_circular else sequence
        enzyme_metadata: Optional[Dict[str, EnzymeMetadata]] = (
            automaton.enzyme_metadata if isinstance(automaton, HybridAutomaton) else None
        )

        matches_by_key: Dict[Tuple[str, int, int, int], List[str]] = {}

        def _record_match(pattern: str, start: int, end: int, strand: int, names: List[str]) -> None:
            key = (pattern, start, end, strand)
            existing = matches_by_key.get(key)
            if existing is None:
                matches_by_key[key] = list(names)
            else:
                for name in names:
                    if name not in existing:
                        existing.append(name)

        # FORWARD STRAND MATCHING
        for end_idx, (pattern, names) in automaton.iter(extended_sequence):
            pattern_len = len(pattern)
            if pattern_len > seq_len:
                continue
            if SequenceMatcher._should_skip_by_length(pattern_len, min_length, max_length):
                continue

            start_idx = end_idx - pattern_len + 1
            if is_circular:
                # Visit every starting index in [0, seq_len) exactly once.
                if start_idx >= seq_len:
                    continue
                orig_start, orig_end = SequenceMatcher._convert_forward_coordinates(start_idx, end_idx, seq_len)
                _record_match(pattern, orig_start, orig_end, 1, names)
            else:
                _record_match(pattern, start_idx, end_idx + 1, 1, names)

        # REVERSE STRAND MATCHING
        rc_sequence = reverse_complement(extended_sequence)
        for end_idx, (pattern, names) in automaton.iter(rc_sequence):
            pattern_len = len(pattern)
            if pattern_len > seq_len:
                continue
            if SequenceMatcher._should_skip_by_length(pattern_len, min_length, max_length):
                continue

            if enzyme_metadata is not None:
                # Filter out enzymes whose IUPAC recognition motif is palindromic:
                # every forward-strand match already covers both strands for palindromic motifs
                # (including degenerate palindromes like BglI GCCNNNNNGGC or AvaI CYCGRG).
                rc_names = [
                    name
                    for name in names
                    if not (
                        enzyme_metadata[name].is_palindromic if name in enzyme_metadata else is_palindromic(pattern)
                    )
                ]
                if not rc_names:
                    continue
            else:
                if is_palindromic(pattern):
                    continue
                rc_names = list(names)

            start_idx = end_idx - pattern_len + 1
            if is_circular:
                # Map inclusive [start_idx, end_idx] in RC(S + S) to forward start in S + S.
                # Require 0 <= fwd_start < seq_len to visit every circular position exactly once.
                fwd_start_unwrapped = 2 * seq_len - 1 - end_idx
                if fwd_start_unwrapped < 0 or fwd_start_unwrapped >= seq_len:
                    continue
                rc_start, rc_end = SequenceMatcher._convert_reverse_coordinates(end_idx, start_idx, seq_len)
                _record_match(pattern, rc_start, rc_end, -1, rc_names)
            else:
                rc_start = seq_len - (end_idx + 1)
                rc_end = seq_len - start_idx
                _record_match(pattern, rc_start, rc_end, -1, rc_names)

        matches = [
            SequenceMatch(pattern=pattern, start=start, end=end, strand=strand, names=names)
            for (pattern, start, end, strand), names in matches_by_key.items()
        ]
        matches.sort(key=lambda m: (m.start, m.end, -m.strand, m.pattern))
        return matches

    @staticmethod
    def count_matches(
        matches: List[SequenceMatch],
        by: CountBy = CountBy.NAME,
    ) -> Dict[str, int]:
        """Count occurrences of patterns or names across matches."""
        count_dict: Dict[str, int] = defaultdict(int)
        if by == CountBy.NAME:
            for match in matches:
                for name in match.names:
                    count_dict[name] += 1
        else:
            for match in matches:
                count_dict[match.pattern] += 1

        return dict(count_dict)

    @staticmethod
    def group_by_count(
        matches: List[SequenceMatch],
        by: CountBy = CountBy.NAME,
    ) -> Dict[int, List[str]]:
        """Group patterns or names by occurrence count (sorted descending by count, alphabetically within each group)."""
        counts = SequenceMatcher.count_matches(matches, by=by)

        grouped: Dict[int, List[str]] = {}
        for item, count in counts.items():
            grouped.setdefault(count, []).append(item)

        return {count: sorted(items) for count, items in sorted(grouped.items(), reverse=True)}

    @staticmethod
    def group_matches_by_name(
        matches: List[SequenceMatch],
    ) -> Dict[str, List[SequenceMatch]]:
        """Group matches by feature name."""
        grouped: Dict[str, List[SequenceMatch]] = defaultdict(list)
        for match in matches:
            for name in match.names:
                grouped[name].append(match)
        return dict(grouped)

    @staticmethod
    def categorize_matches(
        matches: List[SequenceMatch],
        categorize_fn: Callable[[SequenceMatch], str],
    ) -> Dict[str, List[SequenceMatch]]:
        """Categorize matches using a custom categorization callable."""
        categorized: Dict[str, List[SequenceMatch]] = defaultdict(list)
        for match in matches:
            category = categorize_fn(match)
            categorized[category].append(match)
        return dict(categorized)
