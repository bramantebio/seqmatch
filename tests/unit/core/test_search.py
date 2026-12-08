"""
Tests for the sequence matching functionality.
"""

import pytest

from seqmatch.core.enum import SequenceTopology
from seqmatch.core.models import SequenceMatch
from seqmatch.core.search import CountBy, SequenceMatcher
from seqmatch.utils.dna import reverse_complement


@pytest.mark.unit
class TestSequenceMatcher:
    def test_find_matches_linear(self, test_automaton, sample_dna_sequence):
        """Test basic pattern matching in linear sequences."""
        # Use static method instead of creating instance
        matches = SequenceMatcher.find_matches(
            sequence=sample_dna_sequence, automaton=test_automaton, topology=SequenceTopology.LINEAR
        )

        # Verify we got some matches
        assert len(matches) > 0

        # Verify match format - should be a SequenceMatch object
        for match in matches:
            assert isinstance(match, SequenceMatch)
            assert isinstance(match.pattern, str)
            assert isinstance(match.start, int)
            assert isinstance(match.end, int)
            assert isinstance(match.strand, int)
            assert isinstance(match.names, list)

            # Verify pattern is present at the expected position in the sequence
            # For forward strand (strand = 1)
            if match.strand == 1:
                assert sample_dna_sequence[match.start : match.end] == match.pattern

    def test_find_matches_circular(self, test_automaton, test_patterns):
        """Test pattern matching in circular sequences with exact match counting."""
        # Use a very controlled sequence with a known pattern that spans the origin
        # We'll use "ATGC" which should be in test_patterns
        circular_dna_sequence = (
            "TGCATGCGTACGTCGAA"  # "ATGC" spans the end and beginning (A from end, TGC from beginning)
        )
        #                        01234567890123456    # positions for reference

        # Expected matches in LINEAR mode (documented for clarity)
        expected_linear_matches = [
            # Pattern, start, end, strand - these should be exact
            ("ATGC", 1, 5, -1),  # Reverse strand "ATGC" at position 1-5 (GCAT reverse complement = ATGC)
            ("ATGC", 3, 7, 1),  # Forward strand "ATGC" at position 3-7
        ]

        # Expected matches in CIRCULAR mode - exactly ONE more than linear
        expected_circular_matches = expected_linear_matches + [
            # Pattern, start, end, strand
            ("ATGC", 16, 3, 1),  # Origin-spanning "ATGC" (A from position 16, TGC from positions 0-3)
        ]

        # First test as linear
        linear_matches = SequenceMatcher.find_matches(
            sequence=circular_dna_sequence, automaton=test_automaton, topology=SequenceTopology.LINEAR
        )

        # Then test as circular
        circular_matches = SequenceMatcher.find_matches(
            sequence=circular_dna_sequence, automaton=test_automaton, topology=SequenceTopology.CIRCULAR
        )

        # Verify we found EXACTLY the expected number of matches in each mode
        expected_linear_count = len([x for x in expected_linear_matches if x[0] in test_patterns])
        expected_circular_count = len([x for x in expected_circular_matches if x[0] in test_patterns])

        assert len(linear_matches) == expected_linear_count, (
            f"Expected {expected_linear_count} linear matches, got {len(linear_matches)}: {linear_matches}"
        )
        assert len(circular_matches) == expected_circular_count, (
            f"Expected {expected_circular_count} circular matches, got {len(circular_matches)}: {circular_matches}"
        )

        # Verify each expected match exists in the results
        for pattern, start, end, strand in expected_linear_matches:
            if pattern not in test_patterns:
                continue

            found = False
            for match in linear_matches:
                if match.pattern == pattern and match.start == start and match.end == end and match.strand == strand:
                    found = True
                    break
            assert found, f"Expected linear match not found: {pattern} at {start}-{end} on strand {strand}"

        # Verify circular matches (including origin-spanning)
        for pattern, start, end, strand in expected_circular_matches:
            if pattern not in test_patterns:
                continue

            found = False
            for match in circular_matches:
                if match.pattern == pattern and match.start == start and match.end == end and match.strand == strand:
                    found = True
                    break
            assert found, f"Expected circular match not found: {pattern} at {start}-{end} on strand {strand}"

        # Verify no unexpected matches exist
        for match in circular_matches:
            match_info = (match.pattern, match.start, match.end, match.strand)
            is_expected = False
            for expected in expected_circular_matches:
                if expected[0] == match.pattern and match_info == expected:
                    is_expected = True
                    break
            assert is_expected, f"Unexpected match found in circular mode: {match_info}"

        # Verify all matches have valid coordinates (no negative positions)
        for match in circular_matches:
            assert match.start >= 0, f"Invalid negative start position found: {match}"

        # For origin-spanning match, verify the sequence is correct
        for match in circular_matches:
            if match.start > match.end:  # Origin-spanning match
                origin_seq = circular_dna_sequence[match.start :] + circular_dna_sequence[: match.end]
                assert origin_seq == match.pattern, (
                    f"Origin-spanning sequence incorrect: got {origin_seq}, expected {match.pattern}"
                )

    def test_find_matches_circular_partial_spanning(self, test_automaton, test_patterns):
        """Test pattern matching in circular sequences with patterns that partially span the origin."""
        # Create a circular sequence where a pattern starts at the end and continues at the beginning
        # Use "GATC" which is in test_patterns
        circular_dna_sequence = "TCACGTACGTCGAAGA"  # "GA" at the end + "TC" at the beginning

        # Test as circular
        circular_matches = SequenceMatcher.find_matches(
            sequence=circular_dna_sequence, automaton=test_automaton, topology=SequenceTopology.CIRCULAR
        )

        # Verify circular matches include patterns that span the origin
        has_partial_spanning = False
        for match in circular_matches:
            # For patterns that start in original sequence but end in duplicated region,
            # end will be less than start (indicating wrapping)
            if match.start > match.end and match.pattern == "GATC":
                has_partial_spanning = True
                # Verify the positions
                assert match.start == 14  # Position of "GA" at the end
                assert match.end == 2  # Position after "TC" at the beginning
                break

        # We should definitely have a match spanning the origin
        assert has_partial_spanning, "Failed to find pattern that partially spans the origin"

    def test_count_by_pattern(self, test_automaton, sample_dna_sequence):
        """Test counting matches by pattern."""
        matches = SequenceMatcher.find_matches(
            sequence=sample_dna_sequence, automaton=test_automaton, topology=SequenceTopology.LINEAR
        )

        # Count by pattern
        counts = SequenceMatcher.count_matches(matches, by=CountBy.PATTERN)

        # Verify counts
        assert isinstance(counts, dict)

        # Manually count each pattern
        manual_counts = {}
        for match in matches:
            manual_counts[match.pattern] = manual_counts.get(match.pattern, 0) + 1

        assert counts == manual_counts

    def test_count_by_name(self, test_automaton, sample_dna_sequence):
        """Test counting matches by name."""
        matches = SequenceMatcher.find_matches(
            sequence=sample_dna_sequence, automaton=test_automaton, topology=SequenceTopology.LINEAR
        )

        # Count by name
        counts = SequenceMatcher.count_matches(matches, by=CountBy.NAME)

        # Verify counts
        assert isinstance(counts, dict)

        # Manually count each name
        manual_counts = {}
        for match in matches:
            for name in match.names:
                manual_counts[name] = manual_counts.get(name, 0) + 1

        assert counts == manual_counts

    def test_filter_by_length(self, test_automaton, sample_dna_sequence):
        """Test filtering matches via SequenceMatcher.find_matches min_length and max_length."""
        all_matches = SequenceMatcher.find_matches(
            sequence=sample_dna_sequence, automaton=test_automaton, topology=SequenceTopology.LINEAR
        )
        assert len(all_matches) > 0

        min_length = 6
        min_filtered = SequenceMatcher.find_matches(
            sequence=sample_dna_sequence,
            automaton=test_automaton,
            topology=SequenceTopology.LINEAR,
            min_length=min_length,
        )
        expected_min = [m for m in all_matches if len(m.pattern) >= min_length]
        assert len(min_filtered) > 0
        assert min_filtered == expected_min
        assert all(len(m.pattern) >= min_length for m in min_filtered)

        max_length = 4
        max_filtered = SequenceMatcher.find_matches(
            sequence=sample_dna_sequence,
            automaton=test_automaton,
            topology=SequenceTopology.LINEAR,
            max_length=max_length,
        )
        expected_max = [m for m in all_matches if len(m.pattern) <= max_length]
        assert len(max_filtered) > 0
        assert max_filtered == expected_max
        assert all(len(m.pattern) <= max_length for m in max_filtered)

        range_filtered = SequenceMatcher.find_matches(
            sequence=sample_dna_sequence,
            automaton=test_automaton,
            topology=SequenceTopology.LINEAR,
            min_length=4,
            max_length=6,
        )
        assert range_filtered == [m for m in all_matches if 4 <= len(m.pattern) <= 6]

    def test_empty_sequence(self, test_automaton):
        """Test behavior with an empty sequence."""
        # Should return empty results, not error
        matches = SequenceMatcher.find_matches(sequence="", automaton=test_automaton, topology=SequenceTopology.LINEAR)
        assert matches == []

        # Also test with circular topology
        matches = SequenceMatcher.find_matches(
            sequence="", automaton=test_automaton, topology=SequenceTopology.CIRCULAR
        )
        assert matches == []

    def test_sequence_shorter_than_patterns(self, test_automaton):
        """Test with sequence shorter than any recognition pattern."""
        # Create a sequence shorter than any pattern
        short_sequence = "AT"  # Assuming all patterns are at least 3bp

        matches = SequenceMatcher.find_matches(
            sequence=short_sequence, automaton=test_automaton, topology=SequenceTopology.LINEAR
        )
        assert matches == []

        # Also test with circular topology
        matches = SequenceMatcher.find_matches(
            sequence=short_sequence, automaton=test_automaton, topology=SequenceTopology.CIRCULAR
        )
        assert matches == []

    def test_invalid_topology(self, test_automaton):
        """Test error handling for invalid topology."""
        # The search function should raise ValueError for invalid topology
        with pytest.raises(ValueError, match="Invalid topology"):
            SequenceMatcher.find_matches(sequence="ATGC", automaton=test_automaton, topology="invalid_topology")

    def test_multiple_overlapping_patterns(self, test_automaton):
        """Test finding overlapping patterns in a sequence."""
        # "GATCG" contains overlapping "GATC" [0:4] and "ATCG" [1:5], both in test_patterns
        sequence_with_overlapping = "GATCG"

        matches = SequenceMatcher.find_matches(
            sequence=sequence_with_overlapping, automaton=test_automaton, topology=SequenceTopology.LINEAR
        )

        positions = [(match.start, match.end) for match in matches]
        overlapping_found = any(
            (start1 <= start2 < end1) or (start1 < end2 <= end1) or (start2 <= start1 < end2)
            for i, (start1, end1) in enumerate(positions)
            for start2, end2 in positions[i + 1 :]
        )
        assert overlapping_found, f"Expected overlapping matches in {sequence_with_overlapping}, got {matches}"

    def test_palindromic_sites_on_both_strands(self, test_automaton):
        """Test that palindromic sites are only reported once."""
        # Create a sequence with a palindromic pattern (like GAATTC)
        # We'll use a known palindromic site if available in test_patterns
        palindromic_sequence = "GAATTCGAATTC"  # EcoRI site, palindromic

        matches = SequenceMatcher.find_matches(
            sequence=palindromic_sequence, automaton=test_automaton, topology=SequenceTopology.LINEAR
        )

        # For any palindromic matches found, check strand direction
        palindromic_sites = []
        for match in matches:
            if len(match.pattern) >= 4:  # Only consider patterns of sufficient length
                # Check if pattern is palindromic
                rc = reverse_complement(match.pattern)
                if match.pattern == rc:
                    palindromic_sites.append((match.pattern, match.start, match.strand))

        # For palindromic sites, they should only be reported on one strand
        # Group by position to check
        positions = {}
        for pattern, start, strand in palindromic_sites:
            if start not in positions:
                positions[start] = []
            positions[start].append(strand)

        # Each position should only have one strand direction
        for pos, strands in positions.items():
            assert len(set(strands)) == 1, f"Palindromic site at position {pos} reported on both strands"

    def test_very_short_circular_sequence(self, test_automaton):
        """Test with circular sequence shorter than some recognition sites."""
        # Create a short circular sequence
        short_circular = "ATGC"  # Very short circular sequence

        # There might not be any matches depending on test_automaton
        matches = SequenceMatcher.find_matches(
            sequence=short_circular, automaton=test_automaton, topology=SequenceTopology.CIRCULAR
        )

        # The function should handle this case without errors
        # If there are matches, verify they make sense in the context of a short circular sequence
        for match in matches:
            assert len(match.pattern) <= len(short_circular) * 2, "Pattern longer than twice the sequence length"

            # If start > end, it's a wrapping match spanning the origin
            if match.start > match.end:
                # For a short circular sequence, the total span should not exceed sequence length
                span = (len(short_circular) - match.start) + match.end
                assert span <= len(short_circular), "Wrapping match spans more than sequence length"

    def test_case_sensitivity(self, test_automaton):
        """Test that sequence matching is case-insensitive."""
        # Create two sequences, one uppercase and one lowercase
        upper_sequence = "GATCATGC"
        lower_sequence = "gatcatgc"

        upper_matches = SequenceMatcher.find_matches(
            sequence=upper_sequence, automaton=test_automaton, topology=SequenceTopology.LINEAR
        )

        lower_matches = SequenceMatcher.find_matches(
            sequence=lower_sequence, automaton=test_automaton, topology=SequenceTopology.LINEAR
        )

        # The matches should be the same (ignore pattern case when comparing)
        upper_match_data = [(m.pattern.upper(), m.start, m.end, m.strand, m.names) for m in upper_matches]
        lower_match_data = [(m.pattern.upper(), m.start, m.end, m.strand, m.names) for m in lower_matches]

        assert upper_match_data == lower_match_data, "Case sensitivity affects matching results"

    def test_multiple_patterns_spanning_origin(self, test_automaton):
        """Test when multiple distinct patterns span the origin in a circular sequence."""
        # "ATCCAAAAGG" wraps across origin to form both "GGATCC" [8:4] and "GATC" [9:3]
        circular_sequence = "ATCCAAAAGG"

        matches = SequenceMatcher.find_matches(
            sequence=circular_sequence, automaton=test_automaton, topology=SequenceTopology.CIRCULAR
        )

        spanning_patterns = [match for match in matches if match.start > match.end]
        spanning_coords = {(m.pattern, m.start, m.end, m.strand) for m in spanning_patterns}
        assert ("GGATCC", 8, 4, 1) in spanning_coords
        assert ("GATC", 9, 3, 1) in spanning_coords

        for match in spanning_patterns:
            wrapped = circular_sequence[match.start :] + circular_sequence[: match.end]
            if match.strand == 1:
                assert wrapped == match.pattern
            else:
                assert reverse_complement(wrapped) == match.pattern

    def test_exact_pattern_locations(self, test_automaton, test_patterns):
        """Test that patterns are found at exactly the expected locations with complete verification."""
        test_sequence = "ATGCGATCATCGTACG"
        #                "0123456789012345"

        expected_matches = [
            # (pattern, start, end, strand)
            ("ATGC", 0, 4, 1),  # Forward strand match at the beginning
            ("GATC", 4, 8, 1),  # Forward strand match in middle
            ("ATCG", 8, 12, 1),  # Forward strand match in middle
            ("TACG", 12, 16, 1),  # Forward strand match at the end
            ("ATCG", 3, 7, -1),  # Reverse strand match (RC of CGAT = ATCG)
        ]

        # Run the pattern matching
        matches = SequenceMatcher.find_matches(
            sequence=test_sequence, automaton=test_automaton, topology=SequenceTopology.LINEAR
        )

        # 1. Verify every expected match was found
        for pattern, start, end, strand in expected_matches:
            # Skip patterns not in our test_patterns
            if pattern not in test_patterns:
                continue

            found = False
            for match in matches:
                if match.pattern == pattern and match.start == start and match.end == end and match.strand == strand:
                    found = True
                    # Also verify the match has the correct names
                    assert match.names == test_patterns[pattern], f"Names don't match for {pattern}"
                    break
            assert found, f"Expected match not found: {pattern} at position {start}-{end} on strand {strand}"

        # 2. Verify no unexpected matches were found
        for match in matches:
            match_info = (match.pattern, match.start, match.end, match.strand)
            found = False
            for expected in expected_matches:
                if match_info == expected:
                    found = True
                    break
            assert found, f"Unexpected match found: {match_info}"

        # 3. Verify the sequences actually contain what we expect
        for pattern, start, end, strand in expected_matches:
            if pattern not in test_patterns:
                continue

            if strand == 1:  # Forward strand
                assert test_sequence[start:end] == pattern, f"Pattern {pattern} isn't at position {start}-{end}"
            else:  # Reverse strand
                segment = test_sequence[start:end]
                # For reverse strand, the sequence segment should match the reverse complement of the pattern
                assert reverse_complement(segment) == pattern, f"Reverse complement of {segment} isn't {pattern}"
                # Verify that CGAT (positions 3-7) has reverse complement ATCG

    def test_precise_circular_patterns(self, test_automaton):
        """Test circular sequence pattern matching with exact origin-spanning coordinates."""
        # "TTCAAAAGAA" wraps across index 0 ("GAA" at [7:10] + "TTC" at [0:3]) -> "GAATTC"
        circular_sequence = "TTCAAAAGAA"

        circular_matches = SequenceMatcher.find_matches(
            sequence=circular_sequence, automaton=test_automaton, topology=SequenceTopology.CIRCULAR
        )

        origin_spanning_matches = [m for m in circular_matches if m.start > m.end]
        assert len(origin_spanning_matches) == 1

        match = origin_spanning_matches[0]
        assert match.pattern == "GAATTC"
        assert match.start == 7
        assert match.end == 3
        assert match.strand == 1
        assert circular_sequence[match.start :] + circular_sequence[: match.end] == "GAATTC"

    def test_group_by_count(self, test_automaton, sample_dna_sequence):
        """Test grouping matches by count."""
        matches = SequenceMatcher.find_matches(
            sequence=sample_dna_sequence, automaton=test_automaton, topology=SequenceTopology.LINEAR
        )

        # Group by pattern count
        grouped = SequenceMatcher.group_by_count(matches, by=CountBy.PATTERN)

        # Verify the format and content
        assert isinstance(grouped, dict)
        for count, patterns in grouped.items():
            assert isinstance(count, int)
            assert isinstance(patterns, list)
            # Verify counts match
            for pattern in patterns:
                # Count occurrences in matches
                pattern_matches = [m for m in matches if m.pattern == pattern]
                assert len(pattern_matches) == count

        # Also test grouping by name
        grouped_by_name = SequenceMatcher.group_by_count(matches, by=CountBy.NAME)
        assert isinstance(grouped_by_name, dict)
        for count, names in grouped_by_name.items():
            assert isinstance(count, int)
            assert isinstance(names, list)
            # Verify counts match
            for name in names:
                # Count occurrences in matches
                name_count = 0
                for match in matches:
                    name_count += match.names.count(name)
                assert name_count == count

    def test_group_matches_by_name(self, test_automaton, sample_dna_sequence):
        """Test grouping matches by name."""
        matches = SequenceMatcher.find_matches(
            sequence=sample_dna_sequence, automaton=test_automaton, topology=SequenceTopology.LINEAR
        )

        grouped = SequenceMatcher.group_matches_by_name(matches)

        # Verify the format and content
        assert isinstance(grouped, dict)

        # Check that all matches are properly grouped
        for name, name_matches in grouped.items():
            for match in name_matches:
                assert name in match.names, f"Match grouped under {name} doesn't contain that name"

    def test_circular_match_ending_at_seq_len_not_wrapped(self):
        """A match ending at index == len(seq) on a circular sequence keeps end == len(seq)."""
        from seqmatch.core.automaton import AutomatonManager

        automaton = AutomatonManager.build_automaton({"GAATTC": ["EcoRI"], "GGTCTC": ["BsaI"]})
        # EcoRI at [4, 10) touching the end of a 10-bp circle
        matches = SequenceMatcher.find_matches(
            sequence="AAAAGAATTC", automaton=automaton, topology=SequenceTopology.CIRCULAR
        )
        assert len(matches) == 1
        assert matches[0].start == 4
        assert matches[0].end == 10
        assert matches[0].strand == 1

        # Reverse-strand BsaI (GAGACC) at [4, 10) touching the end of a 10-bp circle
        rc_matches = SequenceMatcher.find_matches(
            sequence="AAAAGAGACC", automaton=automaton, topology=SequenceTopology.CIRCULAR
        )
        assert len(rc_matches) == 1
        assert rc_matches[0].start == 4
        assert rc_matches[0].end == 10
        assert rc_matches[0].strand == -1

    def test_circular_pattern_longer_than_sequence_ignored(self):
        """Patterns longer than the circular sequence length must not falsely match via double-wrapping."""
        from seqmatch.core.automaton import AutomatonManager

        automaton = AutomatonManager.build_automaton({"ATGATG": ["Repeat6"]})
        matches = SequenceMatcher.find_matches(sequence="ATG", automaton=automaton, topology=SequenceTopology.CIRCULAR)
        assert matches == []

    def test_circular_reverse_origin_spanning_match(self):
        """Non-palindromic reverse-strand match straddling index 0 on circular DNA maps accurately."""
        from seqmatch.core.automaton import AutomatonManager

        automaton = AutomatonManager.build_automaton({"GGTCTC": ["BsaI"]})
        # Reverse complement of GGTCTC is GAGACC; place "ACC" at [0:3] and "GAG" at [10:13]
        seq = "ACCTTTTTTTGAG"
        matches = SequenceMatcher.find_matches(sequence=seq, automaton=automaton, topology=SequenceTopology.CIRCULAR)
        assert len(matches) == 1
        m = matches[0]
        assert m.pattern == "GGTCTC"
        assert m.start == 10
        assert m.end == 3
        assert m.strand == -1
        assert reverse_complement(seq[m.start :] + seq[: m.end]) == "GGTCTC"

    def test_max_length_zero_filters_all(self, test_automaton, sample_dna_sequence):
        """max_length=0 must filter out all non-empty patterns (not be treated as falsy/None)."""
        matches = SequenceMatcher.find_matches(
            sequence=sample_dna_sequence,
            automaton=test_automaton,
            topology=SequenceTopology.LINEAR,
            max_length=0,
        )
        assert matches == []

    def test_min_length_filters_short_patterns(self):
        """min_length filters out patterns shorter than the threshold on both strands."""
        from seqmatch.core.automaton import AutomatonManager

        automaton = AutomatonManager.build_automaton({"ATG": ["P3"], "GGTCTC": ["BsaI"]})
        matches = SequenceMatcher.find_matches(
            sequence="ATGGGTCTCGAGACC",
            automaton=automaton,
            topology=SequenceTopology.LINEAR,
            min_length=6,
        )
        assert all(len(m.pattern) >= 6 for m in matches)
        assert len(matches) == 2

    def test_circular_reverse_pattern_longer_than_sequence_ignored(self):
        """Non-palindromic pattern longer than sequence is skipped on reverse strand too."""
        from seqmatch.core.automaton import AutomatonManager

        # Sequence "CTC" doubled is "CTCCTC", reverse complement is "GAGGAG" which matches "GAGGAG" (len 6 > 3)
        automaton = AutomatonManager.build_automaton({"GAGGAG": ["LongRev"]})
        matches = SequenceMatcher.find_matches(
            sequence="CTC",
            automaton=automaton,
            topology=SequenceTopology.CIRCULAR,
        )
        assert matches == []

    def test_is_origin_spanning_and_categorize_matches(self):
        """Test _is_origin_spanning helper and categorize_matches."""
        assert SequenceMatcher._is_origin_spanning(10, 2, 6, 14) is True
        assert SequenceMatcher._is_origin_spanning(2, 8, 6, 14) is False
        assert SequenceMatcher._is_origin_spanning(0, 6, 6, 6) is False

        matches = [
            SequenceMatch(pattern="GAATTC", start=0, end=6, strand=1, names=["EcoRI"]),
            SequenceMatch(pattern="GGTCTC", start=10, end=16, strand=-1, names=["BsaI"]),
        ]
        categorized = SequenceMatcher.categorize_matches(matches, lambda m: "fwd" if m.strand == 1 else "rev")
        assert set(categorized.keys()) == {"fwd", "rev"}
        assert len(categorized["fwd"]) == 1
        assert len(categorized["rev"]) == 1

    def test_sequence_topology_and_match_hash_eq(self):
        """Test SequenceTopology.is_linear and SequenceMatch hashing/equality."""
        assert SequenceTopology.LINEAR.is_linear is True
        assert SequenceTopology.CIRCULAR.is_linear is False

        m1 = SequenceMatch(pattern="GAATTC", start=0, end=6, strand=1, names=["EcoRI"])
        m2 = SequenceMatch(pattern="GAATTC", start=0, end=6, strand=1, names=["EcoRI_HF"])
        assert m1 == m2
        assert hash(m1) == hash(m2)
        assert len({m1, m2}) == 1
        assert (m1 == "not a match") is False
