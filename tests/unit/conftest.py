"""
Fixtures for unit tests.
"""

import ahocorasick
import pytest


@pytest.fixture
def sample_dna_sequence():
    """Provide a sample DNA sequence for testing."""
    return (
        "ATGCGATCGATCGATCGATCGATCGATCGATCGATCGAATTCGATCGATCGATCGATCGATCGATCG"
        "ATCGATCGATCGATCGGAATTCGATCGATCGATCGATCGATCGATCGATCGATCGATCGGAGCTCAT"
        "CGATCGATCGATCGATCGATCGATCGATCGATCGATCGGAATTCGATCGATCGATCGATCGATCGAT"
    )


@pytest.fixture
def test_patterns():
    """Provide a set of test patterns for restriction sites."""
    return {
        "GATC": ["MboI", "DpnII"],  # 4-cutter
        "GGATCC": ["BamHI"],  # 6-cutter
        "GAATTC": ["EcoRI"],  # 6-cutter
        "AAGCTT": ["HindIII"],  # 6-cutter
        "ATGC": ["TestEnzyme1"],  # 4-cutter
        "ATCG": ["TestEnzyme2"],  # 4-cutter
    }


@pytest.fixture
def test_automaton(test_patterns):
    """Create a test automaton with common restriction enzyme recognition sites."""
    # Create an Aho-Corasick automaton
    automaton = ahocorasick.Automaton()

    # Add patterns to the automaton
    for pattern, names in test_patterns.items():
        # Use pattern as the key, enzyme names as the value
        automaton.add_word(pattern, (pattern, names))

    # Make the automaton ready for searching
    automaton.make_automaton()

    return automaton
