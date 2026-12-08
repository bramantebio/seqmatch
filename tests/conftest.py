"""
Shared pytest fixtures and utilities for seqmatch tests.
"""

import json
import random
from pathlib import Path

import ahocorasick
import pytest


@pytest.fixture
def sample_dna_sequence():
    """Return a sample DNA sequence for testing."""
    return "ATGCGTACGTCGACTAGCTAGTCGATCGATCGATCGATCGATCGATCGATCGATCGACTACGTACGTACGTACGATC"


@pytest.fixture
def small_dna_sequence():
    """Return a small DNA sequence for testing."""
    return "ATGCGTACGTCGA"


@pytest.fixture
def circular_dna_sequence():
    """Return a sample circular DNA sequence."""
    return "ATGCGTACGTCGAATGCGT"  # Contains overlap at ends


@pytest.fixture
def test_patterns():
    """Return test patterns for automaton building."""
    return {
        "ATGC": ["pattern1"],
        "CGT": ["pattern2"],
        "TACG": ["pattern3"],
        "GATC": ["pattern4", "pattern4_alias"],
    }


@pytest.fixture
def test_automaton(test_patterns):
    """Create a test automaton with predefined patterns."""
    automaton = ahocorasick.Automaton()
    for pattern, names in test_patterns.items():
        automaton.add_word(pattern, (pattern, names))
    automaton.make_automaton()
    return automaton


@pytest.fixture
def test_automaton_file(tmp_path, test_patterns):
    """Create a temporary JSON pattern file for testing."""
    file_path = tmp_path / "test_automaton.json"
    file_path.write_text(json.dumps(test_patterns), encoding="utf-8")
    return file_path


@pytest.fixture
def random_dna_sequence():
    """Generate a deterministic 1000 bp DNA sequence for testing."""
    rng = random.Random(42)
    return "".join(rng.choices("ATGC", k=1000))


@pytest.fixture
def mock_automaton_config(monkeypatch, test_automaton_file):
    """Mock the automaton configuration for testing."""

    class MockConfig:
        automaton_path = test_automaton_file

    monkeypatch.setattr(
        "seqmatch.config.AutomatonConfig.get_automaton_path", lambda *args, **kwargs: test_automaton_file
    )

    return MockConfig


def parse_fasta(fasta_path):
    """
    Parse a FASTA file and return sequences as a dict.

    Args:
        fasta_path: Path to the FASTA file

    Returns:
        Dictionary mapping sequence names to sequences
    """
    sequences = {}
    current_seq_name = None
    current_seq = []

    with open(fasta_path, "r") as fasta_file:
        for line in fasta_file:
            line = line.strip()
            if not line:
                continue

            if line.startswith(">"):
                # If we were already parsing a sequence, save it
                if current_seq_name is not None:
                    sequences[current_seq_name] = "".join(current_seq)

                # Start a new sequence
                current_seq_name = line[1:].split()[0]  # Remove '>' and get the first part of the name
                current_seq = []
            else:
                # Add sequence line
                current_seq.append(line)

    # Save the last sequence
    if current_seq_name is not None:
        sequences[current_seq_name] = "".join(current_seq)

    return sequences


@pytest.fixture
def puc19_sequence():
    """
    Load the pUC19 plasmid sequence from a FASTA file.
    """
    # Get the path to the pUC19 FASTA file
    fixtures_dir = Path(__file__).parent / "fixtures" / "inputs"
    fasta_path = fixtures_dir / "puc19.fasta"

    # Parse the FASTA file
    sequences = parse_fasta(fasta_path)

    # Return the pUC19 sequence
    return sequences.get("puc19")
