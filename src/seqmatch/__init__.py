"""seqmatch: Fast DNA pattern matching and REBASE restriction site finding."""

from loguru import logger

from seqmatch.config import initialize_resources
from seqmatch.core import count_matches, find_patterns, group_by_count
from seqmatch.core.enum import SequenceTopology
from seqmatch.core.models import SequenceMatch
from seqmatch.primers import (
    PrimerBindingSite,
    PrimerPair,
    find_primer_binding_sites,
    find_primer_binding_sites_blastn,
    find_primer_binding_sites_bowtie,
    load_reference_fasta,
    write_primers_to_fasta,
)
from seqmatch.restriction import (
    RestrictionSite,
    analyze_sites,
    compute_cut_positions,
    filter_sites_by_cut_frequency,
    filter_unique_positions,
    find_enzymes_cutting_between,
    find_non_cutters,
    find_restriction_sites,
    find_sites,
    get_common_enzymes,
    get_cut_frequency_map,
    get_unique_cutters,
    group_sites_by_enzyme,
)
from seqmatch.utils.dna import expand_iupac, is_palindromic, reverse_complement

logger.disable("seqmatch")

__version__ = "0.1.0"

__all__ = [
    "__version__",
    # Core pattern matching
    "find_patterns",
    "count_matches",
    "group_by_count",
    "SequenceMatch",
    # Restriction site finding & analysis
    "find_restriction_sites",
    "find_sites",
    "analyze_sites",
    "compute_cut_positions",
    "get_common_enzymes",
    "get_unique_cutters",
    "RestrictionSite",
    "group_sites_by_enzyme",
    "get_cut_frequency_map",
    "find_non_cutters",
    "filter_sites_by_cut_frequency",
    "filter_unique_positions",
    "find_enzymes_cutting_between",
    # Optional primer binding site detection (requires [primers] extra and bowtie2/blastn)
    "find_primer_binding_sites",
    "find_primer_binding_sites_bowtie",
    "find_primer_binding_sites_blastn",
    "PrimerBindingSite",
    "PrimerPair",
    "load_reference_fasta",
    "write_primers_to_fasta",
    # DNA utilities
    "expand_iupac",
    "is_palindromic",
    "reverse_complement",
    # Types
    "SequenceTopology",
    # Setup
    "initialize_resources",
]
