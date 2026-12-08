"""High-level API for restriction enzyme site analysis."""

from __future__ import annotations

from typing import Dict, Iterable, List, Optional, TypedDict, Union

from seqmatch.restriction.models import RestrictionSite
from seqmatch.restriction.sites import (
    compute_cut_positions,
    filter_sites_by_cut_frequency,
    filter_unique_positions,
    find_enzymes_cutting_between,
    find_non_cutters,
    find_restriction_sites,
    get_cut_frequency_map,
    group_sites_by_enzyme,
)

__all__ = [
    "RestrictionSite",
    "SiteAnalysisStats",
    "compute_cut_positions",
    "find_restriction_sites",
    "find_sites",
    "analyze_sites",
    "get_common_enzymes",
    "get_unique_cutters",
    "group_sites_by_enzyme",
    "get_cut_frequency_map",
    "find_non_cutters",
    "filter_sites_by_cut_frequency",
    "filter_unique_positions",
    "find_enzymes_cutting_between",
]


class SiteAnalysisStats(TypedDict):
    """Summary statistics returned by :func:`analyze_sites`."""

    total_sites: int
    unique_enzymes: int
    sites_by_enzyme: Dict[str, int]
    palindromic_sites: int


def find_sites(
    sequence: str,
    topology: str = "linear",
    enzyme_names: Optional[Union[str, Iterable[str]]] = None,
    patterns: Optional[Union[str, Iterable[str]]] = None,
) -> List[RestrictionSite]:
    """Find restriction enzyme cut sites in a DNA sequence."""
    return find_restriction_sites(
        sequence=sequence,
        topology=topology,
        patterns=patterns,
        names=enzyme_names,
    )


def analyze_sites(sites: List[RestrictionSite]) -> SiteAnalysisStats:
    """Analyze a list of restriction sites and return summary statistics."""
    sites_by_enzyme: Dict[str, int] = {}
    for site in sites:
        sites_by_enzyme[site.enzyme_name] = sites_by_enzyme.get(site.enzyme_name, 0) + 1

    return {
        "total_sites": len(sites),
        "unique_enzymes": len(sites_by_enzyme),
        "sites_by_enzyme": sites_by_enzyme,
        "palindromic_sites": sum(1 for site in sites if site.is_palindromic),
    }


def get_common_enzymes(
    sites: List[RestrictionSite],
    min_count: int = 2,
) -> List[str]:
    """Return enzyme names that cut at least ``min_count`` times."""
    stats = analyze_sites(sites)
    return [enzyme for enzyme, count in stats["sites_by_enzyme"].items() if count >= min_count]


def get_unique_cutters(sites: List[RestrictionSite]) -> List[str]:
    """Return enzyme names that cut exactly once."""
    stats = analyze_sites(sites)
    return [enzyme for enzyme, count in stats["sites_by_enzyme"].items() if count == 1]
