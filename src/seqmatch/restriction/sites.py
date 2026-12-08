"""Restriction enzyme site finding and analysis utilities."""

from __future__ import annotations

from collections import Counter
from typing import Dict, Iterable, List, Optional, Set, Tuple, Union

from seqmatch.config import get_standard_automaton_path
from seqmatch.core.automaton import AutomatonManager, EnzymeMetadata, HybridAutomaton
from seqmatch.core.enum import SequenceTopology
from seqmatch.core.exceptions import RestrictionSiteError
from seqmatch.core.search import SequenceMatcher
from seqmatch.restriction.models import RestrictionSite


def compute_cut_positions(
    start: int,
    strand: int,
    meta: EnzymeMetadata,
    seq_len: int,
    topology: SequenceTopology,
) -> Tuple[int, ...]:
    """Compute 1-based Watson-strand cleavage positions matching REBASE / ``Bio.Restriction``.

    Args:
        start: 0-based inclusive start position of the recognition site on the forward strand.
        strand: ``1`` for forward strand, ``-1`` for reverse strand.
        meta: Enzyme cleavage metadata from REBASE.
        seq_len: Total sequence length in base pairs.
        topology: ``SequenceTopology.LINEAR`` or ``SequenceTopology.CIRCULAR``.

    Returns:
        Sorted tuple of valid 1-based cleavage positions (first base of the 3' fragment).
    """
    if seq_len <= 0:
        return ()

    loc_1based = start + 1
    if strand == 1:
        raw_cuts = [loc_1based + meta.fst5]
        if meta.scd5 is not None:
            raw_cuts.append(loc_1based + meta.scd5)
    else:
        raw_cuts = [loc_1based - meta.fst3]
        if meta.scd3 is not None:
            raw_cuts.append(loc_1based - meta.scd3)

    valid_cuts: List[int] = []
    if topology == SequenceTopology.CIRCULAR:
        for cut in raw_cuts:
            valid_cuts.append(((cut - 1) % seq_len) + 1)
    else:
        for cut in raw_cuts:
            cut_crick = cut - meta.ovhg
            if (1 < cut <= seq_len) and (1 < cut_crick <= seq_len):
                valid_cuts.append(cut)

    valid_cuts.sort()
    return tuple(valid_cuts)


def find_restriction_sites(
    *,
    sequence: str,
    topology: str,
    patterns: Optional[Union[str, Iterable[str]]] = None,
    names: Optional[Union[str, Iterable[str]]] = None,
    deduplicate_by_position: bool = True,
    automaton_name: str = "rebase_commercial_expanded",
    require_cleavage: bool = True,
) -> List[RestrictionSite]:
    """Find restriction enzyme recognition and cleavage sites in a DNA sequence.

    Args:
        sequence: DNA sequence to search (case-insensitive).
        topology: Sequence topology (``"linear"`` or ``"circular"``).
        patterns: Optional single pattern or collection of patterns to keep.
        names: Optional single enzyme name or collection of enzyme names to keep.
        deduplicate_by_position: If True (default), keep at most one site per ``(enzyme, start, end)``
            (prioritizing the forward strand), matching REBASE / ``Bio.Restriction`` behavior.
        automaton_name: Automaton or built-in table name (default: ``"rebase_commercial_expanded"``).
        require_cleavage: If True (default) and REBASE cut offsets are available for an enzyme,
            exclude linear recognition sites whose cut site falls outside the linear molecule.

    Returns:
        List of :class:`~seqmatch.restriction.models.RestrictionSite` objects.

    Raises:
        ValueError: If ``topology`` is invalid.
        RestrictionSiteError: If searching fails.
    """
    try:
        topology_enum = SequenceTopology(topology.lower())
    except ValueError as exc:
        raise ValueError(f"Invalid topology. Must be one of: {', '.join(t.value for t in SequenceTopology)}") from exc

    if patterns is not None and isinstance(patterns, str):
        pattern_set: Optional[Set[str]] = {patterns.upper()}
    elif patterns is not None:
        pattern_set = {p.upper() for p in patterns}
    else:
        pattern_set = None

    if names is not None and isinstance(names, str):
        name_set: Optional[Set[str]] = {names}
    elif names is not None:
        name_set = set(names)
    else:
        name_set = None

    try:
        automaton_path = get_standard_automaton_path(automaton_name)
        if not automaton_path.exists():
            raise FileNotFoundError(f"Automaton file not found: {automaton_path}")

        automaton = AutomatonManager.load_automaton(automaton_path)
        sequence_matches = SequenceMatcher.find_matches(sequence, automaton, topology_enum)

        enzyme_metadata: Optional[Dict[str, EnzymeMetadata]] = (
            automaton.enzyme_metadata if isinstance(automaton, HybridAutomaton) else None
        )
        seq_len = len(sequence)

        sites: List[RestrictionSite] = []
        seen: set[RestrictionSite] = set()

        for match in sequence_matches:
            if pattern_set is not None and match.pattern.upper() not in pattern_set:
                continue

            for enzyme_name in match.names:
                if name_set is not None and enzyme_name not in name_set:
                    continue

                cut_positions: Tuple[int, ...] = ()
                recognition_motif: Optional[str] = None
                if enzyme_metadata is not None and enzyme_name in enzyme_metadata:
                    meta = enzyme_metadata[enzyme_name]
                    recognition_motif = meta.site
                    cut_positions = compute_cut_positions(
                        start=match.start,
                        strand=match.strand,
                        meta=meta,
                        seq_len=seq_len,
                        topology=topology_enum,
                    )

                site = RestrictionSite(
                    enzyme_name=enzyme_name,
                    recognition_sequence=match.pattern,
                    start=match.start,
                    end=match.end,
                    strand=match.strand,
                    cut_positions=cut_positions,
                    recognition_motif=recognition_motif,
                )
                if site not in seen:
                    seen.add(site)
                    sites.append(site)

        if deduplicate_by_position:
            sites = filter_unique_positions(sites)

        if require_cleavage and enzyme_metadata is not None:
            sites = [site for site in sites if site.enzyme_name not in enzyme_metadata or bool(site.cut_positions)]

        return sites

    except Exception as exc:
        raise RestrictionSiteError(f"Error finding restriction sites: {exc}") from exc


def filter_sites_by_size(
    sites: List[RestrictionSite],
    min_size: Optional[int] = None,
    max_size: Optional[int] = None,
) -> List[RestrictionSite]:
    """Filter restriction sites by recognition sequence length."""
    if min_size is None and max_size is None:
        return sites

    filtered: List[RestrictionSite] = []
    for site in sites:
        site_len = len(site.recognition_sequence)
        if min_size is not None and site_len < min_size:
            continue
        if max_size is not None and site_len > max_size:
            continue
        filtered.append(site)
    return filtered


def filter_sites_by_cut_frequency(
    sites: List[RestrictionSite],
    frequency: Optional[int] = None,
    min_frequency: Optional[int] = None,
    max_frequency: Optional[int] = None,
) -> Dict[str, List[RestrictionSite]]:
    """Filter restriction sites by how many times each enzyme cuts the sequence."""
    enzyme_sites: Dict[str, List[RestrictionSite]] = {}
    for site in sites:
        enzyme_sites.setdefault(site.enzyme_name, []).append(site)

    filtered_enzymes: Dict[str, List[RestrictionSite]] = {}
    for enzyme, enzyme_sites_list in enzyme_sites.items():
        cut_count = len(enzyme_sites_list)
        if frequency is not None and cut_count != frequency:
            continue
        if min_frequency is not None and cut_count < min_frequency:
            continue
        if max_frequency is not None and cut_count > max_frequency:
            continue
        filtered_enzymes[enzyme] = enzyme_sites_list

    return filtered_enzymes


def filter_sites_by_region(
    sites: List[RestrictionSite],
    region_start: int,
    region_end: int,
) -> List[RestrictionSite]:
    """Filter restriction sites to those starting within ``[region_start, region_end)``."""
    if region_start < 0:
        raise ValueError("region_start must be non-negative")
    if region_end < region_start:
        raise ValueError("region_end must be greater than or equal to region_start")

    return [site for site in sites if region_start <= site.start < region_end]


def find_unique_cutters(sites: List[RestrictionSite]) -> Dict[str, List[RestrictionSite]]:
    """Find enzymes that cut the sequence exactly once."""
    return filter_sites_by_cut_frequency(sites, frequency=1)


def find_non_cutters(
    sites: List[RestrictionSite],
    all_enzymes: Set[str],
) -> Set[str]:
    """Find enzymes from ``all_enzymes`` that do not cut the sequence."""
    cutting_enzymes = {site.enzyme_name for site in sites}
    return all_enzymes - cutting_enzymes


def group_sites_by_enzyme(sites: List[RestrictionSite]) -> Dict[str, List[RestrictionSite]]:
    """Group restriction sites by enzyme name."""
    enzyme_sites: Dict[str, List[RestrictionSite]] = {}
    for site in sites:
        enzyme_sites.setdefault(site.enzyme_name, []).append(site)
    return enzyme_sites


def get_cut_frequency_map(sites: List[RestrictionSite]) -> Dict[str, int]:
    """Return a map of enzyme names to their cut counts."""
    counter: Counter[str] = Counter(site.enzyme_name for site in sites)
    return dict(counter)


def find_enzymes_cutting_between(
    sites: List[RestrictionSite],
    region_start: int,
    region_end: int,
    cut_outside: bool = False,
) -> Dict[str, List[RestrictionSite]]:
    """Find enzymes that cut inside ``[region_start, region_end)`` (optionally also cutting outside)."""
    region_sites = filter_sites_by_region(sites, region_start, region_end)

    enzyme_to_all_sites: Dict[str, List[RestrictionSite]] = {}
    enzyme_to_region_sites: Dict[str, List[RestrictionSite]] = {}

    for site in sites:
        enzyme_to_all_sites.setdefault(site.enzyme_name, []).append(site)
    for site in region_sites:
        enzyme_to_region_sites.setdefault(site.enzyme_name, []).append(site)

    result: Dict[str, List[RestrictionSite]] = {}
    for enzyme, region_sites_list in enzyme_to_region_sites.items():
        all_sites_list = enzyme_to_all_sites[enzyme]
        if cut_outside:
            if len(all_sites_list) > len(region_sites_list):
                result[enzyme] = all_sites_list
        else:
            if len(all_sites_list) == len(region_sites_list):
                result[enzyme] = region_sites_list

    return result


def count_unique_positions_by_enzyme(sites: List[RestrictionSite]) -> Dict[str, int]:
    """Count unique ``(start, end)`` positions for each enzyme, ignoring strand."""
    enzyme_positions: Dict[str, Set[Tuple[int, int]]] = {}
    for site in sites:
        enzyme_positions.setdefault(site.enzyme_name, set()).add(site.location)
    return {enzyme: len(positions) for enzyme, positions in enzyme_positions.items()}


def filter_unique_positions(sites: List[RestrictionSite]) -> List[RestrictionSite]:
    """Keep at most one site per ``(enzyme_name, start, end)``, prioritizing forward strand (+1)."""
    seen_positions: Set[Tuple[str, int, int]] = set()
    sorted_sites = sorted(sites, key=lambda site: (site.enzyme_name, site.start, site.end, -site.strand))
    filtered_sites: List[RestrictionSite] = []

    for site in sorted_sites:
        key = (site.enzyme_name, site.start, site.end)
        if key not in seen_positions:
            seen_positions.add(key)
            filtered_sites.append(site)

    return filtered_sites


def group_sites_by_unique_positions(sites: List[RestrictionSite]) -> Dict[str, List[RestrictionSite]]:
    """Group restriction sites by enzyme, keeping only one site per position."""
    return group_sites_by_enzyme(filter_unique_positions(sites))


def convert_to_reference_format(
    sites: List[RestrictionSite],
    sequence_length: Optional[int] = None,
) -> Dict[str, Dict[str, Union[str, int, List[int]]]]:
    """Convert restriction sites to a 1-based reference dictionary format."""
    filtered_sites = filter_unique_positions(sites)
    enzyme_locations: Dict[str, List[int]] = {}
    enzyme_sequences: Dict[str, str] = {}

    for site in filtered_sites:
        enzyme = site.enzyme_name
        enzyme_sequences.setdefault(enzyme, site.recognition_sequence)

        position_1_based = site.start + 1
        if sequence_length is not None and sequence_length > 0:
            position_1_based = ((position_1_based - 1) % sequence_length) + 1

        enzyme_locations.setdefault(enzyme, []).append(position_1_based)

    enzyme_data: Dict[str, Dict[str, Union[str, int, List[int]]]] = {}
    for enzyme, locations in enzyme_locations.items():
        sorted_locs = sorted(locations)
        enzyme_data[enzyme] = {
            "sequence": enzyme_sequences[enzyme],
            "frequency": len(sorted_locs),
            "locations": sorted_locs,
        }

    return enzyme_data
