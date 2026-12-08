"""Tests for public API exports from ``seqmatch.restriction``."""

import seqmatch.restriction as restriction_pkg


def test_imports_from_restriction():
    """Verify all public symbols listed in ``seqmatch.restriction.__all__`` are importable."""
    from seqmatch.restriction import (
        RestrictionSite,
        SiteAnalysisStats,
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

    exported = {
        "RestrictionSite": RestrictionSite,
        "SiteAnalysisStats": SiteAnalysisStats,
        "compute_cut_positions": compute_cut_positions,
        "find_restriction_sites": find_restriction_sites,
        "find_sites": find_sites,
        "analyze_sites": analyze_sites,
        "get_common_enzymes": get_common_enzymes,
        "get_unique_cutters": get_unique_cutters,
        "group_sites_by_enzyme": group_sites_by_enzyme,
        "get_cut_frequency_map": get_cut_frequency_map,
        "find_non_cutters": find_non_cutters,
        "filter_sites_by_cut_frequency": filter_sites_by_cut_frequency,
        "filter_unique_positions": filter_unique_positions,
        "find_enzymes_cutting_between": find_enzymes_cutting_between,
    }

    assert set(restriction_pkg.__all__) == set(exported.keys())
    assert isinstance(RestrictionSite, type)
    assert SiteAnalysisStats is not None
    for name, obj in exported.items():
        if name not in ("RestrictionSite", "SiteAnalysisStats"):
            assert callable(obj), f"{name} should be callable"


def test_find_sites_public_entry_point():
    """Verify ``find_sites`` works when imported directly from ``seqmatch.restriction``."""
    from seqmatch.restriction import find_sites

    sequence = "ATGCTAGCATGCTAGCATGC"
    results = find_sites(sequence=sequence, topology="linear")
    assert isinstance(results, list)
