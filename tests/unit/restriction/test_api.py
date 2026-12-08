"""Unit tests for the high-level restriction enzyme API."""

from __future__ import annotations

import pytest

from seqmatch.restriction.api import (
    RestrictionSite,
    analyze_sites,
    filter_sites_by_cut_frequency,
    filter_unique_positions,
    find_enzymes_cutting_between,
    find_non_cutters,
    find_sites,
    get_common_enzymes,
    get_cut_frequency_map,
    get_unique_cutters,
    group_sites_by_enzyme,
)


@pytest.mark.unit
class TestRestrictionApi:
    @pytest.fixture
    def sample_sites(self) -> list[RestrictionSite]:
        return [
            RestrictionSite(enzyme_name="EcoRI", recognition_sequence="GAATTC", start=10, end=16, strand=1),
            RestrictionSite(enzyme_name="BamHI", recognition_sequence="GGATCC", start=30, end=36, strand=1),
            RestrictionSite(enzyme_name="BamHI", recognition_sequence="GGATCC", start=70, end=76, strand=1),
            RestrictionSite(enzyme_name="BsaI", recognition_sequence="GGTCTC", start=40, end=46, strand=1),
            RestrictionSite(enzyme_name="BsaI", recognition_sequence="GGTCTC", start=40, end=46, strand=-1),
            RestrictionSite(enzyme_name="HindIII", recognition_sequence="AAGCTT", start=90, end=96, strand=1),
        ]

    def test_find_sites_with_real_rebase_table(self) -> None:
        seq = "AAAAAAGAATTCAAAAAAGGATCCAAAAAA"
        sites = find_sites(seq, topology="linear", enzyme_names=["EcoRI", "BamHI"])
        names = {s.enzyme_name for s in sites}
        assert names == {"EcoRI", "BamHI"}

        by_pattern = find_sites(seq, topology="linear", patterns=["GAATTC"], enzyme_names=["EcoRI"])
        assert len(by_pattern) == 1
        assert by_pattern[0].enzyme_name == "EcoRI"
        assert by_pattern[0].start == 6
        assert by_pattern[0].end == 12

    def test_analyze_sites(self, sample_sites: list[RestrictionSite]) -> None:
        stats = analyze_sites(sample_sites)
        assert stats["total_sites"] == 6
        assert stats["unique_enzymes"] == 4
        assert stats["sites_by_enzyme"] == {"EcoRI": 1, "BamHI": 2, "BsaI": 2, "HindIII": 1}
        # EcoRI, BamHI (x2), HindIII are palindromic; BsaI (x2) is not
        assert stats["palindromic_sites"] == 4

        empty_stats = analyze_sites([])
        assert empty_stats == {
            "total_sites": 0,
            "unique_enzymes": 0,
            "sites_by_enzyme": {},
            "palindromic_sites": 0,
        }

    def test_get_common_enzymes_and_unique_cutters(self, sample_sites: list[RestrictionSite]) -> None:
        assert set(get_common_enzymes(sample_sites)) == {"BamHI", "BsaI"}
        assert get_common_enzymes(sample_sites, min_count=3) == []
        assert set(get_unique_cutters(sample_sites)) == {"EcoRI", "HindIII"}

    def test_reexported_helpers(self, sample_sites: list[RestrictionSite]) -> None:
        non_cutters = find_non_cutters(sample_sites, {"EcoRI", "BamHI", "NotI", "XhoI"})
        assert non_cutters == {"NotI", "XhoI"}

        grouped = group_sites_by_enzyme(sample_sites)
        assert set(grouped.keys()) == {"EcoRI", "BamHI", "BsaI", "HindIII"}
        assert len(grouped["BamHI"]) == 2

        freq_map = get_cut_frequency_map(sample_sites)
        assert freq_map == {"EcoRI": 1, "BamHI": 2, "BsaI": 2, "HindIII": 1}

        double_cutters = filter_sites_by_cut_frequency(sample_sites, frequency=2)
        assert set(double_cutters.keys()) == {"BamHI", "BsaI"}

        deduped = filter_unique_positions(sample_sites)
        bsai_deduped = [s for s in deduped if s.enzyme_name == "BsaI"]
        assert len(bsai_deduped) == 1
        assert bsai_deduped[0].strand == 1

        only_inside = find_enzymes_cutting_between(deduped, 25, 50, cut_outside=False)
        assert set(only_inside.keys()) == {"BsaI"}

        inside_and_outside = find_enzymes_cutting_between(deduped, 25, 50, cut_outside=True)
        assert set(inside_and_outside.keys()) == {"BamHI"}
