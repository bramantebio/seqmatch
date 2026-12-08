"""
Integration tests for the complete restriction site analysis workflow.
"""

import json
from pathlib import Path

import pytest

from seqmatch.restriction.sites import (
    filter_sites_by_cut_frequency,
    filter_sites_by_region,
    filter_sites_by_size,
    find_enzymes_cutting_between,
    find_restriction_sites,
    find_unique_cutters,
    get_cut_frequency_map,
    group_sites_by_enzyme,
)
from seqmatch.utils.dna import reverse_complement

# Legacy fixture entries in puc19_enzyme_locations.json that encode non-canonical
# motif strings (flanking N cleavage overhangs, cleavage notation, or a motif typo)
# rather than REBASE recognition sequences. Full 623-enzyme agreement against
# Bio.Restriction (including all 7 of these enzymes) is verified in test_rebase_oracle.py.
LEGACY_FIXTURE_NON_CANONICAL_MOTIFS = {
    "AfiI": "fixture lists 'GCNNNNNNNGG' instead of REBASE 'CCNNNNNNNGG'",
    "BmuI": "fixture lists 'ACTGGG?NNNN?N' instead of REBASE 'ACTGGG'",
    "BstMAI": "fixture includes trailing cleavage N's ('GTCTCNNNNN') instead of REBASE 'GTCTC'",
    "BtsCI": "fixture includes trailing cleavage N's ('GGATGNN') instead of REBASE 'GGATG'",
    "Lsp1109I": "fixture uses cleavage notation 'GCAGC(N)8(N)4' and omits reverse-strand sites",
    "TscAI": "fixture includes flanking N's ('NNCASTGNN') instead of REBASE 'CASTG'",
    "TspRI": "fixture includes trailing N's ('CASTGNN') and double-counts palindrome strands",
}


@pytest.fixture
def puc19_enzyme_locations():
    """Load expected enzyme recognition site locations in pUC19 from the reference fixture."""
    locations_file = Path(__file__).parent.parent / "fixtures" / "inputs" / "puc19_enzyme_locations.json"

    with open(locations_file, encoding="utf-8") as fh:
        enzyme_locations = json.load(fh)

    return {
        enzyme_data["name"]: {
            "sequence": enzyme_data["sequence"],
            "frequency": enzyme_data["frequency"],
            "locations": enzyme_data["locations"],
        }
        for enzyme_data in enzyme_locations
    }


@pytest.mark.integration
class TestRestrictionWorkflow:
    """Integration tests for the restriction site analysis workflow."""

    def test_complete_workflow(self, puc19_sequence, puc19_enzyme_locations):
        """Test the complete workflow of finding and analyzing restriction sites."""
        test_enzymes = ["EcoRI", "BamHI", "HindIII"]
        sites = find_restriction_sites(sequence=puc19_sequence, topology="circular", names=test_enzymes)

        assert len(sites) > 0

        enzyme_names = {site.enzyme_name for site in sites}
        for enzyme in test_enzymes:
            assert enzyme in enzyme_names, f"Expected to find {enzyme} in results"

        six_bp_sites = filter_sites_by_size(sites, min_size=6, max_size=6)
        assert len(six_bp_sites) == len(sites)

        counts = get_cut_frequency_map(sites)
        for enzyme in test_enzymes:
            assert enzyme in counts, f"Expected to find {enzyme} in counts"
            expected_freq = puc19_enzyme_locations[enzyme]["frequency"]
            assert counts[enzyme] == expected_freq, (
                f"Expected {expected_freq} cuts for {enzyme}, found {counts[enzyme]}"
            )

    def test_circular_vs_linear_comparison(self, puc19_sequence):
        """Compare restriction site finding in circular vs linear topology."""
        circular_sites = find_restriction_sites(sequence=puc19_sequence, topology="circular")
        linear_sites = find_restriction_sites(sequence=puc19_sequence, topology="linear")

        assert len(circular_sites) > len(linear_sites)

        # Every linear site must also appear in circular results
        circular_set = set(circular_sites)
        for site in linear_sites:
            assert site in circular_set

        # Origin-spanning sites (start > end) must appear only in circular topology
        spanning_sites = [site for site in circular_sites if site.start > site.end]
        assert len(spanning_sites) > 0
        linear_set = set(linear_sites)
        for site in spanning_sites:
            assert site not in linear_set
            wrapped_seq = puc19_sequence[site.start :] + puc19_sequence[: site.end]
            if site.strand == 1:
                assert wrapped_seq == site.recognition_sequence
            else:
                assert reverse_complement(wrapped_seq) == site.recognition_sequence

    def test_common_enzyme_filtering(self, puc19_sequence):
        """Test filtering restriction sites by a specific list of enzyme names."""
        common_enzymes = ["EcoRI", "BamHI", "HindIII", "XbaI", "NotI", "SalI"]
        sites = find_restriction_sites(sequence=puc19_sequence, topology="circular", names=common_enzymes)

        enzymes_found = {site.enzyme_name for site in sites}
        assert len(enzymes_found) > 0, f"None of the requested enzymes {common_enzymes} were found"
        assert enzymes_found <= set(common_enzymes), (
            f"Unexpected enzymes returned outside requested list: {enzymes_found - set(common_enzymes)}"
        )

        # NotI does not cut pUC19, while EcoRI/BamHI/HindIII/XbaI/SalI do
        assert "NotI" not in enzymes_found
        for expected_cutter in ("EcoRI", "BamHI", "HindIII", "XbaI", "SalI"):
            assert expected_cutter in enzymes_found

        site_counts = get_cut_frequency_map(sites)
        for enzyme in enzymes_found:
            assert site_counts[enzyme] > 0

    def test_palindromic_analysis(self, puc19_sequence):
        """Test analysis of palindromic vs non-palindromic sites."""
        sites = find_restriction_sites(sequence=puc19_sequence, topology="linear")

        palindromic_sites = [site for site in sites if site.is_palindromic]
        non_palindromic_sites = [site for site in sites if not site.is_palindromic]

        assert len(palindromic_sites) > 0
        assert len(non_palindromic_sites) > 0
        assert len(palindromic_sites) + len(non_palindromic_sites) == len(sites)

    def test_multi_cutting_enzymes(self, puc19_sequence, puc19_enzyme_locations):
        """Test analysis of enzymes that cut the sequence once vs multiple times."""
        sites = find_restriction_sites(sequence=puc19_sequence, topology="circular")
        counts = get_cut_frequency_map(sites)

        common_enzymes = set(counts.keys()).intersection(puc19_enzyme_locations.keys())
        assert len(common_enzymes) > 20, f"Expected to find more common enzymes, found only {len(common_enzymes)}"

        multi_cutters = {enzyme: count for enzyme, count in counts.items() if count > 1}
        single_cutters = {enzyme: count for enzyme, count in counts.items() if count == 1}
        grouped = group_sites_by_enzyme(sites)

        assert len(multi_cutters) > 0, "Expected to find some multi-cutters"
        assert len(single_cutters) > 0, "Expected to find some single-cutters"

        for enzyme in multi_cutters:
            assert len(grouped[enzyme]) > 1
        for enzyme in single_cutters:
            assert len(grouped[enzyme]) == 1

    def test_real_automaton_restriction_sites(self, puc19_sequence):
        """Test restriction site finding with the built-in REBASE commercial table."""
        results = find_restriction_sites(
            sequence=puc19_sequence,
            topology="circular",
            names=["EcoRI", "BamHI", "HindIII"],
        )

        assert len(results) == 3

        found_enzymes = {site.enzyme_name for site in results}
        assert found_enzymes == {"EcoRI", "BamHI", "HindIII"}

        expected_seqs = {"EcoRI": "GAATTC", "BamHI": "GGATCC", "HindIII": "AAGCTT"}
        for site in results:
            assert site.recognition_sequence == expected_seqs[site.enzyme_name]

    def test_puc19_known_restriction_sites(self, puc19_sequence, puc19_enzyme_locations):
        """Validate exact 1-based start positions and cut frequencies for common enzymes in pUC19."""
        test_enzymes = [
            "EcoRI",
            "BamHI",
            "HindIII",
            "SalI",
            "PstI",
            "SphI",
            "SacI",
            "KpnI",
            "XbaI",
            "NdeI",
            "NcoI",
            "AatII",
            "ApaI",
            "BglII",
            "EagI",
            "NarI",
            "SmaI",
            "SacII",
            "XhoI",
        ]
        test_enzymes = [enzyme for enzyme in test_enzymes if enzyme in puc19_enzyme_locations]

        results = find_restriction_sites(sequence=puc19_sequence, topology="circular", names=test_enzymes)
        sites_by_enzyme = group_sites_by_enzyme(results)

        assert len(sites_by_enzyme) > 0
        for enzyme in test_enzymes:
            if enzyme not in sites_by_enzyme:
                continue
            expected_locations = set(puc19_enzyme_locations[enzyme]["locations"])
            expected_count = puc19_enzyme_locations[enzyme]["frequency"]

            # Convert seqmatch 0-based start coordinates to 1-based fixture coordinates
            found_positions = [site.start + 1 for site in sites_by_enzyme[enzyme]]
            assert len(found_positions) == expected_count, (
                f"{enzyme}: found {len(found_positions)} sites, expected {expected_count}"
            )
            assert set(found_positions) == expected_locations, (
                f"{enzyme}: found positions {sorted(found_positions)}, expected {sorted(expected_locations)}"
            )

    def test_additional_filtering_functions(self, puc19_sequence):
        """Test filtering and grouping helpers in sites.py on pUC19."""
        all_results = find_restriction_sites(sequence=puc19_sequence, topology="circular")

        six_bp_sites = filter_sites_by_size(all_results, min_size=6, max_size=6)
        assert len(six_bp_sites) > 0
        for site in six_bp_sites:
            assert len(site.recognition_sequence) == 6

        region_sites = filter_sites_by_region(all_results, region_start=400, region_end=500)
        for site in region_sites:
            assert 400 <= site.start < 500

        unique_cutters = find_unique_cutters(all_results)
        assert isinstance(unique_cutters, dict)
        for enzyme, sites in unique_cutters.items():
            assert len(sites) == 1, f"Expected 1 site for {enzyme}, found {len(sites)}"

        grouped_sites = group_sites_by_enzyme(all_results)
        cut_frequencies = get_cut_frequency_map(all_results)
        for enzyme in ("EcoRI", "BamHI", "HindIII"):
            assert enzyme in grouped_sites
            assert len(grouped_sites[enzyme]) == cut_frequencies[enzyme]

        region_cutters = find_enzymes_cutting_between(all_results, 400, 500, cut_outside=False)
        for sites in region_cutters.values():
            for site in sites:
                assert 400 <= site.start < 500

    def test_filter_sites_by_cut_frequency(self, puc19_sequence):
        """Test filtering restriction sites by exact, minimum, and bounded cut frequencies."""
        all_results = find_restriction_sites(sequence=puc19_sequence, topology="circular")
        our_cut_frequencies = get_cut_frequency_map(all_results)

        single_cutters = filter_sites_by_cut_frequency(all_results, frequency=1)
        multi_cutters = filter_sites_by_cut_frequency(all_results, min_frequency=2)
        limited_cutters = filter_sites_by_cut_frequency(all_results, min_frequency=1, max_frequency=3)

        assert len(single_cutters) > 0
        assert len(multi_cutters) > 0
        assert len(limited_cutters) > 0

        for enzyme, sites in single_cutters.items():
            assert len(sites) == 1, f"Expected 1 site for {enzyme}, found {len(sites)}"
        for enzyme, sites in multi_cutters.items():
            assert len(sites) >= 2, f"Expected at least 2 sites for {enzyme}, found {len(sites)}"
        for enzyme, sites in limited_cutters.items():
            assert 1 <= len(sites) <= 3, f"Expected 1-3 sites for {enzyme}, found {len(sites)}"

        for enzyme in ("EcoRI", "BamHI", "HindIII"):
            assert our_cut_frequencies[enzyme] == 1
            assert enzyme in single_cutters

    def test_enzyme_locations_validation(self, puc19_sequence, puc19_enzyme_locations):
        """Validate linear pUC19 recognition positions and frequencies against the reference JSON fixture."""
        all_results = find_restriction_sites(sequence=puc19_sequence, topology="linear")
        sites_by_enzyme = group_sites_by_enzyme(all_results)

        common_enzymes = set(sites_by_enzyme.keys()).intersection(puc19_enzyme_locations.keys())
        validated_enzymes = sorted(common_enzymes - set(LEGACY_FIXTURE_NON_CANONICAL_MOTIFS))
        assert len(validated_enzymes) > 100

        freq_mismatches = []
        pos_mismatches = []

        for enzyme in validated_enzymes:
            expected_entry = puc19_enzyme_locations[enzyme]
            our_positions = [site.start + 1 for site in sites_by_enzyme[enzyme]]

            if len(our_positions) != expected_entry["frequency"]:
                freq_mismatches.append((enzyme, len(our_positions), expected_entry["frequency"]))

            if set(our_positions) != set(expected_entry["locations"]):
                pos_mismatches.append((enzyme, sorted(our_positions), sorted(expected_entry["locations"])))

        assert freq_mismatches == [], f"Frequency discrepancies: {freq_mismatches[:10]}"
        assert pos_mismatches == [], f"Position discrepancies: {pos_mismatches[:10]}"
