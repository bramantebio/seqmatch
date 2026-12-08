"""External-oracle golden tests comparing seqmatch against Bio.Restriction.Analysis (REBASE)."""

from __future__ import annotations

from collections import defaultdict

import pytest
from Bio.Restriction import Analysis, CommOnly
from Bio.Seq import Seq

import seqmatch
from seqmatch import find_non_cutters, find_restriction_sites
from seqmatch.utils.dna import reverse_complement


def _seqmatch_cuts_by_enzyme(sequence: str, topology: str) -> dict[str, list[int]]:
    """Run seqmatch and aggregate sorted 1-based cut positions per enzyme."""
    sites = find_restriction_sites(sequence=sequence, topology=topology)
    cuts: dict[str, list[int]] = defaultdict(list)
    for site in sites:
        cuts[site.enzyme_name].extend(site.cut_positions)
    for enzyme_name in cuts:
        cuts[enzyme_name].sort()
    return cuts


def _oracle_cuts_by_enzyme(sequence: str, topology: str) -> dict[str, list[int]]:
    """Run Biopython's Bio.Restriction.Analysis (REBASE oracle) across all commercial enzymes."""
    analysis = Analysis(CommOnly, Seq(sequence), linear=(topology == "linear"))
    return {str(enz): sorted(positions) for enz, positions in analysis.full().items()}


@pytest.mark.integration
class TestRebaseOracleAgreement:
    """Verify 100% agreement with Bio.Restriction.Analysis across all 623 commercial REBASE enzymes."""

    @pytest.mark.parametrize("topology", ["circular", "linear"])
    def test_puc19_all_commercial_enzymes_exact_match(self, puc19_sequence: str, topology: str) -> None:
        """Compare every commercial REBASE enzyme's cut positions and counts on real pUC19 (2,686 bp)."""
        assert len(puc19_sequence) == 2686

        seqmatch_cuts = _seqmatch_cuts_by_enzyme(puc19_sequence, topology)
        oracle_cuts = _oracle_cuts_by_enzyme(puc19_sequence, topology)

        assert len(oracle_cuts) == len(CommOnly)

        mismatches: list[tuple[str, list[int], list[int]]] = []
        for enzyme_name, expected_positions in oracle_cuts.items():
            actual_positions = seqmatch_cuts.get(enzyme_name, [])
            if actual_positions != expected_positions:
                mismatches.append((enzyme_name, expected_positions, actual_positions))

        assert mismatches == [], (
            f"{len(mismatches)}/{len(oracle_cuts)} enzymes mismatched Bio.Restriction on pUC19 ({topology}): "
            f"{mismatches[:10]}"
        )

    @pytest.mark.parametrize("topology", ["circular", "linear"])
    def test_puc19_non_cutters_exact_match(self, puc19_sequence: str, topology: str) -> None:
        """Verify non-cutting enzymes match Bio.Restriction.Analysis.without_site() 100%."""
        sites = find_restriction_sites(sequence=puc19_sequence, topology=topology)
        all_enzymes = {str(enz) for enz in CommOnly}
        actual_non_cutters = find_non_cutters(sites, all_enzymes)

        analysis = Analysis(CommOnly, Seq(puc19_sequence), linear=(topology == "linear"))
        expected_non_cutters = {str(enz) for enz in analysis.without_site()}

        assert actual_non_cutters == expected_non_cutters
        # Classic well-known pUC19 non-cutters
        for non_cutter in ("NotI", "XhoI", "BglII", "NcoI", "EcoRV", "SfiI"):
            assert non_cutter in actual_non_cutters

    def test_puc19_circular_origin_spanning_sites(self, puc19_sequence: str) -> None:
        """Real pUC19 has BsmBI (CGTCTC), BstMAI/BcoDI (GTCTC), and PcsI (WCGNNNNNNNCGW) straddling index 0."""
        circ_bsmbi = find_restriction_sites(sequence=puc19_sequence, topology="circular", names=["BsmBI"])
        lin_bsmbi = find_restriction_sites(sequence=puc19_sequence, topology="linear", names=["BsmBI"])

        assert len(lin_bsmbi) == 1
        assert len(circ_bsmbi) == 2
        spanning = [s for s in circ_bsmbi if s.start > s.end]
        assert len(spanning) == 1
        assert spanning[0].start == 2682
        assert spanning[0].end == 2
        assert spanning[0].strand == 1
        assert spanning[0].cut_positions == (4,)

        circ_pcsi = find_restriction_sites(sequence=puc19_sequence, topology="circular", names=["PcsI"])
        lin_pcsi = find_restriction_sites(sequence=puc19_sequence, topology="linear", names=["PcsI"])
        assert len(circ_pcsi) == len(lin_pcsi) + 1

    @pytest.mark.parametrize("topology", ["circular", "linear"])
    def test_synthetic_origin_spanning_forward_and_reverse(self, topology: str) -> None:
        """Sites straddling position 0 on both forward and reverse strands match Bio.Restriction 100%."""
        # Construct sequences where each motif straddles index 0:
        # 1) EcoRI GAATTC: "TTC" at start, "GAA" at end
        # 2) BsaI forward GGTCTC: "CTC" at start, "GGT" at end
        # 3) BsaI reverse GAGACC: "ACC" at start, "GAG" at end
        # 4) BglI GCCAAAAAGGC: "AAGGC" at start, "GCCAAA" at end
        # 5) SfiI GGCCAAAAAGGCC: "AAGGCC" at start, "GGCCAAA" at end
        pad = "ATATATATATATATATATATATATATATAT"
        cases = [
            ("TTC" + pad + "GAA", "EcoRI"),
            ("CTC" + pad + "GGT", "BsaI"),
            ("ACC" + pad + "GAG", "BsaI"),
            ("AAGGC" + pad + "GCCAAA", "BglI"),
            ("AAGGCC" + pad + "GGCCAAA", "SfiI"),
        ]

        for seq_str, focus_enzyme in cases:
            seqmatch_cuts = _seqmatch_cuts_by_enzyme(seq_str, topology)
            oracle_cuts = _oracle_cuts_by_enzyme(seq_str, topology)

            for enz_name, expected in oracle_cuts.items():
                assert seqmatch_cuts.get(enz_name, []) == expected, (
                    f"Mismatch for {enz_name} on {focus_enzyme}-origin sequence ({topology})"
                )

            if topology == "circular":
                sites = find_restriction_sites(sequence=seq_str, topology="circular", names=[focus_enzyme])
                assert len(sites) == 1
                assert sites[0].start > sites[0].end
            else:
                sites = find_restriction_sites(sequence=seq_str, topology="linear", names=[focus_enzyme])
                assert sites == []

    def test_asymmetric_type_iis_both_strands(self) -> None:
        """Type IIS enzymes (BsaI, BsmBI, BbsI, SapI) report exact strand (+1/-1) and cut positions."""
        # Pad generously so linear cuts are well within bounds
        pad = "AAAAAAAAAAAAAAAAAAAA"
        # Forward BsaI (GGTCTC) and reverse BsaI (GAGACC), plus forward & reverse BsmBI (CGTCTC / GAGACG)
        seq_str = pad + "GGTCTC" + pad + "GAGACC" + pad + "CGTCTC" + pad + "GAGACG" + pad

        for topology in ("linear", "circular"):
            bsai_sites = find_restriction_sites(sequence=seq_str, topology=topology, names=["BsaI"])
            assert len(bsai_sites) == 2
            by_strand = {s.strand: s for s in bsai_sites}
            assert set(by_strand.keys()) == {1, -1}
            assert seq_str[by_strand[1].start : by_strand[1].end] == "GGTCTC"
            assert reverse_complement(seq_str[by_strand[-1].start : by_strand[-1].end]) == "GGTCTC"

            # Verify full commercial oracle agreement on this sequence
            seqmatch_cuts = _seqmatch_cuts_by_enzyme(seq_str, topology)
            oracle_cuts = _oracle_cuts_by_enzyme(seq_str, topology)
            for enz_name, expected in oracle_cuts.items():
                assert seqmatch_cuts.get(enz_name, []) == expected

    def test_degenerate_iupac_sites_and_palindromes(self) -> None:
        """Degenerate palindromes (BglI, SfiI, AvaI, AccI, XcmI) and non-palindromes (MspJI, LpnPI) match oracle."""
        pad = "TTTTTTTTTTTTTTTTTTTT"
        # Include non-self-palindromic concrete instances of degenerate palindromes:
        # - BglI (GCCNNNNNGGC): GCCAAAAAGGC (not concrete palindrome, RC=GCCTTTTTGGC)
        # - SfiI (GGCCNNNNNGGCC): GGCCAAAAAGGCC
        # - AvaI (CYCGRG): CCCGAG (not concrete palindrome, RC=CTCGGG)
        # - AccI (GTMKAC): GTCGAC & GTATAC
        # - XcmI (CCANNNNNNNNNTGG): CCAAAAAAAAAATGG
        # - BcgI (Type IIB double cutter CGANNNNNNTGC): CGAAAAAAATGC (6 A's)
        seq_str = (
            pad
            + "GCCAAAAAGGC"
            + pad
            + "GGCCAAAAAGGCC"
            + pad
            + "CCCGAG"
            + pad
            + "GTCGAC"
            + pad
            + "CCAAAAAAAAAATGG"
            + pad
            + "CGAAAAAAATGC"
            + pad
        )

        for topology in ("linear", "circular"):
            # Verify degenerate palindromes emit only strand=1 even with deduplicate_by_position=False
            # Note: SfiI (GGCCAAAAAGGCC) contains an internal BglI (GCCAAAAAGGC), so BglI matches twice (both strand=1)
            expected_counts = {"BglI": 2, "SfiI": 1, "AvaI": 1, "XcmI": 1}
            for enz, expected_n in expected_counts.items():
                sites = find_restriction_sites(
                    sequence=seq_str,
                    topology=topology,
                    names=[enz],
                    deduplicate_by_position=False,
                )
                assert len(sites) == expected_n, f"{enz} expected {expected_n} site(s), got {sites}"
                assert all(s.strand == 1 for s in sites)

            # Verify BcgI (Type IIB dual cutter) reports 2 cut positions per recognition site
            bcgi_sites = find_restriction_sites(sequence=seq_str, topology=topology, names=["BcgI"])
            assert len(bcgi_sites) == 1
            assert len(bcgi_sites[0].cut_positions) == 2

            # Verify ALL 623 commercial enzymes match Bio.Restriction.Analysis 100%
            seqmatch_cuts = _seqmatch_cuts_by_enzyme(seq_str, topology)
            oracle_cuts = _oracle_cuts_by_enzyme(seq_str, topology)
            for enz_name, expected in oracle_cuts.items():
                assert seqmatch_cuts.get(enz_name, []) == expected, f"Mismatch for {enz_name} ({topology})"

    def test_names_filter_does_not_leak_isoschizomers(self, puc19_sequence: str) -> None:
        """Filtering by names=['SmaI'] must return ONLY SmaI, never its isoschizomers (XmaI, TspMI, AvaI)."""
        smai_sites = seqmatch.find_restriction_sites(sequence=puc19_sequence, topology="circular", names=["SmaI"])
        assert len(smai_sites) == 1
        assert {s.enzyme_name for s in smai_sites} == {"SmaI"}

        bsmbi_sites = seqmatch.find_restriction_sites(sequence=puc19_sequence, topology="circular", names=["BsmBI"])
        assert len(bsmbi_sites) == 2
        assert {s.enzyme_name for s in bsmbi_sites} == {"BsmBI"}

    def test_end_touching_site_on_circular_sequence_not_falsely_origin_spanning(self) -> None:
        """A site ending at index == len(seq) must have end == len(seq) (not wrapped to 0)."""
        # EcoRI GAATTC sits at the very last 6 bases [20, 26)
        seq_str = "ATATATATATATATATATAT" + "GAATTC"
        assert len(seq_str) == 26

        circ_sites = find_restriction_sites(sequence=seq_str, topology="circular", names=["EcoRI"])
        lin_sites = find_restriction_sites(sequence=seq_str, topology="linear", names=["EcoRI"])

        assert len(circ_sites) == 1
        assert len(lin_sites) == 1
        assert circ_sites[0].start == 20
        assert circ_sites[0].end == 26
        assert seq_str[circ_sites[0].start : circ_sites[0].end] == "GAATTC"
        assert circ_sites[0].cut_positions == lin_sites[0].cut_positions == (22,)
