#!/usr/bin/env python3
"""Build the compact REBASE commercial restriction enzyme JSON table from Biopython.

Data provenance:
    REBASE (The Restriction Enzyme Database), Roberts RJ, Vincze T, Posfai J, Macelis D.
    Nucleic Acids Research, 2023; 51(D1):D629-D630. https://rebase.neb.com
    Accessed via Biopython's ``Bio.Restriction.CommOnly`` commercial enzyme table.

Usage:
    uv run python scripts/build_rebase_automaton.py
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import Bio
from Bio.Restriction import CommOnly

DEFAULT_OUTPUT = (
    Path(__file__).resolve().parent.parent
    / "src"
    / "seqmatch"
    / "resources"
    / "restriction"
    / "patterns"
    / "rebase_commercial.json"
)


def build_rebase_table() -> dict[str, Any]:
    """Extract all commercial restriction enzymes from ``Bio.Restriction.CommOnly``."""
    enzymes: dict[str, dict[str, Any]] = {}
    unique_sites: set[str] = set()

    for enzyme in sorted(CommOnly, key=lambda e: str(e)):
        name = str(enzyme)
        site = str(enzyme.site).upper()
        unique_sites.add(site)
        enzymes[name] = {
            "site": site,
            "size": int(enzyme.size),
            "fst5": int(enzyme.fst5),
            "fst3": int(enzyme.fst3),
            "scd5": int(enzyme.scd5) if enzyme.scd5 is not None else None,
            "scd3": int(enzyme.scd3) if enzyme.scd3 is not None else None,
            "ovhg": int(enzyme.ovhg) if enzyme.ovhg is not None else 0,
            "is_palindromic": bool(enzyme.is_palindromic()),
        }

    return {
        "metadata": {
            "source": "REBASE via Bio.Restriction.CommOnly",
            "citation": (
                "Roberts RJ, Vincze T, Posfai J, Macelis D. "
                "REBASE: a database for DNA restriction and modification: enzymes, genes and genomes. "
                "Nucleic Acids Research, 2023; 51(D1):D629-D630. https://rebase.neb.com"
            ),
            "biopython_version": Bio.__version__,
            "enzyme_count": len(enzymes),
            "unique_site_count": len(unique_sites),
        },
        "enzymes": enzymes,
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Build seqmatch's compact REBASE commercial restriction enzyme JSON table."
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=DEFAULT_OUTPUT,
        help=f"Output JSON path (default: {DEFAULT_OUTPUT})",
    )
    args = parser.parse_args()

    table = build_rebase_table()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8") as fh:
        json.dump(table, fh, indent=2, sort_keys=True)
        fh.write("\n")

    meta = table["metadata"]
    size_kb = args.output.stat().st_size / 1024
    print(
        f"Wrote {args.output} ({size_kb:.1f} KB): "
        f"{meta['enzyme_count']} commercial enzymes across {meta['unique_site_count']} unique IUPAC sites "
        f"(Biopython {meta['biopython_version']})."
    )


if __name__ == "__main__":
    main()
