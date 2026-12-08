# seqmatch

Fast DNA sequence pattern matching and REBASE commercial restriction enzyme site finding in Python, powered by Aho-Corasick automatons.

Part of the Bramante `seq` suite — built by **Bramante Biologics** ([bramantebio.com](https://bramantebio.com)) · [Cloning Tools](https://bramantebio.com/tools/cloning).

## Why `seqmatch`

- **Single-pass Aho-Corasick speed:** Scans all 623 commercial REBASE restriction enzymes (234 unique IUPAC recognition motifs) across an entire plasmid in milliseconds—zero per-enzyme regex loops and zero external binaries required.
- **Auditable, pickle-free REBASE catalog:** Ships as a compact, Python-version-independent JSON table built in ~5 ms on first load, cached in memory, and reproducible from `scripts/build_rebase_automaton.py`.
- **Exact circular and degenerate-enzyme handling:** Handles linear and circular topologies including sites and cleavage cuts straddling circular origin `0`, degenerate palindromes (`BglI`, `SfiI`, `AvaI`), asymmetric Type IIS enzymes on both strands (`BsaI`, `BsmBI`, `BbsI`, `Esp3I`, `SapI`), and dual-cutting Type IIB enzymes (`BcgI`)—verified to 100% agreement against `Bio.Restriction.Analysis` across all 623 commercial enzymes on circular and linear pUC19.
- **Strictly typed with optional primer alignment:** Frozen, `mypy --strict` `RestrictionSite` and `SequenceMatch` models, plus optional `seqmatch[primers]` support for Bowtie2 / BLASTN alignments and `primer3-py` thermodynamics.

## Installation

```bash
pip install seqmatch
```

With optional primer thermodynamics (`primer3-py`):

```bash
pip install "seqmatch[primers]"
```

Using `uv`:

```bash
uv add seqmatch
```

## Quickstart

### Find restriction enzyme sites

```python
import seqmatch

plasmid = "ACGTGAATTCGGTCTCNNNNNAGGCCCTTTCGTC"

# Find specific enzymes on a circular or linear sequence
sites = seqmatch.find_restriction_sites(
    sequence=plasmid,
    topology="circular",
    names=["EcoRI", "BsaI"],
)

for site in sites:
    print(
        f"{site.enzyme_name}: {site.recognition_sequence} "
        f"[{site.start}:{site.end}] strand={site.strand} cuts={site.cut_positions}"
    )

# Find all commercial REBASE sites and inspect unique cutters
all_sites = seqmatch.find_restriction_sites(sequence=plasmid, topology="circular")
unique = seqmatch.get_unique_cutters(all_sites)
```

### DNA utilities (full IUPAC support)

```python
from seqmatch import expand_iupac, is_palindromic, reverse_complement

reverse_complement("ATGCRYMKWSBDHVN")  # "NBDHVSWMKRYGCAT"
is_palindromic("CYCGRG")  # True (AvaI)
is_palindromic("GGTCTC")  # False (BsaI)
expand_iupac("CYCGRG")  # ["CCCGAG", "CCCGGG", "CTCGAG", "CTCGGG"]
```

### General Aho-Corasick pattern matching

```python
from seqmatch.core import AutomatonManager, SequenceTopology
from seqmatch.core.search import SequenceMatcher

automaton = AutomatonManager.build_automaton(
    {
        "GAATTC": ["EcoRI"],
        "GGTCTC": ["BsaI"],
    }
)

matches = SequenceMatcher.find_matches(
    sequence="TTTGAATTCGAGACCTTT",
    automaton=automaton,
    topology=SequenceTopology.LINEAR,
)
```

## Public API Overview

- **Restriction analysis:** `find_restriction_sites`, `find_sites`, `RestrictionSite`, `compute_cut_positions`, `analyze_sites`, `get_unique_cutters`, `get_common_enzymes`, `find_non_cutters`, `group_sites_by_enzyme`, `get_cut_frequency_map`, `filter_sites_by_cut_frequency`, `filter_unique_positions`, `find_enzymes_cutting_between`
- **Core pattern matching:** `find_patterns`, `count_matches`, `group_by_count`, `SequenceMatch`, `SequenceTopology`
- **DNA utilities:** `reverse_complement`, `is_palindromic`, `expand_iupac`
- **Optional primer alignment (`[primers]` + external `bowtie2`/`blastn`):** `find_primer_binding_sites`, `find_primer_binding_sites_bowtie`, `find_primer_binding_sites_blastn`, `PrimerBindingSite`, `PrimerPair`

## REBASE Attribution & Reproducibility

Restriction enzyme recognition sequences and cleavage offsets are sourced from **REBASE** (The Restriction Enzyme Database) via Biopython's `Bio.Restriction.CommOnly` commercial enzyme table (Biopython is dual-licensed under the Biopython License Agreement and the 3-Clause BSD License):

> Roberts RJ, Vincze T, Posfai J, Macelis D. *REBASE: a database for DNA restriction and modification: enzymes, genes and genomes.* **Nucleic Acids Research**, 2023; 51(D1):D629–D630. https://doi.org/10.1093/nar/gkac975 · https://rebase.neb.com

To regenerate `src/seqmatch/resources/restriction/patterns/rebase_commercial.json` from your installed Biopython version:

```bash
uv run python scripts/build_rebase_automaton.py
```

## Development

```bash
uv sync --python 3.12
uv run pytest -v
uv run ruff check .
uv run ruff format --check .
uv run mypy --strict src
```

## License

MIT License — Copyright (c) 2026 Bramante Biologics Corporation. See [LICENSE](LICENSE).
