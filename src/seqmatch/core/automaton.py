"""Aho-Corasick and hybrid IUPAC automaton management for seqmatch."""

from __future__ import annotations

import gzip
import json
import pickle
import re
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, Iterator, List, Optional, Protocol, Tuple, Union, cast, runtime_checkable

import ahocorasick

from seqmatch.utils.dna import IUPAC_BASES, expand_iupac, is_palindromic, iupac_expansion_size

#: Maximum expansion size placed directly into the Aho-Corasick trie.
#: Larger gapped IUPAC sites (e.g. XcmI's 262,144 expansions) use compiled lookahead regexes,
#: keeping automaton build time under ~5 ms with zero pickle files.
DEFAULT_EXPANSION_THRESHOLD = 256


@dataclass(frozen=True)
class EnzymeMetadata:
    """REBASE cleavage and recognition metadata for a restriction enzyme."""

    site: str
    size: int
    fst5: int
    fst3: int
    scd5: Optional[int]
    scd3: Optional[int]
    ovhg: int
    is_palindromic: bool


@runtime_checkable
class AutomatonLike(Protocol):
    """Duck-typed protocol matching ``ahocorasick.Automaton`` search iteration."""

    def iter(self, string: str) -> Iterator[Tuple[int, Tuple[str, List[str]]]]: ...

    def __len__(self) -> int: ...

    def __contains__(self, key: str) -> bool: ...


def _iupac_to_regex(site: str) -> re.Pattern[str]:
    """Compile a lookahead regex matching an IUPAC recognition motif (allowing overlaps)."""
    parts = [f"[{IUPAC_BASES[base]}]" if len(IUPAC_BASES[base]) > 1 else base for base in site.upper()]
    return re.compile(f"(?=({''.join(parts)}))")


class HybridAutomaton:
    """Fast hybrid matcher combining an Aho-Corasick trie with compiled gapped-IUPAC regexes.

    Implements the same ``.iter(sequence)`` interface as ``ahocorasick.Automaton`` so it
    can be used transparently by :class:`~seqmatch.core.search.SequenceMatcher`, while
    building in ~5 ms from a compact JSON enzyme table instead of shipping multi-MB pickles.
    """

    def __init__(
        self,
        automaton: ahocorasick.Automaton,
        gapped_patterns: List[Tuple[str, re.Pattern[str], List[str]]],
        enzyme_metadata: Optional[Dict[str, EnzymeMetadata]] = None,
    ) -> None:
        self._automaton = automaton
        self._gapped_patterns = gapped_patterns
        self.enzyme_metadata: Optional[Dict[str, EnzymeMetadata]] = enzyme_metadata
        self._gapped_sites = {site for site, _, _ in gapped_patterns}

    def iter(self, string: str) -> Iterator[Tuple[int, Tuple[str, List[str]]]]:
        """Yield ``(end_idx, (matched_concrete_pattern, names))`` pairs."""
        for end_idx, value in self._automaton.iter(string):
            yield int(end_idx), cast(Tuple[str, List[str]], value)

        for _site, regex, names in self._gapped_patterns:
            for match in regex.finditer(string):
                matched = match.group(1)
                yield match.start() + len(matched) - 1, (matched, names)

    def __len__(self) -> int:
        return len(self._automaton) + len(self._gapped_patterns)

    def __contains__(self, key: str) -> bool:
        upper = key.upper()
        if upper in self._automaton or upper in self._gapped_sites:
            return True
        return any(
            len(upper) == len(site) and rx.match(upper) is not None for site, rx, _names in self._gapped_patterns
        )

    @classmethod
    def from_rebase_dict(
        cls,
        data: Dict[str, Any],
        expansion_threshold: int = DEFAULT_EXPANSION_THRESHOLD,
    ) -> "HybridAutomaton":
        """Build a :class:`HybridAutomaton` from the ``rebase_commercial.json`` schema."""
        raw_enzymes = data.get("enzymes")
        if not isinstance(raw_enzymes, dict) or not raw_enzymes:
            raise ValueError("Invalid REBASE JSON: missing non-empty 'enzymes' mapping.")

        enzyme_metadata: Dict[str, EnzymeMetadata] = {}
        site_to_names: Dict[str, List[str]] = {}

        for name, entry in raw_enzymes.items():
            site = str(entry["site"]).upper()
            meta = EnzymeMetadata(
                site=site,
                size=int(entry.get("size", len(site))),
                fst5=int(entry["fst5"]),
                fst3=int(entry["fst3"]),
                scd5=int(entry["scd5"]) if entry.get("scd5") is not None else None,
                scd3=int(entry["scd3"]) if entry.get("scd3") is not None else None,
                ovhg=int(entry.get("ovhg", 0)),
                is_palindromic=bool(entry.get("is_palindromic", is_palindromic(site))),
            )
            enzyme_metadata[name] = meta
            site_to_names.setdefault(site, []).append(name)

        return cls.from_iupac_patterns(
            site_to_names,
            enzyme_metadata=enzyme_metadata,
            expansion_threshold=expansion_threshold,
        )

    @classmethod
    def from_iupac_patterns(
        cls,
        pattern_to_names: Dict[str, List[str]],
        enzyme_metadata: Optional[Dict[str, EnzymeMetadata]] = None,
        expansion_threshold: int = DEFAULT_EXPANSION_THRESHOLD,
    ) -> "HybridAutomaton":
        """Build a :class:`HybridAutomaton` from a mapping of IUPAC patterns to names."""
        if not pattern_to_names:
            raise ValueError("Patterns are empty. Automaton cannot be built.")

        ac_map: Dict[str, List[str]] = {}
        gapped_patterns: List[Tuple[str, re.Pattern[str], List[str]]] = []

        for pattern, names in pattern_to_names.items():
            if not names:
                continue
            upper = pattern.upper()
            exp_size = iupac_expansion_size(upper)
            if exp_size <= expansion_threshold:
                for concrete in expand_iupac(upper):
                    existing = ac_map.setdefault(concrete, [])
                    for name in names:
                        if name not in existing:
                            existing.append(name)
            else:
                gapped_patterns.append((upper, _iupac_to_regex(upper), list(names)))

        automaton = ahocorasick.Automaton()
        for concrete, names in ac_map.items():
            automaton.add_word(concrete, (concrete, names))
        automaton.make_automaton()

        return cls(
            automaton=automaton,
            gapped_patterns=gapped_patterns,
            enzyme_metadata=enzyme_metadata,
        )


AutomatonType = Union[ahocorasick.Automaton, HybridAutomaton]


def _load_json_file(path: Path) -> Any:
    if path.name.endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8") as fh:
            return json.load(fh)
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def _require_allow_pickle(path: Path, allow_pickle: bool) -> None:
    if not allow_pickle:
        raise ValueError(
            f"Refusing to deserialize pickle file '{path}' without allow_pickle=True. "
            "Pickle deserialization can execute arbitrary code; pass allow_pickle=True only "
            "for trusted local files, or store patterns in JSON format instead."
        )


@lru_cache(maxsize=16)
def _load_automaton_cached(
    resolved_path: str,
    mtime_ns: int,
    size: int,
    allow_pickle: bool = False,
) -> AutomatonType:
    """Load and cache an automaton from JSON or (opt-in) pickle, invalidated on file mtime/size change."""
    _ = (mtime_ns, size)
    path = Path(resolved_path)
    name_lower = path.name.lower()

    if name_lower.endswith(".json") or name_lower.endswith(".json.gz"):
        data = _load_json_file(path)
        if isinstance(data, dict) and "enzymes" in data and isinstance(data["enzymes"], dict):
            return HybridAutomaton.from_rebase_dict(data)
        if isinstance(data, dict):
            return HybridAutomaton.from_iupac_patterns(cast(Dict[str, List[str]], data))
        raise ValueError(f"Invalid JSON pattern format in {path}: expected mapping, got {type(data).__name__}")

    _require_allow_pickle(path, allow_pickle)
    if name_lower.endswith(".gz"):
        with gzip.open(path, "rb") as fh:
            loaded = pickle.load(fh)
    else:
        with path.open("rb") as fh:
            loaded = pickle.load(fh)

    if isinstance(loaded, (ahocorasick.Automaton, HybridAutomaton)):
        return loaded
    if isinstance(loaded, tuple) and loaded and isinstance(loaded[0], dict):
        return AutomatonManager.build_automaton(cast(Dict[str, List[str]], loaded[0]))
    if isinstance(loaded, dict):
        return AutomatonManager.build_automaton(cast(Dict[str, List[str]], loaded))
    raise ValueError(f"Unsupported serialized automaton object in {path}: {type(loaded).__name__}")


class AutomatonManager:
    """Manages creation, serialization, and cached loading of pattern automatons."""

    @staticmethod
    def build_automaton(
        patterns: Union[Path, Dict[str, List[str]], ahocorasick.Automaton, HybridAutomaton],
        allow_pickle: bool = False,
    ) -> AutomatonType:
        """Build an Aho-Corasick (or hybrid IUPAC) automaton from a dict, file path, or automaton.

        Security:
            When ``patterns`` is a non-JSON file path (``.pkl`` / ``.pkl.gz``), pickle
            deserialization is disabled by default because untrusted pickle files can
            execute arbitrary code. Pass ``allow_pickle=True`` only for trusted local files.
        """
        if isinstance(patterns, (ahocorasick.Automaton, HybridAutomaton)):
            return patterns

        if isinstance(patterns, Path):
            name_lower = patterns.name.lower()
            if name_lower.endswith(".json") or name_lower.endswith(".json.gz"):
                data = _load_json_file(patterns)
                if isinstance(data, dict) and "enzymes" in data and isinstance(data["enzymes"], dict):
                    return HybridAutomaton.from_rebase_dict(data)
                if isinstance(data, dict):
                    return HybridAutomaton.from_iupac_patterns(cast(Dict[str, List[str]], data))
                raise ValueError(f"Invalid JSON pattern format: {type(data)}")

            _require_allow_pickle(patterns, allow_pickle)
            if name_lower.endswith(".gz"):
                with gzip.open(patterns, "rb") as fh:
                    data = pickle.load(fh)
            else:
                with patterns.open("rb") as fh:
                    data = pickle.load(fh)

            if isinstance(data, (ahocorasick.Automaton, HybridAutomaton)):
                return data
            if isinstance(data, tuple):
                pattern_to_names = data[0]
            else:
                pattern_to_names = data
        else:
            pattern_to_names = patterns

        if not isinstance(pattern_to_names, dict):
            raise ValueError(f"Invalid pattern format: {type(pattern_to_names)}")

        if not pattern_to_names:
            raise ValueError("Patterns are empty. Automaton cannot be built.")

        automaton = ahocorasick.Automaton()
        valid_patterns = {pattern: names for pattern, names in pattern_to_names.items() if names}
        for pattern, names in valid_patterns.items():
            automaton.add_word(pattern, (pattern, names))

        automaton.make_automaton()
        return automaton

    @staticmethod
    def serialize_automaton(automaton: ahocorasick.Automaton, path: Path, compress: bool = True) -> None:
        """Serialize an ``ahocorasick.Automaton`` to disk, optionally gzip-compressed."""
        suffix = ".gz" if compress and not str(path).endswith(".gz") else ""
        save_path = Path(str(path) + suffix)

        if compress:
            with gzip.open(save_path, "wb") as fh:
                pickle.dump(automaton, fh)
        else:
            with save_path.open("wb") as fh:
                pickle.dump(automaton, fh)

    @staticmethod
    def load_automaton(path: Path, allow_pickle: bool = False) -> AutomatonType:
        """Load an automaton from a JSON or (opt-in) pickle file (with in-memory caching).

        Security:
            Non-JSON files (``.pkl``, ``.pkl.gz``) use Python ``pickle`` deserialization,
            which can execute arbitrary code. They are rejected by default unless
            ``allow_pickle=True`` is passed explicitly for trusted local files.
        """
        resolved = path.resolve()
        stat = resolved.stat()
        return _load_automaton_cached(str(resolved), stat.st_mtime_ns, stat.st_size, allow_pickle=allow_pickle)

    @staticmethod
    def clear_cache() -> None:
        """Clear the in-memory automaton cache."""
        _load_automaton_cached.cache_clear()
