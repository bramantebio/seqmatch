"""Command for building individual automatons."""

from __future__ import annotations

import json
import shutil
from pathlib import Path
from typing import Any, Dict, List, Optional

import ahocorasick
import typer
from rich.console import Console

from seqmatch.config.automaton import AutomatonConfig
from seqmatch.core.automaton import AutomatonManager

from ..utils.metadata import create_metadata, update_automaton_metadata
from ..utils.pattern_loader import load_patterns

console = Console()


def build_automaton(
    pattern_file: Path = typer.Argument(
        ...,
        exists=True,
        dir_okay=False,
        help="Pattern file path (.json, .tsv, .txt, .pkl, .json.gz, .pkl.gz)",
    ),
    name: str = typer.Argument(
        ...,
        help="Name for the automaton (e.g., 'restriction')",
    ),
    description: Optional[str] = typer.Option(None, "--desc", "-d", help="Description of the automaton"),
    version: str = typer.Option("1.0.0", "--version", "-v", help="Version of the automaton"),
    properties: Optional[List[str]] = typer.Option(None, "--prop", help="Additional properties in key=value format"),
    properties_file: Optional[Path] = typer.Option(
        None,
        "--props-file",
        help="JSON file containing properties (overridden by --prop)",
        exists=True,
        dir_okay=False,
    ),
    output_dir: Optional[Path] = typer.Option(
        None,
        "--output-dir",
        "-o",
        dir_okay=True,
        file_okay=False,
        help="Custom output directory (default: package data dir)",
    ),
    force: bool = typer.Option(False, "--force", "-f", help="Overwrite existing automaton if it exists"),
    no_compress: bool = typer.Option(False, "--no-compress", help="Disable gzip compression of the output file"),
    allow_pickle: bool = typer.Option(
        False,
        "--allow-pickle",
        help="Allow loading pickle pattern files (use only for trusted local files)",
    ),
    debug: bool = typer.Option(False, "--debug", help="Show debug information"),
) -> None:
    """Build an automaton from a pattern file."""
    try:
        config = AutomatonConfig()
        target_dir = output_dir if output_dir is not None else config.get_package_root_dir() / config.AUTOMATON_DIR
        target_dir.mkdir(parents=True, exist_ok=True)

        if debug:
            console.print(f"[blue]Pattern file: {pattern_file}")
            console.print(f"[blue]Output directory: {target_dir}")

        suffix = ".pkl" if no_compress else ".pkl.gz"
        output_path = target_dir / f"{name}{suffix}"
        if output_path.exists() and not force:
            console.print(f"[yellow]Automaton already exists at {output_path}. Use --force to overwrite.[/]")
            raise typer.Exit(1)

        patterns = load_patterns(pattern_file, allow_pickle=allow_pickle)

        # Merge properties from lowest to highest precedence:
        # sidecar {name}.properties.json < --props-file < --prop CLI flags.
        merged_properties: Dict[str, Any] = {}
        sidecar_properties_path = pattern_file.parent / f"{name}.properties.json"
        if sidecar_properties_path.exists():
            with sidecar_properties_path.open(encoding="utf-8") as fh:
                merged_properties.update(json.load(fh))

        if properties_file is not None:
            with properties_file.open(encoding="utf-8") as fh:
                merged_properties.update(json.load(fh))

        if properties:
            for prop in properties:
                if "=" in prop:
                    key, value = prop.split("=", 1)
                    merged_properties[key.strip()] = value.strip()

        automaton = AutomatonManager.build_automaton(patterns)
        if not isinstance(automaton, ahocorasick.Automaton):
            raise ValueError("Cannot serialize non-Aho-Corasick automaton to pickle; store JSON patterns instead.")

        AutomatonManager.serialize_automaton(automaton, output_path, compress=not no_compress)

        metadata = create_metadata(
            name=name,
            pattern_file=pattern_file,
            output_path=output_path,
            description=description,
            version=version,
            properties=merged_properties,
        )

        if output_dir is not None:
            update_automaton_metadata(name, metadata, metadata_dir=output_dir)
        else:
            update_automaton_metadata(name, metadata)
            patterns_dir = config.get_package_root_dir() / config.PATTERN_DIR
            patterns_dir.mkdir(parents=True, exist_ok=True)
            dest_pattern_file = patterns_dir / pattern_file.name
            if not dest_pattern_file.exists() or pattern_file.resolve() != dest_pattern_file.resolve():
                shutil.copy2(pattern_file, dest_pattern_file)

        console.print(f"[bold green]Built automaton {name} -> {output_path}[/]")

    except typer.Exit:
        raise
    except Exception as exc:
        console.print(f"[bold red]Error:[/] {exc}")
        raise typer.Exit(1) from exc
