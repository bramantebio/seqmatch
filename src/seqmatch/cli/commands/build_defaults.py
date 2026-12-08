"""Command for validating or rebuilding default automatons."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List, Optional

import ahocorasick
import typer
from rich.console import Console

from seqmatch.config import AutomatonConfig
from seqmatch.core.automaton import AutomatonManager

from ..utils.metadata import create_metadata, update_automaton_metadata
from ..utils.pattern_loader import load_patterns

console = Console()


def build_defaults(
    pattern_dir: Optional[Path] = typer.Option(
        None,
        "--pattern-dir",
        "-p",
        exists=True,
        file_okay=False,
        help="Directory containing pattern files",
    ),
    output_dir: Optional[Path] = typer.Option(
        None,
        "--output-dir",
        "-o",
        file_okay=False,
        help="Output directory for automatons",
    ),
    description: Optional[str] = typer.Option(None, "--desc", "-d", help="Default description for all automatons"),
    version: str = typer.Option("1.0.0", "--version", "-v", help="Default version for all automatons"),
    properties: Optional[List[str]] = typer.Option(None, "--prop", help="Additional properties in key=value format"),
    properties_file: Optional[Path] = typer.Option(
        None,
        "--props-file",
        help="JSON file containing properties (overridden by --prop)",
        exists=True,
        dir_okay=False,
    ),
    force: bool = typer.Option(False, "--force", "-f", help="Force rebuild of all automatons"),
    no_compress: bool = typer.Option(False, "--no-compress", help="Disable gzip compression of output files"),
    allow_pickle: bool = typer.Option(
        False,
        "--allow-pickle",
        help="Allow loading pickle pattern files (use only for trusted local files)",
    ),
    debug: bool = typer.Option(False, "--debug", help="Show debug information"),
) -> None:
    """Validate built-in JSON pattern tables and optionally build pickle automatons."""
    try:
        config = AutomatonConfig()
        src_dir = pattern_dir if pattern_dir is not None else config.get_package_root_dir() / config.PATTERN_DIR
        dst_dir = output_dir if output_dir is not None else config.get_package_root_dir() / config.AUTOMATON_DIR
        if not src_dir.exists():
            src_dir.mkdir(parents=True, exist_ok=True)
        dst_dir.mkdir(parents=True, exist_ok=True)

        default_properties: Dict[str, Any] = {}
        if properties_file is not None:
            with properties_file.open(encoding="utf-8") as fh:
                default_properties.update(json.load(fh))
        if properties:
            for prop in properties:
                if "=" in prop:
                    key, value = prop.split("=", 1)
                    default_properties[key.strip()] = value.strip()

        pattern_files: List[Path] = []
        for ext in (".json", ".json.gz", ".pkl.gz", ".pkl"):
            for path in sorted(src_dir.glob(f"*{ext}")):
                if ".properties." in path.name or ".info." in path.name:
                    continue
                pattern_files.append(path)

        if not pattern_files:
            console.print("[red]No pattern files found![/]")
            return

        for pattern_file in pattern_files:
            name = pattern_file.name
            for ext in (".json.gz", ".pkl.gz", ".json", ".pkl"):
                if name.endswith(ext):
                    name = name[: -len(ext)]
                    break

            if pattern_file.name.endswith((".json", ".json.gz")):
                automaton = AutomatonManager.load_automaton(pattern_file)
                console.print(f"[bold green]Verified JSON pattern table {name} ({len(automaton):,} entries)[/]")
                continue

            suffix = ".pkl" if no_compress else ".pkl.gz"
            output_path = dst_dir / f"{name}{suffix}"
            if output_path.exists() and not force:
                if debug:
                    console.print(f"[yellow]Skipping {name} (already exists)[/]")
                continue

            patterns = load_patterns(pattern_file, allow_pickle=allow_pickle)
            built = AutomatonManager.build_automaton(patterns)
            if isinstance(built, ahocorasick.Automaton):
                AutomatonManager.serialize_automaton(built, output_path, compress=not no_compress)
                metadata = create_metadata(
                    name=name,
                    pattern_file=pattern_file,
                    output_path=output_path,
                    description=description,
                    version=version,
                    properties=dict(default_properties),
                )
                update_automaton_metadata(name, metadata, metadata_dir=output_dir)
                console.print(f"[bold green]Built {name} -> {output_path.name}[/]")

    except Exception as exc:
        console.print(f"[bold red]Error:[/] {exc}")
        raise typer.Exit(1) from exc
