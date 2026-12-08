"""Command for listing available automatons and built-in pattern tables."""

from __future__ import annotations

from typing import Optional

import typer
from rich.console import Console
from rich.table import Table

from seqmatch.config import AutomatonConfig
from seqmatch.core.automaton import AutomatonManager

console = Console()


def list_automatons(
    pattern: Optional[str] = typer.Option(None, "--pattern", "-p", help="Filter by name pattern"),
    show_properties: bool = typer.Option(False, "--properties", help="Show additional properties"),
    allow_pickle: bool = typer.Option(
        False,
        "--allow-pickle",
        help="Allow loading pickle automatons to count entries (use only for trusted local files)",
    ),
) -> None:
    """List available built-in pattern tables and prebuilt automatons."""
    try:
        config = AutomatonConfig()
        discovered = config.discover_automatons()
        names = sorted(discovered.keys())
        if pattern:
            names = [name for name in names if pattern.lower() in name.lower()]

        if not names:
            console.print("[yellow]No automatons found[/]")
            return

        table = Table(title="Available Automatons")
        table.add_column("Name", style="cyan")
        table.add_column("Format", style="green")
        table.add_column("Entries", style="green")
        table.add_column("Description", style="blue")

        for name in names:
            info = discovered[name]
            try:
                automaton_path = config.get_automaton_path(name)
                automaton = AutomatonManager.load_automaton(automaton_path, allow_pickle=allow_pickle)
                entry_count = str(len(automaton))
            except Exception:
                entry_count = "?"

            description = str(info.get("description", "-"))
            fmt = str(info.get("format", "-"))
            table.add_row(name, fmt, entry_count, description)

        console.print(table)

        if show_properties:
            for name in names:
                props = discovered[name].get("properties")
                if isinstance(props, dict) and props:
                    console.print(f"\n[cyan]{name}[/] properties:")
                    for key, value in props.items():
                        console.print(f"  - {key}: {value}")

    except Exception as exc:
        console.print(f"[bold red]Error:[/] {exc}")
        raise typer.Exit(1) from exc
