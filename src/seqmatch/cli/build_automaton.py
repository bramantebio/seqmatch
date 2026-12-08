"""CLI entry point for managing seqmatch automatons."""

import typer

from .commands.build import build_automaton
from .commands.build_defaults import build_defaults
from .commands.list import list_automatons

app = typer.Typer(help="Manage seqmatch pattern automatons.")
app.command(name="build")(build_automaton)
app.command(name="list")(list_automatons)
app.command(name="build-defaults")(build_defaults)


if __name__ == "__main__":
    app()
