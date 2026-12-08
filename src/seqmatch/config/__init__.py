"""Configuration management for seqmatch."""

from seqmatch.config.automaton import AutomatonConfig
from seqmatch.config.functions import get_standard_automaton_path, register_custom_automaton
from seqmatch.config.resources import get_resource_dir, initialize_resources

__all__ = [
    "AutomatonConfig",
    "config",
    "get_resource_dir",
    "get_standard_automaton_path",
    "initialize_resources",
    "register_custom_automaton",
]

config = AutomatonConfig()
