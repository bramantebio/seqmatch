"""Exception hierarchy for seqmatch."""


class SeqMatchError(Exception):
    """Base exception for seqmatch errors."""


class AutomatonError(SeqMatchError):
    """Errors related to automaton operations."""


class PrimerBindingError(SeqMatchError):
    """Errors related to primer binding operations."""


class RestrictionSiteError(SeqMatchError):
    """Errors related to restriction site operations."""
