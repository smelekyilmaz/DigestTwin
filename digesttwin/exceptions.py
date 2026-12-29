"""Custom exception classes for DigestTwin.

Messages passed to these exceptions are shown to the user, so they are
written in Turkish; class names and docstrings stay in English.
"""


class DigestTwinError(Exception):
    """Base class for all DigestTwin errors."""


class SequenceError(DigestTwinError):
    """Invalid or unreadable DNA sequence input (FASTA/plain text)."""


class EnzymeError(DigestTwinError):
    """Unknown enzyme name or invalid enzyme selection."""


class ConfigError(DigestTwinError):
    """Missing, unparsable or incomplete configuration file."""


class SearchLimitError(DigestTwinError):
    """Search space larger than the allowed limit for exhaustive search."""


class NoCuttingEnzymeError(DigestTwinError):
    """No catalogue enzyme cuts the DNA: there is no valid combination to recommend."""


class ImageError(DigestTwinError):
    """Unreadable, unsupported or too large gel image, or invalid label file."""


class CalibrationError(DigestTwinError):
    """Ladder calibration cannot be computed (too few points, count mismatch, non-monotonic)."""
