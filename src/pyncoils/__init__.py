import re
from typing import NamedTuple

from ._ncoils import predict as _predict

__all__ = ["Result", "Segment", "search"]

_INVALID = re.compile(r"[^A-Za-z*-]")


class Segment(NamedTuple):
    """A predicted coiled coil. Positions are 1-based and inclusive."""
    start: int
    end: int


class Result(NamedTuple):
    """Prediction for one sequence, with one value per residue."""
    segments: tuple[Segment, ...]
    probabilities: tuple[float, ...]
    scores: tuple[float, ...]
    heptads: str  # position in the heptad repeat (a-g), or x if not scored


def search(
    sequence: str,
    window: int = 21,
    weighted: bool = False,
    threshold: float = 0.5,
) -> Result:
    """Predict coiled coils in a protein sequence.

    sequence:  residues, in upper or lower case. Characters other than the 20
               standard amino acids keep their position but are not scored.
    window:    14, 21 or 28 residues.
    weighted:  give heptad positions a and d the same total weight as
               b, c, e, f and g (the -w option of ncoils).
    threshold: minimum probability of the residues in a segment.
    """
    invalid = _INVALID.search(sequence)
    if invalid:
        raise ValueError(
            f"invalid character {invalid.group()!r} at position {invalid.start() + 1}"
        )

    scores, probabilities, heptads = _predict(
        sequence.upper().encode("ascii"), window, weighted
    )

    segments = []
    start = None
    for i, p in enumerate(probabilities):
        if p >= threshold:
            if start is None:
                start = i
        elif start is not None:
            segments.append(Segment(start + 1, i))
            start = None

    if start is not None:
        segments.append(Segment(start + 1, len(probabilities)))

    return Result(tuple(segments), probabilities, scores, heptads)
