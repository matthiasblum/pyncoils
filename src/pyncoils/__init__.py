import gzip
import re
from collections import deque
from collections.abc import Iterable, Iterator
from concurrent.futures import ThreadPoolExecutor
from itertools import islice
from os import PathLike
from typing import NamedTuple

from ._ncoils import predict as _predict

__all__ = ["Result", "Segment", "read_fasta", "search", "search_many"]

_INVALID = re.compile(r"[^A-Za-z*-]")
_BATCH_SIZE = 64  # sequences given to a thread at a time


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
    return _search([sequence], window, weighted, threshold)[0]


def search_many(
    records: Iterable[tuple[str, str]],
    threads: int = 1,
    window: int = 21,
    weighted: bool = False,
    threshold: float = 0.5,
) -> Iterator[tuple[str, str, Result]]:
    """Predict coiled coils in many sequences, using multiple threads.

    Takes (header, sequence) pairs, e.g. from read_fasta(), and yields
    (header, sequence, result) in the same order. Records are read as needed,
    so they do not have to fit in memory. Other arguments are as in search().
    """

    def run(batch):
        sequences = [sequence for _, sequence in batch]
        results = _search(sequences, window, weighted, threshold)
        return [(*record, result) for record, result in zip(batch, results)]

    records = iter(records)
    pending = deque()
    with ThreadPoolExecutor(threads) as executor:
        while True:
            while len(pending) < 2 * threads:
                batch = list(islice(records, _BATCH_SIZE))
                if not batch:
                    break
                pending.append(executor.submit(run, batch))
            if not pending:
                return
            yield from pending.popleft().result()


def read_fasta(path: str | PathLike) -> Iterator[tuple[str, str]]:
    """Yield (header, sequence) from a FASTA file, which can be gzipped.

    The header is the whole line, without the leading ">".
    """
    with open(path, "rb") as file:
        is_gzipped = file.read(2) == b"\x1f\x8b"

    header = None
    chunks = []
    with (gzip.open if is_gzipped else open)(path, "rt") as file:
        for line in file:
            line = line.strip()
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header = line[1:].strip()
                chunks = []
            elif line:
                if header is None:
                    raise ValueError(f"{path} is not a FASTA file")
                chunks.append(line)

    if header is not None:
        yield header, "".join(chunks)


def _search(sequences, window, weighted, threshold):
    encoded = []
    for sequence in sequences:
        invalid = _INVALID.search(sequence)
        if invalid:
            raise ValueError(
                f"invalid character {invalid.group()!r} at position "
                f"{invalid.start() + 1} of sequence {sequence[:20]!r}..."
            )
        encoded.append(sequence.upper().encode("ascii"))

    return [
        Result(_find_segments(probabilities, threshold), probabilities, scores, heptads)
        for scores, probabilities, heptads in _predict(encoded, window, weighted)
    ]


def _find_segments(probabilities, threshold):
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

    return tuple(segments)
