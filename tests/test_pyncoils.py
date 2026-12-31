import gzip
from pathlib import Path

import pytest

import pyncoils

HERE = Path(__file__).parent


def read_fasta(name):
    lines = (HERE / name).read_text().splitlines()
    return "".join(line for line in lines if not line.startswith(">"))


# Segments given by the original ncoils (2002)
@pytest.mark.parametrize(
    "window, weighted, expected",
    [
        (14, False, [(30, 50), (80, 100)]),
        (14, True, [(30, 50), (80, 100)]),
        (21, False, [(30, 57), (66, 100)]),
        (21, True, [(30, 57), (80, 100)]),
        (28, False, [(23, 57), (66, 100)]),
        (28, True, [(23, 57), (66, 100)]),
    ],
)
def test_1srya(window, weighted, expected):
    result = pyncoils.search(read_fasta("1srya.fasta"), window, weighted)
    assert list(result.segments) == expected


def test_result():
    sequence = read_fasta("C04A11.3.fasta")
    result = pyncoils.search(sequence)
    assert result.segments[0] == pyncoils.Segment(start=832, end=856)
    assert result.segments[-1] == pyncoils.Segment(start=1137, end=1183)
    assert len(result.segments) == 7
    assert (
        len(result.probabilities)
        == len(result.scores)
        == len(result.heptads)
        == len(sequence)
    )


def test_lower_case():
    sequence = read_fasta("1srya.fasta")
    assert pyncoils.search(sequence.lower()) == pyncoils.search(sequence)


def test_segment_at_sequence_end():
    assert pyncoils.search("LEKELEK" * 5).segments == ((1, 35),)


@pytest.mark.parametrize("sequence", ["", "MKV", "X" * 40])
def test_nothing_to_score(sequence):
    result = pyncoils.search(sequence)
    assert result.segments == ()
    assert result.heptads == "x" * len(sequence)


def test_no_nan():
    # The original program returns NaN for the E
    result = pyncoils.search("X" * 32 + "E" + "X" * 30, window=28)
    assert result.probabilities[32] == pytest.approx(1)


def test_invalid_arguments():
    with pytest.raises(ValueError, match="window"):
        pyncoils.search("MKV", window=20)
    with pytest.raises(ValueError, match="position 4"):
        pyncoils.search("MKV\nLLE")


@pytest.mark.parametrize("threads", [1, 4])
def test_search_many(threads):
    sequence = read_fasta("C04A11.3.fasta")
    # Different lengths, including empty, and more than one batch
    records = [(str(i), sequence[i : 4 * i]) for i in range(300)]
    results = list(
        pyncoils.search_many(iter(records), threads, window=28, weighted=True)
    )
    assert results == [(h, s, pyncoils.search(s, 28, True)) for h, s in records]


def test_search_many_no_records():
    assert list(pyncoils.search_many([])) == []


def test_search_many_is_lazy():
    def endless():
        while True:
            yield "x", "LEKELEK" * 5

    results = pyncoils.search_many(endless(), threads=2)
    assert next(results)[2].segments == ((1, 35),)
    results.close()


def test_search_many_invalid_sequence():
    with pytest.raises(ValueError, match="position 4 of sequence 'MKV1"):
        list(pyncoils.search_many([("a", "MKV"), ("b", "MKV1")], threads=2))


@pytest.mark.parametrize("opener", [open, gzip.open])
def test_read_fasta(tmp_path, opener):
    path = tmp_path / "sequences"
    with opener(path, "wt") as file:
        file.write(">a first one\nMKV\nLLE\n\n>b\n>c\nMK")  # no final newline
    expected = [("a first one", "MKVLLE"), ("b", ""), ("c", "MK")]
    assert list(pyncoils.read_fasta(path)) == expected


def test_read_fasta_invalid(tmp_path):
    path = tmp_path / "sequences"
    path.write_text("MKV\n")
    with pytest.raises(ValueError, match="not a FASTA"):
        list(pyncoils.read_fasta(path))
