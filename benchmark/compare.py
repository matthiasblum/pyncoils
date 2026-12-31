#!/usr/bin/env python3
"""
Compare the predictions and speed of the original ncoils and pyncoils.

The 2002 version of ncoils must be in the PATH, and the COILSDIR environment
variable must be set to the directory that contains new.mat.
"""

import argparse
import shutil
import subprocess
import sys
import tempfile
from itertools import islice
from time import perf_counter

import pyncoils

SETTINGS = [(win, weighted) for win in (14, 21, 28) for weighted in (False, True)]
MAX_REPORTED = 10  # differences printed in detail (all of them are counted)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("fasta", help="protein sequences (can be gzipped)")
    args = parser.parse_args()

    ncoils = shutil.which("ncoils")
    if ncoils is None:
        sys.exit("error: ncoils not found in the PATH")

    records = list(pyncoils.read_fasta(args.fasta))
    if not records:
        sys.exit("error: no sequences found")

    residues = sum(len(seq) for _, seq in records)

    reported = 0
    # For each setting: ncoils time, pyncoils time, NaN, different residues
    totals = []
    with tempfile.TemporaryFile("w+") as fasta:
        for header, sequence in records:
            fasta.write(f">{header}\n")
            for i in range(0, len(sequence), 60):
                fasta.write(f"{sequence[i : i + 60]}\n")
        fasta.flush()

        for window, weighted in SETTINGS:
            ncoils_time, pyncoils_time, nans, differences = compare(
                records, fasta, window, weighted
            )
            different = sum(count for _, count, _, _ in differences)
            totals.append((ncoils_time, pyncoils_time, nans, different))
            for name, count, expected, observed in differences:
                reported += 1
                if reported <= MAX_REPORTED:
                    print(
                        f"{name}, window {window}, weighted {weighted}: "
                        f"{count} different residues, the first being:"
                    )
                    print(f"  ncoils    {expected}")
                    print(f"  pyncoils  {observed}")

    print(f"#{len(records):,} sequences, {residues:,} residues")
    print("#window  weighted   different  ncoils NaN  ncoils (s)  pyncoils (s)")
    for (window, weighted), (time1, time2, nans, different) in zip(SETTINGS, totals):
        print(
            f"{window:>6}  {'yes' if weighted else 'no':>8}  {different:>10,}"
            f"  {nans:>10,}  {time1:>10.2f}  {time2:>12.2f}"
        )

    return 1 if any(total[3] for total in totals) else 0


def compare(records, fasta, window, weighted):
    """Return (ncoils time, pyncoils time, NaN count, differences)."""
    command = ["ncoils", "-win", str(window)] + (["-w"] if weighted else [])
    pyncoils_time = 0.0
    nans = 0
    differences = []
    # The output is about 45 bytes per residue: keep it on disk, not in memory
    with tempfile.TemporaryFile("w+") as output:
        fasta.seek(0)
        start = perf_counter()
        process = subprocess.run(
            command, stdin=fasta, stdout=output, stderr=subprocess.PIPE, text=True
        )
        ncoils_time = perf_counter() - start
        if process.returncode != 0:
            raise RuntimeError(f"ncoils failed: {process.stderr.strip()}")

        output.seek(0)
        for name, seq in records:
            start = perf_counter()
            result = pyncoils.search(seq, window, weighted)
            pyncoils_time += perf_counter() - start

            # Drop the last two columns (Gcc and Gg), which pyncoils does not return
            expected = [
                line.partition(" (")[0] for line in islice(output, len(seq))
            ]
            if len(expected) != len(seq):
                raise RuntimeError(f"ncoils output ends before the end of {name}")
            observed = [
                f"{i:4d} {aa} {heptad} {score:7.3f} {probability:7.3f}"
                for i, (aa, heptad, score, probability) in enumerate(
                    zip(seq, result.heptads, result.scores, result.probabilities), 1
                )
            ]
            if expected == observed:
                continue

            pairs = []
            for e, o in zip(expected, observed):
                if e == o:
                    continue
                # Known difference: pyncoils gives a probability where ncoils gives NaN
                if e.endswith("nan") and not o.endswith("nan"):
                    nans += 1
                    if e.split()[:-1] == o.split()[:-1]:
                        continue
                pairs.append((e, o))
            if pairs:
                differences.append((name, len(pairs), *pairs[0]))

        if output.readline():
            raise RuntimeError("ncoils returned more lines than residues")

    return ncoils_time, pyncoils_time, nans, differences


if __name__ == "__main__":
    sys.exit(main())
