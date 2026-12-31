#!/usr/bin/env python3
"""Select random sequences from a FASTA file, and write them to stdout."""

import argparse
import random
import sys

import pyncoils


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument("fasta", help="sequences to select from (can be gzipped)")
    parser.add_argument(
        "--sample", type=int, default=5000, help="number of sequences to select"
    )
    parser.add_argument("--seed", type=int, default=1, help="random seed")
    args = parser.parse_args()

    records = list(pyncoils.read_fasta(args.fasta))
    if not 0 < args.sample <= len(records):
        parser.error(f"--sample must be between 1 and {len(records)}")

    random.seed(args.seed)
    # Sorted to keep the order of the input file
    for i in sorted(random.sample(range(len(records)), args.sample)):
        header, sequence = records[i]
        sys.stdout.write(f">{header}\n")
        for j in range(0, len(sequence), 60):
            sys.stdout.write(f"{sequence[j : j + 60]}\n")


if __name__ == "__main__":
    main()
