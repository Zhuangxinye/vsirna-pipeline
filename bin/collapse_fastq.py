#!/usr/bin/env python3
"""Collapse filtered small-RNA FASTQ reads into miRDeep2-compatible FASTA."""

from __future__ import annotations

import argparse
import gzip
import re
import sys
from collections import Counter
from pathlib import Path
from typing import TextIO

DNA = re.compile(r"^[ACGTN]+$")


def open_text(path: Path) -> TextIO:
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def read_fastq(path: Path):
    with open_text(path) as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            sequence = handle.readline()
            plus = handle.readline()
            quality = handle.readline()
            if not sequence or not plus or not quality:
                raise ValueError(f"Truncated FASTQ record in {path}")
            if not header.startswith("@") or not plus.startswith("+"):
                raise ValueError(f"Invalid FASTQ record in {path}: {header.rstrip()!r}")
            sequence = sequence.strip().upper().replace("U", "T")
            if len(sequence) != len(quality.strip()):
                raise ValueError(f"Sequence/quality length mismatch in {path}: {header.rstrip()!r}")
            if not DNA.fullmatch(sequence):
                raise ValueError(f"Non-IUPAC DNA base in {path}: {header.rstrip()!r}")
            yield sequence


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Filtered FASTQ or FASTQ.GZ")
    parser.add_argument("output", type=Path, help="Collapsed FASTA output")
    parser.add_argument("--sample", required=True, help="Sample identifier embedded in FASTA IDs")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", args.sample):
        raise ValueError("--sample may contain only letters, digits, '.', '_' and '-'")

    counts = Counter(read_fastq(args.input))
    if not counts:
        raise ValueError(f"No reads found in {args.input}")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w") as handle:
        for index, (sequence, count) in enumerate(
            sorted(counts.items(), key=lambda item: (-item[1], item[0])), start=1
        ):
            handle.write(f">{args.sample}_{index}_x{count}\n{sequence}\n")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        raise SystemExit(1)
