#!/usr/bin/env python3
"""Summarize miRDeep2 ARF mappings by virus, strand, length and 5' base."""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

COUNT_PATTERN = re.compile(r"_x([1-9][0-9]*)$")
DNA = re.compile(r"^[ACGTN]+$")


@dataclass(frozen=True)
class Alignment:
    read_id: str
    count: int
    length: int
    sequence: str
    reference_id: str
    strand: str


def parse_alignment(fields: list[str], path: Path, line_number: int) -> Alignment:
    # miRDeep2 ARF: read_id, read_length, read_start, read_end, read_sequence,
    # reference_id, reference_length, reference_start, reference_end,
    # reference_sequence, strand, mismatches, edit_string.
    if len(fields) < 13:
        raise ValueError(f"{path}:{line_number}: expected at least 13 tab-separated ARF columns")
    read_id, length_text, sequence, reference_id, strand = (
        fields[0], fields[1], fields[4].upper().replace("U", "T"), fields[5], fields[10]
    )
    count_match = COUNT_PATTERN.search(read_id)
    if not count_match:
        raise ValueError(
            f"{path}:{line_number}: read ID {read_id!r} lacks a terminal '_x<count>' abundance suffix"
        )
    try:
        length = int(length_text)
    except ValueError as error:
        raise ValueError(f"{path}:{line_number}: invalid read length {length_text!r}") from error
    if length != len(sequence) or not DNA.fullmatch(sequence):
        raise ValueError(f"{path}:{line_number}: invalid read sequence/length")
    if not reference_id or strand not in {"+", "-"}:
        raise ValueError(f"{path}:{line_number}: missing reference ID or invalid strand {strand!r}")
    return Alignment(read_id, int(count_match.group(1)), length, sequence, reference_id, strand)


def read_arf(path: Path):
    with path.open(newline="") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip() or line.startswith("#"):
                continue
            yield parse_alignment(line.rstrip("\n").split("\t"), path, line_number)


def sample_name(path: Path) -> str:
    name = path.name
    return name[:-4] if name.endswith(".arf") else path.stem


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", "-i", type=Path, nargs="+", required=True, help="One or more ARF files")
    parser.add_argument("--output", "-o", type=Path, required=True, help="Output TSV")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    missing = [str(path) for path in args.input if not path.is_file()]
    if missing:
        raise ValueError("Input file(s) not found: " + ", ".join(missing))
    samples = [sample_name(path) for path in args.input]
    if len(samples) != len(set(samples)):
        raise ValueError("ARF basenames must be unique so that sample labels are unambiguous")

    alignments = []
    for path, sample in zip(args.input, samples):
        alignments.extend((sample, alignment) for alignment in read_arf(path))
    if not alignments:
        raise ValueError("No ARF alignments found")

    multiplicity = Counter((sample, alignment.read_id) for sample, alignment in alignments)
    summary: dict[tuple[str, str, str, int, str], dict[str, float | int | set[str]]] = defaultdict(
        lambda: {"unique_sequence_count": set(), "alignment_count": 0, "raw_read_count": 0, "weighted_read_count": 0.0}
    )
    for sample, alignment in alignments:
        key = (sample, alignment.reference_id, alignment.strand, alignment.length, alignment.sequence[0])
        row = summary[key]
        row["unique_sequence_count"].add(alignment.sequence)  # type: ignore[union-attr]
        row["alignment_count"] += 1  # type: ignore[operator]
        row["raw_read_count"] += alignment.count  # type: ignore[operator]
        row["weighted_read_count"] += alignment.count / multiplicity[(sample, alignment.read_id)]  # type: ignore[operator]

    args.output.parent.mkdir(parents=True, exist_ok=True)
    columns = ["sample", "reference_id", "strand", "read_length", "five_prime_nt", "unique_sequence_count", "alignment_count", "raw_read_count", "weighted_read_count"]
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for key in sorted(summary):
            row = summary[key]
            writer.writerow({
                "sample": key[0], "reference_id": key[1], "strand": key[2],
                "read_length": key[3], "five_prime_nt": key[4],
                "unique_sequence_count": len(row["unique_sequence_count"]),
                "alignment_count": row["alignment_count"], "raw_read_count": row["raw_read_count"],
                "weighted_read_count": f"{row['weighted_read_count']:.6f}",
            })


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        raise SystemExit(1)
