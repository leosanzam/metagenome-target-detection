#!/usr/bin/env python3

"""
Create paired-end FASTQ mixtures with known target abundances.

The script:
1. Loads background and target paired-end reads.
2. Samples known numbers of target read pairs.
3. Combines and shuffles intact read pairs.
4. Writes FASTQ files and ground-truth metadata.
"""

import argparse
import csv
import random
from itertools import zip_longest
from pathlib import Path


def fastq_records(handle):
    """Read FASTQ records as groups of four lines."""
    while True:
        header = handle.readline()
        if not header:
            break

        sequence = handle.readline()
        separator = handle.readline()
        quality = handle.readline()

        if not sequence or not separator or not quality:
            raise ValueError("Incomplete FASTQ record")

        if not header.startswith("@") or not separator.startswith("+"):
            raise ValueError("Invalid FASTQ structure")

        if len(sequence.rstrip("\r\n")) != len(quality.rstrip("\r\n")):
            raise ValueError("Sequence and quality lengths differ")

        yield (header, sequence, separator, quality)


def read_id(record):
    """Remove the /1 or /2 suffix from a read ID."""
    name = record[0][1:].split()[0]
    if name.endswith(("/1", "/2")):
        name = name[:-2]
    return name


def load_pairs(r1_path, r2_path):
    """Load and validate matching paired-end FASTQ records."""
    pairs = []

    with open(r1_path) as r1, open(r2_path) as r2:
        for first, second in zip_longest(
            fastq_records(r1), fastq_records(r2)
        ):
            if first is None or second is None:
                raise ValueError("R1 and R2 have different read counts")

            if read_id(first) != read_id(second):
                raise ValueError("Mismatched paired-end read IDs")

            pairs.append((first, second))

    return pairs


def write_mixture(output_dir, name, pairs):
    """Write paired FASTQ files and a ground-truth table."""
    r1_path = output_dir / f"{name}_R1.fastq"
    r2_path = output_dir / f"{name}_R2.fastq"
    truth_path = output_dir / f"{name}_truth.tsv"

    with (
        open(r1_path, "w") as r1,
        open(r2_path, "w") as r2,
        open(truth_path, "w", newline="") as truth,
    ):
        writer = csv.writer(truth, delimiter="\t")
        writer.writerow(["read_pair_id", "source"])

        for index, (source, pair) in enumerate(pairs):
            first, second = pair
            identifier = f"{name}_{index:06d}"

            # Keep DNA sequences and qualities unchanged.
            # Give each fragment a unique, traceable ID.
            r1.write(f"@{identifier}/1\n")
            r1.writelines(first[1:])

            r2.write(f"@{identifier}/2\n")
            r2.writelines(second[1:])

            writer.writerow([identifier, source])


def main():
    parser = argparse.ArgumentParser(
        description="Generate controlled metagenomic mixtures"
    )

    parser.add_argument("--background-r1", required=True)
    parser.add_argument("--background-r2", required=True)
    parser.add_argument("--target-r1", required=True)
    parser.add_argument("--target-r2", required=True)
    parser.add_argument("--output", default="simulated/mixtures")
    parser.add_argument(
        "--counts", nargs="+", type=int,
        default=[0, 10, 100, 1000]
    )
    parser.add_argument("--seed", type=int, default=42)

    args = parser.parse_args()

    output_dir = Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)

    rng = random.Random(args.seed)

    print("Loading background reads...")
    background = load_pairs(
        args.background_r1, args.background_r2
    )

    print("Loading target reads...")
    target = load_pairs(
        args.target_r1, args.target_r2
    )

    if any(n < 0 or n > len(target) for n in args.counts):
        parser.error("Target count must be between 0 and available pairs")

    manifest_path = output_dir / "mixture_manifest.tsv"

    with open(manifest_path, "w", newline="") as manifest:
        writer = csv.writer(manifest, delimiter="\t")
        writer.writerow([
            "sample_id", "background_pairs", "target_pairs",
            "total_pairs", "target_fraction", "seed"
        ])

        for count in args.counts:
            name = f"spike_{count}"

            selected = rng.sample(target, count)

            mixture = (
                [("background", p) for p in background]
                + [("target", p) for p in selected]
            )

            rng.shuffle(mixture)
            write_mixture(output_dir, name, mixture)

            total = len(mixture)
            writer.writerow([
                name, len(background), count,
                total, count / total, args.seed
            ])

            print(
                f"{name}: {total} pairs, "
                f"{count} target pairs"
            )

    print("All mixtures generated successfully.")


if __name__ == "__main__":
    main()

