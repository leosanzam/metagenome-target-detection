#!/usr/bin/env python3
"""Evaluate Kraken2 target detection against simulated ground truth."""

import argparse
import csv
from pathlib import Path

TARGET_TAXID = 288676  # Crithidia bombi


def load_truth(path):
    truth = {}
    with open(path) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            read_id = row["read_pair_id"]
            source = row["source"]
            if read_id in truth:
                raise ValueError(f"Duplicate truth ID: {read_id}")
            if source not in ("target", "background"):
                raise ValueError(f"Unknown source: {source}")
            truth[read_id] = source
    return truth


def load_classifications(path):
    predictions = {}
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                raise ValueError(f"Malformed Kraken2 line: {line!r}")

            status, read_id, taxid = fields[:3]
            read_id = read_id.split()[0]
            if read_id.endswith(("/1", "/2")):
                read_id = read_id[:-2]

            if read_id in predictions:
                raise ValueError(f"Duplicate Kraken2 ID: {read_id}")
            if status not in ("C", "U"):
                raise ValueError(f"Invalid classification: {status}")

            predictions[read_id] = int(taxid)
    return predictions


def evaluate(sample, directory):
    truth = load_truth(directory / f"{sample}_truth.tsv")
    predictions = load_classifications(
        directory.parent.parent.parent
        / "results" / "kraken" / "mixtures"
        / f"{sample}.kraken"
    )

    if truth.keys() != predictions.keys():
        missing = truth.keys() - predictions.keys()
        extra = predictions.keys() - truth.keys()
        raise ValueError(
            f"{sample}: mismatched read IDs "
            f"({len(missing)} missing, {len(extra)} extra)"
        )

    tp = fp = tn = fn = 0

    for read_id, source in truth.items():
        actual_target = source == "target"
        predicted_target = predictions[read_id] == TARGET_TAXID

        if actual_target and predicted_target:
            tp += 1
        elif actual_target:
            fn += 1
        elif predicted_target:
            fp += 1
        else:
            tn += 1

    recall = tp / (tp + fn) if tp + fn else None
    specificity = tn / (tn + fp) if tn + fp else None

    return {
        "sample": sample,
        "target_pairs": tp + fn,
        "background_pairs": tn + fp,
        "true_positive": tp,
        "false_positive": fp,
        "false_negative": fn,
        "true_negative": tn,
        "recall": f"{recall:.4f}" if recall is not None else "NA",
        "specificity": (
            f"{specificity:.4f}" if specificity is not None else "NA"
        ),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--mixtures", default="simulated/mixtures"
    )
    parser.add_argument(
        "--kraken", default="results/kraken/mixtures"
    )
    parser.add_argument(
        "--output", default="results/detection_summary.tsv"
    )
    args = parser.parse_args()

    mixture_dir = Path(args.mixtures)
    kraken_dir = Path(args.kraken)
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)

    rows = []
    for count in (0, 10, 100, 1000):
        sample = f"spike_{count}"
        truth = load_truth(mixture_dir / f"{sample}_truth.tsv")
        predictions = load_classifications(
            kraken_dir / f"{sample}.kraken"
        )

        if truth.keys() != predictions.keys():
            raise ValueError(f"{sample}: read IDs do not match")

        tp = fp = fn = tn = 0
        for read_id, source in truth.items():
            target = source == "target"
            detected = predictions[read_id] == TARGET_TAXID
            if target and detected:
                tp += 1
            elif target:
                fn += 1
            elif detected:
                fp += 1
            else:
                tn += 1

        rows.append({
            "sample": sample,
            "injected": tp + fn,
            "detected_target": tp + fp,
            "true_positive": tp,
            "false_positive": fp,
            "false_negative": fn,
            "true_negative": tn,
            "recovery_pct": (
                round(100 * tp / (tp + fn), 2)
                if tp + fn else "NA"
            ),
            "specificity_pct": round(
                100 * tn / (tn + fp), 2
            ),
        })

    with open(output, "w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=rows[0].keys(), delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(rows)

    print(f"Saved: {output}")
    for row in rows:
        print(
            row["sample"],
            "TP:", row["true_positive"],
            "FP:", row["false_positive"],
            "FN:", row["false_negative"],
            "Recovery:", row["recovery_pct"]
        )


if __name__ == "__main__":
    main()

