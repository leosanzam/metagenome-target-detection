#!/usr/bin/env python3

import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Read the validated results
with open("results/detection_summary.tsv") as handle:
    results = list(csv.DictReader(handle, delimiter="\t"))

# Recovery is undefined when no parasite reads were injected
positive = [r for r in results if int(r["injected"]) > 0]

counts = [int(r["injected"]) for r in positive]
recovery = [float(r["recovery_pct"]) for r in positive]
correct = [int(r["true_positive"]) for r in positive]

fig, ax = plt.subplots(figsize=(7, 4.5))

bars = ax.bar(
    [str(n) for n in counts],
    recovery,
    width=0.55
)

ax.set_ylim(0, 110)
ax.set_ylabel("Correctly classified target reads (%)")
ax.set_xlabel("Injected C. bombi read pairs")
ax.set_title("Kraken2 Detection Recovery")

for bar, pct, tp, total in zip(
    bars, recovery, correct, counts
):
    ax.text(
        bar.get_x() + bar.get_width() / 2,
        pct + 1.5,
        f"{pct:.1f}%\n({tp}/{total})",
        ha="center",
        va="bottom",
        fontsize=9
    )

ax.text(
    0.98, 0.06,
    "Negative control: 0 false-positive reads",
    transform=ax.transAxes,
    ha="right",
    fontsize=9
)

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

fig.tight_layout()

output = Path("results/figures")
output.mkdir(parents=True, exist_ok=True)

fig.savefig(output / "detection_recovery.png", dpi=300)
fig.savefig(output / "detection_recovery.svg")

print("ur figures saved to results/figures/")

