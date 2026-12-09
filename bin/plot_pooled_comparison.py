#!/usr/bin/env python3
"""Cross-organism pooled-effect comparison.

Reads `per_study_effects/pooled_effects.tsv` for both organisms and plots
a single figure with one row per QC feature, with pooled log-odds-ratio
estimates (DerSimonian-Laird random-effects meta-analysis) at every
taxonomy level for human and mouse side by side.

Colors encode taxonomy level (subclass / class / family / global), and
marker shape encodes organism (circle = human, diamond = mouse)."""

from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

PROJECT = Path("/space/grp/rschwartz/rschwartz/model_cell_correctness")
POOLED_TEMPLATE = (
    "{census}/{organism}/{method}/"
    "results_{subsample}_cutoff_{cutoff}_reference_{reference}/"
    "per_study_effects/pooled_effects.tsv"
)
ORG_DIRS = {"human": "homo_sapiens", "mouse": "mus_musculus"}
ORG_MARKERS = {"human": "o", "mouse": "D"}
LEVEL_ORDER = ["subclass", "class", "family", "global"]
LEVEL_COLORS = {
    "subclass": "#1f77b4",
    "class":    "#2ca02c",
    "family":   "#d62728",
    "global":   "#9467bd",
}
FEATURE_ORDER = [
    "ribo_outlier", "mito_outlier", "hb_outlier",
    "counts_outlier", "genes_outlier", "umi_outlier",
    "predicted_doublet",
]


def load_pooled(args):
    rows = []
    for organism, dirname in ORG_DIRS.items():
        path = PROJECT / POOLED_TEMPLATE.format(
            census=args.census, organism=dirname, method=args.method,
            subsample=args.subsample, cutoff=args.cutoff,
            reference=args.reference,
        )
        if not path.exists():
            print(f"WARNING: missing {path}; skipping {organism}")
            continue
        df = pd.read_csv(path, sep="\t")
        df["organism"] = organism
        rows.append(df)
    if not rows:
        raise FileNotFoundError("No pooled_effects.tsv found for either organism")
    return pd.concat(rows, ignore_index=True)


def plot(df, outpath):
    features = [f for f in FEATURE_ORDER if (df["feature"] == f).any()]
    n = len(features)

    fig, ax = plt.subplots(figsize=(9.0, max(4.5, 0.85 * n + 1.5)))
    ax.axvline(0, color="gray", linestyle="--", linewidth=0.9, zorder=0)

    # Per-row dodge: level outer dodge, organism inner dodge
    level_dodge = 0.18
    org_dodge = 0.06
    n_levels = len(LEVEL_ORDER)

    for fi, feature in enumerate(features):
        for li, level in enumerate(LEVEL_ORDER):
            for oi, organism in enumerate(["human", "mouse"]):
                row = df[(df["feature"] == feature)
                        & (df["level"] == level)
                        & (df["organism"] == organism)]
                if row.empty:
                    continue
                row = row.iloc[0]
                # y position: stacked top-down (subclass at top of row)
                y = (fi
                     + (li - (n_levels - 1) / 2) * level_dodge
                     + (oi - 0.5) * org_dodge)
                ax.errorbar(
                    row["estimate"], y,
                    xerr=[[row["estimate"] - row["lo"]],
                          [row["hi"] - row["estimate"]]],
                    fmt=ORG_MARKERS[organism],
                    markersize=9,
                    markerfacecolor=LEVEL_COLORS[level],
                    markeredgecolor=LEVEL_COLORS[level],
                    ecolor=LEVEL_COLORS[level],
                    elinewidth=1.2, capsize=3,
                )

    ax.set_yticks(np.arange(n))
    ax.set_yticklabels(features, fontsize=14)
    ax.tick_params(axis="x", labelsize=12)
    ax.invert_yaxis()
    ax.set_xlabel("Pooled log odds ratio (95% CI, random-effects)", fontsize=14)
    ax.set_ylim(n - 0.5, -0.5)
    ax.grid(axis="x", alpha=0.25)

    # Two-part legend: levels (color) and organisms (marker)
    level_handles = [Line2D([0], [0], marker="s", color="w",
                            markerfacecolor=LEVEL_COLORS[lvl],
                            markeredgecolor=LEVEL_COLORS[lvl],
                            markersize=10, label=lvl)
                     for lvl in LEVEL_ORDER]
    org_handles = [Line2D([0], [0], marker=ORG_MARKERS[o], color="#444",
                          markerfacecolor="#444", markersize=9,
                          linestyle="None", label=o)
                   for o in ["human", "mouse"]]
    leg1 = ax.legend(handles=level_handles, title="Level",
                     loc="lower left", bbox_to_anchor=(0, 1.02),
                     ncol=4, frameon=False, fontsize=11, title_fontsize=12)
    ax.add_artist(leg1)
    ax.legend(handles=org_handles, title="Organism",
              loc="lower right", bbox_to_anchor=(1, 1.02),
              ncol=2, frameon=False, fontsize=11, title_fontsize=12)

    fig.tight_layout()
    fig.savefig(outpath, dpi=300, bbox_inches="tight")
    print(f"Wrote {outpath}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--census", default="2024-07-01")
    p.add_argument("--method", default="scvi")
    p.add_argument("--subsample", default="100")
    p.add_argument("--cutoff", default="0")
    p.add_argument("--reference", default="whole cortex")
    p.add_argument("--outdir", type=Path,
                   default=PROJECT / "figures")
    p.add_argument("--name", default="pooled_effects_human_vs_mouse")
    args = p.parse_args()

    df = load_pooled(args)
    args.outdir.mkdir(parents=True, exist_ok=True)

    df.to_csv(args.outdir / f"{args.name}.tsv", sep="\t", index=False)
    plot(df, args.outdir / f"{args.name}.png")


if __name__ == "__main__":
    main()
