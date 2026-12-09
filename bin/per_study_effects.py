#!/usr/bin/env python3
"""Per-study log-OR meta-analysis of binary QC predictors of correctness.

For each ref_key and each QC feature, computes a per-study log odds ratio
of correctness comparing outlier vs non-outlier cells, then pools across
studies via DerSimonian-Laird random-effects meta-analysis. Studies with
fewer than MIN_PER_ARM cells in either feature arm, or any zero cell in
the 2x2 contingency table, are dropped (log-OR undefined).

Writes one forest plot + per-study TSV per (ref_key, feature) and a single
pooled-effects summary TSV at the working directory root."""

from pathlib import Path
import argparse
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from scipy.stats import norm

QC_FEATURES = [
    "ribo_outlier", "mito_outlier", "hb_outlier",
    "counts_outlier", "genes_outlier", "umi_outlier",
    "predicted_doublet",
]
MIN_PER_ARM = 5


def per_study_logor(df, feature, outcome):
    rows = []
    for study, sub in df.groupby("study"):
        x = sub[feature].astype(int).to_numpy()
        y = sub[outcome].astype(int).to_numpy()
        n_out = int(x.sum())
        n_non = int((1 - x).sum())
        if n_out < MIN_PER_ARM or n_non < MIN_PER_ARM:
            continue
        a = int(((x == 1) & (y == 1)).sum())
        b = int(((x == 1) & (y == 0)).sum())
        c = int(((x == 0) & (y == 1)).sum())
        d = int(((x == 0) & (y == 0)).sum())
        if min(a, b, c, d) == 0:
            continue
        log_or = np.log((a * d) / (b * c))
        se = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
        rows.append({
            "study": study, "log_or": log_or, "se": se,
            "n_outlier": n_out, "n_nonoutlier": n_non,
            "rate_outlier": a / (a + b),
            "rate_nonoutlier": c / (c + d),
        })
    return pd.DataFrame(rows)


def dl_random_effects(yi, vi):
    yi = np.asarray(yi, float)
    vi = np.asarray(vi, float)
    k = len(yi)
    wi = 1 / vi
    y_fe = (wi * yi).sum() / wi.sum()
    Q = (wi * (yi - y_fe) ** 2).sum()
    df = k - 1
    c = wi.sum() - (wi ** 2).sum() / wi.sum() if wi.sum() > 0 else 0
    tau2 = max(0.0, (Q - df) / c) if c > 0 else 0.0
    wi_re = 1 / (vi + tau2)
    y_re = (wi_re * yi).sum() / wi_re.sum()
    se_re = np.sqrt(1 / wi_re.sum())
    z = y_re / se_re
    p = 2 * (1 - norm.cdf(abs(z)))
    I2 = max(0.0, (Q - df) / Q) * 100 if Q > 0 else 0.0
    return {
        "estimate": y_re, "se": se_re,
        "lo": y_re - 1.96 * se_re, "hi": y_re + 1.96 * se_re,
        "p": p, "Q": Q, "tau2": tau2, "I2": I2, "k": k,
    }


def forest_plot(per_study, pooled, feature, level, outpath):
    n = len(per_study)
    fig, ax = plt.subplots(figsize=(8.5, max(3.5, 0.45 * n + 2.5)))

    y_pos = np.arange(n)[::-1]
    ax.errorbar(
        per_study["log_or"], y_pos,
        xerr=1.96 * per_study["se"],
        fmt="s", color="#333", ecolor="#333",
        markersize=7, capsize=3, elinewidth=1.1,
    )
    ax.axvline(0, color="gray", linestyle="--", linewidth=0.9, zorder=0)

    pooled_y = -1
    diamond = Polygon(
        [[pooled["lo"], pooled_y],
         [pooled["estimate"], pooled_y + 0.35],
         [pooled["hi"], pooled_y],
         [pooled["estimate"], pooled_y - 0.35]],
        facecolor="#1f77b4", edgecolor="#1f77b4", zorder=3,
    )
    ax.add_patch(diamond)

    ax.set_yticks(list(y_pos) + [pooled_y])
    ax.set_yticklabels(
        list(per_study["study"]) + [f"Pooled (RE, k={pooled['k']})"],
        fontsize=11,
    )
    ax.set_ylim(pooled_y - 0.8, n - 0.5)
    ax.set_xlabel("Log odds ratio (95% CI)", fontsize=13)
    ax.tick_params(axis="x", labelsize=11)
    ax.set_title(
        f"{feature} @ {level}\n"
        f"pooled OR = {np.exp(pooled['estimate']):.2f} "
        f"[{np.exp(pooled['lo']):.2f}, {np.exp(pooled['hi']):.2f}], "
        f"I² = {pooled['I2']:.0f}%, p = {pooled['p']:.2g}",
        fontsize=12,
    )
    ax.grid(axis="x", alpha=0.25)
    fig.tight_layout()
    fig.savefig(outpath, dpi=200, bbox_inches="tight")
    plt.close(fig)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--predicted_meta", required=True)
    p.add_argument("--ref_keys", nargs="+", required=True)
    args = p.parse_args()

    df = pd.read_csv(args.predicted_meta, sep="\t", low_memory=False)
    if "study" not in df.columns:
        raise SystemExit("predicted_meta is missing required column 'study'")

    pooled_rows = []
    for level in args.ref_keys:
        outcome = f"correct_{level}"
        if outcome not in df.columns:
            print(f"Skipping {level}: {outcome} not in predicted_meta")
            continue
        df[outcome] = df[outcome].astype(int)
        os.makedirs(level, exist_ok=True)

        for feature in QC_FEATURES:
            if feature not in df.columns:
                continue
            ps = per_study_logor(df, feature, outcome)
            if len(ps) < 2:
                print(f"  {level}:{feature} — only {len(ps)} "
                      f"non-sparse studies; skipping pool")
                continue
            pooled = dl_random_effects(ps["log_or"], ps["se"] ** 2)

            ps.to_csv(f"{level}/{feature}_per_study.tsv",
                      sep="\t", index=False)
            forest_plot(ps, pooled, feature, level,
                        f"{level}/{feature}_forest.png")
            pooled_rows.append({
                "level": level, "feature": feature, **pooled,
            })
            print(f"  {level}:{feature} — OR={np.exp(pooled['estimate']):.2f} "
                  f"[{np.exp(pooled['lo']):.2f},{np.exp(pooled['hi']):.2f}], "
                  f"k={pooled['k']}, I²={pooled['I2']:.0f}%, "
                  f"p={pooled['p']:.2g}")

    pd.DataFrame(pooled_rows).to_csv("pooled_effects.tsv",
                                     sep="\t", index=False)
    print("\nWrote pooled_effects.tsv")


if __name__ == "__main__":
    main()
