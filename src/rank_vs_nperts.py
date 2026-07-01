"""How does the effective rank of perturbation effects scale with the number
of perturbations in the screen?

This explains why a small screen (Norman 2019, 236 perts) looks ~6-dimensional
while a large one (Replogle 2022, ~2000 perts) looks ~25-dimensional: the
intrinsic dimensionality grows slowly with screen diversity, but always stays a
tiny fraction of the maximum possible rank.

We build the effect matrix once, then for each subsample size n we draw several
random subsets of n perturbations and report the mean participation ratio.
"""
import argparse
import os
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

from spectral_perturbation import (  # noqa: E402
    load_and_preprocess, find_perturbation_key, build_effect_matrix,
    select_genes,
)


def participation_ratio(M, center=True):
    M = M.astype(np.float64)
    if center:
        M = M - M.mean(0, keepdims=True)
    s = np.linalg.svd(M, compute_uv=False)
    v = s ** 2
    return float((v.sum() ** 2) / (v ** 2).sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--n-genes", type=int, default=2000)
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--reps", type=int, default=8)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    adata = load_and_preprocess(args.data, normalize=True)
    pk = find_perturbation_key(adata)
    M_full, names, _ = build_effect_matrix(adata, pk, min_cells=20)
    cols = select_genes(M_full, "de", args.n_genes)
    M = M_full[:, cols]
    n_total = M.shape[0]
    print(f"effect matrix {M.shape}, max rank {min(M.shape)}")

    sizes = [s for s in [50, 100, 150, 236, 400, 700, 1000, 1500, 2000]
             if s <= n_total]
    if n_total not in sizes:
        sizes.append(n_total)

    rng = np.random.default_rng(0)
    rows = []
    for n in sizes:
        prs = []
        reps = 1 if n == n_total else args.reps
        for _ in range(reps):
            idx = rng.choice(n_total, size=n, replace=False)
            prs.append(participation_ratio(M[idx]))
        rows.append({"n_perturbations": n,
                     "effective_rank_mean": float(np.mean(prs)),
                     "effective_rank_std": float(np.std(prs)),
                     "frac_of_max_rank": float(np.mean(prs)) / n})
        print(f"n={n:5d}: effective rank = {np.mean(prs):6.2f} "
              f"+/- {np.std(prs):4.2f}  ({np.mean(prs)/n*100:.1f}% of max)")

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(args.outdir, f"{args.name}_rank_vs_n.csv"),
              index=False)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
    ax[0].errorbar(df["n_perturbations"], df["effective_rank_mean"],
                   yerr=df["effective_rank_std"], fmt="-o", color="#2b6cb0")
    ax[0].axhline(6, ls=":", color="#718096")
    ax[0].annotate("Norman 2019 level (~6)", xy=(df["n_perturbations"].iloc[-1], 6),
                   xytext=(df["n_perturbations"].iloc[-1] * 0.4, 8),
                   color="#718096", fontsize=9)
    ax[0].set_xlabel("number of perturbations sampled")
    ax[0].set_ylabel("effective rank (participation ratio)")
    ax[0].set_title(f"(a) Effective rank grows slowly with screen size\n{args.name}")

    ax[1].plot(df["n_perturbations"], df["frac_of_max_rank"] * 100, "-o",
               color="#805ad5")
    ax[1].set_xlabel("number of perturbations sampled")
    ax[1].set_ylabel("effective rank as % of max possible rank")
    ax[1].set_title("(b) ... and stays a tiny fraction of the maximum")
    fig.tight_layout()
    path = os.path.join(args.outdir, f"{args.name}_rank_vs_n.png")
    fig.savefig(path, dpi=140)
    print("saved", path)


if __name__ == "__main__":
    main()
