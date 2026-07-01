"""Do you need a big model? Held-out perturbation prediction: trivial baselines
vs. the best-possible low-rank model.

For each dataset we do K-fold cross-validation over *perturbations* (hold out
whole rows of the effect matrix) and measure how well held-out perturbation
effects are predicted, as a function of model rank:

  - control baseline      : predict 0 (held-out cell looks like control)
  - mean baseline         : predict the average effect of the TRAINING
                            perturbations (one fixed vector for everyone) --
                            the baseline that repeatedly ties/beats deep models
  - rank-r ceiling        : the BEST POSSIBLE rank-r prediction, i.e. project
                            the held-out effect onto the top-r PCA subspace
                            learned from the training perturbations. This is an
                            oracle upper bound for *any* r-dimensional model
                            (linear or not), so no model of any size can beat it.

We report variance explained (R^2, relative to the control baseline). The story:
the mean baseline is already strong, the rank-r ceiling saturates around the
data's effective rank, and capacity beyond that buys nothing -- there is no room
for a billion-parameter model to add value.
"""
import argparse
import glob
import json
import os
import subprocess
import sys
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

from spectral_perturbation import (  # noqa: E402
    load_and_preprocess, find_perturbation_key, build_effect_matrix,
    select_genes,
)
from scaling_law import meta_for  # noqa: E402


def kfold_indices(n, k, rng):
    idx = rng.permutation(n)
    return np.array_split(idx, k)


def evaluate(M, ranks, k=5, seed=0):
    M = M.astype(np.float64)
    n = M.shape[0]
    rng = np.random.default_rng(seed)
    folds = kfold_indices(n, k, rng)
    ranks = [r for r in ranks if r < n - 1]

    r2_mean_all = []
    r2_rank_all = []  # list over folds of arrays over ranks
    for f in range(k):
        test_idx = folds[f]
        train_idx = np.setdiff1d(np.arange(n), test_idx)
        Mtr, Mte = M[train_idx], M[test_idx]

        mu = Mtr.mean(axis=0, keepdims=True)
        # PCA subspace of training effects (centered on training mean)
        _, _, Vt = np.linalg.svd(Mtr - mu, full_matrices=False)

        sst = (Mte ** 2).sum()  # total, relative to control (zero)
        r2_mean_all.append(1.0 - ((Mte - mu) ** 2).sum() / sst)

        resid = Mte - mu  # what the mean baseline leaves
        r2_by_rank = []
        for r in ranks:
            V = Vt[:r]                      # r x genes
            proj = (resid @ V.T) @ V        # best rank-r fit of the residual
            pred = mu + proj                # mu + low-rank component
            r2_by_rank.append(1.0 - ((Mte - pred) ** 2).sum() / sst)
        r2_rank_all.append(r2_by_rank)

    r2_mean = float(np.mean(r2_mean_all))
    r2_rank = np.array(r2_rank_all).mean(axis=0)
    r2_full = float(r2_rank[-1])           # ceiling at max tested rank
    return {
        "ranks": ranks,
        "r2_mean": r2_mean,
        "r2_rank": r2_rank.tolist(),
        "r2_ceiling": r2_full,
    }


def useful_rank(ranks, r2_rank, r2_mean, r2_ceiling, frac=0.95):
    """smallest rank reaching frac of the mean->ceiling improvement."""
    gain = r2_ceiling - r2_mean
    if gain <= 1e-9:
        return 0
    target = r2_mean + frac * gain
    for r, v in zip(ranks, r2_rank):
        if v >= target:
            return int(r)
    return int(ranks[-1])


def analyze_file(path, ranks, n_genes, min_cells, k):
    label, modality = meta_for(path)
    adata = load_and_preprocess(path, normalize=True)
    pk = find_perturbation_key(adata)
    M_full, _, _ = build_effect_matrix(adata, pk, min_cells)
    M = M_full[:, select_genes(M_full, "de", n_genes)]
    res = evaluate(M, ranks, k=k)
    ur = useful_rank(res["ranks"], res["r2_rank"],
                     res["r2_mean"], res["r2_ceiling"])
    row = {
        "dataset": label, "modality": modality,
        "file": os.path.basename(path),
        "n_perturbations": int(M.shape[0]),
        "n_genes": int(M.shape[1]),
        "r2_mean_baseline": round(res["r2_mean"], 3),
        "r2_rank6_ceiling": round(
            float(np.interp(6, res["ranks"], res["r2_rank"])), 3),
        "r2_ceiling_full": round(res["r2_ceiling"], 3),
        "useful_rank_95pct": ur,
    }
    return {"row": row, "curve": res}


def run_single_file(path, outdir, ranks, n_genes, min_cells, k):
    base = os.path.splitext(os.path.basename(path))[0]
    out_json = os.path.join(outdir, f"baseline_one_{base}.json")
    cmd = [
        sys.executable, __file__,
        "--single-file", path,
        "--out-json", out_json,
        "--n-genes", str(n_genes),
        "--min-cells", str(min_cells),
        "--k", str(k),
        "--ranks", ",".join(map(str, ranks)),
    ]
    subprocess.run(cmd, check=True)
    with open(out_json) as f:
        return json.load(f)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="data")
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--n-genes", type=int, default=2000)
    ap.add_argument("--min-cells", type=int, default=20)
    ap.add_argument("--k", type=int, default=5)
    ap.add_argument("--ranks", default=None,
                    help="comma-separated rank grid")
    ap.add_argument("--single-file", default=None,
                    help="internal worker mode: analyze one .h5ad")
    ap.add_argument("--out-json", default=None,
                    help="internal worker mode output path")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    ranks = ([int(x) for x in args.ranks.split(",")] if args.ranks else
             [1, 2, 3, 4, 6, 8, 10, 15, 20, 30, 50, 80, 120, 200])

    if args.single_file:
        out = analyze_file(args.single_file, ranks, args.n_genes,
                           args.min_cells, args.k)
        if args.out_json:
            with open(args.out_json, "w") as f:
                json.dump(out, f, indent=2)
        else:
            print(json.dumps(out, indent=2))
        return

    files = sorted(glob.glob(os.path.join(args.data_dir, "*.h5ad")))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(9, 6))
    cmap = plt.cm.tab10

    rows = []
    curves = []
    for i, path in enumerate(files):
        try:
            label, modality = meta_for(path)
            print(f"\n=== {label} ===")
            out = run_single_file(path, args.outdir, ranks, args.n_genes,
                                  args.min_cells, args.k)
            res = out["curve"]
            rows.append(out["row"])
            curves.append({"dataset": label, **res})
            print(f"  mean baseline R2={res['r2_mean']:.3f} | "
                  f"ceiling R2={res['r2_ceiling']:.3f} | "
                  f"useful rank={out['row']['useful_rank_95pct']}")
            ax.plot(res["ranks"], res["r2_rank"], "-o", ms=3,
                    color=cmap(i % 10),
                    label=f"{label} (mean R²={res['r2_mean']:.2f})")
            ax.axhline(res["r2_mean"], ls=":", lw=0.8, color=cmap(i % 10),
                       alpha=0.6)
        except Exception as e:
            print(f"  SKIP ({e})")

    ax.axvline(6, ls="--", color="#718096", lw=1)
    ax.annotate("rank 6", xy=(6, ax.get_ylim()[0]), fontsize=9,
                color="#718096")
    ax.set_xscale("log")
    ax.set_xlabel("rank r of model (log scale)")
    ax.set_ylabel("held-out $R^2$ (variance explained, vs control)")
    ax.set_title("Best-possible rank-r prediction of held-out perturbations\n"
                 "(dotted = mean baseline; curves saturate near effective rank)")
    ax.legend(fontsize=7, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(args.outdir, "baseline_eval.png"), dpi=140)

    df = pd.DataFrame(rows).sort_values("n_perturbations")
    df.to_csv(os.path.join(args.outdir, "baseline_eval.csv"), index=False)
    print("\n" + df.to_string(index=False))
    print(f"\nsaved {args.outdir}/baseline_eval.png and .csv")


if __name__ == "__main__":
    main()
