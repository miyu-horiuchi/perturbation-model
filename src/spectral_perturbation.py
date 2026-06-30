"""
Spectral analysis of single-cell perturbation effects.
=====================================================

Claim being recreated:
    "The perturbation data used for single-cell / cell-perturbation models is
     ~6-dimensional. A handful of principal components explain almost all the
     variance in perturbation effects across a few hundred gene knockouts.
     The intrinsic rank optimal for *generalization* is ~6. So billion-parameter
     foundation models are massively over-parameterised for this data --
     'training GPT-4 to predict coin flips'."

This is a property of the *data*, not a training procedure. There is no model
being fit and nothing to overfit: we eigendecompose (SVD) the matrix of
perturbation effects and ask how many ranks it actually contains.

Three complementary measurements
--------------------------------
1. VARIANCE / SCREE (Eckart-Young).
   How many singular components are needed to reach 50/90/95/99% of variance,
   and the optimal rank-k reconstruction error (Eckart-Young-Mirsky theorem
   guarantees the truncated SVD is the best possible rank-k approximation, so
   this is a hard ceiling for *any* model, of any size).

2. EFFECTIVE RANK.
   Participation ratio  (sum s^2)^2 / sum s^4  and Shannon effective rank
   exp(-sum p log p). Single numbers summarising "how many dimensions are
   really being used", robust to the long noise tail.

3. OPTIMAL RANK FOR GENERALIZATION (the key experiment).
   Wold / Gabriel bi-cross-validation of the SVD (Owen & Perry, 2009): hold out
   a block of the matrix, predict it with a rank-k model fit on the rest, and
   find the rank that minimises held-out error. This is the rank at which the
   matrix stops being signal and becomes noise -- the dimensionality a model
   can actually exploit to generalise to unseen perturbation x gene entries.

Works on any scPerturb-formatted .h5ad. Default target is Norman & Weissman
2019 (237 conditions = 236 perturbations + control), the dataset whose
"236 knockouts" the claim refers to.
"""

from __future__ import annotations

import argparse
import json
import os
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")


def log(msg: str) -> None:
    print(f"[spectral] {msg}", flush=True)


# --------------------------------------------------------------------------- #
# Data loading / preprocessing
# --------------------------------------------------------------------------- #
def load_and_preprocess(path: str, normalize: bool):
    import scanpy as sc

    log(f"loading {path}")
    adata = sc.read_h5ad(path)
    log(f"raw shape: {adata.shape[0]} cells x {adata.shape[1]} genes")

    X = adata.X
    looks_like_counts = False
    try:
        sample = X[:50].toarray() if hasattr(X, "toarray") else np.asarray(X[:50])
        looks_like_counts = np.allclose(sample, np.round(sample)) and sample.max() > 30
    except Exception:
        pass

    if normalize and looks_like_counts:
        log("detected raw counts -> normalize_total(1e4) + log1p")
        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)
    elif normalize:
        log("data does not look like raw counts; skipping normalization")
    else:
        log("normalization disabled by flag")
    return adata


def find_perturbation_key(adata) -> str:
    for key in ("perturbation", "perturbation_name", "guide_identity",
                "gene", "condition", "target_gene"):
        if key in adata.obs.columns:
            return key
    raise ValueError(
        f"No perturbation column found. obs columns: {list(adata.obs.columns)}"
    )


def detect_control_labels(values: pd.Series) -> list[str]:
    candidates = {
        "control", "ctrl", "non-targeting", "nontargeting", "non_targeting",
        "ntc", "negative", "neg", "unperturbed", "none", "dmso", "wt",
    }
    found = []
    for v in values.unique():
        vs = str(v).strip().lower()
        if vs in candidates or "non-targeting" in vs or "control" in vs:
            found.append(v)
    return found


def to_dense_mean(X) -> np.ndarray:
    if hasattr(X, "toarray"):
        return np.asarray(X.mean(axis=0)).ravel()
    return np.asarray(X).mean(axis=0).ravel()


def build_effect_matrix(adata, pert_key: str, min_cells: int):
    """Pseudobulk perturbation effect matrix: row = mean(perturbed) - mean(control)."""
    obs = adata.obs[pert_key].astype(str)
    control_labels = [str(c) for c in detect_control_labels(obs)]
    if not control_labels:
        raise ValueError("No control / non-targeting group detected.")
    log(f"control label(s): {control_labels}")

    is_control = obs.isin(control_labels)
    control_mean = to_dense_mean(adata[is_control.values].X)
    log(f"control cells: {int(is_control.sum())}")

    rows, names, n_cells = [], [], []
    for pert, idx in obs.groupby(obs).groups.items():
        if pert in control_labels:
            continue
        mask = obs.index.isin(idx)
        if mask.sum() < min_cells:
            continue
        rows.append(to_dense_mean(adata[mask].X) - control_mean)
        names.append(pert)
        n_cells.append(int(mask.sum()))

    M = np.vstack(rows)
    log(f"effect matrix: {M.shape[0]} perturbations x {M.shape[1]} genes "
        f"(kept perturbations with >= {min_cells} cells)")
    return M, names, np.array(n_cells)


def select_genes(M: np.ndarray, gene_set: str, n_top: int):
    """Return column index for the chosen gene set.

    'all'  -> every gene
    'de'   -> top-n genes by variance of the effect across perturbations
              (the genes that actually respond to perturbation)
    """
    if gene_set == "all" or n_top >= M.shape[1]:
        return np.arange(M.shape[1])
    gene_var = M.var(axis=0)
    return np.argsort(gene_var)[::-1][:n_top]


# --------------------------------------------------------------------------- #
# 1 + 2. Variance / scree + effective rank
# --------------------------------------------------------------------------- #
def spectral_analysis(M: np.ndarray, center: bool = True):
    M = M.astype(np.float64)
    if center:
        M = M - M.mean(axis=0, keepdims=True)

    S = np.linalg.svd(M, compute_uv=False)
    var = S ** 2
    total = var.sum()
    explained = var / total
    cumulative = np.cumsum(explained)

    participation_ratio = (var.sum() ** 2) / (var ** 2).sum()
    p = explained[explained > 0]
    shannon_rank = float(np.exp(-(p * np.log(p)).sum()))

    def rank_for(t: float) -> int:
        return int(np.searchsorted(cumulative, t) + 1)

    recon_err = np.array(
        [np.sqrt((S[k:] ** 2).sum() / total) for k in range(len(S) + 1)]
    )

    return {
        "singular_values": S,
        "explained_variance_ratio": explained,
        "cumulative_variance": cumulative,
        "participation_ratio": float(participation_ratio),
        "shannon_effective_rank": shannon_rank,
        "rank_50": rank_for(0.50),
        "rank_90": rank_for(0.90),
        "rank_95": rank_for(0.95),
        "rank_99": rank_for(0.99),
        "reconstruction_error": recon_err,
        "cum6": float(cumulative[min(5, len(cumulative) - 1)]),
        "centered": center,
    }


# --------------------------------------------------------------------------- #
# 3a. Gavish-Donoho optimal singular-value hard threshold (denoising rank)
# --------------------------------------------------------------------------- #
def gavish_donoho_rank(M: np.ndarray, center: bool = True):
    """Optimal singular-value hard threshold (Gavish & Donoho 2014).

    For a low-rank signal corrupted by noise, the asymptotically optimal hard
    threshold on singular values is tau = omega(beta) * median(singular values),
    where beta is the matrix aspect ratio. The number of singular values above
    tau is the estimated true rank -- the signal dimensionality that survives
    denoising. Closed form, no fitting required.
    """
    M = M.astype(np.float64)
    if center:
        M = M - M.mean(axis=0, keepdims=True)
    m, n = M.shape
    beta = min(m, n) / max(m, n)
    S = np.linalg.svd(M, compute_uv=False)
    omega = 0.56 * beta ** 3 - 0.95 * beta ** 2 + 1.82 * beta + 1.43
    tau = omega * np.median(S)
    return int((S > tau).sum())


# --------------------------------------------------------------------------- #
# 3b. Cross-validated optimal rank for generalization (entry masking)
# --------------------------------------------------------------------------- #
def cv_optimal_rank(M, ranks, mask_frac=0.10, n_repeats=3, n_iter=20,
                    seed=0):
    """Optimal rank for *generalization* via held-out entry imputation.

    Randomly mask a fraction of the matrix entries, reconstruct them with a
    rank-k model (iterative SVD imputation), and measure error on the held-out
    entries. The rank minimising held-out RMSE is the dimensionality a model
    can actually exploit to predict unseen (perturbation, gene) responses --
    beyond it, extra ranks just fit noise and generalization gets worse.
    """
    from sklearn.utils.extmath import randomized_svd

    M = M.astype(np.float64)
    ranks = [r for r in ranks if r <= min(M.shape) - 2]
    rng = np.random.default_rng(seed)
    errs = np.zeros((n_repeats, len(ranks)))

    for rep in range(n_repeats):
        mask = rng.random(M.shape) < mask_frac          # True = held out
        obs_mask = ~mask
        col_mean = (M * obs_mask).sum(0) / np.maximum(obs_mask.sum(0), 1)
        for j, k in enumerate(ranks):
            F = M.copy()
            F[mask] = np.take(col_mean, np.where(mask)[1])
            R = None
            for _ in range(n_iter):
                nc = min(k + 5, min(F.shape) - 1)
                U, s, Vt = randomized_svd(F, n_components=nc, random_state=0)
                R = (U[:, :k] * s[:k]) @ Vt[:k]
                newF = M.copy()
                newF[mask] = R[mask]
                if np.linalg.norm(newF - F) / (np.linalg.norm(F) + 1e-9) < 1e-4:
                    F = newF
                    break
                F = newF
            errs[rep, j] = np.sqrt(((R[mask] - M[mask]) ** 2).mean())

    mean = errs.mean(0)
    std = errs.std(0)
    best = ranks[int(np.argmin(mean))]
    return {
        "ranks": ranks,
        "rmse": mean.tolist(),
        "rmse_std": std.tolist(),
        "optimal_rank": int(best),
        "optimal_rmse": float(mean.min()),
    }


# --------------------------------------------------------------------------- #
# Plotting
# --------------------------------------------------------------------------- #
def make_plots(res, bicv, M_shape, dataset_name, outdir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    expl = res["explained_variance_ratio"]
    cum = res["cumulative_variance"]
    recon = res["reconstruction_error"]
    n_show = min(40, len(expl))

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    # Scree
    ax = axes[0, 0]
    ax.bar(np.arange(1, n_show + 1), expl[:n_show] * 100, color="#2b6cb0")
    ax.set_xlabel("principal component")
    ax.set_ylabel("variance explained (%)")
    ax.set_title("(a) Scree plot of perturbation effects")

    # Cumulative
    ax = axes[0, 1]
    ax.plot(np.arange(1, len(cum) + 1), cum * 100, "-o", ms=3, color="#2b6cb0")
    for thr, col in [(95, "#e53e3e"), (90, "#dd6b20")]:
        ax.axhline(thr, ls="--", lw=1, color=col)
        k = res[f"rank_{thr}"]
        ax.axvline(k, ls=":", lw=1, color=col)
        ax.annotate(f"{thr}% @ rank {k}", xy=(k, thr),
                    xytext=(k + 2, thr - 9), color=col, fontsize=9)
    ax.axvline(6, ls="-", lw=1, color="#718096", alpha=0.7)
    ax.annotate(f"rank 6 = {res['cum6']*100:.0f}%", xy=(6, res["cum6"] * 100),
                xytext=(8, res["cum6"] * 100 - 14), color="#718096", fontsize=9)
    ax.set_xlim(0, min(80, len(cum)))
    ax.set_xlabel("number of components (rank)")
    ax.set_ylabel("cumulative variance explained (%)")
    ax.set_title("(b) How many ranks do you actually need?")

    # Eckart-Young
    ax = axes[1, 0]
    ax.plot(np.arange(0, len(recon)), recon * 100, "-o", ms=3, color="#38a169")
    ax.axvline(6, ls="-", lw=1, color="#718096", alpha=0.7)
    ax.set_xlim(0, min(80, len(recon)))
    ax.set_xlabel("rank k of approximation")
    ax.set_ylabel("relative Frobenius error (%)")
    ax.set_title("(c) Eckart-Young optimal low-rank error")

    # Cross-validated optimal rank for generalization
    ax = axes[1, 1]
    if bicv is not None:
        rmse = np.array(bicv["rmse"])
        ax.plot(bicv["ranks"], rmse, "-o", ms=4, color="#805ad5")
        if "rmse_std" in bicv:
            std = np.array(bicv["rmse_std"])
            ax.fill_between(bicv["ranks"], rmse - std, rmse + std,
                            color="#805ad5", alpha=0.15)
        ko = bicv["optimal_rank"]
        ax.axvline(ko, ls="--", lw=1.2, color="#e53e3e")
        ax.annotate(f"optimal rank = {ko}",
                    xy=(ko, bicv["optimal_rmse"]),
                    xytext=(ko + 1.5, bicv["optimal_rmse"]),
                    color="#e53e3e", fontsize=10)
        ax.set_xlabel("rank k of model")
        ax.set_ylabel("held-out RMSE (masked entries)")
        ax.set_title("(d) Cross-validation: optimal rank for generalization")

    fig.suptitle(
        f"{dataset_name}: {M_shape[0]} perturbations x {M_shape[1]} genes   |   "
        f"participation ratio (effective rank) = {res['participation_ratio']:.1f}"
        + (f"   |   CV-optimal rank = {bicv['optimal_rank']}" if bicv else ""),
        fontsize=13,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    path = os.path.join(outdir, f"{dataset_name}_spectral.png")
    fig.savefig(path, dpi=140)
    log(f"saved figure: {path}")
    plt.close(fig)


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", required=True, help="path to .h5ad dataset")
    ap.add_argument("--name", default=None)
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--min-cells", type=int, default=20)
    ap.add_argument("--gene-set", choices=["all", "de"], default="de",
                    help="'de' = top-N most responsive genes (default), 'all' = all genes")
    ap.add_argument("--n-genes", type=int, default=2000,
                    help="N for the 'de' gene set")
    ap.add_argument("--no-normalize", action="store_true")
    ap.add_argument("--no-center", action="store_true")
    ap.add_argument("--no-cv", action="store_true", help="skip bi-cross-validation")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    name = args.name or os.path.splitext(os.path.basename(args.data))[0]

    adata = load_and_preprocess(args.data, normalize=not args.no_normalize)
    pert_key = find_perturbation_key(adata)
    log(f"perturbation key: '{pert_key}'")

    M_full, names, n_cells = build_effect_matrix(adata, pert_key, args.min_cells)
    cols = select_genes(M_full, args.gene_set, args.n_genes)
    M = M_full[:, cols]
    log(f"analysis matrix: {M.shape[0]} perturbations x {M.shape[1]} genes "
        f"(gene-set={args.gene_set})")

    res = spectral_analysis(M, center=not args.no_center)
    gd_rank = gavish_donoho_rank(M, center=not args.no_center)

    bicv = None
    if not args.no_cv:
        log("running cross-validation (optimal rank for generalization) ...")
        ranks = [1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 15, 20, 25, 30, 40, 50,
                 70, 100, 150, 200]
        ranks = [r for r in ranks if r <= min(M.shape) - 2]
        bicv = cv_optimal_rank(M, ranks)

    log("=" * 70)
    log(f"DATASET: {name}")
    log(f"effect matrix: {M.shape[0]} perturbations x {M.shape[1]} genes "
        f"(max possible rank {min(M.shape)})")
    log(f"rank for 50% variance : {res['rank_50']}")
    log(f"rank for 90% variance : {res['rank_90']}")
    log(f"rank for 95% variance : {res['rank_95']}")
    log(f"rank for 99% variance : {res['rank_99']}")
    log(f"variance in first 6 PCs: {res['cum6']*100:.1f}%")
    log(f"participation ratio (effective rank): {res['participation_ratio']:.2f}")
    log(f"shannon effective rank             : {res['shannon_effective_rank']:.2f}")
    log(f"Gavish-Donoho denoising rank       : {gd_rank}")
    if bicv:
        log(f"OPTIMAL RANK FOR GENERALIZATION (CV): {bicv['optimal_rank']}")
    log("=" * 70)

    make_plots(res, bicv, M.shape, name, args.outdir)

    pd.DataFrame({
        "component": np.arange(1, len(res["explained_variance_ratio"]) + 1),
        "singular_value": res["singular_values"],
        "explained_variance_ratio": res["explained_variance_ratio"],
        "cumulative_variance": res["cumulative_variance"],
    }).to_csv(os.path.join(args.outdir, f"{name}_components.csv"), index=False)

    if bicv:
        pd.DataFrame({"rank": bicv["ranks"], "held_out_rmse": bicv["rmse"],
                      "held_out_rmse_std": bicv["rmse_std"]}
                     ).to_csv(os.path.join(args.outdir, f"{name}_cv.csv"),
                              index=False)

    summary = {
        "dataset": name,
        "n_perturbations": int(M.shape[0]),
        "n_genes": int(M.shape[1]),
        "gene_set": args.gene_set,
        "max_rank": int(min(M.shape)),
        "rank_50": res["rank_50"],
        "rank_90": res["rank_90"],
        "rank_95": res["rank_95"],
        "rank_99": res["rank_99"],
        "variance_in_first_6_pcs_pct": round(res["cum6"] * 100, 2),
        "participation_ratio": round(res["participation_ratio"], 2),
        "shannon_effective_rank": round(res["shannon_effective_rank"], 2),
        "gavish_donoho_rank": gd_rank,
        "cv_optimal_rank": (bicv["optimal_rank"] if bicv else None),
        "centered": res["centered"],
        "normalized": not args.no_normalize,
        "min_cells": args.min_cells,
        "perturbation_key": pert_key,
    }
    with open(os.path.join(args.outdir, f"{name}_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    log(f"saved summary + tables to {args.outdir}/")
    return summary


if __name__ == "__main__":
    main()
