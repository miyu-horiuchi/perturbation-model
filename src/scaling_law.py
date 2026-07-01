"""Cross-dataset dimensionality 'scaling law' for perturbation screens.

Runs the same effect-matrix spectral analysis on every dataset found in a
directory and produces:
  - a combined table (results/scaling_law.csv)
  - a figure (results/scaling_law.png): effective rank vs number of
    perturbations, and effective rank as a fraction of the maximum possible
    rank, across screens of very different size/modality.

The claim under test: the intrinsic dimensionality of perturbation effects
grows only slowly with the number of perturbations and always stays a tiny
fraction of the maximum -- i.e. these screens are drastically low-rank
regardless of scale, so foundation-model capacity is not the bottleneck.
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
    select_genes, spectral_analysis, gavish_donoho_rank,
)

# short label + modality metadata for known scPerturb files
META = {
    "DixitRegev2016": ("Dixit 2016", "CRISPR-KO"),
    "PapalexiSatija2021_eccite_RNA": ("Papalexi 2021", "CRISPR-KO"),
    "AdamsonWeissman2016": ("Adamson 2016", "CRISPRi"),
    "ShifrutMarson2018": ("Shifrut 2018", "CRISPR-KO"),
    "TianKampmann2021_CRISPRi": ("Tian 2021 (i)", "CRISPRi"),
    "TianKampmann2021_CRISPRa": ("Tian 2021 (a)", "CRISPRa"),
    "FrangiehIzar2021_RNA": ("Frangieh 2021", "CRISPR-KO"),
    "NormanWeissman2019": ("Norman 2019", "CRISPRa"),
    "ReplogleWeissman2022_rpe1": ("Replogle RPE1", "CRISPRi"),
    "ReplogleWeissman2022_K562_essential": ("Replogle K562", "CRISPRi"),
}

MODALITY_COLOR = {
    "CRISPR-KO": "#e53e3e",
    "CRISPRi": "#2b6cb0",
    "CRISPRa": "#38a169",
    "other": "#805ad5",
}


def meta_for(fname: str):
    base = os.path.splitext(os.path.basename(fname))[0]
    for key, (label, mod) in META.items():
        if base.startswith(key):
            return label, mod
    return base, "other"


def analyze_one(path, n_genes, min_cells):
    adata = load_and_preprocess(path, normalize=True)
    pk = find_perturbation_key(adata)
    M_full, names, ncells = build_effect_matrix(adata, pk, min_cells)
    cols = select_genes(M_full, "de", n_genes)
    M = M_full[:, cols]
    res = spectral_analysis(M, center=True)
    gd = gavish_donoho_rank(M, center=True)
    label, modality = meta_for(path)
    return {
        "dataset": label,
        "file": os.path.basename(path),
        "modality": modality,
        "n_perturbations": int(M.shape[0]),
        "n_genes": int(M.shape[1]),
        "max_rank": int(min(M.shape)),
        "effective_rank": round(res["participation_ratio"], 2),
        "shannon_rank": round(res["shannon_effective_rank"], 2),
        "gavish_donoho_rank": int(gd),
        "rank_50pct": res["rank_50"],
        "rank_90pct": res["rank_90"],
        "rank_95pct": res["rank_95"],
        "var_first6_pct": round(res["cum6"] * 100, 1),
        "eff_rank_frac_of_max": round(res["participation_ratio"] / M.shape[0], 4),
    }


def run_single_file(path, outdir, n_genes, min_cells):
    """Run a dataset in a fresh Python process so memory is released."""
    base = os.path.splitext(os.path.basename(path))[0]
    out_json = os.path.join(outdir, f"scaling_one_{base}.json")
    cmd = [
        sys.executable, __file__,
        "--single-file", path,
        "--out-json", out_json,
        "--n-genes", str(n_genes),
        "--min-cells", str(min_cells),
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
    ap.add_argument("--single-file", default=None,
                    help="internal worker mode: analyze one .h5ad and exit")
    ap.add_argument("--out-json", default=None,
                    help="internal worker mode output path")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    if args.single_file:
        row = analyze_one(args.single_file, args.n_genes, args.min_cells)
        if args.out_json:
            with open(args.out_json, "w") as f:
                json.dump(row, f, indent=2)
        else:
            print(json.dumps(row, indent=2))
        return

    files = sorted(glob.glob(os.path.join(args.data_dir, "*.h5ad")))
    print(f"found {len(files)} datasets")
    rows = []
    for path in files:
        try:
            print(f"\n=== {os.path.basename(path)} ===")
            rows.append(run_single_file(path, args.outdir, args.n_genes,
                                        args.min_cells))
            print(f"  effective rank = {rows[-1]['effective_rank']} "
                  f"({rows[-1]['n_perturbations']} perts, "
                  f"{rows[-1]['eff_rank_frac_of_max']*100:.1f}% of max)")
        except Exception as e:
            print(f"  SKIP ({e})")

    df = pd.DataFrame(rows).sort_values("n_perturbations").reset_index(drop=True)
    df.to_csv(os.path.join(args.outdir, "scaling_law.csv"), index=False)
    print("\n" + df.to_string(index=False))

    # ---- figure ----
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))

    ax = axes[0]
    for mod, g in df.groupby("modality"):
        ax.scatter(g["n_perturbations"], g["effective_rank"], s=70,
                   color=MODALITY_COLOR.get(mod, "#805ad5"), label=mod,
                   edgecolor="k", linewidth=0.5, zorder=3)
    for _, r in df.iterrows():
        ax.annotate(r["dataset"], (r["n_perturbations"], r["effective_rank"]),
                    fontsize=8, xytext=(4, 3), textcoords="offset points")
    # sqrt reference line
    xs = np.linspace(df["n_perturbations"].min(), df["n_perturbations"].max(), 100)
    ax.plot(xs, np.sqrt(xs), ls="--", color="#a0aec0",
            label=r"$\sqrt{n}$ reference")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("number of perturbations in screen")
    ax.set_ylabel("effective rank (participation ratio)")
    ax.set_title("(a) Effective rank vs screen size (log-log)")
    ax.legend(fontsize=8)

    ax = axes[1]
    for mod, g in df.groupby("modality"):
        ax.scatter(g["n_perturbations"], g["eff_rank_frac_of_max"] * 100, s=70,
                   color=MODALITY_COLOR.get(mod, "#805ad5"), label=mod,
                   edgecolor="k", linewidth=0.5, zorder=3)
    ax.set_xscale("log")
    ax.set_xlabel("number of perturbations in screen")
    ax.set_ylabel("effective rank as % of max possible rank")
    ax.set_title("(b) ... always a tiny fraction of the maximum")
    ax.legend(fontsize=8)

    fig.suptitle("Dimensionality scaling of single-cell perturbation screens "
                 f"({len(df)} datasets, top-{args.n_genes} responsive genes)",
                 fontsize=13)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    path = os.path.join(args.outdir, "scaling_law.png")
    fig.savefig(path, dpi=140)
    print(f"\nsaved {path}")


if __name__ == "__main__":
    main()
