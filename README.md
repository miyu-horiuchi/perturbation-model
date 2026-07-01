# perturbation-model -- spectral rank of single-cell perturbation screens

This repo recreates and extends the experiment behind the claim:

> "Perturbation data is basically ~6-dimensional; why train billion-parameter
> single-cell models on it? It's like training GPT-4 to predict coin flips."

## TL;DR

**For Norman & Weissman 2019 (the 236-perturbation screen), yes: the effective
rank is ~6.** The perturbation-effect matrix has participation-ratio effective
rank **6.3** on the top 2,000 responsive genes, and the first 6 PCs explain
**71%** of the variance.

But after running the same spectral analysis across **8 open perturbation
screens**, the better paper-level statement is more nuanced and stronger:

> **Effective rank is a measurable complexity statistic of a perturbation
> screen. Some screens are genuinely ~3-7 dimensional; broader immune or CRISPRi
> screens can be ~35-90 dimensional. Either way, the useful dimensionality is
> far smaller than gene count or foundation-model parameter count, and it
> predicts when rank-6 / linear baselines are enough.**

That is the publishable angle: not "all perturbation data has rank 6", but
**"perturbation benchmark difficulty is governed by intrinsic spectral rank."**

---

## What the code does

For a scPerturb-style `.h5ad` dataset:

1. Normalize counts (`normalize_total(1e4)` + `log1p`).
2. Build a pseudobulk perturbation-effect matrix `M`:
   `row = mean(expression | perturbation) - mean(expression | control)`.
3. Run SVD / PCA on `M`.
4. Report:
   - cumulative variance and scree plot,
   - Eckart-Young optimal low-rank reconstruction error,
   - participation-ratio effective rank,
   - Shannon effective rank,
   - Gavish-Donoho denoising rank,
   - cross-validated / oracle low-rank generalization curves.

This is a property of the data, not a training procedure. There is no model to
overfit in the spectral-rank experiment.

---

## Main result 1: Norman 2019 really is ~6 effective ranks

Norman & Weissman 2019 has **236 perturbations + control**, matching the
original claim. On its top 2,000 responsive genes:

| metric | value |
|---|---:|
| effect matrix | 236 perturbations x 2,000 genes |
| participation-ratio effective rank | **6.28** |
| first 6 PCs variance | **71.1%** |
| rank for 50% variance | 2 |
| rank for 90% variance | 35 |
| rank for 95% variance | 67 |
| rank-6 oracle held-out R2 | **0.792** |
| full tested low-rank oracle R2 | 0.931 |

![Norman 2019 spectral analysis](results/Norman2019_de2000_spectral.png)

Important caveat: I do **not** reproduce the literal phrase "6 PCs explain 95%
of total variance" under standard preprocessing. The 95% threshold is higher
because thousands of weakly responding genes form a long flat noise tail. The
robust statement is **~6 effective dimensions**, not "exactly 6 PCs = exactly
95%."

---

## Main result 2: cross-dataset spectral scaling law

I ran the same analysis on 8 open perturbation datasets (CRISPRa, CRISPRi,
CRISPR-KO), using the top 2,000 responsive genes for each screen.

![cross-dataset scaling law](results/scaling_law.png)

| dataset | modality | perturbations | effective rank | first 6 PCs variance | effective rank / max |
|---|---|---:|---:|---:|---:|
| Papalexi 2021 | CRISPR-KO | 91 | **3.38** | 77.8% | 3.7% |
| Norman 2019 | CRISPRa | 236 | **6.28** | 71.1% | 2.7% |
| Replogle RPE1 | CRISPRi | 2,204 | **6.69** | 59.8% | 0.3% |
| Tian 2021 CRISPRa | CRISPRa | 100 | **6.94** | 57.0% | 6.9% |
| Shifrut 2018 | CRISPR-KO | 39 | **10.76** | 50.3% | 27.6% |
| Replogle K562 | CRISPRi | 2,021 | **15.44** | 49.5% | 0.8% |
| Tian 2021 CRISPRi | CRISPRi | 184 | **35.20** | 29.2% | 19.1% |
| Dixit 2016 | CRISPR-KO | 301 | **92.05** | 18.5% | 30.6% |

Takeaways:

- The "rank 6" observation is **true for Norman** and several other screens.
- It is **not universal**. Dixit and Tian CRISPRi have much richer spectra.
- Large screens can still be very low-rank: Replogle RPE1 has 2,204
  perturbations but effective rank only **6.69**.
- Effective rank is therefore not just a function of sample size; it captures
  screen biology, perturbation diversity, cell state, and assay noise.

This is the key paper hook: **spectral rank is a benchmark-difficulty statistic.**

---

## Main result 3: low-rank capacity explains baseline strength

I also evaluated held-out perturbation prediction with:

- **mean baseline**: predict the average training perturbation effect;
- **rank-r oracle ceiling**: project the held-out effect onto the top-r training
  PCA subspace. This is not a deployable predictor because it uses the held-out
  vector to get coefficients; it is an upper bound on what an r-dimensional
  representation can reconstruct.

![baseline evaluation](results/baseline_eval.png)

| dataset | mean baseline R2 | rank-6 oracle R2 | full tested low-rank oracle R2 | useful rank (95% of low-rank gain) |
|---|---:|---:|---:|---:|
| Shifrut 2018 | 0.929 | 0.948 | 0.950 | 20 |
| Papalexi 2021 | 0.080 | 0.705 | 0.790 | 15 |
| Norman 2019 | 0.357 | **0.792** | 0.931 | 50 |
| Replogle RPE1 | 0.322 | **0.724** | 0.873 | 80 |
| Replogle K562 | 0.093 | 0.534 | 0.744 | 80 |
| Tian 2021 CRISPRa | 0.278 | 0.575 | 0.627 | 50 |
| Tian 2021 CRISPRi | 0.227 | 0.358 | 0.418 | 120 |
| Dixit 2016 | 0.386 | 0.472 | 0.541 | 200 |

Interpretation:

- On low-rank screens, a rank-6 representation captures a large fraction of all
  reconstructable signal.
- On high-rank screens, rank 6 is not enough; you need tens to hundreds of
  dimensions.
- That means "foundation models are overkill" is true for many perturbation
  benchmarks, but the precise capacity needed should be predicted from the
  screen spectrum, not asserted universally.

---

## Paper framing

A plausible paper / preprint thesis:

> **Intrinsic spectral rank predicts perturbation-response benchmark difficulty
> and explains why simple baselines often match large single-cell foundation
> models.**

What is already shown here:

1. Reproduces the Norman ~6-effective-rank observation.
2. Extends it to 8 open perturbation screens.
3. Shows that rank is dataset-specific: ~3-7 for some screens, ~35-90 for
   broader/harder screens.
4. Shows rank-6 / low-rank oracle curves line up with where simple baselines
   should or should not work.

What would make this stronger before submission:

- Add Arc / Virtual Cell Challenge data if accessible.
- Add real deployable predictors: mean baseline, ridge regression, reduced-rank
  regression, and compare against published foundation-model scores.
- Add more scPerturb datasets where memory permits (Frangieh RNA was downloaded
  and valid but exceeded the 15 GB RAM limit in this cloud environment).
- Formalize a "capacity needed = function(effective rank)" benchmark rule.

---

## Reproduce

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

# Download datasets from the scPerturb Zenodo record.
python src/download_data.py norman
python src/download_data.py replogle_k562
python src/download_data.py replogle_rpe1
python src/download_data.py dixit
python src/download_data.py papalexi
python src/download_data.py shifrut
python src/download_data.py tian_crispra
python src/download_data.py tian_crispri

# Single-dataset spectral analysis.
python src/spectral_perturbation.py \
    --data data/NormanWeissman2019_filtered.h5ad \
    --name Norman2019 --gene-set de --n-genes 2000

# Cross-dataset spectral scaling law.
python src/scaling_law.py --data-dir analysis_data --outdir results --n-genes 2000

# Baseline / low-rank oracle evaluation.
python src/baseline_eval.py --data-dir analysis_data --outdir results --n-genes 2000
```

Outputs:

- `results/scaling_law.csv`, `results/scaling_law.png`
- `results/baseline_eval.csv`, `results/baseline_eval.png`
- per-dataset spectral figures and component tables in `results/`

Large `.h5ad` files and `analysis_data/` symlinks are git-ignored.
