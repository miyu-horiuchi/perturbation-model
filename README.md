# perturbation-model -- spectral rank of single-cell perturbation screens

This repo tests a concrete claim about single-cell perturbation data:

> "Perturbation effects are only about 6-dimensional, so billion-parameter
> single-cell perturbation models are probably overkill."

The short answer is:

- **For Norman & Weissman 2019, yes.** The 236-perturbation effect matrix has
  effective rank **6.28**.
- **Across datasets, the number is not always 6.** Some screens are ~3-7
  effective ranks; harder / broader screens can be ~35-90.
- The paper-worthy result is therefore not "all perturbation data is rank 6."
  It is:

> **Intrinsic spectral rank is a measurable complexity statistic for
> perturbation screens, and it helps explain when simple low-rank / linear
> baselines should compete with much larger models.**

---

## The experiment in plain English

Single-cell perturbation datasets measure gene expression after perturbing a
cell: knocking out a gene, knocking down a gene, activating a gene, etc.

For each perturbation, I ask:

> What is the average expression change caused by this perturbation compared to
> control cells?

That gives one long vector per perturbation. Each vector has one entry per gene.
Stack all those vectors into a matrix:

```text
M = perturbation-effect matrix

rows    = perturbations
columns = genes
entry   = average expression change for that gene under that perturbation
```

For example, in Norman 2019:

```text
M has shape: 236 perturbations x 2,000 responsive genes
```

Then I run spectral analysis on this matrix: PCA / SVD.

```text
M = U S V^T
```

The singular values in `S` tell us how many independent directions of variation
exist in the perturbation effects. If only a few singular values are large, the
screen is low-rank: most perturbations are combinations of a few common response
programs.

This is not model training. There is no neural network, no optimizer, and no
overfitting in the spectral-rank experiment. It is just a measurement of the
data matrix.

---

## What "effective rank" means

A matrix can technically have many nonzero singular values while still behaving
like a low-dimensional object. For example, it might have 6 large singular
values and 100 tiny noisy ones.

So I report several rank statistics:

| statistic | meaning |
|---|---|
| **variance explained by first k PCs** | how much total variance lives in the top k directions |
| **rank for 50/90/95% variance** | how many PCs are needed to cross a variance threshold |
| **participation-ratio effective rank** | a soft estimate of "how many dimensions are really being used" |
| **Shannon effective rank** | another soft-rank estimate, more sensitive to the long tail |
| **Gavish-Donoho rank** | estimated denoising rank: how many singular values look like signal |
| **rank-r oracle held-out R2** | how well an r-dimensional subspace can reconstruct held-out perturbations |

The most important number here is the **participation-ratio effective rank**:

```text
effective_rank = (sum_i s_i^2)^2 / sum_i s_i^4
```

where `s_i` are singular values. This number is robust to a long tail of tiny
singular values, which is why it is better than saying "how many PCs until 95%"
when the data has a large noise floor.

---

## Main result 1: Norman 2019 is genuinely about 6 effective ranks

Norman & Weissman 2019 is the dataset closest to the original claim: it has
**236 perturbations + control**.

Using the top 2,000 responsive genes, the perturbation-effect matrix is:

```text
236 perturbations x 2,000 genes
```

The spectral result:

| metric | value |
|---|---:|
| participation-ratio effective rank | **6.28** |
| first 6 PCs variance | **71.1%** |
| rank for 50% variance | 2 |
| rank for 90% variance | 35 |
| rank for 95% variance | 67 |
| rank-6 oracle held-out R2 | **0.792** |
| full tested low-rank oracle R2 | 0.931 |

![Norman 2019 spectral analysis](results/Norman2019_de2000_spectral.png)

### Interpretation

Norman is not literally "6 PCs explain 95%" under standard preprocessing. The
95% threshold is higher because thousands of weakly responding genes create a
long, flat noise tail.

But the robust statement **does hold**:

> Norman's perturbation effects behave like a roughly 6-dimensional object.

That is exactly what the participation-ratio effective rank measures.

---

## Main result 2: the rank-6 claim is not universal

I then ran the same spectral experiment across 8 open perturbation screens from
scPerturb.

Each dataset was processed the same way:

1. normalize counts;
2. compute mean perturbation effect vs control;
3. select the top 2,000 most responsive genes;
4. run SVD / PCA;
5. compute effective rank and other rank statistics.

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

### Interpretation

This is the most important result for a paper:

- Some perturbation screens really are close to rank 6.
- Some are even lower: Papalexi is ~3.4.
- Some are much higher: Dixit is ~92.
- Rank is not determined only by number of perturbations: Replogle RPE1 has
  2,204 perturbations but effective rank only 6.69.

So the correct scientific claim is:

> Perturbation screens have measurable intrinsic spectral complexity. Some
> popular benchmarks are extremely low-rank, which explains why simple baselines
> can look surprisingly strong. Harder screens have higher effective rank and
> should require more model capacity.

---

## Main result 3: low-rank structure explains baseline strength

To connect spectral rank to prediction, I evaluated held-out perturbation
reconstruction.

For each dataset, I held out perturbations and compared:

1. **Mean baseline**: predict the average effect of training perturbations.
2. **Rank-r oracle ceiling**: ask how well a rank-r PCA subspace can reconstruct
   the held-out perturbation effect.

Important: the rank-r curve is an **oracle ceiling**, not a deployed predictor.
It uses the held-out effect to get the best projection coefficients. That means
it answers:

> If the representation only had r dimensions, how much signal could it possibly
> capture?

![baseline evaluation](results/baseline_eval.png)

| dataset | mean baseline R2 | rank-6 oracle R2 | full tested low-rank oracle R2 | useful rank |
|---|---:|---:|---:|---:|
| Shifrut 2018 | 0.929 | 0.948 | 0.950 | 20 |
| Papalexi 2021 | 0.080 | 0.705 | 0.790 | 15 |
| Norman 2019 | 0.357 | **0.792** | 0.931 | 50 |
| Replogle RPE1 | 0.322 | **0.724** | 0.873 | 80 |
| Replogle K562 | 0.093 | 0.534 | 0.744 | 80 |
| Tian 2021 CRISPRa | 0.278 | 0.575 | 0.627 | 50 |
| Tian 2021 CRISPRi | 0.227 | 0.358 | 0.418 | 120 |
| Dixit 2016 | 0.386 | 0.472 | 0.541 | 200 |

### Interpretation

On low-rank screens, rank 6 captures a large amount of reconstructable signal:

- Norman: rank-6 oracle R2 = **0.792**
- Replogle RPE1: rank-6 oracle R2 = **0.724**
- Papalexi: rank-6 oracle R2 = **0.705**

On high-rank screens, rank 6 is not enough:

- Dixit: rank-6 oracle R2 = **0.472**, and the curve keeps improving up to much
  higher ranks.
- Tian CRISPRi: rank-6 oracle R2 = **0.358**, useful rank ~120.

This connects the spectral result to model evaluation: if a benchmark is
low-rank, a simple low-rank model should be hard to beat. If the benchmark is
higher-rank, rank-6 baselines should fail.

---

## What this means for a paper

The original idea was:

> "Perturbation data is 6-dimensional, so huge models are unnecessary."

After running the broader experiment, the stronger and more defensible thesis is:

> **Intrinsic spectral rank predicts perturbation-response benchmark difficulty
> and explains when simple baselines compete with large single-cell foundation
> models.**

A possible paper structure:

1. **Measure spectral rank** across perturbation datasets.
2. **Show benchmark heterogeneity**: some screens are rank ~3-7, others ~35-90.
3. **Show low-rank baselines explain performance** on low-rank benchmarks.
4. **Argue model capacity should be judged relative to measured data rank**, not
   gene count or parameter count.

What is already done here:

- Norman rank-6 observation reproduced.
- 8-dataset scaling-law figure generated.
- Baseline / low-rank oracle evaluation generated.
- Results and figures saved in `results/`.

What should be added before a serious submission:

- Arc / Virtual Cell Challenge dataset, if accessible.
- Deployable predictors: ridge regression, reduced-rank regression, maybe
  nearest-neighbor / mean-effect baselines.
- Direct comparison to published foundation-model scores.
- More datasets after optimizing memory use; Frangieh RNA downloaded and
  validated but exceeded this 15 GB environment during processing.

---

## Files

| file | purpose |
|---|---|
| `src/spectral_perturbation.py` | single-dataset spectral analysis |
| `src/scaling_law.py` | cross-dataset effective-rank scaling-law figure |
| `src/baseline_eval.py` | mean baseline vs rank-r oracle held-out perturbation evaluation |
| `src/rank_vs_nperts.py` | within-dataset rank vs number of sampled perturbations |
| `src/download_data.py` | dataset downloader for scPerturb Zenodo files |
| `results/scaling_law.csv` | cross-dataset rank table |
| `results/scaling_law.png` | cross-dataset rank figure |
| `results/baseline_eval.csv` | baseline / low-rank reconstruction table |
| `results/baseline_eval.png` | baseline / low-rank reconstruction figure |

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

# Make an analysis directory containing only datasets you want in the
# cross-dataset figures. These are symlinks, not copies.
mkdir -p analysis_data
for f in \
  NormanWeissman2019_filtered.h5ad \
  ReplogleWeissman2022_K562_essential.h5ad \
  ReplogleWeissman2022_rpe1.h5ad \
  DixitRegev2016.h5ad \
  PapalexiSatija2021_eccite_RNA.h5ad \
  ShifrutMarson2018.h5ad \
  TianKampmann2021_CRISPRa.h5ad \
  TianKampmann2021_CRISPRi.h5ad; do
  ln -sf ../data/$f analysis_data/$f
done

# Single-dataset spectral analysis.
python src/spectral_perturbation.py \
    --data data/NormanWeissman2019_filtered.h5ad \
    --name Norman2019 --gene-set de --n-genes 2000

# Cross-dataset spectral scaling law.
python src/scaling_law.py --data-dir analysis_data --outdir results --n-genes 2000

# Baseline / low-rank oracle evaluation.
python src/baseline_eval.py --data-dir analysis_data --outdir results --n-genes 2000
```

Large `.h5ad` files and `analysis_data/` symlinks are git-ignored.
