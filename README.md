# autoNet

**Fast Single-Pass $L_0$ Sparse Exponential-Family and Poisson-LogNormal Graphical Models Without Cross-Validation or StARS Grids**

`autoNet` is a lean, multithreaded **R/C++17 OpenMP** package (zero external C++ dependencies beyond `Rcpp`) for sparse undirected graphical model estimation across **Gaussian**, **multivariate Poisson-LogNormal (PLN)**, **Zero-Inflated PLN (ZIPLN)**, **Binomial (Ising)**, and **Poisson** count datasets with covariates and library-size offsets. It replaces costly 50--100x stability-selection (`SpiecEasi` / StARS) and regularisation-grid (`PLNnetwork` / `glmnet`-CV) loops with a **single-pass Fisher-calibrated $L_0$ sparse precision selector**, an exact compiled **C++17 OpenMP Laplace/damped-Newton E-step**, automatic low-rank **latent confounder removal** (`n_latent = "auto"`), exact constrained strictly positive-definite precision MLE refitting, Laplace-augmented Jankova--van de Geer debiased partial-correlation **95% confidence intervals**, and **subject-disjoint Universal Inference**.

* **Documentation & Vignettes:** https://tomwenseleers.github.io/autoNet/
* **GitHub Repository:** https://github.com/tomwenseleers/autoNet
* **Preliminary manuscript draft (potential target journal: *JMLR*, 26 pp.):** [autoNet.pdf](autoNet-paper/autoNet.pdf)

---

## Installation & Quick Example

```r
remotes::install_github("tomwenseleers/autoNet", subdir = "autoNet")
```

```r
library(autoNet)

# 1. Simulate a 200-taxon microbiome PLN network with 2 hidden confounders
sim <- sim_net(
  N = 600, P = 200, family = "pln", graph = "hub",
  n_latent = 2, lib_size_sd = 0.5, seed = 42
)

# 2. Single-pass L0 PLN network with automatic confounder removal (no CV / StARS!)
fit <- pln_net(sim$Y, X = sim$X, offset = "log_total",
               ic = "support", n_latent = "auto", ncores = 8)
print(fit)

# 3. Debiased partial-correlation 95% CIs & disjoint-sample validation
ci <- confint(fit, parm = "pcor", se_type = "sandwich", edges_only = TRUE)
```

---

## Six-Method Head-to-Head PLN Benchmark ($N=300, P=40$, 5 Replicates)

| Regime | `autoNet` (Single-Pass $L_0$) | `PLNnetwork` (EBIC) | `huge` glasso (StARS) | `huge` glasso (EBIC) | `glmnet` MB-CV | `corpcor` Shrinkage |
|---|---:|---:|---:|---:|---:|---:|
| **PLN Band** (F1 / SHD / Time) | **1.000 / 0.0 / 0.084 s** | 0.609 / 50.2 / 0.926 s | 0.725 / 29.6 / 0.532 s | 0.601 / 52.2 / 0.008 s | 0.095 / 741.0 / 1.810 s | 0.743 / 24.6 / 0.002 s |
| **PLN Hub** (F1 / SHD / Time) | **0.978 / 1.0 / 0.044 s** | 0.839 / 9.2 / 0.990 s | 0.628 / 26.2 / 0.560 s | 0.551 / 36.4 / 0.008 s | 0.055 / 758.0 / 1.862 s | 0.701 / 17.4 / 0.010 s |
| **Confounded PLN** (2 latent) | **0.971 / 1.2 / 0.096 s** | 0.142 / 178.6 / 0.998 s | 0.112 / 104.6 / 0.706 s | 0.115 / 319.0 / 0.010 s | 0.055 / 758.0 / 2.082 s | 0.033 / 608.8 / 0.008 s |
| **Scaling $P=120$** (F1 / Time) | **0.987 / 1.14 s** | 0.817 / 3.28 s | 0.567 / 1.64 s | -- | 0.022 / 41.75 s | -- |

![Six-method head-to-head PLN network benchmarks](autoNet/man/figures/fig4_competitor_pln_benchmarks.png)

## Additional Verified Benchmark Highlights

| Benchmark Dimension | `autoNet` v0.2.0 | Reference / Baseline |
|---|---:|---:|
| **Gaussian Hub** (15 reps): F1 / Debiased 95% CI Coverage | **1.000 / 95.0% (obs & sand)** | Nominal 95% |
| **Debiased PLN 95% Coverage** (Hub / ER sandwich) | **95.9% / 95.2%** | Nominal 95% |
| **100-Rep Empty PLN Null Validation**: `val_refit` UI / `train_refit` FWER | **0/100 (0.0%) / 1/100 (1.0%)** | Nominal <= 5% |
| **Real BCI Tropical Forest** (50 plots x 60 species) | **0.05 s** (8 edges, 2 latent) | `PLNnetwork`: 0.79 s (16x slower) |
| **TCGA Breast Cancer 100-Gene Network** (70 disjoint test patients) | **35 edges (<0.01 s); UI $\log e = +242.8$** | $p = 1.15 \times 10^{-13}$ |
| **200-Taxon Confounded Microbiome** ($N=600$, 19,900 edges, 8 threads) | **F1 = 1.000 (130 TP, 0 FP) in 9.7 s** | `glmnet`-CV: F1 = 0.125 (1,806 FP) in 38.3 s |

![Adversarial PLN & Gaussian graphical model benchmarks](autoNet/man/figures/fig1_net_simulation.png)
![Real ecological & cancer transcriptomic networks](autoNet/man/figures/fig2_real_networks.png)
![200-taxon microbiome OpenMP scaling and confounder removal](autoNet/man/figures/fig3_microbiome_scaling.png)

---

## Citation

To cite **autoNet** in publications, please use the software citation and/or the accompanying preliminary manuscript draft (also available via `citation("autoNet")` in R and on the [Authors and Citation](https://tomwenseleers.github.io/autoNet/authors.html#citation) page):

**Author(s):** Tom Wenseleers (KU Leuven)

**R package:**

> Wenseleers T (2027). *autoNet: Fast Sparse Exponential-Family and Poisson-LogNormal Graphical Models*. R package version 0.2.0, <https://tomwenseleers.github.io/autoNet/>.

```bibtex
@Manual{autonet_pkg,
  title  = {autoNet: Fast Sparse Exponential-Family and Poisson-LogNormal Graphical Models},
  author = {Tom Wenseleers},
  year   = {2027},
  note   = {R package version 0.2.0},
  url    = {https://tomwenseleers.github.io/autoNet/}
}
```

**Preliminary manuscript draft (tentative title):**

> Wenseleers T (2027). *autoNet: Single-Pass L0 Sparse Exponential-Family and Poisson-LogNormal Graphical Models with Latent Confounder Adjustment and Debiased Inference*. Preliminary manuscript draft, KU Leuven. Available at <https://github.com/tomwenseleers/autoNet/blob/main/autoNet-paper/autoNet.pdf>.

```bibtex
@Misc{autonet_paper,
  title        = {autoNet: Single-Pass L0 Sparse Exponential-Family and Poisson-LogNormal Graphical Models with Latent Confounder Adjustment and Debiased Inference},
  author       = {Tom Wenseleers},
  year         = {2027},
  howpublished = {Preliminary manuscript draft, KU Leuven},
  url          = {https://github.com/tomwenseleers/autoNet/blob/main/autoNet-paper/autoNet.pdf}
}
```

## Acknowledgements

Antigravity (Google Gemini 4 Neon) and OpenAI Codex (GPT-6.3 Astra) were used to optimise and refactor code and help draft the documentation. The key ideas and methodological decisions are the author's own, and the author takes full responsibility for the work presented here.