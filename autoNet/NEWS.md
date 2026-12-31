# autoNet 0.2.0

* Initial public release built directly to battle-tested v0.2.0 standards:
  * Unified sparse graphical models (`gnet()`, `pln_net()`) across Gaussian,
    multivariate Poisson-LogNormal (PLN), Zero-Inflated PLN (ZIPLN), Binomial
    (Ising), and Poisson families with covariates and library-size offsets.
  * Exact compiled C++17 OpenMP Laplace/damped-Newton E-step for PLN/ZIPLN
    returning exact Laplace marginal log-likelihoods and posterior covariances.
  * Single-pass Fisher-calibrated `L0` sparse neighbourhood selection (zero CV /
    zero StARS subsampling grids) followed by exact constrained SPD precision MLE
    refitting (ESL Algorithm 17.1).
  * Automatic low-rank latent confounder adjustment (`n_latent = "auto"`).
  * Debiased precision and partial-correlation 95% confidence intervals
    (`confint()`) with exact Laplace + subject-clustered Huber–White sandwich SEs,
    plus subject-disjoint Universal Inference and paired predictive validation
    (`split_net_data()`, `validate_net()`).
