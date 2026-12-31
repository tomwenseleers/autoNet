# 1. Microbiome Poisson-LogNormal (PLN) count network with library-size offsets
sim_pln <- sim_net(
  N = 140L, P = 18L, family = "pln", graph = "band",
  edge_strength = 0.45, Q = 1L, lib_size_sd = 0.5, seed = 42L
)
fit_pln <- gnet(
  sim_pln$Y, family = "pln", X = sim_pln$X, offset = "log_total",
  ic = "support", max_em = 15L, ncores = 1L
)
fit_pln

# Compare recovered sparse edges against the ground-truth banded network
ut <- upper.tri(sim_pln$truth$adj)
tp <- sum(fit_pln$adj[ut] == 1L & sim_pln$truth$adj[ut] == 1L)
fp <- sum(fit_pln$adj[ut] == 1L & sim_pln$truth$adj[ut] == 0L)
c(true_edges = sum(sim_pln$truth$adj[ut]), TP = tp, FP = fp)

# 2. Gene expression Gaussian graphical model with unobserved latent confounders
sim_conf <- sim_net(
  N = 160L, P = 24L, family = "gaussian", graph = "hub",
  edge_strength = 0.45, Q = 0L, n_latent = 2L, latent_sd = 0.75, seed = 11L
)
fit_naive <- gnet(sim_conf$Y, family = "gaussian", n_latent = 0L, compute_ci = FALSE, ncores = 1L)
fit_deconf <- gnet(sim_conf$Y, family = "gaussian", n_latent = "auto", compute_ci = FALSE, ncores = 1L)

ut2 <- upper.tri(sim_conf$truth$adj)
c(
  detected_latent = fit_deconf$n_latent,
  naive_FP = sum(fit_naive$adj[ut2] == 1L & sim_conf$truth$adj[ut2] == 0L),
  deconf_FP = sum(fit_deconf$adj[ut2] == 1L & sim_conf$truth$adj[ut2] == 0L)
)

# 3. Binary presence/absence Ising graphical model (e.g. somatic co-mutations)
sim_bin <- sim_net(
  N = 320L, P = 12L, family = "binomial", graph = "band",
  edge_strength = 0.80, Q = 0L, seed = 7L
)
fit_ising <- gnet(
  sim_bin$Y, family = "binomial",
  ic = "prediction", ebic_gamma = 0.1, sym_rule = "or", ncores = 1L
)
fit_ising
