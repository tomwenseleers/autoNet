# Generate synthetic sparse graphical-model benchmarks across families & topologies

# 1. Hub-structured microbiome Poisson-LogNormal counts with library-size offsets
s_pln <- sim_net(
  N = 120L, P = 20L, family = "pln", graph = "hub",
  edge_strength = 0.45, Q = 2L, lib_size_sd = 0.6, seed = 42L
)
c(edges = sum(s_pln$truth$adj[upper.tri(s_pln$truth$adj)]),
  max_deg = max(rowSums(s_pln$truth$adj)),
  mean_count = round(mean(s_pln$Y), 1))

# 2. Zero-inflated PLN (scRNA-seq / rare microbiome taxa) on an Erdos-Renyi graph
s_zi <- sim_net(
  N = 120L, P = 20L, family = "zipln", graph = "er",
  zi_prob = 0.25, seed = 43L
)
c(zero_fraction = round(mean(s_zi$Y == 0), 3),
  edges = sum(s_zi$truth$adj[upper.tri(s_zi$truth$adj)]))

# 3. Gaussian gene network with 2 unobserved global latent confounders
s_lat <- sim_net(
  N = 150L, P = 24L, family = "gaussian", graph = "band",
  n_latent = 2L, latent_sd = 0.8, seed = 44L
)
# Top correlation eigenvalues show the 2 spiked global confounder directions
round(eigen(cor(s_lat$Y), symmetric = TRUE, only.values = TRUE)$values[1:6], 2)
