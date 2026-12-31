library(autoNet)

# Quickstart: 16S gut microbiome Poisson-LogNormal co-occurrence network
sim <- sim_net(
  N = 120L, P = 18L, family = "pln", graph = "hub",
  edge_strength = 0.45, Q = 1L, lib_size_sd = 0.5, seed = 101L
)
Y <- sim$Y
colnames(Y) <- paste0("Taxon_", sprintf("%02d", seq_len(ncol(Y))))
X <- sim$X
colnames(X) <- "HostDiet"

# Single-pass Fisher-calibrated L0 sparse PLN network (no StARS / CV grid)
fit <- pln_net(Y, X = X, offset = "log_total", max_em = 8L, ncores = 1L)
fit

# Identify keystone hub taxa and inspect debiased partial-correlation 95% CIs
head(network_metrics(fit)$hubs, 5L)
head(confint(fit, parm = "pcor", edges_only = TRUE), 5L)
