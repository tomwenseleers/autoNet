# Fit a sparse gene-regulatory Gaussian graphical model and inspect print() & summary()
sim <- sim_net(
  N = 150L, P = 24L, family = "gaussian", graph = "hub",
  edge_strength = 0.45, Q = 1L, seed = 31L
)
Y <- sim$Y
colnames(Y) <- paste0("Gene", sprintf("%02d", seq_len(ncol(Y))))

fit <- gnet(Y, family = "gaussian", X = sim$X, ic = "support", ncores = 1L)

# Concise network fit summary (samples, nodes, density, convergence, log-likelihood)
print(fit)

# Detailed summary including top connected hub genes
summary(fit)
