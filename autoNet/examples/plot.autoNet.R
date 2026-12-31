# Visualise a sparse microbiome PLN network: heatmap, graph & degree distribution
sim <- sim_net(
  N = 140L, P = 18L, family = "pln", graph = "hub",
  edge_strength = 0.45, Q = 1L, seed = 52L
)
Y <- sim$Y
colnames(Y) <- paste0("OTU", sprintf("%02d", seq_len(ncol(Y))))

fit <- pln_net(Y, X = sim$X, offset = "log_total", max_em = 8L, ncores = 1L)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  # 1. Sparse partial-correlation matrix heatmap
  p_heat <- plot(fit, type = "pcor", top_nodes = 15L)
  print(p_heat)

  # 2. Circular interaction graph weighted by partial correlation magnitude
  p_net <- plot(fit, type = "network", top_nodes = 15L)
  print(p_net)

  # 3. Node degree distribution
  p_deg <- plot(fit, type = "degree")
  print(p_deg)
}
