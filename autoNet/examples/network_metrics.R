# Compute topological summary metrics and detect keystone hub genes
sim <- sim_net(
  N = 180L, P = 24L, family = "gaussian", graph = "hub",
  edge_strength = 0.45, Q = 0L, seed = 19L
)
Y <- sim$Y
colnames(Y) <- paste0("PathwayGene", sprintf("%02d", seq_len(ncol(Y))))

fit <- gnet(Y, family = "gaussian", ic = "support", compute_ci = FALSE, ncores = 1L)

m <- network_metrics(fit)
c(nodes = m$n_nodes, edges = m$n_edges,
  density = round(m$density, 3),
  mean_degree = round(m$mean_degree, 2),
  max_degree = m$max_degree)

# Top inferred hub nodes compared against true simulated hub degrees
true_deg <- rowSums(sim$truth$adj)
names(true_deg) <- colnames(Y)
hub_tbl <- m$hubs
hub_tbl$true_degree <- as.integer(true_deg[hub_tbl$node])
head(hub_tbl, 6L)
