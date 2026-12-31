# Debiased partial-correlation and precision 95% CIs for a gene regulatory network
sim <- sim_net(
  N = 180L, P = 20L, family = "gaussian", graph = "band",
  edge_strength = 0.45, Q = 1L, seed = 64L
)
Y <- sim$Y
colnames(Y) <- paste0("G", sprintf("%02d", seq_len(ncol(Y))))

fit <- gnet(Y, family = "gaussian", X = sim$X, compute_ci = TRUE, ncores = 1L)

# 1. All-pairs debiased partial-correlation CIs (subject-clustered Huber-White sandwich)
ci_all <- confint(fit, parm = "pcor", type = "sandwich", edges_only = FALSE)
head(ci_all[order(ci_all$p_value), ], 6L)

# Check empirical 95% CI coverage against ground-truth partial correlations
true_pcor <- sim$truth$pcor[upper.tri(sim$truth$pcor)]
mean(ci_all$lower <= true_pcor & true_pcor <= ci_all$upper)

# 2. Selected edges only on the precision-matrix (Omega) scale with observed Fisher SEs
ci_om <- confint(fit, parm = "omega", type = "observed", edges_only = TRUE)
head(ci_om[, c("node1", "node2", "estimate_sparse", "estimate_debiased", "se", "p_value")], 5L)
