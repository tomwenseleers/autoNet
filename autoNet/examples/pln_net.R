# 16S gut microbiome co-occurrence network adjusting for sequencing depth & host covariates
sim <- sim_net(
  N = 150L, P = 18L, family = "pln", graph = "hub",
  edge_strength = 0.45, Q = 2L, lib_size_sd = 0.6, seed = 24L
)
Y <- sim$Y
colnames(Y) <- c(
  "Bacteroides", "Prevotella", "Faecalibacterium", "Roseburia",
  "Blautia", "Ruminococcus", "Akkermansia", "Bifidobacterium",
  "Lactobacillus", "Alistipes", "Parabacteroides", "Coprococcus",
  "Dorea", "Veillonella", "Streptococcus", "Enterococcus",
  "Escherichia", "Clostridium"
)
X <- sim$X
colnames(X) <- c("Age", "BMI")

# Convenience wrapper for gnet(..., family = "pln")
fit <- pln_net(Y, X = X, offset = "log_total", ic = "support", max_em = 8L, ncores = 1L)
fit

# Precision/recall of recovered microbial interactions
ut <- upper.tri(sim$truth$adj)
tp <- sum(fit$adj[ut] == 1L & sim$truth$adj[ut] == 1L)
fp <- sum(fit$adj[ut] == 1L & sim$truth$adj[ut] == 0L)
fn <- sum(fit$adj[ut] == 0L & sim$truth$adj[ut] == 1L)
c(TP = tp, FP = fp, FN = fn)

# Posterior latent log-abundances Z_hat and strongest conditional partial correlations
round(fit$Z_hat[1:4, 1:4], 2)
ci_top <- confint(fit, edges_only = TRUE)
head(ci_top[order(abs(ci_top$estimate_sparse), decreasing = TRUE), ], 5L)
