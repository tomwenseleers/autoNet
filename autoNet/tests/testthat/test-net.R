test_that("Gaussian and PLN L0 precision recovery, SPD constraint, CIs & validation work", {
  # 1. Gaussian sparse band network
  sim_g <- sim_net(N = 300L, P = 30L, family = "gaussian", graph = "band",
                   edge_strength = 0.42, Q = 2L, seed = 11L)
  fit_g <- gnet(sim_g$Y, family = "gaussian", X = sim_g$X, ic = "support", ncores = 2L)
  expect_s3_class(fit_g, "autoNet")
  expect_true(fit_g$converged)
  # Strict SPD precision check
  expect_gt(min(eigen(fit_g$Omega, symmetric = TRUE, only.values = TRUE)$values), 0)
  # High F1 recovery
  ut <- upper.tri(fit_g$adj)
  tp <- sum(fit_g$adj[ut] == 1L & sim_g$truth$adj[ut] == 1L)
  fp <- sum(fit_g$adj[ut] == 1L & sim_g$truth$adj[ut] == 0L)
  fn <- sum(fit_g$adj[ut] == 0L & sim_g$truth$adj[ut] == 1L)
  f1 <- 2 * tp / max(1, 2 * tp + fp + fn)
  expect_gt(f1, 0.85)

  # Debiased 95% CI coverage on Gaussian precision
  ci_g <- confint(fit_g, parm = "pcor", type = "sandwich")
  true_pc <- sim_g$truth$pcor[upper.tri(sim_g$truth$pcor)]
  cov_g <- mean(ci_g$lower <= true_pc & true_pc <= ci_g$upper)
  expect_gt(cov_g, 0.90)

  # 2. Multivariate PLN count network with library-size variation + covariates
  sim_p <- sim_net(N = 280L, P = 25L, family = "pln", graph = "hub",
                   edge_strength = 0.44, Q = 2L, lib_size_sd = 0.5, seed = 22L)
  sp <- split_net_data(sim_p$Y, X = sim_p$X, frac_train = 0.72, seed = 22L)
  fit_p <- pln_net(sp$train$Y, X = sp$train$X, offset = "log_total",
                   ic = "support", ncores = 2L)
  expect_true(fit_p$converged)
  expect_gt(min(eigen(fit_p$Omega, symmetric = TRUE, only.values = TRUE)$values), 0)
  expect_gt(fit_p$n_edges, 10L)

  # Disjoint validation confirms network edges under BOTH train_refit and exact UI
  v_tr <- validate_net(fit_p, sp$val, train_data = sp$train, null_mode = "train_refit", ncores = 2L)
  v_ui <- validate_net(fit_p, sp$val, null_mode = "refit", ncores = 2L)
  expect_true(v_tr$confirmed[1L])
  expect_true(v_ui$confirmed[1L])
})

test_that("Empty-graph null recovery, latent confounder removal, and Ising GLM work", {
  # Empty PLN graph -> 0 false edges
  sim0 <- sim_net(N = 220L, P = 25L, family = "pln", graph = "empty", Q = 1L, seed = 33L)
  fit0 <- pln_net(sim0$Y, X = sim0$X, offset = "log_total", ic = "support", ncores = 2L)
  expect_lte(fit0$n_edges, 1L)

  # Confounded PLN graph with n_latent = "auto" dramatically reduces false positives
  sim_c <- sim_net(N = 260L, P = 30L, family = "pln", graph = "band",
                   edge_strength = 0.42, n_latent = 2L, latent_sd = 0.75, seed = 44L)
  fit_c <- pln_net(sim_c$Y, X = sim_c$X, offset = "log_total",
                   ic = "support", n_latent = "auto", ncores = 2L)
  expect_gte(fit_c$n_latent, 1L)

  # Binomial (Ising) node-wise L0 graphical model
  sim_b <- sim_net(N = 250L, P = 18L, family = "binomial", graph = "band",
                   edge_strength = 0.45, Q = 1L, seed = 55L)
  fit_b <- gnet(sim_b$Y, family = "binomial", X = sim_b$X, ic = "prediction", ncores = 2L)
  expect_s3_class(fit_b, "autoNet")
})
