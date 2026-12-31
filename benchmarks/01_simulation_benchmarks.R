# =============================================================================
# autoNet v0.2.0 — Adversarial Graphical Model Simulation Benchmarks
# Poisson-LogNormal (PLN) count networks with library-size offsets + covariates:
#   1. Edge recovery (F1, Precision, Recall, MCC) & speed vs glmnet-CV MB
#      across Band, Hub, and Erdos-Renyi topologies
#   2. Confounded PLN networks (n_latent = 2): unadjusted vs n_latent = "auto"
#   3. Debiased partial-correlation 95% CI coverage (Gaussian & PLN)
#   4. 100-replicate empty-graph null validation (val_refit UI & train_refit)
# =============================================================================
suppressPackageStartupMessages({
  library(autoNet)
  library(glmnet)
  library(ggplot2)
  library(patchwork)
})

out_dir <- "C:/Users/bherr/Documents/Github/autoNet/benchmarks"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
ncores <- min(4L, parallel::detectCores(logical = FALSE))
cat(sprintf("=== autoNet Simulation Benchmarks (ncores = %d) ===\n", ncores))

eval_edges <- function(adj_hat, adj_true) {
  ut <- upper.tri(adj_true)
  eh <- adj_hat[ut] != 0L; et <- adj_true[ut] != 0L
  tp <- sum(eh & et); fp <- sum(eh & !et); fn <- sum(!eh & et); tn <- sum(!eh & !et)
  prec <- if (tp + fp == 0) 1.0 else tp / (tp + fp)
  rec  <- if (tp + fn == 0) 1.0 else tp / (tp + fn)
  f1   <- if (2 * tp + fp + fn == 0) 1.0 else 2 * tp / (2 * tp + fp + fn)
  den  <- sqrt(as.numeric(tp + fp) * as.numeric(tp + fn) * as.numeric(tn + fp) * as.numeric(tn + fn))
  mcc  <- if (den == 0) 0.0 else (as.numeric(tp) * tn - as.numeric(fp) * fn) / den
  c(tp = tp, fp = fp, fn = fn, prec = prec, rec = rec, f1 = f1, mcc = mcc)
}

# Standard Meinshausen-Buhlmann glmnet-CV baseline on log-transformed TSS counts (SpiecEasi-style)
fit_mb_glmnet_cv <- function(Y, X = NULL) {
  N <- nrow(Y); P <- ncol(Y)
  # CLR-like log-TSS transform
  rs <- pmax(1.0, rowSums(Y))
  Z <- log(Y / rs * median(rs) + 0.5)
  if (!is.null(X)) {
    Xd <- cbind(1.0, X)
    Z <- Z - Xd %*% qr.solve(Xd, Z)
  }
  Z <- scale(Z)
  dir_adj <- matrix(0L, P, P)
  for (j in seq_len(P)) {
    cvf <- cv.glmnet(Z[, -j, drop = FALSE], Z[, j], alpha = 1, nfolds = 5, standardize = FALSE)
    b <- as.numeric(coef(cvf, s = "lambda.1se"))[-1L]
    idx <- setdiff(seq_len(P), j)
    dir_adj[j, idx[abs(b) > 1e-6]] <- 1L
  }
  adj <- (dir_adj & t(dir_adj)) * 1L
  diag(adj) <- 0L
  adj
}

# ---- 1. 20-Rep PLN Network Recovery & Speed Across 3 Topologies + Confounding ----
n_reps <- 15L
topos <- c("band", "hub", "er")
topo_rows <- list()

for (tp_nm in topos) {
  f1_auto <- numeric(n_reps); mcc_auto <- numeric(n_reps); t_auto <- numeric(n_reps)
  f1_mb   <- numeric(n_reps); mcc_mb   <- numeric(n_reps); t_mb   <- numeric(n_reps)
  cov_obs <- numeric(n_reps); cov_sand <- numeric(n_reps)
  for (rep in seq_len(n_reps)) {
    sim <- sim_net(N = 280L, P = 35L, family = "pln", graph = tp_nm,
                   edge_strength = 0.44, Q = 2L, lib_size_sd = 0.5,
                   mean_log_count = 2.2, seed = 100L * match(tp_nm, topos) + rep)
    t0 <- proc.time()[["elapsed"]]
    fit <- pln_net(sim$Y, X = sim$X, offset = "log_total",
                   ic = "support", alpha = 0.05, ncores = ncores)
    t_auto[rep] <- proc.time()[["elapsed"]] - t0
    m_a <- eval_edges(fit$adj, sim$truth$adj)
    f1_auto[rep] <- m_a["f1"]; mcc_auto[rep] <- m_a["mcc"]

    ci_o <- confint(fit, parm = "pcor", type = "observed")
    ci_s <- confint(fit, parm = "pcor", type = "sandwich")
    true_pc <- sim$truth$pcor[upper.tri(sim$truth$pcor)]
    cov_obs[rep]  <- mean(ci_o$lower <= true_pc & true_pc <= ci_o$upper)
    cov_sand[rep] <- mean(ci_s$lower <= true_pc & true_pc <= ci_s$upper)

    # Compare vs glmnet-CV MB on first 6 reps (slow CV loop)
    if (rep <= 6L) {
      t0 <- proc.time()[["elapsed"]]
      adj_mb <- fit_mb_glmnet_cv(sim$Y, sim$X)
      t_mb[rep] <- proc.time()[["elapsed"]] - t0
      m_m <- eval_edges(adj_mb, sim$truth$adj)
      f1_mb[rep] <- m_m["f1"]; mcc_mb[rep] <- m_m["mcc"]
    } else {
      f1_mb[rep] <- NA; mcc_mb[rep] <- NA; t_mb[rep] <- NA
    }
  }
  topo_rows[[tp_nm]] <- data.frame(
    topology = tp_nm,
    f1_auto = mean(f1_auto), mcc_auto = mean(mcc_auto), time_auto = mean(t_auto),
    f1_mb = mean(f1_mb, na.rm = TRUE), mcc_mb = mean(mcc_mb, na.rm = TRUE), time_mb = mean(t_mb, na.rm = TRUE),
    cov_obs = mean(cov_obs), cov_sand = mean(cov_sand), stringsAsFactors = FALSE
  )
  cat(sprintf("  %-4s | autoNet F1=%.3f MCC=%.3f (%.2fs) vs MB-CV F1=%.3f MCC=%.3f (%.2fs) | 95%% cov obs=%.1f%% sand=%.1f%%\n",
              tp_nm, mean(f1_auto), mean(mcc_auto), mean(t_auto),
              mean(f1_mb, na.rm=TRUE), mean(mcc_mb, na.rm=TRUE), mean(t_mb, na.rm=TRUE),
              100 * mean(cov_obs), 100 * mean(cov_sand)))
}
topo_df <- do.call(rbind, topo_rows)

# ---- 2. Confounded PLN (2 Unobserved Global Confounders): Unadjusted vs n_latent="auto" ----
f1_conf_unadj <- numeric(12L); fp_conf_unadj <- numeric(12L)
f1_conf_adj   <- numeric(12L); fp_conf_adj   <- numeric(12L)
lat_sel <- integer(12L)
for (rep in seq_len(12L)) {
  sim_c <- sim_net(N = 300L, P = 35L, family = "pln", graph = "band",
                   edge_strength = 0.44, Q = 1L, n_latent = 2L, latent_sd = 0.8,
                   lib_size_sd = 0.5, mean_log_count = 2.2, seed = 600L + rep)
  f_u <- pln_net(sim_c$Y, X = sim_c$X, offset = "log_total", ic = "support", n_latent = 0L, compute_ci = FALSE, ncores = ncores)
  f_a <- pln_net(sim_c$Y, X = sim_c$X, offset = "log_total", ic = "support", n_latent = "auto", compute_ci = FALSE, ncores = ncores)
  mu <- eval_edges(f_u$adj, sim_c$truth$adj); ma <- eval_edges(f_a$adj, sim_c$truth$adj)
  f1_conf_unadj[rep] <- mu["f1"]; fp_conf_unadj[rep] <- mu["fp"]
  f1_conf_adj[rep]   <- ma["f1"]; fp_conf_adj[rep]   <- ma["fp"]
  lat_sel[rep] <- f_a$n_latent
}
cat(sprintf("Confounded PLN (2 latent): unadj F1=%.3f (FP=%.1f) -> n_latent='auto' F1=%.3f (FP=%.1f, mean k_lat=%.2f)\n",
            mean(f1_conf_unadj), mean(fp_conf_unadj), mean(f1_conf_adj), mean(fp_conf_adj), mean(lat_sel)))

# ---- 3. Gaussian Debiased 95% CI Coverage (15 reps) ----
g_cov_o <- numeric(15L); g_cov_s <- numeric(15L); g_f1 <- numeric(15L)
for (rep in seq_len(15L)) {
  sg <- sim_net(N = 300L, P = 35L, family = "gaussian", graph = "hub", edge_strength = 0.42, Q = 2L, seed = 800L + rep)
  fg <- gnet(sg$Y, family = "gaussian", X = sg$X, ic = "support", ncores = ncores)
  g_f1[rep] <- eval_edges(fg$adj, sg$truth$adj)["f1"]
  co <- confint(fg, "pcor", type = "observed"); cs <- confint(fg, "pcor", type = "sandwich")
  tpc <- sg$truth$pcor[upper.tri(sg$truth$pcor)]
  g_cov_o[rep] <- mean(co$lower <= tpc & tpc <= co$upper)
  g_cov_s[rep] <- mean(cs$lower <= tpc & tpc <= cs$upper)
}
cat(sprintf("Gaussian Hub (15 reps): F1=%.3f | 95%% cov obs=%.1f%% sand=%.1f%%\n",
            mean(g_f1), 100 * mean(g_cov_o), 100 * mean(g_cov_s)))

# ---- 4. 100-Rep Empty-Graph Null FWER & 20-Rep Signal Validation Power ----
fp_null_edges <- integer(100L)
fp_ui_null <- logical(100L); fp_tr_null <- logical(100L)
for (rep in seq_len(100L)) {
  s0 <- sim_net(N = 220L, P = 20L, family = "pln", graph = "empty", Q = 1L,
                lib_size_sd = 0.4, mean_log_count = 2.0, seed = 2000L + rep)
  sp <- split_net_data(s0$Y, X = s0$X, frac_train = 0.65, seed = 2000L + rep)
  f0 <- pln_net(sp$train$Y, X = sp$train$X, offset = "log_total", ic = "support",
                alpha = 0.05, compute_ci = FALSE, ncores = ncores)
  fp_null_edges[rep] <- f0$n_edges
  if (f0$n_edges > 0L) {
    fp_ui_null[rep] <- validate_net(f0, sp$val, null_mode = "refit", ncores = ncores)$confirmed[1L]
    fp_tr_null[rep] <- validate_net(f0, sp$val, train_data = sp$train, null_mode = "train_refit", ncores = ncores)$confirmed[1L]
  }
}
pwr_ui <- logical(20L); pwr_tr <- logical(20L)
for (rep in seq_len(20L)) {
  s1 <- sim_net(N = 240L, P = 20L, family = "pln", graph = "band", edge_strength = 0.44,
                Q = 1L, lib_size_sd = 0.4, mean_log_count = 2.2, seed = 3000L + rep)
  sp <- split_net_data(s1$Y, X = s1$X, frac_train = 0.65, seed = 3000L + rep)
  f1 <- pln_net(sp$train$Y, X = sp$train$X, offset = "log_total", ic = "support",
                compute_ci = FALSE, ncores = ncores)
  pwr_ui[rep] <- validate_net(f1, sp$val, null_mode = "refit", ncores = ncores)$confirmed[1L]
  pwr_tr[rep] <- validate_net(f1, sp$val, train_data = sp$train, null_mode = "train_refit", ncores = ncores)$confirmed[1L]
}
cat(sprintf("100-rep empty PLN null: mean false edges=%.2f | FWER val_refit=%d/100 (%.1f%%), train_refit=%d/100 (%.1f%%) | Signal power: UI=%.0f%%, train_refit=%.0f%%\n",
            mean(fp_null_edges), sum(fp_ui_null), 100 * mean(fp_ui_null),
            sum(fp_tr_null), 100 * mean(fp_tr_null), 100 * mean(pwr_ui), 100 * mean(pwr_tr)))

res <- list(
  topo_df = topo_df,
  conf = list(f1_unadj = mean(f1_conf_unadj), fp_unadj = mean(fp_conf_unadj),
              f1_adj = mean(f1_conf_adj), fp_adj = mean(fp_conf_adj), mean_lat = mean(lat_sel)),
  gauss = list(f1 = mean(g_f1), cov_obs = mean(g_cov_o), cov_sand = mean(g_cov_s)),
  val = list(mean_null_edges = mean(fp_null_edges), fp_ui = mean(fp_ui_null),
             fp_tr = mean(fp_tr_null), pwr_ui = mean(pwr_ui), pwr_tr = mean(pwr_tr))
)
saveRDS(res, file.path(out_dir, "sim_net_results.rds"))
write.csv(topo_df, file.path(out_dir, "sim_net_topologies.csv"), row.names = FALSE)

# ---- Publication 4-Panel Figure 1 ----
pal_teal <- "#00798c"; pal_navy <- "#0f2537"; pal_coral <- "#c84b31"; pal_gold <- "#d9822b"

df_a <- rbind(
  data.frame(Topology = toupper(topo_df$topology), Method = "autoNet PLN (Single-Pass L0)", F1 = topo_df$f1_auto),
  data.frame(Topology = toupper(topo_df$topology), Method = "glmnet-CV MB (5-Fold CV)", F1 = topo_df$f1_mb)
)
df_a$Topology <- factor(df_a$Topology, levels = toupper(topos))
pA <- ggplot(df_a, aes(Topology, F1, fill = Method)) +
  geom_col(position = position_dodge(0.72), width = 0.65) +
  geom_text(aes(label = sprintf("%.3f", F1)), position = position_dodge(0.72),
            vjust = -0.35, size = 3.1, fontface = "bold", color = pal_navy) +
  scale_fill_manual(values = c(pal_teal, "#7a8b99")) +
  coord_cartesian(ylim = c(0, 1.08)) +
  labs(title = "A. PLN Edge Recovery (F1) vs. glmnet-CV MB",
       subtitle = sprintf("Mean fit time: %.2fs (autoNet) vs %.2fs (MB 5-fold CV)",
                          mean(topo_df$time_auto), mean(topo_df$time_mb)),
       x = NULL, y = "Edge F1 score", fill = NULL) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = 10.5))

df_b <- data.frame(
  Regime = factor(c("Gaussian\nHub", "PLN\nBand", "PLN\nHub", "PLN\nErdos-Renyi"),
                  levels = c("Gaussian\nHub", "PLN\nBand", "PLN\nHub", "PLN\nErdos-Renyi")),
  Observed = 100 * c(mean(g_cov_o), topo_df$cov_obs),
  Sandwich = 100 * c(mean(g_cov_s), topo_df$cov_sand)
)
df_b_l <- rbind(
  data.frame(Regime = df_b$Regime, Type = "Observed + Laplace", Cov = df_b$Observed),
  data.frame(Regime = df_b$Regime, Type = "Huber-White Sandwich", Cov = df_b$Sandwich)
)
pB <- ggplot(df_b_l, aes(Regime, Cov, fill = Type)) +
  geom_col(position = position_dodge(0.72), width = 0.65) +
  geom_hline(yintercept = 95, linetype = "dashed", color = pal_navy, linewidth = 0.6) +
  scale_fill_manual(values = c("#3a9eb0", pal_teal)) +
  coord_cartesian(ylim = c(70, 102)) +
  labs(title = "B. Debiased Partial-Correlation 95% Coverage",
       x = NULL, y = "Empirical 95% coverage (%)", fill = NULL) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = 10.5))

df_c <- data.frame(
  Method = factor(c("Unadjusted PLN\n(n_latent = 0)", "Confounder-Adjusted\n(n_latent = 'auto')"),
                  levels = c("Unadjusted PLN\n(n_latent = 0)", "Confounder-Adjusted\n(n_latent = 'auto')")),
  F1 = c(mean(f1_conf_unadj), mean(f1_conf_adj)),
  FP = c(mean(fp_conf_unadj), mean(fp_conf_adj))
)
pC <- ggplot(df_c, aes(Method, F1, fill = Method)) +
  geom_col(width = 0.52) +
  geom_text(aes(label = sprintf("F1=%.3f\n(FP=%.1f)", F1, FP)), vjust = -0.25,
            size = 3.1, fontface = "bold", color = pal_navy) +
  scale_fill_manual(values = c(pal_coral, pal_teal)) +
  coord_cartesian(ylim = c(0, 1.15)) +
  labs(title = "C. Latent Confounder Removal (2 Hidden Factors)",
       subtitle = sprintf("Mean auto-selected latent confounders = %.2f", mean(lat_sel)),
       x = NULL, y = "Direct-edge F1 score") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", size = 10.5))

df_d <- data.frame(
  Test = factor(c("Empty Null\n(val_refit UI)", "Empty Null\n(train_refit)",
                  "Signal Net\n(val_refit UI)", "Signal Net\n(train_refit)"),
                levels = c("Empty Null\n(val_refit UI)", "Empty Null\n(train_refit)",
                           "Signal Net\n(val_refit UI)", "Signal Net\n(train_refit)")),
  Rate = 100 * c(mean(fp_ui_null), mean(fp_tr_null), mean(pwr_ui), mean(pwr_tr)),
  Kind = c("Null FWER (<=5%)", "Null FWER (<=5%)", "Signal Power", "Signal Power")
)
pD <- ggplot(df_d, aes(Test, Rate, fill = Kind)) +
  geom_col(width = 0.58) +
  geom_hline(yintercept = 5, linetype = "dashed", color = pal_coral, linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.0f%%", Rate)), vjust = -0.35, size = 3.2, fontface = "bold", color = pal_navy) +
  scale_fill_manual(values = c("Null FWER (<=5%)" = pal_coral, "Signal Power" = pal_teal)) +
  coord_cartesian(ylim = c(0, 114)) +
  labs(title = "D. Subject-Split Network Validation (100 Null Reps)",
       subtitle = sprintf("Mean false edges on empty PLN graph = %.2f", mean(fp_null_edges)),
       x = NULL, y = "Confirmation rate (%)", fill = NULL) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = 10.5))

fig1 <- (pA | pB) / (pC | pD) + plot_annotation(
  title = "autoNet v0.2.0: Adversarial Poisson-LogNormal & Gaussian Network Benchmarks",
  subtitle = "Zero-CV single-pass L0 precision selection | Exact C++17 OpenMP Laplace E-step | Debiased partial-correlation CIs",
  theme = theme(plot.title = element_text(face = "bold", size = 13, color = pal_navy),
                plot.subtitle = element_text(size = 9.5, color = "#4a5568"))
)
ggsave(file.path(out_dir, "fig1_net_simulation.png"), fig1, width = 11.5, height = 8.4, dpi = 240, bg = "white")
ggsave(file.path(out_dir, "fig1_net_simulation.pdf"), fig1, width = 11.5, height = 8.4, bg = "white")
cat("Saved fig1_net_simulation.png/.pdf cleanly.\n")
