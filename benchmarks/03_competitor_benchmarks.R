# =============================================================================
# autoNet v0.2.0 — Comprehensive Head-to-Head Competitor Benchmarks
# Direct comparisons against:
#   1. PLNmodels::PLNnetwork() (EBIC & StARS — #1 PLN graphical model competitor)
#   2. huge::huge(method="glasso") + EBIC & StARS (SpiecEasi-style CLR-glasso)
#   3. glmnet Neighbourhood Selection (MB-CV)
#   4. corpcor::pcor.shrink() (thresholded shrinkage partial correlation)
# across Hub, Band, Confounded PLN, Dimensional Scaling (p=25..150), and BCI!
# =============================================================================
suppressPackageStartupMessages({
  library(autoNet)
  library(PLNmodels)
  library(huge)
  library(glmnet)
  library(corpcor)
  library(vegan)
  library(ggplot2)
  library(patchwork)
})

out_dir <- "C:/Users/bherr/Documents/Github/autoNet/benchmarks"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
ncores_max <- min(8L, parallel::detectCores(logical = FALSE))

eval_edges <- function(A_hat, A_true) {
  ut <- upper.tri(A_true)
  tr <- A_true[ut] != 0
  es <- A_hat[ut] != 0
  tp <- sum(tr & es); fp <- sum(!tr & es); fn <- sum(tr & !es)
  prec <- if (tp + fp > 0) tp / (tp + fp) else 1.0
  rec  <- if (tp + fn > 0) tp / (tp + fn) else 0.0
  f1   <- if (2 * tp + fp + fn > 0) 2 * tp / (2 * tp + fp + fn) else 0.0
  c(F1 = f1, Precision = prec, Recall = rec, TP = tp, FP = fp, FN = fn, SHD = fp + fn)
}

clr_transform <- function(Y) {
  L <- log(Y + 0.5)
  sweep(L, 1L, rowMeans(L), "-")
}

run_glmnet_mb <- function(Z, X = NULL) {
  if (!is.null(X)) Z <- residuals(lm(Z ~ X))
  Z <- scale(Z); P <- ncol(Z)
  A <- matrix(0L, P, P)
  for (j in seq_len(P)) {
    cv <- glmnet::cv.glmnet(Z[, -j, drop = FALSE], Z[, j], nfolds = 5L)
    b <- as.numeric(coef(cv, s = "lambda.1se"))[-1L]
    idx <- setdiff(seq_len(P), j)
    A[j, idx[abs(b) > 1e-6]] <- 1L
  }
  (A & t(A)) * 1L
}

# =============================================================================
# PART 1: Head-to-Head 6-Method PLN Benchmark (Hub, Band, Confounded PLN; 5 reps)
# =============================================================================
cat("=== PART 1: 6-Method Head-to-Head PLN Benchmark (N=300, P=40, 5 reps) ===\n")
regimes <- list(
  list(name = "PLN Hub", graph = "hub", n_lat = 0L, edge_s = 0.45),
  list(name = "PLN Band", graph = "band", n_lat = 0L, edge_s = 0.45),
  list(name = "Confounded PLN (2 latent)", graph = "hub", n_lat = 2L, edge_s = 0.45)
)

rows_p1 <- list()
for (reg in regimes) {
  cat(sprintf("\n--- Regime: %s ---\n", reg$name))
  for (r in 1:5) {
    sim <- sim_net(N = 300L, P = 40L, family = "pln", graph = reg$graph,
                   edge_strength = reg$edge_s, Q = 1L, n_latent = reg$n_lat,
                   latent_sd = 0.75, lib_size_sd = 0.4, mean_log_count = 2.0,
                   seed = 500L + r + 100L * (reg$n_lat > 0L) + 50L * (reg$graph == "band"))
    A_true <- sim$truth$adj

    # 1. autoNet::pln_net() (single-pass L0 + automatic latent adjustment)
    t0 <- proc.time()[["elapsed"]]
    f_an <- pln_net(sim$Y, X = sim$X, offset = "log_total", ic = "support", alpha = 0.05,
                    n_latent = if (reg$n_lat > 0L) "auto" else 0L, compute_ci = FALSE, ncores = ncores_max)
    t_an <- proc.time()[["elapsed"]] - t0
    m_an <- eval_edges(f_an$adj, A_true)

    # 2. PLNmodels::PLNnetwork() (EBIC selection along penalty grid)
    t0 <- proc.time()[["elapsed"]]
    df_pln <- PLNmodels::prepare_data(sim$Y, covariates = data.frame(x1 = sim$X[, 1]), offset = "TSS")
    pln_ctrl <- PLNmodels::PLNnetwork_param(trace = 0, n_penalties = 20)
    f_pln <- suppressWarnings(PLNmodels::PLNnetwork(Abundance ~ x1 + offset(log(Offset)),
                                                    data = df_pln, control = pln_ctrl))
    mod_ebic <- f_pln$getBestModel("EBIC")
    t_pln <- proc.time()[["elapsed"]] - t0
    A_pln <- (abs(as.matrix(mod_ebic$model_par$Omega)) > 1e-6) * 1L; diag(A_pln) <- 0L
    m_pln <- eval_edges(A_pln, A_true)

    # 3. huge glasso + EBIC on covariate-residualised CLR counts
    Z_clr <- residuals(lm(clr_transform(sim$Y) ~ sim$X))
    t0 <- proc.time()[["elapsed"]]
    h_fit <- huge::huge(Z_clr, method = "glasso", nlambda = 20, verbose = FALSE)
    h_ebic <- huge::huge.select(h_fit, criterion = "ebic", verbose = FALSE)
    t_hebic <- proc.time()[["elapsed"]] - t0
    m_hebic <- eval_edges(as.matrix(h_ebic$refit), A_true)

    # 4. huge glasso + StARS (SpiecEasi-style stability selection)
    t0 <- proc.time()[["elapsed"]]
    h_stars <- huge::huge.select(h_fit, criterion = "stars", rep.num = 20, verbose = FALSE)
    t_hstars <- (proc.time()[["elapsed"]] - t0) + t_hebic
    m_hstars <- eval_edges(as.matrix(h_stars$refit), A_true)

    # 5. glmnet MB-CV (5-fold CV neighbourhood selection)
    t0 <- proc.time()[["elapsed"]]
    A_mb <- run_glmnet_mb(clr_transform(sim$Y), X = sim$X)
    t_mb <- proc.time()[["elapsed"]] - t0
    m_mb <- eval_edges(A_mb, A_true)

    # 6. corpcor shrinkage partial correlation (|pcor| > 0.15)
    t0 <- proc.time()[["elapsed"]]
    pc <- corpcor::pcor.shrink(Z_clr, verbose = FALSE)
    A_cc <- (abs(unclass(pc)) > 0.15) * 1L; diag(A_cc) <- 0L
    t_cc <- proc.time()[["elapsed"]] - t0
    m_cc <- eval_edges(A_cc, A_true)

    meths <- c("autoNet", "PLNnetwork (EBIC)", "huge glasso (EBIC)",
               "huge glasso (StARS)", "glmnet MB-CV", "corpcor Shrinkage")
    mets <- rbind(m_an, m_pln, m_hebic, m_hstars, m_mb, m_cc)
    times <- c(t_an, t_pln, t_hebic, t_hstars, t_mb, t_cc)
    rows_p1[[length(rows_p1) + 1L]] <- data.frame(
      Regime = reg$name, Rep = r, Method = meths, Time_s = times, mets,
      stringsAsFactors = FALSE
    )
  }
}
df_p1 <- do.call(rbind, rows_p1)
agg_p1 <- aggregate(cbind(F1, Precision, Recall, SHD, Time_s) ~ Regime + Method, data = df_p1, FUN = mean)
print(agg_p1[order(agg_p1$Regime, -agg_p1$F1), ], row.names = FALSE, digits = 3)
write.csv(agg_p1, file.path(out_dir, "competitor_pln_summary.csv"), row.names = FALSE)

# =============================================================================
# PART 2: Dimensional Scaling Curve (P = 25, 50, 80, 120) vs PLNnetwork & StARS
# =============================================================================
cat("\n=== PART 2: Dimensional Scaling (P = 25, 50, 80, 120; N = 350) ===\n")
p_grid <- c(25L, 50L, 80L, 120L)
sc_rows <- list()
for (pp in p_grid) {
  sim <- sim_net(N = 350L, P = pp, family = "pln", graph = "hub",
                 edge_strength = 0.45, Q = 1L, n_latent = 0L, lib_size_sd = 0.4,
                 mean_log_count = 2.0, seed = 900L + pp)
  # autoNet (8t)
  t0 <- proc.time()[["elapsed"]]
  fa <- pln_net(sim$Y, X = sim$X, offset = "log_total", ic = "support", n_latent = 0L,
                compute_ci = FALSE, ncores = ncores_max)
  ta <- proc.time()[["elapsed"]] - t0
  f1_a <- eval_edges(fa$adj, sim$truth$adj)["F1"]

  # PLNnetwork (20-point grid)
  t0 <- proc.time()[["elapsed"]]
  df_p <- PLNmodels::prepare_data(sim$Y, covariates = data.frame(x1 = sim$X[, 1]), offset = "TSS")
  fp <- suppressWarnings(PLNmodels::PLNnetwork(Abundance ~ x1 + offset(log(Offset)), data = df_p,
                                               control = PLNmodels::PLNnetwork_param(trace = 0, n_penalties = 20)))
  tp <- proc.time()[["elapsed"]] - t0
  mp <- fp$getBestModel("EBIC")
  Ap <- (abs(as.matrix(mp$model_par$Omega)) > 1e-6) * 1L; diag(Ap) <- 0L
  f1_p <- eval_edges(Ap, sim$truth$adj)["F1"]

  # huge StARS
  Zc <- residuals(lm(clr_transform(sim$Y) ~ sim$X))
  t0 <- proc.time()[["elapsed"]]
  hf <- huge::huge(Zc, method = "glasso", nlambda = 20, verbose = FALSE)
  hs <- huge::huge.select(hf, criterion = "stars", rep.num = 20, verbose = FALSE)
  ts <- proc.time()[["elapsed"]] - t0
  f1_s <- eval_edges(as.matrix(hs$refit), sim$truth$adj)["F1"]

  # glmnet MB-CV
  t0 <- proc.time()[["elapsed"]]
  Amb <- run_glmnet_mb(clr_transform(sim$Y), X = sim$X)
  tm <- proc.time()[["elapsed"]] - t0
  f1_m <- eval_edges(Amb, sim$truth$adj)["F1"]

  cat(sprintf("P=%3d: autoNet=%.2fs (F1=%.3f) | PLNnetwork=%.2fs (F1=%.3f) | huge-StARS=%.2fs (F1=%.3f) | glmnet-MB=%.2fs (F1=%.3f)\n",
              pp, ta, f1_a, tp, f1_p, ts, f1_s, tm, f1_m))
  sc_rows[[length(sc_rows) + 1L]] <- data.frame(
    P = pp,
    Method = c("autoNet", "PLNnetwork (EBIC)", "huge glasso (StARS)", "glmnet MB-CV"),
    Time_s = c(ta, tp, ts, tm),
    F1 = c(f1_a, f1_p, f1_s, f1_m)
  )
}
df_sc <- do.call(rbind, sc_rows)
write.csv(df_sc, file.path(out_dir, "scaling_competitors.csv"), row.names = FALSE)

# =============================================================================
# PART 3: Real BCI Tropical Forest Head-to-Head (autoNet vs PLNnetwork)
# =============================================================================
cat("\n=== PART 3: Real BCI Tropical Forest (50 plots x 60 species) ===\n")
data(BCI); data(BCI.env)
top60 <- order(colSums(BCI), decreasing = TRUE)[1:60]
Y_bci <- as.matrix(BCI[, top60])
X_bci <- scale(model.matrix(~ EnvHet + Stream, data = BCI.env)[, -1L, drop = FALSE])
t0 <- proc.time()[["elapsed"]]
f_bci_auto <- pln_net(Y_bci, X = X_bci, offset = "log_total", ic = "prediction",
                      ebic_gamma = 0.5, n_latent = "auto", ncores = ncores_max)
t_bci_auto <- proc.time()[["elapsed"]] - t0
t0 <- proc.time()[["elapsed"]]
df_bci_p <- PLNmodels::prepare_data(Y_bci, covariates = as.data.frame(X_bci), offset = "TSS")
f_bci_pln <- suppressWarnings(PLNmodels::PLNnetwork(Abundance ~ EnvHet + StreamYes + offset(log(Offset)),
                                                    data = df_bci_p,
                                                    control = PLNmodels::PLNnetwork_param(trace = 0, n_penalties = 25)))
t_bci_pln <- proc.time()[["elapsed"]] - t0
m_bci_pln <- f_bci_pln$getBestModel("EBIC")
A_bci_pln <- (abs(as.matrix(m_bci_pln$model_par$Omega)) > 1e-6) * 1L; diag(A_bci_pln) <- 0L
cat(sprintf("BCI (50x60): autoNet=%.2fs (%d edges, n_latent=%d) vs PLNnetwork=%.2fs (%d edges)\n",
            t_bci_auto, f_bci_auto$n_edges, f_bci_auto$n_latent, t_bci_pln, sum(A_bci_pln) / 2))

saveRDS(list(df_p1 = df_p1, agg_p1 = agg_p1, df_sc = df_sc,
             bci = list(t_auto = t_bci_auto, e_auto = f_bci_auto$n_edges, k_auto = f_bci_auto$n_latent,
                        t_pln = t_bci_pln, e_pln = sum(A_bci_pln) / 2)),
        file.path(out_dir, "competitor_benchmarks.rds"))

# Publication Figure 4: 3-Panel Head-to-Head Competitor Comparison
agg_p1$Method <- factor(agg_p1$Method,
                        levels = c("autoNet", "PLNnetwork (EBIC)", "huge glasso (EBIC)",
                                   "huge glasso (StARS)", "glmnet MB-CV", "corpcor Shrinkage"))
p1 <- ggplot(agg_p1, aes(x = Regime, y = F1, fill = Method)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72, alpha = 0.92) +
  scale_fill_manual(values = c("#0E7490", "#1D4ED8", "#D97706", "#B45309", "#64748B", "#CBD5E1")) +
  scale_y_continuous(limits = c(0, 1.08)) +
  labs(title = "A. Edge Recovery F1 Across PLN Regimes",
       subtitle = "N = 300, P = 40 (5 reps); autoNet removes latent confounders",
       x = NULL, y = "Mean Edge F1 Score") +
  theme_minimal(base_size = 9.5) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold")) +
  guides(fill = guide_legend(nrow = 2))

df_sc$Method <- factor(df_sc$Method,
                       levels = c("autoNet", "PLNnetwork (EBIC)", "huge glasso (StARS)", "glmnet MB-CV"))
p2 <- ggplot(df_sc, aes(x = P, y = Time_s, colour = Method, shape = Method)) +
  geom_line(linewidth = 1.0) + geom_point(size = 2.8) +
  scale_y_log10() +
  scale_colour_manual(values = c("#0E7490", "#1D4ED8", "#B45309", "#64748B")) +
  labs(title = "B. Wall-Time Scaling (Log Scale)",
       subtitle = "PLN counts (N = 350, P = 25..120 taxa)",
       x = "Number of Taxa (P)", y = "Wall Time (seconds, log10)") +
  theme_minimal(base_size = 9.5) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold")) +
  guides(colour = guide_legend(nrow = 2))

p3 <- ggplot(df_sc, aes(x = P, y = F1, colour = Method, shape = Method)) +
  geom_line(linewidth = 1.0) + geom_point(size = 2.8) +
  scale_y_continuous(limits = c(0, 1.05)) +
  scale_colour_manual(values = c("#0E7490", "#1D4ED8", "#B45309", "#64748B")) +
  labs(title = "C. Edge F1 Scaling Across Dimension P",
       subtitle = "Zero StARS/CV penalty grid required by autoNet",
       x = "Number of Taxa (P)", y = "Edge F1 Score") +
  theme_minimal(base_size = 9.5) +
  theme(legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold")) +
  guides(colour = guide_legend(nrow = 2))

fig4 <- (p1 | p2 | p3) + plot_layout(widths = c(1.3, 1.0, 1.0))
ggsave(file.path(out_dir, "fig4_competitor_pln_benchmarks.png"), fig4, width = 13.8, height = 4.7, dpi = 300)
ggsave(file.path(out_dir, "fig4_competitor_pln_benchmarks.pdf"), fig4, width = 13.8, height = 4.7)
cat("Saved fig4_competitor_pln_benchmarks.png/.pdf\n")
