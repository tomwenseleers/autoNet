# =============================================================================
# autoNet v0.2.0 — Real-World Ecological, Gene-Lipid & Large-Scale Microbiome
# 1. Barro Colorado Island Tropical Forest (vegan::BCI, 50 plots x top 60 trees)
#    PLN count network with library-size offsets + latent confounder adjustment
# 2. Nutrimouse Hepatic Gene-Lipid Network (mixOmics::nutrimouse, 40 x 141)
#    Covariate-adjusted (diet + genotype) sparse Gaussian graphical model
# 3. Large-Scale 200-Taxon Microbiome PLN Network (N = 600, P = 200, 19,900 edges)
#    OpenMP scaling (1 vs 4 vs 8 threads) & accuracy vs glmnet-CV MB
# =============================================================================
suppressPackageStartupMessages({
  library(autoNet)
  library(vegan)
  library(mixOmics)
  library(glmnet)
  library(ggplot2)
  library(patchwork)
})

out_dir <- "C:/Users/bherr/Documents/Github/autoNet/benchmarks"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
ncores_max <- min(8L, parallel::detectCores(logical = FALSE))

# ---- 1. Barro Colorado Island Tropical Forest (vegan::BCI) ----
cat("=== PART 1: Barro Colorado Island Tropical Forest (vegan::BCI) ===\n")
data(BCI)
data(BCI.env)
top60 <- order(colSums(BCI), decreasing = TRUE)[1:60]
Y_bci <- as.matrix(BCI[, top60])
X_bci <- scale(model.matrix(~ EnvHet + Stream, data = BCI.env)[, -1L, drop = FALSE])
sp_bci <- split_net_data(Y_bci, X = X_bci, frac_train = 0.72, seed = 2025L)

fit_bci_full <- pln_net(Y_bci, X = X_bci, offset = "log_total", ic = "prediction",
                        ebic_gamma = 0.5, n_latent = "auto", ncores = ncores_max)
fit_bci_tr <- pln_net(sp_bci$train$Y, X = sp_bci$train$X, offset = "log_total",
                      ic = "prediction", ebic_gamma = 0.5, n_latent = 0L, ncores = ncores_max)
val_bci_tr <- validate_net(fit_bci_tr, sp_bci$val, train_data = sp_bci$train,
                           null_mode = "train_refit", ncores = ncores_max)
val_bci_ui <- validate_net(fit_bci_tr, sp_bci$val, null_mode = "refit", ncores = ncores_max)
print(fit_bci_full)
cat(sprintf("BCI split validation (14 held-out plots): train_refit dLL=+%.1f (t=%.2f, p=%.3g, conf=%s) | UI log_e=%.1f\n",
            val_bci_tr$delta_ll, val_bci_tr$t_stat, val_bci_tr$p_value, val_bci_tr$confirmed, val_bci_ui$log_e))

# ---- 2. Nutrimouse Hepatic Gene-Lipid Network (mixOmics::nutrimouse) ----
cat("\n=== PART 2: Nutrimouse Hepatic Gene-Lipid Network (40 mice x 141 features) ===\n")
data(nutrimouse)
Y_nm <- scale(cbind(as.matrix(nutrimouse$gene), as.matrix(nutrimouse$lipid)))
X_nm <- model.matrix(~ genotype + diet, data = nutrimouse)[, -1L, drop = FALSE]
fit_nm <- gnet(Y_nm, family = "gaussian", X = X_nm, ic = "support", alpha = 0.05,
               n_latent = 0L, ncores = ncores_max)
print(fit_nm)
ci_nm <- confint(fit_nm, parm = "pcor", edges_only = TRUE)
n_gene_lipid <- sum((ci_nm$node1 %in% colnames(nutrimouse$gene) & ci_nm$node2 %in% colnames(nutrimouse$lipid)) |
                    (ci_nm$node2 %in% colnames(nutrimouse$gene) & ci_nm$node1 %in% colnames(nutrimouse$lipid)))
sp_nm <- split_net_data(Y_nm, X = X_nm, frac_train = 0.75, seed = 2025L)
fit_nm_tr <- gnet(sp_nm$train$Y, family = "gaussian", X = sp_nm$train$X, ic = "support", ncores = ncores_max)
val_nm_tr <- validate_net(fit_nm_tr, sp_nm$val, train_data = sp_nm$train, null_mode = "train_refit", ncores = ncores_max)
val_nm_ui <- validate_net(fit_nm_tr, sp_nm$val, null_mode = "refit", ncores = ncores_max)
cat(sprintf("Nutrimouse: %d edges (%d cross-layer gene-lipid) in %.3fs | Val train_refit dLL=+%.1f (p=%.3g, conf=%s) | UI log_e=+%.1f (conf=%s)\n",
            fit_nm$n_edges, n_gene_lipid, fit_nm$elapsed_sec,
            val_nm_tr$delta_ll, val_nm_tr$p_value, val_nm_tr$confirmed,
            val_nm_ui$log_e, val_nm_ui$confirmed))

# ---- 3. Large-Scale 200-Taxon Microbiome PLN Network (N = 600, P = 200, 19,900 edges) ----
cat("\n=== PART 3: 200-Taxon Microbiome PLN Network (N = 600, 19,900 candidate edges) ===\n")
sim_mb <- sim_net(N = 600L, P = 200L, family = "pln", graph = "hub",
                  edge_strength = 0.44, Q = 2L, n_latent = 2L, latent_sd = 0.75,
                  lib_size_sd = 0.5, mean_log_count = 2.1, seed = 2026L)
thr_set <- unique(c(1L, min(4L, ncores_max), ncores_max))
thr_times <- numeric(length(thr_set)); names(thr_times) <- paste0(thr_set, "t")
fit_mb_best <- NULL
for (i in seq_along(thr_set)) {
  nt <- thr_set[i]
  t0 <- proc.time()[["elapsed"]]
  fm <- pln_net(sim_mb$Y, X = sim_mb$X, offset = "log_total",
                ic = "support", alpha = 0.05, n_latent = "auto",
                compute_ci = (nt == ncores_max), max_em = 10L, ncores = nt)
  thr_times[i] <- proc.time()[["elapsed"]] - t0
  ut <- upper.tri(sim_mb$truth$adj)
  tp <- sum(fm$adj[ut] == 1L & sim_mb$truth$adj[ut] == 1L)
  fp <- sum(fm$adj[ut] == 1L & sim_mb$truth$adj[ut] == 0L)
  fn <- sum(fm$adj[ut] == 0L & sim_mb$truth$adj[ut] == 1L)
  f1_v <- 2 * tp / max(1, 2 * tp + fp + fn)
  cat(sprintf("  200-taxon PLN (%d threads): %.2fs | edges=%d (TP=%d, FP=%d, F1=%.3f, n_latent=%d)\n",
              nt, thr_times[i], fm$n_edges, tp, fp, f1_v, fm$n_latent))
  if (nt == ncores_max) {
    fit_mb_best <- fm
    mb_stats <- c(tp = tp, fp = fp, fn = fn, f1 = f1_v)
  }
}

# Time glmnet-CV MB on the exact same 200-taxon dataset for honest speedup ratio!
t0 <- proc.time()[["elapsed"]]
rs <- pmax(1.0, rowSums(sim_mb$Y))
Z_clr <- scale(log(sim_mb$Y / rs * median(rs) + 0.5))
dir_mb <- matrix(0L, 200L, 200L)
for (j in seq_len(200L)) {
  cvf <- cv.glmnet(Z_clr[, -j, drop = FALSE], Z_clr[, j], alpha = 1, nfolds = 5, standardize = FALSE)
  b <- as.numeric(coef(cvf, s = "lambda.1se"))[-1L]
  idx <- setdiff(seq_len(200L), j)
  dir_mb[j, idx[abs(b) > 1e-6]] <- 1L
}
adj_glmnet <- (dir_mb & t(dir_mb)) * 1L; diag(adj_glmnet) <- 0L
t_glmnet_200 <- proc.time()[["elapsed"]] - t0
ut <- upper.tri(sim_mb$truth$adj)
tp_g <- sum(adj_glmnet[ut] == 1L & sim_mb$truth$adj[ut] == 1L)
fp_g <- sum(adj_glmnet[ut] == 1L & sim_mb$truth$adj[ut] == 0L)
fn_g <- sum(adj_glmnet[ut] == 0L & sim_mb$truth$adj[ut] == 1L)
f1_g <- 2 * tp_g / max(1, 2 * tp_g + fp_g + fn_g)
cat(sprintf("  glmnet-CV MB (200 taxa): %.2fs | edges=%d (TP=%d, FP=%d, F1=%.3f)\n",
            t_glmnet_200, sum(adj_glmnet[ut]), tp_g, fp_g, f1_g))

real_res <- list(
  bci = list(n_edges = fit_bci_full$n_edges, n_latent = fit_bci_full$n_latent,
             time = fit_bci_full$elapsed_sec, val_tr = val_bci_tr, val_ui = val_bci_ui),
  nutrimouse = list(n_edges = fit_nm$n_edges, n_gene_lipid = n_gene_lipid,
                    time = fit_nm$elapsed_sec, val_tr = val_nm_tr, val_ui = val_nm_ui),
  microbiome_200 = list(thr_times = thr_times, mb_stats = mb_stats, n_latent = fit_mb_best$n_latent,
                        glmnet_time = t_glmnet_200, glmnet_f1 = f1_g,
                        glmnet_fp = fp_g, glmnet_tp = tp_g)
)
saveRDS(real_res, file.path(out_dir, "real_and_microbiome_results.rds"))

# ---- Publication Figure 2: Real Ecological & Gene-Lipid Networks ----
pal_teal <- "#00798c"; pal_navy <- "#0f2537"; pal_coral <- "#c84b31"
p1 <- plot(fit_bci_full, type = "network", top_nodes = 35L) +
  labs(title = sprintf("A. BCI Tropical Forest PLN Network (50 Plots, 60 Tree Species)"),
       subtitle = sprintf("%d direct edges (n_latent = %d) in %.2fs | Val dLL = +%.1f (p = %.2e)",
                          fit_bci_full$n_edges, fit_bci_full$n_latent, fit_bci_full$elapsed_sec,
                          val_bci_tr$delta_ll, val_bci_tr$p_value)) +
  theme(plot.title = element_text(face = "bold", size = 10.5),
        plot.subtitle = element_text(size = 8.5, color = "#4a5568"))

p2 <- plot(fit_nm, type = "network", top_nodes = 35L) +
  labs(title = "B. Nutrimouse Hepatic Gene-Lipid Network (141 Features)",
       subtitle = sprintf("%d edges (%d cross-layer) in %.3fs | Exact UI log_e = +%.1f",
                          fit_nm$n_edges, n_gene_lipid, fit_nm$elapsed_sec, val_nm_ui$log_e)) +
  theme(plot.title = element_text(face = "bold", size = 10.5),
        plot.subtitle = element_text(size = 8.5, color = "#4a5568"))

fig2 <- (p1 | p2) + plot_annotation(
  title = "Real-World Ecological & Multi-Omic Sparse Conditional-Dependence Networks",
  theme = theme(plot.title = element_text(face = "bold", size = 13, color = pal_navy))
)
ggsave(file.path(out_dir, "fig2_real_networks.png"), fig2, width = 12, height = 5.8, dpi = 240, bg = "white")
ggsave(file.path(out_dir, "fig2_real_networks.pdf"), fig2, width = 12, height = 5.8, bg = "white")

# ---- Publication Figure 3: 200-Taxon Microbiome Scaling & Accuracy ----
df_t <- data.frame(
  Method = factor(c("autoNet PLN\n(8 threads)", "autoNet PLN\n(4 threads)",
                    "autoNet PLN\n(1 thread)", "glmnet-CV MB\n(5-fold CV)"),
                  levels = c("autoNet PLN\n(8 threads)", "autoNet PLN\n(4 threads)",
                             "autoNet PLN\n(1 thread)", "glmnet-CV MB\n(5-fold CV)")),
  Sec = c(thr_times[length(thr_times)], thr_times[min(2L, length(thr_times))],
          thr_times[1L], t_glmnet_200),
  Col = c(pal_teal, "#3a9eb0", pal_navy, pal_coral)
)
pM1 <- ggplot(df_t, aes(Method, Sec, fill = Col)) +
  geom_col(width = 0.58) +
  scale_fill_identity() +
  geom_text(aes(label = sprintf("%.1fs", Sec)), vjust = -0.35, size = 3.3, fontface = "bold", color = pal_navy) +
  coord_cartesian(ylim = c(0, max(df_t$Sec) * 1.18)) +
  labs(title = "A. 200-Taxon Microbiome Runtime (19,900 Edges)",
       subtitle = sprintf("N = 600 samples, 2 hidden confounders | %.1fx speedup over MB-CV",
                          t_glmnet_200 / thr_times[length(thr_times)]),
       x = NULL, y = "Wall-clock runtime (s)") +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 10.5))

df_acc <- data.frame(
  Method = factor(c("autoNet PLN\n(n_latent = 'auto')", "glmnet-CV MB\n(log-TSS)"),
                  levels = c("autoNet PLN\n(n_latent = 'auto')", "glmnet-CV MB\n(log-TSS)")),
  F1 = c(mb_stats["f1"], f1_g),
  Label = c(sprintf("F1 = %.3f\n(TP=%d, FP=%d)", mb_stats["f1"], mb_stats["tp"], mb_stats["fp"]),
            sprintf("F1 = %.3f\n(TP=%d, FP=%d)", f1_g, tp_g, fp_g))
)
pM2 <- ggplot(df_acc, aes(Method, F1, fill = Method)) +
  geom_col(width = 0.5) +
  geom_text(aes(label = Label), vjust = -0.25, size = 3.2, fontface = "bold", color = pal_navy) +
  scale_fill_manual(values = c(pal_teal, pal_coral)) +
  coord_cartesian(ylim = c(0, 1.18)) +
  labs(title = "B. Direct-Edge Accuracy Under 2 Hidden Confounders",
       subtitle = "autoNet removes spurious confounder hairballs automatically",
       x = NULL, y = "Edge F1 score") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", size = 10.5))

fig3 <- (pM1 | pM2) + plot_annotation(
  title = "Large-Scale 200-Taxon Microbiome Poisson-LogNormal Network Benchmark",
  theme = theme(plot.title = element_text(face = "bold", size = 13, color = pal_navy))
)
ggsave(file.path(out_dir, "fig3_microbiome_scaling.png"), fig3, width = 11.2, height = 5.0, dpi = 240, bg = "white")
ggsave(file.path(out_dir, "fig3_microbiome_scaling.pdf"), fig3, width = 11.2, height = 5.0, bg = "white")
cat("Saved fig2_real_networks and fig3_microbiome_scaling cleanly.\n")
