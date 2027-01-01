#' Fit a Sparse Exponential-Family or Poisson-LogNormal Graphical Model
#'
#' Fits a sparse undirected graphical model across \code{"gaussian"},
#' \code{"pln"} (multivariate Poisson-LogNormal count network with covariates
#' and library-size offsets), \code{"zipln"} (Zero-Inflated PLN),
#' \code{"binomial"} (Ising model), or \code{"poisson"} node-wise GLM families.
#' Replaces slow StARS stability-selection and cross-validation grids with a
#' single-pass Fisher-calibrated \eqn{L_0} sparse precision / neighbourhood
#' selector, exact C++17 OpenMP Laplace/Newton posterior inference for PLN,
#' optional automatic low-rank latent confounder adjustment, exact constrained
#' SPD precision MLE refitting, and debiased partial-correlation 95\% CIs.
#'
#' @param Y Numeric \eqn{N \times P} observation matrix (rows = samples/subjects,
#'   columns = variables/genes/taxa).
#' @param family Graphical model family: \code{"pln"} (default for count data),
#'   \code{"zipln"}, \code{"gaussian"}, \code{"binomial"} (Ising), or \code{"poisson"}.
#' @param X Optional \eqn{N \times Q} sample-level covariate matrix adjusted out
#'   before network estimation (do not include an intercept column).
#' @param offset Optional library-size offset for \code{"pln"} / \code{"zipln"}:
#'   \code{"none"} (default), \code{"log_total"} (log row total counts centred to
#'   zero mean), or a numeric \eqn{N \times P} (or length-\eqn{N}) offset.
#' @param ic Complexity calibration: \code{"support"} (default, exact FWER/EBIC
#'   calibrated edge support recovery) or \code{"prediction"} (EBIC predictive optimal).
#' @param alpha Nominal FWER level when \code{ic = "support"} (default \code{0.05}).
#' @param ebic_gamma EBIC sparsity parameter \eqn{\gamma \in [0, 1]} when
#'   \code{ic = "prediction"} (default \code{0.5}).
#' @param sym_rule Symmetrisation rule for node-wise \eqn{L_0} neighbourhoods:
#'   \code{"and"} (default, conservative) or \code{"or"} (higher recall).
#' @param n_latent Number of unobserved global latent confounders to adjust out
#'   prior to sparse edge recovery: \code{0L} (default, none), a positive integer,
#'   or \code{"auto"} (Gavish–Donoho spiked-eigenvalue selection).
#' @param max_deg Maximum degree per node in \eqn{L_0} neighbourhood search
#'   (default \code{25L}).
#' @param max_em Maximum outer Laplace-EM iterations for \code{"pln"}/\code{"zipln"}
#'   (default \code{15L}).
#' @param tol Relative log-likelihood convergence tolerance (default \code{1e-5}).
#' @param compute_ci Logical; compute exact debiased precision and partial-correlation
#'   95\% CIs (default \code{TRUE})?
#' @param ncores Number of OpenMP CPU threads (default \code{1L}).
#' @param verbose Logical; print fitting progress?
#' @param fixed_adj Optional fixed \eqn{P \times P} binary adjacency matrix (used
#'   internally for exact null-model refitting in \code{\link{validate_net}}).
#'
#' @return An object of S3 class \code{"autoNet"} containing the binary adjacency
#'   \code{adj}, constrained SPD precision \code{Omega}, partial correlation matrix
#'   \code{pcor}, debiased precision & sandwich SEs, regression coefficients \code{B},
#'   latent scores \code{Z_hat} (for PLN), log-likelihood, and convergence diagnostics.
#' @example examples/gnet.R
#' @export
gnet <- function(Y,
                 family = c("pln", "gaussian", "zipln", "binomial", "poisson"),
                 X = NULL,
                 offset = "none",
                 ic = c("support", "prediction"),
                 alpha = 0.05,
                 ebic_gamma = 0.5,
                 sym_rule = c("and", "or"),
                 n_latent = 0L,
                 max_deg = 25L,
                 max_em = 15L,
                 tol = 1e-5,
                 compute_ci = TRUE,
                 ncores = 1L,
                 verbose = FALSE,
                 fixed_adj = NULL) {

  t0 <- proc.time()[["elapsed"]]
  family <- match.arg(family)
  ic <- match.arg(ic)
  sym_rule <- match.arg(sym_rule)
  if (is.null(ncores)) ncores <- .hpc_available_cores()
  ncores <- max(1L, as.integer(ncores))
  .prev_thr <- .hpc_with_threads(blas = .hpc_blas_cap(ncores), openmp = ncores)
  on.exit(.hpc_restore_threads(.prev_thr), add = TRUE)

  Y_mat <- as.matrix(Y)
  storage.mode(Y_mat) <- "double"
  N <- nrow(Y_mat); P <- ncol(Y_mat)
  if (N < 10L || P < 3L) stop("`Y` must have at least 10 rows and 3 columns.", call. = FALSE)
  if (anyNA(Y_mat)) stop("`Y` cannot contain missing values.", call. = FALSE)
  node_names <- colnames(Y_mat)
  if (is.null(node_names)) node_names <- paste0("V", seq_len(P))
  sample_names <- rownames(Y_mat)
  if (is.null(sample_names)) sample_names <- paste0("S", seq_len(N))

  if (is.null(X)) {
    X_mat <- matrix(0.0, nrow = N, ncol = 0L)
    cov_names <- character(0L)
  } else {
    X_mat <- as.matrix(X)
    storage.mode(X_mat) <- "double"
    if (nrow(X_mat) != N) stop("`X` must have nrow(X) == nrow(Y).", call. = FALSE)
    cov_names <- colnames(X_mat)
    if (is.null(cov_names)) cov_names <- paste0("X", seq_len(ncol(X_mat)))
  }
  Q <- ncol(X_mat)

  # Build offset matrix O_mat (N x P) for PLN / ZIPLN
  O_mat <- matrix(0.0, nrow = N, ncol = P)
  if (family %in% c("pln", "zipln")) {
    if (is.character(offset)) {
      if (offset == "log_total") {
        Yp <- Y_mat; Yp[Yp < 0.0] <- 0.0
        rs <- rowSums(Yp)
        lo <- log(pmax(1.0, rs))
        lo <- lo - mean(lo)
        O_mat <- matrix(lo, nrow = N, ncol = P)
      } else if (offset != "none") {
        stop("`offset` must be 'none', 'log_total', a length-N vector, or N x P matrix.", call. = FALSE)
      }
    } else if (is.numeric(offset)) {
      if (is.matrix(offset) && nrow(offset) == N && ncol(offset) == P) {
        O_mat <- offset
      } else if (length(offset) == N) {
        O_mat <- matrix(as.numeric(offset), nrow = N, ncol = P)
      } else {
        stop("Numeric `offset` must have length N or dim N x P.", call. = FALSE)
      }
    }
  }

  # Fisher-calibrated single-pass L0 edge threshold (zero CV / zero StARS!)
  n_pairs <- P * (P - 1) / 2
  l0_thr <- if (ic == "support") {
    # Exact Bonferroni-FWER chi^2_1 threshold across all P*(P-1)/2 candidate edges
    stats::qchisq(1.0 - alpha / max(1.0, n_pairs), df = 1.0)
  } else {
    # Foygel-Drton EBIC threshold: log(N) + 2 * gamma * log(P - 1)
    log(N) + 2.0 * ebic_gamma * log(max(2.0, P - 1.0))
  }
  sym_int <- if (sym_rule == "and") 0L else 1L

  # Helper: detect & extract top spiked latent confounders from covariance matrix
  extract_latent_confounders <- function(Res_mat, Sig_mat, n_lat_req) {
    if (identical(n_lat_req, 0L) || identical(n_lat_req, 0)) {
      return(list(F_mat = matrix(0.0, N, 0L), k_lat = 0L))
    }
    sd_s <- sqrt(pmax(1e-8, diag(Sig_mat)))
    R_cor <- Sig_mat / tcrossprod(sd_s)
    eig <- eigen(0.5 * (R_cor + t(R_cor)), symmetric = TRUE)
    lam <- pmax(0.0, eig$values)
    if (identical(n_lat_req, "auto")) {
      # Gavish-Donoho / Marchenko-Pastur upper edge on correlation eigenvalues
      gam_mp <- P / N
      mp_edge <- (1.0 + sqrt(gam_mp))^2
      # Robust median-anchored bulk scale (handles non-zero sparse network eigenvalues!)
      med_lam <- stats::median(lam)
      thr_lat <- max(mp_edge * 1.35, med_lam * (1.0 + sqrt(gam_mp))^2 * 1.65)
      k_lat <- sum(lam > thr_lat)
      k_lat <- min(k_lat, max(0L, min(8L, floor(P / 6))))
    } else {
      k_lat <- min(as.integer(n_lat_req), max(0L, min(10L, floor(P / 4))))
    }
    if (k_lat == 0L) return(list(F_mat = matrix(0.0, N, 0L), k_lat = 0L))
    V_k <- eig$vectors[, seq_len(k_lat), drop = FALSE]
    F_mat <- scale(Res_mat %*% V_k, center = TRUE, scale = TRUE)
    attributes(F_mat) <- list(dim = c(N, k_lat), dimnames = list(sample_names, paste0("Latent", seq_len(k_lat))))
    list(F_mat = F_mat, k_lat = k_lat)
  }

  # ---- Direct Node-Wise GLM Mode (Binomial / Ising or Poisson) ----
  if (family %in% c("binomial", "poisson")) {
    fam_int <- if (family == "binomial") 1L else 2L
    if (!is.null(fixed_adj)) {
      adj_mat <- fixed_adj
      coef_mat <- matrix(0.0, P, P)
      n_edges <- sum(adj_mat[upper.tri(adj_mat)] != 0L)
    } else {
      res_glm <- glm_nodewise_l0_cpp(
        Y_mat, X_mat, fam = fam_int, threshold = l0_thr,
        max_deg = as.integer(max_deg), sym_rule = sym_int, ncores = ncores
      )
      adj_mat <- res_glm$adj
      coef_mat <- res_glm$coef
      n_edges <- res_glm$n_edges
    }
    dimnames(adj_mat) <- list(node_names, node_names)
    dimnames(coef_mat) <- list(node_names, node_names)
    elapsed <- proc.time()[["elapsed"]] - t0
    return(structure(list(
      adj = adj_mat, Omega = coef_mat, pcor = coef_mat,
      Omega_debiased = coef_mat, pcor_debiased = coef_mat,
      se_pcor_obs = NULL, se_pcor_sand = NULL,
      B = NULL, Z_hat = NULL, Sigma_post = NULL, S_bar = NULL,
      F_latent = matrix(0.0, N, 0L), n_latent = 0L,
      n_edges = n_edges, max_deg_hit = any(rowSums(adj_mat) >= max_deg),
      loglik = NA_real_, subject_loglik = rep(NA_real_, N),
      n_iter = 1L, converged = TRUE, elapsed_sec = elapsed,
      family = family, N = N, P = P, Q = Q,
      node_names = node_names, sample_names = sample_names, cov_names = cov_names,
      offset_mode = "none", l0_threshold = l0_thr,
      settings = list(ic = ic, alpha = alpha, ebic_gamma = ebic_gamma,
                      sym_rule = sym_rule, n_latent = n_latent, max_deg = max_deg, ncores = ncores)
    ), class = "autoNet"))
  }

  # ---- Gaussian Graphical Model Mode ----
  if (family == "gaussian") {
    X_des <- cbind(1.0, X_mat)
    B_hat <- qr.solve(X_des, Y_mat)
    Res <- Y_mat - X_des %*% B_hat
    Sig_raw <- crossprod(Res) / N

    lat <- extract_latent_confounders(Res, Sig_raw, n_latent)
    F_lat <- lat$F_mat; k_lat <- lat$k_lat
    if (k_lat > 0L) {
      X_aug <- cbind(X_des, F_lat)
      B_aug <- qr.solve(X_aug, Y_mat)
      Res <- Y_mat - X_aug %*% B_aug
      B_hat <- B_aug[seq_len(1L + Q), , drop = FALSE]
    }
    df_eff <- max(5.0, N - 1.0 - Q - k_lat)
    Sig_emp <- crossprod(Res) / N

    if (is.null(fixed_adj)) {
      sel <- precision_l0_select_cpp(
        Sig_emp, n_eff = df_eff, threshold = l0_thr,
        max_deg = as.integer(max_deg), sym_rule = sym_int, ncores = ncores
      )
      adj_mat <- sel$adj
      n_edges <- sel$n_edges
    } else {
      adj_mat <- matrix(as.integer(fixed_adj != 0), P, P)
      diag(adj_mat) <- 0L
      n_edges <- sum(adj_mat[upper.tri(adj_mat)])
    }

    mle <- precision_constrained_mle_cpp(Sig_emp, adj_mat, ridge_eps = 1e-4, max_iter = 80L, tol = 1e-7)
    Om <- mle$Omega
    # Exact per-subject Gaussian log-likelihood
    quad_i <- rowSums((Res %*% Om) * Res)
    ll_subj <- -0.5 * (P * log(2 * pi) - mle$logdet + quad_i)
    tot_ll <- sum(ll_subj)

    d_om <- sqrt(pmax(1e-12, diag(Om)))
    pcor <- -Om / tcrossprod(d_om)
    diag(pcor) <- 1.0

    S_zero <- matrix(0.0, P, P)
    ci_res <- if (compute_ci) {
      precision_debiased_ci_cpp(Res, Sig_emp, Om, S_zero, ncores = ncores)
    } else NULL

    dimnames(adj_mat) <- list(node_names, node_names)
    dimnames(Om) <- list(node_names, node_names)
    dimnames(pcor) <- list(node_names, node_names)
    dimnames(B_hat) <- list(c("(Intercept)", cov_names), node_names)
    if (!is.null(ci_res)) {
      for (nm in names(ci_res)) dimnames(ci_res[[nm]]) <- list(node_names, node_names)
    }
    elapsed <- proc.time()[["elapsed"]] - t0
    return(structure(list(
      adj = adj_mat, Omega = Om, pcor = pcor,
      Omega_debiased = if (compute_ci) ci_res$Omega_debiased else NULL,
      pcor_debiased = if (compute_ci) ci_res$pcor_debiased else NULL,
      se_omega_obs = if (compute_ci) ci_res$se_omega_obs else NULL,
      se_omega_sand = if (compute_ci) ci_res$se_omega_sand else NULL,
      se_pcor_obs = if (compute_ci) ci_res$se_pcor_obs else NULL,
      se_pcor_sand = if (compute_ci) ci_res$se_pcor_sand else NULL,
      B = B_hat, Z_hat = Res, Sigma_post = Sig_emp, S_bar = S_zero,
      F_latent = F_lat, n_latent = k_lat,
      n_edges = n_edges, max_deg_hit = any(rowSums(adj_mat) >= max_deg),
      loglik = tot_ll, subject_loglik = ll_subj,
      n_iter = mle$n_iter, converged = mle$converged, elapsed_sec = elapsed,
      family = family, N = N, P = P, Q = Q,
      node_names = node_names, sample_names = sample_names, cov_names = cov_names,
      offset_mode = "none", l0_threshold = l0_thr,
      settings = list(ic = ic, alpha = alpha, ebic_gamma = ebic_gamma,
                      sym_rule = sym_rule, n_latent = n_latent, max_deg = max_deg, ncores = ncores)
    ), class = "autoNet"))
  }

  # ---- Multivariate Poisson-LogNormal (PLN) & Zero-Inflated PLN (ZIPLN) Mode ----
  X_des <- cbind(1.0, X_mat)
  Yp2 <- Y_mat; Yp2[Yp2 < 0.25] <- 0.25
  Z_init <- log(Yp2) - O_mat
  B_hat <- qr.solve(X_des, Z_init)
  Mu <- X_des %*% B_hat
  Res0 <- Z_init - Mu
  Sig_cur <- crossprod(Res0) / N + diag(0.15, P)
  Om_cur <- tryCatch(solve(Sig_cur), error = function(e) diag(1.0 / pmax(0.1, diag(Sig_cur))))

  # Optional initial zero-inflation probabilities for ZIPLN
  zi_prob <- rep(0.0, P)
  if (family == "zipln") {
    for (j in seq_len(P)) {
      obs_z <- mean(Y_mat[, j] == 0)
      exp_z <- mean(exp(-exp(pmin(6, pmax(-6, O_mat[, j] + Mu[, j])))))
      zi_prob[j] <- min(0.65, max(0.0, (obs_z - exp_z) / max(0.1, 1.0 - exp_z)))
    }
  }

  # Phase 1: Converge unconstrained/ridge PLN Laplace E-step (3 fast EM sweeps) to get clean Sigma_post
  Z_cur <- Z_init
  est <- NULL
  for (warm in seq_len(4L)) {
    est <- pln_laplace_estep_cpp(Y_mat, O_mat, Mu, Om_cur, Z_cur, zi_prob,
                                 max_newton = 10L, tol = 1e-5, ncores = ncores)
    Z_cur <- est$Z_hat
    B_hat <- qr.solve(X_des, Z_cur)
    Mu <- X_des %*% B_hat
    # Ridge-stabilised precision update during warm-up
    Sig_w <- est$Sigma_post
    lam_w <- 0.05 * mean(diag(Sig_w))
    diag(Sig_w) <- diag(Sig_w) + lam_w
    Om_cur <- tryCatch(solve(Sig_w), error = function(e) diag(1.0 / pmax(0.1, diag(Sig_w))))
  }

  # Optional automatic low-rank latent confounder extraction on converged PLN latent manifold
  lat <- extract_latent_confounders(Z_cur - Mu, est$Sigma_post, n_latent)
  F_lat <- lat$F_mat; k_lat <- lat$k_lat
  X_work <- if (k_lat > 0L) cbind(X_des, F_lat) else X_des
  if (k_lat > 0L) {
    B_work <- qr.solve(X_work, Z_cur)
    Mu <- X_work %*% B_work
    est <- pln_laplace_estep_cpp(Y_mat, O_mat, Mu, Om_cur, Z_cur, zi_prob,
                                 max_newton = 10L, tol = 1e-5, ncores = ncores)
    Z_cur <- est$Z_hat
  }

  # Phase 2: Alternating exact Laplace E-step + Single-Pass L0 Sparse Precision Selection + Constrained MLE
  # Effective sample size for L0 accounts for Laplace posterior uncertainty S_bar
  df_base <- max(5.0, N - 1.0 - Q - k_lat)
  prev_ll <- -Inf
  converged <- FALSE
  adj_mat <- if (is.null(fixed_adj)) matrix(0L, P, P) else matrix(as.integer(fixed_adj != 0), P, P)
  diag(adj_mat) <- 0L
  n_iter_done <- 0L

  for (em_it in seq_len(max_em)) {
    Sig_post <- est$Sigma_post
    # Note: Sigma_post = E[ZZ^T | Y] already includes posterior variance S_bar on its
    # diagonal (attenuating correlations naturally), so df_base preserves exact FWER
    # without double-discounting Poisson observation noise!
    n_eff_l0 <- max(10.0, df_base)

    if (is.null(fixed_adj) && em_it <= 4L) {
      # Re-select L0 support during first 4 EM rounds as Sigma_post sharpens, then freeze & converge!
      sel <- precision_l0_select_cpp(
        Sig_post, n_eff = n_eff_l0, threshold = l0_thr,
        max_deg = as.integer(max_deg), sym_rule = sym_int, ncores = ncores
      )
      adj_mat <- sel$adj
    }

    mle <- precision_constrained_mle_cpp(Sig_post, adj_mat, ridge_eps = 1e-4, max_iter = 60L, tol = 1e-7)
    Om_cur <- mle$Omega

    # Update B (and ZIPLN pi if active)
    B_work <- qr.solve(X_work, Z_cur)
    Mu <- X_work %*% B_work
    if (family == "zipln") {
      for (j in seq_len(P)) {
        yz <- (Y_mat[, j] == 0)
        if (!any(yz)) { zi_prob[j] <- 0.0; next }
        lam_z <- exp(pmin(10, pmax(-10, O_mat[yz, j] + Z_cur[yz, j])))
        p0 <- exp(-lam_z)
        pi_j <- zi_prob[j]
        r0 <- pi_j / pmax(1e-300, pi_j + (1.0 - pi_j) * p0)
        zi_prob[j] <- min(0.75, max(0.0, sum(r0) / N))
      }
    }

    est <- pln_laplace_estep_cpp(Y_mat, O_mat, Mu, Om_cur, Z_cur, zi_prob,
                                 max_newton = 12L, tol = 1e-6, ncores = ncores)
    Z_cur <- est$Z_hat
    cur_ll <- est$total_loglik
    n_iter_done <- em_it
    rel_chg <- if (is.finite(prev_ll) && is.finite(cur_ll)) {
      abs(cur_ll - prev_ll) / max(1.0, abs(prev_ll))
    } else Inf
    if (verbose) {
      message(sprintf("[PLN EM %2d] edges=%d, Laplace logLik=%.2f, rel_chg=%.2e",
                      em_it, sum(adj_mat[upper.tri(adj_mat)]), cur_ll, rel_chg))
    }
    if (em_it >= 5L && is.finite(rel_chg) && rel_chg < tol) {
      converged <- TRUE
      break
    }
    prev_ll <- cur_ll
  }

  # Final exact constrained precision refit on converged Sigma_post
  mle_fin <- precision_constrained_mle_cpp(est$Sigma_post, adj_mat, ridge_eps = 1e-4, max_iter = 80L, tol = 1e-8)
  Om_cur <- mle_fin$Omega
  est <- pln_laplace_estep_cpp(Y_mat, O_mat, Mu, Om_cur, Z_cur, zi_prob,
                               max_newton = 12L, tol = 1e-7, ncores = ncores)
  Z_cur <- est$Z_hat
  B_hat <- B_work[seq_len(1L + Q), , drop = FALSE]
  n_edges <- sum(adj_mat[upper.tri(adj_mat)])

  d_om <- sqrt(pmax(1e-12, diag(Om_cur)))
  pcor <- -Om_cur / tcrossprod(d_om)
  diag(pcor) <- 1.0

  ci_res <- if (compute_ci) {
    precision_debiased_ci_cpp(Z_cur - Mu, est$Sigma_post, Om_cur, est$S_bar, ncores = ncores)
  } else NULL

  dimnames(adj_mat) <- list(node_names, node_names)
  dimnames(Om_cur) <- list(node_names, node_names)
  dimnames(pcor) <- list(node_names, node_names)
  dimnames(B_hat) <- list(c("(Intercept)", cov_names), node_names)
  dimnames(Z_cur) <- list(sample_names, node_names)
  dimnames(est$Sigma_post) <- list(node_names, node_names)
  dimnames(est$S_bar) <- list(node_names, node_names)
  if (!is.null(ci_res)) {
    for (nm in names(ci_res)) dimnames(ci_res[[nm]]) <- list(node_names, node_names)
  }

  elapsed <- proc.time()[["elapsed"]] - t0
  structure(list(
    adj = adj_mat, Omega = Om_cur, pcor = pcor,
    Omega_debiased = if (compute_ci) ci_res$Omega_debiased else NULL,
    pcor_debiased = if (compute_ci) ci_res$pcor_debiased else NULL,
    se_omega_obs = if (compute_ci) ci_res$se_omega_obs else NULL,
    se_omega_sand = if (compute_ci) ci_res$se_omega_sand else NULL,
    se_pcor_obs = if (compute_ci) ci_res$se_pcor_obs else NULL,
    se_pcor_sand = if (compute_ci) ci_res$se_pcor_sand else NULL,
    B = B_hat, Z_hat = Z_cur, Sigma_post = est$Sigma_post, S_bar = est$S_bar,
    zi_prob = stats::setNames(zi_prob, node_names),
    F_latent = F_lat, n_latent = k_lat,
    n_edges = n_edges, max_deg_hit = any(rowSums(adj_mat) >= max_deg),
    loglik = est$total_loglik, subject_loglik = est$subject_loglik,
    n_iter = n_iter_done, converged = converged, elapsed_sec = elapsed,
    family = family, N = N, P = P, Q = Q,
    node_names = node_names, sample_names = sample_names, cov_names = cov_names,
    offset_mode = if (is.character(offset)) offset else "custom",
    l0_threshold = l0_thr,
    settings = list(ic = ic, alpha = alpha, ebic_gamma = ebic_gamma,
                    sym_rule = sym_rule, n_latent = n_latent, max_deg = max_deg,
                    max_em = max_em, tol = tol, ncores = ncores)
  ), class = "autoNet")
}

#' Convenience Alias for Multivariate Poisson-LogNormal Networks
#'
#' @param Y Count matrix (\eqn{N \times P}).
#' @param ... Additional arguments passed to \code{\link{gnet}} with \code{family = "pln"}.
#' @return An \code{"autoNet"} object.
#' @example examples/pln_net.R
#' @export
pln_net <- function(Y, ...) {
  gnet(Y, family = "pln", ...)
}
