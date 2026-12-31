#' Debiased Partial-Correlation and Precision Confidence Intervals for autoNet
#'
#' Returns frequentist confidence intervals and Wald p-values for every node pair
#' (or selected edges) computed from Jankova–van de Geer debiased precision
#' estimates and exact Laplace/sandwich standard errors.
#'
#' @param object An \code{"autoNet"} object fitted by \code{\link{gnet}}.
#' @param parm \code{"pcor"} (partial correlations, default) or \code{"omega"} (precision entries).
#' @param level Confidence level (default \code{0.95}).
#' @param type \code{"sandwich"} (subject-clustered Huber–White + Laplace, default)
#'   or \code{"observed"} (asymptotic Fisher + Laplace).
#' @param edges_only Logical; if \code{TRUE}, return only edges present in \code{object$adj}
#'   (default \code{FALSE}, returning all \eqn{P(P-1)/2} node pairs).
#' @param ... Unused.
#'
#' @return A data frame with columns \code{node1}, \code{node2}, \code{selected},
#'   \code{estimate_sparse}, \code{estimate_debiased}, \code{se}, \code{lower},
#'   \code{upper}, \code{z}, and \code{p_value}.
#' @example examples/confint.autoNet.R
#' @export
confint.autoNet <- function(object, parm = c("pcor", "omega"),
                            level = 0.95, type = c("sandwich", "observed"),
                            edges_only = FALSE, ...) {
  parm <- match.arg(parm)
  type <- match.arg(type)
  if (is.null(object$pcor_debiased)) {
    stop("Debiased CIs are only available for 'gaussian', 'pln', and 'zipln' fits with compute_ci = TRUE.", call. = FALSE)
  }
  z_crit <- stats::qnorm(0.5 + 0.5 * level)
  est_sp <- if (parm == "pcor") object$pcor else object$Omega
  est_db <- if (parm == "pcor") object$pcor_debiased else object$Omega_debiased
  se_mat <- if (parm == "pcor") {
    if (type == "sandwich") object$se_pcor_sand else object$se_pcor_obs
  } else {
    if (type == "sandwich") object$se_omega_sand else object$se_omega_obs
  }
  idx <- which(upper.tri(object$adj), arr.ind = TRUE)
  if (edges_only) {
    keep <- object$adj[idx] != 0L
    idx <- idx[keep, , drop = FALSE]
  }
  if (nrow(idx) == 0L) {
    return(data.frame(node1 = character(0), node2 = character(0), selected = logical(0),
                      estimate_sparse = numeric(0), estimate_debiased = numeric(0),
                      se = numeric(0), lower = numeric(0), upper = numeric(0),
                      z = numeric(0), p_value = numeric(0)))
  }
  est_d <- est_db[idx]
  se_v <- se_mat[idx]
  lo <- est_d - z_crit * se_v
  hi <- est_d + z_crit * se_v
  if (parm == "pcor") {
    lo <- pmax(-1.0, lo); hi <- pmin(1.0, hi)
  }
  zv <- est_d / pmax(1e-12, se_v)
  data.frame(
    node1 = object$node_names[idx[, 1L]],
    node2 = object$node_names[idx[, 2L]],
    selected = object$adj[idx] != 0L,
    estimate_sparse = est_sp[idx],
    estimate_debiased = est_d,
    se = se_v,
    lower = lo,
    upper = hi,
    z = zv,
    p_value = 2.0 * stats::pnorm(-abs(zv)),
    stringsAsFactors = FALSE
  )
}

#' Split Graphical-Model Data Strictly by Independent Samples/Subjects
#'
#' @param Y Numeric \eqn{N \times P} data matrix.
#' @param X Optional \eqn{N \times Q} covariate matrix.
#' @param frac_train Fraction of subjects assigned to training (default \code{0.70}).
#' @param seed Optional random seed.
#' @return A list with \code{train}, \code{val}, \code{train_idx}, and \code{val_idx}.
#' @example examples/split_net_data.R
#' @export
split_net_data <- function(Y, X = NULL, frac_train = 0.70, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  N <- nrow(Y)
  tr_idx <- sort(sample.int(N, size = max(5L, round(frac_train * N))))
  va_idx <- setdiff(seq_len(N), tr_idx)
  list(
    train = list(Y = Y[tr_idx, , drop = FALSE],
                 X = if (is.null(X)) NULL else as.matrix(X)[tr_idx, , drop = FALSE]),
    val   = list(Y = Y[va_idx, , drop = FALSE],
                 X = if (is.null(X)) NULL else as.matrix(X)[va_idx, , drop = FALSE]),
    train_idx = tr_idx,
    val_idx = va_idx
  )
}

#' Subject-Disjoint Out-of-Sample Network Validation (Universal Inference & Paired Predictive)
#'
#' Validates whether the discovered sparse conditional-dependence network
#' (\eqn{\hat{\Omega}}) genuinely improves out-of-sample held-out log-likelihood
#' over the diagonal (independent-nodes) null model on strictly disjoint subjects.
#' Supports both exact finite-sample composite-null Universal Inference
#' (\code{null_mode = "refit"}) and paired subject-clustered predictive tests
#' (\code{null_mode = "train_refit"}).
#'
#' @param object An \code{"autoNet"} object trained on \code{train_data}.
#' @param val_data Validation list \code{list(Y = ..., X = ...)}.
#' @param train_data Optional training list (required when \code{null_mode = "train_refit"}).
#' @param null_mode \code{"train_refit"} (default) or \code{"refit"} (exact UI e-value).
#' @param alpha Nominal Type-I error rate (default \code{0.05}).
#' @param ncores Number of OpenMP threads.
#'
#' @return A one-row data frame with \code{test}, \code{null_mode}, \code{n_edges},
#'   \code{delta_ll}, \code{t_stat}, \code{log_e}, \code{p_value}, and \code{confirmed}.
#' @example examples/validate_net.R
#' @export
validate_net <- function(object, val_data, train_data = NULL,
                         null_mode = c("train_refit", "refit"),
                         alpha = 0.05, ncores = object$settings$ncores) {
  stopifnot(inherits(object, "autoNet"))
  null_mode <- match.arg(null_mode)
  if (!(object$family %in% c("gaussian", "pln", "zipln"))) {
    stop("validate_net() requires 'gaussian', 'pln', or 'zipln' family.", call. = FALSE)
  }
  if (object$n_latent > 0L) {
    warning("Model was fitted with unobserved latent confounders (n_latent > 0); validate_net() evaluates the conditional residual precision directly on raw validation observations.", call. = FALSE)
  }
  if (null_mode == "train_refit" && is.null(train_data)) {
    stop("`train_data` is required when `null_mode = 'train_refit'`.", call. = FALSE)
  }

  Y_v <- as.matrix(val_data$Y); storage.mode(Y_v) <- "double"
  N_v <- nrow(Y_v); P <- ncol(Y_v)
  X_v <- if (object$Q > 0L) cbind(1.0, as.matrix(val_data$X)) else matrix(1.0, N_v, 1L)

  O_v <- matrix(0.0, N_v, P)
  if (object$family %in% c("pln", "zipln") && object$offset_mode == "log_total") {
    Yp_v <- Y_v; Yp_v[Yp_v < 0.0] <- 0.0
    lo <- log(pmax(1.0, rowSums(Yp_v)))
    O_v <- matrix(lo - mean(lo), N_v, P)
  }

  score_model_on_val <- function(mod) {
    if (mod$family == "gaussian") {
      Res_v <- Y_v - X_v %*% mod$B
      ld <- as.numeric(determinant(mod$Omega, logarithm = TRUE)$modulus)
      quad_v <- rowSums((Res_v %*% mod$Omega) * Res_v)
      return(-0.5 * (P * log(2 * pi) - ld + quad_v))
    } else {
      Mu_v <- X_v %*% mod$B
      Yp_v2 <- Y_v; Yp_v2[Yp_v2 < 0.25] <- 0.25
      Z_v0 <- log(Yp_v2) - O_v
      ev <- pln_laplace_estep_cpp(Y_v, O_v, Mu_v, mod$Omega, Z_v0,
                                  as.numeric(mod$zi_prob), max_newton = 12L,
                                  tol = 1e-6, ncores = ncores)
      return(ev$subject_loglik)
    }
  }

  ll_full <- score_model_on_val(object)
  adj_zero <- matrix(0L, P, P)

  if (null_mode == "train_refit") {
    fit_0 <- gnet(
      train_data$Y, family = object$family, X = train_data$X,
      offset = object$offset_mode, n_latent = 0L, compute_ci = FALSE,
      fixed_adj = adj_zero, max_em = 8L, ncores = ncores
    )
    ll_null <- score_model_on_val(fit_0)
    diffs <- ll_full - ll_null
    dll <- sum(diffs)
    sdd <- stats::sd(diffs)
    t_st <- if (is.finite(sdd) && sdd > 1e-12) mean(diffs) / (sdd / sqrt(length(diffs))) else 0.0
    pv <- stats::pt(t_st, df = max(1L, length(diffs) - 1L), lower.tail = FALSE)
    data.frame(
      test = "network_edges", null_mode = null_mode, n_edges = object$n_edges,
      delta_ll = dll, t_stat = t_st, log_e = NA_real_, p_value = pv,
      confirmed = (pv <= alpha) && (object$n_edges > 0L), stringsAsFactors = FALSE
    )
  } else {
    # Exact composite-null Universal Inference: refit diagonal (empty-graph) MLE on val_data!
    fit_val0 <- gnet(
      val_data$Y, family = object$family, X = val_data$X,
      offset = object$offset_mode, n_latent = 0L, compute_ci = FALSE,
      fixed_adj = adj_zero, max_em = 8L, ncores = ncores
    )
    log_e <- sum(ll_full) - fit_val0$loglik
    ev_num <- exp(min(700.0, log_e))
    pv <- min(1.0, 1.0 / max(1e-300, ev_num))
    data.frame(
      test = "network_edges", null_mode = null_mode, n_edges = object$n_edges,
      delta_ll = log_e, t_stat = NA_real_, log_e = log_e, p_value = pv,
      confirmed = (pv <= alpha) && (object$n_edges > 0L), stringsAsFactors = FALSE
    )
  }
}

#' Compute Topological Summary Metrics for an autoNet Graph
#'
#' @param object An \code{"autoNet"} object.
#' @return A list with \code{n_nodes}, \code{n_edges}, \code{density},
#'   \code{mean_degree}, \code{max_degree}, \code{degree}, and \code{hubs}.
#' @example examples/network_metrics.R
#' @export
network_metrics <- function(object) {
  stopifnot(inherits(object, "autoNet"))
  deg <- rowSums(object$adj != 0L)
  ord <- order(deg, decreasing = TRUE)
  P <- object$P
  list(
    n_nodes = P,
    n_edges = object$n_edges,
    density = object$n_edges / max(1, P * (P - 1) / 2),
    mean_degree = mean(deg),
    max_degree = max(deg),
    degree = deg,
    hubs = data.frame(node = names(deg)[ord[seq_len(min(10L, P))]],
                      degree = as.integer(deg[ord[seq_len(min(10L, P))]]),
                      stringsAsFactors = FALSE)
  )
}
