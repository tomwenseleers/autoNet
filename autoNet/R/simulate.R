#' Simulate Sparse Exponential-Family and Poisson-LogNormal Graphical Models
#'
#' Generates synthetic network datasets with known sparse precision matrix
#' \eqn{\Omega^*} (\code{"band"}, \code{"hub"}, \code{"er"}, or \code{"empty"}),
#' optional covariates, varying library-size offsets, and optional unobserved
#' global latent confounders.
#'
#' @param N Number of samples (default \code{300L}).
#' @param P Number of nodes/variables (default \code{50L}).
#' @param family \code{"pln"} (default), \code{"gaussian"}, \code{"zipln"}, or \code{"binomial"}.
#' @param graph Graph topology: \code{"band"}, \code{"hub"}, \code{"er"}, or \code{"empty"}.
#' @param edge_strength Partial-correlation edge magnitude (default \code{0.42}).
#' @param Q Number of observed sample covariates (default \code{2L}).
#' @param n_latent Number of unobserved global latent confounders (default \code{0L}).
#' @param latent_sd Standard deviation of unobserved confounder loadings (default \code{0.6}).
#' @param lib_size_sd SD of log library-size variation across samples for PLN (default \code{0.5}).
#' @param mean_log_count Baseline mean log count for PLN (default \code{2.0}).
#' @param zi_prob Structural zero probability for \code{"zipln"} (default \code{0.15}).
#' @param seed Random seed.
#'
#' @return A list with \code{Y}, \code{X}, \code{offset}, and \code{truth}
#'   (\code{adj}, \code{Omega}, \code{pcor}, \code{B}, \code{Z}).
#' @example examples/sim_net.R
#' @export
sim_net <- function(N = 300L, P = 50L,
                    family = c("pln", "gaussian", "zipln", "binomial"),
                    graph = c("band", "hub", "er", "empty"),
                    edge_strength = 0.42,
                    Q = 2L,
                    n_latent = 0L,
                    latent_sd = 0.6,
                    lib_size_sd = 0.5,
                    mean_log_count = 2.0,
                    zi_prob = 0.15,
                    seed = 42L) {
  set.seed(seed)
  family <- match.arg(family)
  graph <- match.arg(graph)

  adj <- matrix(0L, P, P)
  Om <- diag(1.0, P)
  if (graph == "band") {
    for (j in seq_len(P - 1L)) {
      adj[j, j + 1L] <- 1L; adj[j + 1L, j] <- 1L
      sgn <- ifelse(j %% 2L == 0L, 1.0, -1.0)
      Om[j, j + 1L] <- sgn * edge_strength
      Om[j + 1L, j] <- sgn * edge_strength
    }
  } else if (graph == "hub") {
    n_hubs <- max(2L, floor(P / 6L))
    hub_ids <- round(seq(2, P - 1L, length.out = n_hubs))
    for (h in hub_ids) {
      nbrs <- setdiff(seq(max(1L, h - 2L), min(P, h + 2L)), h)
      for (u in nbrs) {
        adj[h, u] <- 1L; adj[u, h] <- 1L
        sgn <- ifelse((h + u) %% 2L == 0L, 1.0, -1.0)
        Om[h, u] <- sgn * edge_strength
        Om[u, h] <- sgn * edge_strength
      }
    }
  } else if (graph == "er") {
    prob_e <- min(0.15, 2.2 / P)
    for (i in seq_len(P - 1L)) {
      for (j in (i + 1L):P) {
        if (stats::runif(1L) < prob_e) {
          adj[i, j] <- 1L; adj[j, i] <- 1L
          v <- sample(c(-1, 1), 1L) * edge_strength
          Om[i, j] <- v; Om[j, i] <- v
        }
      }
    }
  }

  # Ensure strict positive definiteness via mild spectral shift while preserving realistic partial r
  ev_min <- min(eigen(Om, symmetric = TRUE, only.values = TRUE)$values)
  if (ev_min < 0.15) diag(Om) <- diag(Om) + (0.15 - ev_min)
  Sigma <- solve(Om)
  # Normalise Sigma so latent marginal variance ~ 0.8 (well-conditioned counts)
  sc_v <- 0.8 / mean(diag(Sigma))
  Sigma <- Sigma * sc_v
  Om <- Om / sc_v
  d_om <- sqrt(diag(Om))
  pcor <- -Om / tcrossprod(d_om)
  diag(pcor) <- 1.0

  # Draw correlated latent Z_0 ~ N(0, Sigma)
  L_sig <- chol(Sigma)
  Z0 <- matrix(stats::rnorm(N * P), N, P) %*% L_sig

  # Optional observed covariates X
  if (Q > 0L) {
    X <- scale(matrix(stats::rnorm(N * Q), N, Q))
    attributes(X) <- list(dim = c(N, Q), dimnames = list(paste0("S", seq_len(N)), paste0("X", seq_len(Q))))
    B <- matrix(stats::rnorm(Q * P, 0, 0.35), Q, P)
    Mu <- X %*% B
  } else {
    X <- NULL; B <- matrix(0.0, 0L, P); Mu <- matrix(0.0, N, P)
  }

  # Optional unobserved global latent confounders F * W^T
  if (n_latent > 0L) {
    F_lat <- matrix(stats::rnorm(N * n_latent), N, n_latent)
    W_lat <- matrix(stats::rnorm(P * n_latent, 0, latent_sd), P, n_latent)
    Z_tot <- Mu + Z0 + F_lat %*% t(W_lat)
  } else {
    Z_tot <- Mu + Z0
  }

  node_names <- paste0("V", seq_len(P))
  sample_names <- paste0("S", seq_len(N))
  off_vec <- rep(0.0, N)

  if (family == "gaussian") {
    Y <- Z_tot
  } else if (family == "binomial") {
    Y <- matrix(stats::rbinom(N * P, 1L, stats::plogis(pmin(8, pmax(-8, Z_tot)))), N, P)
  } else {
    off_vec <- stats::rnorm(N, 0, lib_size_sd)
    eta <- sweep(Z_tot + mean_log_count, 1L, off_vec, "+")
    Y <- matrix(stats::rpois(N * P, lambda = exp(pmin(9, pmax(-9, eta)))), N, P)
    if (family == "zipln") {
      drop <- matrix(stats::rbinom(N * P, 1L, zi_prob), N, P)
      Y[drop == 1L] <- 0.0
    }
  }

  dimnames(Y) <- list(sample_names, node_names)
  dimnames(adj) <- list(node_names, node_names)
  dimnames(Om) <- list(node_names, node_names)
  dimnames(pcor) <- list(node_names, node_names)

  list(
    Y = Y, X = X, offset = off_vec, family = family,
    truth = list(adj = adj, Omega = Om, pcor = pcor, B = B, Z = Z0)
  )
}
