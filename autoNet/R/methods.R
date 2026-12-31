#' @keywords internal
#' @example examples/autoNet-package.R
"_PACKAGE"

#' @useDynLib autoNet, .registration = TRUE
#' @importFrom Rcpp sourceCpp
NULL

#' Print and Summary Methods for autoNet Graphical Models
#'
#' @param x,object An \code{"autoNet"} object.
#' @param ... Unused.
#' @name autoNet_methods
#' @example examples/autoNet_methods.R
#' @export
print.autoNet <- function(x, ...) {
  cap_str <- if (isTRUE(x$max_deg_hit)) " [max_deg cap hit]" else ""
  dens <- 100.0 * x$n_edges / max(1, x$P * (x$P - 1) / 2)
  cat(sprintf("autoNet sparse graphical model (family = '%s')\n", x$family))
  cat(sprintf("  Samples: %d | Nodes: %d | Covariates: %d | Latent confounders: %d\n",
              x$N, x$P, x$Q, x$n_latent))
  cat(sprintf("  Selected edges: %d (density %.2f%%, mean deg %.2f)%s\n",
              x$n_edges, dens, 2 * x$n_edges / x$P, cap_str))
  cat(sprintf("  Converged: %s (%d iters, %.2fs) | Log-likelihood: %.2f\n",
              x$converged, x$n_iter, x$elapsed_sec, x$loglik))
  invisible(x)
}

#' @rdname autoNet_methods
#' @export
summary.autoNet <- function(object, ...) {
  print.autoNet(object, ...)
  m <- network_metrics(object)
  cat("\nTop connected hub nodes:\n")
  print(m$hubs, row.names = FALSE)
  invisible(object)
}

#' Plot Sparse Partial-Correlation Heatmap, Network Graph, or Degree Distribution
#'
#' @param x An \code{"autoNet"} object.
#' @param type \code{"pcor"} (partial correlation heatmap, default), \code{"network"}
#'   (Fruchterman-Reingold / circular edge-network plot), or \code{"degree"} (degree histogram).
#' @param top_nodes Maximum number of highest-degree nodes shown in heatmap/network (default \code{40L}).
#' @param ... Unused.
#' @return A \code{ggplot} object.
#' @example examples/plot.autoNet.R
#' @export
plot.autoNet <- function(x, type = c("pcor", "network", "degree"), top_nodes = 40L, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Install 'ggplot2' to plot autoNet objects.", call. = FALSE)
  }
  Node1 <- Node2 <- Val <- Degree <- x0 <- y0 <- x1 <- y1 <- Sign <- Weight <- Label <- X <- Y <- NULL
  type <- match.arg(type)
  deg <- rowSums(x$adj != 0L)
  if (type == "degree") {
    df <- data.frame(Degree = as.integer(deg))
    return(
      ggplot2::ggplot(df, ggplot2::aes(x = Degree)) +
        ggplot2::geom_histogram(binwidth = 1, fill = "#00798c", color = "white") +
        ggplot2::labs(title = sprintf("Node Degree Distribution (%d edges, mean %.2f)",
                                      x$n_edges, mean(deg)),
                      x = "Degree", y = "Number of nodes") +
        ggplot2::theme_minimal(base_size = 11)
    )
  }
  keep <- order(deg, decreasing = TRUE)[seq_len(min(top_nodes, x$P))]
  if (type == "pcor") {
    mat <- x$pcor[keep, keep, drop = FALSE]
    diag(mat) <- 0.0
    nm <- colnames(mat)
    df <- data.frame(
      Node1 = factor(rep(nm, times = length(nm)), levels = nm),
      Node2 = factor(rep(nm, each = length(nm)), levels = rev(nm)),
      Val = as.numeric(mat)
    )
    lim <- max(0.25, max(abs(df$Val)))
    return(
      ggplot2::ggplot(df, ggplot2::aes(x = Node1, y = Node2, fill = Val)) +
        ggplot2::geom_tile() +
        ggplot2::scale_fill_gradient2(low = "#c84b31", mid = "#fcfdfe", high = "#00798c",
                                      midpoint = 0, limits = c(-lim, lim), name = "Partial r") +
        ggplot2::labs(title = sprintf("Sparse Partial-Correlation Matrix (%s, %d edges)",
                                      x$family, x$n_edges), x = NULL, y = NULL) +
        ggplot2::theme_minimal(base_size = 9) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                       panel.grid = ggplot2::element_blank())
    )
  } else {
    adj_s <- x$adj[keep, keep, drop = FALSE]
    pcor_s <- x$pcor[keep, keep, drop = FALSE]
    K <- length(keep)
    ang <- seq(0, 2 * pi, length.out = K + 1L)[seq_len(K)]
    coords <- data.frame(X = cos(ang), Y = sin(ang), Label = colnames(adj_s),
                         Degree = deg[keep], stringsAsFactors = FALSE)
    idx <- which(upper.tri(adj_s) & adj_s != 0L, arr.ind = TRUE)
    edges_df <- if (nrow(idx) > 0L) {
      w <- pcor_s[idx]
      data.frame(x0 = coords$X[idx[, 1L]], y0 = coords$Y[idx[, 1L]],
                 x1 = coords$X[idx[, 2L]], y1 = coords$Y[idx[, 2L]],
                 Weight = abs(w), Sign = ifelse(w >= 0, "Positive", "Negative"))
    } else data.frame(x0 = numeric(0), y0 = numeric(0), x1 = numeric(0), y1 = numeric(0),
                      Weight = numeric(0), Sign = character(0))
    ggplot2::ggplot() +
      ggplot2::geom_segment(data = edges_df,
                            ggplot2::aes(x = x0, y = y0, xend = x1, yend = y1,
                                         color = Sign, linewidth = Weight), alpha = 0.7) +
      ggplot2::geom_point(data = coords, ggplot2::aes(x = X, y = Y, size = Degree),
                          color = "#0f2537", fill = "#00798c", shape = 21) +
      ggplot2::scale_color_manual(values = c(Positive = "#00798c", Negative = "#c84b31")) +
      ggplot2::scale_linewidth_continuous(range = c(0.4, 2.0), guide = "none") +
      ggplot2::coord_equal() +
      ggplot2::labs(title = sprintf("Inferred Sparse Network (%s, %d edges)", x$family, x$n_edges),
                    color = "Association") +
      ggplot2::theme_void(base_size = 11) +
      ggplot2::theme(legend.position = "bottom")
  }
}
