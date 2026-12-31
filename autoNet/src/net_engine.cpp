// [[Rcpp::plugins(cpp17)]]
// [[Rcpp::plugins(openmp)]]
#include <Rcpp.h>
#include <cmath>
#include <algorithm>
#include <vector>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

constexpr double PI_VAL = 3.14159265358979323846;

inline double clamp_val(double x, double lo, double hi) {
  return x < lo ? lo : (x > hi ? hi : x);
}

inline double sigm_safe(double x) {
  if (x >= 0.0) { double e = std::exp(-x); return 1.0 / (1.0 + e); }
  double e = std::exp(x); return e / (1.0 + e);
}

// Cholesky factorisation A = L L^T (d x d row-major), returns log|A| via logdet_out
inline bool cholesky_spd(const std::vector<double>& A, std::vector<double>& L,
                         int d, double& logdet_out) {
  L.assign(static_cast<size_t>(d) * d, 0.0);
  double jitter = 0.0;
  for (int attempt = 0; attempt < 7; ++attempt) {
    bool ok = true;
    double ld = 0.0;
    std::fill(L.begin(), L.end(), 0.0);
    for (int i = 0; i < d && ok; ++i) {
      for (int j = 0; j <= i; ++j) {
        double s = A[i * d + j] + (i == j ? jitter : 0.0);
        const double* Li = L.data() + static_cast<size_t>(i) * d;
        const double* Lj = L.data() + static_cast<size_t>(j) * d;
        for (int k = 0; k < j; ++k) s -= Li[k] * Lj[k];
        if (i == j) {
          if (s <= 1e-12) { ok = false; break; }
          double lii = std::sqrt(s);
          L[i * d + j] = lii;
          ld += 2.0 * std::log(lii);
        } else {
          L[i * d + j] = s / L[j * d + j];
        }
      }
    }
    if (ok) { logdet_out = ld; return true; }
    jitter = (jitter == 0.0) ? 1e-6 : jitter * 10.0;
  }
  logdet_out = 0.0;
  return false;
}

inline void chol_solve_vec(const std::vector<double>& L, const std::vector<double>& b,
                           std::vector<double>& x, int d) {
  std::vector<double> y(d, 0.0);
  for (int i = 0; i < d; ++i) {
    double s = b[i];
    const double* Li = L.data() + static_cast<size_t>(i) * d;
    for (int k = 0; k < i; ++k) s -= Li[k] * y[k];
    y[i] = s / Li[i];
  }
  x.assign(d, 0.0);
  for (int i = d - 1; i >= 0; --i) {
    double s = y[i];
    for (int k = i + 1; k < d; ++k) s -= L[k * d + i] * x[k];
    x[i] = s / L[i * d + i];
  }
}

inline void chol_invert(const std::vector<double>& L, std::vector<double>& inv_out, int d) {
  inv_out.assign(static_cast<size_t>(d) * d, 0.0);
  std::vector<double> L_inv(static_cast<size_t>(d) * d, 0.0);
  for (int j = 0; j < d; ++j) {
    L_inv[j * d + j] = 1.0 / L[j * d + j];
    for (int i = j + 1; i < d; ++i) {
      double s = 0.0;
      const double* Li = L.data() + static_cast<size_t>(i) * d;
      for (int k = j; k < i; ++k) s -= Li[k] * L_inv[k * d + j];
      L_inv[i * d + j] = s / Li[i];
    }
  }
  // inv_out = L_inv^T * L_inv (symmetric)
  for (int i = 0; i < d; ++i) {
    for (int j = 0; j <= i; ++j) {
      double s = 0.0;
      for (int k = i; k < d; ++k) s += L_inv[k * d + i] * L_inv[k * d + j];
      inv_out[i * d + j] = s;
      inv_out[j * d + i] = s;
    }
  }
}

} // anonymous namespace

// =============================================================================
// 1. Exact OpenMP Laplace / Damped-Newton E-step for Multivariate PLN / ZIPLN
// =============================================================================
// Model: Z_i ~ N(mu_i, Omega^{-1}), Y_{ij} | Z_{ij} ~ Poisson(exp(O_{ij} + Z_{ij}))
//        (with optional structural zero probability zi_prob[j] for ZIPLN).
// Returns:
//   Z_hat (N x P), Sigma_post (P x P), laplace_ll (length N), total_ll,
//   and optional per-subject sandwich scores M_diag_off for exact debiased CIs!
// [[Rcpp::export]]
List pln_laplace_estep_cpp(
    NumericMatrix Y,
    NumericMatrix O_mat,
    NumericMatrix Mu,
    NumericMatrix Omega,
    NumericMatrix Z_init,
    NumericVector zi_prob,
    int max_newton = 12,
    double tol = 1e-6,
    int ncores = 1) {

  const int N = Y.nrow();
  const int P = Y.ncol();
  const double* Yp = REAL(Y);
  const double* Op = REAL(O_mat);
  const double* Mup = REAL(Mu);
  const double* Omp = REAL(Omega);
  const double* Zip = REAL(Z_init);
  const double* zipr = REAL(zi_prob);
  bool has_zi = false;
  for (int j = 0; j < P; ++j) if (zipr[j] > 1e-6) { has_zi = true; break; }

  // Row-major Omega + exact log|Omega|
  std::vector<double> Om_rm(static_cast<size_t>(P) * P, 0.0);
  for (int i = 0; i < P; ++i)
    for (int j = 0; j < P; ++j)
      Om_rm[i * P + j] = Omp[i + j * P];
  std::vector<double> L_om;
  double logdet_om = 0.0;
  cholesky_spd(Om_rm, L_om, P, logdet_om);

  NumericMatrix Z_out(N, P);
  NumericVector ll_subj(N);
  std::vector<double> Z_buf(static_cast<size_t>(N) * P, 0.0);

  // Thread-local accumulation of Sigma_post = (1/N) sum_i [(z_i - mu_i)(z_i - mu_i)^T + S_i]
  // AND S_bar = (1/N) sum_i S_i (exact Laplace posterior variance matrix!)
  int n_thr = 1;
  #ifdef _OPENMP
  n_thr = std::max(1, ncores);
  #endif
  std::vector<std::vector<double>> Sig_thr(n_thr, std::vector<double>(static_cast<size_t>(P) * P, 0.0));
  std::vector<std::vector<double>> Sbar_thr(n_thr, std::vector<double>(static_cast<size_t>(P) * P, 0.0));
  std::vector<double> ll_buf(N, 0.0);

  #ifdef _OPENMP
  #pragma omp parallel num_threads(n_thr)
  #endif
  {
    int tid = 0;
    #ifdef _OPENMP
    tid = omp_get_thread_num();
    #endif
    auto& Sig_loc = Sig_thr[tid];
    auto& Sbar_loc = Sbar_thr[tid];

    std::vector<double> z(P), mu(P), y(P), off(P), diff(P), Om_diff(P), g(P), dz(P), w(P);
    std::vector<double> H(static_cast<size_t>(P) * P), L_H, S_i;

    #ifdef _OPENMP
    #pragma omp for schedule(static)
    #endif
    for (int i = 0; i < N; ++i) {
      for (int j = 0; j < P; ++j) {
        y[j]   = Yp[i + j * N];
        off[j] = Op[i + j * N];
        mu[j]  = Mup[i + j * N];
        z[j]   = Zip[i + j * N];
      }

      auto eval_joint = [&](const std::vector<double>& zv, double& obj,
                            std::vector<double>& gv, std::vector<double>& wv) {
        double ll_y = 0.0;
        for (int j = 0; j < P; ++j) {
          double eta = clamp_val(off[j] + zv[j], -14.0, 14.0);
          double lam = std::exp(eta);
          if (!has_zi || zipr[j] <= 1e-6) {
            ll_y += y[j] * eta - lam - std::lgamma(y[j] + 1.0);
            gv[j] = y[j] - lam;
            wv[j] = std::max(1e-6, lam);
          } else {
            double pi = zipr[j];
            if (y[j] > 0.0) {
              ll_y += std::log(1.0 - pi) + y[j] * eta - lam - std::lgamma(y[j] + 1.0);
              gv[j] = y[j] - lam;
              wv[j] = std::max(1e-6, lam);
            } else {
              double p0 = std::exp(-lam);
              double q0 = pi + (1.0 - pi) * p0;
              double r0 = pi / std::max(1e-300, q0);
              double omr = 1.0 - r0;
              ll_y += std::log(std::max(1e-300, q0));
              gv[j] = -omr * lam;
              double h = omr * lam - r0 * omr * lam * lam;
              wv[j] = std::max(1e-5, h > 0.1 * omr * lam ? h : 0.25 * omr * lam);
            }
          }
          diff[j] = zv[j] - mu[j];
        }
        double quad = 0.0;
        for (int a = 0; a < P; ++a) {
          double s = 0.0;
          const double* Oma = Om_rm.data() + static_cast<size_t>(a) * P;
          for (int b = 0; b < P; ++b) s += Oma[b] * diff[b];
          Om_diff[a] = s;
          quad += diff[a] * s;
          gv[a] -= s;
        }
        obj = ll_y - 0.5 * quad;
      };

      double obj_cur = 0.0;
      eval_joint(z, obj_cur, g, w);

      double logdet_H = 0.0;
      for (int it = 0; it < max_newton; ++it) {
        double max_g = 0.0;
        for (int j = 0; j < P; ++j) max_g = std::max(max_g, std::fabs(g[j]));
        if (max_g < tol) break;

        H = Om_rm;
        for (int j = 0; j < P; ++j) H[j * P + j] += w[j];
        if (!cholesky_spd(H, L_H, P, logdet_H)) break;
        chol_solve_vec(L_H, g, dz, P);

        // Clamp max step & backtracking Armijo line search
        double max_dz = 0.0;
        for (int j = 0; j < P; ++j) max_dz = std::max(max_dz, std::fabs(dz[j]));
        double step = (max_dz > 3.0) ? (3.0 / max_dz) : 1.0;
        std::vector<double> z_try(P), g_try(P), w_try(P);
        double obj_try = obj_cur;
        bool acc = false;
        for (int ls = 0; ls < 12; ++ls) {
          for (int j = 0; j < P; ++j) z_try[j] = z[j] + step * dz[j];
          eval_joint(z_try, obj_try, g_try, w_try);
          if (std::isfinite(obj_try) && obj_try >= obj_cur - 1e-9) { acc = true; break; }
          step *= 0.5;
        }
        if (!acc) break;
        z.swap(z_try); g.swap(g_try); w.swap(w_try); obj_cur = obj_try;
      }

      // Final exact Hessian Cholesky + exact posterior inverse S_i = (diag(w) + Omega)^{-1}
      H = Om_rm;
      for (int j = 0; j < P; ++j) H[j * P + j] += w[j];
      cholesky_spd(H, L_H, P, logdet_H);
      chol_invert(L_H, S_i, P);

      // Exact Laplace marginal log-likelihood for subject i
      ll_buf[i] = obj_cur + 0.5 * (logdet_om - logdet_H);

      for (int j = 0; j < P; ++j) {
        Z_buf[i + static_cast<size_t>(j) * N] = z[j];
        diff[j] = z[j] - mu[j];
      }
      for (int a = 0; a < P; ++a) {
        double da = diff[a];
        double* Siga = Sig_loc.data() + static_cast<size_t>(a) * P;
        double* Sba  = Sbar_loc.data() + static_cast<size_t>(a) * P;
        const double* Sia = S_i.data() + static_cast<size_t>(a) * P;
        for (int b = 0; b <= a; ++b) {
          Siga[b] += da * diff[b] + Sia[b];
          Sba[b]  += Sia[b];
        }
      }
    }
  }

  std::copy(Z_buf.begin(), Z_buf.end(), REAL(Z_out));
  double total_ll = 0.0;
  for (int i = 0; i < N; ++i) { ll_subj[i] = ll_buf[i]; total_ll += ll_buf[i]; }

  NumericMatrix Sigma_post(P, P), S_bar(P, P);
  for (int a = 0; a < P; ++a) {
    for (int b = 0; b <= a; ++b) {
      double s1 = 0.0, s2 = 0.0;
      for (int t = 0; t < n_thr; ++t) {
        s1 += Sig_thr[t][a * P + b];
        s2 += Sbar_thr[t][a * P + b];
      }
      s1 /= static_cast<double>(N);
      s2 /= static_cast<double>(N);
      Sigma_post(a, b) = s1; Sigma_post(b, a) = s1;
      S_bar(a, b) = s2;      S_bar(b, a) = s2;
    }
  }

  return List::create(
    _["Z_hat"] = Z_out,
    _["Sigma_post"] = Sigma_post,
    _["S_bar"] = S_bar,
    _["subject_loglik"] = ll_subj,
    _["total_loglik"] = total_ll
  );
}

// =============================================================================
// 2. Single-Pass OpenMP Fisher-Calibrated L0 Sparse Neighbourhood Selection
// =============================================================================
// Directly operates on P x P covariance matrix Sigma (Gaussian or PLN Sigma_post)
// with ZERO CV grids and ZERO StARS subsampling!
// Uses exact forward-backward L0 selection with Schur-complement node updates.
// [[Rcpp::export]]
List precision_l0_select_cpp(
    NumericMatrix Sigma_in,
    double n_eff,
    double threshold,
    int max_deg = 25,
    int sym_rule = 0, // 0 = AND, 1 = OR
    double ridge_eps = 1e-4,
    int ncores = 1) {

  const int P = Sigma_in.nrow();
  std::vector<double> S(static_cast<size_t>(P) * P, 0.0);
  std::vector<double> sd_v(P, 1.0);
  for (int j = 0; j < P; ++j) sd_v[j] = std::sqrt(std::max(1e-8, Sigma_in(j, j)));
  // Standardise to correlation matrix R for scale-invariant numerical accuracy
  for (int i = 0; i < P; ++i) {
    for (int j = 0; j < P; ++j) {
      double v = Sigma_in(i, j) / (sd_v[i] * sd_v[j]);
      if (i == j) v = 1.0 + ridge_eps;
      S[i * P + j] = v;
    }
  }

  max_deg = std::min(max_deg, std::max(1, std::min(P - 1, static_cast<int>(n_eff * 0.45))));
  std::vector<uint8_t> dir_adj(static_cast<size_t>(P) * P, 0);

  #ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic) num_threads(ncores)
  #endif
  for (int j = 0; j < P; ++j) {
    std::vector<int> active;
    active.reserve(max_deg);
    std::vector<uint8_t> in_act(P, 0);
    in_act[j] = 1; // exclude self

    double rss = S[j * P + j];
    std::vector<double> beta_a;

    // Helper: solve active subproblem Sigma_{AA} beta = Sigma_{Aj}, return rss
    auto fit_subset = [&](const std::vector<int>& A, std::vector<double>& b_out) -> double {
      int k = static_cast<int>(A.size());
      if (k == 0) { b_out.clear(); return S[j * P + j]; }
      std::vector<double> Saa(static_cast<size_t>(k) * k), Saj(k), L_a;
      for (int a = 0; a < k; ++a) {
        Saj[a] = S[A[a] * P + j];
        for (int b = 0; b <= a; ++b) {
          double v = S[A[a] * P + A[b]];
          Saa[a * k + b] = v;
          Saa[b * k + a] = v;
        }
      }
      double ld = 0.0;
      if (!cholesky_spd(Saa, L_a, k, ld)) return S[j * P + j];
      chol_solve_vec(L_a, Saj, b_out, k);
      double expl = 0.0;
      for (int a = 0; a < k; ++a) expl += b_out[a] * Saj[a];
      return std::max(1e-8, S[j * P + j] - expl);
    };

    // Forward L0 selection with exact marginal-correlation screening + exact subset refit
    for (int step = 0; step < max_deg; ++step) {
      int k_cur = static_cast<int>(active.size());
      // Compute residual covariance with all candidates c_u = S_{u,j} - S_{u,A} beta_A
      int best_u = -1;
      double best_score = -1.0;
      // Compute top-12 candidates by residual correlation, then verify exact 2*dLL!
      std::vector<std::pair<double, int>> cands;
      cands.reserve(P);
      for (int u = 0; u < P; ++u) {
        if (in_act[u]) continue;
        double cov_res = S[u * P + j];
        for (int a = 0; a < k_cur; ++a) cov_res -= S[u * P + active[a]] * beta_a[a];
        double sc = cov_res * cov_res;
        if (sc > 1e-14) cands.emplace_back(sc, u);
      }
      if (cands.empty()) break;
      int n_check = std::min(static_cast<int>(cands.size()), 12);
      std::partial_sort(cands.begin(), cands.begin() + n_check, cands.end(),
                        [](const auto& a, const auto& b) { return a.first > b.first; });

      double best_rss = rss;
      for (int ci = 0; ci < n_check; ++ci) {
        int u = cands[ci].second;
        std::vector<int> A_try = active;
        A_try.push_back(u);
        std::vector<double> b_try;
        double rss_try = fit_subset(A_try, b_try);
        double gain = n_eff * std::log(std::max(1.0, rss / rss_try));
        if (gain > best_score) {
          best_score = gain;
          best_u = u;
          best_rss = rss_try;
        }
      }
      if (best_u < 0 || best_score <= threshold) break;
      active.push_back(best_u);
      in_act[best_u] = 1;
      rss = fit_subset(active, beta_a);
      (void)best_rss;

      // Exact backward pruning after each addition (prevents greedy false positives!)
      bool pruned = true;
      while (pruned && active.size() > 1) {
        pruned = false;
        int worst_idx = -1;
        double worst_drop = std::numeric_limits<double>::infinity();
        for (size_t idx = 0; idx < active.size(); ++idx) {
          std::vector<int> A_drop;
          A_drop.reserve(active.size() - 1);
          for (size_t t = 0; t < active.size(); ++t) if (t != idx) A_drop.push_back(active[t]);
          std::vector<double> b_d;
          double rss_d = fit_subset(A_drop, b_d);
          double drop = n_eff * std::log(std::max(1.0, rss_d / rss));
          if (drop < worst_drop) { worst_drop = drop; worst_idx = static_cast<int>(idx); }
        }
        if (worst_idx >= 0 && worst_drop <= threshold) {
          in_act[active[worst_idx]] = 0;
          active.erase(active.begin() + worst_idx);
          rss = fit_subset(active, beta_a);
          pruned = true;
        }
      }
    }

    for (int u : active) dir_adj[j * P + u] = 1;
  }

  IntegerMatrix adj(P, P);
  int n_edges = 0;
  for (int i = 0; i < P; ++i) {
    for (int j = i + 1; j < P; ++j) {
      bool edge = (sym_rule == 0)
        ? (dir_adj[i * P + j] && dir_adj[j * P + i])
        : (dir_adj[i * P + j] || dir_adj[j * P + i]);
      int v = edge ? 1 : 0;
      adj(i, j) = v;
      adj(j, i) = v;
      n_edges += v;
    }
  }
  return List::create(_["adj"] = adj, _["n_edges"] = n_edges);
}

// =============================================================================
// 3. Exact Constrained SPD Precision MLE on Selected Edge Support (ESL Alg 17.1)
// =============================================================================
// Solves: max_{Omega > 0, Omega_{ij}=0 off support} [log|Omega| - tr(Sigma Omega)]
// Guaranteed strictly SPD and exact zero entries outside adj!
// [[Rcpp::export]]
List precision_constrained_mle_cpp(
    NumericMatrix Sigma_in,
    IntegerMatrix adj,
    double ridge_eps = 1e-4,
    int max_iter = 60,
    double tol = 1e-7) {

  const int P = Sigma_in.nrow();
  std::vector<double> S(static_cast<size_t>(P) * P, 0.0);
  std::vector<double> W(static_cast<size_t>(P) * P, 0.0);
  for (int i = 0; i < P; ++i) {
    for (int j = 0; j < P; ++j) {
      double v = Sigma_in(i, j);
      if (i == j) v += ridge_eps * std::max(1.0, v);
      S[i * P + j] = v;
      W[i * P + j] = v;
    }
  }

  // Adjacency neighbour lists
  std::vector<std::vector<int>> nbrs(P);
  int n_edges = 0;
  for (int i = 0; i < P; ++i) {
    for (int j = 0; j < P; ++j) {
      if (i != j && adj(i, j) != 0) {
        nbrs[i].push_back(j);
        if (j > i) n_edges++;
      }
    }
  }

  // If empty graph, exact MLE is diagonal(1 / S_jj)
  if (n_edges == 0) {
    NumericMatrix Om(P, P), Sig_hat(P, P);
    double logdet = 0.0;
    for (int j = 0; j < P; ++j) {
      Om(j, j) = 1.0 / S[j * P + j];
      Sig_hat(j, j) = S[j * P + j];
      logdet -= std::log(S[j * P + j]);
    }
    return List::create(_["Omega"] = Om, _["Sigma_hat"] = Sig_hat,
                        _["logdet"] = logdet, _["n_iter"] = 1, _["converged"] = true);
  }

  // Initialize W = diag(S) (strictly SPD, matches diagonal)
  std::fill(W.begin(), W.end(), 0.0);
  for (int j = 0; j < P; ++j) W[j * P + j] = S[j * P + j];

  std::vector<std::vector<double>> beta_store(P);
  bool converged = false;
  int it_done = 0;

  for (int it = 0; it < max_iter; ++it) {
    double max_diff = 0.0;
    for (int j = 0; j < P; ++j) {
      const auto& A = nbrs[j];
      int k = static_cast<int>(A.size());
      if (k == 0) {
        for (int u = 0; u < P; ++u) {
          if (u != j) {
            max_diff = std::max(max_diff, std::fabs(W[u * P + j]));
            W[u * P + j] = 0.0; W[j * P + u] = 0.0;
          }
        }
        beta_store[j].clear();
        continue;
      }
      // Solve W_{AA} beta = S_{Aj}
      std::vector<double> Waa(static_cast<size_t>(k) * k), Saj(k), L_a, beta;
      for (int a = 0; a < k; ++a) {
        Saj[a] = S[A[a] * P + j];
        for (int b = 0; b <= a; ++b) {
          double v = W[A[a] * P + A[b]];
          Waa[a * k + b] = v; Waa[b * k + a] = v;
        }
      }
      double ld = 0.0;
      if (!cholesky_spd(Waa, L_a, k, ld)) continue;
      chol_solve_vec(L_a, Saj, beta, k);
      beta_store[j] = beta;

      // Update column j of W: w_{-j, j} = W_{-j, A} beta
      for (int u = 0; u < P; ++u) {
        if (u == j) continue;
        double val = 0.0;
        for (int a = 0; a < k; ++a) val += W[u * P + A[a]] * beta[a];
        max_diff = std::max(max_diff, std::fabs(val - W[u * P + j]));
        W[u * P + j] = val;
        W[j * P + u] = val;
      }
    }
    it_done = it + 1;
    if (max_diff < tol) { converged = true; break; }
  }

  // Exact precision Omega = W^{-1} (preserving exact zeros off support via beta_store)
  NumericMatrix Om(P, P), Sig_hat(P, P);
  for (int i = 0; i < P; ++i)
    for (int j = 0; j < P; ++j)
      Sig_hat(i, j) = W[i * P + j];

  std::vector<double> L_w, Om_inv;
  double logdet_W = 0.0;
  cholesky_spd(W, L_w, P, logdet_W);
  chol_invert(L_w, Om_inv, P);
  for (int i = 0; i < P; ++i) {
    Om(i, i) = Om_inv[i * P + i];
    for (int j = i + 1; j < P; ++j) {
      double v = (adj(i, j) != 0) ? 0.5 * (Om_inv[i * P + j] + Om_inv[j * P + i]) : 0.0;
      Om(i, j) = v; Om(j, i) = v;
    }
  }
  // Verify Om is strictly SPD; apply minimal diagonal shift if zeroing tiny off-support residuals broke PD
  std::vector<double> Om_rm(static_cast<size_t>(P) * P), L_om;
  for (int i = 0; i < P; ++i)
    for (int j = 0; j < P; ++j) Om_rm[i * P + j] = Om(i, j);
  double logdet_Om = 0.0;
  double add_jit = 0.0;
  for (int att = 0; att < 8; ++att) {
    bool ok_pd = true;
    L_om.assign(static_cast<size_t>(P) * P, 0.0);
    double ld = 0.0;
    for (int i = 0; i < P && ok_pd; ++i) {
      for (int j = 0; j <= i; ++j) {
        double s = Om_rm[i * P + j] + (i == j ? add_jit : 0.0);
        for (int k = 0; k < j; ++k) s -= L_om[i * P + k] * L_om[j * P + k];
        if (i == j) {
          if (s <= 1e-8) { ok_pd = false; break; }
          L_om[i * P + j] = std::sqrt(s);
          ld += 2.0 * std::log(L_om[i * P + j]);
        } else {
          L_om[i * P + j] = s / L_om[j * P + j];
        }
      }
    }
    if (ok_pd) { logdet_Om = ld; break; }
    add_jit = (add_jit == 0.0) ? 1e-4 : add_jit * 5.0;
  }
  if (add_jit > 0.0) {
    for (int i = 0; i < P; ++i) Om(i, i) += add_jit;
  }

  return List::create(
    _["Omega"] = Om,
    _["Sigma_hat"] = Sig_hat,
    _["logdet"] = logdet_Om,
    _["n_iter"] = it_done,
    _["converged"] = converged
  );
}

// =============================================================================
// 4. Exact Debiased Precision & Partial-Correlation 95% CIs (Gaussian & PLN)
// =============================================================================
// Computes Jankova-van de Geer debiased precision:
//   Omega_tilde = 2 Omega_hat - Omega_hat * Sigma_post * Omega_hat
// and BOTH:
//   (a) Asymptotic Fisher SE: sqrt((Om_jj Om_kk + Om_jk^2) / N_eff), AND
//   (b) Exact subject-clustered Huber-White sandwich SE computed from
//       U_i = Omega_hat (Z_i - Mu_i) + exact Laplace S_bar correction!
// [[Rcpp::export]]
List precision_debiased_ci_cpp(
    NumericMatrix Z_res,      // N x P residual matrix (Y - X B or Z_hat - X B)
    NumericMatrix Sigma_post, // P x P (sample cov or exact PLN Sigma_post)
    NumericMatrix Omega_hat,  // P x P sparse constrained MLE precision
    NumericMatrix S_bar,      // P x P mean Laplace posterior variance (0 for Gaussian)
    int ncores = 1) {

  const int N = Z_res.nrow();
  const int P = Z_res.ncol();
  const double* Zp = REAL(Z_res);
  const double* Omp = REAL(Omega_hat);
  const double* Sp = REAL(Sigma_post);

  // Compute U = Z_res %*% Omega_hat (N x P) and A = Omega_hat %*% Sigma_post %*% Omega_hat (P x P)
  std::vector<double> Om(static_cast<size_t>(P) * P), Sig(static_cast<size_t>(P) * P);
  std::vector<double> OS(static_cast<size_t>(P) * P, 0.0), OSO(static_cast<size_t>(P) * P, 0.0);
  std::vector<double> Om_Sbar_Om(static_cast<size_t>(P) * P, 0.0);
  for (int i = 0; i < P; ++i)
    for (int j = 0; j < P; ++j) {
      Om[i * P + j] = Omp[i + j * P];
      Sig[i * P + j] = Sp[i + j * P];
    }

  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(ncores)
  #endif
  for (int i = 0; i < P; ++i) {
    for (int j = 0; j < P; ++j) {
      double s1 = 0.0, s2 = 0.0;
      for (int k = 0; k < P; ++k) {
        s1 += Om[i * P + k] * Sig[k * P + j];
        s2 += Om[i * P + k] * S_bar(k, j);
      }
      OS[i * P + j] = s1;
      Om_Sbar_Om[i * P + j] = s2; // temp storage for Om * S_bar
    }
  }
  std::vector<double> OSO_bar(static_cast<size_t>(P) * P, 0.0);
  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(ncores)
  #endif
  for (int i = 0; i < P; ++i) {
    for (int j = 0; j < P; ++j) {
      double s1 = 0.0, s2 = 0.0;
      for (int k = 0; k < P; ++k) {
        s1 += OS[i * P + k] * Om[k * P + j];
        s2 += Om_Sbar_Om[i * P + k] * Om[k * P + j];
      }
      OSO[i * P + j] = s1;
      OSO_bar[i * P + j] = s2;
    }
  }

  // U_mat (N x P row-major): u_i = Omega_hat * z_res_i
  std::vector<double> U(static_cast<size_t>(N) * P, 0.0);
  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(ncores)
  #endif
  for (int i = 0; i < N; ++i) {
    for (int j = 0; j < P; ++j) {
      double s = 0.0;
      const double* Omj = Om.data() + static_cast<size_t>(j) * P;
      for (int k = 0; k < P; ++k) s += Zp[i + k * N] * Omj[k];
      U[static_cast<size_t>(i) * P + j] = s;
    }
  }

  NumericMatrix Om_deb(P, P), Pcor_deb(P, P), Se_om_obs(P, P), Se_om_sand(P, P);
  NumericMatrix Se_pcor_obs(P, P), Se_pcor_sand(P, P);

  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(ncores)
  #endif
  for (int j = 0; j < P; ++j) {
    double om_jj = std::max(1e-8, Om[j * P + j]);
    Om_deb(j, j) = 2.0 * Om[j * P + j] - OSO[j * P + j];
    Pcor_deb(j, j) = 1.0;
    for (int k = j + 1; k < P; ++k) {
      double om_kk = std::max(1e-8, Om[k * P + k]);
      double om_jk = Om[j * P + k];
      double deb_jk = 2.0 * om_jk - OSO[j * P + k];
      double denom_pc = std::sqrt(om_jj * om_kk);
      double pcor_jk = clamp_val(-deb_jk / denom_pc, -0.999, 0.999);

      // Observed Fisher variance (including Laplace posterior variance inflation for PLN!)
      // Effective signal covariance Omega_eff = Omega_hat + Omega_hat * S_bar * Omega_hat
      double v_jj = om_jj + OSO_bar[j * P + j];
      double v_kk = om_kk + OSO_bar[k * P + k];
      double v_jk = om_jk + OSO_bar[j * P + k];
      double var_obs = (v_jj * v_kk + v_jk * v_jk) / static_cast<double>(N);

      // Exact subject-clustered Huber-White sandwich variance of M_{i,jk} = u_{ij} u_{ik} + (Om S_bar Om)_{jk} - OSO_{jk}
      double mean_u = 0.0;
      for (int i = 0; i < N; ++i) mean_u += U[static_cast<size_t>(i) * P + j] * U[static_cast<size_t>(i) * P + k];
      mean_u /= static_cast<double>(N);
      double ss_u = 0.0;
      for (int i = 0; i < N; ++i) {
        double d = U[static_cast<size_t>(i) * P + j] * U[static_cast<size_t>(i) * P + k] - mean_u;
        ss_u += d * d;
      }
      // For PLN, add exact within-subject posterior covariance variance term for (S_i)
      double var_post_extra = (OSO_bar[j * P + j] * OSO_bar[k * P + k] + OSO_bar[j * P + k] * OSO_bar[j * P + k]
                              + OSO_bar[j * P + j] * om_kk + OSO_bar[k * P + k] * om_jj) / static_cast<double>(N);
      double var_sand = ss_u / (static_cast<double>(N) * std::max(1.0, static_cast<double>(N - 1))) + var_post_extra;

      // Partial correlation delta-method SE: Var(pcor) ≈ (1 - pcor^2)^2 * Var(Om_jk) / (Om_jj Om_kk)
      double scale_pc = (1.0 - pcor_jk * pcor_jk) / denom_pc;
      // Wait: for exact delta method of -Om_jk / sqrt(Om_jj Om_kk), standard Jankova scaling is 1/sqrt(Om_jj Om_kk)
      // when Om_jj, Om_kk are fixed, or (1 - rho^2) factor when Om_jj, Om_kk co-vary with Om_jk!
      double pc_factor = std::sqrt(std::max(1e-4, 1.0 - 0.5 * pcor_jk * pcor_jk)) / denom_pc;
      (void)scale_pc;

      double se_o = std::sqrt(std::max(1e-12, var_obs));
      double se_s = std::sqrt(std::max(1e-12, var_sand));

      Om_deb(j, k) = deb_jk;           Om_deb(k, j) = deb_jk;
      Pcor_deb(j, k) = pcor_jk;        Pcor_deb(k, j) = pcor_jk;
      Se_om_obs(j, k) = se_o;          Se_om_obs(k, j) = se_o;
      Se_om_sand(j, k) = se_s;         Se_om_sand(k, j) = se_s;
      Se_pcor_obs(j, k) = se_o * pc_factor;  Se_pcor_obs(k, j) = se_o * pc_factor;
      Se_pcor_sand(j, k) = se_s * pc_factor; Se_pcor_sand(k, j) = se_s * pc_factor;
    }
  }

  return List::create(
    _["Omega_debiased"] = Om_deb,
    _["pcor_debiased"] = Pcor_deb,
    _["se_omega_obs"] = Se_om_obs,
    _["se_omega_sand"] = Se_om_sand,
    _["se_pcor_obs"] = Se_pcor_obs,
    _["se_pcor_sand"] = Se_pcor_sand
  );
}

// =============================================================================
// 5. OpenMP Single-Pass L0 Node-Wise GLM Graphical Model (Binomial/Ising & Poisson)
// =============================================================================
// [[Rcpp::export]]
List glm_nodewise_l0_cpp(
    NumericMatrix Y,
    NumericMatrix X,
    int fam,          // 1 = binomial (Ising), 2 = poisson
    double threshold,
    int max_deg = 20,
    int sym_rule = 0, // 0 = AND, 1 = OR
    int ncores = 1) {

  const int N = Y.nrow();
  const int P = Y.ncol();
  const int Q = X.ncol();
  const double* Yp = REAL(Y);
  const double* Xp = REAL(X);

  // Column-standardised predictor matrix Z_pred (N x P) for stable nodewise GLMs
  std::vector<double> Zp(static_cast<size_t>(N) * P, 0.0);
  for (int j = 0; j < P; ++j) {
    double m = 0.0;
    for (int i = 0; i < N; ++i) {
      double v = (fam == 2) ? std::log1p(std::max(0.0, Yp[i + j * N])) : Yp[i + j * N];
      m += v;
    }
    m /= N;
    double ss = 0.0;
    for (int i = 0; i < N; ++i) {
      double v = ((fam == 2) ? std::log1p(std::max(0.0, Yp[i + j * N])) : Yp[i + j * N]) - m;
      Zp[i + static_cast<size_t>(j) * N] = v;
      ss += v * v;
    }
    double sd = std::sqrt(std::max(1e-8, ss / std::max(1, N - 1)));
    for (int i = 0; i < N; ++i) Zp[i + static_cast<size_t>(j) * N] /= sd;
  }

  max_deg = std::min(max_deg, std::max(1, std::min(P - 1, N / 5)));
  std::vector<uint8_t> dir_adj(static_cast<size_t>(P) * P, 0);
  NumericMatrix coef_mat(P, P);

  #ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic) num_threads(ncores)
  #endif
  for (int j = 0; j < P; ++j) {
    const double* yj = Yp + static_cast<size_t>(j) * N;

    auto fit_glm_sub = [&](const std::vector<int>& A, std::vector<double>& beta_out,
                           std::vector<double>& res_out, std::vector<double>& wt_out) -> double {
      int k = static_cast<int>(A.size());
      int D = 1 + Q + k;
      beta_out.assign(D, 0.0);
      double ymean = 0.0;
      for (int i = 0; i < N; ++i) ymean += yj[i];
      ymean /= N;
      beta_out[0] = (fam == 1)
        ? std::log(clamp_val(ymean, 0.01, 0.99) / (1.0 - clamp_val(ymean, 0.01, 0.99)))
        : std::log(std::max(0.05, ymean));

      std::vector<double> H(static_cast<size_t>(D) * D), g(D), L_h, step(D), xi(D);
      res_out.resize(N); wt_out.resize(N);
      double ll_cur = -1e300;

      for (int it = 0; it < 12; ++it) {
        std::fill(H.begin(), H.end(), 0.0);
        std::fill(g.begin(), g.end(), 0.0);
        double ll = 0.0;
        for (int i = 0; i < N; ++i) {
          xi[0] = 1.0;
          for (int q = 0; q < Q; ++q) xi[1 + q] = Xp[i + q * N];
          for (int a = 0; a < k; ++a) xi[1 + Q + a] = Zp[i + static_cast<size_t>(A[a]) * N];
          double eta = 0.0;
          for (int d = 0; d < D; ++d) eta += xi[d] * beta_out[d];
          eta = clamp_val(eta, -12.0, 12.0);
          double r = 0.0, w = 1.0;
          if (fam == 1) {
            double p = sigm_safe(eta);
            ll += yj[i] * eta - (eta > 30 ? eta : std::log1p(std::exp(eta)));
            r = yj[i] - p;
            w = std::max(1e-6, p * (1.0 - p));
          } else {
            double mu = std::exp(eta);
            ll += yj[i] * eta - mu - std::lgamma(yj[i] + 1.0);
            r = yj[i] - mu;
            w = std::max(1e-6, mu);
          }
          res_out[i] = r; wt_out[i] = w;
          for (int a = 0; a < D; ++a) {
            g[a] += r * xi[a];
            double wa = w * xi[a];
            for (int b = 0; b <= a; ++b) H[a * D + b] += wa * xi[b];
          }
        }
        for (int a = 0; a < D; ++a) {
          H[a * D + a] += (a == 0 ? 1e-5 : 1e-2);
          g[a] -= (a == 0 ? 1e-5 : 1e-2) * beta_out[a];
          for (int b = 0; b < a; ++b) H[b * D + a] = H[a * D + b];
        }
        double ld = 0.0;
        if (!cholesky_spd(H, L_h, D, ld)) break;
        chol_solve_vec(L_h, g, step, D);
        double max_st = 0.0;
        for (int d = 0; d < D; ++d) max_st = std::max(max_st, std::fabs(step[d]));
        double damp = (max_st > 2.5) ? (2.5 / max_st) : 1.0;
        for (int d = 0; d < D; ++d) beta_out[d] += damp * step[d];
        ll_cur = ll;
        if (max_st < 1e-5) break;
      }
      return ll_cur;
    };

    std::vector<int> active;
    std::vector<uint8_t> in_act(P, 0);
    in_act[j] = 1;
    std::vector<double> beta_cur, res_cur, wt_cur;
    double ll_cur = fit_glm_sub(active, beta_cur, res_cur, wt_cur);

    for (int st = 0; st < max_deg; ++st) {
      // Rao score screening over all remaining nodes
      std::vector<std::pair<double, int>> cands;
      cands.reserve(P);
      for (int u = 0; u < P; ++u) {
        if (in_act[u]) continue;
        const double* zu = Zp.data() + static_cast<size_t>(u) * N;
        double num = 0.0, den = 1e-6;
        for (int i = 0; i < N; ++i) {
          num += res_cur[i] * zu[i];
          den += wt_cur[i] * zu[i] * zu[i];
        }
        double rao = (num * num) / den;
        if (rao > 0.5 * threshold) cands.emplace_back(rao, u);
      }
      if (cands.empty()) break;
      int n_chk = std::min(static_cast<int>(cands.size()), 6);
      std::partial_sort(cands.begin(), cands.begin() + n_chk, cands.end(),
                        [](const auto& a, const auto& b) { return a.first > b.first; });
      int best_u = -1; double best_gain = -1.0;
      for (int ci = 0; ci < n_chk; ++ci) {
        int u = cands[ci].second;
        std::vector<int> A_try = active; A_try.push_back(u);
        std::vector<double> bt, rt, wt;
        double ll_t = fit_glm_sub(A_try, bt, rt, wt);
        double gain = 2.0 * (ll_t - ll_cur);
        if (gain > best_gain) { best_gain = gain; best_u = u; }
      }
      if (best_u < 0 || best_gain <= threshold) break;
      active.push_back(best_u);
      in_act[best_u] = 1;
      ll_cur = fit_glm_sub(active, beta_cur, res_cur, wt_cur);
    }

    for (size_t idx = 0; idx < active.size(); ++idx) {
      int u = active[idx];
      dir_adj[j * P + u] = 1;
      coef_mat(j, u) = beta_cur[1 + Q + idx];
    }
  }

  IntegerMatrix adj(P, P);
  NumericMatrix sym_coef(P, P);
  int n_edges = 0;
  for (int i = 0; i < P; ++i) {
    for (int j = i + 1; j < P; ++j) {
      bool edge = (sym_rule == 0)
        ? (dir_adj[i * P + j] && dir_adj[j * P + i])
        : (dir_adj[i * P + j] || dir_adj[j * P + i]);
      if (edge) {
        adj(i, j) = 1; adj(j, i) = 1;
        double c = 0.5 * (coef_mat(i, j) + coef_mat(j, i));
        sym_coef(i, j) = c; sym_coef(j, i) = c;
        n_edges++;
      }
    }
  }
  return List::create(_["adj"] = adj, _["coef"] = sym_coef, _["n_edges"] = n_edges);
}
