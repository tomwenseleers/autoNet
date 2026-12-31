# Subject-disjoint out-of-sample validation: true structured network vs. empty-graph null

# 1. Structured microbiome PLN co-occurrence network
sim_sig <- sim_net(
  N = 160L, P = 16L, family = "pln", graph = "band",
  edge_strength = 0.45, Q = 1L, seed = 14L
)
sp_sig <- split_net_data(sim_sig$Y, X = sim_sig$X, frac_train = 0.70, seed = 14L)
fit_sig <- gnet(
  sp_sig$train$Y, family = "pln", X = sp_sig$train$X,
  offset = "log_total", compute_ci = FALSE, max_em = 8L, ncores = 1L
)

# Paired subject-clustered predictive test (train_refit)
validate_net(fit_sig, val_data = sp_sig$val, train_data = sp_sig$train,
             null_mode = "train_refit", ncores = 1L)

# Exact finite-sample composite-null Universal Inference e-value (refit)
validate_net(fit_sig, val_data = sp_sig$val, null_mode = "refit", ncores = 1L)

# 2. Independent-nodes null check (empty graph -> no spurious confirmation)
sim_null <- sim_net(
  N = 160L, P = 16L, family = "gaussian", graph = "empty",
  Q = 0L, seed = 14L
)
sp_null <- split_net_data(sim_null$Y, frac_train = 0.70, seed = 14L)
fit_null <- gnet(
  sp_null$train$Y, family = "gaussian", compute_ci = FALSE, ncores = 1L
)
validate_net(fit_null, val_data = sp_null$val, null_mode = "refit", ncores = 1L)
