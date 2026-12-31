# Create strictly subject-disjoint train/validation splits for network validation
sim <- sim_net(
  N = 140L, P = 18L, family = "pln", graph = "band",
  Q = 2L, seed = 21L
)

sp <- split_net_data(sim$Y, X = sim$X, frac_train = 0.70, seed = 21L)

# Confirm zero subject overlap between training and held-out validation sets
length(intersect(sp$train_idx, sp$val_idx))
dim(sp$train$Y)
dim(sp$val$Y)
dim(sp$train$X)
dim(sp$val$X)
