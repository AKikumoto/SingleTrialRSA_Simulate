# conj_simulation_lib.R, a subset: the functions of the lab's conj_simulation_lib.R that this repository's scripts call,
# copied verbatim with the comments above each, on 2026-12-06 from CFDLab_projects/resources/lib_R/conj_simulation_lib.R
# (md5 936b0e74cc6deb626b5759794c7a19d3). That file is the parent: fix it there and copy again, never edit here.
# configs/paths.R reads this folder only where the lab's lib_R is not found.
# Functions: sim_axes_by_cosine, sim_trials_on_axes
# Packages they call: data.table

# =============================================================
# Axes with set cosines, and trials on them: data whose alignment between factor axes is known, to check
# gram_logprob() (basic_lib.R) against (from proj_dist_hold's analysis/simulation/alignment_sim_lib.R,
# make_axes() and gen_axes_data(); PI, 2026-12-01)
# =============================================================
# N x k matrix of unit-length axes whose cosines are the k x k matrix K (unit diagonal, positive definite)
sim_axes_by_cosine <- function(N, K) {
  Q <- qr.Q(qr(matrix(rnorm(N * ncol(K)), N)))
  U <- Q %*% chol(K)
  colnames(U) <- colnames(K)
  return(U)
}

# Trials of each class: the class mean (sum over terms of contrast code x strength x axis) plus
# isotropic Gaussian noise. Returns a data.table with LABEL (factor A, B, ...) and the N features
# C: [classes x terms] contrast codes (factorial_contrasts()); U: [N x terms] axes (sim_axes_by_cosine());
# strength: named vector over the terms used; ntrial: trials per class (one number, or one per class)
sim_trials_on_axes <- function(C, U, strength, ntrial, sd_noise) {
  tm <- names(strength)
  M <- C[, tm, drop = FALSE] %*% (strength * t(U[, tm, drop = FALSE]))
  cls <- rep(seq_len(nrow(C)), times = ntrial)
  X <- M[cls, , drop = FALSE] + matrix(rnorm(length(cls) * ncol(M), sd = sd_noise), length(cls))
  ds <- data.table(LABEL = factor(LETTERS[cls], levels = LETTERS[seq_len(nrow(C))]), X)
  return(ds)
}
