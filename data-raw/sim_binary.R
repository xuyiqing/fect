## sim_binary: a simulated panel with a 0/1 outcome, for the binary-outcomes chapter of the user manual
## and the tests. Run from the package root: Rscript data-raw/sim_binary.R
## Design: a probit factor model of the kind studied by Liu and Xu (Political Science Research and Methods). 200 units, 40 periods.
## 80 units are treated in four cohorts of 20, from periods 26, 29, 32 and 35, so every treated unit has at
## least 25 untreated periods; the rest are never treated. Half of the first cohort leave treatment from
## period 36 (treatment reversal). The outcome is
##   Y_it = 1{eta_it + tau_it D_it + e_it >= 0},  e_it ~ N(0, 1),
##   eta_it = mu + alpha_i + xi_t + lambda_i f_t + X1_it beta1 + X2_it beta2,
## a probit model with unit effects, period effects and one latent factor.
##   - Treated units have lower base rates (alpha_i is 0.5 lower) and higher factor loadings (mean 1 against 0).
##   - The factor trends upward, f_t = 1.5 (t - 25) / 15, and moves around that trend (noise SD 0.8), so
##     treated units' indexes rise faster than never-treated units' even without treatment. Fixed effects
##     alone cannot absorb that; the movement around the trend lets the loadings be estimated.
##   - Unit effects and loadings are spread little enough that few units have an outcome of 0 (or 1) in
##     every untreated period: such units have no finite unit effect in a probit model.
##   Treated and never-treated units also sit on different parts of the normal curve, so equal moves of
##   the index are unequal moves in probability. A linear factor model fits the probabilities, not the
##   index, and so misses part of this.
## Effects. On the index, tau_it = 0.2 + 0.1 min(k, 5), k = 0, 1, ... periods since adoption, and 0 after
## a unit leaves treatment. On the probability scale, eff_it = Phi(eta_it + tau_it) - Phi(eta_it) for
## treated cells (0 otherwise). The true ATT is the mean of eff over the treated cells.
## Design chosen 2026-12-18 against criteria fixed before estimation (signal_prereg.md in the fect triage notes).
.sim_binary_gen <- function(N = 200, TT = 40, seed = NULL) {
    if (!is.null(seed)) set.seed(seed)
    starts <- c(26L, 29L, 32L, 35L)
    E <- c(rep(starts, each = 20), rep(NA_integer_, N - 80))
    stop_at <- c(rep(36L, 10), rep(NA_integer_, N - 10))   # half of cohort 1 leaves at period 36
    tr <- !is.na(E)
    alpha <- rnorm(N, 0, 0.3) - 0.5 * tr
    lambda <- rnorm(N, 1 * tr, 0.5)
    f <- 1.5 * (seq_len(TT) - 25) / 15 + rnorm(TT, 0, 0.8)
    xi <- rnorm(TT, 0, 0.3)
    X1 <- matrix(rnorm(N * TT, 0, 0.5), N, TT)
    X2 <- matrix(rnorm(N * TT, 0, 0.5), N, TT)
    tt <- matrix(seq_len(TT), N, TT, byrow = TRUE)
    Em <- matrix(ifelse(tr, E, Inf), N, TT)
    Sm <- matrix(ifelse(is.na(stop_at), Inf, stop_at), N, TT)
    D <- 1L * (tt >= Em & tt < Sm)
    k <- pmax(tt - Em, 0)
    tau <- D * (0.2 + 0.1 * pmin(k, 5))
    eta <- 0.25 + alpha + matrix(xi, N, TT, byrow = TRUE) + outer(lambda, f) - X1 + X2
    Y <- 1L * (eta + tau + matrix(rnorm(N * TT), N, TT) >= 0)
    eff <- D * (pnorm(eta + tau) - pnorm(eta))
    data.frame(id = rep(seq_len(N), TT), time = rep(seq_len(TT), each = N),
               Y = as.vector(Y), D = as.vector(D),
               X1 = round(as.vector(X1), 4), X2 = round(as.vector(X2), 4),
               eff = round(as.vector(eff), 4))
}
if (sys.nframe() == 0L) {
    sim_binary <- .sim_binary_gen(seed = 20261218)
    sim_binary <- sim_binary[order(sim_binary$id, sim_binary$time), ]
    rownames(sim_binary) <- NULL
    save(sim_binary, file = "data/sim_binary.rda", compress = "xz")
}
