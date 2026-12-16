## sim_mod: a simulated panel for moderated DID (chapter 8, tests and the simulation in the tripleDD replication
## package). Run from the package root: Rscript data-raw/sim_mod.R
## Design. 300 units, 12 periods. Two thirds of the units are treated, half from period 7 and half from period 9;
## the rest are never treated. A unit-level covariate H (0/1) raises the chance of the binary moderator M:
## P(M = 1 | H) = 0.3 + 0.4 H. A continuous moderator Mc ~ N(0, 1) is drawn independently.
## Untreated outcomes have unit effects, period effects and period effects that differ by M (for Y and Y_fail) or
## move linearly with Mc (for Y_c), plus a trend that only units that will be treated have. Parallel trends
## therefore fail in every moderator group.
##   Y       trend 0.15 (t - 6) for treated units in both groups: parallel bias holds.
##   Y_fail  trend 0.05 (t - 6) in group M = 0 and 0.45 (t - 6) in group M = 1: parallel bias fails.
##   Y_nc    as Y, but the effect is 2 in group M = 1 and 0 in group M = 0 (a placebo group for the negative
##           control).
##   Y_c     trend 0.15 (t - 6) for all treated units, period effects linear in Mc.
## Effects. Y and Y_fail: tau = 1 + M + 0.5 H, so the causal moderation (CM) contrast is 1 and the effect
## modification (EM) contrast is 1 + 0.5 (P(H = 1 | M = 1) - P(H = 1 | M = 0)) = 1.2. Y_c: tau = 1 + 0.5 Mc.
## Errors: AR(1) with coefficient 0.3 and standard deviation 1.
.sim_mod_gen <- function(N = 300, TT = 12, seed = NULL) {
    if (!is.null(seed)) set.seed(seed)
    H <- rbinom(N, 1, 0.5)
    M <- rbinom(N, 1, 0.3 + 0.4 * H)
    Mc <- rnorm(N)
    E <- sample(rep(c(7L, 9L, NA_integer_), length.out = N))
    alpha <- rnorm(N)
    xi <- rnorm(TT, 0, 0.5)
    g1 <- cumsum(rnorm(TT, 0, 0.3))   # extra period effects of group M = 1
    gc <- cumsum(rnorm(TT, 0, 0.3))   # period effects per unit of Mc
    eps <- matrix(0, N, TT)
    eps[, 1] <- rnorm(N, 0, 1 / sqrt(1 - 0.09))
    for (t in 2:TT) eps[, t] <- 0.3 * eps[, t - 1] + rnorm(N)
    tt <- matrix(seq_len(TT), N, TT, byrow = TRUE)
    tr <- !is.na(E)
    D <- 1L * (tr & tt >= ifelse(tr, E, Inf))
    base <- alpha + matrix(xi, N, TT, byrow = TRUE) + eps
    trend <- function(b) tr * b * (tt - 6)
    tau <- 1 + M + 0.5 * H
    Y <- base + M * matrix(g1, N, TT, byrow = TRUE) + trend(0.15) + D * tau
    Y_fail <- base + M * matrix(g1, N, TT, byrow = TRUE) + trend(ifelse(M == 1, 0.45, 0.05)) + D * tau
    Y_nc <- base + M * matrix(g1, N, TT, byrow = TRUE) + trend(0.15) + D * 2 * M
    Y_c <- base + Mc * matrix(gc, N, TT, byrow = TRUE) + trend(0.15) + D * (1 + 0.5 * Mc)
    data.frame(id = rep(seq_len(N), TT), time = rep(seq_len(TT), each = N),
               Y = round(as.vector(Y), 4), Y_fail = round(as.vector(Y_fail), 4),
               Y_nc = round(as.vector(Y_nc), 4), Y_c = round(as.vector(Y_c), 4), D = as.vector(D),
               M = rep(M, TT), Mc = round(rep(Mc, TT), 4), H = rep(H, TT),
               tau = rep(tau, TT), tau_c = round(rep(1 + 0.5 * Mc, TT), 4))
}
if (sys.nframe() == 0L) {
    sim_mod <- .sim_mod_gen(seed = 20261216)
    sim_mod <- sim_mod[order(sim_mod$id, sim_mod$time), ]
    rownames(sim_mod) <- NULL
    save(sim_mod, file = "data/sim_mod.rda", compress = "xz")
}
