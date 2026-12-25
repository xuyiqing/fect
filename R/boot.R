###############################################
## Inference
###############################################
basic_ci_alpha <- function(theta, boots, alpha) {
  n_p <- length(theta)
  probs <- c(alpha / 2, 1 - alpha / 2)
  ci_mat <- t(sapply(seq_len(n_p), function(i) {
    vals <- boots[i, ]
    vals <- vals[!is.na(vals)]
    if (length(vals) > 1) {
      qs <- tryCatch(
        quantile(vals, probs = probs, na.rm = TRUE),
        error = function(e) c(NA_real_, NA_real_)
      )
      if (all(!is.na(qs))) {
        # reflect about theta[i]
        lower <- 2 * theta[i] - qs[2]
        upper <- 2 * theta[i] - qs[1]
        return(c(lower, upper))
      }
    }
    c(NA_real_, NA_real_)
  }))

  colnames(ci_mat) <- c("lower", "upper")
  ci_mat
}

## Reflected pivot CI on a (possibly H0-centered) bootstrap distribution.
## Mirrors the location-shift fix in R/po-estimands.R (commit b4e9fbf):
## when `shift = TRUE` (i.e., vartype == "parametric"), shift the boot
## distribution row-wise from mean ~ 0 (H0) to mean ~ theta (H1) before
## computing the basic interval [2*theta - q_high, 2*theta - q_low]. The
## shift is variance-preserving, so the SE computed elsewhere on the
## unshifted boot is unaffected. The matching p-values are computed in
## fect_boot() by .pvalue.basic(), which applies .pvalue_basic_dual() to
## the same shifted draws (#169), so p < alpha exactly when the interval
## at level 1 - alpha excludes 0.
##
## - theta: vector of point estimates (length p)
## - boots: p x B matrix of bootstrap draws
## - alpha: significance level (e.g., 0.05 for 95% CI; 0.10 for 90% CI bound)
## - shift: if TRUE, apply the parametric H0 -> H1 location shift
.basic_ci_shifted <- function(theta, boots, alpha, shift = FALSE) {
  if (isTRUE(shift) && is.matrix(boots) && nrow(boots) > 0L) {
    rm <- rowMeans(boots, na.rm = TRUE)
    boots <- boots - rm + theta
  }
  ci_mat <- basic_ci_alpha(theta, boots, alpha)
  colnames(ci_mat) <- c("CI.lower", "CI.upper")
  ci_mat
}

## Single-CI version: theta scalar, boots vector. Same shift semantics.
.basic_ci_shifted_one <- function(theta, boots, alpha, shift = FALSE) {
  if (isTRUE(shift) && length(boots) > 0L) {
    boots <- boots - mean(boots, na.rm = TRUE) + theta
  }
  qs <- quantile(boots, c(1 - alpha / 2, alpha / 2), na.rm = TRUE)
  c(2 * theta - unname(qs[1]),
    2 * theta - unname(qs[2]))
}

## p-value dual to the basic interval of a row of draws (ci.method =
## "basic"): the draws of a bootstrap fit as they are, those of a
## parametric fit after the shift .basic_ci_shifted() applies (#169).
## The basic interval at level 1 - a is
## [2 * theta - Q(1 - a / 2), 2 * theta - Q(a / 2)], with Q the quantile
## function that quantile() uses by default (type 7) on the finite draws:
## with the draws sorted, x[1] <= ... <= x[n], Q is the line through the
## points ((j - 1) / (n - 1), x[j]), so it is continuous and nondecreasing.
## The interval excludes 0 when Q(1 - a / 2) < c or Q(a / 2) > c, c = 2 *
## theta. With u = sup{v : Q(v) < c} and l = inf{v : Q(v) > c}, that is
## a > 2 * (1 - u) or a > 2 * l, so the p-value min(1, 2 * min(1 - u, l))
## is below a exactly when the interval excludes 0, at every level a.
## u and l are where the line crosses c. The draws are those the interval
## uses (NA dropped); NA with fewer than two of them (the interval of a
## row is NA then too).
.pvalue_basic_dual <- function(theta, boots) {
  x <- sort(boots[!is.na(boots)])
  n <- length(x)
  if (n < 2L || !is.finite(theta)) {
    return(NA_real_)
  }
  cc <- 2 * theta
  ## upper side: 1 - u, the share of the line at or above c
  if (x[1] >= cc) {
    hi <- 1
  } else if (x[n] < cc) {
    hi <- 0
  } else {
    j <- max(which(x < cc))                    # x[j] < c <= x[j + 1]
    hi <- 1 - ((j - 1) + (cc - x[j]) / (x[j + 1] - x[j])) / (n - 1)
  }
  ## lower side: l, the share of the line at or below c
  if (x[n] <= cc) {
    lo <- 1
  } else if (x[1] > cc) {
    lo <- 0
  } else {
    k <- min(which(x > cc))                    # x[k - 1] <= c < x[k]
    lo <- ((k - 2) + (cc - x[k - 1]) / (x[k] - x[k - 1])) / (n - 1)
  }
  min(1, 2 * min(hi, lo))
}

# Reduce closure payload before parallel export by keeping only symbols
# that the function body actually references from its local frame.
trim_closure_env <- function(fun) {
  if (!is.function(fun)) {
    return(fun)
  }

  old_env <- environment(fun)
  if (is.null(old_env) || identical(old_env, emptyenv())) {
    return(fun)
  }

  globals <- codetools::findGlobals(fun, merge = FALSE)
  needed <- unique(c(globals$variables, globals$functions))
  if (length(needed) == 0) {
    return(fun)
  }

  env_names <- ls(old_env, all.names = TRUE)
  keep <- intersect(needed, env_names)
  if (length(keep) == 0) {
    return(fun)
  }

  new_env <- new.env(parent = parent.env(old_env))
  for (nm in keep) {
    assign(nm, get(nm, envir = old_env, inherits = FALSE), envir = new_env)
  }
  environment(fun) <- new_env
  fun
}

## Draw `size` elements of `x`. Unlike sample(x, size), a length-1 numeric
## `x` is not read as "sample from 1:x" (one treated unit at column 15 would
## otherwise resample columns 1..15). For length(x) > 1 this makes exactly
## the RNG draws sample() makes, so those resamples are unchanged.
.fect_resample <- function(x, size, replace = TRUE) {
  x[sample.int(length(x), size, replace = replace)]
}

## v2.5.1: the bootstrap and the parametric error draw redraw units until every
## period keeps an untreated observation. On a sparse panel (few untreated
## observations in some periods) no draw may ever qualify, and the redraw
## loop never ended (found on a 864-row, 310-period sample). Each loop now
## calls a counter made here and stops with a clear error after `max.tries`.
.fect_redraw_guard <- function(max.tries = 10000L) {
  n <- 0L
  function() {
    n <<- n + 1L
    if (n > max.tries) {
      stop(structure(
        class = c("fect_redraw_error", "error", "condition"),
        list(
          message = paste0(
            "Uncertainty estimates: after ", max.tries, " tries, no resample ",
            "of units left every period with an untreated observation. Some ",
            "periods have untreated observations in very few units. Drop ",
            "those periods or units, or use vartype = \"jackknife\"."
          ),
          call = NULL
        )
      ))
    }
    invisible(n)
  }
}

## v2.4.8 (B1): draws "more than k IQRs from the median" -- the extreme-draw
## rule of the gsynth-revisit reanalysis. NA when the IQR is 0 (at least half
## the draws are equal): the rule has no scale then, and counting every draw
## off the median would flag ordinary draws. NA and non-finite values are
## not counted.
.fect_n_extreme <- function(v, k = 20) {
  v <- v[is.finite(v)]
  if (length(v) < 2L) return(0L)
  med <- stats::median(v)
  iqr <- stats::IQR(v)
  if (iqr > 0) as.integer(sum(abs(v - med) > k * iqr)) else NA_integer_
}

## v2.4.8 (B1): breakdown check on the bootstrap draws of att.avg. The
## reported S.E. is the SD of these draws and is not changed. A robust spread
## (IQR/1.349, equal to the SD for normal draws) and the count of extreme
## draws are reported beside it; `breakdown` is the gsynth-revisit rule
## SD > 5 * IQR/1.349 (in its 38 cached bootstraps the three broken cases
## scored 10.5 or more, the rest 1.7 or less; the score of a case varies with
## the seed, because the explosions are rare draws). `sim` is
## .fect_para_sim_check()'s list (parametric bootstrap only).
.fect_boot_diag <- function(att.avg.boot, nboots, n.failed = 0L, sim = NULL,
                            para.error = NULL, threshold = 5, min.draws = 20L,
                            niter = NULL, max.iteration = NULL) {
  b.all <- as.numeric(att.avg.boot)
  b <- b.all[is.finite(b.all)]
  ## K4: usable draws whose refit stopped at the iteration cap, and usable
  ## draws whose round count was not returned. `niter` is aligned with
  ## att.avg.boot (NA = not returned). Counting only; no draw is changed.
  n.cap <- 0L
  n.cap.unknown <- length(b)
  if (length(niter) == length(b.all) && length(max.iteration) == 1L &&
      is.numeric(max.iteration) && is.finite(max.iteration)) {
    nit.use <- as.numeric(niter)[is.finite(b.all)]
    n.cap <- as.integer(sum(nit.use >= max.iteration, na.rm = TRUE))
    n.cap.unknown <- as.integer(sum(is.na(nit.use)))
  }
  sd.b <- if (length(b) >= 2L) stats::sd(b) else NA_real_
  iqr.sd <- if (length(b) >= 2L) stats::IQR(b) / 1.349 else NA_real_
  ## not defined when the IQR is 0 (the robust spread has no scale)
  sd.ratio <- if (is.finite(sd.b) && is.finite(iqr.sd) && iqr.sd > 0) {
    sd.b / iqr.sd
  } else {
    NA_real_
  }
  n.extreme <- as.integer(.fect_n_extreme(b))
  ## SD without the draws the 20-IQR rule counts; reported beside the S.E.,
  ## never used for it. NA when the IQR is 0 or fewer than 2 draws stay
  sd.trim <- NA_real_
  if (length(b) >= 2L && stats::IQR(b) > 0) {
    kept <- b[abs(b - stats::median(b)) <= 20 * stats::IQR(b)]
    if (length(kept) >= 2L) sd.trim <- stats::sd(kept)
  }
  ## with fewer than min.draws usable draws the ratio is too noisy to
  ## read (normal draws exceed 5 in about 4% of fits at nboots = 5)
  breakdown <- length(b) >= min.draws && isTRUE(sd.ratio > threshold)
  ## the first-step pool breaks down when one of its draws is extreme or its
  ## spread fails the same ratio rule; the final draws can look normal then
  ## (with para.error = "ar" a wild draw widens every replicate alike)
  sim.breakdown <- !is.null(sim) && isTRUE(sim$n.sim.used >= min.draws) &&
    (isTRUE(sim$n.sim.extreme > 0) || isTRUE(sim$sim.sd.ratio > threshold))
  list(
    nboots = as.integer(nboots),
    n.used = length(b),
    n.failed = if (is.numeric(n.failed) && length(n.failed) == 1) as.integer(n.failed) else 0L,
    n.nonfinite = sum(!is.finite(b.all)),
    n.cap = as.integer(n.cap),
    n.cap.unknown = as.integer(n.cap.unknown),
    n.extreme = n.extreme,
    n.dropped = n.extreme,
    sd = sd.b,
    sd.trim = sd.trim,
    iqr.sd = iqr.sd,
    sd.ratio = sd.ratio,
    threshold = threshold,
    min.draws = as.integer(min.draws),
    breakdown = breakdown,
    para.error = para.error,
    n.sim = if (!is.null(sim)) sim$n.sim else NULL,
    n.sim.failed = if (!is.null(sim)) sim$n.sim.failed else NULL,
    n.sim.extreme = if (!is.null(sim)) sim$n.sim.extreme else NULL,
    ## v2.4.8: the first-step pool gets its own check (parametric only)
    n.sim.used = if (!is.null(sim)) sim$n.sim.used else NULL,
    sim.sd = if (!is.null(sim)) sim$sim.sd else NULL,
    sim.iqr.sd = if (!is.null(sim)) sim$sim.iqr.sd else NULL,
    sim.sd.ratio = if (!is.null(sim)) sim$sim.sd.ratio else NULL,
    sim.breakdown = if (!is.null(sim)) sim.breakdown else NULL,
    cause = if (breakdown && sim.breakdown) "both" else if (breakdown) "draws" else
      if (sim.breakdown) "pool" else "none"
  )
}

## One warning, built from the cause (bd$cause): which check fired, what not
## to report, and how to cross-check. `has.missing`: whether the panel has
## missing cells (para.error = "empirical" needs a complete panel).
.fect_boot_diag_message <- function(bd, r.cv = NULL, has.missing = NA) {
  cause <- if (is.null(bd$cause)) (if (isTRUE(bd$breakdown)) "draws" else "none") else bd$cause
  fmt <- function(v, d = 4) if (is.null(v) || is.na(v)) "not defined" else format(signif(v, d))
  draws.txt <- sprintf(paste(
    "The bootstrap draws of the average effect break down: their SD (%s, the reported S.E.)",
    "is %s times their IQR/1.349 (%s); %d of %d draws lie more than 20 IQRs from the median."),
    fmt(bd$sd), fmt(bd$sd.ratio, 3), fmt(bd$iqr.sd), bd$n.extreme, bd$n.used)
  pool.txt <- ""
  if (cause %in% c("pool", "both")) {
    fired <- c(
      if (isTRUE(bd$n.sim.extreme > 0)) sprintf(
        "%d of %d usable draws lie more than 20 IQRs from the median", bd$n.sim.extreme, bd$n.sim.used),
      if (isTRUE(bd$sim.sd.ratio > bd$threshold)) sprintf(
        "the SD of their largest errors is %s times their IQR/1.349", fmt(bd$sim.sd.ratio, 3)))
    pool.txt <- paste0(
      "The simulated-error draws of the first step of the parametric bootstrap break down: ",
      paste(fired, collapse = ", and "), ".")
    if (cause == "pool") {
      pool.txt <- paste0(pool.txt, sprintf(
        " The final draws of the average effect do not show it (their SD is %s times IQR/1.349).",
        fmt(bd$sd.ratio, 3)))
    }
  }
  causes.txt <- ""
  if (cause %in% c("pool", "both") || isTRUE(bd$n.sim.extreme > 0)) {
    causes.txt <- paste0(
      "In the parametric bootstrap ",
      if (identical(bd$para.error, "ar")) {
        "the simulated-error draws enter the error covariance every replicate is drawn from."
      } else {
        "each simulated-error draw is reused by every replicate that samples it."
      },
      sprintf(paste(
        " Possible causes include a refit whose loading regression is nearly singular (too few",
        "distinct control paths for r = %s) and a refit that stopped far from its solution."),
        paste(r.cv, collapse = ",")))
  }
  parametric <- !is.null(bd$n.sim)
  checks <- if (parametric) {
    c("vartype = \"jackknife\"", "the unit bootstrap (vartype = \"bootstrap\")",
      if (isFALSE(has.missing) && !identical(bd$para.error, "empirical")) "para.error = \"empirical\"")
  } else {
    "vartype = \"jackknife\" (this fit used the unit bootstrap, vartype = \"bootstrap\")"
  }
  checks.txt <- if (length(checks) > 1) {
    paste0(paste(checks[-length(checks)], collapse = ", "), " or ", checks[length(checks)])
  } else checks
  txt <- c(
    if (cause %in% c("draws", "both")) draws.txt,
    if (nzchar(pool.txt)) pool.txt,
    if (nzchar(causes.txt)) causes.txt,
    "The standard error, confidence interval and p-value of the average effect should not be reported.",
    "The standard errors by period are affected too.",
    paste0("Cross-check with ", checks.txt, "."),
    paste("See fit$boot.diag; its sd.trim is the SD without the dropped draws",
          "(not used for the reported S.E.).")
  )
  paste(txt, collapse = "\n  ")
}

## v2.4.8 (B1): the simulated-error pool of the parametric bootstrap (Step 1).
## `error.tr` is TT x Ntr x nboots: draw j is the prediction error of one
## control refitted as a pseudo-treated unit. One draw with a huge error is
## reused by every replicate that samples it, which is how a few nearly
## singular Step-1 refits blow up the SD of the att.avg draws. Reads only;
## draws no random numbers.
.fect_para_sim_check <- function(error.tr) {
  d <- dim(error.tr)
  B <- if (length(d) == 3L) d[3] else 1L
  e.max <- vapply(seq_len(B), function(j) {
    v <- if (length(d) == 3L) error.tr[, , j] else error.tr
    v <- v[!is.na(v)]
    if (length(v) == 0L) NA_real_ else max(abs(v))
  }, numeric(1))
  m <- e.max[is.finite(e.max)]
  sim.sd <- if (length(m) >= 2L) stats::sd(m) else NA_real_
  sim.iqr.sd <- if (length(m) >= 2L) stats::IQR(m) / 1.349 else NA_real_
  list(
    n.sim = as.integer(B),
    n.sim.failed = sum(is.na(e.max)),
    n.sim.extreme = as.integer(.fect_n_extreme(e.max)),
    sim.max.error = e.max,
    n.sim.used = length(m),
    sim.sd = sim.sd,
    sim.iqr.sd = sim.iqr.sd,
    ## not defined when the IQR is 0 or fewer than 2 draws are usable
    sim.sd.ratio = if (is.finite(sim.sd) && is.finite(sim.iqr.sd) && sim.iqr.sd > 0) {
      sim.sd / sim.iqr.sd
    } else {
      NA_real_
    }
  )
}

## Store matrix `m` (TT x w) in slice j of `arr` (TT x W x B), padding with NA.
## Widens `arr` (new columns NA) when w > W. An all-NA `m` (failed replicate)
## never widens. Cluster-bootstrap replicates have varying width w (the units
## of the drawn clusters); colnames.boot[[j]] records the real width. When
## every replicate has width W the result equals `arr[, , j] <- m`.
.fect_store_slice <- function(arr, m, j) {
  if (is.null(m)) {
    arr[, , j] <- NA
    return(arr)
  }
  m <- as.matrix(m)
  W <- dim(arr)[2]
  w <- ncol(m)
  if (nrow(m) != dim(arr)[1]) {
    stop("replicate matrix has ", nrow(m), " rows; expected ", dim(arr)[1], ".",
         call. = FALSE)
  }
  if (w > W) {
    if (all(is.na(m))) {
      arr[, , j] <- NA
      return(arr)
    }
    grown <- array(NA, dim = c(dim(arr)[1], w, dim(arr)[3]))
    grown[, seq_len(W), ] <- arr
    arr <- grown
    W <- w
  }
  if (w < W) {
    arr[, , j] <- NA
  }
  arr[, seq_len(w), j] <- m
  arr
}

## A replicate refit counts as successful only if it returned the fields the
## collector stores, in the shapes the collector expects. A degenerate resample
## (e.g. collinear factors in a panel with few distinct controls) used to come
## back as a short list and crash the collector.
.fect_boot_result_ok <- function(res, n.time, TT, keep.sims = FALSE,
                                 width = NULL) {
  if (!is.list(res)) return(FALSE)
  if (length(res$att.avg) != 1L || length(res$att.avg.unit) != 1L) {
    return(FALSE)
  }
  if (length(res$att) != n.time) return(FALSE)
  if (isTRUE(keep.sims)) {
    if (!is.matrix(res$eff) || nrow(res$eff) != TT) return(FALSE)
    if (!is.null(width) && ncol(res$eff) != width) return(FALSE)
  }
  TRUE
}

## Internal: the cells whose outcomes identify the period effects: the untreated
## cells of the fit (`II`). The never-treated estimators (`never.treated`) use
## only the units in which `D` is always 0.
.fect_use_cells <- function(II, D, never.treated = FALSE) {
  use <- !is.na(II) & II == 1
  if (never.treated) use[, colSums(D != 0, na.rm = TRUE) > 0] <- FALSE
  use
}

## Internal: the cells that a unit's own effect (and loadings) come from: its
## untreated cells; in a never-treated fit only those before its first treatment.
.fect_own_cells <- function(II, D, never.treated = FALSE) {
  use <- .fect_use_cells(II, D)
  if (never.treated) use <- use & apply(!is.na(D) & D != 0, 2, cumsum) == 0
  use
}

## Internal: the effects shared by several units, as a list with, for each, the
## TT x N matrix of levels `v` and the cells `use` that identify it: the period
## effect (`period`), or, in a cfe fit without one, the coefficients on `Z`, by the
## blocks of periods in `gamma`; and the extra fixed effects of cfe (`extra`), with
## `varying` only those that vary within a unit, such as region by period. `whole`
## marks a level that covers whole periods. With never-treated
## units as the comparison group only their outcomes count, except for an extra
## fixed effect whose groups contain no never-treated unit: it is estimated from
## the pre-treatment outcomes.
.fect_levels <- function(I, II, D, never.treated, period, extra = NULL,
                         varying = FALSE, gamma = NULL) {
  TT <- nrow(II)
  N  <- ncol(II)
  use <- .fect_use_cells(II, D, never.treated)
  whole <- function(v) list(v = matrix(v, TT, N), use = use, whole = TRUE)
  levels <- if (period) list(whole(seq_len(TT))) else list()
  if (!period && length(dim(gamma)) == 3L) {
    for (k in seq_len(dim(gamma)[3])) {
      levels <- c(levels, list(whole(match(gamma[, 1, k], unique(gamma[, 1, k])))))
    }
  }
  if (length(dim(extra)) == 3L) {
    has.treated <- !is.na(I) & I == 1 & colSums(D != 0, na.rm = TRUE)[col(D)] > 0
    for (k in seq_len(dim(extra)[3])) {
      v <- matrix(match(extra[, , k], unique(c(extra[, , k])), incomparables = NA), TT, N)
      if (varying &&
          !any(apply(v, 2, function(z) length(unique(z[!is.na(z)])) > 1L))) next
      own <- never.treated && !any(v[has.treated] %in% v[use])
      levels <- c(levels, list(list(
        v = v, use = if (own) .fect_own_cells(II, D, TRUE) else use, whole = FALSE
      )))
    }
  }
  levels
}

## Internal: does each cell have a counterfactual, as far as the effect `v` goes?
## 0: no, no cell of `use` has its level. With unit effects or factors (`unit`),
## the cells of `use` must also connect the level to the unit: a unit whose only
## untreated outcome is in one period says nothing about that period, because the
## unit's own effect takes it up. -1: they do not. `untreated` are the cells that
## the unit's own effect is estimated from (.fect_own_cells()). In a never-treated
## fit they can fall into sets of levels that are not connected; the largest one
## counts. A unit without any such cell is dealt with elsewhere. 1: yes.
.fect_identified <- function(use, v, unit, untreated) {
  set <- connected_levels(use, v, max(v, 0L, na.rm = TRUE))$level
  at  <- matrix(set[v], nrow(v), ncol(v))
  yes <- matrix(1L, nrow(v), ncol(v))
  yes[which(at == 0L)] <- 0L
  if (unit && any(set != 1L)) {
    own <- at
    own[!untreated | yes == 0L] <- NA
    own <- apply(own, 2, function(s) if (all(is.na(s))) 0L else which.max(tabulate(s)))
    own[colSums(untreated) == 0] <- NA
    yes[which(at > 0L & at != own[col(at)])] <- -1L
  }
  yes
}

## Internal: the same for all effects in `levels` (.fect_levels()) and the units
## `id` of a replicate
.fect_all_identified <- function(levels, unit, untreated, id = seq_len(ncol(untreated))) {
  yes <- matrix(TRUE, nrow(untreated), length(id))
  for (l in levels) {
    yes <- yes & .fect_identified(l$use[, id, drop = FALSE], l$v[, id, drop = FALSE],
                                  unit, untreated[, id, drop = FALSE]) == 1L
  }
  yes
}

## Internal: the observed cells without a counterfactual. 1: no untreated outcome
## identifies the period effect or an extra fixed effect there (`empty = FALSE`:
## without looking at the effects of whole periods); 2: there is one, but not from a unit
## that connects it to this unit (.fect_identified()); 0: all others.
.fect_no_support <- function(I, II, D, never.treated, period, extra = NULL,
                             unit = FALSE, empty = TRUE, gamma = NULL) {
  why <- matrix(0L, nrow(II), ncol(II))
  own <- .fect_own_cells(II, D, never.treated)
  for (l in .fect_levels(I, II, D, never.treated, period, extra, gamma = gamma)) {
    yes <- .fect_identified(l$use, l$v, unit, own)
    if (!l$whole || empty) why[yes == 0L] <- 1L
    why[yes == -1L & why == 0L] <- 2L
  }
  why[is.na(I) | I != 1] <- 0L
  why
}

## Internal: by how many units (or clusters, `by`) is each cell's level observed
## in `use`? Inf for a cell without a level.
.fect_support <- function(use, v, by = seq_len(ncol(use))) {
  at <- which(use & !is.na(v))
  pairs <- unique(cbind(v[at], by[col(use)[at]]))
  counts <- tabulate(pairs[, 1], nbins = max(v, 0L, na.rm = TRUE))
  matrix(ifelse(is.na(v), Inf, counts[v]), nrow(use), ncol(use))
}

## Internal: the cells whose effect rests on one untreated unit (or cluster).
## No draw and no refit shows the error of such a unit, so the effect has no
## standard error. 1: no other unit has an untreated outcome at the cell's level. A
## level in which no other unit has an outcome does not count: no effect depends on
## it. 2: others have one, but without that unit nothing connects the level to the
## cell's unit. `on` says on which units an effect rests.
.fect_lone_cells <- function(I, levels, by, unit, untreated) {
  has  <- !is.na(I) & I == 1
  lone <- matrix(0L, nrow(I), ncol(I))
  on   <- logical(ncol(I))
  for (l in levels) {
    one <- has & .fect_support(l$use, l$v, by) == 1 & .fect_support(has, l$v, by) > 1
    lone[one] <- 1L
    on <- on | colSums(one & l$use) > 0
    if (!unit) next
    con <- connected_levels(l$use, l$v, max(l$v, 0L, na.rm = TRUE))
    if (!any(con$joins)) next
    set <- matrix(con$level[l$v], nrow(I), ncol(I))
    set[which(set == 0L)] <- NA
    before <- has & .fect_identified(l$use, l$v, unit, untreated) == 1L
    ## without a unit, only the sets of levels that it is in can fall apart: look
    ## at the units in these sets, and at those in the other sets of these units
    units <- lapply(split(col(set), set), unique)
    sets  <- lapply(seq_len(ncol(set)), function(i) as.character(unique(set[!is.na(set[, i]), i])))
    in.sets <- function(i) unlist(units[unique(unlist(sets[i]))])
    for (b in unique(by[con$joins])) {
      out  <- by == b
      near <- sort(unique(in.sets(in.sets(which(out)))))
      v    <- l$v[, near, drop = FALSE]
      own  <- untreated[, near, drop = FALSE]
      full <- kept <- l$use[, near, drop = FALSE]
      apart <- function(kept) {
        before[, near, drop = FALSE] & .fect_identified(kept, v, unit, own) == -1L
      }
      kept[, out[near]] <- FALSE
      cells <- apart(kept)
      ## for the units left out themselves, with their own outcomes
      for (j in which(out[near])) {
        kept[, j] <- full[, j]
        cells[, j] <- apart(kept)[, j]
        kept[, j] <- FALSE
      }
      if (any(cells)) {
        lone[, near][cells & lone[, near] == 0L] <- 2L
        on <- on | out
      }
    }
  }
  list(why = lone, on = on)
}

## Internal: the averages of a replicate that include a cell of `lost` (a TT x
## units matrix) are missing; its other averages stay. Two kinds of cells are
## lost. In every replicate, those whose effect rests on one untreated unit
## (.fect_lone_cells()): their error cannot be measured. In one replicate, those
## whose period effect it cannot estimate, because no unit it holds has an
## untreated outcome there; an average of the cells that are left would be over
## other cells than in the fit. The first kind is a property of the fit: `boot` is
## then marked with the cells of the fit itself (`of.fit`), because a draw without
## the treated units of such a cell would still give the average of the others.
.fect_mark_lost <- function(boot, lost, D, W, T.on, T.off, T.on.carry,
                            T.on.balance, group, time.on, time.off, carry.time,
                            balance.time, time.on.W, time.off.W, group.level,
                            group.time.on, group.time.off, placebo.period,
                            carryover.period, of.fit = FALSE) {
  ## the entries of `v` (one per value of `at`) that average a cell of `cells`
  mark <- function(v, at, times, cells = lost) {
    if (length(v) > 0L && length(v) == length(at) && !is.null(times)) {
      v[at %in% times[cells]] <- NA_real_
    }
    v
  }
  within <- function(times, period, cells = lost) {
    any(times[cells] >= min(period) & times[cells] <= max(period), na.rm = TRUE)
  }
  treated <- lost & D == 1
  boot$att <- mark(boot$att, time.on, T.on)
  ## the counts keep the lost cells, so that att.cumu(weighted = TRUE) can tell
  ## a lost effect from an event time the refit has no cell of
  n.lost <- tabulate(match(T.on[lost], time.on), length(time.on))
  if (any(n.lost > 0L)) {
    n.kept <- ifelse(is.na(boot$count), 0, boot$count)
    n.kept <- if (of.fit) pmax(n.kept, 1) else n.kept + n.lost
    boot$count[n.lost > 0L] <- n.kept[n.lost > 0L]
  }
  boot$att.off <- mark(boot$att.off, time.off, T.off)
  boot$carry.att <- mark(boot$carry.att, carry.time, T.on.carry)
  boot$carry.att.W <- mark(boot$carry.att.W, carry.time, T.on.carry)
  boot$balance.att <- mark(boot$balance.att, balance.time, T.on.balance)
  if (any(treated)) {
    boot$att.avg <- boot$att.avg.unit <- NA_real_
    boot$eff.calendar[rowSums(treated, na.rm = TRUE) > 0] <- NA_real_
    ## the smoothed calendar effects use every period
    boot$eff.calendar.fit[] <- NA_real_
  }
  ## a lost cell before treatment is not part of this average
  if (!is.null(T.on.balance) && any(treated & !is.na(T.on.balance))) {
    boot$balance.avg.att <- NA_real_
  }
  if (!is.null(placebo.period)) {
    if (within(T.on, placebo.period)) boot$att.placebo <- NA_real_
    if (!is.null(T.on.balance) && !is.null(boot$balance.att.placebo) &&
        within(T.on.balance, placebo.period)) {
      boot$balance.att.placebo <- NA_real_
    }
  }
  if (!is.null(carryover.period) && !is.null(T.off) &&
      within(T.off, carryover.period)) {
    boot$att.carryover <- NA_real_
  }
  if (!is.null(W)) {
    lost.W <- lost & !is.na(W)
    boot$att.on.W <- mark(boot$att.on.W, time.on.W, T.on, lost.W)
    boot$att.off.W <- mark(boot$att.off.W, time.off.W, T.off, lost.W)
    if (any(lost.W & D == 1)) boot$att.avg.W <- NA_real_
    if (!is.null(placebo.period) && within(T.on, placebo.period, lost.W)) {
      boot$att.placebo.W <- NA_real_
    }
    if (!is.null(carryover.period) && !is.null(T.off) &&
        within(T.off, carryover.period, lost.W)) {
      boot$att.carryover.W <- NA_real_
    }
  }
  if (!is.null(group)) {
    boot$group.att[group.level %in% group[treated]] <- NA_real_
    for (nm in names(boot$group.output)) {
      cells <- lost & !is.na(group) & group == group.level[[nm]]
      if (!any(cells)) next
      g <- boot$group.output[[nm]]
      g$att.on <- mark(g$att.on, group.time.on[[nm]], T.on, cells)
      g$att.off <- mark(g$att.off, group.time.off[[nm]], T.off, cells)
      if (!is.null(placebo.period) && !is.null(g$att.placebo) &&
          within(T.on, placebo.period, cells)) {
        g$att.placebo <- NA_real_
      }
      if (!is.null(carryover.period) && !is.null(g$att.carryover) &&
          within(T.off, carryover.period, cells)) {
        g$att.carryover <- NA_real_
      }
      boot$group.output[[nm]] <- g
    }
  }
  boot$lost <- TRUE
  boot
}

fect_boot <- function(
  Y,
  X,
  D,
  W,
  cl = NULL,
  I,
  II,
  cm=FALSE,
  II.cm=NULL,
  T.on,
  T.off = NULL,
  T.on.carry = NULL,
  T.on.balance = NULL,
  balance.period = NULL,
  method = "ife",
  degree = 2,
  cfe = NULL,
  X.extra.FE = NULL,
  X.Z = NULL,
  X.Q = NULL,
  X.gamma = NULL,
  X.kappa = NULL,
  Zgamma.id = NULL,
  kappaQ.id = NULL,
  ind.matrix = NULL,
  knots = NULL,
  criterion = "mspe",
  CV = 0,
  k = 20,
  cv.prop = 0.1,
  cv.method = "rolling",
  cv.nobs = 3,
  r = 0,
  r.end = 3,
  lambda = NULL,
  nlambda = 10,
  alpha = 0.05,
  binary = 0,
  QR = 0,
  force = 0,
  hasRevs = 1,
  tol = 1e-3,
  max.iteration = 1000,
  norm.para = NULL,
  placebo.period = NULL,
  placeboTest = 0,
  carryoverTest = 0,
  carryover.period = NULL,
  vartype = "bootstrap",
  para.error = "auto",
  quantile.CI = FALSE,
  nboots = 200,
  parallel = TRUE,
  cores = NULL,
  do_parallel_cv = FALSE,
  group.level = NULL,
  group = NULL,
  dis = 0,
  keep.sims = FALSE,
  conformal.diag = 0,
  conformal.score = "absolute",
  conformal.time = NULL,   # vartype = "conformal": the user's time labels (messages only)
  conformal.block = FALSE,
  conformal.relabel = 0,
  period.pos = NULL,       # positions of the rows among all periods in the data (NULL: every period is kept)
  conformal.full = FALSE,
  time.component.from = "notyettreated",
  loading.bound = "none",
  gamma.loading = NULL,
  gamma.loading.grid = NULL,
  W.in.fit = TRUE,
  W.in.agg = TRUE,
  cv.buffer = 1,
  cv.donut = 1,
  min.T0 = 5,
  cv.rule = "min",
  proportion = 0,          # CV settings for the fect_cv() call below; before 2.4.7
                           # they were not passed, so se = TRUE ran CV on defaults
  dloo = FALSE,            # apply the dloo pre-trend overlay to each replicate
  dloo.adjust = FALSE,     # dloo: use Liu's pre-treatment-average baseline
  dloo.beta = "common",    # dloo with covariates: "cohort" re-estimates beta per cell
  dloo.controls = "not-yet-treated",
  dloo.rawtime = NULL,     # calendar time per row (for cohort/event alignment)
  dloo.group.map = NULL,   # rawgroup<->newgroup map for the per-group breakdown
  cv.seed = NULL           # seed for the binary CV inside each replicate
) {
  do_parallel_boot <- isTRUE(parallel) || "boot" %in% as.character(parallel)
  ## dloo overlay bookkeeping: the pre-trend draws are collected per replicate
  ## (like att.boot) so inference reuses the native resampling with no retained
  ## per-replicate panels. `dloo.pre.term` / `dloo.npre` / `dloo.ng` are filled
  ## once the point fit `out` is available (just before the collectors are
  ## allocated), so each replicate's draw aligns to the fit's pre-trend axis.
  dloo <- isTRUE(dloo)
  dloo.pre.term <- NULL
  dloo.npre <- 0L
  dloo.ng   <- 0L
  na.pos <- NULL
  TT <- dim(Y)[1]
  N <- dim(Y)[2]
  if (is.null(X) == FALSE) {
    p <- dim(X)[3]
  } else {
    p <- 0
  }
  if (is.null(W)) {
    W.use <- as.matrix(0)
    use_weight <- 0
  } else {
    W.use <- W
    W.use[which(II == 0)] <- 0
    use_weight <- 1
  }

  if (hasRevs == 1) {
    ## D.fake : check reversals
    D.fake <- apply(D, 2, function(vec) {
      cumsum(vec)
    })
    D.fake <- ifelse(D.fake > 0, 1, 0)
    D.fake[which(I == 0)] <- 0

    rev <- which(apply(D.fake == D, 2, sum) != TT)
    co <- which(apply(D, 2, sum) == 0)
    tr.all <- which(apply(D, 2, sum) > 0)
    tr <- tr.all[which(!tr.all %in% rev)]

    Nrev <- length(rev)
    Ntr <- length(tr)
    Nco <- length(co)
  } else {
    ## treatement indicator
    tr <- which(apply(D, 2, sum) > 0)
    co <- which(apply(D, 2, sum) == 0)
    Ntr <- length(tr)
    Nco <- length(co)
  }

  ## Internal: normalize `method = "ife"` + `time.component.from =
  ## "nevertreated"` to `method = "gsynth"`, so the point fit and the
  ## replicates run fect_nevertreated() (the never-treated estimator, which
  ## also threads loading.bound) instead of fect_fe() (the not-yet-treated
  ## estimator). This is what the se = FALSE path and fect_cv() already do.
  ## Before 2.4.7 this happened only with a loading bound, so se = TRUE,
  ## CV = FALSE fits of this model silently used the not-yet-treated
  ## estimator. Binary (probit) models keep fect_fe(): fect_nevertreated()
  ## has no probit estimator.
  if (identical(method, "ife") &&
      identical(time.component.from, "nevertreated") &&
      (!identical(loading.bound, "none") || binary == 0)) {
      method <- "gsynth"
  }

  ## estimation
  if (CV == 0) {
    if (method == "gsynth") {
      out <- fect_nevertreated(
        Y = Y,
        X = X,
        D = D,
        W = W,
        W.in.fit = W.in.fit,
        I = I,
        II = II,
        T.on = T.on,
        T.off = T.off,
        CV = 0,
        T.on.balance = T.on.balance,
        balance.period = balance.period,
        r = r,
        binary = binary,
        QR = QR,
        force = force,
        hasRevs = hasRevs,
        tol = tol,
        max.iteration = max.iteration,
        boot = 0,
        norm.para = norm.para,
        placebo.period = placebo.period,
        placeboTest = placeboTest,
        carryover.period = carryover.period,
        carryoverTest = carryoverTest,
        group.level = group.level,
        group = group,
        loading.bound      = loading.bound,
        gamma.loading      = gamma.loading,
        gamma.loading.grid = gamma.loading.grid
      )
    } else if (method == "ife") {
      out <- fect_fe(
        Y = Y,
        X = X,
        D = D,
        W = W,
        W.in.fit = W.in.fit,
        I = I,
        II = II,
        cm = cm,
        II.cm = II.cm,
        T.on = T.on,
        T.off = T.off,
        T.on.carry = T.on.carry,
        T.on.balance = T.on.balance,
        balance.period = balance.period,
        r.cv = r,
        binary = binary,
        QR = QR,
        force = force,
        hasRevs = hasRevs,
        tol = tol,
        max.iteration = max.iteration,
        boot = 0,
        norm.para = norm.para,
        placebo.period = placebo.period,
        placeboTest = placeboTest,
        carryover.period = carryover.period,
        carryoverTest = carryoverTest,
        group.level = group.level,
        group = group
      )
    } else if (method == "mc") {
      out <- try(
        fect_mc(
          Y = Y,
          X = X,
          D = D,
          W = W,
          W.in.fit = W.in.fit,
          I = I,
          II = II,
          T.on = T.on,
          T.off = T.off,
          T.on.carry = T.on.carry,
          T.on.balance = T.on.balance,
          balance.period = balance.period,
          lambda.cv = lambda,
          force = force,
          hasRevs = hasRevs,
          tol = tol,
          max.iteration = max.iteration,
          boot = 0,
          norm.para = norm.para,
          placebo.period = placebo.period,
          placeboTest = placeboTest,
          carryover.period = carryover.period,
          carryoverTest = carryoverTest,
          group.level = group.level,
          group = group
        ),
        silent = TRUE
      )
      if ("try-error" %in% class(out)) {
        stop("\nCannot estimate using full data with MC algorithm.\n")
      }
    } else if (method == "cfe" && time.component.from == "nevertreated") {
      out <- try(
        fect_nevertreated(
          Y = Y,
          X = X,
          D = D,
          W = W,
          W.in.fit = W.in.fit,
          I = I,
          II = II,
          T.on = T.on,
          T.off = T.off,
          CV = 0,
          T.on.balance = T.on.balance,
          balance.period = balance.period,
          r = r,
          binary = binary,
          QR = QR,
          force = force,
          hasRevs = hasRevs,
          tol = tol,
          max.iteration = max.iteration,
          boot = 0,
          norm.para = norm.para,
          placebo.period = placebo.period,
          placeboTest = placeboTest,
          carryover.period = carryover.period,
          carryoverTest = carryoverTest,
          group.level = group.level,
          group = group,
          method = "cfe",
          X.extra.FE = X.extra.FE,
          X.Z = X.Z,
          X.Q = X.Q,
          X.gamma = X.gamma,
          X.kappa = X.kappa,
          Zgamma.id = Zgamma.id,
          kappaQ.id = kappaQ.id
        ),
        silent = TRUE
      )
      if ("try-error" %in% class(out)) {
        print(out)
        stop("\nCannot estimate.\n")
      }
    } else if (method %in% c("cfe")) {
      out <- try(
        fect_cfe(
          Y = Y,
          X = X,
          D = D,
          W = W,
          W.in.fit = W.in.fit,
          X.extra.FE = X.extra.FE,
          X.Z = X.Z,
          X.Q = X.Q,
          X.gamma = X.gamma,
          X.kappa = X.kappa,
          Zgamma.id = Zgamma.id,
          kappaQ.id = kappaQ.id,
          I = I,
          II = II,
          cm = cm,
          II.cm = II.cm,
          T.on = T.on,
          T.off = T.off,
          T.on.carry = T.on.carry,
          T.on.balance = T.on.balance,
          balance.period = balance.period,
          r.cv = r,
          binary = binary,
          QR = QR,
          force = force,
          hasRevs = hasRevs,
          tol = tol,
          max.iteration = max.iteration,
          boot = 0,
          norm.para = norm.para,
          placebo.period = placebo.period,
          placeboTest = placeboTest,
          carryover.period = carryover.period,
          carryoverTest = carryoverTest,
          group.level = group.level,
          group = group
        ),
        silent = TRUE
      )
      # I.report <- out$I
      # II.report <- out$II
      if ("try-error" %in% class(out)) {
        print(out)
        stop("\nCannot estimate.\n")
      }
    }
  } else {
    ## cross-valiadtion
    if (binary == 0) {
      out <- fect_cv(
        Y = Y,
        X = X,
        D = D,
        W = W,
        W.in.fit = W.in.fit,
        I = I,
        II = II,
        T.on = T.on,
        T.off = T.off,
        T.on.carry = T.on.carry,
        T.on.balance = T.on.balance,
        balance.period = balance.period,
        method = method,
        criterion = criterion,
        k = k,
        r = r,
        r.end = r.end,
        proportion = proportion,
        nlambda = nlambda,
        lambda = lambda,
        force = force,
        hasRevs = hasRevs,
        tol = tol,
        max.iteration = max.iteration,
        norm.para = norm.para,
        group.level = group.level,
        group = group,
        cv.prop = cv.prop,
        cv.method = cv.method,
        cv.nobs = cv.nobs,
        cv.buffer = cv.buffer,
        cv.donut = cv.donut,
        min.T0 = min.T0,
        cv.rule = cv.rule,
        time.component.from = time.component.from,
        X.extra.FE = X.extra.FE,
        X.Z = X.Z,
        X.Q = X.Q,
        X.gamma = X.gamma,
        X.kappa = X.kappa,
        Zgamma.id = Zgamma.id,
        kappaQ.id = kappaQ.id,
        parallel = parallel,
        cores = cores,
        do_parallel_cv = do_parallel_cv,
        loading.bound      = loading.bound,
        gamma.loading      = gamma.loading,
        gamma.loading.grid = gamma.loading.grid
      )

      if (!is.null(out$method)) {
        method <- out$method
      }
    } else {
      out <- fect_binary_cv(
        Y = Y,
        X = X,
        D = D,
        I = I,
        II = II,
        T.on = T.on,
        T.off = T.off,
        k = k,
        seed = cv.seed,
        cv.prop = cv.prop,
        cv.method = cv.method,
        cv.nobs = cv.nobs,
        cv.buffer = cv.buffer,
        cv.donut = cv.donut,
        min.T0 = min.T0,
        cv.rule = cv.rule,
        max.iteration = max.iteration,
        r = r,
        r.end = r.end,
        QR = QR,
        force = force,
        hasRevs = hasRevs,
        tol = tol,
        group.level = group.level,
        group = group
      )
      if (!is.null(out$method)) {
        method <- out$method
      }
    }
  }

  # Rank-zero Probit remains on the binary IFE resampling path.
  if (binary) method <- "ife"

  ## output
  validX <- out$validX
  eff <- out$eff
  att.avg <- out$att.avg
  att.avg.unit <- out$att.avg.unit
  calendar.eff <- out$eff.calendar
  calendar.eff.fit <- out$eff.calendar.fit
  calendar.N <- out$N.calendar

  group.att <- out$group.att

  att <- out$att
  time.on <- out$time
  target.enp <- out$calendar.enp

  time.off <- NULL
  if (hasRevs == 1) {
    att.off <- out$att.off
    time.off <- out$time.off
  }
  carry.att <- carry.time <- NULL
  carry.name <- if (!is.null(W) && W.in.agg) "carry.att.W" else "carry.att"
  if (!is.null(T.on.carry)) {
    carry.att <- out[[carry.name]]
    carry.time <- out$carry.time
  }

  if (!is.null(balance.period)) {
    balance.att <- out$balance.att
    balance.time <- out$balance.time
    balance.count <- out$balance.count
    balance.avg.att <- out$balance.avg.att
    if (!is.null(placebo.period) & placeboTest == TRUE) {
      balance.att.placebo <- out$balance.att.placebo
    }
  }

  if (!is.null(W)) {
    att.avg.W <- out$att.avg.W
    att.on.sum.W <- out$att.on.sum.W
    att.on.W <- out$att.on.W
    count.on.W <- out$count.on.W
    time.on.W <- out$time.on.W
    W.on.sum <- out$W.on.sum
    if (!is.null(placebo.period) & placeboTest == TRUE) {
      att.placebo.W <- out$att.placebo.W
    }
    if (hasRevs == 1) {
      att.off.sum.W <- out$att.off.sum.W
      att.off.W <- out$att.off.W
      count.off.W <- out$count.off.W
      time.off.W <- out$time.off.W
      W.off.sum <- out$W.off.sum
    }
    if (!is.null(carryover.period) & carryoverTest == TRUE) {
      att.carryover.W <- out$att.carryover.W
    }
  }

  eff.out <- out$eff
  fit.out <- out$Y.ct
  N_unit <- dim(out$res)[2]

  ## ---- vartype = "conformal": Jackknife+ for full-path estimators --------
  ## No resampling: the intervals come from leave-one-control-out fold fits
  ## with the point fit's tuning (R/conformal.R). The est.* slots are filled
  ## so print() and plot() work; S.E. is NA. fect.default() has already
  ## restricted the options (method, absorbing treatment, no weights, ...).
  if (vartype == "conformal") {
    ## tuning chosen by cross-validation is reused in every fold; the paper's
    ## guarantee then rests on a condition fect cannot check (Liu and Xu
    ## 2026, SM proposition on data-selected tuning)
    if (isTRUE(as.logical(CV))) {
      tun.txt <- if (method == "mc") {
        paste0("lambda = ", format(signif(out$lambda.cv, 6)))
      } else {
        paste0("r = ", as.numeric(out$r.cv[1]))
      }
      ## gsynth's rolling and block CV score held-out never-treated cells
      ## only; every other CV here also scores treated pre-treatment cells
      cv.src <- if (method == "gsynth" &&
                    !(cv.method %in% c("treated_units", "loo"))) {
        "the never-treated units' outcomes only"
      } else {
        "a fit that includes the treated units' pre-treatment outcomes"
      }
      message("vartype = \"conformal\": ", tun.txt, " was chosen by ",
              "cross-validation on ", cv.src, ", and every fold reuses it. ",
              "The coverage guarantee then needs the prediction errors to ",
              "stay exchangeable given this choice, which fect cannot check; ",
              "tuning selected from the controls alone or from the treated ",
              "units' fit can break it (Liu and Xu 2026). To fix the tuning ",
              "in advance, refit with ", tun.txt, " and CV = FALSE.")
    }
    ## method = "fe": full conformal inference with the target-date
    ## (difference-in-differences) rule (R/conformal-full.R)
    if (isTRUE(conformal.full)) {
      cf <- conformal_full_fe(Y = Y, D = D, I = I, T.on = T.on, out = out,
                              force = force, alpha = alpha,
                              norm.para = norm.para, diag = conformal.diag,
                              score = conformal.score,
                              time.lab = conformal.time)
      return(c(out, cf))
    }
    cf <- conformal_jplus(
      Y = Y, X = X, D = D, I = I, II = II, T.on = T.on, out = out,
      method = method, force = force, tol = tol,
      max.iteration = max.iteration, alpha = alpha, norm.para = norm.para,
      parallel = do_parallel_boot, keep.sims = keep.sims,
      diag = conformal.diag, block = conformal.block,
      relabel = conformal.relabel, period.pos = period.pos
    )
    return(c(out, cf))
  }

  if (!is.null(group)) {
    group.output.origin <- out$group.output
    group.output.name <- names(out$group.output)
    group.time.on <- list()
    group.time.off <- list()
    for (sub.name in group.output.name) {
      group.time.on[[sub.name]] <- out$group.output[[sub.name]]$time.on
      if (hasRevs == 1) {
        group.time.off[[sub.name]] <- out$group.output[[sub.name]]$time.off
      }
    }
  }

  if (p > 0) {
    beta <- out$beta
  } else {
    beta <- matrix(0, 1, 0)
  }

  ## Cache the CV-selected gamma from the main fit, so bootstrap replications
  ## reuse it instead of re-running CV each replication. Re-running CV per
  ## bootstrap is both slow and numerically unstable (each resample constructs
  ## its own fold set on perturbed data; at T0 >= 40 the inner solver
  ## occasionally hits ill-conditioned cases). Using a fixed, main-fit-CV
  ## gamma across bootstrap reps is the standard practice for nested
  ## CV + bootstrap and matches how r is handled in IFE CV.
  if (identical(loading.bound, "simplex") &&
      is.null(gamma.loading) &&
      !is.null(out$gamma.loading) &&
      is.finite(out$gamma.loading)) {
    gamma.loading <- out$gamma.loading
  }

  if (is.null(cl)) {
    cl.unique <- NULL
  } else {
    cl.unique <- unique(c(cl))
  }

  if (vartype == "jackknife") {
    nboots <- N
    if (N > 1000) {
      warning(
        "vartype = \"jackknife\" with N = ", N, " requires ", N,
        " leave-one-out refits and will be slow at the v2.4.2 EM ",
        "convergence defaults (tol = 1e-5, max.iteration = 5000). ",
        "Consider vartype = \"bootstrap\" (B = 1000 typically faster ",
        "than full leave-one-out at N > 500) for tractability.",
        call. = FALSE
      )
    }
  }

  ## bootstrapped estimates
  if (keep.sims) {
    if (vartype == "jackknife") {
      D.boot <- array(NA, dim = c(TT, N - 1, nboots))
      I.boot <- array(NA, dim = c(TT, N - 1, nboots))
      eff.boot <- array(0, dim = c(TT, N - 1, nboots)) ## to store results
    } else {
      D.boot <- array(NA, dim = c(TT, N, nboots))
      I.boot <- array(NA, dim = c(TT, N, nboots))
      eff.boot <- array(0, dim = c(TT, N, nboots)) ## to store results
    }
    colnames.boot <- vector("list", nboots) ## filled by index in the collector
  }

  att.avg.boot <- matrix(0, 1, nboots)
  att.avg.unit.boot <- matrix(0, 1, nboots)
  att.boot <- matrix(0, length(time.on), nboots)
  att.count.boot <- matrix(0, length(time.on), nboots)
  ## dloo pre-trend draws, one column per replicate (pooled) / one slice per
  ## replicate (per group). The pre-trend axis is taken from the point fit `out`
  ## (its non-positive event times), so each replicate's draw aligns to exactly
  ## the rows the point estimate uses. `dloo.rawtime.use` labels the TT rows for
  ## the cohort/event mapping; row order is what matters, so 1:TT is a valid
  ## fallback when the caller does not pass the calendar times.
  dloo.rawtime.use <- NULL
  if (dloo) {
    dloo.rawtime.use <- if (!is.null(dloo.rawtime)) dloo.rawtime else seq_len(TT)
    dloo.pre.term <- sort(out$time[out$time <= 0])
    dloo.npre <- length(dloo.pre.term)
    dloo.ng   <- if (!is.null(dloo.group.map))
                     length(unique(dloo.group.map$newgroup)) else 0L
  }
  pre.att.boot <- if (dloo) matrix(NA_real_, dloo.npre, nboots) else NULL
  pre.att.group.boot <- if (dloo && dloo.ng > 0)
      array(NA_real_, dim = c(dloo.ng, dloo.npre, nboots)) else NULL
  beta.boot <- marginal.boot <- att.off.boot <- att.off.count.boot <- NULL
  calendar.eff.boot <- matrix(0, TT, nboots)
  calendar.eff.fit.boot <- matrix(0, TT, nboots)

  if (hasRevs == 1) {
    eff.off.boot <- vector("list", nboots) ## filled by index (keep.sims)
    att.off.boot <- matrix(0, length(time.off), nboots)
    att.off.count.boot <- matrix(0, length(time.off), nboots)
  }
  if (!is.null(T.on.carry)) {
    carry.att.boot <- matrix(0, length(carry.att), nboots)
  }
  if (!is.null(balance.period)) {
    balance.att.boot <- matrix(0, length(balance.att), nboots) # dynamic att
    balance.count.boot <- matrix(0, length(balance.att), nboots)
    balance.avg.att.boot <- matrix(0, 1, nboots)
    if (!is.null(placebo.period) & placeboTest == TRUE) {
      balance.att.placebo.boot <- matrix(0, 1, nboots)
    }
  }

  if (!is.null(W)) {
    att.avg.W.boot <- matrix(0, 1, nboots)
    att.on.W.boot <- matrix(0, length(time.on.W), nboots)
    att.on.count.W.boot <- matrix(0, length(time.on.W), nboots)
    if (!is.null(placebo.period) & placeboTest == TRUE) {
      att.placebo.W.boot <- matrix(0, 1, nboots)
    }
    if (hasRevs == 1) {
      att.off.W.boot <- matrix(0, length(time.off.W), nboots)
      att.off.count.W.boot <- matrix(0, length(time.off.W), nboots)
      if (!is.null(carryover.period) & carryoverTest == TRUE) {
        att.carryover.W.boot <- matrix(0, 1, nboots)
      }
    }
  }

  if (p > 0) {
    beta.boot <- matrix(0, p, nboots)
    if (binary == TRUE) {
      marginal.boot <- matrix(0, p, nboots)
    }
  }
  if (!is.null(placebo.period) & placeboTest == TRUE) {
    att.placebo.boot <- matrix(0, 1, nboots)
  }
  if (!is.null(carryover.period) & carryoverTest == TRUE) {
    att.carryover.boot <- matrix(0, 1, nboots)
  }

  group.att.boot <- NULL
  if (!is.null(group.att)) {
    group.att.boot <- matrix(0, length(group.att), nboots)
  }

  group.atts.boot <- NULL
  group.atts.off.boot <- NULL
  group.atts.placebo.boot <- NULL
  group.atts.carryover.boot <- NULL
  if (!is.null(group)) {
    group.atts.boot <- list()
    group.atts.off.boot <- list()
    group.att.placebo.boot <- list()
    group.att.carryover.boot <- list()
    for (sub.name in group.output.name) {
      subgroup.time.on <- group.time.on[[sub.name]]
      group.atts.boot[[sub.name]] <- matrix(0, length(subgroup.time.on), nboots)
      if (hasRevs == 1) {
        subgroup.time.off <- group.time.off[[sub.name]]
        group.atts.off.boot[[sub.name]] <- matrix(
          0,
          length(subgroup.time.off),
          nboots
        )
      }
      if (placeboTest) {
        group.att.placebo.boot[[sub.name]] <- matrix(0, 1, nboots)
      }
      if (carryoverTest) {
        group.att.carryover.boot[[sub.name]] <- matrix(0, 1, nboots)
      }
    }
  }

  ## The effects that change over time and are shared by several units: which
  ## cells do they reach, and by how many untreated units are they identified?
  ## A model without anything to estimate period by period has no period effect:
  ## neither period effects, nor factors, nor (cfe) coefficients that vary over
  ## time. The parametric bootstrap of a binary outcome simulates the outcomes
  ## of all units, so it measures every unit's error.
  never.treated <- method == "gsynth" ||
    (method == "cfe" && identical(time.component.from, "nevertreated"))
  has.factors <- method == "mc" || isTRUE(out$r.cv[1] > 0)
  has.unit <- force %in% c(1, 3) || has.factors
  time.levels <- .fect_levels(
    I, II, D, never.treated,
    period = force %in% c(2, 3) || has.factors,
    extra = if (method == "cfe") X.extra.FE else NULL, varying = TRUE,
    gamma = if (method == "cfe") X.gamma
  )
  if (binary == TRUE && vartype == "parametric") time.levels <- list()
  untreated <- .fect_own_cells(II, D, never.treated)
  fit.identified <- .fect_all_identified(time.levels, has.unit, untreated)
  lone.by <- if (vartype == "bootstrap" && !is.null(cl)) {
    match(c(apply(cl, 2, mean)), cl.unique)
  } else {
    seq_len(N)
  }
  lone <- .fect_lone_cells(I, time.levels, lone.by, has.unit, untreated)
  lone.all <- lone$why > 0L
  lone.fit <- lone.all & !is.na(out$eff)
  mark.lone <- function(boot) {
    if (!any(lone.fit)) return(boot)
    .fect_mark_lost(
      boot, lone.fit, D = D, W = W, T.on = T.on, T.off = T.off,
      T.on.carry = T.on.carry, T.on.balance = T.on.balance, group = group,
      time.on = time.on, time.off = time.off, carry.time = carry.time,
      balance.time = balance.time, time.on.W = time.on.W,
      time.off.W = time.off.W, group.level = group.level,
      group.time.on = group.time.on, group.time.off = group.time.off,
      placebo.period = if (isTRUE(placeboTest == 1)) placebo.period else NULL,
      carryover.period = if (isTRUE(carryoverTest == 1)) carryover.period else NULL,
      of.fit = TRUE
    )
  }

  ## the cohorts that the fit itself tests at each event time before treatment
  dloo.tested <- NULL
  if (dloo) {
    dloo.cov <- p > 0 && identical(dloo.beta, "cohort")
    dloo.tested <- .dloo_boot_draw(
      eff = out$eff, D = D, I = I,
      rawtime = dloo.rawtime.use, group.map = dloo.group.map,
      G = if (dloo.ng > 0) group else NULL,
      controls = dloo.controls, correct = dloo.adjust,
      pre.term = dloo.pre.term,
      period.pos = period.pos, T.on = T.on, by = lone.by,
      Y = if (dloo.cov) Y else NULL,
      X = if (dloo.cov) X else NULL,
      scale = if (is.null(norm.para)) 1 else norm.para[1],
      W = W, W.in.fit = W.in.fit, W.in.agg = W.in.agg)$tested
  }

  if (dis) {
    if (vartype == "jackknife") {
      message("Jackknife estimates ... ")
    } else {
      message("Bootstrapping for uncertainties ... ")
    }
  }

  if (binary == TRUE & vartype == "parametric") {
    one.nonpara <- function(num = NULL) {
      Y.boot <- Y
      Y.fit <- out$Y.ct
      Y.fit[which(is.na(Y.fit))] <- 0
      Y.boot.new <- matrix(
        sapply(1:length(c(Y.fit)), function(i) {
          rbinom(1, 1, c(Y.fit)[i])
        }),
        TT,
        N
      )
      Y.boot[which(II == 1)] <- Y.boot.new[which(II == 1)]

      placebo.period.boot <- NULL
      carryover.period.boot <- NULL
      if (placeboTest == TRUE) {
        placebo.period.boot <- placebo.period
      }
      if (carryoverTest == TRUE) {
        carryover.period.boot <- carryover.period
      }

      boot <- try(
        fect_fe(
          Y = Y.boot,
          X = X,
          D = D,
          W = W,
          W.in.fit = W.in.fit,
          I = I,
          II = II,
          cm = cm,
          II.cm = II.cm,
          T.on = T.on,
          T.off = T.off,
          T.on.carry = T.on.carry,
          T.on.balance = T.on.balance,
          balance.period = balance.period,
          r.cv = out$r.cv,
          binary = binary,
          QR = QR,
          force = force,
          hasRevs = hasRevs,
          tol = tol,
          max.iteration = max.iteration,
          boot = 1,
          norm.para = norm.para,
          calendar.enp.seq = target.enp,
          time.on.seq = time.on,
          time.off.seq = time.off,
          time.on.carry.seq = carry.time,
          time.on.balance.seq = balance.time,
          time.on.seq.W = time.on.W,
          time.off.seq.W = time.off.W,
          placebo.period = placebo.period.boot,
          placeboTest = placeboTest,
          carryoverTest = carryoverTest,
          carryover.period = carryover.period.boot,
          group.level = group.level,
          group = group
        ),
        silent = TRUE
      )

      ## A7: a result without the fields the collector stores (degenerate
      ## replicate) counts as failed, like an error.
      if ("try-error" %in% class(boot) ||
          !.fect_boot_result_ok(boot, length(time.on), TT, keep.sims, N)) {
        boot0 <- list(
          att.avg = NA,
          att = NA,
          count = NA,
          beta = NA,
          att.off = NA,
          count.off = NA,
          eff.calendar = NA,
          eff.calendar.fit = NA,
          att.placebo = NA,
          att.avg.unit = NA,
          att.carryover = NA,
          group.att = NA,
          marginal = NA,
          carry.att = NA,
          balance.att = NA,
          balance.att.placebo = NA,
          balance.count = NA,
          att.avg.W = NA,
          att.on.W = NA,
          count.on.W = NA,
          time.on.W = NA,
          att.placebo.W = NA,
          att.off.W = NA,
          count.off.W = NA,
          time.off.W = NA,
          att.carryover.W = NA,
          balance.avg.att = NA,
          balance.time = NA,
          group.output = list(),
          eff = if (keep.sims) matrix(NA_real_, TT, N) else NULL,
          D = if (keep.sims) matrix(NA_real_, TT, N) else NULL,
          I = if (keep.sims) matrix(NA_real_, TT, N) else NULL,
          boot.id = NULL
        )
        return(boot0)
      } else {
        return(boot)
      }
    }
  } else if (
    binary == FALSE & method %in% c("gsynth", "ife", "cfe") & vartype == "parametric"
  ) {
    ## Resolve para.error = "auto" to the concrete mode for this dataset.
    para.error.resolved <- if (identical(para.error, "auto")) {
        if (0 %in% I) "ar" else "empirical"
    } else {
        para.error
    }
    message("Parametric Bootstrap (para.error = \"", para.error.resolved, "\") \n")
    sum.D <- colSums(out$D)
    id.tr <- which(sum.D > 0)
    I.tr <- as.matrix(out$I[, id.tr])
    id.co <- which(sum.D == 0)
    Nco <- length(id.co)
    Ntr <- length(id.tr)
    if (Nco < 2) {
      stop(
        "vartype = \"parametric\" needs at least two never-treated units ",
        "(found ", Nco, "): each simulated error uses one control as a ",
        "pseudo-treated unit and the others as controls. Use ",
        "vartype = \"bootstrap\" or \"jackknife\".",
        call. = FALSE
      )
    }

    ## A period may rest on one never-treated unit. As the pseudo-treated unit it
    ## would leave no control there.
    lone.co <- which(lone$on)

    fit.out[which(out$I == 0)] <- 0

    error.co <- out$res.full[, id.co]
    I.co <- out$I[, id.co]
    valid.co <- setdiff(valid_controls(out, method, time.component.from, force), lone.co)
    if (length(lone.co) > 0L && length(valid.co) == 0L) {
      stop(
        "vartype = \"parametric\" cannot simulate errors: every never-treated ",
        "unit is the only one with an outcome in some period. Use ",
        "vartype = \"bootstrap\" or \"jackknife\".",
        call. = FALSE
      )
    }

    draw.error <- function() {
      tick <- .fect_redraw_guard()
      repeat {
        tick()
        fake.tr <- id.co[sample.int(length(id.co), 1L)]
        if (fake.tr %in% valid.co) {
          break
        }
      }

      id.co.rest <- id.co[which(!id.co %in% fake.tr)]
      tick <- .fect_redraw_guard()
      repeat {
        tick()
        id.co.pseudo <- .fect_resample(id.co.rest, Nco)
        if (sum(apply(as.matrix(out$I[, id.co.pseudo]), 1, sum) >= 1) == TT) {
          break
        }
      }

      id.pseudo <- c(rep(fake.tr, Ntr), id.co.pseudo) ## Ntr + ...
      I.id.pseudo <- out$I[, id.pseudo]
      II.id.pseudo <- out$II[, id.pseudo]
      ## obtain the prediction eror
      D.pseudo <- out$D[, c(id.tr, id.co.pseudo)] ## fake.tr + control left
      Y.pseudo <- out$Y[, id.pseudo]
      T.on.pseudo <- T.on[, id.pseudo]

      X.pseudo <- NULL
      if (p > 0) {
        X.pseudo <- X[, id.pseudo, , drop = FALSE]
      }

      ## Subset CFE arrays to pseudo-sample indices
      X.extra.FE.pseudo <- if (!is.null(X.extra.FE) && length(dim(X.extra.FE)) == 3 && dim(X.extra.FE)[2] > 0) {
          X.extra.FE[, id.pseudo, , drop = FALSE]
      } else {
          X.extra.FE
      }
      X.Z.pseudo <- if (!is.null(X.Z) && length(dim(X.Z)) == 3 && dim(X.Z)[2] > 0) {
          X.Z[, id.pseudo, , drop = FALSE]
      } else {
          X.Z
      }
      X.Q.pseudo <- if (!is.null(X.Q) && length(dim(X.Q)) == 3 && dim(X.Q)[2] > 0) {
          X.Q[, id.pseudo, , drop = FALSE]
      } else {
          X.Q
      }
      X.gamma.pseudo <- if (!is.null(X.gamma) && length(dim(X.gamma)) == 3 && dim(X.gamma)[2] > 0) {
          X.gamma[, id.pseudo, , drop = FALSE]
      } else {
          X.gamma
      }
      X.kappa.pseudo <- if (!is.null(X.kappa) && length(dim(X.kappa)) == 3 && dim(X.kappa)[2] > 0) {
          X.kappa[, id.pseudo, , drop = FALSE]
      } else {
          X.kappa
      }

      ## output
      synth.out <- try(
        impute_Y0(
          method     = method,
          predictive = time.component.from,
          Y          = Y.pseudo,
          X          = X.pseudo,
          D          = D.pseudo,
          W          = NULL,
          I          = I.id.pseudo,
          II         = II.id.pseudo,
          T.on       = T.on.pseudo,
          X.extra.FE = X.extra.FE.pseudo,
          X.Z        = X.Z.pseudo,
          X.Q        = X.Q.pseudo,
          X.gamma    = X.gamma.pseudo,
          X.kappa    = X.kappa.pseudo,
          Zgamma.id  = Zgamma.id,
          kappaQ.id  = kappaQ.id,
          tuning     = out$r.cv,
          boot       = 1,
          force      = force,
          hasRevs    = hasRevs,
          tol        = tol,
          max.iteration = max.iteration,
          norm.para  = norm.para,
          ## the pseudo-treated control's loadings are bounded like the
          ## treated units' (gamma.loading is the main fit's, cached above)
          loading.bound      = loading.bound,
          gamma.loading      = gamma.loading,
          gamma.loading.grid = gamma.loading.grid
        ),
        silent = TRUE
      )

      if ("try-error" %in% class(synth.out)) {
        return(matrix(NA, TT, Ntr))
      } else {
        if ("eff" %in% names(synth.out)) {
          if (is.null(norm.para)) {
            output <- synth.out$eff.tr
          } else {
            output <- synth.out$eff.tr / norm.para[1]
          }

          return(as.matrix(output)) ## TT * Ntr
        } else {
          return(matrix(NA, TT, Ntr))
        }
      }
    }

    ## as for one.nonpara below: the workers get only what these functions use
    draw.error <- trim_closure_env(draw.error)
    one.error <- trim_closure_env(function(j) draw.error())

    message("\rSimulating errors ...")
    if (do_parallel_boot) {
      ## Phase A: future_lapply (was foreach %dopar%, which inherited whatever
      ## backend the global foreach registry held — see notes/ stage-1).
      error.list <- .fect_with_quiet_pkg_warnings(
        future.apply::future_lapply(
          seq_len(nboots),
          FUN = one.error,
          future.seed = TRUE,
          ## not fixest: attached in a new RStudio project it writes a settings
          ## file, and workers that start together can read it half written
          future.packages = c("fect", "mvtnorm")
        )
      )
      error.tr <- abind(error.list, along = 3)
    } else {
      error.tr <- array(NA, dim = c(TT, Ntr, nboots))
      for (j in 1:nboots) {
        error.tr[,, j] <- draw.error()
        # if (j %% 100 == 0) {
        #     message(".")
        # }
      }
    }

    para.sim.check <- .fect_para_sim_check(error.tr)

    if (para.error.resolved == "ar") {
      ## calculate vcov of ep_tr
      na.sum <- sapply(1:nboots, function(vec) {
        sum(is.na(c(error.tr[,, vec])))
      })
      na.rm <- na.sum == TT * Ntr
      na.rm.count <- sum(na.rm)
      rm.pos <- which(na.rm == TRUE)

      if (na.rm.count > 0) {
        if (na.rm.count == nboots) {
          stop("fail to simulate errors.\n")
        }
        error.tr <- error.tr[,, -rm.pos, drop = FALSE]
      }

      error.tr.adj <- array(NA, dim = c(TT, nboots - na.rm.count, Ntr))
      for (i in 1:Ntr) {
        error.tr.adj[,, i] <- error.tr[, i, ]
      }
      vcov_tr <- array(NA, dim = c(TT, TT, Ntr))
      for (i in 1:Ntr) {
        vcov_tr[,, i] <- res.vcov(res = error.tr.adj[,, i], cov.ar = TT - 1L)
        vcov_tr[,, i][is.na(vcov_tr[,, i]) | is.nan(vcov_tr[,, i])] <- 0
      }
      ## calculate vcov of e_co
      vcov_co <- res.vcov(res = error.co, cov.ar = TT - 1L)
      vcov_co[is.na(vcov_co) | is.nan(vcov_co)] <- 0
    }

    one.nonpara <- function(num = NULL) {
      ## boostrap ID
      tick <- .fect_redraw_guard()
      repeat {
        tick()
        fake.co <- .fect_resample(id.co, Nco)
        if (sum(apply(as.matrix(II[, fake.co]), 1, sum) >= 1) == TT) {
          break
        }
      }
      id.boot <- c(id.tr, fake.co)
      r.boot <- out$r.cv
      if (!is.null(r.boot) && length(r.boot) == 1 && !is.na(r.boot)) {
        n.unit.boot <- length(id.boot)
        r.boot <- min(r.boot, TT, n.unit.boot)
      }

      ## get the error for the treated and control
      error.tr.boot <- matrix(NA, TT, Ntr)
      if (para.error.resolved == "ar") {
        ## Path AR: draw from MVN with AR-vcov estimated from Loop 1 pool.
        ## Works for fully-observed and missing-data panels.
        for (w in 1:Ntr) {
          error.tr.boot[, w] <- t(rmvnorm(
            n = 1,
            rep(0, TT),
            vcov_tr[,, w],
            method = "svd"
          ))
        }
        error.tr.boot[which(I.tr == 0)] <- 0
        error.co.boot <- t(rmvnorm(
          n = Nco,
          rep(0, TT),
          vcov_co,
          method = "svd"
        ))
        error.co.boot[which(as.matrix(I[, fake.co]) == 0)] <- 0

      } else if (para.error.resolved == "empirical") {
        ## Path empirical: column-resample from the Loop 1 pool.
        ## Requires fully-observed panel (validated at fit time).
        for (w in 1:Ntr) {
          error.tr.boot[, w] <- error.tr[,
            w,
            sample(1:nboots, 1, replace = TRUE)
          ]
        }
        error.co.boot <- error.co[, sample(1:Nco, Nco, replace = TRUE)]

      } else {
        ## Path wild: unit-level Rademacher sign-flip on Loop 1 pool draws.
        ## Preserves within-unit AR structure (sign applied to entire time series).
        ## Requires fully-observed panel (validated at fit time).
        ## This is variant-(i): treated cells receive error.tr.boot (from Loop 1 pool),
        ## NOT the observed treatment effect. The bootstrap distribution is H0-centered.
        ## The po-estimands.R location-shift (commit b4e9fbf) re-centers at theta-hat.
        signs    <- sample(c(-1, 1), Ntr, replace = TRUE)
        co_signs <- sample(c(-1, 1), Nco, replace = TRUE)

        for (w in 1:Ntr) {
          j <- sample(1:dim(error.tr)[3], 1, replace = TRUE)
          error.tr.boot[, w] <- signs[w] * error.tr[, w, j]
        }

        co_picks      <- sample(1:Nco, Nco, replace = TRUE)
        error.co.boot <- error.co[, co_picks, drop = FALSE]
        ## Apply per-unit sign to entire column (unit's full time series).
        ## t(t(M) * v) multiplies column k of M by v[k].
        error.co.boot <- t(t(error.co.boot) * co_signs)
      }

      Y.boot <- fit.out[, id.boot]
      Y.boot[, 1:Ntr] <- as.matrix(Y.boot[, 1:Ntr] + error.tr.boot)
      Y.boot[, (Ntr + 1):length(id.boot)] <- Y.boot[,
        (Ntr + 1):length(id.boot)
      ] +
        error.co.boot
      X.boot <- NULL
      if (p > 0) {
        X.boot <- X[, id.boot, , drop = FALSE]
      }
      D.boot <- out$D[, id.boot, drop = FALSE]
      I.boot <- out$I[, id.boot, drop = FALSE]
      II.boot <- out$II[, id.boot, drop = FALSE]
      II.cm.boot <- out$II.cm[, id.boot, drop = FALSE]
      ## The weights follow the units of the replicate (treated units first,
      ## then the drawn controls), so att.avg.W / att.on.W exist for the
      ## collector. Before 2.4.7 W.boot was NULL and weighted parametric
      ## fits crashed there.
      W.boot <- if (is.null(W)) NULL else W[, id.boot, drop = FALSE]
      boot.group <- NULL
      if (!is.null(group)) {
        if (is.matrix(group) || length(dim(group)) == 2) {
          boot.group <- group[, id.boot, drop = FALSE]
        } else {
          # Fallback: if group is a length-N vector, align it to boot.id
          boot.group <- group[id.boot]
        }
      }

      ## Extra-FE slicing for cfe branches (new for Phase 3b)
      X.extra.FE.boot <- if (!is.null(X.extra.FE) && length(dim(X.extra.FE)) == 3 && dim(X.extra.FE)[2] > 0) {
          X.extra.FE[, id.boot, , drop = FALSE]
      } else {
          X.extra.FE
      }
      X.Z.boot <- if (!is.null(X.Z) && length(dim(X.Z)) == 3 && dim(X.Z)[2] > 0) {
          X.Z[, id.boot, , drop = FALSE]
      } else {
          X.Z
      }
      X.Q.boot <- if (!is.null(X.Q) && length(dim(X.Q)) == 3 && dim(X.Q)[2] > 0) {
          X.Q[, id.boot, , drop = FALSE]
      } else {
          X.Q
      }
      X.gamma.boot <- if (!is.null(X.gamma) && length(dim(X.gamma)) == 3 && dim(X.gamma)[2] > 0) {
          X.gamma[, id.boot, , drop = FALSE]
      } else {
          X.gamma
      }
      X.kappa.boot <- if (!is.null(X.kappa) && length(dim(X.kappa)) == 3 && dim(X.kappa)[2] > 0) {
          X.kappa[, id.boot, , drop = FALSE]
      } else {
          X.kappa
      }

      ## Scales: fit.out (out$Y.ct) and the simulated errors are on the
      ## ORIGINAL outcome scale (the estimators multiply their outputs back by
      ## norm.para, and draw.error() divides by it). impute_Y0(norm.para = )
      ## expects the NORMALIZED scale, as X is, and multiplies its outputs by
      ## sd(Y). Without this line normalize = TRUE multiplied the parametric
      ## SEs by sd(Y).
      ## the simulated outcomes of the treated units, without an effect
      Y.sim <- Y.boot[, seq_len(Ntr), drop = FALSE]
      if (!is.null(norm.para)) {
        Y.boot <- Y.boot / norm.para[1]
      }

      synth.out <- try(
        impute_Y0(
          method     = method,
          predictive = time.component.from,
          Y          = Y.boot,
          X          = X.boot,
          D          = D.boot,
          W          = W.boot,
          W.in.fit   = W.in.fit,
          I          = I.boot,
          II         = II.boot,
          T.on       = T.on[, id.boot],
          T.on.balance = T.on.balance[, id.boot],
          balance.period = balance.period,
          X.extra.FE = X.extra.FE.boot,
          X.Z        = X.Z.boot,
          X.Q        = X.Q.boot,
          X.gamma    = X.gamma.boot,
          X.kappa    = X.kappa.boot,
          Zgamma.id  = Zgamma.id,
          kappaQ.id  = kappaQ.id,
          tuning     = out$r.cv,
          boot       = 1,
          placeboTest = placeboTest,
          placebo.period = placebo.period,
          carryover.period = carryover.period,
          carryoverTest = carryoverTest,
          calendar.enp.seq = target.enp,
          time.on.seq      = time.on,
          time.off.seq     = time.off,
          time.on.seq.W    = time.on.W,
          time.off.seq.W   = time.off.W,
          time.on.seq.group    = group.time.on,
          time.off.seq.group   = group.time.off,
          time.on.balance.seq  = balance.time,
          norm.para    = norm.para,
          tol          = tol,
          max.iteration = max.iteration,
          group.level  = group.level,
          group        = boot.group,
          force        = force,
          hasRevs      = hasRevs,
          loading.bound      = loading.bound,
          gamma.loading      = gamma.loading,
          gamma.loading.grid = gamma.loading.grid
        ),
        silent = TRUE
      )

      if ("try-error" %in% class(synth.out) ||
          !.fect_boot_result_ok(synth.out, length(time.on), TT, keep.sims,
                                length(id.boot))) {
        boot0 <- list(
          att.avg = NA,
          att = NA,
          count = NA,
          beta = NA,
          att.off = NA,
          count.off = NA,
          eff.calendar = NA,
          eff.calendar.fit = NA,
          att.placebo = NA,
          att.avg.unit = NA,
          att.carryover = NA,
          group.att = NA,
          marginal = NA,
          balance.att = NA,
          balance.att.placebo = NA,
          balance.count = NA,
          balance.avg.att = NA,
          balance.time = NA,
          att.avg.W = NA,
          att.on.W = NA,
          count.on.W = NA,
          time.on.W = NA,
          att.placebo.W = NA,
          att.off.W = NA,
          count.off.W = NA,
          time.off.W = NA,
          att.carryover.W = NA,
          group.output = list(),
          eff = if (keep.sims) matrix(NA_real_, TT, N) else NULL,
          D = if (keep.sims) matrix(NA_real_, TT, N) else NULL,
          I = if (keep.sims) matrix(NA_real_, TT, N) else NULL,
          boot.id = NULL
        )
        return(boot0)
      } else {
        synth.out$boot.id <- id.boot
        synth.out$Y.sim <- Y.sim
        if (any(lone.all[, id.boot])) {
          lost <- lone.all[, id.boot] & !is.na(out$eff[, id.boot])
          synth.out$eff[lost] <- NA_real_
          synth.out <- .fect_mark_lost(
            synth.out, lost, D = D.boot, W = W.boot, T.on = T.on[, id.boot],
            T.off = T.off[, id.boot], T.on.carry = T.on.carry[, id.boot],
            T.on.balance = T.on.balance[, id.boot], group = boot.group,
            time.on = time.on, time.off = time.off, carry.time = carry.time,
            balance.time = balance.time, time.on.W = time.on.W,
            time.off.W = time.off.W, group.level = group.level,
            group.time.on = group.time.on, group.time.off = group.time.off,
            placebo.period = if (isTRUE(placeboTest == 1)) placebo.period else NULL,
            carryover.period = if (isTRUE(carryoverTest == 1)) carryover.period else NULL
          )
        }
        return(mark.lone(synth.out))
      }
    }
  } else {
    one.nonpara <- function(num = NULL) {
      ## Y.input is what gets passed to the per-method bootstrap refit.
      ## For case bootstrap and jackknife it is just the original Y.
      Y.input <- Y
      if (is.null(num)) {
        ## case bootstrap (resample units with replacement)
        if (is.null(cl)) {
          if (hasRevs == 0) {
            if (Nco > 0) {
              tick <- .fect_redraw_guard()
              repeat {
                tick()
                fake.co <- .fect_resample(co, Nco)
                fake.tr <- .fect_resample(tr, Ntr)
                boot.id <- c(fake.tr, fake.co)
                if (sum(apply(as.matrix(II[, boot.id]), 1, sum) >= 1) == TT) {
                  break
                }
              }
            } else {
              tick <- .fect_redraw_guard()
              repeat {
                tick()
                boot.id <- .fect_resample(tr, Ntr)
                if (sum(apply(as.matrix(II[, boot.id]), 1, sum) >= 1) == TT) {
                  break
                }
              }
            }
          } else {
            if (Ntr > 0) {
              if (Nco > 0) {
                tick <- .fect_redraw_guard()
                repeat {
                  tick()
                  fake.co <- .fect_resample(co, Nco)
                  fake.tr <- .fect_resample(tr, Ntr)
                  fake.rev <- .fect_resample(rev, Nrev)
                  boot.id <- c(fake.rev, fake.tr, fake.co)
                  if (sum(apply(as.matrix(II[, boot.id]), 1, sum) >= 1) == TT) {
                    break
                  }
                }
              } else {
                tick <- .fect_redraw_guard()
                repeat {
                  tick()
                  fake.tr <- .fect_resample(tr, Ntr)
                  fake.rev <- .fect_resample(rev, Nrev)
                  boot.id <- c(fake.rev, fake.tr)
                  if (sum(apply(as.matrix(II[, boot.id]), 1, sum) >= 1) == TT) {
                    break
                  }
                }
              }
            } else {
              if (Nco > 0) {
                tick <- .fect_redraw_guard()
                repeat {
                  tick()
                  fake.co <- .fect_resample(co, Nco)
                  fake.rev <- .fect_resample(rev, Nrev)
                  boot.id <- c(fake.rev, fake.co)
                  if (sum(apply(as.matrix(II[, boot.id]), 1, sum) >= 1) == TT) {
                    break
                  }
                }
              } else {
                tick <- .fect_redraw_guard()
                repeat {
                  tick()
                  boot.id <- .fect_resample(rev, Nrev)
                  if (sum(apply(as.matrix(II[, boot.id]), 1, sum) >= 1) == TT) {
                    break
                  }
                }
              }
            }
          }
        } else {
          cl.id <- c(apply(cl, 2, mean))
          cl.boot <- .fect_resample(cl.unique, length(cl.unique))
          cl.boot.uni <- unique(cl.boot)
          cl.boot.count <- as.numeric(table(cl.boot))
          boot.id <- c()
          for (kk in 1:length(cl.boot.uni)) {
            boot.id <- c(
              boot.id,
              rep(which(cl.id == cl.boot.uni[kk]), cl.boot.count[kk])
            )
          }
        }

        boot.group <- group[, boot.id]
      } else {
        ## jackknife
        boot.group <- group[, -num]
        boot.id <- 1:N
        boot.id <- boot.id[-num]
      }

      r.boot <- 0
      if (!is.null(out$r.cv) && length(out$r.cv) >= 1 && !is.na(out$r.cv[1])) {
        r.boot <- min(as.numeric(out$r.cv[1]), TT, length(boot.id))
      }

      X.boot <- X[, boot.id, , drop = FALSE]
      D.boot <- D[, boot.id]
      I.boot <- I[, boot.id]
      II.boot <- II[, boot.id]
      ## The cells that have a counterfactual in the fit but not in this
      ## replicate, because it lacks the units with an untreated outcome there.
      ## It does not use these cells, as fect() leaves them out of a fit.
      no.support <- fit.identified[, boot.id, drop = FALSE] &
        !.fect_all_identified(time.levels, has.unit, untreated, boot.id)
      I.boot[no.support] <- 0
      II.boot[no.support] <- 0
      W.boot <- NULL
      if (!is.null(W)) {
        W.boot <- W[, boot.id]
      }

      ## The probit estimator cannot leave a period out: such a refit fails.
      if (
        sum(c(D.boot) == 0) == 0 |
          sum(c(D.boot) == 1) == 0 |
          sum(c(I.boot) == 1) == 0 |
          (binary == TRUE && any(no.support))
      ) {
        boot0 <- list(
          att.avg = NA,
          att = NA,
          count = NA,
          beta = NA,
          att.off = NA,
          count.off = NA,
          eff.calendar = NA,
          eff.calendar.fit = NA,
          att.placebo = NA,
          att.avg.unit = NA,
          att.carryover = NA,
          group.att = list(),
          balance.att = NA,
          balance.att.placebo = NA,
          balance.count = NA,
          balance.avg.att = NA,
          balance.time = NA,
          att.avg.W = NA,
          att.on.W = NA,
          count.on.W = NA,
          time.on.W = NA,
          att.placebo.W = NA,
          att.off.W = NA,
          count.off.W = NA,
          time.off.W = NA,
          att.carryover.W = NA,
          group.out = list(),
          eff = matrix(NA_real_, TT, length(boot.id)),
          D = matrix(NA_real_, TT, length(boot.id)),
          I = matrix(NA_real_, TT, length(boot.id)),
          boot.id = boot.id
        )
        if (dloo) {
          boot0$dloo.pre <- rep(NA_real_, dloo.npre)
          if (dloo.ng > 0)
            boot0$dloo.pre.group <- matrix(NA_real_, dloo.ng, dloo.npre)
        }
        return(boot0)
      } else {
        T.off.boot <- NULL
        if (hasRevs == TRUE) {
          T.off.boot <- T.off[, boot.id]
        }
        placebo.period.boot <- NULL
        if (placeboTest == TRUE) {
          placebo.period.boot <- placebo.period
        }
        carryover.period.boot <- NULL
        if (carryoverTest == TRUE) {
          carryover.period.boot <- carryover.period
        }

        boot <- NULL
        if (method == "gsynth") {
          boot <- try(
            fect_nevertreated(
              Y = Y.input[, boot.id],
              X = X.boot,
              D = D.boot,
              W = W.boot,
              W.in.fit = W.in.fit,
              I = I.boot,
              II = II.boot,
              T.on = T.on[, boot.id],
              T.off = T.off.boot,
              CV = 0,
              T.on.balance = T.on.balance[, boot.id],
              balance.period = balance.period,
              r = r.boot,
              binary = binary,
              QR = QR,
              force = force,
              hasRevs = hasRevs,
              tol = tol,
              max.iteration = max.iteration,
              boot = 1,
              norm.para = norm.para,
              calendar.enp.seq = target.enp,
              time.on.seq = time.on,
              time.off.seq = time.off,
              time.on.seq.W = time.on.W,
              time.off.seq.W = time.off.W,
              placebo.period = placebo.period.boot,
              placeboTest = placeboTest,
              time.on.balance.seq = balance.time,
              carryoverTest = carryoverTest,
              carryover.period = carryover.period.boot,
              group.level = group.level,
              group = boot.group,
              time.on.seq.group = group.time.on,
              time.off.seq.group = group.time.off,
              loading.bound      = loading.bound,
              gamma.loading      = gamma.loading,
              gamma.loading.grid = gamma.loading.grid
            ),
            silent = TRUE
          )
        } else if (method == "ife") {
          boot <- try(
            fect_fe(
              Y = Y.input[, boot.id],
              X = X.boot,
              D = D.boot,
              W = W.boot,
              W.in.fit = W.in.fit,
              I = I.boot,
              II = II.boot,
              cm = cm,
              II.cm = II.cm[, boot.id],
              T.on = T.on[, boot.id],
              T.off = T.off.boot,
              T.on.carry = T.on.carry[, boot.id],
              T.on.balance = T.on.balance[, boot.id],
              balance.period = balance.period,
              r.cv = r.boot,
              binary = binary,
              QR = QR,
              force = force,
              hasRevs = hasRevs,
              tol = tol,
              max.iteration = max.iteration,
              boot = 1,
              norm.para = norm.para,
              calendar.enp.seq = target.enp,
              time.on.seq = time.on,
              time.off.seq = time.off,
              time.on.seq.W = time.on.W,
              time.off.seq.W = time.off.W,
              time.on.carry.seq = carry.time,
              time.on.balance.seq = balance.time,
              placebo.period = placebo.period.boot,
              placeboTest = placeboTest,
              carryoverTest = carryoverTest,
              carryover.period = carryover.period.boot,
              group.level = group.level,
              group = boot.group,
              time.on.seq.group = group.time.on,
              time.off.seq.group = group.time.off
            ),
            silent = TRUE
          )
        } else if (method == "mc") {
          boot <- try(
            fect_mc(
              Y = Y.input[, boot.id],
              X = X.boot,
              D = D[, boot.id],
              W = W.boot,
              W.in.fit = W.in.fit,
              I = I.boot,
              II = II.boot,
              T.on = T.on[, boot.id],
              T.off = T.off.boot,
              T.on.carry = T.on.carry[, boot.id],
              T.on.balance = T.on.balance[, boot.id],
              balance.period = balance.period,
              lambda.cv = out$lambda.cv,
              force = force,
              hasF = out$validF,
              hasRevs = hasRevs,
              tol = tol,
              max.iteration = max.iteration,
              boot = 1,
              norm.para = norm.para,
              calendar.enp.seq = target.enp,
              time.on.seq = time.on,
              time.off.seq = time.off,
              time.on.seq.W = time.on.W,
              time.off.seq.W = time.off.W,
              time.on.carry.seq = carry.time,
              time.on.balance.seq = balance.time,
              placebo.period = placebo.period.boot,
              placeboTest = placeboTest,
              carryoverTest = carryoverTest,
              carryover.period = carryover.period.boot,
              group.level = group.level,
              group = boot.group,
              time.on.seq.group = group.time.on,
              time.off.seq.group = group.time.off
            ),
            silent = TRUE
          )
        } else if (method == "cfe" && identical(time.component.from, "nevertreated")) {
          ## cfe + never-treated: the same estimator as the point fit (and as
          ## the parametric refits, impute_Y0() branch 3). Before 2.4.7 these
          ## replicates went to fect_cfe(), the not-yet-treated model.
          boot <- try(
            fect_nevertreated(
              Y = Y.input[, boot.id],
              X = X.boot,
              D = D.boot,
              W = W.boot,
              W.in.fit = W.in.fit,
              I = I.boot,
              II = II.boot,
              T.on = T.on[, boot.id],
              T.off = T.off.boot,
              CV = 0,
              T.on.balance = T.on.balance[, boot.id],
              balance.period = balance.period,
              r = r.boot,
              binary = binary,
              QR = QR,
              force = force,
              hasRevs = hasRevs,
              tol = tol,
              max.iteration = max.iteration,
              boot = 1,
              norm.para = norm.para,
              calendar.enp.seq = target.enp,
              time.on.seq = time.on,
              time.off.seq = time.off,
              time.on.seq.W = time.on.W,
              time.off.seq.W = time.off.W,
              placebo.period = placebo.period.boot,
              placeboTest = placeboTest,
              time.on.balance.seq = balance.time,
              carryoverTest = carryoverTest,
              carryover.period = carryover.period.boot,
              group.level = group.level,
              group = boot.group,
              time.on.seq.group = group.time.on,
              time.off.seq.group = group.time.off,
              method = "cfe",
              X.extra.FE = X.extra.FE[, boot.id, , drop = FALSE],
              X.Z = X.Z[, boot.id, , drop = FALSE],
              X.Q = X.Q[, boot.id, , drop = FALSE],
              X.gamma = X.gamma[, boot.id, , drop = FALSE],
              X.kappa = X.kappa[, boot.id, , drop = FALSE],
              Zgamma.id = Zgamma.id,
              kappaQ.id = kappaQ.id
            ),
            silent = TRUE
          )
        } else if (method == "cfe") {
          X.extra.FE.boot <- X.extra.FE[, boot.id, , drop = FALSE]
          X.Z.boot <- X.Z[, boot.id, , drop = FALSE]
          X.Q.boot <- X.Q[, boot.id, , drop = FALSE]
          X.gamma.boot <- X.gamma[, boot.id, , drop = FALSE]
          X.kappa.boot <- X.kappa[, boot.id, , drop = FALSE]
          boot <- try(
            fect_cfe(
              Y = Y.input[, boot.id],
              X = X.boot,
              D = D.boot,
              W = W.boot,
              W.in.fit = W.in.fit,
              X.extra.FE = X.extra.FE.boot,
              X.Z = X.Z.boot,
              X.Q = X.Q.boot,
              X.gamma = X.gamma.boot,
              X.kappa = X.kappa.boot,
              Zgamma.id = Zgamma.id,
              kappaQ.id = kappaQ.id,
              I = I.boot,
              II = II.boot,
              T.on = T.on[, boot.id],
              T.off = T.off.boot,
              T.on.carry = T.on.carry[, boot.id],
              T.on.balance = T.on.balance[, boot.id],
              balance.period = balance.period,
              r.cv = r.boot,
              binary = binary,
              QR = QR,
              force = force,
              hasRevs = hasRevs,
              tol = tol,
              max.iteration = max.iteration,
              boot = 1,
              norm.para = norm.para,
              placebo.period = placebo.period.boot,
              placeboTest = placeboTest,
              carryover.period = carryover.period.boot,
              carryoverTest = carryoverTest,
              group.level = group.level,
              group = boot.group,
              time.on.seq.group = group.time.on,
              time.off.seq.group = group.time.off,
              time.on.seq = time.on,
              time.off.seq = time.off,
              ## without these a refit reported only the event times it has
              time.on.seq.W = time.on.W,
              time.off.seq.W = time.off.W,
              time.on.carry.seq = carry.time,
              time.on.balance.seq = balance.time
            ),
            silent = TRUE
          )
        }

        if (is.null(boot)) {
          stop(paste0("Unsupported bootstrap method: ", method))
        }
        if ("try-error" %in% class(boot) ||
            !.fect_boot_result_ok(boot, length(time.on), TT, keep.sims,
                                  length(boot.id))) {
          boot0 <- list(
            att.avg = NA,
            att = NA,
            count = NA,
            beta = NA,
            att.off = NA,
            count.off = NA,
            eff.calendar = NA,
            eff.calendar.fit = NA,
            att.placebo = NA,
            att.avg.unit = NA,
            att.carryover = NA,
            group.att = NA,
            marginal = NA,
            carry.att = NA,
            group.output = list(),
            balance.att = NA,
            balance.att.placebo = NA,
            balance.count = NA,
            balance.avg.att = NA,
            balance.time = NA,
            att.avg.W = NA,
            att.on.W = NA,
            count.on.W = NA,
            time.on.W = NA,
            att.placebo.W = NA,
            att.off.W = NA,
            count.off.W = NA,
            time.off.W = NA,
            att.carryover.W = NA,
            eff = matrix(NA_real_, TT, length(boot.id)),
            D = matrix(NA_real_, TT, length(boot.id)),
            I = matrix(NA_real_, TT, length(boot.id)),
            boot.id = boot.id
          )
          if (dloo) {
            boot0$dloo.pre <- rep(NA_real_, dloo.npre)
            if (dloo.ng > 0)
              boot0$dloo.pre.group <- matrix(NA_real_, dloo.ng, dloo.npre)
          }
          return(boot0)
        } else {
          boot$boot.id <- boot.id
          if (any(no.support) || any(lone.all[, boot.id])) {
            ## the stored indicator keeps the lost cells: they have an outcome,
            ## but no effect in this refit. Besides the cells of the lost
            ## periods, these are the cells of a treated unit whose only
            ## outcomes before treatment were in them (never-treated estimators).
            ## A cell without an effect in the fit itself is in no average.
            boot$I <- I[, boot.id]
            lost <- boot$I == 1 & !is.na(out$eff[, boot.id]) &
              (lone.all[, boot.id] | no.support | is.na(boot$eff))
            ## where one untreated unit is left the refit has a counterfactual
            boot$lost.cells <- lost & (no.support | is.na(boot$eff))
            boot$eff[lost] <- NA_real_
            boot <- .fect_mark_lost(
              boot, lost, D = D.boot, W = W.boot, T.on = T.on[, boot.id],
              T.off = T.off.boot, T.on.carry = T.on.carry[, boot.id],
              T.on.balance = T.on.balance[, boot.id], group = boot.group,
              time.on = time.on, time.off = time.off, carry.time = carry.time,
              balance.time = balance.time, time.on.W = time.on.W,
              time.off.W = time.off.W, group.level = group.level,
              group.time.on = group.time.on, group.time.off = group.time.off,
              placebo.period = placebo.period.boot,
              carryover.period = carryover.period.boot
            )
          }
          ## dloo overlay on THIS replicate's resampled panel (no refit, no
          ## retained panels): apply the same linear overlay fect_boot's caller
          ## uses for the point estimate. Keeps only the small pre-trend draw.
          if (dloo) {
            ## dloo.beta = "common": this replicate's eff nets out its own
            ## beta. "cohort": the overlay re-estimates beta on this
            ## replicate's pre-treatment pools, from its Y and X
            dloo.cov <- p > 0 && identical(dloo.beta, "cohort")
            dd <- .dloo_boot_draw(
              eff = boot$eff, D = D.boot, I = I.boot,
              rawtime = dloo.rawtime.use, group.map = dloo.group.map,
              G = if (dloo.ng > 0) boot.group else NULL,
              controls = dloo.controls, correct = dloo.adjust,
              pre.term = dloo.pre.term, need = dloo.tested,
              period.pos = period.pos, T.on = T.on[, boot.id, drop = FALSE],
              Y = if (dloo.cov) Y.input[, boot.id, drop = FALSE] else NULL,
              X = if (dloo.cov) X.boot else NULL,
              scale = if (is.null(norm.para)) 1 else norm.para[1],
              W = W.boot, W.in.fit = W.in.fit, W.in.agg = W.in.agg)
            boot$dloo.pre <- dd$att
            if (dloo.ng > 0) boot$dloo.pre.group <- dd$group_att
          }
          return(mark.lone(boot))
        }
      }
    }
  }

  ## jack.seq <- sample(1:N, N, replace = FALSE)
  boot.seq <- NULL
  if (vartype == "jackknife") {
    ## nboots <- min(N, nboots)
    ## boot.seq <- jack.seq[1:nboots]
    boot.seq <- 1:N
  }

  ## computing
  ## Trim mark.lone() too: one.nonpara() calls it, and its environment would
  ## otherwise send this whole frame to every worker.
  mark.lone <- if (any(lone.fit)) trim_closure_env(mark.lone) else identity
  one.nonpara <- trim_closure_env(one.nonpara)
  make_boot_na <- function() {
    list(
      att.avg = NA,
      att = rep(NA_real_, length(time.on)),
      count = rep(NA_real_, length(time.on)),
      beta = if (p > 0) rep(NA_real_, p) else NA,
      att.off = if (hasRevs == 1) rep(NA_real_, length(time.off)) else NA,
      count.off = if (hasRevs == 1) rep(NA_real_, length(time.off)) else NA,
      eff.calendar = rep(NA_real_, TT),
      eff.calendar.fit = rep(NA_real_, TT),
      att.placebo = NA,
      att.avg.unit = NA,
      att.carryover = NA,
      group.att = NA,
      marginal = NA,
      carry.att = if (!is.null(T.on.carry)) rep(NA_real_, length(carry.att)) else NA,
      group.output = list(),
      balance.att = if (!is.null(balance.period)) rep(NA_real_, length(balance.att)) else NA,
      balance.att.placebo = NA,
      balance.count = if (!is.null(balance.period)) rep(NA_real_, length(balance.att)) else NA,
      balance.avg.att = NA,
      balance.time = if (!is.null(balance.period)) balance.time else NA,
      att.avg.W = NA,
      att.on.W = if (!is.null(W)) rep(NA_real_, length(time.on.W)) else NA,
      count.on.W = if (!is.null(W)) rep(NA_real_, length(time.on.W)) else NA,
      time.on.W = if (!is.null(W)) time.on.W else NA,
      att.placebo.W = NA,
      att.off.W = if (!is.null(W) && hasRevs == 1) rep(NA_real_, length(time.off.W)) else NA,
      count.off.W = if (!is.null(W) && hasRevs == 1) rep(NA_real_, length(time.off.W)) else NA,
      time.off.W = if (!is.null(W) && hasRevs == 1) time.off.W else NA,
      att.carryover.W = NA,
      eff = if (keep.sims) matrix(NA_real_, TT, N) else NULL,
      D = if (keep.sims) matrix(NA_real_, TT, N) else NULL,
      I = if (keep.sims) matrix(NA_real_, TT, N) else NULL,
      boot.id = NULL,
      dloo.pre = if (dloo) rep(NA_real_, dloo.npre) else NULL,
      dloo.pre.group = if (dloo && dloo.ng > 0)
          matrix(NA_real_, dloo.ng, dloo.npre) else NULL
    )
  }
  if (do_parallel_boot) {
    old_rng_misuse <- getOption("doFuture.rng.onMisuse")
    options(doFuture.rng.onMisuse = "ignore")
    on.exit(options(doFuture.rng.onMisuse = old_rng_misuse), add = TRUE)

    ## v2.4.3: bump future.globals.maxSize locally to 2 GiB for the
    ## parallel block. Belt-and-braces guard for very large panels
    ## (high N*T, large factor rank, dense covariates) whose per-worker
    ## export can exceed the 500 MiB default even after the trim below.
    ## Honour any larger user-set cap via max().
    old_future_max <- getOption("future.globals.maxSize", 500 * 1024^2)
    options(future.globals.maxSize = max(old_future_max, 2 * 1024^3))
    on.exit(options(future.globals.maxSize = old_future_max), add = TRUE)

    quiet_nonpara <- function(j) {
      suppressMessages(suppressWarnings(one.nonpara(boot.seq[j])))
    }
    ## v2.4.3: trim the wrapper's closure env so foreach/future export
    ## ships only `one.nonpara` (already trimmed at L1600) and `boot.seq`,
    ## NOT the full fect_boot() frame (Y, D, X, W, out, ...). Prevents the
    ## quiet_nonpara=728MiB blowup reported on IFE + nboots=1000.
    quiet_nonpara <- trim_closure_env(quiet_nonpara)

    ## One random-number stream per replicate, fixed before the loop. With a
    ## seed, doRNG would draw these same streams itself; drawing them here lets
    ## the retries below repeat a lost replicate with its own stream, so a lost
    ## worker does not change the result.
    seeded <- identical(foreach::getDoParName(), "doRNG")
    streams <- if (seeded) RNGseq(nboots, simplify = FALSE) else NULL

    ## Set when a retry has replaced the registered backend.
    backend.lost <- FALSE

    run_seq_retry <- function(idx) {
      backend.lost <<- TRUE
      foreach::registerDoSEQ()
      if (seeded) registerDoRNG()
      suppressWarnings(foreach(
        j = idx,
        .inorder = TRUE,
        .errorhandling = "pass",
        .options.RNG = streams[idx]
      ) %dopar% {
        quiet_nonpara(j)
      })
    }

    run_dopar_retry <- function(idx, workers) {
      backend.lost <<- TRUE
      ## Build the PSOCK cluster via the package helper, which bakes
      ## .libPaths() into worker startup (rscript_libs) — eliminating
      ## the post-construction `clusterCall(.libPaths)` race that
      ## occasionally killed a worker before iter 1 in mixed CV+boot
      ## test runs (E.6 in test-cv-parallel.R). Retry-with-backoff on
      ## socket-init failure; shrink workers between attempts.
      cl <- NULL
      init_err <- NULL
      try_workers <- max(1L, as.integer(workers))
      for (attempt in seq_len(3L)) {
        cl <- tryCatch(
          .fect_make_future_cluster(try_workers),
          error = function(e) {
            init_err <<- e
            NULL
          }
        )
        if (!is.null(cl)) break
        Sys.sleep(0.5 * attempt)
        try_workers <- max(1L, try_workers - 1L)
      }
      if (is.null(cl)) {
        stop("PSOCK cluster initialization failed: ",
             conditionMessage(init_err))
      }
      on.exit({
        try(parallel::stopCluster(cl), silent = TRUE)
      }, add = TRUE)
      doParallel::registerDoParallel(cl)
      if (seeded) registerDoRNG()
      suppressWarnings(foreach(
        j = idx,
        .inorder = TRUE,
        .options.RNG = streams[idx],
        .errorhandling = "pass",
        .export = c(
          ## Not found otherwise: foreach looks only in this function's frame,
          ## and every replicate of the retry failed.
          "quiet_nonpara",
          "fect_fe",
          "fect_mc",
          "fect_cfe",
          "get_term",
          "fect_nevertreated",
          "initialFit",
          ".reconstruct_gamma_fit",
          ".reconstruct_kappa_fit",
          ".extract_and_apply_typeB_fe"
        ),
        .packages = c("fect", "mvtnorm")
      ) %dopar%
        {
          return(quiet_nonpara(j))
        })
    }

    boot.out <- tryCatch(
      {
        suppressWarnings(foreach(
          j = 1:nboots,
          .inorder = FALSE,
          .errorhandling = "pass",
          .export = c(
            "fect_fe",
            "fect_mc",
            "fect_cfe",
            "get_term",
            "fect_nevertreated",
            "initialFit",
            ".reconstruct_gamma_fit",
            ".reconstruct_kappa_fit",
            ".extract_and_apply_typeB_fe"
          ),
          .packages = c("fect", "mvtnorm"),
          .options.RNG = streams,
          .options.future = list(seed = TRUE)
        ) %dopar%
          {
            return(quiet_nonpara(j))
          })
      },
      error = function(e) {
        if (!requireNamespace("doParallel", quietly = TRUE)) {
          stop(e)
        }
        warning(
          paste0(
            "Future backend failed (",
            conditionMessage(e),
            "). Retrying with doParallel backend."
          )
        )
        workers <- cores
        if (is.null(workers) || !is.numeric(workers) || length(workers) != 1 || is.na(workers)) {
          raw_cores <- parallelly::availableCores(omit = 2L)
          workers <- max(1L, min(raw_cores, 8L))
        }
        workers <- max(1L, as.integer(workers))
        ## If doParallel ALSO can't bring up a cluster (cluster-init
        ## storm after CV plan teardown, etc.), degrade to sequential
        ## rather than letting fect() die. Bootstrap completes with
        ## reduced throughput; downstream aggregation is unaffected.
        tryCatch(
          run_dopar_retry(1:nboots, workers),
          error = function(e2) {
            warning(
              paste0(
                "doParallel backend also failed (",
                conditionMessage(e2),
                "). Falling back to sequential bootstrap."
              )
            )
            run_seq_retry(seq_len(nboots))
          }
        )
      }
    )

    failed.idx <- which(vapply(boot.out, inherits, logical(1), "error"))
    if (length(failed.idx) > 0 && requireNamespace("doParallel", quietly = TRUE)) {
      warning(
        paste0(
          "Retrying ",
          length(failed.idx),
          " failed bootstrap iterations with doParallel backend."
        )
      )
      retry.workers <- cores
      if (is.null(retry.workers) || !is.numeric(retry.workers) || length(retry.workers) != 1 || is.na(retry.workers)) {
        raw_cores <- parallelly::availableCores(omit = 2L)
        retry.workers <- max(1L, min(raw_cores, 8L))
      }
      retry.workers <- max(1L, min(as.integer(retry.workers), length(failed.idx)))

      # Retry with decreasing worker counts to avoid socket fragility in some IDE sessions.
      worker.plan <- unique(c(
        retry.workers,
        max(1L, retry.workers %/% 2L),
        2L,
        1L
      ))
      pending <- failed.idx
      for (w in worker.plan) {
        if (length(pending) == 0) {
          break
        }
        w.use <- max(1L, min(w, length(pending)))
        retry.out <- tryCatch(
          run_dopar_retry(pending, w.use),
          error = function(e) {
            warning(
              paste0(
                "doParallel retry failed with ",
                w.use,
                " worker(s): ",
                conditionMessage(e)
              )
            )
            vector("list", length(pending))
          }
        )
        for (k in seq_along(pending)) {
          if (!is.null(retry.out[[k]]) && !inherits(retry.out[[k]], "error")) {
            boot.out[[pending[k]]] <- retry.out[[k]]
          }
        }
        pending <- pending[vapply(boot.out[pending], inherits, logical(1), "error")]
      }

      # Last resort: fill any remaining failures directly to preserve finite SE.
      if (length(pending) > 0) {
        warning(
          paste0(
            "Final local retry for ",
            length(pending),
            " iteration(s) after parallel socket errors."
          )
        )
        boot.out[pending] <- run_seq_retry(pending)
      }
    }

    ## The retries registered their own, now stopped, workers. Start fresh ones
    ## for the next bootstrap: `loo = TRUE` calls this function once per
    ## pre-treatment period, and every later call would fail over as well.
    if (backend.lost) {
      tryCatch(
        suppressWarnings(suppressPackageStartupMessages({
          future::plan(future::cluster,
                       workers = .fect_make_future_cluster(cores))
          doFuture::registerDoFuture()
        })),
        error = function(e) foreach::registerDoSEQ()
      )
      if (seeded) registerDoRNG()
    }
  } else {
    boot.out <- vector("list", nboots)
    for (j in 1:nboots) {
      boot.out[[j]] <- one.nonpara(boot.seq[j])
    }
  }

  ## Collect the replicates into the per-replicate slots; the serial and
  ## parallel paths share this loop. Every slot is written by index, so a
  ## replicate can be written twice: when a result cannot be stored (an odd
  ## shape from a degenerate resample) the replicate is recorded as failed,
  ## as a failed parallel worker is, so that boot.rm drops it and the count
  ## message below reports it. keep.sims arrays go through .fect_store_slice(),
  ## which pads narrower replicates (cluster bootstrap) with NA columns.
  boot.niter <- rep(NA_real_, nboots) # K4: rounds each refit ran (NA = not returned)
  ## refits without some averages (.fect_mark_lost()): they have not failed
  boot.lost <- logical(nboots)
  ## parametric bootstrap: the simulated outcomes of the treated units, the
  ## first columns of each replicate; estimand() needs them for ratios and logs
  Y.boot.tr <- NULL
  for (j in 1:nboots) {
    if (inherits(boot.out[[j]], "error")) {
      warning(
        paste0("Bootstrap iteration ", j, " failed in parallel worker: ", conditionMessage(boot.out[[j]]))
      )
      boot.out[[j]] <- make_boot_na()
    }
    for (attempt in 1:2) {
      boot <- boot.out[[j]]
      stored <- tryCatch(
        {
          att.avg.boot[, j] <- boot$att.avg
          boot.lost[j] <- isTRUE(boot$lost)
          att.avg.unit.boot[, j] <- boot$att.avg.unit
          att.boot[, j] <- boot$att
          att.count.boot[, j] <- boot$count
          if (dloo) {
            pre.att.boot[, j] <- boot$dloo.pre
            if (dloo.ng > 0)
              pre.att.group.boot[, , j] <- boot$dloo.pre.group
          }
          if (keep.sims) {
            colnames(boot$eff) <- boot$boot.id
            if (NCOL(boot$D) != NCOL(boot$eff) || NCOL(boot$I) != NCOL(boot$eff)) {
              stop("replicate eff, D and I differ in width.", call. = FALSE)
            }
            eff.boot <- .fect_store_slice(eff.boot, boot$eff, j)
            D.boot <- .fect_store_slice(D.boot, boot$D, j)
            I.boot <- .fect_store_slice(I.boot, boot$I, j)
            if (!is.null(boot$Y.sim)) {
              if (is.null(Y.boot.tr)) {
                Y.boot.tr <- array(NA_real_, dim = c(dim(boot$Y.sim), nboots))
              }
              Y.boot.tr[, , j] <- boot$Y.sim
            }
            ## original unit positions of the replicate's columns: the drawn
            ## units (case bootstrap, jackknife) or treated units then drawn
            ## controls (parametric); 1:N for refits on the full panel
            colnames.boot[j] <- list(if (is.null(boot$boot.id)) 1:N else boot$boot.id)
          }
          calendar.eff.boot[, j] <- boot$eff.calendar
          calendar.eff.fit.boot[, j] <- boot$eff.calendar.fit
          if (p > 0) {
            beta.boot[, j] <- boot$beta
            if (binary == TRUE) {
              marginal.boot[, j] <- boot$marginal
            }
          }
          if (hasRevs == 1) {
            att.off.boot[, j] <- boot$att.off
            att.off.count.boot[, j] <- boot$count.off
            if (keep.sims) {
              eff.off.boot[j] <- list(boot$eff.off)
            }
          }
          if (!is.null(T.on.carry)) {
            carry.att.boot[, j] <- boot[[if (all(is.na(boot$carry.att))) "carry.att" else carry.name]]
          }
          if (!is.null(balance.period)) {
            balance.att.boot[, j] <- boot$balance.att
            balance.count.boot[, j] <- boot$balance.count
            balance.avg.att.boot[, j] <- boot$balance.avg.att
            if (!is.null(placebo.period) & placeboTest == TRUE) {
              balance.att.placebo.boot[, j] <- boot$balance.att.placebo
            }
          }
          if (!is.null(W)) {
            att.avg.W.boot[, j] <- boot$att.avg.W
            att.on.W.boot[, j] <- boot$att.on.W
            att.on.count.W.boot[, j] <- boot$count.on.W
            if (!is.null(placebo.period) & placeboTest == TRUE) {
              att.placebo.W.boot[, j] <- boot$att.placebo.W
            }
            if (hasRevs == 1) {
              att.off.W.boot[, j] <- boot$att.off.W
              att.off.count.W.boot[, j] <- boot$count.off.W
              if (!is.null(carryover.period) & carryoverTest == TRUE) {
                att.carryover.W.boot[, j] <- boot$att.carryover.W
              }
            }
          }
          if (!is.null(placebo.period) & placeboTest == TRUE) {
            att.placebo.boot[, j] <- boot$att.placebo
          }
          if (!is.null(carryover.period) & carryoverTest == TRUE) {
            att.carryover.boot[, j] <- boot$att.carryover
          }
          if (!is.null(group)) {
            group.att.boot[, j] <- boot$group.att
            for (sub.name in group.output.name) {
              if (is.null(boot$group.output[[sub.name]]$att.on)) {
                group.atts.boot[[sub.name]][, j] <- NA
              } else {
                group.atts.boot[[sub.name]][, j] <- boot$group.output[[
                  sub.name
                ]]$att.on
              }
              if (hasRevs == 1) {
                if (is.null(boot$group.output[[sub.name]]$att.off)) {
                  group.atts.off.boot[[sub.name]][, j] <- NA
                } else {
                  group.atts.off.boot[[sub.name]][, j] <- boot$group.output[[
                    sub.name
                  ]]$att.off
                }
              }
              if (placeboTest) {
                if (is.null(boot$group.output[[sub.name]]$att.placebo)) {
                  group.att.placebo.boot[[sub.name]][, j] <- NA
                } else {
                  group.att.placebo.boot[[sub.name]][, j] <- boot$group.output[[
                    sub.name
                  ]]$att.placebo
                }
              }
              if (carryoverTest) {
                if (is.null(boot$group.output[[sub.name]]$att.carryover)) {
                  group.att.carryover.boot[[sub.name]][, j] <- NA
                } else {
                  group.att.carryover.boot[[sub.name]][, j] <- boot$group.output[[
                    sub.name
                  ]]$att.carryover
                }
              }
            }
          }
          TRUE
        },
        error = function(e) {
          ## make_boot_na() always fits the slots; a failure there is a bug
          if (attempt == 2L) stop(e)
          FALSE
        }
      )
      if (stored) break
      boot.out[[j]] <- make_boot_na()
    }
    ## K4: read only; exact name match, no change to the stored draw
    nit.j <- boot.out[[j]][["niter"]]
    if (is.numeric(nit.j) && length(nit.j) == 1L && is.finite(nit.j)) {
      boot.niter[j] <- as.numeric(nit.j)
    }
  }
  ## end of bootstrapping
  ## remove failure bootstrap
  ## alternative condition? max(apply(is.na(att.boot),2,sum)) == dim(att.boot)[1]
  att.boot.original <- att.boot
  n.fail <- 0L
  boot.rm <- which(is.na(c(att.avg.boot)) & !boot.lost)
  if (length(boot.rm) > 0) {
    n.fail <- length(boot.rm)
    boot.niter <- boot.niter[-boot.rm]
    att.avg.boot <- att.avg.boot[, -boot.rm, drop = FALSE]
    att.avg.unit.boot <- att.avg.unit.boot[, -boot.rm, drop = FALSE]
    att.boot <- att.boot[, -boot.rm, drop = FALSE]
    att.count.boot <- att.count.boot[, -boot.rm, drop = FALSE]
    if (dloo) {
      pre.att.boot <- matrix(pre.att.boot[, -boot.rm], nrow = dloo.npre)
      if (dloo.ng > 0)
        pre.att.group.boot <- pre.att.group.boot[, , -boot.rm, drop = FALSE]
    }
    calendar.eff.boot <- calendar.eff.boot[, -boot.rm, drop = FALSE]
    calendar.eff.fit.boot <- calendar.eff.fit.boot[, -boot.rm, drop = FALSE]
    if (p > 0) {
      beta.boot <- beta.boot[, -boot.rm, drop = FALSE]
    }
    if (hasRevs == 1) {
      att.off.boot <- att.off.boot[, -boot.rm, drop = FALSE]
      att.off.count.boot <- att.off.count.boot[, -boot.rm, drop = FALSE]
    }
    if (!is.null(T.on.carry)) {
      carry.att.boot <- carry.att.boot[, -boot.rm, drop = FALSE]
    }
    if (!is.null(balance.period)) {
      balance.att.boot <- balance.att.boot[, -boot.rm, drop = FALSE]
      balance.count.boot <- balance.count.boot[, -boot.rm, drop = FALSE]
      balance.avg.att.boot <- balance.avg.att.boot[, -boot.rm, drop = FALSE]
      if (!is.null(placebo.period) & placeboTest == TRUE) {
        balance.att.placebo.boot <- balance.att.placebo.boot[, -boot.rm, drop = FALSE]
      }
    }
    if (!is.null(W)) {
      att.avg.W.boot <- att.avg.W.boot[, -boot.rm, drop = FALSE]
      att.on.W.boot <- att.on.W.boot[, -boot.rm, drop = FALSE]
      att.on.count.W.boot <- att.on.count.W.boot[, -boot.rm, drop = FALSE]
      if (!is.null(placebo.period) & placeboTest == TRUE) {
        att.placebo.W.boot <- att.placebo.W.boot[, -boot.rm, drop = FALSE]
      }
      if (hasRevs == 1) {
        att.off.W.boot <- att.off.W.boot[, -boot.rm, drop = FALSE]
        att.off.count.W.boot <- att.off.count.W.boot[, -boot.rm, drop = FALSE]
        if (!is.null(carryover.period) & carryoverTest == TRUE) {
          att.carryover.W.boot <- att.carryover.W.boot[, -boot.rm, drop = FALSE]
        }
      }
    }
    if (!is.null(placebo.period) & placeboTest == TRUE) {
      att.placebo.boot <- att.placebo.boot[, -boot.rm, drop = FALSE]
    }
    if (!is.null(carryover.period) & carryoverTest == TRUE) {
      att.carryover.boot <- att.carryover.boot[, -boot.rm, drop = FALSE]
    }
    if (!is.null(group)) {
      group.att.boot <- group.att.boot[, -boot.rm, drop = FALSE]

      for (sub.name in group.output.name) {
        group.atts.boot[[sub.name]] <- group.atts.boot[[sub.name]][, -boot.rm, drop = FALSE]
        if (hasRevs == 1) {
          group.atts.off.boot[[sub.name]] <- group.atts.off.boot[[
            sub.name
          ]][, -boot.rm, drop = FALSE]
        }
        if (placeboTest) {
          group.att.placebo.boot[[
            sub.name
          ]] <- group.att.placebo.boot[[sub.name]][, -boot.rm, drop = FALSE]
        }
        if (carryoverTest) {
          group.att.carryover.boot[[
            sub.name
          ]] <- group.att.carryover.boot[[sub.name]][, -boot.rm, drop = FALSE]
        }
      }
    }
    if (keep.sims) {
      eff.boot <- eff.boot[, , -boot.rm, drop = FALSE]
      if (!is.null(Y.boot.tr)) Y.boot.tr <- Y.boot.tr[, , -boot.rm, drop = FALSE]
      D.boot <- D.boot[, , -boot.rm, drop = FALSE]
      I.boot <- I.boot[, , -boot.rm, drop = FALSE]
      colnames.boot <- colnames.boot[-boot.rm]
    }
  }
  ## Say how many replicates failed (failed refits, degenerate resamples)
  ## instead of dropping them silently.
  if (n.fail > 0L) {
    rep.kind <- if (vartype == "jackknife") "jackknife" else "bootstrap"
    n.kept <- nboots - n.fail
    if (n.kept >= 2L) {
      message(sprintf(
        "%d of %d %s replicates failed and were dropped; uncertainty estimates use the remaining %d.",
        n.fail, nboots, rep.kind, n.kept
      ))
    } else {
      warning(sprintf(
        "Only %d of %d %s replicates succeeded; standard errors and confidence intervals are not available (NA).",
        n.kept, nboots, rep.kind
      ), call. = FALSE)
    }
  }
  if (dis) {
    message(dim(att.boot)[2], " runs\n", sep = "")
  }
  if (vartype != "parametric") {
    ## Calculation of average outcomes
    # --- Input Checks ---
    if (!exists("boot.out")) {
      stop("List 'boot.out' required for non-parametric vartype.")
    }
    if (exists("boot.out") && !is.list(boot.out)) {
      stop("'boot.out' must be a list.")
    }
    if (!exists("T.on") || !exists("N")) {
      stop("'T.on' and 'N' must be defined.")
    }
    T_val <- tryCatch(
      if (is.matrix(T.on) || is.data.frame(T.on)) nrow(T.on) else length(T.on),
      error = function(e) 0
    )
    if (!is.numeric(T_val) || T_val < 0) {
      stop("'T.on' does not yield a valid number of time periods.")
    }
    if (!is.numeric(N) || N < 0) {
      stop("'N' must be a non-negative numeric value.")
    }
    if (!exists("D")) {
      stop("Reference treatment matrix 'D' must be defined.")
    }
    if (!is.matrix(D) && !is.data.frame(D)) {
      stop("'D' must be a matrix or data frame.")
    }
    if (!is.numeric(D)) {
      warning("Coercing reference matrix D to numeric.")
      mode(D) <- "numeric"
    }
    if (nrow(D) != T_val || (N > 0 && ncol(D) != N)) {
      stop("Dimensions of 'D' do not match T.on and N.")
    }
    # vartype check is general, but this whole block is for vartype != "parametric"
    if (!is.character(vartype) || length(vartype) != 1) {
      stop("'vartype' must be a single string.")
    }
    valid_vartypes <- c("bootstrap", "jackknife") # Only non-parametric types are valid here
    if (!(vartype %in% valid_vartypes)) {
      stop(paste(
        "'vartype' must be one of:",
        paste(valid_vartypes, collapse = ", ")
      ))
    }

    # --- Preliminaries ---
    D0 <- D # Use the provided reference matrix D as D0
    n_replicates <- if (exists("boot.out")) length(boot.out) else 0 # Simplified as boot.out must exist here

    if (n_replicates == 0 && N > 0) {
      stop("'boot.out' is empty for non-parametric vartype.")
    } # Note: Original code had warning, changed to stop to match other similar critical checks. If this should be a warning, it can be reverted. The prompt implies only specific changes. Let's assume this was an oversight and keep it as stop for consistency or revert if original intent was warning. Given "Do not make any other changes", I will revert this to warning if it was originally a warning. The provided code has: `if (n_replicates == 0 && N > 0) { stop("'boot.out' is empty for non-parametric vartype.") }` - so this is correct.

    if (vartype == "jackknife" && N <= 1) {
      warning("Jackknife requires N > 1 units. Returning empty Y.avg.")
      if (!exists("out")) {
        out <- list()
      }
      out$Y.avg <- data.frame(
        period = numeric(0),
        treated = numeric(0),
        counterfactual = numeric(0),
        lower.tr = numeric(0),
        upper.tr = numeric(0),
        lower90.tr = numeric(0),
        upper90.tr = numeric(0),
        lower.ct = numeric(0),
        upper.ct = numeric(0),
        lower90.ct = numeric(0),
        upper90.ct = numeric(0)
      )
      return(invisible(NULL))
    }
    if (T_val == 0 || N == 0) {
      warning(paste(
        "Input data has zero ",
        if (T_val == 0) "time periods" else "units",
        ". Returning empty Y.avg.",
        sep = ""
      ))
      if (!exists("out")) {
        out <- list()
      }
      out$Y.avg <- data.frame(
        period = numeric(0),
        treated = numeric(0),
        counterfactual = numeric(0),
        lower.tr = numeric(0),
        upper.tr = numeric(0),
        lower90.tr = numeric(0),
        upper90.tr = numeric(0),
        lower.ct = numeric(0),
        upper.ct = numeric(0),
        lower90.ct = numeric(0),
        upper90.ct = numeric(0)
      )
      return(invisible(NULL)) # Directly return for non-parametric case
    }

    # --- Helper Functions ---
    calculate_first_treatment <- function(D_mat, N_val) {
      if (N_val == 0) {
        return(integer(0))
      }
      if (!is.matrix(D_mat)) {
        D_mat <- as.matrix(D_mat)
      }
      if (!is.numeric(D_mat)) {
        mode(D_mat) <- "numeric"
      }
      # Vectorized: first index per column where D >= 1 (ignoring NAs),
      # identical to apply(D_mat, 2, find_first, min_val = 1)
      Tn <- nrow(D_mat)
      if (is.null(Tn) || Tn == 0L) {
        return(rep(NA_integer_, ncol(D_mat)))
      }
      cond <- !is.na(D_mat) & D_mat >= 1
      has_true <- colSums(cond) > 0L
      if (!any(has_true)) {
        return(rep(NA_integer_, ncol(D_mat)))
      }
      score_mat <- matrix(Tn + 1L - seq_len(Tn), nrow = Tn, ncol = ncol(D_mat))
      score_mat <- score_mat * as.integer(cond)
      first_idx <- max.col(t(score_mat), ties.method = "first")
      out_idx <- rep(NA_integer_, ncol(D_mat))
      out_idx[has_true] <- first_idx[has_true]
      out_idx
    }

    # --- Determine Treatment Timing and Type ---
    first_treat_period_D0 <- if (N > 0) {
      calculate_first_treatment(D0, N)
    } else {
      integer(0)
    }
    ## Position of each row, and of the period in which each unit's treatment
    ## starts, among all periods in the data: the fit's event times also count
    ## the periods that fect() dropped, and treatment may start in one of them.
    row_pos <- if (is.null(period.pos)) seq.int(T_val) else period.pos
    start_D0 <- first_treat_period_D0
    if (!is.null(period.pos)) {
      s_first <- T.on[cbind(first_treat_period_D0, seq_along(first_treat_period_D0))]
      start_D0 <- row_pos[first_treat_period_D0] - ifelse(is.na(s_first), 1, s_first) + 1
    }
    treated_units_idx_D0 <- which(!is.na(first_treat_period_D0))
    control_units_idx_D0 <- which(is.na(first_treat_period_D0))
    Ntr <- length(treated_units_idx_D0)
    Nco <- length(control_units_idx_D0)

    if (Ntr == 0) {
      warning("No treated units found based on reference D matrix (D0).")
      is_staggered <- FALSE
      common_G_D0 <- NA
    } else {
      is_staggered <- length(unique(start_D0[treated_units_idx_D0])) > 1
      if (!is_staggered) {
        common_G_D0 <- first_treat_period_D0[treated_units_idx_D0][1]
      } else {
        common_G_D0 <- NA
      }
    }

    # --- Period Labels ---
    calendar_periods_labels <- seq.int(T_val) # Default labels (1:T)
    if (!is.null(rownames(D0))) {
      cal_labels_from_rows <- tryCatch(
        as.numeric(rownames(D0)),
        warning = function(w) NULL
      )
      if (
        !is.null(cal_labels_from_rows) &&
          !anyNA(cal_labels_from_rows) &&
          length(cal_labels_from_rows) == T_val
      ) {
        calendar_periods_labels <- cal_labels_from_rows
      } else {
        warning("Rownames of D not valid numeric labels. Using 1:T.")
      }
    }
    periods <- NULL # Will be set later based on staggered/non-staggered

    # --- Initialize Placeholders ---
    event_times_range <- NULL
    period_type_attr <- "calendar_time"
    repl_tr <- NULL
    repl_cf <- NULL
    theta_tr <- NULL
    theta_cf <- NULL

    # --- Calculate Averages and Determine Output Periods ---

    if (is_staggered) {
      period_type_attr <- "event_time"
      max_event_time <- row_pos[T_val]
      min_event_time <- -(max_event_time - 1) + 1
      event_times_range <- min_event_time:max_event_time
      n_event_times <- length(event_times_range)
      # Calculate Replicates if Bootstrap/Jackknife
      event_repl_cf <- matrix(
        NA_real_,
        nrow = n_event_times,
        ncol = n_replicates
      )
      event_repl_tr <- matrix(
        NA_real_,
        nrow = n_event_times,
        ncol = n_replicates
      )
      rownames(event_repl_cf) <- rownames(event_repl_tr) <- event_times_range
      n_lost_cf <- integer(n_event_times)
      if (n_replicates > 0) {
        for (b in seq_len(n_replicates)) {
          repl_data <- boot.out[[b]]
          if (
            is.null(repl_data) ||
              !is.list(repl_data) ||
              is.null(repl_data$D) ||
              is.null(repl_data$Y) ||
              is.null(repl_data$Y.ct)
          ) {
            next
          }
          D_b <- repl_data$D
          Y_b <- repl_data$Y
          Yct_b <- repl_data$Y.ct
          if (!is.matrix(D_b)) {
            D_b <- as.matrix(D_b)
          }
          if (!is.matrix(Y_b)) {
            Y_b <- as.matrix(Y_b)
          }
          if (!is.matrix(Yct_b)) {
            Yct_b <- as.matrix(Yct_b)
          }
          if (!is.numeric(D_b)) {
            mode(D_b) <- "numeric"
          }
          if (!is.numeric(Y_b)) {
            warning(paste("Coercing replicate", b, "Y to numeric."))
            mode(Y_b) <- "numeric"
          }
          if (!is.numeric(Yct_b)) {
            warning(paste("Coercing replicate", b, "Y.ct to numeric."))
            mode(Yct_b) <- "numeric"
          }

          N_b <- ncol(D_b)
          expected_N_b <- N
          if (vartype == "jackknife") {
            expected_N_b <- N - 1
          }
          if (!is.null(cl) && vartype == "bootstrap") {
            ## cluster bootstrap: a replicate holds the units of the drawn
            ## clusters, so its width varies; this block only uses the
            ## replicate's own D_b, Y_b and Y.ct
            expected_N_b <- N_b
          }
          if (N > 0 && N_b != expected_N_b) {
            warning(
              paste(
                "Replicate",
                b,
                ": For vartype '",
                vartype,
                "', expected ",
                expected_N_b,
                " columns in D_b, but got ",
                N_b,
                ". Skipping replicate."
              ),
              call. = FALSE
            )
            next
          }
          if (
            nrow(D_b) != T_val ||
              nrow(Y_b) != T_val ||
              nrow(Yct_b) != T_val ||
              (N_b > 0 && (ncol(Y_b) != N_b || ncol(Yct_b) != N_b))
          ) {
            warning(
              paste(
                "Replicate",
                b,
                ": Dimension mismatch with T_val. Skipping replicate."
              ),
              call. = FALSE
            )
            next
          }
          if (N_b == 0) {
            next
          } # If a replicate has 0 units, skip it (relevant if N > 0 originally)

          ## a cell whose effect this refit lost (.fect_mark_lost()) keeps its
          ## outcome; an average prediction that includes it is missing
          lost_b <- if (is.null(repl_data$lost.cells)) array(FALSE, dim(Y_b)) else repl_data$lost.cells
          Y_b[is.na(Yct_b) & !lost_b] <- NA

          first_treat_period_b <- calculate_first_treatment(D_b, N_b)
          if (!is.null(period.pos)) {
            first_treat_period_b <- if (length(repl_data$boot.id) == N_b) {
              start_D0[repl_data$boot.id]
            } else {
              row_pos[first_treat_period_b]
            }
          }
          event_time_matrix_b <- outer(
            row_pos,
            first_treat_period_b,
            FUN = "-"
          ) +
            1

          # Vectorized aggregation across all event times while preserving
          # identical selection semantics and element order
          evt_vec <- as.vector(event_time_matrix_b)
          valid_evt <- !is.na(evt_vec)
          D_vec <- as.vector(D_b)
          Y_vec <- as.vector(Y_b)
          Yct_vec <- as.vector(Yct_b)

          lvl <- event_times_range
          lvl_chr <- as.character(lvl)

          # Indices for all observations at each event time (e can be <= 0 or > 0)
          idx_all_list <- split(
            which(valid_evt),
            factor(evt_vec[valid_evt], levels = lvl)
          )
          # Indices for treated-period observations when e > 0 (D == 1)
          idx_d1_list <- split(
            which(valid_evt & D_vec == 1),
            factor(evt_vec[valid_evt & D_vec == 1], levels = lvl)
          )

          tr_col <- rep(NA_real_, length(lvl))
          cf_col <- rep(NA_real_, length(lvl))
          for (e_i in seq_along(lvl)) {
            e_val <- lvl[e_i]
            if (e_val <= 0) {
              idx_use <- idx_all_list[[lvl_chr[e_i]]]
              if (!is.null(idx_use) && length(idx_use) > 0L) {
                tr_col[e_i] <- mean(Y_vec[idx_use], na.rm = TRUE)
                if (any(lost_b[idx_use])) {
                  n_lost_cf[e_i] <- n_lost_cf[e_i] + 1L
                } else {
                  cf_col[e_i] <- mean(Yct_vec[idx_use], na.rm = TRUE)
                }
              }
            } else {
              idx_use <- idx_d1_list[[lvl_chr[e_i]]]
              if (!is.null(idx_use) && length(idx_use) > 0L) {
                tr_col[e_i] <- mean(Y_vec[idx_use], na.rm = TRUE)
                if (any(lost_b[idx_use])) {
                  n_lost_cf[e_i] <- n_lost_cf[e_i] + 1L
                } else {
                  cf_col[e_i] <- mean(Yct_vec[idx_use], na.rm = TRUE)
                }
              }
            }
          }

          event_repl_tr[, b] <- tr_col
          event_repl_cf[, b] <- cf_col
        }
      }

      # MODIFICATION START: Keep all event times; rows with all NA replicates will result in NA averages.
      periods <- event_times_range
      repl_tr <- event_repl_tr
      repl_cf <- event_repl_cf

      # rowMeans with na.rm=TRUE produces NaN if all replicates for a period are NA.
      # These NaNs will propagate to NAs in the final data.frame.
      theta_tr <- rowMeans(repl_tr, na.rm = TRUE)
      theta_cf <- rowMeans(repl_cf, na.rm = TRUE)
      # MODIFICATION END
    } else {
      # Non-Staggered Case
      period_type_attr <- "calendar_time"
      # periods <- calendar_periods_labels # This was assigned earlier, will be used below.
      # num_periods_out <- T_val # This was used later, now length(periods) is the source of truth

      calendar_repl_cf <- matrix(NA_real_, nrow = T_val, ncol = n_replicates)
      calendar_repl_tr <- matrix(NA_real_, nrow = T_val, ncol = n_replicates)
      rownames(calendar_repl_cf) <- rownames(calendar_repl_tr) <- 1:T_val # Use 1:T_val for internal consistency
      n_lost_cf <- integer(T_val)
      if (n_replicates > 0) {
        for (b in seq_len(n_replicates)) {
          repl_data <- boot.out[[b]]
          if (
            is.null(repl_data) ||
              !is.list(repl_data) ||
              is.null(repl_data$D) ||
              is.null(repl_data$Y) ||
              is.null(repl_data$Y.ct)
          ) {
            next
          }
          D_b <- repl_data$D
          Y_b <- repl_data$Y
          Yct_b <- repl_data$Y.ct
          if (!is.matrix(D_b)) {
            D_b <- as.matrix(D_b)
          }
          if (!is.matrix(Y_b)) {
            Y_b <- as.matrix(Y_b)
          }
          if (!is.matrix(Yct_b)) {
            Yct_b <- as.matrix(Yct_b)
          }
          if (!is.numeric(D_b)) {
            mode(D_b) <- "numeric"
          }
          if (!is.numeric(Y_b)) {
            warning(paste("Coercing replicate", b, "Y to numeric."))
            mode(Y_b) <- "numeric"
          }
          if (!is.numeric(Yct_b)) {
            warning(paste("Coercing replicate", b, "Y.ct to numeric."))
            mode(Yct_b) <- "numeric"
          }

          N_b <- ncol(D_b)
          expected_N_b <- N

          present_original_indices <- if (N > 0) 1:N else integer(0)
          replicate_col_to_original_idx <- if (N_b > 0) 1:N_b else integer(0) # Default mapping for bootstrap

          if (vartype == "jackknife") {
            expected_N_b <- N - 1
            if (N_b == N - 1 && n_replicates == N && N > 0) {
              # N > 0 for jackknife to make sense
              omitted_original_idx <- b
              present_original_indices <- (1:N)[-omitted_original_idx]
              # Map columns in this jackknife replicate D_b back to their original unit indices
              # Assuming D_b's columns are the N-1 present units, in their original relative order.
              replicate_col_to_original_idx <- present_original_indices
            } else if (N > 0) {
              # Only warn if N > 0, jackknife on N=0 is already handled.
              warning(
                paste(
                  "Replicate",
                  b,
                  ": Jackknife replicate has",
                  N_b,
                  "columns (expected N-1=",
                  N - 1,
                  ") or n_replicates (",
                  n_replicates,
                  ") != N (",
                  N,
                  "). Skipping replicate."
                ),
                call. = FALSE
              )
              next
            }
            # if N=0, expected_N_b = -1. N_b is likely 0. This path is complex if N=0.
            # However, N=0 is caught by an early return. So N > 0 here.
          }
          if (!is.null(cl) && vartype == "bootstrap") {
            ## cluster bootstrap: a replicate holds the units of the drawn
            ## clusters, so its width varies; only D_b, Y_b, Y.ct are used
            expected_N_b <- N_b
          }

          if (N > 0 && N_b != expected_N_b) {
            # Check for N > 0 before N_b != expected_N_b
            warning(
              paste(
                "Replicate",
                b,
                ": For vartype '",
                vartype,
                "', expected ",
                expected_N_b,
                " columns in D_b, but got ",
                N_b,
                ". Skipping replicate."
              ),
              call. = FALSE
            )
            next
          }

          if (
            nrow(D_b) != T_val ||
              nrow(Y_b) != T_val ||
              nrow(Yct_b) != T_val ||
              (N_b > 0 && (ncol(Y_b) != N_b || ncol(Yct_b) != N_b))
          ) {
            warning(
              paste(
                "Replicate",
                b,
                ": Dimension mismatch with T_val. Skipping replicate."
              ),
              call. = FALSE
            )
            next
          }

          if (N_b == 0 && N > 0) {
            next
          } # If N > 0, but this replicate has 0 units, skip. If N=0, N_b=0 is expected.

          ## a cell whose effect this refit lost (.fect_mark_lost()) keeps its
          ## outcome; an average prediction that includes it is missing
          lost_b <- if (is.null(repl_data$lost.cells)) array(FALSE, dim(Y_b)) else repl_data$lost.cells
          Y_b[is.na(Yct_b) & !lost_b] <- NA

          # Get the column indices *in the current replicate D_b* that correspond to these target units
          replicate_cols_for_target_units <- which(
            colSums(D_b == 1, na.rm = TRUE) > 0
          )
          if (length(replicate_cols_for_target_units) == 0 && Ntr > 0) {
            next
          }

          for (t in seq.int(T_val)) {
            cols_to_avg <- integer(0)
            if (Ntr == 0) {
              # No treated units in D0, so effectively averaging "control" outcomes for "placebo" treated group
            } else if (!is.na(common_G_D0) && t < common_G_D0) {
              # Pre-treatment period for non-staggered
              cols_to_avg <- replicate_cols_for_target_units
            } else if (!is.na(common_G_D0) && t >= common_G_D0) {
              # Post-treatment period for non-staggered
              # Only average over units that are actually treated (D_b[t,col]==1) in this replicate at this time
              cols_to_avg <- D_b[t, ] == 1
            } else if (is.na(common_G_D0) && Ntr > 0) {
              # Should not happen if is_staggered is FALSE and Ntr > 0
              warning(
                paste(
                  "Replicate",
                  b,
                  ": In non-staggered case with Ntr > 0, but common_G_D0 is NA. Skipping time",
                  t,
                  "for this replicate."
                ),
                call. = FALSE
              )
              next # Skip this time period for this replicate
            }
            # If Ntr > 0 but replicate_cols_for_target_units is empty, cols_to_avg will be empty.

            if (length(cols_to_avg) > 0) {
              calendar_repl_tr[t, b] <- mean(Y_b[t, cols_to_avg], na.rm = TRUE)
              if (any(lost_b[t, cols_to_avg], na.rm = TRUE)) {
                n_lost_cf[t] <- n_lost_cf[t] + 1L
              } else {
                calendar_repl_cf[t, b] <- mean(
                  Yct_b[t, cols_to_avg],
                  na.rm = TRUE
                )
              }
            }
            # If cols_to_avg is empty, the NA_real_ initialized in calendar_repl_tr/cf remains.
          }
        }
      }

      # MODIFICATION START: Keep all calendar times; rows with all NA replicates will result in NA averages.
      periods <- calendar_periods_labels # Use the potentially custom labels
      repl_tr <- calendar_repl_tr
      repl_cf <- calendar_repl_cf

      # rowMeans with na.rm=TRUE produces NaN if all replicates for a period are NA.
      # These NaNs will propagate to NAs in the final data.frame.
      theta_tr <- rowMeans(repl_tr, na.rm = TRUE)
      theta_cf <- rowMeans(repl_cf, na.rm = TRUE)
      # MODIFICATION END
    } # End Staggered/Non-Staggered block

    # --- Confidence Interval Calculation (Non-Parametric) ---
    num_periods_out <- length(periods)

    ci_tr95 <- matrix(
      NA_real_,
      nrow = num_periods_out,
      ncol = 2,
      dimnames = list(NULL, c("lower", "upper"))
    )
    ci_cf95 <- matrix(
      NA_real_,
      nrow = num_periods_out,
      ncol = 2,
      dimnames = list(NULL, c("lower", "upper"))
    )
    ci_tr90 <- matrix(
      NA_real_,
      nrow = num_periods_out,
      ncol = 2,
      dimnames = list(NULL, c("lower", "upper"))
    )
    ci_cf90 <- matrix(
      NA_real_,
      nrow = num_periods_out,
      ncol = 2,
      dimnames = list(NULL, c("lower", "upper"))
    )

    if (vartype == "bootstrap") {
      if (n_replicates > 0 && num_periods_out > 0) {
        if (
          nrow(repl_tr) != num_periods_out || nrow(repl_cf) != num_periods_out
        ) {
          # This warning should ideally not be triggered if logic is correct upstream.
          warning(
            "Bootstrap replicate matrix dimensions mismatch with number of output periods. Skipping CI."
          )
        } else {
          ci_tr95 <- basic_ci_alpha(theta_tr, repl_tr, alpha = 0.05)
          ci_cf95 <- basic_ci_alpha(theta_cf, repl_cf, alpha = 0.05)
          ci_tr90 <- basic_ci_alpha(theta_tr, repl_tr, alpha = 0.10)
          ci_cf90 <- basic_ci_alpha(theta_cf, repl_cf, alpha = 0.10)
        }
      } else {
        if (num_periods_out > 0) {
          warning(
            "Cannot calculate bootstrap CIs: No replicates remain or available."
          )
        }
      } # num_periods_out > 0 condition added to warning
    } else if (vartype == "jackknife") {
      if (n_replicates > 1 && num_periods_out > 0) {
        # Jackknife needs n_replicates > 1 (i.e., N > 1)
        if (
          nrow(repl_tr) != num_periods_out || nrow(repl_cf) != num_periods_out
        ) {
          warning(
            "Jackknife replicate matrix dimensions mismatch with number of output periods. Skipping CI."
          )
        } else {
          ## `n_lost`: refits without a value because they lost an effect. The
          ## formula then runs over the others, as for est.att.
          jackknife_ci_alpha <- function(theta, replicates, alpha, n_lost = 0L) {
            n_p <- length(theta) # number of periods
            n_repl <- ncol(replicates) # number of jackknife replicates (should be N)

            # Handle cases where theta might be NA (e.g. all replicates for that period were NA)
            # or where all replicates for a period are NA
            # dev_sq will propagate NAs if theta is NA or replicates are NA
            dev_sq <- (replicates - theta)^2 # (num_periods_out x n_repl) matrix

            # sum_dev_sq will be NA if theta was NA.
            # If theta is a number, but all replicates[p,] are NA, sum_dev_sq[p] will be 0 (due to na.rm=TRUE).
            sum_dev_sq <- rowSums(dev_sq, na.rm = TRUE)
            valid_counts <- rowSums(!is.na(replicates)) # Count non-NA replicates per period

            n_used <- n_repl - n_lost
            jk_variance <- ((n_repl - 1) / n_repl) * sum_dev_sq *
              (n_repl * (n_repl - 1) / (n_used * (n_used - 1)))
            # For periods where all replicates were NA (so theta is NA), jk_variance is NA.
            # For periods where theta is a number but all replicates were NA (sum_dev_sq=0), jk_variance is 0.
            # For periods where valid_counts <=1, variance is not well-defined or unstable.
            jk_variance[valid_counts <= 1] <- NA_real_

            jk_se <- sqrt(jk_variance)
            jk_se[!is.finite(jk_se)] <- NA_real_ # Catches NaN from sqrt(negative) or Inf

            z_crit <- qnorm(1 - alpha / 2)

            # ok condition: theta must be non-NA, se must be non-NA, and se must be positive.
            # If se is 0 (e.g. from sum_dev_sq=0), CI would be [theta, theta], which is not informative.
            # Setting to NA is more appropriate for such cases.
            ok <- !is.na(theta) & !is.na(jk_se) & jk_se > 0

            lower <- rep(NA_real_, n_p)
            upper <- rep(NA_real_, n_p)
            lower[ok] <- theta[ok] - z_crit * jk_se[ok]
            upper[ok] <- theta[ok] + z_crit * jk_se[ok]

            ci <- cbind(lower, upper)
            colnames(ci) <- c("lower", "upper")
            ci
          }
          ci_tr95 <- jackknife_ci_alpha(theta_tr, repl_tr, alpha = 0.05)
          ci_cf95 <- jackknife_ci_alpha(theta_cf, repl_cf, alpha = 0.05, n_lost_cf)
          ci_tr90 <- jackknife_ci_alpha(theta_tr, repl_tr, alpha = 0.10)
          ci_cf90 <- jackknife_ci_alpha(theta_cf, repl_cf, alpha = 0.10, n_lost_cf)
        }
      } else {
        if (num_periods_out > 0) {
          warning(
            "Cannot calculate jackknife CIs: Need >1 replicate (N > 1) or no periods remain."
          )
        }
      } # num_periods_out > 0 condition added
    } else {
      stop(
        "Internal error: Invalid 'vartype' for non-parametric CI calculation."
      )
    }

    ## Where one treated unit (or cluster) makes the average outcome, no draw
    ## shows its error: no interval.
    if (Ntr > 0 && num_periods_out > 0) {
      seen <- I[, treated_units_idx_D0, drop = FALSE] == 1
      by_tr <- lone.by[treated_units_idx_D0]
      if (is_staggered) {
        at_tr <- outer(row_pos, start_D0[treated_units_idx_D0], FUN = "-") + 1
      } else {
        at_tr <- matrix(periods, T_val, Ntr)
        if (!is.na(common_G_D0)) {
          seen <- seen & (row(seen) < common_G_D0 |
            D0[, treated_units_idx_D0, drop = FALSE] == 1)
        }
      }
      n_tr <- vapply(periods, function(e) {
        length(unique(by_tr[col(seen)[which(seen & at_tr == e)]]))
      }, numeric(1))
      ci_tr95[n_tr <= 1, ] <- NA_real_
      ci_tr90[n_tr <= 1, ] <- NA_real_
      ## the same for a counterfactual that rests on one untreated unit
      on_lone <- periods %in% at_tr[which(seen & lone.fit[, treated_units_idx_D0])]
      ci_cf95[on_lone, ] <- NA_real_
      ci_cf90[on_lone, ] <- NA_real_
    }

    # --- Assemble into out$Y.avg ---
    if (!exists("out")) {
      out <- list()
    }

    # Check consistency of component lengths before creating data.frame
    # This was already robust, but good to be aware with the changes.
    # num_periods_out is now full length of event_times_range or calendar_periods_labels.
    # theta_tr/cf will have this length, possibly with NaNs.
    # CIs are initialized to this size with NAs.

    # Ensure CI matrices are correctly dimensioned and numeric, even if all NA
    ensure_numeric_matrix_cols <- function(mat, expected_rows) {
      if (
        is.null(mat) ||
          !is.matrix(mat) ||
          ncol(mat) != 2 ||
          nrow(mat) != expected_rows
      ) {
        # If mat is not as expected (e.g. NULL from a failed CI calculation, or wrong dims), return a compliant NA matrix
        return(matrix(
          NA_real_,
          nrow = expected_rows,
          ncol = 2,
          dimnames = list(NULL, c("lower", "upper"))
        ))
      }
      if (!is.numeric(mat)) {
        # Coerce if not numeric (e.g. character matrix)
        mat_num <- matrix(
          as.numeric(mat),
          nrow = nrow(mat),
          ncol = ncol(mat),
          dimnames = dimnames(mat)
        )
        mat <- mat_num
      }
      mat[is.nan(mat)] <- NA_real_ # Standardize NaN to NA
      mat
    }

    ci_tr95 <- ensure_numeric_matrix_cols(ci_tr95, num_periods_out)
    ci_cf95 <- ensure_numeric_matrix_cols(ci_cf95, num_periods_out)
    ci_tr90 <- ensure_numeric_matrix_cols(ci_tr90, num_periods_out)
    ci_cf90 <- ensure_numeric_matrix_cols(ci_cf90, num_periods_out)

    if (num_periods_out > 0) {
      # Convert theta_tr/cf (which might contain NaN from rowMeans) to numeric vectors.
      # data.frame conversion will turn NaNs into NAs.
      theta_tr_vec <- if (length(theta_tr) == num_periods_out) {
        as.numeric(theta_tr)
      } else {
        rep(NA_real_, num_periods_out)
      }
      theta_cf_vec <- if (length(theta_cf) == num_periods_out) {
        as.numeric(theta_cf)
      } else {
        rep(NA_real_, num_periods_out)
      }

      out$Y.avg <- data.frame(
        period = periods, # This now contains all original periods
        treated = theta_tr_vec, # Will be NA if all replicates were NA for this period
        counterfactual = theta_cf_vec, # Will be NA if all replicates were NA for this period
        lower.tr = ci_tr95[, "lower"],
        upper.tr = ci_tr95[, "upper"],
        lower90.tr = ci_tr90[, "lower"],
        upper90.tr = ci_tr90[, "upper"],
        lower.ct = ci_cf95[, "lower"],
        upper.ct = ci_cf95[, "upper"],
        lower90.ct = ci_cf90[, "lower"],
        upper90.ct = ci_cf90[, "upper"]
      )
    } else {
      # This case handles T_val=0 or N=0 (via early return) or if periods somehow becomes length 0
      out$Y.avg <- data.frame(
        period = numeric(0),
        treated = numeric(0),
        counterfactual = numeric(0),
        lower.tr = numeric(0),
        upper.tr = numeric(0),
        lower90.tr = numeric(0),
        upper90.tr = numeric(0),
        lower.ct = numeric(0),
        upper.ct = numeric(0),
        lower90.ct = numeric(0),
        upper90.ct = numeric(0)
      )
    }
    attr(out$Y.avg, "period_type") <- period_type_attr
  } # when vartype == "parametric" the processing is done in plot.R
  ####################################
  ## Variance and CIs
  ####################################

  ## function to get two-sided p-values

  ## ATT estimates
  if (vartype == "jackknife") {
    att.j <- jackknifed(att, att.boot, alpha, quantile.CI = quantile.CI, lost = any(boot.lost))
    att.bound <- cbind(
      att + qnorm(alpha) * att.j$se,
      att + qnorm(1 - alpha) * att.j$se
    )
    colnames(att.bound) <- c("CI.lower", "CI.upper")
    rownames(att.bound) <- out$time

    est.att <- cbind(att, att.j$se, att.j$CI.l, att.j$CI.u, att.j$P, out$count)
    est.att90 <- cbind(att, att.j$se, att.bound, att.j$P, out$count)
    colnames(est.att) <- c(
      "ATT",
      "S.E.",
      "CI.lower",
      "CI.upper",
      "p.value",
      "count"
    )
    colnames(est.att90) <- c(
      "ATT",
      "S.E.",
      "CI.lower",
      "CI.upper",
      "p.value",
      "count"
    )
    rownames(est.att) <- out$time
    rownames(est.att90) <- out$time
    vcov.att <- att.j$vcov

    eff.calendar.j <- jackknifed(
      calendar.eff,
      calendar.eff.boot,
      alpha,
      quantile.CI = quantile.CI
    )
    est.eff.calendar <- cbind(
      calendar.eff,
      eff.calendar.j$se,
      eff.calendar.j$CI.l,
      eff.calendar.j$CI.u,
      eff.calendar.j$P,
      calendar.N
    )
    colnames(est.eff.calendar) <- c(
      "ATT-calendar",
      "S.E.",
      "CI.lower",
      "CI.upper",
      "p.value",
      "count"
    )

    eff.calendar.fit.j <- jackknifed(
      calendar.eff.fit,
      calendar.eff.fit.boot,
      alpha,
      quantile.CI = quantile.CI
    )
    est.eff.calendar.fit <- cbind(
      calendar.eff.fit,
      eff.calendar.fit.j$se,
      eff.calendar.fit.j$CI.l,
      eff.calendar.fit.j$CI.u,
      eff.calendar.fit.j$P,
      calendar.N
    )
    colnames(est.eff.calendar.fit) <- c(
      "ATT-calendar Fitted",
      "S.E.",
      "CI.lower",
      "CI.upper",
      "p.value",
      "count"
    )

    if (hasRevs == 1) {
      att.off.j <- jackknifed(
        att.off,
        att.off.boot,
        alpha,
        quantile.CI = quantile.CI,
        lost = any(boot.lost)
      )
      est.att.off <- cbind(
        att.off,
        att.off.j$se,
        att.off.j$CI.l,
        att.off.j$CI.u,
        att.off.j$P,
        out$count.off
      )
      colnames(est.att.off) <- c(
        "ATT.OFF",
        "S.E.",
        "CI.lower",
        "CI.upper",
        "p.value",
        "count"
      )
      rownames(est.att.off) <- out$time.off
      vcov.att.off <- att.off.j$vcov

      att.off.bound <- cbind(
        att.off + qnorm(alpha) * att.off.j$se,
        att.off + qnorm(1 - alpha) * att.off.j$se
      )
      colnames(att.off.bound) <- c("CI.lower", "CI.upper")
      rownames(att.off.bound) <- out$time.off
    }

    if (!is.null(T.on.carry)) {
      carry.att.j <- jackknifed(
        carry.att,
        carry.att.boot,
        alpha,
        quantile.CI = quantile.CI
      )
      est.carry.att <- cbind(
        carry.att,
        carry.att.j$se,
        carry.att.j$CI.l,
        carry.att.j$CI.u,
        carry.att.j$P
      )

      colnames(est.carry.att) <- c(
        "ATT",
        "S.E.",
        "CI.lower",
        "CI.upper",
        "p.value"
      )
      rownames(est.carry.att) <- carry.time
    }

    if (!is.null(balance.period)) {
      balance.att.j <- jackknifed(
        balance.att,
        balance.att.boot,
        alpha,
        quantile.CI = quantile.CI,
        lost = any(boot.lost)
      )
      est.balance.att <- cbind(
        balance.att,
        balance.att.j$se,
        balance.att.j$CI.l,
        balance.att.j$CI.u,
        balance.att.j$P,
        out$balance.count
      )
      colnames(est.balance.att) <- c(
        "ATT",
        "S.E.",
        "CI.lower",
        "CI.upper",
        "p.value",
        "count"
      )
      rownames(est.balance.att) <- out$balance.time
      vcov.balance.att <- balance.att.j$vcov

      balance.avg.att.j <- jackknifed(
        balance.avg.att,
        balance.avg.att.boot,
        alpha,
        quantile.CI = quantile.CI
      )
      est.balance.avg <- t(as.matrix(c(
        balance.avg.att,
        balance.avg.att.j$se,
        balance.avg.att.j$CI.l,
        balance.avg.att.j$CI.u,
        balance.avg.att.j$P
      )))
      colnames(est.balance.avg) <- c(
        "ATT.avg",
        "S.E.",
        "CI.lower",
        "CI.upper",
        "p.value"
      )

      balance.att.bound <- cbind(
        balance.att + qnorm(alpha) * balance.att.j$se,
        balance.att + qnorm(1 - alpha) * balance.att.j$se
      )
      colnames(balance.att.bound) <- c("CI.lower", "CI.upper")
      rownames(balance.att.bound) <- out$balance.time

      if (!is.null(placebo.period) & placeboTest == TRUE) {
        balance.att.placebo.j <- jackknifed(
          balance.att.placebo,
          balance.att.placebo.boot,
          alpha,
          quantile.CI = quantile.CI
        )
        est.balance.placebo <- t(as.matrix(c(
          balance.att.placebo,
          balance.att.placebo.j$se,
          balance.att.placebo.j$CI.l,
          balance.att.placebo.j$CI.u,
          balance.att.placebo.j$P
        )))
        colnames(est.balance.placebo) <- c(
          "ATT.placebo",
          "S.E.",
          "CI.lower",
          "CI.upper",
          "p.value"
        )
      }
    }

    if (!is.null(W)) {
      att.avg.W.j <- jackknifed(
        att.avg.W,
        att.avg.W.boot,
        alpha,
        quantile.CI = quantile.CI
      )
      est.avg.W <- t(as.matrix(c(
        att.avg.W,
        att.avg.W.j$se,
        att.avg.W.j$CI.l,
        att.avg.W.j$CI.u,
        att.avg.W.j$P
      )))
      colnames(est.avg.W) <- c(
        "ATT.avg",
        "S.E.",
        "CI.lower",
        "CI.upper",
        "p.value"
      )

      att.on.W.j <- jackknifed(
        att.on.W,
        att.on.W.boot,
        alpha,
        quantile.CI = quantile.CI,
        lost = any(boot.lost)
      )
      est.att.W <- cbind(
        att.on.W,
        att.on.W.j$se,
        att.on.W.j$CI.l,
        att.on.W.j$CI.u,
        att.on.W.j$P,
        count.on.W
      )
      colnames(est.att.W) <- c(
        "ATT",
        "S.E.",
        "CI.lower",
        "CI.upper",
        "p.value",
        "count"
      )
      rownames(est.att.W) <- time.on.W

      vcov.att.W <- att.on.W.j$vcov

      att.W.bound <- cbind(
        att.on.W + qnorm(alpha) * att.on.W.j$se,
        att.on.W + qnorm(1 - alpha) * att.on.W.j$se
      )
      colnames(att.W.bound) <- c("CI.lower", "CI.upper")
      rownames(att.W.bound) <- time.on.W

      est.att90.W <- cbind(
        att.on.W,
        att.on.W.j$se,
        att.W.bound,
        att.on.W.j$P,
        count.on.W
      )
      colnames(est.att90.W) <- c(
        "ATT",
        "S.E.",
        "CI.lower",
        "CI.upper",
        "p.value",
        "count"
      )
      rownames(est.att90.W) <- time.on.W

      if (!is.null(placebo.period) & placeboTest == TRUE) {
        att.placebo.W.j <- jackknifed(
          att.placebo.W,
          att.placebo.W.boot,
          alpha,
          quantile.CI = quantile.CI
        )
        ## the 90% bounds, as for the unweighted jackknife slot (before
        ## 2.4.7 this slot had 5 columns, and a fit with covariates
        ## stopped when fect() named its 7)
        att.placebo.W.bound <- c(
          att.placebo.W + qnorm(alpha) * att.placebo.W.j$se,
          att.placebo.W + qnorm(1 - alpha) * att.placebo.W.j$se
        )
        est.placebo.W <- t(as.matrix(c(
          att.placebo.W,
          att.placebo.W.j$se,
          att.placebo.W.j$CI.l,
          att.placebo.W.j$CI.u,
          att.placebo.W.j$P,
          att.placebo.W.bound
        )))
        colnames(est.placebo.W) <- c(
          "ATT.placebo",
          "S.E.",
          "CI.lower",
          "CI.upper",
          "p.value",
          "CI.lower(90%)",
          "CI.upper(90%)"
        )
      }
      if (hasRevs == 1) {
        att.off.W.j <- jackknifed(
          att.off.W,
          att.off.W.boot,
          alpha,
          quantile.CI = quantile.CI,
          lost = any(boot.lost)
        )
        est.att.off.W <- cbind(
          att.off.W,
          att.off.W.j$se,
          att.off.W.j$CI.l,
          att.off.W.j$CI.u,
          att.off.W.j$P,
          count.off.W
        )
        colnames(est.att.off.W) <- c(
          "ATT",
          "S.E.",
          "CI.lower",
          "CI.upper",
          "p.value",
          "count"
        )
        rownames(est.att.off.W) <- time.off.W
        vcov.att.off.W <- att.off.W.j$vcov
        att.off.W.bound <- cbind(
          att.off.W + qnorm(alpha) * att.off.W.j$se,
          att.off.W + qnorm(1 - alpha) * att.off.W.j$se
        )
        colnames(att.off.W.bound) <- c("CI.lower", "CI.upper")
        rownames(att.off.W.bound) <- out$time.off

        if (!is.null(carryover.period) & carryoverTest == TRUE) {
          att.carryover.W.j <- jackknifed(
            att.carryover.W,
            att.carryover.W.boot,
            alpha,
            quantile.CI = quantile.CI
          )
          ## the 90% bounds, as for the unweighted jackknife slot
          att.carryover.W.bound <- c(
            att.carryover.W + qnorm(alpha) * att.carryover.W.j$se,
            att.carryover.W + qnorm(1 - alpha) * att.carryover.W.j$se
          )
          est.carryover.W <- t(as.matrix(c(
            att.carryover.W,
            att.carryover.W.j$se,
            att.carryover.W.j$CI.l,
            att.carryover.W.j$CI.u,
            att.carryover.W.j$P,
            att.carryover.W.bound
          )))
          colnames(est.carryover.W) <- c(
            "ATT.carryover",
            "S.E.",
            "CI.lower",
            "CI.upper",
            "p.value",
            "CI.lower(90%)",
            "CI.upper(90%)"
          )
        }
      }
    }

    ## average (over time) ATT
    att.avg.j <- jackknifed(
      att.avg,
      att.avg.boot,
      alpha,
      quantile.CI = quantile.CI
    )
    est.avg <- t(as.matrix(c(
      att.avg,
      att.avg.j$se,
      att.avg.j$CI.l,
      att.avg.j$CI.u,
      att.avg.j$P
    )))
    colnames(est.avg) <- c("ATT.avg", "S.E.", "CI.lower", "CI.upper", "p.value")

    att.avg.unit.j <- jackknifed(
      att.avg.unit,
      att.avg.unit.boot,
      alpha,
      quantile.CI = quantile.CI
    )
    est.avg.unit <- t(as.matrix(c(
      att.avg.unit,
      att.avg.unit.j$se,
      att.avg.unit.j$CI.l,
      att.avg.unit.j$CI.u,
      att.avg.unit.j$P
    )))
    colnames(est.avg.unit) <- c(
      "ATT.avg.unit",
      "S.E.",
      "CI.lower",
      "CI.upper",
      "p.value"
    )

    ## regression coefficents
    if (p > 0) {
      beta.j <- jackknifed(beta, beta.boot, alpha, quantile.CI = quantile.CI)
      est.beta <- cbind(beta, beta.j$se, beta.j$CI.l, beta.j$CI.u, beta.j$P)
      colnames(est.beta) <- c("beta", "S.E.", "CI.lower", "CI.upper", "p.value")

      if (binary == TRUE) {
        marginal.j <- jackknifed(
          out$marginal,
          marginal.boot,
          alpha,
          quantile.CI = quantile.CI
        )
        est.marginal <- cbind(
          out$marginal,
          marginal.j$se,
          marginal.j$CI.l,
          marginal.j$CI.u,
          marginal.j$P
        )
        colnames(est.marginal) <- c(
          "marginal",
          "S.E.",
          "CI.lower",
          "CI.upper",
          "p.value"
        )
      }
    }

    ## placebo test
    if (!is.null(placebo.period) & placeboTest == TRUE) {
      att.placebo <- out$att.placebo
      att.placebo.j <- jackknifed(
        att.placebo,
        att.placebo.boot,
        alpha,
        quantile.CI = quantile.CI
      )
      att.placebo.bound <- c(
        att.placebo + qnorm(alpha) * att.placebo.j$se,
        att.placebo + qnorm(1 - alpha) * att.placebo.j$se
      )
      est.placebo <- t(as.matrix(c(
        att.placebo,
        att.placebo.j$se,
        att.placebo.j$CI.l,
        att.placebo.j$CI.u,
        att.placebo.j$P,
        att.placebo.bound
      )))
      colnames(est.placebo) <- c(
        "ATT.placebo",
        "S.E.",
        "CI.lower",
        "CI.upper",
        "p.value",
        "CI.lower(90%)",
        "CI.upper(90%)"
      )
    }

    ## carryover test
    if (!is.null(carryover.period) & carryoverTest == TRUE) {
      att.carryover <- out$att.carryover
      att.carryover.j <- jackknifed(
        att.carryover,
        att.carryover.boot,
        alpha,
        quantile.CI = quantile.CI
      )
      att.carryover.bound <- c(
        att.carryover + qnorm(alpha) * att.carryover.j$se,
        att.carryover + qnorm(1 - alpha) * att.carryover.j$se
      )

      est.carryover <- t(as.matrix(c(
        att.carryover,
        att.carryover.j$se,
        att.carryover.j$CI.l,
        att.carryover.j$CI.u,
        att.carryover.j$P,
        att.carryover.bound
      )))
      colnames(est.carryover) <- c(
        "ATT.carryover",
        "S.E.",
        "CI.lower",
        "CI.upper",
        "p.value",
        "CI.lower(90%)",
        "CI.upper(90%)"
      )
    }

    ## cohort effect
    est.group.out <- NULL
    if (!is.null(group)) {
      group.att.j <- jackknifed(
        group.att,
        group.att.boot,
        alpha,
        quantile.CI = quantile.CI
      )
      est.group.att <- cbind(
        group.att,
        group.att.j$se,
        group.att.j$CI.l,
        group.att.j$CI.u,
        group.att.j$P
      )
      colnames(est.group.att) <- c(
        "ATT",
        "S.E.",
        "CI.lower",
        "CI.upper",
        "p.value"
      )

      est.group.out <- list()
      for (sub.name in group.output.name) {
        subgroup.atts <- group.output.origin[[sub.name]]$att.on
        subgroup.atts.boot <- group.atts.boot[[sub.name]]
        subgroup.est.att <- NULL
        subgroup.att.bound <- NULL

        if (dim(subgroup.atts.boot)[1] > 0) {
          subgroup.att.j <- jackknifed(
            subgroup.atts,
            subgroup.atts.boot,
            alpha,
            quantile.CI = quantile.CI
          )
          subgroup.est.att <- cbind(
            subgroup.atts,
            subgroup.att.j$se,
            subgroup.att.j$CI.l,
            subgroup.att.j$CI.u,
            subgroup.att.j$P,
            group.output.origin[[sub.name]]$count.on
          )
          colnames(subgroup.est.att) <- c(
            "ATT",
            "S.E.",
            "CI.lower",
            "CI.upper",
            "p.value",
            "count"
          )
          rownames(subgroup.est.att) <- group.output.origin[[sub.name]]$time.on

          subgroup.att.bound <- cbind(
            subgroup.atts + qnorm(alpha) * subgroup.att.j$se,
            subgroup.atts + qnorm(1 - alpha) * subgroup.att.j$se
          )
          colnames(subgroup.att.bound) <- c("CI.lower", "CI.upper")
          rownames(subgroup.att.bound) <- group.output.origin[[
            sub.name
          ]]$time.on
        }

        subgroup.est.att.off <- NULL
        subgroup.att.off.bound <- NULL
        if (hasRevs == 1) {
          subgroup.atts.off <- group.output.origin[[sub.name]]$att.off
          subgroup.atts.off.boot <- group.atts.off.boot[[sub.name]]
          if (dim(subgroup.atts.off.boot)[1] > 0) {
            subgroup.att.off.j <- jackknifed(
              subgroup.atts.off,
              subgroup.atts.off.boot,
              alpha,
              quantile.CI = quantile.CI
            )
            subgroup.est.att.off <- cbind(
              subgroup.atts.off,
              subgroup.att.off.j$se,
              subgroup.att.off.j$CI.l,
              subgroup.att.off.j$CI.u,
              subgroup.att.off.j$P,
              group.output.origin[[sub.name]]$count.off
            )
            colnames(subgroup.est.att.off) <- c(
              "ATT",
              "S.E.",
              "CI.lower",
              "CI.upper",
              "p.value",
              "count"
            )
            rownames(subgroup.est.att.off) <- group.output.origin[[
              sub.name
            ]]$time.off

            subgroup.att.off.bound <- cbind(
              subgroup.atts.off + qnorm(alpha) * subgroup.att.off.j$se,
              subgroup.atts.off + qnorm(1 - alpha) * subgroup.att.off.j$se
            )
            colnames(subgroup.att.off.bound) <- c("CI.lower", "CI.upper")
            rownames(subgroup.att.off.bound) <- group.output.origin[[
              sub.name
            ]]$time.off
          }
        }

        subgroup.est.placebo <- NULL
        if (placeboTest) {
          subgroup.att.placebo <- group.output.origin[[sub.name]]$att.placebo
          if (length(subgroup.att.placebo) > 0) {
            subgroup.att.placebo.j <- jackknifed(
              subgroup.att.placebo,
              group.att.placebo.boot[[sub.name]],
              alpha,
              quantile.CI = quantile.CI
            )
            att.placebo.bound <- c(
              subgroup.att.placebo + qnorm(alpha) * subgroup.att.placebo.j$se,
              subgroup.att.placebo +
                qnorm(1 - alpha) * subgroup.att.placebo.j$se
            )

            subgroup.est.placebo <- t(as.matrix(c(
              subgroup.att.placebo,
              subgroup.att.placebo.j$se,
              subgroup.att.placebo.j$CI.l,
              subgroup.att.placebo.j$CI.u,
              subgroup.att.placebo.j$P,
              att.placebo.bound
            )))
            colnames(subgroup.est.placebo) <- c(
              "ATT.placebo",
              "S.E.",
              "CI.lower",
              "CI.upper",
              "p.value",
              "CI.lower(90%)",
              "CI.upper(90%)"
            )
          }
        }

        subgroup.est.carryover <- NULL
        if (carryoverTest) {
          subgroup.att.carryover <- group.output.origin[[
            sub.name
          ]]$att.carryover
          if (length(subgroup.att.carryover) > 0) {
            subgroup.att.carryover.j <- jackknifed(
              subgroup.att.carryover,
              group.att.carryover.boot[[sub.name]],
              alpha,
              quantile.CI = quantile.CI
            )
            att.carryover.bound <- c(
              subgroup.att.carryover +
                qnorm(alpha) * subgroup.att.carryover.j$se,
              subgroup.att.carryover +
                qnorm(1 - alpha) * subgroup.att.carryover.j$se
            )

            subgroup.est.carryover <- t(as.matrix(c(
              subgroup.att.carryover,
              subgroup.att.carryover.j$se,
              subgroup.att.carryover.j$CI.l,
              subgroup.att.carryover.j$CI.u,
              subgroup.att.carryover.j$P,
              att.carryover.bound
            )))
            colnames(subgroup.est.carryover) <- c(
              "ATT.carryover",
              "S.E.",
              "CI.lower",
              "CI.upper",
              "p.value",
              "CI.lower(90%)",
              "CI.upper(90%)"
            )
          }
        }

        est.group.out[[sub.name]] <- list(
          att.on = subgroup.est.att,
          att.on.bound = subgroup.att.bound,
          att.on.boot = group.atts.boot[[sub.name]],
          att.off = subgroup.est.att.off,
          att.off.bound = subgroup.att.off.bound,
          att.off.boot = group.atts.off.boot[[sub.name]],
          att.placebo = subgroup.est.placebo,
          att.carryover = subgroup.est.carryover
        )
      }
    }
  } else {
    ## Single source of truth for the parametric H0 -> H1 location shift
    ## downstream.  Used by every `quantile.CI == TRUE` branch in this
    ## section through the `.basic_ci_shifted()` / `.basic_ci_shifted_one()`
    ## helpers (defined near the top of this file).  See R/po-estimands.R
    ## commit b4e9fbf for the original shift fix on the estimand() side ---
    ## the helpers here apply the same shift to fect's built-in CI
    ## machinery so fit$est.* slots match estimand() byte-equally.
    .is_param <- isTRUE(vartype == "parametric")

    ## p-values for ci.method = "basic", one per row of `boots` (or one for a
    ## vector), to go with the basic intervals. Each is the p-value dual to
    ## the basic interval of the row's draws, .pvalue_basic_dual() (top of
    ## this file): p < alpha exactly when 0 is outside the (1 - alpha) basic
    ## interval, at every alpha. The rule sees the draws the interval uses.
    ## Case-bootstrap draws are centered at the estimate and go in as they
    ## are. Parametric draws of a treatment effect are simulated with no
    ## effect, so they are centered at zero: .basic_ci_shifted() recenters
    ## them at the estimate (the draws minus their mean, plus the estimate)
    ## before reflecting, and the p-value applies the dual rule to the draws
    ## recentered the same way. Coefficient draws of a parametric fit are
    ## simulated at the estimated coefficients, so the recentering barely
    ## moves them; it is applied all the same, to the interval and to the
    ## p-value. History: before 2.4.7 every basic p-value was get.pvalue(),
    ## the percentile rule, which goes with the percentile interval and can
    ## disagree with the basic interval printed beside it (on zero-centered
    ## parametric draws it gave about 1 whatever the estimate). #158 gave
    ## bootstrap fits the dual rule. Parametric fits then used a counting
    ## rule, twice the smaller share of the centered draws at or beyond the
    ## estimate, which agrees with the interval only up to the resolution
    ## 2 / nboots of the draws, so a row could print p = 0.05 beside a 95%
    ## interval that excludes 0; #169 gave them the dual rule on the shifted
    ## draws, and their coefficients too (those had kept get.pvalue()).
    .pvalue.basic <- function(theta, boots) {
      one <- if (.is_param) {
        function(th, b) .pvalue_basic_dual(th, b - mean(b, na.rm = TRUE) + th)
      } else {
        .pvalue_basic_dual
      }
      if (is.matrix(boots)) {
        return(vapply(seq_len(nrow(boots)), function(k) {
          one(theta[k], boots[k, ])
        }, numeric(1)))
      }
      one(theta, boots)
    }

    se.att <- apply(att.boot, 1, function(vec) sd(vec, na.rm = TRUE))
    if (quantile.CI == FALSE) {
      CI.att <- cbind(
        att - se.att * qnorm(1 - alpha / 2),
        att + se.att * qnorm(1 - alpha / 2)
      ) # normal approximation
      pvalue.att <- (1 - pnorm(abs(att / se.att))) * 2
    } else {
      CI.att <- .basic_ci_shifted(att, att.boot, alpha, .is_param)
      pvalue.att <- .pvalue.basic(att, att.boot)
    }

    #vcov.att <- cov(t(att.boot), use = "pairwise.complete.obs")
    vcov.att <- tryCatch(
      {
        cov(t(att.boot), use = "pairwise.complete.obs")
      },
      error = function(e) {
        NA
      }
    )
    # for equivalence test
    if (quantile.CI == FALSE) {
      att.bound <- cbind(
        att - se.att * qnorm(1 - alpha),
        att + se.att * qnorm(1 - alpha)
      ) # one-sided
    } else {
      att.bound <- .basic_ci_shifted(att, att.boot, 2 * alpha, .is_param)
    }

    colnames(att.bound) <- c("CI.lower", "CI.upper")
    rownames(att.bound) <- out$time
    est.att <- cbind(att, se.att, CI.att, pvalue.att, out$count)
    est.att90 <- cbind(att, se.att, att.bound, pvalue.att, out$count)
    colnames(est.att) <- c(
      "ATT",
      "S.E.",
      "CI.lower",
      "CI.upper",
      "p.value",
      "count"
    )
    colnames(est.att90) <- c(
      "ATT",
      "S.E.",
      "CI.lower",
      "CI.upper",
      "p.value",
      "count"
    )
    rownames(est.att) <- out$time
    rownames(est.att90) <- out$time

    if (hasRevs == 1) {
      se.att.off <- apply(att.off.boot, 1, function(vec) sd(vec, na.rm = TRUE))
      if (quantile.CI == FALSE) {
        CI.att.off <- cbind(
          att.off - se.att.off * qnorm(1 - alpha / 2),
          att.off + se.att.off * qnorm(1 - alpha / 2)
        )
        pvalue.att.off <- (1 - pnorm(abs(att.off / se.att.off))) * 2
      } else {
        CI.att.off <- .basic_ci_shifted(att.off, att.off.boot, alpha, .is_param)
        pvalue.att.off <- .pvalue.basic(att.off, att.off.boot)
      }

      #vcov.att.off <- cov(t(att.off.boot), use = "pairwise.complete.obs")
      vcov.att.off <- tryCatch(
        {
          cov(t(att.off.boot), use = "pairwise.complete.obs")
        },
        error = function(e) {
          NA
        }
      )

      est.att.off <- cbind(
        att.off,
        se.att.off,
        CI.att.off,
        pvalue.att.off,
        out$count.off
      )
      colnames(est.att.off) <- c(
        "ATT.OFF",
        "S.E.",
        "CI.lower",
        "CI.upper",
        "p.value",
        "count.off"
      )
      rownames(est.att.off) <- out$time.off
      # T0.off.l <- sum(out$time.off > 0)
      # norm.att.off.sq <- (att.off/se.att.off)^2
      # T0.off.p <- 1 - pchisq(sum(norm.att.off.sq[(length(out$time.off) - T0.off.l + 1):length(out$time.off)]), df = T0.off.l)
      if (quantile.CI == FALSE) {
        att.off.bound <- cbind(
          att.off - se.att.off * qnorm(1 - alpha),
          att.off + se.att.off * qnorm(1 - alpha)
        )
      } else {
        att.off.bound <- .basic_ci_shifted(att.off, att.off.boot, 2 * alpha, .is_param)
      }

      colnames(att.off.bound) <- c("CI.lower", "CI.upper")
      rownames(att.off.bound) <- out$time.off
    }

    if (!is.null(T.on.carry)) {
      se.carry.att <- apply(carry.att.boot, 1, function(vec) {
        sd(vec, na.rm = TRUE)
      })
      if (quantile.CI == FALSE) {
        CI.carry.att <- cbind(
          carry.att - se.carry.att * qnorm(1 - alpha / 2),
          carry.att + se.carry.att * qnorm(1 - alpha / 2)
        ) # normal approximation
        pvalue.carry.att <- (1 - pnorm(abs(carry.att / se.carry.att))) * 2
      } else {
        CI.carry.att <- .basic_ci_shifted(carry.att, carry.att.boot, alpha, .is_param)
        pvalue.carry.att <- .pvalue.basic(carry.att, carry.att.boot)
      }

      est.carry.att <- cbind(
        carry.att,
        se.carry.att,
        CI.carry.att,
        pvalue.carry.att
      )

      colnames(est.carry.att) <- c(
        "ATT",
        "S.E.",
        "CI.lower",
        "CI.upper",
        "p.value"
      )
      rownames(est.carry.att) <- carry.time
    }

    if (!is.null(balance.period)) {
      se.balance.att <- apply(balance.att.boot, 1, function(vec) {
        sd(vec, na.rm = TRUE)
      })
      if (quantile.CI == FALSE) {
        CI.balance.att <- cbind(
          balance.att - se.balance.att * qnorm(1 - alpha / 2),
          balance.att + se.balance.att * qnorm(1 - alpha / 2)
        )
        pvalue.balance.att <- (1 - pnorm(abs(balance.att / se.balance.att))) * 2
      } else {
        CI.balance.att <- .basic_ci_shifted(balance.att, balance.att.boot, alpha, .is_param)
        pvalue.balance.att <- .pvalue.basic(balance.att, balance.att.boot)
      }

      #vcov.balance.att <- cov(t(balance.att.boot), use = "pairwise.complete.obs")

      vcov.balance.att <- tryCatch(
        {
          cov(t(balance.att.boot), use = "pairwise.complete.obs")
        },
        error = function(e) {
          NA
        }
      )

      est.balance.att <- cbind(
        balance.att,
        se.balance.att,
        CI.balance.att,
        pvalue.balance.att,
        out$balance.count
      )
      colnames(est.balance.att) <- c(
        "ATT",
        "S.E.",
        "CI.lower",
        "CI.upper",
        "p.value",
        "count"
      )
      rownames(est.balance.att) <- out$balance.time

      se.balance.avg.att <- sd(balance.avg.att.boot, na.rm = TRUE)
      if (quantile.CI == FALSE) {
        CI.balance.avg.att <- c(
          balance.avg.att - se.balance.avg.att * qnorm(1 - alpha / 2),
          balance.avg.att + se.balance.avg.att * qnorm(1 - alpha / 2)
        )
        p.balance.avg.att <- (1 -
          pnorm(abs(balance.avg.att / se.balance.avg.att))) *
          2
      } else {
        CI.balance.avg.att <- .basic_ci_shifted_one(balance.avg.att,
                                                    balance.avg.att.boot,
                                                    alpha, .is_param)
        p.balance.avg.att <- .pvalue.basic(balance.avg.att, balance.avg.att.boot)
      }

      est.balance.avg <- t(as.matrix(c(
        balance.avg.att,
        se.balance.avg.att,
        CI.balance.avg.att,
        p.balance.avg.att
      )))
      colnames(est.balance.avg) <- c(
        "ATT.avg",
        "S.E.",
        "CI.lower",
        "CI.upper",
        "p.value"
      )
      if (quantile.CI == FALSE) {
        balance.att.bound <- cbind(
          balance.att - se.balance.att * qnorm(1 - alpha),
          balance.att + se.balance.att * qnorm(1 - alpha)
        )
      } else {
        balance.att.bound <- .basic_ci_shifted(balance.att, balance.att.boot,
                                               2 * alpha, .is_param)
      }

      colnames(balance.att.bound) <- c("CI.lower", "CI.upper")
      rownames(balance.att.bound) <- out$balance.time

      if (!is.null(placebo.period) & placeboTest == TRUE) {
        balance.att.placebo <- out$balance.att.placebo
        balance.se.placebo <- sd(balance.att.placebo.boot, na.rm = TRUE)
        if (quantile.CI == FALSE) {
          balance.CI.placebo <- c(
            balance.att.placebo - balance.se.placebo * qnorm(1 - alpha / 2),
            balance.att.placebo + balance.se.placebo * qnorm(1 - alpha / 2)
          )
          balance.CI.placebo.bound <- c(
            balance.att.placebo - balance.se.placebo * qnorm(1 - alpha),
            balance.att.placebo + balance.se.placebo * qnorm(1 - alpha)
          )
          balance.pvalue.placebo <- (1 -
            pnorm(abs(balance.att.placebo / balance.se.placebo))) *
            2
        } else {
          balance.CI.placebo <- .basic_ci_shifted_one(balance.att.placebo,
                                                      balance.att.placebo.boot,
                                                      alpha, .is_param)
          balance.CI.placebo.bound <- .basic_ci_shifted_one(balance.att.placebo,
                                                            balance.att.placebo.boot,
                                                            2 * alpha, .is_param)
          balance.pvalue.placebo <- .pvalue.basic(balance.att.placebo,
                                                 balance.att.placebo.boot)
        }

        est.balance.placebo <- t(as.matrix(c(
          balance.att.placebo,
          balance.se.placebo,
          balance.CI.placebo,
          balance.pvalue.placebo,
          balance.CI.placebo.bound
        )))
        colnames(est.balance.placebo) <- c(
          "ATT.placebo",
          "S.E.",
          "CI.lower",
          "CI.upper",
          "p.value",
          "CI.lower(90%)",
          "CI.upper(90%)"
        )
      }
    }

    if (!is.null(W)) {
      # att.avg.W.boot
      se.att.avg.W <- sd(att.avg.W.boot, na.rm = TRUE)
      if (quantile.CI == FALSE) {
        CI.att.avg.W <- c(
          att.avg.W - se.att.avg.W * qnorm(1 - alpha / 2),
          att.avg.W + se.att.avg.W * qnorm(1 - alpha / 2)
        )
        p.att.avg.W <- (1 - pnorm(abs(att.avg.W / se.att.avg.W))) * 2
      } else {
        CI.att.avg.W <- .basic_ci_shifted_one(att.avg.W, att.avg.W.boot,
                                               alpha, .is_param)
        p.att.avg.W <- .pvalue.basic(att.avg.W, att.avg.W.boot)
      }

      est.avg.W <- t(as.matrix(c(
        att.avg.W,
        se.att.avg.W,
        CI.att.avg.W,
        p.att.avg.W
      )))
      colnames(est.avg.W) <- c(
        "ATT.avg",
        "S.E.",
        "CI.lower",
        "CI.upper",
        "p.value"
      )

      # att.on.W.boot
      se.att.W <- apply(att.on.W.boot, 1, function(vec) sd(vec, na.rm = TRUE))
      if (quantile.CI == FALSE) {
        CI.att.W <- cbind(
          att.on.W - se.att.W * qnorm(1 - alpha / 2),
          att.on.W + se.att.W * qnorm(1 - alpha / 2)
        )
        att.W.bound <- cbind(
          att.on.W - se.att.W * qnorm(1 - alpha),
          att.on.W + se.att.W * qnorm(1 - alpha)
        )
        pvalue.att.W <- (1 - pnorm(abs(att.on.W / se.att.W))) * 2
      } else {
        CI.att.W   <- .basic_ci_shifted(att.on.W, att.on.W.boot, alpha,     .is_param)
        att.W.bound <- .basic_ci_shifted(att.on.W, att.on.W.boot, 2 * alpha, .is_param)
        pvalue.att.W <- .pvalue.basic(att.on.W, att.on.W.boot)
      }

      #vcov.att.W <- cov(t(att.on.W.boot), use = "pairwise.complete.obs")
      vcov.att.W <- tryCatch(
        {
          cov(t(att.on.W.boot), use = "pairwise.complete.obs")
        },
        error = function(e) {
          NA
        }
      )

      est.att.W <- cbind(
        att.on.W,
        se.att.W,
        CI.att.W,
        pvalue.att.W,
        count.on.W
      )
      colnames(est.att.W) <- c(
        "ATT",
        "S.E.",
        "CI.lower",
        "CI.upper",
        "p.value",
        "count"
      )
      rownames(est.att.W) <- time.on.W

      colnames(att.W.bound) <- c("CI.lower", "CI.upper")
      rownames(att.W.bound) <- time.on.W

      est.att90.W <- cbind(
        att.on.W,
        se.att.W,
        att.W.bound,
        pvalue.att.W,
        count.on.W
      )
      colnames(est.att90.W) <- c(
        "ATT",
        "S.E.",
        "CI.lower",
        "CI.upper",
        "p.value",
        "count"
      )
      rownames(est.att90.W) <- time.on.W

      if (!is.null(placebo.period) & placeboTest == TRUE) {
        # att.placebo.W.boot
        se.placebo.W <- sd(att.placebo.W.boot, na.rm = TRUE)
        if (quantile.CI == FALSE) {
          CI.placebo.W <- c(
            att.placebo.W - se.placebo.W * qnorm(1 - alpha / 2),
            att.placebo.W + se.placebo.W * qnorm(1 - alpha / 2)
          )
          CI.placebo.bound.W <- c(
            att.placebo.W - se.placebo.W * qnorm(1 - alpha),
            att.placebo.W + se.placebo.W * qnorm(1 - alpha)
          )
          pvalue.placebo.w <- (1 - pnorm(abs(att.placebo.W / se.placebo.W))) * 2
        } else {
          CI.placebo.W       <- .basic_ci_shifted_one(att.placebo.W, att.placebo.W.boot, alpha,     .is_param)
          CI.placebo.bound.W <- .basic_ci_shifted_one(att.placebo.W, att.placebo.W.boot, 2 * alpha, .is_param)
          pvalue.placebo.w <- .pvalue.basic(att.placebo.W, att.placebo.W.boot)
        }

        est.placebo.W <- t(as.matrix(c(
          att.placebo.W,
          se.placebo.W,
          CI.placebo.W,
          pvalue.placebo.w,
          CI.placebo.bound.W
        )))
        colnames(est.placebo.W) <- c(
          "ATT.placebo",
          "S.E.",
          "CI.lower",
          "CI.upper",
          "p.value",
          "CI.lower(90%)",
          "CI.upper(90%)"
        )
      }
      if (hasRevs == 1) {
        # att.off.W.boot
        se.att.off.W <- apply(att.off.W.boot, 1, function(vec) {
          sd(vec, na.rm = TRUE)
        })
        if (quantile.CI == FALSE) {
          CI.att.off.W <- cbind(
            att.off.W - se.att.off.W * qnorm(1 - alpha / 2),
            att.off.W + se.att.off.W * qnorm(1 - alpha / 2)
          )
          att.off.W.bound <- cbind(
            att.off.W - se.att.off.W * qnorm(1 - alpha),
            att.off.W + se.att.off.W * qnorm(1 - alpha)
          )
          pvalue.att.off.W <- (1 - pnorm(abs(att.off.W / se.att.off.W))) * 2
        } else {
          CI.att.off.W   <- .basic_ci_shifted(att.off.W, att.off.W.boot, alpha,     .is_param)
          att.off.W.bound <- .basic_ci_shifted(att.off.W, att.off.W.boot, 2 * alpha, .is_param)
          pvalue.att.off.W <- .pvalue.basic(att.off.W, att.off.W.boot)
        }

        #vcov.att.off.W <- cov(t(att.off.W.boot), use = "pairwise.complete.obs")
        vcov.att.off.W <- tryCatch(
          {
            cov(t(att.off.W.boot), use = "pairwise.complete.obs")
          },
          error = function(e) {
            NA
          }
        )

        est.att.off.W <- cbind(
          att.off.W,
          se.att.off.W,
          CI.att.off.W,
          pvalue.att.off.W,
          count.off.W
        )
        colnames(est.att.off.W) <- c(
          "ATT",
          "S.E.",
          "CI.lower",
          "CI.upper",
          "p.value",
          "count"
        )
        rownames(est.att.off.W) <- time.off.W
        colnames(att.off.W.bound) <- c("CI.lower", "CI.upper")
        rownames(att.off.W.bound) <- time.off.W

        if (!is.null(carryover.period) & carryoverTest == TRUE) {
          # att.carryover.W.boot
          se.carryover.W <- sd(att.carryover.W.boot, na.rm = TRUE)
          if (quantile.CI == FALSE) {
            CI.carryover.W <- c(
              att.carryover.W - se.carryover.W * qnorm(1 - alpha / 2),
              att.carryover.W + se.carryover.W * qnorm(1 - alpha / 2)
            )
            CI.carryover.bound.W <- c(
              att.carryover.W - se.carryover.W * qnorm(1 - alpha),
              att.carryover.W + se.carryover.W * qnorm(1 - alpha)
            )
            pvalue.carryover.w <- (1 -
              pnorm(abs(att.carryover.W / se.carryover.W))) *
              2
          } else {
            CI.carryover.W       <- .basic_ci_shifted_one(att.carryover.W, att.carryover.W.boot, alpha,     .is_param)
            CI.carryover.bound.W <- .basic_ci_shifted_one(att.carryover.W, att.carryover.W.boot, 2 * alpha, .is_param)
            pvalue.carryover.w <- .pvalue.basic(att.carryover.W, att.carryover.W.boot)
          }

          est.carryover.W <- t(as.matrix(c(
            att.carryover.W,
            se.carryover.W,
            CI.carryover.W,
            pvalue.carryover.w,
            CI.carryover.bound.W
          )))
          colnames(est.carryover.W) <- c(
            "ATT.carryover",
            "S.E.",
            "CI.lower",
            "CI.upper",
            "p.value",
            "CI.lower(90%)",
            "CI.upper(90%)"
          )
        }
      }
    }

    ## average (over time) ATT
    se.avg <- sd(att.avg.boot, na.rm = TRUE)
    if (quantile.CI == FALSE) {
      CI.avg <- c(
        att.avg - se.avg * qnorm(1 - alpha / 2),
        att.avg + se.avg * qnorm(1 - alpha / 2)
      )
      pvalue.avg <- (1 - pnorm(abs(att.avg / se.avg))) * 2
    } else {
      ## ci.method = "basic": reflected pivot interval (with parametric
      ## location shift via .basic_ci_shifted_one).  NOTE: the legacy
      ## quantile.CI = TRUE path here previously returned raw percentile
      ## quantiles (an inconsistency with the per-event-time block, which
      ## already used basic).  v2.4.2 standardizes on basic at both sites.
      CI.avg <- .basic_ci_shifted_one(att.avg, att.avg.boot, alpha, .is_param)
      pvalue.avg <- .pvalue.basic(att.avg, att.avg.boot)
    }

    est.avg <- t(as.matrix(c(att.avg, se.avg, CI.avg, pvalue.avg)))
    colnames(est.avg) <- c("ATT.avg", "S.E.", "CI.lower", "CI.upper", "p.value")

    se.avg.unit <- sd(att.avg.unit.boot, na.rm = TRUE)
    if (quantile.CI == FALSE) {
      CI.avg.unit <- c(
        att.avg.unit - se.avg.unit * qnorm(1 - alpha / 2),
        att.avg.unit + se.avg.unit * qnorm(1 - alpha / 2)
      )
      pvalue.avg.unit <- (1 - pnorm(abs(att.avg.unit / se.avg.unit))) * 2
    } else {
      CI.avg.unit <- .basic_ci_shifted_one(att.avg.unit, att.avg.unit.boot,
                                            alpha, .is_param)
      pvalue.avg.unit <- .pvalue.basic(att.avg.unit, att.avg.unit.boot)
    }

    est.avg.unit <- t(as.matrix(c(
      att.avg.unit,
      se.avg.unit,
      CI.avg.unit,
      pvalue.avg.unit
    )))
    colnames(est.avg.unit) <- c(
      "ATT.avg.unit",
      "S.E.",
      "CI.lower",
      "CI.upper",
      "p.value"
    )

    se.eff.calendar <- apply(calendar.eff.boot, 1, function(vec) {
      sd(vec, na.rm = TRUE)
    })
    if (quantile.CI == FALSE) {
      CI.eff.calendar <- cbind(
        calendar.eff - se.eff.calendar * qnorm(1 - alpha / 2),
        calendar.eff + se.eff.calendar * qnorm(1 - alpha / 2)
      )
      pvalue.eff.calendar <- (1 - pnorm(abs(calendar.eff / se.eff.calendar))) *
        2
    } else {
      CI.eff.calendar <- .basic_ci_shifted(calendar.eff, calendar.eff.boot,
                                            alpha, .is_param)
      pvalue.eff.calendar <- .pvalue.basic(calendar.eff, calendar.eff.boot)
    }
    est.eff.calendar <- cbind(
      calendar.eff,
      se.eff.calendar,
      CI.eff.calendar,
      pvalue.eff.calendar,
      calendar.N
    )
    colnames(est.eff.calendar) <- c(
      "ATT-calendar",
      "S.E.",
      "CI.lower",
      "CI.upper",
      "p.value",
      "count"
    )

    se.eff.calendar.fit <- apply(calendar.eff.fit.boot, 1, function(vec) {
      sd(vec, na.rm = TRUE)
    })
    if (quantile.CI == FALSE) {
      CI.eff.calendar.fit <- cbind(
        calendar.eff.fit - se.eff.calendar.fit * qnorm(1 - alpha / 2),
        calendar.eff.fit + se.eff.calendar.fit * qnorm(1 - alpha / 2)
      )
      pvalue.eff.calendar.fit <- (1 -
        pnorm(abs(calendar.eff.fit / se.eff.calendar.fit))) *
        2
    } else {
      CI.eff.calendar.fit <- .basic_ci_shifted(calendar.eff.fit,
                                                calendar.eff.fit.boot,
                                                alpha, .is_param)
      pvalue.eff.calendar.fit <- .pvalue.basic(calendar.eff.fit,
                                                calendar.eff.fit.boot)
    }
    est.eff.calendar.fit <- cbind(
      calendar.eff.fit,
      se.eff.calendar.fit,
      CI.eff.calendar.fit,
      pvalue.eff.calendar.fit,
      calendar.N
    )
    colnames(est.eff.calendar.fit) <- c(
      "ATT-calendar Fitted",
      "S.E.",
      "CI.lower",
      "CI.upper",
      "p.value",
      "count"
    )

    ## regression coefficents
    if (p > 0) {
      se.beta <- apply(beta.boot, 1, function(vec) sd(vec, na.rm = TRUE))
      if (quantile.CI == FALSE) {
        CI.beta <- cbind(
          c(beta) - se.beta * qnorm(1 - alpha / 2),
          c(beta) + se.beta * qnorm(1 - alpha / 2)
        )
        pvalue.beta <- (1 - pnorm(abs(beta / se.beta))) * 2
      } else {
        ## interval and p-value from the same draws, recentered at the
        ## estimate for a parametric fit (#169; before, the coefficients of
        ## a parametric fit kept the percentile p-value get.pvalue())
        CI.beta <- .basic_ci_shifted(c(beta), beta.boot, alpha, .is_param)
        pvalue.beta <- .pvalue.basic(c(beta), beta.boot)
      }
      est.beta <- cbind(c(beta), se.beta, CI.beta, pvalue.beta)
      colnames(est.beta) <- c("Coef", "S.E.", "CI.lower", "CI.upper", "p.value")

      if (binary == TRUE) {
        out$marginal[na.pos] <- NA
        se.marginal <- apply(marginal.boot, 1, function(vec) {
          sd(vec, na.rm = TRUE)
        })
        CI.marginal <- cbind(
          c(out$marginal) - se.marginal * qnorm(1 - alpha / 2),
          c(out$marginal) + se.marginal * qnorm(1 - alpha / 2)
        )
        pvalue.marginal <- (1 - pnorm(abs(out$marginal / se.marginal))) * 2
        est.marginal <- cbind(
          out$marginal,
          se.marginal,
          CI.marginal,
          pvalue.marginal
        )
        colnames(est.marginal) <- c(
          "marginal",
          "S.E.",
          "CI.lower",
          "CI.upper",
          "p.value"
        )
      }
    }

    ## placebo test
    if (!is.null(placebo.period) & placeboTest == TRUE) {
      att.placebo <- out$att.placebo
      se.placebo <- sd(att.placebo.boot, na.rm = TRUE)
      if (quantile.CI == FALSE) {
        CI.placebo <- c(
          att.placebo - se.placebo * qnorm(1 - alpha / 2),
          att.placebo + se.placebo * qnorm(1 - alpha / 2)
        )
        CI.placebo.bound <- c(
          att.placebo - se.placebo * qnorm(1 - alpha),
          att.placebo + se.placebo * qnorm(1 - alpha)
        )
        pvalue.placebo <- (1 - pnorm(abs(att.placebo / se.placebo))) * 2
      } else {
        CI.placebo       <- .basic_ci_shifted_one(att.placebo, att.placebo.boot, alpha,     .is_param)
        CI.placebo.bound <- .basic_ci_shifted_one(att.placebo, att.placebo.boot, 2 * alpha, .is_param)
        pvalue.placebo <- .pvalue.basic(att.placebo, att.placebo.boot)
      }

      est.placebo <- t(as.matrix(c(
        att.placebo,
        se.placebo,
        CI.placebo,
        pvalue.placebo,
        CI.placebo.bound
      )))
      colnames(est.placebo) <- c(
        "ATT.placebo",
        "S.E.",
        "CI.lower",
        "CI.upper",
        "p.value",
        "CI.lower(90%)",
        "CI.upper(90%)"
      )
    }

    ## carryover test
    if (!is.null(carryover.period) & carryoverTest == TRUE) {
      att.carryover <- out$att.carryover
      se.carryover <- sd(att.carryover.boot, na.rm = TRUE)
      if (quantile.CI == FALSE) {
        CI.carryover <- c(
          att.carryover - se.carryover * qnorm(1 - alpha / 2),
          att.carryover + se.carryover * qnorm(1 - alpha / 2)
        )
        CI.carryover.bound <- c(
          att.carryover - se.carryover * qnorm(1 - alpha),
          att.carryover + se.carryover * qnorm(1 - alpha)
        )
        pvalue.carryover <- (1 - pnorm(abs(att.carryover / se.carryover))) * 2
      } else {
        CI.carryover       <- .basic_ci_shifted_one(att.carryover, att.carryover.boot, alpha,     .is_param)
        CI.carryover.bound <- .basic_ci_shifted_one(att.carryover, att.carryover.boot, 2 * alpha, .is_param)
        pvalue.carryover <- .pvalue.basic(att.carryover, att.carryover.boot)
      }
      est.carryover <- t(as.matrix(c(
        att.carryover,
        se.carryover,
        CI.carryover,
        pvalue.carryover,
        CI.carryover.bound
      )))
      colnames(est.carryover) <- c(
        "ATT.carryover",
        "S.E.",
        "CI.lower",
        "CI.upper",
        "p.value",
        "CI.lower(90%)",
        "CI.upper(90%)"
      )
    }

    ## group effect
    if (!is.null(group)) {
      se.group.att <- apply(group.att.boot, 1, function(vec) {
        sd(vec, na.rm = TRUE)
      })
      ## normal interval under ci.method = "normal" (quantile.CI FALSE), as
      ## in every other slot (the test was inverted before 2.4.7)
      if (quantile.CI == FALSE) {
        CI.group.att <- cbind(
          c(out$group.att) - se.group.att * qnorm(1 - alpha / 2),
          c(out$group.att) + se.group.att * qnorm(1 - alpha / 2)
        )
        pvalue.group.att <- (1 - pnorm(abs(out$group.att / se.group.att))) * 2
      } else {
        CI.group.att <- .basic_ci_shifted(c(out$group.att), group.att.boot,
                                           alpha, .is_param)
        pvalue.group.att <- .pvalue.basic(c(out$group.att), group.att.boot)
      }

      est.group.att <- cbind(
        out$group.att,
        se.group.att,
        CI.group.att,
        pvalue.group.att
      )
      colnames(est.group.att) <- c(
        "ATT",
        "S.E.",
        "CI.lower",
        "CI.upper",
        "p.value"
      )

      est.group.out <- list()
      for (sub.name in group.output.name) {
        subgroup.atts <- group.output.origin[[sub.name]]$att.on
        subgroup.atts.boot <- group.atts.boot[[sub.name]]
        subgroup.est.att <- NULL
        subgroup.att.bound <- NULL
        if (dim(subgroup.atts.boot)[1] > 0) {
          subgroup.se.att <- apply(subgroup.atts.boot, 1, function(vec) {
            sd(vec, na.rm = TRUE)
          })
          if (quantile.CI == FALSE) {
            subgroup.CI.att <- cbind(
              subgroup.atts - subgroup.se.att * qnorm(1 - alpha / 2),
              subgroup.atts + subgroup.se.att * qnorm(1 - alpha / 2)
            )
            subgroup.pvalue.att <- (1 -
              pnorm(abs(subgroup.atts / subgroup.se.att))) *
              2
            subgroup.att.bound <- cbind(
              subgroup.atts - subgroup.se.att * qnorm(1 - alpha),
              subgroup.atts + subgroup.se.att * qnorm(1 - alpha)
            )
          } else {
            subgroup.CI.att   <- .basic_ci_shifted(subgroup.atts, subgroup.atts.boot, alpha,     .is_param)
            subgroup.pvalue.att <- .pvalue.basic(subgroup.atts, subgroup.atts.boot)
            subgroup.att.bound <- .basic_ci_shifted(subgroup.atts, subgroup.atts.boot, 2 * alpha, .is_param)
          }
          subgroup.est.att <- cbind(
            subgroup.atts,
            subgroup.se.att,
            subgroup.CI.att,
            subgroup.pvalue.att,
            group.output.origin[[sub.name]]$count.on
          )
          colnames(subgroup.est.att) <- c(
            "ATT",
            "S.E.",
            "CI.lower",
            "CI.upper",
            "p.value",
            "count"
          )
          rownames(subgroup.est.att) <- group.output.origin[[sub.name]]$time.on

          # for equivalence test
          colnames(subgroup.att.bound) <- c("CI.lower", "CI.upper")
          rownames(subgroup.att.bound) <- group.output.origin[[
            sub.name
          ]]$time.on
        }

        subgroup.att.off.bound <- NULL
        subgroup.est.att.off <- NULL
        if (hasRevs == 1) {
          subgroup.atts.off <- group.output.origin[[sub.name]]$att.off
          subgroup.atts.off.boot <- group.atts.off.boot[[sub.name]]

          if (dim(subgroup.atts.off.boot)[1] > 0) {
            subgroup.se.att.off <- apply(
              subgroup.atts.off.boot,
              1,
              function(vec) sd(vec, na.rm = TRUE)
            )
            if (quantile.CI == FALSE) {
              subgroup.CI.att.off <- cbind(
                subgroup.atts.off - subgroup.se.att.off * qnorm(1 - alpha / 2),
                subgroup.atts.off + subgroup.se.att.off * qnorm(1 - alpha / 2)
              )
              ## the normal p-value, as in the other normal branches
              ## (before 2.4.7 the percentile rule, get.pvalue())
              subgroup.pvalue.att.off <- (1 -
                pnorm(abs(subgroup.atts.off / subgroup.se.att.off))) *
                2
              subgroup.att.off.bound <- cbind(
                subgroup.atts.off - subgroup.se.att.off * qnorm(1 - alpha),
                subgroup.atts.off + subgroup.se.att.off * qnorm(1 - alpha)
              )
            } else {
              subgroup.CI.att.off <- .basic_ci_shifted(subgroup.atts.off,
                                                        subgroup.atts.off.boot,
                                                        alpha, .is_param)
              subgroup.pvalue.att.off <- .pvalue.basic(subgroup.atts.off,
                                                        subgroup.atts.off.boot)
              subgroup.att.off.bound <- .basic_ci_shifted(subgroup.atts.off,
                                                           subgroup.atts.off.boot,
                                                           2 * alpha, .is_param)
            }
            subgroup.est.att.off <- cbind(
              subgroup.atts.off,
              subgroup.se.att.off,
              subgroup.CI.att.off,
              subgroup.pvalue.att.off,
              group.output.origin[[sub.name]]$count.off
            )
            colnames(subgroup.est.att.off) <- c(
              "ATT.OFF",
              "S.E.",
              "CI.lower",
              "CI.upper",
              "p.value",
              "count.off"
            )
            rownames(subgroup.est.att.off) <- group.output.origin[[
              sub.name
            ]]$time.off

            colnames(subgroup.att.off.bound) <- c("CI.lower", "CI.upper")
            rownames(subgroup.att.off.bound) <- group.output.origin[[
              sub.name
            ]]$time.off
          }
        }

        ## placebo test
        subgroup.est.placebo <- NULL
        if (!is.null(placebo.period) & placeboTest == TRUE) {
          subgroup.att.placebo <- group.output.origin[[sub.name]]$att.placebo
          if (length(subgroup.att.placebo) > 0) {
            subgroup.se.placebo <- sd(
              group.att.placebo.boot[[sub.name]],
              na.rm = TRUE
            )
            if (quantile.CI == FALSE) {
              subgroup.CI.placebo <- c(
                subgroup.att.placebo -
                  subgroup.se.placebo * qnorm(1 - alpha / 2),
                subgroup.att.placebo +
                  subgroup.se.placebo * qnorm(1 - alpha / 2)
              )
              subgroup.CI.placebo.bound <- c(
                subgroup.att.placebo - subgroup.se.placebo * qnorm(1 - alpha),
                subgroup.att.placebo + subgroup.se.placebo * qnorm(1 - alpha)
              )
              subgroup.pvalue.placebo <- (1 -
                pnorm(abs(subgroup.att.placebo / subgroup.se.placebo))) *
                2
            } else {
              subgroup.CI.placebo       <- .basic_ci_shifted_one(subgroup.att.placebo,
                                                                  group.att.placebo.boot[[sub.name]],
                                                                  alpha, .is_param)
              subgroup.CI.placebo.bound <- .basic_ci_shifted_one(subgroup.att.placebo,
                                                                  group.att.placebo.boot[[sub.name]],
                                                                  2 * alpha, .is_param)
              subgroup.pvalue.placebo <- .pvalue.basic(subgroup.att.placebo,
                                                      group.att.placebo.boot[[sub.name]])
            }

            subgroup.est.placebo <- t(as.matrix(c(
              subgroup.att.placebo,
              subgroup.se.placebo,
              subgroup.CI.placebo,
              subgroup.pvalue.placebo,
              subgroup.CI.placebo.bound
            )))
            colnames(subgroup.est.placebo) <- c(
              "ATT.placebo",
              "S.E.",
              "CI.lower",
              "CI.upper",
              "p.value",
              "CI.lower(90%)",
              "CI.upper(90%)"
            )
          }
        }

        ## carryover test
        subgroup.est.carryover <- NULL
        if (!is.null(carryover.period) & carryoverTest == TRUE) {
          subgroup.att.carryover <- group.output.origin[[
            sub.name
          ]]$att.carryover
          if (length(subgroup.att.carryover) > 0) {
            subgroup.se.carryover <- sd(
              group.att.carryover.boot[[sub.name]],
              na.rm = TRUE
            )
            if (quantile.CI == FALSE) {
              subgroup.CI.carryover <- c(
                subgroup.att.carryover -
                  subgroup.se.carryover * qnorm(1 - alpha / 2),
                subgroup.att.carryover +
                  subgroup.se.carryover * qnorm(1 - alpha / 2)
              )
              subgroup.CI.carryover.bound <- c(
                subgroup.att.carryover -
                  subgroup.se.carryover * qnorm(1 - alpha),
                subgroup.att.carryover +
                  subgroup.se.carryover * qnorm(1 - alpha)
              )
              subgroup.pvalue.carryover <- (1 -
                pnorm(abs(subgroup.att.carryover / subgroup.se.carryover))) *
                2
            } else {
              subgroup.CI.carryover       <- .basic_ci_shifted_one(subgroup.att.carryover,
                                                                    group.att.carryover.boot[[sub.name]],
                                                                    alpha, .is_param)
              subgroup.CI.carryover.bound <- .basic_ci_shifted_one(subgroup.att.carryover,
                                                                    group.att.carryover.boot[[sub.name]],
                                                                    2 * alpha, .is_param)
              subgroup.pvalue.carryover <- .pvalue.basic(subgroup.att.carryover,
                                                        group.att.carryover.boot[[sub.name]])
            }

            subgroup.est.carryover <- t(as.matrix(c(
              subgroup.att.carryover,
              subgroup.se.carryover,
              subgroup.CI.carryover,
              subgroup.pvalue.carryover,
              subgroup.CI.carryover.bound
            )))
            colnames(subgroup.est.carryover) <- c(
              "ATT.carryover",
              "S.E.",
              "CI.lower",
              "CI.upper",
              "p.value",
              "CI.lower(90%)",
              "CI.upper(90%)"
            )
          }
        }

        est.group.out[[sub.name]] <- list(
          att.on = subgroup.est.att,
          att.on.bound = subgroup.att.bound,
          att.on.boot = group.atts.boot[[sub.name]],
          att.off = subgroup.est.att.off,
          att.off.bound = subgroup.att.off.bound,
          att.off.boot = group.atts.off.boot[[sub.name]],
          att.placebo = subgroup.est.placebo,
          att.carryover = subgroup.est.carryover
        )
      }
    }
  }

  ## storage
  ## When W is supplied AND aggregation should reflect those weights
  ## (W or W.agg supplied), route the W-weighted aggregations into the
  ## canonical slot names. When only W.est is supplied (W in fit only),
  ## the canonical aggregation stays unweighted. The fect.default() tail
  ## does the same role-gated routing for the per-method on/off/avg
  ## vectors.
  if (!is.null(W) && isTRUE(W.in.agg)) {
    est.avg      <- est.avg.W
    att.bound    <- att.W.bound
    att.avg.boot <- att.avg.W.boot
    est.att      <- est.att.W
    est.att90    <- est.att90.W
    att.boot     <- att.on.W.boot
    vcov.att     <- vcov.att.W
  }
  result <- list(
    est.avg = est.avg,
    att.bound = att.bound,
    att.avg.boot = att.avg.boot,
    est.avg.unit = est.avg.unit,
    att.avg.unit.boot = att.avg.unit.boot,
    est.eff.calendar = est.eff.calendar,
    est.eff.calendar.fit = est.eff.calendar.fit,
    est.att = est.att,
    est.att90 = est.att90,
    att.boot = att.boot,
    att.boot.original = att.boot.original,
    att.vcov = vcov.att,
    att.count.boot = att.count.boot,
    vartype = vartype,
    para.error = if (vartype == "parametric" && exists("para.error.resolved")) para.error.resolved else NULL,
    ## v2.4.8 (B1): replicates dropped as failed, and the Step-1 error pool
    ## check; read by fect.default() to build boot.diag
    n.boot.fail = n.fail,
    ## the periods with an effect that rests on one untreated unit (or
    ## cluster); fect.default() names them
    lone.period = which(rowSums(lone$why == 1L) > 0),
    lone.link = which(rowSums(lone$why == 2L) > 0),
    dloo.lone = dloo.tested$lone,
    boot.niter = boot.niter, # K4: per kept draw; read by fect.default(), then removed
    para.sim.check = if (vartype == "parametric" && exists("para.sim.check", inherits = FALSE)) para.sim.check else NULL
  )
  if (any(lone.fit)) result$lone.cells <- lone.fit
  if (keep.sims) {
    result = c(
      result,
      list(
        eff.boot = eff.boot,
        D.boot = D.boot,
        I.boot = I.boot,
        colnames.boot = colnames.boot
      ),
      if (!is.null(Y.boot.tr)) list(Y.boot.tr = Y.boot.tr)
    )
  }
  if (dloo) {
    ## Distinct keys so these raw per-replicate draws don't collide with the
    ## final `pre.att.boot` slot that default.R fills from them via .dloo_fill.
    result <- c(result, list(dloo.pre.att.boot = pre.att.boot,
                             dloo.pre.att.group.boot = pre.att.group.boot))
  }

  if (p > 0) {
    result <- c(result, list(beta.boot = beta.boot))
    result <- c(result, list(est.beta = est.beta))
    if (binary == TRUE) {
      result <- c(result, list(est.marginal = est.marginal))
    }
  }
  if (hasRevs == 1) {
    if (!is.null(W) && isTRUE(W.in.agg)) {
      est.att.off  <- est.att.off.W
      att.off.boot <- att.off.W.boot
      vcov.att.off <- vcov.att.off.W
      att.off.bound <- att.off.W.bound
    }
    result <- c(
      result,
      list(
        est.att.off = est.att.off,
        att.off.boot = att.off.boot,
        att.off.vcov = vcov.att.off,
        att.off.bound = att.off.bound,
        att.off.count.boot = att.off.count.boot
      )
    )
    if (keep.sims) {
      result <- c(result, list(eff.off.boot = eff.off.boot))
    }
  }
  if (!is.null(T.on.carry)) {
    result <- c(result, list(est.carry.att = est.carry.att))
  }

  if (!is.null(balance.period)) {
    result <- c(result, list(est.balance.att = est.balance.att))
    result <- c(result, list(est.balance.avg = est.balance.avg))
    result <- c(
      result,
      list(
        balance.att.bound = balance.att.bound,
        balance.att.vcov = vcov.balance.att,
        balance.att.boot = balance.att.boot,
        balance.count.boot = balance.count.boot
      )
    )
    if (!is.null(placebo.period) & placeboTest == TRUE) {
      result <- c(
        result,
        list(
          est.balance.placebo = est.balance.placebo,
          balance.att.placebo.boot = balance.att.placebo.boot
        )
      )
    }
  }
  if (!is.null(placebo.period) & placeboTest == TRUE) {
    if (!is.null(W) && isTRUE(W.in.agg)) {
      est.placebo       <- est.placebo.W
      att.placebo.boot  <- att.placebo.W.boot
    }
    result <- c(
      result,
      list(est.placebo = est.placebo, att.placebo.boot = att.placebo.boot)
    )
  }

  if (!is.null(carryover.period) & carryoverTest == TRUE) {
    if (!is.null(W) && isTRUE(W.in.agg)) {
      est.carryover       <- est.carryover.W
      att.carryover.boot  <- att.carryover.W.boot
    }
    result <- c(
      result,
      list(
        est.carryover = est.carryover,
        att.carryover.boot = att.carryover.boot
      )
    )
  }

  if (!is.null(group)) {
    result <- c(
      result,
      list(
        est.group.att = est.group.att,
        est.group.output = est.group.out
      )
    )
  }

  return(c(out, result))
} ## end of boot


## jackknife se
jackknifed <- function(
  x, ## ols estimates
  y,
  alpha,
  quantile.CI = FALSE,
  lost = FALSE ## some refits lost effects: the rows of y differ in their NAs
) {
  ## sub-sample ols estimates)

  p <- length(x)
  if (p == 0L) {
    ## no average to report, e.g. no unit with effects leaves treatment
    none <- numeric(0)
    return(list(se = none, CI.l = none, CI.u = none, P = none, vcov = matrix(0, 0, 0)))
  }
  N <- dim(y)[2] ## sample size

  X <- matrix(rep(c(x), N), p, N) * N
  Y <- X - y * (N - 1)

  Yvar <- apply(Y, 1, var, na.rm = TRUE)
  vn <- N - apply(is.na(y), 1, sum)

  Ysd <- sqrt(Yvar / vn) ## jackknife se

  vcov_matrix <- cov(t(Y), use = "pairwise.complete.obs")
  ## the same diagonal; with unequal counts, 1 / vn alone is not symmetric
  vcov_matrix <- if (lost) vcov_matrix / sqrt(outer(vn, vn)) else 1 / vn * vcov_matrix

  if (quantile.CI == FALSE) {
    CI.l <- Ysd * qnorm(alpha / 2) + c(x)
    CI.u <- Ysd * qnorm(1 - alpha / 2) + c(x)
  } else {
    CI <- t(apply(y, 1, function(vec) {
      quantile(vec, c(0.05 / 2, 1 - 0.05 / 2), na.rm = TRUE)
    }))
    CI.l <- CI[, 1]
    CI.u <- CI[, 2]
  }

  ## wald test
  P <- NULL
  for (i in 1:p) {
    subz <- pnorm(c(x)[i] / Ysd[i])
    P <- c(P, 2 * min(1 - subz, subz))
  }

  ## P <- 2 * min(1 - pnorm(c(x)/Ysd), pnorm(c(x)/Ysd))

  out <- list(se = Ysd, CI.l = CI.l, CI.u = CI.u, P = P, vcov = vcov_matrix)

  return(out)
}
