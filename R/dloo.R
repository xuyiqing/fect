###############################################################################
## Double leave-one-out (dloo) pre-trend placebos computed directly from
## the default in-sample (fect-default) imputation fit.
##
## These are INTERNAL helpers used by fect() when it is called with
## `dloo = TRUE` (and, optionally, `dloo.adjust = TRUE`). They are not
## exported. The user-facing surface is the pair of fect() flags, which mirror
## the existing `loo` flag: like `loo`, `dloo` fills the object's
## `pre.est.att` / `pre.att.bound` / `pre.att.boot` slots with corrected
## pre-treatment placebo estimates. Unlike `loo`, it does so WITHOUT re-fitting
## the imputation model --- everything is recovered in closed form from the
## in-sample fit (its `eff` matrix and the cohort sizes).
##
## Background (Li and Strezhnev, 2026, "Benchmarking parallel trends violations in
## regression imputation difference-in-differences").
##   fect's default pre-trend placebo is the in-sample TWFE residual
##   ATT^is_g(t) = Ybar[g,t] - Yhat0[g,t] at a pre-treatment control cell
##   (cohort g, period t < g). This carries an
##   *attenuation* bias (from structurally-zero / own-cohort comparisons) and a
##   *contamination* bias (under staggered adoption, from using early-adopting cohorts).
##
##   The double leave-one-out (dloo) estimator removes
##   both: for cohort g and pre-period t it drops the tested period t and
##   keeps only strictly-later-adopting (and never-treated) units as controls,
##
##     ATT^dloo_g(t) = 1 / ((g-2) N^(g)) *
##         sum_{g' > g} sum_{t' != t, t' < g} N_g'
##             ( Ybar[g,t] - Ybar[g,t'] - Ybar[g',t] + Ybar[g',t'] ),      (D)
##
##   where N^(g) = # units in cohorts adopting strictly after g, and g-1 is the
##   number of pre-treatment periods for cohort g (balanced panel).
##
##   Li and Strezhnev (2026) shows (D) is a fixed
##   LINEAR function of the per-cohort in-sample placebos that fect already
##   computes: because the unit/time fixed effects cancel in a DiD taken over
##   control cells, the 2x2 DiD of group-time means equals the 2x2 DiD of the
##   in-sample placebos, so no per-cell re-estimation is required. Equivalently:
##
##     ATT^dloo_g(t) = (g-1)/(g-2) * ( ATT^is_g(t)
##                       - (1/N^(g)) sum_{g' > g} N_g' ATT^is_g'(t) ).
##
##   We implement the algebraically identical form actually used below: an
##   average of the tested period t against the retained baseline periods,
##   written directly in terms of the in-sample placebos ATT^is_g(.). Each
##   bracketed quantity is the placebo at one period, decontaminated by the
##   N-weighted mean of the later-adopting controls (cohorts g' > g):
##
##     ATT^dloo_g(t) =
##         [ ATT^is_g(t)  - (1/N^(g)) sum_{g' > g} N_g' ATT^is_g'(t)  ]
##       - mean_{t' in B} [ ATT^is_g(t') - (1/N^(g)) sum_{g' > g} N_g' ATT^is_g'(t') ],
##
##   where B is the set of retained pre-treatment baseline periods of g (t' < g):
##   for dloo, B excludes the tested period t; for dloo.adjust, B keeps it (see
##   below).
##
##   Two reasons we average this way rather than applying the (g-1)/(g-2) closed
##   form directly: (i) no rescaling constant is ever formed, so it degrades
##   gracefully when a cohort has few baselines (a short B) instead of dividing
##   by g-2; and (ii) switching between dloo and dloo.adjust is just a change to
##   which periods are in B. This reproduces (D) exactly: because the in-sample
##   pre-period placebos sum to zero over t' < g, subtracting the leave-one-out
##   baseline mean rescales the tested-period term by (g-1)/(g-2), recovering the
##   closed form above.
##
## The dloo.adjust correction (Liu's "pre-treatment average" baseline).
## (Liu, "Cohort-Anchored Robust Inference for Event-Study with Staggered Adoption")
##   The *difference* of two dloo estimates over-states the period-to-period
##   change in the parallel-trends violation by the factor (g-1)/(g-2) (no
##   common baseline). Liu (2025) / Roth (2024) instead average over ALL
##   pre-treatment baselines including t' = t; the t' = t term is a mechanically
##   zero DiD, so this is exactly
##
##     ATT^avg_g(t) = ((g-2)/(g-1)) * ATT^dloo_g(t),
##
##   i.e. dloo with the tested period KEPT in the baseline set B. That is what
##   `dloo.adjust = TRUE` selects here --- a minimal change to which in-sample
##   estimates enter the aggregation (no rescaling constant is ever formed).
##   See the paper for the equality ATT^avg_g(t) - ATT^avg_g(t*) = the 2x2 DiD.
##
## Exactness. The overlay matches the literal "re-fit the imputation model on
## the restricted control pool per (cohort, period)" dloo to machine precision
## for a balanced control panel and additive two-way FE (method = "fe"). With
## latent factors / matrix completion the FE do not cleanly cancel; fect()
## stops before calling in that case.
##
## Covariates. In the DiD above the unit and time effects cancel, but X beta
## does not: X differs across the four cells. Two choices (fect's dloo.beta):
##
##   "common" (default, since 2.5.2): the fit's own beta. fit$eff already nets
##   out X beta-hat, so the overlay reads fit$eff exactly as without
##   covariates; Y and X are not passed here. This is the DiD of
##   Y - X beta-hat, i.e. the placebo of the imputation model that produces the
##   ATTs. The leave-one-out step targets the tested cell's pull on the unit and
##   time effects; its pull on beta-hat vanishes with the cell's leverage
##   (Li and Strezhnev, Appendix "Covariate adjustment"; issue #204). Each
##   bootstrap or jackknife replicate uses its own re-fitted beta.
##
##   "cohort" (the default in 2.4.6 to 2.5.1): for each (cohort g, tested
##   period t) estimate beta_(g,t) by two-way FE OLS on the same pool the
##   literal re-fit uses (cohort g at its pre-periods other than t; the
##   later-adopting / never-treated units at all periods before g), and take
##   the DiD of Y - X beta_(g,t). This equals the re-fit's placebo exactly, and
##   late control cells cannot move it. But it lets beta vary by cohort and
##   window in the placebos only, so when the common-beta model behind the ATTs
##   is wrong these placebos can stay flat (issue #204: ATT 3.48 against a
##   truth of 2, F test p = 0.10). beta_(g,t) has a closed form: the pool is
##   balanced except for one block (cohort g at period t); filling that block
##   with its own fitted values makes the panel balanced without changing the
##   fit (.dloo_fill_block), after which the usual two-way within
##   transformation applies. dloo.adjust uses the same beta_(g,t), so the
##   (g-2)/(g-1) relation to dloo holds with covariates too.
##
## Weights (Li & Strezhnev, Appendix, "Weighted imputation"). With weights the
## dloo placebo is the weighted average of its valid 2x2 DiDs,
##
##   ATT^dloo_g(t) = (1/S) sum_{h > g} sum_{s < g, s != t} V_hs DiD_g,t(h, s),
##   S = sum_{h > g} sum_{s < g, s != t} V_hs,
##
## with V_hs the total fit weight of comparison group h at period s. fect's
## fixed effects are unit effects, so the groups are units: every unit is its
## own group, and each 2x2 compares the same units at the same weights in both
## periods --- the tested cohort's units at their tested-period weights, each
## comparison unit at its baseline-period weight. Then the unit effects cancel
## within each unit, so the placebo is the same whether built from Y or from
## the in-sample residuals fit$eff (the paper's construction from the single
## fit), and the tested cell enters it only as the observed outcome.
##
## Roles: the comparison side and V use the fit weights (W.est, or W); the
## tested side and the aggregation over cohorts use the aggregation weights
## (W.agg, or W), as fect aggregates its in-sample placebos. With W both are
## the same weights.
##
## When each unit's share of its cohort's weight is the same in every period
## (no weights, unit weights w_i, w_i * l_s, or w_i * l_gs) the unit-level
## 2x2s add up to the paper's cohort-level formula, in weighted cohort means,
## and the code computes exactly that (it is the same arithmetic). If the
## weights factor as w_i * l_s:
##   * unit weights w_i: the unweighted results hold with N_g -> W_g, the
##     cohort's total weight;
##   * w_i * l_s: also (g-1) -> L_g = sum_{s<g} l_s, (g-2) -> L_g - l_t, so
##     ATT^dloo_g(t) = L_g W^(t) / ((L_g - l_t) W^(g)) * (ATT^is_g(t) - ...);
##   * the overlay equals the weighted re-fit on each restricted pool.
## When the shares change over time (weights w_it that do not factor), the
## cohort-level formula would also pick up the change in the cohort's weighted
## makeup, sum_i (pi_it - pi_is) alpha_i, which fect's unit-effects estimator
## never uses (it compares each unit with itself); the unit-level form drops
## it. The weighted re-fit and the closed forms then no longer equal the
## placebo. Only the fit weights matter for this: aggregation weights of any
## form keep the re-fit equality. So when the fit weights on the control cells
## do not factor as w_i * l_s (w_i * l_gs included), fect says so once
## (.dloo_weights_factor). dloo.adjust adds s = t to B: the extra 2x2 is 0, so
## it rescales dloo by S_{-t}/S_all, (L_g - l_t)/L_g under factored weights.
## With dloo.beta = "common" the fit's weighted beta is in fit$eff. With
## "cohort", beta_(g,t) is unweighted, so fect stops when the fit weights are
## unequal (use "common", or drop the fit weights).
###############################################################################


## ---------------------------------------------------------------------------
## Validate the (balanced, staggered) panel a fect fit must satisfy for the
## closed-form dloo overlay to be exact. Called both early in fect() (fail
## fast, before the expensive fit) and defensively here.
##
## Requirements, per Li & Strezhnev:
##   * staggered adoption / no reversal   -> checked via hasRevs upstream
##   * balanced panel with NO missing PRE-treatment cells (post-treatment
##     missingness is irrelevant to a pre-trend placebo, so it is allowed).
##
## D, I are TT x N matrices (treatment, inclusion). Returns TRUE invisibly if
## the pre-treatment panel is complete; otherwise a character string naming the
## violation (so the caller can stop() with a specific message).
## ---------------------------------------------------------------------------
.dloo_check_prebalance <- function(D, I) {
    TT <- nrow(D)
    N  <- ncol(D)
    ## cumulative treatment -> first-treated row per unit (Inf if never)
    for (i in seq_len(N)) {
        d <- D[, i]
        d[is.na(d)] <- 0
        wt <- which(d == 1)
        first <- if (length(wt) == 0) TT + 1L else min(wt)
        if (first <= 1L) next               # treated from period 1: no pre cells
        pre_rows <- seq_len(first - 1L)
        obs <- I[pre_rows, i]
        ## a pre-treatment cell is "missing" when it is not included (I != 1)
        if (any(is.na(obs)) || any(obs != 1)) {
            return("unbalanced pre-treatment panel (a unit has a missing pre-treatment period)")
        }
    }
    invisible(TRUE)
}


## ---------------------------------------------------------------------------
## Pre-compute the (weight-independent) panel structure from a fitted, in-sample
## fect object: cohort labels, per-unit cohort index, the control-cell mask, the
## set of estimable (cohort, period) cells, and per-cohort event times.
## Mirrors the slots the object already carries (eff / D.dat / I.dat / rawtime).
##
## With covariates and dloo.beta = "cohort", pass the outcome and covariates the
## fit used: `Y` (TT x N)
## and `X` (TT x N x p), aligned with fit$eff's columns, and `scale` (fect's
## normalization constant, 1 if none) to return them to the units of fit$eff.
## The per-cell coefficients beta_(g,t) are then computed here (see header).
## ---------------------------------------------------------------------------
## `period.pos`: the rows' positions among all periods in the data, when the
## fit dropped some of them (NULL otherwise); fit$T.on is then used as well.
.dloo_prepare <- function(fit, controls = "not-yet-treated",
                          Y = NULL, X = NULL, scale = 1,
                          W = NULL, W.in.fit = FALSE, W.in.agg = FALSE,
                          period.pos = NULL) {

    eff     <- fit$eff
    D       <- fit$D.dat
    I       <- fit$I.dat
    TT      <- nrow(eff)
    N       <- ncol(eff)

    ## Work in ROW-INDEX time, not calendar time. fect's time axis is unique and
    ## sorted (default.R builds tname via unique(sort(.))), so ranks are an
    ## order-preserving relabelling: every use below is a comparison (which(t < g)),
    ## a lookup (match(g, .)) or a difference (tcol - gcol + 1), all invariant to
    ## it. Two reasons to normalise rather than carry fit$rawtime:
    ##   * fect accepts Date and character time indices. vapply(., numeric(1))
    ##     below strips a Date's class, after which match(<numeric>, <Date>)
    ##     compares "12782" to "2000-12-31" and returns NA for every cell --- the
    ##     point estimates come back silently all-NA while the bootstrap path
    ##     (which already ranks) still fills the S.E. column.
    ##   * it makes this path byte-identical to .dloo_boot_draw's, which passes
    ##     seq_len(TT). The two must never disagree.
    ## The original calendar labels are kept for cell_cohort_label only.
    rawtime_orig <- fit$rawtime
    rawtime      <- if (is.null(period.pos)) seq_len(TT) else period.pos

    ## Control (= not-treated, observed) cell mask.
    ctrl_mask <- (!is.na(I) & I == 1) & (!is.na(D) & D == 0)

    ## First-treated row per unit; Inf for never-treated. With dropped periods:
    ## the position of the start of treatment, which may be a dropped period.
    first_treat <- vapply(seq_len(N), function(i) {
        d <- D[, i]
        w <- which(!is.na(d) & d == 1)
        if (length(w) == 0) return(Inf)
        w <- min(w)
        if (is.null(period.pos)) rawtime[w] else rawtime[w] - fit$T.on[w, i] + 1
    }, numeric(1))

    cohorts    <- sort(unique(first_treat))            # incl. Inf if present
    n_cohorts  <- length(cohorts)
    cohort_idx <- match(first_treat, cohorts)          # per-unit index
    never_idx  <- which(!is.finite(cohorts))

    ## Enumerate (cohort, period) cells for treated cohorts with at least two
    ## pre-periods (the minimum for a dloo baseline). Cohorts with no
    ## later-adopting control pool are kept but evaluate to NA.
    ## NB: this >= 2 requirement is enforced here, so it applies to dloo.adjust
    ## too --- a single-pre-period cohort is excluded outright, NOT entered as
    ## the mechanically-zero placebo the dloo.adjust note below might suggest.
    ## fect() fails fast upstream if NO cohort clears this.
    treated_pos <- which(is.finite(cohorts))
    cohort_v <- integer(0); tcol_v <- integer(0)
    gcol_v <- integer(0); et_v <- numeric(0)
    for (gi in treated_pos) {
        g    <- cohorts[gi]
        gcol <- which(rawtime >= g)[1]
        pre  <- which(rawtime < g)
        if (length(pre) < 2) next
        for (tcol in pre) {
            cohort_v <- c(cohort_v, gi)
            tcol_v   <- c(tcol_v, tcol)
            gcol_v   <- c(gcol_v, gcol)
            et_v     <- c(et_v, rawtime[tcol] - g + 1)  # fect event time (T.on)
        }
    }

    ## Optional subgroup breakdown. fit$G is the TT x N group-code matrix
    ## (constant within unit, aligned to eff's columns); fit$group maps codes to
    ## raw labels. We take one code per unit and index it into the sorted set of
    ## codes so the overlay can partition the (linear) per-unit dloo placebo by
    ## subgroup --- shared controls, exactly mirroring how fect's own group-wise
    ## ATT partitions the treated units of a single imputation fit.
    unit_group <- NULL; group_labels <- NULL
    if (!is.null(fit$G) && !is.null(fit$group)) {
        G  <- fit$G
        ug <- vapply(seq_len(N), function(i) {
            u <- unique(G[, i][!is.na(G[, i])])
            if (length(u) == 0) NA_real_ else u[1]
        }, numeric(1))
        map    <- fit$group                            # cols: rawgroup, newgroup
        codes  <- sort(unique(map$newgroup))
        group_labels <- as.character(map$rawgroup[match(codes, map$newgroup)])
        unit_group   <- match(ug, codes)               # per-unit index; NA if none
    }

    ## Weights (see header, "Weights"). `wfit` weights the comparison
    ## (later-adopting) units and the 2x2 terms; `wagg` weights the tested
    ## cohort's units and the aggregation over cohorts. Both are TT x N and
    ## equal to 1 for an unweighted fit.
    wfit <- .dloo_weight_matrix(W, W.in.fit, TT, N, ctrl_mask, "fit")
    wagg <- .dloo_weight_matrix(W, W.in.agg, TT, N, ctrl_mask, "aggregation")

    ## Covariate adjustment (see header): outcome and covariates in the units
    ## of fit$eff, plus one coefficient vector per (cohort, tested period) cell.
    Ycov <- Xcov <- cell_beta <- NULL
    if (!is.null(X) && length(dim(X)) == 3 && dim(X)[3] > 0) {
        if (is.null(Y) || !identical(dim(as.matrix(Y)), c(TT, N)) ||
            !identical(dim(X)[1:2], c(TT, N))) {
            stop("Internal error: the outcome and covariates passed to the ",
                 "dloo overlay do not match the fitted panel.", call. = FALSE)
        }
        Ycov <- as.matrix(Y) * scale
        Xcov <- X * scale
        ## beta_(g,t) is unweighted: fect stops before the fit when
        ## dloo.beta = "cohort" meets unequal fit weights (.dloo_equal_weights)
        if (isTRUE(W.in.fit) && !.dloo_equal_weights(wfit, ctrl_mask)) {
            stop("Internal error: dloo.beta = \"cohort\" with unequal fit ",
                 "weights reached the overlay.", call. = FALSE)
        }
        cell_beta <- .dloo_cell_betas(Ycov, Xcov, cohorts, cohort_idx,
                                      never_idx, controls, rawtime,
                                      cohort_v, tcol_v)
    }

    list(eff = eff, ctrl_mask = ctrl_mask, rawtime = rawtime,
         wfit = wfit, wagg = wagg,
         TT = TT, N = N, cohorts = cohorts, n_cohorts = n_cohorts,
         cohort_idx = cohort_idx, never_idx = never_idx,
         controls = controls,
         cell_cohort = cohort_v, cell_tcol = tcol_v,
         cell_event = et_v,
         cell_cohort_label = ifelse(is.finite(cohorts[cohort_v]),
                                    rawtime_orig[gcol_v], NA),
         unit_group = unit_group, group_labels = group_labels,
         Ycov = Ycov, Xcov = Xcov, cell_beta = cell_beta)
}


## ---------------------------------------------------------------------------
## The TT x N weight matrix for one role ("fit" or "aggregation"): the fit's
## weight matrix when that role is weighted, else all 1. Weights must be
## positive and finite on every control (untreated, observed) cell, since the
## overlay averages over all of them; elsewhere they are never read.
## ---------------------------------------------------------------------------
.dloo_weight_matrix <- function(W, use, TT, N, ctrl_mask, role) {
    if (!isTRUE(use) || is.null(W)) return(matrix(1, TT, N))
    W <- as.matrix(W)
    if (!identical(dim(W), c(TT, N))) {
        stop("Internal error: the weights passed to the dloo overlay do not ",
             "match the fitted panel.", call. = FALSE)
    }
    w_ctrl <- W[ctrl_mask]
    if (anyNA(w_ctrl) || any(!is.finite(w_ctrl)) || any(w_ctrl <= 0)) {
        stop("\"dloo\" needs positive, finite ", role, " weights on every ",
             "untreated observation.", call. = FALSE)
    }
    W[!ctrl_mask] <- 0
    W
}


## ---------------------------------------------------------------------------
## TRUE when the weights are the same on every control cell (an unweighted fit
## in all but scale).
## ---------------------------------------------------------------------------
.dloo_equal_weights <- function(W, ctrl_mask) {
    w <- W[ctrl_mask]
    w <- w[is.finite(w)]
    length(w) == 0 || max(w) - min(w) <= 1e-12 * max(abs(w))
}


## ---------------------------------------------------------------------------
## TRUE when the weights on the control cells split into a unit weight times a
## period weight, w_it = a_i * b_t (header, "Weights"). Then the overlay
## equals the weighted re-fit on each restricted pool; otherwise it does not.
## Control cells are pre-treatment prefixes (staggered adoption, balanced
## pre-treatment panel), so every unit's control periods lie within those of
## the unit treated last (or never): b_t is read from that unit, and each other
## unit must differ from it by a constant on the log scale.
## ---------------------------------------------------------------------------
.dloo_weights_factor <- function(W, ctrl_mask, tol = 1e-8) {
    W <- as.matrix(W)
    LW <- matrix(NA_real_, nrow(W), ncol(W))
    LW[ctrl_mask] <- log(W[ctrl_mask])
    if (any(!is.finite(LW[ctrl_mask]))) return(TRUE)  # left to the overlay's own check
    ref <- which.max(colSums(ctrl_mask))
    for (i in seq_len(ncol(W))) {
        rows <- which(ctrl_mask[, i])
        if (length(rows) < 2) next
        if (!all(ctrl_mask[rows, ref])) return(FALSE)
        d <- LW[rows, i] - LW[rows, ref]
        if (max(d) - min(d) > tol) return(FALSE)
    }
    TRUE
}


## ---------------------------------------------------------------------------
## Fill the one missing block of a balanced pool. `Z` is T_p x n (rows = the
## cohort's pre-periods, cols = pool units), `gmask` marks the tested cohort's
## columns and `tpos` the tested period's row. The tested cells are excluded
## from the fit; this replaces them by their two-way fitted values from the
## fit on the remaining cells. Those cells then have zero residual, so the
## two-way projection of the filled (balanced) panel equals the projection on
## the pool without them. The fill value solves
##   z_j = zbar_j. + zbar_.t - zbar_..   (means over the filled panel),
## which is linear in the unknowns; summing over the tested units first gives
## their total u in closed form, then each z_j.
## ---------------------------------------------------------------------------
.dloo_fill_block <- function(Z, gmask, tpos) {
    Tp <- nrow(Z)
    n  <- ncol(Z)
    nG <- sum(gmask)
    nL <- n - nG
    S_j <- colSums(Z[-tpos, gmask, drop = FALSE])   # tested units, other periods
    A   <- sum(Z[tpos, !gmask])                      # pool units at the tested period
    C   <- sum(Z[, !gmask]) + sum(S_j)               # total over the pool
    u   <- (sum(S_j) / Tp + nG * A / n - nG * C / (n * Tp)) /
        ((1 - 1 / Tp) * nL / n)
    Z[tpos, gmask] <- (S_j / Tp + (A + u) / n - (C + u) / (n * Tp)) /
        (1 - 1 / Tp)
    Z
}


## Two-way within transformation of a balanced T x n matrix.
.dloo_twoway_resid <- function(Z) {
    Z - outer(rowMeans(Z), rep(1, ncol(Z))) -
        outer(rep(1, nrow(Z)), colMeans(Z)) + mean(Z)
}


## ---------------------------------------------------------------------------
## beta_(g,t) for every enumerated cell: two-way FE OLS of Y on X over the
## pool of cohort g (its units at pre-periods other than t, plus the
## later-adopting / never-treated units at all pre-periods of g). Returns an
## ncell x p matrix; NA rows for cells without a control pool (those cells
## are NA in the overlay anyway). A covariate with no within variation in the
## pool (e.g. time-invariant) gets coefficient 0; its DiD is 0 too.
## ---------------------------------------------------------------------------
.dloo_cell_betas <- function(Ycov, Xcov, cohorts, cohort_idx, never_idx,
                             controls, rawtime, cell_cohort, cell_tcol) {
    p     <- dim(Xcov)[3]
    ncell <- length(cell_cohort)
    out   <- matrix(NA_real_, ncell, p)
    for (gi in unique(cell_cohort)) {
        g <- cohorts[gi]
        later_idx <- if (controls == "never-treated") never_idx else
                     which(cohorts > g)
        cols_G <- which(cohort_idx == gi)
        cols_L <- which(cohort_idx %in% later_idx)
        if (length(cols_L) == 0 || length(cols_G) == 0) next
        pre   <- which(rawtime < g)
        cols  <- c(cols_G, cols_L)
        gmask <- c(rep(TRUE, length(cols_G)), rep(FALSE, length(cols_L)))
        Yp    <- Ycov[pre, cols, drop = FALSE]
        Xp    <- lapply(seq_len(p), function(m) Xcov[pre, cols, m, drop = TRUE])
        Xp    <- lapply(Xp, function(x) matrix(x, length(pre), length(cols)))
        for (k in which(cell_cohort == gi)) {
            tpos <- match(cell_tcol[k], pre)
            ry <- c(.dloo_twoway_resid(.dloo_fill_block(Yp, gmask, tpos)))
            RX <- vapply(Xp, function(x)
                c(.dloo_twoway_resid(.dloo_fill_block(x, gmask, tpos))),
                numeric(length(ry)))
            RX <- matrix(RX, ncol = p)
            ## drop covariates without within variation in this pool
            raw_norm <- vapply(Xp, function(x) sqrt(sum(x^2)), numeric(1))
            ok <- sqrt(colSums(RX^2)) > 1e-10 * pmax(raw_norm, 1)
            b  <- rep(0, p)
            if (any(ok)) {
                bk <- qr.coef(qr(RX[, ok, drop = FALSE]), ry)
                bk[is.na(bk)] <- 0
                b[ok] <- bk
            }
            out[k, ] <- b
        }
    }
    out
}


## ---------------------------------------------------------------------------
## Evaluate the overlay. Returns the per-cell placebos and the event-study
## series aggregated over cohorts. `correct = TRUE` keeps the tested period in
## the baseline set B (Liu's pre-treatment-average / dloo.adjust);
## `correct = FALSE` drops it (the conventional dloo). Used both for the point
## estimate and for each bootstrap draw.
##
## Every 2x2 compares the same units at the same weights in both periods
## (header, "Weights"): the tested cohort's units at their tested-period
## weights (wagg), and each comparison cohort's units at their baseline-period
## weights (wfit). With E_c[a, b] = sum_{j in c} w_ja Z_jb / sum_{j in c} w_ja
## (weights from period a, outcome at period b),
##
##   ATT^dloo_g(t) = (1/S) sum_{h in L} sum_{s in B} V_hs
##       [ (A_g[t, t] - A_g[t, s]) - (C_h[s, t] - C_h[s, s]) ],
##   S = sum_{h in L} sum_{s in B} V_hs,  V_hs = sum_{j in h} w_js,
##
## A = E under wagg, C = E under wfit. This is the paper's weighted 2x2
## formula with every unit as its own group. When each unit's share of its
## cohort's weight is constant over periods (no weights, unit weights,
## w_i * l_s) E_c[a, b] is the cohort's cell mean at b for every a, and this
## is the paper's cohort-level formula: unweighted, V_hs = N_h and it is the
## closed form in the header.
## ---------------------------------------------------------------------------
## `need` (the `tested` of the evaluation of the fit) is given for a replicate: an
## event time is then missing when the replicate has a cohort that the fit tests
## there but cannot test it itself. The average of the cohorts that are left would
## be about other units than the estimate.
## With `by` (the unit or cluster of each column; the evaluation of the fit) it also
## returns the event times with a cohort whose only comparison is one unit. No
## refit shows that unit's error, so every replicate is missing there.
.dloo_eval <- function(prep, correct, need = NULL, by = NULL) {

    eff        <- prep$eff
    ctrl       <- prep$ctrl_mask
    cohorts    <- prep$cohorts
    n_cohorts  <- prep$n_cohorts
    cohort_idx <- prep$cohort_idx
    rawtime    <- prep$rawtime
    TT         <- prep$TT
    N          <- prep$N
    wfit       <- prep$wfit
    wagg       <- prep$wagg

    ## With dloo.beta = "cohort" the placebo is built from Y - X beta_(g,t)
    ## (header); otherwise from fit$eff. The overlay is linear, so each matrix
    ## in `mats` (Y and every covariate, or eff alone) is averaged separately
    ## and the pieces are combined with beta_(g,t) per cell.
    has_cov <- !is.null(prep$cell_beta)
    mats <- if (has_cov) {
        c(list(prep$Ycov),
          lapply(seq_len(dim(prep$Xcov)[3]),
                 function(m) matrix(prep$Xcov[, , m], TT, N)))
    } else {
        list(eff)
    }
    mats <- lapply(mats, function(Z) { Z[!ctrl] <- 0; Z })
    nm <- length(mats)

    ## E[a, b] over the units `cols` (TT x TT): weights from period a (wmat is
    ## 0 off the control cells, see .dloo_weight_matrix), outcome at period b.
    ## Only entries with a and b both pre-treatment for those units are read.
    cross_means <- function(Z, wmat, cols) {
        Wm  <- wmat[, cols, drop = FALSE]
        den <- rowSums(Wm)
        E   <- Wm %*% t(Z[, cols, drop = FALSE]) / den
        E[den <= 0, ] <- NA_real_
        E
    }

    ## Comparison side: every cohort's cross means and total weights under wfit.
    Cm <- vector("list", n_cohorts)
    V  <- matrix(0, n_cohorts, TT)
    for (ci in seq_len(n_cohorts)) {
        cols <- which(cohort_idx == ci)
        if (length(cols) == 0) next
        Cm[[ci]] <- lapply(mats, cross_means, wmat = wfit, cols = cols)
        V[ci, ]  <- rowSums(wfit[, cols, drop = FALSE])
    }

    ## Tested side: the cohort's (or a subgroup's) cross means under wagg.
    target_means <- function(cols) {
        lapply(mats, cross_means, wmat = wagg, cols = cols)
    }

    later_of <- function(gi) {
        if (prep$controls == "never-treated") prep$never_idx else
            which(cohorts > cohorts[gi])
    }

    ## Placebo for cell k from the tested units' cross means `A` (list over
    ## mats).
    cell_value <- function(k, A) {
        gi   <- prep$cell_cohort[k]
        tcol <- prep$cell_tcol[k]
        pre  <- which(rawtime < cohorts[gi])
        base <- if (correct) pre else setdiff(pre, tcol)
        L    <- later_of(gi)
        if (length(base) == 0 || length(L) == 0) return(NA_real_)
        if (has_cov && anyNA(prep$cell_beta[k, ])) return(NA_real_)
        Vl <- V[L, base, drop = FALSE]
        S  <- sum(Vl)
        if (!(S > 0)) return(NA_real_)
        cs <- colSums(Vl)                     # weight on each baseline period
        piece <- function(m) {
            a <- A[[m]][tcol, ]               # tested units at t's weights
            comp <- 0
            for (r in seq_along(L)) {
                Ch   <- Cm[[L[r]]][[m]]
                comp <- comp + sum(Vl[r, ] *
                    (Ch[cbind(base, tcol)] - Ch[cbind(base, base)]))
            }
            a[tcol] - sum(cs * a[base]) / S - comp / S
        }
        v <- piece(1)
        if (has_cov) {
            b <- prep$cell_beta[k, ]
            for (m in seq_along(b)) v <- v - b[m] * piece(m + 1)
        }
        v
    }

    ncell   <- length(prep$cell_cohort)
    val     <- rep(NA_real_, ncell)
    wcell   <- rep(NA_real_, ncell)           # tested cohort's wagg at t
    ncell_u <- rep(0, ncell)                  # its number of units
    A_cache <- vector("list", n_cohorts)
    for (k in seq_len(ncell)) {
        gi   <- prep$cell_cohort[k]
        cols <- which(cohort_idx == gi)
        if (is.null(A_cache[[gi]])) A_cache[[gi]] <- target_means(cols)
        val[k]     <- cell_value(k, A_cache[[gi]])
        wcell[k]   <- sum(wagg[prep$cell_tcol[k], cols])
        ncell_u[k] <- length(cols)
    }

    ## Aggregate over cohorts at each pre-treatment event time, each cohort
    ## weighted by its aggregation weight at the tested period (its size,
    ## unweighted) --- as fect aggregates its in-sample placebos.
    ets <- sort(unique(prep$cell_event))
    key  <- paste(cohorts[prep$cell_cohort], prep$cell_event)
    lost <- is.na(val) & key %in% need$cells
    one <- rep(FALSE, ncell)
    if (!is.null(by)) {
        one <- vapply(prep$cell_cohort, function(gi) {
            length(unique(by[cohort_idx %in% later_of(gi)])) == 1L
        }, logical(1)) & !is.na(val)
    }
    att <- vapply(ets, function(et) {
        sel <- prep$cell_event == et & !is.na(val)
        if (!any(sel) || et %in% need$lone || any(lost & prep$cell_event == et)) {
            return(NA_real_)
        }
        sum(wcell[sel] * val[sel]) / sum(wcell[sel])
    }, numeric(1))
    n.units <- vapply(ets, function(et) {
        sel <- prep$cell_event == et & !is.na(val)
        sum(ncell_u[sel])
    }, numeric(1))

    ## Optional subgroup breakdown: the same placebo with the tested cohort's
    ## means taken over the subgroup's units only (shared comparison cohorts),
    ## aggregated with the subgroup's own weights at the tested period. The
    ## tested side is a weighted mean over units at those same weights, so the
    ## subgroups add back up to the pooled series exactly.
    group_att <- NULL; group_count <- NULL; gkey <- glone <- NULL
    if (!is.null(prep$unit_group)) {
        ng   <- length(prep$group_labels)
        nets <- length(ets)
        gnum <- matrix(0, ng, nets); gden <- matrix(0, ng, nets)
        gcnt <- matrix(0, ng, nets)
        glost <- matrix(FALSE, ng, nets)
        gkey  <- character(0)
        G_cache <- list()
        for (k in seq_len(ncell)) {
            gi  <- prep$cell_cohort[k]
            eti <- match(prep$cell_event[k], ets)
            for (grp in seq_len(ng)) {
                cols <- which(cohort_idx == gi & !is.na(prep$unit_group) &
                              prep$unit_group == grp)
                if (length(cols) == 0) next
                at <- paste(gi, grp)
                if (is.null(G_cache[[at]])) G_cache[[at]] <- target_means(cols)
                v <- cell_value(k, G_cache[[at]])
                key.g <- paste(prep$group_labels[grp], key[k])
                if (is.na(v)) {
                    if (key.g %in% need$group.cells) glost[grp, eti] <- TRUE
                    next
                }
                gkey <- c(gkey, key.g)
                if (one[k]) glone <- c(glone, paste(prep$group_labels[grp], ets[eti]))
                wk <- sum(wagg[prep$cell_tcol[k], cols])
                gnum[grp, eti] <- gnum[grp, eti] + wk * v
                gden[grp, eti] <- gden[grp, eti] + wk
                gcnt[grp, eti] <- gcnt[grp, eti] + length(cols)
            }
        }
        gone <- outer(prep$group_labels, ets, paste) %in% need$group.lone
        group_att   <- ifelse(gden > 0 & !glost & !gone, gnum / gden, NA_real_)
        group_count <- gcnt
        rownames(group_att) <- rownames(group_count) <- prep$group_labels
        colnames(group_att) <- colnames(group_count) <- ets
    }

    list(event.time = ets, att = att, n.units = n.units, cell.att = val,
         group_att = group_att, group_count = group_count,
         group_labels = prep$group_labels,
         tested = list(cells = key[!is.na(val)], group.cells = gkey,
                       lone = sort(unique(prep$cell_event[one])), group.lone = glone))
}


## ---------------------------------------------------------------------------
## Per-replicate dloo draw, evaluated INSIDE fect's own bootstrap loop
## (`fect_boot`). Given one case-resampled replicate's panel --- eff / D / I on
## the resampled columns, plus the resampled group codes `G` --- it returns the
## pooled pre-trend vector aligned to `pre.term` and, when grouped, the per-group
## matrix (rows = sorted group codes, cols = pre.term). Because fect_boot calls
## this per replicate and keeps only the returned (small) vectors, inference
## rides the native resampling with no separate resampler and without retaining
## the full TT x N x nboots panels (no keep.sims needed). With covariates and
## dloo.beta = "cohort" the replicate's Y and X are passed too, so beta_(g,t) is
## re-estimated on the replicate's own pools.
## ---------------------------------------------------------------------------
.dloo_boot_draw <- function(eff, D, I, rawtime, group.map, G,
                            controls, correct, pre.term,
                            Y = NULL, X = NULL, scale = 1,
                            W = NULL, W.in.fit = FALSE, W.in.agg = FALSE,
                            period.pos = NULL, T.on = NULL, need = NULL,
                            by = NULL) {
    pseudo <- list(eff = eff, D.dat = D, I.dat = I, rawtime = rawtime,
                   group = group.map, G = G, T.on = T.on)
    prep <- .dloo_prepare(pseudo, controls, Y = Y, X = X, scale = scale,
                          W = W, W.in.fit = W.in.fit, W.in.agg = W.in.agg,
                          period.pos = period.pos)
    ev   <- .dloo_eval(prep, correct, need, by)
    pos  <- match(pre.term, ev$event.time)
    list(att       = ev$att[pos],
         group_att = if (!is.null(ev$group_att))
                         ev$group_att[, pos, drop = FALSE] else NULL,
         tested    = ev$tested)
}


## ---------------------------------------------------------------------------
## Top-level: build the fect-format pre-treatment placebo slots (indexed by the
## object's own pre-treatment event times `fit$time[fit$time <= 0]`) from the
## dloo overlay. The point estimate is the deterministic overlay on the fitted
## object; inference is taken from fect's OWN bootstrap: `fect_boot` has already
## applied `.dloo_boot_draw` to each case-resampled replicate and handed back the
## draws (`boot.pre`, and per group `boot.pre.group`). We only turn those draws
## into SEs/CIs here, so the slots are drop-in compatible with the existing `loo`
## machinery (plot, print, diagtest).
##
##   pre.est.att  : matrix, rows = pre.term, cols
##                  ATT, S.E., CI.lower, CI.upper, p.value, count.on
##   pre.att.bound: matrix, rows = pre.term, cols CI.lower, CI.upper (one-sided,
##                  used by the equivalence test)
##   pre.att.boot : matrix, rows = pre.term, cols = surviving replicates
##
## `dloo.adjust = TRUE` selects Liu's pre-treatment-average baseline. SEs are
## normal-approximation (matching fect's default ci.method = "normal").
##
##   boot.pre       : matrix, rows = pre.term, cols = surviving replicates
##   boot.pre.group : array [n_group x length(pre.term) x replicates] or NULL,
##                    group rows aligned to `pt$group_labels`.
##   Y, X, scale    : the fitted outcome and covariates (fits with covariates
##                    and dloo.beta = "cohort" only), passed on to .dloo_prepare().
## ---------------------------------------------------------------------------
.dloo_fill <- function(fit,
                       dloo.adjust    = FALSE,
                       alpha          = 0.05,
                       controls       = "not-yet-treated",
                       quantile.CI    = FALSE,
                       vartype        = "bootstrap",
                       boot.pre       = NULL,
                       boot.pre.group = NULL,
                       Y              = NULL,
                       X              = NULL,
                       scale          = 1,
                       W              = NULL,
                       W.in.fit       = FALSE,
                       W.in.agg       = FALSE,
                       period.pos     = NULL) {

    prep <- .dloo_prepare(fit, controls, Y = Y, X = X, scale = scale,
                          W = W, W.in.fit = W.in.fit, W.in.agg = W.in.agg,
                          period.pos = period.pos)

    ## Point estimate, aligned to the object's pre.term.
    pt <- .dloo_eval(prep, dloo.adjust)

    pre.term <- fit$time[fit$time <= 0]
    pre.term <- sort(pre.term)
    pos <- match(pre.term, pt$event.time)
    att   <- pt$att[pos]
    count <- pt$n.units[pos]

    ## Per-subgroup point estimates, aligned to pre.term. Populated only when the
    ## fit carried a `group` breakdown.
    has_group  <- !is.null(pt$group_att)
    grp_labels <- pt$group_labels
    if (has_group) {
        att.group   <- pt$group_att[, pos, drop = FALSE]
        count.group <- pt$group_count[, pos, drop = FALSE]
    }

    if (is.null(boot.pre)) {
        stop("dloo inference requires the native bootstrap draws ",
             "(from fect_boot). None were supplied.", call. = FALSE)
    }
    ## boot.pre rows already correspond to pre.term (fect_boot aligned them).
    boot <- boot.pre

    ## Assemble the fect-format placebo triple (pre.est.att / pre.att.bound /
    ## pre.att.boot) from a point-estimate series, its bootstrap draws and cell
    ## counts. CIs / bounds / p-values follow EXACTLY what fect_boot uses for its
    ## own est.att (so dloo matches `loo`): jackknife-pseudovalue SEs under
    ## vartype = "jackknife"; otherwise sd-of-draws with either normal-approx
    ## (quantile.CI = FALSE, the default) or basic bootstrap CIs
    ## (quantile.CI = TRUE, via .basic_ci_shifted / an empirical two-sided
    ## p-value). Shared by the pooled series and each subgroup.
    .boot_pvalue <- function(vec) {          # mirrors fect_boot's get.pvalue
        ok <- !is.na(vec) & !is.nan(vec)
        n  <- sum(ok)
        if (n == 0) return(NA_real_)
        a <- sum(vec[ok] >= 0) / n * 2
        b <- sum(vec[ok] <= 0) / n * 2
        min(min(a, b), 1)
    }
    .assemble <- function(att, boot, count, terms = pre.term) {
        if (identical(vartype, "jackknife")) {
            j  <- jackknifed(att, boot, alpha, quantile.CI = quantile.CI)
            se <- j$se; ci.lower <- j$CI.l; ci.upper <- j$CI.u; p.value <- j$P
            bd.lower <- att + stats::qnorm(alpha) * se
            bd.upper <- att + stats::qnorm(1 - alpha) * se
        } else {
            is_param <- identical(vartype, "parametric")
            se <- apply(boot, 1, stats::sd, na.rm = TRUE)
            if (!isTRUE(quantile.CI)) {
                ci.lower <- att - se * stats::qnorm(1 - alpha / 2)
                ci.upper <- att + se * stats::qnorm(1 - alpha / 2)
                p.value  <- 2 * (1 - stats::pnorm(abs(att / se)))
                bd.lower <- att - se * stats::qnorm(1 - alpha)   # one-sided
                bd.upper <- att + se * stats::qnorm(1 - alpha)
            } else {
                cm <- .basic_ci_shifted(att, boot, alpha, is_param)
                ci.lower <- cm[, 1]; ci.upper <- cm[, 2]
                ## bootstrap: the p-value dual to the basic interval, as
                ## fect_boot() gives est.att (2.4.7)
                p.value  <- if (is_param) {
                    apply(boot, 1, .boot_pvalue)
                } else {
                    vapply(seq_along(att), function(k) {
                        .pvalue_basic_dual(att[k], boot[k, ])
                    }, numeric(1))
                }
                bm <- .basic_ci_shifted(att, boot, 2 * alpha, is_param)
                bd.lower <- bm[, 1]; bd.upper <- bm[, 2]
            }
        }
        pre.est.att <- cbind(att, se, ci.lower, ci.upper, p.value, count)
        colnames(pre.est.att) <- c("ATT", "S.E.", "CI.lower", "CI.upper",
                                   "p.value", "count.on")
        rownames(pre.est.att) <- terms
        pre.att.bound <- cbind(bd.lower, bd.upper)
        colnames(pre.att.bound) <- c("CI.lower", "CI.upper")
        rownames(pre.att.bound) <- terms
        rownames(boot) <- terms
        list(pre.est.att = pre.est.att, pre.att.bound = pre.att.bound,
             pre.att.boot = boot)
    }

    pooled <- .assemble(att, boot, count)

    ## Per-subgroup slots, keyed by raw group label, mirroring the `loo`
    ## contract (list of pre.est.att / pre.att.bound / pre.att.boot per group)
    ## so they view through plot(fit, loo = TRUE, show.group = ...).
    ##
    ## Each subgroup is built on ITS OWN event-time axis, not the pooled one --
    ## exactly as `loo` does. A subgroup only spans event times its own cohorts
    ## reach: a subgroup made of cohort 6 has no cell at event time -6, so
    ## carrying the pooled axis would advertise rows that cannot exist, and
    ## plot()'s `which(t1 == t0[1])` (against the subgroup's own att.on axis)
    ## would return integer(0) and error with "argument of length 0". Note this
    ## only bites when the group correlates with adoption timing -- region,
    ## sector, state -- which is the usual reason to group at all.
    ##
    ## `keep` is always contiguous and ends at 0: each cohort contributes the
    ## run {1-g+1, ..., 0}, so a union over a subgroup's cohorts is the run of
    ## its latest-adopting cohort.
    pre.est.group.output <- NULL
    if (has_group && !is.null(boot.pre.group)) {
        pre.est.group.output <- stats::setNames(
            lapply(seq_along(grp_labels), function(gi) {
                keep <- which(count.group[gi, ] > 0 & !is.na(att.group[gi, ]))
                if (length(keep) == 0) return(NULL)
                .assemble(att.group[gi, keep],
                          matrix(boot.pre.group[gi, keep, ],
                                 nrow = length(keep)),
                          count.group[gi, keep],
                          terms = pre.term[keep])
            }),
            grp_labels)
    }

    list(pre.est.att   = pooled$pre.est.att,
         pre.att.bound = pooled$pre.att.bound,
         pre.att.boot  = pooled$pre.att.boot,
         pre.est.group.output = pre.est.group.output,
         pre.term      = pre.term)
}
