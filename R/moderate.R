## Effect modification, negative control and causal moderation with a
## moderator (2.5.3). Follows Zhang, Qin and Xu, "Moderated DID": imputation
## with moderator-specific period fixed effects, aggregation of the gaps,
## held-out-period diagnostics and inverse-GPS weighting.
##
##   fect(..., moderator = "M")   the fit, with moderator-specific period
##                                effects (cfe backend); keeps the cells
##   fect_moderate(out)           EM in levels, contrasts, slope and curve
##   fect_pb(out)                 held-out gaps: parallel bias plot, Wald,
##                                equivalence and flatness tests
##   fect_cm(out, gps = ~ H)      causal moderation: inverse-GPS weights
##
## The refits use the exact least-squares engine in R/moderate-engine.R.

## ------------------------------------------------------------------ ##
## fect(..., moderator = ): set up the moderator, fit, keep the cells
## ------------------------------------------------------------------ ##

.fect_moderator_fit <- function(mc, env, data, moderator, moderator.fe,
                                moderator.fix) {
    ev <- function(a, default = NULL) {
        if (is.null(mc[[a]])) return(default)
        eval(mc[[a]], env)
    }
    Y <- ev("Y"); D <- ev("D"); X <- ev("X"); index <- ev("index")
    method <- ev("method", "fe"); cm <- ev("cm", FALSE)
    W <- ev("W"); W.est <- ev("W.est"); W.agg <- ev("W.agg")
    tcf <- ev("time.component.from", "notyettreated")
    cl.arg <- ev("cl")
    Zarg <- ev("Z")
    if (!is.data.frame(data)) data <- as.data.frame(data)
    if (!is.character(moderator) || length(moderator) != 1L) {
        stop("\"moderator\" must be one column name.", call. = FALSE)
    }
    if (!moderator %in% colnames(data)) {
        stop("variable \"", moderator, "\" (moderator) is not in the data set.",
             call. = FALSE)
    }
    if (!is.character(moderator.fe) || length(moderator.fe) != 1L ||
        !moderator.fe %in% c("specific", "common")) {
        stop("\"moderator.fe\" must be \"specific\" or \"common\".", call. = FALSE)
    }
    if (!isTRUE(moderator.fix) && !isFALSE(moderator.fix)) {
        stop("\"moderator.fix\" must be TRUE or FALSE.", call. = FALSE)
    }
    if (!identical(method, "fe")) {
        stop("\"moderator\" works with method = \"fe\" in this version: the ",
             "first stage has unit effects, moderator-specific period effects ",
             "and covariates.", call. = FALSE)
    }
    if (isTRUE(ev("binary", FALSE))) {
        stop("\"moderator\" does not support binary = TRUE in this version: ",
             "the first stage is linear.", call. = FALSE)
    }
    if (isTRUE(cm)) {
        stop("\"moderator\" and \"cm = TRUE\" are two routes to moderation; use ",
             "one. For causal moderation with a moderator, see fect_cm().",
             call. = FALSE)
    }
    if (!is.null(W) || !is.null(W.est) || !is.null(W.agg)) {
        stop("\"moderator\" does not support weights in this version.",
             call. = FALSE)
    }
    if (!identical(tcf, "notyettreated")) {
        stop("\"moderator\" requires time.component.from = \"notyettreated\".",
             call. = FALSE)
    }
    if (length(index) != 2L) {
        stop("\"moderator\" requires index = c(unit, time) without extra ",
             "fixed-effect columns.", call. = FALSE)
    }
    if (moderator %in% c(Y, D, X, index)) {
        stop("The moderator cannot be the outcome, the treatment, a covariate ",
             "or an index column.", call. = FALSE)
    }
    if (!is.null(Zarg)) {
        stop("\"moderator\" cannot be combined with Z in this version.",
             call. = FALSE)
    }
    force.arg <- ev("force", "two-way")
    if (!(identical(force.arg, "two-way") || identical(force.arg, 3) || identical(force.arg, 3L))) {
        stop("\"moderator\" requires force = \"two-way\": the moderation tools refit ",
             "unit and period effects.", call. = FALSE)
    }
    if (!is.null(ev("carryover.rm")) || !is.null(ev("carryover.period"))) {
        stop("\"moderator\" cannot be combined with carryover.rm or carryover.period ",
             "in this version; drop the post-spell periods from the data instead.",
             call. = FALSE)
    }
    uid <- data[[index[1]]]; tid <- data[[index[2]]]
    if (anyNA(uid) || anyNA(tid)) {
        stop("Missing values in index.", call. = FALSE)
    }
    if (!is.numeric(tid)) {
        stop("\"moderator\" needs a numeric time index (convert \"", index[2],
             "\" to numbers in time order).", call. = FALSE)
    }
    Mraw <- data[[moderator]]
    if (is.factor(Mraw) || is.character(Mraw) || is.logical(Mraw)) {
        type <- "discrete"
    } else if (is.numeric(Mraw)) {
        type <- if (length(unique(Mraw[!is.na(Mraw)])) <= 2L) "discrete" else "continuous"
    } else {
        stop("The moderator must be numeric, logical, a factor or character.",
             call. = FALSE)
    }
    Dv <- data[[D]]
    ## each unit's moderator: the last non-missing value before its first
    ## treated period (Route 1); never-treated units: the last value
    o <- order(uid, tid)
    uo <- uid[o]; to <- tid[o]; Do <- Dv[o]; Mo <- Mraw[o]
    first.tr <- tapply(ifelse(!is.na(Do) & Do == 1, to, NA), uo,
                       function(v) if (all(is.na(v))) NA else min(v, na.rm = TRUE))
    ft <- first.tr[as.character(uo)]
    pre.row <- (is.na(ft) | to < ft) & !is.na(Mo)
    units <- unique(uo)
    keyM <- function(v) if (is.factor(v)) as.character(v) else v
    Mpre <- Mo[pre.row]; upre <- uo[pre.row]
    last.pre <- tapply(seq_along(Mpre), upre, max)
    Munit <- rep(NA, length(units)); names(Munit) <- as.character(units)
    Munit <- keyM(Mpre)[last.pre][match(as.character(units), names(last.pre))]
    ## units with no pre-treatment value: their first non-missing value
    miss <- is.na(Munit)
    if (any(miss)) {
        okM <- !is.na(Mo)
        firstv <- tapply(seq_along(Mo)[okM], uo[okM], min)
        fv <- keyM(Mo)[firstv]
        Munit[miss] <- fv[match(as.character(units[miss]), names(firstv))]
    }
    names(Munit) <- as.character(units)
    varies <- tapply(keyM(Mpre), upre, function(v) length(unique(v)) > 1L)
    n.vary <- sum(varies, na.rm = TRUE)
    if (n.vary > 0 && isTRUE(moderator.fix)) {
        message("The moderator varies before treatment within ", n.vary,
                " unit(s); each unit's moderator is fixed at its last ",
                "pre-treatment value.")
    }
    if (any(is.na(Munit))) {
        stop("The moderator is missing in every period of some units.",
             call. = FALSE)
    }
    d2 <- data
    if (isTRUE(moderator.fix)) {
        d2$.fect_mod <- Munit[as.character(uid)]
    } else {
        if (anyNA(Mraw)) {
            stop("With moderator.fix = FALSE the moderator must not be missing.",
                 call. = FALSE)
        }
        d2$.fect_mod <- Mraw
    }
    if (type == "discrete") {
        lev <- if (is.factor(Mraw)) {
            levels(Mraw)[levels(Mraw) %in% unique(as.character(d2$.fect_mod))]
        } else sort(unique(d2$.fect_mod))
        if (length(lev) < 2L) {
            stop("The moderator takes one value after fixing it within units.",
                 call. = FALSE)
        }
        d2$.fect_mod <- as.character(d2$.fect_mod)
        lev <- as.character(lev)
    } else {
        lev <- NULL
    }
    ## the fect() fit
    mc2 <- mc
    mc2[[1]] <- fect.default
    mc2$moderator <- NULL; mc2$moderator.fe <- NULL; mc2$moderator.fix <- NULL
    mc2$formula <- NULL
    mc2$Y <- Y; mc2$D <- D; mc2$index <- index
    Xfit <- X
    period.fx <- "common"
    Xmain <- FALSE
    if (moderator.fe == "specific") {
        if (type == "discrete") {
            d2$.fect_modtime <- paste(d2$.fect_mod, tid, sep = ":")
            mc2$index <- c(index, ".fect_modtime")
            period.fx <- "specific"
        } else if (isTRUE(moderator.fix)) {
            mc2$Z <- ".fect_mod"
            period.fx <- "linear"
        } else {
            ## moderator varies within units: period dummies times M as
            ## covariates, and M's main effect
            tu <- sort(unique(tid))
            nm <- character(0)
            for (j in seq_along(tu)[-1]) {
                v <- paste0(".fect_modt", j)
                d2[[v]] <- d2$.fect_mod * (tid == tu[j])
                nm <- c(nm, v)
            }
            d2$.fect_modmain <- d2$.fect_mod
            Xfit <- c(X, ".fect_modmain", nm)
            period.fx <- "linear"
            Xmain <- TRUE
        }
        if (period.fx %in% c("specific") || (period.fx == "linear" && isTRUE(moderator.fix))) {
            mc2$method <- "cfe"
            mc2$r <- 0
            if (is.null(ev("CV"))) mc2$CV <- FALSE
        }
    }
    mc2$X <- Xfit
    mc2$data <- d2
    ## the fit is a two-way fixed-effects fit: keep fe's min.T0 of 1 on the
    ## cfe route (whose default is 5), so the cells match the model
    if (is.null(ev("min.T0"))) mc2$min.T0 <- 1
    out <- eval(mc2, env)
    ## cells for the refits: units kept by fect(), complete rows
    keep <- as.character(uid) %in% as.character(out$id) & !is.na(data[[Y]]) &
        !is.na(Dv)
    if (!is.null(X)) keep <- keep & stats::complete.cases(data[, X, drop = FALSE])
    tu <- sort(unique(tid[keep]))
    ids <- out$id
    cells <- list(
        u = match(as.character(uid[keep]), as.character(ids)),
        t = match(tid[keep], tu),
        y = as.numeric(data[[Y]][keep]),
        D = as.integer(Dv[keep]),
        X = if (is.null(X)) NULL else as.matrix(data[keep, X, drop = FALSE]),
        N = length(ids), TT = length(tu)
    )
    if (any(!cells$D %in% c(0L, 1L))) {
        stop("The treatment must be 0/1.", call. = FALSE)
    }
    if (type == "discrete") {
        cells$g <- match(d2$.fect_mod[keep], lev)
        cells$m <- cells$g - 1
        cells$G <- length(lev)
    } else {
        cells$m <- as.numeric(d2$.fect_mod[keep])
        cells$g <- rep(1L, sum(keep))
        cells$G <- 1L
    }
    ## event times, and periods since a spell ended, count every period in the
    ## data. A row without an outcome has no cell, but
    ## the rows after it are still numbered from the start (or the end) of the
    ## spell, as in fit$T.on. With na.rm = TRUE they differ: the fit does not see
    ## the treatment in the rows it removes
    known <- as.character(uid) %in% as.character(ids) & !is.na(Dv)
    path <- list(u = match(as.character(uid[known]), as.character(ids)),
                 t = match(tid[known], sort(unique(tid))), D = as.integer(Dv[known]))
    cells$rel <- .mod_event_time(path)[keep[known]]
    path$D <- 1L - path$D
    cells$after <- .mod_event_time(path)[keep[known]]
    cells$after[cells$D == 1L] <- NA_integer_
    ## M is centred at its full-sample mean in every refit (bootstrap draws
    ## included), as in the paper's code
    cells$mcenter <- mean(cells$m)
    cells$vary <- type == "discrete" &&
        any(tapply(cells$g, cells$u, function(v) length(unique(v)) > 1L))
    ## cluster of each unit
    clus <- NULL
    if (!is.null(cl.arg) && !isFALSE(cl.arg) && !identical(cl.arg, index[1])) {
        cv <- data[[cl.arg]][keep]
        chk <- tapply(as.character(cv), cells$u, function(v) length(unique(v)))
        if (any(chk > 1)) {
            stop("Units must be nested in clusters (\"cl\").", call. = FALSE)
        }
        clus <- as.character(cv)[match(seq_len(cells$N), cells$u)]
    }
    Mu <- if (type == "discrete") lev[cells$g[match(seq_len(cells$N), cells$u)]] else
        cells$m[match(seq_len(cells$N), cells$u)]
    out$moderator <- list(
        name = moderator, type = type, levels = lev, fe = moderator.fe,
        fix = moderator.fix, period.fx = period.fx, Xmain = Xmain,
        cells = cells, id = ids, time = tu, unit.M = Mu, cluster = clus,
        index = index, Y = Y, D = D, X = X, n.vary = n.vary
    )
    out
}

## ------------------------------------------------------------------ ##
## Helpers
## ------------------------------------------------------------------ ##

.mod_check <- function(x) {
    if (!inherits(x, "fect") || is.null(x$moderator)) {
        stop("Fit the model with fect(..., moderator = \"M\") first.",
             call. = FALSE)
    }
    x$moderator
}


.mod_epan <- function(u) ifelse(abs(u) <= 1, 0.75 * (1 - u^2), 0)
.mod_bw <- function(m) 2.34 * stats::sd(m) * length(m)^(-1 / 5)
.mod_loclin <- function(m, g, grid, h) {
    vapply(grid, function(m0) {
        kw <- .mod_epan((m - m0) / h)
        if (sum(kw > 0) < 3) return(NA_real_)
        x <- m - m0
        s0 <- sum(kw); s1 <- sum(kw * x); s2 <- sum(kw * x^2)
        t0 <- sum(kw * g); t1 <- sum(kw * x * g)
        den <- s0 * s2 - s1^2
        if (abs(den) < 1e-10 * s0^2) return(t0 / s0)
        (s2 * t0 - s1 * t1) / den
    }, numeric(1))
}
## local-linear slope at each u0 (NA where fewer than 3 points get weight)
.mod_locslope <- function(m, g, u0, h) {
    vapply(u0, function(m0) {
        U <- (m - m0) / h
        kw <- .mod_epan(U)
        if (sum(kw > 0) < 3) return(NA_real_)
        s0 <- sum(kw); s1 <- sum(kw * U); s2 <- sum(kw * U^2)
        t0 <- sum(kw * g); t1 <- sum(kw * U * g)
        den <- s0 * s2 - s1^2
        if (abs(den) < 1e-10 * s0^2) return(NA_real_)
        (s0 * t1 - s1 * t0) / den / h
    }, numeric(1))
}
.mod_ols <- function(x, y) stats::cov(x, y) / stats::var(x)
## the average of the local-linear slope over cells with M in [a, b]
.mod_avgslope <- function(m, g, a, b) {
    h <- .mod_bw(m)
    W <- m >= a & m <= b
    uM <- sort(unique(m[W]))
    if (!length(uM)) return(NA_real_)
    cnt <- as.vector(table(factor(m[W], levels = uM)))
    sum(cnt * .mod_locslope(m, g, uM, h)) / sum(cnt)
}

## contrast of group means of gaps g between levels (target vs reference)
## for discrete, the least-squares slope for continuous. `w`: weights.
.mod_q <- function(g, cl, idx, type, ref = 1L, tgt = 2L, w = NULL) {
    if (type == "continuous") {
        if (!is.null(w)) {
            m <- cl$m[idx]
            return(stats::cov.wt(cbind(m, g[idx]), wt = w / sum(w))$cov[1, 2] /
                       stats::cov.wt(cbind(m), wt = w / sum(w))$cov[1, 1])
        }
        return(.mod_ols(cl$m[idx], g[idx]))
    }
    gg <- cl$g[idx]
    if (is.null(w)) {
        mean(g[idx][gg == tgt]) - mean(g[idx][gg == ref])
    } else {
        ww <- w
        sum((ww * g[idx])[gg == tgt]) / sum(ww[gg == tgt]) -
            sum((ww * g[idx])[gg == ref]) / sum(ww[gg == ref])
    }
}

## standardized contrast over strata kappa among cells idx: common weights
## (pooled shares of the two groups' cells, strata where both appear) or
## the target group's shares (negative control)
.mod_std <- function(g, cl, idx, kappa, ref, tgt, weights = c("pooled", "target")) {
    weights <- match.arg(weights)
    gg <- cl$g[idx]; kk <- as.character(kappa[idx]); gv <- g[idx]
    sel <- gg %in% c(ref, tgt)
    gg <- gg[sel]; kk <- kk[sel]; gv <- gv[sel]
    m1 <- tapply(gv[gg == tgt], kk[gg == tgt], mean)
    m0 <- tapply(gv[gg == ref], kk[gg == ref], mean)
    both <- intersect(names(m1), names(m0))
    if (!length(both)) return(NA_real_)
    if (weights == "pooled") {
        n <- table(kk[kk %in% both])
    } else {
        n <- table(kk[gg == tgt & kk %in% both])
    }
    p <- as.numeric(n) / sum(n); names(p) <- names(n)
    sum(p * (m1[names(p)] - m0[names(p)]))
}

## resampled cell list from a vector of unit indices (with repeats);
## each draw position becomes its own unit
.mod_resample <- function(cl, units, unit.rows) {
    rows <- unlist(unit.rows[units], use.names = FALSE)
    nu <- lengths(unit.rows[units])
    out <- cl
    for (v in c("t", "y", "D", "g", "m", "rel", "gc", "after")) {
        if (!is.null(cl[[v]])) out[[v]] <- cl[[v]][rows]
    }
    if (!is.null(cl$X)) out$X <- cl$X[rows, , drop = FALSE]
    out$u <- rep.int(seq_along(units), nu)
    out$N <- length(units)
    for (v in names(cl$extra)) {
        e <- cl$extra[[v]]
        out$extra[[v]] <- if (is.matrix(e)) e[rows, , drop = FALSE] else e[rows]
    }
    out$rows <- rows
    out
}

## the replicate draws: a list of unit-index vectors. Bootstrap: units are
## resampled with replacement, or whole clusters, or within strata.
## Jackknife: each replicate leaves out one unit, or one whole cluster.
.mod_draws <- function(mo, nboots, seed, cluster, strata, boot.units,
                       vartype = "bootstrap") {
    N <- mo$cells$N
    if (vartype == "jackknife") {
        if (!is.null(boot.units)) {
            stop("\"boot.units\" sets bootstrap draws; it cannot be used with ",
                 "vartype = \"jackknife\".", call. = FALSE)
        }
        if (!is.null(strata)) {
            message("The jackknife leaves out one unit or cluster at a time; ",
                    "the bootstrap strata are not used.")
        }
        clus <- if (!is.null(cluster)) .mod_unit_vec(mo, cluster, "cl") else mo$cluster
        crow <- if (!is.null(clus)) split(seq_len(N), clus) else as.list(seq_len(N))
        if (length(crow) < 3L) {
            stop("vartype = \"jackknife\" needs at least 3 units or clusters.",
                 call. = FALSE)
        }
        if (length(crow) > 1000L) {
            message("vartype = \"jackknife\" refits every stage once per ",
                    if (!is.null(clus)) "cluster" else "unit", ": ", length(crow),
                    " refits. The bootstrap may be faster.")
        }
        return(lapply(seq_along(crow), function(j) unlist(crow[-j], use.names = FALSE)))
    }
    if (!is.null(boot.units)) {
        if (!is.list(boot.units)) {
            stop("\"boot.units\" must be a list of vectors of unit ids.", call. = FALSE)
        }
        return(lapply(boot.units, function(v) {
            ix <- match(as.character(v), as.character(mo$id))
            if (anyNA(ix)) stop("\"boot.units\" has ids that are not in the fit.",
                                call. = FALSE)
            ix
        }))
    }
    if (!is.null(seed)) set.seed(seed)
    clus <- if (!is.null(cluster)) .mod_unit_vec(mo, cluster, "cl") else mo$cluster
    st <- if (!is.null(strata)) .mod_unit_vec(mo, strata, "strata") else NULL
    if (!is.null(clus)) {
        crow <- split(seq_len(N), clus)
        NC <- length(crow)
        return(lapply(seq_len(nboots), function(b) {
            s <- sample.int(NC, NC, replace = TRUE)
            unlist(crow[s], use.names = FALSE)
        }))
    }
    if (!is.null(st)) {
        srow <- split(seq_len(N), st)
        return(lapply(seq_len(nboots), function(b) {
            unlist(lapply(srow, function(ix) ix[sample.int(length(ix), length(ix), replace = TRUE)]),
                   use.names = FALSE)
        }))
    }
    lapply(seq_len(nboots), function(b) sample.int(N, N, replace = TRUE))
}

## a unit-level vector given as a vector named by unit id
.mod_unit_vec <- function(mo, v, what) {
    if (is.null(names(v))) {
        stop("\"", what, "\" must be a vector named by unit id.", call. = FALSE)
    }
    out <- v[as.character(mo$id)]
    if (anyNA(out)) stop("\"", what, "\" is missing for some units.", call. = FALSE)
    as.character(out)
}

## a cell-level vector given as a data frame with the two index columns
## and one value column
.mod_cell_vec <- function(mo, df, what) {
    if (!is.data.frame(df) || !all(mo$index %in% names(df)) || ncol(df) < 3) {
        stop("\"", what, "\" must be a data frame with the columns ",
             paste(mo$index, collapse = " and "), " and a value column.", call. = FALSE)
    }
    vcol <- setdiff(names(df), mo$index)[1]
    cl <- mo$cells
    key.c <- paste(mo$id[cl$u], mo$time[cl$t], sep = "\r")
    key.d <- paste(df[[mo$index[1]]], df[[mo$index[2]]], sep = "\r")
    df[[vcol]][match(key.c, key.d)]
}

.mod_lapply <- function(X, FUN, cores) {
    if (is.null(cores)) cores <- 1L
    if (cores > 1L && .Platform$OS.type != "windows") {
        parallel::mclapply(X, FUN, mc.cores = cores, mc.preschedule = TRUE)
    } else {
        lapply(X, FUN)
    }
}

.mod_ci <- function(v, alpha) {
    v <- v[is.finite(v)]
    if (!length(v)) return(c(NA_real_, NA_real_))
    unname(stats::quantile(v, c(alpha / 2, 1 - alpha / 2)))
}

## jackknife standard error and covariance from leave-one-out replicates:
## (n - 1) / n times the sum of squared deviations from the replicate mean,
## as fect's jackknifed() (n = replicates with a finite value)
.mod_jk_se <- function(v) {
    v <- v[is.finite(v)]
    n <- length(v)
    if (n < 2L) return(NA_real_)
    sqrt((n - 1) / n * sum((v - mean(v))^2))
}
.mod_jk_cov <- function(D) {
    D <- D[stats::complete.cases(D), , drop = FALSE]
    n <- nrow(D)
    if (n < 2L) return(NULL)
    C <- sweep(D, 2, colMeans(D))
    (n - 1) / n * crossprod(C)
}

## draws of max_j |Z_j| for Z ~ N(0, R), R a correlation matrix (possibly
## singular), with a fixed seed so that bands and p-values are reproducible;
## the caller's random-number state is left as it was
.mod_maxabs <- function(R, nsim = 10000L) {
    e <- eigen(R, symmetric = TRUE)
    A <- e$vectors %*% diag(sqrt(pmax(e$values, 0)), nrow = length(e$values))
    had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    if (had) old <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(if (had) assign(".Random.seed", old, envir = globalenv()) else
        rm(".Random.seed", envir = globalenv()))
    set.seed(20261217L)
    Z <- matrix(stats::rnorm(nsim * nrow(R)), nsim) %*% t(A)
    apply(abs(Z), 1, max)
}

## the calibrated percentile band: the pointwise level at which the
## bootstrap curves lie inside the pointwise intervals at every grid point
## in (1 - alpha) of draws
.mod_simband <- function(V, alpha = 0.05, est = NULL, vartype = "bootstrap") {
    if (vartype == "jackknife") {
        ## sup-t band: estimate +/- c * se, c the (1 - alpha) quantile of
        ## max |Z_j| / se_j under N(0, jackknife covariance)
        S <- .mod_jk_cov(V)
        if (is.null(S) || nrow(V) < 20 || !all(is.finite(est))) return(matrix(NA_real_, ncol(V), 2))
        s <- sqrt(diag(S))
        if (any(!is.finite(s) | s <= 0)) return(matrix(NA_real_, ncol(V), 2))
        crit <- unname(stats::quantile(.mod_maxabs(S / outer(s, s)), 1 - alpha))
        return(cbind(est - crit * s, est + crit * s))
    }
    V <- V[stats::complete.cases(V), , drop = FALSE]
    if (nrow(V) < 20) return(matrix(NA_real_, ncol(V), 2))
    cover <- function(z) {
        q <- apply(V, 2, stats::quantile, c(z / 2, 1 - z / 2), names = FALSE)
        mean(rowSums(sweep(V, 2, q[1, ]) >= 0 & sweep(V, 2, q[2, ]) <= 0) == ncol(V))
    }
    lo <- 1e-5; hi <- alpha
    if (cover(lo) < 1 - alpha) lo <- 0
    for (i in 1:40) {
        mid <- (lo + hi) / 2
        if (cover(mid) >= 1 - alpha) lo <- mid else hi <- mid
    }
    t(apply(V, 2, stats::quantile, c(lo / 2, 1 - lo / 2), names = FALSE))
}

## flatness test of a curve: sup-t on the curve minus its grid mean, scale
## = MAD of the draws at each point; p = share of draws whose centred sup
## statistic is at least the observed one
.mod_flat <- function(est, V, vartype = "bootstrap") {
    if (vartype == "jackknife") {
        ## sup-t on the centred curve, scaled by its jackknife se; p from
        ## N(0, centred jackknife covariance)
        S <- .mod_jk_cov(V)
        if (!all(is.finite(est)) || is.null(S) || nrow(V) < 20) return(c(stat = NA, p = NA))
        J <- length(est)
        C <- diag(J) - matrix(1 / J, J, J)
        Sc <- C %*% S %*% t(C)
        s <- sqrt(pmax(diag(Sc), 0))
        if (any(s <= 0)) return(c(stat = NA, p = NA))
        T0 <- max(abs(est - mean(est)) / s)
        return(c(stat = T0, p = mean(.mod_maxabs(Sc / outer(s, s)) >= T0)))
    }
    ok <- stats::complete.cases(V)
    V <- V[ok, , drop = FALSE]
    if (!all(is.finite(est)) || nrow(V) < 20) return(c(stat = NA, p = NA))
    ec <- est - mean(est); Vc <- V - rowMeans(V)
    s <- apply(Vc, 2, stats::mad)
    if (any(s <= 0)) return(c(stat = NA, p = NA))
    T0 <- max(abs(ec) / s)
    Tb <- apply(abs(sweep(Vc, 2, ec)) / rep(s, each = nrow(Vc)), 1, max)
    c(stat = T0, p = mean(Tb >= T0))
}

## joint Wald test with the bootstrap covariance and the finite-B
## Hotelling F reference
.mod_wald <- function(h, D, vartype = "bootstrap") {
    D <- D[stats::complete.cases(D), , drop = FALSE]
    k <- length(h); B <- nrow(D)
    if (vartype == "jackknife") {
        ## jackknife covariance, chi-squared(k) reference
        if (B <= k) return(c(stat = NA, df1 = k, df2 = NA, p = NA))
        S <- .mod_jk_cov(D)
        W <- tryCatch(as.numeric(t(h) %*% solve(S, h)), error = function(e) NA_real_)
        if (!is.finite(W)) return(c(stat = NA, df1 = k, df2 = NA, p = NA))
        return(c(stat = W, df1 = k, df2 = NA, p = stats::pchisq(W, k, lower.tail = FALSE)))
    }
    if (B <= k + 1) return(c(stat = NA, df1 = k, df2 = NA, p = NA))
    S <- stats::cov(D)
    W <- tryCatch(as.numeric(t(h) %*% solve(S, h)), error = function(e) NA_real_)
    if (!is.finite(W)) return(c(stat = NA, df1 = k, df2 = B - k, p = NA))
    c(stat = W, df1 = k, df2 = B - k,
      p = stats::pf(W * (B - k) / (k * (B - 1)), k, B - k, lower.tail = FALSE))
}

## ------------------------------------------------------------------ ##
## One pass: every statistic from one (possibly resampled) cell list
## ------------------------------------------------------------------ ##

## opt: type, period.fx, Xmain, ref, tgt, G, post.times, grid, window,
##      kappa ("pooled" standardized contrast strata, cell vector name in
##      cl$extra or NULL), nc (logical: target-share weights),
##      ho (list(k, unit.k, singles) or NULL), ho.grid, gps (function of
##      cl returning weights for treated and held-out cells, or NULL),
##      drop (logical: with effects linear in M, leave out the cells whose
##      period effect the refit cannot estimate)
.mod_pass <- function(cl, opt) {
    type <- opt$type
    if (!is.null(opt$lone)) {
        ## see .mod_lone()
        gaps.of <- .mod_gaps
        .mod_gaps <- function(cl, fit, ...) {
            opt$lone(cl, fit, gaps.of(cl, fit, ...))
        }
    }
    ## clc: the cells with the contrast groups (target/placebo if given)
    clc <- cl
    if (!is.null(cl$gc)) clc$g <- cl$gc
    Xm <- if (isTRUE(opt$Xmain)) cbind(.mmain = cl$m - (if (is.null(cl$mcenter)) mean(cl$m) else cl$mcenter)) else NULL
    out <- c()
    q <- function(g, idx, w = NULL) .mod_q(g, clc, idx, type, opt$ref, opt$tgt, w)
    ## weights (causal moderation): one per cell, or NULL
    wc <- if (!is.null(opt$gps)) opt$gps(cl) else NULL
    W <- function(idx) if (is.null(wc)) NULL else wc[idx]
    kap <- if (!is.null(opt$kappa)) cl$extra[[opt$kappa]] else paste(cl$t, cl$rel)
    ## with `drop`, a refit can be left without two moderator values for a
    ## slope: that statistic is NA and the refit's other ones stay
    drop <- isTRUE(opt$drop)
    few <- function(idx) drop && length(unique(cl$m[idx])) < 2L
    contrast <- function(g, idx) {
        if (few(idx)) return(NA_real_)
        if (isTRUE(opt$nc)) {
            .mod_std(g, clc, idx, kap, opt$ref, opt$tgt, "target")
        } else q(g, idx, W(idx))
    }
    if (isTRUE(opt$post)) {
        g <- .mod_gaps(cl, cl$D == 0, opt$period.fx, Xm, drop)
        tr <- which(cl$D == 1 & is.finite(g))
        out["post"] <- contrast(g, tr)
        out["n_tr"] <- length(tr)
        if (type == "discrete") {
            for (j in seq_len(opt$G)) {
                ix <- tr[clc$g[tr] == j]
                out[paste0("lev", j)] <- if (is.null(wc)) mean(g[ix]) else
                    sum(wc[ix] * g[ix]) / sum(wc[ix])
            }
            if (!isTRUE(opt$nc) && is.null(wc)) {
                out["std"] <- .mod_std(g, clc, tr, kap, opt$ref, opt$tgt, "pooled")
                out["nc"] <- .mod_std(g, clc, tr, kap, opt$ref, opt$tgt, "target")
            }
        } else {
            if (!is.null(opt$grid)) {
                h <- .mod_bw(cl$m[tr])
                cv <- if (few(tr)) rep(NA_real_, length(opt$grid)) else
                    if (is.null(wc)) .mod_loclin(cl$m[tr], g[tr], opt$grid, h) else
                    .mod_loclin_w(cl$m[tr], g[tr], opt$grid, h, wc[tr])
                out[paste0("poc_", seq_along(cv))] <- cv
                if (is.null(wc)) out["avgslope"] <- if (few(tr)) NA_real_ else
                    .mod_avgslope(cl$m[tr], g[tr], opt$window[1], opt$window[2])
            }
        }
        for (s in opt$post.times) {
            ix <- tr[!is.na(cl$rel[tr]) & cl$rel[tr] == s]
            out[paste0("post_", s)] <- if (length(ix)) contrast(g, ix) else NA_real_
            if (type == "discrete") {
                for (j in seq_len(opt$G)) {
                    jx <- ix[clc$g[ix] == j]
                    out[paste0("lev", j, "_", s)] <- if (!length(jx)) NA_real_ else
                        if (is.null(wc)) mean(g[jx]) else sum(wc[jx] * g[jx]) / sum(wc[jx])
                }
            }
        }
    }
    if (!is.null(opt$ho)) {
        k <- opt$ho$k
        unt <- cl$D == 0
        ho <- unt & !is.na(cl$rel) & cl$rel >= -k & cl$rel <= -1
        if (isTRUE(opt$ho$unit.k)) ho <- .mod_unit_k(cl, ho)
        g2 <- .mod_gaps(cl, unt & !ho, opt$period.fx, Xm, drop)
        hv <- ho & is.finite(g2)
        for (j in seq_len(k)) {
            ix <- which(hv & cl$rel == -j)
            out[paste0("ho_", j)] <- if (length(ix)) contrast(g2, ix) else NA_real_
            if (type == "discrete") {
                for (gg in seq_len(opt$G)) {
                    jx <- ix[clc$g[ix] == gg]
                    out[paste0("holev", gg, "_", j)] <- if (!length(jx)) NA_real_ else
                        if (is.null(wc)) mean(g2[jx]) else sum(wc[jx] * g2[jx]) / sum(wc[jx])
                }
            }
        }
        out["ho_avg"] <- mean(out[paste0("ho_", seq_len(k))])
        out["ho_pooled"] <- contrast(g2, which(hv))
        out["n_ho"] <- sum(hv)
        if (type == "continuous" && !is.null(opt$ho.grid)) {
            ix <- which(hv)
            h <- .mod_bw(cl$m[ix])
            cv <- if (few(ix)) rep(NA_real_, length(opt$ho.grid)) else
                if (is.null(wc)) .mod_loclin(cl$m[ix], g2[ix], opt$ho.grid, h) else
                .mod_loclin_w(cl$m[ix], g2[ix], opt$ho.grid, h, wc[ix])
            out[paste0("hoc_", seq_along(cv))] <- cv
        }
        for (s in opt$ho$singles) {
            hs <- unt & !is.na(cl$rel) & cl$rel == -s
            g3 <- .mod_gaps(cl, unt & !hs, opt$period.fx, Xm, drop)
            ix <- which(hs & is.finite(g3))
            out[paste0("loo_", s)] <- if (length(ix)) contrast(g3, ix) else NA_real_
        }
    }
    if (!is.null(opt$carry)) {
        ## carryover: the first untreated period after a spell, held out
        unt <- cl$D == 0
        co.raw <- .mod_after_spell(cl, opt$carry)
        after <- attr(co.raw, "after")
        co <- unt & as.vector(co.raw)
        g4 <- .mod_gaps(cl, unt & !co, opt$period.fx, Xm)
        for (s in seq_len(opt$carry)) {
            ix <- which(co & is.finite(g4) & !is.na(after) & after == s)
            out[paste0("carry_", s)] <- if (length(ix)) contrast(g4, ix) else NA_real_
            if (type == "discrete") {
                for (gg in seq_len(opt$G)) {
                    jx <- ix[clc$g[ix] == gg]
                    out[paste0("carrylev", gg, "_", s)] <- if (length(jx)) mean(g4[jx]) else NA_real_
                }
            }
        }
    }
    out
}

.mod_loclin_w <- function(m, g, grid, h, w) {
    vapply(grid, function(m0) {
        kw <- .mod_epan((m - m0) / h) * w
        if (sum(kw > 0) < 3) return(NA_real_)
        x <- m - m0
        s0 <- sum(kw); s1 <- sum(kw * x); s2 <- sum(kw * x^2)
        t0 <- sum(kw * g); t1 <- sum(kw * x * g)
        den <- s0 * s2 - s1^2
        if (abs(den) < 1e-10 * s0^2) return(t0 / s0)
        (s2 * t0 - s1 * t1) / den
    }, numeric(1))
}

## unit-specific k: a unit whose untreated cells would all be held out
## keeps its earliest held-out cell in the first stage
.mod_unit_k <- function(cl, ho) {
    unt <- cl$D == 0
    nfit <- tabulate(cl$u[unt & !ho], nbins = cl$N)
    bad <- which(nfit == 0 & tabulate(cl$u[ho], nbins = cl$N) > 0)
    if (!length(bad)) return(ho)
    cand <- which(ho & cl$u %in% bad)
    o <- order(cl$u[cand], cl$rel[cand])
    first <- cand[o][!duplicated(cl$u[cand][o])]
    ho[first] <- FALSE
    ho
}

## untreated cells in the first `L` periods after a spell ends, from cl$after
## (.mod_after()), which is also the attribute "after" of the result
.mod_after_spell <- function(cl, L) {
    res <- cl$D == 0 & !is.na(cl$after) & cl$after >= 1L & cl$after <= L
    attr(res, "after") <- cl$after
    res
}

## for a fit saved before cells$after was stored: each cell's period since its
## unit's treatment ended (1: the first untreated one), as fect() numbers them
## in T.off. NA in a panel in which no spell ends.
.mod_after <- function(x) {
    mo <- x$moderator
    T.off <- x[["T.off", exact = TRUE]]
    if (is.null(T.off)) return(rep(NA_integer_, length(mo$cells$u)))
    at <- cbind(match(mo$time[mo$cells$t], x$rawtime),
                match(mo$id[mo$cells$u], x$id))
    as.integer(T.off[at])
}

## ------------------------------------------------------------------ ##
## The driver: point estimate and bootstrap draws for one option set
## ------------------------------------------------------------------ ##

## The statistics (names of `pt`, the result of .mod_pass()) with a gap that rests
## on one untreated unit (or cluster) in its period, or in its period and moderator
## group (.fect_lone_cells()). No draw and no refit shows that unit's error. These
## are the statistics that change when each such gap is moved by its own amount. A
## contrast in which a common period effect cancels is among them: the draws
## without that unit have no gap there and compare other cells. Also the periods
## (and groups), and `why` as in .fect_lone_cells(). Effects linear in the
## moderator need two units.
.mod_lone <- function(mo, cells, opt, pt, cluster = NULL) {
    if (opt$period.fx == "linear") return(NULL)
    by <- if (!is.null(cluster)) .mod_unit_vec(mo, cluster, "cl") else mo$cluster
    by <- if (is.null(by)) seq_len(cells$N) else match(by, unique(by))
    size <- 1 + max(abs(cells$y), na.rm = TRUE)
    found <- NULL
    opt$lone <- function(cl, fit, gaps) {
        l <- .mod_level(cl, fit, opt$period.fx)
        lev <- l$v[l$at]
        why <- .fect_lone_cells(!is.na(l$v), list(l), by, TRUE, l$use)$why[l$at]
        why[l$use[l$at]] <- 0L
        at <- why > 0L & is.finite(gaps)
        found <<- rbind(found, cbind(lev, why)[at, , drop = FALSE])
        gaps + (why > 0L) * size * (1 + (sqrt(2) * seq_along(gaps)) %% 1)
    }
    shifted <- .mod_pass(cells, opt)[names(pt)]
    nm <- names(pt)[which(abs(shifted - pt) > 1e-8 * size)]
    if (!length(nm)) return(NULL)
    found <- unique(found)
    found <- found[order(found[, 1]), , drop = FALSE]
    list(names = nm, period = mo$time[(found[, 1] - 1L) %% cells$TT + 1L],
         group = if (opt$period.fx == "specific") mo$levels[(found[, 1] - 1L) %/% cells$TT + 1L],
         why = found[, 2])
}

## say so; returns nothing
.mod_lone_msg <- function(lone, name, cluster) {
    where <- as.character(lone$period)
    if (!is.null(lone$group)) where <- paste0(where, " (", name, " = ", lone$group, ")")
    for (k in sort(unique(lone$why))) {
        w <- where[lone$why == k]
        message("Only one untreated ", if (cluster) "cluster" else "unit",
                if (k == 1L) " has an outcome in" else " connects",
                " period", if (length(w) > 1L) "s", " ",
                paste(utils::head(w, 10), collapse = ", "),
                if (length(w) > 10L) ", ...",
                if (k == 2L) " to the periods before treatment (no other has outcomes in both)",
                ". The error of a gap that rests on it cannot be measured, so the ",
                "estimates that use such a gap have no standard error or p-value. ",
                "The estimates are still reported.")
    }
}

.mod_run <- function(mo, opt, nboots, seed, cl, strata, boot.units, cores,
                     cells = NULL, vartype = "bootstrap") {
    cells <- if (is.null(cells)) mo$cells else cells
    pt <- .mod_pass(cells, opt)
    draws <- n.failed <- NULL
    if (nboots > 0 || !is.null(boot.units)) {
        dr <- .mod_draws(mo, nboots, seed, cl, strata, boot.units, vartype)
        if (!length(dr)) return(list(pt = pt, draws = NULL))
        unit.rows <- split(seq_along(cells$u), factor(cells$u, levels = seq_len(cells$N)))
        res <- .mod_lapply(dr, function(s) {
            cb <- .mod_resample(cells, s, unit.rows)
            r <- tryCatch(.mod_pass(cb, opt), error = function(e) NULL)
            if (is.null(r)) return(rep(NA_real_, length(pt)))
            r[names(pt)]
        }, cores)
        draws <- do.call(rbind, res)
        colnames(draws) <- names(pt)
        n.failed <- if ("post" %in% names(pt)) sum(is.na(draws[, "post"]))
        lone <- .mod_lone(mo, cells, opt, pt, cl)
        if (!is.null(lone)) {
            .mod_lone_msg(lone, mo$name, !is.null(cl) || !is.null(mo$cluster))
            draws[, lone$names] <- NA_real_
        }
    }
    list(pt = pt, draws = draws, n.failed = n.failed)
}

.mod_levels <- function(mo, levels) {
    if (mo$type == "continuous") return(c(ref = 1L, tgt = 1L))
    lev <- mo$levels
    if (is.null(levels)) {
        if (length(lev) > 2L) {
            message("The moderator has ", length(lev), " levels; the contrast ",
                    "compares \"", lev[2], "\" with \"", lev[1], "\". Set ",
                    "\"levels\" to choose two.")
        }
        return(c(ref = 1L, tgt = 2L))
    }
    if (length(levels) != 2L || !all(as.character(levels) %in% lev)) {
        stop("\"levels\" must name two moderator levels: the reference, then ",
             "the target.", call. = FALSE)
    }
    c(ref = match(as.character(levels[1]), lev), tgt = match(as.character(levels[2]), lev))
}

.mod_summ <- function(pt, draws, nm, alpha, vartype = "bootstrap") {
    est <- unname(pt[nm])
    if (is.null(draws)) {
        return(data.frame(estimate = est, se = NA_real_, ci.lower = NA_real_,
                          ci.upper = NA_real_))
    }
    if (vartype == "jackknife") {
        se <- vapply(nm, function(v) .mod_jk_se(draws[, v]), numeric(1))
        z <- stats::qnorm(1 - alpha / 2)
        return(data.frame(estimate = est, se = unname(se), ci.lower = est - z * unname(se),
                          ci.upper = est + z * unname(se), row.names = NULL))
    }
    ci <- t(vapply(nm, function(v) .mod_ci(draws[, v], alpha), numeric(2)))
    data.frame(estimate = est,
               se = vapply(nm, function(v) stats::sd(draws[, v], na.rm = TRUE), numeric(1)),
               ci.lower = ci[, 1], ci.upper = ci[, 2], row.names = NULL)
}

.mod_default_k <- function(cl, k) {
    pre <- cl$D == 0 & !is.na(cl$rel) & cl$rel < 0
    if (!any(pre)) {
        stop("No untreated periods before treatment: nothing to hold out.",
             call. = FALSE)
    }
    Tpre <- max(-cl$rel[pre])
    if (k > Tpre - 1) {
        k2 <- max(1L, Tpre - 1L)
        message("k set to ", k2, " (min(k, T_pre - 1); T_pre = ", Tpre, ").")
        k <- k2
    }
    as.integer(k)
}

.mod_grid <- function(m, n = 21) {
    q <- stats::quantile(m, c(.05, .95), names = FALSE)
    seq(q[1], q[2], length.out = n)
}

## ------------------------------------------------------------------ ##
## fect_moderate(): EM in levels, contrasts, slope and curve
## ------------------------------------------------------------------ ##

#' Effect modification by a moderator
#'
#' Aggregates the gaps (observed minus imputed untreated outcomes) of a fit
#' with a moderator, \code{fect(..., moderator = "M")}, into effect
#' modification (EM) estimates, with a bootstrap that resamples units (or
#' clusters) and refits the first stage in every draw, or a jackknife that
#' leaves out one unit (or cluster) at a time.
#'
#' For a binary or categorical moderator it returns EM in levels (the mean
#' gap of each moderator group), the overall EM contrast (target minus
#' reference) and the standardized contrast, which compares the groups'
#' mean gaps within strata of calendar period by event time with common
#' weights (the pooled share of treated cells, on strata where both groups
#' have treated cells). It also returns the negative control (NC) estimate
#' of the target group's effect: the same within-stratum differences,
#' weighted by the target group's own treated cells. It estimates the
#' target group's effect only when the placebo (reference) group's effect is
#' zero. For a continuous moderator it returns the
#' least-squares slope of the gaps on the moderator, the average slope (the
#' local-linear slope averaged over treated cells in the window) and the
#' local-linear kernel curve (Epanechnikov kernel, rule-of-thumb bandwidth
#' \eqn{2.34 \hat\sigma n^{-1/5}}) from the 5th to the 95th percentile of
#' the moderator among treated cells.
#'
#' These are EM quantities: a contrast or slope estimates how the effect
#' varies with the moderator under parallel bias (equal average trend bias
#' across moderator values), and EM levels need parallel trends within each
#' group. They are not causal moderation; see \code{\link{fect_cm}}. Check
#' parallel bias with \code{\link{fect_pb}}.
#'
#' @param x a \code{fect} object fitted with \code{moderator}.
#' @param levels for a moderator with more than two levels, the reference
#'   and target levels of the contrast (default: the first two).
#' @param grid for a continuous moderator, the moderator values of the
#'   curve; default 21 points from the 5th to the 95th percentile among
#'   treated cells.
#' @param heldout logical; for a continuous moderator, also the held-out
#'   curve (the last \code{k} pre-treatment periods held out together), for
#'   the moderator-curve plot.
#' @param k the number of held-out periods for \code{heldout}.
#' @param nboots number of bootstrap draws (0: point estimates only). The
#'   jackknife ignores it, except that 0 still gives point estimates only.
#' @param vartype \code{"bootstrap"} (default) or \code{"jackknife"}. The
#'   bootstrap reports percentile intervals. The jackknife refits every stage
#'   once per unit (or cluster) left out, and reports the jackknife standard
#'   error, \eqn{\sqrt{(n-1)/n \sum_i (\hat\theta_{(i)} -
#'   \bar\theta)^2}} over the \eqn{n} replicates, with normal intervals
#'   around the full-sample estimate. Its Wald test uses the jackknife
#'   covariance with a chi-squared reference, and its simultaneous band and
#'   flatness test are sup-t versions calibrated on Gaussian draws from that
#'   covariance.
#'   When only one untreated unit (or cluster) identifies a period effect, the
#'   estimates that rest on it have no standard error or p-value, and a message
#'   names the periods.
#' @param cl a vector of cluster labels named by unit id; whole clusters
#'   are resampled (bootstrap) or left out (jackknife). Default: the
#'   clusters of \code{fect(..., cl = )}, else units.
#' @param strata a vector of strata labels named by unit id; units are
#'   resampled within strata (for example the cells of a randomized design).
#'   Not used by the jackknife.
#' @param boot.units a list of bootstrap draws, each a vector of unit ids
#'   (with repeats), used instead of drawing; for reproducing earlier draws.
#'   Not with the jackknife.
#' @param seed random seed for the bootstrap draws.
#' @param cores number of cores (forked processes; 1 on Windows).
#' @param alpha level of the intervals (default 0.05).
#' @param keep.draws logical; keep the draws in the output.
#' @param event.time optional event times, as a data frame with the two
#'   index columns and a column of event times in the paper's convention
#'   (\eqn{s = 1} first treated period, \eqn{s = -1} last untreated period
#'   before it), to replace the ones fect computes from the treatment. Those
#'   count every period in the data, with or without outcomes.
#'   Cells with a missing value keep fect's event time if treated and get
#'   none if untreated.
#' @param unsupported for a continuous moderator, what to do with treated and
#'   held-out cells in a period whose effect the first stage cannot estimate,
#'   because its untreated cells in that period have fewer than two distinct
#'   moderator values. \code{"reference"} (default) keeps these cells: the
#'   part of the period effect that cannot be estimated is set to its value
#'   in the reference period. \code{"drop"} leaves them out of the point
#'   estimate, of every held-out refit and of every draw. With a discrete
#'   moderator, or with \code{moderator.fe = "common"} in the fit, cells whose
#'   period effect cannot be estimated are always left out, so the two values
#'   give the same results.
#' @return An object of class \code{fect_moderate}: \code{estimates} (a
#'   data frame with \code{term}, \code{estimate}, \code{se},
#'   \code{ci.lower}, \code{ci.upper}), \code{by.time} (estimates by event
#'   time after treatment), \code{curve} (continuous moderator: the curve
#'   with pointwise and simultaneous bands, by \code{panel}), \code{type},
#'   \code{levels}, \code{nboots}, \code{pt} (all point estimates),
#'   \code{n.unsupported} and, with \code{keep.draws = TRUE}, \code{draws}.
#'   \code{n.unsupported} counts the cells of the full sample in periods
#'   whose effect the first stage cannot estimate: \code{treated} cells, and
#'   \code{heldout} cells (0 when no periods are held out).
#' @seealso \code{\link{fect_pb}}, \code{\link{fect_cm}}
#' @examples
#' \donttest{
#' data(sim_mod)
#' out <- fect(Y ~ D, data = sim_mod, index = c("id", "time"),
#'             moderator = "M", parallel = FALSE)
#' em <- fect_moderate(out, nboots = 50, seed = 1)
#' em
#' }
#' @export
fect_moderate <- function(x, levels = NULL, grid = NULL, heldout = TRUE, k = 3,
                          event.time = NULL, nboots = 200, vartype = c("bootstrap", "jackknife"),
                          cl = NULL, strata = NULL,
                          boot.units = NULL, seed = NULL, cores = 1,
                          alpha = 0.05, keep.draws = TRUE,
                          unsupported = c("reference", "drop")) {
    mo <- .mod_check(x)
    vartype <- match.arg(vartype)
    drop <- match.arg(unsupported) == "drop" && mo$period.fx == "linear"
    lv <- .mod_levels(mo, levels)
    cells <- .mod_set_rel(mo, mo$cells, event.time)
    tr <- cells$D == 1
    post.times <- sort(unique(cells$rel[tr & !is.na(cells$rel)]))
    opt <- list(type = mo$type, period.fx = mo$period.fx, Xmain = mo$Xmain,
                ref = lv[["ref"]], tgt = lv[["tgt"]], G = cells$G, post = TRUE,
                post.times = post.times, drop = drop)
    if (mo$type == "continuous") {
        if (is.null(grid)) grid <- .mod_grid(cells$m[tr])
        opt$grid <- grid
        opt$window <- range(grid)
        if (isTRUE(heldout)) {
            opt$ho <- list(k = .mod_default_k(cells, k), unit.k = FALSE, singles = integer(0))
            opt$ho.grid <- grid
        }
    }
    n.uns <- .mod_support(cells, mo$period.fx, opt$ho)
    .mod_support_msg(n.uns, mo$period.fx, drop, .mod_unlinked(cells, mo$period.fx, opt$ho))
    r <- .mod_run(mo, opt, nboots, seed, cl, strata, boot.units, cores, cells = cells,
                  vartype = vartype)
    pt <- r$pt; dr <- r$draws
    if (mo$type == "discrete") {
        nm <- c(paste0("lev", seq_len(cells$G)), "post", "std", "nc")
        est <- .mod_summ(pt, dr, nm, alpha, vartype)
        est$term <- c(paste0("EM level: ", mo$levels),
                      paste0("EM contrast: ", mo$levels[lv[2]], " - ", mo$levels[lv[1]]),
                      "standardized contrast",
                      paste0("negative control: ", mo$levels[lv[2]], " (placebo ", mo$levels[lv[1]], ")"))
        bt <- do.call(rbind, lapply(post.times, function(s) {
            nm <- c(paste0("lev", seq_len(cells$G), "_", s), paste0("post_", s))
            e <- .mod_summ(pt, dr, nm, alpha, vartype)
            e$event.time <- s
            e$term <- c(mo$levels, "contrast")
            e
        }))
        curve <- NULL
    } else {
        est <- .mod_summ(pt, dr, c("post", "avgslope"), alpha, vartype)
        est$term <- c("slope (least squares)", "average slope")
        bt <- do.call(rbind, lapply(post.times, function(s) {
            e <- .mod_summ(pt, dr, paste0("post_", s), alpha, vartype)
            e$event.time <- s
            e$term <- "slope"
            e
        }))
        curve <- .mod_curve(pt, dr, grid, "poc_", "post-treatment", alpha, vartype)
        if (isTRUE(heldout)) {
            curve <- rbind(curve, .mod_curve(pt, dr, grid, "hoc_", "held-out", alpha, vartype))
        }
    }
    est <- est[, c("term", "estimate", "se", "ci.lower", "ci.upper")]
    bt <- bt[, c("event.time", "term", "estimate", "se", "ci.lower", "ci.upper")]
    rownames(bt) <- NULL
    out <- list(estimates = est, by.time = bt, curve = curve, type = mo$type,
                levels = mo$levels, contrast.levels = if (mo$type == "discrete") mo$levels[lv] else NULL,
                moderator = mo$name, period.fx = mo$period.fx, nboots = if (is.null(dr)) 0L else nrow(dr),
                vartype = vartype,
                n.failed = if (is.null(dr)) 0L else r$n.failed,
                alpha = alpha, pt = pt, k = opt$ho$k, grid = grid,
                hist = if (mo$type == "continuous") list(post = cells$m[tr],
                    heldout = if (isTRUE(heldout)) cells$m[cells$D == 0 & !is.na(cells$rel) &
                        cells$rel >= -opt$ho$k & cells$rel <= -1] else NULL) else NULL,
                n.unsupported = n.uns, call = match.call())
    if (isTRUE(keep.draws)) out$draws <- dr
    class(out) <- "fect_moderate"
    out
}

.mod_curve <- function(pt, dr, grid, prefix, panel, alpha, vartype = "bootstrap") {
    cols <- paste0(prefix, seq_along(grid))
    if (!all(cols %in% names(pt))) return(NULL)
    e <- .mod_summ(pt, dr, cols, alpha, vartype)
    sb <- if (is.null(dr)) matrix(NA_real_, length(grid), 2) else
        .mod_simband(dr[, cols, drop = FALSE], alpha, e$estimate, vartype)
    data.frame(panel = panel, moderator = grid, estimate = e$estimate, se = e$se,
               ci.lower = e$ci.lower, ci.upper = e$ci.upper,
               band.lower = sb[, 1], band.upper = sb[, 2])
}

## one line on how the intervals were computed
.mod_print_vartype <- function(x) {
    if (is.null(x$nboots) || x$nboots == 0) return(invisible())
    if (identical(x$vartype, "jackknife")) {
        cat("Jackknife: ", x$nboots, " leave-one-out replicates; ", round(100 * (1 - x$alpha)),
            "% normal intervals\n", sep = "")
    } else {
        cat("Bootstrap: ", x$nboots, " draws; ", round(100 * (1 - x$alpha)),
            "% percentile intervals\n", sep = "")
    }
}

## one line with the number of cells whose period effect the first stage
## cannot estimate, when there are any
.mod_print_unsupported <- function(x) {
    n <- x$n.unsupported
    n <- n[n > 0]
    if (!length(n)) return(invisible())
    what <- c(treated = "treated", heldout = "held-out",
              heldout.single = "held out one at a time", carryover = "held-out")
    cat("Cells in periods whose effect cannot be estimated: ",
        paste(n, what[names(n)], collapse = ", "), "\n", sep = "")
}

#' @export
print.fect_moderate <- function(x, digits = 3, ...) {
    cat("Effect modification by", x$moderator,
        if (x$type == "continuous") "(continuous)" else "(discrete)", "\n")
    cat("Period effects:", switch(x$period.fx, specific = "moderator-specific",
                                  linear = "linear in the moderator",
                                  common = "common"), "\n")
    .mod_print_vartype(x)
    .mod_print_unsupported(x)
    e <- x$estimates
    e[, -1] <- round(e[, -1], digits)
    print(e, row.names = FALSE)
    invisible(x)
}

## ------------------------------------------------------------------ ##
## fect_pb(): held-out gaps and the parallel bias tests
## ------------------------------------------------------------------ ##

#' Held-out gaps and tests of parallel bias
#'
#' Computes the held-out gaps of a fit with a moderator and the tests of
#' the paper's parallel bias protocol. The last \code{k} pre-treatment
#' periods (event times -k to -1) are held out of the first stage together;
#' each of the \code{n.single} periods before them is held out on its own.
#' For each, the first stage (unit effects, the fit's period effects and
#' covariates) is refitted on the remaining untreated cells, and the gaps of
#' the held-out cells are compared between moderator groups (difference in
#' mean held-out gaps) or, for a continuous moderator, by the least-squares
#' slope of the held-out gaps on the moderator. The post-treatment contrasts
#' by event time come from the full first stage.
#'
#' The held-out refits are new code: they do not use \code{fect(loo = TRUE)}.
#' Event time follows the paper: \eqn{s = 1} is the first treated period,
#' \eqn{s = -1} the last untreated period before it; with treatment that
#' switches on and off, each spell counts from its own start.
#'
#' Three tests: the joint Wald test that the \code{k} held-out differences
#' (or slopes) are all zero, with the covariance from the bootstrap draws
#' and a finite-draw Hotelling F reference; the equivalence test (two
#' one-sided tests at 5\%) of whether the average held-out difference lies
#' within a margin, by default half the post-treatment contrast, which
#' rejects when the 90\% percentile interval lies inside the margin; and,
#' for a continuous moderator, the flatness test of the held-out curve
#' (sup-t over the grid after removing the curve's mean, scaled by the MAD
#' of the draws), with pointwise and simultaneous bands. With
#' \code{vartype = "jackknife"}, the Wald test uses the jackknife covariance
#' and a chi-squared reference, the equivalence test uses two one-sided
#' z-tests with the jackknife standard error, and the flatness test scales
#' by the jackknife standard errors. Failing to reject
#' the Wald null does not support parallel bias; the checks speak to the
#' post-treatment condition only through an assumption that links pre- and
#' post-treatment trend bias.
#'
#' @inheritParams fect_moderate
#' @param k the number of last pre-treatment periods held out together;
#'   reduced to \eqn{T_{pre} - 1} if larger.
#' @param n.single the number of earlier periods held out one at a time.
#' @param k.type \code{"common"}: the same \code{k} for every unit (a unit
#'   left with no untreated cell drops out of the held-out average);
#'   \code{"unit"}: a unit keeps at least one untreated cell in the first
#'   stage.
#' @param contrast \code{"em"} (difference in mean gaps, or slope) or
#'   \code{"nc"} (negative control: the placebo (reference) group's gaps
#'   reweighted to the target group's strata).
#' @param target optional target and placebo cells, as a data frame with
#'   the two index columns and a 0/1 column (1 = target, 0 = placebo). The
#'   contrasts then compare target with placebo cells, while the first
#'   stage keeps the moderator's period effects (as when the period effects
#'   are sector-specific and the target is the regulated sector).
#' @param boot.strata optional bootstrap strata: a vector of strata labels
#'   named by unit id; units are resampled within strata.
#'   Not used by the jackknife.
#' @param strata for \code{contrast = "nc"}: the strata, as a data frame
#'   with the two index columns and a stratum column (default: calendar
#'   period by event time).
#' @param post.time the event time whose post-treatment contrast sets the
#'   equivalence margin (default: the overall post-treatment contrast).
#' @param margin the equivalence margin; default half the absolute
#'   post-treatment contrast.
#' @return An object of class \code{fect_pb}: \code{estimates} (a data frame with
#'   \code{event.time}, \code{type} (\code{"held-out (block)"},
#'   \code{"held-out (single)"}, \code{"post-treatment"}), \code{estimate},
#'   \code{se}, \code{ci.lower}, \code{ci.upper}), \code{wald},
#'   \code{equiv}, \code{flat} and \code{curve} (continuous moderator),
#'   \code{k}, \code{pt}, \code{n.unsupported} and \code{draws}.
#'   \code{n.unsupported} counts the cells of the full sample in periods
#'   whose effect the first stage that imputes them cannot estimate:
#'   \code{treated} cells, \code{heldout} cells (the \code{k} periods held
#'   out together) and \code{heldout.single} cells (the total over the
#'   periods held out one at a time).
#' @seealso \code{\link{fect_moderate}}, \code{\link{plot.fect_pb}}
#' @examples
#' \donttest{
#' data(sim_mod)
#' out <- fect(Y ~ D, data = sim_mod, index = c("id", "time"),
#'             moderator = "M", parallel = FALSE)
#' pb <- fect_pb(out, nboots = 50, seed = 1)
#' pb
#' plot(pb)
#' }
#' @export
fect_pb <- function(x, k = 3, n.single = 4, k.type = c("common", "unit"),
                    contrast = c("em", "nc"), levels = NULL, target = NULL, strata = NULL,
                    post.time = NULL, margin = NULL, grid = NULL,
                    event.time = NULL, nboots = 200, vartype = c("bootstrap", "jackknife"),
                    cl = NULL, boot.strata = NULL, boot.units = NULL, seed = NULL,
                    cores = 1, alpha = 0.05, keep.draws = TRUE,
                    unsupported = c("reference", "drop")) {
    mo <- .mod_check(x)
    vartype <- match.arg(vartype)
    drop <- match.arg(unsupported) == "drop" && mo$period.fx == "linear"
    k.type <- match.arg(k.type)
    contrast <- match.arg(contrast)
    lv <- if (is.null(target)) .mod_levels(mo, levels) else c(ref = 1L, tgt = 2L)
    if (contrast == "nc" && mo$type != "discrete") {
        stop("contrast = \"nc\" needs a discrete moderator.", call. = FALSE)
    }
    cells <- mo$cells
    cells <- .mod_set_rel(mo, cells, event.time)
    if (!is.null(target)) {
        tg <- .mod_cell_vec(mo, target, "target")
        if (!all(tg[!is.na(tg)] %in% c(0, 1))) {
            stop("\"target\" must be 0 (placebo) or 1 (target).", call. = FALSE)
        }
        cells$gc <- ifelse(is.na(tg), 0L, as.integer(tg) + 1L)
        lv <- c(ref = 1L, tgt = 2L)
    }
    if (!is.null(strata)) {
        cells$extra <- list(kappa = .mod_cell_vec(mo, strata, "strata"))
    }
    k <- .mod_default_k(cells, k)
    n.single <- as.integer(n.single)
    Tpre <- max(-cells$rel[cells$D == 0 & !is.na(cells$rel) & cells$rel < 0])
    singles <- if (n.single > 0) seq.int(k + 1L, k + n.single) else integer(0)
    if (any(singles >= Tpre + 1L)) {
        singles <- singles[singles <= Tpre]
        message("n.single reduced to ", length(singles), ": the data have ", Tpre,
                " pre-treatment periods.")
    }
    n.single <- length(singles)
    tr <- cells$D == 1
    post.times <- sort(unique(cells$rel[tr & !is.na(cells$rel)]))
    opt <- list(type = mo$type, period.fx = mo$period.fx, Xmain = mo$Xmain,
                ref = lv[["ref"]], tgt = lv[["tgt"]], G = cells$G, post = TRUE,
                post.times = post.times, nc = contrast == "nc",
                kappa = if (!is.null(strata)) "kappa" else NULL,
                ho = list(k = k, unit.k = k.type == "unit", singles = singles),
                drop = drop)
    if (mo$type == "continuous") {
        ho0 <- cells$D == 0 & !is.na(cells$rel) & cells$rel >= -k & cells$rel <= -1
        if (is.null(grid)) grid <- .mod_grid(cells$m[ho0])
        opt$ho.grid <- grid
    }
    n.uns <- c(.mod_support(cells, mo$period.fx, opt$ho),
               heldout.single = .mod_support_single(cells, mo$period.fx, singles))
    ## when the cells are kept, the message counts the same k periods for
    ## every unit, also with k.type = "unit"
    .mod_support_msg(if (drop) n.uns[c("treated", "heldout")] else
        .mod_support(cells, mo$period.fx, list(k = k)), mo$period.fx, drop,
        .mod_unlinked(cells, mo$period.fx, list(k = k)))
    r <- .mod_run(mo, opt, nboots, seed, cl, boot.strata, boot.units, cores, cells = cells,
                  vartype = vartype)
    pt <- r$pt; dr <- r$draws
    blk <- .mod_summ(pt, dr, paste0("ho_", seq_len(k)), alpha, vartype)
    blk$event.time <- -seq_len(k); blk$type <- "held-out (block)"
    sg <- NULL
    if (length(singles)) {
        sg <- .mod_summ(pt, dr, paste0("loo_", singles), alpha, vartype)
        sg$event.time <- -singles; sg$type <- "held-out (single)"
    }
    po <- .mod_summ(pt, dr, paste0("post_", post.times), alpha, vartype)
    po$event.time <- post.times; po$type <- "post-treatment"
    est <- rbind(blk, sg, po)
    est <- est[order(est$event.time), c("event.time", "type", "estimate", "se", "ci.lower", "ci.upper")]
    rownames(est) <- NULL
    hn <- paste0("ho_", seq_len(k))
    wald <- if (is.null(dr)) NULL else .mod_wald(unname(pt[hn]), dr[, hn, drop = FALSE], vartype)
    post.nm <- if (is.null(post.time)) "post" else paste0("post_", post.time)
    if (!post.nm %in% names(pt)) stop("No post-treatment cells at post.time.", call. = FALSE)
    if (is.null(margin)) margin <- abs(unname(pt[post.nm])) / 2
    equiv <- NULL
    if (!is.null(dr) && vartype == "jackknife") {
        ## two one-sided z-tests with the jackknife se
        a0 <- unname(pt["ho_avg"]); se <- .mod_jk_se(dr[, "ho_avg"])
        p <- max(stats::pnorm((a0 + margin) / se, lower.tail = FALSE),
                 stats::pnorm((a0 - margin) / se))
        equiv <- list(estimate = a0, se = se, ci90 = a0 + c(-1, 1) * stats::qnorm(.95) * se,
                      margin = margin, p = p, reject = p <= 0.05,
                      post = unname(pt[post.nm]), post.se = .mod_jk_se(dr[, post.nm]))
    } else if (!is.null(dr)) {
        a <- dr[, "ho_avg"]; a <- a[is.finite(a)]
        p <- if (length(a)) max(mean(a <= -margin), mean(a >= margin)) else NA_real_
        ci90 <- unname(stats::quantile(a, c(.05, .95)))
        equiv <- list(estimate = unname(pt["ho_avg"]), se = stats::sd(a),
                      ci90 = ci90, margin = margin, p = p, reject = p <= 0.05,
                      post = unname(pt[post.nm]), post.se = stats::sd(dr[, post.nm], na.rm = TRUE))
    }
    flat <- NULL; curve <- NULL
    if (mo$type == "continuous") {
        curve <- .mod_curve(pt, dr, grid, "hoc_", "held-out", alpha, vartype)
        if (!is.null(dr)) {
            cols <- paste0("hoc_", seq_along(grid))
            flat <- .mod_flat(unname(pt[cols]), dr[, cols, drop = FALSE], vartype)
        }
    }
    out <- list(estimates = est, wald = wald, equiv = equiv, flat = flat, curve = curve,
                k = k, k.type = k.type, n.single = n.single, contrast = contrast,
                type = mo$type, moderator = mo$name,
                contrast.levels = if (!is.null(target)) c("placebo", "target") else
                    if (mo$type == "discrete") mo$levels[lv] else NULL,
                post.time = post.time, nboots = if (is.null(dr)) 0L else nrow(dr), vartype = vartype,
                alpha = alpha, pt = pt, grid = grid, n.unsupported = n.uns, call = match.call())
    if (isTRUE(keep.draws)) out$draws <- dr
    class(out) <- "fect_pb"
    out
}

#' @export
print.fect_pb <- function(x, digits = 3, ...) {
    what <- if (x$type == "continuous") "slope of held-out gaps on" else
        if (x$contrast == "nc") "negative control contrast of held-out gaps by" else
            "difference in mean held-out gaps by"
    cat("Held-out gaps:", what, x$moderator, "\n")
    cat("Last ", x$k, " pre-treatment periods held out together (k.type = \"",
        x$k.type, "\"); ", x$n.single, " earlier periods held out one at a time\n", sep = "")
    .mod_print_vartype(x)
    .mod_print_unsupported(x)
    e <- x$estimates
    e[, 3:6] <- round(e[, 3:6], digits)
    print(e, row.names = FALSE)
    if (!is.null(x$wald) && is.finite(x$wald[["p"]])) {
        cat(sprintf("\nJoint Wald test (k = %d): W = %.3f, p = %.3f (%s)\n", x$k,
                    x$wald[["stat"]], x$wald[["p"]],
                    if (x$wald[["p"]] < 0.05) "rejects at 5%" else "does not reject at 5%"))
    }
    if (!is.null(x$equiv)) {
        q <- x$equiv
        cat(sprintf("Equivalence test: average %.3f, 90%% interval [%.3f, %.3f], margin +/- %.3f, p = %.3f (%s)\n",
                    q$estimate, q$ci90[1], q$ci90[2], q$margin, q$p,
                    if (is.na(q$reject)) "not available" else
                    if (q$reject) "rejects: the average lies within the margin" else
                        "does not reject"))
    }
    if (!is.null(x$flat) && is.finite(x$flat[["p"]])) {
        cat(sprintf("Flatness test of the held-out curve: p = %.3f (%s)\n", x$flat[["p"]],
                    if (x$flat[["p"]] < 0.05) "rejects at 5%" else "does not reject at 5%"))
    }
    invisible(x)
}

## ------------------------------------------------------------------ ##
## fect_cm(): causal moderation by inverse-GPS weighting of the gaps
## ------------------------------------------------------------------ ##

## the GPS weights of every cell: the model is fitted on the treated cells
## (pooled over periods) and evaluated at every cell's (M, H)
.mod_gps_weights <- function(cl, type, family.cont = "normal") {
    H <- cl$extra$H
    tr <- cl$D == 1
    Ht <- H[tr, , drop = FALSE]
    if (type == "discrete") {
        if (cl$G != 2L) stop("fect_cm() supports a binary or continuous moderator in this version.",
                             call. = FALSE)
        z <- as.integer(cl$g[tr] == 2L)
        f <- suppressWarnings(stats::glm.fit(cbind(1, Ht), z, family = stats::binomial()))
        cf <- f$coefficients; cf[is.na(cf)] <- 0
        p1 <- stats::plogis(as.vector(cbind(1, H) %*% cf))
        r <- ifelse(cl$g == 2L, p1, 1 - p1)
    } else {
        f <- stats::lm.fit(cbind(1, Ht), cl$m[tr])
        cf <- f$coefficients; cf[is.na(cf)] <- 0
        s <- sqrt(mean(f$residuals^2))
        r <- stats::dnorm(cl$m, as.vector(cbind(1, H) %*% cf), s)
    }
    1 / r
}

#' Causal moderation by inverse-GPS weighting of the gaps
#'
#' Estimates causal moderation (CM) from a fit with a moderator by
#' weighting each treated cell's gap by the inverse of the moderator's
#' estimated generalized propensity score (GPS) given pre-moderator history
#' \eqn{H}. The GPS model is fitted on the treated cells, pooled over
#' periods: a logit for a binary moderator, a normal linear model for a
#' continuous one (\eqn{r_t(m \mid h)} is the normal density at \eqn{m}).
#' Every bootstrap draw or jackknife replicate refits the first stage and the
#' GPS model. The held-out
#' gaps (the last \code{k} pre-treatment periods held out together) are
#' weighted the same way, and the balance of \eqn{H} between moderator
#' groups (binary) or its correlation with the moderator (continuous) is
#' reported before and after weighting.
#'
#' CM needs, beyond parallel trends given \eqn{H}, that the moderator is as
#' good as randomly assigned given \eqn{H} (exchangeability) and positivity.
#' The weighted held-out gaps check the trend condition only on average over
#' \eqn{H}; balance checks the GPS model; exchangeability cannot be tested.
#' The gaps can come from any first stage; here they come from the fit's
#' (unit effects, moderator-specific period effects, covariates).
#'
#' @inheritParams fect_moderate
#' @param gps a one-sided formula naming the columns of \code{data} that
#'   form the pre-moderator history \eqn{H}, e.g. \code{~ h1 + h2}. Terms
#'   are bare column names.
#' @param data a data frame with the two index columns of the fit and the
#'   columns in \code{gps} (unit-level or unit-by-period values).
#' @param trim drop treated cells whose weight exceeds this value (default:
#'   no trimming).
#' @return An object of class \code{fect_cm}: \code{estimates} (CM levels
#'   and contrast, or slope and curve), \code{by.time}, \code{heldout} (the
#'   weighted held-out differences with the Wald test), \code{balance},
#'   \code{weights} (summary), \code{pt}, \code{n.unsupported} and
#'   \code{draws}. \code{n.unsupported} counts the \code{treated} and
#'   \code{heldout} cells of the full sample in periods whose effect the
#'   first stage cannot estimate. A message gives the count when it is
#'   positive, and says whether the cells are kept (continuous moderator) or
#'   left out.
#' @seealso \code{\link{fect_moderate}}, \code{\link{fect_pb}}
#' @examples
#' \donttest{
#' data(sim_mod)
#' out <- fect(Y ~ D, data = sim_mod, index = c("id", "time"),
#'             moderator = "M", parallel = FALSE)
#' cm <- fect_cm(out, gps = ~ H, data = sim_mod, nboots = 50, seed = 1)
#' cm
#' }
#' @export
fect_cm <- function(x, gps, data, levels = NULL, grid = NULL, k = 3, trim = NULL,
                    nboots = 200, vartype = c("bootstrap", "jackknife"), cl = NULL,
                    strata = NULL, boot.units = NULL,
                    seed = NULL, cores = 1, alpha = 0.05, keep.draws = TRUE) {
    mo <- .mod_check(x)
    vartype <- match.arg(vartype)
    lv <- .mod_levels(mo, levels)
    if (!inherits(gps, "formula") || length(gps) != 2L) {
        stop("\"gps\" must be a one-sided formula such as ~ h1 + h2.", call. = FALSE)
    }
    hv <- all.vars(gps)
    if (!length(hv) || !all(hv %in% names(data))) {
        stop("The columns in \"gps\" must be in \"data\".", call. = FALSE)
    }
    if (!all(mo$index %in% names(data))) {
        stop("\"data\" must have the index columns ", paste(mo$index, collapse = ", "), ".",
             call. = FALSE)
    }
    cells <- mo$cells
    H <- sapply(hv, function(v) as.numeric(.mod_cell_vec(mo, data[, c(mo$index, v)], "data")))
    H <- matrix(H, ncol = length(hv), dimnames = list(NULL, hv))
    vary <- vapply(hv, function(v) any(tapply(H[, v], cells$u, function(z) {
        z <- z[!is.na(z)]; length(z) > 1L && any(z != z[1])
    })), logical(1))
    if (any(vary)) {
        stop("The GPS covariates must be fixed within units (measured before treatment): ",
             paste(hv[vary], collapse = ", "), " varies.", call. = FALSE)
    }
    need <- cells$D == 1 | (cells$D == 0 & !is.na(cells$rel) & cells$rel >= -k & cells$rel <= -1)
    if (anyNA(H[need, ])) {
        stop("H is missing for some treated or held-out cells.", call. = FALSE)
    }
    H[is.na(H)] <- 0
    cells$extra <- list(H = H)
    k <- .mod_default_k(cells, k)
    tr <- cells$D == 1
    post.times <- sort(unique(cells$rel[tr & !is.na(cells$rel)]))
    type <- mo$type
    gfun <- function(cl) {
        w <- .mod_gps_weights(cl, type)
        if (!is.null(trim)) w[w > trim] <- 0
        w
    }
    opt <- list(type = type, period.fx = mo$period.fx, Xmain = mo$Xmain,
                ref = lv[["ref"]], tgt = lv[["tgt"]], G = cells$G, post = TRUE,
                post.times = post.times, gps = gfun,
                ho = list(k = k, unit.k = FALSE, singles = integer(0)))
    if (type == "continuous") {
        if (is.null(grid)) grid <- .mod_grid(cells$m[tr])
        opt$grid <- grid; opt$window <- range(grid); opt$ho.grid <- grid
    }
    n.uns <- .mod_support(cells, mo$period.fx, opt$ho)
    .mod_support_msg(n.uns, mo$period.fx, unlinked = .mod_unlinked(cells, mo$period.fx, opt$ho))
    r <- .mod_run(mo, opt, nboots, seed, cl, strata, boot.units, cores, cells = cells,
                  vartype = vartype)
    pt <- r$pt; dr <- r$draws
    if (type == "discrete") {
        nm <- c(paste0("lev", seq_len(cells$G)), "post")
        est <- .mod_summ(pt, dr, nm, alpha, vartype)
        est$term <- c(paste0("CM level: ", mo$levels),
                      paste0("CM contrast: ", mo$levels[lv[2]], " - ", mo$levels[lv[1]]))
    } else {
        est <- .mod_summ(pt, dr, "post", alpha, vartype)
        est$term <- "CM slope (weighted least squares)"
    }
    est <- est[, c("term", "estimate", "se", "ci.lower", "ci.upper")]
    bt <- do.call(rbind, lapply(post.times, function(s) {
        e <- .mod_summ(pt, dr, paste0("post_", s), alpha, vartype)
        e$event.time <- s
        e
    }))
    ho <- .mod_summ(pt, dr, paste0("ho_", seq_len(k)), alpha, vartype)
    ho$event.time <- -seq_len(k)
    hn <- paste0("ho_", seq_len(k))
    wald <- if (is.null(dr)) NULL else .mod_wald(unname(pt[hn]), dr[, hn, drop = FALSE], vartype)
    ## balance on H among treated cells, before and after weighting
    w <- gfun(cells)
    bal <- .mod_balance(cells, tr, H, w, type, lv)
    curve <- if (type == "continuous") rbind(
        .mod_curve(pt, dr, grid, "poc_", "post-treatment", alpha, vartype),
        .mod_curve(pt, dr, grid, "hoc_", "held-out", alpha, vartype)) else NULL
    out <- list(estimates = est, by.time = bt, heldout = ho, wald = wald, balance = bal,
                curve = curve, weights = summary(w[tr]), gps = gps, type = type,
                moderator = mo$name, levels = mo$levels,
                contrast.levels = if (type == "discrete") mo$levels[lv] else NULL,
                k = k, grid = grid, nboots = if (is.null(dr)) 0L else nrow(dr), vartype = vartype,
                alpha = alpha, pt = pt, n.unsupported = n.uns, call = match.call(),
                hist = if (type == "continuous") list(post = cells$m[tr],
                    heldout = cells$m[cells$D == 0 & !is.na(cells$rel) & cells$rel >= -k & cells$rel <= -1]) else NULL)
    if (isTRUE(keep.draws)) out$draws <- dr
    class(out) <- c("fect_cm")
    out
}

.mod_balance <- function(cells, tr, H, w, type, lv) {
    Ht <- H[tr, , drop = FALSE]; wt <- w[tr]
    if (type == "discrete") {
        g <- cells$g[tr]
        a <- g == lv[["tgt"]]; b <- g == lv[["ref"]]
        smd <- function(ww) apply(Ht, 2, function(h) {
            m1 <- sum(ww[a] * h[a]) / sum(ww[a]); m0 <- sum(ww[b] * h[b]) / sum(ww[b])
            (m1 - m0) / sqrt((stats::var(h[a]) + stats::var(h[b])) / 2)
        })
        data.frame(variable = colnames(H), smd.before = smd(rep(1, length(wt))),
                   smd.after = smd(wt), row.names = NULL)
    } else {
        m <- cells$m[tr]
        wc <- function(ww) apply(Ht, 2, function(h) {
            stats::cov.wt(cbind(m, h), wt = ww / sum(ww), cor = TRUE)$cor[1, 2]
        })
        data.frame(variable = colnames(H), cor.before = wc(rep(1, length(wt))),
                   cor.after = wc(wt), row.names = NULL)
    }
}

#' @export
print.fect_cm <- function(x, digits = 3, ...) {
    cat("Causal moderation by", x$moderator, "with inverse-GPS weights, GPS model",
        deparse(x$gps), "\n")
    .mod_print_vartype(x)
    .mod_print_unsupported(x)
    e <- x$estimates; e[, -1] <- round(e[, -1], digits); print(e, row.names = FALSE)
    cat("\nWeighted held-out differences (last", x$k, "periods held out together):\n")
    h <- x$heldout; h[, 1:4] <- round(h[, 1:4], digits)
    print(h[, c("event.time", "estimate", "se", "ci.lower", "ci.upper")], row.names = FALSE)
    if (!is.null(x$wald) && is.finite(x$wald[["p"]])) cat(sprintf("Joint Wald test: p = %.3f\n", x$wald[["p"]]))
    cat("\nBalance on H among treated cells:\n")
    b <- x$balance; b[, -1] <- round(b[, -1], digits); print(b, row.names = FALSE)
    invisible(x)
}

## ------------------------------------------------------------------ ##
## fect_carryover(): hold out the first untreated periods after a spell
## ------------------------------------------------------------------ ##

#' Carryover check by moderator group
#'
#' Holds out the first \code{L} untreated periods after each treatment
#' spell ends, refits the first stage on the other untreated cells, and
#' reports the mean held-out gap of each moderator group and their
#' difference, as in the carryover test of Liu, Wang and Xu (2024). Gaps
#' away from zero point to carryover, unless post-spell untreated outcomes
#' depart from the model for another reason.
#'
#' @inheritParams fect_moderate
#' @param L the number of untreated periods after a spell to hold out. Periods
#'   are counted from the end of the spell: one without an outcome counts, but
#'   has nothing to hold out.
#' @return An object of class \code{fect_carryover} with \code{estimates}, a
#'   data frame of the group means and the difference by period after the
#'   spell, and \code{n.unsupported}, the number of held-out cells
#'   (\code{carryover}) in periods whose effect the first stage cannot
#'   estimate. These cells are left out, with a message.
#' @export
fect_carryover <- function(x, L = 1, levels = NULL, nboots = 200,
                           vartype = c("bootstrap", "jackknife"), cl = NULL,
                           strata = NULL, boot.units = NULL, seed = NULL, cores = 1,
                           alpha = 0.05, keep.draws = TRUE) {
    mo <- .mod_check(x)
    vartype <- match.arg(vartype)
    if (mo$type != "discrete") stop("fect_carryover() needs a discrete moderator.", call. = FALSE)
    lv <- .mod_levels(mo, levels)
    L <- as.integer(L)
    if (is.null(mo$cells$after)) mo$cells$after <- .mod_after(x)
    opt <- list(type = mo$type, period.fx = mo$period.fx, Xmain = mo$Xmain,
                ref = lv[["ref"]], tgt = lv[["tgt"]], G = mo$cells$G, post = FALSE,
                carry = L)
    unt <- mo$cells$D == 0
    co <- unt & as.vector(.mod_after_spell(mo$cells, L))
    n.uns <- c(carryover = .mod_unsupported(mo$cells, unt & !co, co, mo$period.fx))
    .mod_support_msg(n.uns, mo$period.fx,
                     unlinked = .mod_unsupported(mo$cells, unt & !co, co, mo$period.fx, TRUE) > 0)
    r <- .mod_run(mo, opt, nboots, seed, cl, strata, boot.units, cores, vartype = vartype)
    pt <- r$pt; dr <- r$draws
    if (all(is.na(pt[paste0("carry_", seq_len(L))]))) {
        ## which group has held-out cells in which period after the spell
        has <- vapply(lv, function(k) {
            seq_len(L) %in% mo$cells$after[co & mo$cells$g == k]
        }, logical(L))
        has <- matrix(has, nrow = L)
        none <- colSums(has) == 0
        within <- paste("within L =", L, if (L == 1L) "period" else "periods")
        if (any(none)) {
            stop("No untreated periods with an outcome follow a treatment spell ", within,
                 if (any(co)) paste0(" for ", mo$name, " = ",
                                     paste(mo$levels[lv[none]], collapse = " or ")),
                 ", so there is no difference to report.", call. = FALSE)
        }
        both <- which(rowSums(has) == 2)
        if (length(both) == 0) {
            stop("The two values of ", mo$name, " have untreated periods with an outcome ",
                 within, " after a treatment spell, but not in the same period, so there ",
                 "is no difference to report.", call. = FALSE)
        }
        lost <- vapply(lv, function(k) anyNA(pt[paste0("carrylev", k, "_", both)]), logical(1))
        stop("The carryover difference cannot be estimated. Untreated periods do follow a ",
             "treatment spell for both values of ", mo$name, ", but once they are held out, ",
             "too few untreated cells are left to estimate the period or unit effects for ",
             mo$name, " = ", paste(mo$levels[lv[lost]], collapse = " and "),
             ".", call. = FALSE)
    }
    est <- do.call(rbind, lapply(seq_len(L), function(s) {
        nm <- c(paste0("carrylev", c(lv[["ref"]], lv[["tgt"]]), "_", s), paste0("carry_", s))
        e <- .mod_summ(pt, dr, nm, alpha, vartype)
        e$period.after <- s
        e$term <- c(mo$levels[lv], "difference")
        e
    }))
    est <- est[, c("period.after", "term", "estimate", "se", "ci.lower", "ci.upper")]
    out <- list(estimates = est, moderator = mo$name, L = L, pt = pt, alpha = alpha,
                nboots = if (is.null(dr)) 0L else nrow(dr), vartype = vartype,
                n.unsupported = n.uns, call = match.call())
    if (isTRUE(keep.draws)) out$draws <- dr
    class(out) <- "fect_carryover"
    out
}

#' @export
print.fect_carryover <- function(x, digits = 3, ...) {
    cat("Carryover check by", x$moderator, ": first", x$L,
        "untreated period(s) after a spell held out\n")
    .mod_print_vartype(x)
    .mod_print_unsupported(x)
    e <- x$estimates; e[, 3:6] <- round(e[, 3:6], digits); print(e, row.names = FALSE)
    invisible(x)
}

## replace event times (data frame of index columns + value); treated cells
## without a value keep fect's event time
.mod_set_rel <- function(mo, cells, event.time) {
    if (is.null(event.time)) return(cells)
    rel <- as.integer(.mod_cell_vec(mo, event.time, "event.time"))
    keep <- is.na(rel) & cells$D == 1
    rel[keep] <- cells$rel[keep]
    cells$rel <- rel
    cells
}

## the number of target cells whose period effect the first stage that
## imputes them cannot estimate (point estimate sample): the treated cells
## and the cells held out together, with `ho` as in .mod_pass()
.mod_support <- function(cells, period.fx, ho = NULL, unlinked = FALSE) {
    unt <- cells$D == 0
    n <- c(treated = .mod_unsupported(cells, unt, cells$D == 1, period.fx, unlinked),
           heldout = 0L)
    if (is.null(ho)) return(n)
    held <- unt & !is.na(cells$rel) & cells$rel >= -ho$k & cells$rel <= -1
    if (isTRUE(ho$unit.k)) held <- .mod_unit_k(cells, held)
    n[["heldout"]] <- .mod_unsupported(cells, unt & !held, held, period.fx, unlinked)
    n
}

## is there such a cell in a period with untreated cells, none of which connects
## the period to the cell's unit?
.mod_unlinked <- function(cells, period.fx, ho = NULL) {
    sum(.mod_support(cells, period.fx, ho, unlinked = TRUE)) > 0
}

## the same for the periods held out one at a time, summed over them
.mod_support_single <- function(cells, period.fx, singles) {
    unt <- cells$D == 0
    sum(vapply(singles, function(s) {
        held <- unt & !is.na(cells$rel) & cells$rel == -s
        .mod_unsupported(cells, unt & !held, held, period.fx)
    }, integer(1)))
}

## a message with these counts when they are positive, and what is done with
## the cells
.mod_support_msg <- function(n, period.fx, drop = FALSE, unlinked = FALSE) {
    if (sum(n) > 0) {
        what <- c(treated = " treated", heldout = " held-out", carryover = " held-out")
        message(paste0(n, what[names(n)], collapse = " and "), " cells lie in periods whose ",
                "period effect the first stage cannot estimate (no untreated cells",
                if (period.fx == "specific") " in the moderator group" else "",
                if (unlinked) ", or none that connect the period to the unit's untreated periods",
                if (period.fx == "linear") ", or one moderator value" else "",
                "); ", if (period.fx == "linear" && !drop)
                    "their gaps use the reference period's effect." else "they are left out.")
    }
    invisible(sum(n))
}
