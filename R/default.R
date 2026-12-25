## Causal inference using counterfactual estimators
## (fect: fixed effects counterfactuals)

## MAIN FUNCTION
## fect.formula()
## fect.default()

## DEPENDENT FUNCTIONS
## fect_fe() ## interactive fixed effects model
## fect_mc() ## matrix completion
## fect_boot() ## bootstrap

## fitness test
## fect_test ## wild bootstrap

## METHODS
## print.fect()
## plot.fect()

## several supporting functions

#####################################################################
## A Shell Function
#####################################################################

## generic function
fect <- function(
    formula = NULL,
    data, # a data frame (long-form)
    Y, # outcome
    D, # treatment
    X = NULL, # time-varying covariates
    W = NULL, # weight column name; convenience default for both roles
    W.est = NULL, # weight column for outcome-model fit (overrides W);
                  # NULL falls back to W
    W.agg = NULL, # weight column for ATT aggregation (overrides W);
                  # NULL falls back to W
    group = NULL, # cohort
    na.rm = FALSE, # remove missing values
    index, # c(unit, time) indicators
    force = "two-way", # fixed effects demeaning
    time.component.from = "notyettreated", # factor estimation sample: "notyettreated" or "nevertreated"
    em = TRUE, # EM algorithm for missing data; FALSE uses direct SVD (requires complete estimation sample)
    r = NULL, # number of factors; NULL = cross-validate 0:5 (ife/gsynth) or 0 (fe/cfe)
    lambda = NULL, # mc method: regularization parameter
    nlambda = 10, ## mc method: regularization parameter
    CV = NULL, # cross-validation
    k = 20, # times of CV
    cv.prop = 0.1, ## fraction of eligible units sampled per fold (rolling) / proportion of obs masked per round (block)
    cv.method = "rolling", ## CV masking strategy (default flipped from "all_units" in v2.3.0)
    cv.nobs = 3, ## cv taking consecutive units
    cv.donut = 1, ## cv mspe (default flipped from 0 to match cv.buffer = 1 in v2.3.0)
    cv.buffer = 1, ## past-side buffer for cv.method = "rolling"
    criterion = "mspe", # for ife model: mspe, pc or both
    binary = FALSE, # probit model
    QR = FALSE, # QR or SVD for binary probit
    method = "fe", # method: e for fixed effects; ife for interactive fe; mc for matrix completion
    se = FALSE, # report uncertainties
    vartype = "bootstrap", # bootstrap or jackknife
    para.error = "auto", # parametric bootstrap error strategy: "auto", "ar", "empirical", "wild"
    cl = NULL,
    ci.method = "normal", # CI method for fect's est.* slots: "normal" (Wald: theta_hat +- z * SE) or "basic" (reflected pivot, Davison-Hinkley 1997 Sec. 5.2.1). For percentile / bc / bca on alternative estimands (att.cumu, aptt, log.att), call estimand(fit, type, ci.method) post-fit
    quantile.CI = NULL, # DEPRECATED: use ci.method instead. NULL sentinel = "not supplied"; legacy FALSE -> ci.method = "normal", legacy TRUE -> ci.method = "basic"
    nboots = 200, # number of bootstraps (sufficient for SE / normal CI; bump to 1000+ for tail-quantile CIs in estimand())
    alpha = 0.05, # significance level
    parallel = TRUE, # parallel computing
    cores = NULL, # number of cores
    tol = 1e-5, # tolerance level (tightened from 1e-3 in v2.4.3)
    max.iteration = 5000,
    seed = NULL, # set seed
    min.T0 = NULL, # minimum T0
    max.missing = NULL, # maximum missing
    proportion = 0.3, # use to fit the f test and equivalence test
    pre.periods = NULL, # fit test period
    f.threshold = 0.5, # equiv
    tost.threshold = NULL, # equiv
    knots = NULL,
    degree = 2, # wald = FALSE, # fit test
    group.fe = NULL, # additional additive FE columns absorbed via CFE machinery
    cfe = NULL,
    Z = NULL,
    gamma = NULL,
    Q = NULL,
    kappa = NULL,
    Q.type = NULL, # c(1,2,3,"bspline") or c("linear", "quadratic", "cubic", "bspline")
    Q.bspline.degree = NULL, # used only when Q.type includes "bspline"
    Z.param = NULL,
    Q.param = NULL,
    balance.period = NULL, # the pre and post periods for balanced samples
    fill.missing = FALSE, # whether to balance missing observations
    placeboTest = FALSE, # placebo test
    placebo.period = NULL, # placebo test period
    carryoverTest = FALSE, # carry-over test
    carryover.period = NULL, # carry-over period
    carryover.rm = NULL,
    loo = FALSE, # leave one period out placebo
    dloo = FALSE, # double (cohort-wise) leave-one-out pre-trend placebo (closed-form overlay; no refit)
    dloo.adjust = FALSE, # with dloo: use Liu's pre-treatment-average baseline instead of the leave-one-out baseline
    dloo.beta = "common", # with dloo and covariates: "common" uses the fit's beta; "cohort" re-estimates beta per (cohort, period)
    permute = FALSE, ## permutation test
    m = 2, ## block length
    normalize = FALSE, # accelerate option
    keep.sims = FALSE, # keep individual bootstrap/jackknife simulations
    conformal.diag = 0, # vartype = "conformal": number of pre-treatment diagnostic dates
    conformal.score = "absolute", # vartype = "conformal", method = "fe": score of the units
    conformal.block = FALSE, # vartype = "conformal": block Jackknife+ for averages
    conformal.relabel = 0, # vartype = "conformal": relabeling-test draws
    cm = FALSE, # causal moderation
    loading.bound = "none",           # simplex projection of treated loadings
    gamma.loading = NULL,             # scalar gamma for simplex; NULL = CV
    gamma.loading.grid = NULL,        # optional grid for gamma CV
    cv.rule = "min",                  # CV selection rule: "min" (default since 2.4.7, #167), "1se", "1pct"
    moderator = NULL,                 # moderator column: moderator-specific period effects (2.5.3)
    moderator.fe = "specific",        # "specific" or "common" period effects with a moderator
    moderator.fix = TRUE              # fix the moderator at each unit's last pre-treatment value
) {
    UseMethod("fect")
}

## Parse a model formula whose terms must be bare column names.
## Returns list(Y = <outcome name>, rhs = <right-hand-side names, in order,
## each once>). Before 2.4.7 formulas were read with all.vars(), so
## `log(Y + 20) ~ D` fitted Y ~ D, `factor(g)` became one linear slope, and
## `X1 * X2` became X1 + X2, all without a message. Intercept specifiers
## (`+ 0`, `0 +`, `+ 1`, `1 +`, `- 0`, `- 1`, a leading `-1`) are accepted
## and ignored, as before: fect always includes its own fixed effects.
## Used by fect.formula() and interFE.formula().
.fect_formula_names <- function(formula, fun = "fect") {
    if (!inherits(formula, "formula") || length(formula) != 3L) {
        stop(fun, "() needs a two-sided formula such as Y ~ D + X1 + X2.",
             call. = FALSE)
    }
    is_icpt <- function(e) is.numeric(e) && length(e) == 1L && e %in% c(0, 1)
    flat <- function(e) {
        if (is.call(e) && identical(e[[1L]], as.name("+")) && length(e) == 3L) {
            return(c(flat(e[[2L]]), flat(e[[3L]])))
        }
        if (is.call(e) && identical(e[[1L]], as.name("-")) && length(e) == 3L) {
            ## `... - 1` / `... - 0` drop the intercept; any other `- term`
            ## is reported on its own (not as the whole left operand)
            if (is_icpt(e[[3L]])) return(flat(e[[2L]]))
            return(c(flat(e[[2L]]), list(call("-", e[[3L]]))))
        }
        if (is.call(e) && identical(e[[1L]], as.name("-")) && length(e) == 2L &&
            is_icpt(e[[2L]])) {
            return(list()) # leading `-1` / `-0`
        }
        if (is_icpt(e)) return(list()) # `+ 0`, `0 +`, `+ 1`, `1 +`
        list(e)
    }
    is_colname <- function(e) is.name(e) && !identical(as.character(e), ".")
    lhs <- formula[[2L]]
    rhs <- flat(formula[[3L]])
    bad <- c(
        if (!is_colname(lhs)) deparse1(lhs),
        vapply(Filter(Negate(is_colname), rhs), deparse1, "")
    )
    if (length(bad) > 0L) {
        stop(
            fun, "() formulas take bare column names only; ",
            if (length(bad) == 1L) "not a column name: " else "not column names: ",
            paste0("`", bad, "`", collapse = ", "), ". ",
            "Create the variable first (for example data$logY <- log(data$Y + 20)) ",
            "and use its name in the formula. For a categorical covariate, create ",
            "numeric dummy columns first (for example with model.matrix()); for an ",
            "interaction, create the product column first.",
            call. = FALSE
        )
    }
    if (length(rhs) == 0L) {
        stop(
            fun, "() needs ",
            if (fun == "fect") "a treatment variable" else "at least one covariate",
            " on the right-hand side of the formula, for example ",
            if (fun == "fect") "Y ~ D + X1." else "Y ~ X1 + X2.",
            call. = FALSE
        )
    }
    Yname <- as.character(lhs)
    rhs <- unique(vapply(rhs, as.character, ""))
    if (Yname %in% rhs) {
        stop(
            "The outcome \"", Yname, "\" also appears on the right-hand side ",
            "of the formula.",
            call. = FALSE
        )
    }
    list(Y = Yname, rhs = rhs)
}

## With normalize = TRUE the covariates are divided by sd(Y) = s for fitting.
## Multiplying by s again can change a value in its last digit, so that 30 is
## no longer equal to 30. Each value of the stored array `x` is therefore
## looked up among its own covariate's values in the data divided by s
## (`given`: the covariate columns, in the array's order).
.fect_given_values <- function(x, given, s) {
    if (length(given) != dim(x)[3]) return(x * s)
    for (i in seq_along(given)) {
        v <- unique(as.numeric(given[[i]]))
        k <- match(x[, , i], v / s)
        x[, , i] <- ifelse(is.na(k), x[, , i] * s, v[k])
    }
    x
}

## The data.long slot of a fit: the input panel's index, outcome and
## treatment columns. With a factor time index whose levels are not numbers
## the time column holds level positions internally (see time.labels in
## fect.default()); return it as a factor of the labels, in level order.
.fect_data_long <- function(d, time, time.labels) {
    if (!is.null(time.labels)) {
        d[[time]] <- factor(time.labels[d[[time]]], levels = time.labels)
    }
    d
}

## fect(group = ): the period in which each treated unit is first treated and
## its group in that period, from the long data `d`. Read before rows with
## missing values are dropped, so that two adoption cohorts are not taken
## for one when the first treated period of one of them drops out.
.group_first_treated <- function(d, id, time, D, group) {
    tr <- which(d[[D]] %in% 1 & !is.na(d[[time]]))
    tr <- tr[order(d[[time]][tr])]
    tr <- tr[!duplicated(d[[id]][tr])]
    data.frame(id = d[[id]][tr], time = d[[time]][tr], group = d[[group]][tr])
}

## TRUE when units first treated in the same period are in different groups;
## a unit whose group is missing there is left out
.group_splits_cohort <- function(first) {
    first <- first[!is.na(first$group), , drop = FALSE]
    pairs <- !duplicated(first[, c("time", "group")])
    any(duplicated(first$time[pairs]))
}

## TRUE for a fit that a function of the package makes for itself: the first
## stage of a fit with a moderator, and refits that show their messages
.fect_own_refit <- function() {
    for (i in seq_len(sys.nframe())) {
        f <- sys.function(i)
        if (identical(f, .fect_moderator_fit) || identical(f, .loading_trim) ||
            identical(f, r.cv.rolling)) {
            return(TRUE)
        }
    }
    FALSE
}

## Z.param and Q.param as a list with, for each grouping, the names of the
## variables it applies to: list(block = c("Z1", "Z2")). The reverse,
## list(Z1 = "block", Z2 = "block"), is read, too. (Before 2.5.4 only the reverse
## was, although the documentation gave the first form, and of two variables with
## the same grouping only the first entered the model.)
.cfe_param <- function(param, vars, groups, arg, var.arg, group.arg) {
    if (is.null(param)) return(NULL)
    if (is.null(vars)) {
        stop("\"", arg, "\" needs the variables in \"", var.arg, "\".", call. = FALSE)
    }
    form <- paste0(arg, " = list(", if (is.null(groups)) "grouping" else groups[1],
                   " = \"", vars[1], "\")")
    param <- lapply(as.list(param), as.character)
    if (is.null(names(param)) || any(names(param) == "")) {
        stop("\"", arg, "\" must be a list with names, such as ", form, ".", call. = FALSE)
    }
    if (all(names(param) %in% vars) && !all(unlist(param) %in% vars)) {
        param <- split(rep(names(param), lengths(param)),
                       factor(unlist(param), levels = unique(unlist(param))))
    }
    q <- function(x) paste0("\"", x, "\"", collapse = ", ")
    unknown <- setdiff(unlist(param), vars)
    if (length(unknown) > 0) {
        stop("\"", arg, "\" names ", q(unknown), ", which is not in \"", var.arg,
             "\" (", q(vars), "). Give the variables of each grouping, such as ",
             form, ".", call. = FALSE)
    }
    if (!is.null(groups) && !setequal(names(param), groups)) {
        stop("\"", arg, "\" and \"", group.arg, "\" must name the same groupings: ",
             q(names(param)), " and ", q(groups), ".", call. = FALSE)
    }
    left <- setdiff(vars, unlist(param))
    if (length(left) > 0) {
        stop("\"", arg, "\" gives no grouping for ", q(left), ", so it would not ",
             "enter the model. Add it, or remove it from \"", var.arg, "\".", call. = FALSE)
    }
    lapply(split(unlist(param, use.names = FALSE), factor(rep(names(param), lengths(param)), levels = unique(names(param)))), unique)
}

## Z and the kappa labels belong to a unit, Q and the gamma labels to a
## period (#168). Read them from the long data, one value per unit or
## period, and stop when a variable varies within a unit or a period.
## data: the long data, one row per observed unit-period, holding `cols`
## and `by` (the id or the time column). levels: the sorted unique values
## of `by`, in the order of the panel's units (columns) or periods (rows);
## labels: what to call them in messages. Values (numeric = TRUE: Z, Q)
## are compared with a relative tolerance and rows with a missing value
## are skipped; labels (gamma, kappa) are compared as given and returned
## as 1-based codes in their sorted order (the C++ maps labels to groups
## by sorted unique value, so the codes give the same groups as the raw
## labels). Returns a length(levels) x length(cols) numeric matrix.
.cfe_by_level <- function(data, cols, by, levels, what, level.name,
                          labels = levels, numeric = TRUE, tol = 1e-8) {
    g <- match(data[[by]], levels)
    out <- matrix(0, length(levels), length(cols))
    same <- if (level.name == "unit") {
        "in every period of a unit"
    } else {
        "for every unit in a period"
    }
    for (j in seq_along(cols)) {
        x <- data[[cols[j]]]
        if (numeric) {
            if (is.logical(x)) {
                x <- as.numeric(x)
            }
            if (!is.numeric(x)) {
                stop(sprintf("\"%s\" (%s) must be numeric.", cols[j], what),
                     call. = FALSE)
            }
            ok <- !is.na(x)
            first <- match(seq_along(levels), g[ok])
            if (anyNA(first)) {
                stop(sprintf("\"%s\" (%s) is missing in every row of %s %s.",
                             cols[j], what, level.name,
                             labels[which(is.na(first))[1]]),
                     call. = FALSE)
            }
            ref <- x[ok][first]
            diff <- abs(x[ok] - ref[g[ok]])
            scale <- abs(ref[g[ok]])
            rel <- ifelse(scale > tol, diff / scale, diff)
            if (any(rel > tol)) {
                stop(sprintf(
                    "\"%s\" (%s) varies within %s %s; it must be the same %s.",
                    cols[j], what, level.name,
                    labels[g[ok][which(rel > tol)[1]]], same
                ), call. = FALSE)
            }
            out[, j] <- ref
        } else {
            if (is.factor(x)) {
                x <- as.character(x)
            }
            if (anyNA(x)) {
                stop(sprintf("\"%s\" (%s) has missing values (%s %s).",
                             cols[j], what, level.name,
                             labels[g[which(is.na(x))[1]]]),
                     call. = FALSE)
            }
            ref <- x[match(seq_along(levels), g)]
            bad <- which(x != ref[g])
            if (length(bad) > 0) {
                stop(sprintf(
                    "\"%s\" (%s) varies within %s %s; it must be the same %s.",
                    cols[j], what, level.name, labels[g[bad[1]]], same
                ), call. = FALSE)
            }
            out[, j] <- match(ref, sort(unique(ref)))
        }
    }
    out
}

## An extra fixed-effect label (index[3:], group.fe) belongs to a cell
## (#171). Return the periods x units matrix of the labels of `col`, read
## from the long data `data` (one row per observed unit-period, with the
## id column `id` and the time column `time`). An absent cell takes the
## unit's label when every observed cell of the unit has the same one (a
## grouping nested in the units, as group.fe requires; the EM step then
## imputes the cell with its group effect, and the fit is the least
## squares fit of the observed cells) and is NA otherwise (cfe_iter()
## puts it in no group). The labels are the codes fect.default() made
## from the column.
.cfe_by_cell <- function(data, col, id, time, id.series, time.uni) {
    out <- matrix(NA_real_, length(time.uni), length(id.series))
    out[cbind(match(data[[time]], time.uni), match(data[[id]], id.series))] <-
        data[[col]]
    absent <- is.na(out)
    if (any(absent)) {
        unit.label <- apply(out, 2, function(v) {
            u <- unique(v[!is.na(v)])
            if (length(u) == 1L) u else NA_real_
        })
        fill <- matrix(unit.label, nrow(out), ncol(out), byrow = TRUE)
        take <- absent & !is.na(fill)
        out[take] <- fill[take]
    }
    out
}

## Tolerances of .fect_check_covariates()
.FECT_COV_NOVAR_TOL <- 1e-12  # centred norm / max(1, norm): no variation
## a covariate with a standard deviation below this is rounding error
.FECT_COV_NOVAR_SD <- 1e-10
.FECT_COV_ABSORB_TOL <- 1e-8  # norm after removing the FE / centred norm
.FECT_COV_QR_TOL <- 1e-7      # qr() tolerance, as in lm()
.FECT_COV_DEMEAN_TOL <- 1e-10 # fixest::demean() convergence

## Remove fixed effects `fe` (a list of equal-length group codes) from the
## columns of `Xm`; with no fixed effect, remove the column means (the
## model's grand mean).
.fect_cov_demean <- function(Xm, fe) {
    if (length(fe) == 0L) {
        return(sweep(Xm, 2L, colMeans(Xm)))
    }
    Xd <- fixest::demean(Xm, f = as.data.frame(fe), tol = .FECT_COV_DEMEAN_TOL,
                         iter = 10000L, nthreads = 1L, notes = FALSE)
    matrix(as.numeric(Xd), nrow = nrow(Xm))
}

## Covariates that cannot be estimated on the cells used to fit the model.
## X: TT x N x p covariate array; M: TT x N logical mask of the estimation
## cells; force: 0-3 as in fect.default(); extra.fe: TT x N x k array of
## additional fixed effects (cfe) or NULL. Checks, in this order: no
## variation on M; absorbed by the fixed effects (named when one fixed
## effect alone absorbs it); a linear combination of the covariates before
## it after removing the fixed effects (lm()'s rule: the earlier column of a
## collinear set is kept). Returns list(drop = <covariate positions>,
## message = <warning text or NULL>). scale: what normalize = TRUE divided the
## covariates by. The first check uses the values as the user gave them, so
## that it drops a covariate that is rounding error alone.
.fect_check_covariates <- function(X, M, force, Xname, extra.fe = NULL, scale = 1) {
    none <- list(drop = integer(0), message = NULL)
    p <- dim(X)[3]
    cells <- which(M)
    if (is.null(p) || p == 0L || length(cells) < 2L) {
        return(none)
    }
    Xm <- matrix(NA_real_, length(cells), p)
    for (j in seq_len(p)) {
        Xm[, j] <- X[, , j][cells] * scale
    }
    nrm <- function(v) sqrt(sum(v^2))
    reason <- rep(NA_character_, p)
    finite <- apply(Xm, 2L, function(v) all(is.finite(v)))
    c0 <- rep(NA_real_, p)
    c0[finite] <- apply(Xm[, finite, drop = FALSE], 2L, function(v) nrm(v - mean(v)))
    raw <- apply(Xm, 2L, nrm)

    ## (1) no variation on the estimation cells
    novar <- finite & c0 <= pmax(.FECT_COV_NOVAR_TOL * pmax(1, raw),
                                 .FECT_COV_NOVAR_SD * sqrt(length(cells)))
    reason[novar] <- "has no variation on the cells used to estimate the covariate coefficients"

    rest <- which(finite & !novar)
    if (length(rest) > 0L) {
        small <- .fect_small_unit(Xm)
        Xm <- sweep(Xm, 2L, small, "*")
        c0 <- c0 * small
        unit <- col(M)[cells]
        time <- row(M)[cells]
        fe <- list()
        if (force %in% c(1, 3)) fe$unit <- unit
        if (force %in% c(2, 3)) fe$time <- time
        if (!is.null(extra.fe) && length(dim(extra.fe)) == 3L) {
            for (k in seq_len(dim(extra.fe)[3])) {
                fe[[paste0("extra", k)]] <- extra.fe[, , k][cells]
            }
        }
        Xd <- .fect_cov_demean(Xm[, rest, drop = FALSE], fe)

        ## (2) absorbed by the fixed effects
        absorbed <- rep(FALSE, length(rest))
        if (length(fe) > 0L) {
            absorbed <- apply(Xd, 2L, nrm) <= .FECT_COV_ABSORB_TOL * c0[rest]
        }
        for (jj in which(absorbed)) {
            j <- rest[jj]
            zeroed_by <- function(g) {
                !is.null(g) && nrm(.fect_cov_demean(Xm[, j, drop = FALSE], list(g))) <=
                    .FECT_COV_ABSORB_TOL * c0[j]
            }
            reason[j] <- if (zeroed_by(fe$unit)) {
                "does not vary over time within units, so it is absorbed by the unit fixed effects"
            } else if (zeroed_by(fe$time)) {
                "does not vary across units within periods, so it is absorbed by the time fixed effects"
            } else if (length(fe) == 2L && !is.null(fe$unit) && !is.null(fe$time)) {
                "is the sum of a unit-level and a period-level variable, so it is absorbed by the unit and time fixed effects"
            } else {
                "is absorbed by the fixed effects"
            }
        }

        ## (3) linear combinations of the other covariates
        cand <- which(!absorbed)
        if (length(cand) > 1L) {
            q <- qr(Xd[, cand, drop = FALSE], tol = .FECT_COV_QR_TOL)
            if (q$rank < length(cand)) {
                alias <- rest[cand[q$pivot[-seq_len(q$rank)]]]
                reason[alias] <- "is a linear combination of other covariates (after removing the fixed effects)"
            }
        }
    }

    drop <- which(!is.na(reason))
    if (length(drop) == 0L) {
        return(none)
    }
    k <- length(drop)
    list(
        drop = drop,
        message = paste0(
            "Dropped ", k, if (k == 1L) " covariate" else " covariates",
            " that cannot be estimated on the cells used to fit the model: ",
            paste0("\"", Xname[drop], "\" ", reason[drop], collapse = "; "),
            ". ", if (k == 1L) "Its coefficient is" else "Their coefficients are",
            " reported as NA."
        )
    )
}

## Covariates dropped before the fit (see .fect_check_covariates()) get NA
## rows, so beta, est.beta, beta.boot (and, for binary models, marginal and
## est.marginal) keep one row per requested covariate, in the requested
## order. `keep` holds the positions of the covariates that were fitted.
.fect_restore_dropped_covariates <- function(out, keep, p.all, se, binary) {
    expand <- function(m, width) {
        if (length(keep) > 0L && !is.null(m) && NROW(m) == length(keep)) {
            m <- as.matrix(m)
            full <- matrix(NA_real_, p.all, ncol(m),
                           dimnames = list(NULL, colnames(m)))
            full[keep, ] <- m
            return(full)
        }
        matrix(NA_real_, p.all, width)
    }
    out$beta <- expand(out$beta, 1L)
    if (length(keep) == 0L) {
        out$validX <- 0
    }
    if (isTRUE(binary == TRUE)) {
        out$marginal <- expand(out$marginal, 1L)
    }
    if (isTRUE(se == TRUE)) {
        out$est.beta <- expand(out$est.beta, 5L)
        out$beta.boot <- expand(out$beta.boot, NCOL(out$att.avg.boot))
        if (isTRUE(binary == TRUE)) {
            out$est.marginal <- expand(out$est.marginal, 5L)
        }
    }
    out
}

## formula method

fect.formula <- function(
    formula = NULL,
    data, # a data frame (long-form)
    Y, # outcome
    D, # treatment
    X = NULL, # time-varying covariates
    W = NULL, # weights; convenience default for both roles
    W.est = NULL, # weight column for outcome-model fit; see fect()
    W.agg = NULL, # weight column for ATT aggregation; see fect()
    group = NULL, # cohort
    na.rm = FALSE, # remove missing values
    index, # c(unit, time) indicators
    force = "two-way", # fixed effects demeaning
    time.component.from = "notyettreated", # factor estimation sample: "notyettreated" or "nevertreated"
    em = TRUE, # EM algorithm for missing data; FALSE uses direct SVD (requires complete estimation sample)
    r = NULL, # number of factors; NULL = cross-validate 0:5 (ife/gsynth) or 0 (fe/cfe)
    lambda = NULL, # mc method: regularization parameter
    nlambda = 10, ## mc method: regularization parameter
    CV = NULL, # cross-validation
    k = 20, # times of CV
    cv.prop = 0.1, ## fraction of eligible units sampled per fold (rolling) / proportion of obs masked per round (block)
    cv.method = "rolling",
    cv.nobs = 3,
    cv.donut = 1, ## cv mspe (default flipped from 0 to match cv.buffer = 1 in v2.3.0)
    cv.buffer = 1, ## past-side buffer for cv.method = "rolling"
    criterion = "mspe", # for ife model: mspe, pc or both
    binary = FALSE, # probit model
    QR = FALSE, # QR or SVD for binary probit
    method = "fe", # method: fe for fixed effects; ife for interactive fe; mc for matrix completion
    se = FALSE, # report uncertainties
    vartype = "bootstrap", # bootstrap or jackknife
    para.error = "auto", # parametric bootstrap error strategy: "auto", "ar", "empirical", "wild"
    cl = NULL,
    ci.method = "normal", # CI method for fect's est.* slots: "normal" or "basic"
    quantile.CI = NULL, # DEPRECATED: use ci.method instead
    nboots = 200, # number of bootstraps (sufficient for SE / normal CI; bump to 1000+ for tail-quantile CIs in estimand())
    alpha = 0.05, # significance level
    parallel = TRUE, # parallel computing
    cores = NULL, # number of cores
    tol = 1e-5, # tolerance level (tightened from 1e-3 in v2.4.3)
    max.iteration = 5000,
    seed = NULL, # set seed
    min.T0 = NULL,
    max.missing = NULL,
    proportion = 0.3,
    pre.periods = NULL,
    f.threshold = 0.5, # equiv
    tost.threshold = NULL,
    knots = NULL,
    degree = 2, # wald = FALSE,
    group.fe = NULL,
    cfe = NULL,
    Z = NULL,
    gamma = NULL,
    Q = NULL,
    kappa = NULL,
    Q.type = NULL,
    Q.bspline.degree = NULL,
    Z.param = NULL,
    Q.param = NULL,
    balance.period = NULL, # the pre and post periods for balanced samples
    fill.missing = FALSE, # whether to balance missing observations
    placeboTest = FALSE, # placebo test
    placebo.period = NULL, # placebo test period
    carryoverTest = FALSE, # carry-over test
    carryover.period = NULL, # carry-over period
    carryover.rm = NULL,
    loo = FALSE, # leave one period out placebo
    dloo = FALSE, # double (cohort-wise) leave-one-out pre-trend placebo (closed-form overlay; no refit)
    dloo.adjust = FALSE, # with dloo: use Liu's pre-treatment-average baseline instead of the leave-one-out baseline
    dloo.beta = "common", # with dloo and covariates: "common" uses the fit's beta; "cohort" re-estimates beta per (cohort, period)
    permute = FALSE, ## permutation test
    m = 2, ## block length
    normalize = FALSE,
    keep.sims = FALSE,
    conformal.diag = 0, # vartype = "conformal": number of pre-treatment diagnostic dates
    conformal.score = "absolute", # vartype = "conformal", method = "fe": score of the units
    conformal.block = FALSE, # vartype = "conformal": block Jackknife+ for averages
    conformal.relabel = 0, # vartype = "conformal": relabeling-test draws
    cm = FALSE,
    loading.bound = "none",
    gamma.loading = NULL,
    gamma.loading.grid = NULL,
    cv.rule = "min",
    moderator = NULL,
    moderator.fe = "specific",
    moderator.fix = TRUE
) {
    ## Covariates come from the formula. Before 2.4.7 an `X` given with a
    ## formula was silently ignored. `X = NULL` (what gsynth's wrapper
    ## passes by default) is fine; an `X` that cannot be evaluated (e.g. an
    ## unquoted name) counts as given. Y and D are not evaluated: gsynth
    ## passes them as missing arguments.
    X.given <- !missing(X) &&
        !is.null(tryCatch(X, error = function(e) "<unevaluable>"))
    if (X.given) {
        stop(
            "Covariates were given in `X` together with a formula. Put the ",
            "covariates in the formula (Y ~ D + X1 + X2), or give Y, D and X ",
            "as column names without a formula, not both.",
            call. = FALSE
        )
    }

    ## parsing: bare column names only (see .fect_formula_names())
    fnames <- .fect_formula_names(formula, fun = "fect")
    Yname <- fnames$Y
    Dname <- fnames$rhs[1]
    if (length(fnames$rhs) > 1) {
        Xname <- fnames$rhs[-1]
    } else {
        Xname <- NULL
    }
    varnames <- c(Yname, fnames$rhs)

    namesData <- colnames(data)
    for (i in 1:length(varnames)) {
        if (!varnames[i] %in% namesData) {
            stop(paste(
                "variable \"",
                varnames[i],
                "\" is not in the data set.",
                sep = ""
            ))
        }
    }

    ## check binary outcome
    if (binary == TRUE) {
        unique_y <- sort(unique(data[, Yname]))
        if (length(unique_y) != 2) {
            stop("Outcome should only contain 0 and 1.")
        } else {
            if (sum(unique_y == c(0, 1)) != 2) {
                stop("Outcome should only contain 0 and 1.")
            }
        }
    }

    ## run the model
    out <- fect.default(
        formula = NULL,
        data = data,
        Y = Yname,
        D = Dname,
        X = Xname,
        W = W,
        W.est = W.est,
        W.agg = W.agg,
        group = group,
        na.rm = na.rm,
        balance.period = balance.period,
        fill.missing = fill.missing,
        index = index,
        force = force,
        time.component.from = time.component.from,
        em = em,
        r = r,
        lambda = lambda,
        nlambda = nlambda,
        CV = CV,
        k = k,
        cv.prop = cv.prop,
        cv.method = cv.method,
        cv.nobs = cv.nobs,
        cv.donut = cv.donut,
        cv.buffer = cv.buffer,
        criterion = criterion,
        binary = binary,
        QR = QR,
        method = method,
        se = se,
        vartype = vartype,
        para.error = para.error,
        cl = cl,
        ci.method = ci.method,
        quantile.CI = quantile.CI,
        nboots = nboots,
        alpha = alpha,
        parallel = parallel,
        cores = cores,
        tol = tol,
        max.iteration = max.iteration,
        seed = seed,
        min.T0 = min.T0,
        max.missing = max.missing,
        proportion = proportion,
        pre.periods = pre.periods,
        f.threshold = f.threshold,
        tost.threshold = tost.threshold,
        knots = knots,
        degree = degree,
        group.fe = group.fe,
        cfe = cfe,
        Z = Z,
        gamma = gamma,
        Q = Q,
        kappa = kappa,
        Q.type = Q.type,
        Q.bspline.degree = Q.bspline.degree,
        Z.param = Z.param,
        Q.param = Q.param,
        placebo.period = placebo.period,
        placeboTest = placeboTest,
        carryoverTest = carryoverTest,
        carryover.period = carryover.period,
        carryover.rm = carryover.rm,
        loo = loo,
        dloo = dloo,
        dloo.adjust = dloo.adjust,
        dloo.beta = dloo.beta,
        permute = permute,
        m = m,
        normalize = normalize,
        keep.sims = keep.sims,
        conformal.diag = conformal.diag,
        conformal.score = conformal.score,
        conformal.block = conformal.block,
        conformal.relabel = conformal.relabel,
        cm = cm,
        loading.bound      = loading.bound,
        gamma.loading      = gamma.loading,
        gamma.loading.grid = gamma.loading.grid,
        cv.rule            = cv.rule,
        moderator          = moderator,
        moderator.fe       = moderator.fe,
        moderator.fix      = moderator.fix
    )

    out$call <- match.call()
    out$formula <- formula
    return(out)
}


## default function
## A call without a formula (Y = "y", D = "d", ...) comes straight here:
## UseMethod() passes on only the arguments the user supplied, not the
## generic's defaults. Every default below must therefore match fect() and
## fect.formula(); tests/testthat/test-default-args-parity.R checks this.

fect.default <- function(
    formula = NULL,
    data, # a data frame (long-form)
    Y, # outcome
    D, # treatment
    X = NULL, # time-varying covariates
    W = NULL, # weights; convenience default for both roles
    W.est = NULL, # weight column for outcome-model fit; see fect()
    W.agg = NULL, # weight column for ATT aggregation; see fect()
    group = NULL, # cohort
    na.rm = FALSE, # remove missing values
    index, # c(unit, time) indicators
    force = "two-way", # fixed effects demeaning
    time.component.from = "notyettreated", # factor estimation sample: "notyettreated" or "nevertreated"
    em = TRUE, # EM algorithm for missing data; FALSE uses direct SVD (requires complete estimation sample)
    r = NULL, # number of factors; NULL = cross-validate 0:5 (ife/gsynth) or 0 (fe/cfe)
    lambda = NULL, ## mc method: regularization parameter
    nlambda = 10, ## mc method: regularization parameter
    CV = NULL, # cross-validation
    k = 20, # times of CV
    cv.prop = 0.1,
    cv.method = "rolling", ## CV masking strategy (default flipped from "all_units" in v2.3.0)
    cv.nobs = 3,
    cv.donut = 1, ## cv mspe
    cv.buffer = 1, ## past-side buffer for cv.method = "rolling"
    criterion = "mspe",
    binary = FALSE, # probit model
    QR = FALSE, # QR or SVD for binary probit
    method = "fe", # method: ife for interactive fe; mc for matrix completion
    se = FALSE, # report uncertainties
    vartype = "bootstrap", # bootstrap or jackknife
    para.error = "auto", # parametric bootstrap error strategy: "auto", "ar", "empirical", "wild"
    cl = NULL,
    ci.method = "normal", # CI method for fect's est.* slots: "normal" or "basic"
    quantile.CI = NULL, # DEPRECATED: use ci.method instead
    nboots = 200, # number of bootstraps (sufficient for SE / normal CI; bump to 1000+ for tail-quantile CIs in estimand())
    alpha = 0.05, # significance level
    parallel = TRUE, # parallel computing
    cores = NULL, # number of cores
    tol = 1e-5, # tolerance level (tightened from 1e-3 in v2.4.3)
    max.iteration = 5000,
    seed = NULL, # set seed
    min.T0 = NULL,
    max.missing = NULL,
    proportion = 0.3,
    pre.periods = NULL,
    f.threshold = 0.5, # equiv
    tost.threshold = NULL,
    knots = NULL,
    degree = 2, # wald = FALSE,
    group.fe = NULL,
    cfe = NULL,
    Z = NULL,
    gamma = NULL,
    Q = NULL,
    kappa = NULL,
    Q.type = NULL,
    Q.bspline.degree = NULL,
    Z.param = NULL,
    Q.param = NULL,
    balance.period = NULL, # the pre and post periods for balanced samples
    fill.missing = FALSE, # whether to balance missing observations
    placeboTest = FALSE, # placebo test
    placebo.period = NULL, # placebo test period
    carryoverTest = FALSE, # carry-over test
    carryover.period = NULL, # carry-over period
    carryover.rm = NULL,
    loo = FALSE, # leave one period out placebo
    dloo = FALSE, # double (cohort-wise) leave-one-out pre-trend placebo (closed-form overlay; no refit)
    dloo.adjust = FALSE, # with dloo: use Liu's pre-treatment-average baseline instead of the leave-one-out baseline
    dloo.beta = "common", # with dloo and covariates: "common" uses the fit's beta; "cohort" re-estimates beta per (cohort, period)
    permute = FALSE, ## permutation test
    m = 2, ## block length
    normalize = FALSE,
    keep.sims = FALSE,
    conformal.diag = 0, # vartype = "conformal": number of pre-treatment diagnostic dates
    conformal.score = "absolute", # vartype = "conformal", method = "fe": score of the units
    conformal.block = FALSE, # vartype = "conformal": block Jackknife+ for averages
    conformal.relabel = 0, # vartype = "conformal": relabeling-test draws
    cm=FALSE,
    loading.bound = "none",
    gamma.loading = NULL,
    gamma.loading.grid = NULL,
    cv.rule = "min",
    moderator = NULL,
    moderator.fe = "specific",
    moderator.fix = TRUE
) {
    ## -------------------------------##
    ## Checking Parameters
    ## -------------------------------##
    ## moderator (2.5.3): moderator-specific period effects through the cfe
    ## backend, then the moderator's cells are kept for fect_moderate(),
    ## fect_pb() and fect_cm() (R/moderate.R)
    if (!is.null(moderator)) {
        return(.fect_moderator_fit(match.call(), parent.frame(),
                                   data = data, moderator = moderator,
                                   moderator.fe = moderator.fe,
                                   moderator.fix = moderator.fix))
    }
    ## cv.method = "forward" (2.5.0): the rank of GSC from the forward rule
    ## (R/gsc-rank.R), then the fit at that rank
    if (identical(cv.method, "forward")) {
        if (isFALSE(CV) || (is.null(CV) && !is.null(r) && length(r) == 1L)) {
            stop("cv.method = \"forward\" chooses the rank: set CV = TRUE, or give ",
                 "a range of ranks in r.", call. = FALSE)
        }
        return(.fect_forward_cv(match.call(), parent.frame(),
                                list(method = method, time.component.from = time.component.from,
                                     r = r, lambda = lambda, binary = binary)))
    }
    cv.rule <- .fect_validate_cv_rule(cv.rule)
    placeboEquiv <- loo
    permu.dimension <- "time"

    ## ------------------------------------------------------------------ ##
    ## double leave-one-out (dloo) pre-trend placebo: argument-level checks.
    ## dloo is a closed-form overlay on the in-sample fit (see R/dloo.R); it
    ## fills the same pre.est.att / pre.att.bound / pre.att.boot slots as `loo`
    ## but without re-fitting. The structural requirements (staggered adoption,
    ## balanced pre-treatment panel) are validated below, once D / I / hasRevs
    ## are available. Here we validate the flag combinations.
    ## ------------------------------------------------------------------ ##
    if (isTRUE(dloo.adjust) && !isTRUE(dloo)) {
        stop("\"dloo.adjust\" requires \"dloo = TRUE\".")
    }
    if (!is.character(dloo.beta) || length(dloo.beta) != 1 ||
        !dloo.beta %in% c("common", "cohort")) {
        stop("\"dloo.beta\" must be \"common\" or \"cohort\".")
    }
    if (identical(dloo.beta, "cohort") && !isTRUE(dloo)) {
        stop("\"dloo.beta\" requires \"dloo = TRUE\".")
    }
    if (isTRUE(dloo)) {
        if (isTRUE(loo)) {
            stop("\"dloo\" and \"loo\" can't be used simultaneously.")
        }
        if (isTRUE(placeboTest) || isTRUE(carryoverTest)) {
            stop("\"dloo\" can't be combined with \"placeboTest\" or \"carryoverTest\".")
        }
        if (isTRUE(binary)) {
            stop("\"dloo\" does not support binary (probit) models.")
        }
        if (isTRUE(permute)) {
            stop("\"permute\" can't be used with \"dloo\".")
        }
        ## The overlay is applied per replicate inside fect_boot, and only the
        ## case-resampling / jackknife worker carries the hook. Stated as an
        ## ALLOWLIST, not a denylist: `method = "fe"` is rewritten to "ife" with
        ## r = 0 further down, which routes vartype = "parametric" into a
        ## different worker whose return value has no dloo.pre --- the run then
        ## dies with "number of items to replace is not a multiple of
        ## replacement length" only AFTER the full bootstrap has been paid for.
        ## An allowlist also fails closed on vartypes added later rather than
        ## silently taking the untested path.
        if (!vartype %in% c("bootstrap", "jackknife")) {
            stop("\"dloo\" supports vartype = \"bootstrap\" or \"jackknife\" only; ",
                 "got \"", vartype, "\".")
        }
        ## dloo is exact ONLY for additive two-way fixed effects; fail fast on
        ## latent-factor / matrix-completion models before the fit. (group.fe
        ## keeps method = "fe" here and is coerced to the cfe backend later, so
        ## it is unaffected.) The default method is already "fe".
        ## method = "ife" with no factors is the same model as "fe" (fect turns
        ## "fe" into "ife" with r = 0 below), so it is allowed when the number
        ## of factors is fixed at zero: a single r = 0 with CV off, or no r
        ## with CV = FALSE (which falls back to r = 0). Issue #216. Note that
        ## min.T0 defaults to 5 for "ife" and 1 for "fe", so the two drop
        ## different units unless min.T0 is set.
        dloo.ife.r0 <- identical(method, "ife") && !isTRUE(CV) &&
            ((length(r) == 1 && isTRUE(r == 0)) ||
             (is.null(r) && identical(CV, FALSE)))
        if (!is.null(method) && !method %in% c("fe") && !dloo.ife.r0) {
            stop("\"dloo\" is only supported for additive two-way fixed-effects ",
                 "imputation (method = \"fe\", or method = \"ife\" with r = 0 ",
                 "and CV = FALSE). It is not yet validated for ",
                 "latent-factor / matrix-completion models (ife with r > 0 or ",
                 "CV, mc, gsynth, both, cfe).")
        }
        ## dloo's closed-form placebo is the not-yet-treated two-way FE model.
        ## Checked here, before the bootstrap it forces, rather than by the
        ## post-fit check on `method` (the never-treated fit is labelled
        ## "gsynth", which a user who typed method = "fe" cannot act on).
        if (identical(time.component.from, "nevertreated")) {
            stop("\"dloo\" is only supported with time.component.from = \"notyettreated\" ",
                 "(the default). Its closed-form placebo is validated for the two-way ",
                 "fixed-effects model fitted on not-yet-treated observations, not for ",
                 "fixed effects fitted on never-treated units only.")
        }
        ## Like `loo`, dloo reports pre-trend SEs; ensure the native bootstrap
        ## runs even if the user left se = FALSE. The overlay is applied to each
        ## replicate INSIDE fect_boot, so no separate resampler and no retention
        ## of per-replicate panels (keep.sims stays whatever the user set).
        if (se == FALSE) {
            message("For the double leave-one-out placebo test, automatically set \"se\" to TRUE.")
            se <- TRUE
        }
    }

    ## read data
    if (is.data.frame(data) == FALSE || length(class(data)) > 1) {
        data <- as.data.frame(data)
        ## warning("Not a data frame.")
    }

    ## covariate names. Before 2.4.7 a duplicated name entered the model
    ## twice (exactly collinear; the two coefficients were garbage).
    if (!is.null(X)) {
        X.dup <- unique(X[duplicated(X)])
        if (length(X.dup) > 0) {
            stop("`X` contains duplicated covariate names: ",
                 paste0("\"", X.dup, "\"", collapse = ", "),
                 ". Give each covariate once.", call. = FALSE)
        }
        X.yd <- intersect(X, c(if (!missing(Y)) Y, if (!missing(D)) D))
        if (length(X.yd) > 0) {
            stop("`X` contains the outcome or the treatment variable (",
                 paste0("\"", X.yd, "\"", collapse = ", "),
                 "). Give only covariates in `X`.", call. = FALSE)
        }
        X.absent <- setdiff(X, colnames(data))
        if (length(X.absent) > 0) {
            stop("variable \"", X.absent[1], "\" is not in the data set.",
                 call. = FALSE)
        }
    }

    ## ----------------------------------------------------------------
    ## group.fe: validate, auto-route method, normalize into index[3:]
    ## ----------------------------------------------------------------
    ## group.fe is a character vector of column names naming additive simple
    ## FE groupings absorbed via the existing CFE pipeline (X.extra.FE). It
    ## is a discoverable surface for the legacy index = c(unit, time, extra,
    ## extra, ...) syntax. See statsclaw-workspace/fect/runs/2026-05-21-
    ## higher-level-fe.md for the design memo.
    if (!is.null(group.fe)) {
        if (!is.character(group.fe)) {
            stop("\"group.fe\" must be a character vector of column names.",
                 call. = FALSE)
        }
        ## (a) columns exist
        missing.cols <- setdiff(group.fe, colnames(data))
        if (length(missing.cols) > 0) {
            stop("group.fe column(s) not found in data: ",
                 paste(missing.cols, collapse = ", "), call. = FALSE)
        }
        ## (b) conflict with legacy index[3:] form: hard error
        if (length(index) > 2) {
            stop("Specify additional FE via group.fe OR extra index slots, ",
                 "not both. index[3:] is the legacy form; group.fe is preferred.",
                 call. = FALSE)
        }
        ## (c) overlap with index[1:2]: warn and drop the duplicate entries
        dup.idx <- intersect(group.fe, index[1:2])
        if (length(dup.idx) > 0) {
            warning("group.fe entry/entries (",
                    paste(dup.idx, collapse = ", "),
                    ") duplicate index[1:2]; dropping from group.fe.",
                    call. = FALSE)
            group.fe <- setdiff(group.fe, index[1:2])
        }
        ## (d) auto-route method (per D3 in design memo). When routing fe ->
        ## cfe, also pre-set r = 0 and CV = FALSE so the call behaves like
        ## the user's intended "FE only" model. (The standard fe -> ife r=0
        ## coercion at L711-714 of this file uses ife as its backing path;
        ## the cfe backing requires explicit r/CV to avoid hitting the
        ## interactive-FE code that expects a populated cfe= list.)
        if (length(group.fe) > 0) {
            if (method == "fe") {
                method <- "cfe"
                r <- 0
                if (is.null(CV)) CV <- FALSE
            } else if (method %in% c("ife", "mc", "both", "gsynth")) {
                stop("group.fe with method = \"", method, "\" is not supported. ",
                     "Use method = \"cfe\", r = N explicitly to get free latent ",
                     "factors with group-level FE.",
                     call. = FALSE)
            }
            ## method == "cfe": keep as-is, no message
        }
        ## (e) normalize: append group.fe to index for downstream X.extra.FE pipeline
        if (length(group.fe) > 0) {
            index <- c(index, group.fe)
        }
        ## (f) default cl from group.fe[1] when cl is NULL (the placeholder
        ## value) and group.fe is single-column. We use is.null(cl) here
        ## because missing(cl) doesn't survive the fect.formula -> fect.default
        ## dispatch (cl is explicitly forwarded). Documented: cl = NULL is
        ## the default placeholder and does NOT suppress clustering; use
        ## cl = FALSE to suppress explicitly.
        if (is.null(cl) && length(group.fe) == 1) {
            cl <- group.fe[1]
        } else if (length(group.fe) > 1 && is.null(cl)) {
            stop("Multi-column group.fe requires explicit cl (e.g., cl = '",
                 group.fe[1], "', or cl = index[1] for unit-level clustering).",
                 call. = FALSE)
        }
    }
    ## (g) cl must be a single column name. cl = FALSE is rejected to avoid
    ## the misleading "no clustering" framing: even without an explicit
    ## cluster column the case bootstrap still resamples units, which is
    ## unit-level clustering. Users who want explicit unit-level clustering
    ## should pass cl = index[1] (e.g., cl = "id").
    if (isFALSE(cl)) {
        stop("cl = FALSE is not supported. The case bootstrap always ",
             "resamples units; to cluster at the unit level explicitly, ",
             "pass cl = '", index[1], "' (or cl = index[1]).",
             call. = FALSE)
    }

    ## Snapshot the cl column name now (before downstream reshape to matrix)
    ## so print(fit) / summary(fit) can show the user-facing cluster label.
    cl.label <- if (is.character(cl) && length(cl) == 1) cl else NULL

    ## ----------------------------------------------------------------
    ## Nesting check: each group.fe column must be constant within index[1].
    ## This is required because group.fe is documented as "additive simple FE
    ## on a coarsening of the unit identifier" --- e.g., state on county.
    ## Without this check, default.R:1672 silently reshapes a non-constant
    ## column into a TT*N matrix and produces wrong fits.
    ##
    ## We do NOT apply this check to the legacy `index = c(unit, time, extra,
    ## ...)` form because that form has historically supported BOTH (a)
    ## nested additive FE (the group.fe-style use) AND (b) cell-level
    ## interactions like region_time (which by design vary within unit). The
    ## strict modern surface (group.fe) is for case (a) only; the legacy
    ## surface keeps its full original scope.
    ## ----------------------------------------------------------------
    if (length(group.fe) > 0 && all(index[1] %in% colnames(data))) {
        for (gfe in group.fe) {
            nest <- tapply(data[[gfe]], data[[index[1]]],
                           function(x) length(unique(stats::na.omit(x))))
            bad <- names(nest)[!is.na(nest) & nest > 1]
            if (length(bad) > 0) {
                bad.show <- if (length(bad) > 10)
                    paste0(paste(bad[1:10], collapse = ", "),
                           ", and ", length(bad) - 10, " more")
                else paste(bad, collapse = ", ")
                stop("group.fe column '", gfe,
                     "' is not constant within index[1] = '", index[1],
                     "'. Offending units: ", bad.show,
                     "\n  (group.fe is for additive simple FE on a coarsening ",
                     "of the unit identifier. For cell-level interactions ",
                     "that vary within unit, use the legacy `index = c(unit, ",
                     "time, ...)` form instead.)",
                     call. = FALSE)
            }
        }
    }

    ## index
    if (
        (length(index) != 2 | sum(index %in% colnames(data)) != 2) &
            method != "cfe"
    ) {
        stop(
            "\"index\" option misspecified. Try, for example, index = c(\"unit.id\", \"time\")."
        )
    }

    Zgamma <- kappaQ <- NULL
    id <- index[1]
    time <- index[2]

    ## Time index. A factor is used in its level order: if its levels are
    ## increasing numbers, as those numbers (the same fit as passing the
    ## numbers); otherwise as level positions 1, 2, ..., with the levels kept
    ## as labels for the output (rawtime, row names, data.long, messages), and
    ## a warning when the levels are numbers out of numeric order. A
    ## character index must hold numbers. Before 2.4.7 both were ordered as
    ## text ("1", "10", "11", ..., "2"). Numeric, Date and other classes are
    ## used as they are.
    time.labels <- NULL
    if (length(time) == 1L && !is.na(time) && time %in% colnames(data)) {
        time.col <- data[[time]]
        if (is.factor(time.col)) {
            time.f <- droplevels(time.col)
            time.lev <- levels(time.f)
            time.num <- suppressWarnings(as.numeric(time.lev))
            if (length(time.lev) > 0 && !anyNA(time.num) &&
                all(diff(time.num) > 0)) {
                data[[time]] <- time.num[as.integer(time.f)]
            } else {
                if (length(time.lev) > 0 && !anyNA(time.num)) {
                    ## levels that are numbers but not in increasing order,
                    ## e.g. factor(as.character(year)) with levels "1",
                    ## "10", "2": still used in level order, with a warning
                    time.eg <- time.lev[seq_len(min(3L, length(time.lev)))]
                    warning(
                        "The time index \"", time, "\" is a factor whose ",
                        "levels are numbers but not in increasing order (for ",
                        "example ", paste0("\"", time.eg, "\"", collapse = ", "),
                        "); fect orders the periods by the factor levels. If ",
                        "that is not the time order, pass a numeric index ",
                        "(e.g. as.numeric(as.character(", time, "))) or ",
                        "reorder the levels.",
                        call. = FALSE
                    )
                }
                data[[time]] <- as.integer(time.f)
                time.labels <- time.lev
            }
        } else if (is.character(time.col)) {
            time.num <- suppressWarnings(as.numeric(time.col))
            time.bad <- !is.na(time.col) & is.na(time.num)
            if (any(time.bad)) {
                stop(
                    "The time index \"", time, "\" is character and some ",
                    "values are not numbers (for example \"",
                    time.col[time.bad][1], "\"). Convert it to a number, a ",
                    "Date, or a factor whose levels are in time order.",
                    call. = FALSE
                )
            }
            data[[time]] <- time.num
        }
    }
    ## labels of time values for messages and output
    .time_label <- function(v) if (is.null(time.labels)) v else time.labels[v]


    if (cm == TRUE & ! method %in% c("fe", "ife")) {
        stop("\"cm\" option is only available for the \"fe\" and \"ife\" methods.")
    }
    ## The causal-moderation model is fitted with not-yet-treated controls
    ## only; with never-treated controls the fit had no est.cm (before 2.4.7
    ## without a message).
    if (isTRUE(cm) && identical(time.component.from, "nevertreated")) {
        stop("\"cm\" option is only available with ",
             "time.component.from = \"notyettreated\".", call. = FALSE)
    }

    ## Save user's literal method argument before any silent coercion (e.g.
    ## fe -> ife r=0 below). Referenced by the parametric/nevertreated gate
    ## further down so error messages name the user's actual method = "fe".
    method_arg <- method

    conformal.score <- match.arg(conformal.score,
                                 c("absolute", "studentized"))
    if (!(isTRUE(se == 1) && identical(vartype, "conformal")) &&
        (isTRUE(conformal.diag != 0) || isTRUE(conformal.block) ||
         isTRUE(conformal.relabel != 0) ||
         !identical(conformal.score, "absolute"))) {
        warning("conformal.diag, conformal.block, conformal.relabel and ",
                "conformal.score apply ",
                "only with se = TRUE and vartype = \"conformal\"; they are ",
                "ignored.", call. = FALSE)
    }

    if (se == 1) {
        if (!vartype %in% c("bootstrap", "jackknife", "parametric", "conformal")) {
            stop(
                "\"vartype\" must be one of \"bootstrap\", \"jackknife\", \"parametric\", or \"conformal\".",
                call. = FALSE
            )
        }
        ## vartype = "conformal": the Jackknife+ for full-path estimators
        ## (R/conformal.R). It is defined for the pooled estimators with
        ## never-treated controls as the calibration pool; the options below
        ## have no conformal version yet.
        if (vartype == "conformal") {
            .cf_stop <- function(what) {
                stop("vartype = \"conformal\" does not support ", what,
                     ". Use vartype = \"bootstrap\", \"jackknife\" or ",
                     "\"parametric\" for that.", call. = FALSE)
            }
            if (!method_arg %in% c("gsynth", "ife", "mc", "fe")) {
                stop("vartype = \"conformal\" is available for method = ",
                     "\"fe\", \"gsynth\", \"ife\" or \"mc\" only; got ",
                     "method = \"", method_arg, "\".", call. = FALSE)
            }
            ## method = "fe": full conformal inference for the target-date
            ## (difference-in-differences) form of the fixed-effects
            ## imputation (R/conformal-full.R). It has no covariates, no
            ## blocks and no relabeling test.
            if (identical(method_arg, "fe")) {
                if (!is.null(X) && length(X) > 0) {
                    stop("vartype = \"conformal\" with method = \"fe\" ",
                         "(full conformal inference) does not support ",
                         "covariates. Drop them, or use method = \"ife\" ",
                         "with r = 0 for the Jackknife+.", call. = FALSE)
                }
                if (identical(force, "none") || identical(force, 0)) {
                    stop("vartype = \"conformal\" with method = \"fe\" ",
                         "needs force = \"unit\", \"time\" or ",
                         "\"two-way\".", call. = FALSE)
                }
                if (isTRUE(conformal.block) || isTRUE(conformal.relabel != 0)) {
                    stop("conformal.block and conformal.relabel are not ",
                         "available with method = \"fe\" (full conformal ",
                         "inference). Use method = \"ife\" with r = 0 for ",
                         "them.", call. = FALSE)
                }
            }
            if (isTRUE(binary)) .cf_stop("binary (probit) models")
            if (!is.null(W) || !is.null(W.est) || !is.null(W.agg)) .cf_stop("weights")
            if (!is.null(group)) .cf_stop("group-level (cohort) estimates (group)")
            if (!is.null(balance.period)) .cf_stop("balance.period")
            if (isTRUE(placeboTest)) .cf_stop("placebo tests (placeboTest)")
            if (isTRUE(carryoverTest)) .cf_stop("carryover tests (carryoverTest)")
            if (isTRUE(loo)) .cf_stop("the leave-one-period-out test (loo)")
            if (isTRUE(permute)) .cf_stop("the permutation test (permute)")
            if (isTRUE(cm)) .cf_stop("causal moderation (cm)")
            if (!is.null(cfe) || !is.null(group.fe) || length(index) > 2) {
                .cf_stop("extra fixed effects (cfe, group.fe, index[3:])")
            }
            if (!identical(loading.bound, "none")) .cf_stop("loading.bound")
            ## the calibration q and the dual p-value are defined for
            ## 0 < alpha < 1 (alpha >= 0.5 is allowed: the 90% bands use
            ## 2 * alpha); outside it no duality is claimed
            if (!(is.numeric(alpha) && length(alpha) == 1L &&
                  is.finite(alpha) && alpha > 0 && alpha < 1)) {
                stop("vartype = \"conformal\" needs 0 < alpha < 1; got alpha = ",
                     paste(format(alpha), collapse = ", "), ".", call. = FALSE)
            }
            .cf_count <- function(v, nm) {
                if (!(is.numeric(v) && length(v) == 1L && is.finite(v) &&
                      v >= 0 && v == round(v))) {
                    stop(nm, " must be a whole number of 0 or more; got ",
                         paste(format(v), collapse = ", "), ".", call. = FALSE)
                }
                as.integer(v)
            }
            conformal.diag <- .cf_count(conformal.diag, "conformal.diag")
            if (identical(conformal.score, "studentized")) {
                if (!identical(method_arg, "fe")) {
                    stop("conformal.score = \"studentized\" is available ",
                         "with method = \"fe\" only (full conformal ",
                         "inference); got method = \"", method_arg,
                         "\". Use conformal.score = \"absolute\" for the ",
                         "Jackknife+.", call. = FALSE)
                }
            }
            conformal.relabel <- .cf_count(conformal.relabel, "conformal.relabel")
            if (!(is.logical(conformal.block) && length(conformal.block) == 1L &&
                  !is.na(conformal.block))) {
                stop("conformal.block must be TRUE or FALSE.", call. = FALSE)
            }
            if (!is.null(cl)) {
                warning("vartype = \"conformal\" with cl = ... : the cl ",
                        "argument is ignored; the conformal intervals do not ",
                        "cluster.", call. = FALSE)
            }
        }
        if (vartype == "parametric" && method %in% c("mc", "both")) {
            stop(
                "The \"parametric\" option is not available for the \"mc\" or \"both\" methods."
            )
        }
        if (vartype == "jackknife" && !is.null(cl)) {
            warning(
                "vartype = \"jackknife\" with cl = ... : the cl argument is ignored. ",
                "fect's jackknife is leave-one-unit-out and does not support a ",
                "cluster (block) jackknife. The resulting SEs do not account for ",
                "within-cluster correlation. Use vartype = \"bootstrap\" with cl ",
                "for cluster-aware inference.",
                call. = FALSE
            )
        }
        if (vartype == "parametric" && !is.null(cl) &&
            !identical(cl, index[1])) {
            warning(
                "vartype = \"parametric\" with cl = ... : the cl argument is ",
                "ignored. The parametric bootstrap simulates errors unit by ",
                "unit and does not resample clusters, so the SEs do not ",
                "account for within-cluster correlation. Use ",
                "vartype = \"bootstrap\" with cl for cluster-aware inference.",
                call. = FALSE
            )
        }
        if (!para.error %in% c("auto", "ar", "empirical", "wild")) {
            stop(
                "\"para.error\" must be one of \"auto\", \"ar\", \"empirical\", or \"wild\".",
                call. = FALSE
            )
        }
    }

    ## Default: W populates both roles (back-compat for callers that just set W).
    if (is.null(W.est)) W.est <- W
    if (is.null(W.agg)) W.agg <- W

    ## Validate the resolved weight columns.
    validate_weight_col <- function(col, label) {
        if (is.null(col)) return(invisible())
        if (length(col) != 1 || !is.character(col)) {
            stop("`", label, "` must be a single column name.")
        }
        if (!col %in% colnames(data)) {
            stop("`", label, "` (\"", col, "\") is not in the dataset.")
        }
        if (!is.numeric(data[, col])) {
            stop("`", label, "` (\"", col, "\") must be numeric.")
        }
        if (any(data[, col] < 0, na.rm = TRUE)) {
            stop("`", label, "` (\"", col, "\") must be non-negative.")
        }
    }
    validate_weight_col(W,     "W")
    validate_weight_col(W.est, "W.est")
    validate_weight_col(W.agg, "W.agg")

    ## v2.3.1 supports only a single weight column (with role gating). Truly
    ## different columns for fit vs aggregation (e.g. survey weights x IPW)
    ## requires carrying two parallel matrices through the dispatcher and is
    ## scheduled for v2.4.0. Stop with an informative message if requested now.
    if (!is.null(W.est) && !is.null(W.agg) && !identical(W.est, W.agg)) {
        stop(
            "Distinct weight columns for `W.est` and `W.agg` are scheduled ",
            "for fect v2.4.0. v2.3.1 supports a single weight column with ",
            "role-gated routing: set `W.est = W.agg = \"col\"` (or `W = \"col\"`) ",
            "for survey/sample weights, `W.agg = \"col\"` alone for IPW / ",
            "balancing weights, or `W.est = \"col\"` alone for ",
            "robust-regression / heteroskedasticity weights."
        )
    }

    ## Resolve a single column name `Wname` for downstream code paths. The
    ## per-role flags `use.W.in.fit` and `use.W.in.agg` carry the role
    ## information.
    if (is.null(W) && !is.null(W.est)) W <- W.est
    if (is.null(W) && !is.null(W.agg)) W <- W.agg

    ## Drop rows where the weight column is exactly 0.
    if (!is.null(W) && any(data[, W] == 0, na.rm = TRUE)) {
        data <- data[data[, W] > 0, , drop = FALSE]
    }

    use.W.in.fit <- !is.null(W.est)
    use.W.in.agg <- !is.null(W.agg)

    ## check duplicated observations
    unique_label <- unique(paste(
        data[, index[1]],
        "_",
        data[, index[2]],
        sep = ""
    ))
    if (length(unique_label) != dim(data)[1]) {
        stop(
            "Observations are not uniquely defined by unit and time indicators."
        )
    }

    ## force
    if (force == "none") {
        # force = 0 "none": no additive fixed effects imposed
        force <- 0
    } else if (force == "unit") {
        # force = 1 "unit": unit fixed-effect (default)
        force <- 1
    } else if (force == "time") {
        # force = 2 "time": time fixed-effect
        force <- 2
    } else if (force == "two-way") {
        # force = 3 "two-way": two-way fixed-effect
        force <- 3
    }

    if (!force %in% c(0, 1, 2, 3)) {
        stop(
            "\"force\" option misspecified; choose from c(\"none\", \"unit\", \"time\", \"two-way\")."
        )
    }

    ## binary
    if (binary == 1) {
        if (!vartype %in% c("bootstrap", "jackknife"))
            stop("Binary IFE supports only nonparametric bootstrap or jackknife inference.")
        if (time.component.from != "notyettreated")
            stop("Binary IFE requires time.component.from = 'notyettreated'.")
        if (!is.null(W)) stop("Binary IFE currently requires unweighted observations.")
        if (cm) stop("Binary IFE does not support cm = TRUE.")
        if (criterion != "mspe") stop("Binary CV uses probability MSPE; set criterion = 'mspe'.")
        ## the probit model has unit and period effects and, with method = "ife",
        ## latent factors learned from all untreated cells; method = "fe" is the
        ## same model with no factors. Other methods would be ignored.
        if (!method %in% c("ife", "fe"))
            stop("binary = TRUE fits a probit model with method = \"ife\" (factors) ",
                 "or method = \"fe\" (no factors); method = \"", method,
                 "\" is not available for binary outcomes.")
        method <- "ife"
        normalize <- FALSE
    }

    ## method
    if (
        !method %in%
            c(
                "fe",
                "ife",
                "mc",
                "both",
                "gsynth",
                "cfe"
            )
    ) {
        stop(
            "\"method\" option misspecified; choose from c(\"fe\",\"gsynth\", \"ife\", \"mc\", \"both\", \"cfe\")."
        )
    }

    ## validate time.component.from
    if (!time.component.from %in% c("notyettreated", "nevertreated")) {
        stop("\"time.component.from\" must be \"notyettreated\" or \"nevertreated\".")
    }

    ## mc does not use explicit factor estimation
    if (method %in% c("mc", "both") && time.component.from == "nevertreated") {
        stop("\"time.component.from = 'nevertreated'\" is not supported for the \"mc\" or \"both\" methods. ",
             "Matrix completion does not use explicit factor estimation.")
    }

    ## em=FALSE requires a complete estimation sample
    if (isFALSE(em) && time.component.from == "notyettreated") {
        stop("\"em = FALSE\" is not compatible with \"time.component.from = 'notyettreated'\". ",
             "The not-yet-treated estimation sample has missing data by construction.")
    }

    ## gsynth always uses never-treated units only
    if (method == "gsynth") {
        if (time.component.from == "notyettreated") {
            time.component.from <- "nevertreated"
        }
        em <- FALSE
    }

    ## carryover.rm: NULL or one non-negative whole number; 0 means none
    if (!is.null(carryover.rm)) {
        if (!is.numeric(carryover.rm) || length(carryover.rm) != 1 ||
            !is.finite(carryover.rm) || carryover.rm < 0 ||
            carryover.rm != round(carryover.rm)) {
            stop("\"carryover.rm\" should be a single non-negative whole number ",
                 "(the number of periods after treatment ends to remove from the fit).",
                 call. = FALSE)
        }
        if (carryover.rm == 0) {
            carryover.rm <- NULL
        }
    }
    ## the never-treated routes fit only never-treated units, so no cell of a
    ## treated unit enters the fit and there is nothing to remove
    if (!is.null(carryover.rm) && time.component.from == "nevertreated") {
        warning("\"carryover.rm\" has no effect with time.component.from = ",
                "\"nevertreated\" (method = \"gsynth\"): no cell of a treated unit ",
                "enters those fits, so none is removed. It is ignored. With ",
                "time.component.from = \"notyettreated\" the cells are removed.",
                call. = FALSE)
        carryover.rm <- NULL
    }

    min.T0.given <- !is.null(min.T0)
    if (is.null(min.T0)) {
        if (method == "fe") {
            min.T0 <- 1
        }
        if (method %in% c("ife", "mc", "both", "gsynth", "cfe")) {
            min.T0 <- 5
        }
    } else {
        if (min.T0 <= 0) {
            stop("\"min.T0\" option should be larger than 0.\n")
        }
    }

    ## `r = NULL` (the default since 2.4.7) means "not supplied". For the factor
    ## methods that is a request to cross-validate the number of factors over
    ## 0:5, mirroring `method = "mc"` with lambda = NULL. With CV switched off
    ## and no r, fall back to r = 0 (the FEct model) and say so, again as MC
    ## does. For fe / cfe / binary models, no r means no factors. (Before
    ## 2.4.7 the default was r = 0 and `method = "ife"` without r silently ran
    ## the two-way FE model; the manual's own LOO example did exactly that.)
    r.given <- !is.null(r)
    if (is.null(r)) {
        if (method == "both") {
            r <- 0:5
        } else if (method %in% c("ife", "gsynth") && binary == 0) {
            if (!is.null(CV) && CV == FALSE) {
                message(
                    "No r is supplied and CV = FALSE. FEct (r = 0, no factors) ",
                    "is applied. Set r > 0, or CV = TRUE to select the number ",
                    "of factors."
                )
                r <- 0
            } else {
                r <- c(0, 5)
                CV <- TRUE
            }
        } else {
            r <- 0
        }
    }
    ## r = 0 given with method = "ife" and CV off is the same FEct model; say
    ## so as above, since r is often passed on from another fit's r.cv
    ## without a look at its value (issue #216).
    if (r.given && method == "ife" && binary == 0 && length(r) == 1 &&
        isTRUE(r == 0) && !isTRUE(CV)) {
        message(
            "r = 0 and CV = FALSE: FEct (no factors) is applied, the model of ",
            "method = \"fe\".",
            if (!min.T0.given) paste0(
                " min.T0 is 5 here and 1 with method = \"fe\"; set min.T0 = 1 ",
                "to keep the units method = \"fe\" keeps.")
        )
    }

    ## the default setting of CV
    if (is.null(CV)) {
        if (method == "fe") {
            r <- 0
            CV <- FALSE
            method <- "ife"
        } else if (method == "cfe") {
            if (time.component.from == "nevertreated") {
                if (length(r) == 1) {
                    CV <- FALSE
                } else if (length(r) > 1) {
                    CV <- TRUE
                }
            } else {
                CV <- FALSE
            }
        } else if (method == "both") {
            CV <- TRUE
            if (length(r) == 1 && r == 0) {
                r <- c(0:5)
            }
        } else if (method %in% c("ife", "gsynth")) {
            if (length(r) == 1) {
                CV <- FALSE
            } else if (length(r) > 1) {
                CV <- TRUE
            }
        } else if (method == "mc") {
            if (length(lambda) == 1) {
                CV <- FALSE
            } else if (length(lambda) > 1 | is.null(lambda)) {
                CV <- TRUE
            }
        }
    } else {
        if (method == "fe") {
            r <- 0
            CV <- FALSE
            method <- "ife"
        } else if (method == "cfe") {
            if (time.component.from != "nevertreated") {
                CV <- FALSE
            }
        } else if (method == "both") {
            CV <- TRUE
        }
    }
    if (method == "cfe" && time.component.from != "nevertreated" && length(r) > 1) {
        message(
            "method = \"cfe\" does not search over r here: r = ", min(r), " is used. ",
            "To choose r, use r.cv.rolling(method = \"cfe\"), or ",
            "time.component.from = \"nevertreated\" with CV = TRUE.")
    }

    if (!criterion %in% c("mspe", "gmspe", "moment", "pc")) {
        stop(
            "\"criterion\" option misspecified; choose from c(\"mspe\", \"gmspe\",\"moment\", \"pc\")."
        )
    }

    # if (!criterion %in% c("mspe","pc")) {
    #    stop("\"criterion\" option misspecified; choose from c(\"mspe\", \"pc\").")
    # }

    if (method == "both" && criterion == "pc") {
        stop(
            "\"ife\" and \"mc\" method cannot be compared; try using \"mspe\" as criteria."
        )
    }

    ## r
    if (method %in% c("ife", "both", "cfe") & r[1] < 0) {
        stop(
            "\"r\" option misspecified. The number of factors must be non-negative."
        )
    }

    ## lambda
    if (method %in% c("mc", "both")) {
        if (!is.null(lambda)) {
            if (sum(lambda < 0) > 0) {
                stop("\"lambda\" option misspecified. It must be non-negative.")
            }
        }
        if (CV == FALSE & is.null(lambda)) {
            message("No lambda is supplied. FEct is applied.")
            method <- "ife"
            r <- 0
        }
    }

    ## leave one period out placebo
    if (placeboEquiv == TRUE) {
        if (se != TRUE) {
            message(
                "For leave one period out placebo test, automatically set \"se\" to TRUE."
            )
            se <- TRUE
        }
        if (placeboTest == TRUE) {
            message(
                "For leave one period out placebo test, automatically set \"placeboTest\" to FALSE."
            )
            placeboTest <- FALSE
        }
        if (carryoverTest == TRUE) {
            message(
                "For leave one period out placebo test, automatically set \"carryoverTest\" to FALSE."
            )
            carryoverTest <- FALSE
        }
    }

    if (placeboTest == TRUE & carryoverTest == TRUE) {
        stop(
            "\"placeboTest\" and \"carryoverTest\" can't be performed simultaneously."
        )
    }

    ## CV

    if (CV == TRUE) {
        if (placeboTest == TRUE) {
            stop(
                "Placebo test cannot be performed while doing cross-validation."
            )
        }

        if (carryoverTest == TRUE) {
            stop(
                "Carry-over test cannot be performed while doing cross-validation."
            )
        }

        if (method %in% c("ife", "both", "gsynth", "cfe")) {
            if (length(r) == 2 & r[1] > r[2]) {
                stop(
                    "\"r\" option misspecified. The first element should be smaller than the second element in r().\n"
                )
            }
        }
        if (method %in% c("mc", "both")) {
            if (nlambda <= 0) {
                stop("\"nlambda\" option misspecified.\n")
            }
        }
    } else {
        if (
            !method %in%
                c("gsynth", "ife", "mc", "cfe")
        ) {
            stop(
                "\"method\" option misspecified; please choose from c(\"gsynth\",\"ife\", \"mc\", \"cfe\")."
            )
        }
    }


    if (permute == 1) {
        if (placeboTest == TRUE) {
            stop("\"permute\" can't be used with \"placeboTest\".")
        }
        if (carryoverTest == TRUE) {
            stop("\"permute\" can't be used with \"carryoverTest\".")
        }
        if (!is.null(carryover.rm)) {
            stop("\"permute\" can't be used with \"carryover.rm\".")
        }
        if (loo == TRUE) {
            stop("\"permute\" can't be used with \"loo\".")
        }
        ## A cfe fit reports method "fe" or "ife" (R/cfe.R), which passed the
        ## check after the fit. Before 2.5.2 the permutation refits then fitted
        ## plain FE or IFE, without the extra fixed effects and covariates.
        if (identical(method, "cfe")) {
            stop("permute = TRUE is implemented for method = \"fe\", \"ife\" and ",
                 "\"mc\", not \"cfe\" (also used when group.fe is set): the ",
                 "permutation refits have no estimator for its extra fixed ",
                 "effects and covariates.", call. = FALSE)
        }
        if (!permu.dimension %in% c("time", "unit")) {
            stop("\"permu.dimension\" must be in c(\"unit\",\"time\") .")
        }
    }

    if (length(r) == 1) {
        # if (r>=5) {
        #    r.end <- r
        # }
        # else {
        #    r.end <- 5
        # }
        r.end <- r
    } else {
        r.end <- max(r)
        r <- min(r)
    }

    ## uncertainty estimates
    if (is.logical(se) == FALSE & !se %in% c(0, 1)) {
        stop("\"se\" is not a logical flag.")
    }

    ## ci.method: "normal" (Wald: theta_hat +- z * SE) or "basic" (reflected
    ## pivot: 2*theta_hat - quantile(boot, c(1-alpha/2, alpha/2))). Wider 5-method
    ## surface (basic, percentile, bc, bca, normal) lives on estimand() for
    ## alternative estimands (att.cumu, aptt, log.att); see ?estimand and
    ## chapter 7 of the fect User Manual.
    ##
    ## quantile.CI is the deprecated legacy arg; map it to ci.method with a
    ## one-time warning when the user supplied it explicitly. The NULL sentinel
    ## (default) means "user did not supply it" so the warning stays silent
    ## under the modern API path.
    if (!is.null(quantile.CI)) {
        warning(
            "Argument `quantile.CI` is deprecated as of fect 2.4.2 and will be ",
            "removed in a future release. Use `ci.method = \"normal\"` (the ",
            "default; equivalent to `quantile.CI = FALSE`) or `ci.method = \"basic\"` ",
            "(equivalent to `quantile.CI = TRUE`) instead.\n\n",
            "For percentile / bc / bca CIs on alternative estimands ",
            "(att.cumu, aptt, log.att), call `estimand(fit, type, ci.method)` ",
            "post-fit; see chapter 7 of the fect User Manual.",
            call. = FALSE
        )
        if (!is.logical(quantile.CI) && !quantile.CI %in% c(0, 1)) {
            stop("\"quantile.CI\" is not a logical flag.", call. = FALSE)
        }
        ci.method <- if (isTRUE(as.logical(quantile.CI))) "basic" else "normal"
    }
    ## fect's built-in CI machinery for ci.method = "basic" reads raw
    ## quantiles of the bootstrap distribution.  This is calibrated for
    ## vartype = "bootstrap" only --- the case bootstrap is naturally
    ## centered at theta-hat.  vartype = "parametric" stores eff.boot
    ## centered at 0 (under H0); the reflected CI 2*theta_hat - quantile(boot)
    ## then collapses around 2*theta_hat instead of theta_hat, giving 0%
    ## coverage.  vartype = "jackknife" leave-one-out values are not
    ## exchangeable draws from the sampling distribution either (E&T 1993
    ## ch11; D&H 1997 Sec. 3.2.1).  estimand() applies a location-shift fix for
    ## parametric and a hard-error for jackknife on non-normal ci.methods;
    ## fect's built-in path does neither, so we hard-error here and point
    ## users to estimand().
    .ci.method.allowed <- c("normal", "basic")
    if (length(ci.method) != 1L || !is.character(ci.method) ||
        !ci.method %in% .ci.method.allowed) {
        if (is.character(ci.method) && length(ci.method) == 1L &&
            ci.method %in% c("percentile", "bc", "bca")) {
            stop(
                "ci.method = \"", ci.method, "\" is not supported in fect(); ",
                "fect()'s built-in CI machinery offers only \"normal\" (Wald) ",
                "and \"basic\" (reflected pivot).\n\n",
                "For \"percentile\", \"bc\", and \"bca\" CIs, fit with the ",
                "default ci.method and call `estimand(fit, type, ci.method = \"",
                ci.method, "\")` post-fit. The full 5-method surface is the ",
                "estimand() path; see ?estimand and chapter 7 of the fect ",
                "User Manual.",
                call. = FALSE
            )
        }
        stop(
            "`ci.method` must be one of \"normal\" or \"basic\"; got \"",
            ci.method, "\".",
            call. = FALSE
        )
    }
    ## Reject ci.method = "basic" on jackknife fits.  Jackknife pseudo-values
    ## are influence-function-flavored leave-one-out quantities, not exchangeable
    ## draws from the sampling distribution of theta-hat (E&T 1993 ch11; D&H
    ## 1997 Sec. 3.2.1).  The reflected pivot interval has no defensible meaning
    ## here.  Matches estimand()'s behaviour --- estimand hard-errors on
    ## non-"normal" ci.methods for jackknife fits.
    if (ci.method == "basic" && !is.null(vartype) &&
        identical(vartype, "jackknife")) {
        stop(
            "ci.method = \"basic\" is not supported for vartype = \"jackknife\". ",
            "Jackknife produces an SE estimate via the Tukey pseudo-value ",
            "formula, not a sampling distribution of theta-hat; reflection-based ",
            "CIs require exchangeable draws from a sampling distribution ",
            "(Efron & Tibshirani 1993, Chapter 11; Davison & Hinkley 1997, ",
            "Section 3.2.1).\n\n",
            "Use ci.method = \"normal\" (the only valid CI for jackknife: ",
            "theta-hat +- z * SE_jack) or refit with vartype = \"bootstrap\" ",
            "for the basic interval.",
            call. = FALSE
        )
    }
    ## ci.method = "basic" on vartype = "parametric" is supported via a
    ## location shift in the CI computation downstream (R/boot.R, the
    ## .basic_ci_shifted() / .basic_ci_shifted_one() helpers near the top
    ## of the file): the parametric path stores eff.boot centered at 0
    ## (under H0), and the reflected pivot CI 2*theta_hat - quantile(boot)
    ## collapses around 2*theta_hat without a shift. The helpers recenter
    ## the draws at the estimate first, the same shift that
    ## R/po-estimands.R applies inside estimand() (commit b4e9fbf), so
    ## fit$est.avg with ci.method = "basic" on a parametric fit matches
    ## estimand(fit, "att", ci.method = "basic") byte-equally. Every
    ## interval slot of fect_boot() goes through the helpers with the shift
    ## flag (average, event time, calendar, cohort, subgroup, balanced,
    ## by-W, placebo, carryover, coefficients), and the p-value beside each
    ## interval is the rule dual to it, .pvalue_basic_dual() on the same
    ## shifted draws (#169): p < alpha exactly when the interval at level
    ## 1 - alpha excludes 0.
    ## Bridge to the existing internal dispatch in fect_boot, which is gated by
    ## a logical `quantile.CI`. After this resolution, .quantile.CI.bool is the
    ## single source of truth for the bootstrap-CI branch downstream.
    .quantile.CI.bool <- (ci.method == "basic")
    ## Tail-CI replicate warning (mirrors estimand's .check_tail_ci_replicates):
    ## `basic` reads tail quantiles of the bootstrap distribution; the literature
    ## floor for tail-quantile CIs is B >= 1000 (Efron 1987 Sec. 3; DiCiccio & Efron
    ## 1996 Sec. 4). Warn at fit time so users don't need to refit.
    if (ci.method == "basic" && isTRUE(se) && !is.null(nboots) &&
        is.numeric(nboots) && nboots < 1000 &&
        !identical(Sys.getenv("TESTTHAT"), "true")) {
        warning(
            "ci.method = \"basic\" reads tail quantiles of the bootstrap ",
            "distribution; with nboots = ", nboots, " (< 1000) the 5th / 195th ",
            "order statistics that the basic interval depends on may be ",
            "unstable (Efron 1987 Sec. 3; DiCiccio & Efron 1996 Sec. 4 recommend ",
            "B >= 1000). Refit with `fect(..., nboots = 1000)` for ",
            "publication-grade CIs. The point estimate and SE are unaffected.",
            call. = FALSE
        )
    }

    ## normalize
    if (is.logical(normalize) == FALSE & !normalize %in% c(0, 1)) {
        stop("\"normalize\" is not a logical flag.")
    }

    ## nboots
    if (se == TRUE & nboots <= 0) {
        stop("\"nboots\" option misspecified. Try, for example, nboots = 1000.")
    }

    ## parallel & cores
    ## parallel accepts: TRUE, FALSE, "cv", "boot", c("cv","boot")
    valid_parallel_strings <- c("cv", "boot")
    if (!isTRUE(parallel) && !identical(parallel, FALSE)) {
        parallel_chars <- as.character(parallel)
        bad <- setdiff(parallel_chars, valid_parallel_strings)
        if (length(bad) > 0) {
            stop(
                "\"parallel\" must be TRUE, FALSE, \"cv\", \"boot\", or c(\"cv\",\"boot\"). ",
                "Got: ", paste0("\"", bad, "\"", collapse = ", ")
            )
        }
    }
    do_parallel_cv   <- isTRUE(parallel) || "cv"   %in% as.character(parallel)
    do_parallel_boot <- isTRUE(parallel) || "boot" %in% as.character(parallel)

    if ((do_parallel_cv || do_parallel_boot) && !is.null(cores)) {
        if (!is.numeric(cores) || cores <= 0) {
            stop("\"cores\" option misspecified. Try, for example, cores = 2.")
        }
    }

    ## --- loading.bound validation (REQ-bounded-loadings) ---
    if (!is.character(loading.bound) || length(loading.bound) != 1L ||
        !(loading.bound %in% c("none", "simplex"))) {
        stop("'loading.bound' must be one of 'none', 'simplex'.")
    }
    if (loading.bound == "simplex") {
        if (!(method %in% c("ife", "gsynth"))) {
            stop("'loading.bound = \"simplex\"' is only supported for method = \"ife\" or \"gsynth\" in this version.")
        }
        if (!identical(time.component.from, "nevertreated")) {
            stop("'loading.bound = \"simplex\"' requires time.component.from = \"nevertreated\". ",
                 "The not-yet-treated dispatch is not supported in this version.")
        }
    }
    if (!is.null(gamma.loading)) {
        if (!is.numeric(gamma.loading) || length(gamma.loading) != 1L ||
            !is.finite(gamma.loading) || gamma.loading <= 0) {
            stop("'gamma.loading' must be a single positive finite numeric, or NULL.")
        }
    }
    if (!is.null(gamma.loading.grid)) {
        if (!is.numeric(gamma.loading.grid) || any(!is.finite(gamma.loading.grid)) ||
            any(gamma.loading.grid <= 0)) {
            stop("'gamma.loading.grid' must be a positive finite numeric vector, or NULL.")
        }
    }

    ## tol
    if (tol <= 0) {
        stop("\"tol\" option misspecified. Try using the default option.")
    }

    ## seed
    if (is.null(seed) == FALSE) {
        if (is.numeric(seed) == FALSE) {
            stop("\"seed\" should be a number.")
        }
    }

    ## remove missing values
    if (is.logical(na.rm) == FALSE & !na.rm %in% c(0, 1)) {
        stop("\"na.rm\" is not a logical flag.")
    }

    if (!is.null(balance.period)) {
        if (length(balance.period) != 2) {
            stop(" should be of length 2.")
        }
        if (balance.period[1] > 0) {
            stop(
                "The first element in \"balance.period\" should be no larger than 0."
            )
        }
        if (balance.period[2] < 1) {
            stop(
                "The second element in \"balance.period\" should be no smaller than 1."
            )
        }
        if (is.logical(fill.missing) == FALSE & !fill.missing %in% c(0, 1)) {
            stop("\"fill.missing\" is not a logical flag.")
        }
        if (!is.null(group)) {
            stop("\"group\" should not be used with \"balance.period\".\n")
        }
        if (!is.null(carryover.rm)) {
            stop(
                "\"balance.period\" should not be used with \"carryover.rm\".\n"
            )
        }
        balance.periods <- c(balance.period[1]:balance.period[2])
        # treat the units with history balance.periods as a certain group
    }

    # cohort
    if (!is.null(group)) {
        if (!group %in% names(data)) {
            stop("\"group\" misspecified.\n")
        }
        ## warn if group coincides with unit id but some units never treated
        if (!is.null(index) && length(index) >= 1 && group == index[1]) {
            if (!is.null(D) && D %in% names(data)) {
                id.vec <- data[, index[1]]
                d.vec <- data[, D]
                ## treat anything different from 0/NA as treated
                if (is.factor(d.vec) || is.character(d.vec)) {
                    d.numeric <- suppressWarnings(as.numeric(as.character(d.vec)))
                } else {
                    d.numeric <- suppressWarnings(as.numeric(d.vec))
                }
                if (all(is.na(d.numeric))) {
                    d.numeric <- suppressWarnings(as.numeric(d.vec))
                }
                treated.flag <- ifelse(is.na(d.numeric), 0, d.numeric != 0)
                treat.count <- tapply(treated.flag, id.vec, function(x) sum(x, na.rm = TRUE))
                never.tr <- names(treat.count)[is.na(treat.count) | treat.count == 0]
                if (length(never.tr) > 0) {
                    sample.ids <- utils::head(never.tr, 3)
                    warning(
                        paste0(
                            "The \"group\" option is set to the unit identifier (",
                            group,
                            "), but ",
                            length(never.tr),
                            " unit(s) never receive treatment (e.g., ",
                            paste(sample.ids, collapse = ", "),
                            "). ",
                            "Consider omitting the \"group\" option or using a cohort indicator instead."
                        ),
                        call. = FALSE
                    )
                }
            }
        }
    }

    if (!is.null(cl)) {
        ## length before membership: with two names `%in%` gives two values
        ## and the `if` stopped with R's "the condition has length > 1"
        if (!is.character(cl) || length(cl) != 1L) {
            stop("\"cl\" must be a single column name.", call. = FALSE)
        }
        if (!cl %in% names(data)) {
            stop("\"cl\" (\"", cl, "\") is not a column of data.",
                 call. = FALSE)
        }
        if (cl == index[1]) {
            cl <- NULL
        }
    }
    if (se == TRUE && vartype == "bootstrap" && !is.null(cl)) {
        ## The cluster bootstrap maps each unit to one cluster and resamples
        ## whole units by cluster, so a unit's cluster must not change.
        n.cl.unit <- tapply(data[[cl]], data[[index[1]]],
                            function(x) length(unique(x[!is.na(x)])))
        bad.cl <- names(n.cl.unit)[!is.na(n.cl.unit) & n.cl.unit > 1]
        if (length(bad.cl) > 0) {
            bad.show <- if (length(bad.cl) > 10) {
                paste0(paste(bad.cl[1:10], collapse = ", "), ", and ",
                       length(bad.cl) - 10, " more")
            } else {
                paste(bad.cl, collapse = ", ")
            }
            stop("\"cl\" (\"", cl, "\") must be constant within each unit (",
                 index[1], "): the cluster bootstrap resamples whole units ",
                 "by cluster. Units whose cluster changes: ", bad.show, ".",
                 call. = FALSE)
        }
        if (length(unique(data[[cl]][!is.na(data[[cl]])])) < 2) {
            stop("\"cl\" (\"", cl, "\") has fewer than two distinct values; ",
                 "the cluster bootstrap needs at least two clusters.",
                 call. = FALSE)
        }
    }


    if (method == "cfe") {
        if (length(index) > 2) {
            for (extra.FE in index[3:length(index)]) {
                if (!extra.FE %in% names(data)) {
                    stop("\"index\" misspecified.\n")
                }
                if (extra.FE %in% index[1:2]) {
                    stop("\"index\" misspecified.\n")
                }
            }
        }

        if (!is.null(Q.type)) {
            if (!is.null(Q)) {
                stop("\"Q\" and \"Q.type\" cannot be used simultaneously.")
            }
            Q <- c()
            time.raw <- data[, time]
            if (is.factor(time.raw)) {
                time.num <- suppressWarnings(as.numeric(as.character(time.raw)))
            } else {
                time.num <- suppressWarnings(as.numeric(time.raw))
            }
            if (all(is.na(time.num))) {
                ## fallback: use ordered time index if not numeric
                time.num <- as.numeric(factor(time.raw, levels = sort(unique(time.raw))))
            }
            for (i in seq_along(Q.type)) {
                Q.i <- tolower(as.character(Q.type[i]))
                if (Q.i == "linear" || Q.i == "1") {
                    data[, paste(time, "1", sep = ".")] <- time.num**1
                    Q <- c(Q, paste(time, "1", sep = "."))
                } else if (Q.i == "quadratic" || Q.i == "2") {
                    data[, paste(time, "2", sep = ".")] <- time.num**2
                    Q <- c(Q, paste(time, "2", sep = "."))
                } else if (Q.i == "cubic" || Q.i == "3") {
                    data[, paste(time, "3", sep = ".")] <- time.num**3
                    Q <- c(Q, paste(time, "3", sep = "."))
                } else if (Q.i == "bspline" || Q.i == "b" || Q.i == "bs") {
                    n.t <- length(unique(time.num))
                    if (n.t < 2) {
                        stop("\"Q.type='bspline'\" requires at least 2 distinct time values.")
                    }
                    if (is.null(Q.bspline.degree)) {
                        degree.bs <- min(3, n.t - 1)
                    } else {
                        degree.bs <- suppressWarnings(as.integer(Q.bspline.degree))
                        if (length(degree.bs) != 1 || is.na(degree.bs)) {
                            stop("\"Q.bspline.degree\" must be a single numeric/integer value.")
                        }
                        degree.bs <- min(max(1L, degree.bs), n.t - 1L)
                    }
                    df.bs <- max(degree.bs + 1, min(degree.bs + 2, n.t))
                    bs.mat <- splines::bs(time.num, df = df.bs, degree = degree.bs, intercept = FALSE)
                    bs.names <- paste0(time, ".bs", seq_len(ncol(bs.mat)))
                    for (j in seq_len(ncol(bs.mat))) {
                        data[, bs.names[j]] <- bs.mat[, j]
                    }
                    Q <- c(Q, bs.names)
                } else {
                    stop(
                        "\"Q.type\" must be in c(1, 2, 3, \"bspline\") or c(\"linear\", \"quadratic\", \"cubic\", \"bspline\")."
                    )
                }
            }
        }

        ## Zgamma: for each grouping in gamma, the variables in Z whose
        ## coefficients it groups; kappaQ: the same for kappa and Q
        Zgamma <- .cfe_param(Z.param, Z, gamma, "Z.param", "Z", "gamma")
        kappaQ <- .cfe_param(Q.param, Q, kappa, "Q.param", "Q", "kappa")
        if (is.null(gamma)) gamma <- names(Zgamma)
        if (is.null(kappa)) kappa <- names(kappaQ)
    }

    if (method != "cfe") {
        if (!is.null(group)) {
            data <- data[, unique(c(index, Y, D, X, W, group, cl))]
        } else {
            data <- data[, unique(c(index, Y, D, X, W, cl))] ## some variables may not be used
        }
    } else if (method == "cfe") {
        all.var <- unique(c(
            index,
            Z,
            Q,
            gamma,
            kappa,
            Y,
            D,
            X,
            W,
            group,
            cl
        ))
        data <- data[, all.var]
    }

    if (!is.null(group)) {
        group.first <- .group_first_treated(data, id, time, D, group)
    }

    ## Covariates must be numeric; logical columns are used as 0/1 (as they
    ## were before). Before 2.4.7 a factor stopped with R's "Calling var(x)
    ## on a factor x is defunct" and a character column with a false
    ## "unit-invariant" message.
    for (x.name in X) {
        x.col <- data[[x.name]]
        if (is.logical(x.col)) {
            data[[x.name]] <- as.numeric(x.col)
        } else if (!is.numeric(x.col)) {
            x.type <- if (is.factor(x.col)) {
                "a factor"
            } else if (is.character(x.col)) {
                "character"
            } else {
                paste0("of class \"", class(x.col)[1], "\"")
            }
            stop(
                "Covariate \"", x.name, "\" is ", x.type, "; fect() needs ",
                "numeric covariates. Create numeric (dummy) columns first, for ",
                "example with model.matrix(~ ", x.name, ", data), and use ",
                "those columns.",
                call. = FALSE
            )
        }
    }

    ## every period in the data, before any row is dropped: event times count
    ## over these, also over the periods the fit drops
    time.all <- sort(unique(data[, index[2]]))
    if (na.rm == TRUE) {
        data <- na.omit(data)
    } else {
        if (length(index) > 2) {
            for (extra.FE in index[3:length(index)]) {
                if (sum(is.na(data[, extra.FE])) >= 1) {
                    stop(
                        "\"index\" should not have missing values when setting \"na.rm\" to FALSE."
                    )
                }
            }
        }
        if (
            sum(is.na(data[, D])) >= 1 |
                sum(is.na(data[, index[1]])) >= 1 |
                sum(is.na(data[, index[2]])) >= 1
        ) {
            stop(
                "\"D\" or \"index\" should not have missing values when setting \"na.rm\" to FALSE."
            )
        }
    }

    ## placebo period
    if (placeboTest == TRUE && is.null(placebo.period)) {
        stop("placeboTest = TRUE needs \"placebo.period\", the pre-treatment ",
             "periods to hold out, e.g. placebo.period = c(-2, 0).",
             call. = FALSE)
    }
    if (placeboTest == TRUE && !is.null(placebo.period)) {
        if (sum(placebo.period > 0) > 0) {
            stop("\"placebo.period\" should not be greater than 0.")
        } else {
            if (length(placebo.period) > 2) {
                stop("\"placebo.period\" option misspecified. ")
            }
        }
    }

    ## carry-over period
    if (carryoverTest == TRUE && is.null(carryover.period)) {
        stop("carryoverTest = TRUE needs \"carryover.period\", the post-treatment ",
             "periods to test, e.g. carryover.period = c(1, 3).",
             call. = FALSE)
    }
    if (carryoverTest == TRUE && !is.null(carryover.period)) {
        if (sum(carryover.period <= 0) > 0) {
            stop("\"carryover.period\" should be larger than 0.")
        } else {
            if (length(carryover.period) > 2) {
                stop("\"carryover.period\" option misspecified. ")
            }
        }
    }

    ## a window of one period, however it is written
    if (length(placebo.period) == 2) placebo.period <- unique(placebo.period)
    if (length(carryover.period) == 2) carryover.period <- unique(carryover.period)

    ## deal with Inf and -Inf
    if (Inf %in% data[, Y] | -Inf %in% data[, Y]) {
        data[which(data[, Y] == Inf), Y] <- NA
        data[which(data[, Y] == -Inf), Y] <- NA
        warning(
            "Detect infinite values in outcome, automatically replace them with NA.\n"
        )
    }

    ## -------------------------------##
    ## Parsing raw data
    ## -------------------------------##

    ## store data and variable names
    data.old <- data
    Yname <- Y
    Dname <- D
    Xname <- X
    clname <- cl
    Wname <- W

    if (!is.null(clname)) {
        if (!clname %in% index) {
            data[, clname] <- as.numeric(as.factor(data[, clname]))
        }
    }

    ## normalize: sd(Y) over the input rows; the division is applied
    ## below, once data.old (which data.long is built from) has been taken
    norm.para <- NULL
    if (normalize == TRUE) {
        sd.Y <- sd(as.matrix(data[, Yname]), na.rm = TRUE)
        if (!is.finite(sd.Y) || sd.Y <= 0) {
            stop("\"normalize\" requires an outcome with positive variance.")
        }
        norm.para <- sd.Y ## normalized parameter
    }

    ## check index and treatment indicator
    if (!class(data[, Dname]) %in% c("numeric", "integer")) {
        ## data[, Dname] <- as.numeric(as.character(data[, Dname]))
        stop("Treatment indicator should be a numeric value.")
    }

    ## check missingness
    # if (sum(is.na(data[, Yname])) > 0 & na.rm == TRUE) {
    #    stop(paste("Missing values in variable \"", Yname,"\".", sep = ""))
    # }
    if (sum(is.na(data[, Dname])) > 0) {
        stop(paste("Missing values in variable \"", Dname, "\".", sep = ""))
    }
    if (
        !(1 %in%
            data[, Dname] &
            0 %in% data[, Dname] &
            length(unique(data[, Dname])) == 2)
    ) {
        stop(paste("Error values in variable \"", Dname, "\".", sep = ""))
    }

    if (class(data[, index[1]])[1] == "factor") {
        data[, index[1]] <- as.character(data[, index[1]])
    }
    ## (a factor time index was converted to numbers right after `time` was
    ## set; see time.labels)

    TT.old <- TT <- length(unique(data[, time]))
    N.old <- N <- length(unique(data[, id]))
    p <- length(Xname)
    id.series <- unique(sort(data[, id])) ## unit id
    time.uni <- unique(sort(data[, time])) ## period
    D.gone <- NULL

    if (!is.null(knots)) {
        for (i in 1:length(knots)) {
            knots[i] <- which(time.uni == knots[i])
        }
    }

    ## sort data
    data <- data[order(data[, id], data[, time]), ]
    if (na.rm == FALSE) {
        # if X and Y have missing values while D doesn't have missing values, save the value of D
        # check if some units or periods are completely missing after drop missing values of X or Y
        data.full <- data[, c(Dname, id, time)]
        data <- na.omit(data)
        data.old <- data
        TT <- length(unique(data[, time]))
        N <- length(unique(data[, id]))
        if (TT != TT.old) {
            message(
                "Some periods are totally removed after drop missing values of the outcome or covariates.\n"
            )
        }
        if (N != N.old) {
            message(
                "Some units are totally removed after drop missing values of the outcome or covariates.\n"
            )
        }
        id.series <- unique(sort(data[, id])) ## unit id
        time.uni <- unique(sort(data[, time])) ## period

        # remove these dropped units or periods in data.full
        if (length(setdiff(data.full[, id], data[, id])) > 0) {
            rm.na.id <- setdiff(data.full[, id], data[, id])
            data.full <- data.full[which(!data.full[, id] %in% rm.na.id), ]
        } else {
            rm.na.id <- NULL
        }

        if (length(setdiff(data.full[, time], data[, time])) > 0) {
            rm.na.time <- setdiff(data.full[, time], data[, time])
            ## the treatment in the periods in which no unit has an outcome
            D.gone <- data.full[which(data.full[, time] %in% rm.na.time), ]
            data.full <- data.full[which(!data.full[, time] %in% rm.na.time), ]
        } else {
            rm.na.time <- NULL
        }
        # here the size of data.full should be smaller than TT*N, larger than length(data)
    }

    ## normalize: divide the outcome and the covariates by sd(Y) for
    ## fitting. data.old keeps them as given, so data.long (which
    ## panelview(fit) draws) is on the outcome's scale (before 2.4.7 it was
    ## divided too when na.rm = FALSE, since data.old was copied after the
    ## division)
    if (!is.null(norm.para)) {
        data[, c(Yname, Xname)] <- data[, c(Yname, Xname)] / norm.para[1]
    }

    ## max.missing
    if (is.null(max.missing)) {
        max.missing <- TT
    }

    if (method == "cfe") {
        if (length(index) > 2) {
            for (extra.FE in index[3:length(index)]) {
                data[, extra.FE] <- as.numeric(as.factor(data[, extra.FE]))
            }
        }
    }

    ## gen group matrix
    if (!is.null(group)) {
        rawgroup <- data[, group]
        newgroup <- as.numeric(as.factor(rawgroup))
        data[, group] <- newgroup
        rawgroup <- cbind.data.frame(rawgroup, newgroup)
        rawgroup <- rawgroup[!duplicated(rawgroup[, 1]), ]
    }

    ## message("\nOK1\n")
    ## check missing values in x. (Covariates absorbed by the fixed effects
    ## no longer stop here, with swapped "unit-invariant"/"time-invariant"
    ## labels as before 2.4.7: they are dropped with a warning once the
    ## estimation cells are known; see .fect_check_covariates().)
    if (p > 0) {
        for (i in 1:p) {
            if (sum(is.na(data[, Xname[i]])) > 0 & na.rm == TRUE) {
                stop(paste(
                    "Missing values in variable \"",
                    Xname[i],
                    "\".",
                    sep = ""
                ))
            }
        }
    }

    ## check index
    if (sum(is.na(data[, id])) > 0) {
        stop(paste("Missing values in variable \"", id, "\".", sep = ""))
    }
    if (sum(is.na(data[, time])) > 0) {
        stop(paste("Missing values in variable \"", time, "\".", sep = ""))
    }

    ## the long data the CFE unit-, period- and cell-level inputs are read
    ## from (see .cfe_by_level() and .cfe_by_cell()); the panel filled
    ## below holds 0 at absent rows and, when unbalanced, index codes in
    ## place of the id and time
    cfe.long <- NULL
    if (method == "cfe") {
        extra.fe <- if (length(index) > 2) index[3:length(index)] else NULL
        cfe.long <- data[, unique(c(id, time, Z, Q, gamma, kappa, extra.fe)),
                         drop = FALSE]
    }

    ## check balanced panel and fill unbalanced panel
    if (dim(data)[1] < TT * N) {
        data[, time] <- as.numeric(as.factor(data[, time]))
        data[, id] <- as.numeric(as.factor(data[, id]))

        ob.indicator <- data[, time]
        id.indicator <- table(data[, id])
        sub.start <- 1
        for (i in 1:(N - 1)) {
            sub.start <- sub.start + id.indicator[i]
            sub.end <- sub.start + id.indicator[i + 1] - 1
            ob.indicator[sub.start:sub.end] <- ob.indicator[sub.start:sub.end] +
                i * TT
        }

        variable <- c(Yname, Dname, Xname, id, time)

        if (!is.null(group)) {
            variable <- c(variable, group)
        }

        if (!is.null(W)) {
            variable <- c(variable, Wname)
        }

        ## (Z, Q, gamma, kappa and the extra fixed-effect labels are read
        ## from cfe.long, not from the filled panel)

        if (!is.null(cl)) {
            variable <- unique(c(variable, cl))
        }

        data_I <- matrix(0, N * TT, 1)
        data_I[ob.indicator, 1] <- 1
        data_ub <- as.matrix(data[, variable])
        data <- data_ub_adj(data_I, data_ub)
        colnames(data) <- variable
        ## data is a TT*N matrix filled with observed pairs (Y/X, D).

        ## if these exists observations whose Y/X is missing but D is observed.
        if (na.rm == FALSE) {
            data.full[, time] <- as.numeric(as.factor(data.full[, time]))
            ob.indicator.full <- data.full[, time]
            id.indicator.full <- table(data.full[, id])
            sub.start <- 1
            for (i in 1:(N - 1)) {
                sub.start <- sub.start + id.indicator.full[i]
                sub.end <- sub.start + id.indicator.full[i + 1] - 1
                ob.indicator.full[sub.start:sub.end] <- ob.indicator.full[
                    sub.start:sub.end
                ] +
                    i * TT
            }
            data_I.full <- matrix(0, N * TT, 1)
            data_I.full[ob.indicator.full, 1] <- 1
            data_ub.full <- as.matrix(data.full[, Dname])
            data.D.full <- data_ub_adj(data_I.full, data_ub.full)
            colnames(data.D.full) <- Dname
            ## replace D in data with D in data.full
            data[, Dname] <- data.D.full[, Dname]
        }
    }

    # recode treatment status for osbervations exposed to carryover effects
    hasCarryover <- 0
    if (!is.null(carryover.rm)) {
        ## carryover.rm is validated above: one whole number > 0. The window is
        ## the k periods that follow each treated period, counted by position in
        ## the periods of the data, so a panel observed every 5 years marks the
        ## next k observed periods. `data` holds TT rows per unit, in the order
        ## of the units and periods, with the rows of absent cells NaN. (Before
        ## 2.5.4 it was sorted again here. The NaN rows then went last, so in a
        ## panel with a missing outcome or an absent row the treatment and the
        ## outcomes moved to other units.)
        D.mark <- matrix(NaN, length(time.all), N)
        D.mark[match(time.uni, time.all), ] <- data[, Dname]
        if (!is.null(D.gone)) {
            gone.cell <- cbind(match(D.gone[, time], time.all),
                               match(D.gone[, id], id.series))
            D.mark[gone.cell] <- D.gone[, Dname]
        }
        D.mark <- .mark_carryover(D.mark, carryover.rm)
        data[, Dname] <- c(D.mark[match(time.uni, time.all), ])
        if (!is.null(D.gone)) D.gone[, Dname] <- D.mark[gone.cell]
        if (!(2 %in% data[, Dname])) {
            message("carryover.rm = ", carryover.rm, " marked no cell: no treated ",
                    "unit leaves treatment within the panel.")
        }
    }

    if (2 %in% data[, Dname]) {
        hasCarryover <- 1
    }

    ## indicator matrix: index matrix that indicates if data is observed
    I.D <- I <- matrix(1, TT, N)
    Y.ind <- matrix(data[, Yname], TT, N)
    D.ind <- matrix(data[, Dname], TT, N)
    I[is.nan(Y.ind)] <- 0
    I.D[is.nan(D.ind)] <- 0
    ## I has more zeros than I.D
    ## I.D is used in the function get_term

    if (0 %in% I) {
        data[is.nan(data)] <- 0
    }

    ## group indicator
    ## G is a TT x N matrix of (recoded, 1..K) group indices. A 0 marks a
    ## cell that is missing in the (unbalanced) panel. Two regimes:
    ##   * time-invariant: every unit carries a single group index. Missing
    ##     cells are filled with that index, and both the cohort ATT and the
    ##     cohort-specific dynamic effects (group.output) are reported.
    ##   * time-varying: at least one unit switches group over time (e.g.
    ##     regime type of a country by year). Following fect 1.1.x, the
    ##     cohort ATT is then the average of the treated-cell effects whose
    ##     group index equals g (cell-level definition). Cohort-specific
    ##     dynamic effects are not defined in that regime and are dropped.
    G.old <- G <- NULL
    group.time.varying <- FALSE
    if (!is.null(group)) {
        G <- matrix(data[, group], TT, N)
        n.group.per.unit <- apply(G, 2, function(vec) {
            length(unique(vec[vec != 0]))
        })
        group.time.varying <- any(n.group.per.unit > 1)
        if (!group.time.varying) {
            ## replace group index 0 (missing cell) with the unit's group index
            if (0 %in% G) {
                G <- apply(G, 2, function(vec) {
                    return(rep(max(vec), length(vec)))
                })
            }
        } else {
            message(
                "The \"group\" indicator varies over time within units. ",
                "Cohort (group) ATTs are computed as averages over treated ",
                "observations by group; cohort-specific dynamic effects are ",
                "not reported.\n"
            )
        }
        G.old <- G
    }

    if (!is.null(W)) {
        W <- matrix(data[, Wname], TT, N)
    }

    if (!is.null(cl)) {
        cl <- matrix(data[, clname], TT, N)
        # for each column, replace 0 with the mean of non-zero values
        cl <- apply(cl, 2, function(column) {
            column[column == 0] <- mean(column[column != 0])
            return(column)
        })
    }

    ## treatment indicator: incorporates reversal treatments
    ## D==1 -> treatment
    D.origin <- D <- matrix(data[, Dname], TT, N)
    ## outcome variable
    Y <- matrix(data[, Yname], TT, N)
    ## time-varying covariates
    X <- array(0, dim = c(TT, N, p))
    if (p > 0) {
        for (i in 1:p) {
            X[,, i] <- matrix(data[, Xname[i]], TT, N)
        }
    }

    index.matrix <- list()

    data.colnames <- colnames(data)

    X.extra.FE <- array(0, dim = c(TT, N, length(index) - 2))

    X.Z <- array(0, dim = c(TT, N, length(Z)))
    if (is.null(gamma)) {
        if (!is.null(Z)) {
            gamma <- index[2]
            X.gamma <- array(0, dim = c(TT, N, 1))
            if (is.null(Zgamma)) {
                Zgamma <- list()
                Zgamma[gamma] <- list(Z)
            }
        } else {
            gamma <- NULL # Explicitly set gamma to NULL when Z is NULL
            X.gamma <- array(0, dim = c(TT, N, 0))
            if (is.null(Zgamma)) {
                Zgamma <- list()
            }
        }
    } else {
        if (is.null(Z)) {
            stop("\"gamma\" cannot be specified while \"Z\" is not specified.")
        } else {
            X.gamma <- array(0, dim = c(TT, N, length(gamma)))
            if (is.null(Zgamma)) {
                Zgamma <- list()
                Zgamma[gamma] <- list(Z)
            }
        }
    }

    X.Q <- array(0, dim = c(TT, N, length(Q)))
    if (is.null(kappa)) {
        if (!is.null(Q)) {
            kappa <- index[1]
            X.kappa <- array(0, dim = c(TT, N, 1))
            if (is.null(kappaQ)) {
                kappaQ <- list()
                kappaQ[kappa] <- list(Q)
            }
        } else {
            kappa <- NULL # Explicitly set kappa to NULL when Q is NULL
            X.kappa <- array(0, dim = c(TT, N, 0))
            if (is.null(kappaQ)) {
                kappaQ <- list()
            }
        }
    } else {
        if (is.null(Q)) {
            stop("\"kappa\" cannot be specified while \"Q\" is not specified.")
        } else {
            X.kappa <- array(0, dim = c(TT, N, length(kappa)))
            if (is.null(kappaQ)) {
                kappaQ <- list()
                kappaQ[kappa] <- list(Q)
            }
        }
    }

    if (method == "cfe") {
        if (length(index) > 2) {
            ## An extra fixed-effect label belongs to a cell (a unit may
            ## change groups). Read the labels per cell from the long
            ## data; an absent cell takes the unit's label when the unit
            ## has one, and NA otherwise (see .cfe_by_cell()). (Before
            ## 2.4.7 the labels came from the filled panel, where an
            ## absent cell held 0 and so joined a phantom group; #171.)
            for (i in 1:(length(index) - 2)) {
                X.extra.FE[, , i] <- .cfe_by_cell(cfe.long, index[i + 2], id,
                                                  time, id.series, time.uni)
            }
        }

        ## Z and kappa belong to a unit, Q and gamma to a period (#168).
        ## Read each once per unit or period from the long data, and fill
        ## the arrays so that Z and kappa are the same in every period and
        ## Q and gamma the same for every unit; complex_fe_ub() reads them
        ## back that way. (Before 2.4.7 they were read from the filled
        ## panel, where an absent row held 0, and the C++ took Z and kappa
        ## from the first period and Q and gamma from the first unit.)
        time.lab <- .time_label(time.uni)
        if (!is.null(Z)) {
            Z.unit <- .cfe_by_level(cfe.long, Z, id, id.series, "Z", "unit")
            for (i in seq_along(Z)) {
                X.Z[, , i] <- matrix(Z.unit[, i], TT, N, byrow = TRUE)
            }
        }

        if (!is.null(Q)) {
            Q.period <- .cfe_by_level(cfe.long, Q, time, time.uni, "Q", "period",
                                      labels = time.lab)
            for (i in seq_along(Q)) {
                X.Q[, , i] <- matrix(Q.period[, i], TT, N)
            }
        }

        if (length(gamma) > 0) {
            gamma.period <- .cfe_by_level(cfe.long, gamma, time, time.uni, "gamma",
                                          "period", labels = time.lab,
                                          numeric = FALSE)
            for (i in seq_along(gamma)) {
                X.gamma[, , i] <- matrix(gamma.period[, i], TT, N)
            }
        }

        if (length(kappa) > 0) {
            kappa.unit <- .cfe_by_level(cfe.long, kappa, id, id.series, "kappa",
                                        "unit", numeric = FALSE)
            for (i in seq_along(kappa)) {
                X.kappa[, , i] <- matrix(kappa.unit[, i], TT, N, byrow = TRUE)
            }
        }

        Zgamma.id <- list()
        for (key in names(Zgamma)) {
            value <- c()
            for (i in 1:length(Zgamma[[key]])) {
                value <- c(value, which(Z == Zgamma[[key]][i]))
            }
            Zgamma.id[[which(gamma == key)]] <- value
        }

        kappaQ.id <- list()
        for (key in names(kappaQ)) {
            value <- c()
            for (i in 1:length(kappaQ[[key]])) {
                value <- c(value, which(Q == kappaQ[[key]][i]))
            }
            kappaQ.id[[which(kappa == key)]] <- value
        }

        ## names for the Q-identification diagnostic (#173): the Q
        ## columns, and the units and kappa variables; the C++ ignores
        ## dimnames and unit subsets below carry them along
        if (length(Q) > 0) {
            dimnames(X.Q) <- list(NULL, NULL, Q)
        }
        if (length(kappa) > 0) {
            dimnames(X.kappa) <- list(NULL, as.character(id.series), kappa)
        }
    } else {
        Zgamma.id <- list()
        kappaQ.id <- list()
    }

    ## ----------------------------------------------------------- ##
    II <- I
    II[which(D == 1)] <- 0 ## regard treated values as missing
    II[which(D == 2)] <- 0 ## cells removed by carryover.rm: neither treated nor controls

    II.cm <- matrix(0, TT, N)
    II.cm[which(D == 1)] <- 1
    II.cm[is.nan(Y.ind)] <- 0

    ## A cell without a counterfactual (the untreated outcomes do not identify
    ## its period effect or its extra fixed effect) is left out, as a missing
    ## outcome is. The units dropped below for too few outcomes do not count.
    n.missing <- TT - colSums(I)
    from.never <- method == "gsynth" || time.component.from == "nevertreated"
    has.factors <- method == "mc" || max(r) > 0 || isTRUE(CV)
    has.unit <- force %in% c(1, 3) || has.factors
    has.period <- force %in% c(2, 3) || has.factors
    in.fit <- n.missing <= max.missing & colSums(II) >= min.T0
    no.support <- matrix(0L, TT, N)
    groups <- method == "cfe" && isTRUE(dim(X.extra.FE)[3] > 0)
    if (any(in.fit)) {
        no.support[, in.fit] <- .fect_no_support(
            I[, in.fit, drop = FALSE], II[, in.fit, drop = FALSE],
            D[, in.fit, drop = FALSE], from.never, period = has.period,
            extra = if (method == "cfe") X.extra.FE[, in.fit, , drop = FALSE],
            unit = has.unit, empty = from.never,
            gamma = if (method == "cfe") X.gamma[, in.fit, , drop = FALSE]
        )
    }
    ## a period without any untreated outcome is dropped below, and named there
    .no_support_message(no.support * (rowSums(II[, in.fit, drop = FALSE]) > 0), D,
                        .time_label(time.uni), from.never, groups)
    no.support <- no.support > 0L
    I[no.support] <- II[no.support] <- II.cm[no.support] <- Y[no.support] <- 0

    # Unbalance Check
    ## 1. remove units that have too control status
    T0 <- apply(II, 2, sum)
    T0.min <- min(T0)

    if (time.component.from == "nevertreated") {
        ## Validate: enough never-treated units for factor estimation
        D.cum <- apply(D, 2, function(vec) { cummax(vec) })
        D.unit.sum <- colSums(D.cum)
        co.never <- which(D.unit.sum == 0)

        if (length(co.never) == 0) {
            stop("\"time.component.from\" is set to \"nevertreated\" but no never-treated units found in the data.")
        }
        if (length(co.never) < r + 1) {
            stop(paste0("\"time.component.from\" is set to \"nevertreated\" but only ",
                         length(co.never), " never-treated units found. Need at least ",
                         r + 1, " for r = ", r, "."))
        }

        if (!(method %in% c("gsynth", "ife") ||
              (method == "cfe" && time.component.from == "nevertreated"))) {
            ## Zero out II for methods that don't do their own co/tr split
            ## (gsynth, ife+nevertreated, cfe+nevertreated route to fect_nevertreated which splits internally)
            ever.treated <- setdiff(1:ncol(II), co.never)
            II[, ever.treated] <- 0
        }
    }

    # Unbalance Check
    ## 1. remove units that have too control status

    if (sum(T0[which(apply(D, 2, sum) > 0)] >= min.T0) == 0) {
        stop(
            "All treated units have been removed. Please specify a smaller min.T0.\n"
        )
    }
    ## T0.min : minimum T0
    ## min.T0: manually set
    ## rm.tr.id: relative location of treated units (within all treated units)
    ## that will be removed
    if (T0.min < min.T0) {
        message(paste0(
            "For identification purposes, units whose number of untreated periods <",
            min.T0,
            " are dropped automatically.\n"
        ))
    }

    rm.id <- sort(unique(c(
        which(n.missing > max.missing),
        which(T0 < min.T0)
    )))
    ## rm.id <- which(T0 < min.T0) ## removed id
    ## rem.id <- which(T0 >= min.T0) ## remaining id
    rem.id <- setdiff(1:N, rm.id)

    if (length(rm.id) == N) {
        stop("All units have been removed.\n")
    }

    if (length(rm.id) > 0) {
        n.keep <- length(rem.id)
        if (n.keep <= 10) {
            pct.keep <- round(100 * n.keep / N, 1)
            message(paste0(
                "After dropping units (max.missing/min.T0): retained ",
                pct.keep, "% of units.\n"
            ))
        }
    }

    if (length(rm.id) > 0) {
        X.old <- X
        if (p > 0) {
            X <- array(0, dim = c(TT, (N - length(rm.id)), p))
            for (i in 1:p) {
                subX <- X.old[,, i]
                X[,, i] <- as.matrix(subX[, -rm.id])
            }
        } else {
            X <- array(0, dim = c(TT, (N - length(rm.id)), 0))
        }

        # N <- N - length(rm.id)
        Y <- as.matrix(Y[, -rm.id])
        D <- as.matrix(D[, -rm.id])
        I <- as.matrix(I[, -rm.id]) ## after removing
        I.D <- as.matrix(I.D[, -rm.id])
        II <- as.matrix(II[, -rm.id])
        II.cm <- as.matrix(II.cm[, -rm.id])
        if (!is.null(group)) {
            G <- as.matrix(G[, -rm.id])
        }
        if (!is.null(cl)) {
            cl <- as.matrix(cl[, -rm.id])
        }
        if (!is.null(W)) {
            W <- as.matrix(W[, -rm.id])
        }
        if (method == "cfe") {
            rm.id.diff <- setdiff(1:dim(X.extra.FE)[2], rm.id)
            X.extra.FE <- X.extra.FE[, rm.id.diff, , drop = FALSE]
            X.Z <- X.Z[, rm.id.diff, , drop = FALSE]
            X.Q <- X.Q[, rm.id.diff, , drop = FALSE]
            X.gamma <- X.gamma[, rm.id.diff, , drop = FALSE]
            X.kappa <- X.kappa[, rm.id.diff, , drop = FALSE]
        }
    }

    ## message("\nOK1\n")

    ## 2. check if some periods when all units are missing or treated
    I.use <- apply(II, 1, sum)
    ## the panel over every period in the data, for the event times; `kept`
    ## holds the positions in it of the periods the fit keeps
    full <- .full_period_panel(D, I.D, I, time.uni, time.all, I.use != 0,
                               D.gone, id.series[rem.id], c(id, time, Dname))
    kept <- full$kept
    time.dropped <- NULL
    if (0 %in% I.use) {
        time.dropped <- .time_label(time.uni[which(I.use == 0)])
        for (i in 1:TT) {
            if (I.use[i] == 0) {
                message(
                    "\nThere are not any observations under control at ",
                    .time_label(time.uni[i]),
                    ", drop that period.\n"
                )
            }
        }
        TT <- TT - sum(I.use == 0)
        time.uni <- time.uni[-which(I.use == 0)]

        I <- I[-which(I.use == 0), ] ## remove that period
        I.D <- I.D[-which(I.use == 0), ]
        II <- II[-which(I.use == 0), ] ## remove that period
        II.cm <- II.cm[-which(I.use == 0), ] ## remove that period
        D <- D[-which(I.use == 0), ] ## remove that period
        Y <- Y[-which(I.use == 0), ] ## remove that period

        if (!is.null(group)) {
            G <- G[-which(I.use == 0), ]
        }

        if (!is.null(W)) {
            W <- W[-which(I.use == 0), ]
        }

        if (!is.null(cl)) {
            cl <- cl[-which(I.use == 0), ]
        }

        if (method == "cfe") {
            X.extra.FE <- X.extra.FE[-which(I.use == 0), , , drop = FALSE]
            X.Z <- X.Z[-which(I.use == 0), , , drop = FALSE]
            X.Q <- X.Q[-which(I.use == 0), , , drop = FALSE]
            X.gamma <- X.gamma[-which(I.use == 0), , , drop = FALSE]
            X.kappa <- X.kappa[-which(I.use == 0), , , drop = FALSE]
        }

        X.old <- X
        if (p > 0) {
            X <- array(0, dim = c(TT, (N - length(rm.id)), p))
            for (i in 1:p) {
                subX <- X.old[,, i]
                X[,, i] <- as.matrix(subX[-which(I.use == 0), ])
            }
        } else {
            X <- array(0, dim = c(TT, (N - length(rm.id)), 0))
        }
    }
    ## If those periods held every treated observation, nothing is left to
    ## estimate. Before 2.4.7 fect went on and failed later with an unrelated
    ## error ("non-numeric argument to binary operator", "missing value where
    ## TRUE/FALSE needed").
    if (length(time.dropped) == 0 && any(no.support) &&
        sum(D == 1 & I == 1, na.rm = TRUE) == 0) {
        stop("No treated observation in the data has a counterfactual: the ",
             "message above says why.", call. = FALSE)
    }
    ## Effects after treatment ends can still be estimated then, but the overall
    ## ATT is missing, and the jackknife needs it.
    after <- apply(D == 1, 2, cummax) == 1 & D == 0 & I == 1
    if (length(time.dropped) == 0 && sum(D == 1 & I == 1, na.rm = TRUE) == 0 &&
        (!any(after, na.rm = TRUE) || (se && vartype == "jackknife"))) {
        stop("No treated observation is left: none of the treated units that ",
             "are kept has an outcome while it is treated.",
             if (length(rm.id) > 0) paste0(
                 " Units with fewer than ", min.T0, " untreated periods (min.T0) ",
                 "or more than ", max.missing, " missing outcomes (max.missing) ",
                 "were dropped."),
             call. = FALSE)
    }
    if (length(time.dropped) > 0 && sum(D == 1 & I == 1, na.rm = TRUE) == 0) {
        stop(
            "No treated observations remain after dropping the periods in which ",
            "no unit is under control (",
            paste(utils::head(as.character(time.dropped), 10), collapse = ", "),
            if (length(time.dropped) > 10) ", ..." else "",
            "). fect needs control observations in the post-treatment periods ",
            "to impute the counterfactuals; check whether the control units are ",
            "observed after treatment starts.",
            call. = FALSE
        )
    }
    ## message("\nOK2\n")
    ## 3. relative period, counted over every period in the data. (Before
    ## 2.5.4 the count skipped the periods dropped above, so the event times
    ## after such a period were too small.)
    T.on <- matrix(NA, nrow(full$D), (N - length(rm.id)))
    D1 <- D2 <- NULL
    T.on.carry <- NULL
    if (hasCarryover == 0) {
        for (i in 1:(N - length(rm.id))) {
            T.on[, i] <- get_term(full$D[, i], full$I.D[, i], type = "on")
        }
    } else {
        # separate T.on and T.on.carry
        D1 <- D2 <- full$D
        D1[which(D1 == 2)] <- 0
        D2[which(D2 == 1)] <- 0
        D2[which(D2 == 2)] <- 1

        T.on.carry <- matrix(NA, nrow(full$D), (N - length(rm.id)))

        for (i in 1:(N - length(rm.id))) {
            T.on[, i] <- get_term(D1[, i], full$I.D[, i], type = "on")
            T.on.carry[, i] <- get_term(D2[, i], full$I.D[, i], type = "on")
        }
        T.on[which(full$D == 2)] <- NA ## remove carryover effect
        T.on.carry[which(T.on.carry <= 0)] <- NA ## only keep carryover effect
        T.on.carry <- T.on.carry[kept, , drop = FALSE]
    }
    rm(D1, D2)
    ## a unit whose treated periods were all dropped is a control in the fit
    if (nrow(full$D) > TT) {
        T.on[, colSums(D == 1, na.rm = TRUE) == 0] <- NA
    }
    # calendar.time <- as.matrix(replicate((N - length(rm.id)), c(time.uni)))

    ## 3.1 balance samples
    ## for balance group, add group indicator
    ## (on the full panel; a dropped period counts as a missing outcome)
    T.on.balance <- matrix(NA, TT, (N - length(rm.id)))
    if (!is.null(balance.period)) {
        if (fill.missing == FALSE) {
            T.on.miss <- T.on
            T.on.miss[which(full$I == 0)] <- NA
            T.on.balance <- apply(T.on.miss, 2, function(x) {
                v_replace(balance.periods, x)
            })
        }
        if (fill.missing == TRUE) {
            T.on.balance <- apply(T.on, 2, function(x) {
                v_replace(balance.periods, x)
            })
        }
        T.on.balance <- as.matrix(T.on.balance)[kept, , drop = FALSE]
        if (sum(!is.na(T.on.balance)) == 0) {
            stop("No Balanced Sample Found.\n")
        }
    }
    T.on <- T.on[kept, , drop = FALSE]

    ## 4. check reversals
    D1 <- D
    if (hasCarryover == 1) {
        D1[which(D == 2)] <- 1
    }
    D.fake <- apply(D1, 2, function(vec) {
        cumsum(vec)
    })
    D.fake <- ifelse(D.fake > 0, 1, 0)
    D.fake[which(I.D == 0)] <- 0
    Nrev <- sum(apply(D.fake == D1, 2, sum) != TT)
    hasRevs <- ifelse(Nrev > 0, 1, 0)
    if (hasRevs == FALSE & carryoverTest == TRUE) {
        stop(
            "Treatment status have no reversals. Cannot perform \"carryoverTest\" in this case."
        )
    }
    if (hasRevs == TRUE & method == "gsynth") {
        stop("Gsynth can't be used when treatments have reversals.")
    }
    if (se == 1 && vartype == "conformal" && hasRevs == TRUE) {
        stop("vartype = \"conformal\" requires an absorbing treatment ",
             "(no reversals): the controls' query windows mimic a treated ",
             "unit's pre-treatment history and post-treatment block.",
             call. = FALSE)
    }
    if (se == 1 && vartype == "parametric" && hasRevs == TRUE) {
        stop(
            "Parametric bootstrap is not valid when treatment reversal is present. ",
            "Use vartype='bootstrap' or 'jackknife'."
        )
    }
    ## Parametric bootstrap requires nevertreated control-pool isolation.
    ## Placed AFTER the reversal-check gate so reversal users get the more
    ## actionable reversal message first. Uses method_arg (saved before the
    ## silent fe -> ife coercion) so the message names the user's literal
    ## method argument.
    if (se == 1 && vartype == "parametric" && time.component.from != "nevertreated") {
        stop(sprintf(
            paste0(
                "vartype = \"parametric\" requires time.component.from = \"nevertreated\".\n",
                "  Your call: method = \"%s\", time.component.from = \"%s\".\n\n",
                "The parametric pseudo-treated bootstrap requires a control pool ",
                "isolated from treated-unit pre-treatment cells. Pass ",
                "time.component.from = \"nevertreated\" (if never-treated controls ",
                "exist) or use vartype = \"bootstrap\" or \"jackknife\". ",
                "With few treated units and a treatment that does not switch off, ",
                "use vartype = \"conformal\" (Jackknife+; method = \"gsynth\", ",
                "\"ife\" or \"mc\"); see ?fect, \"Conformal intervals\"."
            ),
            method_arg, time.component.from
        ), call. = FALSE)
    }
    ## para.error = "empirical" or "wild" requires fully-observed panel.
    if (se == 1 && vartype == "parametric" &&
        para.error %in% c("empirical", "wild") &&
        (0 %in% I)) {
        stop(
            "para.error = \"", para.error, "\" requires a fully-observed panel ",
            "(no missing cells in the observation matrix I). ",
            "The current data has unobserved cells. ",
            "Use para.error = \"ar\" or para.error = \"auto\" (which selects \"ar\" automatically ",
            "when missing data are present).",
            call. = FALSE
        )
    }

    ## 5. switch-off periods
    T.off <- NULL
    if (hasRevs == 1) {
        D1.all <- full$D
        I1.all <- full$I.D
        if (is.null(carryover.rm)) {
            D1.all[which(D1.all == 2)] <- 1
        } else {
            ## the window counts as treated; an absent row after it does not
            D1.all[which(D1.all == 2)] <- 0
            D1.all[which(I1.all == 0)] <- NaN
            D1.all <- .carryover_path(D1.all, carryover.rm)
            I1.all <- matrix(as.numeric(!is.na(D1.all)), nrow(D1.all))
        }
        T.off <- matrix(NA, nrow(full$D), (N - length(rm.id)))
        for (i in 1:(N - length(rm.id))) {
            T.off[, i] <- get_term(D1.all[, i], I1.all[, i], type = "off")
        }
        T.off <- T.off[kept, , drop = FALSE]
        if (nrow(full$D) > TT) {
            T.off[, colSums(D == 1, na.rm = TRUE) == 0] <- NA
        }
        rm(D1.all, I1.all)
    }
    rm(D1)
    ## NULL when the fit keeps every period: rows are then positions
    period.pos <- if (nrow(full$D) > TT) kept else NULL

    ## The cells that a test leaves without a counterfactual: it takes outcomes
    ## away from the untreated ones, and `II` are those left
    .test_no_support <- function(II, keep, without) {
        out <- matrix(0L, nrow(I), ncol(I))
        if (any(keep)) {
            out[, keep] <- .fect_no_support(
                I[, keep, drop = FALSE], II[, keep, drop = FALSE],
                D[, keep, drop = FALSE], from.never, period = has.period,
                extra = if (method == "cfe") X.extra.FE[, keep, , drop = FALSE],
                unit = has.unit,
                gamma = if (method == "cfe") X.gamma[, keep, , drop = FALSE]
            )
        }
        .no_support_message(out, D, .time_label(time.uni), from.never, groups,
                            paste0("Without ", without, ", "))
        out > 0L
    }

    ## 6. regard placebo period as under treatment
    if (placeboTest == TRUE) {
        II.origin <- II
        if (length(placebo.period) == 1) {
            placebo.pos <- which(T.on == placebo.period)
            if (se && !any(I[placebo.pos] == 1)) {
                stop("placeboTest: no outcome is observed at event time ",
                     placebo.period, ". Choose another \"placebo.period\".",
                     call. = FALSE)
            }
            II[placebo.pos] <- 0
        } else {
            placebo.pos <- which(
                T.on >= placebo.period[1] & T.on <= placebo.period[2]
            )
            II[placebo.pos] <- 0
        }

        ## remove treated units that have too few observations
        T0.2 <- apply(II, 2, sum)
        no.support <- .test_no_support(II, T0.2 >= min.T0, "the window of the test")
        I[no.support] <- II[no.support] <- Y[no.support] <- 0
        T0.2 <- apply(II, 2, sum)

        if (sum(T0.2[which(apply(D, 2, sum) > 0)] >= min.T0) == 0) {
            stop("All treated units have been removed in placebo test.\n")
        }

        rm.id.2.pos <- sort(which(T0.2 < min.T0))
        rm.id.2 <- rem.id[rm.id.2.pos]
        rem.id.2 <- setdiff(rem.id, rm.id.2)

        rem.id <- rem.id.2
        rm.id <- setdiff(1:N, rem.id)

        if (length(rm.id.2) > 0) {
            X.old <- X
            if (p > 0) {
                X <- array(0, dim = c(TT, (N - length(rm.id)), p))
                for (i in 1:p) {
                    subX <- X.old[,, i]
                    X[,, i] <- as.matrix(subX[, -rm.id.2.pos])
                }
            } else {
                X <- array(0, dim = c(TT, (N - length(rm.id)), 0))
            }

            # N <- N - length(rm.id)
            Y <- as.matrix(Y[, -rm.id.2.pos])
            D <- as.matrix(D[, -rm.id.2.pos])
            I <- as.matrix(I[, -rm.id.2.pos]) ## after removing
            I.D <- as.matrix(I.D[, -rm.id.2.pos])
            II <- as.matrix(II[, -rm.id.2.pos])
            II.origin <- as.matrix(II.origin[, -rm.id.2.pos])
            T.on <- as.matrix(T.on[, -rm.id.2.pos])
            T.on.balance <- T.on.balance[, -rm.id.2.pos, drop = FALSE]
            if (hasCarryover) {
                T.on.carry <- as.matrix(T.on.carry[, -rm.id.2.pos])
            }
            if (hasRevs) {
                T.off <- as.matrix(T.off[, -rm.id.2.pos])
            }
            if (!is.null(group)) {
                G <- as.matrix(G[, -rm.id.2.pos])
            }
            if (!is.null(W)) {
                W <- as.matrix(W[, -rm.id.2.pos])
            }
            if (!is.null(cl)) {
                cl <- as.matrix(cl[, -rm.id.2.pos])
            }

            if (method == "cfe") {
                rm.id.2.diff <- setdiff(1:dim(X.extra.FE)[2], rm.id.2.pos)
                X.extra.FE <- X.extra.FE[, rm.id.2.diff, , drop = FALSE]
                X.Z <- X.Z[, rm.id.2.diff, , drop = FALSE]
                X.Q <- X.Q[, rm.id.2.diff, , drop = FALSE]
                X.gamma <- X.gamma[, rm.id.2.diff, , drop = FALSE]
                X.kappa <- X.kappa[, rm.id.2.diff, , drop = FALSE]
            }
        }
    }

    ## With never-treated units as the comparison group, a treated unit's own
    ## effect and loadings come from its outcomes before the first treatment.
    ## The units without any are left out of the averages; here nothing would be
    ## left. A placebo test holds out some of these outcomes. Without unit
    ## effects, cross-validation falls back to a model without factors.
    if ((force %in% c(1, 3) || (min(r) > 0 && !isTRUE(as.logical(CV)))) &&
        (method == "gsynth" || identical(time.component.from, "nevertreated"))) {
        seen <- colSums(D == 1 & I == 1) > 0
        before <- colSums(II == 1 & apply(D == 1, 2, cumsum) == 0) > 0
        if (any(seen) && !any(seen & before)) {
            stop(
                "No treated unit has an outcome before its first treatment",
                if (placeboTest == TRUE) " outside the placebo periods", ". ",
                "With never-treated units as the comparison group ",
                "(time.component.from = \"nevertreated\"), no effect can be ",
                "estimated.",
                call. = FALSE
            )
        }
    }

    ## 7. Carryover Test
    ## testcarryover.period = c(1,3)
    if (
        hasRevs == 1 &
            carryoverTest == TRUE &
            is.null(carryover.period) == FALSE
    ) {
        II.origin <- II
        if (length(carryover.period) == 1) {
            carryover.pos <- which(T.off == carryover.period)
            if (se && !any(I[carryover.pos] == 1)) {
                stop("carryoverTest: no outcome is observed in period ",
                     carryover.period, " after treatment ends. Choose another ",
                     "\"carryover.period\".", call. = FALSE)
            }
            II[carryover.pos] <- 0
        } else {
            carryover.pos <- which(
                T.off >= carryover.period[1] & T.off <= carryover.period[2]
            )
            II[carryover.pos] <- 0
        }
        ## remove treated units that have too few observations
        T0.3 <- apply(II, 2, sum)
        no.support <- .test_no_support(II, T0.3 >= min.T0, "the window of the test")
        I[no.support] <- II[no.support] <- Y[no.support] <- 0
        T0.3 <- apply(II, 2, sum)

        if (sum(T0.3[which(apply(D, 2, sum) > 0)] >= min.T0) == 0) {
            stop("All treated units have been removed in carryover test.\n")
        }

        rm.id.3.pos <- sort(which(T0.3 < min.T0))
        rm.id.3 <- rem.id[rm.id.3.pos]
        rem.id.3 <- setdiff(rem.id, rm.id.3)

        rem.id <- rem.id.3
        rm.id <- setdiff(1:N, rem.id)

        if (length(rm.id.3) > 0) {
            X.old <- X
            if (p > 0) {
                X <- array(0, dim = c(TT, (N - length(rm.id)), p))
                for (i in 1:p) {
                    subX <- X.old[,, i]
                    X[,, i] <- as.matrix(subX[, -rm.id.3.pos])
                }
            } else {
                X <- array(0, dim = c(TT, (N - length(rm.id)), 0))
            }

            # N <- N - length(rm.id)
            Y <- as.matrix(Y[, -rm.id.3.pos])
            D <- as.matrix(D[, -rm.id.3.pos])
            I <- as.matrix(I[, -rm.id.3.pos]) ## after removing
            I.D <- as.matrix(I.D[, -rm.id.3.pos])
            II <- as.matrix(II[, -rm.id.3.pos])
            II.origin <- as.matrix(II.origin[, -rm.id.3.pos])
            T.on <- as.matrix(T.on[, -rm.id.3.pos])
            T.on.balance <- T.on.balance[, -rm.id.3.pos, drop = FALSE]
            if (hasCarryover) {
                T.on.carry <- as.matrix(T.on.carry[, -rm.id.3.pos])
            }
            if (hasRevs) {
                T.off <- as.matrix(T.off[, -rm.id.3.pos])
            }
            if (!is.null(group)) {
                G <- as.matrix(G[, -rm.id.3.pos])
            }
            if (!is.null(W)) {
                W <- as.matrix(W[, -rm.id.3.pos])
            }
            if (!is.null(cl)) {
                cl <- as.matrix(cl[, -rm.id.3.pos])
            }
            if (method == "cfe") {
                rm.id.3.diff <- setdiff(1:dim(X.extra.FE)[2], rm.id.3.pos)
                X.extra.FE <- X.extra.FE[, rm.id.3.diff, , drop = FALSE]
                X.Z <- X.Z[, rm.id.3.diff, , drop = FALSE]
                X.Q <- X.Q[, rm.id.3.diff, , drop = FALSE]
                X.gamma <- X.gamma[, rm.id.3.diff, , drop = FALSE]
                X.kappa <- X.kappa[, rm.id.3.diff, , drop = FALSE]
            }
        }
    }

    ## recover treatment indicators
    D.pos <- NULL
    ## DD <- D
    if (hasCarryover) {
        D.pos <- which(D == 2)
        if (length(D.pos) > 0) {
            D[D.pos] <- 0
        }
    }

    ## double leave-one-out (dloo): structural requirements. Checked here on the
    ## FINAL estimation panel (after all unit/period removals) so we fail before
    ## the fit and never falsely reject a unit that fect drops anyway. The
    ## closed-form overlay is exact only for a staggered-adoption design (no
    ## treatment reversal) and a balanced pre-treatment panel (no missing
    ## pre-treatment cells; post-treatment missingness is irrelevant to a
    ## pre-trend placebo). Violations return no estimates.
    if (isTRUE(dloo)) {
        if (hasRevs == TRUE) {
            stop("\"dloo\" requires a staggered adoption design (no treatment reversal).")
        }
        dloo.prebal <- .dloo_check_prebalance(D, I)
        if (is.character(dloo.prebal)) {
            stop("\"dloo\" requires a balanced panel: ", dloo.prebal, ".")
        }
        ## A dloo placebo needs a leave-one-out baseline, so a cohort must have
        ## at least two pre-treatment periods; a single-pre-period cohort yields
        ## no estimable cell. If no cohort clears this, stop with a clear message
        ## rather than erroring deep in the (post-fit) overlay assembly.
        dloo.first <- apply(D, 2, function(d) {
            d[is.na(d)] <- 0
            w <- which(d == 1)
            if (length(w) == 0) NA_integer_ else min(w)
        })
        dloo.maxpre <- suppressWarnings(max(dloo.first - 1L, na.rm = TRUE))
        if (!is.finite(dloo.maxpre) || dloo.maxpre < 2) {
            stop("\"dloo\" requires at least one cohort with >= 2 pre-treatment periods; none found.")
        }
        ## Fit weights (R/dloo.R, header "Weights"). With "cohort" the
        ## per-cell coefficients are unweighted, so unequal fit weights stop.
        ## Fit weights that do not split into a unit weight times a period
        ## weight give placebos that are no longer exactly a weighted re-fit.
        if (!is.null(W) && use.W.in.fit) {
            dloo.D <- D
            dloo.D[is.na(dloo.D)] <- 0
            dloo.ctrl <- I == 1 & dloo.D == 0
            if (identical(dloo.beta, "cohort") && p > 0 &&
                !.dloo_equal_weights(W, dloo.ctrl)) {
                stop("dloo.beta = \"cohort\" does not support fit ",
                     "weights that differ across observations. Use the ",
                     "default dloo.beta = \"common\", which uses the fit's ",
                     "weighted coefficients.", call. = FALSE)
            }
            if (!.dloo_weights_factor(W, dloo.ctrl)) {
                message("dloo: the fit weights do not split into a unit weight ",
                        "times a period weight. Each placebo still compares ",
                        "each tested unit with its own earlier periods, but it ",
                        "no longer equals re-fitting the weighted model with ",
                        "the tested cell left out.")
            }
        }
    }

    ## 7b. Covariates that cannot be estimated on the cells used to fit the
    ## model: no variation there, absorbed by the fixed effects, or a linear
    ## combination of other covariates (after removing the fixed effects).
    ## They are dropped with a warning (keeping the first of a collinear set,
    ## as lm() does), and their coefficients are reported as NA. Everything
    ## below (the fit, loo refits, bootstrap, permutation, dloo) uses the
    ## reduced X, so the estimates equal those of the fit without them.
    ## Before 2.4.7 exactly collinear covariates changed the estimates
    ## without a warning or crashed in C++, and FE-absorbed covariates
    ## stopped with swapped labels.
    Xname.all <- Xname
    p.all <- p
    X.keep <- seq_len(p)
    if (p > 0) {
        M.est <- II == 1
        if (time.component.from == "nevertreated") {
            ## the never-treated estimators fit the covariates on the
            ## never-treated units only
            M.est[, colSums(D == 1, na.rm = TRUE) > 0] <- FALSE
        }
        X.check <- .fect_check_covariates(
            X, M.est, force, Xname,
            extra.fe = if (method == "cfe" && dim(X.extra.FE)[3] > 0) X.extra.FE else NULL,
            scale = if (is.null(norm.para)) 1 else norm.para[1]
        )
        if (length(X.check$drop) > 0) {
            warning(X.check$message, call. = FALSE)
            X.keep <- setdiff(seq_len(p), X.check$drop)
            X <- X[, , X.keep, drop = FALSE]
            Xname <- Xname[X.keep]
            p <- length(X.keep)
        }
    }

    ## 8. Finally, check enough observations
    empty <- which(rowSums(II) == 0)
    if (length(empty) > 0) {
        window <- if (placeboTest == 1) "placebo" else if (carryoverTest == 1) "carryover"
        stop("No untreated outcome is left in period", if (length(empty) > 1) "s", " ",
             paste(utils::head(.time_label(time.uni)[empty], 10), collapse = ", "),
             if (!is.null(window)) paste0(" without the window of the ", window,
                 " test. Choose a smaller \"", window, ".period\""), ".", call. = FALSE)
    }

    if (time.component.from != "nevertreated" && min(apply(II, 2, sum)) == 0) {
        if (placeboTest == 1) {
            stop(
                "Some units do not have any observations. Please set a smaller range for placebo period."
            )
        } else if (carryoverTest == 1) {
            stop(
                "Some units do not have any observations. Please set a smaller range for carryover period."
            )
        } else {
            stop("Some units do not have any untreated observations.")
        }
    }
    ## cohort
    g.level <- NULL
    if (!is.null(group)) {
        g.level <- unique(c(G))
        ## 0 marks a missing cell (only present when group is time-varying)
        g.level <- g.level[!is.na(g.level) & g.level != 0]
        rownames(rawgroup) <- rawgroup[, "newgroup"]
        names(g.level) <- rawgroup[as.character(g.level), "rawgroup"]
        g.level <- sort(g.level)

        ## `group` averages the effects of one model. When it splits units
        ## first treated in the same period (so it is not a cohort label),
        ## say that the period effects are shared and name `moderator`. Quiet
        ## when the model has no period effects, or has some that already
        ## differ across units (Z, or an extra fixed effect that changes
        ## within a unit).
        unit.in <- id.series[rem.id[colSums(D == 1 & I == 1, na.rm = TRUE) > 0]]
        if (.group_splits_cohort(group.first[group.first$id %in% unit.in, ]) &&
            force %in% c(2, 3) && length(Z) == 0 &&
            !any(apply(X.extra.FE, c(2, 3), function(v) {
                length(unique(v[!is.na(v)])) > 1
            })) &&
            !.fect_own_refit()) {
            message(
                "`group =` averages effects estimated under one set of period ",
                "effects shared by all groups. `moderator =` (with method = ",
                "\"fe\") lets the period effects differ by group; see ",
                "?fect_moderate."
            )
        }
    }

    ## -------------------------------##
    ## Register clusters
    ## -------------------------------##

    old.future.plan <- NULL

    if ((se == TRUE | permute == TRUE) & !do_parallel_boot) {
        ## set seed. With CV the folds are drawn first (fect_boot() and the
        ## se = FALSE branch both start with the CV call), so seeding with
        ## `seed` draws the same folds, and picks the same r, as se = FALSE
        ## and the parallel bootstrap. Before 2.4.7 this was always seed + 1.
        ## Without CV the bootstrap draws keep their seed + 1 stream.
        if (is.null(seed) == FALSE) {
            set.seed(if (isTRUE(CV == TRUE)) seed else seed + 1)
        }
    }

    if ((se == TRUE | permute == TRUE) & do_parallel_boot) {
        ## set seed
        if (is.null(seed) == FALSE) {
            set.seed(seed)
        }
        if (is.null(cores) == TRUE) {
            cores <- max(1L, min(parallelly::availableCores(omit = 2L), 8L))
        }
        old.future.plan <- future::plan()
        ## Allow up to 2 GiB per worker (or the user's own, larger limit).
        ## future reads this limit when the plan is made, so set it first.
        old.future.max <- options(future.globals.maxSize = max(
            getOption("future.globals.maxSize", 500 * 1024^2), 2 * 1024^3
        ))
        on.exit(options(old.future.max), add = TRUE)
        suppressWarnings(suppressPackageStartupMessages({
            ## v2.4.2+: route through .fect_make_future_cluster so workers
            ## pre-load mvtnorm / future / etc. silently. Avoids the
            ## "package was built under R version X.Y.Z" warnings firing
            ## per worker on first parallel package use (especially under
            ## parametric bootstrap where mvtnorm::rmvnorm fires on every
            ## worker for every replicate).
            future::plan(future::cluster,
                         workers = .fect_make_future_cluster(cores))
            doFuture::registerDoFuture()
        }))
        if (is.null(seed) == FALSE) {
            registerDoRNG(seed)
        }
        avail <- parallelly::availableCores()
        msg_line <- sprintf("Parallel computing: using %d of %d available cores.", cores, avail)
        pad <- strrep(" ", max(0, 56 - nchar(msg_line)))
        message("\n",
            " +----------------------------------------------------------+\n",
            " | ", msg_line, pad, " |\n",
            " |                                                          |\n",
            " | To change: set cores = <n> in fect().                    |\n",
            " | Default: min(available - 2, 8).                          |\n",
            " +----------------------------------------------------------+\n")
    }

    if (se == FALSE & permute == FALSE &
        (CV == TRUE || (loading.bound == "simplex" && is.null(gamma.loading)))) {
        ## set seed for the cross-validation folds. Before 2.4.7 nothing
        ## seeded this case, so the folds came from the session RNG and
        ## ignored `seed`. set.seed(seed) is also what the parallel bootstrap
        ## (the default) uses, so with default settings a run with se = TRUE
        ## draws the same folds, and picks the same r, as one without.
        if (is.null(seed) == FALSE) {
            set.seed(seed)
        }
    }

    ## -------------------------------##
    ## run main program
    ## -------------------------------##
    if (se == FALSE) {
        if (CV == TRUE) {
            if (binary == FALSE) {
                out <- fect_cv(
                    Y = Y,
                    D = D,
                    X = X,
                    W = W,
                    W.in.fit = use.W.in.fit,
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
                    cv.prop = cv.prop,
                    cv.method = cv.method,
                    cv.nobs = cv.nobs,
                    cv.donut = cv.donut,
                    cv.buffer = cv.buffer,
                    min.T0 = min.T0,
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
                    group.level = g.level,
                    group = G,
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
                    do_parallel_cv   = do_parallel_cv,
                    do_parallel_boot = do_parallel_boot,
                    cv.rule = cv.rule,
                    loading.bound      = loading.bound,
                    gamma.loading      = gamma.loading,
                    gamma.loading.grid = gamma.loading.grid
                )
            } else {
                out <- fect_binary_cv(
                    Y = Y,
                    D = D,
                    X = X,
                    I = I,
                    II = II,
                    T.on = T.on,
                    T.off = T.off,
                    k = k,
                    seed = seed,
                    cv.prop = cv.prop,
                    cv.method = cv.method,
                    cv.nobs = cv.nobs,
                    cv.buffer = cv.buffer,
                    min.T0 = min.T0,
                    r = r,
                    r.end = r.end,
                    QR = QR,
                    force = force,
                    hasRevs = hasRevs,
                    tol = tol,
                    cv.donut = cv.donut,
                    cv.rule = cv.rule,
                    max.iteration = max.iteration,
                    group.level = g.level,
                    group = G
                )
            }
        } else {
            ## non-binary case
            if (method == "ife" && time.component.from == "nevertreated") {
                ## nevertreated: route to fect_nevertreated (the nevertreated estimator)
                out <- fect_nevertreated(
                    Y = Y,
                    D = D,
                    X = X,
                    W = W,
                    W.in.fit = use.W.in.fit,
                    I = I,
                    II = II,
                    cm=cm,
                    II.cm = II.cm,
                    T.on = T.on,
                    T.off = T.off,
                    r = r,
                    CV = 0,
                    T.on.balance = T.on.balance,
                    balance.period = balance.period,
                    binary = binary,
                    QR = QR,
                    force = force,
                    hasRevs = hasRevs,
                    tol = tol,
                    max.iteration = max.iteration,
                    boot = 0,
                    norm.para = norm.para,
                    placeboTest = placeboTest,
                    placebo.period = placebo.period,
                    carryoverTest = carryoverTest,
                    carryover.period = carryover.period,
                    group.level = g.level,
                    group = G,
                    parallel = parallel,
                    cores = cores,
                    loading.bound      = loading.bound,
                    gamma.loading      = gamma.loading,
                    gamma.loading.grid = gamma.loading.grid
                )
            } else if (method == "ife") {
                out <- fect_fe(
                    Y = Y,
                    D = D,
                    X = X,
                    W = W,
                    W.in.fit = use.W.in.fit,
                    I = I,
                    II = II,
                    cm = cm,
                    II.cm = II.cm,
                    T.on = T.on,
                    T.off = T.off,
                    r.cv = r,
                    T.on.carry = T.on.carry,
                    T.on.balance = T.on.balance,
                    balance.period = balance.period,
                    binary = binary,
                    QR = QR,
                    force = force,
                    hasRevs = hasRevs,
                    tol = tol,
                    max.iteration = max.iteration,
                    boot = 0,
                    norm.para = norm.para,
                    placeboTest = placeboTest,
                    placebo.period = placebo.period,
                    carryoverTest = carryoverTest,
                    carryover.period = carryover.period,
                    group.level = g.level,
                    group = G
                )
            } else if (method == "cfe" && time.component.from == "nevertreated") {
                ## cfe + nevertreated: route to fect_nevertreated with method="cfe"
                out <- fect_nevertreated(
                    Y = Y,
                    D = D,
                    X = X,
                    W = W,
                    W.in.fit = use.W.in.fit,
                    I = I,
                    II = II,
                    T.on = T.on,
                    T.off = T.off,
                    r = r,
                    CV = 0,
                    T.on.balance = T.on.balance,
                    balance.period = balance.period,
                    binary = binary,
                    QR = QR,
                    force = force,
                    hasRevs = hasRevs,
                    tol = tol,
                    max.iteration = max.iteration,
                    boot = 0,
                    norm.para = norm.para,
                    placeboTest = placeboTest,
                    placebo.period = placebo.period,
                    carryoverTest = carryoverTest,
                    carryover.period = carryover.period,
                    group.level = g.level,
                    group = G,
                    ## CFE-specific parameters
                    method = "cfe",
                    X.extra.FE = X.extra.FE,
                    X.Z = X.Z,
                    X.Q = X.Q,
                    X.gamma = X.gamma,
                    X.kappa = X.kappa,
                    Zgamma.id = Zgamma.id,
                    kappaQ.id = kappaQ.id,
                    parallel = parallel,
                    cores = cores
                )
            } else if (method == "cfe") {
                out <- fect_cfe(
                    Y = Y,
                    D = D,
                    X = X,
                    W = W,
                    W.in.fit = use.W.in.fit,
                    X.extra.FE = X.extra.FE,
                    X.Z = X.Z,
                    X.Q = X.Q,
                    X.gamma = X.gamma,
                    X.kappa = X.kappa,
                    Zgamma.id = Zgamma.id,
                    kappaQ.id = kappaQ.id,
                    I = I,
                    II = II,
                    T.on = T.on,
                    T.off = T.off,
                    r.cv = r,
                    T.on.carry = T.on.carry,
                    T.on.balance = T.on.balance,
                    balance.period = balance.period,
                    binary = FALSE,
                    QR = QR,
                    force = force,
                    hasRevs = hasRevs,
                    tol = tol,
                    max.iteration = max.iteration,
                    boot = 0,
                    norm.para = norm.para,
                    placeboTest = placeboTest,
                    placebo.period = placebo.period,
                    carryoverTest = carryoverTest,
                    carryover.period = carryover.period,
                    group.level = g.level,
                    group = G
                )
            } else if (method == "gsynth") {
                out <- fect_nevertreated(
                    Y = Y,
                    D = D,
                    X = X,
                    W = W,
                    W.in.fit = use.W.in.fit,
                    I = I,
                    II = II,
                    T.on = T.on,
                    T.off = T.off,
                    r = r,
                    CV = 0,
                    T.on.balance = T.on.balance,
                    balance.period = balance.period,
                    binary = binary,
                    QR = QR,
                    force = force,
                    hasRevs = hasRevs,
                    tol = tol,
                    max.iteration = max.iteration,
                    boot = 0,
                    norm.para = norm.para,
                    placeboTest = placeboTest,
                    placebo.period = placebo.period,
                    carryoverTest = carryoverTest,
                    carryover.period = carryover.period,
                    group.level = g.level,
                    group = G,
                    parallel = parallel,
                    cores = cores,
                    loading.bound      = loading.bound,
                    gamma.loading      = gamma.loading,
                    gamma.loading.grid = gamma.loading.grid
                )
            } else if (method == "mc") {
                out <- fect_mc(
                    Y = Y,
                    D = D,
                    X = X,
                    W = W,
                    W.in.fit = use.W.in.fit,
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
                    placeboTest = placeboTest,
                    placebo.period = placebo.period,
                    carryoverTest = carryoverTest,
                    carryover.period = carryover.period,
                    group.level = g.level,
                    group = G
                )
            }

            if ("try-error" %in% class(out)) {
                stop("\nCannot estimate.\n")
            }
        }
    } else {
        # SE == TRUE

        out <- fect_boot(
            Y = Y,
            D = D,
            X = X,
            W = W,
            W.in.fit = use.W.in.fit,
            W.in.agg = use.W.in.agg,
            I = I,
            II = II,
            cm = cm,
            II.cm = II.cm,
            T.on = T.on,
            T.off = T.off,
            T.on.carry = T.on.carry,
            cl = cl,
            T.on.balance = T.on.balance,
            balance.period = balance.period,
            method = method,
            degree = degree,
            cfe = cfe,
            X.extra.FE = X.extra.FE,
            X.Z = X.Z,
            X.Q = X.Q,
            X.gamma = X.gamma,
            X.kappa = X.kappa,
            Zgamma.id = Zgamma.id,
            kappaQ.id = kappaQ.id,
            ind.matrix = index.matrix,
            knots = knots,
            criterion = criterion,
            CV = CV,
            k = k,
            cv.prop = cv.prop,
            cv.method = cv.method,
            cv.nobs = cv.nobs,
            cv.buffer = cv.buffer,
            cv.seed = seed,
            cv.donut = cv.donut,
            min.T0 = min.T0,
            cv.rule = cv.rule,
            r = r,
            r.end = r.end,
            proportion = proportion,
            nlambda = nlambda,
            lambda = lambda,
            alpha = alpha,
            binary = binary,
            QR = QR,
            force = force,
            hasRevs = hasRevs,
            tol = tol,
            max.iteration = max.iteration,
            norm.para = norm.para,
            placeboTest = placeboTest,
            placebo.period = placebo.period,
            carryoverTest = carryoverTest,
            carryover.period = carryover.period,
            vartype = vartype,
            para.error = para.error,
            quantile.CI = .quantile.CI.bool,
            nboots = nboots,
            parallel = parallel,
            cores = cores,
            do_parallel_cv = do_parallel_cv,
            group.level = g.level,
            group = G,
            keep.sims = keep.sims,
            conformal.diag = conformal.diag,
            conformal.score = conformal.score,
            conformal.time = if (!is.null(time.labels)) time.labels[time.uni] else time.uni,
            conformal.block = conformal.block,
            conformal.relabel = conformal.relabel,
            period.pos = period.pos,
            conformal.full = identical(method_arg, "fe"),
            time.component.from = time.component.from,
            loading.bound      = loading.bound,
            gamma.loading      = gamma.loading,
            gamma.loading.grid = gamma.loading.grid,
            ## dloo: apply the pre-trend overlay to each bootstrap replicate
            ## inside fect_boot (no separate resampler, no retained sims).
            dloo               = dloo,
            dloo.adjust        = dloo.adjust,
            dloo.beta          = dloo.beta,
            dloo.group.map     = if (!is.null(group)) rawgroup else NULL
        )

    }

    ## cm = TRUE: the model of the treated potential outcomes, fitted on the
    ## treated cells (II.cm), is stored in est.cm (read by fect_iden() and
    ## plot(type = "hte", cm = TRUE)). fect_fe() fits it with the main model;
    ## after cross-validation the main model comes from fect_cv(), which does
    ## not, so fit it here with the selected number of factors. Before 2.4.7
    ## cross-validated fits (and fits with se = FALSE) had no est.cm.
    if (isTRUE(cm) && is.null(out$est.cm) && identical(method, "ife") &&
        !identical(time.component.from, "nevertreated")) {
        out$est.cm <- fect_fe(
            Y = Y, D = D, X = X, W = W, W.in.fit = use.W.in.fit,
            I = I, II = II, cm = TRUE, II.cm = II.cm,
            T.on = T.on, T.off = T.off,
            r.cv = if (!is.null(out$r.cv)) as.numeric(out$r.cv[1]) else r[1],
            binary = binary, QR = QR, force = force, hasRevs = hasRevs,
            tol = tol, max.iteration = max.iteration, boot = 0,
            norm.para = norm.para
        )$est.cm
    }

    ## loading.bound bounds the treated units' factor loadings; with no
    ## factors there is nothing to bound.
    if (identical(loading.bound, "simplex") && !is.null(out$r.cv) &&
        isTRUE(as.numeric(out$r.cv[1]) == 0)) {
        message("loading.bound = \"simplex\" has no effect because the selected number of factors is 0.")
    }

    if ((out$validX == 0) & (p != 0)) {
        warning(
            "Multi-colinearity among covariates. Try removing some of them.\r"
        )
    }

    pre.est.att <- pre.att.bound <- NULL
    pre.term <- NULL
    N_bar <- NULL
    ## leave one period out placebo test for pre-treatment periods

    if (is.null(proportion) == TRUE) {
        proportion <- 0
    }
    max.count <- max(out$count)
    max.pre.periods <- out$time[which(
        out$count >= max.count * proportion & out$time <= 0
    )]
    all.pre.periods <- out$time[which(out$time <= 0)]
    if (is.null(pre.periods) == TRUE) {
        pre.periods <- max.pre.periods
    } else if (length(pre.periods) > 0) {
        pre.periods <- intersect(
            pre.periods[1]:pre.periods[length(pre.periods)],
            max.pre.periods
        )
    } else {
        pre.periods <- NULL
    }

    if (!is.null(pre.periods)) {
        pre.term <- pre.periods
        N_bar <- max(out$count[which(out$time %in% pre.periods)])
    }

    if (placeboEquiv == TRUE) {
        pre.term <- all.pre.periods
        r.cv <- out$r.cv
        lambda.cv <- out$lambda.cv
        ## A cfe fit reports method "fe" or "ife" (R/cfe.R). Before 2.5.2 the
        ## refits took that and dropped the fit's extra fixed effects and
        ## covariates; they now refit the cfe model.
        if (!identical(method, "cfe")) {
            method <- out$method
            if (method == "fe") {
                method <- "ife"
            }
        }

        message("\nOut-of-Sample Test...\n")
        # if (is.null(placebo.period)) {
        #    pre.term <- pre.term.min:0
        # } else {
        #    pre.term.bound <- sort(placebo.period)
        #    pre.term <- pre.term.bound[1]:pre.term.bound[length(pre.term.bound)]
        # }

        placebo.period <- pre.term[1]:pre.term[length(pre.term)]

        pre.est.att <- matrix(NA, length(pre.term), 6)
        pre.att.bound <- matrix(NA, length(pre.term), 2)
        ## A jackknife refit gives one leave-one-out estimate per unit it
        ## keeps, so its columns are units: column i always leaves out unit i
        ## of this fit. In a period whose refit dropped unit i, leaving unit i
        ## out changes nothing, so column i holds the refit's own estimate.
        ## Before 2.5.2 the estimates went into nboots columns and the fit
        ## stopped.
        jack.loo <- identical(vartype, "jackknife")
        n.rep.loo <- if (jack.loo) ncol(Y) else nboots
        pre.att.boot <- matrix(NA, length(pre.term), n.rep.loo)

        rownames(pre.est.att) <- rownames(pre.att.bound) <- pre.term
        colnames(pre.est.att) <- c(
            "ATT",
            "S.E.",
            "CI.lower",
            "CI.upper",
            "p.value",
            "count.on"
        )
        colnames(pre.att.bound) <- c("CI.lower", "CI.upper")

        if (!is.null(group)) {
            all_group_names <- names(g.level)
            pre.est.att.group <- list()
            pre.att.bound.group <- list()
            pre.att.boot.group <- list()

            # only use the selected pre.periods before
            for (group.name in all_group_names) {
                pre.term.sub <- intersect(
                    out$group.output[[group.name]]$time.on,
                    pre.term
                )
                pre.est.att.sub <- matrix(NA, length(pre.term.sub), 6)
                pre.att.bound.sub <- matrix(NA, length(pre.term.sub), 2)
                pre.att.boot.sub <- matrix(NA, length(pre.term.sub), n.rep.loo)
                if (length(pre.term.sub) > 0) {
                    rownames(pre.att.boot.sub) <- rownames(
                        pre.est.att.sub
                    ) <- rownames(pre.att.bound.sub) <- pre.term.sub
                }
                colnames(pre.est.att.sub) <- c(
                    "ATT",
                    "S.E.",
                    "CI.lower",
                    "CI.upper",
                    "p.value",
                    "count.on"
                )
                colnames(pre.att.bound.sub) <- c("CI.lower", "CI.upper")

                pre.est.att.group[[group.name]] <- pre.est.att.sub
                pre.att.bound.group[[group.name]] <- pre.att.bound.sub
                pre.att.boot.group[[group.name]] <- pre.att.boot.sub
            }
        }

        jj <- length(pre.term)
        pre.term <- sort(pre.term, decreasing = TRUE)
        lone.loo <- link.loo <- integer(0)

        for (kk in pre.term) {
            placebo.pos <- which(T.on == kk)

            pX <- X
            pY <- Y
            pD <- D
            pI <- I
            pII <- II
            pT.on <- T.on
            pT.on.carry <- T.on.carry
            pT.off <- T.off
            pG <- G
            pW <- W
            pX.extra.FE <- X.extra.FE
            pX.Z <- X.Z
            pX.Q <- X.Q
            pX.gamma <- X.gamma
            pX.kappa <- X.kappa
            if (!is.null(cl)) {
                p.cl <- cl
            } else {
                p.cl <- NULL
            }

            pII[placebo.pos] <- 0 ## placebo treatment

            ## remove treated units that have too few observations
            T0.2 <- apply(pII, 2, sum)
            ## without the held-out outcomes, some cells have no counterfactual:
            ## the average leaves them out, and is missing without any other
            no.support <- .test_no_support(pII, T0.2 >= min.T0, paste("event time", kk))
            pI[no.support] <- pII[no.support] <- pY[no.support] <- 0
            T0.2 <- apply(pII, 2, sum)

            if (sum(T0.2[which(apply(D, 2, sum) > 0)] >= min.T0) == 0) {
                message("\n")
                message(paste(
                    "All treated units have been removed for period ",
                    kk,
                    sep = ""
                ))
                message("\n")
                jj <- jj - 1
                next
            }
            if (!any(pI[placebo.pos[T0.2[col(D)[placebo.pos]] >= min.T0]] == 1)) {
                jj <- jj - 1
            } else {
                te <- paste("Pre-period ", kk, sep = "")
                if (kk == 0) {
                    te <- paste(te, "(one period before treatment)", sep = " ")
                }
                message("\n")
                message(te)
                message("\n")

                rem.id.new <- rem.id
                rm.id.2.pos <- sort(which(T0.2 < min.T0))
                rm.id.2 <- rem.id.new[rm.id.2.pos]
                rem.id.2 <- setdiff(rem.id.new, rm.id.2)

                rem.id.new <- rem.id.2
                rm.id.new <- setdiff(1:N, rem.id.new)

                if (length(rm.id.2) > 0) {
                    X.old <- pX
                    if (p > 0) {
                        pX <- array(0, dim = c(TT, (N - length(rm.id.new)), p))
                        for (i in 1:p) {
                            subX <- X.old[,, i]
                            pX[,, i] <- as.matrix(subX[, -rm.id.2.pos])
                        }
                    } else {
                        pX <- array(0, dim = c(TT, (N - length(rm.id.new)), 0))
                    }

                    # N <- N - length(rm.id)
                    pY <- as.matrix(pY[, -rm.id.2.pos])
                    pD <- as.matrix(D[, -rm.id.2.pos])
                    pI <- as.matrix(pI[, -rm.id.2.pos]) ## after removing
                    ## from pII, not II: II still has the held-out cells
                    pII <- as.matrix(pII[, -rm.id.2.pos])
                    pT.on <- as.matrix(T.on[, -rm.id.2.pos])
                    if (!is.null(T.on.carry)) {
                        pT.on.carry <- as.matrix(T.on.carry[, -rm.id.2.pos])
                    }
                    if (!is.null(cl)) {
                        ## cl is a TT x N matrix; fect_boot() reads it by unit
                        p.cl <- as.matrix(cl[, -rm.id.2.pos])
                    } else {
                        p.cl <- NULL
                    }
                    if (hasRevs) {
                        pT.off <- as.matrix(T.off[, -rm.id.2.pos])
                    }
                    if (!is.null(group)) {
                        ## group <- group[-rm.id.2.pos]
                        ## rawgroup <- rawgroup[-rm.id.2.pos]
                        pG <- as.matrix(G[, -rm.id.2.pos])
                    }
                    if (!is.null(W)) {
                        ## group <- group[-rm.id.2.pos]
                        ## rawgroup <- rawgroup[-rm.id.2.pos]
                        pW <- as.matrix(W[, -rm.id.2.pos])
                    }
                    ## a never-treated cfe fit passes these to the refit;
                    ## uncut, they gave the kept units other units' values
                    if (identical(method, "cfe")) {
                        pX.extra.FE <- X.extra.FE[, -rm.id.2.pos, , drop = FALSE]
                        pX.Z <- X.Z[, -rm.id.2.pos, , drop = FALSE]
                        pX.Q <- X.Q[, -rm.id.2.pos, , drop = FALSE]
                        pX.gamma <- X.gamma[, -rm.id.2.pos, , drop = FALSE]
                        pX.kappa <- X.kappa[, -rm.id.2.pos, , drop = FALSE]
                    }
                }

                p.out <- fect_boot(
                    Y = pY,
                    D = pD,
                    X = pX,
                    W = pW,
                    W.in.fit = use.W.in.fit,
                    W.in.agg = use.W.in.agg,
                    I = pI,
                    II = pII,
                    T.on = pT.on,
                    T.off = pT.off,
                    cl = p.cl,
                    T.on.carry = pT.on.carry,
                    method = method,
                    degree = degree,
                    X.extra.FE = pX.extra.FE,
                    X.Z = pX.Z,
                    X.Q = pX.Q,
                    X.gamma = pX.gamma,
                    X.kappa = pX.kappa,
                    Zgamma.id = Zgamma.id,
                    kappaQ.id = kappaQ.id,
                    knots = knots,
                    criterion = criterion,
                    CV = 0,
                    k = k,
                    cv.prop = cv.prop,
                    cv.method = cv.method,
                    cv.nobs = cv.nobs,
                    r = r.cv,
                    r.end = r.end,
                    nlambda = nlambda,
                    lambda = lambda.cv,
                    alpha = alpha,
                    binary = binary,
                    QR = QR,
                    force = force,
                    hasRevs = 0,
                    tol = tol,
                    max.iteration = max.iteration,
                    norm.para = norm.para,
                    placeboTest = 0,
                    placebo.period = NULL,
                    carryoverTest = 0,
                    carryover.period = NULL,
                    vartype = vartype,
                    nboots = nboots,
                    parallel = parallel,
                    quantile.CI = .quantile.CI.bool,
                    cores = cores,
                    group.level = g.level,
                    group = pG,
                    dis = FALSE,
                    ## The refits use the main fit's loading bound (and its
                    ## gamma, CV-selected when none was given), as they use
                    ## its r.cv and lambda.cv. Before 2.4.7 the bound was not
                    ## passed, so every refit ran with unbounded loadings.
                    loading.bound      = loading.bound,
                    gamma.loading      = if (!is.null(out$gamma.loading)) out$gamma.loading else gamma.loading,
                    gamma.loading.grid = gamma.loading.grid,
                    ## Without it fect_boot() assumed "notyettreated", so the
                    ## refits of a never-treated cfe fit ran the not-yet-
                    ## treated cfe estimator (before 2.4.7).
                    time.component.from = time.component.from,
                    ## the user's error strategy for parametric refits
                    ## (before 2.4.7 they always used "auto")
                    para.error = para.error
                )

                p.est.att <- p.out$est.att
                p.att.bound <- p.out$att.bound
                lone.loo <- union(lone.loo, p.out$lone.period)
                link.loo <- union(link.loo, p.out$lone.link)
                p.pos <- which(as.numeric(rownames(p.est.att)) == kk)
                pre.est.att[jj, ] <- p.est.att[p.pos, ]
                pre.att.bound[jj, ] <- p.att.bound[p.pos, ]
                rep.cols <- seq_len(n.rep.loo)
                if (jack.loo && length(rm.id.2) > 0) {
                    rep.cols <- setdiff(rep.cols, rm.id.2.pos)
                    pre.att.boot[jj, rm.id.2.pos] <- p.est.att[p.pos, 1]
                }
                pre.att.boot[jj, rep.cols] <- p.out$att.boot.original[p.pos, ]
                pre.period.name <- rownames(pre.est.att)[jj]

                if (!is.null(group)) {
                    for (group.name in all_group_names) {
                        check.sub <- p.out$group.output[[group.name]]$att.on
                        if (!is.null(check.sub)) {
                            p.est.att.sub <- p.out$est.group.output[[
                                group.name
                            ]]$att.on
                            p.att.bound.sub <- p.out$est.group.output[[
                                group.name
                            ]]$att.on.bound
                            p.att.boot.sub <- p.out$est.group.output[[
                                group.name
                            ]]$att.on.boot
                            p.pos.sub <- which(
                                as.numeric(rownames(p.est.att.sub)) == kk
                            )
                            if (length(p.pos.sub) == 1) {
                                pre.est.att.group[[group.name]][
                                    pre.period.name,
                                ] <- p.est.att.sub[p.pos.sub, ]
                                if (jack.loo && length(rm.id.2) > 0) {
                                    pre.att.boot.group[[group.name]][
                                        pre.period.name, rm.id.2.pos
                                    ] <- p.est.att.sub[p.pos.sub, 1]
                                }
                                pre.att.bound.group[[group.name]][
                                    pre.period.name,
                                ] <- p.att.bound.sub[p.pos.sub, ]
                                pre.att.boot.group[[group.name]][
                                    pre.period.name, rep.cols
                                ] <- p.att.boot.sub[p.pos.sub, ]
                            }
                        }
                    }
                }
                jj <- jj - 1
            }
        }

        out$lone.period.loo <- lone.loo
        out$lone.link.loo <- link.loo

        pre.est.group.output <- NULL
        if (!is.null(group)) {
            pre.est.group.output <- list()
            for (group.name in all_group_names) {
                sub.output <- list()
                sub.output$pre.est.att <- pre.est.att.group[[group.name]]
                sub.output$pre.att.bound <- pre.att.bound.group[[group.name]]
                sub.output$pre.att.boot <- pre.att.boot.group[[group.name]]
                pre.est.group.output[[group.name]] <- sub.output
            }
        }
    }

    ## permutation test
    if (permute == TRUE) {
        if (!out$method %in% c("fe", "ife", "mc")) {
            stop("permute = TRUE is implemented for method = \"fe\", \"ife\" and \"mc\" ",
                 "(the fit's method is \"", out$method, "\"). one.permu() has no ",
                 "estimator for it, so every permuted ATT would be 0 and the ",
                 "p-value 0.", call. = FALSE)
        }
        message("Permuting under sharp null hypothesis ... ")

        out.permute <- fect_permu(
            Y = Y,
            X = X,
            D = D,
            I = I,
            r.cv = out$r.cv,
            lambda.cv = out$lambda.cv,
            m = m,
            permu.dimension = permu.dimension,
            method = out$method,
            degree = degree,
            knots = knots,
            force = force,
            tol = tol,
            norm.para = norm.para,
            max.iteration = max.iteration,
            nboots = nboots,
            parallel = parallel,
            cores = cores
        )

        permute.p <- sum(out.permute > abs(out$att.avg)) / length(out.permute)

        permute.result <- list(permute.att.avg = out.permute, p = permute.p)
    }

    if (!is.null(old.future.plan)) {
        future::plan(old.future.plan)
    }

    ## message("\nOK4\n")

    ## -------------------------------##
    ## storage
    ## -------------------------------##

    iname.old <- iname <- unique(sort(data.old[, id]))
    ## tname.old <- tname <- unique(sort(data.old[,time]))
    if (!0 %in% I.use) {
        tname.old <- tname <- unique(sort(data.old[, time]))
    } else {
        tname.old <- tname <- unique(sort(data.old[, time]))[which(I.use != 0)]
    }
    ## factor time index: report the level labels (in level order)
    if (!is.null(time.labels)) {
        tname.old <- tname <- time.labels[tname]
    }

    if (length(rm.id) > 0) {
        remove.id <- iname[rm.id]
        iname <- iname[-rm.id]
    }

    N.rem <- dim(D)[2]
    unit.type <- rep(NA, N.rem) ## 1 for control; 2 for treated; 3 for reversal;
    for (i in 1:N.rem) {
        di <- D[, i]
        ii <- I[, i]
        if (length(unique(di[which(ii == 1)])) == 1) {
            ## treated or control
            if (0 %in% unique(di[which(ii == 1)])) {
                unit.type[i] <- 1 ## control
            } else {
                unit.type[i] <- 2 ## treated
            }
        } else {
            unit.type[i] <- 3 ## reversal
        }
    }

    # 1 treated
    # 2 control
    # 3 missing
    # 4 removed
    # 5 placebo or carryover
    # 6 removed by carryover.rm
    obs.missing <- matrix(0, TT, N) ## not under treatment
    obs.missing[, rem.id] <- D + as.matrix(abs(I - 1)) * 3 ## under treatment
    obs.missing[which(obs.missing == 0)] <- 2
    if (placeboTest | carryoverTest) {
        obs.missing[, rem.id] <- obs.missing[, rem.id] + 3 * (II.origin != II) ## placebo or carryover
    }
    ## 6: removed by carryover.rm (D.pos indexes the fitted units' matrices)
    if (length(D.pos) > 0) {
        om <- obs.missing[, rem.id, drop = FALSE]
        om[D.pos[I[D.pos] == 1]] <- 6
        obs.missing[, rem.id] <- om
    }
    obs.missing[which(obs.missing == 4)] <- 3 # in case if I.D!=I
    obs.missing[, rm.id] <- 4 ## removed

    colnames(obs.missing) <- unique(sort(data.old[, id]))
    rownames(obs.missing) <- tname

    obs.missing.balance <- NA
    if (!is.null(balance.period)) {
        obs.missing.balance <- obs.missing
        obs.missing.sub <- obs.missing[, rem.id]
        obs.missing.sub[which(T.on.balance > 0)] <- 7
        obs.missing.sub[which(T.on.balance <= 0)] <- 8
        obs.missing.sub[which(I == 0)] <- 3
        obs.missing.balance[, rem.id] <- obs.missing.sub
    }

    sample <- matrix(obs.missing %in% c(1L, 2L, 5L, 6L), nrow = TT, ncol = N,
                     dimnames = dimnames(obs.missing))

    # if cross-validation:

    ## covariates dropped before the fit (step 7b) get NA rows, so the beta
    ## outputs keep one row per requested covariate
    if (p < p.all) {
        out <- .fect_restore_dropped_covariates(out, keep = X.keep,
                                                p.all = p.all, se = se,
                                                binary = binary)
    }

    if (p.all > 0) {
        Xname.tmp <- Xname.all
        rownames(out$beta) <- Xname.tmp
        colnames(out$beta) <- c("Coef")
        if (binary == TRUE) {
            rownames(out$marginal) <- Xname.tmp
        }
        if (se == TRUE) {
            rownames(out$est.beta) <- Xname.tmp
            colnames(out$est.beta) <- c(
                "Coef",
                "S.E.",
                "CI.lower",
                "CI.upper",
                "p.value"
            )
            if (binary == TRUE) {
                rownames(out$est.marginal) <- Xname.tmp
            }
            if (placeboTest == TRUE) {
                colnames(out$est.placebo) <- c(
                    "Coef",
                    "S.E.",
                    "CI.lower",
                    "CI.upper",
                    "p.value",
                    "CI.lower(90%)",
                    "CI.upper(90%)"
                )
                rownames(out$est.placebo) <- c("Placebo effect")
            }
            if (carryoverTest == TRUE) {
                colnames(out$est.carryover) <- c(
                    "Coef",
                    "S.E.",
                    "CI.lower",
                    "CI.upper",
                    "p.value",
                    "CI.lower(90%)",
                    "CI.upper(90%)"
                )
                rownames(out$est.carryover) <- c("Carryover effect")
            }
        }
    }
    colnames(out$eff) <- iname
    rownames(out$eff) <- tname
    ## conformal intervals per treated unit and date: column positions to
    ## the unit and time labels
    if (!is.null(out$conformal$unit)) {
        cu <- out$conformal$unit
        cu$unit <- iname[cu$unit]
        cu$time <- tname[cu$time]
        out$conformal$unit <- cu
        if (!is.null(out$conformal$sigma.treated)) {
            sg0 <- out$conformal$sigma.treated
            sg0$treated <- iname[sg0$treated]
            sg0$time <- tname[sg0$time]
            out$conformal$sigma.treated <- sg0
        }
        if (!is.null(out$conformal$folds)) {
            cf.cell <- out$conformal$folds$cell
            cf.cell$unit <- iname[cf.cell$unit]
            cf.cell$time <- tname[cf.cell$time]
            out$conformal$folds$cell <- cf.cell
            out$conformal$folds$control <- iname[out$conformal$folds$control]
            colnames(out$conformal$folds$M0) <- out$conformal$folds$control
            colnames(out$conformal$folds$E) <- out$conformal$folds$control
        }
        if (!is.null(out$conformal$diag$unit)) {
            du <- out$conformal$diag$unit
            du$unit <- iname[du$unit]
            du$time <- tname[du$time]
            out$conformal$diag$unit <- du
        }
        if (!is.null(out$conformal$block$partition)) {
            bp <- out$conformal$block$partition
            bp$unit <- iname[bp$unit]
            bp$matched.to <- iname[bp$matched.to]
            out$conformal$block$partition <- bp
        }
        if (!is.null(out$conformal$relabel$units)) {
            ru <- out$conformal$relabel$units
            out$conformal$relabel$units <- matrix(iname[ru], nrow = nrow(ru))
        }
    }
    ## implied weights: rows = control units, columns = treated units
    if (is.matrix(out$wgt.implied) &&
        nrow(out$wgt.implied) == length(out$co) &&
        ncol(out$wgt.implied) == length(out$tr)) {
        dimnames(out$wgt.implied) <- list(as.character(iname[out$co]),
                                          as.character(iname[out$tr]))
    }
    out$eff.calendar <- cbind(
        matrix(out$eff.calendar, ncol = 1),
        out$N.calendar
    )
    out$eff.calendar.fit <- cbind(
        matrix(out$eff.calendar.fit, ncol = 1),
        out$N.calendar
    )
    rownames(out$eff.calendar) <- tname
    rownames(out$eff.calendar.fit) <- tname
    colnames(out$eff.calendar) <- c("ATT-calendar", "count")
    colnames(out$eff.calendar.fit) <- c("ATT-calendar Fitted", "count")

    if (se == TRUE) {
        rownames(out$est.eff.calendar) <- tname
        rownames(out$est.eff.calendar.fit) <- tname
    }

    ## cohort effect
    if (!is.null(group)) {
        out$group <- rawgroup
        # out$G <- group
        # out$group2 <- rawgroup2
        if (!is.null(out$group.att)) {
            names(out$group.att) <- names(g.level)
        }
        if (se == 1) {
            rownames(out$est.group.att) <- names(g.level)
        }
        out$g.level <- g.level
        out$group.time.varying <- group.time.varying
        if (group.time.varying) {
            ## cohort-specific dynamic effects are only defined for a
            ## time-invariant group indicator; keep the cohort ATT only.
            out$group.output <- NULL
            out$est.group.output <- NULL
            pre.est.group.output <- NULL
        }
    }

    if (is.null(tost.threshold) && !binary) {
        tost.threshold <- 0.36 * sqrt(out$sigma2.fect)
    }

    ## the covariate array the estimator stores (the fit's second `X`) on
    ## the covariates' own scale: with normalize = TRUE they were divided by
    ## sd(Y) for fitting (before 2.4.7 it stayed divided)
    if (!is.null(norm.para) && is.numeric(out[["X", exact = TRUE]])) {
        out[["X"]] <- .fect_given_values(
            out[["X"]], lapply(Xname, function(v) data.old[[v]]), norm.para[1])
    }

    output <- c(
        list(
            ## on the outcome's scale: with normalize = TRUE, Y was divided
            ## by sd(Y) for fitting (before 2.4.7 Y.dat stayed divided)
            Y.dat = if (is.null(norm.para)) Y else Y * norm.para[1],
            D.dat = D,
            I.dat = I,
            Y = Yname,
            D = Dname,
            X = Xname.all, # requested covariates (dropped ones have NA beta)
            W = Wname,
            W.est.col = if (use.W.in.fit) Wname else NULL,
            W.agg.col = if (use.W.in.agg) Wname else NULL,
            W.in.fit = use.W.in.fit,
            W.in.agg = use.W.in.agg,
            T.on = T.on,
            G = G.old,
            balance.period = balance.period,
            hasRevs = hasRevs,
            T.off = T.off,
            T.on.balance = T.on.balance,
            index = index,
            id = iname,
            rawtime = tname,
            binary = binary,
            loo = loo,
            proportion = proportion,
            pre.periods = pre.periods,
            tost.threshold = tost.threshold,
            placeboTest = placeboTest,
            placebo.period = placebo.period,
            carryoverTest = carryoverTest,
            carryover.period = carryover.period,
            ## Stored on the fit object so plot logic does not need to
            ## re-parse `x$call` --- robust under do.call(), positional
            ## args, and call-rewriting wrappers.
            carryover.rm = carryover.rm,
            ## Reserved slot for the post-hoc estimand API (v2.4.0+).
            ## NULL for plain imputation estimators (FE / IFE / MC / CFE /
            ## GSC); future doubly-robust estimators will populate this
            ## with the per-cell debias correction so that
            ## eff = (Y_obs - Y0_hat) + eff_debias is the cell-level
            ## score. See ref/po-estimands-contract.md Sec. 3.
            eff_debias = NULL,
            unit.type = unit.type,
            obs.missing = obs.missing,
            obs.missing.balance = obs.missing.balance,
            sample = sample,
            ## Original input panel (pre-drop), preserved so
            ## panelView::panelview(fit) can render the full set of
            ## units --- including those fect dropped (always-treated,
            ## insufficient pre-period, etc.) --- as "Not used" cells.
            data.long = .fect_data_long(data.old[, c(index, Yname, Dname), drop = FALSE],
                                        time, time.labels),
            time.component.from = time.component.from,
            em = em
        ),
        out
    )

    ## whenever units were removed (before 2.4.7: only when unit 1 was)
    if (length(rm.id) > 0) {
        output <- c(output, list(remove.id = remove.id))
        ## message("list of removed units:",remove.id)
        ## message("\n\n")
    }

    # if (se == TRUE) {
    #    suppressWarnings(test.out <- diagtest(output, pre.periods = pre.periods,
    #        f.threshold = f.threshold, tost.threshold = tost.threshold))
    #    output <- c(output, list(test.out = test.out))
    # }

    if (permute == TRUE) {
        output <- c(output, list(permute = permute.result))
    }

    if (placeboEquiv == TRUE) {
        output <- c(
            output,
            list(
                pre.est.att = pre.est.att,
                pre.att.bound = pre.att.bound,
                pre.att.boot = pre.att.boot,
                pre.est.group.output = pre.est.group.output
            )
        )
    }

    ## double leave-one-out (dloo): fill the SAME pre-treatment placebo slots as
    ## `loo`, but from the closed-form overlay on the assembled in-sample object
    ## (no refit). The overlay reads output$eff / D.dat / I.dat / time, which are
    ## the aligned slots at this point. Exact ONLY for additive two-way FE
    ## (method = "fe"); with latent factors / matrix completion the fixed effects
    ## do not cleanly cancel in the DiD, so we hard-stop (backstop to the
    ## argument-level check; also catches any r.cv > 0 path).
    ## the periods of the data, when the fit dropped some of them
    if (!is.null(period.pos)) {
        output$periods.all <- .time_label(time.all)
        ## by calendar time, the averages of the counterfactual plot are
        ## numbered by row, which is no longer the period
        if (identical(attr(output$Y.avg, "period_type"), "calendar_time") &&
            is.numeric(tname) && nrow(output$Y.avg) == length(tname)) {
            output$Y.avg$period <- tname
        }
    }

    if (isTRUE(dloo)) {
        dloo.ife.ok <- identical(output$method, "ife") &&
            !is.null(output$r.cv) && isTRUE(output$r.cv == 0)
        if (!is.null(output$method) && !output$method %in% c("fe") &&
            !dloo.ife.ok ||
            (!is.null(output$r.cv) && isTRUE(output$r.cv > 0))) {
            stop("\"dloo\" is only supported for additive two-way fixed-effects ",
                 "imputation (method = \"fe\"). It is not yet validated for ",
                 "latent-factor / matrix-completion models.", call. = FALSE)
        }
        ## With covariates and dloo.beta = "common" the overlay reads
        ## output$eff, which already nets out the fit's X beta. With "cohort"
        ## it re-estimates beta on each cohort's pre-treatment pool (R/dloo.R),
        ## so it needs the fitted Y and X; norm.para returns them to the units
        ## of output$eff.
        dloo.cov <- p > 0 && identical(dloo.beta, "cohort")
        dloo.out <- .dloo_fill(
            output,
            dloo.adjust    = dloo.adjust,
            alpha          = alpha,
            quantile.CI    = .quantile.CI.bool,
            vartype        = vartype,
            boot.pre       = output$dloo.pre.att.boot,
            boot.pre.group = output$dloo.pre.att.group.boot,
            Y              = if (dloo.cov) Y else NULL,
            X              = if (dloo.cov) X else NULL,
            scale          = if (is.null(norm.para)) 1 else norm.para[1],
            W              = W,
            W.in.fit       = use.W.in.fit,
            W.in.agg       = use.W.in.agg,
            period.pos     = period.pos
        )
        ## drop the raw per-replicate draws now that SEs are assembled
        output$dloo.pre.att.boot <- NULL
        output$dloo.pre.att.group.boot <- NULL
        output <- c(
            output,
            list(
                pre.est.att          = dloo.out$pre.est.att,
                pre.att.bound        = dloo.out$pre.att.bound,
                pre.att.boot         = dloo.out$pre.att.boot,
                pre.est.group.output = dloo.out$pre.est.group.output
            )
        )
        output$dloo         <- TRUE
        output$dloo.adjust <- isTRUE(dloo.adjust)
        output$dloo.beta   <- dloo.beta
    }

    # if (placeboEquiv || placeboTest || carryoverTest) {
    # classic equivalence test, placeboTest, and carryoverTest
    # this can also be used in placeboTest

    # classic equivalence test
    if (loo == TRUE) {
        output$loo <- FALSE
    }

    ## conformal fits have no bootstrap draws, so the bootstrap-based F and
    ## equivalence tests (diagtest) do not apply. A binary fit gets the F test
    ## and the placebo and carryover p-values; it has no equivalence margin.
    if (se == 1 && vartype != "conformal") {
        suppressWarnings(
            test.out <- diagtest(
                output,
                pre.periods = pre.periods,
                f.threshold = f.threshold,
                tost.threshold = if (binary) NULL else tost.threshold,
                N_bar = N_bar
            )
        )
        output <- c(output, list(test.out = test.out))
    }

    # loo equivalence test
    if (loo == TRUE) {
        output$loo <- TRUE
    }
    if (loo == TRUE && se == 1) {
        suppressWarnings(
            test.out <- diagtest(
                output,
                pre.periods = pre.periods,
                f.threshold = f.threshold,
                tost.threshold = if (binary) NULL else tost.threshold,
                N_bar = N_bar
            )
        )
        output <- c(output, list(loo.test.out = test.out))
    }

    ## double leave-one-out equivalence test. dloo populated the same
    ## pre.est.att / pre.att.boot slots as loo, so we reuse diagtest's loo path
    ## by toggling loo TRUE for this call (then restore FALSE: the user did not
    ## request the single-loo test).
    if (isTRUE(dloo) && se == 1) {
        output$loo <- TRUE
        suppressWarnings(
            test.out <- diagtest(
                output,
                pre.periods = pre.periods,
                f.threshold = f.threshold,
                tost.threshold = tost.threshold,
                N_bar = N_bar
            )
        )
        output$loo <- FALSE
        output <- c(output, list(dloo.test.out = test.out))
    }

    output <- c(output, list(call = match.call()))

    ## Every se = TRUE fit carries the resolved variance type (fect_boot puts
    ## it on its result). effect() and att.cumu() read this slot rather than
    ## x$call$vartype, which is NULL when vartype was not typed and a symbol
    ## when it was passed as a variable. se = FALSE fits keep it NULL.
    if (se == TRUE && is.null(output[["vartype"]])) {
        output$vartype <- vartype
    }
    ## The interval rule and level of the fit's intervals, so that plots
    ## forming intervals from the stored draws (the gap plot with `id`) use
    ## the same ones. "ci.alpha", not "alpha": some fits store the unit fixed
    ## effects as "alpha".
    if (se == TRUE) {
        output$ci.method <- ci.method
        output$ci.alpha <- alpha
    }

    ## The aggregation weights as a TT x N matrix on the fit's panel (like
    ## Y.dat), when W or W.agg weights the ATT aggregation. imputed_outcomes()
    ## reports them cell by cell. The estimators' own copy of the matrix is
    ## stored under "W", behind the column-name slot of the same name, and
    ## `fit$W.agg` used to partially match the column-name slot W.agg.col.
    if (!is.null(Wname) && isTRUE(use.W.in.agg)) {
        output$W.agg <- W
    }

    ## When W is supplied AND the aggregation surface should be weighted
    ## (W or W.agg supplied), route the W-weighted aggregations into the
    ## canonical slot names so fit$att, fit$time, fit$count, fit$att.avg,
    ## fit$att.off etc. agree with fit$est.att, fit$est.avg, plot(fit), and
    ## print(fit). When only W.est is supplied, the aggregation surface
    ## stays unweighted (canonical slots untouched). Either way, strip the
    ## redundant *.W slots from the user-facing fit object so there is only
    ## one canonical aggregation. (Inferential slots --- est.att, est.avg,
    ## est.att90, att.bound, att.boot, att.vcov, est.placebo, est.carryover,
    ## off variants --- are routed inside fect_boot() before reaching here.)
    if (!is.null(Wname) && isTRUE(use.W.in.agg)) {
        if (!is.null(output$att.on.W))      output$att        <- output$att.on.W
        if (!is.null(output$time.on.W))     output$time       <- output$time.on.W
        if (!is.null(output$count.on.W))    output$count      <- output$count.on.W
        if (!is.null(output$att.avg.W))     output$att.avg    <- output$att.avg.W
        if (!is.null(output$att.off.W))     output$att.off    <- output$att.off.W
        if (!is.null(output$time.off.W))    output$time.off   <- output$time.off.W
        if (!is.null(output$count.off.W))   output$count.off  <- output$count.off.W
        if (!is.null(output$att.placebo.W))   output$att.placebo   <- output$att.placebo.W
        if (!is.null(output$att.carryover.W)) output$att.carryover <- output$att.carryover.W
        if (!is.null(output$carry.att.W))     output$carry.att     <- output$carry.att.W
    }
    if (!is.null(Wname)) {
        output[c(
            "att.on.W", "time.on.W", "count.on.W", "att.avg.W",
            "att.on.sum.W", "W.on.sum",
            "att.off.W", "time.off.W", "count.off.W",
            "att.off.sum.W", "W.off.sum",
            "att.placebo.W", "att.carryover.W", "carry.att.W"
        )] <- NULL
    }

    ## v2.4.3+: convergence diagnostic. The EM check is
    ##   ||fit_new - fit_old||_F / ||fit_old||_F < tol
    ## When niter >= max.iteration, the EM was halted before satisfying
    ## the tol gate. The reported att.avg may not reflect a converged
    ## minimum; users should inspect (and ideally raise max.iteration)
    ## before publishing.
    if (!is.null(output$niter) && length(output$niter) == 1 &&
        is.finite(output$niter) && output$niter >= max.iteration) {
        warning(sprintf(
            paste(
                "EM did not converge within max.iteration = %d (final niter = %d).",
                "Estimates may be under-converged. Consider raising max.iteration",
                "and/or tightening tol. If att.avg shifts substantially under",
                "longer runs, the data may be poorly conditioned for this model",
                "specification (e.g. very small Ntr, near-collinear factors,",
                "or a misspecified rank).", sep = "\n  "),
            as.integer(max.iteration), as.integer(output$niter)
        ), call. = FALSE)
    }

    ## v2.4.8: how the IFE-EM main fit stopped, for print() and summary().
    ## The warning above covers fits that hit max.iteration; a fit can also
    ## meet tol while its estimate is still moving, so report the rounds
    ## and the final relative change for every EM fit.
    ## method = "fe" runs the same EM routine with r = 0.
    if (method %in% c("ife", "fe") && identical(time.component.from, "notyettreated") &&
        !is.null(output$niter) && length(output$niter) == 1 && is.finite(output$niter)) {
        rc <- if (is.numeric(output$rel.change) && length(output$rel.change) == 1) {
            as.numeric(output$rel.change)
        } else {
            NA_real_
        }
        ## the cap the EM loop applied: max.iteration for every loop (before
        ## 2.4.8 the loop for models with neither factors nor covariates,
        ## fe_ad_iter, stopped at 500 rounds whatever max.iteration was)
        cap <- if (is.numeric(output$iter.cap) && length(output$iter.cap) == 1) {
            as.integer(output$iter.cap)
        } else {
            as.integer(max.iteration)
        }
        output$convergence <- list(
            niter = as.integer(output$niter),
            rel.change = rc,
            tol = tol,
            max.iteration = as.integer(max.iteration),
            iter.cap = cap,
            converged = if (is.na(rc)) output$niter < cap else rc <= tol
        )
    }
    output$iter.cap <- NULL

    ## v2.4.8 (B1): breakdown check on the bootstrap draws of the average
    ## effect. The reported S.E. (est.avg) is the SD of these draws and is
    ## NOT changed here. A few wild draws can inflate the SD by orders of
    ## magnitude (in the parametric bootstrap: a nearly singular Step-1
    ## refit whose huge simulated error is reused by many replicates), so
    ## report a robust spread (IQR/1.349) and the count of extreme draws
    ## beside it, and warn when SD > 5 * IQR/1.349 (the breakdown rule of
    ## the gsynth-revisit reanalysis).
    output$boot.diag <- NULL
    if (isTRUE(se) && vartype %in% c("bootstrap", "parametric") &&
        is.numeric(output$att.avg.boot) && length(output$att.avg.boot) > 0) {
        output$boot.diag <- .fect_boot_diag(
            att.avg.boot = output$att.avg.boot,
            nboots = nboots,
            n.failed = output$n.boot.fail,
            sim = output$para.sim.check,
            para.error = output$para.error,
            niter = output$boot.niter,
            max.iteration = max.iteration
        )
        ## warn when the final draws or the first-step pool break down
        if (!identical(output$boot.diag$cause, "none")) {
            warning(.fect_boot_diag_message(output$boot.diag, output$r.cv,
                                            has.missing = any(I == 0)),
                    call. = FALSE)
        }
        ## K4: bootstrap refits that stopped at max.iteration
        if (isTRUE(output$boot.diag$n.cap > 0)) {
            warning(sprintf(
                paste("%d of %d bootstrap fits stopped at max.iteration = %d;",
                      "the standard error rests partly on fits that did not converge"),
                output$boot.diag$n.cap, output$boot.diag$n.used,
                as.integer(max.iteration)), call. = FALSE)
        }
    }
    output$boot.niter <- NULL
    output$n.boot.fail <- NULL
    ## An effect that rests on one untreated unit has no standard error: no draw
    ## and no refit shows that unit's error. The fits that hold out one
    ## pre-treatment period at a time (loo) can add such periods.
    lone.all <- list(
        output$lone.period, setdiff(output$lone.period.loo, output$lone.period),
        output$lone.link, setdiff(output$lone.link.loo, output$lone.link)
    )
    ## is there an effect of treatment that does not rest on one unit?
    others <- is.null(output$lone.cells) ||
        any(output$D.dat == 1 & !is.na(output$eff) & !output$lone.cells, na.rm = TRUE)
    for (k.lone in which(lengths(lone.all) > 0L)) {
        lone <- as.character(.time_label(time.uni[sort(lone.all[[k.lone]])]))
        message(
            if (k.lone %% 2L == 0L) "In the leave-one-period-out fits (loo), only one " else "Only one ",
            if (identical(time.component.from, "nevertreated") || method == "gsynth") "never-treated" else "untreated",
            if (vartype == "bootstrap" && !is.null(cl)) " cluster" else " unit",
            ## the third and fourth: others have an outcome there, but nowhere else
            if (k.lone > 2L) " connects " else " has an outcome in ",
            if (method == "cfe" && length(index) > 2L) "some group of units in ",
            if (length(lone) > 1L) "each of the periods " else "period ",
            paste(utils::head(lone, 10), collapse = ", "),
            if (length(lone) > 10L) ", ...",
            if (k.lone > 2L) " to the periods before treatment (no other has outcomes in both)",
            ". The error of an effect that rests on it cannot be measured, so ",
            "these effects, the averages that include them (often the overall ",
            "ATT) and the tests that use them have no standard error or ",
            "p-value. The estimates are still reported.",
            if (others) paste0(
                " Without ", if (length(lone) > 1L) "these periods" else "this period",
                " in the data, the other averages have one."
            ),
            if (method == "cfe" && length(index) > 2L && is.null(cl)) paste0(
                " If the groups are pairs or other matched sets of treated and ",
                "untreated units, use vartype = \"bootstrap\" with `cl` set to the ",
                "matched sets, which are then drawn as a whole."
            )
        )
    }
    if (length(output$dloo.lone) > 0L) {
        message(
            "In the leave-one-period-out tests (dloo), some treated units are ",
            "compared with only one ", if (vartype == "bootstrap" && !is.null(cl)) "cluster" else "unit",
            " at event time", if (length(output$dloo.lone) > 1L) "s", " ",
            paste(output$dloo.lone, collapse = ", "),
            ". That unit's error cannot be measured, so these tests have no ",
            "standard error or p-value. The estimates are still reported."
        )
    }
    ## An average over one treated unit (or cluster): no draw and no refit shows
    ## that unit's own error, so a bootstrap or jackknife interval is too short.
    ## Only a warning: the numbers stay as they are.
    if (isTRUE(as.logical(se)) && vartype %in% c("bootstrap", "jackknife") &&
        any(is.finite(c(output$est.avg[, "S.E."], output$est.att[, "S.E."])))) {
        treated.used <- which(colSums(output$D.dat == 1 & !is.na(output$eff), na.rm = TRUE) > 0)
        by.cluster <- vartype == "bootstrap" && !is.null(cl) && length(treated.used) > 1L
        n.treated <- if (by.cluster) {
            length(unique(apply(cl[, treated.used, drop = FALSE], 2, function(v) v[!is.na(v)][1])))
        } else {
            length(treated.used)
        }
        if (n.treated == 1L) {
            warning(.fect_one_treated_message(
                by.cluster = by.cluster, vartype = vartype, method = method_arg,
                n.never = sum(colSums(output$D.dat == 1, na.rm = TRUE) == 0),
                alpha = alpha, binary = isTRUE(as.logical(binary)), reversal = hasRevs == 1,
                conformal.runs = is.null(W) && is.null(W.est) && is.null(W.agg) &&
                    is.null(group) && is.null(balance.period) &&
                    !isTRUE(as.logical(placeboTest)) && !isTRUE(as.logical(carryoverTest)) &&
                    !isTRUE(as.logical(loo)) && !isTRUE(as.logical(permute)) &&
                    is.null(cfe) && is.null(group.fe) && length(index) <= 2L &&
                    identical(loading.bound, "none") &&
                    (method_arg != "fe" || (length(X) == 0L && !identical(as.numeric(force), 0)))
            ), call. = FALSE)
        }
    }
    output$dloo.lone <- NULL
    output$lone.period <- output$lone.period.loo <- NULL
    output$lone.link <- output$lone.link.loo <- NULL
    ## The never-treated estimators fit a treated unit's own effect and loadings
    ## on its outcomes before the first treatment.
    if (identical(time.component.from, "nevertreated") || method == "gsynth") {
        no.pre <- colSums(D == 1 & I == 1) > 0 &
            colSums(!is.na(output$eff) & D == 1) == 0
        if (any(no.pre)) {
            message(
                sum(no.pre), if (sum(no.pre) > 1L) " treated units have" else " treated unit has",
                " no outcome before the first treatment that the model can use. ",
                "With never-treated units as the comparison group, the effects ",
                "of such a unit cannot be estimated. The averages leave ",
                if (sum(no.pre) > 1L) "them" else "it", " out."
            )
        }
    }
    output$para.sim.check <- NULL

    ## Surface the user's group.fe input on the fit object so print/summary
    ## can show the absorbed FE composition (per D8 in design memo). Also
    ## store the user-facing cl column name (cl gets reshaped to a matrix
    ## internally for the bootstrap; we want the original label here).
    output$group.fe <- group.fe
    output$cl.label <- cl.label

    class(output) <- "fect"
    return(output)
} ## Program fect ends

## The warning for an average over one treated unit or cluster. It names an
## interval that includes the unit's own error and runs for the same data.
.fect_one_treated_message <- function(by.cluster, vartype, method, n.never, alpha,
                                      binary, reversal, conformal.runs) {
    ## conformal intervals are finite only with enough never-treated units
    enough <- ceiling((1 - alpha) * (n.never + 1)) <= n.never
    how <- if (binary) {
        "fect has no such interval for a probit fit, so report the estimate without one."
    } else if (reversal) {
        paste0("fect has no such interval when the treatment switches off, so ",
               "report the estimate without one.")
    } else if (n.never < 2L) {
        paste0("fect has no such interval without never-treated units, so ",
               "report the estimate without one.")
    } else if (enough && conformal.runs && method %in% c("fe", "ife", "gsynth", "mc")) {
        "For an interval that includes this error, use vartype = \"conformal\"."
    } else {
        paste0("For an interval that includes this error, use method = \"gsynth\" ",
               "with vartype = \"parametric\".")
    }
    paste0(
        "Only one treated ", if (by.cluster) "cluster" else "unit", " has estimated effects. ",
        "The ", if (vartype == "jackknife") "jackknife" else "bootstrap",
        " cannot show the error of this ", if (by.cluster) "cluster's" else "unit's",
        " own outcomes, so the standard errors are too small and the intervals too short. ", how
    )
}

## Internal: say which observations have no counterfactual and are left out like
## missing outcomes. `why` (TT x N) gives the reason (.fect_no_support()).
.no_support_message <- function(why, D, periods, never.treated, groups, start = "") {
    for (k in 1:2) {
        cells <- why == k
        n <- sum(cells)
        if (n == 0L) next
        at <- which(rowSums(cells) > 0)
        n.tr <- sum(cells & !is.na(D) & D == 1)
        what <- paste0(
            if (never.treated) "never-treated" else "untreated", " unit",
            if (groups) " of the same group (level of an extra fixed effect or of the moderator)"
        )
        message(
            "\n", start, n, " observation", if (n > 1) "s have" else " has",
            " no counterfactual", if (n.tr > 0) paste0(" (", n.tr, " of them treated)"),
            ", in period", if (length(at) > 1) "s", " ",
            paste(utils::head(periods[at], 10), collapse = ", "),
            if (length(at) > 10) paste(" and", length(at) - 10, "more"),
            ": no ", what, " has an outcome ",
            if (k == 1L) "there. " else {
                paste0("both there and in the periods in which ",
                       if (n > 1) "these units are" else "this unit is",
                       " untreated, so the change between them is not known. ")
            },
            if (n > 1) "They are" else "It is",
            " left out, as if the outcome were missing.\n"
        )
    }
}
