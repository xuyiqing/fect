###############################################################################
## Post-hoc estimands API
##
## Public surface (v2.4.0):
##   imputed_outcomes(fit, cells, replicates, direction)
##   estimand(fit, type, by, cells, weights, direction, vartype, ...)
##
## This file owns the slot contract documented in
##   statsclaw-workspace/fect/ref/po-estimands-contract.md
## See section 3 (Slot contract on the fit object) for the invariants enforced by
## .validate_po_contract().
###############################################################################


## ---------------------------------------------------------------------------
## Soft-deprecation helper for v2.4.0
## ---------------------------------------------------------------------------

## Internal: emit a one-time-per-session message that the named function
## is soft-deprecated, pointing users at the unified estimand() API.
## Suppressed during internal calls from estimand() itself.
.fect_deprecation_message_once <- function(fn) {
    if (isTRUE(getOption("fect.suppress_estimand_deprecation", FALSE))) {
        return(invisible(NULL))
    }
    key <- paste0("fect.deprecated_warned_", fn)
    if (isTRUE(getOption(key, FALSE))) {
        return(invisible(NULL))
    }
    message(
        sprintf(
            "`%s()` is soft-deprecated as of fect 2.4.0; prefer the unified ",
            fn
        ),
        "`estimand(fit, \"att.cumu\", ...)` API for the same numerics. ",
        "See `?estimand` and the \"Alternative estimands\" vignette section. ",
        "This function will continue to work; removal not before v3.0.0."
    )
    do.call(options, setNames(list(TRUE), key))
    invisible(NULL)
}


## Internal: evaluate `expr` with the deprecation messages on effect()
## and att.cumu() temporarily suppressed. Used by .compute_att_cumu_*()
## so that calling estimand("att.cumu", ...) does not surface the
## deprecation message that fires only on user-facing calls.
.with_no_deprecation <- function(expr) {
    old <- getOption("fect.suppress_estimand_deprecation", FALSE)
    options(fect.suppress_estimand_deprecation = TRUE)
    on.exit(options(fect.suppress_estimand_deprecation = old), add = TRUE)
    force(expr)
}


## ---------------------------------------------------------------------------
## Slot contract
## ---------------------------------------------------------------------------

## Internal: validate that `fit` satisfies the slot contract.
## Called at the top of every public-API entry point. Raises an error
## that points at the contract on violation.
.validate_po_contract <- function(fit, require_replicates = FALSE) {
    if (!inherits(fit, "fect") && !is.list(fit)) {
        stop("`fit` must be a fect object (output of fect()).", call. = FALSE)
    }

    required <- c("Y.dat", "D.dat", "I.dat", "T.on",
                  "eff", "id", "rawtime")
    missing_slots <- setdiff(required, names(fit))
    if (length(missing_slots) > 0) {
        stop(
            "fit object missing required slots: ",
            paste(missing_slots, collapse = ", "),
            ". The new post-hoc estimand API requires fects produced by ",
            "v2.3.x or later. Refit with the current package version.",
            call. = FALSE
        )
    }

    if (!is.matrix(fit$Y.dat)) {
        stop("Slot contract: fit$Y.dat must be a matrix.", call. = FALSE)
    }
    TT <- nrow(fit$Y.dat)
    N  <- ncol(fit$Y.dat)

    for (slot in c("D.dat", "I.dat", "T.on", "eff")) {
        v <- fit[[slot]]
        if (!is.matrix(v) || !identical(dim(v), c(TT, N))) {
            stop(
                "Slot contract: fit$", slot,
                " must be a TT x N matrix matching fit$Y.dat (",
                TT, " x ", N, ").",
                call. = FALSE
            )
        }
    }

    if (length(fit$id) != N) {
        stop(
            "Slot contract: length(fit$id) (", length(fit$id),
            ") must equal ncol(fit$Y.dat) (", N, ").",
            call. = FALSE
        )
    }
    if (length(fit$rawtime) != TT) {
        stop(
            "Slot contract: length(fit$rawtime) (", length(fit$rawtime),
            ") must equal nrow(fit$Y.dat) (", TT, ").",
            call. = FALSE
        )
    }

    ## eff is the cell-level score per the contract:
    ##   eff[t, i] = Y_obs[t, i] - Y_hat[t, i]
    ## where Y_hat is the prediction from the control-fit. At treated
    ## cells this is the cell-level treatment effect estimate; at
    ## non-treated cells it is the model residual (typically small but
    ## not exactly zero). All ATT-style estimands aggregate eff over
    ## treated cells only.

    ## eff.boot shape depends on vartype.
    ##   bootstrap / wild / parametric: TT x N x B
    ##   jackknife:                     TT x (N-1) x N (fewer than N when
    ##                                  leave-one-out refits failed)
    ##     The third dimension is the dropped-unit index; the second is N-1
    ##     because each leave-one-out fit runs on a panel with one unit
    ##     removed. The post-hoc estimand API uses eff.boot only through the
    ##     dedicated .jackknife_tukey_se_*() helpers, never by treating its
    ##     second dimension as N.
    if (!is.null(fit$eff.boot)) {
        eb <- fit$eff.boot
        if (!is.array(eb) || length(dim(eb)) != 3) {
            stop(
                "Slot contract: fit$eff.boot must be a 3D array.",
                call. = FALSE
            )
        }
        is_jack <- isTRUE(fit$vartype == "jackknife")
        if (is_jack) {
            if (dim(eb)[1] != TT) {
                stop(
                    "Slot contract (jackknife): fit$eff.boot[1] = ",
                    dim(eb)[1], " must equal TT = ", TT, ".",
                    call. = FALSE
                )
            }
            ## one leave-one-out replicate per unit; fewer when refits
            ## failed and were dropped, and colnames.boot then says which
            ## units each kept replicate has
            if (dim(eb)[3] != N && is.null(.jack_left_out(fit))) {
                stop(
                    "Slot contract (jackknife): fit$eff.boot[3] = ",
                    dim(eb)[3], " must equal N = ", N,
                    " (one leave-one-out replicate per unit), or ",
                    "fit$colnames.boot must give each replicate's units. ",
                    "Refit with the current package version.",
                    call. = FALSE
                )
            }
            ## dim(eb)[2] == N-1 is the normal case; warn if unexpected.
            if (dim(eb)[2] != N - 1L) {
                warning(
                    "Slot contract (jackknife): fit$eff.boot[2] = ",
                    dim(eb)[2], "; expected N-1 = ", N - 1L,
                    ". Proceeding, but results may be incorrect.",
                    call. = FALSE
                )
            }
        } else {
            ## TT x W x B with W >= N: a cluster bootstrap draws a varying
            ## number of units per replicate, so the arrays are as wide as
            ## the widest replicate and narrower ones are padded with NA;
            ## colnames.boot[[b]] gives replicate b's real width.
            if (dim(eb)[1] != TT || dim(eb)[2] < N) {
                stop(
                    "Slot contract: fit$eff.boot first two dimensions (",
                    dim(eb)[1], " x ", dim(eb)[2],
                    ") must match TT x N (", TT, " x ", N, ").",
                    call. = FALSE
                )
            }
            if (dim(eb)[2] > N) {
                cbl <- fit$colnames.boot
                if (!is.list(cbl) || length(cbl) < dim(eb)[3] ||
                    any(lengths(cbl) > dim(eb)[2])) {
                    stop(
                        "Slot contract: fit$eff.boot is wider than N (",
                        dim(eb)[2], " > ", N, "), which is only valid for ",
                        "cluster-bootstrap replicates of varying width; ",
                        "fit$colnames.boot must then give each replicate's ",
                        "units.",
                        call. = FALSE
                    )
                }
            }
        }
    }

    ## eff_debias, if populated, matches eff shape.
    if (!is.null(fit$eff_debias)) {
        eb <- fit$eff_debias
        if (!is.matrix(eb) || !identical(dim(eb), c(TT, N))) {
            stop(
                "Slot contract: fit$eff_debias must be a TT x N matrix ",
                "(or NULL).",
                call. = FALSE
            )
        }
    }

    if (require_replicates && is.null(fit$eff.boot)) {
        stop(
            "No bootstrap/jackknife results available. ",
            "Choose keep.sims = TRUE in fect().",
            call. = FALSE
        )
    }

    invisible(TRUE)
}


## Internal: the unit that each jackknife replicate (slice of fit$eff.boot)
## leaves out, as a column of the panel. fect() drops replicates whose refit
## failed, so with fewer than N of them slice j need not be unit j;
## fit$colnames.boot has the units of each kept replicate. NULL when the
## units cannot be told.
.jack_left_out <- function(fit) {
    N <- ncol(fit$Y.dat)
    B <- dim(fit$eff.boot)[3]
    if (is.null(B)) return(NULL)
    if (B == N) return(seq_len(N))
    cb <- fit$colnames.boot
    if (!is.list(cb) || length(cb) != B) return(NULL)
    out <- lapply(cb, function(u) setdiff(seq_len(N), as.integer(u)))
    if (any(lengths(out) != 1L)) return(NULL)
    unlist(out)
}


## Internal: the effects of the cells `m` (a TT x N mask) in jackknife slice b,
## the refit without unit `u`; NULL when that refit lacks the effect of a cell
## that has one in the fit (the unit was the only untreated one in the cell's
## period). An average over the cells left would be over other cells than the
## estimate, so the refit then gives none: NA, as in the fit's own tables.
.jack_effects <- function(fit, m, b, u) {
    e <- matrix(fit$eff.boot[, , b], nrow = nrow(m))[m[, -u, drop = FALSE]]
    full <- fit$eff[, -u, drop = FALSE][m[, -u, drop = FALSE]]
    if (any(is.na(e) & !is.na(full))) NULL else e
}


## Internal: hard-error if ci.method is not "normal" for a jackknife fit.
## Jackknife produces an SE estimate via the Tukey pseudo-value formula,
## not a sampling distribution of θ̂. The accepted CI is Wald-style:
##   CI = θ̂ ± z_{1-α/2} · SE_jack
## (ci.method = "normal").
##
## Reflection-based methods (basic, percentile) require exchangeable draws
## from the sampling distribution — jackknife leave-one-out values are not
## exchangeable draws (Efron & Tibshirani 1993, §11; Davison & Hinkley
## 1997, §3.2.1). Bias-corrected methods (bc, bca) require a bootstrap
## distribution to compute z₀ — jackknife has no bootstrap distribution.
## Passing jackknife replicates to any of these methods would produce CIs
## with undefined (and likely poor) coverage. Hard-error forces the caller
## to be explicit about this statistical limitation.
## Internal: warn (not error) when a tail-quantile-based CI is requested on a
## bootstrap / parametric fit with fewer than 1000 replicates. The point
## estimate and SE are unaffected; only basic / percentile / bc / bca CIs read
## the empirical tail of the bootstrap distribution and need B large enough for
## the relevant order statistics to be stable. Efron 1987 §3 and DiCiccio &
## Efron 1996 §4 recommend B >= 1000 as the floor for bca; the same threshold
## suits basic / percentile (which read 5th / 195th order statistics at B=200
## vs 25th / 975th at B=1000). Warning rather than error so users can still
## explore on small B during iteration.
.check_tail_ci_replicates <- function(fit, ci.method, vartype) {
    if (vartype == "none") return(invisible(TRUE))
    if (!isTRUE(fit$vartype %in% c("bootstrap", "parametric"))) {
        return(invisible(TRUE))
    }
    if (!ci.method %in% c("basic", "percentile", "bc", "bca")) {
        return(invisible(TRUE))
    }
    if (is.null(fit$eff.boot)) return(invisible(TRUE))
    B <- dim(fit$eff.boot)[3]
    if (is.na(B) || B >= 1000) return(invisible(TRUE))
    if (!identical(Sys.getenv("TESTTHAT"), "true")) {
        warning(
            "estimand() with ci.method = \"", ci.method, "\" on a fit with ",
            "nboots = ", B, " (< 1000): tail-quantile-based CIs may have ",
            "erratic endpoints at this replicate count (Efron 1987 Section 3; ",
            "DiCiccio & Efron 1996 Section 4 recommend B >= 1000). The point ",
            "estimate and SE are unaffected. For publication-grade CIs, refit ",
            "with `fect(..., nboots = 1000)` and re-call estimand().",
            call. = FALSE
        )
    }
    invisible(TRUE)
}


.check_jackknife_ci_method <- function(ci.method) {
    if (ci.method != "normal") {
        stop(
            "ci.method = \"", ci.method, "\" is not supported for fits ",
            "produced with vartype = \"jackknife\".\n\n",
            "Jackknife inference produces a standard error (SE) estimate ",
            "via the Tukey pseudo-value formula, not a sampling distribution ",
            "of the estimator. The only statistically valid CI from jackknife ",
            "is the Wald-style interval: estimate +/- z * SE_jack ",
            "(ci.method = \"normal\").\n\n",
            "  Methods basic and percentile require exchangeable draws from ",
            "the sampling distribution of theta-hat. Jackknife leave-one-out ",
            "values are influence-function-flavored quantities, not ",
            "exchangeable draws (Efron & Tibshirani 1993, Chapter 11; ",
            "Davison & Hinkley 1997, Section 3.2.1).\n\n",
            "  Methods bc and bca require a bootstrap distribution to compute ",
            "the bias-correction z0 = Phi^-1(P(boot < estimate)). Jackknife ",
            "fits have no bootstrap distribution.\n\n",
            "Use ci.method = \"normal\" (the default for type = \"att\") or ",
            "refit with vartype = \"bootstrap\" to access all ci.methods.",
            call. = FALSE
        )
    }
    invisible(TRUE)
}


## ---------------------------------------------------------------------------
## Public: imputed_outcomes()
## ---------------------------------------------------------------------------

#' Imputed potential outcomes accessor
#'
#' Returns the cell-level imputed potential-outcome surface from a fect fit
#' as a long-form data frame. This is the rock-bottom accessor for any
#' post-hoc estimand: read off the columns and aggregate however you like.
#'
#' @param fit A fect object (output of \code{\link{fect}}).
#' @param cells Optional filter on which treated cells to return. Accepts
#'   \code{NULL} (default; all treated cells), a logical vector aligned
#'   with the unfiltered row order, or a one-sided rlang formula
#'   evaluated against the long-form data (e.g.,
#'   \code{~ event.time \%in\% 1:5 & !id \%in\% bad_ids}).
#' @param replicates Logical. \code{FALSE} (default) returns one row per
#'   treated cell with the point-estimate \code{Y0_hat}. \code{TRUE}
#'   returns the selected treated cells of every bootstrap or parametric
#'   replicate, with a \code{replicate} column; requires the fit to have
#'   been built with \code{keep.sims = TRUE}, and is not available for
#'   jackknife fits. Replicate \eqn{b} is a refit on a resampled panel
#'   whose units are \code{fit$colnames.boot[[b]]}, so its rows are the
#'   copies of the selected cells that it contains: under the case
#'   bootstrap a unit drawn twice appears twice and an undrawn unit not at
#'   all, so the number of rows varies by replicate; under the parametric
#'   bootstrap every treated cell appears once per replicate.
#' @param direction Either \code{"on"} (default; event time relative to
#'   treatment onset) or \code{"off"} (relative to treatment exit; only
#'   meaningful on reversal panels).
#'
#' @return A data frame with one row per treated cell, or, with
#'   \code{replicates = TRUE}, one row per copy of a treated cell in each
#'   replicate (rows in replicate order). Columns:
#'   \describe{
#'     \item{\code{id}}{unit identifier from \code{fit$id}.}
#'     \item{\code{time}}{calendar time from \code{fit$rawtime}.}
#'     \item{\code{event.time}}{event time at this cell (relative to onset
#'       or exit per \code{direction}).}
#'     \item{\code{cohort}}{first-treatment calendar time for the unit
#'       (\code{direction = "on"}) or first-exit calendar time
#'       (\code{direction = "off"}).}
#'     \item{\code{treated}}{logical; always \code{TRUE} in the returned
#'       rows (untreated cells are filtered out).}
#'     \item{\code{Y_obs}}{observed outcome at this cell; \code{NA} if the
#'       fit did not use the row, because its outcome or a covariate is missing.}
#'     \item{\code{Y0_hat}}{imputed counterfactual outcome
#'       (\code{Y_obs - eff}).}
#'     \item{\code{eff}}{cell-level score: contribution to the ATT
#'       estimator. For imputation estimators
#'       \code{eff = Y_obs - Y0_hat}; for doubly-robust estimators
#'       \code{eff = (Y_obs - Y0_hat) + eff_debias}.}
#'     \item{\code{eff_debias}}{debias correction; 0 for plain imputation
#'       estimators, populated for DR estimators.}
#'     \item{\code{W.agg}}{aggregation weight at this cell: the weight
#'       given by \code{W} or \code{W.agg} (stored on the fit as
#'       \code{fit$W.agg}); 1 if the fit was built without \code{W} or
#'       \code{W.agg}, or with \code{W.est} only.}
#'     \item{\code{replicate}}{(only when \code{replicates = TRUE}) the
#'       replicate number, 1 to the number of replicates kept. Within a
#'       replicate, \code{eff} and \code{Y0_hat} are that replicate's
#'       values, and \code{Y_obs} and \code{W.agg} those of the source cell.
#'       Averaging \code{eff} within a replicate (unweighted fit, no
#'       \code{cells} filter) gives that replicate's \code{att.avg.boot}
#'       draw.}
#'   }
#'
#' @section Memory cost:
#'   With \code{replicates = TRUE} the returned data frame has about
#'   \code{n_treated_cells * nboots} rows (exactly that many for the
#'   parametric bootstrap; under the case bootstrap the count varies by
#'   replicate). For typical panels this is manageable; for large panels
#'   (\eqn{TT \times N \ge 50{,}000} and \eqn{nboots \ge 500}) consider
#'   filtering via \code{cells} before expansion.
#'
#' @seealso \code{\link{estimand}} for the typed dispatcher built on top
#'   of this accessor; \code{\link{fect}} for the fitting interface.
#'
#' @examples
#' \dontrun{
#' library(fect)
#' fit <- fect(Y ~ D, data = simdata, index = c("id", "time"),
#'             method = "fe", force = "two-way",
#'             se = TRUE, nboots = 200, parallel = FALSE,
#'             keep.sims = TRUE)
#'
#' ## Point-estimate long form: one row per treated cell.
#' po <- imputed_outcomes(fit)
#' head(po)
#'
#' ## Filter to first 5 event times.
#' po5 <- imputed_outcomes(fit, cells = ~ event.time \%in\% 1:5)
#'
#' ## Bootstrap replicate expansion (requires keep.sims = TRUE): the rows of
#' ## replicate b are the copies of the treated cells that replicate b drew.
#' po_b <- imputed_outcomes(fit, replicates = TRUE)
#' head(table(po_b$replicate))    # rows per replicate vary
#'
#' ## Averaging eff within a replicate gives its overall ATT draw.
#' head(tapply(po_b$eff, po_b$replicate, mean))
#' head(c(fit$att.avg.boot))
#' }
#'
#' @export
imputed_outcomes <- function(fit,
                              cells = NULL,
                              replicates = FALSE,
                              direction = c("on", "off")) {

    direction <- match.arg(direction)
    .validate_po_contract(fit, require_replicates = replicates)

    Y      <- fit$Y.dat
    ## a missing outcome is stored as 0
    Y[!.po_has_outcome(fit)] <- NA
    D      <- fit$D.dat
    eff    <- fit$eff
    eff_db <- if (is.null(fit$eff_debias)) {
                  matrix(0, nrow = nrow(eff), ncol = ncol(eff))
              } else fit$eff_debias

    TT <- nrow(Y)
    N  <- ncol(Y)

    Tev <- if (direction == "on") fit$T.on else fit$T.off
    if (is.null(Tev)) {
        stop(
            "direction = \"off\" requested, but fit$T.off is NULL ",
            "(this fit has no treatment exit). Use direction = \"on\".",
            call. = FALSE
        )
    }

    ## Treated-cell mask: cells where D = 1 (direction = "on") or where the
    ## unit has been treated at least once and is now post-exit (direction
    ## = "off"). Use D.dat == 1 for "on"; T.off non-NA flags exit-relative
    ## cells for "off".
    if (direction == "on") {
        treated_mask <- !is.na(D) & D == 1
    } else {
        treated_mask <- !is.na(Tev)
    }

    ## Cell coordinates of treated cells.
    idx <- which(treated_mask, arr.ind = TRUE)
    if (nrow(idx) == 0) {
        stop("No treated cells found for direction = \"", direction, "\".",
             call. = FALSE)
    }
    t_idx <- idx[, "row"]
    i_idx <- idx[, "col"]

    ## Cohort: calendar time of first treatment ("on") or first exit
    ## ("off") for each unit. NA for units that are never treated /
    ## never exit.
    cohort_per_unit <- if (direction == "on") {
        cohorts <- .po_cohorts(fit)
        sapply(cohorts$start, function(s) {
            if (is.na(s)) NA_real_ else cohorts$labels[s]
        })
    } else if (!is.null(fit$periods.all)) {
        ## the exit may be in a period the fit dropped
        pos <- match(fit$rawtime, fit$periods.all)
        apply(Tev, 2, function(s) {
            k <- which(s >= 1)
            if (length(k) == 0) NA_real_ else fit$periods.all[pos[k[1]] - s[k[1]] + 1]
        })
    } else {
        apply(Tev == 1 & !is.na(Tev), 2, function(d) {
            pos <- which(d)
            if (length(pos) == 0) NA_real_ else fit$rawtime[min(pos)]
        })
    }

    ## Aggregation weight of each cell: the fit's W.agg matrix when W or
    ## W.agg weighted the ATT aggregation, else 1. Exact extraction:
    ## `fit$W.agg` partially matched the column-name slot W.agg.col (a
    ## string), which reported W.agg = NA for every cell of a weighted fit.
    W_mat <- .po_agg_weights(fit, TT, N)

    df_point <- data.frame(
        id          = fit$id[i_idx],
        time        = fit$rawtime[t_idx],
        event.time  = Tev[cbind(t_idx, i_idx)],
        cohort      = cohort_per_unit[i_idx],
        treated     = TRUE,
        Y_obs       = Y[cbind(t_idx, i_idx)],
        Y0_hat      = Y[cbind(t_idx, i_idx)] - eff[cbind(t_idx, i_idx)],
        eff         = eff[cbind(t_idx, i_idx)],
        eff_debias  = eff_db[cbind(t_idx, i_idx)],
        W.agg       = W_mat[cbind(t_idx, i_idx)],
        stringsAsFactors = FALSE
    )

    ## Apply cells filter (point-form data) before optional replicate
    ## expansion to keep memory footprint down.
    if (!is.null(cells)) {
        df_point <- .apply_cells_filter(df_point, cells)
    }

    if (!replicates) {
        rownames(df_point) <- NULL
        return(df_point)
    }

    ## Replicate expansion: one row per (cell, b) where b indexes
    ## bootstrap or jackknife replicate. Y_obs and W.agg are constant
    ## across replicates; Y0_hat and eff vary per replicate.

    ## Jackknife guard: eff.boot has shape TT x (N-1) x N for jackknife.
    ## The second dimension is N-1, not N, so indexing eff.boot[t, i, b]
    ## with the full panel's column index i (1..N) accesses incorrect slices
    ## for i > N-1 or returns out-of-bounds values. The replicate expansion
    ## cannot be aligned to the full panel's cell coordinates under jackknife.
    if (replicates && isTRUE(fit$vartype == "jackknife")) {
        stop(
            "imputed_outcomes(replicates = TRUE) is not supported for ",
            "fits with vartype = \"jackknife\". Jackknife replicates drop one ",
            "unit per fit, so each replicate has N-1 columns rather than N; ",
            "the per-cell replicates cannot be aligned to the full panel's cell ",
            "coordinates. Use replicates = FALSE for the point-estimate surface, ",
            "or refit with vartype = \"bootstrap\" to access the replicate ",
            "expansion.",
            call. = FALSE
        )
    }

    nboots <- dim(fit$eff.boot)[3]

    ## Re-derive cell coordinates against the (potentially-filtered)
    ## df_point: linear index of each selected cell in the TT x N panel.
    t_idx_f  <- match(df_point$time, fit$rawtime)
    i_idx_f  <- match(df_point$id,   fit$id)
    cell_lin <- (i_idx_f - 1L) * TT + t_idx_f
    sel <- matrix(FALSE, nrow = TT, ncol = N)
    sel[cell_lin] <- TRUE

    ## Replicate b is a refit on a resampled panel whose columns are the units
    ## fit$colnames.boot[[b]]. Its rows are the copies of the selected cells it
    ## contains: under the case bootstrap a unit drawn twice appears twice and
    ## an undrawn unit not at all, so the row count varies by replicate; under
    ## the parametric bootstrap every treated unit appears once per replicate.
    ## Rows are in replicate-major order.
    rcs <- lapply(seq_len(nboots), function(b) {
        .po_replicate_cells(fit, sel, b, lone = FALSE)
    })
    n_per <- vapply(rcs, function(rc) length(rc$eff), integer(1))
    src   <- match(unlist(lapply(rcs, function(rc) rc$orig)), cell_lin)

    df_rep <- df_point[src, , drop = FALSE]
    df_rep$replicate <- rep(seq_len(nboots), n_per)
    df_rep$eff    <- as.numeric(unlist(lapply(rcs, function(rc) rc$eff)))
    df_rep$Y0_hat <- df_rep$Y_obs - df_rep$eff

    rownames(df_rep) <- NULL
    df_rep
}


## ---------------------------------------------------------------------------
## Public: estimand()
## ---------------------------------------------------------------------------

#' Post-hoc estimand dispatcher
#'
#' Computes a post-hoc estimand from a \code{fect} fit, with bootstrap or
#' jackknife uncertainty. The \code{type} argument selects from a closed
#' enum of mathematically-defined estimands; the \code{by} argument
#' selects the grouping axis. The accessor \code{\link{imputed_outcomes}}
#' is the underlying long-form data source for any estimand the
#' dispatcher does not ship natively.
#'
#' @param fit A fect object (output of \code{\link{fect}}).
#' @param type Estimand type. One of:
#'   \describe{
#'     \item{\code{"att"}}{Per-cell mean treatment effect, aggregated
#'       per group (weighted by \code{fit$W.agg} for a weighted fit): \eqn{\mathrm{ATT}_g = \mathrm{mean}_{(t,i)\in g, D=1}(Y_{ti} - \widehat Y_{ti}(0))}.}
#'     \item{\code{"att.cumu"}}{Cumulative ATT through each event time,
#'       the running sum of the per-period ATTs.
#'       Replaces \code{\link{effect}} for the unified API.}
#'     \item{\code{"aptt"}}{Average proportional treatment effect on the
#'       treated (Chen & Roth 2024 QJE):
#'       \eqn{\mathrm{APTT}_g = \mathrm{mean}_g(Y - \widehat Y(0)) / \mathrm{mean}_g(\widehat Y(0))}
#'       (a ratio of weighted means for a weighted fit).
#'       Requires \code{keep.sims = TRUE} at fit time.}
#'     \item{\code{"log.att"}}{Mean log-scale treatment effect:
#'       \eqn{\mathrm{logATT}_g = \mathrm{mean}_g(\log Y - \log \widehat Y(0))}
#'       (a weighted mean for a weighted fit).
#'       Requires \code{keep.sims = TRUE}.}
#'   }
#'   SEs and CIs need the replicate draws saved with \code{keep.sims = TRUE},
#'   except for \code{"att"} with \code{by = "event.time"} and default
#'   arguments and \code{"att.cumu"} with \code{by = "overall"}, which use
#'   the pre-aggregated draws that every \code{se = TRUE} fit keeps.
#'   Without them, the other calls stop.
#' @param by Grouping axis. \code{"event.time"} (default; one row per
#'   event time) or \code{"overall"} (one row) for \code{"att"} and
#'   \code{"att.cumu"}; \code{"aptt"} and \code{"log.att"} take only
#'   \code{"event.time"}. \code{"att"} also takes \code{"calendar.time"}
#'   (one row per period) and \code{"cohort"} (one row per first treated
#'   period); see the section on these two tables. Any other value stops
#'   with a message that names the values that work.
#' @param test Selects which subset of cells to aggregate over (v2.4.3+).
#'   \code{"none"} (default) uses standard treated post-treatment
#'   cells. \code{"placebo"} restricts to pre-treatment cells in
#'   \code{fit$placebo.period} that were masked-and-imputed during the
#'   placebo fit; produces e.g.\ a per-event-time placebo APTT series
#'   for credibility checks. Requires \code{placeboTest = TRUE} at fit
#'   time; forces \code{direction = "on"}. \code{"carryover"} is the
#'   analogous extension on the reversal side; requires
#'   \code{carryoverTest = TRUE} + a panel with reversals; forces
#'   \code{direction = "off"}. Both incompatible with
#'   \code{type = "att.cumu"}.
#' @param cells Optional filter on which treated cells to include.
#'   Accepts \code{NULL} (default; all treated cells), a logical vector,
#'   or a one-sided formula. See \code{\link{imputed_outcomes}}. It is
#'   used by \code{type = "att"} with \code{by = "overall"},
#'   \code{"calendar.time"} or \code{"cohort"}; other calls stop when it
#'   is given. For \code{"att.cumu"}, which sums the
#'   per-period ATTs over a range of event times, choose the range with
#'   \code{window}.
#' @param weights Must be \code{NULL} (the default). \code{estimand()}
#'   aggregates with the fit's own weights: those given in \code{W} or
#'   \code{W.agg} at fit time (stored in \code{fit$W.agg}), in the estimate
#'   and in every replicate; a fit made without them, or with \code{W.est}
#'   only, gets equal weights. Other values stop. For other weights,
#'   aggregate the rows of \code{imputed_outcomes(fit)}, which reports each
#'   treated cell's effect (\code{eff}) and weight (\code{W.agg}).
#' @param window Optional event-time window \code{c(L, R)}; convenience
#'   sugar for \code{cells = ~ event.time >= L & event.time <= R}. It
#'   works with \code{by = "overall"} and, for \code{"att"},
#'   \code{"calendar.time"} and \code{"cohort"}; the event-time series stop
#'   when it is given. For \code{"att"} it keeps the treated cells in the
#'   window; for \code{"att.cumu"} it sets the range of event times whose
#'   per-period ATTs are summed, and the sum is \code{NA} when one of them
#'   has no estimate. \code{"aptt"} and \code{"log.att"} do not take it.
#' @param direction Either \code{"on"} (default) or \code{"off"}; see
#'   \code{\link{imputed_outcomes}}. For \code{type = "att"} with
#'   \code{test = "none"}, \code{"off"} needs \code{by = "overall"}:
#'   \code{estimand(fit, "att", "event.time")} returns \code{fit$est.att}
#'   as it is and stops. \code{"att.cumu"} takes only \code{"on"}.
#' @param vartype \code{"bootstrap"} (default), \code{"jackknife"},
#'   \code{"parametric"}, or \code{"none"}. Selects which variance method
#'   to source replicates from. The output \code{vartype} column reports
#'   the method actually used at fit time (read from \code{fit$vartype}),
#'   which may differ from this argument value if the fit was produced
#'   with a different setting --- the argument is informational and does
#'   not re-aggregate replicates.
#' @param conf.level Two-sided confidence level. Defaults to 0.95. Not
#'   used for \code{"att.cumu"}; the per-event-time ATT without a test
#'   accepts only 0.95.
#' @param ci.method One of \code{"basic"} (reflected),
#'   \code{"percentile"} (raw bootstrap quantiles), \code{"bc"}
#'   (bias-corrected percentile; Efron 1987 minus the acceleration),
#'   \code{"bca"} (bias-corrected accelerated), or \code{"normal"}
#'   (Wald: \eqn{\hat\theta \pm z \cdot SE}).
#'   Default is \code{NULL}, which triggers a per-type default:
#'   \code{"att"} -> \code{"normal"} (matches what \code{fit$est.att}
#'   already uses), \code{"aptt"} -> \code{"bca"} and \code{"log.att"} ->
#'   \code{"bca"} (ratio / log estimators benefit from bias correction
#'   when the bootstrap distribution is skewed). For a jackknife fit the
#'   default is \code{"normal"} for every type, the only method jackknife
#'   fits support. Pass an explicit value to override. For
#'   \code{"att.cumu"} the interval comes from
#'   \code{\link{att.cumu}} (\code{by = "overall"}) or \code{\link{effect}}
#'   (\code{by = "event.time"}), whatever \code{ci.method} is: bootstrap
#'   percentiles for bootstrap fits, and for parametric and jackknife fits
#'   the estimate plus or minus the normal critical value times the SE (the
#'   jackknife SE for jackknife fits). For bootstrap and parametric fits
#'   \code{NULL} still resolves to \code{"basic"} there, so
#'   \code{estimand()} warns about tail quantiles when \code{nboots} is
#'   below 1000. For \code{"att"} with
#'   \code{by = "event.time"} and no test, only the default is available
#'   (it returns \code{fit$est.att}); other values stop, so use
#'   \code{by = "overall"}.
#' @param onset Which treated cells the ATT averages, for \code{type = "att"} with
#'   \code{by = "overall"}, \code{"calendar.time"} or \code{"cohort"}.
#'   \code{"observed"} (the default) takes the cells of treatment spells whose
#'   start is in the data. A unit that is already treated when first observed and
#'   leaves treatment later has cells without an event time; they are left out,
#'   with a message that counts them. \code{"any"} includes them, as
#'   \code{fit$att.avg} and \code{fit$est.avg} do. All the untreated periods of
#'   such a unit up to its next spell come after treatment, so its effects rest on
#'   the assumption of no carryover. \code{"any"} stops with
#'   \code{by = "event.time"}, \code{window}, a \code{test},
#'   \code{direction = "off"} and the other types, which need event times.
#'
#' @return A data frame with columns \code{<by_key>}, \code{estimate},
#'   \code{se}, \code{ci.lo}, \code{ci.hi}, \code{n_cells}, and
#'   \code{vartype}. Always tidy regardless of \code{type} or \code{by}.
#'   \code{n_cells} counts the cells with an outcome that the fit used.
#'   With \code{by = "calendar.time"} or \code{"cohort"} three columns
#'   follow: \code{n_est} (cells with an estimate), \code{weight} (their
#'   total weight; equal to \code{n_est} for a fit without weights) and
#'   \code{n_draws} (bootstrap or jackknife draws that contain the row;
#'   \code{NA} with \code{vartype = "none"}).
#'
#' @section ATT by calendar time and by cohort:
#'   The rows split the treated cells that \code{by = "overall"} averages,
#'   with the same weights, so the average of the rows' estimates weighted
#'   by \code{weight} is the overall ATT. A cohort is a unit's first
#'   treated period in the panel, whatever \code{cells} or \code{window}
#'   keep; units that are never treated form no row. All rows come from one
#'   fit with one set of period effects, so reading a row as the effect in
#'   that period or cohort assumes shared trends: without treatment, every
#'   cohort would have followed the same trend. For a fit without weights in which every treated cell has an
#'   event time, the calendar rows equal \code{fit$est.eff.calendar}, and
#'   the cohort rows equal \code{fit$est.group.att} of a fit whose
#'   \code{group} is the first treated period.
#'
#'   A small cohort is missing from many bootstrap draws. Its standard
#'   error uses the draws that contain it (\code{n_draws}), and a row found
#'   in fewer than half of the draws has no interval. The bootstrap and the
#'   jackknife keep each unit's own outcomes fixed, so for a row that rests
#'   on one or two units the interval is usually too narrow. A cohort of one unit is
#'   in about 63\% of the bootstrap draws, a cohort of two in about 86\%.
#'
#'   Treated cells without an event time (a unit treated from its first
#'   period, until it leaves treatment) are in these tables only with
#'   \code{onset = "any"}, as for \code{by = "overall"};
#'   \code{fit$est.eff.calendar} includes them. In the cohort table they join
#'   the row of the unit's first treated period, which then means treated in
#'   that period or earlier.
#'   The tables do not take \code{direction = "off"}, a \code{test}, a fit
#'   made with \code{balance.period} or a conformal fit.
#'
#' @section When the APTT has no interval:
#'   The APTT divides the average effect by the average untreated outcome.
#'   When that average may be zero, the ratio can be anything, and its standard
#'   error and interval mean little. \code{estimand(fit, "aptt")} therefore
#'   stops when, at some event time, the average untreated outcome is less than
#'   5 of its own standard errors away from zero. The standard error comes from
#'   the same bootstrap, parametric or jackknife replicates. The message names
#'   the event times with their averages. The call stops for the whole table,
#'   also when the other event times are fine. \code{vartype = "none"} still
#'   returns the point estimates, and \code{estimand(fit, "att", "event.time")}
#'   has no denominator.
#'
#'   The cutoff was chosen in simulations by a rule set in advance. With an
#'   average two standard errors from zero, the standard error of the APTT was
#'   typically eight times the one implied by the middle half of the draws; with
#'   an average five standard errors away, 1.1 times. The cutoff is strict: in
#'   those simulations about four in ten of the event times whose standard error
#'   was sound also fell below it. It does not check anything else, such as the number of treated units.
#'
#' @section Numerical equality with existing slots:
#'   \code{estimand(fit, "att", "event.time")} returns
#'   \code{estimate}, \code{se}, \code{ci.lo}, \code{ci.hi}
#'   byte-identical to columns \code{ATT}, \code{S.E.}, \code{CI.lower},
#'   \code{CI.upper} of \code{fit$est.att}, when default arguments are
#'   used. This invariant is asserted by package tests.
#'   \code{estimand(fit, "att", "overall")} returns \code{fit$att.avg} as
#'   its \code{estimate}, and its \code{se} equals the SE in
#'   \code{fit$est.avg}, for bootstrap, parametric and jackknife fits,
#'   weighted or not, whatever the order of the treated units in the panel:
#'   every replicate is read through its own units
#'   (\code{fit$colnames.boot}). The exception is a panel with treated cells
#'   that have no event time (units treated from the first period on that
#'   leave treatment later): \code{fit$att.avg} and \code{fit$est.avg}
#'   average those cells too, and \code{estimand()} does so with
#'   \code{onset = "any"}.
#'
#' @seealso \code{\link{imputed_outcomes}} for the underlying long-form
#'   accessor; \code{\link{fect}} for the fitting interface.
#'
#' @examples
#' \dontrun{
#' library(fect)
#' fit <- fect(Y ~ D, data = simdata, index = c("id", "time"),
#'             method = "fe", force = "two-way",
#'             se = TRUE, nboots = 200, parallel = FALSE)
#'
#' ## Default: per-event-time ATT (matches fit$est.att numerically).
#' est <- estimand(fit, "att", "event.time")
#' head(est)
#' }
#'
#' @export
estimand <- function(fit,
                     type   = c("att", "att.cumu", "aptt", "log.att"),
                     by     = c("event.time", "cohort", "calendar.time",
                                "overall"),
                     test        = c("none", "placebo", "carryover"),
                     cells       = NULL,
                     weights     = NULL,
                     window      = NULL,
                     direction   = c("on", "off"),
                     vartype     = c("bootstrap", "jackknife", "parametric", "none"),
                     conf.level  = 0.95,
                     ci.method   = NULL,
                     onset       = c("observed", "any")) {

    type      <- match.arg(type)
    test      <- match.arg(test)
    onset     <- match.arg(onset)
    vartype   <- match.arg(vartype)
    if (type == "att" && is.character(by) && length(by) == 1L &&
        by %in% c("cohort", "calendar.time")) {
        .estimand_axis_check(fit, by, test, match.arg(direction))
    }
    if (vartype != "none") .fect_stop_if_conformal(fit, "estimand()")

    ## test = "placebo" / "carryover": auto-set direction to the semantic
    ## default. Users should not need to remember the pairing.
    if (test == "placebo") {
        direction <- "on"
    } else if (test == "carryover") {
        direction <- "off"
    } else {
        direction <- match.arg(direction)
    }

    ## Cumulative semantics are undefined for placebo / carryover cells.
    if (test != "none" && type == "att.cumu") {
        stop("estimand(type = \"att.cumu\") is incompatible with ",
             "test = \"", test, "\". Cumulative effects are defined ",
             "relative to treatment onset; placebo and carryover cells ",
             "do not have a meaningful cumulative anchor.",
             call. = FALSE)
    }

    ## ci.method = NULL triggers per-type defaults (v2.4.2+).
    ## See statsclaw-workspace/fect/ref/v242-vartype-cimethod-design.md.
    ## A jackknife fit supports only "normal" (see
    ## .check_jackknife_ci_method()), so that is its default for every type
    ## (before 2.4.7 the per-type default stopped for "att.cumu", "aptt" and
    ## "log.att" on jackknife fits).
    if (is.null(ci.method)) {
        ci.method <- if (is.list(fit) && isTRUE(fit$vartype == "jackknife")) {
            "normal"
        } else switch(type,
            "att"      = "normal",      ## matches what fit$est.att uses (Wald: theta +- z*SE)
            "att.cumu" = "basic",       ## reflected pivot CI (Davison-Hinkley 1997 §5.2.1; boot::boot.ci(type = "basic"))
            "aptt"     = "bca",         ## ratio: bootstrap-bias + skew -> BCa (Efron 1987)
            "log.att"  = "bca"          ## log: same rationale
        )
    }
    ci.method <- match.arg(ci.method,
                           c("basic", "percentile", "bc", "bca", "normal"))

    by_canon <- c("event.time", "cohort", "calendar.time", "overall")
    if (length(by) > 1L) {
        by <- match.arg(by, by_canon)
    } else {
        if (!is.character(by) || length(by) != 1L) {
            stop("`by` must be a single string.", call. = FALSE)
        }
        if (!(by %in% by_canon)) {
            ## Future: resolve as user column on fit's panel data.
            .estimand_by_stop(type, by)
        }
    }

    if (onset == "any") {
        .estimand_onset_check(type, by, test, direction, window)
    }

    if (!is.null(window)) {
        if (!is.null(cells)) {
            stop("Pass either `cells` or `window`, not both. ",
                 "`window = c(L, R)` is sugar for ",
                 "`cells = ~ event.time >= L & event.time <= R`.",
                 call. = FALSE)
        }
        if (!is.numeric(window) || length(window) != 2L) {
            stop("`window` must be a numeric vector of length 2: c(L, R).",
                 call. = FALSE)
        }
        L <- window[1]; R <- window[2]
        cells <- stats::as.formula(
            sprintf("~ event.time >= %s & event.time <= %s", L, R)
        )
    }

    .validate_po_contract(fit)

    ## Aggregation weights: the fit's own (fit$W.agg for a fit made with W or
    ## W.agg; equal weights otherwise). Other weights are not accepted.
    if (!is.null(weights)) {
        stop("`weights` must be NULL. estimand() aggregates with the fit's ",
             "own weights: those given in `W` or `W.agg` (stored in ",
             "fit$W.agg), or equal weights for a fit made without them. ",
             "For other weights, aggregate the rows of imputed_outcomes(fit), ",
             "which reports each treated cell's effect (eff) and weight ",
             "(W.agg).", call. = FALSE)
    }

    ## Jackknife ci.method guard: only "normal" is statistically valid.
    ## See .check_jackknife_ci_method() for the full rationale.
    ## Placed after .validate_po_contract() so fit is known to be a list.
    if (isTRUE(fit$vartype == "jackknife") && vartype != "none") {
        .check_jackknife_ci_method(ci.method)
    }

    ## Tail-CI under-replication warning: bc / bca / percentile / basic CIs
    ## need B >= 1000 for stable tail quantiles. Warning, not error, so users
    ## can still explore on small B during iteration.
    .check_tail_ci_replicates(fit, ci.method, vartype)

    result <- if (type == "att") {
        .estimand_att(fit, by, cells, weights, direction,
                      vartype, conf.level, ci.method, test, onset)
    } else if (type == "att.cumu") {
        .estimand_att_cumu(fit, by, cells, weights, direction,
                           vartype, conf.level, ci.method, window)
    } else if (type == "aptt") {
        .estimand_aptt(fit, by, cells, weights, direction,
                       vartype, conf.level, ci.method, test)
    } else if (type == "log.att") {
        .estimand_log_att(fit, by, cells, weights, direction,
                          vartype, conf.level, ci.method, test)
    } else {
        stop("type = \"", type, "\" is part of the v2.4.0 API surface but ",
             "is not yet implemented at this commit. Stay tuned.",
             call. = FALSE)
    }

    ## Attach a hidden attribute so esplot() can recognize placebo/carryover
    ## frames and adapt its visual defaults (e.g., uniform color across all
    ## event-times since there's no pre-vs-post contrast in those modes).
    if (!is.null(test) && test != "none") {
        attr(result, "fect_test") <- test
    }
    result
}


## Internal: the `by` values estimand() computes in this release, per type,
## and the stop for any other value (a column name; "cohort" and
## "calendar.time" for every type but "att"; "overall" for "aptt" and
## "log.att").
.estimand_by_stop <- function(type, by) {
    ok <- switch(type,
        "att"      = c("event.time", "calendar.time", "cohort", "overall"),
        "att.cumu" = c("event.time", "overall"),
        "event.time"
    )
    stop("estimand(type = \"", type, "\") with by = \"", by, "\" is not ",
         "available in this release. Use by = ",
         paste0("\"", ok, "\"", collapse = " or "), ".", call. = FALSE)
}


## Internal: what the calendar-time and cohort tables do not take. The rows
## split the cells of the overall ATT; a held-out window (test), the cells
## after exit, the balanced sample and the conformal intervals each rest on
## other cells or on draws the fit does not have.
.estimand_axis_check <- function(fit, by, test, direction) {
    what <- if (test != "none") {
        paste0("test = \"", test, "\"")
    } else if (direction != "on") {
        "direction = \"off\""
    } else if (is.list(fit) && !is.null(fit[["balance.att"]])) {
        "a fit made with balance.period"
    } else if (is.list(fit) && identical(fit[["vartype"]], "conformal")) {
        "a conformal fit (vartype = \"conformal\")"
    }
    if (!is.null(what)) {
        stop("estimand(type = \"att\", by = \"", by, "\") does not take ",
             what, ": its rows split the treated cells of the overall ATT.",
             call. = FALSE)
    }
    invisible(NULL)
}


## Internal: what onset = "any" does not take. The cells it adds, those of
## units already treated when first observed, have no event time.
.estimand_onset_check <- function(type, by, test, direction, window) {
    what <- if (type != "att") {
        paste0("type = \"", type, "\"")
    } else if (by == "event.time") {
        "by = \"event.time\""
    } else if (test != "none") {
        paste0("test = \"", test, "\"")
    } else if (direction != "on") {
        "direction = \"off\""
    } else if (!is.null(window)) {
        "`window`"
    }
    if (!is.null(what)) {
        stop("onset = \"any\" does not work with ", what, ": the cells it adds ",
             "have no event time. Use it with type = \"att\" and by = ",
             "\"overall\", \"calendar.time\" or \"cohort\".", call. = FALSE)
    }
    invisible(NULL)
}


## Internal: the treated cells the ATT may average, before any filter. With
## onset = "observed", those with an event time; with "any", all of them.
## Under "observed", say how many cells that `cells` would keep are left out.
.estimand_att_mask <- function(fit, cells, direction, onset) {
    treated <- !is.na(fit$D.dat) & fit$D.dat == 1
    if (onset == "any") return(treated)
    if (direction == "on") {
        out <- treated & is.na(fit$T.on) & .po_has_outcome(fit)
        if (any(out)) out <- .po_filter_mask(fit, out, cells, direction)
        if (any(out)) {
            n <- c(sum(out), sum(colSums(out) > 0))
            message(n[1], " treated cell", if (n[1] > 1) "s", " of ", n[2],
                    " unit", if (n[2] > 1) "s", " already treated when first ",
                    "observed ", if (n[1] > 1) "are" else "is",
                    " left out. Set onset = \"any\" to include ",
                    if (n[1] > 1) "them." else "it.")
        }
    }
    .test_cell_mask(fit, "none", direction)$mask
}


## Internal: type = "att" dispatcher.
.estimand_att <- function(fit, by, cells, weights, direction,
                          vartype, conf.level, ci.method, test = "none",
                          onset = "observed") {

    ## Fast path: by = "event.time" + default args + direction = "on".
    ## Reads directly from fit$est.att for byte-equality with the existing
    ## fect output surface. Triggered when:
    ##   - by = "event.time"
    ##   - cells = NULL (no filter)
    ##   - weights = NULL (use fit's W.agg if any)
    ##   - direction = "on"
    ##   - conf.level = 0.95 (fit$est.att uses 95% by default)
    ##   - ci.method = "normal" (fit$est.att uses Wald: theta +- z*SE)
    ##                          --- this is the v2.4.2 default for type="att"
    is_fast_path <- by == "event.time" &&
                    is.null(cells) &&
                    is.null(weights) &&
                    direction == "on" &&
                    abs(conf.level - 0.95) < 1e-12 &&
                    ci.method == "normal" &&
                    test == "none"

    if (is_fast_path) {
        return(.estimand_att_fast_event_time(fit))
    }

    if (by == "event.time" && test != "none") {
        return(.estimand_att_event_time(fit, cells, weights, direction,
                                        vartype, conf.level, ci.method,
                                        test))
    }

    if (by == "overall") {
        return(.estimand_att_overall(fit, cells, weights, direction,
                                     vartype, conf.level, ci.method,
                                     test, onset))
    }

    if (by %in% c("calendar.time", "cohort")) {
        return(.estimand_att_rows(fit, by, cells, direction, vartype,
                                  conf.level, ci.method, onset))
    }

    if (by == "event.time") {
        ## not the fast path: name the argument(s) that ruled it out
        given <- c(
            if (!is.null(cells)) "`cells` or `window`",
            if (direction != "on") "direction = \"off\"",
            if (abs(conf.level - 0.95) >= 1e-12) "a conf.level other than 0.95",
            if (ci.method != "normal") paste0("ci.method = \"", ci.method, "\"")
        )
        stop("estimand(type = \"att\", by = \"event.time\") returns ",
             "fit$est.att as it is, so it does not take ",
             paste(given, collapse = ", "), ". For the ATT over chosen ",
             "cells, use by = \"overall\" with `cells` or `window`.",
             call. = FALSE)
    }
    .estimand_by_stop("att", by)
}


## Per-event-time ATT slow path. Used when test = "placebo" /
## "carryover" forces per-cell aggregation.
.estimand_att_event_time <- function(fit, cells, weights, direction,
                                     vartype, conf.level, ci.method,
                                     test) {

    if (!is.null(cells)) {
        stop("estimand(\"att\", \"event.time\", test = \"", test, "\") ",
             "does not take `cells` or `window`.",
             call. = FALSE)
    }

    ## Jackknife dispatch: eff.boot has shape TT x (N-1) x N; direct
    ## cell-masking with a TT x N mask is incompatible. Route through
    ## the dedicated jackknife helper.
    if (isTRUE(fit$vartype == "jackknife")) {
        return(.estimand_att_event_time_jackknife(fit, cells, weights,
                                                  direction, conf.level,
                                                  vartype, ci.method, test))
    }

    mask_info <- .test_cell_mask(fit, test, direction)
    base_mask <- mask_info$mask
    Tev       <- mask_info$Tev

    ets <- sort(unique(Tev[base_mask]))
    if (length(ets) == 0) {
        stop("No cells satisfy test = \"", test, "\".", call. = FALSE)
    }

    nboots <- if (is.null(fit$eff.boot)) 0L else dim(fit$eff.boot)[3]
    Wm <- .po_agg_weights_or_null(fit)

    estimate <- numeric(length(ets))
    se_vec   <- rep(NA_real_, length(ets))
    ci_lo    <- rep(NA_real_, length(ets))
    ci_hi    <- rep(NA_real_, length(ets))
    n_cells  <- integer(length(ets))
    has_y    <- .po_has_outcome(fit)

    for (k in seq_along(ets)) {
        et <- ets[k]
        cell_mask <- base_mask & Tev == et
        n_cells[k] <- sum(cell_mask & has_y)

        eff_t <- fit$eff[cell_mask]
        w_t   <- if (is.null(Wm)) NULL else Wm[cell_mask]
        estimate[k] <- .po_wmean(eff_t, w_t)

        if (nboots > 0L && vartype != "none") {
            ## Each replicate's own cells at this event time (its columns
            ## are the units colnames.boot[[b]]).
            att_b <- .po_replicate_att(fit, cell_mask, Wm)

            ## PARAMETRIC SHIFT (v2.4.2 fix): center att_b at the point estimate.
            ## For parametric vartype, eff.boot is H0-centered; only ci.method="normal"
            ## uses sd() and is unaffected by centering. All other ci.methods require
            ## the distribution to be centered near estimate. The shift preserves sd().
            is_parametric <- isTRUE(fit$vartype == "parametric") ||
                             isTRUE(vartype == "parametric")
            if (is_parametric) {
                att_b <- att_b - mean(att_b, na.rm = TRUE) + estimate[k]
            }

            jack_v <- if (ci.method == "bca") {
                .cell_jackknife("att", eff = eff_t, w = w_t)
            } else NULL

            ci <- .compute_ci(estimate[k], att_b, ci.method, conf.level,
                              jack = jack_v)
            se_vec[k] <- ci$se
            ci_lo[k]  <- ci$ci.lo
            ci_hi[k]  <- ci$ci.hi
        }
    }

    used_vartype <- if (vartype == "none") "none"
                    else if (is.null(fit$vartype)) "bootstrap"
                    else fit$vartype

    data.frame(
        event.time = ets,
        estimate   = estimate,
        se         = se_vec,
        ci.lo      = ci_lo,
        ci.hi      = ci_hi,
        n_cells    = n_cells,
        vartype    = used_vartype,
        stringsAsFactors = FALSE
    )
}


## Per-event-time ATT slow path for jackknife fits.
## Called from .estimand_att_event_time() when fit$vartype == "jackknife".
## Uses the same column-drop masking as .estimand_att_overall_jackknife()
## to handle the TT x (N-1) x N shape of eff.boot.
.estimand_att_event_time_jackknife <- function(fit, cells, weights,
                                                direction, conf.level,
                                                vartype, ci.method, test) {

    mask_info <- .test_cell_mask(fit, test, direction)
    base_mask <- mask_info$mask
    Tev       <- mask_info$Tev

    ets <- sort(unique(Tev[base_mask]))
    if (length(ets) == 0) {
        stop("No cells satisfy test = \"", test, "\".", call. = FALSE)
    }

    nboots <- if (is.null(fit$eff.boot)) 0L else dim(fit$eff.boot)[3]
    out <- .jack_left_out(fit)
    Wm <- .po_agg_weights_or_null(fit)

    estimate <- numeric(length(ets))
    se_vec   <- rep(NA_real_, length(ets))
    ci_lo    <- rep(NA_real_, length(ets))
    ci_hi    <- rep(NA_real_, length(ets))
    n_cells  <- integer(length(ets))
    has_y    <- .po_has_outcome(fit)

    for (k in seq_along(ets)) {
        et <- ets[k]
        cell_mask <- base_mask & Tev == et
        n_cells[k] <- sum(cell_mask & has_y)

        eff_t <- fit$eff[cell_mask]
        estimate[k] <- .po_wmean(eff_t, if (is.null(Wm)) NULL else Wm[cell_mask])

        ## Jackknife: per-replicate leave-one-out mean over cells.
        if (nboots > 0L && vartype != "none") {
            theta_j <- numeric(nboots)
            for (j in seq_len(nboots)) {
                cm_j <- cell_mask[, -out[j], drop = FALSE]
                eff_j <- .jack_effects(fit, cell_mask, j, out[j])
                theta_j[j] <- if (is.null(eff_j)) NA_real_ else .po_wmean(eff_j,
                    if (is.null(Wm)) NULL else Wm[, -out[j], drop = FALSE][cm_j])
            }
            theta_valid <- theta_j[is.finite(theta_j)]
            N_eff <- length(theta_valid)
            if (N_eff >= 2L) {
                pseudo     <- nboots * estimate[k] - (nboots - 1) * theta_valid
                se_vec[k]  <- sqrt(var(pseudo) / N_eff)
                z_q        <- stats::qnorm(1 - (1 - conf.level) / 2)
                ci_lo[k]   <- estimate[k] - z_q * se_vec[k]
                ci_hi[k]   <- estimate[k] + z_q * se_vec[k]
            }
        }
    }

    data.frame(
        event.time = ets,
        estimate   = estimate,
        se         = se_vec,
        ci.lo      = ci_lo,
        ci.hi      = ci_hi,
        n_cells    = n_cells,
        vartype    = "jackknife",
        stringsAsFactors = FALSE
    )
}


## The cells of `mask` (a TT x N logical matrix) that the `cells` filter
## keeps; `mask` itself without a filter.
.po_filter_mask <- function(fit, mask, cells, direction) {
    if (is.null(cells)) return(mask)
    po <- imputed_outcomes(fit, direction = direction)
    po_filtered <- .apply_cells_filter(po, cells)
    ## Reconstruct the cell-level mask from the filtered po (id, time).
    keep_idx <- match(
        paste(po_filtered$id, po_filtered$time, sep = "::"),
        paste(fit$id[col(fit$D.dat)], fit$rawtime[row(fit$D.dat)],
              sep = "::")
    )
    keep_mask <- matrix(FALSE, nrow = nrow(fit$D.dat), ncol = ncol(fit$D.dat))
    keep_mask[keep_idx] <- TRUE
    mask & keep_mask
}


## Each unit's first treated period, as a position in `labels` (NA for units
## that are never treated). In a fit that dropped periods, treatment may start
## in one of them: the event time of the first treated cell says how long ago.
.po_cohorts <- function(fit) {
    D <- fit$D.dat
    first <- apply(!is.na(D) & D == 1, 2, function(d) match(TRUE, d))
    if (is.null(fit$periods.all)) {
        return(list(start = first, labels = fit$rawtime))
    }
    s <- fit$T.on[cbind(first, seq_along(first))]
    list(start  = match(fit$rawtime, fit$periods.all)[first] -
             ifelse(is.na(s), 1, s) + 1,
         labels = fit$periods.all)
}


## ATT by calendar period or by cohort (a unit's first treated period).
## The rows split the cells that .estimand_att_overall() averages: same
## mask, missing-value rule, weights, replicate mapping and interval code.
## `key` gives each cell of the panel its row, as an index into fit$rawtime.
.estimand_att_rows <- function(fit, by, cells, direction, vartype,
                               conf.level, ci.method, onset = "observed") {

    cell_mask <- .po_filter_mask(fit, .estimand_att_mask(fit, cells, direction, onset),
                                 cells, direction)
    if (!any(cell_mask)) {
        stop("No treated cells satisfy the requested filter.",
             call. = FALSE)
    }
    if (vartype != "none" && is.null(fit$eff.boot)) {
        stop("estimand(fit, \"att\", \"", by, "\") needs keep.sims = TRUE ",
             "in fect() for its standard errors: it reads each ",
             "replicate's cell effects. Refit with keep.sims = TRUE, or ",
             "use vartype = \"none\" for the estimates alone.",
             call. = FALSE)
    }

    D <- fit$D.dat
    labels <- fit$rawtime
    key <- if (by == "calendar.time") {
        row(D)
    } else {
        ## before any filter: a filter on event time or period must not
        ## move a unit to another cohort
        cohorts <- .po_cohorts(fit)
        labels  <- cohorts$labels
        matrix(cohorts$start[col(D)], nrow(D), ncol(D))
    }
    rows <- sort(unique(key[cell_mask]))
    K    <- length(rows)
    Wm   <- .po_agg_weights_or_null(fit)

    ## mean of v (weights w, or NULL) in each row; k = the cells' rows
    row_means <- function(v, w, k) {
        ix <- split(seq_along(k), factor(k, levels = rows))
        out <- vapply(ix, function(i) .po_wmean(v[i], if (is.null(w)) NULL else w[i]),
                      numeric(1), USE.NAMES = FALSE)
        out[is.nan(out)] <- NA_real_
        out
    }

    eff  <- fit$eff[cell_mask]
    w    <- if (is.null(Wm)) NULL else Wm[cell_mask]
    kc   <- factor(key[cell_mask], levels = rows)
    has  <- if (is.null(w)) !is.na(eff) else !is.na(eff) & !is.na(w)
    estimate <- row_means(eff, w, key[cell_mask])
    n_est    <- as.integer(tapply(has, kc, sum))
    weight   <- as.numeric(tapply(ifelse(has, if (is.null(w)) 1 else w, 0), kc, sum))

    se <- ci_lo <- ci_hi <- rep(NA_real_, K)
    n_draws <- rep(NA_integer_, K)

    if (vartype != "none") {
        B <- dim(fit$eff.boot)[3]
        is_jack <- isTRUE(fit$vartype == "jackknife")
        left_out <- if (is_jack) .jack_left_out(fit) else NULL
        ## K x B: each draw's row means over its own cells. A draw without a
        ## cell of the row (none of its units was drawn) gives NA.
        draws <- matrix(vapply(seq_len(B), function(b) {
            if (is_jack) {
                ## slice b is the fit without unit u
                u <- left_out[b]
                m <- cell_mask[, -u, drop = FALSE]
                e <- matrix(fit$eff.boot[, , b], nrow = nrow(D))[m]
                k <- key[, -u, drop = FALSE][m]
                v <- row_means(e, if (is.null(Wm)) NULL else Wm[, -u, drop = FALSE][m], k)
                ## no mean for a row with a cell whose effect this refit lacks
                ## (see .jack_effects())
                lost <- is.na(e) & !is.na(fit$eff[, -u, drop = FALSE][m])
                v[rows %in% k[lost]] <- NA_real_
                v
            } else {
                rc <- .po_replicate_cells(fit, cell_mask, b)
                v <- row_means(rc$eff, if (is.null(Wm)) NULL else Wm[rc$orig],
                               key[rc$orig])
                v[rows %in% key[rc$orig][rc$lost]] <- NA_real_
                v
            }
        }, numeric(K)), nrow = K)

        is_parametric <- isTRUE(fit$vartype == "parametric") ||
                         isTRUE(vartype == "parametric")
        n_draws <- as.integer(rowSums(is.finite(draws)))

        for (k in seq_len(K)) {
            if (is.na(estimate[k]) || n_draws[k] < 2L) next
            d <- draws[k, is.finite(draws[k, ])]
            se[k] <- if (is_jack) {
                stats::sd(B * estimate[k] - (B - 1) * d) / sqrt(length(d))
            } else {
                stats::sd(d)
            }
            ## a row found in fewer than half of the draws has no interval
            if (n_draws[k] < B / 2) next
            if (is_jack) {
                z  <- stats::qnorm(1 - (1 - conf.level) / 2)
                ci <- list(ci.lo = estimate[k] - z * se[k],
                           ci.hi = estimate[k] + z * se[k])
            } else {
                ## as for the overall ATT: parametric draws are centred at
                ## zero effect, so the tail methods need them recentred
                if (is_parametric) d <- d - mean(d) + estimate[k]
                jack_v <- if (ci.method == "bca") {
                    i <- key[cell_mask] == rows[k]
                    .cell_jackknife("att", eff = eff[i],
                                    w = if (is.null(w)) NULL else w[i])
                } else NULL
                ci <- .compute_ci(estimate[k], d, ci.method, conf.level,
                                  jack = jack_v)
            }
            ci_lo[k] <- ci$ci.lo
            ci_hi[k] <- ci$ci.hi
        }
    }

    out <- data.frame(
        axis     = labels[rows],
        estimate = estimate,
        se       = se,
        ci.lo    = ci_lo,
        ci.hi    = ci_hi,
        n_cells  = as.integer(tabulate(match(key[cell_mask & .po_has_outcome(fit)], rows),
                                       nbins = K)),
        vartype  = if (vartype == "none") "none"
                   else if (is.null(fit$vartype)) "bootstrap"
                   else fit$vartype,
        n_est    = n_est,
        weight   = weight,
        n_draws  = n_draws,
        stringsAsFactors = FALSE
    )
    names(out)[1] <- by
    out
}


## Compute overall ATT (single scalar) over treated cells, optionally
## filtered. Reads from fit$eff and fit$D.dat directly; bootstrap from
## fit$eff.boot if available, else delegates to the pre-aggregated
## fit$att.avg.boot when no cells filter is active.
.estimand_att_overall <- function(fit, cells, weights, direction,
                                  vartype, conf.level, ci.method,
                                  test = "none", onset = "observed") {

    if (test != "none" && !is.null(cells)) {
        stop("estimand(\"att\", \"overall\") with both test = \"", test,
             "\" and `cells` is not supported. The test = ... argument ",
             "already filters cells to the placebo / carryover window.",
             call. = FALSE)
    }

    treated_mask <- if (test == "none") {
        .estimand_att_mask(fit, cells, direction, onset)
    } else {
        .test_cell_mask(fit, test, direction)$mask
    }

    ## Apply cells filter at the event-time / id level, not via long-form
    ## conversion (faster). Build a per-cell mask matching shape(eff).
    cell_mask <- .po_filter_mask(fit, treated_mask, cells, direction)

    if (!any(cell_mask)) {
        stop("No treated cells satisfy the requested filter.",
             call. = FALSE)
    }
    n_cells <- sum(cell_mask & .po_has_outcome(fit))

    ## Aggregation weights of a weighted fit (W or W.agg), else NULL
    Wm <- .po_agg_weights_or_null(fit)
    estimate <- .po_wmean(fit$eff[cell_mask],
                          if (is.null(Wm)) NULL else Wm[cell_mask])

    se_val <- NA_real_
    ci_lo  <- NA_real_
    ci_hi  <- NA_real_

    if (vartype != "none") {
        if (is.null(fit$eff.boot)) {
            stop("estimand(fit, \"att\", \"overall\") needs keep.sims = TRUE ",
                 "in fect() for its standard error: it reads each ",
                 "replicate's cell effects. Refit with keep.sims = TRUE, or ",
                 "use vartype = \"none\" for the estimate alone.",
                 call. = FALSE)
        }

        ## Jackknife: eff.boot has shape TT x (N-1) x N. Each slice eff.boot[,,j]
        ## is the effect matrix for the fit that excluded unit j; it has N-1 columns
        ## mapping to the N-1 retained units. We cannot apply cell_mask (TT x N)
        ## directly to eff.boot[,,j] (TT x (N-1)). Instead, reroute through the
        ## jackknife-specific helper.
        if (isTRUE(fit$vartype == "jackknife")) {
            return(.estimand_att_overall_jackknife(fit, cell_mask, conf.level,
                                                   vartype, Wm))
        }

        ## Replicate b's columns are the units colnames.boot[[b]], so its
        ## draws (and their weights) are read through .po_replicate_cells(),
        ## not at the cell positions of the original panel.
        att_b <- .po_replicate_att(fit, cell_mask, Wm)

        ## PARAMETRIC SHIFT (v2.4.2 fix)
        is_parametric <- isTRUE(fit$vartype == "parametric") ||
                         isTRUE(vartype == "parametric")
        if (is_parametric) {
            att_b <- att_b - mean(att_b, na.rm = TRUE) + estimate
        }

        jack_v <- if (ci.method == "bca") {
            .cell_jackknife("att", eff = fit$eff[cell_mask],
                            w = if (is.null(Wm)) NULL else Wm[cell_mask])
        } else NULL

        ci <- .compute_ci(estimate, att_b, ci.method, conf.level,
                          jack = jack_v)
        se_val <- ci$se
        ci_lo  <- ci$ci.lo
        ci_hi  <- ci$ci.hi
    }

    used_vartype <- if (vartype == "none") "none"
                    else if (is.null(fit$vartype)) "bootstrap"
                    else fit$vartype

    data.frame(
        estimate = estimate,
        se       = se_val,
        ci.lo    = ci_lo,
        ci.hi    = ci_hi,
        n_cells  = as.integer(n_cells),
        vartype  = used_vartype,
        stringsAsFactors = FALSE
    )
}


## Compute overall ATT under jackknife using the Tukey SE of its
## leave-one-unit-out estimates.
##
## Strategy: eff.boot is TT x (N-1) x N for jackknife. Direct cell-masking
## is not applicable because each slice drops one unit column. Instead, use
## the pre-aggregated att.avg.boot (the overall ATT of each leave-one-out
## fit, 1 x N) as the N leave-one-out estimates, then apply the Tukey SE
## formula.
##
## When a cells filter is active, fall back to per-replicate recomputation
## from eff.boot by mapping each replicate's reduced column space back to
## the cell mask of the retained units.
##
## Arguments:
##   fit        - fect object with vartype == "jackknife"
##   cell_mask  - logical TT x N matrix; TRUE at treated cells to include
##   conf.level - numeric confidence level (default 0.95)
##   vartype    - "jackknife" or "none"
##   Wm         - aggregation weights of a weighted fit (a TT x N matrix,
##                as fit$W.agg), or NULL for equal weights
##
## Returns a one-row data frame with estimate, se, ci.lo, ci.hi, n_cells,
## vartype (same schema as .estimand_att_overall()).
.estimand_att_overall_jackknife <- function(fit, cell_mask, conf.level,
                                             vartype, Wm = NULL) {
    if (vartype == "none") {
        ## No SE requested.
        estimate <- .po_wmean(fit$eff[cell_mask],
                              if (is.null(Wm)) NULL else Wm[cell_mask])
        return(data.frame(
            estimate = estimate, se = NA_real_,
            ci.lo = NA_real_, ci.hi = NA_real_,
            n_cells = as.integer(sum(cell_mask & .po_has_outcome(fit))),
            vartype = "none",
            stringsAsFactors = FALSE
        ))
    }

    estimate <- .po_wmean(fit$eff[cell_mask],
                          if (is.null(Wm)) NULL else Wm[cell_mask])
    n_cells  <- sum(cell_mask & .po_has_outcome(fit))

    ## Determine whether the cell_mask is "all treated cells" (no filter
    ## beyond the standard treated-cell mask). In that case we can use the
    ## pre-aggregated att.avg.boot slot (1 x N matrix) for the Tukey SE
    ## rather than recomputing from eff.boot. att.avg.boot[j] is the overall
    ## ATT of the fit without unit j: the mean effect over its treated cells
    ## (weighted by W.agg for a weighted fit), the estimand of `estimate`.
    ## (Before 2.4.7: att.avg.unit.boot, the average of the unit-level ATTs,
    ## a different estimand when units have different numbers of treated
    ## cells.)
    ## Those fits also average treated cells without an event time (units
    ## treated from the first period on that switch off later), which
    ## `estimate` leaves out unless onset = "any": with such cells
    ## att.avg.boot is not used.
    treated <- !is.na(fit$D.dat) & fit$D.dat == 1
    all_treated_mask <- treated & !is.na(fit$T.on)
    no_event_time <- treated & is.na(fit$T.on) & !is.na(fit$eff)
    use_precomp <- identical(cell_mask, all_treated_mask) &&
                   !any(no_event_time) &&
                   !is.null(fit$att.avg.boot)

    if (use_precomp) {
        ## att.avg.boot: 1 x N matrix (one row; N columns = jackknife
        ## replicates). jackknifed() formula:
        ##   pseudo_j = N * theta_hat - (N-1) * theta_j
        ##   SE = sqrt(var(pseudo_j) / N)
        theta_j <- as.vector(fit$att.avg.boot)
        N_jack  <- length(theta_j)
        theta_j_valid <- theta_j[!is.na(theta_j)]
        N_eff   <- length(theta_j_valid)
        if (N_eff < 2L) {
            return(data.frame(
                estimate = estimate, se = NA_real_,
                ci.lo = NA_real_, ci.hi = NA_real_,
                n_cells = as.integer(n_cells),
                vartype = "jackknife",
                stringsAsFactors = FALSE
            ))
        }
        pseudo  <- N_jack * estimate - (N_jack - 1) * theta_j_valid
        se_val  <- sqrt(var(pseudo) / N_eff)
    } else {
        ## The estimate does not average the cells of att.avg.boot (a cells
        ## filter, or treated cells without an event time), or that slot is
        ## missing. Recompute each replicate's overall ATT from eff.boot.
        ##
        ## eff.boot[, , j] is TT x (N-1): the effect matrix of the fit
        ## without unit out[j], its columns the other units in their order
        ## (fit$id[-out[j]]). Dropping that column from cell_mask (and from
        ## the weights) gives the mask that applies to it.
        N_jack <- dim(fit$eff.boot)[3]
        out <- .jack_left_out(fit)
        theta_j <- numeric(N_jack)
        for (j in seq_len(N_jack)) {
            cm_j <- cell_mask[, -out[j], drop = FALSE]
            eff_j <- .jack_effects(fit, cell_mask, j, out[j])
            theta_j[j] <- if (is.null(eff_j)) NA_real_ else .po_wmean(eff_j,
                if (is.null(Wm)) NULL else Wm[, -out[j], drop = FALSE][cm_j])
        }
        theta_j_valid <- theta_j[is.finite(theta_j)]
        N_eff <- length(theta_j_valid)
        if (N_eff < 2L) {
            return(data.frame(
                estimate = estimate, se = NA_real_,
                ci.lo = NA_real_, ci.hi = NA_real_,
                n_cells = as.integer(n_cells),
                vartype = "jackknife",
                stringsAsFactors = FALSE
            ))
        }
        pseudo <- N_jack * estimate - (N_jack - 1) * theta_j_valid
        se_val <- sqrt(var(pseudo) / N_eff)
    }

    z     <- stats::qnorm(1 - (1 - conf.level) / 2)
    ci_lo <- estimate - z * se_val
    ci_hi <- estimate + z * se_val

    data.frame(
        estimate = estimate,
        se       = se_val,
        ci.lo    = ci_lo,
        ci.hi    = ci_hi,
        n_cells  = as.integer(n_cells),
        vartype  = "jackknife",
        stringsAsFactors = FALSE
    )
}


## Fast path implementation: byte-equality with fit$est.att. No
## recomputation; just reshapes the existing matrix into the tidy
## return schema.
.estimand_att_fast_event_time <- function(fit) {

    if (is.null(fit$est.att)) {
        stop("fit$est.att is missing; refit with se = TRUE for SE/CI ",
             "or use vartype = \"none\".",
             call. = FALSE)
    }

    ## Detect vartype actually used at fit time. fect populates a
    ## `vartype` element on the fit object; default to "bootstrap" if
    ## absent.
    used_vartype <- if (is.null(fit$vartype)) "bootstrap" else fit$vartype

    out <- data.frame(
        event.time = as.numeric(rownames(fit$est.att)),
        estimate   = unname(fit$est.att[, "ATT"]),
        se         = unname(fit$est.att[, "S.E."]),
        ci.lo      = unname(fit$est.att[, "CI.lower"]),
        ci.hi      = unname(fit$est.att[, "CI.upper"]),
        n_cells    = unname(fit$est.att[, "count"]),
        vartype    = used_vartype,
        stringsAsFactors = FALSE
    )
    rownames(out) <- NULL
    out
}


## Internal: type = "att.cumu" dispatcher.
.estimand_att_cumu <- function(fit, by, cells, weights, direction,
                               vartype, conf.level, ci.method, window) {

    if (direction != "on") {
        stop("estimand(\"att.cumu\") with direction = \"off\" is not ",
             "supported (cumulative effects are defined relative to ",
             "treatment onset).", call. = FALSE)
    }
    ## `cells` here is the user's own filter when `window` is NULL (estimand()
    ## turns `window` into `cells`). The cumulative ATT is a sum of
    ## per-period ATTs over a range of event times, so only `window` applies
    ## (before 2.4.7 `cells` was silently ignored with by = "overall").
    if (!is.null(cells) && is.null(window)) {
        stop("estimand(\"att.cumu\") does not take `cells`: the cumulative ",
             "ATT sums the per-period ATTs over a range of event times. ",
             "Use by = \"overall\" with `window = c(L, R)` to choose the range.",
             call. = FALSE)
    }
    if (!is.null(window) && by != "overall") {
        stop("estimand(\"att.cumu\") takes `window` only with ",
             "by = \"overall\".", call. = FALSE)
    }

    ## Implementation strategy: derive the cumulative bootstrap
    ## distribution from fit$att.boot (already pre-aggregated per event
    ## time) for the by = "event.time" and by = "overall" paths. These
    ## paths do not require keep.sims = TRUE. Cohort / calendar-time /
    ## user-column paths (deferred) need per-cell eff.boot.

    if (by == "event.time") {
        ## Event-time cumulative series: matches effect(fit)$catt.
        return(.compute_att_cumu_event_time(fit, conf.level, ci.method,
                                            vartype))
    }

    if (by == "overall") {
        ## Single scalar: matches the final row of att.cumu(fit, period).
        if (is.null(window)) {
            ## Default to the maximum post-treatment window.
            available_post <- fit$time[fit$time >= 1]
            if (length(available_post) == 0) {
                stop("No post-treatment event times in fit$time.",
                     call. = FALSE)
            }
            window <- c(1, max(available_post))
        }
        return(.compute_att_cumu_overall(fit, window, conf.level,
                                         ci.method, vartype))
    }

    .estimand_by_stop("att.cumu", by)
}


## Compute event-time cumulative ATT series. Delegates to the existing
## effect() function for the actual numerics: the running sum of the
## per-period ATTs (the mean effect over the treated cells at each event
## time), for the point estimate and for each replicate. Reshapes the
## matrix into the tidy estimand return schema. Numerical equality with
## effect() is by construction.
.compute_att_cumu_event_time <- function(fit, conf.level, ci.method,
                                          vartype) {

    if (isTRUE(fit$hasRevs == 1)) {
        stop("Cumulative effects are not well-defined for panels with ",
             "treatment reversals.", call. = FALSE)
    }

    if (is.null(fit$eff.boot)) {
        stop("No bootstrap/jackknife results available. ",
             "Choose keep.sims = TRUE in fect().",
             call. = FALSE)
    }

    out_eff <- .with_no_deprecation(effect(fit, cumu = TRUE, plot = FALSE))
    if (is.null(out_eff) || is.null(out_eff$effect.est.att)) {
        stop("Cumulative effects unavailable for this fit.",
             call. = FALSE)
    }

    M <- out_eff$effect.est.att
    counts <- fit$est.att[match(rownames(M), rownames(fit$est.att)), "count"]
    data.frame(
        event.time = as.numeric(rownames(M)),
        estimate   = unname(M[, "ATT"]),
        se         = unname(M[, "S.E."]),
        ci.lo      = unname(M[, "CI.lower"]),
        ci.hi      = unname(M[, "CI.upper"]),
        n_cells    = as.integer(unname(counts)),
        vartype    = if (is.null(fit$vartype)) "bootstrap" else fit$vartype,
        stringsAsFactors = FALSE
    )
}


## Compute single overall cumulative ATT in a window. Delegates to the
## existing att.cumu() function for the canonical math (the running sum of
## the per-period ATTs over the window; percentile bootstrap CI, normal CI
## for parametric and jackknife fits). Returns the final row reshaped into
## the tidy estimand schema.
.compute_att_cumu_overall <- function(fit, window, conf.level, ci.method,
                                       vartype) {

    if (isTRUE(fit$hasRevs == 1)) {
        stop("Cumulative effects are not well-defined for panels with ",
             "treatment reversals.", call. = FALSE)
    }

    out_acc <- .with_no_deprecation(att.cumu(fit, period = window,
                                              plot = FALSE))
    final <- out_acc[nrow(out_acc), ]

    ## att.cumu() column name is "catt" when SE is present;
    ## "cumulative att" when no SE. Pick whichever is there.
    catt_col <- if ("catt" %in% names(final)) "catt" else "cumulative att"

    has_se <- "S.E." %in% names(final)

    et <- as.numeric(rownames(fit$est.att))
    in_window <- !is.na(et) & et >= window[1] & et <= window[2]
    n_cells_window <- sum(fit$est.att[in_window, "count"], na.rm = TRUE)

    data.frame(
        estimate = unname(final[catt_col]),
        se       = if (has_se) unname(final["S.E."])     else NA_real_,
        ci.lo    = if (has_se) unname(final["CI.lower"]) else NA_real_,
        ci.hi    = if (has_se) unname(final["CI.upper"]) else NA_real_,
        n_cells  = as.integer(n_cells_window),
        vartype  = if (is.null(fit$vartype)) "bootstrap" else fit$vartype,
        stringsAsFactors = FALSE
    )
}


## Internal: type = "aptt" dispatcher.
##
## APTT (Chen & Roth 2024 QJE):
##   APTT_g = mean_g(Y_obs - Y0_hat) / mean_g(Y0_hat)
## per group g (event time, cohort, etc.). Numerator and denominator are
## both computed per replicate and the ratio is taken inside each
## replicate, so the bootstrap distribution is the distribution of
## ratios, not the ratio of mean distributions.
.estimand_aptt <- function(fit, by, cells, weights, direction,
                           vartype, conf.level, ci.method, test = "none") {

    if (!is.null(cells)) {
        stop("estimand(\"aptt\") does not take `cells` or `window` in this ",
             "release.", call. = FALSE)
    }
    if (is.null(fit$eff.boot) && vartype != "none") {
        stop("No bootstrap/jackknife results available. ",
             "Choose keep.sims = TRUE in fect().",
             call. = FALSE)
    }

    if (by == "event.time") {
        return(.compute_aptt_event_time(fit, conf.level, ci.method,
                                        vartype, direction, test))
    }

    .estimand_by_stop("aptt", by)
}


## the arguments besides type and by that a suggested call must repeat to read
## the same cells
.po_same_cells <- function(test, direction) {
    if (test != "none") paste0(", test = \"", test, "\"")
    else if (direction == "off") ", direction = \"off\""
    else ""
}

## the per-event-time ATT over the same cells, for a message: estimand() gives
## it for direction = "on" only
.po_same_att <- function(test, direction) {
    if (test == "none" && direction == "off") return("fit$est.att.off")
    paste0("estimand(fit, \"att\", \"event.time\"",
           .po_same_cells(test, direction), ")")
}

## Internal: the APTT is a ratio, and its interval means little when the
## denominator, the average untreated outcome, may be zero. An event time gets
## an interval only when that average is at least this many of its standard
## errors away from zero (?estimand, "When the APTT has no interval").
.aptt_min_z <- 5

## Distance of the average untreated outcome `den` from zero in standard
## errors: over the bootstrap or parametric draws `den_b`, or by the jackknife
## formula. NULL without an average or with fewer than two draws: there is no
## interval anyway. An average that is zero up to rounding is at distance 0;
## `num` is the average effect, which gives the scale.
.aptt_z <- function(den, den_b, num, jackknife = FALSE) {
    if (!is.finite(den) || sum(is.finite(den_b)) < 2L) return(NULL)
    if (abs(den) < max(1e-10, 1e-10 * abs(num))) return(0)
    se <- if (jackknife) .jackknife_se(den, den_b) else stats::sd(den_b, na.rm = TRUE)
    abs(den) / se
}

## Would the APTT have an interval at every event time without the units first
## treated at certain dates? `mask` has the cells of the table. The draws of the
## fit answer this without a refit: the averages are taken again without the
## cells of those units. Returns the smallest set of dates that works, and among
## these the one that keeps the most units; with many dates, the best set of a
## search (.aptt_drop_search()): `first` (rows of the panel), `drop`
## (columns), `level` (average untreated outcome of the dropped cells), `keep`
## (number of treated units left) and `et` (event times left). NULL if none works.
.aptt_drop <- function(fit, mask, Tev, Wm, is_jack) {
    treated <- !is.na(fit$D.dat) & fit$D.dat == 1
    units   <- which(colSums(mask) > 0)
    first   <- apply(treated, 2, function(d) which(d)[1])
    dates   <- sort(unique(first[units]))
    ets     <- sort(unique(Tev[mask]))
    K <- length(dates); E <- length(ets); B <- dim(fit$eff.boot)[3]
    if (K < 2L) return(NULL)
    ## each cell's place in a dates x event times table
    at <- matrix(match(first, dates)[col(mask)] + K * (match(Tev, ets) - 1L),
                 nrow(mask), ncol(mask))
    w  <- if (is.null(Wm)) matrix(1, nrow(mask), ncol(mask)) else Wm
    sums <- function(v, k) {
        out <- numeric(K * E)
        r <- rowsum(v, k)
        out[as.integer(rownames(r))] <- r
        matrix(out, K, E)
    }
    ok  <- which(mask & !is.na(fit$eff) & !is.na(w))
    num <- sums(w[ok] * fit$eff[ok], at[ok])
    den <- sums(w[ok] * (fit$Y.dat[ok] - fit$eff[ok]), at[ok])
    wt  <- sums(w[ok], at[ok])
    left <- if (is_jack) .jack_left_out(fit) else NULL
    den.b <- wt.b <- array(0, c(K, E, B))
    for (b in seq_len(B)) {
        if (is_jack) {
            cells <- which(mask & col(mask) != left[b])
            shift <- (cells - 1L) %/% nrow(mask) >= left[b]
            e  <- fit$eff.boot[, , b][cells - ifelse(shift, nrow(mask), 0L)]
            y0 <- fit$Y.dat[cells] - e
            lost <- is.na(e) & !is.na(fit$eff[cells])
        } else {
            rc <- .po_replicate_cells(fit, mask, b)
            cells <- rc$orig
            y0 <- .po_replicate_outcomes(fit, rc, b)$Y0
            lost <- rc$lost
        }
        use <- lost | (!is.na(y0) & !is.na(w[cells]))
        if (!any(use)) next
        den.b[, , b] <- sums((w[cells] * y0)[use], at[cells][use])
        wt.b[, , b]  <- sums(w[cells][use], at[cells][use])
    }
    ## the distances from zero at the event times left without the dates `out`
    den.b <- matrix(den.b, K)
    wt.b  <- matrix(wt.b, K)
    all_z <- function(out) {
        k <- setdiff(seq_len(K), out)
        W <- colSums(wt[k, , drop = FALSE])
        draws <- matrix(colSums(den.b[k, , drop = FALSE]) /
                            colSums(wt.b[k, , drop = FALSE]), E)
        unlist(lapply(which(W > 0), function(e) {
            .aptt_z(sum(den[k, e]) / W[e], draws[e, ], sum(num[k, e]) / W[e], is_jack)
        }))
    }
    min_z <- function(out) {
        z <- all_z(out)
        if (length(z) == 0L) NA_real_ else min(z)
    }
    n.units <- tabulate(match(first[units], dates), K)
    best <- NULL
    for (m in seq_len(K - 1L)) {
        if (choose(K, m) > 2000) {
            best <- .aptt_drop_search(rowSums(den) / rowSums(wt), n.units, all_z)
            break
        }
        sets <- utils::combn(K, m, simplify = FALSE)
        z <- vapply(sets, min_z, 0)
        works <- which(z >= .aptt_min_z)
        if (length(works) > 0L) {
            ## not a set that is just above the limit: the new fit has other draws
            clear <- works[z[works] >= .aptt_min_z + 1]
            kept <- vapply(sets[clear], function(s) sum(n.units[-s]), 0)
            best <- sets[[if (length(clear)) clear[which.max(kept)] else works[which.max(z[works])]]]
            break
        }
    }
    if (is.null(best)) return(NULL)
    drop <- units[match(first[units], dates) %in% best]
    k <- setdiff(seq_len(K), best)
    list(first = dates[best], drop = drop, keep = length(units) - length(drop),
         level = sum(den[best, ]) / sum(wt[best, ]),
         et = ets[colSums(wt[k, , drop = FALSE]) > 0])
}

## With too many sets of dates to try them all, try the likely ones: the dates
## with the lowest untreated averages (`level`, one per date), those with the
## highest, and two searches that take out one date at a time: the one without
## which the smallest distance from zero is largest, or the fewest event times are
## too close to zero. Dates that are not needed are put back. Returns the set with
## the fewest units (`n.units` per date) or NULL. `all_z` gives the distances from
## zero without some of the dates.
.aptt_drop_search <- function(level, n.units, all_z) {
    K <- length(level)
    works <- function(s) {
        z <- all_z(s)
        length(z) > 0L && min(z) >= .aptt_min_z
    }
    ends <- function(dates) {
        for (m in seq_len(K - 1L)) if (works(dates[seq_len(m)])) return(dates[seq_len(m)])
        NULL
    }
    steps <- function(count) {
        out <- integer(0)
        while (length(out) < K - 1L) {
            left <- setdiff(seq_len(K), out)
            z <- lapply(left, function(k) all_z(c(out, k)))
            left <- left[lengths(z) > 0L]
            z <- z[lengths(z) > 0L]
            if (length(z) == 0L) return(NULL)
            low  <- vapply(z, min, 0)
            near <- if (count) vapply(z, function(v) sum(v < .aptt_min_z), 0) else 0 * low
            out  <- c(out, left[order(near, -low)[1]])
            if (max(low) >= .aptt_min_z) return(out)
        }
        NULL
    }
    found <- list(ends(order(level)), ends(order(-level)), steps(FALSE), steps(TRUE))
    found <- lapply(Filter(length, found), function(out) {
        repeat {
            back <- Find(function(k) length(out) > 1L && works(setdiff(out, k)), out)
            if (is.null(back)) return(sort(out))
            out <- setdiff(out, back)
        }
    })
    if (length(found) == 0L) return(NULL)
    found[[which.min(vapply(found, function(s) sum(n.units[s]), 0))]]
}

## Unit ids and a column name as R code
.as_code <- function(x) {
    if (!is.numeric(x)) return(encodeString(as.character(x), quote = "\""))
    short <- vapply(x, function(v) format(v, digits = 15L), "")
    ifelse(as.numeric(short) == x, short, vapply(x, function(v) sprintf("%.17g", v), ""))
}
.column_code <- function(name) {
    paste0("data$", if (make.names(name) == name) name else
        encodeString(name, quote = "`"))
}

## The error for the event times `et` whose interval cannot be trusted, with
## what the user can do about it; `drop` is the answer of .aptt_drop(). R cuts an
## error message at 1,000 characters, so the lists are cut first. The condition
## has everything in full: event.time, average, distance, and with an answer
## first.treated and units.
.aptt_stop <- function(fit, et, den, z, drop, jackknife, test, direction) {
    some <- function(x, n) {
        paste0(paste(utils::head(x, n), collapse = ", "),
               if (length(x) > n) paste0(" and ", length(x) - n, " more"))
    }
    s <- function(x) if (length(x) == 1L) "" else "s"
    weakest <- which.min(z)
    msg <- paste0(
        "The APTT ", if (jackknife) "jackknife" else "bootstrap",
        " is unreliable at event time", s(et), " ", some(et, 20L), ".\n",
        "  The APTT divides the average effect by the average untreated outcome, ",
        "which is less\n  than ", .aptt_min_z, " of its standard errors from zero there ",
        "(event time ", et[weakest], ": average ", signif(den[weakest], 3), ", ",
        ## rounded down: 4.96 is not 5.0
        formatC(floor(10 * z[weakest]) / 10, digits = 1, format = "f"),
        " standard errors).\n"
    )
    when <- ids <- NULL
    if (is.null(drop)) {
        msg <- paste0(msg, "  No treatment dates were found whose units could be ",
                      "dropped to solve this.\n  What you can do:\n")
    } else {
        when <- fit$rawtime[drop$first]
        ids  <- fit$id[drop$drop]
        n <- length(ids)
        name <- if (length(fit$index) >= 1L) fit$index[1] else "id"
        column <- .column_code(name)
        code <- paste0("data[!", column, " %in% c(", paste(.as_code(ids), collapse = ", "), "), ]")
        if (nchar(code) > 160L) {
            code <- paste0("data[!", column, " %in% units, ], with units from\n",
                           "       units <- tryCatch(<this call>, error = ",
                           "function(e) e$units)")
        }
        msg <- paste0(
            msg, "  The cause is the ", n, " unit", s(ids), " first treated in period",
            s(when), " ", some(when, 6L), " (average untreated outcome ", signif(drop$level, 3),
            ").\n  What you can do:\n    - Drop ", if (n == 1L) "it" else "them",
            " and run fect() again:\n       ", code, "\n      The APTT is then about ",
            "the ", drop$keep, " treated unit", if (drop$keep != 1L) "s",
            " left, at event time", s(drop$et), " ", some(drop$et, 10L), ".\n"
        )
    }
    msg <- paste0(
        msg, "    - Use the ATT, which has no denominator:\n       ",
        .po_same_att(test, direction),
        "\n    - Get the point estimates alone:\n       estimand(fit, \"aptt\", ",
        "\"event.time\"", .po_same_cells(test, direction), ", vartype = \"none\")"
    )
    stop(structure(
        class = c("fect_aptt_error", "error", "condition"),
        list(message = msg, call = NULL, event.time = et, average = den,
             distance = z, first.treated = when, units = ids)
    ))
}


## Compute per-event-time APTT with bootstrap CI.
.compute_aptt_event_time <- function(fit, conf.level, ci.method, vartype,
                                      direction, test = "none") {

    mask_info <- .test_cell_mask(fit, test, direction)
    treated_mask <- mask_info$mask
    Tev          <- mask_info$Tev

    ets <- sort(unique(Tev[treated_mask]))
    if (length(ets) == 0) {
        stop("No cells satisfy test = \"", test, "\".", call. = FALSE)
    }

    nboots <- if (is.null(fit$eff.boot)) 0L else dim(fit$eff.boot)[3]
    Wm <- .po_agg_weights_or_null(fit)

    estimate <- numeric(length(ets))
    se_vec   <- rep(NA_real_, length(ets))
    ci_lo    <- rep(NA_real_, length(ets))
    ci_hi    <- rep(NA_real_, length(ets))
    n_cells  <- integer(length(ets))
    has_y    <- .po_has_outcome(fit)

    alpha <- 1 - conf.level
    probs <- c(alpha / 2, 1 - alpha / 2)
    is_jack <- isTRUE(fit$vartype == "jackknife")
    ## event times whose average untreated outcome is too close to zero
    weak <- NULL

    for (k in seq_along(ets)) {
        et <- ets[k]
        cell_mask <- treated_mask & Tev == et
        n_cells[k] <- sum(cell_mask & has_y)
        if (n_cells[k] == 0L) {
            estimate[k] <- NA_real_
            next
        }

        ## Point estimate (weighted means for a weighted fit).
        eff_t <- fit$eff[cell_mask]
        Y_t   <- fit$Y.dat[cell_mask]
        Y0_t  <- Y_t - eff_t
        w_t   <- if (is.null(Wm)) NULL else Wm[cell_mask]
        num   <- .po_wmean(eff_t, w_t)
        den   <- .po_wmean(Y0_t, w_t)
        estimate[k] <- num / den

        ## Bootstrap / jackknife distribution per replicate.
        if (nboots > 0L && vartype != "none") {
            if (is_jack) {
                ## Jackknife branch: column-drop masking for TT x (N-1) x N eff.boot.
                ## For each replicate j (unit j dropped), extract the surviving cells
                ## and compute per-replicate APTT.
                keep_cols <- seq_len(ncol(fit$D.dat))
                out <- .jack_left_out(fit)
                theta_j <- numeric(nboots)
                den_j   <- rep(NA_real_, nboots)
                for (j in seq_len(nboots)) {
                    ## Build TT x (N-1) masks aligned with eff.boot[,,j].
                    kcols <- keep_cols[-out[j]]
                    cm_j_full <- cell_mask[, kcols, drop = FALSE]
                    eff_j_v   <- .jack_effects(fit, cell_mask, j, out[j])
                    if (is.null(eff_j_v)) {
                        theta_j[j] <- NA_real_
                        next
                    }
                    Y_j       <- fit$Y.dat[, kcols, drop = FALSE][cm_j_full]
                    Y0_j_v    <- Y_j - eff_j_v
                    w_j       <- if (is.null(Wm)) NULL else
                                     Wm[, kcols, drop = FALSE][cm_j_full]
                    denom_j   <- .po_wmean(Y0_j_v, w_j)
                    den_j[j]  <- denom_j
                    if (is.finite(denom_j) && abs(denom_j) > 1e-10) {
                        theta_j[j] <- .po_wmean(eff_j_v, w_j) / denom_j
                    } else {
                        theta_j[j] <- NA_real_
                    }
                }
                z_den <- .aptt_z(den, den_j, num, jackknife = TRUE)
                if (!is.null(z_den) && !(z_den >= .aptt_min_z)) {
                    weak <- rbind(weak, c(et, den, z_den))
                    next
                }
                theta_valid <- theta_j[is.finite(theta_j)]
                N_eff <- length(theta_valid)
                if (N_eff >= 2L) {
                    pseudo    <- nboots * estimate[k] - (nboots - 1) * theta_valid
                    se_vec[k] <- sqrt(var(pseudo) / N_eff)
                    z_q       <- stats::qnorm(1 - (1 - conf.level) / 2)
                    ci_lo[k]  <- estimate[k] - z_q * se_vec[k]
                    ci_hi[k]  <- estimate[k] + z_q * se_vec[k]
                }
            } else {
                ## Bootstrap / wild / parametric branch. Replicate b's
                ## columns are the units colnames.boot[[b]]: read its own
                ## cells at this event time and pair each draw with the
                ## observed outcome of its source cell.
                num_b <- rep(NA_real_, nboots)
                den_b <- rep(NA_real_, nboots)
                for (b in seq_len(nboots)) {
                    rc <- .po_replicate_cells(fit, cell_mask & has_y, b)
                    ## no unit of this group drawn, or an effect is lost
                    if (length(rc$eff) == 0L || any(rc$lost)) next
                    w_b <- if (is.null(Wm)) NULL else Wm[rc$orig]
                    out_b <- .po_replicate_outcomes(fit, rc, b)
                    num_b[b] <- .po_wmean(out_b$eff, w_b)
                    den_b[b] <- .po_wmean(out_b$Y0, w_b)
                }

                z_den <- .aptt_z(den, den_b, num)
                if (!is.null(z_den) && !(z_den >= .aptt_min_z)) {
                    weak <- rbind(weak, c(et, den, z_den))
                    next
                }

                aptt_b <- num_b / den_b
                aptt_b[is.nan(aptt_b)] <- NA_real_

                ## PARAMETRIC SHIFT (v2.4.2 fix)
                is_parametric <- isTRUE(fit$vartype == "parametric") ||
                                 isTRUE(vartype == "parametric")
                if (is_parametric) {
                    aptt_b <- aptt_b - mean(aptt_b, na.rm = TRUE) + estimate[k]
                }

                ## Cell-level jackknife for the BCa acceleration parameter.
                ## Only computed when bca is requested (cheap; no model refits).
                jack_v <- if (ci.method == "bca") {
                    .cell_jackknife("aptt", eff = eff_t, Y0 = Y0_t, w = w_t)
                } else NULL

                ci <- .compute_ci(estimate[k], aptt_b, ci.method, conf.level,
                                  jack = jack_v)
                se_vec[k] <- ci$se
                ci_lo[k]  <- ci$ci.lo
                ci_hi[k]  <- ci$ci.hi
            }
        }
    }
    if (!is.null(weak)) {
        .aptt_stop(fit, weak[, 1], weak[, 2], weak[, 3],
                   .aptt_drop(fit, treated_mask & has_y, Tev, Wm, is_jack),
                   is_jack, test, direction)
    }

    used_vartype <- if (vartype == "none") "none"
                    else if (is.null(fit$vartype)) "bootstrap"
                    else fit$vartype

    data.frame(
        event.time = ets,
        estimate   = estimate,
        se         = se_vec,
        ci.lo      = ci_lo,
        ci.hi      = ci_hi,
        n_cells    = n_cells,
        vartype    = used_vartype,
        stringsAsFactors = FALSE
    )
}


## Internal: type = "log.att" dispatcher.
##
## logATT_g = mean_g(log(Y_obs) - log(Y0_hat)) over treated cells.
## Hard-stops if any cell included in the aggregation has Y_obs <= 0 or
## Y0_hat <= 0 (log undefined). Caller must pre-transform the outcome
## (e.g. log(Y + c) inside fect) so that all imputed and observed
## outcomes are strictly positive before requesting log.att.
.estimand_log_att <- function(fit, by, cells, weights, direction,
                              vartype, conf.level, ci.method,
                              test = "none") {

    if (!is.null(cells)) {
        stop("estimand(\"log.att\") does not take `cells` or `window` in ",
             "this release.", call. = FALSE)
    }
    if (is.null(fit$eff.boot) && vartype != "none") {
        stop("No bootstrap/jackknife results available. ",
             "Choose keep.sims = TRUE in fect().",
             call. = FALSE)
    }

    ## Hard-stop on Y <= 0 / Y0_hat <= 0 at the point-estimate level.
    ## log.att is mathematically undefined for non-positive imputed or
    ## observed outcomes; silently dropping cells contaminates both the
    ## point estimate and the bootstrap distribution. Force the caller
    ## to pre-transform (typical fix: log(Y + c) for some c > 0 chosen
    ## so all Y0_hat > 0; refit; then re-call estimand).
    mask_info  <- .test_cell_mask(fit, test, direction)
    cells_mask <- mask_info$mask
    ## a cell without an outcome (stored as 0) is in no average
    cells_mask <- cells_mask & .po_has_outcome(fit)
    Y_chk  <- fit$Y.dat[cells_mask]
    Y0_chk <- Y_chk - fit$eff[cells_mask]
    n_bad_Y  <- sum(!is.na(Y_chk)  & Y_chk  <= 0)
    n_bad_Y0 <- sum(!is.na(Y0_chk) & Y0_chk <= 0)
    if (n_bad_Y + n_bad_Y0 > 0L) {
        min_Y  <- if (n_bad_Y  > 0L) min(Y_chk[!is.na(Y_chk)],   na.rm = TRUE) else NA_real_
        min_Y0 <- if (n_bad_Y0 > 0L) min(Y0_chk[!is.na(Y0_chk)], na.rm = TRUE) else NA_real_
        stop(sprintf(
            "log.att requires Y > 0 and Y0_hat > 0 in all treated cells.\n  Found %d cell(s) with Y <= 0 (min Y = %s) and %d cell(s) with Y0_hat <= 0 (min Y0_hat = %s).\n  log(Y) and log(Y0_hat) are undefined; silent dropping would bias the point estimate.\n\n  Fix: refit fect on a strictly-positive outcome, e.g.\n      data$Y_pos <- data$Y + (abs(min(data$Y)) + 1)\n      fit <- fect(Y_pos ~ D, ...)\n      estimand(fit, \"log.att\", \"event.time\")\n  Then back out the original-scale interpretation as needed.",
            n_bad_Y,  if (is.na(min_Y))  "NA" else sprintf("%.4f", min_Y),
            n_bad_Y0, if (is.na(min_Y0)) "NA" else sprintf("%.4f", min_Y0)
        ), call. = FALSE)
    }

    if (by == "event.time") {
        return(.compute_log_att_event_time(fit, conf.level, ci.method,
                                           vartype, direction, test))
    }

    .estimand_by_stop("log.att", by)
}


## Compute per-event-time log-ATT. Drops cells where either Y_obs or
## Y0_hat is non-positive (would give -Inf or NaN under log).
.compute_log_att_event_time <- function(fit, conf.level, ci.method,
                                         vartype, direction,
                                         test = "none") {

    mask_info <- .test_cell_mask(fit, test, direction)
    treated_mask <- mask_info$mask
    Tev          <- mask_info$Tev

    ets <- sort(unique(Tev[treated_mask]))
    if (length(ets) == 0) {
        stop("No cells satisfy test = \"", test, "\".", call. = FALSE)
    }

    nboots <- if (is.null(fit$eff.boot)) 0L else dim(fit$eff.boot)[3]
    Wm <- .po_agg_weights_or_null(fit)

    estimate <- numeric(length(ets))
    se_vec   <- rep(NA_real_, length(ets))
    ci_lo    <- rep(NA_real_, length(ets))
    ci_hi    <- rep(NA_real_, length(ets))
    n_cells  <- integer(length(ets))
    has_y    <- .po_has_outcome(fit)

    alpha <- 1 - conf.level
    probs <- c(alpha / 2, 1 - alpha / 2)

    for (k in seq_along(ets)) {
        et <- ets[k]
        cell_mask <- treated_mask & Tev == et

        eff_t <- fit$eff[cell_mask]
        Y_t   <- fit$Y.dat[cell_mask]
        Y0_t  <- Y_t - eff_t
        w_t   <- if (is.null(Wm)) NULL else Wm[cell_mask]

        ## Caller-level hard-stop in .estimand_log_att already guarantees
        ## all cells have Y > 0 and Y0_hat > 0; only NA filtering needed.
        ok <- !is.na(Y_t) & !is.na(Y0_t)
        n_cells[k] <- sum(ok)

        if (sum(ok) == 0L) {
            estimate[k] <- NA_real_
            next
        }

        log_diff <- log(Y_t[ok]) - log(Y0_t[ok])
        w_ok     <- if (is.null(w_t)) NULL else w_t[ok]
        estimate[k] <- .po_wmean(log_diff, w_ok)

        if (nboots > 0L && vartype != "none") {
            if (isTRUE(fit$vartype == "jackknife")) {
                ## Jackknife branch: column-drop masking for TT x (N-1) x N eff.boot.
                ## For each replicate j (unit j dropped), extract the surviving cells
                ## and compute per-replicate log-ATT using log(Y_j) - log(Y0_j).
                keep_cols <- seq_len(ncol(fit$D.dat))
                out <- .jack_left_out(fit)
                theta_j <- numeric(nboots)
                for (j in seq_len(nboots)) {
                    kcols      <- keep_cols[-out[j]]
                    cm_j_full  <- cell_mask[, kcols, drop = FALSE]
                    eff_j_v    <- .jack_effects(fit, cell_mask, j, out[j])
                    if (is.null(eff_j_v)) {
                        theta_j[j] <- NA_real_
                        next
                    }
                    Y_j        <- fit$Y.dat[, kcols, drop = FALSE][cm_j_full]
                    Y0_j_v     <- Y_j - eff_j_v
                    ok_j       <- !is.na(Y_j) & !is.na(Y0_j_v) &
                                  Y_j > 0 & Y0_j_v > 0
                    if (sum(ok_j) == 0L) {
                        theta_j[j] <- NA_real_
                    } else {
                        w_j <- if (is.null(Wm)) NULL else
                                   Wm[, kcols, drop = FALSE][cm_j_full][ok_j]
                        theta_j[j] <- .po_wmean(log(Y_j[ok_j]) - log(Y0_j_v[ok_j]),
                                                w_j)
                    }
                }
                theta_valid <- theta_j[is.finite(theta_j)]
                N_eff <- length(theta_valid)
                if (N_eff >= 2L) {
                    pseudo    <- nboots * estimate[k] - (nboots - 1) * theta_valid
                    se_vec[k] <- sqrt(var(pseudo) / N_eff)
                    z_q       <- stats::qnorm(1 - (1 - conf.level) / 2)
                    ci_lo[k]  <- estimate[k] - z_q * se_vec[k]
                    ci_hi[k]  <- estimate[k] + z_q * se_vec[k]
                }
            } else {
                ## Bootstrap / wild / parametric branch. Replicate b's
                ## columns are the units colnames.boot[[b]]: read its own
                ## copies of the point-level `ok` cells and pair each draw
                ## with the observed outcome of its source cell.
                ok_mask <- cell_mask
                ok_mask[cell_mask] <- ok
                ok_idx  <- which(ok_mask)          # same order as Y_t[ok]
                rcs <- lapply(seq_len(nboots), function(b) {
                    .po_replicate_cells(fit, ok_mask, b)
                })
                outs   <- lapply(seq_len(nboots), function(b) {
                    .po_replicate_outcomes(fit, rcs[[b]], b)
                })
                Y_all  <- unlist(lapply(outs, function(o) o$Y))
                Y0_all <- unlist(lapply(outs, function(o) o$Y0))
                W_all  <- if (is.null(Wm)) NULL else
                              unlist(lapply(rcs, function(rc) Wm[rc$orig]))
                rep_of <- rep(seq_len(nboots),
                              vapply(rcs, function(rc) length(rc$eff),
                                     integer(1)))
                src_of <- match(unlist(lapply(rcs, function(rc) rc$orig)),
                                ok_idx)

                ## Hard-error on cell-drop pathology (v2.4.2+).
                ##
                ## When a cell used in the point estimate has Y0_b <= 0 in
                ## a non-trivial fraction of bootstrap replicates, log(Y0_b)
                ## returns NaN and the per-replicate mean (na.rm = TRUE)
                ## silently averages over fewer cells in that replicate, breaking
                ## the basic bootstrap principle and contaminating the
                ## bootstrap distribution.
                ##
                ## Threshold: trigger when the WORST cell has Y0_b <= 0 in
                ## > 5% of replicates. Sub-threshold cells are tolerated
                ## (small dropping is benign at the bootstrap-distribution
                ## scale; >5% indicates a genuinely unstable cell that
                ## needs filtering or a different estimand).
                ##
                ## Share for cell c = (replicates in which some copy of c has
                ## Y0_b <= 0) / (replicates that contain c); each replicate
                ## counts once per cell however often it drew the unit.
                n_ok_cells   <- length(ok_idx)
                key_in       <- unique(rep_of * (n_ok_cells + 1) + src_of)
                n_total_reps <- tabulate(key_in %% (n_ok_cells + 1),
                                         nbins = n_ok_cells)
                nonpos       <- !is.na(Y0_all) & Y0_all <= 0
                key_bad      <- unique(rep_of[nonpos] * (n_ok_cells + 1) +
                                       src_of[nonpos])
                n_reps_per_cell <- tabulate(key_bad %% (n_ok_cells + 1),
                                            nbins = n_ok_cells)
                drop_frac  <- ifelse(n_total_reps > 0L,
                                     n_reps_per_cell / n_total_reps, 0)
                worst_idx  <- which.max(drop_frac)
                worst_frac <- drop_frac[worst_idx]
                if (length(worst_frac) && worst_frac > 0.05) {
                    same <- .po_same_cells(test, direction)
                    worst_Y0 <- Y0_t[ok][worst_idx]
                    stop(sprintf(
                        "log-ATT bootstrap is unreliable at event time %s.\n  The worst cell has Y0_hat = %.4f but %d of %d bootstrap replicates\n  (%.1f%%) have Y0_b <= 0 for it, so log(Y0_b) is undefined and the\n  per-replicate average silently drops the cell. This contaminates the\n  bootstrap distribution and yields meaningless inference.\n\n  Options:\n    1. Use a different estimand: %s\n       takes no logs\n    2. Get the point estimates alone:\n         estimand(fit, \"log.att\", \"event.time\"%s,\n                  vartype = \"none\")\n    3. Refit fect on the log of the outcome, or on log(Y + c) for some\n       c > 0, and use estimand(\"att\", ...)",
                        as.character(et), worst_Y0,
                        n_reps_per_cell[worst_idx], n_total_reps[worst_idx],
                        100 * worst_frac,
                        .po_same_att(test, direction), same
                    ), call. = FALSE)
                }

                log_diff_all <- log(Y_all) - log(Y0_all)
                logatt_b <- if (is.null(W_all)) {
                    vapply(
                        split(log_diff_all,
                              factor(rep_of, levels = seq_len(nboots))),
                        function(v) mean(v, na.rm = TRUE), numeric(1)
                    )
                } else {
                    vapply(
                        split(seq_along(log_diff_all),
                              factor(rep_of, levels = seq_len(nboots))),
                        function(ix) .po_wmean(log_diff_all[ix], W_all[ix]),
                        numeric(1)
                    )
                }
                logatt_b <- unname(logatt_b)
                logatt_b[is.nan(logatt_b)] <- NA_real_
                logatt_b[vapply(rcs, function(rc) any(rc$lost), NA)] <- NA_real_

                ## PARAMETRIC SHIFT (v2.4.2 fix)
                ## Note: log.att with parametric vartype requires strictly positive Y0_hat,
                ## which is only reachable when the outcome has been transformed (e.g. log(Y+c)).
                ## When reachable, eff.boot is H0-centered so logatt_b ≈ 0; the shift
                ## centers it at estimate[k] (the true log-ATT). The shift preserves sd().
                is_parametric <- isTRUE(fit$vartype == "parametric") ||
                                 isTRUE(vartype == "parametric")
                if (is_parametric) {
                    logatt_b <- logatt_b - mean(logatt_b, na.rm = TRUE) + estimate[k]
                }

                ## Cell-level jackknife on the per-cell log-diff vector.
                jack_v <- if (ci.method == "bca") {
                    .cell_jackknife("log.att", log_diff = log_diff, w = w_ok)
                } else NULL

                ci <- .compute_ci(estimate[k], logatt_b, ci.method, conf.level,
                                  jack = jack_v)
                se_vec[k] <- ci$se
                ci_lo[k]  <- ci$ci.lo
                ci_hi[k]  <- ci$ci.hi
            }
        }
    }

    used_vartype <- if (vartype == "none") "none"
                    else if (is.null(fit$vartype)) "bootstrap"
                    else fit$vartype

    data.frame(
        event.time = ets,
        estimate   = estimate,
        se         = se_vec,
        ci.lo      = ci_lo,
        ci.hi      = ci_hi,
        n_cells    = n_cells,
        vartype    = used_vartype,
        stringsAsFactors = FALSE
    )
}


## ---------------------------------------------------------------------------
## Internal helpers
## ---------------------------------------------------------------------------

## Aggregation weights of a fit made with W or W.agg, as a TT x N matrix on
## the fit's panel (like Y.dat); NULL for a fit made without them (equal
## weights; W.est alone weights only the model fit). Fits built before
## 2.4.7 have no W.agg slot; their weight matrix is the TT x N matrix stored
## under the name "W" (after the column-name slot of the same name).
.po_agg_weights_or_null <- function(fit) {
    W_mat <- fit[["W.agg", exact = TRUE]]
    if (is.null(W_mat) && isTRUE(fit[["W.in.agg", exact = TRUE]])) {
        TT <- nrow(fit$Y.dat)
        N  <- ncol(fit$Y.dat)
        cand <- Filter(function(z) is.matrix(z) && identical(dim(z), c(TT, N)),
                       fit[names(fit) == "W"])
        if (length(cand) > 0L) W_mat <- cand[[1L]]
    }
    W_mat
}

## Aggregation weights of a fit as a TT x N matrix (1 where unweighted).
.po_agg_weights <- function(fit, TT, N) {
    W_mat <- .po_agg_weights_or_null(fit)
    if (is.null(W_mat)) matrix(1, nrow = TT, ncol = N) else W_mat
}

## Mean of `v` weighted by `w` over the entries where both are available;
## with w = NULL the plain mean (na.rm = TRUE), as the unweighted estimands
## have always used. NA when no weight is left.
.po_wmean <- function(v, w = NULL) {
    if (is.null(w)) {
        return(mean(v, na.rm = TRUE))
    }
    ok <- !is.na(v) & !is.na(w)
    if (!any(ok) || sum(w[ok]) == 0) {
        return(NA_real_)
    }
    sum(v[ok] * w[ok]) / sum(w[ok])
}

## TRUE at the cells of the panel (as fit$Y.dat) that the fit used: rows with
## an outcome and all covariates. fit$Y.dat holds 0 at the others, and fit$eff
## is NA there.
.po_has_outcome <- function(fit) {
    !is.na(fit$I.dat) & fit$I.dat == 1
}

## Internal: the draws of bootstrap / parametric replicate b at the cells of
## `cell_mask`.
##
## `cell_mask` is a TT x N logical matrix in the coordinates of the fitted
## panel (fit$Y.dat). Replicate b is a refit on a resampled panel whose
## columns are the original units fit$colnames.boot[[b]], in that order (case
## bootstrap: the drawn units; parametric bootstrap: the treated units first,
## then the drawn controls). So fit$eff.boot[, k, b] belongs to unit
## colnames.boot[[b]][k], not to unit k, and the mask has to be mapped through
## that vector. A unit drawn k times contributes k copies of its cells; a unit
## that was not drawn contributes none.
##
## Returns list(eff, orig, lost): the replicate's draws at those cells; for each
## draw, the linear index of its source cell in the TT x N panel, which indexes
## fit$Y.dat, fit$D.dat, fit$W.agg, fit$T.on, ...; and whether the replicate
## lacks an effect that the fit has (it rests on one untreated unit, or the
## replicate has no untreated outcome in that period). An average that includes
## a lost cell is missing, as in the fit's own tables. For the cells of the mask
## whose effect rests on one untreated unit (fit$lone.cells) this holds in every
## replicate: one that did not draw them gets an entry without a value (pos is NA),
## unless `lone` is FALSE. Fits without colnames.boot
## (hand-built objects) use the identity mapping. The width seq_along(ids)
## skips the NA padding of cluster-bootstrap arrays (replicates of varying
## width). Not for jackknife fits, whose branches map columns themselves.
.po_replicate_cells <- function(fit, cell_mask, b, lone = TRUE) {
    TT  <- nrow(cell_mask)
    cbl <- fit$colnames.boot
    ids <- if (!is.null(cbl) && length(cbl) >= b && length(cbl[[b]]) > 0L) {
        as.integer(cbl[[b]])
    } else {
        seq_len(min(dim(fit$eff.boot)[2], ncol(cell_mask)))
    }
    m   <- cell_mask[, ids, drop = FALSE]              # TT x w, replicate order
    pos <- which(m)                                    # column-major in TT x w
    col <- (pos - 1L) %/% TT + 1L
    row <- (pos - 1L) %% TT + 1L
    eb  <- matrix(fit$eff.boot[, seq_along(ids), b],
                  nrow = dim(fit$eff.boot)[1])         # never drops to a vector
    orig <- (ids[col] - 1L) * TT + row
    eff  <- eb[pos]
    if (lone && !is.null(fit$lone.cells)) {
        add  <- setdiff(which(cell_mask & fit$lone.cells), orig)
        orig <- c(orig, add)
        pos  <- c(pos, rep(NA_integer_, length(add)))
        eff  <- c(eff, rep(NA_real_, length(add)))
    }
    list(eff = eff, orig = orig, pos = pos,
         lost = is.na(eff) & !is.na(fit$eff[orig]))
}


## Internal: the observed and the imputed untreated outcome (`Y`, `Y0`) that go
## with the draws `rc` of replicate b, for estimands that are not linear in the
## effect. Case bootstrap: a draw is the effect in a resample, and its outcome is
## the observed one. Parametric bootstrap: the outcomes are simulated without an
## effect (fit$Y.boot.tr, the treated units), so the effect of the fit is added
## to the draw and to the outcome. The observed outcome minus such a draw would
## be the level with the effect, not without it.
.po_replicate_outcomes <- function(fit, rc, b) {
    if (!identical(fit$vartype, "parametric") || isTRUE(fit$binary == 1)) {
        Y <- fit$Y.dat[rc$orig]
        return(list(Y = Y, Y0 = Y - rc$eff, eff = rc$eff))
    }
    if (is.null(fit$Y.boot.tr)) {
        stop("This fit does not store the simulated outcomes that the interval ",
             "needs. Refit it with this version of fect, or use ",
             "vartype = \"none\" for the estimates alone.", call. = FALSE)
    }
    sim <- fit$Y.boot.tr[, , b][rc$pos]
    eff <- fit$eff[rc$orig] + rc$eff
    list(Y = sim + fit$eff[rc$orig], Y0 = sim - rc$eff, eff = eff)
}


## Internal: per-replicate mean of the draws at the cells of `cell_mask`
## (one value per replicate in fit$eff.boot), weighted by `W` (a TT x N
## matrix; each draw takes the weight of its source cell) when given. A
## replicate that contains no cell of the mask (none of its units was drawn), or
## one whose effect it lacks, gives NA, which the SE / CI code ignores.
.po_replicate_att <- function(fit, cell_mask, W = NULL) {
    nboots <- dim(fit$eff.boot)[3]
    att_b <- vapply(seq_len(nboots), function(b) {
        rc <- .po_replicate_cells(fit, cell_mask, b)
        if (any(rc$lost)) return(NA_real_)
        .po_wmean(rc$eff, if (is.null(W)) NULL else W[rc$orig])
    }, numeric(1))
    att_b[is.nan(att_b)] <- NA_real_
    att_b
}


## Compute SE and (lo, hi) confidence-interval bounds from a bootstrap
## distribution `boot` (a numeric vector of replicate-level estimates),
## a point `estimate`, and a chosen `ci.method`.
##
## Supports five methods:
##   - "basic":     ci = (2*est - q_hi, 2*est - q_lo) [reflected]
##   - "percentile": ci = (q_lo, q_hi)
##   - "bc":        bias-corrected percentile (z0 only, no acceleration)
##                  ci = (q_{Phi(2*z0 + z_alpha/2)},
##                        q_{Phi(2*z0 + z_{1-alpha/2})})
##                  where z0 = Phi^-1(mean(boot < est)).
##   - "bca":       bias-corrected accelerated (Efron 1987 full BCa).
##                  Requires `jack` (a numeric vector of leave-one-out
##                  point estimates over the cells in the aggregation
##                  group) to compute the acceleration parameter.
##                  Cutoffs: a_lo = Phi(z0 + (z0+z_alpha/2) /
##                                          (1 - a*(z0+z_alpha/2)))
##                  Handles bootstrap-bias + bootstrap-skew jointly;
##                  default for ratio (aptt) and log (log.att) estimands
##                  where the bootstrap distribution is inherently
##                  skewed and bc alone degenerates at the boundary.
##   - "normal":    ci = est +/- z_{1-alpha/2} * SE   [Wald, symmetric]
##
## `jack` is the per-cell leave-one-out vector of within-group point
## estimates; required for "bca", ignored otherwise. The acceleration
## is a = sum((mean(jack) - jack)^3) / (6 * (sum(...^2))^1.5).
##
## Returns a list with elements `se`, `ci.lo`, `ci.hi`.
.compute_ci <- function(estimate, boot, ci.method, conf.level, jack = NULL) {
    alpha <- 1 - conf.level
    se    <- stats::sd(boot, na.rm = TRUE)

    if (ci.method == "normal") {
        z <- stats::qnorm(1 - alpha / 2)
        return(list(se    = se,
                    ci.lo = estimate - z * se,
                    ci.hi = estimate + z * se))
    }

    probs <- c(alpha / 2, 1 - alpha / 2)
    qs    <- stats::quantile(boot, probs = probs, na.rm = TRUE)

    if (ci.method == "percentile") {
        return(list(se = se, ci.lo = unname(qs[1]), ci.hi = unname(qs[2])))
    }
    if (ci.method == "basic") {
        return(list(se    = se,
                    ci.lo = 2 * estimate - unname(qs[2]),
                    ci.hi = 2 * estimate - unname(qs[1])))
    }
    if (ci.method == "bc") {
        valid <- !is.na(boot)
        if (sum(valid) == 0L) {
            return(list(se = NA_real_, ci.lo = NA_real_, ci.hi = NA_real_))
        }
        ## z0 = bias correction = Phi^-1(P(boot < estimate))
        p_below <- mean(boot[valid] < estimate)
        ## Clamp to avoid +/-Inf at the boundaries
        p_below <- pmin(pmax(p_below, 1e-6), 1 - 1e-6)
        z0      <- stats::qnorm(p_below)
        z_lo    <- stats::qnorm(alpha / 2)
        z_hi    <- stats::qnorm(1 - alpha / 2)
        a_lo    <- stats::pnorm(2 * z0 + z_lo)
        a_hi    <- stats::pnorm(2 * z0 + z_hi)
        bc_qs   <- stats::quantile(boot, probs = c(a_lo, a_hi), na.rm = TRUE)
        ## Same robustness fallback as bca (see comment in the bca block):
        ## when z0 hits the clamp the bc cutoffs collapse or shift off the
        ## estimate. Normal CI is the safe replacement.
        ci_lo_bc <- unname(bc_qs[1])
        ci_hi_bc <- unname(bc_qs[2])
        is_degenerate <- abs(ci_hi_bc - ci_lo_bc) < 1e-10
        is_uncovered  <- (estimate < ci_lo_bc) || (estimate > ci_hi_bc)
        if (is_degenerate || is_uncovered) {
            z <- stats::qnorm(1 - alpha / 2)
            return(list(se    = se,
                        ci.lo = estimate - z * se,
                        ci.hi = estimate + z * se))
        }
        return(list(se = se, ci.lo = ci_lo_bc, ci.hi = ci_hi_bc))
    }
    if (ci.method == "bca") {
        if (is.null(jack)) {
            stop("ci.method = \"bca\" requires the per-cell jackknife ",
                 "vector via the `jack` argument; the caller must compute ",
                 "leave-one-out within-group estimates and pass them.",
                 call. = FALSE)
        }
        valid <- !is.na(boot)
        jack_valid <- !is.na(jack)
        if (sum(valid) == 0L) {
            return(list(se = NA_real_, ci.lo = NA_real_, ci.hi = NA_real_))
        }
        ## Fall back to bc when the cell-level jackknife is degenerate
        ## (e.g., only one treated cell contributing at this event time:
        ## leave-one-out yields an empty vector; the .cell_jackknife()
        ## helper returns rep(NA, n) at n < 2). bc only needs the
        ## bootstrap distribution, so it stays well-defined wherever
        ## sum(valid) > 0. This fallback fires on the staggered tails
        ## of event-time series where event.time t is only reached by
        ## a single treated unit; without it the user sees missing CI
        ## bands on the plot at the extreme event-times.
        if (sum(jack_valid) < 2L) {
            return(.compute_ci(estimate, boot, "bc", conf.level,
                               jack = NULL))
        }
        ## z0: bias correction
        p_below <- mean(boot[valid] < estimate)
        p_below <- pmin(pmax(p_below, 1e-6), 1 - 1e-6)
        z0      <- stats::qnorm(p_below)
        ## a: acceleration via cell-level jackknife
        jack_v   <- jack[jack_valid]
        jack_bar <- mean(jack_v)
        dev      <- jack_bar - jack_v
        num      <- sum(dev^3)
        den      <- 6 * (sum(dev^2))^1.5
        a        <- if (den > 1e-12) num / den else 0
        ## BCa cutoffs: handles z0 -> +/- inf via the (1 - a*z) denominator
        z_lo  <- stats::qnorm(alpha / 2)
        z_hi  <- stats::qnorm(1 - alpha / 2)
        adjust <- function(z_q) {
            denom <- 1 - a * (z0 + z_q)
            ## Guard against a*(z0+z_q) -> 1 (denom -> 0); fall back to bc.
            if (abs(denom) < 1e-8) {
                return(stats::pnorm(2 * z0 + z_q))
            }
            stats::pnorm(z0 + (z0 + z_q) / denom)
        }
        a_lo  <- adjust(z_lo)
        a_hi  <- adjust(z_hi)
        bca_qs <- stats::quantile(boot, probs = c(a_lo, a_hi), na.rm = TRUE)
        ## Robustness fallback to normal CI when bca produces a pathological
        ## interval: (a) both cutoffs collapse to the same bootstrap quantile
        ## (degenerate; happens when z0 hits the clamp at +-qnorm(1e-6)),
        ## or (b) the interval shifts entirely off the point estimate
        ## (happens with heavily skewed bootstraps at small B). bca is
        ## mathematically valid in both cases but the resulting visual is
        ## misleading on per-event-time plots. Normal CI is centered at
        ## estimate by construction so it always covers, and it uses the
        ## already-computed bootstrap SE.
        ci_lo_bca <- unname(bca_qs[1])
        ci_hi_bca <- unname(bca_qs[2])
        is_degenerate <- abs(ci_hi_bca - ci_lo_bca) < 1e-10
        is_uncovered  <- (estimate < ci_lo_bca) || (estimate > ci_hi_bca)
        if (is_degenerate || is_uncovered) {
            z <- stats::qnorm(1 - alpha / 2)
            return(list(se    = se,
                        ci.lo = estimate - z * se,
                        ci.hi = estimate + z * se))
        }
        return(list(se = se, ci.lo = ci_lo_bca, ci.hi = ci_hi_bca))
    }
    stop("Unknown ci.method = \"", ci.method, "\".", call. = FALSE)
}


## Compute the per-cell jackknife vector for a within-group functional T.
## For aptt: T(eff, Y0) = mean(eff) / mean(Y0). leave-one-out:
##   theta_jack[i] = mean(eff[-i]) / mean(Y0[-i])
## For log.att: T(Y, Y0) = mean(log(Y) - log(Y0)). leave-one-out:
##   theta_jack[i] = mean(log(Y[-i]) - log(Y0[-i]))
## For att (level): T = mean(eff). theta_jack[i] = mean(eff[-i]).
##
## Used for the BCa acceleration parameter without requiring model refits
## (the influence is computed at the aggregation step, holding the model
## fixed). This is the standard practice for BCa when leave-one-unit-out
## refits are too expensive.
.cell_jackknife <- function(type, ...) {
    args <- list(...)
    w <- args$w
    if (!is.null(w)) {
        ## Weighted leave-one-out means (the weighted estimands):
        ##   (sum(w * v) - w_i * v_i) / (sum(w) - w_i)
        loo <- function(v) {
            n <- length(v)
            if (n < 2L) return(rep(NA_real_, n))
            (sum(w * v, na.rm = TRUE) - w * v) / (sum(w, na.rm = TRUE) - w)
        }
        if (type == "aptt")    return(loo(args$eff) / loo(args$Y0))
        if (type == "log.att") return(loo(args$log_diff))
        if (type == "att")     return(loo(args$eff))
        stop("Unknown jackknife type = \"", type, "\".", call. = FALSE)
    }
    if (type == "aptt") {
        eff <- args$eff; Y0 <- args$Y0
        n   <- length(eff)
        if (n < 2L) return(rep(NA_real_, n))
        sum_eff <- sum(eff, na.rm = TRUE)
        sum_Y0  <- sum(Y0,  na.rm = TRUE)
        ## leave-one-out means: (sum - eff_i) / (n - 1)
        num <- (sum_eff - eff) / (n - 1)
        den <- (sum_Y0  - Y0)  / (n - 1)
        return(num / den)
    }
    if (type == "log.att") {
        ld <- args$log_diff
        n  <- length(ld)
        if (n < 2L) return(rep(NA_real_, n))
        ## leave-one-out mean of log_diff
        sum_ld <- sum(ld, na.rm = TRUE)
        return((sum_ld - ld) / (n - 1))
    }
    if (type == "att") {
        eff <- args$eff
        n   <- length(eff)
        if (n < 2L) return(rep(NA_real_, n))
        sum_eff <- sum(eff, na.rm = TRUE)
        return((sum_eff - eff) / (n - 1))
    }
    stop("Unknown jackknife type = \"", type, "\".", call. = FALSE)
}


## Build the cell-level base mask for a given test (none / placebo /
## carryover) and direction. Returns a list with `mask` (logical
## matrix matching shape(fit$D.dat)) and `Tev` (the relevant event-
## time matrix from fit$T.on or fit$T.off).
##
## test = "none":      treated post-treatment cells (the default ATT
##                     surface): D.dat == 1 with non-NA Tev.
## test = "placebo":   pre-treatment cells masked during the placebo
##                     fit, identified by Tev within fit$placebo.period.
##                     Requires fit$placeboTest == TRUE.
## test = "carryover": early post-reversal cells masked during the
##                     carryover fit, identified by Tev within
##                     fit$carryover.period (Tev = T.off). Requires
##                     fit$carryoverTest == TRUE and hasRevs.
##
## v2.4.3+ (closes issue #131, ajunquera).
.test_cell_mask <- function(fit, test, direction) {

    Tev <- if (direction == "on") fit$T.on else fit$T.off
    if (is.null(Tev)) {
        stop("direction = \"", direction, "\" requested, but fit$T.",
             direction, " is NULL.", call. = FALSE)
    }

    if (test == "none") {
        return(list(
            mask = !is.na(fit$D.dat) & fit$D.dat == 1 & !is.na(Tev),
            Tev  = Tev
        ))
    }

    if (test == "placebo") {
        if (!isTRUE(as.logical(fit$placeboTest)) ||
            is.null(fit$placebo.period)) {
            stop("test = \"placebo\" requires the fit to have been run ",
                 "with placeboTest = TRUE. The placebo estimand is only ",
                 "meaningful when the placebo cells were masked from the ",
                 "fit (out-of-sample predictions); a standard fit's ",
                 "pre-treatment residuals are in-sample and would not be ",
                 "an honest credibility check. Refit with: ",
                 "fect(..., placeboTest = TRUE, placebo.period = c(L, R)).",
                 call. = FALSE)
        }
        pp <- fit$placebo.period
        if (length(pp) == 1L) pp <- c(pp, pp)
        return(list(
            mask = !is.na(Tev) & Tev >= pp[1] & Tev <= pp[2],
            Tev  = Tev
        ))
    }

    if (test == "carryover") {
        if (!isTRUE(as.logical(fit$carryoverTest)) ||
            is.null(fit$carryover.period)) {
            stop("test = \"carryover\" requires the fit to have been run ",
                 "with carryoverTest = TRUE. The carryover estimand is ",
                 "only meaningful when the early post-reversal cells were ",
                 "masked from the fit (out-of-sample predictions). Refit ",
                 "with: fect(..., carryoverTest = TRUE, ",
                 "carryover.period = c(L, R)).",
                 call. = FALSE)
        }
        if (!isTRUE(fit$hasRevs == 1)) {
            stop("test = \"carryover\" requires a panel with treatment ",
                 "reversals (fit$hasRevs == 1).", call. = FALSE)
        }
        cp <- fit$carryover.period
        if (length(cp) == 1L) cp <- c(cp, cp)
        return(list(
            mask = !is.na(Tev) & Tev >= cp[1] & Tev <= cp[2],
            Tev  = Tev
        ))
    }

    stop("Unknown test = \"", test, "\".", call. = FALSE)
}


## Apply a `cells` filter (NULL, logical, or one-sided formula/function)
## against a long-form data frame. Returns the filtered data frame.
.apply_cells_filter <- function(df, cells) {
    if (is.null(cells)) return(df)

    if (is.logical(cells)) {
        if (length(cells) != nrow(df)) {
            stop(
                "cells: logical filter has length ", length(cells),
                " but data has ", nrow(df), " rows.",
                call. = FALSE
            )
        }
        return(df[cells & !is.na(cells), , drop = FALSE])
    }

    if (inherits(cells, "formula")) {
        if (length(cells) != 2L) {
            stop("cells: formula must be one-sided (e.g., `~ event.time > 0`).",
                 call. = FALSE)
        }
        ## Free variables in the formula (e.g. `~ event.time <= k` written
        ## inside a function that defines k) resolve in the environment the
        ## formula was created in, not in this helper's caller.
        enclos <- environment(cells)
        if (is.null(enclos)) enclos <- parent.frame()
        mask <- eval(cells[[2]], envir = df, enclos = enclos)
        if (!is.logical(mask) || length(mask) != nrow(df)) {
            stop("cells: formula must evaluate to a logical vector of ",
                 "length nrow(data).", call. = FALSE)
        }
        return(df[mask & !is.na(mask), , drop = FALSE])
    }

    if (is.function(cells)) {
        mask <- cells(df)
        if (!is.logical(mask) || length(mask) != nrow(df)) {
            stop("cells: function must return a logical vector of ",
                 "length nrow(data).", call. = FALSE)
        }
        return(df[mask & !is.na(mask), , drop = FALSE])
    }

    stop("cells must be NULL, a logical vector, a one-sided formula, ",
         "or a function.", call. = FALSE)
}
