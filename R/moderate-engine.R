## Effect modification with a moderator: the first-stage engine.
##
## fect(..., moderator = "M") fits its model through the cfe backend (a
## moderator-by-period index column, or Z = M for a continuous moderator).
## fect_moderate(), fect_pb() and fect_cm() refit the same first stage many
## times (held-out periods, bootstrap draws). They use the exact
## least-squares solver below, which solves the normal equations of
##
##   Y_it(0) = alpha_i + lambda_t(M_i) + X_it' beta + e_it
##
## on the fit cells, after removing the unit effects (Frisch-Waugh). The
## period effects lambda_t(M) are one of:
##   common      : lambda_t                    (period dummies)
##   specific    : lambda_t(m) for each level  (moderator-by-period dummies)
##   linear      : lambda_t + M * gamma_t      (continuous moderator)
## The cfe fit iterates to fect's tol; this solver has no iteration, so its
## gaps are those of the paper's code of record to machine precision.
##
## A cell list `cl` holds one entry per observed unit-period:
##   u (unit index 1..N), t (period index 1..TT), y, D (0/1),
##   g (moderator group 1..G, discrete), m (moderator value, numeric),
##   X (matrix or NULL), N, TT, G.

## Within-group sums of products. For entries (grp, col, val) and a weight
## w per group, returns the K x K matrix
##   sum_g w_g sum_{a, b in g} val_a val_b e_{col_a} e_{col_b}'.
## Two routes with the same result: all pairs within a group, or a dense
## group-by-column matrix S and crossprod(S * sqrt(w)). The cheaper one runs.
.mod_pair_sums <- function(grp, col, val, K, w = NULL, NG = max(grp)) {
    if (length(grp) == 0L) return(matrix(0, K, K))
    if (is.null(w)) w <- rep(1, NG)
    len <- tabulate(grp, nbins = NG)
    cost.pairs <- sum(as.numeric(len)^2)
    cost.dense <- as.numeric(NG) * K * K / 4
    if (cost.dense < cost.pairs && as.numeric(NG) * K < 2e8) {
        key <- (as.numeric(col) - 1) * NG + grp
        s <- rowsum(val, key, reorder = FALSE)
        S <- matrix(0, NG, K)
        S[as.numeric(rownames(s))] <- s
        return(crossprod(S * sqrt(w)))
    }
    o <- order(grp)
    grp <- grp[o]; col <- col[o]; val <- val[o]
    len <- len[len > 0]
    start <- cumsum(c(1L, len[-length(len)]))
    ln <- rep(len, len)
    a <- rep.int(seq_along(grp), ln)
    b <- sequence(ln, from = rep(start, len))
    key <- (col[a] - 1) * K + col[b]
    s <- rowsum(val[a] * val[b] * w[grp[a]], key, reorder = FALSE)
    out <- matrix(0, K, K)
    out[as.numeric(rownames(s))] <- s
    out
}

## The period-effect entries of every cell: a data frame-like list with the
## cell index, the column and the value. Columns 1..K. The reference
## columns (one per moderator group, or one period) are left out, since the
## unit effects absorb them.
.mod_entries <- function(cl, fit, period.fx) {
    n <- length(cl$y)
    TT <- cl$TT
    tfit <- cl$t[fit]
    if (period.fx == "common") {
        tref <- min(tfit)
        col <- cl$t
        keep <- col != tref
        return(list(cell = which(keep), col = col[keep], val = rep(1, sum(keep)), K = TT))
    }
    if (period.fx == "specific") {
        G <- cl$G
        tref <- vapply(seq_len(G), function(g) {
            tt <- tfit[cl$g[fit] == g]
            if (length(tt)) min(tt) else 0L
        }, integer(1))
        col <- (cl$g - 1L) * TT + cl$t
        keep <- cl$t != tref[cl$g]
        return(list(cell = which(keep), col = col[keep], val = rep(1, sum(keep)), K = G * TT))
    }
    ## linear in M: period dummies and period dummies times M. The
    ## reference is the first period of the grid (as in the paper's code):
    ## with M's main effect, a period without fit cells is then resolved
    ## the same way (the later collinear column, M's main effect, drops)
    tref <- min(cl$t)
    keep <- cl$t != tref
    idx <- which(keep)
    ## M is centred (over all cells): the same model, better conditioned,
    ## and a period without fit cells gets the paper code's value
    mc <- cl$m - (if (is.null(cl$mcenter)) mean(cl$m) else cl$mcenter)
    list(cell = c(idx, idx), col = c(cl$t[idx], TT + cl$t[idx]),
         val = c(rep(1, length(idx)), mc[idx]), K = 2L * TT)
}

## Gaps y - Yhat(0) for every cell, from a first stage fitted on the cells
## in `fit` (logical). NA for a cell whose unit has no fit cell, and for a cell
## in a period whose effect the fit cells cannot estimate (with effects linear
## in M only with `drop`). Returns the gaps, with attributes
## "coef" and "rank.deficient".
.mod_gaps <- function(cl, fit, period.fx, Xmain = NULL, drop = FALSE) {
    fit <- fit & !is.na(cl$y)
    if (period.fx == "specific" && (isTRUE(cl$vary) || cl$G * cl$TT > 2000)) {
        return(.mod_gaps_fixest(cl, fit, Xmain))
    }
    X <- cl$X
    if (!is.null(Xmain)) X <- if (is.null(X)) Xmain else cbind(X, Xmain)
    if (!any(fit)) return(rep(NA_real_, length(cl$y)))
    ent <- .mod_entries(cl, fit, period.fx)
    K <- ent$K
    ## entries of fit cells
    ef <- fit[ent$cell]
    fc <- ent$cell[ef]; fcol <- ent$col[ef]; fval <- ent$val[ef]
    u <- cl$u
    NU <- cl$N
    nu <- tabulate(u[fit], nbins = NU)
    winv <- ifelse(nu > 0, 1 / nu, 0)
    y <- cl$y
    ## Z'Z (within cells) minus Z'PZ (within units)
    ZZ <- .mod_pair_sums(fc, fcol, fval, K, NG = length(y))
    ZPZ <- .mod_pair_sums(u[fc], fcol, fval, K, w = winv, NG = NU)
    A11 <- ZZ - ZPZ
    ## Z'y and Z'Py
    Sy <- numeric(NU)
    sy <- rowsum(y[fit], u[fit])
    Sy[as.integer(rownames(sy))] <- sy
    b1 <- numeric(K)
    s1 <- rowsum(fval * (y[fc] - Sy[u[fc]] * winv[u[fc]]), fcol)
    b1[as.integer(rownames(s1))] <- s1
    p <- if (is.null(X)) 0L else ncol(X)
    if (p > 0) {
        Xf <- X[fit, , drop = FALSE]
        SX <- matrix(0, NU, p)
        sx <- rowsum(Xf, u[fit])
        SX[as.integer(rownames(sx)), ] <- sx
        A22 <- crossprod(Xf) - crossprod(SX * sqrt(winv))
        Xd <- X[fc, , drop = FALSE] - SX[u[fc], , drop = FALSE] * winv[u[fc]]
        A12 <- matrix(0, K, p)
        s12 <- rowsum(fval * Xd, fcol)
        A12[as.integer(rownames(s12)), ] <- s12
        b2 <- as.vector(crossprod(Xf, y[fit]) - crossprod(SX, Sy * winv))
        A <- rbind(cbind(A11, A12), cbind(t(A12), A22))
        b <- c(b1, b2)
    } else {
        A <- A11
        b <- b1
    }
    ## columns with no fit entries (or reference columns), and columns the
    ## unit effects absorb, are dropped: each column's demeaned sum of squares
    ## is compared with its own raw sum of squares, so the scale of a
    ## covariate does not matter
    rawd <- c(diag(ZZ), if (p > 0) colSums(Xf^2) else NULL)
    keep <- rawd > 0 & diag(A) > 1e-10 * rawd
    coef <- numeric(length(b))
    if (any(keep)) {
        ## scale to unit diagonal, then a pivoted QR: a column that is a
        ## linear combination of earlier ones gets a zero coefficient (as
        ## lm() does with the demeaned design)
        sc <- 1 / sqrt(diag(A)[keep])
        Ak <- A[keep, keep, drop = FALSE] * outer(sc, sc)
        q <- qr(Ak, tol = 1e-10)
        ck <- qr.coef(q, b[keep] * sc) * sc
        ck[is.na(ck)] <- 0
        coef[keep] <- ck
        rank.def <- q$rank < sum(keep)
    } else {
        rank.def <- FALSE
    }
    ## fitted period part for every cell
    lin <- numeric(length(y))
    contrib <- ent$val * coef[ent$col]
    s <- rowsum(contrib, ent$cell)
    lin[as.integer(rownames(s))] <- s
    if (p > 0) lin <- lin + as.vector(X %*% coef[K + seq_len(p)])
    r <- y - lin
    alpha <- rep(NA_real_, NU)
    ra <- rowsum(r[fit], u[fit])
    alpha[as.integer(rownames(ra))] <- ra / nu[as.integer(rownames(ra))]
    gap <- r - alpha[u]
    if (period.fx != "linear" || drop) {
        gap[!.mod_supported(cl, fit, period.fx)] <- NA_real_
    }
    attr(gap, "rank.deficient") <- rank.def
    gap
}

## Event time in the paper's convention, from the treatment path of each
## unit on the period grid: s = 1, 2, ... in a spell (counted from the
## spell's start), s = -1, -2, ... for untreated periods before the next
## spell's start. A unit's periods after its last spell, or a never-treated
## unit's periods, get NA. A spell that starts in the first observed period
## of a unit has no pre-period. Gaps in the period grid count as periods.
.mod_event_time <- function(cl) {
    n <- length(cl$u)
    rel <- rep(NA_integer_, n)
    o <- order(cl$u, cl$t)
    u <- cl$u[o]; t <- cl$t[o]; D <- cl$D[o]
    ## spell starts: treated, and the previous row of the unit is untreated
    ## at the previous period
    prevsame <- c(FALSE, u[-1] == u[-n])
    prevD <- c(NA, D[-n])
    prevt <- c(NA, t[-n])
    start <- D == 1 & prevsame & !is.na(prevD) & prevD == 0
    ## post: distance to the most recent start within the unit
    st.t <- ifelse(start, t, NA_integer_)
    last.start <- .mod_fill_forward(st.t, u)
    post <- D == 1 & !is.na(last.start)
    ## a treated row belongs to the spell begun at last.start only if no
    ## untreated row of the unit lies between: guaranteed because a new
    ## spell would have its own start (a spell begun before the data has
    ## no start and is caught by the untreated-row check below)
    unt.t <- ifelse(D == 0, t, NA_integer_)
    last.unt <- .mod_fill_forward(unt.t, u)
    post <- post & (is.na(last.unt) | last.unt < last.start)
    rel[o][post] <- (t - last.start + 1L)[post]
    ## pre: distance to the next start
    next.start <- rev(.mod_fill_forward(rev(st.t), rev(u)))
    pre <- D == 0 & !is.na(next.start)
    rel[o][pre] <- (t - next.start)[pre]
    rel
}

.mod_fill_forward <- function(x, grp) {
    ## carry the last non-NA value forward within groups (rows sorted by grp)
    n <- length(x)
    if (n == 0) return(x)
    idx <- ifelse(is.na(x), 0L, seq_len(n))
    ## reset at group starts
    newg <- c(TRUE, grp[-1] != grp[-n])
    blk <- cumsum(newg)
    cm <- stats::ave(idx, blk, FUN = cummax)
    out <- rep(NA, n)
    out[cm > 0] <- x[cm[cm > 0]]
    out
}

## The cells as TT x N matrices, for the rules that fect() uses: `v` the period
## (for moderator-specific effects, period and moderator group), `use` the fit
## cells, `at` the place of each cell.
.mod_level <- function(cl, fit, period.fx) {
    at  <- cbind(cl$t, cl$u)
    v   <- matrix(NA_integer_, cl$TT, cl$N)
    use <- matrix(FALSE, cl$TT, cl$N)
    v[at] <- as.integer(if (period.fx == "specific") (cl$g - 1L) * cl$TT + cl$t else cl$t)
    use[at] <- fit & !is.na(cl$y)
    list(v = v, use = use, at = at)
}

## Which cells lie in a period whose effect the first stage can estimate: the
## period (and moderator group, for moderator-specific effects) has fit cells
## that connect it to the cell's unit (.fect_identified()) or, for effects linear
## in M, fit cells with at least two distinct moderator values.
.mod_supported <- function(cl, fit, period.fx) {
    if (period.fx == "linear") {
        fit <- fit & !is.na(cl$y)
        nd <- tapply(cl$m[fit], cl$t[fit], function(v) length(unique(v)))
        return(as.character(cl$t) %in% names(nd)[nd >= 2])
    }
    l <- .mod_level(cl, fit, period.fx)
    .fect_identified(l$use, l$v, TRUE, l$use)[l$at] == 1L
}

## The number of target cells whose period effect the first stage cannot
## estimate. For effects linear in M their gaps rest on the reference value
## of that period effect, unless they are dropped; otherwise they are NA. With
## `unlinked`, only the cells in a period (and moderator group) with fit cells,
## none of which connects it to the cell's unit.
.mod_unsupported <- function(cl, fit, target, period.fx, unlinked = FALSE) {
    out <- target & !.mod_supported(cl, fit, period.fx)
    if (unlinked) {
        if (period.fx == "linear") return(0L)
        l <- .mod_level(cl, fit, period.fx)
        out <- out & l$v[l$at] %in% l$v[l$use]
    }
    sum(out)
}

## Moderator-specific period effects with many moderator-by-period cells,
## or a moderator that varies within units: fixest absorbs the unit and the
## moderator-by-period effects (same model; fixest's demeaning tolerance)
.mod_gaps_fixest <- function(cl, fit, Xmain = NULL) {
    X <- cl$X
    if (!is.null(Xmain)) X <- if (is.null(X)) Xmain else cbind(X, Xmain)
    gt <- (cl$g - 1L) * cl$TT + cl$t
    df <- data.frame(y = cl$y, u = cl$u, gt = gt)
    if (!is.null(X)) {
        colnames(X) <- paste0("x", seq_len(ncol(X)))
        df <- cbind(df, X)
        fml <- stats::as.formula(paste("y ~", paste(colnames(X), collapse = " + "), "| u + gt"))
    } else {
        fml <- y ~ 1 | u + gt
    }
    m <- fixest::feols(fml, df[fit, , drop = FALSE], fixef.rm = "none", notes = FALSE,
                       warn = FALSE, nthreads = 1)
    fe <- fixest::fixef(m, notes = FALSE)
    pred <- unname(fe$u[match(as.character(df$u), names(fe$u))] +
                       fe$gt[match(as.character(df$gt), names(fe$gt))])
    if (!is.null(X)) {
        b <- stats::coef(m)
        b[is.na(b)] <- 0
        pred <- pred + as.vector(X[, names(b), drop = FALSE] %*% b)
    }
    pred[!.mod_supported(cl, fit, "specific")] <- NA_real_
    cl$y - pred
}
