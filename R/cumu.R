##---------------------------------------##
## Cumulative treatment effect           ##
##---------------------------------------##
att.cumu <- function(x, ## a fect object
                     period = NULL, ## range, length = 2
                     weighted = FALSE, ## FALSE: running sum of the per-period ATTs; TRUE: count-weighted (pre-2.4.7)
                     alpha = 0.05,
                     type = "on", ## switch on or switch off
                     plot = FALSE
                    ) {

    ## v2.4.0: soft-deprecated in favor of estimand(). Continues to work
    ## byte-identical to today; one-time-per-session message points
    ## users at the unified API. Removal not before v3.0.0. Suppressed
    ## when called internally from .compute_att_cumu_overall().
    .fect_deprecation_message_once("att.cumu")
    .fect_stop_if_conformal(x, "att.cumu()")

    end <- catt <- CI.lower <- CI.upper <- NULL
    no.window <- is.null(period)
    if (no.window) {
        times <- if (type == "off") x$time.off else x$time
        if (is.null(times)) stop("No switch-off effect.")
        period <- c(1, max(times))
    }

    if (length(period) != 2) {
        stop(" Length of \"period\" should equal 2.\n")
    }

    if(period[1] > period[2]){
        stop("period[1] should be smaller than period[2].\n")
    }

    if (!is.logical(weighted) || length(weighted) != 1L || is.na(weighted)) {
        stop("\"weighted\" must be TRUE or FALSE.", call. = FALSE)
    }

    ## start point
    se <- 0
    time <- x$time
    att <- x$att
    est.att <- x$est.att

    if (!is.null(est.att) && sum(abs(c(x$att.boot)),na.rm = TRUE) != 0) {
        se <- 1
    }

    if (type == "off") {
        time <- x$time.off
        att <- x$att.off
        est.att <- x$est.att.off
        if (is.null(time)) {
            stop("No switch-off effect.")
        }
    }

    p.start <- max(period[1], min(time))
    p.end <- min(period[2], max(time))
    if (p.start > p.end) {
        stop("The window from ", period[1], " to ", period[2], " holds no event ",
             "time of the fit, which has ", min(time), " to ", max(time), ".",
             call. = FALSE)
    }
    if (!no.window && (p.start > period[1] || p.end < period[2])) {
        message("The fit has event times from ", min(time), " to ", max(time),
                ", so the cumulative ATT is summed from ", p.start, " to ",
                p.end, ".")
    }

    pl <- p.end - p.start + 1 

    if(se == 0){
        cumu.att <- matrix(NA, pl, 3)
        cumu.att[1, c(1,2)] <- p.start
        first <- att[which(time == p.start)]
        if (length(first) == 1) cumu.att[1, 3] <- first
        colnames(cumu.att) <- c("start", "end", "catt")
    }
    else if (se == 1) {
        ## every row, the first included, from att.cumu.sub(), so all rows
        ## follow one interval rule (the one effect() uses). Before 2.4.7
        ## row 1 was copied from est.att, whose interval follows the fit's
        ## ci.method (normal by default), while the other rows of a
        ## bootstrap fit use the percentiles of the draws.
        cumu.att <- matrix(NA, pl, 7)
        colnames(cumu.att) <- c("start", "end", "catt", "S.E.", "CI.lower", "CI.upper", "p.value")
    }

    ## seq_len(pl): a one-period window (pl = 1) has only row 1 (before
    ## 2.4.7, 2:pl ran over 2 and 1 and stopped).
    for (i in seq_len(pl)) {
        if (se == 0 && i == 1) next
        cumu.att[i, ] <- att.cumu.sub(x, c(p.start, p.start + i - 1), weighted, alpha, type)
    }

    gap <- setdiff(seq(p.start, p.end), time[!is.na(att)])
    if (length(gap) > 0) {
        message("There is no estimate at event time ", paste(gap, collapse = ", "),
                ", so the cumulative ATT is NA from event time ", min(gap), " on.")
    }

    ## plot 
    if (plot == TRUE) {
        data <- as.data.frame(cumu.att)
        data <- data[, -1] ## remove the first column
        data <- rbind(0, data)

        lp.start <- p.start - 1

        data[1, 1] <- lp.start

        p <- ggplot(data)
        p <- p + geom_hline(yintercept = 0, colour="#FFFFFF", linewidth = 1)
        p <- p + geom_line(data = data, aes(end, catt), linewidth = 1.2)
        if (se == 1) {
            p <- p + geom_ribbon(data = data, aes(x = end, ymin = CI.lower, ymax = CI.upper), alpha = 0.2) 
        }

        p <- p + xlab("Relative Period") +  ylab("Estimated Cumulative Effects")

        suppressWarnings(print(p))
    }

    return(cumu.att)
}





att.cumu.sub <- function(x, ## a fect object
                         period, ## range, length = 2
                         weighted = FALSE, ## see att.cumu()
                         alpha = 0.05, 
                         type = "on" ## switch on or switch off
                        ) {
  
    if (length(period) != 2) {
        stop(" Length of \"period\" should equal 2.")
    }
    
    ## period length
    pl <- period[2] - period[1] + 1  
    se <- 0

    if (type == "on") {
        time <- x$time
        att <- x$att
        count <- x$count

        if (!is.null(x$est.att)) {
            se <- 1
            att.boot <- x$att.boot
            count.boot <- x$att.count.boot
        }
    } else {
        time <- x$time.off
        att <- x$att.off
        count <- x$count.off

        if (is.null(time)) {
            stop("No switch-off effect.")
        }

        if (!is.null(x$est.att.off)) {
            se <- 1
            att.boot <- x$att.off.boot
            count.boot <- x$att.off.count.boot
        }
    }


    att.pos <- which(time>=period[1]&time<=period[2])
    att <- att[att.pos]
    count <- count[att.pos]
    ok <- !is.na(att) & !is.na(count)   ## event times that enter the estimate
    ## without an estimate at one of the event times the sum is not known (for
    ## example a period that fect() dropped)
    if (!all(seq(period[1], period[2]) %in% time[att.pos][ok])) {
        result <- matrix(c(period, rep(NA_real_, if (se == 1) 5 else 1)), 1)
        colnames(result) <- c("start", "end", "cumulative att",
                              if (se == 1) c("S.E.", "CI.lower", "CI.upper", "p.value"))
        return(result)
    }
    rm.pos1 <- which(is.na(att))
    rm.pos2 <- which(is.na(count))
    if (NA %in% att | NA %in% count) {
        att <- att[-c(rm.pos1, rm.pos2)]
        count <- count[-c(rm.pos1, rm.pos2)]
    }
    if (weighted) {
        ## count-weighted: L times the mean over all treated cells of the
        ## window's L event times (fect's cumulative ATT before 2.4.7)
        catt <- sum(att*count*(length(count)/sum(count)))
    } else {
        ## running sum of the per-period ATTs
        catt <- sum(att)
    }


    if (se == 1) {
        ## drop = FALSE: a one-period window keeps its 1 x nboots shape
        ## (as.matrix() of the dropped row made it nboots x 1, so the
        ## replicate "sum" was the sum of all draws)
        att.boot <- att.boot[att.pos, , drop = FALSE]
        count.boot <- count.boot[att.pos, , drop = FALSE]
        
        nboots <- dim(att.boot)[2]
        catt.boot <- rep(NA, nboots)
        
        for (i in 1:nboots) {
            if (!weighted) {
                ## this replicate's running sum over the same event times;
                ## NA when it has no treated cell at one of them (dropped
                ## by the na.rm below)
                catt.boot[i] <- sum(att.boot[ok, i])
                next
            }
            att.sub <- att.boot[,i]
            count.sub <- count.boot[,i]
            ## a jackknife refit without the effect of a period (see
            ## .fect_mark_lost()) gives no cumulative effect either
            if (any(is.na(att.sub) & !is.na(count.sub) & count.sub > 0)) next
            rm.pos1 <- which(is.na(att.sub))
            rm.pos2 <- which(is.na(count.sub))
            if (NA %in% att.sub | NA %in% count.sub) {
                att.sub <- att.sub[-c(rm.pos1, rm.pos2)]
                count.sub <- count.sub[-c(rm.pos1, rm.pos2)]
            }
            catt.boot[i] <- sum(att.sub*count.sub*(length(count.sub)/sum(count.sub)))*(pl)/(length(count.sub))
        }

        if (isTRUE(x$vartype == "jackknife")) {
            ## Jackknife replicates are leave-one-unit-out estimates, not
            ## draws from the sampling distribution: their spread understates
            ## the SE about sqrt(N - 1)-fold, and their quantiles and signs
            ## are not a CI or a p-value. Use the jackknife SE (as for the
            ## fit's own SEs) with the normal approximation.
            catt.se <- .jackknife_se(catt, catt.boot)
            catt.ci <- catt + c(-1, 1) * stats::qnorm(1 - alpha / 2) * catt.se
            catt.p <- 2 * stats::pnorm(-abs(catt / catt.se))
        } else if (isTRUE(x$vartype == "parametric")) {
            ## Parametric draws are centred at 0 (simulated under no effect),
            ## so their quantiles are not a CI for catt and their signs are
            ## not a p-value. Use the normal approximation with their SE.
            catt.se <- sd(catt.boot, na.rm = TRUE)
            catt.ci <- catt + c(-1, 1) * stats::qnorm(1 - alpha / 2) * catt.se
            catt.p <- 2 * stats::pnorm(-abs(catt / catt.se))
        } else {
            catt.se <- sd(catt.boot, na.rm = TRUE)
            catt.ci <- quantile(catt.boot, c(alpha/2, 1 - alpha/2), na.rm = TRUE)
            catt.p <- get.pvalue(catt.boot)
        }
    }
  
    if (se == 0) {
        result <- t(matrix(c(period, catt)))
        colnames(result) <- c("start", "end", "cumulative att")
    } else { ## with uncertainties
        result <- t(matrix(c(period, catt, catt.se, catt.ci, catt.p)))
        colnames(result) <- c("start", "end", "cumulative att", "S.E.", "CI.lower", "CI.upper", "p.value")
    }
  
    return(result)
} 

## Jackknife standard error of `est` from its leave-one-unit-out replicates
## `reps` (Tukey's formula, as in jackknifed() in R/boot.R, which gives the
## fit's own jackknife SEs): the pseudo-values B * est - (B - 1) * reps over
## the finite replicates, B = length(reps); SE = sqrt(var(pseudo) / n), n the
## number of finite replicates. NA with fewer than two finite replicates.
.jackknife_se <- function(est, reps) {
    B <- length(reps)
    ok <- is.finite(reps)
    if (sum(ok) < 2L || !is.finite(est)) {
        return(NA_real_)
    }
    pseudo <- B * est - (B - 1) * reps[ok]
    sqrt(stats::var(pseudo) / sum(ok))
}

##############################
##   equivalence test       ##
##############################

## function to get two-sided p-values
get.pvalue <- function(vec) {
  if (all(is.na(vec))) return(NA_real_)
  if (NaN%in%vec|NA%in%vec) {
    nan.pos <- is.nan(vec)
    na.pos <- is.na(vec)
    pos <- c(which(nan.pos),which(na.pos))
    vec.a <- vec[-pos]
    a <- sum(vec.a >= 0)/(length(vec)-sum(nan.pos|na.pos)) * 2
    b <- sum(vec.a <= 0)/(length(vec)-sum(nan.pos|na.pos)) * 2  
  } else {
    a <- sum(vec >= 0)/length(vec) * 2
    b <- sum(vec <= 0)/length(vec) * 2  
  }
  return(min(as.numeric(min(a, b)),1))
}



