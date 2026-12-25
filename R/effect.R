## an auxiliary function for estimating cumulative or sub-group treatment effect based on fect

## 1. cumulative effect for a specified event window
## 2. averaging treatment effect in a sub-group

effect <- function(x, ## a fect object
                   cumu = TRUE, ## whether to calculate cumulative effect
                   id = NULL, ## units to be averaged on
                   period = NULL, ## event window
                   plot = FALSE,
                   count = TRUE,
                   xlab = NULL,
                   ylab = NULL,
                   main = NULL) {
  ## v2.4.0: soft-deprecated in favor of estimand(). Continues to work
  ## byte-identical to today; one-time-per-session message points users
  ## at the unified API. Removal not before v3.0.0. Suppressed when
  ## called internally from .compute_att_cumu_event_time().
  .fect_deprecation_message_once("effect")
  .fect_stop_if_conformal(x, "effect()")

  if (is.null(x$eff.boot)){
    stop("No bootstrap/jackknife results available. Choose keep.sims = TRUE in fect().")
  }
  if (x$hasRevs) {
    warning("Cumulative effects are not well-defined for panels with treatment reversals.")
    return() # Return NA
  }

  # Select units for analysis
  if (is.null(id)) {
    # If no specific units provided, select all treated units
    mask <- (colSums(x$D.dat) > 0)
  } else {
    # Otherwise, select specified units
    mask <- (colnames(x$eff) %in% id)
  }

  # Extract relevant matrices for selected units (drop = FALSE keeps a
  # single selected unit a TT x 1 matrix)
  eff <- x$eff[, mask, drop = FALSE]      # Treatment effects
  D <- x$D.dat[, mask, drop = FALSE]      # Treatment indicators
  I <- x$I.dat[, mask, drop = FALSE]      # Inclusion (non-missing) indicators
  # Inference type: the resolved vartype stored on the fit (every se = TRUE
  # fit has it). x$call$vartype is NULL when vartype was not typed (e.g.
  # gsynth's default parametric inference) and a symbol when it was passed
  # as a variable, so the call is only a fallback for fits without the slot.
  inference <- if (!is.null(x$vartype)) x$vartype else {
    v <- x$call$vartype
    if (is.character(v) && length(v) == 1L) v else "bootstrap"  # fect's default
  }
  method <- x$method        # Method

  # Get dimensions of data
  TT <- dim(eff)[1]  # Number of time periods
  N <- dim(eff)[2]   # Number of units

  # Replace NA values in treatment indicators with zeros
  if (sum(is.na(c(D))) > 0) {
    D[which(is.na(D))] <- 0
  }

  # Store original treatment matrix
  D.old <- D

  # Calculate cumulative treatment for determining time periods
  D <- apply(D, 2, function(vec) {
    cumsum(vec)
  })

  # Find minimum pre-treatment period across all units
  minT0 <- min(apply(D, 2, function(vec) {
    sum(vec == 0)
  }))

  # Restore original treatment matrix
  D <- D.old

  # Event times of a fit that dropped a period: its rows are then not
  # consecutive periods, so counting rows would give event times that are too
  # small. NULL when no period was dropped.
  T.on <- if (is.null(x$periods.all)) NULL else x$T.on

  # Set default period range if not provided
  period.raw <- c(1, if (is.null(T.on)) TT - minT0 else {
    max(1, T.on[, mask], na.rm = TRUE)
  })
  if (!is.null(period)) {
    # Validate user-provided period
    if (period[2] > period.raw[2]) {
      stop(paste("Ending period should not be greater than ", period.raw[2], sep = ""))
    }
  } else {
    period <- period.raw
  }

  # Aggregation weights of a fit made with W or W.agg (NULL otherwise): the
  # per-period ATTs are then weighted means, as fit$att is.
  W.agg <- .po_agg_weights_or_null(x)

  # Calculate cumulative average treatment effect
  catt <- getEffect(D, I, eff, cumu, period,
                    W = if (is.null(W.agg)) NULL else W.agg[, mask, drop = FALSE],
                    T.on = if (is.null(T.on)) NULL else T.on[, mask, drop = FALSE])

  # Initialize bootstrap results
  catt.boot <- NULL

  # Check if uncertainty estimates are available
  if (is.null(x$est.avg)) {
    cat("No uncertainty estimates.")
  } else {
    # Determine nboots from the 3D arrays
    if (!is.null(x$eff.boot) && length(dim(x$eff.boot)) == 3) {
      nboots <- dim(x$eff.boot)[3]
    } else {
      stop("eff.boot is not a valid 3D array. Ensure keep.sims = TRUE in fect().")
    }
    if (nboots == 0) {
      stop("All bootstrap iterations failed. Cannot compute cumulative effects.")
    }

    # Validate D.boot and I.boot exist with matching dimensions
    has.D.boot <- !is.null(x$D.boot) && length(dim(x$D.boot)) == 3 && dim(x$D.boot)[3] >= nboots
    has.I.boot <- !is.null(x$I.boot) && length(dim(x$I.boot)) == 3 && dim(x$I.boot)[3] >= nboots

    catt.boot <- matrix(NA, period[2] - period[1] + 1, nboots)

    # Calculate treatment effect for each bootstrap sample
    TT.boot <- dim(x$eff.boot)[1]
    for (i in 1:nboots) {
      # Real width of replicate i: a cluster bootstrap draws a varying
      # number of units, and the arrays are padded with NA columns beyond it.
      w <- if (!is.null(x$colnames.boot) && length(x$colnames.boot) >= i &&
               length(x$colnames.boot[[i]]) > 0L) {
        length(x$colnames.boot[[i]])
      } else {
        dim(x$eff.boot)[2]
      }
      # The units of replicate i, in its column order (fit$colnames.boot),
      # carry their weights with them.
      W.boot <- T.on.boot <- NULL
      if (!is.null(W.agg) || !is.null(T.on)) {
        ids <- if (!is.null(x$colnames.boot) && length(x$colnames.boot) >= i &&
                   length(x$colnames.boot[[i]]) > 0L) {
          as.integer(x$colnames.boot[[i]])
        } else {
          seq_len(w)
        }
        if (!is.null(W.agg)) W.boot <- W.agg[, ids, drop = FALSE]
        if (!is.null(T.on)) T.on.boot <- T.on[, ids, drop = FALSE]
      }
      # Extract bootstrap matrices (TT x w)
      if (has.D.boot) {
        D.boot <- matrix(x$D.boot[, seq_len(w), i], nrow = TT.boot)
        I.boot <- matrix(x$I.boot[, seq_len(w), i], nrow = TT.boot)
      } else {
        # Fallback: use original D.dat and I.dat (less accurate but prevents crash)
        D.boot <- x$D.dat
        I.boot <- x$I.dat
      }
      eff.boot <- matrix(x$eff.boot[, seq_len(w), i], nrow = TT.boot)

      # Select treated units in bootstrap sample
      if (is.null(id)){
        mask.boot <- (colSums(D.boot) > 0)
      } else {
        mask.boot <- (x$id[unlist(x$colnames.boot[i])] %in% id)
      }

      # Extract relevant matrices for selected units
      Itr.boot <- I.boot[, mask.boot]
      Dtr.boot <- D.boot[, mask.boot]
      eff.tr.boot <- eff.boot[, mask.boot]

      # Calculate treatment effect for this bootstrap sample
      catt.boot[, i] <- getEffect(
        as.matrix(Dtr.boot),
        as.matrix(Itr.boot),
        as.matrix(eff.tr.boot),
        cumu, period,
        W = if (is.null(W.boot)) NULL else as.matrix(W.boot[, mask.boot]),
        T.on = if (is.null(T.on.boot)) NULL else as.matrix(T.on.boot[, mask.boot]))
    }
  }

  # An average with a cell whose effect rests on one untreated unit has no
  # standard error: no draw shows that unit's error. These are the averages that
  # change when the effects of such cells do.
  if (!is.null(catt.boot) && !is.null(x$lone.cells)) {
    lone <- x$lone.cells[, mask, drop = FALSE]
    shifted <- getEffect(D, I, eff + lone * (1 + max(abs(eff), na.rm = TRUE)), cumu, period,
                         W = if (is.null(W.agg)) NULL else W.agg[, mask, drop = FALSE],
                         T.on = if (is.null(T.on)) NULL else T.on[, mask, drop = FALSE])
    catt.boot[which(shifted != catt), ] <- NA_real_
  }

  # Function to calculate p-values for non-parametric test
  get.pvalue <- function(vec) {
    if (NaN %in% vec | NA %in% vec) {
      # Handle NaN and NA values
      nan.pos <- is.nan(vec)
      na.pos <- is.na(vec)
      pos <- c(which(nan.pos), which(na.pos))
      vec.a <- vec[-pos]
      # Calculate two-sided p-values
      a <- sum(vec.a >= 0) / (length(vec) - sum(nan.pos | na.pos)) * 2
      b <- sum(vec.a <= 0) / (length(vec) - sum(nan.pos | na.pos)) * 2
    } else {
      # Calculate two-sided p-values for complete data
      a <- sum(vec >= 0) / length(vec) * 2
      b <- sum(vec <= 0) / length(vec) * 2
    }
    # Return minimum p-value, capped at 1
    return(min(as.numeric(min(a, b)), 1))
  }

  # Calculate confidence intervals and statistics if bootstrap results exist
  if (!is.null(catt.boot)) {
    # Check if inference method is jackknife
    is_jackknife <- !is.null(inference) && inference == "jackknife"
    is_parametric <- !is.null(inference) && inference == "parametric"

    # Standard errors. Jackknife replicates are leave-one-unit-out
    # estimates: use the jackknife SE (Tukey's formula, as for the fit's
    # own SEs). Bootstrap and parametric draws: their standard deviation.
    if (is_jackknife) {
      se.att <- vapply(seq_len(nrow(catt.boot)), function(k) {
        .jackknife_se(catt[k], catt.boot[k, ])
      }, numeric(1))
    } else {
      se.att <- apply(catt.boot, 1, function(vec) sd(vec, na.rm = TRUE))
    }

    # Calculate 95% confidence intervals
    if (is_jackknife || is_parametric) {
      # Normal critical value, as for fect's other jackknife and parametric
      # intervals (fit$est.att, fit$est.avg, att.cumu())
      z <- stats::qnorm(0.975)
      CI.att <- cbind(catt - z * se.att, catt + z * se.att)
    } else {
      # For bootstrap, use empirical quantiles
      CI.att <- t(apply(catt.boot, 1, function(vec) {
        quantile(vec, c(0.025, 0.975), na.rm = TRUE)
      }))
    }

    # Calculate p-values
    if (is_jackknife || is_parametric) {
      # Normal approximation, as for the intervals
      pvalue.att <- 2 * stats::pnorm(-abs(catt / se.att))
    } else {
      # For bootstrap, use empirical distribution
      pvalue.att <- apply(catt.boot, 1, get.pvalue)
    }
    # Combine results into a matrix
    est.catt <- cbind(catt, se.att, CI.att, pvalue.att)
    colnames(est.catt) <- c("ATT", "S.E.", "CI.lower", "CI.upper", "p.value")
    rownames(est.catt) <- period[1]:period[2]
  }

  # Plot
  if (plot) {
    # Create a data frame for plotting
    plot_data <- data.frame(
      time = as.numeric(rownames(est.catt)),
      catt = est.catt[, "ATT"],
      ci_lower = est.catt[, "CI.lower"],
      ci_upper = est.catt[, "CI.upper"]
    )

    # Add count data for the bar chart at the bottom
    time_range <- unique(plot_data$time)
    # Calculate treated units at each relative time point
    # First re-create the relative time matrix (similar to what getEffect does)
    D_rel <- D.old  # Start with original treatment matrix
    for (i in 1:ncol(D_rel)) {
      cumD <- cumsum(D_rel[, i])
      t0 <- sum(cumD == 0)  # Find time of first treatment
      if (t0 > 0) {  # Only process treated units
        D_rel[, i] <- 1:nrow(D_rel) - t0  # Convert to relative time
      } else {
        D_rel[, i] <- NA  # Not treated
      }
    }
    if (!is.null(T.on)) D_rel <- T.on[, mask, drop = FALSE]

    # Count treated units at each time point
    count_data <- data.frame(
      time = time_range,
      count = sapply(time_range, function(t) {
        sum(D_rel == t, na.rm = TRUE)
      })
    )

    # Calculate rectangle dimensions for count display with more space between bars and main plot
    y_range <- diff(range(plot_data$ci_lower, plot_data$ci_upper, na.rm = TRUE))
    rect.min <- min(plot_data$ci_lower, na.rm = TRUE) - 0.3 * y_range
    rect.length <- 0.15 * y_range

    T.start <- time_range - 0.25
    T.end <- time_range + 0.25
    ymin <- rep(rect.min, length(time_range))
    ymax <- rect.min + rect.length * count_data$count / max(count_data$count)

    data.toplot <- data.frame(
      xmin = T.start,
      xmax = T.end,
      ymin = ymin,
      ymax = ymax
    )

    # xlab, ylab, and main
    if (is.null(xlab) == TRUE) {xlab <- "Time"}
    if (is.null(ylab) == TRUE) {
      if (cumu == TRUE) {
        ylab <- "Cumulative ATT"
      } else {
        ylab <- "ATT"
      }
    }
    if (is.null(main) == TRUE) {
      if (cumu == TRUE) {
        main <- "Average Cumulative Treatment Effects on the Treated"
      } else {
        main <- "Average Treatment Effects on the Treated"
      }
    }

    # Create the plot
    p <- ggplot() +
      geom_point(data = plot_data, aes(x = .data$time, y = .data$catt), size = 2) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
      geom_linerange(data = plot_data,
                     aes(x = .data$time, ymin = .data$ci_lower, ymax = .data$ci_upper),
                     linewidth = 0.5) +
      labs(x = xlab, y = ylab, title = main) +
      theme_bw() +
      theme(
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        axis.title = element_text(size = 11),
        axis.title.x = element_text(margin = margin(t = 8, r = 0, b = 0, l = 0)),
        axis.title.y = element_text(margin = margin(t = 0, r = 8, b = 0, l = 0)),
        axis.text = element_text(color = "black", size = 10),
        plot.title = element_text(size = 14, hjust = 0.5, face = "bold", margin = margin(10, 0, 10, 0))
      ) +
      # Force integer breaks on x-axis
      scale_x_continuous(breaks = function(x) seq(floor(x[1]), ceiling(x[2]), by = 1))

    if (count == TRUE) {
      p <- p + geom_rect(data = data.toplot,
                         aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin, ymax = .data$ymax),
                         fill = "gray50", alpha = 0.3, linewidth = 0.3, color = "black") +
        annotate("text",
                 x = time_range[which.max(count_data$count)],
                 y = max(data.toplot$ymax) + 0.05 * y_range,
                 label = max(count_data$count),
                 size = 3, hjust = 0.5)
    }
    # Print the plot
    print(p)
  }
  # Prepare output
  out = x
  out$effect.est.avg <- catt
  if (!is.null(catt.boot)) {
    # Add estimation results to output (commented out line would also include bootstrap samples)
    out$effect.est.att = est.catt
  }
  class(out) <- "fect"
  return(out)
}


getEffect <- function(D,           # Treatment indicator matrix
                      I,           # Inclusion indicator matrix
                      eff,         # Effect matrix
                      cumu,        # Logical: whether to calculate cumulative effect
                      period,      # Event window range: c(start, end)
                      W = NULL,    # Aggregation weights (same shape as eff), or NULL
                      T.on = NULL) {  # Event times (same shape as eff), or NULL: count rows
  # Initialize output vector with NAs
  aeff <- rep(NA, period[2] - period[1] + 1)

  # Return empty result if all D values are NA
  if (sum(is.na(D)) == length(c(D))) {
    return(aeff)
  }

  # Replace NA values in D with 0
  if (sum(is.na(c(D))) > 0) {
    D[which(is.na(D))] <- 0
  }

  # Calculate cumulative sum of treatment for each unit
  D <- apply(D, 2, function(vec) {
    cumsum(vec)
  })

  TT <- dim(D)[1]  # Number of time periods
  N <- dim(D)[2]   # Number of units

  # Calculate relative time to treatment for each unit
  for (i in 1:N) {
    subd <- D[, i]
    t0 <- sum(subd == 0)  # Pre-treatment periods
    D[, i] <- 1:TT - t0   # Convert to relative time
  }
  if (!is.null(T.on)) {
    use <- !is.na(T.on)
    D[use] <- T.on[use]
  }

  # Set treatment indicators to NA where units are not included
  if (sum(c(I) == 0) > 0) {
    D[which(I == 0)] <- NA
  }

  # Flatten matrices to vectors for processing
  vd <- c(D)       # Vector of relative times
  veff <- c(eff)   # Vector of effects
  vw <- if (is.null(W)) NULL else c(W)   # Vector of weights

  # Remove NA entries
  if (sum(is.na(vd)) > 0) {
    vd.rm <- which(is.na(vd))
    vd <- vd[-vd.rm]
    veff <- veff[-vd.rm]
    if (!is.null(vw)) vw <- vw[-vd.rm]
  }

  # Mean effect of the cells `ix`: weighted by W when given (cells with an NA
  # weight left out), as the fit's own per-period ATTs are
  cell.mean <- function(ix) {
    if (is.null(vw)) return(mean(veff[ix]))
    ix <- ix[!is.na(vw[ix])]
    if (length(ix) == 0L || sum(vw[ix]) == 0) return(NA_real_)
    sum(veff[ix] * vw[ix]) / sum(vw[ix])
  }

  # Get unique relative time periods
  uniT <- sort(unique(vd))

  # Define effective time range
  ts <- period[1]  # Start period
  te <- min(period[2], max(vd))  # End period (capped by available data)
  effT <- ts:te    # Effective time range

  if (cumu == TRUE) {
    # Cumulative effect: the running sum of the per-period ATTs, each the
    # mean effect over the treated cells at that event time. An event time
    # with no treated cell makes the sum NA from that event time on. (Before
    # 2.4.7: k times the mean over all treated cells of event times 1..k,
    # which weights the periods by their numbers of cells.)
    if (te >= ts) {
      att.t <- vapply(effT, function(t) {
        ix <- which(vd == t)
        if (length(ix) == 0) NA_real_ else cell.mean(ix)
      }, numeric(1))
      aeff[seq_along(effT)] <- cumsum(att.t)
    }
  } else {
    # Calculate average treatment effect for each period
    ave <- if (is.null(vw)) {
      as.numeric(tapply(veff, vd, mean))
    } else {
      as.numeric(tapply(seq_along(veff), vd, cell.mean))
    }
    effT2 <- period[1]:period[2]
    for (i in 1:length(effT2)) {
      if (effT2[i] %in% uniT) {
        aeff[i] <- ave[which(uniT == effT2[i])]
      }
    }
  }
  return(aeff)  # Return vector of treatment effects
}
