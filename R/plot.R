utils::globalVariables(c("fit", "group", "y_hat", "y_hat_lower", "y_hat_upper"))

## new plot
# x: a fect object
# type of the plot; axes limits; axes labels;
# main: whether to show the title;
# id: plot a part of units

plot.fect <- function(
    x,
    type = NULL, # gap, equiv, status, exit, factors, loadings, calendar, counterfactual, heterogeneous
    restrict = "rm",
    loo = FALSE,
    dloo = FALSE, ## view the double leave-one-out (dloo) pre-trend placebos; reuses loo's slots with a distinct label
    highlight = NULL, ## TRUE / FALSE / NULL (auto) / character subset of c("placebo", "carryover", "carryover.rm")
    highlight.fill = FALSE, ## TRUE: draw a lightened background rectangle behind each highlighted period; default FALSE keeps the glyph-only minimal look.
    plot.ci = NULL, ## "0.9", "0.95", "none"
    show.points = TRUE,
    loess.fit = TRUE,
    show.group = NULL,
    bound = NULL, # "none", "min", "equiv", "both"
    show.count = TRUE,
    proportion = 0.3, # control the xlim
    pre.periods = NULL, # for testing
    f.threshold = NULL, # equiv f
    tost.threshold = NULL, # pre-trend placebo carryover
    effect.bound.ratio = FALSE,
    stats = NULL, ## "none", "F.p", "F.equiv.p", "placebo.p", "carryover.p", "equiv.p"
    stats.labs = NULL,
    raw = "none", ## "none", "band", "all"
    vis = NULL,
    main = NULL,
    xlim = NULL,
    ylim = NULL,
    xlab = NULL,
    ylab = NULL,
    xangle = NULL,
    yangle = NULL,
    xbreaks = NULL,
    ybreaks = NULL,
    xticklabels = NULL,
    yticklabels = NULL,
    gridOff = NULL,
    legendOff = FALSE,
    legend.pos = NULL,
    legend.nrow = NULL,
    legend.labs = NULL,
    stats.pos = NULL,
    show.stats = TRUE,
    theme.bw = TRUE,
    nfactors = NULL,
    include.FE = TRUE,
    id = NULL,
    cex.main = NULL,
    cex.main.sub = NULL,
    cex.axis = NULL,
    cex.lab = NULL,
    cex.legend = NULL,
    cex.text = NULL,
    axis.adjust = FALSE,
    axis.lab = "both",
    axis.lab.gap = c(0, 0),
    shade.post = FALSE,
    start0 = FALSE,
    return.test = FALSE,
    return.data = FALSE,
    balance = NULL,
    weight = NULL,
    lcolor = NULL,
    lwidth = NULL,
    ltype = NULL,
    line.color = NULL,
    line.width = NULL,
    count = NULL,
    preset = NULL,
    connected = NULL,
    ci.outline = FALSE,
    color = NULL,
    pre.color = NULL,
    post.color = NULL,
    est.lwidth = NULL,
    est.pointsize = NULL,
    count.color = NULL,
    count.alpha = NULL,
    count.outline.color = NULL,
    placebo.color = NULL,
    carryover.color = NULL,
    carryover.rm.color = NULL,
    sens.original.color = NULL,
    sens.colors = NULL,
    counterfactual.color = NULL,
    counterfactual.raw.controls.color = NULL,
    counterfactual.raw.treated.color = NULL,
    counterfactual.linetype = NULL,
    box.control = NULL,
    box.treat = NULL,
    calendar.color = NULL,
    calendar.lcolor = NULL,
    calendar.cicolor = NULL,
    heterogeneous.color = NULL,
    heterogeneous.lcolor = NULL,
    heterogeneous.cicolor = NULL,
    equiv.color = NULL,
    status.treat.color = NULL,
    status.control.color = NULL,
    status.missing.color = NULL,
    status.removed.color = NULL,
    status.placebo.color = NULL,
    status.carryover.color = NULL,
    status.carryover.rm.color = NULL,
    status.balanced.post.color = NULL,
    status.balanced.pre.color = NULL,
    status.background.color = NULL,
    covariate = NULL,
    covariate.labels = NULL,
    covariate.value = NULL,
    covariate.value.range = FALSE,
    relative.time = FALSE,
    pretreatment = FALSE,
    num.pretreatment = 3,
    cm = FALSE,
    legacy.style = FALSE,
    ## When TRUE, reproduces the pre-2.3.1 visual recipe (bold centered title,
    ## larger axis sizes, solid pre-treatment vline, stronger pre/post color
    ## split, no peach placebo rectangle) regardless of theme.bw. Combine with
    ## theme.bw = TRUE for the pre-2.3.1 default (white panel) or
    ## theme.bw = FALSE for the pre-2.3.1 gray-panel look. Use this for
    ## byte-identical reproduction of figures rendered with fect <= 2.3.0;
    ## remove once you have re-rendered with the modern defaults.
    y.axis = "outcome", ## "outcome" (default) or "t": a conformal fit with the studentized score, estimate and sets divided by the treated unit's pre-treatment residual
    hte.band = c("bootstrap", "cell"), ## covariate plot: interval from the stored replicates, or from the plotted cells taken as independent
    show.average = NULL,
    average.label = FALSE,
    ...) {

  ## a second fit is not drawn here (plot(fc, jp) is for conformal_sc fits)
  if (inherits(type, c("fect", "conformal_sc"))) {
    stop("Plotting two fits together is available for conformal_sc objects: ",
         "plot(fc, jp).", call. = FALSE)
  }
  y.axis <- match.arg(y.axis, c("outcome", "t"))
  if (identical(y.axis, "t")) {
    return(.fc_plot_fect_t(x, type, match.call(), main, xlab, ylab, xlim, ylim,
                           return.data))
  }

  rbind_fill_fect_plot <- function(...) {
    dfs <- list(...)
    dfs <- dfs[!vapply(dfs, is.null, logical(1))]
    if (length(dfs) == 0) return(data.frame())
    if (length(dfs) == 1) return(as.data.frame(dfs[[1]]))
    all_cols <- unique(unlist(lapply(dfs, names)))
    dfs_aligned <- lapply(dfs, function(d) {
      d <- as.data.frame(d)
      missing_cols <- setdiff(all_cols, names(d))
      if (length(missing_cols) > 0) {
        for (nm in missing_cols) d[[nm]] <- NA
      }
      d <- d[, all_cols, drop = FALSE]
      d
    })
    do.call(rbind, dfs_aligned)
  }

  maybe_print_fect_plot <- function(p) {
    if (is.null(p)) return(invisible(NULL))
    if (!inherits(p, "ggplot")) return(invisible(NULL))
    # Avoid opening a new device in non-interactive contexts (e.g. R CMD check),
    # which can create unwanted files like Rplots.pdf.
    has_device <- FALSE
    try(has_device <- (grDevices::dev.cur() != 1L), silent = TRUE)
    if (isTRUE(interactive()) || isTRUE(has_device)) {
      suppressWarnings(print(p))
    }
    invisible(NULL)
  }

  finalize_plot_return <- function(p, data = NULL, test.out = NULL) {
    if (publication_recipe && inherits(p, "ggplot")) {
      sizes <- if (publication_sizes_resolved) {
        c(cex.lab, cex.axis, cex.legend)
      } else {
        c(18 * if (is.null(cex.lab)) 1 else cex.lab,
          12 * if (is.null(cex.axis)) 1 else cex.axis,
          11 * if (is.null(cex.legend)) 1 else cex.legend)
      }
      p <- p + .publication_theme(sizes[1], sizes[2], sizes[3])
      # Figure captions belong in the manuscript, outside the plotting region.
      p <- p + labs(subtitle = NULL, caption = NULL)
    }
    if (isTRUE(return.data)) {
      maybe_print_fect_plot(p)
      out <- list(p = p, data = data)
      if (isTRUE(return.test)) out$test.out <- test.out
      class(out) <- c("fect_plot_return", "list")
      return(out)
    }
    if (isTRUE(return.test)) {
      return(list(p = p, test.out = test.out))
    }
    return(p)
  }

  if (!missing(vis)) {
    warning("'vis' is deprecated and will be removed in future versions.", call. = FALSE)
  }
  if (!missing(line.width)) {
    warning("'line.width' is deprecated. For gap/equiv/exit plots, use 'est.lwidth' for estimate lines/points. For factor/counterfactual plots, hline/vline widths are now typically controlled by 'lwidth'.", call. = FALSE)
  }
  if (!missing(line.color)) {
    warning("'line.color' is deprecated. For gap/equiv/exit plots, use 'color' for estimate lines/points. For factor/counterfactual plots, hline/vline colors are now typically controlled by 'lcolor'.", call. = FALSE)
  }
  if (!missing(count)) {
    warning("'count' is deprecated. Use 'show.count'.", call. = FALSE)
    if (is.logical(count) && missing(show.count)) show.count <- count
  }
  use_loess <- isTRUE(loess.fit)
  publication_recipe <- identical(preset, "publication")
  publication_sizes_resolved <- FALSE
  if (is.null(show.average)) show.average <- !publication_recipe
  if (!is.logical(show.average) || length(show.average) != 1L || is.na(show.average)) {
    stop("`show.average` must be TRUE, FALSE, or NULL.", call. = FALSE)
  }
  if (!is.logical(average.label) || length(average.label) != 1L || is.na(average.label)) {
    stop("`average.label` must be TRUE or FALSE.", call. = FALSE)
  }
  if (publication_recipe) {
    if (is.null(main)) main <- ""
    if (missing(show.stats)) show.stats <- FALSE
    if (missing(highlight)) highlight <- FALSE
    if (is.null(legend.pos)) legend.pos <- "top"
    if (is.null(gridOff)) gridOff <- TRUE
    if (is.null(lcolor)) lcolor <- c("black", "grey55")
    if (is.null(lwidth)) lwidth <- c(0.7, 0.5)
    if (is.null(pre.color)) pre.color <- "black"
    if (is.null(post.color)) post.color <- "black"
    if (is.null(heterogeneous.color)) heterogeneous.color <- "black"
    if (is.null(heterogeneous.cicolor)) heterogeneous.cicolor <- "grey75"
    if (is.null(heterogeneous.lcolor)) heterogeneous.lcolor <- "grey40"
    if (is.null(calendar.color)) calendar.color <- "black"
    if (is.null(calendar.cicolor)) calendar.cicolor <- "grey75"
    if (is.null(calendar.lcolor)) calendar.lcolor <- "grey40"
    if (is.null(count.color)) count.color <- "grey75"
    if (is.null(count.outline.color)) count.outline.color <- NA_character_
    if (is.null(count.alpha)) count.alpha <- 0.5
  }
  ## Three visual modes:
  ##  - modern    (theme.bw = TRUE,  legacy.style = FALSE): 2.3.1 default
  ##  - classic   (theme.bw = TRUE,  legacy.style = TRUE):  pre-2.3.1 white-panel default
  ##  - gray      (theme.bw = FALSE):                       legacy gray-panel look (soft-deprecated)
  use_modern_recipe <- isTRUE(theme.bw) && !isTRUE(legacy.style)

  ## Soft-deprecate theme.bw = FALSE: emit once per session. The gray-panel
  ## look is preserved for now but slated for removal in a future version.
  if (!isTRUE(theme.bw) && !isTRUE(.fect_state$theme.bw.deprecation.notified)) {
    message("Note: `theme.bw = FALSE` is soft-deprecated. The modern style ",
            "is now the default; pass `legacy.style = TRUE` for byte-",
            "identical pre-2.3.1 reproduction. `theme.bw` is slated for ",
            "removal in a future version.")
    .fect_state$theme.bw.deprecation.notified <- TRUE
  }
  if (is.null(preset)) {
    if (is.null(connected)) connected <- FALSE
    if (is.null(gridOff)) gridOff <- FALSE
    if (is.null(count.color)) count.color <- "gray70"
    if (is.null(count.alpha)) count.alpha <- 0.4
    if (is.null(count.outline.color)) count.outline.color <- "gray69"

    ## Modern (use_modern_recipe = TRUE) vs legacy defaults.
    ## legacy.style = TRUE forces legacy values even with theme.bw = TRUE.
    if (use_modern_recipe) {
      if (is.null(ltype)) ltype <- c("solid", "dashed")
      if (is.null(color)) color <- "grey20"
      if (is.null(placebo.color)) placebo.color <- "#E07A2B"
      if (is.null(carryover.color)) carryover.color <- "#2B6CB0"
      if (is.null(carryover.rm.color)) carryover.rm.color <- "#E07A2B"
    } else {
      if (is.null(ltype)) ltype <- c("solid", "solid")
      if (is.null(color)) color <- "black"
      if (is.null(placebo.color)) placebo.color <- "blue"
      if (is.null(carryover.color)) carryover.color <- "red"
      if (is.null(carryover.rm.color)) carryover.rm.color <- "blue"
    }
    if (is.null(pre.color) && !use_modern_recipe && isTRUE(theme.bw)) {
      ## Classic mode (theme.bw=TRUE + legacy.style=TRUE): explicit gray50 pre-color
      pre.color <- "gray50"
    }
    if (is.null(sens.original.color)) sens.original.color <- "darkblue"
    if (is.null(sens.colors)) sens.colors <- c("#218C23", "#FF34B4", "#FF521B", "#2B59C3")

    if (is.null(counterfactual.color)) counterfactual.color <- "steelblue"
    if (is.null(counterfactual.raw.controls.color)) counterfactual.raw.controls.color <- "#4682B420"
    if (is.null(counterfactual.raw.treated.color)) counterfactual.raw.treated.color <- "#77777750"
    if (is.null(counterfactual.linetype)) counterfactual.linetype <- "longdash"

    if (is.null(box.control)) box.control <- "skyblue"
    if (is.null(box.treat)) box.treat <- "pink"

    if (is.null(calendar.color)) calendar.color <- "#2C7FB8"
    if (is.null(calendar.cicolor)) calendar.cicolor <- "skyblue"
    if (is.null(calendar.lcolor)) calendar.lcolor <- "red"

    if (is.null(heterogeneous.color)) heterogeneous.color <- "#2C7FB8"
    if (is.null(heterogeneous.cicolor)) heterogeneous.cicolor <- "skyblue"
    if (is.null(heterogeneous.lcolor)) heterogeneous.lcolor <- "red"

    if (is.null(equiv.color)) equiv.color <- "red"

    if (is.null(status.treat.color)) status.treat.color <- "#06266F"
    if (is.null(status.control.color)) status.control.color <- "#B0C4DE"
    if (is.null(status.missing.color)) status.missing.color <- "#FFFFFF"
    if (is.null(status.removed.color)) status.removed.color <- "#A9A9A9"
    if (is.null(status.placebo.color)) status.placebo.color <- "#66C2A5"
    if (is.null(status.carryover.color)) status.carryover.color <- "#E78AC3"
    if (is.null(status.carryover.rm.color)) status.carryover.rm.color <- "#ffc425"
    if (is.null(status.balanced.post.color)) status.balanced.post.color <- "#00852B"
    if (is.null(status.balanced.pre.color)) status.balanced.pre.color <- "#A5CA18"
    if (is.null(status.background.color)) status.background.color <- "gray90"
  } else if (preset == "vibrant") {
    if (is.null(connected)) connected <- TRUE
    if (is.null(color)) color <- "#054A91"
    if (is.null(count.color)) count.color <- "#E6AF2E"
    if (is.null(count.alpha)) count.alpha <- 1
    if (is.null(count.outline.color)) count.outline.color <- "#E6AF2E"
    if (is.null(lwidth)) lwidth <- c(0.8, 1)
    if (is.null(ltype)) ltype <- c("solid", "dashed")
    if (is.null(placebo.color)) placebo.color <- "#386641"
    if (is.null(carryover.color)) carryover.color <- "#A40E4C"
    if (is.null(carryover.rm.color)) carryover.rm.color <- "#FF5400"
    if (is.null(sens.original.color)) sens.original.color <- "#054A91"
    if (is.null(sens.colors)) sens.colors <- c("#A40E4C", "#FF5400", "#E6AF2E", "#386641", "#ACC3DA")
    if (is.null(counterfactual.color)) counterfactual.color <- "#777777"
    if (is.null(counterfactual.raw.controls.color)) counterfactual.raw.controls.color <- "#D5E1ED"
    if (is.null(counterfactual.raw.treated.color)) counterfactual.raw.treated.color <- "#77777750"
    if (is.null(counterfactual.linetype)) counterfactual.linetype <- "dashed"
    if (is.null(box.control)) box.control <- "#ACC3DA"
    if (is.null(box.treat)) box.treat <- "#E1AFC3"
    if (is.null(calendar.color)) calendar.color <- "#ACC3DA"
    if (is.null(calendar.lcolor)) calendar.lcolor <- "#054A91"
    if (is.null(equiv.color)) equiv.color <- "#A40E4C"
    if (is.null(status.treat.color)) status.treat.color <- "#054A91"
    if (is.null(status.control.color)) status.control.color <- "#ACC3DA"
    if (is.null(status.missing.color)) status.missing.color <- "#dddddd"
    if (is.null(status.removed.color)) status.removed.color <- "#D7E8E0"
    if (is.null(status.placebo.color)) status.placebo.color <- "#386641"
    if (is.null(status.carryover.color)) status.carryover.color <- "#A40E4C"
    if (is.null(status.carryover.rm.color)) status.carryover.rm.color <- "#FF5400"
    if (is.null(status.balanced.post.color)) status.balanced.post.color <- "#E6AF2E"
    if (is.null(status.balanced.pre.color)) status.balanced.pre.color <- "#777777"
    if (is.null(status.background.color)) status.background.color <- "#FFFFFF"
  } else if (preset %in% c("grayscale", "greyscale", "publication")) {
    if (is.null(connected)) connected <- FALSE
    if (is.null(color)) color <- "black"
    if (is.null(count.color)) count.color <- "gray80"
    if (is.null(count.alpha)) count.alpha <- 0.5
    if (is.null(count.outline.color)) count.outline.color <- "black"
    if (is.null(lwidth)) lwidth <- c(1, 1)
    if (is.null(ltype)) ltype <- c("solid", "dashed")
    if (is.null(placebo.color)) placebo.color <- "gray40"
    if (is.null(carryover.color)) carryover.color <- "gray70"
    if (is.null(carryover.rm.color)) carryover.rm.color <- "gray40"
    if (is.null(sens.original.color)) sens.original.color <- "gray20"
    if (is.null(sens.colors)) sens.colors <- c("gray80", "gray50", "black")
    if (is.null(counterfactual.color)) counterfactual.color <- "#777777"
    if (is.null(counterfactual.raw.controls.color)) counterfactual.raw.controls.color <- "#eeeeee"
    if (is.null(counterfactual.raw.treated.color)) counterfactual.raw.treated.color <- "#666666"
    if (is.null(counterfactual.linetype)) counterfactual.linetype <- "dashed"
    if (is.null(box.control)) box.control <- "gray90"
    if (is.null(box.treat)) box.treat <- "gray50"
    if (is.null(calendar.color)) calendar.color <- "gray80"
    if (is.null(calendar.lcolor)) calendar.lcolor <- "black"
    if (is.null(equiv.color)) equiv.color <- "gray80"
    if (is.null(status.treat.color)) status.treat.color <- "black"
    if (is.null(status.control.color)) status.control.color <- "gray90"
    if (is.null(status.missing.color)) status.missing.color <- "white"
    if (is.null(status.removed.color)) status.removed.color <- "white"
    if (is.null(status.placebo.color)) status.placebo.color <- "gray50"
    if (is.null(status.carryover.color)) status.carryover.color <- "gray50"
    if (is.null(status.carryover.rm.color)) status.carryover.rm.color <- "#ffffff"
    if (is.null(status.balanced.post.color)) status.balanced.post.color <- "#aaaaaa"
    if (is.null(status.balanced.pre.color)) status.balanced.pre.color <- "#eeeeee"
    if (is.null(status.background.color)) status.background.color <- "#FFFFFF"
  }
  if (is.null(est.lwidth) || is.null(est.pointsize)) {
    default_est_lwidth <- .8
    default_est_pointsize <- 3

    if (!connected) {
      default_est_lwidth <- 0.6
      default_est_pointsize <- 2
    } else {
      if (show.points) {
        default_est_lwidth <- 0.7
        default_est_pointsize <- 1.2
      } else {
        default_est_lwidth <- 1.2
        default_est_pointsize <- 3
      }
    }
    if (is.null(est.lwidth)) est.lwidth <- default_est_lwidth
    if (is.null(est.pointsize)) est.pointsize <- default_est_pointsize
  }


  # come needed variables
  equiv.p <- NULL
  ATT <- ATT2 <- ATT3 <- ATT4 <- NULL
  CI.lower3 <- CI.lower4 <- CI.upper3 <- CI.upper4 <- NULL
  p <- NULL
  outcome <- NULL ## global variable
  labels1 <- labels2 <- labels3 <- NULL
  ATT.OFF <- ATT.ON <- CI.lower <- CI.upper <- NULL
  xmax <- xmin <- ymax <- ymin <- NULL

  # check the class
  if (class(x)[1] != "fect") {
    stop("Not a \"fect\" object.")
  }
  loo.test.out <- test.out <- x$test.out

  if (is.null(balance)) {
    if (!is.null(x$balance.period)) {
      balance <- TRUE
    } else {
      balance <- FALSE
    }
  }

  if (!is.null(weight)) {
    warning(
      "The `weight` argument to plot.fect() is deprecated as of fect 2.3.1 ",
      "and will be removed in a future version. When the fit was constructed with ",
      "non-NULL `W`, all reported quantities (per-period ATT, aggregate ATT, ",
      "CIs, p-values) are now sample-weighted (W-weighted) by default. ",
      "Refit with `W = NULL` if you want the unweighted view.",
      call. = FALSE
    )
  }

  if (is.null(lwidth) == TRUE) {
    lwidth <- 2
    if (use_modern_recipe) {
      lwidth <- 0.4
    } else if (isTRUE(theme.bw)) {
      lwidth <- 1.5  # pre-2.3.1 default for theme.bw=TRUE
    }
  }
  if (length(as.vector(lwidth)) == 1) {
    lwidth <- rep(lwidth, 2)
  } else if (length(as.vector(lwidth)) != 2) {
    stop("\"lwidth\" must be a numeric vector of length 1 or 2.")
  }



  # check if the input has the loo results
  pequiv <- !is.null(x$pre.est.att) ## if have leave one out pre-treatment results
  if (loo == TRUE && pequiv == FALSE) {
    stop("No leave one out results for pre-treatment periods.")
  } else if (loo == TRUE && pequiv == TRUE) {
    loo <- 1
  } else {
    loo <- 0
  }

  ## Double leave-one-out (dloo) view. dloo fills the SAME pre.* slots as loo,
  ## so we drive the identical machinery (set the local loo state on) but flag
  ## the view so the estimate label reads "Double-LOO" instead of "LOO".
  dloo.view <- FALSE
  if (isTRUE(dloo)) {
    if (pequiv == FALSE) {
      stop("No double leave-one-out (dloo) results for pre-treatment periods.")
    }
    if (!isTRUE(x$dloo)) {
      warning("plot(dloo = TRUE) but the fit was not produced with dloo = TRUE.",
              call. = FALSE)
    }
    loo <- 1           # dloo reuses loo's slots; dloo takes precedence over loo
    x$loo <- TRUE      # mirror loo state so the loo == 1 & x$loo branches fire
    dloo.view <- TRUE
  }

  ## A fit produced with dloo = TRUE fills the loo slots with double-LOO
  ## estimates, so plot(loo = TRUE) plots those (under the plain "LOO" label).
  ## Warn so the user knows the pre-treatment ATTs are actually double-LOO.
  if (loo == 1 && !dloo.view && isTRUE(x$dloo)) {
    warning(
      if (isTRUE(x$dloo.adjust)) {
        "Double-leave-one-out (adjusted by (g-2)/(g-1)) used for pre-treatment ATTs"
      } else {
        "Double-leave-one-out used for pre-treatment ATTs"
      },
      call. = FALSE
    )
  }

  ## y=0 line type
  if (is.null(lcolor) == TRUE) {
    lcolor <- "white"
    if (use_modern_recipe) {
      lcolor <- "grey75"
    } else if (isTRUE(theme.bw)) {
      lcolor <- "#AAAAAA70"  # pre-2.3.1 default for theme.bw=TRUE
    }
  }
  if (length(as.vector(lcolor)) == 1) {
    lcolor <- rep(lcolor, 2)
  } else if (length(as.vector(lcolor)) != 2) {
    stop("\"lcolor\" must be a numeric vector of length 1 or 2.")
  }


  placeboTest <- x$placeboTest
  placebo.period <- x$placebo.period
  carryoverTest <- x$carryoverTest

  carryover.period <- x$carryover.period
  binary <- x$binary

  if (!is.null(show.group)) {
    if (length(show.group) > 1) {
      stop("\"show.group\" should contain only one group.\n")
    }
    if (isTRUE(x$group.time.varying)) {
      stop(
        "\"show.group\" is not available: the \"group\" indicator varies over ",
        "time within units, so cohort-specific dynamic effects are not ",
        "defined. Use the cohort ATTs in \"group.att\" / \"est.group.att\" instead.\n"
      )
    }
    all.group.name <- names(x$g.level)
    if (!show.group %in% all.group.name) {
      message("The specified group does not exist or its treatment effects cannot be estimated.\n")
      return(0)
    }
  }
  if (!(restrict %in% c("rm", "sm"))) {
    stop("\"restrict\" option misspecified. Must be either \"rm\" or \"sm\".")
  }

  # check the key option type
  if (!is.null(type)) {
    if (type == "ct") {
      type <- "counterfactual"
    }
    if (type == "es") {
      type <- "gap"
    }
    if (type == "hte") {
      type <- "heterogeneous"
    }
    if (!type %in% c("status", "gap", "equiv", "exit", "factors", "loadings", "loading.overlap", "calendar", "box", "counterfactual", "sens", "sens_es", "cumul", "heterogeneous")) {
      stop("\"type\" option misspecified. Must be one of the following:\"status\",\"gap\",\"equiv\",\"exit\",\"calendar\",\"box\",\"counterfactual\",\"equiv\",\"sens\",\"sens_es\",\"cumul\",\"heterogeneous\",\"loadings\",\"loading.overlap\",\"factors\".")
    }
    if (type == "exit" && is.null(x$att.off)) {
      stop("No exiting treatment effect to be plotted.")
    }
  } else { # default setting
    if (loo == 1) {
      type <- "equiv"
    } else if (placeboTest == 1) {
      type <- "gap"
    } else if (carryoverTest == 1) {
      type <- "exit"
    } else {
      type <- "gap"
    }
  }
  if (!is.null(x$effect.est.att)) {
    type <- "cumul"
  }
  ## the other plots show outcomes, treatment status or factors, not estimates
  if (publication_recipe && is.null(ylab) &&
      type %in% c("gap", "equiv", "exit", "calendar", "box", "heterogeneous", "cumul", "sens", "sens_es")) {
    ylab <- "Estimate"
  }
  ## vartype = "conformal" fits have date-specific Jackknife+ intervals for
  ## post-treatment effects only: no pre-treatment intervals, no bootstrap
  ## equivalence test, no draws
  if (identical(x[["vartype"]], "conformal") && type == "equiv") {
    stop("The equivalence plot needs pre-treatment intervals and the ",
         "bootstrap equivalence test; a conformal fit (vartype = ",
         "\"conformal\") has neither. Use type = \"gap\".", call. = FALSE)
  }

  ## Override pre/post colors based on plot type and LOO status
  ## Gap plot + LOO: all points are out-of-sample, no pre/post distinction needed
  if (loo == 1 && type %in% c("gap", "equiv") && is.null(pre.color)) {
    pre.color <- color
  }
  ## Exit plot: pre = out-of-sample (black), post = in-sample (gray)
  if (type == "exit") {
    if (is.null(pre.color))  pre.color  <- color
    if (is.null(post.color)) post.color <- "gray50"
  }

  type.old <- type

  if (is.null(gridOff)) {
    if (type == "status") {
      gridOff <- FALSE
    } else {
      gridOff <- TRUE
    }
  }
  provided_xlim <- xlim
  # add spacing
  if (!is.null(xlim) && !(type %in% c("gap", "equiv", "exit", "sens", "sens_es"))) {
    if (length(xlim) == 2) {
      xlim <- c(xlim[1] - 0.2, xlim[2] + 0.2)
    }
  }


  # convex-hull diagnostic for treated-vs-control loadings
  if (type == "loading.overlap") {
    if (!x$method %in% c("gsynth", "ife", "fe")) {
      stop("Loading-overlap plot requires method 'gsynth', 'ife', or 'fe'.\n")
    }
    if (x$r.cv == 0) {
      stop("Loading-overlap plot requires r >= 1; no factors estimated.\n")
    }

    L_co <- x$lambda.co
    L_tr <- x$lambda.tr
    r    <- x$r.cv

    if (is.null(main)) {
      main <- paste0("Loading overlap (", x$method, ", r = ", r, ")")
    } else if (identical(main, "")) {
      main <- NULL
    }

    if (r >= 2) {
      hull_idx <- grDevices::chull(L_co[, 1L], L_co[, 2L])
      hull_df  <- data.frame(L1 = L_co[hull_idx, 1L], L2 = L_co[hull_idx, 2L])
      co_df    <- data.frame(L1 = L_co[, 1L], L2 = L_co[, 2L])
      tr_df    <- data.frame(L1 = L_tr[, 1L], L2 = L_tr[, 2L])

      if (is.null(xlab)) xlab <- "Factor loading 1"
      if (is.null(ylab)) ylab <- "Factor loading 2"

      p <- ggplot() +
        geom_polygon(data = hull_df, aes(x = .data$L1, y = .data$L2),
                     fill = "#5B7FA8", alpha = 0.20,
                     color = "#3F6A99", linewidth = 0.6) +
        geom_point(data = co_df, aes(x = .data$L1, y = .data$L2),
                   color = "#3F6A99", alpha = 0.7, size = 2) +
        geom_point(data = tr_df, aes(x = .data$L1, y = .data$L2),
                   color = "#C0392B", shape = 17, size = 3) +
        labs(title = main,
             subtitle = "Blue shaded: convex hull of control loadings; red triangles: treated units",
             x = xlab, y = ylab)
      if (isTRUE(theme.bw)) p <- p + if (use_modern_recipe) .modern_theme(11) else ggplot2::theme_bw()

    } else {
      ## r == 1: mirror histogram (treated up, control down) with control range band
      co_vec   <- as.numeric(L_co[, 1L])
      tr_vec   <- as.numeric(L_tr[, 1L])
      co_range <- range(co_vec)

      pool <- c(co_vec, tr_vec)
      bw   <- 2 * stats::IQR(pool) / length(pool)^(1/3)
      if (!is.finite(bw) || bw <= 0) bw <- diff(range(pool)) / 30

      co_df <- data.frame(value = co_vec)
      tr_df <- data.frame(value = tr_vec)

      if (is.null(xlab)) xlab <- "Factor loading 1"
      if (is.null(ylab)) ylab <- "Count (treated above, controls below)"

      p <- ggplot() +
        annotate("rect",
                 xmin = co_range[1L], xmax = co_range[2L],
                 ymin = -Inf, ymax = Inf,
                 fill = "#5B7FA8", alpha = 0.15) +
        geom_vline(xintercept = co_range, color = "#3F6A99",
                   linetype = "dashed", linewidth = 0.4) +
        geom_histogram(data = tr_df,
                       aes(x = .data$value, y = after_stat(count)),
                       fill = "#C0392B", color = "#7B1F12",
                       binwidth = bw, alpha = 0.85, linewidth = 0.3) +
        geom_histogram(data = co_df,
                       aes(x = .data$value, y = -after_stat(count)),
                       fill = "#3F6A99", color = "#1F3F5C",
                       binwidth = bw, alpha = 0.7, linewidth = 0.3) +
        geom_hline(yintercept = 0, color = "gray40", linewidth = 0.4) +
        scale_y_continuous(labels = function(y) abs(y)) +
        labs(title = main,
             subtitle = "Blue band: range of control loadings; treated above, controls below",
             x = xlab, y = ylab)
      if (isTRUE(theme.bw)) p <- p + if (use_modern_recipe) .modern_theme(11) else ggplot2::theme_bw()

    }

    if (isTRUE(return.data)) {
      ret_data <- if (r >= 2) {
        list(controls = co_df, treated = tr_df, hull = hull_df)
      } else {
        list(controls = co_df, treated = tr_df, control_range = co_range)
      }
      ret_data$plot_type <- "loading.overlap"
      return(finalize_plot_return(p, data = ret_data, test.out = test.out))
    }
    return(p)
  }

  # factors, loadings, fe
  if (type %in% c("loadings", "factors")) {
    if (type == "loadings") {
      if (!x$method %in% c("gsynth", "ife", "fe")) {
        stop("Can't Visualize the Loadings.\n")
      }
      if (x$r.cv == 0) {
        stop("No factors are included in the model.\n")
      } else {
        ## number of loadings to be plotted
        if (is.null(nfactors) == TRUE) {
          nfactors <- min(x$r.cv, 4)
        } else if (nfactors > x$r.cv) {
          message("Too many factors specified. ")
          nfactors <- min(x$r.cv, 4)
        }
        if (nfactors == 1) {
          message("Loadings for the first factor are shown...\n")
        } else if (nfactors < x$r.cv) {
          message(paste("Loadings for the first", nfactors, "factors are shown...\n"))
        }

        ## title
        if (is.null(main) == TRUE) {
          main <- "Factor Loadings"
        } else if (main == "") {
          main <- NULL
        }

        ## prepare data
        L.hat <- rbind(x$lambda.tr, x$lambda.co)
        Lname <- Llabel <- c()
        r <- x$r.cv
        for (i in 1:r) {
          Lname <- c(Lname, paste("L", i, sep = ""))
          Llabel <- c(Llabel, paste("Factor", i))
        }
        colnames(L.hat) <- Lname
        rownames(L.hat) <- c()

        if (x$force %in% c(1, 3) && include.FE == TRUE) {
          L.hat <- cbind(c(x$alpha.tr, x$alpha.co), L.hat)
          colnames(L.hat) <- c(paste("Factor", 0), Lname)
          rownames(L.hat) <- c()
          nfactors <- nfactors + 1
          Llabel <- c("FE", Llabel)
        }

        data <- cbind.data.frame(L.hat,
          "id" = c(x$tr, x$co),
          "group" = as.factor(c(
            rep("Treated", x$Ntr),
            rep("Control", x$Nco)
          ))
        )

        loadings_colors <- c("Control" = "#2C3E50", "Treated" = "#C0392B")

        if (nfactors == 1) {
          p <- ggplot(data, aes(x = .data$group, y = .data$L1, fill = .data$group)) +
            geom_boxplot(alpha = 0.5) +
            scale_fill_manual(values = loadings_colors) +
            coord_flip() +
            guides(fill = "none") +
            xlab("") +
            ylab("Factor Loading")
        } else {
          if (x$Ntr >= 5) {
            my_dens <- function(data, mapping, ...) {
              ggplot(data = data, mapping = mapping) +
                geom_density(..., alpha = 0.5, color = NA) +
                scale_fill_manual(values = loadings_colors)
            }
            my_scatter <- function(data, mapping, ...) {
              ggplot(data = data, mapping = mapping) +
                geom_point(..., alpha = 0.4, size = 1.2) +
                scale_color_manual(values = loadings_colors)
            }
            ## Custom correlation panel: show overall + per-group correlations
            ## with text colors matching the density-plot fills exactly.
            ## (ggally_cor's default per-group palette is salmon/cyan and ignores
            ## scale_color_manual, so we render the panel by hand.)
            my_cor <- function(data, mapping, ...) {
              x_var <- rlang::as_name(mapping$x)
              y_var <- rlang::as_name(mapping$y)
              xv <- data[[x_var]]
              yv <- data[[y_var]]
              gv <- if ("group" %in% names(data)) data$group else NULL
              overall_r <- suppressWarnings(stats::cor(xv, yv, use = "pairwise.complete.obs"))
              if (is.null(gv)) {
                lbl <- sprintf("r = %.3f", overall_r)
                df <- data.frame(x = 1, y = 1, lbl = lbl, col = "black")
              } else {
                lvls <- levels(factor(gv))
                per_r <- vapply(lvls, function(lv) {
                  ix <- gv == lv
                  if (sum(ix, na.rm = TRUE) < 3) return(NA_real_)
                  suppressWarnings(stats::cor(xv[ix], yv[ix], use = "pairwise.complete.obs"))
                }, numeric(1))
                lbls <- c(sprintf("Overall: %.3f", overall_r),
                          sprintf("%s: %.3f", lvls, per_r))
                cols <- c("grey20", unname(loadings_colors[lvls]))
                df <- data.frame(x = 1, y = seq_along(lbls), lbl = lbls,
                                  col = cols, stringsAsFactors = FALSE)
              }
              ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = -.data$y)) +
                ggplot2::geom_text(ggplot2::aes(label = .data$lbl, colour = .data$lbl),
                                   show.legend = FALSE, hjust = 0.5, size = 3.4) +
                ggplot2::scale_colour_manual(values = setNames(df$col, df$lbl)) +
                ggplot2::scale_x_continuous(limits = c(0, 2), expand = c(0, 0)) +
                ggplot2::scale_y_continuous(limits = c(-(nrow(df) + 1), 0), expand = c(0, 0)) +
                ggplot2::theme_void()
            }
            p <- GGally::ggpairs(data,
              mapping = aes(color = .data$group, fill = .data$group),
              columns = 1:nfactors,
              columnLabels = Llabel[1:nfactors],
              diag = list(continuous = my_dens),
              lower = list(continuous = my_scatter),
              upper = list(continuous = my_cor),
              title = main
            )
            ## Apply modern theme across all panels (ggpairs is a ggmatrix;
            ## `+ theme()` propagates to every panel). Legacy keeps the default
            ## ggpairs gray-panel look.
            if (use_modern_recipe) {
              p <- p + .modern_theme(11) +
                theme(plot.title = element_text(size = cex.main, face = "plain", hjust = 0))
            } else {
              p <- p + theme(plot.title = element_text(hjust = 0.5))
            }
          } else if (x$Ntr > 1) {
            my_dens <- function(data, mapping, ...) {
              ggplot(data = data, mapping = mapping) +
                geom_density(..., fill = "gray", alpha = 0.5, color = "gray50")
            }
            my_scatter <- function(data, mapping, ...) {
              ggplot(data = data, mapping = mapping) +
                geom_point(..., alpha = 0.4, size = 1.2) +
                scale_color_manual(values = loadings_colors)
            }
            p <- GGally::ggpairs(data,
              mapping = aes(color = .data$group),
              columns = 1:nfactors,
              columnLabels = Llabel[1:nfactors],
              diag = list(continuous = my_dens),
              lower = list(continuous = my_scatter),
              title = main
            )
            if (use_modern_recipe) {
              p <- p + .modern_theme(11) +
                theme(plot.title = element_text(size = cex.main, face = "plain", hjust = 0))
            }
          } else {
            my_dens <- function(data, mapping, ...) {
              ggplot(data = data, mapping = mapping) +
                geom_density(..., fill = "gray", alpha = 0.7, color = "gray50")
            }
            p <- GGally::ggpairs(data,
              mapping = aes(color = .data$group),
              columns = 1:nfactors, upper = "blank",
              columnLabels = Llabel[1:nfactors],
              diag = list(continuous = my_dens),
              title = main
            )
            if (use_modern_recipe) {
              p <- p + .modern_theme(11) +
                theme(plot.title = element_text(size = cex.main, face = "plain", hjust = 0))
            }
          }
        }
        # suppressWarnings(print(p))
        if (isTRUE(return.data)) {
          data$plot_type <- "loadings"
          return(finalize_plot_return(p, data = data, test.out = test.out))
        }
        return(p)
      }
    }
    if (type == "factors") {
      if (is.null(legend.pos) == TRUE) {
        legend.pos <- "bottom"
      }

      if (axis.adjust == TRUE) {
        angle <- 45
        x.v <- 1
        x.h <- 1
      } else {
        angle <- 0
        x.v <- 0
        if (type == "missing") {
          x.h <- 0.5
        } else {
          x.h <- 0
        }
      }
      r <- x$r.cv
      if (!x$method %in% c("gsynth", "ife")) {
        stop("Can't Visualize the Loadings.\n")
      }
      if (x$r.cv == 0) {
        stop("No factors are included in the model.\n")
      }

      time <- x$rawtime
      if (!is.numeric(time[1])) {
        time <- 1:x$T
      }
      if (length(provided_xlim) != 0) {
        show <- which(time >= provided_xlim[1] & time <= provided_xlim[2])
        proportion <- 0
      } else {
        show <- 1:length(time)
      }
      nT <- length(show)
      time.label <- x$rawtime[show]
      F.hat <- x$factor

      if (x$force %in% c(2, 3) & include.FE == TRUE) {
        F.hat <- cbind(x$xi, F.hat)
        r <- r + 1
      }

      if (x$r.cv == 0) {
        message("No factors included in the model.\n")
      } else {
        ## axes labels
        if (is.null(xlab) == TRUE) {
          xlab <- x$index[2]
        } else if (xlab == "") {
          xlab <- NULL
        }
        if (is.null(ylab) == TRUE) {
          ylab <- "Estimate"
        } else if (ylab == "") {
          ylab <- NULL
        }
        ## title
        if (is.null(main) == TRUE) {
          main <- "Latent Factors"
        } else if (main == "") {
          main <- NULL
        }
        ## prepare data
        L.co <- x$lambda.co

        if (x$force %in% c(2:3) & include.FE == TRUE) {
          L.co <- cbind(rep(1, dim(L.co)[1]), L.co)
          r.use <- c(0:(r - 1))
        } else {
          r.use <- c(1:r)
        }
        norm <- sqrt(diag(t(L.co) %*% L.co) / (x$N - x$Ntr))
        data <- cbind.data.frame(
          "time" = rep(time[show], r),
          "factor" = c(F.hat[show, ]) * rep(norm, each = nT),
          "group" = as.factor(c(rep(r.use, each = nT)))
        )
        ## theme
        p <- ggplot(data)
        if (theme.bw == TRUE) {
          p <- p + if (use_modern_recipe) .modern_theme(11) else ggplot2::theme_bw()
        }
        if (gridOff == TRUE) {
          p <- p + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())
        }
        p <- p + xlab(xlab) + ylab(ylab) + ggtitle(main) +
          geom_hline(yintercept = 0, colour = lcolor[1], linewidth = lwidth[1], linetype = ltype[1]) +
          theme(
            legend.position = legend.pos,
            axis.text.x = element_text(angle = angle, hjust = x.h, vjust = x.v),
            plot.title = element_text(
              size = if (use_modern_recipe) cex.main else 20,
              hjust = if (use_modern_recipe) 0 else 0.5,
              face = if (use_modern_recipe) "plain" else "bold",
              margin = margin(10, 0, 10, 0)
            )
          )
        ## main plot
        p <- p + geom_line(aes(time, factor,
          colour = .data$group,
          group = .data$group
        ), linewidth = 0.6)

        # Add subtle points at integer time periods for clarity
        data_int <- data[abs(data$time - round(data$time)) < 1e-8, ]
        if (nrow(data_int) > 0) {
          p <- p + geom_point(aes(time, factor, colour = .data$group, group = .data$group),
                               data = data_int, size = 1.5, show.legend = FALSE)
        }

        # Okabe-Ito colorblind-safe palette
        okabe_ito <- c("#999999", "#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7", "#F0E442", "#000000", "#BEBADA", "#FB8072")
        set.colors <- okabe_ito[1:r]
        p <- p + scale_colour_manual(values = set.colors)

        ## legend
        p <- p + guides(colour = guide_legend(title = "Factor(s)", ncol = 4))

        if (!is.numeric(time.label)) {
          ## label positions for a non-numeric time index (Date, character);
          ## same thinning rule as the other plot types. Before 2.4.7 T.b was
          ## undefined here ("object 'T.b' not found").
          T.b <- if (nT > 20) seq(1, nT, by = ceiling(nT / 20)) else seq_len(nT)
          p <- p +
            scale_x_continuous(expand = c(0, 0), breaks = show[T.b], labels = time.label[T.b])
        }

        ## ylim
        if (is.null(ylim) == FALSE) {
          p <- p + coord_cartesian(ylim = ylim)
        }
        # suppressWarnings(print(p))
        if (isTRUE(return.data)) {
          data$plot_type <- "factors"
          return(finalize_plot_return(p, data = data, test.out = test.out))
        }
        return(p)
      }
    }
  }


  if (!is.null(show.group)) {
    if (is.null(x$group.output[[show.group]]$att.on) & type != "status") {
      stop(paste0(show.group, " doesn't contain treated units. Can't plot.\n"))
    }
  }

  if (type == "status" && !is.null(show.group)) {
    if (!is.null(id)) {
      stop("\"show.group\" can't be used with \"id\" in the status plot.\n")
    }
  }

  if (type == "gap" | type == "equiv") {
    carryoverTest <- FALSE
  }

  if (type == "exit") {
    placeboTest <- FALSE
  }

  ## Gap plot of chosen units (fect #162). With `id`, the gap plot draws the
  ## effects of the chosen treated units, x$eff, by time relative to the
  ## treatment onset, x$T.on (the relative time of the default gap plot). At
  ## each relative time it averages the chosen units' cells (unweighted, as
  ## the counterfactual plot averages several units). It draws a band when
  ## the fit kept parametric bootstrap draws (see below), and no test
  ## statistics or equivalence bounds.
  unit.gap <- type == "gap" && !is.null(id)
  if (unit.gap) {
    if (loo == 1) {
      stop("\"loo\" and \"dloo\" can't be used with \"id\" in the gap plot: ",
           "leave-one-out estimates are stored for the average effect only.",
           call. = FALSE)
    }
    if (!is.null(show.group)) {
      stop("\"show.group\" can't be used with \"id\" in the gap plot.",
           call. = FALSE)
    }
    unit.gap.id <- unique(as.character(id))
    unit.gap.pos <- match(unit.gap.id, as.character(x$id))
    if (anyNA(unit.gap.pos)) {
      bad <- unit.gap.id[is.na(unit.gap.pos)]
      removed <- bad[bad %in% as.character(x$remove.id)]
      unknown <- setdiff(bad, removed)
      stop(paste0(
        if (length(unknown) > 0) {
          paste0("Unit(s) in \"id\" not in the data: ",
                 paste(unknown, collapse = ", "), ".")
        },
        if (length(unknown) > 0 && length(removed) > 0) " ",
        if (length(removed) > 0) {
          paste0("Unit(s) in \"id\" removed from the fit (see fit$remove.id): ",
                 paste(removed, collapse = ", "), ".")
        }
      ), call. = FALSE)
    }
    not.treated <- !(unit.gap.pos %in% x$tr)
    if (any(not.treated)) {
      stop("Unit(s) in \"id\" never treated (control units): ",
           paste(unit.gap.id[not.treated], collapse = ", "),
           ". The gap plot with \"id\" shows treated units only.",
           call. = FALSE)
    }
    unit.gap.T.on <- as.matrix(x$T.on)[, unit.gap.pos, drop = FALSE]
    unit.gap.eff <- as.matrix(x$eff)[, unit.gap.pos, drop = FALSE]
    unit.gap.ok <- !is.na(unit.gap.T.on) & !is.na(unit.gap.eff)
    no.cell <- colSums(unit.gap.ok) == 0
    if (any(no.cell)) {
      stop("Unit(s) in \"id\" have no period with both an estimated effect ",
           "and a time relative to the treatment onset (for example, a unit ",
           "treated from its first period): ",
           paste(unit.gap.id[no.cell], collapse = ", "), ".",
           call. = FALSE)
    }
    unit.gap.rel <- unit.gap.T.on[unit.gap.ok]
    unit.gap.val <- unit.gap.eff[unit.gap.ok]
    unit.gap.time <- sort(unique(unit.gap.rel))
    unit.gap.att <- as.numeric(tapply(unit.gap.val, unit.gap.rel, mean))
    unit.gap.count <- as.numeric(table(unit.gap.rel))
    ## Band. The parametric bootstrap simulates a unit's prediction error (a
    ## control unit plays the treated unit), so its draws measure the chosen
    ## units' own noise; with keep.sims = TRUE (gsynth always keeps them) they
    ## are in x$eff.boot, the treated units first, in x$tr order, centered at
    ## 0. At each relative time the chosen cells' draws are averaged within
    ## each replication, and the interval follows the fit's ci.method and
    ## level, as the average's interval does. The case bootstrap and the
    ## jackknife keep each unit's own outcomes fixed, so they cannot measure
    ## its noise: those fits draw the estimates only, with a message.
    unit.gap.est <- unit.gap.bound <- unit.gap.note <- NULL
    unit.gap.boot <- x[["eff.boot"]]
    if (is.null(x[["est.att"]])) {
      unit.gap.note <- "Uncertainty estimates not available.\n"
    } else if (is.null(x[["vartype"]])) {
      unit.gap.note <- paste0(
        "The gap plot with \"id\" draws the chosen units' estimates without ",
        "a band: the fit does not record its variance type, as fits made ",
        "with older versions of fect do. Refit with this version for a band.")
    } else if (identical(x[["vartype"]], "conformal")) {
      unit.gap.note <- paste0(
        "The gap plot with \"id\" draws the chosen units' estimates without ",
        "a band. A conformal fit's intervals for each treated unit and date ",
        "are in fit$conformal$unit.")
    } else if (!identical(x[["vartype"]], "parametric")) {
      unit.gap.note <- paste0(
        "The gap plot with \"id\" draws the chosen units' estimates without ",
        "a band: a band needs parametric bootstrap draws (in fect: ",
        "vartype = \"parametric\" and keep.sims = TRUE; in gsynth: ",
        "inference = \"parametric\"). The bootstrap over units and the ",
        "jackknife keep each unit's own outcomes fixed, so they cannot ",
        "measure its own noise.")
    } else if (is.null(unit.gap.boot) || length(dim(unit.gap.boot)) != 3L) {
      unit.gap.note <- paste0(
        "The gap plot with \"id\" draws the chosen units' estimates without ",
        "a band: the fit did not keep its bootstrap draws. Refit with ",
        "keep.sims = TRUE for a band.")
    } else {
      nb <- dim(unit.gap.boot)[3]
      unit.gap.col <- match(unit.gap.pos, x$tr)
      unit.gap.draws <- t(matrix(vapply(unit.gap.time, function(s) {
        cells <- which(unit.gap.ok & unit.gap.T.on == s, arr.ind = TRUE)
        v <- unit.gap.boot[cbind(rep(cells[, 1], times = nb),
                                 rep(unit.gap.col[cells[, 2]], times = nb),
                                 rep(seq_len(nb), each = nrow(cells)))]
        colMeans(matrix(v, nrow = nrow(cells)), na.rm = TRUE)
      }, numeric(nb)), nrow = nb))
      unit.gap.alpha <- x[["ci.alpha"]]
      if (!is.numeric(unit.gap.alpha) || length(unit.gap.alpha) != 1L ||
          is.na(unit.gap.alpha)) {
        unit.gap.alpha <- 0.05 # fits made before fect 2.4.7 do not record it
      }
      unit.gap.se <- apply(unit.gap.draws, 1, function(v) sd(v, na.rm = TRUE))
      if (identical(x[["ci.method"]], "basic")) {
        ci <- .basic_ci_shifted(unit.gap.att, unit.gap.draws,
                                unit.gap.alpha, shift = TRUE)
        ci90 <- .basic_ci_shifted(unit.gap.att, unit.gap.draws,
                                  2 * unit.gap.alpha, shift = TRUE)
      } else {
        ci <- cbind(unit.gap.att - unit.gap.se * qnorm(1 - unit.gap.alpha / 2),
                    unit.gap.att + unit.gap.se * qnorm(1 - unit.gap.alpha / 2))
        ci90 <- cbind(unit.gap.att - unit.gap.se * qnorm(1 - unit.gap.alpha),
                      unit.gap.att + unit.gap.se * qnorm(1 - unit.gap.alpha))
      }
      unit.gap.est <- cbind(unit.gap.att, unit.gap.se, ci, NA_real_,
                            unit.gap.count)
      colnames(unit.gap.est) <- c("ATT", "S.E.", "CI.lower", "CI.upper",
                                  "p.value", "count")
      unit.gap.bound <- ci90
      colnames(unit.gap.bound) <- c("CI.lower", "CI.upper")
      rownames(unit.gap.est) <- rownames(unit.gap.bound) <- unit.gap.time
    }
    if (identical(plot.ci, "none")) {
      unit.gap.note <- NULL # the user asked for no interval
    }
    ## the fit's tests are about the average; this plot shows none, so
    ## return.test = TRUE returns NULL for it
    test.out <- NULL
    if (is.null(main)) {
      main <- if (length(unit.gap.pos) == 1) {
        paste(x$index[1], "=", unit.gap.id)
      } else {
        paste0("Average over ", length(unit.gap.pos), " units")
      }
    }
    ## count bars: the number of chosen cells at each relative time; for one
    ## unit they would all be 1, so they are not drawn
    if (length(unit.gap.pos) == 1) {
      show.count <- FALSE
    }
  }

  if (!is.null(plot.ci)) {
    if (!plot.ci %in% c("0.9", "0.95", "none")) {
      stop("\"plot.ci\" must be one of \"0.95\", \"0.9\" or \"none\".")
    }
    if (plot.ci %in% c("0.9", "0.95") && is.null(x$est.att) && !unit.gap) {
      stop("No uncertainty estimates.")
    }
    if (plot.ci == "0.9" && type %in% c("gap", "exit")) {
      warning("90% CI in gap plots or exiting treatment plots.\n")
    }
    if (plot.ci == "0.95" && type == "equiv") {
      warning("95% CI in equivalence test plots.\n")
    }
  } else { # default settings for plot.ci
    if (is.null(x$est.att)) {
      plot.ci <- "none"
    } else if (type == "equiv") {
      plot.ci <- "0.9"
    } else { # gap plot or exiting plot
      plot.ci <- "0.95"
    }
  }

  if (plot.ci == "0.95") {
    plot.ci <- "95"
  }
  if (plot.ci == "0.9") {
    plot.ci <- "90"
  }
  if (unit.gap && is.null(unit.gap.est)) {
    plot.ci <- "none" # no band for the chosen units (see unit.gap.note)
  }

  if (type == "equiv" && plot.ci == "none") {
    stop("No uncertainty estimates. Can't perform equivalence tests.\n")
  }

  if ((placeboTest | carryoverTest) && plot.ci == "none" && type != "status" && !unit.gap) {
    stop("No uncertainty estimates. Can't perform placebo test or carryover test.\n")
  }

  # if (!connected) {
  #     if (is.null(plot.ci)) {
  #         plot.ci.point <- "both"
  #     } else {
  #         plot.ci.point <- plot.ci
  #     }
  #     plot.ci <- "both"
  # }

  ## Resolve `highlight`: NULL / TRUE / FALSE / character subset of
  ## c("placebo", "carryover", "carryover.rm"). The character form selects
  ## which test types receive the colored-glyph (and optional rectangle)
  ## treatment; other test periods render as plain circles.
  has_rm_cells <- {
    K <- x$carryover.rm
    is.numeric(K) && length(K) == 1L && !is.na(K) && K > 0
  }

  highlight.types <- character(0)
  if (is.null(highlight)) {
    ## auto: highlight every test type that ran at fit time
    if (placeboTest)    highlight.types <- c(highlight.types, "placebo")
    if (carryoverTest)  highlight.types <- c(highlight.types, "carryover")
    if (has_rm_cells)   highlight.types <- c(highlight.types, "carryover.rm")
    highlight <- length(highlight.types) > 0
  } else if (is.character(highlight)) {
    valid_types <- c("placebo", "carryover", "carryover.rm", "none")
    bad <- setdiff(highlight, valid_types)
    if (length(bad) > 0) {
      stop("`highlight` must be NULL, TRUE, FALSE, or a character subset of ",
           paste(sQuote(valid_types[-length(valid_types)]), collapse = ", "),
           ". Got: ", paste(sQuote(bad), collapse = ", "), ".")
    }
    highlight.types <- setdiff(highlight, "none")
    highlight <- length(highlight.types) > 0
  } else if (isTRUE(highlight)) {
    if (placeboTest)    highlight.types <- c(highlight.types, "placebo")
    if (carryoverTest)  highlight.types <- c(highlight.types, "carryover")
    if (has_rm_cells)   highlight.types <- c(highlight.types, "carryover.rm")
  }
  ## isFALSE(highlight): highlight.types stays character(0); nothing highlighted.

  if (is.null(bound) == FALSE) {
    if (!bound %in% c("none", "min", "equiv", "both")) {
      stop("\"bound\" option misspecified.")
    }
  } else { # default settings for bound
    if (type == "equiv") {
      bound <- "both"
    } else {
      bound <- "none"
    }
  }
  if (unit.gap) {
    bound <- "none" # no equivalence bounds in the gap plot of chosen units
  }

  if (is.null(xlim) == FALSE) {
    if (is.numeric(xlim) == FALSE) {
      stop("Some element in \"xlim\" is not numeric.")
    } else {
      if (length(xlim) != 2) {
        stop("xlim must be of length 2.")
      }
    }
  }
  if (is.null(ylim) == FALSE) {
    if (is.numeric(ylim) == FALSE) {
      stop("Some element in \"ylim\" is not numeric.")
    } else {
      if (length(ylim) != 2) {
        stop("ylim must be of length 2.")
      }
    }
  }

  if (is.null(xlab) == FALSE) {
    if (is.character(xlab) == FALSE) {
      stop("\"xlab\" is not a string.")
    } else {
      xlab <- xlab[1]
    }
  }
  if (is.null(ylab) == FALSE) {
    if (is.character(ylab) == FALSE) {
      stop("\"ylab\" is not a string.")
    } else {
      ylab <- ylab[1]
    }
  }

  stats.given <- !is.null(stats)
  if (!is.null(stats)) {
    if (!placeboTest && !carryoverTest) {
      for (i in 1:length(stats)) {
        if (!stats[i] %in% c("none", "F.p", "F.equiv.p", "F.stat", "equiv.p")) {
          stop("Choose \"stats\" from c(\"none\", \"F.stat\", \"F.p\", \"F.equiv.p\", \"equiv.p\").")
        }
      }
    } else if (placeboTest) {
      for (i in 1:length(stats)) {
        if (!stats[i] %in% c("none", "placebo.p", "equiv.p")) {
          stop("Choose \"stats\" from c(\"none\", \"placebo.p\", \"equiv.p\").")
        }
      }
    } else if (carryoverTest) { # carry over test
      for (i in 1:length(stats)) {
        if (!stats[i] %in% c("none", "carryover.p", "equiv.p")) {
          stop("Choose \"stats\" from c(\"none\", \"carryover.p\", \"equiv.p\").")
        }
      }
    }
    if ("none" %in% stats) {
      stats <- "none"
    }
  } else { # default settings for the option stats
    if (type == "gap") {
      if (placeboTest == TRUE) {
        stats <- c("placebo.p", "equiv.p")
      } else {
        stats <- c("none")
      }
    } else if (type == "equiv") {
      stats <- c("F.p", "equiv.p")
      if (placeboTest == TRUE) {
        stats <- c("placebo.p", "equiv.p")
      }
    } else if (type == "exit") {
      if (carryoverTest == TRUE) {
        stats <- c("carryover.p", "equiv.p")
      } else {
        stats <- "none"
      }
    } else {
      stats <- "none"
    }
  }
  if (unit.gap) {
    stats <- "none" # no test statistics in the gap plot of chosen units
  }

  ## binary (probit) fits: no equivalence tests, since there is no margin on
  ## the probability scale; the placebo and carryover tests still apply
  if (isTRUE(binary)) {
    binary.equiv.msg <- paste0(
      "Equivalence tests are not available for binary outcomes. Check pre-trends ",
      "with the pre-treatment estimates in plot(type = \"gap\"), or with a placebo ",
      "test (placeboTest = TRUE in fect()).")
    if (type == "equiv" || (stats.given && any(stats %in% c("equiv.p", "F.equiv.p"))))
      stop(binary.equiv.msg, call. = FALSE)
    stats <- setdiff(stats, c("equiv.p", "F.equiv.p"))
    if (length(stats) == 0) stats <- "none"
  }

  if (type == "calendar") {
    if (identical(x[["vartype"]], "conformal")) {
      ## no conformal band for the smoothed calendar-time curve
      x$est.eff.calendar.fit <- NULL
      x$est.eff.calendar.fit.group <- NULL
    }
    if (!use_loess) {
      x$eff.calendar.fit <- NULL
      x$est.eff.calendar.fit <- NULL
      x$eff.calendar.fit.group <- NULL
      x$est.eff.calendar.fit.group <- NULL
    }
    calendar_att_avg <- x$att.avg
    stats <- "none"
  }

  # names for all statistics
  if (!("none" %in% stats)) {
    if (is.null(stats.labs) == FALSE) {
      if (length(stats.labs) != length(stats)) {
        stop("\"stats.lab\" should have the same length as \"stats\".")
      }
    } else {
      stats.labs <- rep(NA, length(stats))
      for (i in 1:length(stats)) {
        if (stats[i] == "F.p") {
          stats.labs[i] <- "F test p-value"
        }
        if (stats[i] == "F.equiv.p") {
          stats.labs[i] <- "F equivalence test p-value"
        }
        if (stats[i] == "F.stat") {
          stats.labs[i] <- "F statistics"
        }
        if (stats[i] == "placebo.p") {
          stats.labs[i] <- "Placebo test p-value"
        }
        if (stats[i] == "carryover.p") {
          stats.labs[i] <- "Carryover effect test p-value"
        }
        if (stats[i] == "equiv.p") {
          if (placeboTest) {
            stats.labs[i] <- "Placebo equivalence test p-value"
          } else if (carryoverTest) {
            stats.labs[i] <- "Carryover effect equivalence test p-value"
          } else {
            stats.labs[i] <- "Equivalence test p-value"
          }
        }
      }
    }
  }

  # titles; xlim and ylim
  ytitle <- NULL
  bound.old <- bound
  if (type == "gap") { # classic plots or placebo tests
    maintext <- "Estimated ATT"
    ytitle <- paste("Effect on", x$Y)
    if (placeboTest == 1) {
      maintext <- "Placebo Test"
    }
  } else if (type == "equiv") { # equiv plot is a gap plot (with some options changes)
    if (is.null(x$est.att)) {
      stop("No uncertainty estimates.\n")
    }
    # classic equivalence test:
    if (length(xlim) != 0 && xlim[2] > 0) {
      xlim[2] <- 0.2
    }
    if (loo == 0) {
      maintext <- "Equivalence Test"
      # ytitle <- paste("Residual Average of",x$Y)
      ytitle <- paste("Effect on", x$Y)
    } else {
      # loo equivalence test
      maintext <- "Leave-one-out Equivalence Test"
      ytitle <- paste("Effect on", x$Y)
    }
  } else if (type == "exit") {
    maintext <- "Estimated ATT"
    ytitle <- paste("Effect on", x$Y)
    if (carryoverTest == 1) {
      maintext <- "Carryover Effects"
    }
  } else if (type == "calendar") {
    maintext <- if (isTRUE(relative.time)) "CATT by Relative Time" else "CATT by Calendar Time"
    ytitle <- paste("Effect on", x$Y)
  } else if (type == "heterogeneous") {
    covariate_label <- if (is.character(covariate) && length(covariate) == 1 && covariate != "") covariate else "M"
    maintext <- paste("CATT by", covariate_label)
    ytitle <- paste("Effect on", x$Y)
  } else if (type == "box") {
    maintext <- "Individual Treatment Effects"
    ytitle <- paste("Effect on", x$Y)
  }

  if (is.logical(legendOff) == FALSE & is.numeric(legendOff) == FALSE) {
    stop("\"legendOff\" is not a logical flag.")
  }
  if (is.logical(gridOff) == FALSE & is.numeric(gridOff) == FALSE) {
    stop("\"gridOff\" is not a logical flag.")
  }

  if (is.null(main) == FALSE) {
    if (is.character(main) == FALSE) {
      stop("\"main\" is not a string.")
    } else {
      main <- main[1]
    }
  }
  if (axis.adjust == TRUE) {
    angle <- 45
    x.v <- 1
    x.h <- 1
  } else {
    angle <- 0
    x.v <- 0
    if (type == "status" || type == "heterogeneous" || type == "calendar") {
      x.h <- 0.5
    } else {
      x.h <- 0
    }
  }

  #### font size
  ## Defaults differ by recipe: modern (theme.bw + !legacy.style) is
  ## publication-sized; legacy / classic preserve the larger pre-2.3.1 sizes.
  .cex_main_default    <- if (publication_recipe) 18 else if (use_modern_recipe) 11 else 16
  .cex_lab_default     <- if (publication_recipe) 18 else if (use_modern_recipe) 9  else 15
  .cex_axis_default    <- if (publication_recipe) 12 else if (use_modern_recipe) 8  else 15
  .cex_legend_default  <- if (publication_recipe) 11 else if (use_modern_recipe) 9  else 15
  .cex_text_default    <- if (use_modern_recipe) 3.0 else 5

  ## title
  if (is.null(cex.main) == FALSE) {
    if (is.numeric(cex.main) == FALSE) {
      stop("\"cex.main\" is not numeric.")
    }
    cex.main <- .cex_main_default * cex.main
  } else {
    cex.main <- .cex_main_default
  }
  ## subtitle
  if (is.null(cex.main.sub) == FALSE) {
    if (is.numeric(cex.main.sub) == FALSE) {
      stop("\"cex.main.sub\" is not numeric.")
    }
    cex.main.sub <- .cex_main_default * cex.main.sub
  } else {
    cex.main.sub <- .cex_main_default
  }
  ## axis label
  if (is.null(cex.lab) == FALSE) {
    if (is.numeric(cex.lab) == FALSE) {
      stop("\"cex.lab\" is not numeric.")
    }
    cex.lab <- .cex_lab_default * cex.lab
  } else {
    cex.lab <- .cex_lab_default
  }
  ## axis number
  if (is.null(cex.axis) == FALSE) {
    if (is.numeric(cex.axis) == FALSE) {
      stop("\"cex.axis\" is not numeric.")
    }
    cex.axis <- .cex_axis_default * cex.axis
  } else {
    cex.axis <- .cex_axis_default
  }
  ## legend
  if (is.null(cex.legend) == FALSE) {
    if (is.numeric(cex.legend) == FALSE) {
      stop("\"cex.legend\" is not numeric.")
    }
    cex.legend <- .cex_legend_default * cex.legend
  } else {
    cex.legend <- .cex_legend_default
  }
  ## text
  if (is.null(cex.text) == FALSE) {
    if (is.numeric(cex.text) == FALSE) {
      stop("\"cex.text\" is not numeric.")
    }
    cex.text <- .cex_text_default * cex.text
  } else {
    cex.text <- .cex_text_default
  }

  publication_sizes_resolved <- TRUE

  ## text label position
  if (!is.null(stats.pos)) {
    if (length(stats.pos) != 2) {
      stop(" \"stats.pos\" must be of length 2. ")
    }
  }

  # key function
  # generate a data frame contains the results for the plots
  # colnames of est.att: ATT S.E. CI.lower CI.upper p.value count CI.lower.90 CI.upper.90
  est.bound <- est.att <- NULL
  if (!is.null(show.group)) {
    target.group <- x$est.group.output[[show.group]]
    info.group <- x$group.output[[show.group]]

    x$att <- info.group$att.on
    x$time <- info.group$time.on
    x$count <- info.group$count.on
    x$time.off <- info.group$time.off
    x$count.off <- info.group$count.off

    x$est.att <- target.group$att.on
    x$att.bound <- target.group$att.on.bound
    x$att.boot <- target.group$att.on.boot

    x$est.att.off <- target.group$att.off
    x$att.off.bound <- target.group$att.off.bound

    x$est.placebo <- target.group$att.placebo
    x$est.carryover <- target.group$att.carryover

    if (loo == 1) {
      loo.group <- x$pre.est.group.output[[show.group]]
      x$pre.est.att <- loo.group$pre.est.att
      x$pre.att.bound <- loo.group$pre.att.bound
      x$pre.att.boot <- loo.group$pre.att.boot
    }

    if (type == "status") {
      NN <- dim(x$obs.missing)[2]
      TT <- dim(x$obs.missing)[1]
      T.name <- rownames(x$obs.missing)
      N.name <- colnames(x$obs.missing)
      use.obs.missing <- x$obs.missing[which(x$G == x$g.level[show.group])]
      use.id <- colnames(x$obs.missing)
      use.index <- apply(x$G, 2, mean)
      use.id <- use.id[which(use.index == x$g.level[show.group])]
      use.obs.missing <- matrix(use.obs.missing, nrow = TT)
      rownames(use.obs.missing) <- T.name
      colnames(use.obs.missing) <- use.id
      x$obs.missing <- use.obs.missing
    }
  }

  use.balance <- FALSE
  if (!is.null(x$balance.period) & balance == TRUE) {
    x$att <- x$balance.att
    x$time <- x$balance.time
    x$count <- x$balance.count
    x$att.avg <- x$balance.avg.att
    x$est.att <- x$est.balance.att
    x$att.bound <- x$balance.att.bound
    x$att.boot <- x$balance.att.boot
    x$est.placebo <- x$est.balance.placebo
    x$obs.missing <- x$obs.missing.balance
    use.balance <- TRUE
  }

  ## As of fect 2.3.1, when W is supplied at fit time, all canonical slots
  ## (att, time, count, att.avg, est.att, est.avg, att.boot, att.bound,
  ## est.placebo, est.carryover, and off variants) already carry W-weighted
  ## values. No swap needed here.
  use.weight <- !is.null(x$W)

  ## gap plot of chosen units: their own series and band replace the average
  ## ones (after the balance swap above, which does not apply to them)
  if (unit.gap) {
    x$time <- unit.gap.time
    x$att <- unit.gap.att
    x$count <- unit.gap.count
    ## without a band, plot.ci is "none" and the average's est.att stays
    ## (removing it would let x$est.att partially match est.att90)
    if (!is.null(unit.gap.est)) {
      x$est.att <- unit.gap.est
      x$att.bound <- unit.gap.bound
    }
  }


  if (!is.null(x$est.att)) { # have uncertainty estimation
    est.att <- x$est.att
    est.bound <- x$att.bound

    colnames(est.bound) <- c("CI.lower.90", "CI.upper.90") ## 90% ci
    est.att <- cbind(est.att, est.bound)
    pre.est.att <- pre.att.bound <- NULL
    if (loo == 1) { ## replace pre-treatment period with loo results
      pre.est.att <- x$pre.est.att
      pre.att.bound <- x$pre.att.bound
      colnames(pre.att.bound) <- c("CI.lower.90", "CI.upper.90") ## 90% ci
      pre.est.att <- cbind(pre.est.att, pre.att.bound)
      t0 <- t1 <- NULL
      t.s <- t.e <- NULL
      t0 <- rownames(pre.est.att)
      t1 <- rownames(est.att)
      t.s <- which(t1 == t0[1])
      t.e <- which(t1 == t0[length(t0)])
      est.att[t.s:t.e, ] <- pre.est.att
    }
  }

  # est.att.off for the exit plot
  est.bound.off <- est.att.off <- NULL
  if (!is.null(x$est.att.off)) {
    est.att.off <- x$est.att.off
    est.bound.off <- x$att.off.bound
    colnames(est.bound.off) <- c("CI.lower.90", "CI.upper.90") ## 90% ci
    est.att.off <- cbind(est.att.off, est.bound.off)
  }

  ## -------------------------------##
  ## Plotting
  ## -------------------------------##
  ## positions of the rows among all periods in the data: a fit that dropped
  ## periods still counts them in its event times
  row_pos <- if (is.null(x$periods.all)) {
    seq_along(x$rawtime)
  } else {
    match(x$rawtime, x$periods.all)
  }
  align_time_series <- function(Y, T0_counts, D_full, tr_idx_logical_full) {
    # Y: T × N matrix; T0_counts: length-N vector (last period before treatment)
    T_rows <- nrow(Y)
    N_tr <- ncol(Y)
    # subset out just the treated columns of D_full
    D_tr <- D_full[, tr_idx_logical_full, drop = FALSE]
    if (ncol(D_tr) != N_tr) {
      stop("Number of columns in Y and in D_full[,tr_idx] must match.")
    }

    # compute timeline
    T0_valid <- T0_counts[!is.na(T0_counts) & is.finite(T0_counts)]
    if (length(T0_valid) == 0) {
      return(list(
        timeline = integer(0),
        Y_aug    = matrix(NA_real_, 0, N_tr)
      ))
    }
    min_rel <- row_pos[1] - max(T0_valid)
    max_rel <- row_pos[T_rows] - min(T0_valid)
    timeline <- if (min_rel > max_rel) integer(0) else seq(min_rel, max_rel)

    # build aligned matrix
    Y_aug <- matrix(NA_real_, nrow = length(timeline), ncol = N_tr)
    if (length(timeline) > 0) rownames(Y_aug) <- as.character(timeline)

    for (i in seq_len(N_tr)) {
      t0 <- T0_counts[i]
      if (!is.finite(t0)) next
      for (t_abs in seq_len(T_rows)) {
        rel_time <- row_pos[t_abs] - t0
        row_idx <- match(as.character(rel_time), rownames(Y_aug))
        if (is.na(row_idx)) next
        include <- (rel_time <= 0) ||
          (t_abs <= nrow(D_tr) && D_tr[t_abs, i] == 1 && !is.na(D_tr[t_abs, i]))
        if (include) Y_aug[row_idx, i] <- Y[t_abs, i]
      }
    }

    list(timeline = timeline, Y_aug = Y_aug)
  }

  ct.adjust <- function(Y.tr, Y.ct, T0_counts, D_full, tr_idx_logical_full) {
    # align both
    res.tr <- align_time_series(Y.tr, T0_counts, D_full, tr_idx_logical_full)
    res.ct <- align_time_series(Y.ct, T0_counts, D_full, tr_idx_logical_full)

    # mask treated where control missing
    res.tr$Y_aug[is.na(res.ct$Y_aug)] <- NA_real_

    # compute row‐means
    if (length(res.tr$timeline) > 0) {
      Y.tr.bar <- apply(res.tr$Y_aug, 1, mean, na.rm = TRUE)
      Y.ct.bar <- apply(res.ct$Y_aug, 1, mean, na.rm = TRUE)
      Y.tr.bar[is.nan(Y.tr.bar)] <- NA_real_
      Y.ct.bar[is.nan(Y.ct.bar)] <- NA_real_
      Yb <- cbind(Y.tr.bar, Y.ct.bar)
      colnames(Yb) <- c("Y.tr.bar", "Y.ct.bar")
    } else {
      Yb <- matrix(NA_real_, 0, 2,
        dimnames = list(NULL, c("Y.tr.bar", "Y.ct.bar"))
      )
    }

    list(
      timeline = res.tr$timeline,
      Y.tr.aug = res.tr$Y_aug,
      Y.ct.aug = res.ct$Y_aug,
      Yb       = Yb
    )
  }

  if (type %in% c("counterfactual", "ct")) {
    # --- Basic Setup ---
    scaleFUN <- function(x) sprintf("%.f", x)

    if (!raw %in% c("none", "band", "all")) {
      cat("\"raw\" option misspecifed. Reset to \"none\".\n")
      raw <- "none"
    }
    if (axis.adjust == TRUE) {
      angle <- 45
      x.v <- 1
      x.h <- 1
    } else {
      angle <- 0
      x.v <- 0
      x.h <- 0.5
    }

    plot_xlim <- xlim
    if (!is.null(xlim)) {
      if (is.numeric(xlim) && length(xlim) == 2) {
        proportion <- 0 # When xlim is given, don't filter by proportion
      } else {
        warning("Invalid xlim provided. It must be a numeric vector of length 2. Ignoring xlim.")
      }
    }


    # --- Data Extraction and Cleaning ---
    subset <- 1:x$N
    subset.tr <- x$tr
    if (!is.null(id)) {
      subset.tr <- which(x$id %in% as.character(id))
      if (!all(subset.tr %in% x$tr) || length(subset.tr) < 1) {
        stop("One or more of the units given in \"id\" is not treated.\n")
      }
      x$Y.avg <- NULL
      subset <- sort(c(subset.tr, x$co))
    }
    tr <- x$tr
    co <- x$co
    I_orig <- x$I
    II_orig <- x$II
    Y_orig <- x$Y.dat
    Y.ct_orig <- x$Y.ct
    D_orig <- x$D.dat
    rawid_orig <- x$id
    time_orig_vec <- x$rawtime
    TT_dim <- dim(Y_orig)[1]
    if (!is.numeric(time_orig_vec[1])) {
      time_orig_vec <- 1:TT_dim
    }
    I_mat <- as.matrix(I_orig)[, subset]
    colnames(I_mat) <- rawid_orig[subset]
    rownames(I_mat) <- time_orig_vec
    II_mat <- as.matrix(II_orig)[, subset]
    colnames(II_mat) <- rawid_orig[subset]
    rownames(II_mat) <- time_orig_vec
    Y_mat <- as.matrix(Y_orig)[, subset]
    colnames(Y_mat) <- rawid_orig[subset]
    rownames(Y_mat) <- time_orig_vec
    Y.ct_mat <- as.matrix(Y.ct_orig)[, subset]
    colnames(Y.ct_mat) <- rawid_orig[subset]
    rownames(Y.ct_mat) <- time_orig_vec
    D_mat <- as.matrix(D_orig)[, subset]
    colnames(D_mat) <- rawid_orig[subset]
    rownames(D_mat) <- time_orig_vec
    if (!is.null(id)) {
      tr_idx_logical <- (1:ncol(Y_mat)) %in% which(x$id[subset] %in% as.character(id))
    } else {
      tr_idx_logical <- (1:ncol(Y_mat)) %in% tr
    }
    I.tr <- I_mat[, tr_idx_logical, drop = FALSE]
    II.tr <- II_mat[, tr_idx_logical, drop = FALSE]
    D.tr <- D_mat[, tr_idx_logical, drop = FALSE]
    Y.tr <- Y_mat[, tr_idx_logical, drop = FALSE]
    Y.ct <- Y.ct_mat[, tr_idx_logical, drop = FALSE]
    co_idx_logical <- (1:ncol(Y_mat)) %in% co
    Y.co <- Y_mat[, co_idx_logical, drop = FALSE]

    if (!0 %in% I.tr) {
      pre <- as.matrix(D.tr == 0 & II.tr == 1)
    } else {
      pre <- as.matrix(D.tr == 0 & I.tr == 1 & II.tr == 1)
    }
    T0 <- apply(x$D.dat[, subset.tr, drop = FALSE], 2, function(col) {
      first_one <- which(col == 1)[1]
      if (is.na(first_one)) length(col) else first_one - 1
    })
    if (!is.null(x$periods.all)) {
      ## as positions among all periods; treatment may start in a dropped one
      T0 <- vapply(seq_along(T0), function(j) {
        if (T0[j] == nrow(x$D.dat)) return(length(x$periods.all) + 0)
        s <- x$T.on[T0[j] + 1, subset.tr[j]]
        row_pos[T0[j] + 1] - if (is.na(s)) 1 else s
      }, 0)
    }
    id.tr_names <- colnames(Y.tr)
    id.co_names <- colnames(Y.co)
    sameT0 <- length(unique(T0)) == 1
    is_case1_scenario <- length(id.tr_names) == 1 || sameT0 == TRUE

    if (is_case1_scenario) {
      num_treated_units_for_plot <- ncol(D.tr)
      num_time_periods_for_plot <- nrow(D.tr)
      if (num_treated_units_for_plot > 0 && num_time_periods_for_plot > 0) {
        for (j_unit_idx in 1:num_treated_units_for_plot) {
          first_treated_period_indices_for_unit <- which(D.tr[, j_unit_idx] == 1)
          if (length(first_treated_period_indices_for_unit) > 0) {
            first_ever_treated_period_row_idx <- min(first_treated_period_indices_for_unit)
            for (t_row_idx in first_ever_treated_period_row_idx:num_time_periods_for_plot) {
              if (is.na(D.tr[t_row_idx, j_unit_idx]) || D.tr[t_row_idx, j_unit_idx] == 0) {
                Y.tr[t_row_idx, j_unit_idx] <- NA
                Y.ct[t_row_idx, j_unit_idx] <- NA
              }
            }
          }
        }
      }
    }
    Y.ct[is.na(Y.tr)] <- NA_real_
    Yb <- cbind(apply(Y.tr, 1, mean, na.rm = TRUE), apply(Y.ct, 1, mean, na.rm = TRUE))
    colnames(Yb) <- c("Tr_Avg", "Ct_Avg")

    if (is.null(shade.post)) {
      shade.post <- TRUE
    } else if (!is.logical(shade.post)) {
      stop("Option \"shade.post\" must be logical (TRUE/FALSE).")
    }
    if (legendOff == TRUE) {
      legend.pos <- "none"
    } else {
      if (is.null(legend.pos)) {
        legend.pos <- "bottom"
      }
    }
    y_data_for_range_calc <- c()
    Y.tr[is.na(Y.ct)] <- NA_real_
    # Case 1: Single Treated Unit or All Treated Units have Same T0 (Absolute Time)
    if (is_case1_scenario) {
      plot_time_abs <- time_orig_vec
      time_bf_abs_val <- NA
      time_step_abs <- if (length(plot_time_abs) > 1) min(diff(sort(unique(plot_time_abs))), na.rm = TRUE) else 1
      if (!is.finite(time_step_abs) || time_step_abs <= 0) time_step_abs <- 1
      if (sameT0) {
        unique_t0_val_count <- unique(T0)[1]
        all_time_abs <- plot_time_abs
        if (is.numeric(x$periods.all)) {
          all_time_abs <- x$periods.all
        } else if (!is.null(x$periods.all)) {
          ## dates or labels: the axis counts the rows, so count the rows
          ## before treatment
          unique_t0_val_count <- sum(row_pos <= unique_t0_val_count)
        }
        if (!is.na(unique_t0_val_count) && unique_t0_val_count >= 0 && (unique_t0_val_count + 1) <= length(all_time_abs)) {
          time_bf_abs_val <- all_time_abs[unique_t0_val_count + 1]
        } else if (!is.na(unique_t0_val_count) && unique_t0_val_count == length(all_time_abs)) {
          time_bf_abs_val <- all_time_abs[length(all_time_abs)] + time_step_abs
        }
      }
      vline_pos_abs <- if (!is.na(time_bf_abs_val)) time_bf_abs_val - (time_step_abs / 2) else NA

      # Determine which points to show based on provided_xlim (un-padded)
      show_abs <- 1:length(plot_time_abs)
      if (!is.null(provided_xlim)) {
        show_abs_check <- which(plot_time_abs >= provided_xlim[1] & plot_time_abs <= provided_xlim[2])
        if (length(show_abs_check) == 0) {
          warning("No data points in xlim range.")
        } else {
          show_abs <- show_abs_check
        }
      }

      counts_for_filtering_abs <- apply(Y.tr, 1, function(row) sum(!is.na(row)))
      max_count_for_filtering_abs <- max(counts_for_filtering_abs, na.rm = TRUE)
      if (is.finite(max_count_for_filtering_abs) && max_count_for_filtering_abs > 0) {
        indices_from_proportion_abs <- which(counts_for_filtering_abs >= proportion * max_count_for_filtering_abs)
        show_abs <- intersect(show_abs, indices_from_proportion_abs)
        if (length(show_abs) == 0) {
          stop("No data points remain after applying the 'proportion' filter. Try a smaller value for 'proportion'.")
        }
      }

      if (length(show_abs) == 0) {
        stop("Cannot determine time range for absolute time plot.")
      }

      nT_abs <- length(show_abs)
      time_label_abs <- plot_time_abs[show_abs]
      T.b_abs <- integer(0)
      if (nT_abs > 0) {
        if (is.numeric(time_label_abs) && length(time_label_abs) > 1) {
          T.b_breaks_abs <- pretty(time_label_abs)
          T.b_breaks_abs <- T.b_breaks_abs[T.b_breaks_abs >= min(time_label_abs) & T.b_breaks_abs <= max(time_label_abs)]
          if (length(T.b_breaks_abs) > 0) {
            T.b_abs <- sapply(T.b_breaks_abs, function(br) which.min(abs(time_label_abs - br)))
            T.b_abs <- unique(T.b_abs)
          }
        }
        if (length(T.b_abs) == 0) {
          max_labels <- 10
          step <- max(1, floor(length(time_label_abs) / max_labels))
          T.b_abs <- seq(1, length(time_label_abs), by = step)
        }
      }
      xlab_final <- if (is.null(xlab)) x$index[2] else if (xlab == "") NULL else xlab
      ylab_final <- if (is.null(ylab)) x$Y else if (ylab == "") NULL else ylab
      plot_single_unit_flag <- FALSE
      unit_to_plot_name <- NULL
      plot_single_unit_flag <- length(id.tr_names) == 1
      unit_to_plot_name <- id.tr_names[1]
      if (plot_single_unit_flag) {
        maintext <- paste("Treated and Estimated Counterfactual (", unit_to_plot_name, ")", sep = "")
        unit_col_idx_in_Y.tr <- which(colnames(Y.tr) == unit_to_plot_name)
        if (length(unit_col_idx_in_Y.tr) != 1) stop(paste("Could not find unique column for unit", unit_to_plot_name, "in Y.tr."))
        tr.info_unit <- Y.tr[show_abs, unit_col_idx_in_Y.tr]
        ct.info_unit <- Y.ct[show_abs, unit_col_idx_in_Y.tr] # Subset by show_abs here
        y_data_for_range_calc <- c(tr.info_unit, ct.info_unit) # Already subsetted
        if (raw == "none") {
          if (identical(x$vartype, "parametric") && !is.null(id) && !is.null(x$eff.boot)) {
            if (plot.ci == "95") {
              para.ci <- basic_ci_alpha(
                rowMeans(x$eff.boot[, which(tr %in% subset.tr), ]),
                x$eff.boot[, which(tr %in% subset.tr), ],
                alpha = 0.05
              )
              x$Y.avg <- data.frame(
                period   = x$rawtime,
                lower.tr = Yb[, "Tr_Avg"],
                upper.tr = Yb[, "Tr_Avg"],
                lower.ct = Yb[, "Ct_Avg"] + para.ci[, "upper"],
                upper.ct = Yb[, "Ct_Avg"] + para.ci[, "lower"]
              )
            } else if (plot.ci == "90") {
              para.ci <- basic_ci_alpha(
                rowMeans(x$eff.boot[, which(tr %in% subset.tr), ]),
                x$eff.boot[, which(tr %in% subset.tr), ],
                alpha = 0.1
              )
              x$Y.avg <- data.frame(
                period = x$rawtime,
                lower90.tr = Yb[, "Tr_Avg"],
                upper90.tr = Yb[, "Tr_Avg"],
                lower90.ct = Yb[, "Ct_Avg"] + para.ci[, "upper"],
                upper90.ct = Yb[, "Ct_Avg"] + para.ci[, "lower"]
              )
            } else {
              warning("Invalid plot.ci provided.")
            }
          } else if (identical(x$vartype, "parametric") && raw == "none" && is.null(id)) {
            if (plot.ci == "95") {
              x$Y.avg <- data.frame(
                period   = x$rawtime,
                lower.tr = Yb[, "Tr_Avg"],
                upper.tr = Yb[, "Tr_Avg"],
                lower.ct = Yb[, "Ct_Avg"] - (x$est.att[, "CI.upper"] - x$est.att[, "ATT"]),
                upper.ct = Yb[, "Ct_Avg"] - (x$est.att[, "CI.lower"] - x$est.att[, "ATT"])
              )
            } else if (plot.ci == "90") {
              x$Y.avg <- data.frame(
                period = x$rawtime,
                lower90.tr = Yb[, "Tr_Avg"],
                upper90.tr = Yb[, "Tr_Avg"],
                lower90.ct = Yb[, "Ct_Avg"] - (x$est.att90[, "CI.upper"] - x$est.att90[, "ATT"]),
                upper90.ct = Yb[, "Ct_Avg"] - (x$est.att90[, "CI.lower"] - x$est.att90[, "ATT"])
              )
            } else {
              warning("Invalid plot.ci provided.")
            }
          }
          data_plot_abs <- data.frame(
            time = rep(plot_time_abs[show_abs], 2),
            outcome = c(tr.info_unit, ct.info_unit),
            type = factor(
              rep(c("tr", "ct"), each = nT_abs),
              levels = c("tr", "ct")
            )
          )
          p <- ggplot()
          if (plot.ci %in% c("90", "95") && !is.null(x$Y.avg)) {
            tr_lo_col <- if (plot.ci == "95") "lower.tr" else "lower90.tr"
            tr_hi_col <- if (plot.ci == "95") "upper.tr" else "upper90.tr"
            cf_lo_col <- if (plot.ci == "95") "lower.ct" else "lower90.ct"
            cf_hi_col <- if (plot.ci == "95") "upper.ct" else "upper90.ct"
            ## one row per period of the fit; the labels can differ (years)
            ci_data <- x$Y.avg[show_abs, , drop = FALSE]
            ci_data$period <- plot_time_abs[show_abs]

            if (nrow(ci_data) > 0) {
              p <- p +
                geom_ribbon(na.rm = TRUE,
                  data = ci_data,
                  aes(x = period, ymin = .data[[cf_lo_col]], ymax = .data[[cf_hi_col]], fill = "ct"),
                  alpha = 0.2, inherit.aes = FALSE
                )
            }
          }
          p <- p +
            geom_line(
              data = data_plot_abs,
              aes(
                x = time, y = outcome,
                colour = type,
                linetype = type,
                linewidth = type
              )
            )
          set.limits <- c("tr", "ct")
          set.labels <- c(
            paste0("Treated (", unit_to_plot_name, ")"),
            paste0("Est. Y(0) (", unit_to_plot_name, ")")
          )
          set.colors <- c(color, counterfactual.color)
          set.linetypes <- c("solid", counterfactual.linetype)
          set.linewidth <- c(est.lwidth, est.lwidth)
          set.fill <- c(color, counterfactual.color) # for the ribbon legend
        } else if (raw == "band") {
          Y.co.quantiles <- t(apply(Y.co[show_abs, , drop = FALSE], 1, quantile, prob = c(0.05, 0.95), na.rm = TRUE))
          main_lines_data_abs <- data.frame(
            time = rep(plot_time_abs[show_abs], 2),
            outcome = c(tr.info_unit, ct.info_unit), # Use already subsetted data
            type = factor(c(rep("tr", nT_abs), rep("ct", nT_abs)), levels = c("tr", "ct", "co.band"))
          )
          data.band_abs <- data.frame(time = plot_time_abs[show_abs], co5 = Y.co.quantiles[, 1], co95 = Y.co.quantiles[, 2], type = "co.band") # Add type for legend
          y_data_for_range_calc <- c(y_data_for_range_calc, data.band_abs$co5, data.band_abs$co95)
          p <- ggplot() +
            geom_ribbon(na.rm = TRUE, data = data.band_abs, aes(x = time, ymin = .data$co5, ymax = .data$co95, fill = type), alpha = 0.15, color = if (ci.outline) adjustcolor(counterfactual.color, offset = c(0.3, 0.3, 0.3, 0)) else NA) +
            geom_line(data = main_lines_data_abs, aes(x = time, y = outcome, colour = type, linetype = type, linewidth = type))
          set.limits <- c("tr", "ct", "co.band")
          set.labels <- c(paste0("Treated (", unit_to_plot_name, ")"), paste0("Est. Y(0) (", unit_to_plot_name, ")"), "Controls (5-95% Quantiles)")
          set.colors <- c(color, counterfactual.color, NA)
          set.linetypes <- c("solid", counterfactual.linetype, "blank")
          set.linewidth <- c(est.lwidth, est.lwidth, 0)
          set.fill <- c(NA, NA, counterfactual.color)
        } else if (raw == "all") {
          # Data for Raw Control Lines
          Y.co.subset <- Y.co[show_abs, , drop = FALSE]
          raw_co_data_abs <- NULL
          if (ncol(Y.co.subset) > 0 && nrow(Y.co.subset) > 0) {
            melt_temp_co <- reshape2::melt(Y.co.subset, varnames = c("time_idx_abs", "id_co_idx_abs"), value.name = "outcome")
            if (nrow(melt_temp_co) > 0) {
              raw_co_data_abs <- data.frame(time = as.numeric(melt_temp_co$time_idx_abs), id = as.character(melt_temp_co$id_co_idx_abs), outcome = melt_temp_co$outcome, type = "raw.co")
            }
          }
          # Data for Main Treated Line
          main_tr_line_data_abs <- data.frame(time = plot_time_abs[show_abs], outcome = tr.info_unit, type = "tr", id = "_MAIN_TREATED_LINE_")
          # Data for Main Counterfactual Line
          main_ct_line_data_abs <- data.frame(time = plot_time_abs[show_abs], outcome = ct.info_unit, type = "ct", id = "_MAIN_COUNTERFACTUAL_LINE_")
          y_data_for_range_calc <- c(y_data_for_range_calc, if (!is.null(raw_co_data_abs)) raw_co_data_abs$outcome else NULL)

          p <- ggplot()
          if (!is.null(raw_co_data_abs)) {
            p <- p + geom_line(data = raw_co_data_abs, aes(x = time, y = outcome, group = id, colour = type, linetype = type, linewidth = type), na.rm = TRUE)
          }
          p <- p + geom_line(data = main_tr_line_data_abs, aes(x = time, y = outcome, colour = type, linetype = type, linewidth = type))
          p <- p + geom_line(data = main_ct_line_data_abs, aes(x = time, y = outcome, colour = type, linetype = type, linewidth = type))
          set.limits <- c("tr", "ct", "raw.co")
          set.labels <- c(paste0("Treated (", unit_to_plot_name, ")"), paste0("Est. Y(0) (", unit_to_plot_name, ")"), "Controls")
          set.colors <- c(color, counterfactual.color, counterfactual.raw.controls.color)
          set.linetypes <- c("solid", counterfactual.linetype, "solid")
          lw <- c(est.lwidth, est.lwidth / 2)
          set.linewidth <- c(lw[1], lw[1], lw[2])
        }
      } else { # Multiple treated units, all with the same T0
        maintext <- "Treated vs Estimated Counterfactuals"
        Yb_show_abs <- Yb[show_abs, , drop = FALSE]
        y_data_for_range_calc <- c(Yb_show_abs[, 1], Yb_show_abs[, 2])
        if (raw == "none") {
          if (identical(x$vartype, "parametric") && !is.null(id) && !is.null(x$eff.boot)) {
            subset.eff.boot <- sapply(seq_len(dim(x$eff.boot)[3]), function(j) {
              rowMeans(x$eff.boot[, which(tr %in% subset.tr), j], na.rm = TRUE)
            })
            if (!is.null(x$lone.cells)) {
              subset.eff.boot[rowSums(x$lone.cells[, subset.tr, drop = FALSE]) > 0, ] <- NA_real_
            }
            if (plot.ci == "95") {
              para.ci <- basic_ci_alpha(
                rowMeans(subset.eff.boot),
                subset.eff.boot,
                alpha = 0.05
              )
              x$Y.avg <- data.frame(
                period   = x$rawtime,
                lower.tr = Yb[, "Tr_Avg"],
                upper.tr = Yb[, "Tr_Avg"],
                lower.ct = Yb[, "Ct_Avg"] + para.ci[, "upper"],
                upper.ct = Yb[, "Ct_Avg"] + para.ci[, "lower"]
              )
            } else if (plot.ci == "90") {
              para.ci <- basic_ci_alpha(
                rowMeans(subset.eff.boot),
                subset.eff.boot,
                alpha = 0.1
              )
              x$Y.avg <- data.frame(
                period = x$rawtime,
                lower90.tr = Yb[, "Tr_Avg"],
                upper90.tr = Yb[, "Tr_Avg"],
                lower90.ct = Yb[, "Ct_Avg"] + para.ci[, "upper"],
                upper90.ct = Yb[, "Ct_Avg"] + para.ci[, "lower"]
              )
            } else {
              warning("Invalid plot.ci provided.")
            }
          } else if (identical(x$vartype, "parametric") && raw == "none" && is.null(id)) {
            if (plot.ci == "95") {
              x$Y.avg <- data.frame(
                period   = x$rawtime,
                lower.tr = Yb[, "Tr_Avg"],
                upper.tr = Yb[, "Tr_Avg"],
                lower.ct = Yb[, "Ct_Avg"] - (x$est.att[, "CI.upper"] - x$est.att[, "ATT"]),
                upper.ct = Yb[, "Ct_Avg"] - (x$est.att[, "CI.lower"] - x$est.att[, "ATT"])
              )
            } else if (plot.ci == "90") {
              x$Y.avg <- data.frame(
                period = x$rawtime,
                lower90.tr = Yb[, "Tr_Avg"],
                upper90.tr = Yb[, "Tr_Avg"],
                lower90.ct = Yb[, "Ct_Avg"] - (x$est.att90[, "CI.upper"] - x$est.att90[, "ATT"]),
                upper90.ct = Yb[, "Ct_Avg"] - (x$est.att90[, "CI.lower"] - x$est.att90[, "ATT"])
              )
            } else {
              warning("Invalid plot.ci provided.")
            }
          }
          data_plot_abs <- data.frame(time = rep(plot_time_abs[show_abs], 2), outcome = c(Yb_show_abs[, 1], Yb_show_abs[, 2]), type = factor(c(rep("tr", nT_abs), rep("co", nT_abs)), levels = c("tr", "co")))
          p <- ggplot() # Start with empty ggplot for CI
          if (plot.ci %in% c("90", "95") && !is.null(x$Y.avg)) {
            tr_lo_col <- if (plot.ci == "95") "lower.tr" else "lower90.tr"
            tr_hi_col <- if (plot.ci == "95") "upper.tr" else "upper90.tr"
            cf_lo_col <- if (plot.ci == "95") "lower.ct" else "lower90.ct"
            cf_hi_col <- if (plot.ci == "95") "upper.ct" else "upper90.ct"
            required_cols_ci <- c("period", tr_lo_col, tr_hi_col, cf_lo_col, cf_hi_col)
            if (all(required_cols_ci %in% names(x$Y.avg))) {
              ci_data_abs <- x$Y.avg
              ci_data_filtered_abs <- NULL
              # Filter CI data based on the points being shown
              ci_data_filtered_abs <- ci_data_abs[show_abs, ]
              if (!is.null(ci_data_filtered_abs) && nrow(ci_data_filtered_abs) > 0) {
                p <- p + geom_ribbon(na.rm = TRUE, data = ci_data_filtered_abs, aes(x = plot_time_abs[show_abs], ymin = .data[[tr_lo_col]], ymax = .data[[tr_hi_col]], fill = "tr"), alpha = 0.2, color = if (ci.outline) adjustcolor(color, offset = c(0.3, 0.3, 0.3, 0)) else NA, inherit.aes = FALSE) +
                  geom_ribbon(na.rm = TRUE, data = ci_data_filtered_abs, aes(x = plot_time_abs[show_abs], ymin = .data[[cf_lo_col]], ymax = .data[[cf_hi_col]], fill = "co"), alpha = 0.2, color = if (ci.outline) adjustcolor(counterfactual.color, offset = c(0.3, 0.3, 0.3, 0)) else NA, inherit.aes = FALSE)
                y_data_for_range_calc <- c(y_data_for_range_calc, ci_data_filtered_abs[[tr_lo_col]], ci_data_filtered_abs[[tr_hi_col]], ci_data_filtered_abs[[cf_lo_col]], ci_data_filtered_abs[[cf_hi_col]])
              } else {
                warning("No CI data for treated/counterfactual averages.")
              }
            } else {
              warning("CI columns not found for treated/counterfactual averages.")
            }
          }
          p <- p + geom_line(data = data_plot_abs, aes(x = time, y = outcome, colour = type, linetype = type, linewidth = type))
          set.limits <- c("tr", "co")
          set.labels <- c("Treated Average", "Estimated Y(0) Average")
          set.colors <- c(color, counterfactual.color)
          set.linetypes <- c("solid", counterfactual.linetype)
          set.linewidth <- c(est.lwidth, est.lwidth)
          set.fill <- c(color, counterfactual.color) # fill for CI ribbons
        } else if (raw == "band") {
          Y.tr.quantiles <- t(apply(Y.tr[show_abs, , drop = FALSE], 1, quantile, prob = c(0.05, 0.95), na.rm = TRUE))
          Y.co.quantiles <- t(apply(Y.co[show_abs, , drop = FALSE], 1, quantile, prob = c(0.05, 0.95), na.rm = TRUE))
          main_lines_data_abs <- data.frame(time = rep(plot_time_abs[show_abs], 2), outcome = c(Yb_show_abs[, 1], Yb_show_abs[, 2]), type = factor(c(rep("tr", nT_abs), rep("co", nT_abs)), levels = c("tr", "co", "tr_band", "co_band")))
          data.band_tr_abs <- data.frame(time = plot_time_abs[show_abs], tr5 = Y.tr.quantiles[, 1], tr95 = Y.tr.quantiles[, 2], type = "tr_band")
          data.band_co_abs <- data.frame(time = plot_time_abs[show_abs], co5 = Y.co.quantiles[, 1], co95 = Y.co.quantiles[, 2], type = "co_band")
          y_data_for_range_calc <- c(y_data_for_range_calc, data.band_tr_abs$tr5, data.band_tr_abs$tr95, data.band_co_abs$co5, data.band_co_abs$co95)
          p <- ggplot() +
            geom_ribbon(na.rm = TRUE, data = data.band_tr_abs, aes(x = time, ymin = .data$tr5, ymax = .data$tr95, fill = type), alpha = 0.15, color = if (ci.outline) adjustcolor(color, offset = c(0.3, 0.3, 0.3, 0)) else NA) +
            geom_ribbon(na.rm = TRUE, data = data.band_co_abs, aes(x = time, ymin = .data$co5, ymax = .data$co95, fill = type), alpha = 0.15, color = if (ci.outline) adjustcolor(counterfactual.color, offset = c(0.3, 0.3, 0.3, 0)) else NA) +
            geom_line(data = main_lines_data_abs, aes(x = time, y = outcome, colour = type, linetype = type, linewidth = type))
          set.limits <- c("tr", "co", "tr_band", "co_band")
          set.labels <- c("Treated Average", "Estimated Y(0) Average", "Treated (5-95% Quantiles)", "Controls (5-95% Quantiles)")
          set.colors <- c(color, counterfactual.color, NA, NA)
          set.linetypes <- c("solid", counterfactual.linetype, "blank", "blank")
          set.linewidth <- c(est.lwidth, est.lwidth, 0, 0)
          set.fill <- c(NA, NA, color, counterfactual.color)
        } else if (raw == "all") {
          Y.tr.subset <- Y.tr[show_abs, , drop = FALSE]
          Y.co.subset <- Y.co[show_abs, , drop = FALSE]
          raw_tr_data_abs <- NULL
          if (ncol(Y.tr.subset) > 0 && nrow(Y.tr.subset) > 0) {
            melt_temp_tr <- reshape2::melt(Y.tr.subset, varnames = c("t", "id"), value.name = "o")
            if (nrow(melt_temp_tr) > 0) raw_tr_data_abs <- data.frame(time = as.numeric(melt_temp_tr$t), id = as.character(melt_temp_tr$id), outcome = melt_temp_tr$o, type = "raw.tr")
          }
          raw_co_data_abs <- NULL
          if (ncol(Y.co.subset) > 0 && nrow(Y.co.subset) > 0) {
            melt_temp_co <- reshape2::melt(Y.co.subset, varnames = c("t", "id"), value.name = "o")
            if (nrow(melt_temp_co) > 0) raw_co_data_abs <- data.frame(time = as.numeric(melt_temp_co$t), id = as.character(melt_temp_co$id), outcome = melt_temp_co$o, type = "raw.co")
          }
          avg_tr_data_abs <- data.frame(time = plot_time_abs[show_abs], outcome = Yb_show_abs[, 1], type = "tr", id = "tr_avg_line")
          avg_co_data_abs <- data.frame(time = plot_time_abs[show_abs], outcome = Yb_show_abs[, 2], type = "co", id = "co_avg_line")
          y_data_for_range_calc <- c(y_data_for_range_calc, if (!is.null(raw_tr_data_abs)) raw_tr_data_abs$outcome else NULL, if (!is.null(raw_co_data_abs)) raw_co_data_abs$outcome else NULL)
          p <- ggplot()
          if (!is.null(raw_tr_data_abs)) {
            p <- p + geom_line(data = raw_tr_data_abs, aes(x = time, y = outcome, group = id, colour = type, linetype = type, linewidth = type), na.rm = TRUE)
          }
          if (!is.null(raw_co_data_abs)) {
            p <- p + geom_line(data = raw_co_data_abs, aes(x = time, y = outcome, group = id, colour = type, linetype = type, linewidth = type), na.rm = TRUE)
          }
          p <- p + geom_line(data = avg_tr_data_abs, aes(x = time, y = outcome, colour = type, linetype = type, linewidth = type))
          p <- p + geom_line(data = avg_co_data_abs, aes(x = time, y = outcome, colour = type, linetype = type, linewidth = type))
          set.limits <- c("tr", "co", "raw.tr", "raw.co")
          set.labels <- c("Treated Average", "Estimated Y(0) Average", "Treated Raw Data", "Controls Raw Data")
          set.colors <- c(color, counterfactual.color, counterfactual.raw.treated.color, counterfactual.raw.controls.color)
          set.linetypes <- c("solid", counterfactual.linetype, "solid", "solid")
          lw <- c(est.lwidth, est.lwidth / 2)
          set.linewidth <- c(lw[1], lw[1], lw[2], lw[2])
        }
      }
      p <- p + xlab(xlab_final) + ylab(ylab_final) + theme(legend.position = legend.pos, axis.text.x = element_text(angle = angle, hjust = x.h, vjust = x.v), axis.text = element_text(size = cex.axis), axis.title = element_text(size = cex.lab), plot.title = element_text(size = cex.main, hjust = if (use_modern_recipe) 0 else 0.5, face = if (use_modern_recipe) "plain" else "bold", margin = margin(10, 0, 10, 0)))
      if (theme.bw == TRUE) {
        p <- p + if (use_modern_recipe) .modern_theme(11) else ggplot2::theme_bw()
      }
      p <- p + theme(
        legend.position = legend.pos,
        axis.text.x = element_text(angle = angle, hjust = x.h, vjust = x.v),
        axis.text = element_text(size = cex.axis), # This sets axis text generally
        axis.title = element_text(size = cex.lab),
        plot.title = element_text(size = cex.main, hjust = if (use_modern_recipe) 0 else 0.5, face = if (use_modern_recipe) "plain" else "bold", margin = margin(10, 0, 10, 0))
      )
      if (!is.na(vline_pos_abs)) {
        p <- p + geom_vline(xintercept = vline_pos_abs, colour = lcolor[2], linewidth = lwidth[2], linetype = ltype[2])
        if (shade.post == TRUE) {
          p <- p + annotate("rect", xmin = vline_pos_abs, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "grey80", alpha = .3)
        }
      }
      p <- p + scale_colour_manual(name = NULL, limits = set.limits, values = set.colors, labels = set.labels, na.value = NA, drop = FALSE) +
        scale_linetype_manual(name = NULL, limits = set.limits, values = set.linetypes, labels = set.labels, na.value = "blank", drop = FALSE) +
        scale_linewidth_manual(name = NULL, limits = set.limits, values = set.linewidth, labels = set.labels, na.value = 0, drop = FALSE)
      guide_obj_abs <- guide_legend(title = NULL, ncol = if (length(set.limits) > 2) ceiling(length(set.limits) / 2) else length(set.limits))
      if (exists("set.fill") && !is.null(set.fill) && any(!is.na(set.fill))) { # Check if set.fill has actual values
        p <- p + scale_fill_manual(name = NULL, limits = set.limits, values = set.fill, labels = set.labels, na.value = NA, drop = FALSE)
        p <- p + guides(colour = guide_obj_abs, linetype = guide_obj_abs, linewidth = guide_obj_abs, fill = guide_obj_abs)
      } else {
        p <- p + guides(colour = guide_obj_abs, linetype = guide_obj_abs, linewidth = guide_obj_abs)
      }
      if (length(T.b_abs) > 0) {
        if (!is.numeric(time_label_abs)) {
          p <- p + scale_x_continuous(breaks = plot_time_abs[show_abs][T.b_abs], labels = time_label_abs[T.b_abs])
        } else {
          p <- p + scale_x_continuous(labels = scaleFUN, breaks = plot_time_abs[show_abs][T.b_abs])
        }
      } else {
        p <- p + scale_x_continuous()
      }
      final_main_text <- if (is.null(main)) maintext else if (main == "") NULL else main
      if (!is.null(final_main_text)) p <- p + ggtitle(final_main_text)
      if (show.count == TRUE) {
        counts_values_abs <- NULL
        current_times_abs <- plot_time_abs[show_abs]
        if (plot_single_unit_flag) {
          unit_col_idx_for_count <- which(colnames(Y.tr) == unit_to_plot_name)
          counts_values_abs <- ifelse(!is.na(Y.tr[show_abs, unit_col_idx_for_count, drop = FALSE]), 1, 0)
        } else {
          counts_values_abs <- apply(Y.tr[show_abs, , drop = FALSE], 1, function(row) sum(!is.na(row)))
        }
        counts_for_plot_df_abs <- data.frame(time = current_times_abs, count = counts_values_abs)
        counts_for_plot_df_abs <- counts_for_plot_df_abs[counts_for_plot_df_abs$count > 0 & !is.na(counts_for_plot_df_abs$count), ]
        if (nrow(counts_for_plot_df_abs) > 0) {
          max_count_val_abs <- max(counts_for_plot_df_abs$count, na.rm = TRUE)
          if (max_count_val_abs > 0 && !is.na(max_count_val_abs)) {
            current_plot_yrange <- NULL
            if (!is.null(ylim)) {
              current_plot_yrange <- ylim
            } else {
              if (length(y_data_for_range_calc) == 0 || all(is.na(y_data_for_range_calc))) {
                gb <- ggplot_build(p)
                current_plot_yrange <- gb$layout$panel_scales_y[[1]]$range$range
              } else {
                current_plot_yrange <- range(y_data_for_range_calc, na.rm = TRUE)
              }
            }
            count_bar_space_prop <- if (publication_recipe) 0.32 else 0.20
            count_bar_space_height_abs <- (current_plot_yrange[2] - current_plot_yrange[1]) * count_bar_space_prop
            actual_rect_length_abs <- count_bar_space_height_abs * 0.8
            rect_min_val_abs <- if (!is.null(ylim)) ylim[1] else current_plot_yrange[1] - count_bar_space_height_abs
            counts_for_plot_df_abs$ymin <- rect_min_val_abs
            counts_for_plot_df_abs$ymax <- rect_min_val_abs + (counts_for_plot_df_abs$count / max_count_val_abs) * actual_rect_length_abs
            time_step_for_bars_abs <- if (length(unique(counts_for_plot_df_abs$time)) > 1) min(diff(sort(unique(counts_for_plot_df_abs$time))), na.rm = TRUE) else 1
            if (!is.finite(time_step_for_bars_abs) || time_step_for_bars_abs <= 0) time_step_for_bars_abs <- 1
            bar_width_half_abs <- time_step_for_bars_abs * 0.20
            counts_for_plot_df_abs$xmin <- counts_for_plot_df_abs$time - bar_width_half_abs
            counts_for_plot_df_abs$xmax <- counts_for_plot_df_abs$time + bar_width_half_abs
            max_count_time_pos_abs <- counts_for_plot_df_abs$time[which.max(counts_for_plot_df_abs$count)[1]]
            text_y_pos_abs <- rect_min_val_abs + actual_rect_length_abs + (count_bar_space_height_abs - actual_rect_length_abs) * 0.5
            p <- p + geom_rect(data = counts_for_plot_df_abs, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = count.color, color = count.outline.color, inherit.aes = FALSE, alpha = count.alpha, linewidth = 0.2) + annotate("text", x = max_count_time_pos_abs, y = text_y_pos_abs, label = max_count_val_abs, size = cex.text * 0.8, hjust = 0.5, vjust = 0.5)
          }
        }
      }
      coord_args_abs <- list(clip = "on", expand = TRUE)
      if (!is.null(ylim)) {
        coord_args_abs$ylim <- ylim
      } else if (show.count == TRUE && exists("rect_min_val_abs") && exists("counts_for_plot_df_abs") && nrow(counts_for_plot_df_abs) > 0 && exists("current_plot_yrange") && !is.null(current_plot_yrange)) {
        final_yrange_min <- min(current_plot_yrange[1], rect_min_val_abs, na.rm = TRUE)
        final_yrange_max <- current_plot_yrange[2]
        coord_args_abs$ylim <- c(final_yrange_min, final_yrange_max)
      }
      # Use the padded plot_xlim for the final axis range
      if (!is.null(plot_xlim)) {
        coord_args_abs$xlim <- plot_xlim
      }
      p <- p + do.call(coord_cartesian, coord_args_abs)
      p <- p + theme(legend.position = legend.pos)
    } else { # Case 2: Staggered Adoption (Different T0) -> Relative Time Plot
      xx <- ct.adjust(Y.tr, Y.ct, T0, D_mat, tr_idx_logical)
      event_time_full_series <- xx$timeline
      if (length(event_time_full_series) == 0 || all(is.na(event_time_full_series))) {
        stop("Relative timeline calculation resulted in zero length or all NA.")
      }

      maintext <- "Treated vs Estimated Counterfactuals"
      xlab_final <- if (is.null(xlab)) "Time Since the Treatment's Onset" else if (xlab == "") NULL else xlab
      ylab_final <- if (is.null(ylab)) x$Y else if (ylab == "") NULL else ylab

      # Determine indices of event_time_full_series to show, based on provided_xlim (un-padded)
      indices_to_show <- 1:length(event_time_full_series)
      if (!is.null(provided_xlim)) {
        xlim_to_check <- provided_xlim
        if (exists("start0", inherits = FALSE) && isTRUE(start0)) {
          xlim_to_check <- provided_xlim + 1
        }
        show_check <- which(event_time_full_series >= xlim_to_check[1] & event_time_full_series <= xlim_to_check[2])
        if (length(show_check) == 0) {
          warning("User xlim for relative time contains no points.")
        } else {
          indices_to_show <- show_check
        }
      }

      counts_for_filtering_rel <- rowSums(!is.na(xx$Y.tr.aug), na.rm = TRUE)
      max_count_for_filtering_rel <- max(counts_for_filtering_rel, na.rm = TRUE)
      if (is.finite(max_count_for_filtering_rel) && max_count_for_filtering_rel > 0) {
        indices_from_proportion_rel <- which(counts_for_filtering_rel >= proportion * max_count_for_filtering_rel)
        indices_to_show <- intersect(indices_to_show, indices_from_proportion_rel)
        if (length(indices_to_show) == 0) {
          stop("No data points remain after applying the 'proportion' filter. Try a smaller value for 'proportion'.")
        }
      }

      event_times_for_data_subset <- event_time_full_series[indices_to_show]
      Yb_data_subset <- xx$Yb[indices_to_show, , drop = FALSE]
      Ytr_aug_data_subset <- xx$Y.tr.aug[indices_to_show, , drop = FALSE]

      time_for_plot_axis <- event_times_for_data_subset
      vline_pos_for_plot_axis <- 0.5
      apply_start0_shift <- exists("start0", inherits = TRUE) && isTRUE(start0)

      if (apply_start0_shift) {
        time_for_plot_axis <- time_for_plot_axis - 1
        vline_pos_for_plot_axis <- -0.5
      }

      nT_on_axis <- length(time_for_plot_axis)
      T_b_axis_ticks_indices <- integer(0)
      if (nT_on_axis > 0) {
        if (is.numeric(time_for_plot_axis) && length(time_for_plot_axis) > 1) {
          pretty_breaks_axis <- pretty(time_for_plot_axis)
          pretty_breaks_axis <- pretty_breaks_axis[pretty_breaks_axis >= min(time_for_plot_axis, na.rm = TRUE) & pretty_breaks_axis <= max(time_for_plot_axis, na.rm = TRUE)]
          if (length(pretty_breaks_axis) > 0) {
            T_b_axis_ticks_indices <- sapply(pretty_breaks_axis, function(br) which.min(abs(time_for_plot_axis - br)))
            T_b_axis_ticks_indices <- unique(T_b_axis_ticks_indices)
          }
        }
        if (length(T_b_axis_ticks_indices) == 0) {
          max_labels <- 10
          step <- max(1, floor(length(time_for_plot_axis) / max_labels))
          T_b_axis_ticks_indices <- seq(1, length(time_for_plot_axis), by = step)
        }
      }

      y_data_for_range_calc <- c(Yb_data_subset[, 1], Yb_data_subset[, 2])

      if (raw == "none") {
        if (identical(x$vartype, "parametric") && !is.null(id) && !is.null(x$eff.boot)) {
          subset.eff.boot <- sapply(seq_len(dim(x$eff.boot)[3]), function(j) {
            rowMeans(align_time_series(
              x$eff.boot[, which(tr %in% subset.tr), j],
              T0,
              D_mat, tr_idx_logical
            )$Y_aug, na.rm = TRUE)
          })
          if (!is.null(x$lone.cells)) {
            lone.aug <- align_time_series(
              x$lone.cells[, subset.tr, drop = FALSE] + 0, T0, D_mat, tr_idx_logical
            )$Y_aug
            subset.eff.boot[rowSums(lone.aug, na.rm = TRUE) > 0, ] <- NA_real_
          }
          if (plot.ci == "95") {
            para.ci <- basic_ci_alpha(
              rowMeans(subset.eff.boot),
              subset.eff.boot,
              alpha = 0.05
            )
            x$Y.avg <- data.frame(
              period   = xx$timeline,
              lower.tr = xx$Yb[, "Y.tr.bar"],
              upper.tr = xx$Yb[, "Y.tr.bar"],
              lower.ct = xx$Yb[, "Y.ct.bar"] + para.ci[, "upper"],
              upper.ct = xx$Yb[, "Y.ct.bar"] + para.ci[, "lower"]
            )
          } else if (plot.ci == "90") {
            para.ci <- basic_ci_alpha(
              rowMeans(subset.eff.boot),
              subset.eff.boot,
              alpha = 0.1
            )
            x$Y.avg <- data.frame(
              period = xx$timeline,
              lower90.tr = xx$Yb[, "Y.tr.bar"],
              upper90.tr = xx$Yb[, "Y.tr.bar"],
              lower90.ct = xx$Yb[, "Y.ct.bar"] + para.ci[, "upper"],
              upper90.ct = xx$Yb[, "Y.ct.bar"] + para.ci[, "lower"]
            )
          } else {
            warning("Invalid plot.ci provided.")
          }
        } else if (identical(x$vartype, "parametric") && raw == "none" && is.null(id)) {
          if (!is.null(x$periods.all)) {
            ## one row per event time, NA at those without an estimate
            for (tab in c("est.att", "est.att90")) {
              x[[tab]] <- x[[tab]][match(xx$timeline, rownames(x[[tab]])), , drop = FALSE]
            }
          }
          if (plot.ci == "95") {
            x$Y.avg <- data.frame(
              period   = xx$timeline,
              lower.tr = xx$Yb[, "Y.tr.bar"],
              upper.tr = xx$Yb[, "Y.tr.bar"],
              lower.ct = xx$Yb[, "Y.ct.bar"] - (x$est.att[, "CI.upper"] - x$est.att[, "ATT"]),
              upper.ct = xx$Yb[, "Y.ct.bar"] - (x$est.att[, "CI.lower"] - x$est.att[, "ATT"])
            )
          } else if (plot.ci == "90") {
            x$Y.avg <- data.frame(
              period = xx$timeline,
              lower90.tr = xx$Yb[, "Y.tr.bar"],
              upper90.tr = xx$Yb[, "Y.tr.bar"],
              lower90.ct = xx$Yb[, "Y.ct.bar"] - (x$est.att90[, "CI.upper"] - x$est.att90[, "ATT"]),
              upper90.ct = xx$Yb[, "Y.ct.bar"] - (x$est.att90[, "CI.lower"] - x$est.att90[, "ATT"])
            )
          } else {
            warning("Invalid plot.ci provided.")
          }
        }
        data_plot_main <- data.frame(
          time = rep(time_for_plot_axis, 2),
          outcome = c(Yb_data_subset[, 1], Yb_data_subset[, 2]),
          type = factor(c(rep("tr", nT_on_axis), rep("co", nT_on_axis)), levels = c("tr", "co"))
        )
        p <- ggplot()
        if (plot.ci %in% c("90", "95") && !is.null(x$Y.avg)) {
          tr_lo_col <- if (plot.ci == "95") "lower.tr" else "lower90.tr"
          tr_hi_col <- if (plot.ci == "95") "upper.tr" else "upper90.tr"
          cf_lo_col <- if (plot.ci == "95") "lower.ct" else "lower90.ct"
          cf_hi_col <- if (plot.ci == "95") "upper.ct" else "upper90.ct"
          required_cols_ci <- c("period", tr_lo_col, tr_hi_col, cf_lo_col, cf_hi_col)

          if (all(required_cols_ci %in% names(x$Y.avg))) {
            ci_data_for_plot <- x$Y.avg
            ci_data_for_plot$time_axis_period <- ci_data_for_plot$period
            if (apply_start0_shift) {
              ci_data_for_plot$time_axis_period <- ci_data_for_plot$time_axis_period - 1
            }
            ci_data_filtered <- ci_data_for_plot[ci_data_for_plot$period %in% event_times_for_data_subset, ]

            if (!is.null(ci_data_filtered) && nrow(ci_data_filtered) > 0) {
              p <- p + geom_ribbon(na.rm = TRUE, data = ci_data_filtered, aes(x = .data$time_axis_period, ymin = .data[[tr_lo_col]], ymax = .data[[tr_hi_col]], fill = "tr"), alpha = 0.2, color = if (ci.outline) adjustcolor(color, offset = c(0.3, 0.3, 0.3, 0)) else NA, inherit.aes = FALSE) +
                geom_ribbon(na.rm = TRUE, data = ci_data_filtered, aes(x = .data$time_axis_period, ymin = .data[[cf_lo_col]], ymax = .data[[cf_hi_col]], fill = "co"), alpha = 0.2, color = if (ci.outline) adjustcolor(counterfactual.color, offset = c(0.3, 0.3, 0.3, 0)) else NA, inherit.aes = FALSE)
              y_data_for_range_calc <- c(y_data_for_range_calc, ci_data_filtered[[tr_lo_col]], ci_data_filtered[[tr_hi_col]], ci_data_filtered[[cf_lo_col]], ci_data_filtered[[cf_hi_col]])
            } else {
              warning("No CI data for treated/counterfactual averages.")
            }
          } else {
            warning("CI columns not found for treated/counterfactual averages.")
          }
        }
        p <- p + geom_line(data = data_plot_main, aes(x = time, y = outcome, colour = type, linetype = type, linewidth = type))
        set.limits <- c("tr", "co")
        set.labels <- c("Treated Average", "Estimated Y(0) Average")
        set.colors <- c(color, counterfactual.color)
        set.linetypes <- c("solid", counterfactual.linetype)
        set.linewidth <- c(est.lwidth, est.lwidth)
        set.fill <- c(color, counterfactual.color)
      } else if (raw == "band") {
        Ytr_aug_quantiles <- t(apply(Ytr_aug_data_subset, 1, quantile, prob = c(0.05, 0.95), na.rm = TRUE))
        main_lines_data_plot <- data.frame(
          time = rep(time_for_plot_axis, 2),
          outcome = c(Yb_data_subset[, 1], Yb_data_subset[, 2]),
          type = factor(c(rep("tr", nT_on_axis), rep("co", nT_on_axis)), levels = c("tr", "co", "tr_band"))
        )
        data_band_plot <- data.frame(
          time = time_for_plot_axis,
          tr5 = Ytr_aug_quantiles[, 1], tr95 = Ytr_aug_quantiles[, 2], type = "tr_band"
        )
        y_data_for_range_calc <- c(y_data_for_range_calc, data_band_plot$tr5, data_band_plot$tr95)
        p <- ggplot() +
          geom_ribbon(na.rm = TRUE, data = data_band_plot, aes(x = time, ymin = .data$tr5, ymax = .data$tr95, fill = type), alpha = 0.15, color = if (ci.outline) adjustcolor(color, offset = c(0.3, 0.3, 0.3, 0)) else NA) +
          geom_line(data = main_lines_data_plot, aes(x = time, y = outcome, colour = type, linetype = type, linewidth = type))
        set.limits <- c("tr", "co", "tr_band")
        set.labels <- c("Treated Average", "Estimated Y(0) Average", "Treated (5-95% Quantiles)")
        set.colors <- c(color, counterfactual.color, NA)
        set.linetypes <- c("solid", counterfactual.linetype, "blank")
        set.linewidth <- c(est.lwidth, est.lwidth, 0)
        set.fill <- c(NA, NA, color)
      } else if (raw == "all") {
        raw_tr_data_plot <- NULL
        if (ncol(Ytr_aug_data_subset) > 0 && nrow(Ytr_aug_data_subset) > 0) {
          melt_temp_tr <- reshape2::melt(Ytr_aug_data_subset, varnames = c("event_t_char", "id"), value.name = "o")
          if (nrow(melt_temp_tr) > 0) {
            plot_time_for_melted_data <- as.numeric(as.character(melt_temp_tr$event_t_char))
            if (apply_start0_shift) {
              plot_time_for_melted_data <- plot_time_for_melted_data - 1
            }
            raw_tr_data_plot <- data.frame(
              time = plot_time_for_melted_data,
              id = as.character(melt_temp_tr$id),
              outcome = melt_temp_tr$o,
              type = "raw.tr"
            )
          }
        }
        avg_tr_data_plot <- data.frame(time = time_for_plot_axis, outcome = Yb_data_subset[, 1], type = "tr", id = "tr_avg_line")
        avg_co_data_plot <- data.frame(time = time_for_plot_axis, outcome = Yb_data_subset[, 2], type = "co", id = "co_avg_line")
        y_data_for_range_calc <- c(y_data_for_range_calc, if (!is.null(raw_tr_data_plot)) raw_tr_data_plot$outcome else NULL)
        p <- ggplot()
        if (!is.null(raw_tr_data_plot)) {
          p <- p + geom_line(data = raw_tr_data_plot, aes(x = time, y = outcome, group = id, colour = type, linetype = type, linewidth = type), na.rm = TRUE)
        }
        p <- p + geom_line(data = avg_tr_data_plot, aes(x = time, y = outcome, colour = type, linetype = type, linewidth = type))
        p <- p + geom_line(data = avg_co_data_plot, aes(x = time, y = outcome, colour = type, linetype = type, linewidth = type))
        set.limits <- c("tr", "co", "raw.tr")
        set.labels <- c("Treated Average", "Estimated Y(0) Average", "Treated Raw Data")
        set.colors <- c(color, counterfactual.color, counterfactual.raw.treated.color)
        set.linetypes <- c("solid", counterfactual.linetype, "solid")
        lw <- c(est.lwidth, est.lwidth / 2)
        set.linewidth <- c(lw[1], lw[1], lw[2])
      }

      p <- p + xlab(xlab_final) + ylab(ylab_final) +
        geom_vline(xintercept = vline_pos_for_plot_axis, colour = lcolor[2], linewidth = lwidth[2], linetype = ltype[2]) +
        theme(
          legend.position = legend.pos,
          axis.text.x = element_text(angle = angle, hjust = x.h, vjust = x.v),
          axis.text = element_text(size = cex.axis),
          axis.title = element_text(size = cex.lab),
          plot.title = element_text(size = cex.main, hjust = if (use_modern_recipe) 0 else 0.5, face = if (use_modern_recipe) "plain" else "bold", margin = margin(10, 0, 10, 0))
        )
      if (theme.bw == TRUE) {
        p <- p + if (use_modern_recipe) .modern_theme(11) else ggplot2::theme_bw()
      }
      p <- p + theme(
        legend.position = legend.pos,
        axis.text.x = element_text(angle = angle, hjust = x.h, vjust = x.v),
        axis.text = element_text(size = cex.axis),
        axis.title = element_text(size = cex.lab),
        plot.title = element_text(size = cex.main, hjust = if (use_modern_recipe) 0 else 0.5, face = if (use_modern_recipe) "plain" else "bold", margin = margin(10, 0, 10, 0))
      )
      if (shade.post == TRUE) {
        p <- p + annotate("rect", xmin = vline_pos_for_plot_axis, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "grey80", alpha = .3)
      }
      p <- p + scale_colour_manual(name = NULL, limits = set.limits, values = set.colors, labels = set.labels, na.value = NA, drop = FALSE) +
        scale_linetype_manual(name = NULL, limits = set.limits, values = set.linetypes, labels = set.labels, na.value = "blank", drop = FALSE) +
        scale_linewidth_manual(name = NULL, limits = set.limits, values = set.linewidth, labels = set.labels, na.value = 0, drop = FALSE)

      guide_obj_staggered <- guide_legend(title = NULL, ncol = if (length(set.limits) > 2) ceiling(length(set.limits) / 2) else length(set.limits))
      if (exists("set.fill") && !is.null(set.fill) && any(!is.na(set.fill))) {
        p <- p + scale_fill_manual(name = NULL, limits = set.limits, values = set.fill, labels = set.labels, na.value = NA, drop = FALSE)
        p <- p + guides(colour = guide_obj_staggered, linetype = guide_obj_staggered, linewidth = guide_obj_staggered, fill = guide_obj_staggered)
      } else {
        p <- p + guides(colour = guide_obj_staggered, linetype = guide_obj_staggered, linewidth = guide_obj_staggered)
      }

      if (length(T_b_axis_ticks_indices) > 0 && nT_on_axis > 0) {
        p <- p + scale_x_continuous(labels = scaleFUN, breaks = time_for_plot_axis[T_b_axis_ticks_indices])
      } else {
        p <- p + scale_x_continuous(labels = scaleFUN)
      }

      final_main_text <- if (is.null(main)) maintext else if (main == "") NULL else main
      if (!is.null(final_main_text)) p <- p + ggtitle(final_main_text)

      if (show.count == TRUE) {
        time_for_count_bars <- time_for_plot_axis
        counts_values <- NULL
        if (nrow(Ytr_aug_data_subset) > 0 && ncol(Ytr_aug_data_subset) > 0) {
          counts_values <- rowSums(!is.na(Ytr_aug_data_subset), na.rm = TRUE)
        } else {
          counts_values <- rep(0, length(time_for_count_bars))
        }

        counts_for_plot_df <- data.frame(time = time_for_count_bars, count = counts_values)
        counts_for_plot_df <- counts_for_plot_df[counts_for_plot_df$count > 0 & !is.na(counts_for_plot_df$count), ]

        if (nrow(counts_for_plot_df) > 0) {
          max_count_val <- max(counts_for_plot_df$count, na.rm = TRUE)
          if (max_count_val > 0 && !is.na(max_count_val)) {
            current_plot_yrange <- NULL
            if (!is.null(ylim)) {
              current_plot_yrange <- ylim
            } else {
              if (length(y_data_for_range_calc) == 0 || all(is.na(y_data_for_range_calc))) {
                gb <- ggplot_build(p)
                current_plot_yrange <- gb$layout$panel_scales_y[[1]]$range$range
              } else {
                current_plot_yrange <- range(y_data_for_range_calc, na.rm = TRUE)
              }
            }
            count_bar_space_prop <- if (publication_recipe) 0.32 else 0.20
            count_bar_space_height <- (current_plot_yrange[2] - current_plot_yrange[1]) * count_bar_space_prop
            actual_rect_length <- count_bar_space_height * if (publication_recipe) 0.5 else 0.8
            rect_min_val <- if (!is.null(ylim)) ylim[1] else current_plot_yrange[1] - count_bar_space_height

            counts_for_plot_df$ymin <- rect_min_val
            counts_for_plot_df$ymax <- rect_min_val + (counts_for_plot_df$count / max_count_val) * actual_rect_length

            time_step_for_bars <- if (length(unique(counts_for_plot_df$time)) > 1) min(diff(sort(unique(counts_for_plot_df$time))), na.rm = TRUE) else 1
            if (!is.finite(time_step_for_bars) || time_step_for_bars <= 0) time_step_for_bars <- 1
            bar_width_half <- time_step_for_bars * 0.20
            counts_for_plot_df$xmin <- counts_for_plot_df$time - bar_width_half
            counts_for_plot_df$xmax <- counts_for_plot_df$time + bar_width_half

            max_count_time_pos <- counts_for_plot_df$time[which.max(counts_for_plot_df$count)[1]]
            text_y_pos <- rect_min_val + actual_rect_length + (count_bar_space_height - actual_rect_length) * 0.5

            p <- p + geom_rect(data = counts_for_plot_df, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = count.color, inherit.aes = FALSE, alpha = count.alpha, color = count.outline.color, linewidth = 0.2) +
              annotate("text", x = max_count_time_pos, y = text_y_pos, label = max_count_val, size = cex.text * 0.8, hjust = 0.5, vjust = 0.5)
          }
        }
      }

      coord_args_staggered <- list(clip = "on", expand = TRUE)
      if (!is.null(ylim)) {
        coord_args_staggered$ylim <- ylim
      } else if (show.count == TRUE && exists("rect_min_val") && exists("counts_for_plot_df") && nrow(counts_for_plot_df) > 0 && exists("current_plot_yrange") && !is.null(current_plot_yrange)) {
        final_yrange_min <- min(current_plot_yrange[1], rect_min_val, na.rm = TRUE)
        final_yrange_max <- current_plot_yrange[2]
        coord_args_staggered$ylim <- c(final_yrange_min, final_yrange_max)
      }
      # Use the padded plot_xlim for the final axis range
      if (!is.null(plot_xlim)) {
        coord_args_staggered$xlim <- plot_xlim
      }
      p <- p + do.call(coord_cartesian, coord_args_staggered)
      p <- p + theme(legend.position = legend.pos)
    }

    if (gridOff == TRUE) {
      p <- p + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())
    }
    if (exists("set.fill")) rm(set.fill)

    if (isTRUE(return.data)) {
      plot_data <- list()
      if (exists("data_plot_main", inherits = FALSE)) {
        tmp <- as.data.frame(data_plot_main)
        tmp$plot_type <- "counterfactual"
        plot_data$main_lines <- tmp
      }
      if (exists("main_lines_data_plot", inherits = FALSE)) {
        tmp <- as.data.frame(main_lines_data_plot)
        tmp$plot_type <- "counterfactual"
        plot_data$main_lines <- tmp
      }
      if (exists("avg_tr_data_plot", inherits = FALSE)) {
        tmp <- as.data.frame(avg_tr_data_plot)
        tmp$plot_type <- "counterfactual"
        plot_data$avg_tr <- tmp
      }
      if (exists("avg_co_data_plot", inherits = FALSE)) {
        tmp <- as.data.frame(avg_co_data_plot)
        tmp$plot_type <- "counterfactual"
        plot_data$avg_co <- tmp
      }
      if (exists("raw_tr_data_plot", inherits = FALSE) && !is.null(raw_tr_data_plot)) {
        tmp <- as.data.frame(raw_tr_data_plot)
        tmp$plot_type <- "counterfactual"
        plot_data$raw_treated <- tmp
      }
      if (exists("data_band_plot", inherits = FALSE)) {
        tmp <- as.data.frame(data_band_plot)
        tmp$plot_type <- "counterfactual"
        plot_data$treated_band <- tmp
      }
      if (exists("ci_data_filtered", inherits = FALSE) && !is.null(ci_data_filtered) && nrow(ci_data_filtered) > 0) {
        tmp <- as.data.frame(ci_data_filtered)
        tmp$plot_type <- "counterfactual"
        plot_data$ci <- tmp
      }
      if (exists("counts_for_plot_df", inherits = FALSE) && !is.null(counts_for_plot_df) && nrow(counts_for_plot_df) > 0) {
        tmp <- as.data.frame(counts_for_plot_df)
        tmp$plot_type <- "counterfactual"
        plot_data$count_bars <- tmp
      }
      return(finalize_plot_return(p, data = plot_data, test.out = test.out))
    }
    return(p)
  }

  show.T0 <- which(x$time == 0)
  if (type == "exit") {
    show.T0 <- which(x$time.off == 0)
  }
  Y <- x$Y.dat
  D <- x$D.dat
  I <- x$I.dat
  Yname <- x$Y
  index <- x$index
  unit.type <- x$unit.type
  obs.missing <- x$obs.missing
  tname <- time <- x$rawtime
  TT <- dim(Y)[1]
  N <- dim(Y)[2]

  if (type == "status") {
    if (is.null(id) == TRUE) {
      id <- colnames(obs.missing)
    }
    m.l <- length(id)
    for (i in 1:m.l) {
      if (!id[i] %in% colnames(obs.missing)) {
        stop("Some specified units are not in the data.")
      }
    }
  } else { ## raw plot
    if (is.null(id) == TRUE) {
      id <- x$id
    }
    m.l <- length(id)
    id.pos <- rep(NA, m.l)
    for (i in 1:m.l) {
      if (!id[i] %in% x$id) {
        stop("Some specified units are not in the data.")
      } else {
        id.pos[i] <- which(x$id == id[i])
      }
    }
    Y <- as.matrix(Y[, id.pos])
    I <- as.matrix(I[, id.pos])
    D <- as.matrix(D[, id.pos])
    unit.type <- unit.type[id.pos]
  }

  ## type of plots
  if (type == "gap" | type == "equiv") {
    if (loo == TRUE & x$loo == TRUE) {
      time.loo <- as.numeric(rownames(x$pre.est.att))
      time.post <- as.numeric(rownames(x$est.att))
      time.post <- time.post[which(time.post > 0)]
      time <- sort(c(time.loo, time.post))
      count.num <- c(x$pre.est.att[, "count.on"], x$est.att[which(as.numeric(rownames(x$est.att)) > 0), "count"])
      best.pos <- 1
      max.count <- max(count.num)
    } else {
      time <- x$time
      count.num <- x$count
      best.pos <- 1
      max.count <- max(count.num)
    }
  } else if (type == "exit") {
    time <- x$time.off
    count.num <- x$count.off
    best.pos <- 0
    max.count <- max(count.num)
  } else {
    if (!is.numeric(time[1])) {
      time <- 1:TT
    }
  }

  ## periods to show
  time.end <- length(time)
  show.time <- 1:time.end
  if (length(xlim) != 0) {
    show.time <- which(time >= xlim[1] & time <= xlim[2])
    proportion <- 0
  }
  if (type %in% c("gap", "equiv", "exit")) {
    if (is.null(proportion) == TRUE) {
      show.c <- 1:time.end
    } else {
      show.c <- which(count.num >= max.count * proportion)
    }
    # which periods to be shown
    show <- intersect(show.c, show.time)

    ## Ensure carryover test periods are always included in show
    if (type == "exit" && carryoverTest == TRUE && !is.null(carryover.period) && length(carryover.period) == 2) {
      carry_time_vals <- seq(carryover.period[1], carryover.period[2])
      carry_indices <- which(time %in% carry_time_vals)
      carry_indices <- intersect(carry_indices, show.time)
      show <- sort(unique(c(show, carry_indices)))
    }

    # maximum number of cases to be shown
    max.count <- max(count.num[show])

    # where on x-axis to show the number
    max.count.pos <- time[intersect(show, which(count.num == max.count))]

    if (length(max.count.pos) > 1) {
      if (best.pos %in% max.count.pos) {
        max.count.pos <- best.pos
      } else if ((1 - best.pos) %in% max.count.pos) {
        max.count.pos <- 1 - best.pos
      } else {
        max.count.pos <- max.count.pos[1]
      }
    }
  } else {
    show <- show.time
  }

  if (length(show) < 2 & type %in% c("gap", "equiv", "exit")) {
    stop("Cannot plot.\n")
  }

  nT <- length(show)
  time.label <- tname[show]
  T.b <- 1:length(show)

  ## legend on/off
  if (legendOff == TRUE) {
    legend.pos <- "none"
  } else {
    if (is.null(legend.pos)) {
      legend.pos <- "bottom"
    }
  }

  ## adjust x-axis
  scaleFUN <- function(x) sprintf("%.f", x) ## integer value at x axis

  # get equivalence p values for two-one-sided-t tests
  tost <- function(coef, se, range) {
    z <- coef / se
    p1 <- 1 - pnorm((-range[1] + coef) / se) # left bound
    p2 <- 1 - pnorm((range[2] - coef) / se) # right bound
    tost.p <- max(p1, p2)
    return(tost.p)
  }


  if (type %in% c("gap", "equiv", "exit")) {
    if (type == "exit") {
      switch.on <- FALSE
    } else {
      switch.on <- TRUE
    }

    ## axes labels
    if (is.null(xlab) == TRUE) {
      if (switch.on == TRUE) {
        xlab <- paste("Time Since the Treatment's Onset")
      } else {
        xlab <- paste("Time Relative to Exiting the Treatment")
      }
    } else if (xlab == "") {
      xlab <- NULL
    }

    if (is.null(ylab) == TRUE) {
      ylab <- ytitle
    } else if (ylab == "") {
      ylab <- NULL
    }

 

 




    ## equivalence range

    if (is.null(f.threshold) == TRUE) {
      f.threshold <- x$test.out$f.threshold
      change.f.threshold <- 0
    } else {
      change.f.threshold <- 1
    }

    if (is.null(tost.threshold) == TRUE) {
      if (placeboTest == 1 | x$carryoverTest == 1) {
        tost.threshold <- x$tost.threshold
      } else {
        tost.threshold <- x$test.out$tost.threshold
      }
      change.tost.threshold <- 0
    } else {
      change.tost.threshold <- 1
    }

    if (proportion == x$proportion) {
      change.proportion <- 0
    } else {
      change.proportion <- 1
    }

    if (is.null(pre.periods)) {
      pre.periods <- x$pre.periods
    } else {
      max.count.test <- max(x$count)
      max.pre.periods <- x$time[which(x$count >= max.count.test * proportion & x$time <= 0)]
      pre.periods <- intersect(pre.periods[1]:pre.periods[length(pre.periods)], max.pre.periods)
    }

    if (length(pre.periods) != length(x$pre.periods)) {
      change.pre.periods <- 1
    } else if (all(pre.periods == x$pre.periods)) {
      change.pre.periods <- 0
    } else {
      change.pre.periods <- 1
    }

    ## bound
    data2 <- NULL
    if (bound != "none") {
      if (is.null(x$est.att)) {
        message("No uncertainty estimates.\n")
        bound <- "none"
      }
    }
    if (bound != "none" || "equiv.p" %in% stats) {
      time0 <- NULL
      if (switch.on == TRUE) {
        if (sum(time[show] <= 0) == 0) {
          message("No pretreatment periods are to be plotted.\n")
          time0 <- 1:length(time[show])
        } else {
          time0 <- which(time[show] <= 0)
        }
        att.sub <- as.matrix(est.att[show, c("CI.lower.90", "CI.upper.90")])
        minBound <- max(abs(att.sub[time0, c("CI.lower.90", "CI.upper.90")]), na.rm = TRUE)
      } else {
        if (sum(time[show] > 0) == 0) {
          message("No non-treatment periods are to be plotted.\n")
          time0 <- 1:length(time[show])
        } else {
          time0 <- which(time[show] >= 1)
        }
        att.sub <- as.matrix(x$att.off.bound[show, ])
        minBound <- max(abs(att.sub[time0, c("CI.lower", "CI.upper")]), na.rm = TRUE)
      }
      # Min range
      minbound <- c(-minBound, minBound)
      equiv.range <- c(-1 * tost.threshold, tost.threshold)

      # bound period
      bound.time <- time[show]
      if (switch.on == TRUE) {
        bound.time <- bound.time[which(bound.time <= 0)]
      } else {
        bound.time <- bound.time[which(bound.time >= 1)]
      }

      ## add legend for 95\% CI
      set.limits <- "ci"
      if (is.null(legend.labs) == TRUE) {
        est_label <- if (loo == 1 && type %in% c("gap", "equiv")) {
          if (isTRUE(dloo.view)) "Double-LOO Estimates" else "LOO Estimates"
        } else "ATT"
        if (plot.ci == "90") {
          set.labels <- paste0(est_label, " (w/ 90% CI)")
        } else if (plot.ci == "95") {
          set.labels <- paste0(est_label, " (w/ 95% CI)")
        } else {
          set.labels <- est_label
        }
      } else {
        set.labels <- legend.labs
      }
      set.colors <- "#000000FF"
      set.linetypes <- "solid"
      set.size <- 1

      ## create a dataset for bound

      if (bound.old == "equiv") {
        use2 <- c(rep(equiv.range, each = length(bound.time)))
        data2 <- cbind.data.frame(bound = use2)
        names(data2) <- "bound"
        data2$time <- rep(bound.time, 2)
        data2$type <- rep(c("equiv"), 2 * length(bound.time))
        data2$id <- rep(1:2, each = length(bound.time))

        set.limits <- c(set.limits, "equiv")
        if (is.null(legend.labs) == TRUE) {
          set.labels <- c(set.labels, "equiv. Bound")
        } else {
          set.labels <- legend.labs
        }
        set.colors <- c(set.colors, equiv.color)
        set.linetypes <- c(set.linetypes, "dashed")
        set.size <- c(set.size, 0.7)
      } else if (bound.old == "min") {
        data2 <- cbind.data.frame(c(rep(minbound, each = length(bound.time))))
        names(data2) <- "bound"
        data2$time <- rep(bound.time, 2)
        data2$type <- rep(c("min"), 2 * length(bound.time))
        data2$id <- rep(1:2, each = length(bound.time))
        set.limits <- c(set.limits, "min")
        if (is.null(legend.labs) == TRUE) {
          set.labels <- c(set.labels, "Min. Range")
        } else {
          set.labels <- legend.labs
        }
        set.colors <- c(set.colors, "gray50")
        set.linetypes <- c(set.linetypes, "dashed")
        set.size <- c(set.size, 0.7)
      } else if (bound.old == "both") {
        data2 <- cbind.data.frame(c(rep(minbound, each = length(bound.time)), rep(equiv.range, each = length(bound.time))))
        names(data2) <- "bound"
        data2$time <- rep(bound.time, 4)
        data2$type <- rep(c("min", "equiv"), each = 2 * length(bound.time))
        data2$id <- rep(1:4, each = length(bound.time))
        set.limits <- c(set.limits, "min", "equiv")
        if (is.null(legend.labs) == TRUE) {
          set.labels <- c(set.labels, "Min. Range", "Equiv. Range")
        } else {
          set.labels <- legend.labs
        }
        set.colors <- c(set.colors, "gray50", equiv.color)
        set.linetypes <- c(set.linetypes, "dashed", "dashed")
        set.size <- c(set.size, 0.7, 0.7)
      }
    }

    CI <- NULL
    if (switch.on == TRUE) {
      if (is.null(x$est.att) == TRUE) {
        CI <- FALSE
      } else {
        CI <- TRUE
      }
    } else if (switch.on == FALSE) {
      if (is.null(x$est.att.off) == TRUE) {
        CI <- FALSE
      } else {
        CI <- TRUE
      }
    }

    if (plot.ci == "none") {
      CI <- FALSE
    }
    ## data frame for main estimates
    if (switch.on == TRUE) {
      ## switch-on effect
      if (CI == FALSE) {
        data <- cbind.data.frame(time, ATT = x$att, count = count.num)[show, ]
      } else {
        tb <- est.att
        data <- cbind.data.frame(time, tb)[show, ]
        colnames(data)[2] <- "ATT" # rename 2nd column to "ATT"

        if (plot.ci %in% c("90", "95")) {
          # Optionally set the names of the CI columns:
          ci.name <- if (plot.ci == "95") {
            c("CI.lower", "CI.upper")
          } else {
            c("CI.lower.90", "CI.upper.90")
          }
        }
      }
    } else {
      ## exit treatment plot
      if (CI == FALSE) {
        data <- cbind.data.frame(time, ATT = x$att.off, count = count.num)[show, ]
      } else {
        tb <- est.att.off
        data <- cbind.data.frame(time, tb)[show, ]

        # second column is the estimated ATT, rename it
        colnames(data)[2] <- "ATT"

        # rename 7th column to "count"
        colnames(data)[7] <- "count"

        if (plot.ci %in% c("90", "95")) {
          # Optionally set the names of the CI columns:
          ci.name <- if (plot.ci == "95") {
            c("CI.lower", "CI.upper")
          } else {
            c("CI.lower.90", "CI.upper.90")
          }
        }
      }
    }


    # height of the histogram
    att.avg.use <- x$att.avg

    if (CI == FALSE) {
      if (unit.gap) {
        ## the note is NULL when the user chose plot.ci = "none"
        if (!is.null(unit.gap.note)) {
          message(unit.gap.note)
        }
      } else {
        message("Uncertainty estimates not available.\n")
      }
      if (length(ylim) != 0) {
        rect.length <- (ylim[2] - ylim[1]) / 5
        rect.min <- ylim[1]
      } else {
        rect.length <- (max(data[, "ATT"], na.rm = TRUE) - min(data[, "ATT"], na.rm = TRUE)) / 2
        rect.min <- min(data[, "ATT"], na.rm = TRUE) - rect.length
      }
    } else {
      if (length(ylim) != 0) {
        rect.length <- (ylim[2] - ylim[1]) / 5
        rect.min <- ylim[1]
      } else {
        rect.length <- (max(data[, "CI.upper"], na.rm = TRUE) - min(data[, "CI.lower"], na.rm = TRUE)) / 2
        rect.min <- min(data[, "CI.lower"], na.rm = TRUE) - rect.length
      }
    }

    ## plotting
    ## line

    if (start0 == TRUE) {
      data$time <- data$time - 1
      data2$time <- data2$time - 1
      if (!is.null(placebo.period)) {
        placebo.period <- placebo.period - 1
      }
      if (!is.null(carryover.period)) {
        carryover.period <- carryover.period - 1
      }
    }

    ## theme
    if (theme.bw == TRUE) {
      p <- p + if (use_modern_recipe) .modern_theme(11) else ggplot2::theme_bw()
    }


    ## add ATT point estimates
    classic <- 0
    if (highlight == FALSE) {
      classic <- 1
    }
    if (placeboTest == TRUE && length(placebo.period) == 1 && (plot.ci %in% c("90", "95") || unit.gap)) {
      classic <- 1
    }
    if (carryoverTest == TRUE && length(carryover.period) == 1 && plot.ci %in% c("90", "95")) {
      classic <- 1
    }
    if (carryoverTest == FALSE && placeboTest == FALSE) {
      classic <- 1
    }


    # Initialize containers for stats
    stats_values <- numeric(0) # Will store numeric statistic values
    stats_labels <- character(0) # Will store the labels for the statistics
    p.label.lines <- character(0) # To reconstruct p.label string if needed elsewhere

    # --- Cache for diagtest results ---
    # These will store the output of diagtest to avoid redundant calls.
    # We need separate caches because diagtest might be called with f.threshold or tost.threshold,
    # and also in a LOO (Leave-One-Out) context.

    # For standard (non-LOO like) calls
    cached_test_out_f <- NULL # Results when f.threshold is primary
    cached_test_out_tost <- NULL # Results when tost.threshold is primary

    # For LOO calls
    cached_loo_test_out_f <- NULL # LOO results when f.threshold is primary
    cached_loo_test_out_tost <- NULL # LOO results when tost.threshold is primary

    # Determine the effective LOO setting for the current context
    # This flag indicates if the overall scenario is LOO for 'equiv' or 'gap' types.
    is_current_scenario_loo <- (x$loo == TRUE && loo == TRUE && type %in% c("equiv", "gap"))

    # Loop through each requested statistic
    for (i in 1:length(stats)) {
      stat_name_from_user <- stats[i]
      stat_label_text_from_user <- stats.labs[i] # Assuming stats.labs corresponds by index
      value_to_store <- NULL

      # --- Path 1: Non-LOO calculations or types other than 'equiv'/'gap' LOO ---
      if (!is_current_scenario_loo) {
        original_x_loo_state <- x$loo # Preserve original x$loo
        x$loo <- FALSE # Ensure diagtest runs in non-LOO mode

        # Category 1.1: F-statistics (F.p, F.stat, F.equiv.p)
        if (stat_name_from_user %in% c("F.p", "F.stat")) {
          # Recalculate if basic parameters changed or if not cached
          if (change.proportion || change.pre.periods || !is.null(show.group) || use.balance || is.null(cached_test_out_f)) {
            cached_test_out_f <- diagtest(x,
              proportion = proportion,
              pre.periods = pre.periods,
              f.threshold = f.threshold
            )
          }
          if (stat_name_from_user == "F.p") value_to_store <- cached_test_out_f$f.p
          if (stat_name_from_user == "F.stat") value_to_store <- cached_test_out_f$f.stat
        } else if (stat_name_from_user == "F.equiv.p") {
          # Recalculate also if f.threshold changed
          if (change.f.threshold || change.proportion || change.pre.periods || !is.null(show.group) || use.balance || is.null(cached_test_out_f)) {
            cached_test_out_f <- diagtest(x,
              proportion = proportion,
              pre.periods = pre.periods,
              f.threshold = f.threshold
            )
          }
          value_to_store <- cached_test_out_f$f.equiv.p
        }

        # Category 1.2: Statistics related to TOST, Placebo, Carryover (equiv.p, placebo.p, carryover.p)
        # These typically depend on tost.threshold
        else if (stat_name_from_user == "equiv.p") {
          if (type %in% c("equiv", "gap") && placeboTest == 0) { # Standard TOST equivalence
            if (change.tost.threshold || change.proportion || change.pre.periods || !is.null(show.group) || use.balance || is.null(cached_test_out_tost)) {
              cached_test_out_tost <- diagtest(x, proportion = proportion, pre.periods = pre.periods, tost.threshold = tost.threshold)
            }
            value_to_store <- cached_test_out_tost$tost.equiv.p
          } else if ((type %in% c("equiv", "gap") || type == "gap") && placeboTest == 1) { # Placebo equivalence p-value
            # Note: original logic for placebo.equiv.p did not include 'use.balance' in its specific condition block
            if (change.tost.threshold || change.proportion || change.pre.periods || !is.null(show.group) || is.null(cached_test_out_tost)) {
              cached_test_out_tost <- diagtest(x, proportion = proportion, pre.periods = pre.periods, tost.threshold = tost.threshold)
            }
            value_to_store <- cached_test_out_tost$placebo.equiv.p
          } else if (type == "exit" && carryoverTest == TRUE) { # Carryover equivalence p-value
            if (change.tost.threshold || change.proportion || change.pre.periods || !is.null(show.group) || is.null(cached_test_out_tost)) {
              cached_test_out_tost <- diagtest(x, proportion = proportion, pre.periods = pre.periods, tost.threshold = tost.threshold)
            }
            value_to_store <- cached_test_out_tost$carryover.equiv.p
          }
        } else if (stat_name_from_user == "placebo.p" && type == "gap" && placeboTest == TRUE) { # Standard placebo p-value
          if (change.tost.threshold || change.proportion || change.pre.periods || !is.null(show.group) || is.null(cached_test_out_tost)) {
            cached_test_out_tost <- diagtest(x, proportion = proportion, pre.periods = pre.periods, tost.threshold = tost.threshold)
          }
          value_to_store <- cached_test_out_tost$placebo.p
        } else if (stat_name_from_user == "carryover.p" && type == "exit" && carryoverTest == TRUE) { # Standard carryover p-value
          if (change.tost.threshold || change.proportion || change.pre.periods || !is.null(show.group) || is.null(cached_test_out_tost)) {
            cached_test_out_tost <- diagtest(x, proportion = proportion, pre.periods = pre.periods, tost.threshold = tost.threshold)
          }
          value_to_store <- cached_test_out_tost$carryover.p
        }
        x$loo <- original_x_loo_state # Restore x$loo state
      }

      # --- Path 2: LOO calculations (only for type 'equiv' or 'gap') ---
      else { # This means is_current_scenario_loo is TRUE
        original_x_loo_state <- x$loo # Preserve original x$loo
        x$loo <- TRUE # Ensure diagtest runs in LOO mode

        # Category 2.1: LOO F-statistics
        if (stat_name_from_user %in% c("F.p", "F.stat")) {
          # Recalculate for LOO if basic LOO parameters changed or not cached
          # Note: Original LOO F.p/F.stat fell back to non-LOO x$test.out if no specific changes.
          # This version consistently uses a LOO-mode diagtest call.
          if (change.proportion || change.pre.periods || !is.null(show.group) || is.null(cached_loo_test_out_f)) {
            cached_loo_test_out_f <- diagtest(x,
              proportion = proportion,
              pre.periods = pre.periods,
              f.threshold = f.threshold
            )
          }
          # Assuming diagtest output fields (f.p, f.stat) are the LOO versions when x$loo = TRUE
          if (stat_name_from_user == "F.p") value_to_store <- cached_loo_test_out_f$f.p
          if (stat_name_from_user == "F.stat") value_to_store <- cached_loo_test_out_f$f.stat
        } else if (stat_name_from_user == "F.equiv.p") { # LOO F-equivalence p-value
          if (change.f.threshold || change.proportion || change.pre.periods || !is.null(show.group) || is.null(cached_loo_test_out_f)) {
            cached_loo_test_out_f <- diagtest(x,
              proportion = proportion,
              pre.periods = pre.periods,
              f.threshold = f.threshold
            )
          }
          # Assuming diagtest output field f.equiv.p is the LOO version when x$loo = TRUE
          value_to_store <- cached_loo_test_out_f$f.equiv.p
        }

        # Category 2.2: LOO TOST equivalence (equiv.p)
        else if (stat_name_from_user == "equiv.p") {
          if (change.tost.threshold || change.proportion || change.pre.periods || !is.null(show.group) || is.null(cached_loo_test_out_tost)) {
            cached_loo_test_out_tost <- diagtest(x,
              proportion = proportion,
              pre.periods = pre.periods,
              tost.threshold = tost.threshold
            )
          }
          # Assuming diagtest output field tost.equiv.p is the LOO version when x$loo = TRUE
          value_to_store <- cached_loo_test_out_tost$tost.equiv.p
        }
        x$loo <- original_x_loo_state # Restore x$loo state
      }

      # If a value was determined for the current statistic, store it
      if (!is.null(value_to_store)) {
        stats_labels <- c(stats_labels, stat_label_text_from_user)
        stats_values <- c(stats_values, as.numeric(value_to_store)) # Ensure it's stored as numeric
        p.label.lines <- c(p.label.lines, paste0(stat_label_text_from_user, ": ", sprintf("%.3f", value_to_store)))
      }
    } # End of loop over stats

    # Reconstruct the p.label string if it's used elsewhere (e.g., for a single annotation object)
    p.label <- if (length(p.label.lines) > 0) paste(p.label.lines, collapse = "\n") else NULL

    if (type == "equiv" && is.null(ylim)) {
      ylim <- c(-max(abs(data2$bound)) * 1.4, max(abs(data2$bound)) * 1.4)
    }

    ## Expand ylim for exit plots: 10% top padding by default, 30% when stats shown
    if (type == "exit" && is.null(ylim)) {
      if (CI == TRUE) {
        y_max <- max(data[, "CI.upper"], na.rm = TRUE)
        y_min <- min(data[, "CI.lower"], na.rm = TRUE)
      } else {
        y_max <- max(data[, "ATT"], na.rm = TRUE)
        y_min <- min(data[, "ATT"], na.rm = TRUE)
      }
      y_range <- y_max - y_min
      has_stats <- !is.null(stats) && show.stats && !identical(stats, "none")
      top_pad <- if (has_stats) 0.35 else 0.10
      bot_pad <- if (show.count) 0.38 else 0.05
      ylim <- c(y_min - y_range * bot_pad, y_max + y_range * top_pad)
    }
    ## Legend labels: exit plots use treatment-status labels
    exit.pre.label  <- if (type == "exit") "Under treatment" else "Pre-treatment"
    exit.post.label <- if (type == "exit") "Out of treatment" else "Post-treatment"

    ## point estimates
    if (classic == 1) {
      #
      # --- REGULAR EVENT-STUDY PLOT (no highlights) ---
      #

      # 1) Build a data frame that esplot() expects
      data_es <- data.frame(
        Period = data$time,
        ATT = data$ATT,
        `S.E.` = if (CI) data$S.E. else NA, # if you have standard errors
        CI.lower = if (CI) {
          if (plot.ci == "95") data$CI.lower else data$CI.lower.90
        } else {
          NA
        },
        CI.upper = if (CI) {
          if (plot.ci == "95") data$CI.upper else data$CI.upper.90
        } else {
          NA
        },
        count = if (!is.null(data$count)) data$count else NA
      )
      # 2) Call esplot()
      p <- esplot(
        data_es,
        Period = "Period",
        Estimate = "ATT",
        SE = "S.E.",
        CI.lower = "CI.lower",
        CI.upper = "CI.upper",
        Count = "count",
        show.count = show.count,
        show.points = show.points,
        ci.outline = ci.outline,
        connected = connected,
        color = color, pre.color = pre.color, post.color = post.color, pre.label = exit.pre.label, post.label = exit.post.label,
        count.color = count.color,
        count.alpha = count.alpha,
        count.outline.color = count.outline.color,
        xlab = xlab,
        ylab = ylab,
        main = main,
        xlim = xlim,
        ylim = ylim,
        gridOff = gridOff,
        start0 = start0,
        cex.main = cex.main,
        cex.axis = cex.axis,
        cex.lab = cex.lab,
        cex.text = cex.text,
        proportion = proportion,
        est.lwidth = est.lwidth,
        est.pointsize = est.pointsize,
        fill.gap = FALSE,
        lcolor = lcolor,
        lwidth = lwidth,
        ltype = ltype,
        axis.adjust = axis.adjust,
        stats = if (exists("stats_values")) stats_values else NULL,
        stats.labs = if (exists("stats_labels")) stats_labels else NULL,
        stats.pos = stats.pos,
        theme.bw = theme.bw,
        legacy.style = legacy.style,
        preset = if (publication_recipe) "publication" else NULL,
        only.pre = type == "equiv",
        xangle = xangle,
        yangle = yangle,
        xbreaks = xbreaks,
        ybreaks = ybreaks,
        legendOff = legendOff,
        cex.legend = cex.legend
      )
    } else if (classic == 0 && switch.on == TRUE) {
      #
      # --- PLACEBO TEST PLOT ---
      #

      data_es <- data.frame(
        Period = data$time,
        ATT = data$ATT,
        `S.E.` = if (CI) data$S.E. else NA,
        CI.lower = if (CI) {
          if (plot.ci == "95") data$CI.lower else data$CI.lower.90
        } else {
          NA
        },
        CI.upper = if (CI) {
          if (plot.ci == "95") data$CI.upper else data$CI.upper.90
        } else {
          NA
        },
        count = if (!is.null(data$count)) data$count else NA
      )

      # highlight the placebo interval [placebo.period[1], placebo.period[2]],
      # but only if "placebo" was selected in `highlight.types`.
      placebo_seq <- seq(placebo.period[1], placebo.period[2])
      n_placebo <- length(placebo_seq)
      hl_on <- "placebo" %in% highlight.types
      hl_periods <- if (hl_on) placebo_seq else NULL
      hl_colors  <- if (hl_on) rep(placebo.color, n_placebo) else NULL
      hl_shapes  <- if (hl_on) rep(17L, n_placebo) else NULL
      p <- esplot(
        data_es,
        Period = "Period",
        Estimate = "ATT",
        SE = "S.E.",
        CI.lower = "CI.lower",
        CI.upper = "CI.upper",
        Count = "count",
        show.count = show.count,
        connected = connected,
        color = color, pre.color = pre.color, post.color = post.color, pre.label = exit.pre.label, post.label = exit.post.label,
        count.color = count.color,
        count.alpha = count.alpha,
        count.outline.color = count.outline.color,
        show.points = show.points,
        ci.outline = ci.outline,
        highlight.periods = hl_periods,
        highlight.colors = hl_colors,
        highlight.shapes = hl_shapes,
        highlight.fill = highlight.fill,
        xlab = xlab,
        ylab = ylab,
        main = main,
        xlim = xlim,
        ylim = ylim,
        gridOff = gridOff,
        start0 = start0,
        proportion = proportion,
        fill.gap = FALSE,
        lcolor = lcolor,
        lwidth = lwidth,
        ltype = ltype,
        cex.main = cex.main,
        cex.axis = cex.axis,
        cex.lab = cex.lab,
        cex.text = cex.text,
        axis.adjust = axis.adjust,
        est.lwidth = est.lwidth,
        est.pointsize = est.pointsize,
        stats = if (exists("stats_values")) stats_values else NULL,
        stats.labs = if (exists("stats_labels")) stats_labels else NULL,
        theme.bw = theme.bw,
        legacy.style = legacy.style,
        preset = if (publication_recipe) "publication" else NULL,
        stats.pos = stats.pos,
        only.pre = type == "equiv",
        xangle = xangle,
        yangle = yangle,
        xbreaks = xbreaks,
        ybreaks = ybreaks,
        legendOff = legendOff,
        cex.legend = cex.legend
      )
    } else if (classic == 0 && switch.on == FALSE) {
      #
      # --- CARRYOVER TEST OR EXITING TREATMENT ---
      #
      ## With carryover.rm = K, those K cells get the orange triangle
      ## "removed" glyph and the carryover-test window is shifted by K
      ## periods. Default 0 (none). Read from the fit's stored slot.
      carryover_rm_K <- {
        K <- x$carryover.rm
        if (is.numeric(K) && length(K) == 1L && !is.na(K) && K > 0) {
          as.integer(K)
        } else {
          0L
        }
      }

      if (is.null(x$est.carryover) || carryover_rm_K == 0L) {
        placebo_seq <- c()
        n_placebo  <- 0
        shift      <- 0
      } else {
        ## carryover.rm = K places K removed cells at original time 1..K,
        ## and shifts the carryover-test window by K. The legacy code
        ## erroneously used dim(x$est.carryover)[1] (always 1, since the
        ## slot stores the aggregate carryover effect as a 1-row tibble).
        placebo_seq <- seq_len(carryover_rm_K)
        n_placebo   <- carryover_rm_K
        shift       <- carryover_rm_K
      }

      data_es <- data.frame(
        Period = data$time + shift,
        ATT = data$ATT,
        `S.E.` = if (CI) data$S.E. else NA,
        CI.lower = if (CI) {
          if (plot.ci == "95") data$CI.lower else data$CI.lower.90
        } else {
          NA
        },
        CI.upper = if (CI) {
          if (plot.ci == "95") data$CI.upper else data$CI.upper.90
        } else {
          NA
        },
        count = if (!is.null(data$count)) data$count else NA
      )


      carry_seq <- seq(carryover.period[1] + shift, carryover.period[2] + shift)
      n_carry <- length(carry_seq)

      ## Selectively include carryover.rm (placebo_seq local var, triangles)
      ## and carryover (carry_seq, diamonds) based on `highlight.types`.
      include_rm    <- "carryover.rm" %in% highlight.types && n_placebo > 0
      include_carry <- "carryover"    %in% highlight.types && n_carry   > 0
      hl_periods <- c(if (include_rm)    placebo_seq,
                      if (include_carry) carry_seq)
      hl_colors  <- c(if (include_rm)    rep(carryover.rm.color, n_placebo),
                      if (include_carry) rep(carryover.color,    n_carry))
      hl_shapes  <- c(if (include_rm)    rep(17L, n_placebo),
                      if (include_carry) rep(18L, n_carry))
      if (length(hl_periods) == 0) {
        hl_periods <- NULL; hl_colors <- NULL; hl_shapes <- NULL
      }

      p <- esplot(
        data_es,
        Period = "Period",
        Estimate = "ATT",
        SE = "S.E.",
        CI.lower = "CI.lower",
        CI.upper = "CI.upper",
        Count = "count",
        show.count = show.count,
        show.points = show.points,
        ci.outline = ci.outline,
        connected = connected,
        color = color, pre.color = pre.color, post.color = post.color, pre.label = exit.pre.label, post.label = exit.post.label,
        count.color = count.color,
        count.alpha = count.alpha,
        count.outline.color = count.outline.color,
        highlight.periods = hl_periods,
        highlight.colors  = hl_colors,
        highlight.shapes  = hl_shapes,
        highlight.fill    = highlight.fill,
        xlab = xlab,
        ylab = ylab,
        main = main,
        xlim = xlim,
        ylim = ylim,
        gridOff = gridOff,
        fill.gap = FALSE,
        lcolor = lcolor,
        lwidth = lwidth,
        ltype = ltype,
        cex.main = cex.main,
        cex.axis = cex.axis,
        cex.lab = cex.lab,
        cex.text = cex.text,
        axis.adjust = axis.adjust,
        start0 = start0,
        proportion = proportion,
        ## newly added options:
        est.lwidth = est.lwidth,
        est.pointsize = est.pointsize,
        stats = if (exists("stats_values")) stats_values else NULL,
        stats.labs = if (exists("stats_labels")) stats_labels else NULL,
        theme.bw = theme.bw,
        legacy.style = legacy.style,
        preset = if (publication_recipe) "publication" else NULL,
        stats.pos = stats.pos,
        xangle = xangle,
        yangle = yangle,
        xbreaks = xbreaks,
        ybreaks = ybreaks,
        legendOff = legendOff,
        cex.legend = cex.legend
      )
    }

    ## conformal fits: say what the averaged intervals rest on
    if (type == "gap" && identical(x[["vartype"]], "conformal") &&
        !isTRUE(unit.gap) && !is.null(x[["conformal"]])) {
      cf.note <- .conformal_plot_note(x[["conformal"]])
      if (!is.null(cf.note)) p <- p + labs(caption = cf.note)
    }

    # plot bound
    if (bound.old != "none") { ## with bounds
      p <- p + geom_line(data = data2, aes(time, bound, colour = type, linetype = type, linewidth = type, group = id))
      ## legends for bounds
      if (is.null(legend.nrow) == TRUE) {
        legend.nrow <- ifelse(length(set.limits) <= 3, 1, 2)
      }
      p <- p + scale_colour_manual(limits = set.limits, labels = set.labels, values = set.colors) +
        scale_linewidth_manual(limits = set.limits, labels = set.labels, values = set.size) +
        scale_linetype_manual(limits = set.limits, labels = set.labels, values = set.linetypes) +
        guides(
          linetype = guide_legend(title = NULL, nrow = legend.nrow), colour = guide_legend(title = NULL, nrow = legend.nrow),
          linewidth = guide_legend(title = NULL, nrow = legend.nrow)
        )

      if (isTRUE(legendOff)) {
        p <- p + theme(legend.position = "none")
      } else {
        p <- p + theme(legend.position = "bottom",
                       legend.box = "vertical",
                       legend.margin = margin(0, 0, 0, 0))
      }
    }

    if (isTRUE(return.data)) {
      if (!exists("data_es", inherits = FALSE)) {
        stop("Internal error: plotting data not available for this plot type.")
      }
      plot_data <- list()

      plot_est <- as.data.frame(data_es)
      plot_est$plot_type <- type
      plot_data$estimate <- plot_est

      if (!is.null(data2) && is.data.frame(data2) && nrow(data2) > 0) {
        plot_bounds <- data.frame(
          Period = data2$time,
          bound = data2$bound,
          bound_type = data2$type,
          bound_id = data2$id
        )
        plot_bounds$plot_type <- type
        plot_data$bound <- plot_bounds
      }

      return(finalize_plot_return(p, data = plot_data, test.out = test.out))
    }
  }

  if (type == "calendar") {
    # If relative.time = TRUE, aggregate effects by event time (x$T.on) rather than calendar time.
    # This overrides the default calendar-time aggregation.
    if (isTRUE(relative.time)) {
      mod_keep <- NULL
      if (!is.null(covariate.value)) {
        if (!is.character(covariate) || length(covariate) != 1 || covariate == "") {
          stop("Please provide a single covariate name via `covariate` for calendar plots.\n")
        }
        if (!covariate %in% x$X) {
          stop("`covariate` must be one of `x$X` for calendar plots.\n")
        }
        X.arr <- NULL
        X.cands <- x[names(x) == "X"]
        if (length(X.cands) >= 2) {
          X.arr <- X.cands[2]$X
        } else if (is.array(x$X)) {
          X.arr <- x$X
        }
        if (is.null(X.arr) || length(dim(X.arr)) != 3) {
          stop("Cannot locate covariate array in `x` for calendar plots.\n")
        }

        mod.idx <- .fect_covariate_index(x, X.arr, covariate)
        M <- X.arr[, , mod.idx]

        if (isTRUE(covariate.value.range)) {
          if (!is.numeric(covariate.value) || length(covariate.value) != 2) {
            stop("`covariate.value` must be numeric length 2 when `covariate.value.range = TRUE`.\n")
          }
          mod_keep <- M >= min(covariate.value) & M <= max(covariate.value)
        } else {
          mod_keep <- M %in% covariate.value
        }
      }

      if (is.null(x$T.on) || !is.matrix(x$T.on)) {
        stop("`relative.time = TRUE` requires `x$T.on` (event-time matrix) in the fect object.\n")
      }
      if (is.null(mod_keep)) {
        mod_keep <- matrix(TRUE, nrow = nrow(x$T.on), ncol = ncol(x$T.on))
      }
      if (!all(dim(mod_keep) == dim(x$T.on))) {
        stop("Dimension mismatch: cannot apply `covariate.value` filter to `x$T.on`.\n")
      }
      if (is.null(x$D.dat) || !all(dim(x$D.dat) == dim(x$T.on))) {
        stop("`relative.time = TRUE` requires `x$D.dat` aligned with `x$T.on` for calendar plots.\n")
      }

      keep_mask <- mod_keep & !is.na(x$T.on) & !is.na(x$eff)
      rel_vec <- as.numeric(x$T.on[keep_mask])
      eff_vec <- as.numeric(x$eff[keep_mask])
      d_vec <- as.numeric(x$D.dat[keep_mask])

      ok <- is.finite(rel_vec) & is.finite(eff_vec) & !is.na(d_vec)
      rel_vec <- rel_vec[ok]
      eff_vec <- eff_vec[ok]
      d_vec <- d_vec[ok]

      if (length(eff_vec) == 0) {
        stop("No observations are available for `relative.time = TRUE` under the requested filter.\n")
      }

      rel_vals <- sort(unique(rel_vec))
      eff.calendar <- vapply(rel_vals, function(k) mean(eff_vec[rel_vec == k], na.rm = TRUE), numeric(1))
      N.calendar <- vapply(rel_vals, function(k) sum(!is.na(eff_vec[rel_vec == k])), numeric(1))
      se.calendar <- vapply(rel_vals, function(k) {
        v <- eff_vec[rel_vec == k]
        v <- v[!is.na(v)]
        n <- length(v)
        if (n <= 1) return(NA_real_)
        stats::sd(v) / sqrt(n)
      }, numeric(1))

      if (sum(N.calendar, na.rm = TRUE) == 0 || all(is.na(eff.calendar))) {
        stop("No observations match the requested filter under `relative.time = TRUE`.\n")
      }

      treated_mask <- d_vec > 0
      control_mask <- d_vec == 0

      rel_vals_tr <- sort(unique(rel_vec[treated_mask]))
      rel_vals_ct <- sort(unique(rel_vec[control_mask]))

      eff_tr <- vapply(rel_vals_tr, function(k) mean(eff_vec[treated_mask & rel_vec == k], na.rm = TRUE), numeric(1))
      eff_ct <- vapply(rel_vals_ct, function(k) mean(eff_vec[control_mask & rel_vec == k], na.rm = TRUE), numeric(1))

      N_tr <- vapply(rel_vals_tr, function(k) sum(!is.na(eff_vec[treated_mask & rel_vec == k])), numeric(1))
      N_ct <- vapply(rel_vals_ct, function(k) sum(!is.na(eff_vec[control_mask & rel_vec == k])), numeric(1))

      x$eff.calendar.fit.group <- NULL
      x$est.eff.calendar.fit.group <- NULL
      eff.calendar.fit <- NULL
      se.fit <- NULL
      N.fit <- NULL
      fit_group_df <- NULL

      if (use_loess) {
        fit_group <- function(rel_vals_g, eff_g, N_g) {
          # loess cannot predict from two periods: the line connects them
          if (length(eff_g) <= 2) {
            return(list(fit = eff_g, se = rep(NA_real_, length(eff_g))))
          }
          loess_model <- suppressWarnings(try(loess(eff_g ~ rel_vals_g, weights = N_g), silent = TRUE))
          if ("try-error" %in% class(loess_model)) {
            return(list(fit = eff_g, se = rep(NA_real_, length(eff_g))))
          }
          pred.fit <- stats::predict(loess_model, newdata = rel_vals_g, se = TRUE)
          list(fit = as.numeric(pred.fit$fit), se = as.numeric(pred.fit$se.fit))
        }

        eff.calendar.fit <- rep(NA_real_, length(rel_vals))
        se.fit <- rep(NA_real_, length(rel_vals))
        N.fit <- rep(NA_real_, length(rel_vals))

        if (length(rel_vals_tr) > 0) {
          fit_tr <- fit_group(rel_vals_tr, eff_tr, N_tr)
          idx_tr <- match(rel_vals_tr, rel_vals)
          eff.calendar.fit[idx_tr] <- fit_tr$fit
          se.fit[idx_tr] <- fit_tr$se
          N.fit[idx_tr] <- N_tr
        }

        if (length(rel_vals_ct) > 0) {
          fit_ct <- fit_group(rel_vals_ct, eff_ct, N_ct)
          idx_ct <- match(rel_vals_ct, rel_vals)
          eff.calendar.fit[idx_ct] <- fit_ct$fit
          se.fit[idx_ct] <- fit_ct$se
          N.fit[idx_ct] <- N_ct
        }
      }

      calendar_time <- rel_vals

      df.calendar <- pmax(N.calendar - 1, 1)
      ci.level <- if (!is.null(plot.ci) && plot.ci %in% c("0.9", "90")) 0.9 else 0.95
      crit.calendar <- stats::qt(1 - (1 - ci.level) / 2, df.calendar)
      ci.lower <- eff.calendar - crit.calendar * se.calendar
      ci.upper <- eff.calendar + crit.calendar * se.calendar
      if (use_loess) {
        df.fit <- pmax(N.fit - 1, 1)
        crit.fit <- stats::qt(1 - (1 - ci.level) / 2, df.fit)
        ci.fit.lower <- eff.calendar.fit - crit.fit * se.fit
        ci.fit.upper <- eff.calendar.fit + crit.fit * se.fit

        make_fit_group_df <- function(rel_vals_g, fit_g, se_g, N_g, group_label) {
          if (length(rel_vals_g) == 0) {
            return(NULL)
          }
          df_g <- pmax(N_g - 1, 1)
          crit_g <- stats::qt(1 - (1 - ci.level) / 2, df_g)
          data.frame(
            time = rel_vals_g,
            fit = fit_g,
            se = se_g,
            ci.lower = fit_g - crit_g * se_g,
            ci.upper = fit_g + crit_g * se_g,
            count = N_g,
            group = group_label
          )
        }

        fit_group_df <- rbind(
          make_fit_group_df(
            rel_vals_tr,
            if (length(rel_vals_tr) > 0) fit_tr$fit else numeric(0),
            if (length(rel_vals_tr) > 0) fit_tr$se else numeric(0),
            N_tr,
            "treated"
          ),
          make_fit_group_df(
            rel_vals_ct,
            if (length(rel_vals_ct) > 0) fit_ct$fit else numeric(0),
            if (length(rel_vals_ct) > 0) fit_ct$se else numeric(0),
            N_ct,
            "control"
          )
        )
        if (!is.null(fit_group_df) && nrow(fit_group_df) > 0) {
          x$eff.calendar.fit.group <- fit_group_df[, c("time", "fit", "count", "group")]
          x$est.eff.calendar.fit.group <- fit_group_df
        }
      } else {
        x$eff.calendar.fit.group <- NULL
        x$est.eff.calendar.fit.group <- NULL
      }

      x$eff.calendar <- cbind(eff.calendar, count = N.calendar)
      if (use_loess) {
        x$eff.calendar.fit <- cbind(eff.calendar.fit, count = N.calendar)
      } else {
        x$eff.calendar.fit <- NULL
      }
      rownames(x$eff.calendar) <- as.character(calendar_time)
      if (use_loess) {
        rownames(x$eff.calendar.fit) <- as.character(calendar_time)
      }
      x$N.calendar <- N.calendar

      x$est.eff.calendar <- cbind(
        "ATT-calendar" = eff.calendar,
        "S.E." = se.calendar,
        "CI.lower" = ci.lower,
        "CI.upper" = ci.upper,
        "count" = N.calendar
      )
      if (use_loess) {
        x$est.eff.calendar.fit <- cbind(
          "ATT-calendar Fitted" = eff.calendar.fit,
          "S.E." = se.fit,
          "CI.lower" = ci.fit.lower,
          "CI.upper" = ci.fit.upper,
          "count" = N.calendar
        )
      } else {
        x$est.eff.calendar.fit <- NULL
      }
      rownames(x$est.eff.calendar) <- as.character(calendar_time)
      if (use_loess) {
        rownames(x$est.eff.calendar.fit) <- as.character(calendar_time)
      }

      if (sum(N.calendar, na.rm = TRUE) > 0) {
        calendar_att_avg <- sum(eff.calendar * N.calendar, na.rm = TRUE) / sum(N.calendar[!is.na(eff.calendar)], na.rm = TRUE)
      }
    }

    if (!isTRUE(relative.time) && !is.null(covariate.value)) {
      if (!is.character(covariate) || length(covariate) != 1 || covariate == "") {
        stop("Please provide a single covariate name via `covariate` for calendar plots.\n")
      }
      if (!covariate %in% x$X) {
        stop("`covariate` must be one of `x$X` for calendar plots.\n")
      }
      X.arr <- NULL
      X.cands <- x[names(x) == "X"]
      if (length(X.cands) >= 2) {
        X.arr <- X.cands[2]$X
      } else if (is.array(x$X)) {
        X.arr <- x$X
      }
      if (is.null(X.arr) || length(dim(X.arr)) != 3) {
        stop("Cannot locate covariate array in `x` for calendar plots.\n")
      }

      mod.idx <- .fect_covariate_index(x, X.arr, covariate)
      M <- X.arr[, , mod.idx]

      if (isTRUE(covariate.value.range)) {
        if (!is.numeric(covariate.value) || length(covariate.value) != 2) {
          stop("`covariate.value` must be numeric length 2 when `covariate.value.range = TRUE`.\n")
        }
        mod.keep <- M >= min(covariate.value) & M <= max(covariate.value)
      } else {
        mod.keep <- M %in% covariate.value
      }

      D.sub <- x$D.dat
      D.sub[which(D.sub == 0)] <- NA
      D.sub[!mod.keep] <- NA

      eff.calendar <- apply(x$eff * D.sub, 1, mean, na.rm = TRUE)
      N.calendar <- apply(!is.na(x$eff * D.sub), 1, sum)
      if (sum(N.calendar, na.rm = TRUE) == 0 || all(is.na(eff.calendar))) {
        stop("No treated observations match the requested `covariate.value` filter.\n")
      }
      T.calendar <- seq_len(dim(D.sub)[1])

      eff.calendar.fit <- NULL
      se.fit <- NULL
      if (use_loess) {
        # loess cannot predict from two periods: the line connects them
        if (sum(!is.na(eff.calendar)) > 2) {
          loess_model <- suppressWarnings(try(loess(eff.calendar ~ T.calendar, weights = N.calendar), silent = TRUE))
          if ("try-error" %in% class(loess_model)) {
            eff.calendar.fit <- eff.calendar
            se.fit <- rep(NA_real_, length(eff.calendar))
          } else {
            pred.fit <- stats::predict(loess_model, newdata = T.calendar, se = TRUE)
            eff.calendar.fit <- as.numeric(pred.fit$fit)
            se.fit <- as.numeric(pred.fit$se.fit)
          }
        } else {
          eff.calendar.fit <- eff.calendar
          se.fit <- rep(NA_real_, length(eff.calendar))
        }
      }

      calendar_time <- NULL
      if (!is.null(x$rawtime)) {
        calendar_time <- x$rawtime
      } else {
        calendar_time <- T.calendar
      }

      x$eff.calendar <- cbind(eff.calendar, count = N.calendar)
      if (use_loess) {
        x$eff.calendar.fit <- cbind(eff.calendar.fit, count = N.calendar)
      } else {
        x$eff.calendar.fit <- NULL
      }
      rownames(x$eff.calendar) <- as.character(calendar_time)
      if (use_loess) {
        rownames(x$eff.calendar.fit) <- as.character(calendar_time)
      }
      x$N.calendar <- N.calendar

      se.calendar <- apply(x$eff * D.sub, 1, function(v) {
        v <- v[!is.na(v)]
        n <- length(v)
        if (n <= 1) return(NA_real_)
        stats::sd(v) / sqrt(n)
      })
      df.calendar <- pmax(N.calendar - 1, 1)
      ci.level <- if (!is.null(plot.ci) && plot.ci %in% c("0.9", "90")) 0.9 else 0.95
      crit.calendar <- stats::qt(1 - (1 - ci.level) / 2, df.calendar)
      ci.lower <- eff.calendar - crit.calendar * se.calendar
      ci.upper <- eff.calendar + crit.calendar * se.calendar
      if (use_loess) {
        ci.fit.lower <- eff.calendar.fit - crit.calendar * se.fit
        ci.fit.upper <- eff.calendar.fit + crit.calendar * se.fit
      }

      x$est.eff.calendar <- cbind(
        "ATT-calendar" = eff.calendar,
        "S.E." = se.calendar,
        "CI.lower" = ci.lower,
        "CI.upper" = ci.upper,
        "count" = N.calendar
      )
      if (use_loess) {
        x$est.eff.calendar.fit <- cbind(
          "ATT-calendar Fitted" = eff.calendar.fit,
          "S.E." = se.fit,
          "CI.lower" = ci.fit.lower,
          "CI.upper" = ci.fit.upper,
          "count" = N.calendar
        )
      } else {
        x$est.eff.calendar.fit <- NULL
      }
      rownames(x$est.eff.calendar) <- as.character(calendar_time)
      if (use_loess) {
        rownames(x$est.eff.calendar.fit) <- as.character(calendar_time)
      }

      if (sum(N.calendar, na.rm = TRUE) > 0) {
        calendar_att_avg <- sum(eff.calendar * N.calendar, na.rm = TRUE) / sum(N.calendar[!is.na(eff.calendar)], na.rm = TRUE)
      }
    }

    # a fit whose treated cells lie in two periods stores an empty smooth line
    # (loess cannot fit it): the line connects the two effects, without a band
    if (use_loess && !isTRUE(relative.time) && is.null(covariate.value) &&
          sum(!is.na(x$eff.calendar[, 1])) == 2) {
      for (nm in c("eff.calendar.fit", "est.eff.calendar.fit")) {
        if (is.matrix(x[[nm]]) && all(is.na(x[[nm]][, 1]))) {
          x[[nm]][, 1] <- x$eff.calendar[, 1]
        }
      }
    }

    CI <- NULL
    if (is.null(x$est.eff.calendar) == TRUE) {
      CI <- FALSE
    } else {
      CI <- TRUE
    }
    if (!is.null(provided_xlim)) {
      # IMPORTANT: rownames are character; comparing them to numeric xlim will do
      # lexicographic comparisons and can drop valid points (e.g., "-2" > "-10").
      # Convert to numeric event/calenadar time before filtering.
      tt_cal <- suppressWarnings(as.numeric(rownames(x$est.eff.calendar)))
      keep_cal <- which(is.finite(tt_cal) & tt_cal >= min(provided_xlim) & tt_cal <= max(provided_xlim))
      x$est.eff.calendar <- x$est.eff.calendar[keep_cal, , drop = FALSE]
      if (use_loess && !is.null(x$est.eff.calendar.fit)) {
        tt_fit <- suppressWarnings(as.numeric(rownames(x$est.eff.calendar.fit)))
        keep_fit <- which(is.finite(tt_fit) & tt_fit >= min(provided_xlim) & tt_fit <= max(provided_xlim))
        x$est.eff.calendar.fit <- x$est.eff.calendar.fit[keep_fit, , drop = FALSE]
      }
    }
    if (plot.ci == "none") {
      CI <- FALSE
    }
    ## axes labels
    if (is.null(xlab) == TRUE) {
      xlab <- if (isTRUE(relative.time)) "Time Since the Treatment's Onset" else "Calendar Time"
    } else if (xlab == "") {
      xlab <- NULL
    }

    if (is.null(ylab) == TRUE) {
      ylab <- ytitle
    } else if (ylab == "") {
      ylab <- NULL
    }

    att.avg.use <- calendar_att_avg

    if (CI == FALSE) {
      message("Uncertainty estimates not available.\n")
      data.1 <- x$eff.calendar
      has_fit <- use_loess && !is.null(x$eff.calendar.fit)
      data.2 <- if (has_fit) x$eff.calendar.fit else NULL
      if (length(ylim) != 0) {
        rect.length <- (ylim[2] - ylim[1]) / 5
        rect.min <- ylim[1]
      } else {
        if (has_fit) {
          rect.length <- (max(c(data.1, data.2), na.rm = TRUE) - min(c(data.1, data.2), na.rm = TRUE)) / 2
          rect.min <- min(c(data.1, data.2), na.rm = TRUE) - rect.length
        } else {
          rect.length <- (max(data.1, na.rm = TRUE) - min(data.1, na.rm = TRUE)) / 2
          rect.min <- min(data.1, na.rm = TRUE) - rect.length
        }
      }
      d1 <- data.1 <- as.matrix(x$eff.calendar[which(!is.na(x$eff.calendar[, 1])), ])
      if (has_fit) {
        d2 <- data.2 <- as.matrix(x$eff.calendar.fit[which(!is.na(x$eff.calendar.fit[, 1])), ])
      }
      if (dim(d1)[2] == 1) {
        d1 <- data.1 <- t(d1)
        rownames(d1) <- rownames(data.1) <- rownames(x$eff.calendar)[which(!is.na(x$eff.calendar[, 1]))]
      }
      if (has_fit && dim(d2)[2] == 1) {
        d2 <- data.2 <- t(d2)
        rownames(d2) <- rownames(data.2) <- rownames(x$eff.calendar.fit)[which(!is.na(x$eff.calendar.fit[, 1]))]
      }
    } else {
      if (is.null(x$est.eff.calendar)) {
        stop("Uncertainty estimates not available.\n")
      }
      d1 <- data.1 <- as.matrix(x$est.eff.calendar[which(!is.na(x$est.eff.calendar[, 1])), ])
      has_fit <- use_loess && !is.null(x$est.eff.calendar.fit)
      if (has_fit) {
        d2 <- data.2 <- as.matrix(x$est.eff.calendar.fit[which(!is.na(x$est.eff.calendar.fit[, 1])), ])
      }
      if (dim(d1)[2] == 1) {
        d1 <- data.1 <- t(d1)
        rownames(d1) <- rownames(data.1) <- rownames(x$est.eff.calendar)[which(!is.na(x$est.eff.calendar[, 1]))]
      }
      if (has_fit && dim(d2)[2] == 1) {
        d2 <- data.2 <- t(d2)
        rownames(d2) <- rownames(data.2) <- rownames(x$est.eff.calendar.fit)[which(!is.na(x$est.eff.calendar.fit[, 1]))]
      }

      if (length(ylim) != 0) {
        rect.length <- (ylim[2] - ylim[1]) / 5
        rect.min <- ylim[1]
      } else {
        if (has_fit) {
          rect.length <- (max(c(data.1[, 4], data.2[, 4]), na.rm = TRUE) - min(c(data.1[, 3], data.2[, 3]), na.rm = TRUE)) / 2
          rect.min <- min(c(data.1[, 3], data.2[, 3]), na.rm = TRUE) - rect.length
        } else {
          rect.length <- (max(data.1[, 4], na.rm = TRUE) - min(data.1[, 3], na.rm = TRUE)) / 2
          rect.min <- min(data.1[, 3], na.rm = TRUE) - rect.length
        }
      }
    }
    p <- ggplot()
    ## xlab and ylab
    p <- p + xlab(xlab) + ylab(ylab)

    ## theme
    if (theme.bw == TRUE) {
      p <- p + if (use_modern_recipe) .modern_theme(11) else ggplot2::theme_bw()
    }

    ## grid
    if (gridOff == TRUE) {
      p <- p + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())
    }

    # horizontal 0 line
    p <- p + geom_hline(yintercept = 0, colour = lcolor[1], linewidth = lwidth[1], linetype = ltype[1])

    TTT <- as.numeric(rownames(data.1))
    if (average.label && is.finite(att.avg.use)) {
      p <- p + annotate("text", x = -Inf, y = Inf,
        label = sprintf("Mean estimate = %.3g", att.avg.use),
        hjust = -0.05, vjust = 1.4, size = cex.text, colour = "black")
    }
    if (publication_recipe && is.null(xlim)) {
      xlim <- range(TTT[is.finite(TTT)]) + c(-0.5, 0.5)
    }
    if (has_fit) {
      TTT.2 <- as.numeric(rownames(data.2))
    }

    if (CI == FALSE) {
      if (show.average) p <- p + geom_hline(yintercept = att.avg.use, color = calendar.lcolor, linewidth = 0.8, linetype = "dashed")
      if (has_fit) {
        if (isTRUE(relative.time) && !is.null(x$eff.calendar.fit.group)) {
          fit_data <- x$eff.calendar.fit.group
          p <- p + geom_line(
            data = fit_data,
            aes(x = time, y = fit, group = group),
            color = calendar.color,
            linewidth = 1.1
          )
        } else {
          p <- p + geom_line(aes(x = TTT.2, y = d2[, 1]), color = calendar.color, linewidth = 1.1)
        }
      }
      p <- p + geom_point(aes(x = TTT, y = d1[, 1]), color = "gray50", fill = "gray50", alpha = 1, size = 1.2)
    } else {
      if (has_fit) {
        if (isTRUE(relative.time) && !is.null(x$est.eff.calendar.fit.group)) {
          fit_data <- x$est.eff.calendar.fit.group
          p <- p + geom_ribbon(na.rm = TRUE,
            data = fit_data,
            aes(x = time, ymin = ci.lower, ymax = ci.upper, group = group),
            color = calendar.cicolor,
            fill = calendar.cicolor,
            alpha = 0.5,
            linewidth = 0
          )
          if (show.average) p <- p + geom_hline(yintercept = att.avg.use, color = calendar.lcolor, linewidth = 0.8, linetype = "dashed")
          p <- p + geom_line(
            data = fit_data,
            aes(x = time, y = fit, group = group),
            color = calendar.color,
            linewidth = 1.1
          )
        } else {
          p <- p + geom_ribbon(na.rm = TRUE, aes(x = TTT.2, ymin = d2[, 3], ymax = d2[, 4]), color = calendar.cicolor, fill = calendar.cicolor, alpha = 0.5, linewidth = 0)
          if (show.average) p <- p + geom_hline(yintercept = att.avg.use, color = calendar.lcolor, linewidth = 0.8, linetype = "dashed")
          p <- p + geom_line(aes(x = TTT.2, y = d2[, 1]), color = calendar.color, linewidth = 1.1)
        }
      } else {
        if (show.average) p <- p + geom_hline(yintercept = att.avg.use, color = calendar.lcolor, linewidth = 0.8, linetype = "dashed")
      }
      p <- p + geom_pointrange(na.rm = TRUE, aes(x = TTT, y = d1[, 1], ymin = d1[, 3], ymax = d1[, 4]), color = "gray50", fill = "gray50", alpha = 1, size = 0.6, linewidth = 0.6)
    }

    if (isTRUE(show.count) && !type %in% c("gap", "equiv")) {
      # Keep the count bars as a small "indicator band" at the very bottom of the plot,
      # instead of letting them consume the main y-range.
      current_plot_yrange <- NULL
      if (!is.null(ylim) && length(ylim) == 2) {
        current_plot_yrange <- ylim
      } else {
        gb <- ggplot_build(p)
        current_plot_yrange <- gb$layout$panel_scales_y[[1]]$range$range
      }

      count_bar_space_prop <- if (publication_recipe) 0.28 else 0.15
      count_bar_space_height <- (current_plot_yrange[2] - current_plot_yrange[1]) * count_bar_space_prop
      actual_rect_length <- count_bar_space_height * if (publication_recipe) 0.5 else 0.8
      rect_min_val <- if (!is.null(ylim) && length(ylim) == 2) ylim[1] else current_plot_yrange[1] - count_bar_space_height

      T.start <- c()
      T.end <- c()
      ymin <- c()
      ymax <- c()
      T.gap <- (max(TTT) - min(TTT)) / length(TTT)
      for (i in seq_len(nrow(d1))) {
        T.start <- c(T.start, TTT[i] - 0.25 * T.gap)
        T.end <- c(T.end, TTT[i] + 0.25 * T.gap)
        ymin <- c(ymin, rect_min_val)
        ymax <- c(ymax, rect_min_val + actual_rect_length * d1[i, "count"] / max(d1[, "count"], na.rm = TRUE))
      }
      data.toplot <- cbind.data.frame(
        xmin = T.start,
        xmax = T.end,
        ymin = ymin,
        ymax = ymax,
        count = d1[, "count"]
      )
      max_idx <- which.max(data.toplot$count)
      max_count_pos <- (data.toplot$xmin[max_idx] + data.toplot$xmax[max_idx]) / 2

      p <- p + geom_rect(
        aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
        data = data.toplot,
        inherit.aes = FALSE,
        fill = count.color,
        alpha = count.alpha,
        color = count.outline.color,
        linewidth = 0.3
      )
      p <- p + annotate("text",
        x = max_count_pos,
        y = data.toplot$ymax[max_idx] + 0.12 * count_bar_space_height,
        label = max(data.toplot$count, na.rm = TRUE),
        size = cex.text * 0.8,
        hjust = 0.5,
        vjust = 0
      )

      # If ylim was not user-specified, extend the plot downward to make room for the indicator band.
      # IMPORTANT: don't add coord_cartesian() here; we'll apply xlim/ylim once below.
      if (is.null(ylim) || length(ylim) == 0) {
        final_yrange_min <- min(current_plot_yrange[1], rect_min_val)
        final_yrange_max <- current_plot_yrange[2]
        ylim <- c(final_yrange_min, final_yrange_max)
      }
    }

    ## title
    if (is.null(main) == TRUE) {
      p <- p + ggtitle(maintext)
    } else if (main != "") {
      p <- p + ggtitle(main)
    }

    ## axis limits
    # NOTE: In ggplot2, adding coord_cartesian() multiple times will replace the
    # previous coordinate system. So we must set xlim/ylim together to avoid
    # xlim overriding ylim (or vice versa).
    if (is.null(ylim) == FALSE || is.null(xlim) == FALSE) {
      p <- p + coord_cartesian(xlim = xlim, ylim = ylim)
    }

    if (length(TTT) <= 10) {
      p <- p + scale_x_continuous(breaks = TTT)
    } else {
      p <- p + scale_x_continuous(labels = scaleFUN)
    }

    # ## xlim
    # if(is.null(xlim)){
    #     if(is.na(d1[1,1])){
    #         ## drop all periods before first non-missing
    #         for(j in c(2:dim(d1)[1])){
    #             if(!is.na(d1[j,1])){
    #                 xlim <- c(TTT[j],max(TTT))
    #                 break
    #             }
    #         }
    #     }
    # }
    # xlim handled together with ylim above


    p <- p + theme(
      legend.text = element_text(margin = margin(r = 10, unit = "pt"), size = cex.legend),
      legend.position = legend.pos,
      legend.background = element_rect(fill = "transparent", colour = NA),
      axis.title = element_text(size = cex.lab),
      axis.title.x = element_text(margin = margin(t = 8, r = 0, b = 0, l = 0)),
      axis.title.y = element_text(margin = margin(t = 0, r = 0, b = 0, l = 0)),
      axis.text = element_text(color = "black", size = cex.axis),
      axis.text.x = element_text(size = cex.axis, angle = angle, hjust = x.h, vjust = x.v),
      axis.text.y = element_text(size = cex.axis),
      plot.title = element_text(size = cex.main, hjust = if (use_modern_recipe) 0 else 0.5, face = if (use_modern_recipe) "plain" else "bold", margin = margin(10, 0, 10, 0)),
      plot.margin = margin(15, 5.5, 5.5, 5.5, "pt")
    )

    if (isTRUE(return.data)) {
      plot_data <- list()
      df_point <- as.data.frame(d1)
      df_point$time <- TTT
      df_point$plot_type <- "calendar"
      plot_data$point <- df_point
      if (has_fit) {
        df_fit <- as.data.frame(d2)
        df_fit$time <- TTT.2
        df_fit$plot_type <- "calendar"
        plot_data$fit <- df_fit
      }
      if (exists("data.toplot", inherits = FALSE) && is.data.frame(data.toplot) && nrow(data.toplot) > 0) {
        tmp <- as.data.frame(data.toplot)
        tmp$plot_type <- "calendar"
        plot_data$count_bars <- tmp
      }
      return(finalize_plot_return(p, data = plot_data, test.out = test.out))
    }
  }

  if (type == "heterogeneous") {
    hte.band <- match.arg(hte.band)
    ## the covariate values: the second `X` of the fit (the first has the names)
    X.cands <- x[names(x) == "X"]
    Xs <- if (length(X.cands) >= 2) X.cands[[2]] else NULL

    covariate_is_custom <- is.matrix(covariate) || is.data.frame(covariate) ||
      (is.numeric(covariate) && length(covariate) == TT * N)
    covariate_name <- if (is.character(covariate) && length(covariate) == 1 && covariate != "") covariate else NULL

    if (!covariate_is_custom && is.null(covariate_name) && length(x$X) == 0) {
      stop("The fit has no covariates; give `covariate` as a T x N matrix of moderator values.\n")
    }
    if (!covariate_is_custom && is.null(covariate_name) && (length(dim(Xs)) > 2 && dim(Xs)[3] > 1)) {
      stop("Please provide a covariate to plot heterogeneous effects.\n")
    }

    if (!covariate_is_custom && !is.null(covariate_name) &&
        !is.null(x$moderator) && identical(covariate_name, x$moderator$name)) {
      stop("\"", covariate_name, "\" is the moderator of this fit. Use fect_moderate() ",
           "for its effects by moderator, and plot() on that result.\n")
    }
    if (!covariate_is_custom && !is.null(covariate_name) && (!covariate_name %in% x$X)) {
      stop("Please provide a valid covariate to plot heterogeneous effects.\n")
    }
    if (!covariate_is_custom && is.null(Xs)) {
      stop("This fit does not store the values of its covariates: before 2.5.4, fits that use ",
           "never-treated units as the comparison group left them out. Refit with this ",
           "version, or give `covariate` as a T x N matrix.\n")
    }
    if (!covariate_is_custom && is.null(covariate_name)) {
      covariate_name <- c(.fect_stored_covariates(x, Xs), x$X)[1]
    }
    if (!covariate_is_custom && !is.null(covariate_name)) {
      maintext <- paste("CATT by", covariate_name)
    }

    if (is.null(xlab) == TRUE) {
      xlab <- if (!is.null(covariate_name)) covariate_name else "M"
    } else if (xlab == "") {
      xlab <- NULL
    }

    if (is.null(ylab) == TRUE) {
      ylab <- ytitle
    } else if (ylab == "") {
      ylab <- NULL
    }

    ## the cells of the units in `id` (every unit by default), on the full
    ## panel: x$eff, x$T.on and the covariate are read on it below, while `D`
    ## holds only the chosen units' columns
    D.missing <- x$D.dat
    D.missing[which(D.missing == 0)] <- NA
    id.cell <- rep(seq_len(N) %in% id.pos, each = TT)
    D.missing.vec <- as.vector(D.missing)
    D.missing.vec[!id.cell] <- NA
    t.on.vec <- as.vector(x$T.on)
    t.on.vec[!id.cell] <- NA
    ## a row without an outcome has no effect, and its covariates are stored
    ## as 0, which is not a value of the covariate
    if (!is.null(x$I.dat)) {
      no.outcome <- which(as.vector(x$I.dat) == 0)
      D.missing.vec[no.outcome] <- NA
      t.on.vec[no.outcome] <- NA
    }

    if (isTRUE(pretreatment)) {
      if (!is.numeric(num.pretreatment) || length(num.pretreatment) != 1 || is.na(num.pretreatment)) {
        stop("`num.pretreatment` must be a single positive integer when `pretreatment = TRUE`.\n")
      }
      num.pretreatment.int <- as.integer(num.pretreatment)
      if (num.pretreatment.int < 1) {
        stop("`num.pretreatment` must be a single positive integer when `pretreatment = TRUE`.\n")
      }
      # Use the last `num.pretreatment` event-time periods up to 0: {-(K-1), ..., -1, 0}
      lower_bound <- -(num.pretreatment.int - 1)
      keep.pos <- which(!is.na(t.on.vec) & t.on.vec >= lower_bound & t.on.vec <= 0)
      if (length(keep.pos) == 0) {
        stop("No pretreatment units are available for heterogeneous effects.\n")
      }
    } else {
      keep.pos <- which(!is.na(D.missing.vec))
      if (length(keep.pos) == 0) {
        stop("The units in `id` have no treated observations.\n")
      }
    }

    if (covariate_is_custom) {
      if (is.data.frame(covariate)) {
        covariate <- as.matrix(covariate)
      }
      if (is.matrix(covariate)) {
        if (!all(dim(covariate) == c(TT, N))) {
          stop("Custom covariate must have dimension T x N to match the fect object.\n")
        }
        X.vec <- as.vector(covariate)
      } else {
        if (length(covariate) != TT * N) {
          stop("Custom covariate must have length T*N to match the fect object.\n")
        }
        X.vec <- as.vector(covariate)
      }
    } else {
      X.vec <- as.vector(Xs[, , .fect_covariate_index(x, Xs, covariate_name)])
    }
    X.cell <- X.vec ## every cell of the panel, for the replicates' cells
    X.vec <- X.vec[keep.pos]
    j <- order(X.vec)
    X.vec <- X.vec[j]

    if (cm == FALSE) {
      eff.vec <- as.vector(x$eff)
      eff.vec <- eff.vec[keep.pos]
      eff.vec <- eff.vec[j]
    } else {
      if (is.null(x$est.cm)) {
        stop("Cannot compute heterogeneous effects with cm=TRUE: `est.cm` not found in the fect object.\n",
             "Please run `fect(..., cm=TRUE)`.\n")
      }
      if (covariate_is_custom) {
        stop("Custom covariate is not supported with `cm = TRUE`.\n")
      }

      # Treated cell indices in vectorized (column-major) order
      tr.pos <- keep.pos

      # Full covariate array (T x N x p) stored as the 2nd `X` entry
      X.full <- x[names(x) == "X"][2]$X
      cov.idx <- .fect_covariate_index(x, X.full, covariate_name)
      if (length(cov.idx) == 0) {
        stop("Cannot find the requested covariate in x$X.\n")
      }

      ## theta(m), the average difference of the two fits over the cells when the
      ## covariate is set to m in both. Each fit is the stored one plus the change
      ## of the covariate's term, so that every part of the model counts, the
      ## factors too.
      beta.of <- function(est.obj) {
        b <- as.numeric(est.obj$beta)
        if (length(b) < cov.idx || is.na(b[cov.idx])) 0 else b[cov.idx]
      }
      diff.fit <- as.vector(x$est.cm$fit - x$est$fit)[tr.pos]
      diff.beta <- beta.of(x$est.cm) - beta.of(x$est)
      X.own <- as.vector(X.full[, , cov.idx])[tr.pos]
      X.unique <- unique(X.vec)
      theta.unique <- vapply(X.unique, function(xv) {
        mean(diff.fit + (xv - X.own) * diff.beta, na.rm = TRUE)
      }, numeric(1))

      # Map back to observation-level vector aligned with sorted X.vec
      eff.vec <- as.numeric(theta.unique[match(X.vec, X.unique)])
    }

    if (isTRUE(pretreatment)) {
      att.avg.use <- mean(eff.vec, na.rm = TRUE)
    } else {
      att.avg.use <- x$att.avg
    }

    # print(eff.vec)  # debug

    ## Intervals from the fit's replicates, on the default path only: the
    ## other paths, and a conformal fit, keep the interval from the cells
    band.boot <- hte.band == "bootstrap" && !isTRUE(pretreatment) &&
      cm == FALSE && use_loess && !identical(x[["vartype"]], "conformal")
    if (band.boot && is.null(x[["eff.boot"]])) {
      band.boot <- FALSE
      message("The interval is descriptive: it treats the plotted cells as independent. ",
              "For an interval from the bootstrap, refit with ",
              if (is.null(x[["vartype"]])) "se = TRUE and " else "",
              "keep.sims = TRUE. hte.band = \"cell\" draws this one without a message.")
    }
    band.cells <- matrix(seq_len(TT * N) %in% keep.pos, TT, N)

    if (length(unique(X.vec)) <= 4) {
      p <- ggplot()
      ## xlab and ylab
      p <- p + xlab(xlab) + ylab(ylab)

      ## theme
      if (theme.bw == TRUE) {
        p <- p + if (use_modern_recipe) .modern_theme(11) else ggplot2::theme_bw()
      }

      ## grid
      if (gridOff == TRUE) {
        p <- p + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())
      }

      ## title
      if (is.null(main) == TRUE) {
        p <- p + ggtitle(maintext)
      } else if (main != "") {
        p <- p + ggtitle(main)
      }

      ## Build discrete stats at evenly spaced factor positions
      x_levels_sorted <- sort(unique(X.vec))
      x_factor <- factor(X.vec, levels = x_levels_sorted, ordered = TRUE)
      # stats per level
      level_means <- tapply(eff.vec, x_factor, function(v) mean(v, na.rm = TRUE))
      level_ns    <- tapply(eff.vec, x_factor, function(v) sum(!is.na(v)))
      level_sds   <- tapply(eff.vec, x_factor, function(v) sd(v, na.rm = TRUE))
      level_se    <- level_sds / sqrt(pmax(level_ns, 1))
      level_qt    <- stats::qt(0.975, pmax(level_ns - 1, 1))
      level_ci    <- level_qt * level_se
      level_lower <- as.numeric(level_means) - level_ci
      level_upper <- as.numeric(level_means) + level_ci
      data_disc <- cbind.data.frame(
        x = factor(names(level_means), levels = names(level_means), ordered = TRUE),
        mean = as.numeric(level_means),
        lower = level_lower,
        upper = level_upper,
        count = as.numeric(level_ns)
      )
      if (band.boot) {
        bb <- .hte_boot_interval(x, band.cells, X.cell, x_levels_sorted,
                                 data_disc$mean, smooth = FALSE)
        level_se <- bb$se
        data_disc$lower <- bb$lower
        data_disc$upper <- bb$upper
      }

      ## core geoms (even spacing because x is factor)
      p <- p + geom_hline(yintercept = 0, colour = lcolor[1], linewidth = lwidth[1], linetype = ltype[1])
      if (show.average) p <- p + geom_hline(yintercept = att.avg.use, color = heterogeneous.lcolor, linewidth = 0.8, linetype = "dashed")
      # nicer CI + mean: thick error bars + solid point
      p <- p + geom_linerange(
        aes(x = x, ymin = .data$lower, ymax = .data$upper),
        data = data_disc, color = heterogeneous.color, linewidth = 0.9, na.rm = band.boot
      )
      p <- p + geom_point(
        aes(x = x, y = mean), data = data_disc,
        shape = 21, fill = "white", color = heterogeneous.color, stroke = 1, size = 2.6
      )

      ## bottom rectangles for counts under each discrete level (stick to very bottom)
      if (show.count == TRUE && any(!is.na(data_disc$count))) {
        # obtain current plot y-range from built plot if ylim not set
        current_plot_yrange <- NULL
        if (!is.null(ylim)) {
          current_plot_yrange <- ylim
        } else {
          gb <- ggplot_build(p)
          current_plot_yrange <- gb$layout$panel_scales_y[[1]]$range$range
        }
        count_bar_space_prop <- if (publication_recipe) 0.32 else 0.20
        count_bar_space_height <- (current_plot_yrange[2] - current_plot_yrange[1]) * count_bar_space_prop
        actual_rect_length <- count_bar_space_height * if (publication_recipe) 0.5 else 0.8
        rect_min_val <- if (!is.null(ylim)) ylim[1] else current_plot_yrange[1] - count_bar_space_height

        # Even spacing: rectangles centered on factor positions with fixed half-width
        x_idx <- as.numeric(data_disc$x)
        bar_half <- 0.1
        counts <- data_disc$count
        ymax_scaled <- rect_min_val + actual_rect_length * counts / max(counts, na.rm = TRUE)
        data_counts <- cbind.data.frame(
          xmin = x_idx - bar_half,
          xmax = x_idx + bar_half,
          ymin = rep(rect_min_val, length(counts)),
          ymax = ymax_scaled,
          xcenter = x_idx,
          count = counts
        )
        p <- p + geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
          data = data_counts, inherit.aes = FALSE,
          fill = count.color, color = count.outline.color, alpha = count.alpha, linewidth = 0.2
        )
        p <- p + geom_text(aes(x = .data$xcenter, y = .data$ymax + 0.12 * count_bar_space_height, label = .data$count),
          data = data_counts, inherit.aes = FALSE,
          size = cex.text * 0.85, hjust = 0.5, vjust = 0.5, color = "#444444"
        )
        if (!publication_recipe) {
          if (!is.null(covariate.labels)) {
            p <- p + scale_x_discrete(labels = covariate.labels)
          } else {
            p <- p + scale_x_discrete(labels = as.character(x_levels_sorted))
          }
        }
      }

      if (publication_recipe) {
        p <- p + scale_x_discrete(
          labels = if (is.null(covariate.labels)) as.character(x_levels_sorted) else covariate.labels,
          expand = ggplot2::expansion(add = 0.5))
      }

      # NOTE: In ggplot2, adding coord_cartesian() multiple times will replace the
      # previous coordinate system. So we must set xlim/ylim together to avoid
      # xlim overriding ylim (or vice versa).
      if (is.null(ylim) == FALSE || is.null(xlim) == FALSE) {
        p <- p + coord_cartesian(xlim = xlim, ylim = ylim)
      }

    } else {
      # Continuous covariate: smooth with loess and show 95% CI ribbon.
      # NOTE: predict(loess, se=TRUE) returns `se.fit` (not `se`).
      # Also guard against NA/Inf values in the covariate/effects.
      df_hte <- cbind.data.frame(X.vec = X.vec, eff.vec = eff.vec)
      df_hte <- df_hte[is.finite(df_hte$X.vec) & is.finite(df_hte$eff.vec), , drop = FALSE]
      if (nrow(df_hte) < 2) {
        stop("Not enough non-missing observations to plot heterogeneous effects for the requested covariate.\n")
      }

      if (use_loess) {
        lo_fit <- stats::loess(eff.vec ~ X.vec, data = df_hte)
        plx <- stats::predict(lo_fit, newdata = df_hte$X.vec, se = TRUE)
        se <- stats::qt(0.975, plx$df) * plx$se.fit
        y_se <- as.numeric(plx$se.fit)
        df_hte$y_hat <- as.numeric(plx$fit)
        df_hte$y_hat_lower <- df_hte$y_hat - se
        df_hte$y_hat_upper <- df_hte$y_hat + se
        if (band.boot) {
          at <- unique(df_hte$X.vec)
          row <- match(df_hte$X.vec, at)
          bb <- .hte_boot_interval(x, band.cells, X.cell, at,
                                   df_hte$y_hat[match(at, df_hte$X.vec)],
                                   smooth = TRUE)[row, ]
          y_se <- bb$se
          df_hte$y_hat_lower <- bb$lower
          df_hte$y_hat_upper <- bb$upper
        }
      }

      # Keep X.vec aligned for the histogram/count overlay below
      X.vec <- df_hte$X.vec

      p <- ggplot(df_hte, aes(x = .data$X.vec))
      ## xlab and ylab
      p <- p + xlab(xlab) + ylab(ylab)

      ## theme
      if (theme.bw == TRUE) {
        p <- p + if (use_modern_recipe) .modern_theme(11) else ggplot2::theme_bw()
      }

      ## grid
      if (gridOff == TRUE) {
        p <- p + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())
      }

      p <- p + geom_hline(yintercept = 0, colour = lcolor[1], linewidth = lwidth[1], linetype = ltype[1])
      if (show.average) p <- p + geom_hline(yintercept = att.avg.use, color = heterogeneous.lcolor, linewidth = 0.8, linetype = "dashed")
      if (use_loess) {
        p <- p + geom_ribbon(aes(x = X.vec, ymin = y_hat_lower, ymax = y_hat_upper), color = heterogeneous.cicolor, fill = heterogeneous.cicolor, alpha = 0.5, linewidth = 0, na.rm = band.boot)
        p <- p + geom_line(aes(x = X.vec, y = y_hat), color = heterogeneous.color, linewidth = 1.1)
      } else if (isTRUE(show.points)) {
        p <- p + geom_point(aes(y = .data$eff.vec), color = heterogeneous.color, alpha = 0.7, size = 1.2)
      }

      ## title
      if (is.null(main) == TRUE) {
        p <- p + ggtitle(maintext)
      } else if (main != "") {
        p <- p + ggtitle(main)
      }

      ## axis limits (set together; see note above)
      if (is.null(ylim) == FALSE || is.null(xlim) == FALSE) {
        p <- p + coord_cartesian(xlim = xlim, ylim = ylim)
      }

      if (show.count == TRUE) {
        current_plot_yrange <- NULL
        if (!is.null(ylim)) {
          current_plot_yrange <- ylim
        } else {
          gb <- ggplot_build(p)
          current_plot_yrange <- gb$layout$panel_scales_y[[1]]$range$range
        }
        count_bar_space_prop <- if (publication_recipe) 0.32 else 0.20
        count_bar_space_height <- (current_plot_yrange[2] - current_plot_yrange[1]) * count_bar_space_prop
        actual_rect_length <- count_bar_space_height * if (publication_recipe) 0.5 else 0.8
        rect_min_val <- if (!is.null(ylim)) ylim[1] else current_plot_yrange[1] - count_bar_space_height

        X.vec.for.hist <- X.vec
        if (!is.null(xlim)) {
          X.vec.for.hist <- X.vec.for.hist[which(X.vec.for.hist >= min(xlim) & X.vec.for.hist <= max(xlim))]
        }
        if (length(na.omit(X.vec.for.hist)) > 0) {
          breaks <- pretty(range(X.vec.for.hist, na.rm = TRUE), n = 50)
          h <- hist(X.vec.for.hist, breaks = breaks, plot = FALSE)
          bin_xmin <- h$breaks[-length(h$breaks)]
          bin_xmax <- h$breaks[-1]
          counts <- h$counts
          ymax_scaled <- rect_min_val + actual_rect_length * counts / max(counts, na.rm = TRUE)
          data.toplot <- cbind.data.frame(
            xmin = bin_xmin,
            xmax = bin_xmax,
            ymin = rep(rect_min_val, length(counts)),
            ymax = ymax_scaled
          )
          max_idx <- which.max(counts)
          max_count_pos <- (bin_xmin[max_idx] + bin_xmax[max_idx]) / 2
          p <- p + geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            data = data.toplot, inherit.aes = FALSE,
            fill = count.color, linewidth = 0.3, alpha = count.alpha, color = count.outline.color
          )
          p <- p + annotate("text",
            x = max_count_pos,
            y = max(data.toplot$ymax) + 0.12 * count_bar_space_height,
            label = max(counts, na.rm = TRUE), size = cex.text * 0.8, hjust = 0.5
          )
          if (is.null(ylim)) {
            final_yrange_min <- min(current_plot_yrange[1], rect_min_val)
            final_yrange_max <- current_plot_yrange[2]
            # Preserve xlim if it was supplied; otherwise the new coord would drop it.
            p <- p + coord_cartesian(xlim = xlim, ylim = c(final_yrange_min, final_yrange_max))
          }
        }
      }
    }
 
    if (average.label && is.finite(att.avg.use)) {
      p <- p + annotate("text", x = -Inf, y = Inf,
        label = sprintf("Mean estimate = %.3g", att.avg.use),
        hjust = -0.05, vjust = 1.4, size = cex.text, colour = "black")
    }

    p <- p + theme(
      legend.text = element_text(margin = margin(r = 10, unit = "pt"), size = cex.legend),
      legend.position = legend.pos,
      legend.background = element_rect(fill = "transparent", colour = NA),
      axis.title = element_text(size = cex.lab),
      axis.title.x = element_text(margin = margin(t = 8, r = 0, b = 0, l = 0)),
      axis.title.y = element_text(margin = margin(t = 0, r = 0, b = 0, l = 0)),
      axis.text = element_text(color = "black", size = cex.axis),
      axis.text.x = element_text(size = cex.axis, angle = angle, hjust = x.h, vjust = x.v),
      axis.text.y = element_text(size = cex.axis),
      plot.title = element_text(size = cex.main, hjust = if (use_modern_recipe) 0 else 0.5, face = if (use_modern_recipe) "plain" else "bold", margin = margin(10, 0, 10, 0)),
      plot.margin = margin(15, 5.5, 5.5, 5.5, "pt")
    )

    if (isTRUE(return.data)) {
      plot_data <- list()
      if (exists("data_disc", inherits = FALSE)) {
        tmp <- as.data.frame(data_disc)
        tmp$se <- as.numeric(level_se)
        tmp$n_draws <- if (band.boot) bb$n_draws else NA_integer_
        tmp$interval <- if (band.boot) "bootstrap" else "cell"
        tmp$plot_type <- "heterogeneous"
        plot_data$discrete <- tmp
      }
      if (exists("data_counts", inherits = FALSE)) {
        tmp <- as.data.frame(data_counts)
        tmp$plot_type <- "heterogeneous"
        plot_data$count_bars <- tmp
      }
      if (exists("y_se", inherits = FALSE)) {
        tmp <- data.frame(x = df_hte$X.vec, fit = df_hte$y_hat,
                          lower = df_hte$y_hat_lower, upper = df_hte$y_hat_upper,
                          se = y_se,
                          n_draws = if (band.boot) bb$n_draws else NA_integer_,
                          interval = if (band.boot) "bootstrap" else "cell")
        tmp$plot_type <- "heterogeneous"
        plot_data$smooth <- tmp
      }
      if (exists("data.toplot", inherits = FALSE) && is.data.frame(data.toplot) && nrow(data.toplot) > 0) {
        tmp <- as.data.frame(data.toplot)
        tmp$plot_type <- "heterogeneous"
        plot_data$hist_rects <- tmp
      }
      return(finalize_plot_return(p, data = plot_data, test.out = test.out))
    }
  }

  if (type == "box") {
    if (is.null(xlab) == TRUE) {
      xlab <- index[2]
    } else if (xlab == "") {
      xlab <- NULL
    }
    if (is.null(ylab) == TRUE) {
      ylab <- "Estimated Treatment Effects"
    } else if (ylab == "") {
      ylab <- NULL
    }
    if (is.null(main) == TRUE) {
      main <- maintext
    } else if (main == "") {
      main <- NULL
    }

    p <- ggplot()
    ## xlab and ylab
    p <- p + xlab(xlab) + ylab(ylab)

    ## theme
    if (theme.bw == TRUE) {
      p <- p + if (use_modern_recipe) .modern_theme(11) else ggplot2::theme_bw()
    }

    ## title
    if (!is.null(main)) {
      p <- p + ggtitle(main)
    }

    ## grid
    if (gridOff == TRUE) {
      p <- p + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())
    }

    # horizontal 0 line
    p <- p + geom_hline(yintercept = 0, colour = lcolor[1], linewidth = lwidth[1], linetype = ltype[1])

    complete.index.eff <- which(!is.na(x$eff))
    complete.index.time <- which(!is.na(x$T.on))
    complete.index <- intersect(complete.index.eff, complete.index.time)
    eff.use <- x$eff[complete.index]
    time.use <- x$T.on[complete.index]
    id.mat <- rep(colnames(x$eff), each = dim(x$eff)[1])
    id.use <- id.mat[complete.index]
    data.toplot <- cbind.data.frame(time = time.use, id = id.use, eff = eff.use)
    data.count <- cbind.data.frame(time = x$time, count = x$count)

    if (start0 == TRUE) {
      data.toplot$time <- data.toplot$time - 1
      data.count$time <- data.count$time - 1
    }

    # Apply proportion-based x-range filtering (consistent with gap/equiv plots)
    if (is.null(xlim) && proportion > 0) {
      max_count_box <- max(data.count$count, na.rm = TRUE)
      if (is.finite(max_count_box) && max_count_box > 0) {
        keep_times <- data.count$time[data.count$count >= proportion * max_count_box]
        if (length(keep_times) > 0) {
          box_xlim <- range(keep_times)
          data.count <- data.count[data.count$time >= box_xlim[1] & data.count$time <= box_xlim[2], ]
          data.toplot <- data.toplot[data.toplot$time >= box_xlim[1] & data.toplot$time <= box_xlim[2], ]
        }
      }
    }

    if (!is.null(xlim)) {
      data.count <- data.count[which(data.count[, "time"] >= min(xlim) & data.count[, "time"] <= max(xlim)), ]
      data.toplot <- data.toplot[which(data.toplot[, "time"] >= min(xlim) & data.toplot[, "time"] <= max(xlim)), ]
    }


    data.use <- merge(data.toplot, data.count, by = "time")
    # print(data.use)

    if (length(ylim) != 0) {
      rect.length <- (ylim[2] - ylim[1]) / 5
      rect.min <- ylim[1]
    } else {
      rect.length <- (max(data.use[, "eff"], na.rm = TRUE) - min(data.use[, "eff"], na.rm = TRUE)) / 3
      rect.min <- min(data.use[, "eff"], na.rm = TRUE) - rect.length
    }

    box_count_threshold <- max(10, proportion * max(data.use$count, na.rm = TRUE))

    if (start0 == FALSE) {
      data.pre.1 <- data.use[which(data.use$time <= 0 & data.use$count >= box_count_threshold), ]
      data.pre.2 <- data.use[which(data.use$time <= 0 & data.use$count < box_count_threshold), ]
      data.post.1 <- data.use[which(data.use$time > 0 & data.use$count >= box_count_threshold), ]
      data.post.2 <- data.use[which(data.use$time > 0 & data.use$count < box_count_threshold), ]
    } else {
      data.pre.1 <- data.use[which(data.use$time < 0 & data.use$count >= box_count_threshold), ]
      data.pre.2 <- data.use[which(data.use$time < 0 & data.use$count < box_count_threshold), ]
      data.post.1 <- data.use[which(data.use$time >= 0 & data.use$count >= box_count_threshold), ]
      data.post.2 <- data.use[which(data.use$time >= 0 & data.use$count < box_count_threshold), ]
    }


    levels <- as.factor(as.character(data.count[, 1]))

    # Label thinning for x-axis when many levels
    n_levels <- length(levels)
    thin_labels <- NULL
    if (n_levels > 20 && is.null(xticklabels)) {
      thin_every <- ceiling(n_levels / 20)
      thin_labels <- as.character(levels)
      for (i in seq_along(thin_labels)) {
        if ((i - 1) %% thin_every != 0) {
          thin_labels[i] <- ""
        }
      }
    }

    # Auto-enable axis.adjust for box plots with many time periods
    if (n_levels > 15) {
      angle <- 45; x.v <- 1; x.h <- 1
    }

    data.pre.1$time <- as.character(data.pre.1$time)
    data.pre.2$time <- as.character(data.pre.2$time)
    data.post.1$time <- as.character(data.post.1$time)
    data.post.2$time <- as.character(data.post.2$time)
    data.pre.1$time <- factor(data.pre.1$time, levels = levels)
    data.pre.2$time <- factor(data.pre.2$time, levels = levels)
    data.post.1$time <- factor(data.post.1$time, levels = levels)
    data.post.2$time <- factor(data.post.2$time, levels = levels)

    p <- p + geom_boxplot(aes(x = .data$time, y = .data$eff),
      position = "dodge", alpha = 0.5,
      data = data.pre.1, fill = box.control,
      outlier.fill = box.control, outlier.size = 1.25,
      outlier.color = box.control,
    )
    p <- p + geom_boxplot(aes(x = .data$time, y = .data$eff),
      position = "dodge", alpha = 0.5,
      data = data.post.1, fill = box.treat, outlier.fill = box.treat,
      outlier.size = 1.25, outlier.color = box.treat,
    )

    p <- p + geom_point(aes(x = .data$time, y = .data$eff),
      data = data.post.2,
      color = box.treat, size = 1.25, alpha = 0.8
    )
    p <- p + geom_point(aes(x = .data$time, y = .data$eff),
      data = data.pre.2,
      color = box.control, size = 1.25, alpha = 0.8
    )

    if (show.count == TRUE & !(type == "gap" | type == "equiv")) {
      T.start <- c()
      T.end <- c()
      ymin <- c()
      ymax <- c()
      T.gap <- 1
      for (i in c(1:dim(data.count)[1])) {
        T.start <- c(T.start, data.count[i, 1] - 0.25 * T.gap - min(data.count[, 1]) + 1)
        T.end <- c(T.end, data.count[i, 1] + 0.25 * T.gap - min(data.count[, 1]) + 1)
        ymin <- c(ymin, rect.min)
        ymax <- c(ymax, rect.min + rect.length * data.count[i, 2] / max(data.count[, 2]))
      }
      data.toplot <- cbind.data.frame(
        xmin = T.start,
        xmax = T.end,
        ymin = ymin,
        ymax = ymax
      )
      max.count.pos <- data.count[which.max(data.count[, 2]), 1][1] - min(data.count[, 1]) + 1
      p <- p + geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
        data = data.toplot, inherit.aes = FALSE,
        fill = count.color, alpha = count.alpha, color = count.outline.color, linewidth = 0.2
      )
      p <- p + annotate("text",
        x = max.count.pos - 0.02 * T.gap,
        y = max(data.toplot$ymax) + 0.1 * rect.length,
        label = max(data.count[, 2]), size = cex.text * 0.7, hjust = 0.5
      )
    }

    ## ylim
    if (is.null(ylim) == FALSE) {
      p <- p + coord_cartesian(ylim = ylim)
    }

    p <- p + theme(
      legend.text = element_text(margin = margin(r = 10, unit = "pt"), size = cex.legend),
      legend.position = legend.pos,
      legend.background = element_rect(fill = "transparent", colour = NA),
      axis.title = element_text(size = cex.lab),
      axis.title.x = element_text(margin = margin(t = 8, r = 0, b = 0, l = 0)),
      axis.title.y = element_text(margin = margin(t = 0, r = 0, b = 0, l = 0)),
      axis.text = element_text(color = "black", size = cex.axis),
      axis.text.x = element_text(size = cex.axis, angle = angle, hjust = x.h, vjust = x.v),
      axis.text.y = element_text(size = cex.axis),
      plot.title = element_text(size = cex.main, hjust = if (use_modern_recipe) 0 else 0.5, face = if (use_modern_recipe) "plain" else "bold", margin = margin(10, 0, 10, 0)),
      plot.margin = margin(15, 5.5, 5.5, 5.5, "pt")
    )

    if (is.null(xticklabels) == FALSE) {
      xticklabels.all <- ggplot_build(p)$layout$panel_params[[1]]$x$breaks
      labels <- c()
      for (xticklabel.all in xticklabels.all) {
        if (xticklabel.all %in% xticklabels) {
          labels <- c(labels, xticklabel.all)
        } else {
          labels <- c(labels, "")
        }
      }
      p <- p + scale_x_discrete(limits = levels, breaks = xticklabels.all, labels = labels)
    } else if (!is.null(thin_labels) && n_levels > 20) {
      p <- p + scale_x_discrete(limits = levels, labels = thin_labels)
    } else {
      p <- p + scale_x_discrete(limits = levels)
    }

    if (isTRUE(return.data)) {
      plot_data <- data.use
      if (isTRUE(start0)) {
        period_group <- ifelse(plot_data$time < 0, "pre", "post")
      } else {
        period_group <- ifelse(plot_data$time <= 0, "pre", "post")
      }
      count_group <- ifelse(plot_data$count >= box_count_threshold, "high_count", "low_count")
      plot_data$period_group <- period_group
      plot_data$count_group <- count_group
      plot_data$group <- paste(period_group, count_group, sep = "_")
      plot_data$plot_type <- "box"
      return(finalize_plot_return(p, data = plot_data, test.out = test.out))
    }
  }

  if (type == "status") {
    if (is.null(xlab) == TRUE) {
      xlab <- index[2]
    } else if (xlab == "") {
      xlab <- NULL
    }
    if (is.null(ylab) == TRUE) {
      ylab <- index[1]
    } else if (ylab == "") {
      ylab <- NULL
    }
    if (is.null(main) == TRUE) {
      main <- "Treatment Status"
    } else if (main == "") {
      main <- NULL
    }

    m <- obs.missing
    m <- as.matrix(m[show, which(colnames(m) %in% id)])

    all <- unique(c(m))
    col <- col2 <- breaks <- label <- NULL

    if (1 %in% all) {
      col <- c(col, status.treat.color)
      col2 <- c(col2, "1" = NA)
      breaks <- c(breaks, 1)
      label <- c(label, "Under Treatment")
    }
    if (2 %in% all) {
      col <- c(col, status.control.color)
      col2 <- c(col2, "2" = NA)
      breaks <- c(breaks, 2)
      label <- c(label, "Under Control")
    }
    if (3 %in% all) {
      col <- c(col, status.missing.color)
      col2 <- c(col2, "3" = NA)
      breaks <- c(breaks, 3)
      label <- c(label, "Missing")
    }
    if (4 %in% all) {
      col <- c(col, status.removed.color)
      col2 <- c(col2, "4" = NA)
      breaks <- c(breaks, 4)
      label <- c(label, "Removed")
    }
    if (5 %in% all) {
      col2 <- c(col2, "5" = NA)
      breaks <- c(breaks, 5)
      if (placeboTest == TRUE) {
        col <- c(col, status.placebo.color)
        label <- c(label, "Placebo Tests")
      } else if (carryoverTest == TRUE) {
        col <- c(col, status.carryover.color)
        label <- c(label, "Carryover Tests")
      }
    }
    if (6 %in% all) {
      col <- c(col, status.carryover.rm.color)
      col2 <- c(col2, "6" = NA)
      breaks <- c(breaks, 6)
      label <- c(label, "Carryover Removed")
    }
    if (7 %in% all) {
      col <- c(col, status.balanced.post.color)
      col2 <- c(col2, "7" = NA)
      breaks <- c(breaks, 7)
      label <- c(label, "Balanced Sample: Post")
    }
    if (8 %in% all) {
      col <- c(col, status.balanced.pre.color)
      col2 <- c(col2, "8" = NA)
      breaks <- c(breaks, 8)
      label <- c(label, "Balanced Sample: Pre")
    }

    TT <- dim(m)[1]
    N <- dim(m)[2]
    units <- rep(rev(1:N), each = TT)
    period <- rep(1:TT, N)
    res <- c(m)
    data <- cbind.data.frame(units = units, period = period, res = res)
    data[, "res"] <- as.factor(data[, "res"])

    ## check if N >= 200
    if (dim(m)[2] >= 200) {
      if (axis.lab == "both") {
        axis.lab <- "time"
      } else if (axis.lab == "unit") {
        axis.lab <- "off"
      }
    }

    ## labels
    N.b <- 1:N
    if (axis.lab == "both") {
      if (length(axis.lab.gap) == 2) {
        x.gap <- axis.lab.gap[1]
        y.gap <- axis.lab.gap[2]
      } else {
        x.gap <- y.gap <- axis.lab.gap[1]
      }
    } else {
      x.gap <- y.gap <- axis.lab.gap[1]
    }

    if (x.gap != 0) {
      T.b <- seq(from = 1, to = length(show), by = (x.gap + 1))
    } else if (length(show) > 20) {
      ## Auto-thin x-axis labels when many time periods to avoid overlap
      thin_step <- ceiling(length(show) / 20)
      T.b <- seq(from = 1, to = length(show), by = thin_step)
    }
    if (y.gap != 0) {
      N.b <- seq(from = N, to = 1, by = -(y.gap + 1))
    }
    id <- rev(id)

    p <- ggplot(data, aes(
      x = period, y = units,
      fill = res
    ))

    if (gridOff == FALSE) {
      p <- p + geom_tile(colour = status.background.color, linewidth = 0.05)
    } else {
      p <- p + geom_tile()
    }

    p <- p +
      labs(
        x = xlab, y = ylab,
        title = main
      ) +
      (if (use_modern_recipe) .modern_theme(11) else ggplot2::theme_bw()) +
      scale_fill_manual(NA, breaks = breaks, values = col, labels = label)

    # if(4%in%all) {
    #    p <- p + geom_point(aes(colour=res),size=0.5)
    #    p <- p + scale_color_manual(NA, breaks=breaks,
    #                                values=col2, labels=label)
    # }

    p <- p +
      theme(
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(fill = NA, color = status.background.color, linewidth = 0.5, linetype = "solid"),
        axis.line = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_text(size = cex.lab),
        axis.title.x = element_text(margin = margin(t = 8, r = 0, b = 0, l = 0)),
        axis.title.y = element_text(margin = margin(t = 0, r = 8, b = 0, l = 0)),
        axis.text = element_text(color = "black", size = cex.axis),
        axis.text.x = element_text(size = cex.axis, angle = angle, hjust = x.h, vjust = x.v),
        axis.text.y = element_text(size = cex.axis),
        ## Modern: white plot background instead of the legacy gray90.
        plot.background = element_rect(fill = if (use_modern_recipe) "white" else status.background.color),
        legend.background = element_rect(fill = if (use_modern_recipe) "white" else status.background.color),
        legend.position = legend.pos,
        legend.margin = margin(0, 5, 5, 0),
        legend.text = element_text(margin = margin(r = 10, unit = "pt"), size = cex.legend),
        legend.title = element_blank(),
        plot.title = element_text(size = cex.main, hjust = if (use_modern_recipe) 0 else 0.5, face = if (use_modern_recipe) "plain" else "bold", margin = margin(8, 0, 8, 0))
      )

    if (is.null(xticklabels) == FALSE) {
      xticks <- c()
      for (xticklabel in xticklabels) {
        xticks <- c(xticks, which(time.label == xticklabel))
      }
    } else {
      xticks <- T.b
    }

    if (is.null(yticklabels) == FALSE) {
      yticks <- c()
      for (yticklabel in yticklabels) {
        yticks <- c(yticks, which(id == yticklabel))
      }
    } else {
      yticks <- N.b
    }

    if (axis.lab == "both") {
      p <- p + scale_x_continuous(expand = c(0, 0), breaks = xticks, labels = time.label[xticks]) +
        scale_y_continuous(expand = c(0, 0), breaks = yticks, labels = id[yticks])
    } else if (axis.lab == "unit") {
      p <- p + scale_x_continuous(expand = c(0, 0), breaks = xticks, labels = NULL) +
        scale_y_continuous(expand = c(0, 0), breaks = yticks, labels = id[yticks])
    } else if (axis.lab == "time") {
      p <- p + scale_x_continuous(expand = c(0, 0), breaks = xticks, labels = time.label[xticks]) +
        scale_y_continuous(expand = c(0, 0), breaks = yticks, labels = NULL)
    } else if (axis.lab == "off") {
      p <- p + scale_x_continuous(expand = c(0, 0), breaks = 1:length(show), labels = NULL) +
        scale_y_continuous(expand = c(0, 0), breaks = 1:N, labels = NULL)
    }

    if (length(all) >= 3) {
      p <- p + guides(fill = guide_legend(nrow = 2, byrow = TRUE))
    }

    if (isTRUE(return.data)) {
      data$plot_type <- "status"
      return(finalize_plot_return(p, data = data, test.out = test.out))
    }
  } else if (type == "sens") {
    # Determine plot-specific variables based on the 'restrict' option
    sens_data_obj <- NULL
    x_var_name <- NULL
    default_xlab_val <- NULL

    if (restrict == "rm") {
      if (is.null(x$sensitivity.rm) || is.null(x$sensitivity.rm$results) || is.null(x$sensitivity.rm$original)) {
        stop("No sensitivity results found in x$sensitivity.rm. Required for restrict = 'rm'.")
      }
      sens_data_obj <- x$sensitivity.rm
      x_var_name <- "Mbar"
      default_xlab_val <- expression(bar(M))
    } else if (restrict == "sm") {
      if (is.null(x$sensitivity.smooth) || is.null(x$sensitivity.smooth$results) || is.null(x$sensitivity.smooth$original)) {
        stop("No sensitivity results found in x$sensitivity.smooth. Required for restrict = 'sm'.")
      }
      sens_data_obj <- x$sensitivity.smooth
      x_var_name <- "M"
      default_xlab_val <- "M"
    }

    # Prepare data for plotting
    data_original <- sens_data_obj$original
    data_results <- sens_data_obj$results

    # Assign a default x-axis position for the original estimate to plot it left of zero
    if (!(x_var_name %in% colnames(data_original))) {
      data_original[[x_var_name]] <- -0.05
    }

    # Validate required columns
    if (!all(c("lb", "ub") %in% colnames(data_original))) {
      stop("Original sensitivity data requires 'lb' and 'ub' columns.")
    }
    if (!all(c(x_var_name, "lb", "ub") %in% colnames(data_results))) {
      stop(paste("Sensitivity results data requires '", x_var_name, "', 'lb', and 'ub' columns."))
    }

    # Assign color groups and combine into a single data frame
    data_original$color_group <- "Original"
    data_results$color_group <- "Robust Confidence Set"
    data_combined <- rbind(data_original, data_results)

    # --- Handle Plot Labels and Title ---
    # Use user-provided 'main' or set a default title
    maintext <- if (is.null(main)) "Smoothness Restriction Sensitivity Analysis" else main

    # Use user-provided 'xlab' or set a default based on 'restrict'
    xlab_final <- if (is.null(xlab)) default_xlab_val else xlab

    # Use user-provided 'ylab' or set a default
    ylab_final <- if (is.null(ylab)) "Treatment Effect" else ylab

    # --- Create the Plot ---
    p <- ggplot(data_combined, aes(x = .data[[x_var_name]]))

    if (theme.bw == TRUE) {
      p <- p + if (use_modern_recipe) .modern_theme(11) else ggplot2::theme_bw()
    }
    if (gridOff == TRUE) {
      p <- p + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())
    }

    p <- p + geom_hline(yintercept = 0, color = lcolor[1], linewidth = lwidth[1], linetype = ltype[1]) +
      geom_errorbar(
        aes(ymin = .data$lb, ymax = .data$ub, color = .data$color_group),
        width = 0.02, # Width of error bar caps
        linewidth = 1
      ) +
      scale_color_manual(values = c("Original" = sens.original.color, "Robust Confidence Set" = sens.colors[1])) +
      labs(
        x = xlab_final,
        y = ylab_final
      )

    # Add title only if it's not an empty string
    if (!is.null(maintext) && maintext != "") {
      p <- p + ggtitle(maintext)
    }

    # --- Apply Consistent Theming ---
    p <- p + theme(
      legend.title = element_blank(),
      legend.position = "inside",
      legend.position.inside = c(0.02, 0.98),
      legend.justification = c("left", "top"),
      legend.background = element_rect(fill = "transparent", colour = NA),
      legend.text = element_text(size = cex.legend),
      axis.title = element_text(size = cex.lab),
      axis.text = element_text(size = cex.axis),
      plot.title = element_text(
        size = cex.main,
        hjust = if (use_modern_recipe) 0 else 0.5,
        face = if (use_modern_recipe) "plain" else "bold",
      )
    )

    if (isTRUE(return.data)) {
      plot_data <- as.data.frame(data_combined)
      plot_data$plot_type <- "sens"
      return(finalize_plot_return(p, data = plot_data, test.out = test.out))
    }
  } else if (type == "sens_es") {
    if (restrict == "rm") {
      if (is.null(x$sensitivity.rm) || is.null(x$sensitivity.rm$periods)) {
        stop("No period-by-period Smoothness data found in x$sensitivity.rm$periods.")
      }

      dte_output <- x$sensitivity.rm$periods
      required_cols <- c("lb", "ub", "postPeriod", "Mbar")
      if (!all(required_cols %in% names(dte_output))) {
        stop("sensitivity.rm$periods is missing one of: 'lb','ub','postPeriod','Mbar'.")
      }

      # Reorder the data so that higher values of Mbar are plotted first.
      dte_output <- dte_output[order(dte_output$Mbar, decreasing = TRUE), ]

      # Build base ES plot
      fect.output.p <- as.data.frame(x$est.att)
      fect.output.p$Time <- as.numeric(rownames(fect.output.p))
      if (is.null(ylim)) {
        ylim <- c(
          min(c(fect.output.p$CI.lower, dte_output$lb)) * 1.3,
          max(c(fect.output.p$CI.upper, dte_output$ub)) * 1.3
        )
      }
      plot_data_sens_es <- NULL
      if (isTRUE(return.data)) {
        att_df <- as.data.frame(fect.output.p)
        att_df$plot_type <- "sens_es"
        att_df$restrict <- restrict

        bounds_df <- as.data.frame(dte_output)
        bounds_df$plot_type <- "sens_es"
        bounds_df$restrict <- restrict

        plot_data_sens_es <- list(att = att_df, bounds = bounds_df)
      }
      p <- esplot(
        fect.output.p,
        Period = "Time",
        Estimate = "ATT",
        SE = "S.E.",
        CI.lower = "CI.lower",
        CI.upper = "CI.upper",
        Count = "count",
        show.count = show.count,
        proportion = proportion,
        show.points = show.points,
        ci.outline = ci.outline,
        connected = connected,
        color = color, pre.color = pre.color, post.color = post.color,
        count.color = count.color,
        count.alpha = count.alpha,
        count.outline.color = count.outline.color,
        highlight.periods = if ("placebo" %in% highlight.types) x$placebo.period[1]:x$placebo.period[2] else NULL,
        highlight.colors = if ("placebo" %in% highlight.types) rep(placebo.color, x$placebo.period[2] - x$placebo.period[1] + 1) else NULL,
        highlight.fill = highlight.fill,
        xlab = xlab,
        ylab = ylab,
        main = main,
        fill.gap = FALSE,
        lcolor = lcolor,
        lwidth = lwidth,
        ltype = ltype,
        cex.main = cex.main,
        cex.axis = cex.axis,
        cex.lab = cex.lab,
        cex.text = cex.text,
        axis.adjust = axis.adjust,
        xlim = xlim,
        ylim = ylim,
        gridOff = gridOff,
        start0 = start0,
        est.lwidth = est.lwidth,
        theme.bw = theme.bw,
        legacy.style = legacy.style,
        preset = if (publication_recipe) "publication" else NULL,
        est.pointsize = est.pointsize,
        stats = if (exists("stats_values")) stats_values else NULL,
        stats.labs = if (exists("stats_labels")) stats_labels else NULL,
        stats.pos = stats.pos,
        xangle = xangle,
        yangle = yangle,
        xbreaks = xbreaks,
        ybreaks = ybreaks,
        legendOff = legendOff,
        cex.legend = cex.legend
      )

      mbar_levels <- sort(unique(dte_output$Mbar))
      n_colors <- length(mbar_levels)
      final_palette <- sens.colors[1:min(n_colors, length(sens.colors))]
      p <- p +
        geom_linerange(
          aes(x = .data$postPeriod + 0.2, ymin = .data$lb, ymax = .data$ub, color = factor(.data$Mbar, levels = mbar_levels)),
          data = dte_output,
          linewidth = 1, inherit.aes = FALSE
        ) +
        scale_color_manual(name = "Mbar", values = setNames(final_palette, mbar_levels)) +
        guides(color = guide_legend(title = expression(bar(M)))) +
        theme(
          legend.position = "inside",
          legend.position.inside = c(0.02, 0.98),
          legend.justification = c("left", "top")
        )

      if (isTRUE(return.data)) {
        return(finalize_plot_return(p, data = plot_data_sens_es, test.out = test.out))
      }
    } else if (restrict == "sm") {
      if (is.null(x$sensitivity.smooth) || is.null(x$sensitivity.smooth$periods)) {
        stop("No period-by-period Smoothness data found in x$sensitivity.smooth$periods.")
      }

      dte_output <- x$sensitivity.smooth$periods
      required_cols <- c("lb", "ub", "postPeriod", "M")
      if (!all(required_cols %in% names(dte_output))) {
        stop("sensitivity.smooth$periods is missing one of: 'lb','ub','postPeriod','M'.")
      }

      # Reorder the data so that higher values of M are plotted first.
      dte_output <- dte_output[order(dte_output$M, decreasing = TRUE), ]

      # Build base ES plot
      fect.output.p <- as.data.frame(x$est.att)
      fect.output.p$Time <- as.numeric(rownames(fect.output.p))
      if (is.null(ylim)) {
        ylim <- c(
          min(c(fect.output.p$CI.lower, dte_output$lb)) * 1.3,
          max(c(fect.output.p$CI.upper, dte_output$ub)) * 1.3
        )
      }
      plot_data_sens_es <- NULL
      if (isTRUE(return.data)) {
        att_df <- as.data.frame(fect.output.p)
        att_df$plot_type <- "sens_es"
        att_df$restrict <- restrict

        bounds_df <- as.data.frame(dte_output)
        bounds_df$plot_type <- "sens_es"
        bounds_df$restrict <- restrict

        plot_data_sens_es <- list(att = att_df, bounds = bounds_df)
      }
      p <- esplot(
        fect.output.p,
        Period = "Time",
        Estimate = "ATT",
        SE = "S.E.",
        CI.lower = "CI.lower",
        CI.upper = "CI.upper",
        Count = "count",
        show.count = show.count,
        proportion = proportion,
        show.points = show.points,
        ci.outline = ci.outline,
        connected = connected,
        color = color, pre.color = pre.color, post.color = post.color,
        count.color = count.color,
        count.alpha = count.alpha,
        count.outline.color = count.outline.color,
        highlight.periods = if ("placebo" %in% highlight.types) x$placebo.period[1]:x$placebo.period[2] else NULL,
        highlight.colors = if ("placebo" %in% highlight.types) rep(placebo.color, x$placebo.period[2] - x$placebo.period[1] + 1) else NULL,
        highlight.fill = highlight.fill,
        xlab = xlab,
        ylab = ylab,
        main = main,
        xlim = xlim,
        ylim = ylim,
        gridOff = gridOff,
        fill.gap = FALSE,
        lcolor = lcolor,
        lwidth = lwidth,
        ltype = ltype,
        cex.main = cex.main,
        cex.axis = cex.axis,
        cex.lab = cex.lab,
        cex.text = cex.text,
        axis.adjust = axis.adjust,
        start0 = start0,
        theme.bw = theme.bw,
        legacy.style = legacy.style,
        preset = if (publication_recipe) "publication" else NULL,
        est.lwidth = est.lwidth,
        est.pointsize = est.pointsize,
        stats = if (exists("stats_values")) stats_values else NULL,
        stats.labs = if (exists("stats_labels")) stats_labels else NULL,
        stats.pos = stats.pos,
        xangle = xangle,
        yangle = yangle,
        xbreaks = xbreaks,
        ybreaks = ybreaks,
        legendOff = legendOff,
        cex.legend = cex.legend
      )

      m_levels <- sort(unique(dte_output$M))
      n_colors <- length(m_levels)
      final_palette <- sens.colors[1:min(n_colors, length(sens.colors))]
      p <- p +
        geom_linerange(
          aes(x = .data$postPeriod + 0.2, ymin = .data$lb, ymax = .data$ub, color = factor(.data$M, levels = m_levels)),
          data = dte_output,
          linewidth = 1, inherit.aes = FALSE
        ) +
        scale_color_manual(name = "M", values = setNames(final_palette, m_levels)) +
        guides(color = guide_legend(title = "M")) +
        theme(
          legend.position = "inside",
          legend.position.inside = c(0.02, 0.98),
          legend.justification = c("left", "top")
        )

      if (isTRUE(return.data)) {
        return(finalize_plot_return(p, data = plot_data_sens_es, test.out = test.out))
      }
    }
  } else if (type == "cumul") {
    if (is.null(x$effect.est.att)) {
      stop("No period-by-period cumulative ATT data found in x$est.eff.")
    }
    if (is.null(main)) {
      main <- "Estimated Cumulative Treatment Effects"
    }
    plot_data_cumul <- NULL
    if (isTRUE(return.data)) {
      plot_data_cumul <- as.data.frame(x$effect.est.att)
      plot_data_cumul$plot_type <- "cumul"
    }
    p <- esplot(
      x$effect.est.att,
      Estimate = "ATT",
      SE = "S.E.",
      CI.lower = "CI.lower",
      CI.upper = "CI.upper",
      main = main,
      xlab = xlab,
      ylab = ylab,
      xlim = xlim,
      ylim = ylim,
      fill.gap = FALSE,
      lcolor = lcolor,
      lwidth = lwidth,
      ltype = ltype,
      cex.main = cex.main,
      cex.axis = cex.axis,
      cex.lab = cex.lab,
      cex.text = cex.text,
      show.points = show.points,
      ci.outline = ci.outline,
      axis.adjust = axis.adjust,
      Count = "count",
      show.count = show.count,
      proportion = proportion,
      est.pointsize = est.pointsize,
      est.lwidth = est.lwidth,
      color = color, pre.color = pre.color, post.color = post.color,
      count.color = count.color,
      count.alpha = count.alpha,
      count.outline.color = count.outline.color,
      theme.bw = theme.bw,
      legacy.style = legacy.style,
        preset = if (publication_recipe) "publication" else NULL,
      connected = connected,
      only.post = TRUE,
      gridOff = gridOff,
      start0 = start0,
      xangle = xangle,
      yangle = yangle,
      xbreaks = xbreaks,
      ybreaks = ybreaks,
      legendOff = legendOff,
      cex.legend = cex.legend
    )
    if (isTRUE(return.data)) {
      return(finalize_plot_return(p, data = plot_data_cumul, test.out = test.out))
    }
  }

  if (!is.null(xbreaks)) {
    p <- p + scale_x_continuous(breaks = xbreaks)
  }

  if (!is.null(ybreaks)) {
    p <- p + scale_y_continuous(breaks = ybreaks)
  }

  if (!is.null(xangle)) {
    p <- p + theme(axis.text.x = element_text(angle = xangle))
  }

  if (!is.null(yangle)) {
    p <- p + theme(axis.text.y = element_text(angle = yangle))
  }

  # Return value is unified via finalize_plot_return():
  # - default: ggplot
  # - return.test=TRUE: list(p=..., test.out=...)
  # - return.data=TRUE: list(p=..., data=..., [test.out])
  return(finalize_plot_return(p, data = NULL, test.out = test.out))
}


## Internal: names of the covariates whose values are in `X.arr`, the array
## stored in the fit, in the array's order. A covariate that fect() dropped
## stays in fit$X, with an NA coefficient, but is not in the array.
.fect_stored_covariates <- function(fit, X.arr) {
  nm <- fit$X
  if (length(nm) != dim(X.arr)[3]) nm <- nm[!is.na(as.vector(fit$beta))]
  if (length(nm) != dim(X.arr)[3]) {
    stop("Cannot match the names of the covariates to the values stored in the fit.\n")
  }
  nm
}

## Internal: position of covariate `name` in the stored array.
.fect_covariate_index <- function(fit, X.arr, name) {
  k <- match(name, .fect_stored_covariates(fit, X.arr))
  if (is.na(k)) {
    stop("\"", name, "\" was dropped from the model because its coefficient could not be ",
         "estimated, so the fit does not store its values.\n", call. = FALSE)
  }
  k
}


## Internal: pointwise 95% intervals for the covariate plot from the fit's
## stored replicates (fit$eff.boot).
##
## `cells` is the TT x N mask of the plotted cells, `m` the covariate in every
## cell of the panel, `at` the covariate values where the plot has an estimate
## and `est` those estimates. In each replicate the plot's own summary (the
## loess curve, or the mean at each level) is computed again from that
## replicate's cells, a unit drawn twice counting twice, and read at `at`.
## The interval is `est` plus and minus 1.96 standard errors: the standard
## deviation over the replicates, or the jackknife formula of jackknifed().
## A curve is not extended beyond a replicate's own covariate range, so
## `n_draws` can be smaller near the ends; a point found in fewer than half of
## the replicates has no interval.
.hte_boot_interval <- function(fit, cells, m, at, est, smooth) {
  B <- dim(fit$eff.boot)[3]
  n <- s1 <- s2 <- numeric(length(at))
  for (b in seq_len(B)) {
    rc <- .po_replicate_cells(fit, cells, b)
    ## a replicate without the effect of a plotted cell gives no curve
    if (any(rc$lost)) next
    xb <- m[rc$orig]
    ok <- is.finite(xb) & is.finite(rc$eff)
    xb <- xb[ok]
    yb <- rc$eff[ok]
    v <- if (smooth) {
      ## statistics = "none" skips the standard errors; the curve is the same
      tryCatch(suppressWarnings(as.numeric(stats::predict(
        stats::loess(yb ~ xb, control = stats::loess.control(statistics = "none")),
        newdata = data.frame(xb = at)
      ))), error = function(e) rep(NA_real_, length(at)))
    } else {
      as.numeric(tapply(yb, factor(match(xb, at), levels = seq_along(at)), mean))
    }
    ## deviations from the estimate, so that the sums stay accurate
    d <- v - est
    ok <- is.finite(d)
    n[ok] <- n[ok] + 1
    s1[ok] <- s1[ok] + d[ok]
    s2[ok] <- s2[ok] + d[ok]^2
  }
  se <- rep(NA_real_, length(at))
  k <- n >= 2
  se[k] <- sqrt(pmax(s2[k] - s1[k]^2 / n[k], 0) / (n[k] - 1))
  if (identical(fit$vartype, "jackknife")) {
    se <- (B - 1) * se / sqrt(n)
  }
  half <- stats::qnorm(0.975) * ifelse(n < B / 2, NA_real_, se)
  data.frame(se = se, lower = est - half, upper = est + half,
             n_draws = as.integer(n))
}
