## Plots for the moderation tools (2.5.3): the parallel bias plot and the
## moderator-curve plot. Look follows plot.fect()'s modern theme.

.MOD_POST <- "#2B6CB0"   # post-treatment estimates (blue)
.MOD_BLOCK <- "#E07A2B"  # held-out block (orange)
.MOD_SINGLE <- "grey45"  # single held-out periods

#' Parallel bias plot
#'
#' Draws the held-out differences (or slopes) of a \code{fect_pb} object by
#' event time: the last \code{k} pre-treatment periods held out together
#' (orange), the earlier periods held out one at a time (grey) and the
#' post-treatment contrasts from the full first stage (blue), with
#' percentile (bootstrap) or normal (jackknife) intervals. The joint Wald test's p-value is printed in the
#' corner.
#'
#' @param x a \code{fect_pb} object.
#' @param xlim range of event times to show.
#' @param ylim range of the y-axis.
#' @param xlab,ylab,main axis labels and title.
#' @param show.wald logical; print the Wald test's p-value.
#' @param base.size base font size.
#' @param ... ignored.
#' @return A ggplot object (invisibly drawn when printed).
#' @export
plot.fect_pb <- function(x, xlim = NULL, ylim = NULL, xlab = NULL, ylab = NULL,
                         main = NULL, show.wald = TRUE, base.size = 11, ...) {
    d <- x$estimates
    if (!is.null(xlim)) d <- d[d$event.time >= xlim[1] & d$event.time <= xlim[2], ]
    d$type <- factor(d$type, levels = c("held-out (single)", "held-out (block)", "post-treatment"))
    cols <- c("held-out (single)" = .MOD_SINGLE, "held-out (block)" = .MOD_BLOCK,
              "post-treatment" = .MOD_POST)
    if (is.null(xlab)) xlab <- "Event time (s = 1: first treated period)"
    if (is.null(ylab)) ylab <- if (x$type == "continuous") {
        paste("Slope of gaps on", x$moderator)
    } else if (x$contrast == "nc") {
        "Target minus reweighted placebo gaps"
    } else paste0("Difference in mean gaps (", x$contrast.levels[2], " - ",
                  x$contrast.levels[1], ")")
    p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$event.time, y = .data$estimate,
                                         colour = .data$type)) +
        ggplot2::geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.4) +
        ggplot2::geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.4,
                            linetype = "dashed")
    if (any(is.finite(d$ci.lower))) {
        p <- p + ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$ci.lower, ymax = .data$ci.upper),
                                        width = 0, linewidth = 0.6, na.rm = TRUE)
    }
    p <- p + ggplot2::geom_point(size = 1.8, na.rm = TRUE) +
        ggplot2::scale_colour_manual(values = cols, name = NULL, drop = TRUE) +
        ggplot2::labs(x = xlab, y = ylab, title = main) +
        .modern_theme(base.size)
    if (!is.null(ylim)) p <- p + ggplot2::coord_cartesian(ylim = ylim)
    if (isTRUE(show.wald) && !is.null(x$wald) && is.finite(x$wald[["p"]])) {
        lab <- if (x$wald[["p"]] < 0.005) sprintf("Wald test (k = %d): p < 0.01", x$k) else
            sprintf("Wald test (k = %d): p = %.2f", x$k, x$wald[["p"]])
        p <- p + ggplot2::annotate("text", x = -Inf, y = Inf, label = lab, hjust = -0.05,
                                   vjust = 1.5, size = (base.size - 2) / ggplot2::.pt)
    }
    p
}

#' Plot effect modification estimates
#'
#' \code{type = "curve"} (continuous moderator) draws the moderator-curve
#' plot: the local-linear curve of post-treatment gaps on the moderator and
#' the curve of held-out gaps (the last \code{k} pre-treatment periods held
#' out together), each with pointwise (inner) and simultaneous (outer)
#' bands, and the moderator's distribution below each panel.
#' \code{type = "time"} (discrete moderator) draws each group's mean gap by
#' event time and their contrast.
#'
#' @param x a \code{fect_moderate} object.
#' @param type \code{"curve"} or \code{"time"}; default by moderator type.
#' @param xlab,ylab axis labels.
#' @param base.size base font size.
#' @param ... ignored.
#' @return For \code{"time"}, a ggplot object; for \code{"curve"}, the plot
#'   is drawn and a list of its ggplot parts is returned invisibly.
#' @export
plot.fect_moderate <- function(x, type = NULL, xlab = NULL, ylab = NULL,
                               base.size = 11, ...) {
    if (is.null(type)) type <- if (x$type == "continuous") "curve" else "time"
    type <- match.arg(type, c("curve", "time"))
    if (type == "curve") {
        if (x$type != "continuous" || is.null(x$curve)) {
            stop("type = \"curve\" needs a continuous moderator.", call. = FALSE)
        }
        return(invisible(.mod_plot_curve(x, xlab, ylab, base.size)))
    }
    if (x$type != "discrete") stop("type = \"time\" needs a discrete moderator.", call. = FALSE)
    d <- x$by.time
    d$panel <- ifelse(d$term == "contrast",
                      paste0("Contrast: ", x$contrast.levels[2], " - ", x$contrast.levels[1]),
                      "Mean gap by group")
    d$panel <- factor(d$panel, levels = unique(c("Mean gap by group", d$panel)))
    d$group <- ifelse(d$term == "contrast", "contrast", paste(x$moderator, "=", d$term))
    pal <- c(grDevices::hcl.colors(length(x$levels), "Dark 3"), "grey20")
    names(pal) <- c(paste(x$moderator, "=", x$levels), "contrast")
    if (is.null(xlab)) xlab <- "Event time (s = 1: first treated period)"
    if (is.null(ylab)) ylab <- "Gap (observed minus imputed)"
    pd <- ggplot2::position_dodge(width = 0.3)
    p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$event.time, y = .data$estimate,
                                         colour = .data$group)) +
        ggplot2::geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.4) +
        ggplot2::facet_wrap(~panel, scales = "free_y")
    if (any(is.finite(d$ci.lower))) {
        p <- p + ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$ci.lower, ymax = .data$ci.upper),
                                        width = 0, linewidth = 0.5, position = pd, na.rm = TRUE)
    }
    p + ggplot2::geom_point(size = 1.6, position = pd, na.rm = TRUE) +
        ggplot2::scale_colour_manual(values = pal, name = NULL) +
        ggplot2::labs(x = xlab, y = ylab) + .modern_theme(base.size)
}

.mod_plot_curve <- function(x, xlab, ylab, base.size) {
    cv <- x$curve
    if (is.null(xlab)) xlab <- x$moderator
    if (is.null(ylab)) ylab <- "Gap (observed minus imputed)"
    panels <- unique(cv$panel)
    rng <- range(c(cv$estimate, cv$ci.lower, cv$ci.upper, cv$band.lower, cv$band.upper, 0),
                 na.rm = TRUE)
    xr <- range(cv$moderator)
    mk <- function(pn) {
        d <- cv[cv$panel == pn, ]
        col <- if (pn == "held-out") .MOD_BLOCK else .MOD_POST
        ttl <- if (pn == "held-out") {
            paste0("Held-out gaps (last ", x$k, " pre-treatment periods)")
        } else "Post-treatment gaps"
        p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$moderator)) +
            ggplot2::geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.4)
        if (any(is.finite(d$band.lower))) {
            p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$band.lower, ymax = .data$band.upper),
                                          fill = col, alpha = 0.15)
        }
        if (any(is.finite(d$ci.lower))) {
            p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$ci.lower, ymax = .data$ci.upper),
                                          fill = col, alpha = 0.3)
        }
        p + ggplot2::geom_line(ggplot2::aes(y = .data$estimate), colour = col, linewidth = 0.8) +
            ggplot2::coord_cartesian(ylim = rng, xlim = xr) +
            ggplot2::labs(x = NULL, y = ylab, title = ttl) + .modern_theme(base.size)
    }
    hk <- function(pn) {
        m <- if (pn == "held-out") x$hist$heldout else x$hist$post
        m <- m[m >= xr[1] & m <= xr[2]]
        ggplot2::ggplot(data.frame(m = m), ggplot2::aes(x = .data$m)) +
            ggplot2::geom_histogram(bins = 30, fill = "grey60", colour = "white", linewidth = 0.2) +
            ggplot2::coord_cartesian(xlim = xr) +
            ggplot2::labs(x = xlab, y = "Cells") + .modern_theme(base.size - 1)
    }
    parts <- list()
    grid::grid.newpage()
    lay <- grid::grid.layout(2, length(panels), heights = grid::unit(c(3, 1), "null"))
    grid::pushViewport(grid::viewport(layout = lay))
    for (j in seq_along(panels)) {
        p1 <- mk(panels[j]); p2 <- hk(panels[j])
        print(p1, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = j))
        print(p2, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = j))
        parts[[panels[j]]] <- list(curve = p1, hist = p2)
    }
    grid::popViewport()
    parts
}
