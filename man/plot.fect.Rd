\encoding{UTF-8}
\name{plot.fect}
\alias{plot.fect}
\title{Plot Method for 'fect' Objects}
\description{
  Visualizes results from a \code{\link{fect}} estimation.
}
\usage{
\method{plot}{fect}(
    x,
    type = NULL,
    restrict = "rm",
    loo = FALSE,
    dloo = FALSE,
    highlight = NULL,
    highlight.fill = FALSE,
    plot.ci = NULL,
    show.points = TRUE,
    loess.fit = TRUE,
    show.group = NULL,
    bound = NULL,
    show.count = TRUE,
    proportion = 0.3,
    pre.periods = NULL,
    f.threshold = NULL,
    tost.threshold = NULL,
    effect.bound.ratio = FALSE,
    stats = NULL,
    stats.labs = NULL,
    raw = "none",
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
    color =  NULL,
    pre.color = NULL,
    post.color = NULL,
    est.lwidth = NULL,
    est.pointsize = NULL,
    count.color =  NULL,
    count.alpha = NULL,
    count.outline.color = NULL,
    placebo.color =  NULL,
    carryover.color =  NULL,
    carryover.rm.color = NULL,
    sens.original.color = NULL,
    sens.colors =  NULL,
    counterfactual.color =  NULL,
    counterfactual.raw.controls.color =  NULL,
    counterfactual.raw.treated.color =  NULL,
    counterfactual.linetype =  NULL,
    box.control =  NULL,
    box.treat =  NULL,
    calendar.color = NULL,
    calendar.lcolor = NULL,
    calendar.cicolor = NULL,
    heterogeneous.color = NULL,
    heterogeneous.lcolor = NULL,
    heterogeneous.cicolor = NULL,
    equiv.color =  NULL,
    status.treat.color =  NULL,
    status.control.color = NULL,
    status.missing.color =  NULL,
    status.removed.color =  NULL,
    status.placebo.color = NULL,
    status.carryover.color =  NULL,
    status.carryover.rm.color =  NULL,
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
    y.axis = "outcome",
    hte.band = c("bootstrap", "cell"),
    show.average = NULL,
    average.label = FALSE,
    ...
)
}
\arguments{
  \item{x}{A fitted \code{\link{fect}} object.}
  \item{type}{Plot type. Options include: \code{"gap"}, \code{"equiv"} (equivalence test), \code{"status"} (treatment status), \code{"exit"} (exiting treatment effects),
    \code{"factors"}, \code{"loadings"}, \code{"calendar"} (ATT by calendar time), \code{"box"} (individual effects distribution), \code{"counterfactual"},
    \code{"sens"} (sensitivity analysis plot, e.g., for Rambachan & Roth bounds), \code{"sens_es"} (event-study style sensitivity plot),
    \code{"heterogeneous"} (alias \code{"hte"}; effects by a covariate), \code{"loading.overlap"} (treated loadings against the hull of the control loadings),
    or \code{"cumul"} (cumulative effect plot; only for the object returned by \code{\link{effect}}, which always gives this plot). \code{"es"} is an alias for \code{"gap"} and \code{"ct"} for \code{"counterfactual"}. Default is context-dependent: \code{"gap"}, or \code{"exit"} for a fit with a carryover test. What the fit must contain: \code{"equiv"} needs \code{se = TRUE}; \code{"exit"} needs treatment that switches off; \code{"factors"}, \code{"loadings"} and \code{"loading.overlap"} need a \code{method = "ife"} or \code{"gsynth"} fit with at least one factor; \code{"heterogeneous"} needs \code{covariate}; \code{"sens"} and \code{"sens_es"} need the output of \code{\link{fect_sens}}; \code{"cumul"} needs the output of \code{\link{effect}}. A fit made with \code{placeboTest} or \code{carryoverTest} and \code{se = FALSE} can draw only \code{"status"} (and \code{"exit"} for a placebo fit). The plots chapter of the user manual has the full table.}
  \item{restrict}{For sensitivity plots (\code{type = "sens"} or \code{type = "sens_es"}). Specifies the type of restriction: \code{"rm"} (restriction on M, for relative magnitude bounds) or \code{"sm"} (smoothness restriction, for bounds based on second differences). Default is \code{"rm"}.}
  \item{loo}{Logical; if \code{TRUE} (default is \code{FALSE}), use leave-one-out estimates for pre-treatment periods in equivalence tests or gap plots.}
  \item{dloo}{Logical; if \code{TRUE} (default is \code{FALSE}), display the double (cohort-wise) leave-one-out pre-trend placebos of a fit produced with \code{dloo = TRUE}. Uses the same slots and machinery as \code{loo} but labels the series \dQuote{Double-LOO Estimates}.}
  \item{highlight}{Controls which test-period types receive the colored-glyph treatment in placebo / carryover plots. Accepts:
    \itemize{
      \item \code{NULL} (default): auto --- highlight every test type that ran at fit time (placebo, carryover, carryover.rm).
      \item \code{TRUE}: same as \code{NULL} but explicit.
      \item \code{FALSE}: no highlighting; all periods render as plain pre/post circles.
      \item A character subset of \code{c("placebo", "carryover", "carryover.rm")}: highlight only the named test types; other test periods render as plain circles. For example, \code{highlight = "placebo"} on a fit with both \code{placeboTest = TRUE} and \code{carryoverTest = TRUE} draws orange triangles at placebo periods but renders carryover periods as ordinary post-treatment circles.
    }
  }
  \item{highlight.fill}{Logical. If \code{TRUE}, draws a lightened-tone background rectangle behind each highlighted period (in the same hue as the period's accent glyph). If \code{FALSE} (the default), only the colored glyph is drawn. The glyph alone is usually sufficient signal that a period belongs to a test window, and the glyph-only look survives grayscale printing without surprise. Set \code{TRUE} for slide / talk figures where the rectangle helps locate the window for a remote audience.}
  \item{plot.ci}{Specifies the confidence interval to be plotted. Options include:
    \code{"0.9"}, \code{"0.95"}, or \code{"none"}. Default is \code{NULL}, which is context-dependent (e.g., "0.95" for gap plots, "0.9" for equivalence plots, "none" if no CIs are available in the \code{fect} object).}
  \item{show.points}{Logical; if \code{TRUE} (default), shows point estimates on event study style plots (e.g., gap, equiv, exit plots).}
  \item{show.group}{Optional character string or \code{NULL} (default); if specified, plots results for a particular subgroup defined in the \code{fect} call.}
  \item{bound}{Which bounds to display in bounding/equivalence tests:
    \code{"none"} (default for most plots), \code{"min"} (minimal effect bound), \code{"equiv"} (equivalence range), or \code{"both"} (default for \code{type="equiv"}).}
  \item{show.count}{Logical; if \code{TRUE} (default), shows a histogram of observation counts (number of treated units) in relevant plots like gap, calendar, or box plots.}
  \item{proportion}{Numeric (0 to 1); for event study plots, restricts plotted time points to those where the number of treated units is at least this fraction of the maximum number of treated units observed across all periods. Default is \code{0.3}.}
  \item{pre.periods}{Optional numeric vector; specifies pre-treatment periods to be used for bounding and equivalence tests. Default is \code{NULL}, which uses the pre-treatment periods defined in the \code{fect} object.}
  \item{f.threshold}{Numeric or \code{NULL} (default); F-test threshold for equivalence checks. If \code{NULL}, uses the value from the \code{fect} object.}
  \item{tost.threshold}{Numeric or \code{NULL} (default); threshold for TOST-based equivalence checks (e.g., for pre-trend, placebo, or carryover tests). If \code{NULL}, uses the value from the \code{fect} object.}
  \item{effect.bound.ratio}{Logical; if \code{TRUE} (default is \code{FALSE}), shows the ratio of ATT to the minimal bound in equivalence plots.}
  \item{stats}{Character vector or \code{NULL} (default); which test statistics to display. Values: \code{"none"}, \code{"F.stat"}, \code{"F.p"}, \code{"F.equiv.p"}, \code{"equiv.p"}, \code{"placebo.p"} (fits with a placebo test) and \code{"carryover.p"} (fits with a carryover test). Default: \code{c("placebo.p", "equiv.p")} for a fit with a placebo test, \code{c("carryover.p", "equiv.p")} for the exit plot of a fit with a carryover test, \code{c("F.p", "equiv.p")} for the equivalence plot, and \code{"none"} otherwise.}
  \item{stats.labs}{Character vector or \code{NULL} (default); custom labels for the displayed statistics. Must match the length of \code{stats}.}
  \item{raw}{For \code{type = "counterfactual"} plot: \code{"none"} (default; shows average treated and counterfactual lines), \code{"band"} (shows 5-95\% quantile band for raw control/treated data), or \code{"all"} (shows all raw control/treated unit trajectories).}
  \item{vis}{(Deprecated) Formerly controlled line display for placebo/carryover tests. This is now handled by \code{highlight} and internal logic.}
  \item{main}{Character string or \code{NULL} (default); main plot title. If \code{NULL}, a default title is used based on the plot type.}
  \item{xlim}{Numeric vector of length 2 or \code{NULL} (default); specifies x-axis limits.}
  \item{ylim}{Numeric vector of length 2 or \code{NULL} (default); specifies y-axis limits.}
  \item{xlab}{Character string or \code{NULL} (default); x-axis label. If \code{NULL}, a default label is used based on the plot type.}
  \item{ylab}{Character string or \code{NULL} (default); y-axis label. If \code{NULL}, a default label is used based on the plot type.}
  \item{xangle}{Numeric or \code{NULL} (default); angle (in degrees) for x-axis tick labels.}
  \item{yangle}{Numeric or \code{NULL} (default); angle (in degrees) for y-axis tick labels.}
  \item{xbreaks}{Numeric vector or \code{NULL} (default); positions of major ticks on the x-axis.}
  \item{ybreaks}{Numeric vector or \code{NULL} (default); positions of major ticks on the y-axis.}
  \item{xticklabels}{Character vector or \code{NULL} (default); custom labels for the x-axis ticks. Primarily used in status plots.}
  \item{yticklabels}{Character vector or \code{NULL} (default); custom labels for the y-axis ticks. Primarily used in status plots.}
  \item{gridOff}{Logical or \code{NULL} (default). If \code{TRUE}, removes major and minor grid lines. If \code{NULL} (which defaults to \code{FALSE} internally for this argument), the grid is off for most plots but on for \code{type = "status"} (where it forms tile outlines).}
  \item{legendOff}{Logical; if \code{TRUE} (default is \code{FALSE}), hides the legend.}
  \item{legend.pos}{Character string or \code{NULL} (default); position of the legend (e.g., "bottom", "top", "right", "left", "none", or c(x,y) coordinates). Default is typically "bottom".}
  \item{legend.nrow}{Integer or \code{NULL} (default); number of rows in the legend.}
  \item{legend.labs}{Character vector or \code{NULL} (default); custom legend labels.}
  \item{stats.pos}{Numeric vector of length 2 or \code{NULL} (default); (x,y) coordinates for displaying the text of test statistics on the plot.}
  \item{show.stats}{Logical; if \code{TRUE} (default), displays test statistics on the plot if \code{stats} is not "none".}
  \item{theme.bw}{Logical; if \code{TRUE} (default), uses a black-and-white ggplot2 theme (\code{theme_bw()}). If \code{FALSE} and no \code{preset} is specified, uses \code{theme_grey()}.}
  \item{nfactors}{Integer or \code{NULL} (default); the number of factors whose loadings are shown when \code{type = "loadings"} (plus the unit fixed effects when \code{include.FE = TRUE} and the model has them). Defaults to \code{min(r.cv, 4)}, where \code{r.cv} is the number of estimated factors; a value larger than \code{r.cv} also gives \code{min(r.cv, 4)}. Ignored for other types: the \code{"factors"} plot always shows all estimated factors.}
  \item{include.FE}{Logical; if \code{TRUE} (default), includes fixed effects as additional "factors" in factor/loading plots if applicable (i.e., if unit or time fixed effects were estimated as part of the factor model).}
  \item{id}{Character vector or \code{NULL} (default); unit ID(s). For \code{type = "gap"}, the treated unit(s) whose gaps are shown instead of the average over all treated units; a unit's gap in a period (\code{x$eff}) is its observed outcome minus its predicted untreated outcome. With one unit, the plot shows its gap in each period against the time relative to its treatment onset. With several units, it shows the plain average of their gaps at each relative time (unweighted, also for fits made with weights; each of their observations at that relative time counts once, so a unit whose treatment switches on twice can count twice), and the count bars show how many of their observations fall at each relative time; there are no count bars for one unit. The \code{proportion} rule applies to these counts, so a relative time whose count is below \code{proportion} times the largest count is hidden; \code{proportion = 0} shows them all. A unit whose treatment switches on more than once has its periods at the same relative time averaged, as in the default gap plot. With parametric bootstrap draws (a fit made with \code{vartype = "parametric"} and \code{keep.sims = TRUE}; gsynth fits with parametric inference keep them), the plot draws a band around the gaps: at each relative time, the chosen cells' draws are averaged within each replication, and the band uses the fit's \code{ci.method} and \code{alpha}, as the default gap plot does. A unit's gap includes its idiosyncratic error in that period, which does not shrink with more data, so the gap is a noisy estimate of the unit's effect, and that effect is not identified. The band describes this error under the assumption that the unit's errors are distributed like those of the control units, which the parametric bootstrap resamples; a band for one unit is usually wider than the band of the average over all treated units. Fits with another variance type show point estimates only, with a message: the nonparametric bootstrap and the jackknife keep each unit's own outcomes fixed, so they cannot measure its idiosyncratic errors. The plot shows no test statistics or equivalence bounds, and \code{return.test = TRUE} returns \code{NULL} tests for it. \code{loo}, \code{dloo} and \code{show.group} cannot be combined with \code{id} in the gap plot, and \code{balance} does not apply. An ID that is a control unit or is not in the fit stops with a message naming it. For \code{type = "status"}, the units to show. For \code{type = "counterfactual"}, the treated unit(s) whose outcome and predicted counterfactual are shown, averaged over the units when several are given; an ID that is not a treated unit stops with an error. Confidence intervals for a unit's counterfactual are shown when the fit has \code{keep.sims = TRUE} and \code{vartype = "parametric"}. For \code{type = "heterogeneous"}, the units whose treated cells (with \code{pretreatment = TRUE}, pre-treatment cells) are drawn; the dashed line stays the fit's overall ATT. Ignored for the other types: the \code{"equiv"}, \code{"exit"}, \code{"box"} and \code{"calendar"} plots always use all treated units.}
  \item{cex.main}{Numeric or \code{NULL} (default); font size multiplier for the main plot title. Base size is 16pt.}
  \item{cex.main.sub}{Numeric or \code{NULL} (default); font size multiplier for a possible subtitle. Base size is 16pt.}
  \item{cex.axis}{Numeric or \code{NULL} (default); font size multiplier for axis tick labels. Base size is 15pt.}
  \item{cex.lab}{Numeric or \code{NULL} (default); font size multiplier for axis labels. Base size is 15pt.}
  \item{cex.legend}{Numeric or \code{NULL} (default); font size multiplier for legend text. Base size is 15pt.}
  \item{cex.text}{Numeric or \code{NULL} (default); font size multiplier for text annotations on the plot (e.g., statistics values). Base size is 5pt.}
  \item{axis.adjust}{Logical; if \code{TRUE} (default is \code{FALSE}), attempts to adjust axis labels for plots with many time points (e.g., by rotating x-axis labels).}
  \item{axis.lab}{Controls axis labeling in \code{type="status"} plots. Options: \code{"both"} (default), \code{"time"}, \code{"unit"}, or \code{"off"}.}
  \item{axis.lab.gap}{Numeric vector of length 1 or 2; gap spacing for axis labels in \code{type="status"} plots (sets frequency of labels). Default is \code{c(0, 0)} (label every tick).}
  \item{shade.post}{Logical; if \code{FALSE} (default). If \code{TRUE}, shades post-treatment periods in certain plots. For counterfactual plots, if \code{NULL} (the default for the argument is \code{FALSE}), it effectively becomes \code{TRUE} internally unless explicitly set to \code{FALSE}.}
  \item{start0}{Logical; if \code{TRUE} (default is \code{FALSE}), re-indexes the first post-treatment period as 0 in event-time plots (gap, equiv, exit). The period before treatment becomes -1.}
  \item{return.test}{Logical; if \code{TRUE} (default is \code{FALSE}), returns a list containing the plot object and relevant test statistics instead of just the plot.}
  \item{return.data}{Logical; if \code{TRUE} (default is \code{FALSE}), the plot is drawn and a list is returned with the plot (\code{p}) and the data used to construct it (\code{data}). With \code{return.test = TRUE} as well, the list also holds \code{test.out}.}
  \item{balance}{Logical or \code{NULL} (default); if \code{TRUE}, plots the estimates for the balanced sample of a fit with \code{balance.period}. \code{NULL} means \code{TRUE} when the fit has \code{balance.period} and \code{FALSE} otherwise.}
  \item{weight}{Deprecated and ignored (a warning is given). A fit with weights \code{W} already reports weighted estimates.}
  \item{lcolor}{Character vector of length 1 or 2, or \code{NULL} (default). If \code{NULL}, uses \code{"grey75"} under the default style, \code{"#AAAAAA70"} with \code{legacy.style = TRUE}, and \code{"white"} with \code{theme.bw = FALSE}. The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{lwidth}{Numeric vector of length 1 or 2, or \code{NULL} (default). If \code{NULL}, uses \code{0.4} under the default style, \code{1.5} with \code{legacy.style = TRUE}, and \code{2} with \code{theme.bw = FALSE}. The \code{preset} argument may define a different width. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{ltype}{Character vector of length 1 or 2, or \code{NULL} (default). If \code{NULL}, uses a default linetype (e.g., \code{c("solid", "solid")} for the base style). The \code{preset} argument may define a different linetype (e.g., \code{preset="vibrant"} uses \code{c("solid", "dashed")}). Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{line.color}{(Deprecated) Use \code{color} for main estimate lines or \code{lcolor} for reference lines instead.}
  \item{line.width}{(Deprecated) Use \code{est.lwidth} for main estimate lines or \code{lwidth} for reference lines instead.}
  \item{count}{(Deprecated) Use \code{show.count} to control visibility and \code{count.color}, \code{count.alpha}, \code{count.outline.color} for appearance.}
  \item{preset}{A character string specifying a color and style preset: \code{NULL} (default), \code{"vibrant"}, \code{"grayscale"}, or \code{"publication"}. Individual appearance arguments override preset defaults. The publication preset uses black estimates, a prominent zero line, uncapped confidence intervals by default, larger axis titles (18 pt) and ticks (12 pt), compact legends, and extra spacing for moderator categories and count labels. It suppresses automatic titles, statistics, captions, and average-estimate lines. Explicit titles and statistics remain available. Estimates and uncertainty calculations are unchanged.}
  \item{connected}{Logical or \code{NULL} (default). For event study type plots (e.g., \code{type="gap"}), if \code{TRUE}, connects points with lines; if \code{FALSE}, shows point-ranges. If \code{NULL}, defaults to \code{FALSE} for the base style, and \code{TRUE} if \code{preset = "vibrant"}.}
  \item{ci.outline}{Logical; if \code{FALSE} (default). For event study plots where CIs are shown as ribbons, if \code{TRUE}, adds an outline to the CI ribbon.}
  \item{color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for main plot lines/points (e.g., \code{"black"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{pre.color}{Character string or \code{NULL} (default). Color for pre-treatment period estimates. If \code{NULL}, uses the value of \code{color}.}
  \item{post.color}{Character string or \code{NULL} (default). Color for post-treatment period estimates. If \code{NULL}, uses the value of \code{color}.}
  \item{est.lwidth}{Numeric or \code{NULL}; line width for the main estimate line in event study plots. If \code{NULL} (default), the width is determined based on \code{connected} and \code{show.points} (e.g., `0.6` for point-ranges with the base style, `0.7` for connected points with markers with the base style). The \code{preset} argument may influence this default. Specifying a numeric value directly overrides any other setting.}
  \item{est.pointsize}{Numeric or \code{NULL}; size of points for the main estimate in event study plots. If \code{NULL} (default), the size is determined based on \code{connected} and \code{show.points} (e.g., `2` for point-ranges with the base style, `1.2` for connected points with markers with the base style). The \code{preset} argument may influence this default. Specifying a numeric value directly overrides any other setting.}
  \item{count.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for count bars (e.g., \code{"grey70"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{count.alpha}{Numeric (0-1) or \code{NULL} (default). If \code{NULL}, uses a default alpha for count bars (e.g., \code{0.4} for the base style). The \code{preset} argument may define a different alpha. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{count.outline.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default outline color for count bars (e.g., \code{"grey69"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{placebo.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for placebo elements (e.g., \code{"blue"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{carryover.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for carryover elements (e.g., \code{"red"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{carryover.rm.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for removed carryover elements (e.g., \code{"blue"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{sens.original.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for original estimates in sensitivity plots (e.g., \code{"darkblue"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{sens.colors}{Vector of colors or \code{NULL} (default). If \code{NULL}, uses a default palette for sensitivity bounds (e.g., \code{c("#218C23","#FF34B4","#FF521B","#2B59C3")} for the base style). The \code{preset} argument may define a different palette. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{counterfactual.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for counterfactual lines (e.g., \code{"steelblue"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{counterfactual.raw.controls.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for raw control lines (e.g., \code{"#4682B420"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{counterfactual.raw.treated.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for raw treated lines (e.g., \code{"#77777750"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{counterfactual.linetype}{Character string or \code{NULL} (default). If \code{NULL}, uses a default linetype for counterfactual lines (e.g., \code{"longdash"} for the base style). The \code{preset} argument may define a different linetype. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{box.control}{Character string or \code{NULL} (default). If \code{NULL}, uses a default fill color for control boxplots (e.g., \code{"skyblue"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{box.treat}{Character string or \code{NULL} (default). If \code{NULL}, uses a default fill color for treated boxplots (e.g., \code{"pink"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{calendar.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for fitted lines in calendar plots (e.g., \code{"skyblue"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{calendar.lcolor}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for average ATT lines in calendar plots (e.g., \code{"red"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{calendar.cicolor}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for CI in calendar plots (e.g., \code{"red"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{heterogeneous.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for fitted lines in heterogeneous plots (e.g., \code{"red"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{heterogeneous.lcolor}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for average ATT lines in heterogeneous plots (e.g., \code{"red"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{heterogeneous.cicolor}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for CI in heterogeneous plots (e.g., \code{"red"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{equiv.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for equivalence bounds (e.g., \code{"red"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{status.treat.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for treated status (e.g., \code{"#06266F"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{status.control.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for control status (e.g., \code{"#B0C4DE"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{status.missing.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for missing status (e.g., \code{"#FFFFFF"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{status.removed.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for removed status (e.g., \code{"#A9A9A9"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{status.placebo.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for placebo status (e.g., \code{"#66C2A5"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{status.carryover.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for carryover status (e.g., \code{"#E78AC3"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{status.carryover.rm.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for removed carryover status (e.g., \code{"#ffc425"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{status.balanced.post.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for balanced post-treatment status (e.g., \code{"#00852B"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{status.balanced.pre.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default color for balanced pre-treatment status (e.g., \code{"#A5CA18"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{status.background.color}{Character string or \code{NULL} (default). If \code{NULL}, uses a default background color for status plots (e.g., \code{"gray90"} for the base style). The \code{preset} argument may define a different color. Specifying this argument directly overrides any \code{preset} or base style setting.}
  \item{covariate}{For \code{type = "heterogeneous"}: the name of a covariate in the model (one of \code{x$X}), or a T x N matrix of moderator values that need not be in the model. Required when the model has more than one covariate; with one covariate, \code{NULL} (default) uses it. The moderator of a fit made with \code{fect(..., moderator = )} is not accepted here: use \code{\link{fect_moderate}}. For \code{type = "calendar"} with \code{covariate.value}: the covariate to filter on.}
  \item{covariate.labels}{Character vector or \code{NULL} (default). For \code{type = "heterogeneous"} with a discrete covariate: labels for its values, in sorted order.}
  \item{covariate.value}{Numeric or \code{NULL} (default). For \code{type = "calendar"}: keep only the treated observations whose \code{covariate} takes these values (or, with \code{covariate.value.range = TRUE}, lies in this range). \code{NULL} uses all treated observations.}
  \item{covariate.value.range}{Logical; for \code{type = "calendar"}, if \code{TRUE}, \code{covariate.value} is a numeric range \code{c(lower, upper)}. Default is \code{FALSE}.}
  \item{relative.time}{Logical; for \code{type = "calendar"}, if \code{TRUE}, averages the effects by time since treatment onset instead of calendar time. Default is \code{FALSE}.}
  \item{pretreatment}{Logical; if \code{TRUE}, restricts HTE analysis to pre-treatment periods only. Default is \code{FALSE}.}
  \item{num.pretreatment}{Integer; number of pre-treatment periods to include when \code{pretreatment = TRUE}. Default is \code{3}.}
  \item{cm}{Logical; if \code{TRUE}, plots causal moderation estimates instead of effect modification estimates for HTE plots. Requires the \code{fect} object to have been estimated with \code{cm = TRUE}. Default is \code{FALSE}.}
  \item{legacy.style}{Logical; if \code{TRUE}, reproduces the pre-2.3.1 visual defaults (bold centered title, larger axis text, solid treatment-onset line, blue placebo triangles, no peach highlight rectangle) regardless of the value of \code{theme.bw}. If \code{FALSE} (the default) and \code{theme.bw = TRUE}, the modern v2.3.1 visual recipe is used. Pass \code{legacy.style = TRUE} for byte-identical reproduction of figures rendered under earlier fect versions.}
  \item{y.axis}{\code{"outcome"} (the default) or \code{"t"}. \code{"t"} is for a fit with \code{method = "fe"}, \code{vartype = "conformal"} and \code{conformal.score = "studentized"}, and \code{type = "gap"} (or the default \code{type = NULL}, which is the gap plot for a conformal fit). It draws, for each treated unit, the estimate and the full conformal set at each post-treatment date (and at each diagnostic date, if \code{conformal.diag} is above 0), with the estimate and the set ends divided by the unit's pre-treatment root mean squared residual in that date's fit, the value stored in \code{fit$conformal$sigma.treated}. A diagnostic date is divided by its own residual, computed from the dates before it. The values are in units of that residual. They are not t-statistics in the usual sense and no critical value such as 1.96 applies; the sets, and whether they contain zero, are those of the outcome plot. The count bars and the in-sample pre-treatment points of the usual gap plot are not drawn. Only \code{main}, \code{xlab}, \code{ylab}, \code{xlim}, \code{ylim} and \code{return.data} are used then; any other argument is named in a warning. \code{return.data = TRUE} returns the plotted data frame (columns \code{unit}, \code{time}, \code{event.time}, \code{eff}, \code{CI.lower}, \code{CI.upper} in plotted units, and \code{sigma}, the divisor). It stops with the absolute score (\code{conformal.score = "studentized"} is needed), with a fit that is not a conformal fit with \code{method = "fe"}, or with another \code{type}.}
  \item{show.average}{Logical or \code{NULL}. Whether to draw the dashed average-estimate line in calendar and heterogeneous plots. \code{NULL} preserves the historical line except with \code{preset="publication"}, which omits it. This does not affect estimates or zero reference lines.}
  \item{average.label}{Logical; when \code{TRUE}, add a numeric ``Mean estimate'' annotation in the upper-left corner of calendar and heterogeneous plots, instead of requiring a horizontal average line. The displayed scalar is the same quantity used by the historical reference line; in pretreatment or subgroup views it need not be a posttreatment ATT. Default \code{FALSE}.}
  \item{loess.fit}{Logical; if \code{TRUE} (default), overlays a LOESS smoothing curve on HTE scatter plots.}
  \item{hte.band}{For \code{type = "heterogeneous"} with its default settings: where the 95\% intervals come from. They are pointwise: each one is for the curve at a single covariate value. \code{"bootstrap"} (the default) uses the replicates stored in the fit, which needs \code{se = TRUE} and \code{keep.sims = TRUE} in \code{\link{fect}}. The curve (or, for a covariate with at most four values, the mean at each value) is computed again in each replicate from that replicate's treated observations, and the interval is the estimate plus and minus 1.96 standard errors. A covariate value outside the range of a replicate's treated observations has no estimate in that replicate, and a value with an estimate in fewer than half of the replicates has no interval. \code{"cell"} gives the interval of fect 2.5.3 and earlier, which is descriptive: it treats the treated observations as independent and leaves out the uncertainty of the imputation. A fit without stored replicates also gets this interval, with a message. The points and the curve are the same either way. With \code{pretreatment = TRUE}, \code{cm = TRUE} or \code{loess.fit = FALSE}, and for a conformal fit, the plot does not use the replicates.

  We checked the intervals by simulation: the case bootstrap, a continuous covariate, 30 periods, errors with autocorrelation 0.5, and 21 points across the middle 90\% of the covariate's range. Coverage is the share of these points whose interval contains the true curve, averaged over 500 datasets for each design. The bootstrap interval covered the true curve 92 to 95\% of the time with 200 units (70 treated) and 89 to 92\% with 60 units (20 treated). It was below 90\% with 60 units and a covariate that is constant within units. The \code{"cell"} interval covered it 61 to 75\% of the time. Near the ends of the covariate's range, few units support the curve and the bootstrap interval is too narrow. With 200 units, it covered the true curve 91\% of the time between the 2.5th and 5th percentiles (and the 95th and 97.5th), 86\% in the next 1.5\% on each side, and 75\% in the outer 1\% (62\% there for a covariate that is constant within units). Jackknife and parametric fits and discrete covariates use the same formula, but these simulations do not cover them.}
  \item{...}{Not used. Arguments that \code{plot.fect} does not know are ignored without a message, so check the spelling of argument names.}
}
\details{
  \code{plot.fect} generates various visualizations for objects estimated via \code{\link{fect}}. Depending on
  the selected \code{type}, it can show treatment-effect dynamics (\code{"gap"}, \code{"exit"}, \code{"cumul"}),
  equivalence test outcomes (\code{"equiv"}), factor/loadings for factor models (\code{"factors"}, \code{"loadings"}),
  raw vs. counterfactual trajectories (\code{"counterfactual"}), treatment status (\code{"status"}),
  effects by calendar time (\code{"calendar"}), distribution of individual effects (\code{"box"}),
  or sensitivity analysis results (\code{"sens"}, \code{"sens_es"}).
  The \code{preset} argument allows for quick customization of plot aesthetics using predefined color schemes.
  Many individual color and style parameters can be set to further customize the appearance, and these will override any settings from a \code{preset} or the base style.
  The function heavily relies on \code{ggplot2} for plotting and \code{esplot} for event-study style visualizations.

  \code{plot.fect} draws one fit. Passing a second \code{fect} or \code{conformal_sc} fit in the place of \code{type}, as in \code{plot(fit1, fit2)}, stops with an error. A full conformal fit and a Jackknife+ fit can be drawn together for \code{conformal_sc} objects, \code{plot(fc, jp)} (see \code{\link{conformal_sc}}); \code{fect(method = "fe")} gives full conformal inference only.
}
\value{
  By default, a \code{ggplot2} object representing the plot.

  If \code{return.data=TRUE}, returns a list containing:
  \item{p}{The \code{ggplot2} object.}
  \item{data}{A named list of data frames containing the data used to construct each layer of the plot (no extra all-NA columns are added).}
  If \code{return.test=TRUE} as well, the list also contains:
  \item{test.out}{A list or data frame containing relevant test statistics (such as F-tests, equivalence p-values, placebo test p-values, etc.), if applicable to the plot type and options chosen; \code{NULL} for the gap plot with \code{id}, which shows no tests.}

  If \code{return.test=TRUE} and \code{return.data=FALSE}, returns a list containing \code{p} and \code{test.out}.
}
\author{
  Licheng Liu, Ye Wang, Yiqing Xu, Ziyi Liu, Rivka Lipkovitz
}
\references{
  Xu, Y. (2017). Generalized Synthetic Control Method: Causal Inference with Interactive Fixed Effects Models.
  \emph{Political Analysis, 25}(1), 57–76.

  Liu, L., Wang, Y., & Xu, Y. (2024). A Practical Guide to Counterfactual Estimators for Causal Inference with Time-Series Cross-Sectional Data.
  \emph{American Journal of Political Science, 68}(1), 160-176. (Provides context for \code{esplot} which is used internally for many plot types)

  Rambachan, A., & Roth, J. (2023). A More Credible Approach to Parallel Trends.
  \emph{Review of Economic Studies, 90}(5), 2555-2591. (Provides context for sensitivity analysis plots like \code{type="sens"} and \code{type="sens_es"})
}
\examples{
library(fect)
# For CRAN checks, use a small number of bootstraps
# In practice, use a larger number (e.g., nboots = 200 or more)
if (requireNamespace("ggplot2")) {
  data(simdata)
  # Estimate with fixed effects method
  out.fect <- fect(
    Y ~ D + X1 + X2,
    data = simdata,
    index = c("id","time"),
    method = "fe",
    force = "two-way",
    se = TRUE,
    parallel = FALSE,
    nboots = 5 # nboots low for example
  )

  # Default gap plot
  plot(out.fect, main = "Estimated ATT (FEct)", ylab = "Effect of D on Y")

  # Gap plot with vibrant preset and custom line color
  # plot(out.fect, preset = "vibrant", color = "darkgreen",
  #      main = "Estimated ATT (Vibrant Preset, Custom Line)")

  # Counterfactual plot for the first treated unit
  # Need to know the ID of a treated unit. Let's find one.
  treated_ids <- unique(simdata$id[simdata$D == 1])
  if (length(treated_ids) > 0) {
    plot(out.fect, type = "counterfactual", id = treated_ids[1],
         main = paste("Counterfactual for Unit", treated_ids[1]))
  }

  # Status plot
  plot(out.fect, type = "status")

  # Cumulative effect plot: on the object returned by effect(), which needs
  # a fit with keep.sims = TRUE
  # out.sims <- fect(Y ~ D, data = simdata, index = c("id","time"), method = "fe",
  #                  se = TRUE, keep.sims = TRUE, parallel = FALSE, nboots = 50)
  # plot(effect(out.sims), main = "Cumulative ATT")

  # Sensitivity plots: on the object returned by fect_sens(), which needs a fit
  # with a placebo test and the solver packages in Suggests; see ?fect_sens
  # out.p <- fect(Y ~ D, data = simdata, index = c("id","time"), method = "fe",
  #               se = TRUE, placeboTest = TRUE, placebo.period = c(-2, 0),
  #               parallel = FALSE, nboots = 50)
  # out.s <- fect_sens(out.p, post.periods = 1:4)
  # plot(out.s, type = "sens", restrict = "rm")
  # plot(out.s, type = "sens_es", restrict = "rm")
}
}
