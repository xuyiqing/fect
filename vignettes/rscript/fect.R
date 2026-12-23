## ----.common, include = FALSE-------------------------------------------------
source("_common.R")


## ----setup-seed, echo = FALSE-------------------------------------------------
set.seed(1234)


## ----load-packages, message = FALSE, warning = FALSE--------------------------
data(sim_base)
data(sim_gsynth)


## ----panelview-treatment, message = FALSE, warning = FALSE, fig.width = 6, fig.height = 4.5----
library(panelView)
panelview(Y ~ D, data = sim_base, index = c("id","time"),
  axis.lab = "time", xlab = "Time", ylab = "Unit",
  gridOff = TRUE, by.timing = TRUE,
  background = "white", main = "Simulated Data: Treatment Status")


## ----panelview-outcome, fig.width = 6, fig.height = 4.5, warning = FALSE------
panelview(Y ~ D, data = sim_base, index = c("id","time"),
  axis.lab = "time", xlab = "Time", ylab = "Unit",
  theme.bw = TRUE, type = "outcome", 
  main = "Simulated Data: Outcome")


## ----simdata_fect_nose, eval=TRUE, cache = TRUE, message = FALSE, results = 'hide'----
out.fect <- fect(Y ~ D + X1 + X2, data = sim_base, index = c("id","time"),
                 method = "fe", force = "two-way")


## ----fect_plot_nose, fig.width = 6, fig.height = 4.5--------------------------
plot(out.fect, main = "Estimated ATT (FEct)", ylab = "Effect of D on Y")


## ----simdata_fect, eval=TRUE, cache = TRUE, message = FALSE, results = 'hide'----
out.fect <- fect(Y ~ D + X1 + X2, data = sim_base, index = c("id","time"),
  method = "fe", force = "two-way", se = TRUE, seed = 1234,
  parallel = TRUE, cores = 16, nboots = 1000, keep.sims = TRUE)


## ----fect_plot_nse, fig.width = 6, fig.height = 4.5---------------------------
plot(out.fect, main = "Estimated ATT (FEct)", ylab = "Effect of D on Y",
  stats = "F.p")


## ----exit_fect, eval = TRUE, warning = FALSE, fig.width = 6, fig.height = 4.5----
plot(out.fect, type = "exit", main = "Exit Plot (FEct)")


## ----print-fect---------------------------------------------------------------
print(out.fect)


## ----extract-estimates, eval = FALSE------------------------------------------
# out.fect$est.att
# out.fect$est.avg
# out.fect$beta


## ----extract-bootstrap, eval = FALSE------------------------------------------
# out.fect$eff.boot


## ----fect_placebo_fit, eval=TRUE, cache=TRUE, message=FALSE, results='hide'----
out.fect.placebo <- fect(Y ~ D + X1 + X2, data = sim_base, index = c("id","time"),
  force = "two-way", method = "fe",
  se = TRUE, seed = 1234, nboots = 1000, parallel = TRUE, cores = 16,
  placeboTest = TRUE, placebo.period = c(-2, 0))


## ----fect_placebo_plot, eval=TRUE, fig.width=6, fig.height=4.5----------------
plot(out.fect.placebo)


## ----fect_placebo_plot_fill, eval=TRUE, fig.width=6, fig.height=4.5-----------
plot(out.fect.placebo, highlight.fill = TRUE)


## ----fect_carryover, eval=TRUE, cache=TRUE, message=FALSE, results='hide'-----
out.fect.carry <- fect(Y ~ D + X1 + X2, data = sim_base, index = c("id","time"),
  force = "two-way", method = "fe",
  se = TRUE, seed = 1234, nboots = 1000, parallel = TRUE, cores = 16,
  carryoverTest = TRUE, carryover.period = c(1, 3))


## ----fect_carryover_plot, eval=TRUE, warning=FALSE, fig.width=6, fig.height=5----
plot(out.fect.carry, type = "exit", main = "Carryover Effects (FEct)")


## ----fect_carryover_plot_fill, eval=TRUE, warning=FALSE, fig.width=6, fig.height=5----
plot(out.fect.carry, type = "exit",
     highlight.fill = TRUE,
     main = "Carryover Effects (FEct), with rectangle")


## ----fect_carryover_plot_off, eval=TRUE, warning=FALSE, fig.width=6, fig.height=5----
plot(out.fect.carry, type = "exit",
     highlight = FALSE,
     main = "Carryover Effects (FEct), no highlight")


## ----fect_loo, eval=TRUE, cache = TRUE, message = FALSE-----------------------
out.fect.loo <- fect(Y ~ D + X1 + X2, data = sim_base, index = c("id","time"),
  method = "fe", force = "two-way", se = TRUE, seed = 1234, loo = TRUE,
  parallel = TRUE, cores = 16, nboots = 1000)


## ----plot-gap-loo, fig.width = 6, fig.height = 4.5----------------------------
plot(out.fect.loo, loo = TRUE, type = "gap", main = "Estimated ATT (FEct) -- LOO")


## ----fect_dloo_sim, eval = TRUE-----------------------------------------------
set.seed(2026)
TT <- 20; cohorts <- c(8, 12, 16, Inf); n_per <- 40
xi <- rnorm(TT)
sim_stag <- do.call(rbind, lapply(seq_along(cohorts), function(k) {
  g <- cohorts[k]
  do.call(rbind, lapply(seq_len(n_per), function(u) {
    d <- as.integer(is.finite(g) & seq_len(TT) >= g)
    data.frame(id = (k - 1) * n_per + u, time = seq_len(TT),
               Y = rnorm(1) + xi + 1.5 * d + rnorm(TT, 0, 0.8), D = d)
  }))
}))


## ----fect_dloo, eval = TRUE, cache = TRUE, message = FALSE, results = 'hide'----
out.fect.dloo <- fect(Y ~ D, data = sim_stag, index = c("id", "time"),
  method = "fe", force = "two-way", se = TRUE, seed = 1234, nboots = 200,
  parallel = TRUE, cores = 16, dloo = TRUE)


## ----plot-gap-dloo, fig.width = 6, fig.height = 4.5---------------------------
plot(out.fect.dloo, dloo = TRUE, type = "gap",
     main = "Estimated ATT (FEct) -- Double LOO")


## ----plot-equiv-dloo, fig.width = 6, fig.height = 4.5-------------------------
plot(out.fect.dloo, dloo = TRUE, type = "equiv", ylim = c(-2, 2),
     main = "Testing Pre-Trend (FEct) -- Double LOO")


## ----fect_dloo_adjust, eval = TRUE, cache = TRUE, message = FALSE, results = 'hide'----
out.fect.dloo.adj <- fect(Y ~ D, data = sim_stag, index = c("id", "time"),
  method = "fe", force = "two-way", se = TRUE, seed = 1234, nboots = 200,
  parallel = TRUE, cores = 16, dloo = TRUE, dloo.adjust = TRUE)


## ----plot-gap-dloo-adjust, fig.width = 6, fig.height = 4.5--------------------
plot(out.fect.dloo.adj, dloo = TRUE, type = "gap",
     main = "Estimated ATT (FEct) -- Double LOO, adjusted baseline")


## ----simdata_bal, eval=TRUE, cache = TRUE-------------------------------------
out.bal <- fect(Y ~ D + X1 + X2, data = sim_base, index = c("id","time"),
  balance.period = c(-3, 4), force = "two-way", method = "ife",
  CV = FALSE, r = 2, se = TRUE, seed = 1234, nboots = 1000, parallel = TRUE, cores = 16)


## ----plot-balanced-att, fig.width = 6, fig.height = 4.5-----------------------
plot(out.bal, main = "Estimated ATT (Balanced Sample)")


## ----plot-balanced-custom, fig.width = 6, fig.height = 4.5--------------------
plot(out.bal, main = "Estimated ATT (Balanced Sample)",
  post.color = "red", count.color = "blue")


## ----simdata_panelview_cohort, fig.width = 6, fig.height = 4.5, warning = FALSE----
panelview(Y ~ D, data = sim_base, index = c("id","time"), by.timing = TRUE,
  axis.lab = "time", xlab = "Time", ylab = "Unit",
  background = "white", main = "Simulated Data: Treatment Status")


## ----get_cohort---------------------------------------------------------------
sim_base.cohort <- get.cohort(data = sim_base,D = 'D',index = c("id","time"))
print(table(sim_base.cohort[,'Cohort']))


## ----get_cohort2--------------------------------------------------------------
sim_base.cohort2 <- get.cohort(data = sim_base,D = 'D',index = c("id","time"),
                               entry.time = list(c(21,27),c(30,33)))
print(table(sim_base.cohort2[,'Cohort']))


## ----simdata_fe_cohort, eval = TRUE, cache = TRUE, message = FALSE, results='hide'----
out.fe.g <- fect(Y ~ D + X1 + X2, data = sim_base.cohort, index = c("id","time"),
          force = "two-way", method = "fe",
          se = TRUE, seed = 1234, nboots = 1000, parallel = TRUE, cores = 16, group = 'Cohort')


## ----cohort_plot1, eval = TRUE, warning = FALSE, fig.width = 6, fig.height = 4.5----
plot(out.fe.g, show.group = "Cohort:22",
          xlim = c(-15, 10), ylim = c(-10, 10))


## ----simdata_w, eval=TRUE, cache = TRUE---------------------------------------
sim_base$Weight <- abs(rnorm(n = dim(sim_base)[1]))
out.w <- fect(Y ~ D + X1 + X2, data = sim_base, index = c("id","time"),
  force = "two-way", method = "ife", W = 'Weight',
  CV = FALSE, r = 2, se = TRUE, seed = 1234, nboots = 1000, parallel = TRUE, cores = 16)


## ----plot-weighted-att, fig.width = 6, fig.height = 4.5-----------------------
plot(out.w, main = "Estimated Weighted ATT")


## ----fect_calendar, warning = FALSE, fig.width = 6, fig.height = 4.5----------
plot(out.fect, type = "calendar", xlim = c(1, 35))


## ----fect_calendar_table------------------------------------------------------
est.calendar <- estimand(out.fect, "att", "calendar.time")
head(est.calendar)


## ----fect_hte, warning = FALSE, fig.width = 6, fig.height = 4.5---------------
plot(out.fect, type = "hte", covariate = "X1")


## ----fect-group-fe-data, eval = TRUE, message = FALSE-------------------------
set.seed(42)
N <- 40; TT <- 10
df_county <- expand.grid(id = 1:N, time = 1:TT)
df_county$state <- paste0("S", (df_county$id - 1) %% 4 + 1)
df_county$D     <- as.integer(df_county$state %in% c("S1", "S2") &
                              df_county$time >= 6)
df_county$Y     <- 1 + 0.5 * df_county$D + rnorm(nrow(df_county), sd = 0.5)

fit_gfe <- fect(Y ~ D, data = df_county,
                index    = c("id", "time"),
                group.fe = "state",
                force    = "time",     # no county FE
                se = TRUE, seed = 1234, nboots = 200, parallel = FALSE)


## ----fect-group-fe-print, eval = TRUE-----------------------------------------
print(fit_gfe)


## ----fect-group-fe-aggregate, eval = TRUE, message = FALSE, warning = FALSE, results = 'hide'----
df_state <- aggregate(cbind(Y, D) ~ state + time, data = df_county, FUN = mean)
fit_agg <- fect(Y ~ D, data = df_state, index = c("state", "time"),
                force = "two-way",
                se = TRUE, seed = 1234, nboots = 200, parallel = FALSE)


## ----fect-group-fe-aggregate-print, eval = TRUE-------------------------------
c(group.fe = unname(fit_gfe$att.avg),
  aggregate = unname(fit_agg$att.avg))

