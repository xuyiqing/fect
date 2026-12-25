# fect: a guide for AI agents

This file is for an AI assistant (Claude, ChatGPT, Codex, Gemini and the like) that is helping someone analyze panel
data with the R package **fect**. Read it once, then work with the user as described below. It is written for fect
2.5.4. When it disagrees with the installed package, trust the package: check `packageVersion("fect")`, `args(fect)`
and `?fect`.

CRAN may have an older version (2.4.5 in December 2026). These features need a later one:

| Feature | Needs |
|---|---|
| `vartype = "conformal"`, `conformal_sc()` | 2.4.9 |
| `overlap_check()`, `fect_rank()`, `loading_check()`, `cv.method = "forward"` | 2.5.0 |
| Binary outcomes (`binary = TRUE`), moderators (`moderator`, `fect_moderate()`, `fect_pb()`, `fect_cm()`, `fect_carryover()`) | 2.5.3 |
| `estimand()` by cohort or calendar time, `unsupported = "drop"`, and the corrections under "Results from an earlier version" | 2.5.4 |

If the user needs one of them, ask before installing the development version:
`devtools::install_github("xuyiqing/fect@dev")`.

- User manual (Quarto book): <https://yiqingxu.org/packages/fect/>
- Source and issues: <https://github.com/xuyiqing/fect>
- Main paper: Liu, Wang and Xu (2024), "A Practical Guide to Counterfactual Estimators for Causal Inference with
  Time-Series Cross-Sectional Data", *American Journal of Political Science* 68(1): 160--76.

## What fect does

fect estimates the effect of a binary treatment in panel data (units observed over time). Every method works in the
same three steps:

1. Fit a model of the untreated outcome Y(0) on the untreated cells (unit-periods without treatment).
2. Predict Y(0) for the treated cells.
3. Average the differences between the observed outcomes and these predictions.

The result is the average treatment effect on the treated (ATT), overall and by period relative to treatment onset.
The methods differ only in the model for Y(0) and in which untreated cells fit it. Because fect never uses treated
cells to fit the model, it avoids the negative-weighting problem of two-way fixed effects regressions with staggered
treatment timing.

fect does not handle continuous treatments, and it assumes no feedback, meaning past outcomes must not drive later treatment.

## Talk with the user before writing code

Before writing any code, ask the user about the design. Ask only what you cannot see in their data.

1. What is the unit, what is the time period, what is the outcome, and what is the treatment?
2. Is the treatment coded 0/1 in every unit-period? Does it switch off for some units (reversal), or does it stay
   on once it starts?
3. Do all treated units start at the same time, or at different times (staggered adoption)?
4. How many units are ever treated, and how many are never treated? How many periods come before treatment?
5. Which covariates matter, and are they affected by the treatment? (Covariates affected by the treatment should
   not be controlled for.)
6. Should observations be weighted, and at what level should uncertainty be clustered?
7. What claim does the user want to make, and for which audience?
8. Does the claim involve a moderator (effects that differ by group, a triple difference, a placebo group)? If so,
   which of the four claims in "Effects that differ by a moderator" below is it, and was the moderator fixed before
   treatment?

Then look at the data together. Plot the treatment pattern with the **panelView** package
(`panelview(Y ~ D, data = df, index = c("unit", "time"), type = "treat")`). Propose a short plan (method, inference,
diagnostics) and agree on it before running long jobs.

## Data requirements

- Long format: one row per unit and period. `index = c("unit_id", "time_id")` names the two columns.
- `D` must be 0/1. Missing `D` or index values stop the fit. Missing `Y` or `X` leave those cells out.
- Give the variables in a formula, `Y ~ D + X1 + X2`, with bare column names only. Terms such as `log(Y)`,
  `factor(g)` or `X1:X2` stop with an error, so create the column first. Covariates must be numeric. Turn a
  factor into dummy columns.
- A unit with fewer than `min.T0` untreated periods is dropped (5 by default for factor methods, 1 for `"fe"`), and
  listed in `fit$remove.id`. Tell the user when this happens.

## Choosing a method

| Data and concern | `method` |
|---|---|
| Many treated units, and parallel trends are plausible after unit and time fixed effects and covariates | `"fe"` (the default) |
| Pre-treatment estimates show trends, which suggests unobserved confounders that vary over time | `"ife"` (latent factors) or `"mc"` (matrix completion) |
| Few treated units (even one), treatment never switches off, many never-treated units | `"gsynth"` |
| The confounding has a known form, such as group-by-period shocks, time-invariant covariates with time-varying effects, unit-specific trends | `"cfe"` |
| The outcome is 0/1 | `binary = TRUE` with `"ife"` or `"fe"` (a probit model; see "Binary outcomes" below) |
| The question is how the effect differs by a moderator | `"fe"` with `moderator` (see "Effects that differ by a moderator" below) |

`"ife"` and `"gsynth"` fit the same model and differ only in `time.component.from`. `"ife"` estimates the factors
from all untreated cells, including treated units before treatment (`"notyettreated"`, the default). `"gsynth"`
estimates them from never-treated units only (`"nevertreated"`). When `r` (the number of factors) is not given,
cross-validation chooses it from 0 to 5. `"mc"` chooses its penalty `lambda` the same way.

`"cfe"` takes the known structure through its own arguments:

- **Extra fixed effects** are further columns in `index`, after the unit and the time. For region-by-period effects,
  create that column first: `index = c("id", "time", "region_time")`.
- **`Z` with `gamma`** lets the effect of a covariate that is constant over time change between the periods or blocks of
  periods in the column `gamma`.
- **`Q.type`** gives every unit its own time trend. Name every power: `c("linear", "quadratic", "cubic")`. `"cubic"` alone
  is only the cubed term. If `fect()` warns that the untreated periods hardly show a trend, the counterfactual is an
  extrapolation: use a simpler trend.
- **`r`** adds factors. With the default comparison group, `fect()` does not cross-validate `r` for `"cfe"`. Choose it with
  `r.cv.rolling(method = "cfe")`.

A typical sequence:

1. Fit `"fe"` with `se = TRUE`. Look at the pre-treatment estimates in the gap plot and the tests in `fit$test.out`.
2. If the pre-treatment estimates move away from zero, fit `"ife"` and `"mc"`, and repeat the checks.
   `fect_mspe()` compares the prediction errors of fitted models.
3. With few treated units and no reversal, use `"gsynth"`. Run the checks of the manual's Gsynth chapter (2.5.0 or
   later): `overlap_check()` before any fit, `fect_rank()` to choose the number of factors forward from the treated
   units' own pretreatment outcomes, and `loading_check()` at the chosen rank. The forward rule needs about 15
   pretreatment periods to compare up to five factors. Then use `vartype = "parametric"`
   or `vartype = "conformal"`.

### Binary outcomes

`binary = TRUE` fits a probit model, and the ATT is a change in the probability that the outcome is 1.

```r
data(sim_binary)
fit.b <- fect(Y ~ D + X1 + X2, data = sim_binary, index = c("id", "time"),
              binary = TRUE, method = "ife", r = 1, CV = FALSE,
              se = TRUE, vartype = "bootstrap", nboots = 200,
              parallel = TRUE, cores = 4)
fit.b$est.avg        # ATT on the probability scale
fit.b$est.marginal   # covariates' average marginal effects; est.beta is on the latent index
```

- Without `r` it fits no factors. To choose `r`, give a range and turn cross-validation on: `r = c(0, 3), CV = TRUE`.
- Without factors the fit is the maximum of the likelihood, whatever `tol` is.
- With factors keep the default `tol`. The likelihood often has no maximum, so a smaller `tol` is not a better estimate.
  Refit with `tol = 1e-7` and `max.iteration = 20000` to see how much the ATT depends on the stopping rule, and report it.
- Only the bootstrap and the jackknife are available. Weights, `cm`, `moderator`, `"gsynth"`, `"mc"`, `"cfe"` and
  `dloo` stop with an error. There is no equivalence test, so use the pre-treatment estimates, their F test
  (`fit$test.out$f.p`) and a placebo test.

## Choosing the uncertainty estimate

Set `se = TRUE` to get standard errors, intervals and p-values. `vartype` chooses how:

- `"bootstrap"` (the default) resamples whole units, or clusters with `cl = "column"`. It needs many treated units.
- `"jackknife"` leaves out one unit at a time. It also relies on the number of treated units. In `fect()` it ignores `cl`,
  with a warning, so use the bootstrap when uncertainty must be clustered above the unit.
- When only one untreated unit has an outcome in a period, the effects in that period, the averages that include them
  (often the overall ATT) and the tests that use them have no standard error, whichever of the three you use. This is
  not a failure. `fect()` names the periods, and `fit$lone.cells` marks the observations. Tell the user. Leaving these
  periods out of the data gives the other averages a standard error, and changes what the overall ATT is about.
  With matched pairs and pair-by-period effects, use the bootstrap with `cl` set to the pair instead.
- A message "... observations have no counterfactual" means that no untreated outcome shows what would have happened
  there. `fect()` leaves these observations out, also of the overall ATT. Tell the user how many and in which periods.
- `"parametric"` simulates prediction errors from never-treated units. It is meant for few treated units. It needs
  `time.component.from = "nevertreated"` (as with `method = "gsynth"`), no treatment reversal, not `"mc"`, and at
  least two never-treated units.
- `"conformal"` (new in 2.4.9; check `packageVersion("fect")`) compares each treated unit with the never-treated units, each held out as if it
  were treated, and gives an interval for each treated unit and date with a guarantee that holds in finite
  samples. It works with `"gsynth"`, `"ife"` and `"mc"` and a treatment that never switches off. With `"fe"`
  and no covariates it gives full conformal sets for each treated unit and date, and `conformal_sc()` does the same for synthetic
  control. It gives no standard errors.

With one or very few treated units, do not report bootstrap or jackknife intervals as if they were reliable:
they resample the treated units, and there are too few to resample. Use `vartype = "parametric"` (with
`"gsynth"`) or `vartype = "conformal"`, and say what each rests on:

- The parametric bootstrap needs the factor model to hold for every unit, enough factors, and errors that are
  independent across units and alike for treated units and controls. Its intervals are approximate.
- Conformal intervals need the treated units to be no harder to predict than the never-treated units, and
  at least `1/alpha - 1` never-treated units (19 for `alpha = 0.05`). The tuning must be fixed in advance:
  give a single `r` (or `lambda`) with `CV = FALSE`. A value chosen from the same data, by cross-validation or by
  `fect_rank()`, can break the guarantee. If the user chose `r` that way, say so and show that nearby values lead
  to the same conclusion. With several treated units, the default intervals for averages (`est.att`, `est.avg`)
  have no guarantee; add `conformal.block = TRUE` for the average effect, which needs about `1/alpha` never-treated
  units for each treated unit. Add `conformal.diag = 4` for pre-treatment checks and `conformal.relabel = 999` for a
  test of no effect. The block and relabeling options are not available with `"fe"`.
- The score of the full conformal sets can be the absolute prediction error (the default) or the studentized
  error, which divides it by the unit's pre-treatment root mean squared residual:
  `conformal_sc(..., score = "studentized")`, or `fect(method = "fe", vartype = "conformal",
  conformal.score = "studentized")` (`"fe"` only; `"gsynth"`, `"ife"` and `"mc"` stop). Choose the score before
  seeing post-treatment outcomes, not by which gives the narrower set. A studentized set can be a union of
  intervals, the average over dates has no set, and an exact pre-treatment fit stops the call (use
  `score = "absolute"`). `diag` and `conformal.diag` work, each placebo date using the dates before it (an
  extension of the paper). `plot(x, y.axis = "t")` draws the sets in units of the treated unit's pre-treatment
  residual (not a t-statistic, no critical value); `plot(fc, jp)` draws a full conformal and a Jackknife+
  `conformal_sc` fit together. `plot.fect` draws one fit.

With few treated units and a treatment that switches off, or with fewer than two never-treated units, neither the
parametric bootstrap nor conformal intervals are available. The manual then recommends the jackknife over the
bootstrap. Tell the user that its intervals rest on few treated units.

`nboots` is 200 by default. Use 1000 or more for intervals built from bootstrap quantiles (`ci.method = "basic"`,
`"percentile"`, `"bc"`, `"bca"` in `estimand()`). The manual's chapter on the
bootstrap and jackknife (<https://yiqingxu.org/packages/fect/inference>) explains the choices.

## A first analysis

```r
library(fect)
data(sim_base)
data(sim_gsynth)

fit <- fect(Y ~ D + X1 + X2, data = sim_base, index = c("id", "time"),
            method = "fe", force = "two-way", se = TRUE, nboots = 200,
            parallel = FALSE)
print(fit)               # overall ATT and its interval
fit$est.avg              # the same as a matrix
fit$est.att              # ATT by period relative to onset (1 = first treated period)
plot(fit)                # event-study ("gap") plot with intervals
plot(fit, type = "equiv")  # pre-treatment estimates against an equivalence range
fit$test.out             # F test and equivalence tests of the pre-treatment estimates
```

Few treated units:

```r
oc <- overlap_check(Y ~ D, data = sim_gsynth, index = c("id", "time"))  # can the controls rebuild each treated unit?
rk <- fect_rank(Y ~ D + X1 + X2, data = sim_gsynth, index = c("id", "time"),
                force = "two-way", r = 0:5)  # estimate at every rank; the forward rule's choice
fit.gs <- fect(Y ~ D + X1 + X2, data = sim_gsynth, index = c("id", "time"),
               method = "gsynth", force = "two-way", r = c(0, 5), CV = TRUE,
               cv.method = "forward", se = TRUE, vartype = "parametric",
               nboots = 500, parallel = FALSE)
fit.gs$r.cv                      # number of factors chosen by the forward rule
loading_check(fit.gs)            # treated loadings outside the controls' hull
plot(fit.gs, type = "counterfactual")  # observed and predicted Y(0) for the treated
plot(fit.gs, type = "loading.overlap") # treated loadings against the controls'

fit.cf <- fect(Y ~ D + X1 + X2, data = sim_gsynth, index = c("id", "time"),
               method = "gsynth", force = "two-way", r = 2, CV = FALSE,
               se = TRUE, vartype = "conformal", alpha = 0.1,
               conformal.block = TRUE, conformal.diag = 4, seed = 1234)
print(fit.cf)                    # guarantee level and the block interval for the average
head(fit.cf$conformal$unit)      # an interval for each treated unit and date
head(fit.cf$conformal$diag$unit) # pre-treatment checks; intervals should cover zero
```

`r = 2` is fixed here for the example. In a real analysis, choose it before looking at the outcomes, for example from
theory or an earlier study, and report it. `nboots = 200` and `500` keep the examples fast.

## Effects that differ by a moderator (triple differences)

Researchers use the same triple-difference regression for four different claims. Settle which one the user is making
before fitting anything, because each needs its own assumptions (Zhang, Qin and Xu 2026,
<https://arxiv.org/abs/2612.34049>).

| Claim | Question | What it assumes | Function |
|---|---|---|---|
| Effect modification (EM) in levels | What was the effect in each group? | Parallel trends within each group | `fect_moderate()` |
| EM contrast | Does the effect differ between groups? | Parallel bias: the trend bias is the same in both groups | `fect_moderate()`, checked by `fect_pb()` |
| Negative control (NC) | What was the effect in the target group, using a placebo group to remove bias? | Parallel bias, and no effect in the placebo group (exclusion) | `fect_moderate()`, checked by `fect_pb(contrast = "nc")` |
| Causal moderation (CM) | Would changing the moderator change the effect? | Given the covariates `H`: units with different moderator values are comparable, every value occurs, and parallel trends or parallel bias holds | `fect_cm()` |

All four need a moderator that the treatment does not affect. If treatment can change it, use its value before
treatment; otherwise it is a mediator, and none of these tools applies.

```r
data(sim_mod)    # simulated: M is binary, Mc continuous, H a covariate fixed before the moderator

fit.m <- fect(Y ~ D, data = sim_mod, index = c("id", "time"), moderator = "M")
em <- fect_moderate(fit.m, nboots = 200, seed = 1)
em$estimates     # EM levels, EM contrast, standardized contrast, negative control
em$by.time       # the same by period relative to onset
plot(em)

pb <- fect_pb(fit.m, nboots = 200, seed = 1)
pb$wald          # joint test that the held-out contrasts are zero
pb$equiv         # equivalence test of their average
plot(pb)         # the parallel bias plot

cm <- fect_cm(fit.m, gps = ~ H, data = sim_mod, nboots = 200, seed = 1)
cm$estimates
cm$balance       # balance in H before and after weighting

fit.mc <- fect(Y_c ~ D, data = sim_mod, index = c("id", "time"), moderator = "Mc")
em.c <- fect_moderate(fit.mc, nboots = 200, seed = 1)
em.c$estimates   # least-squares slope and average slope
plot(em.c, type = "curve")   # effects and held-out gaps along the moderator
pb.c <- fect_pb(fit.mc, nboots = 200, seed = 1)
pb.c$flat        # is the held-out curve flat?
```

- **The first stage.** `moderator = "M"` gives each group its own period effects (for a continuous moderator, period
  effects linear in it). Keep this default. `moderator.fe = "common"` shares them across groups, which adds the
  assumption that treated units in both groups have the same untreated trend.
- **The moderator's value.** fect fixes it at each unit's last value before treatment and prints a message if it
  varied before that. A numeric moderator with more than two values is treated as continuous, so turn numeric group
  codes into a factor. With more than two groups, name the two to compare: `levels = c("reference", "target")`.
- **Which row to report.** `fect_moderate()` prints every row whatever the claim. Report the one that matches the
  user's claim. The negative control row means something only if the treatment cannot affect the placebo group.
  When the groups are treated at different times, the plain EM contrast mixes differences in effects with
  differences in timing. The standardized contrast compares the groups at the same calendar and event times.
- **Reading `fect_pb()`.** A Wald test that does not reject is weak evidence when the intervals are wide. In the
  equivalence test, rejecting is the result that supports parallel bias. Its default margin is half the
  post-treatment contrast, which grows when that contrast is itself biased, so choose `margin` on substantive
  grounds before looking at the results. All these checks use periods before treatment; they do not show that
  parallel bias holds afterward.
- **CM asks for more than EM.** `gps` takes covariates fixed within units and measured before the moderator. They
  must include everything that drives both the moderator and the effect, which no data can check. In most
  observational studies, claim effect modification instead. `fect_cm()` takes a binary or continuous moderator.
- **Uncertainty.** These functions run their own bootstrap, so `fect()` does not need `se = TRUE`. The intervals
  are bootstrap percentiles, so use `nboots = 1000` or more for results the user will report. Use
  `vartype = "jackknife"` to leave out one unit (or cluster) at a time, `cl` for clusters, and `cores` for parallel draws.
- **A continuous moderator.** If `n.unsupported` is not zero, some periods cannot show how the effect changes with the
  moderator. Compare the result with `unsupported = "drop"`.
- **Averages without a moderator.** `group =` in `fect()` only averages the effects of one model by group, with period
  effects that all groups share, so different trends in the groups can look like different effects.
  `estimand(fit, "att", "cohort")` and `estimand(fit, "att", "calendar.time")` split the ATT by treatment date and by
  period. They need no moderator, and `keep.sims = TRUE` in the call to `fect()` for intervals.
- **Treatment that switches off.** `fect_carryover()` compares the groups' gaps right after a treatment spell ends
  (discrete moderator only).
- **Limits.** `moderator` works with `method = "fe"` and `force = "two-way"`. It stops with weights,
  `binary = TRUE`, `cm = TRUE`, `Z`, extra index columns, `time.component.from = "nevertreated"`, `carryover.rm`
  and `carryover.period`.

## Diagnostics to run and report

- **Pre-treatment estimates.** The gap plot, the F test (`f.p`) and the equivalence tests (`f.equiv.p`,
  `tost.equiv.p`) in `fit$test.out`. Estimates far from zero before treatment are evidence against the model.
- **Placebo test.** `placeboTest = TRUE, placebo.period = c(-2, 0)` hides the last pre-treatment periods and
  estimates an effect there. It should be near zero. It needs a single `r` (or `lambda`), not cross-validation.
- **Leave-one-out pre-trends.** `loo = TRUE` refits once per pre-treatment period. `dloo = TRUE` (method `"fe"`,
  staggered adoption) gives double leave-one-out placebos.
- **Carryover test.** With treatment that switches off, `carryoverTest = TRUE, carryover.period = c(1, 3)` checks
  for effects that persist after the treatment ends.
- **Factor models.** `plot(fit, type = "factors")`, `type = "loadings"`, and `type = "loading.overlap"`. A treated
  unit whose loadings fall outside the controls' range is a warning sign, because its counterfactual is an extrapolation.
- **Sensitivity.** `fect_sens()` on a fit with a placebo test, then `plot(..., type = "sens")`, gives a Rambachan
  and Roth (2023) sensitivity analysis for violations of parallel trends. Its code is adapted from **HonestDiD**; some Suggested solver packages are needed and the error message lists the missing ones.
  The manual's Sensitivity Analysis chapter (<https://yiqingxu.org/packages/fect/sens>) shows the setup.

## Where the results are

| Slot | Contents |
|---|---|
| `att.avg`, `est.avg` | Overall ATT, over all treated cells. With `se = TRUE`, `est.avg` adds `S.E.`, `CI.lower`, `CI.upper`, `p.value` |
| `est.att` | ATT by period relative to onset, with the same columns plus `count` |
| `eff`, `Y.ct` | Cell-level effects and predicted untreated outcomes (periods by units) |
| `test.out` | F test, equivalence tests, placebo or carryover test |
| `r.cv`, `lambda.cv` | Tuning chosen by cross-validation |
| `est.beta` | Covariate coefficients with inference |
| `remove.id` | Units dropped before fitting |
| `periods.all` | Every period in the data. Present only when `fect()` dropped some |
| `lone.cells` | With `se = TRUE`: observations whose effect rests on one untreated unit, so it has no standard error. Present only when there are any |
| `conformal` | With `vartype = "conformal"`: intervals for each treated unit and date (`unit`), the block, diagnostic and relabeling results, and the guarantee level |

`NA` for an event time means that the data give no estimate there. It is not a zero. Event times count every period in the
data, also one that `fect()` dropped because no untreated unit has an outcome in it.

`estimand(fit, "att.cumu", "event.time")` and its siblings give the cumulative ATT, the log-scale ATT and other
targets. Fit with `se = TRUE, keep.sims = TRUE` first; most targets stop without the saved draws. The cumulative ATT
is not defined when treatment switches off, and the log-scale ATT needs positive outcomes. The manual's Alternative
Estimands chapter (<https://yiqingxu.org/packages/fect/estimands>) explains them.

## Common mistakes to avoid

- Do not invent arguments. Check `args(fect)` or `?fect` before using an option you have not seen work.
- `estimand(fit, "aptt", "event.time")` stops when an average untreated outcome is less than 5 standard errors from zero:
  the ratio has no interval you can trust there. The message says whether dropping the units first treated in certain
  periods solves it, and `tryCatch(..., fect_aptt_error = function(e) e$units)` gives their ids. Ask the user before
  dropping them: the APTT is then about other units. Otherwise report the ATT in levels, or the point estimates from
  `vartype = "none"` and say that they have no interval. Do not shift the outcome to get past the stop.
- Two overall ATTs can differ. `fit$att.avg` averages all treated cells. `estimand(fit, "att", "overall")`, and the
  tables with `by = "calendar.time"` or `"cohort"`, leave out units already treated when first observed, whose
  treatment start is unknown, until they leave treatment. From 2.5.4 on, `estimand()` prints how many cells it leaves
  out, and `onset = "any"` includes them, which gives `fit$att.avg`. Tell the user which one you report. The effects
  for those units rest on the assumption of no carryover, because their untreated periods come after treatment.
- `method = "gsynth"` stops when treatment switches off. `vartype = "parametric"` stops with
  `time.component.from = "notyettreated"`. `placeboTest` stops with cross-validation, so give a single `r`.
- For `"ife"` and `"gsynth"`, fect cross-validates when `r` is not given or is a range such as `c(0, 5)`. A
  single `r` fixes it. For `"gsynth"`, the default rolling CV scores control cells and can miss a factor on which
  treated and control units differ; use `cv.method = "forward"` or `fect_rank()`. `"mc"` works the same way with `lambda`.
- `"cfe"` with the default comparison group does not cross-validate. Given `r = c(0, 3)`, it fits `r = 0`,
  with a message.
- With `CV = FALSE` and no `r` (or no `lambda`), `"ife"`, `"gsynth"` and `"mc"` fit the plain two-way model.
- `alpha = 0.05` gives 95% intervals in `est.att` and `est.avg`. `est.att90` holds the `1 - 2 * alpha` intervals used
  by the equivalence plot, which are 90% intervals only at `alpha = 0.05`.
- `vartype = "conformal"` stops with weights, placebo and carryover tests, `loo`, `cm`, `"cfe"`, binary outcomes,
  `loading.bound` and treatment that switches off. `estimand()`, `effect()`, the equivalence plot and `fect_sens()`
  need bootstrap draws and stop on a conformal fit.
- `fect()` runs in parallel by default. On a shared machine pass `parallel = FALSE` or a small `cores`.
- Report the version (`packageVersion("fect")`), the method, `r` or `lambda`, the variance type and `nboots`.
- An ATT is causal only under the model's assumptions (parallel trends, or the factor structure, plus no
  anticipation and no feedback). Say which assumption carries the result and what the diagnostics show about it.

## Results from an earlier version

Version 2.5.4 corrects the estimates of some models. When the user has numbers or saved fits from an earlier version, refit
and compare if one of these applies, and tell the user what moved:

- Factors with `force = "none"` in `"ife"`, `"gsynth"`, `interFE()` or `binary = TRUE`. Choose the number of factors again:
  one fewer may now be enough.
- `plot(type = "hte", cm = TRUE)` of an `"ife"` fit with factors.
- `"cfe"` with trends (`Q`, `Q.type`), above all with calendar years as the time variable.
- `"cfe"` with extra fixed effects and missing outcomes, with units that change group, or with factors when the outcome
  differs a lot between the groups.
- `"ife"`, `"gsynth"`, `"mc"` or `"cfe"` with a covariate, a `Z` or an outcome whose mean is large compared with its spread. Also
  `"gsynth"` with a covariate that has values in the thousands or more.
- Never-treated units as the comparison group (`time.component.from = "nevertreated"`) when treatment switches off, when
  a treated unit has no outcome before its first treatment, or in `"cfe"` with `Z`, `Q` or extra fixed effects.
- `carryover.rm` in a panel with a missing outcome, covariate or row.
- A period in which no untreated unit has an outcome. The event times after it have moved.
- Weights with `vartype = "parametric"` or an equivalence test. `"cfe"` standard errors with weights.
- `moderator =` with missing outcomes or covariates.
- Intervals of `"aptt"` and `"log.att"` from the parametric bootstrap. These stop on an older saved fit until it is refitted.

A standard error that is now `NA`, or observations that are now left out, are usually not an error: see "Choosing the uncertainty
estimate". The changelog (<https://yiqingxu.org/packages/fect/bb-updates>) has the details.

## Known limits to tell the user about

`fect()` does not correct for these. Mention the ones that apply to the user's fit.

- `force = "none"` when the data have unit and period effects: `"mc"` shrinks these effects, and its ATT is biased. `"cfe"` with
  factors can stop at `max.iteration`, with a warning; `"ife"` fits the same model quickly. Keep the unit and period effects.
- `force = "none"` with `r` set above what the data need: some fits stop at `max.iteration`, with a warning, and their ATT
  can be far off. Give a range, such as `r = c(0, 5)`, so that cross-validation chooses `r`.
- `"cfe"` with trends (`Q`, `Q.type`) and factors can stop at `max.iteration`, with a warning, unless
  `force = "two-way"`. Raise `max.iteration` and compare the ATT.
- `"cfe"` with trends and an extra fixed effect within units (one effect per unit and block of periods, say) needs
  `force = "unit"` or `"two-way"`. The model is the same, and without unit effects the fit can stop far from it.
- Weights that differ by a factor of 100 or more, weights in `"cfe"` fits with trends and `Z` or extra fixed effects,
  and `"mc"` with `force = "none"` can stop early without a message. Refit with `tol = 1e-9` and compare the ATT.
- An effect that rests on two untreated units has a standard error, but its test rejects too often.
- Parametric standard errors can change with the seed. When `fect()` warns about extreme draws, read `fit$boot.diag`,
  run other seeds, and report the range.
- Models with factors, `Z` or `Q` can report an effect that is an extrapolation. `fect()` leaves out only the effects
  that no untreated outcome links to the time before treatment.
- In `estimand()` tables by cohort or calendar time, rows of one or two treated units have intervals that are usually
  too narrow.
- `estimand(fit, "aptt")` stops when an average untreated outcome is close to zero. The rule is strict. Its message says
  what the user can do. With `vartype = "parametric"` and a large effect, the intervals of the APTT and the log ATT cover
  the ratio to the expected untreated outcome, not the realized one.
- `na.rm = TRUE` removes the treatment along with a missing outcome, which can move the start of a treatment spell.

## Where to read more

| Topic | Manual chapter |
|---|---|
| Install, datasets | <https://yiqingxu.org/packages/fect/start> |
| The FE estimator, tests, weights | <https://yiqingxu.org/packages/fect/fect> |
| Other estimands | <https://yiqingxu.org/packages/fect/estimands> |
| IFE and MC, cross-validation | <https://yiqingxu.org/packages/fect/ife-mc> |
| Complex fixed effects | <https://yiqingxu.org/packages/fect/cfe> |
| Binary outcomes | <https://yiqingxu.org/packages/fect/binary> |
| Gsynth (few treated units) | <https://yiqingxu.org/packages/fect/gsynth> |
| Bootstrap and jackknife | <https://yiqingxu.org/packages/fect/inference> |
| Conformal inference (few treated units) | <https://yiqingxu.org/packages/fect/conformal> |
| Effects that differ by a moderator, triple differences | <https://yiqingxu.org/packages/fect/ddd> |
| Other DID estimators, `did_wrapper()` | <https://yiqingxu.org/packages/fect/panel> |
| Sensitivity analysis | <https://yiqingxu.org/packages/fect/sens> |
| Plots | <https://yiqingxu.org/packages/fect/plots> |
| Cheatsheet: every option and what fect changes or refuses | <https://yiqingxu.org/packages/fect/aa-cheatsheet> |
| Changelog | <https://yiqingxu.org/packages/fect/bb-updates> |
