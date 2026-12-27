<!-- markdownlint-disable MD025 -->
# fect 2.5.4

The estimates of `fect()` do not change, except in the fits named below (see "Fixed: fits that stopped too early", "Fixed: factors without unit and period effects", "Fixed: dropped periods and `carryover.rm`", "Fixed: fits with never-treated units", "Fixed: `method = "cfe"` and `moderator =`" and "Fixed: effects that the data cannot show"). The intervals of the covariate plot do, for fits with stored bootstrap draws, and so do the results named under "Fixed".

## New

- **ATT by calendar time and by cohort as tables.** `estimand(fit, "att", "calendar.time")` and `estimand(fit, "att", "cohort")` split the treated cells of the overall ATT into one row per calendar period or per cohort (units first treated in the same period), with standard errors and intervals from the stored bootstrap or jackknife draws.
  - Three new columns give the cells with an estimate (`n_est`), their total weight (`weight`) and the draws that contain the row (`n_draws`). A row found in fewer than half of the draws has no interval.
  - The average of the rows, weighted by `weight`, is the overall ATT.
- **`estimand(..., onset = "any")` averages all treated cells.** A unit that is already treated when first observed and leaves treatment later has treated cells without an event time. `estimand(fit, "att", "overall")` and the calendar-time and cohort tables leave them out, while `fit$att.avg` includes them. With `onset = "any"` they are included, and the overall ATT and its standard error equal those in `fit$est.avg`. The default, `"observed"`, gives the same numbers as before, and now prints how many cells it leaves out.
- **A plot style for papers, by Tianzhu Qin: `preset = "publication"`** in `plot()` and `esplot()`. Black estimates, a clear zero line, larger labels, no title or caption, and more room between the counts and the estimates. The other plots stay as they are.
  - `show.average = FALSE` in `plot()` leaves out the dashed line at the average effect in the calendar-time and covariate plots. The new style leaves it out by default.
  - `average.label = TRUE` prints the average effect as a number in those plots.
- **`unsupported = "drop"` in `fect_moderate()` and `fect_pb()`.** With a continuous moderator, how a period's effect changes with the moderator can be estimated only if the period's untreated cells have at least two different moderator values. In periods that fail this, the default, `"reference"`, keeps the treated cells and uses the first period's value for the missing part, as before. `"drop"` leaves these cells out of the estimate, of the refits that hold out pre-treatment periods, and of every draw.
  - `fect_moderate()`, `fect_pb()`, `fect_cm()` and `fect_carryover()` now return the number of such cells in `n.unsupported` and print it when it is not zero.
- **`fect(group = )` prints a message** when `group` puts units first treated in the same period into different groups: the group averages then rest on one set of period effects shared by all groups, and `moderator =` lets them differ by group. The numbers do not change.
- **A warning when a bootstrap or jackknife interval rests on one treated unit.** No bootstrap draw and no jackknife refit shows the error of this unit's own outcomes, so the interval is too short. In a small simulation with one treated unit and no effect, the 95% bootstrap and jackknife intervals of the overall ATT excluded zero in more than half of the panels.
  - The warning also appears when all treated units are in one cluster of a cluster bootstrap (`cl`).
  - It names an interval that includes this error, if fect has one for the data: `vartype = "conformal"`, or `method = "gsynth"` with `vartype = "parametric"`.
  - No estimate, standard error, interval or p-value changes.

## Changed: no standard error where an effect rests on one untreated unit

- **When only one untreated unit has an outcome in a period, the effects in that period rest on this unit.** No bootstrap draw and no jackknife refit shows its error, so the standard errors were too small. In simulations with one treatment date they were a third of the true spread or less.
- `fect()` still reports the estimates of such effects, now without a standard error, interval or p-value. The same holds for every average that includes one, such as the overall ATT, and for every test that uses one. A message names the periods. The other numbers stay as they were, except some standard errors with never-treated units as the comparison group: a bootstrap draw without this unit used to give wrong effects in other periods too.
  - This covers the bootstrap, the jackknife and the parametric bootstrap. The parametric bootstrap used to stop in most of these panels; it now runs.
  - One unit means one never-treated unit when never-treated units are the comparison group, one untreated unit of the region with region-by-period effects in `"cfe"`, and one cluster with `cl`.
  - If you leave these periods out of the data, the other averages have a standard error. The overall ATT is then about the periods that are left.
  - With pairs or other matched sets of treated and untreated units and set-by-period effects, every effect rests on few units. Use `vartype = "bootstrap"` with `cl` set to the matched sets, which are then drawn as a whole.
  - `fit$lone.cells`, new, marks these observations. `estimand()`, `effect()`, `att.cumu()`, `dloo`, the plots and `fect_moderate()`, `fect_pb()`, `fect_cm()` and `fect_carryover()` follow the same rule.
- **The jackknife refit without such a unit** used 0 as the effect in that period, and a cluster bootstrap draw without it also reported a number there. Both now have no effect in that period.

## Fixed: fits that stopped too early

- **Covariates, `Z`, `Q` or an outcome with a large mean.** `"ife"`, `"gsynth"`, `"mc"` and `"cfe"` estimate the coefficients and the fixed effects in turns until the fit no longer changes. When a variable has a large mean, each step undoes most of the other. The fit then changes little from one round to the next, and `fect()` stopped far from the solution, often without a message. Adding a constant to a covariate should change nothing. In a simulated panel, adding 1,000 moved the ATT of `"cfe"` with one factor from 1.43 to 1.73, of `"gsynth"` from 1.60 to 1.71 and of `"ife"` from 1.43 to 1.49. The means are now taken out before the first round, and all three stay the same.
  - A constant added to `Z` moved the ATT of a `"cfe"` fit from 5.16 to 7.31. A large mean of the outcome moved `"mc"`, `"cfe"` and weighted fits, and `"ife"` fits when it was very large.
  - **Trends in calendar years** (`Q.type`, or years as `Q`) were affected most. With a linear trend by unit and years around 2000, the ATT was 3.15, with a warning that the fit had not converged. A regression on the untreated observations gives 1.93, and so does `fect()` now. With a linear and a quadratic trend it was 1.93 without any warning, and is now 2.04, as in the regression. Refit such models.
  - **Trends by unit or by group of units, in general.** The more treated or missing observations at the end of a unit, and the more powers of time, the more rounds these fits needed. We compared 92 simulated panels with a regression on the untreated observations. They have linear to cubic trends, and some have weights, covariates or region-by-period effects. With periods numbered 1 to 18, the average effect was off by more than 0.1 in 8 of 43 panels, and once by 4.8. With years around 2000 it was off by more than 0.1 in 33 of 49, and once by 17.6. Most of these fits gave no message. In models with unit effects, the trends and the unit effects are now fitted together to the untreated observations. The largest gap is 0.0001, and a cubic trend in a small panel needs 12 rounds instead of about 2,000.
  - **The warning about trends that the data hardly show** (`Q.type = "bspline"`, for example) no longer speaks of thousands of rounds, which such fits do not need any more. It still says that the counterfactual is an extrapolation from a few observations, and now comes only when the untreated periods hold less than a tenth of the squared values of a trend. This holds for every `force`. When the data hardly show the trend of several units, it names the one for which this is worst.
  - **Models without unit effects** (`force = "none"` or `"time"`) had the same problem with such trends and, for `"none"`, with covariates. In a simulated panel with `force = "none"` and a trend by unit in calendar years, the ATT was 5.32. It is now -6.73, as in the regression. The trends of these models are now fitted to the untreated observations together with the constant. We compared 120 simulated panels with a regression. The ATT was off by more than 0.01 in 71 of them and once by 11, and 66 of the 71 gave no message. In these panels the largest gap is now 0.0001, and no fit needs more than 73 rounds.
  - **Cubic trends by unit in calendar years** in a panel of about 16 periods or fewer, with `force = "none"`, or with `force = "time"` and region effects. The constant is then almost a sum of the three powers of the year, and `fect()` left it (or the region effects) out of the model without a message. In 12 simulated panels with 12 periods and `force = "none"`, the ATT was off by more than 0.01 in all of them. The missing constant moved it by up to 3.9, and together with the early stop it was off by up to 6.7. It now agrees with the regression.
  - **Region-by-block effects together with trends by unit** had the same problem, for example region-by-quarter effects with trends in calendar years. In 12 simulated panels with period effects only, the overall ATT was up to 0.016 away from the regression, mostly without a message. In 12 with unit effects it was up to 1.4 away, with a message. It now agrees with it.
  - **Cross-validation with trends by unit** and never-treated units as the comparison group stopped its trial fits early as well, and could choose the wrong number of factors. These fits now use `tol`, not the looser 0.001. `fect()` also says how many of them stopped at `max.iteration`.
  - Other fits of these methods can change slightly, because they now stop closer to the solution. In our comparison of 113 fits whose variables have no large mean, the overall ATT moved by less than 0.003 of its standard error. `"fe"` fits without weights, and `"ife"` and `"gsynth"` fits without covariates and weights, keep their estimates.
  - Fits with covariates need fewer rounds and less time.
- **`"cfe"` with factors and large effects of groups.** The model has effects for every region and period, so numbers added to them should leave the ATT as it is. With factors, `fect()` took large effects of this kind for factors in the first rounds and often did not find its way back. We added random numbers to the region-by-period effects in 40 simulated panels with one factor and a true effect of 1. With a standard deviation of 10, against 0.4 for the noise, the ATT moved by more than 0.1 in 8 of the 40 panels, and once by 15. `fect()` reported that these fits had not converged. With a standard deviation of 1,000, it moved by up to 0.6 in 19 panels without any message. The model without factors is now fitted first and taken out of the outcome, and the ATT stays the same in all 40. Refit `"cfe"` models with factors and extra fixed effects if the outcome differs a lot between these groups, or if `fect()` reported that the fit had not converged.
  - Cross-validation with never-treated units as the comparison group had the same fault. In such panels it chose too few factors, often none.
  - `"mc"`, `"cfe"` without factors and weighted `"fe"` fits stopped a little early when the unit, period or covariate effects in the model were large. In the simulated panels the ATT of `"mc"` moved by up to 0.003 when their standard deviation was 100, and by 0.02 when it was 1,000. It now stays the same.
- **`"gsynth"` and `interFE()` with a covariate in a small unit of measurement,** such as income in dollars instead of thousands of dollars. The fit stopped when the coefficients changed by less than `tol`. These are small numbers when the covariate has large values, so the fit stopped too early. The unit should not matter. In 40 simulated panels with a true effect of 1, multiplying the covariate by 1,000 moved the ATT by up to 0.008, by 10,000 up to 0.08 and by 100,000 up to 0.39, without a message. The fit now stops when the covariates' part of it no longer changes, compared with the size of the residuals, and the ATT is the same in every unit. Refit such models if a covariate has values in the thousands or more. `"ife"`, `"cfe"` and `"mc"` did not have this fault.
- **Parametric bootstrap draws that blew up in `"gsynth"` fits with covariates.** In a published panel on tort reform with `r = 2`, the standard error was 158,668 at one seed, with a warning that the bootstrap had broken down. In 5 of the 1,000 fits of its first step, the data do not determine the loadings. These fits stopped early, so `fect()` did not notice. Four of them gave errors in the millions, and 94 draws used one of these. It now leaves the five fits out, and errors of this size are gone. At this seed the standard error is 1.48, as in the old version with a strict `tol`. It still depends on the seed. With seeds 1 to 10 and 1,000 draws it ranges from about 1.1 to 5.0. The three largest values (2.1, 4.2 and 5.0) come from one extreme first-step draw each, and `fect()` warns about it. A strict `tol` gives the same three values.

## Faster probit fits (`binary = TRUE`)

- **The estimates do not change.** The rounds and the stopping rule are the same, but each round is faster. In simulated panels of 40 to 80 units, fits with factors and 30 bootstrap draws ran about 15 times faster with `QR = FALSE` and about 100 times faster with `QR = TRUE`.
- **A smaller `tol` is not a better estimate.** The likelihood often has no maximum: the predicted probabilities of some observations move to 0 or 1 without end. This happens with factors, and without them for units whose outcome never changes before treatment. Keep the default `1e-5`. A smaller `tol` shows how much the ATT depends on where the fit stops.
  - With factors, in 600 simulated panels with a known effect, `tol = 1e-7` predicted the treated observations worse than the default in every design, and its error in the ATT was no smaller. `tol = 1e-3` stops too early: with treatment assigned at random its ATT was too low by 0.04.
  - Without factors, the maximum of the likelihood is what `glm()` with unit and period dummies gives. In 500 simulated panels of 100 units and 10 periods, the root mean squared error of the ATT was 0.109 at the maximum and 0.080 at the default. With 30 periods it was 0.048 and 0.046.
- **An infinite covariate value,** as from `log(0)`, now stops a probit fit with a message that says so.
- **`fit$test.out` holds the F test of the pre-treatment estimates in probit fits** with `se = TRUE`, and the placebo, carryover and leave-one-out p-values when requested. Before, only the plots showed them. The equivalence p-values in it are `NA`, because there is no natural margin on the probability scale.

## Faster linear factor fits

- **The estimates do not change.** The rounds and the stopping rule of `"ife"`, `"gsynth"`, `"cfe"` and `"mc"` are the same, but a round takes less time. On a Mac, `"ife"` fits with nine covariates and 88 or 104 units ran about 5 times faster. The gain is smaller for `"cfe"`, `"gsynth"` and `"mc"`, and it can differ on other systems.

## Fixed: factors without unit and period effects

- **`"ife"` and `"gsynth"` with `force = "none"` gave biased effects.** They took out the overall average first and then fitted the factors. That is not least squares when a factor and its loadings have averages other than zero, because the overall average then contains a part of the factors. The constant and the factors are now fitted together. Refit such models.
  - In 100 simulated panels with one such factor and a true effect of 2, the bias was -0.35 (`"ife"`) and -0.26 (`"gsynth"`). It is now -0.02 and 0.00.
  - A constant and one factor can also stand for unit and period effects. In 100 simulated panels with such effects, the bias with one factor was 1.16 and 1.09. It is now -0.01 with both methods.
  - Cross-validation now chooses fewer factors in such panels, because no second factor is needed to make up for the constant. If you set `r` yourself, check it again: where two factors were needed before, one may now be enough. With more factors than the data need, some fits do not converge and their ATT can be far off. Take the warning about `max.iteration` seriously, or let cross-validation choose `r` (for example `r = c(0, 5)`).
  - The same correction applies to `interFE()` and to probit fits (`binary = TRUE`) with `force = "none"`.
  - `fit$mu` is now the constant of this model. It can be far from the average outcome, and very large when the data have unit and period effects. Only the sum of the constant and the factors then has a meaning.
  - Fits with unit or period effects, fits without factors, `"mc"`, and `"cfe"` with a given number of factors do not change.
- **Cross-validation with never-treated units as the comparison group and `force = "none"`,** with `cv.method = "loo"` or `"treated_units"`, left the constant in the outcomes of the treated units when it scored a model. In 30 simulated panels with one factor and an average outcome of 5, it chose no factor in 16 and 12 of them. It now does so in none and in one. This also concerns `"cfe"`. The default, `"rolling"`, was not affected.

## Fixed: dropped periods and `carryover.rm`

- **Event times after a dropped period.** `fect()` drops a period in which no untreated unit has an outcome, and says so. Every unit may be treated in it, or the untreated outcomes may be missing. It then numbered the later periods as if the dropped one had never existed, so the effect four periods into treatment was reported at event time 3. The same happened with a period in which no unit has an outcome at all. Event times now count every period in the data.
  - This moves `est.att` and everything else reported by event time: the event-study plot, the counterfactual plot of units with different treatment dates, `est.att.off`, the placebo and carryover tests, `loo` and `dloo`, `balance.period`, `effect()`, and the conformal intervals by event time. A unit whose treatment starts in a dropped period now has that period as its cohort in `estimand()` and `imputed_outcomes()`.
  - The overall ATT, the effects by calendar period and the effect of each cell do not change, with two exceptions. A placebo or carryover test holds out the cells at the event times you name, and those can now be other cells. Cross-validation with `criterion = "moment"` compares errors by event time, and can now choose another model.
  - With one treatment date, the dropped period leaves a gap in the event times. The cumulative ATT is `NA` from the gap on. `esplot()` draws nothing there.
  - In the counterfactual plot of a single treated unit, the bootstrap and jackknife intervals after a dropped period were drawn one period too early. They are now at their own period.
  - `fit$periods.all`, new, lists every period in the data when `fect()` dropped some of them.
  - With `na.rm = TRUE`, a row without an outcome is removed together with its treatment, as before. A spell then starts at its first row that is left.
- **`carryover.rm` gave wrong estimates in panels with a missing outcome, a missing covariate or an absent row.** One missing outcome was enough: the treatment and the outcomes of the units after it were moved by a row, to other periods and units. In a simulated panel with a true effect of 2, one missing outcome among 720 gave 1.63 instead of 2.01. Refit such panels. Complete panels from which no period is dropped, and fits without `carryover.rm`, are not affected.
- **`att.cumu()` and `estimand(fit, "att.cumu", "overall")` give `NA`** when an event time in the window has no estimate, whatever the reason, and `att.cumu()` names it. They used to add up the other event times without a message. A window that runs past the last event time is still cut there, now with a message.
- **Conformal intervals with `method = "fe"`** counted event times from a unit's first treated period with an outcome. When the first treated period had none, the effects and intervals by event time were shown one event time too early, and the last event time had no interval. They now use the event times of the fit.
- **Clearer messages.** `fect_sens()` says which event time has no estimate when there is a gap, instead of stopping with an error about matrix sizes. A placebo or carryover test of a single period, such as `placebo.period = 0`, says so when no outcome is observed in it. `fect()` says so when no treated unit it keeps has an outcome while treated; it used to stop with "'x' is empty", or to give an ATT of `NA` without standard errors.

## Fixed: fits with never-treated units

- **The overall ATT of `"ife"` and `"cfe"` fits with `time.component.from = "nevertreated"` was wrong when treatment switches off.** `att.avg` and its standard error in `est.avg` also averaged the untreated periods after a unit's first treated one. So did the unit average (`est.avg.unit`), the weighted, group and calendar averages. In a simulated panel with a true effect of 2, `att.avg` was 0.58, and is now 2.01. All these averages now take the treated cells only. The effects by event time and the effect of each cell do not change, and neither does anything when treatment never switches off. Refit such panels.
- **Treated units without an outcome before their first treatment, with never-treated units as the comparison group.** Examples are units treated from the first period on that leave treatment later. Their effects cannot be estimated in a model with unit effects or factors. `fect()` skipped them when it fitted the unit effects and then gave the units after them the effect of another unit, so the results of all treated units could be wrong. In a simulated example with a true effect of 2 the overall ATT was 1.59 over the treated cells, and is now 2.01. These units now have no effects, the averages leave them out, and `fect()` prints how many there are. Fits with `r = 1` or more stopped with an error on such panels, and now run. Such a unit also no longer keeps cross-validation from trying factors. If no treated unit has an outcome before its first treatment, such a model stops and says so.
- **`Y.ct.full` in fits with never-treated units** was 0 where a treated unit has no outcome. With factors it held only the factor part for the never-treated units. It is now the fitted value in every cell, as with the other methods.

## Fixed: `method = "cfe"` and `moderator =`

- **Estimates with extra fixed effects were not least squares in some panels.** This concerns region-by-period effects in a panel with missing outcomes, and units that change region over time. It also concerns `moderator =`, which has period effects by moderator group, in the same two cases. `fect()` took out the means of each set of effects once, which is enough only when the groups are balanced. In a simulated panel with units that change region, the ATT was 0.78, and the regression on the untreated observations gives 1.90. The two now agree. Panels without missing outcomes and with fixed regions keep their estimates.
- **`force = "none"` without factors and covariates** left out the constant. `force = "none"`, `"unit"` and `"time"` with extra fixed effects could also differ from the regression. They now agree with it.
- **Never-treated units as the comparison group:** a second set of extra fixed effects was counted twice, and a panel with one never-treated unit did not work. With `Z` and `gamma` giving blocks of several periods, the treated units got the coefficients of the wrong periods. In a simulated panel without noise and with a true effect of 2, the ATT was 4.83. It is now 2.00. Refit such models; those with one coefficient per period, the default, are not affected.
- **Treated units in groups of their own, with never-treated units as the comparison group.** When no treated unit shared a group with a never-treated one, `fect()` left these groups out of the fit of the never-treated units. That is wrong when a never-treated unit changes group, and without unit effects. In a simulated panel in which one never-treated unit changes group, the ATT was 2.28, and is now 2.16, as in a regression.
- **Weighted fits with equal weights.** The first rounds of a weighted fit use more factors than the model has. When all weights were equal, `"cfe"` could stop in these rounds: with `r = 1` and a weight of 1 for every observation, the fit had 11 factors, residuals of 0, and an ATT of 1.21 instead of 1.09. It now goes on to the model that was asked for.
- **Several trends with never-treated units as the comparison group.** The trends of the treated units (`Q`) were not least squares when there was more than one, and cross-validation left these trends out when it scored the treated units. With a cubic trend by unit in a simulated panel, the ATT was 2.21, and is now 2.24, as in a regression. The equivalence test compares the residuals before treatment with a model without factors; that model now includes `Z`, `Q` and the extra fixed effects.
- **`Z.param` and `Q.param`** did not accept the form the manual shows, `Z.param = list(decade = "gdp", era = "pop")`. The form that ran used only the first of two variables given for one grouping. Both forms now work, and a name that does not match stops with a message. Two or more groupings in `gamma` or `kappa` without `Z.param` or `Q.param` stopped with an error; each variable now gets each grouping, as documented.
- **`CV = TRUE` or several values of `r` with the default comparison group:** `"cfe"` does not search over `r` there and used the smallest value without saying so. It now prints a message that names `r.cv.rolling()`, which does.
- **Standard errors of `"cfe"` fits with `W`, `W.est` or `W.agg`.** A bootstrap draw or jackknife refit without any observation at some event time was dropped as failed, whatever else it could estimate. It now counts for everything else, as with the other methods. In a simulated panel of 20 units with three treatment dates, 33 of 100 bootstrap draws had been dropped; the standard error of the overall ATT was 0.164 and is now 0.184. `carryover.rm` with weights no longer stops for `"cfe"`.

## Fixed: effects that the data cannot show

- **Treated observations without a counterfactual.** A region can have no untreated outcome in a period. With region-by-period effects in `"cfe"`, the effects there cannot be estimated, but `fect()` reported a number. It now leaves these observations out, as if their outcome were missing, and says so. The same goes for the other methods when never-treated units are the comparison group and none of them has an outcome in a period. A `"cfe"` fit with never-treated units as the comparison group used to stop when a treated unit was in a group without any of them, while other treated units were not. It now leaves out that unit.
- **Untreated outcomes must link a period to the time before treatment.** Say that the only untreated units with an outcome in period 7 have no outcome in the periods in which the treated units are untreated. Then nothing shows how untreated outcomes changed up to period 7, and the effects there cannot be estimated. `fect()` reported a number, with every method. In a simulated panel, the overall ATT included such effects and was 2.32. They are now left out, with a message, and it is 1.97. If only one untreated unit makes the link, the effects rest on this unit and have no standard error (see above). With factors, `Z` or `Q`, `fect()` checks this link only: a model of this kind can need more untreated outcomes than one link, and an effect it reports can still be an extrapolation. `fect_moderate()`, `fect_pb()`, `fect_cm()` and `fect_carryover()` follow the same rule, by moderator group.
- **Placebo and carryover tests** can hold out the last untreated outcome of a period, or of a region in a period. The observations that lose their counterfactual are now left out of the test, with a message. If the test holds out every untreated outcome of a period, the call stops, as before, and now names the period.
- **`loo = TRUE`** can do the same when it holds out an event time. The average of that event time included numbers for observations without a counterfactual. They are now left out, with a message. If none is left, the event time has no estimate.

## Fixed: averages, tests and cross-validation

- **Placebo and carryover tests over several periods.** A draw or refit without treated observations in one of the periods was left out of the standard error. It now averages the periods it has.
- **Weights.** `est.carry.att` (with `carryover.rm`) and the carryover test with never-treated units ignored `W` and `W.agg`. With `W`, that test could also stop.
- **Residuals of weighted fits.** With `W` or `W.est` and no covariates, the residuals of `"fe"`, `"ife"`, `"gsynth"` and `"mc"` fits were multiplied by the weight, relative to the largest one. Everything computed from them was too small. In simulated panels whose errors have a standard deviation of 1, the residual standard deviation was 0.61, and is now 1.01. Three results depend on it:
  - The default range of the equivalence test was too narrow, so the test failed too often.
  - The standard errors of `vartype = "parametric"` were too small, 0.175 instead of 0.188 on average in these panels.
  - `Y.ct` of the never-treated units was wrong when they are the comparison group.

  The estimates and the bootstrap and jackknife standard errors do not change. `?fect` now says that weights do not enter a treated unit's own regression when never-treated units are the comparison group.
- **`balance.period` with `fill.missing = TRUE`:** the overall ATT of the balanced sample was `NA` when a unit lacked an outcome. It now averages the observed outcomes, as documented. In a placebo or carryover test that leaves a unit with fewer than `min.T0` untreated outcomes, the averages of the balanced sample used the treatment dates of other units; this is corrected.
- **`dloo = TRUE`:** a draw that cannot test one of the cohorts averaged the other cohorts, which is another quantity. It now gives no value for that average.
- **`fit$Y.avg`** has no interval at an event time or period with one treated unit. The interval used to be close to a line.
- **`placebo.period = c(0, 0)`** gave `NaN`. It is now read as `0`; `carryover.period` likewise.
- **`cv.method = "loo"` with `criterion = "moment"`** had no scores, so the first candidate was chosen. The other criteria with weights by event time used the wrong event times.
- **Number of folds with extra fixed effects.** In `"cfe"` fits with never-treated units as the comparison group, cross-validation used as many folds as there are sets of extra fixed effects, whatever `k` was: one fold with region-by-period effects. A single fold is a noisy guide. In 25 simulated panels with one factor, adding a set of groups that changes nothing in the model moved the chosen number of factors in 11. One factor was chosen in 14 panels instead of 20. `k` now holds. The estimates change when another number of factors is chosen, so refit models of this kind that were cross-validated.
- **Held-out outcomes that cannot be predicted** no longer count in cross-validation. With region-by-period effects, a fold can hold out every outcome of a region in a period. Nothing then shows that effect, and the error says nothing about the model. The check covers all sets of groups, `Z` and `Q` together. If no held-out outcome can be scored, `fect()` stops and says what to change.
- **The same outcomes for every number of factors.** With `cv.method = "loo"` or `"treated_units"`, and treated units in groups of their own, more factors leave fewer outcomes that can be scored. All numbers of factors are now compared on the same outcomes. Numbers that would leave fewer than half of them are not compared, and a message says so.
- **`normalize = TRUE` with a large outcome.** The option divides the covariates by the standard deviation of the outcome. When it is several hundred thousand times that of a covariate, such as a share next to an outcome in dollars, `fect()` took the covariate for zero and stopped with an error of `feols()`. With `"gsynth"`, a still larger outcome made the fit lose its coefficients. The answers are now the same at every scale.
- **The columns `MSPTATT` and `MSE` of the cross-validation table** counted observations without an outcome as if the outcome were 0. They now leave them out. They do not affect the choice of the model.
- **`cv.method = "treated_units"`** could stop with "No residuals to score". The blocks are drawn again when none of them holds an outcome to score.
- **`seed` now fixes `gamma.loading`** when cross-validation chooses it (`loading.bound = "simplex"`).
- **`att.cumu(type = "off")`** covers all periods after treatment by default, as `type = "on"` does.

## Fixed: event study plots

- **`esplot()` no longer draws a 0 at an event time without an estimate.** By default it fills only the reference period before treatment that a regression table leaves out, and nothing for a `fect` fit or its tables. `fill.gap = TRUE` fills every gap, as before.
- **The counterfactual plot of one treated unit** had no interval when the periods are years or dates.
- **`print()`** of a fit no longer needs the data and the variables of the original call.

## Fixed: estimands, `fect_iden()` and the moderator tools

- **`estimand(fit, "att", "overall")` on jackknife fits:** in panels with units treated from the first period on that leave treatment later, the standard error included treated cells that the estimate leaves out. It now uses the cells of the estimate. The estimate does not change.
- **`estimand()` reads jackknife fits in which some leave-one-out refits failed.** It stopped before. The standard errors use the refits that worked, as the fit's own do.
- **`fect_iden()` after `fect()` had dropped a covariate** could test another covariate than the one named, or stop. It now looks covariates up by name, leaves dropped ones out of the default list, and stops if you name one.
- **`fect_iden()` reported wrong p-values** with recent versions of fixest: the quadratic terms were missing from the degrees of freedom (`df`), so the p-value was too small, or `NA` with one covariate or with `interaction = FALSE`. The test statistic does not change.
- **Treated rows without an outcome:** `estimand(fit, "log.att")` stopped because it read the missing outcome as 0. It now leaves the row out, as the other estimands do. `estimand(fit, "aptt")` no longer stops as "unreliable" because some draws contain only such rows at an event time. `imputed_outcomes()` gives `Y_obs = NA` for such a row, not 0. In every table of `estimand()`, `n_cells` now counts the cells with an outcome that the fit used. The overall, calendar-time, cohort and APTT tables, and the tables of the placebo and carryover tests, also counted rows without one. The estimates do not change.
- **`fect_carryover()` gives the right reason when it cannot report a difference.** It always said that no untreated periods follow a treatment spell. The cause can also be that only one group has such periods, that the groups have them at different distances from the spell, or that their untreated outcomes cannot be estimated.
- **`fect_moderate()`, `fect_pb()` and `fect_cm()` count event times from the start of treatment.** When a unit's first treated period had no outcome (or a missing covariate), its second treated period was reported as event time 1, and its pre-treatment periods were numbered as if treatment began later. Every period in the data now counts, whether or not anyone has an outcome in it. In panels with missing outcomes or covariates, effects by event time, held-out estimates with their tests, the negative control and the standardized contrast can change. The effect of each group over all treated cells and the difference between groups do not. Refit to get the new event times for a fit saved with an earlier version.
- **`fect_carryover()` counts periods from the end of the spell.** When the first period after a spell had no outcome, the next one was held out and reported as the first. Periods are now counted as in the tools above, also with `na.rm = TRUE`. Estimates can change in panels where outcomes are missing during a spell or right after it.
- **`estimand(fit, "aptt")` stops when its interval cannot be trusted.** The APTT divides the average effect by the average untreated outcome. When that average may be zero, the standard error can be many times too large, and the interval means little. The call used to stop only when the average was zero to ten decimals in some draw. It now stops when, at some event time, the average is less than 5 of its own standard errors away from zero. This holds for bootstrap, parametric and jackknife fits; the jackknife had no such stop.
  - The message names the event times and the units behind them, by the period of their first treatment. When the table works without these units, it says so and gives the code that drops them. The APTT is then about the units that are left.
  - The error object contains the event times, the averages and the ids of the units (see `?estimand`).
  - `vartype = "none"` still gives the point estimates. `?estimand` says how the cutoff was chosen. Calls that worked before can stop now.
- **Intervals of `"aptt"` and `"log.att"` from the parametric bootstrap were too narrow when the effect is large.** They combined simulated effects with untreated outcomes that did not belong to them. In simulations with an effect of 90% of the untreated outcome, the 95% interval of the APTT covered the true value in 59% of the panels, and that of the log ATT in 87%. It is now 91% for both. The estimates do not change. A parametric fit saved by an earlier version has to be refitted for these two.
- **The messages of `estimand()` when `"aptt"` or `"log.att"` stops as "unreliable"** advised the `cells` argument, which neither of them takes. They now name options that work.

## The covariate plot, `plot(type = "hte")`

- **The band now comes from the bootstrap or jackknife** in the default plot of a fit with `keep.sims = TRUE`: the curve is refitted in each draw, on that draw's treated cells. The band of plots with `pretreatment = TRUE`, `cm = TRUE` or `loess.fit = FALSE`, and of conformal fits, is as before.
  - The band of earlier versions comes from the loess fit alone and treats cells as independent, so it was too narrow. `hte.band = "cell"` still draws it, and so does a fit without stored draws, with a message.
  - Near the ends of the covariate, few units support the curve and the new band is still too narrow. `?plot.fect` gives the coverage we found in simulations.
  - The curve and the points do not change, apart from the fixes below.
- **Fixed: `id =` chose the wrong cells.** The plot now shows the treated cells of the units in `id`, and only those.
- **Fixed: fits that use never-treated units as the comparison group** (such as `method = "gsynth"`) stopped with "subscript out of bounds". They now store the values of their covariates, as other fits do. The calendar plot with `covariate.value` works for them too. Refit to plot a fit saved with an earlier version.
- **Fixed: the wrong covariate after `fect()` had dropped one.** When a covariate could not be estimated and was dropped, this plot and the calendar plot with `covariate.value` could use the values of another covariate, without a message, or stop. They now use the covariate you name, and stop if it is the dropped one.
- **Fixed: factors with `cm = TRUE`.** For `"ife"` fits this plot compares two fitted models, and it left the factors out of both. In 40 simulated panels with one factor and true effects of 2 and 3, the plotted values were 1.94 and 2.91 on average. They are now 2.02 and 2.99. `"fe"` fits do not change.
- **Fixed: missing outcomes.** A treated row without an outcome added a value 0 to the plot of a covariate with few values. With `cm = TRUE` it added a point at 0, and the other points averaged over that row too, so they move. Such rows are now left out.
- **Fixed: the calendar plot.** With `normalize = TRUE`, `covariate.value` could miss cells, because the stored covariate values differed from the data in the last digit; refit to plot an older fit. `return.data = TRUE` without a smooth line stopped, and now returns the points. The plot also stopped when the smooth line had exactly two periods; the line now connects them.
- **`return.data = TRUE`** also returns the smooth curve with its band, and the standard error, the number of draws and the type of interval.
- **For the moderator of a `moderator =` fit, the plot stops** and names `fect_moderate()`, which reports effects by that moderator.

## Fixed: the parallel bootstrap

Results of runs that lose no worker do not change.

- **The seed now holds.** fect repeats the lost draws, but the repeats ignored `seed`, so the standard errors changed. Each repeated draw now uses its own random numbers, and the result is the same as when no worker is lost.
- **`loo = TRUE` no longer fails after a lost worker.** The stopped workers stayed in use, so every later leave-one-out refit failed over as well, or R crashed. fect now starts new workers.
- **Lost draws are repeated in parallel.** The parallel repeat always failed, and the draws were computed one after another.
- **The parametric bootstrap with `parallel = TRUE` could stop on a large panel,** with an error about the "total size of the globals exported". Each worker received a copy of everything `fect()` had in memory. It now receives only what it uses, and up to 2 GiB per worker is allowed in every step. It could also stop the first time it ran in a new RStudio project, because all workers wrote the settings file of the fixest package at the same moment.

## Known limits, not changed in this version

These limits are older than this version. We met them while checking it and changed nothing, because a change would alter an estimator or move published estimates, or because we know no better rule yet.

- **`"cfe"` with factors and `force = "none"`** fits the constant and the factors in turn, which is slow when the data have unit and period effects. In 40 simulated panels with such effects, all fits with one factor stopped at 5,000 rounds, with a message. Their ATT was 0.07 away from least squares at the median and 0.39 at most. Cross-validation stops its trial fits earlier than the final fit, to save time, so the scores of `"cfe"` with too many factors are then rough: in ten simulated panels with never-treated controls and leave-one-out scores, up to 56% away from those of `"gsynth"`, which fits the same model. `"ife"` fits the same model in about 14 rounds. Use it, or add the unit and period effects.
- **Trends together with factors** in `"cfe"` can need many rounds, unless the model has both unit and period effects. In 120 simulated panels with one factor, 37 stopped at the default limit of 5,000 rounds, all with a message. None of them had both kinds of effects. After 20,000 rounds the ATT of these fits differed by 0.01 at the median and by 0.31 at most. Use `force = "two-way"`, or raise `max.iteration` and compare.
- **Trends together with extra fixed effects within units,** such as an effect for each unit in each block of periods, in `"cfe"` without unit effects (`force = "none"` or `"time"`). With cubic trends and blocks of five periods, all 40 simulated panels stopped at 5,000 rounds, with a message. The ATT was more than 0.01 away from a regression in 38 of them, and once by 1.6. Add the unit effects, `force = "unit"` or `"two-way"`. The model stays the same, because the extra effects contain them, and with `"two-way"` the largest gap was 0.0001. With other extra effects and weights, a fit can stop a little early without a message. Refit with a smaller `tol` and compare.
- **Very uneven weights.** Weighted fits converge slowly when the largest weight is about 100 times the smallest or more. In five simulated panels the ATT of `"cfe"` with one factor was up to 0.06 away from its value at a strict tolerance. Weighted `"cfe"` fits that combine trends with `Z` or with effects of region by period are slow as well, also with moderate weights. In 4 of 233 simulated panels with weights, `Z` and cubic trends, and without unit effects, the ATT was more than 0.01 away from a regression, and at most 0.04. Refit with a smaller `tol` and compare.
- **`"mc"` with `force = "none"`** takes out the overall average first and shrinks everything else, unit and period effects included. In 40 simulated panels with such effects and a true effect of 2, the bias was 0.75, against 0.01 with `force = "two-way"`. Fitting the constant together with the matrix did not make the error smaller, so we changed nothing. Keep the unit and period effects. These fits also stop early when these effects are very large. With effects of standard deviation 100, against 0.5 for the noise, the ATT was up to 0.02 away from its value at a strict tolerance in ten simulated panels. At 10 it was 0.0005 away.
- **Probit fits with factors** (`binary = TRUE`) depend on where they stop, because the likelihood often has no maximum. Compare the ATT at `tol = 1e-7` with the default, and report it if the two differ much. See "Faster probit fits".
- **Effects that the data hardly show.** `fect()` leaves out effects that no untreated outcome can show. In models with factors, `Z` or `Q` this check is a minimum: such a model can need more untreated outcomes than the check asks for, and an effect it reports can be an extrapolation.
- **Effects that rest on two untreated units** have a standard error, but the tests are not exact. In simulated panels without an effect, three periods after treatment and one of them with two untreated units, a 5% test of the effect in that period rejected 12% of the time with the jackknife and 19% with the bootstrap. For the overall ATT it was 5% and 8%.
- **Rows of one or two treated units** in the tables by cohort or calendar time have intervals that are usually too narrow, because the bootstrap and the jackknife keep each unit's outcomes as they are.
- **Parametric standard errors can depend on the seed** when a few draws are extreme. In the tort-reform panel above they range from 1.1 to 5.0 over ten seeds. When `fect()` warns about extreme draws, look at `fit$boot.diag`, try other seeds, and do not rely on one standard error.
- **APTT.** `estimand(fit, "aptt")` stops when an average untreated outcome is less than 5 standard errors from zero. This is strict: in our simulations it also stopped about four in ten event times whose standard error was sound.
- **APTT and log ATT of parametric fits.** The 95% intervals cover the ratio to the untreated outcome that the model expects, 91% to 94% of the time. They cover the ratio to the realized untreated outcomes less often when the effect is large, about 75% of the time at an effect of 90%.
- **`na.rm = TRUE`** removes a row without an outcome together with its treatment. A treatment spell then starts at its first row that is left.

## Manual

- The imputation estimator chapter has a new section, "How effects vary". It covers effects over time and across a covariate, and says what each assumes.

# fect 2.5.3

Calls without `moderator` do not change, except for two fixes for binary outcomes.

## Fixed: binary outcomes (`binary = TRUE`)

- **`method` other than `"ife"` or `"fe"` stops with a message.** `"gsynth"`, `"mc"`, `"cfe"` and `"both"` were ignored without a message: `"gsynth"` fit the probit with factors on all untreated cells, and `"mc"`, `"cfe"` and `"both"` fit it with no factors. `method = "fe"` is the probit with no factors, as before.
- **Plots of binary fits no longer stop with internal errors.** `plot(type = "equiv")`, and `stats` asking for an equivalence p-value, now stop with a message: there is no equivalence margin on the probability scale. Check pre-trends with the pre-treatment estimates or a placebo test, whose plots now work, as do carryover plots.

## New: tools for treatment effects that differ by a moderator

Following Zhang, Qin and Xu (2026) (<https://arxiv.org/abs/2612.34049>).

- **`fect(..., moderator = "M")`** fits the imputation model with period effects that differ by the moderator.
  - A binary or categorical moderator gets one set of period effects per group. A continuous one gets period effects linear in M. `moderator.fe = "common"` shares them across groups.
  - M is fixed at each unit's last value before treatment, with a message if it varies before that. `moderator.fix = FALSE` uses it as observed.
  - Works with `method = "fe"`.
- **`fect_moderate()`** reports effect modification (EM).
  - Discrete moderator: EM in levels, the EM contrast, the contrast standardized by period and time since treatment, and the negative-control (NC) estimate.
  - Continuous moderator: the least-squares slope, the average slope, and a kernel curve with pointwise and simultaneous bands.
- **`fect_pb()`** tests parallel bias on held-out pre-treatment periods.
  - It returns the held-out EM or NC contrasts, a joint Wald test and an equivalence test, and for a continuous moderator a flatness test and a simultaneous band.
  - `plot()` draws the parallel bias plot; `plot(<fect_moderate>, type = "curve")` draws the moderator curve.
- **`fect_cm()`** estimates causal moderation (CM) by inverse generalized propensity-score weights, with covariate balance and weighted held-out differences.
- **`fect_carryover()`** compares the groups' gaps in the untreated periods right after a treatment spell ends.
- **Inference.** Every function resamples units or clusters and refits the imputation model in each draw (bootstrap, the default, with percentile intervals).
  - `vartype = "jackknife"` instead leaves out one unit, or one cluster, at a time and refits every stage. It reports jackknife standard errors with normal intervals.
  - With the jackknife, the Wald test uses the jackknife covariance and a chi-squared reference, the equivalence test uses two one-sided z-tests, and the simultaneous band and flatness test are sup-t versions.
- **Data.** `sim_mod`, simulated with known effects, and `lawall`, the field experiment of Lawall, Turnbull-Dugarte, Foos and Townsley (2025) (CC0 1.0).
- **Manual.** A new chapter, "Triple Differences", replaces the effect-heterogeneity chapter. It defines the four estimands with a causal diagram and shows each tool on `sim_mod` and `lawall`. The box, calendar and covariate plots are in the Plots chapter, now with the outcome-model route to causal moderation (`cm = TRUE`, `fect_iden()`).

## Binary outcomes in the manual

- **A new chapter, "Binary Outcomes"**, shows `binary = TRUE` on `sim_binary`, a new simulated panel with a 0/1 outcome and known effects on the probability scale.

# fect 2.5.2

## New

- **Binary outcomes work again (`binary = TRUE`).** A probit model with interactive fixed effects for a 0/1 outcome, the estimator of Liu and Xu ("Causal Panel Analysis with Binary Outcomes"). From v2.4.7 to v2.5.1 it stopped with a message (issue #160).
  - It fits on all untreated observations, so treatment reversals are allowed and switch-off effects are reported.
  - Inference: the jackknife or the nonparametric bootstrap, with the selected number of factors held fixed.
  - Cross-validation scores the predicted probabilities and also reports the classification error. Rolling cross-validation uses the training floor of the linear models, `max(min.T0, 2 * (r.max + 1))` (#167). `CV.out` also reports fect 1.1.x's information criterion as `PC`.
  - Weights, `time.component.from = "nevertreated"` and `cm = TRUE` stop with a message.
  - Liu and Xu's replication files use the tag `gsynth-binary-psrm-r1` (v2.4.5 plus binary). Binary results from this version can differ from it, because cross-validation now uses the training floor and selection rule of v2.4.7.
- **`group` may vary over time within units**, for example regime type by country-year.
  - The cohort ATT is then the average effect over each group's treated observations. Cohort-specific dynamic effects are not reported in that case.
  - A `group` that is constant within units works as before.
- **`dloo` runs with `method = "ife"` and no factors** (`r = 0`, or no `r`, with `CV = FALSE`), the same model as `method = "fe"` (issue #216).
  - Set `min.T0 = 1` to keep the units `method = "fe"` keeps; for `"ife"` it defaults to 5.
  - Factor models with r > 0 or with cross-validation still stop.
  - An explicit `r = 0` now prints the message that FEct is applied, as a missing `r` already did.
  - Thanks to Andrew Liang (University of California, San Diego) for the suggestions.

## Changed (results move)

- **`dloo` with covariates uses the fit's own coefficients**, the ones behind the treatment effects, as Li and Strezhnev recommend (issue #204).
  - Before (v2.4.6 to v2.5.1), the coefficients were re-estimated for each cohort and tested period. A covariate model that was wrong for the effects could then pass the pre-trend tests: in the example in #204, both tests passed while the ATT was 3.48 against a true 2.
  - `dloo.beta = "cohort"` keeps the old behavior. Fits without covariates do not change.
  - Thanks to Anton Strezhnev (University of Wisconsin--Madison) for the report and the analysis behind the change.
- **`dloo` uses the weights** (`W`, `W.est`, `W.agg`), which it ignored without a message.
  - Each placebo is the weighted average of its two-by-two comparisons, each comparing the same units at the same weights in both periods.
  - With unit weights, or a unit weight times a period weight, this equals re-fitting the weighted model. Otherwise fect says in a message that it does not.
  - With covariates, `dloo.beta = "cohort"` stops when the fit weights differ across observations.
  - Unweighted fits do not change.

## Fixed (results move)

- **Weights now enter GSC fits on a balanced control panel** (`method = "gsynth"`, or `"ife"` with `time.component.from = "nevertreated"`; issue #207).
  - Before, `W` and `W.est` were left out of the fit without a message when no never-treated unit had a missing observation.
  - Example: on `simgsynth` with unit weights 1, 2 and 3, the ATT moves from 5.543 to 5.533, the value from copying each control unit as many times as its weight.
  - Unweighted fits, equal weights, `W.agg` alone, and panels with a missing control observation do not change. Weighted fits of this kind now take longer.
  - Thanks to Jiye Shin (jayhaja on GitHub) for the report and the proposed fix.
- **`max.iteration` applies under cross-validation on the never-treated paths** (issue #208).
  - Before, these fits stopped after 1,000 rounds whatever `max.iteration` was, with no convergence warning.
  - A fit changes only if it needed more than 1,000 rounds, or if `max.iteration` was set below the rounds it used.
  - Thanks to Jiye Shin for the report.
- **`loo = TRUE` keeps the held-out period out of the fit when units are dropped.**
  - Before, the held-out observations of the remaining units went back into the fit, so those LOO estimates were in-sample residuals, pulled toward zero.
  - A period is affected if its `count.on` in `pre.est.att` is smaller than its `count` in `est.att`. Its estimates, intervals, and F and TOST tests change.
  - Example: in the LOO example of the user manual, the last pre-treatment period drops 2 of 226 units; its MC estimate moves from 0.39 to 1.04, and the TOST no longer rejects.
  - In the same periods, `loo = TRUE` with `cl` no longer stops with an error, and `cfe` with `"nevertreated"` no longer gives units other units' extra fixed effects.
- **`loo = TRUE` and placebo windows with GSC hold out the right periods.**
  - Before, a held-out middle period went back into the fit and the last pre-treatment period was left out. Every LOO estimate but period 0 was wrong, and so was a `placebo.period` window not ending at 0.
  - Placebo windows ending at 0, as in the user manual, do not change.
- **`loo = TRUE` with `method = "cfe"` refits the `cfe` model**, keeping the extra fixed effects and covariates.
- **Jackknife F tests use the jackknife variance.**
  - Before, F was about N times too large and its p-values far too small, for every `vartype = "jackknife"` fit (`test.out`, `loo`, `dloo`).
  - Estimates, standard errors, intervals and the TOST do not change.

## Fixed (now runs, or now stops)

- **`loo = TRUE` with `vartype = "jackknife"` runs**; it stopped with an error.
- **`permute = TRUE` with `method = "cfe"` or `group.fe` stops before the fit.** The permutation test has no estimator for `cfe`, and its p-value compared the `cfe` estimate with a plain FE or IFE model.

# fect 2.5.1

* `fect_sens()` no longer needs the HonestDiDFEct package: its code, adapted from HonestDiD 0.2.8 (Rambachan and Roth, 2023), is now part of fect. Same arguments, same numbers.
* The solver packages it uses are now in Suggests; if one is missing, `fect_sens()` stops and prints one `install.packages()` line.
* The engine is internal and fect exports nothing new, so the fork's other functions (FLCI, other restrictions) are not available through fect.
* Ashesh Rambachan and Jonathan Roth are listed as contributors in `DESCRIPTION`.
* `fect_sens()` is about five times faster with default grids; the reported bounds are unchanged.
* The honest-sensitivity engine treats a left-out moment whose weight in the truncation interval is zero up to rounding (relative 1e-10) as zero, so a duplicated moment no longer makes a bound depend on the BLAS/LAPACK library; `fect_sens()` results are not expected to change.
* `conformal_sc()` and `fect(method = "fe", vartype = "conformal")`: a full conformal set no longer gains or loses a piece when two slopes that are equal in exact arithmetic differ in their last digits.
* Bootstrap and parametric-bootstrap uncertainty estimates no longer run forever when some periods have untreated observations in very few units: after 10,000 resamples of units that leave a period without an untreated observation, `fect()` stops with an error that suggests dropping those periods or units, or using `vartype = "jackknife"`. Fits that worked before give the same results with the same seed.

# fect 2.5.0

Development version and the next CRAN release. Versions 2.4.6 to 2.4.9 were
not released on CRAN; their changes, listed below, are part of this version.

## New features

The steps recommended by Iwasaki and Xu (2026), "Overlap, Overfitting, and
Overconfidence: A Cautionary Note on Low-Rank Panel Methods", for GSC and
IFE-EM analyses. Each reproduces the paper's replication code on the
paper's cases (the exceptions are under "Differences from the replication
code" below).

* `overlap_check()`: the overlap check that needs no rank. Before any fit,
  each treated unit's demeaned pretreatment path is rebuilt from the
  never-treated units with non-negative weights that sum to one, and its
  error is compared with the never-treated units' errors when each is
  rebuilt from the others. Unit and adoption-cohort tables (error,
  percentile, flag, weight in the average effect, reasons a unit is not
  assessable); `print()` and `plot()` methods. The paper uses
  `level = 0.90`.
* `fect_rank()`: GSC at every candidate rank, scored by how well each rank
  predicts the treated units' own pretreatment outcomes, with the forward
  window and the leave-one-out window (Xu 2017, Algorithm 1), weighting each
  unit by its share of the treated post-treatment cells. Returns both picks,
  whether the forward window is long enough (8 forward predictions at the
  largest rank for units carrying 80% of the weight), and the estimate and
  the extrapolation share at every rank (`se = TRUE` adds intervals).
* `cv.method = "forward"` in `fect()` (GSC only): chooses the rank with the
  forward rule and fits at it; the rule's table is in `fit$rank.forward`.
* `loading_check()`: the loading check at the chosen rank. A treated unit is
  flagged when its loadings lie outside the controls' convex hull by more
  than the noise in its own loading estimate allows (squared distance in
  the metric of its sampling variance against a chi-square cutoff). Also
  reports the share of treated post-treatment counterfactuals outside the
  observed outcome range. `trim = TRUE` drops the flagged units, chooses the
  rank again and refits; the trimmed estimate is reported beside the full
  one.

## Differences from the replication code

* `overlap_check()` solves its least-squares problems on the simplex exactly
  at any number of donors (quadprog on an active set). The replication code
  switches to an iterative solver (osqp) above 200 donors, which can stop
  short of the minimum. On the paper's cases the two agree to 1e-8 except in
  six cases with 236 to 1,040 donors; in four of them the replication code
  counts units as assessable, and flags some, whose donors rebuild one
  another almost exactly, a yardstick fect reports as collapsed.
* `loading_check()` measures the distance to the hull exactly; above 400
  controls the replication code takes 3,000 Frank-Wolfe steps, which differ
  by up to 6e-6 (no flag changes on the paper's cases).

## Other changes

* quadprog moves from Suggests to Imports.
* `vartype = "parametric"` with IFE-EM (`method = "ife"`,
  `time.component.from = "notyettreated"`) still stops: the parametric
  bootstrap needs factors estimated without the treated units' outcomes. The
  paper's experimental bootstrap for IFE-EM is not included. The error
  message now also points to conformal intervals (`vartype = "conformal"`),
  which support IFE-EM.
* Existing results are unchanged.

# fect 2.4.9

Development version.

## New features

* New `vartype = "conformal"`: date-specific conformal intervals, one for
  each treated unit and post-treatment date (in `fit$conformal$unit`), by the
  Jackknife+ for full-path estimators of Liu and Xu (2026), "Unit-Level
  Conformal Inference for Panel Counterfactuals"
  (<https://arxiv.org/abs/2611.19209>). For `method = "gsynth"`,
  `"ife"` and `"mc"` with an absorbing treatment. It supersedes the June
  design (#143), which was never released. The paper's full conformal
  inference, for target-date estimators, is not implemented.
* `conformal.diag = m`: the paper's pre-treatment diagnostics at each treated
  unit's last m pre-treatment dates. Each date is treated as if the unit had
  adopted then, and the interval and p-value test a pseudo-effect of zero.
  They fill the pre-treatment rows of `est.att` (event times 1 - m to 0) and are in
  `fit$conformal$diag`. The paper uses m = 4.
* `conformal.block = TRUE`: the block Jackknife+ for averages over treated
  units, with a coverage guarantee for the average effect. The complete
  never-treated controls are split at random into blocks of the size of the
  treated group, each control matched with one treated unit, and N = G + 1.
  It covers common and staggered adoption. The partition is in
  `fit$conformal$block`.
* `conformal.relabel = B`: the relabeling test of the sharp null of no effect
  in any treated cell, with B random relabelings, one refit each. p-values
  for the overall average and for each event time are in
  `fit$conformal$relabel`, with the relabeled average-effect paths.
* A message when cross-validation chose `r` or `lambda` for a conformal fit,
  naming the value and how to fix it (`CV = FALSE`).
* The gap plot of a conformal fit carries a caption on what the averaged
  intervals rest on, and `print()` reports the block, diagnostic and
  relabeling results.
* The never-treated controls are the calibration pool. Point estimates are
  the ordinary fit's, `S.E.` is `NA`, and the p-value is dual to the interval.
* The tuning (`r`, `lambda`) is frozen from the original fit. A value chosen
  by cross-validation on that fit can break the exchangeability the
  guarantee needs, and `fect` does not check it. Fix it in advance with a
  single `r` (or `lambda`) and `CV = FALSE`.
* The pool of an interval is fixed by the observation pattern. Controls
  outside it supply no score but stay in every fold fit as training units.
  They are counted in `n.excluded`.
* A control in the pool whose fold fit fails is kept with an infinite score.
  `N` and `q` do not change, the interval is widened or unchanged, and with
  at least `q` failures it is the whole real line. Failures are counted in
  `n.failed` (and `n.failed.folds`, `n.intervals.affected`) and one warning is
  issued. The guarantee for failed folds holds relative to a
  finite reference completion, and for the pool it is conditional on the
  observation pattern.
* The calibration index `q` is the largest integer with `q = 0` or
  `(2q - 1)/N <= alpha`, compared in double precision with no tolerance and
  with the same expression as the p-value. Pass `alpha = 0.1`, not
  `1 - level`.
* `alpha` must lie in (0, 1) with `vartype = "conformal"`.
* The intervals for the ATT by event time (`est.att`), the average ATT
  (`est.avg`, `est.avg.unit`) and the calendar-time ATT average the fold
  predictions and the control's errors over cells, unless
  `conformal.block = TRUE`. With several treated units their coverage is
  not established by the unit-level theorem. `print()` and the gap plot say
  so.
* A coverage study is in `tests/coverage-study/conformal_v2_coverage.R`
  (gsynth, one treated unit; results in
  `tests/coverage-study/results/conformal_v2_coverage.md`).
* Full conformal inference for target-date estimators (Liu and Xu 2026,
  Sec. 2.3). `fect(method = "fe", vartype = "conformal")`, which stopped
  before, now gives a full conformal set for each treated unit and date,
  using the target-date form of the fixed-effects imputation (the treated
  unit's pre-treatment mean plus the controls' change to the date; the unit
  or time mean with `force = "unit"` or `"time"`). The scores are affine in
  the candidate effect, so the sets are computed exactly, and each is a
  single interval (every control's weight on the treated unit lies in
  [0, 1]). With one treated unit and a control missing an outcome, the
  target-date estimate can differ from fect's; `fect` says so, and
  `est.att` and `est.avg` then hold the target-date estimate.
  With one treated unit, `est.att`, the calendar-time ATT and `est.avg`
  (the effect averaged over the post-treatment dates) carry its sets; with
  several, the sets are by unit and date. `conformal.diag` works; covariates,
  `force = "none"`, `conformal.block` and `conformal.relabel` stop.
* New `conformal_sc()`: full conformal inference or the Jackknife+
  (`procedure = "full"`, the default, or `"jackknife+"`) for synthetic
  control and other target-date estimators, given as `rule = "sc"` (the
  default: ridge-simplex synthetic control, `eta = 1e-5`, needs quadprog),
  `"did"` or a function of the
  held-out unit's pre-treatment outcomes and the training units'
  pre-treatment and target-date outcomes. Affine rules get exact sets
  (a user rule's affinity is checked numerically and at the ends of its
  set), others a grid with flags when the set reaches its ends. It also gives the set for each treated unit's effect
  averaged over its post-treatment dates and pre-treatment placebo dates
  (`diag`). On Proposition 99 and German reunification it reproduces the
  paper's DID and synthetic control results, full conformal and Jackknife+,
  to 1e-8. quadprog is added to Suggests.
* `conformal_sc(score = "studentized")` and `fect(method = "fe", conformal.score = "studentized")` divide each unit's absolute prediction error by its pre-treatment root mean squared residual; the default stays `"absolute"`.
* `plot(x, y.axis = "t")` draws studentized conformal fits in units of the treated unit's pre-treatment residual, and `plot(fc, jp)` draws a full conformal and a Jackknife+ fit together.

## Documentation

* New book chapter, "Conformal Inference" (Chapter 8), on the idea, the
  conditions behind the guarantee, and its use with one and several treated
  units. It replaces the conformal section of Chapter 7, which is renamed
  "Bootstrap and Jackknife" (formerly "Inference"). The chapters after it
  are renumbered; their file names and web addresses are
  unchanged.

# fect 2.4.8

Development version, not yet on CRAN.

Version 2.4.7 was a development version on GitHub and was not released on
CRAN. Its changes are listed under fect 2.4.7 below and are part of this
release.

## Changes that affect results

* `loading.bound = "simplex"` with `force = "unit"` or `"two-way"` now fits
  each treated unit's intercept jointly with its constrained loadings. Before,
  the loadings were fitted with no intercept and the intercept was then set to
  the mean of the leftover residual, so a unit's loadings absorbed its level
  whenever the estimated factors were not centred over its pretreatment
  periods (always the case for a trend factor), and adding a constant to a
  treated unit's outcome changed its estimated loadings and the ATT. The
  intercept is still not bounded. The fit now centres the unit's outcome and
  the factors over the unit's own pretreatment periods, which solves the joint
  problem exactly with the same `gamma.loading`, by Newton's method on the
  dual (the previous solver is the fallback). `gamma.loading` chosen by
  cross-validation centres within each training fold. `loading.proj.resid` is
  now the norm of the joint-fit residual. Estimates with `force = "unit"` or
  `"two-way"` change, sometimes substantially; `loading.bound = "none"` and
  `force = "none"` or `"time"` do not change. On a simulated design with five
  treated units and `gamma.loading = 1e6`, adding 10 to one treated unit's
  outcome moved the ATT from 0.512 to 1.607; it is now 0.647 in both cases.
* `did_wrapper(se = "boot")` is now a cluster bootstrap that keeps a unit
  drawn more than once as separate units. Before, each draw kept every drawn
  unit only once (`data[unit %in% drawn, ]`), so a draw held about 63% of the
  units and the standard errors were too small. On `simdata` with
  `method = "twfe"`, the bootstrap SE moved from 0.316 to 0.404 (the clustered
  SE is 0.427).
* `did_wrapper(se = "jackknife")` now reports the jackknife standard error,
  sqrt((n - 1) / n * sum((theta_i - mean)^2)), with a normal interval and
  p-value. Before, it reported the standard deviation of the leave-one-out
  estimates, about sqrt(n) times too small, with bootstrap-style quantile
  intervals. On `simdata` with `method = "twfe"`, the SE moved from 0.031 to
  0.429.

* Bootstrap refits with a collinear covariate started from misplaced
  coefficients. When `feols()` drops a covariate that is collinear in a
  resampled panel, `align_beta0()` read the coefficient names after
  `as.numeric()` had dropped them, so it placed the starting values by
  position and every later coefficient moved one slot. The main fit is not
  affected (fect drops such covariates first), but bootstrap refits are: the
  EM solver can then stop at `max.iteration` far from the solution. In the
  gsynth-revisit reanalysis of Carter (2025) "dem-filter" (`method =
  "gsynth"`, parametric bootstrap, 200 draws), one simulated-error draw had
  prediction errors up to 2,557 on an outcome between about -3 and 3, and it
  set the error covariance of every replicate: the SE was 35.8 and is now
  0.083. Standard errors change for fits in which `feols()` drops a
  collinear covariate inside a bootstrap draw. Cross-validation scores change
  for fits in which it drops one inside a CV fold, so the chosen `r`, and with
  it the point estimate, can change too (with `r` fixed, point estimates do
  not change). On the first 80 units of `simdata` with `X0` equal to `X1`
  except on one control row, `fect(Y ~ D + X1 + X0 + X2, method = "ife",
  r = c(0, 3), CV = TRUE, k = 10, seed = 5)` scores r = 3 at an MSPE of 12.24
  instead of 11.07; the chosen `r` (2) and the estimate stay the same there.

* `carryover.rm` now removes the marked cells from the fit. Before, the cells
  were marked but stayed in the fit as untreated controls, so `att.avg`,
  `beta` and the fit were exactly the same with and without the argument, and
  only `carry.att` was computed (from a fit that contained the cells). Now
  they enter neither as treated nor as control observations, and the fit
  equals the fit on the panel with those rows deleted. On `simdata`
  (`method = "ife"`, `r = 1`, `force = "two-way"`, `carryover.rm = 2`) the
  ATT moved from 3.389 to 3.930 and `carry.att` from (-0.360, 0.037) to
  (-0.084, 0.079). Fits that use `carryover.rm` change; others do not. The
  window is now counted by period position in both balanced and unbalanced
  panels: on a balanced panel with a time step other than 1 (say, data every
  5 years) it was built from raw time values and marked nothing, without a
  message; it now removes the next `k` observed periods, as on an unbalanced
  panel. Cells removed by `carryover.rm` are coded 6 in `obs.missing` (before,
  only with `carryoverTest`) and are `TRUE` in `sample`, as before.
* The EM loop for models with neither factors nor covariates (`fe_ad_iter`)
  now obeys `max.iteration`. Before, it stopped at 501 rounds whatever
  `max.iteration` was, without a warning. It starts from fixest's exact
  two-way fit, so at the default `tol` it runs one round on ordinary panels
  and nothing changes; on chain-like panels with a tight `tol` it now runs to
  `max.iteration` and warns when it does not converge, and with
  `max.iteration` below 500 it stops earlier than before.

## New features

* Bootstrap breakdown check. With `se = TRUE` and `vartype = "bootstrap"` or
  `"parametric"`, the fit now has `boot.diag`: the SD of the draws of
  `att.avg` (the reported `S.E.`, unchanged), a robust spread (their
  interquartile range divided by 1.349, equal to the SD for normal draws),
  their ratio, the count of draws more than 20 interquartile ranges from the
  median, and the count of failed draws. fect warns, and `print()` shows the
  check, when the SD is more than 5 times the robust spread and at least 20
  draws are usable. For the parametric bootstrap `boot.diag` also counts the
  simulated-error draws of the first step that failed or are extreme, and
  `print()` and `summary()` show those counts. With `para.error = "ar"` (the
  default when cells are missing) an extreme first-step draw widens every
  replicate while the final draws look normal, so the first step has its own
  check: fect also warns when, with at least 20 usable first-step draws, one
  of them is extreme or the SD of their largest errors is more than 5 times
  its robust spread (`sim.breakdown`; `cause` says which check fired). The
  warning says not to report the S.E., interval and p-value of the average
  effect, that the S.E. by period are affected too, and how to cross-check
  (jackknife, the unit bootstrap, `para.error = "empirical"`). `boot.diag`
  also has `sd.trim`, the SD without the draws more than 20 interquartile
  ranges from the median, and `n.dropped`, their count; neither is used for
  the S.E. In the gsynth-revisit reanalysis of Carter (2025) the first-step
  check fires on all four autocracy outcomes and not on the corrected
  dem-filter fit; it fired on none of 80 simulated coverage-suite fits. The cause found in the
  gsynth-revisit reanalysis: in 02 Gilens "tort" (`method = "gsynth"`,
  `r = 2`, 26 controls, 18 of them with a constant outcome), 5 of 1,000
  first-step refits drew too few distinct control units, so the two factors
  and the unit intercept were nearly collinear over the pretreatment years
  (condition number 1e11 to 1e13). The simulated errors of those refits were 5
  to 19 million. Each replicate draws a simulated error for each of the 23
  treated units from that pool, so 94 of the 1,000 replicates picked up one of
  them, and the SE was 158,668 for an ATT of -3.24. The robust spread is 1.36
  and the ratio 116,814. In 34 McNamee "pop" (`r = 3`, 4 treated units) the
  loading regressions are ill-conditioned in every refit (condition number
  about 1e6, the main fit included) and the simulated errors are
  heavy-tailed; the check fires there too. Whether to report the robust
  spread, or to drop such draws, is left open; the reported `S.E.` is the SD
  as before.
* IFE-EM convergence. For `method = "ife"` with
  `time.component.from = "notyettreated"` (and `method = "fe"`, the same EM
  routine with no factors), `print()` and the new `summary()`
  method say how the EM fit stopped: the number of rounds and the final
  relative change against `tol`, or the round cap it hit. The fit stores them
  as `convergence` (and the final change as `rel.change`). fect
  already warned when EM hit `max.iteration` (2.4.3); a fit can also meet
  `tol` while its estimate still moves (in the reanalysis, Alcocer
  "homicides" met `tol = 1e-5` after 3,432 rounds and moved 0.56 published SEs
  under a tighter stop).

## Bug fixes

* `did_wrapper(method = "cs_never")` and `"cs_notyet"` now need did 2.5.1 or
  later and stop with a message on an older version. On unbalanced panels, did
  before 2.5.1 reports a (cohort, period) cell it cannot estimate (no treated
  rows in that period) as an effect of 0, which `aggte()` then averages in, so
  the overall and event-time effects shrink toward zero; it can also segfault
  when a cell's comparison group has rows in only one of the cell's two
  periods. did 2.5.1 returns `NA` for such cells and drops them from the
  averages. On a simulated unbalanced panel with a true effect of 1, the
  overall effect was 0.331 with did 2.3.0 and 0.992 with did 2.5.1.
* fect now needs fixest 0.14.0 or later. fixest 0.13.2 and earlier can corrupt
  R's memory when they index a variable (`fixest:::cpp_to_index()` leaves two
  new R objects unprotected), so R can crash at random during a later garbage
  collection. In fect this hit `did_wrapper()`, which calls `fixest::feols()`
  once per bootstrap replicate: with `method = "st"`, `se = "boot"`,
  `nboots = 200` on `hh2019`, 2 runs in 34 died with "Future ...
  interrupted" (a worker segfault), and a sequential run crashed R itself.
  fixest 0.14.0 adds the missing `PROTECT` calls.
* `did_wrapper()` with `method` left at its default stopped with "the
  condition has length > 1"; it now runs `method = "twfe"`.
* `fect_sens()`: the default `post.periods` (all post-treatment event times)
  stopped with a dimension error, because `1:n - a - b` is read as
  `(1:n) - a - b`; `parallel = TRUE` with `cores` stopped with "object 'cl'
  not found"; and setting `periodMbarvec` or `periodMvec` to `NULL` also
  dropped the overall results (setting `Mbarvec` or `Mvec` to `NULL` stopped).
  Each part is now computed and stored on its own.
* `fect(carryover.rm = 3L)` was ignored without a message because only class
  "numeric" counted; any number now works.
* `carryover.rm` is now checked: anything other than a single non-negative
  whole number stops (before, `"a"` or `c(1, 2)` were ignored and `2.5` was
  truncated). `0` means none. A value that marks no cell gives a message. With
  `time.component.from = "nevertreated"` (and so `method = "gsynth"`) it has
  no effect and is ignored with a warning. `permute = TRUE` with
  `carryover.rm` stops, because the permutation refits would use the removed
  cells as controls.
* `loo = TRUE` with `carryover.rm` no longer stops with "arguments must have
  same length".
* `method = "both"` at its defaults (`r = NULL`, so `r = 0:5`) stopped with
  "the condition has length > 1"; it now runs.
* `plot(type = "hte")` without `covariate` stopped with "'length = 3' in
  coercion to 'logical(1)'" for every fit. A fit with one covariate now uses
  it; with several the plot asks for one; with none it stops with a message
  asking for a moderator matrix.
* `fect(carryoverTest = TRUE)` without `carryover.period` now stops with a
  message (it stopped with "object 'II.origin' not found").
* `fect(placeboTest = TRUE)` without `placebo.period` now stops with a message.
  Before, it ran no placebo test (`est.placebo` was `NULL`), or stopped with an
  unrelated error when the model had covariates.
* `get.cohort(varname = ...)` stopped because the new column names were never
  set.
* The F test for no pre-trend (`fit$test.out`, `plot(type = "equiv")`) no
  longer stops the fit with "missing value where TRUE/FALSE needed" when the
  pre-treatment window has a single treated unit. Its small-sample factor
  (N_bar - q) / ((N_bar - 1) q) is 0/0 when N_bar = 1; the test now reports
  `NA`, with the message it already gave for too few treated units. This
  includes a window of one period (`pre.periods = 0` or `-1`). Seen on a
  replication panel with one treated unit that is treated in one period.

## Documentation

* `?fect` (`tol`) says how far a fit at the default `tol = 1e-5` can sit from
  a fully converged one on slowly converging real panels (in the
  gsynth-revisit reanalysis of 17 published IFE fits, 5 moved more than 0.1
  published S.E. after 20,000 rounds, the largest 0.56 S.E.) and how to check
  a fit. The defaults (`tol = 1e-5`, `max.iteration = 5000`) do not change.
* `loading.bound = "simplex"` is now described as experimental, and the user
  manual no longer recommends it. It has not appeared in a published paper,
  it trades bias for variance as synthetic control does, it does not fix a
  lack of overlap, and its intervals have not been checked. The gsynth
  chapter and `?fect` say so and recommend checking overlap with
  `plot(type = "loading.overlap")` instead. The default (`"none"`) does not
  change.
* The "Bounded factor loadings (experimental)" section of the gsynth chapter
  of the user manual describes the joint intercept fit and says how estimates
  from earlier versions differ; `?fect` (`loading.bound`) says the same.
* The user manual and the help pages were checked against the code, and
  statements that contradicted it were corrected. Among them: `vartype`
  defaults to `"bootstrap"` for every method, including `method = "gsynth"`
  (the manual said `"parametric"`); `cv.rule` defaults to `"min"`; `min.T0`
  is 1 for `method = "fe"`; `method = "cfe"` cross-validates `r` only with
  `time.component.from = "nevertreated"`; the codes of `obs.missing`; the
  `bound = "min"` line, box-plot whiskers and HTE bands of `plot()`; the
  `cfe` argument of `fect()` and four arguments of `print.fect()` do nothing;
  `?plot.fect` documents the `type` values, `stats` values and the calendar
  filters; `?did_wrapper` documents each method, `se` option and output
  column; `gs2020` and `hh2019` are replication data, now with their
  variables described.
* New reference material, checked against the code. The cheatsheet chapter
  of the user manual has a guide to choosing a method and tables of the
  option combinations that `fect()` changes or refuses;
  the plots chapter has a table of what each plot type needs from the fit.
  The "Value" section of `?fect` now lists every slot of a fit, with the
  columns of the `est.*` tables and the components of `test.out`.
  `?fect` now documents `alpha` (and the 90% intervals it sets), `max.missing`,
  `fill.missing`, `f.threshold` and `normalize`; `?sim_base`, `?sim_gsynth`,
  `?simgsynth` and `?turnout` describe their variables, and `?simdata` gives
  the correct unit identifiers (101 to 300).

# fect 2.4.7

Development version, not yet on CRAN.

Version 2.4.6 was a development version on GitHub and was not released on
CRAN. Its changes are listed under fect 2.4.6 below and are part of this
release.

## Changes that affect results

Each bullet names the fits whose numbers change.

* `estimand()` now reads each bootstrap or parametric replicate through its
  own units (`fit$colnames.boot`). Its SEs and CIs for `"att"` with
  `by = "overall"`, `"aptt"`, `"log.att"` and the placebo and carryover series
  were wrong (3-6 times too small on `turnout`) unless the treated units were
  the first columns and adopted at one time (fect #141, #150; gsynth #37,
  #60).
* `imputed_outcomes(replicates = TRUE)` now returns each replicate's own
  treated cells: a unit drawn twice appears twice, so the row count varies by
  replicate, and the mean of `eff` within a replicate is its `att.avg.boot`
  draw. Before, every replicate reused the original cells.
* `effect()` now takes the variance type from the fit (`fit$vartype`), not
  from the call, and so does `estimand(fit, "att.cumu", "event.time")`;
  parametric fits whose `vartype` was not typed as a string (gsynth's
  default, or a variable) got CIs centred near 0 (gsynth #37, #75).
* `att.cumu()`, and so `estimand(fit, "att.cumu", "overall")`, now gives
  parametric fits a normal CI and p-value (estimate +/- z * SE); it took the
  quantiles of the parametric draws, which are centred near 0.
* The cumulative ATT (`att.cumu()`, `effect(cumu = TRUE)`,
  `estimand("att.cumu")`) is now the running sum of the per-period ATTs, as
  documented. It was k times the average effect over all treated cells in
  event times 1 to k, which differs when the number of treated units changes
  over event time (on `turnout`, `method = "gsynth"`, `r = 0`: 21.50 instead
  of 8.26 at k = 10). The `weighted` argument of `att.cumu()`, which had no
  effect, now chooses: `FALSE` (the new default) gives the running sum and
  `TRUE` the old estimate (for jackknife fits with a new S.E.; see the next
  bullet). `att.cumu()` and `effect()` now report the same S.E. (gsynth #75),
  and the same interval and p-value in every row (see the next bullet for
  the first row).
* The first row of `att.cumu()` (the window of one event time) now follows
  the rule of the other rows; it was copied from `fit$est.att`. For
  bootstrap fits it now has the percentile interval and p-value of the
  replicates, as `effect()` does (on `simgsynth`, `method = "ife"`, `r = 2`,
  `nboots = 200`, `seed = 1`: [-0.106, 2.921] with p = 0.10, instead of the
  normal interval [-0.322, 2.875] with p = 0.117). For parametric fits with
  `ci.method = "basic"` it now has the normal interval and p-value of the
  other rows (`method = "gsynth"` on the same data: [-0.143, 2.615] with
  p = 0.079, instead of the basic interval [-0.101, 2.535] with p = 0.08).
  Parametric and jackknife fits with the default `ci.method = "normal"` do
  not change (fect #153).
* For jackknife fits, `att.cumu()`, `effect()` and `estimand("att.cumu")`
  now report the jackknife S.E. of the cumulative ATT, computed as for the
  fit's own jackknife SEs, with a normal interval and p-value. `att.cumu()`
  used the spread of the leave-one-out estimates, about sqrt(N - 1) times
  too small for N units (on `turnout`, 47 units, `method = "gsynth"`,
  `r = 0`, at event time 10: 5.29 instead of 35.50; with `weighted = TRUE`,
  5.73 instead of 38.42), and took their quantiles as the interval.
  `effect()` was sqrt(N/(N - 1)) times too large (35.89, about 1% here) and
  used t critical values.
* For parametric fits, `effect()`, and so
  `estimand(fit, "att.cumu", "event.time")`, now gives the normal interval
  and p-value, as `att.cumu()` and the fit's own intervals do. It used a t
  critical value with `nboots - 1` degrees of freedom, so its intervals were
  wider (by 0.6% at the default `nboots = 200`, 2.5% at 50). The SEs do not
  change.
* For fits made with `W` or `W.agg`, `estimand()` and `effect()` now use
  those weights, in the estimates and in every replicate, as `?estimand`
  said and as `fit$att` and `fit$att.avg` do. So
  `estimand(fit, "att", "overall")` now equals `fit$att.avg`, with the SE of
  `fit$est.avg` (on `simgsynth` with unit weights, `method = "gsynth"`,
  `r = 2`: 4.6408 instead of the unweighted 4.6396). Fits made without
  weights, or with `W.est` only, do not change. The `weights` argument of
  `estimand()` must stay `NULL`; other values still stop, now with a message
  that points to `imputed_outcomes()`, which reports each treated cell's
  effect and weight.
* For jackknife fits, `estimand(fit, "att", "overall")` now takes its SE from
  each leave-one-out fit's overall ATT, as `fit$est.avg` does. It used each
  leave-one-out fit's average of the unit-level ATTs, a different quantity
  when units have different numbers of treated periods (on `turnout`: 3.84
  instead of 3.28).
* `fect_mspe()` now refits a fit made by `gsynth()` with `gsynth()`, so it
  scores the fit's own model. It refitted fect's default fixed-effects model
  and reported that model's score (on gsynth's `simdata`, with
  `force = "two-way"` and `seed = 1` in both `gsynth()` and `fect_mspe()`:
  an MSPE of 2.08 instead of the gsynth model's 1.85, both scored as in the
  next bullet), and it stopped on a fit made with a gsynth-only argument
  such as `inference`.
* `fect_mspe()` and `r.cv.rolling()` now score the model's full prediction
  at each held-out cell: the intercept, the unit and time effects, the
  covariates times their coefficients, the factors and the other CFE terms.
  Before, they read the refit's `Y.ct.full` there. That left out the
  covariates (a refit drops a row whose outcome is hidden and sets its
  covariates to 0), and for never-treated fits (`method = "gsynth"`, or
  `"ife"` or `"cfe"` with `time.component.from = "nevertreated"`) also the
  intercept and the fixed effects. Never-treated CFE fits predicted 0, so
  every such model got the same score. On `sim_gsynth` with `seed = 1234`,
  a correctly specified IFE model with `X1` and `X2` now scores 3.16 instead
  of 45.10, and the three never-treated models of the book's comparison of
  gsynth and CFE score 2.36, 2.31 and 8.87 instead of 100.96, 110.33 and
  110.33. The fits themselves do not change; the scores do, and
  `r.cv.rolling()` can choose a different number of factors (fect #163).
  * With the full prediction, a held-out unit with few periods before the
    held-out block adds large errors, because its loadings are fitted to
    those few periods. On `sim_gsynth` (`force = "two-way"`, `seed = 1`),
    `r.cv.rolling()` chooses r = 0 at the default `min.T0 = 5` and r = 2,
    the true number, with `min.T0 = 10`, for both `method = "gsynth"` and
    `method = "ife"`. A larger `min.T0` gives a steadier choice.
  * A held-out cell whose covariates are missing in the data is now left
    out of the score; it was scored with its covariates set to 0.
  * For CFE fits with extra fixed effects in `index`, the refit cannot place
    a held-out cell in its group, so the prediction there uses the effect of
    the group of hidden cells instead of the cell's own group. A
    never-treated CFE fit with `Z`, `Q` or extra fixed effects in `index`
    does not store those terms for treated units, so `fect_mspe()` does not
    score it at held-out cells of treated units (such cells are held out
    only when a not-yet-treated fit comes first in the list).
* `fect_mspe()` on fits made with `Y`, `D` and `X` column names (no
  formula) now looks up the data and the other arguments of the fit's call
  where `fect_mspe()` is called, as it does for formula fits. So it refits
  the fit's own model when the call passes an argument as a variable, such
  as `min.T0 = min.T0` or `W = W`. Before, such a variable took
  `fect_mspe()`'s own argument of the same name, so the refit could use
  another `min.T0` or leave out the weights (on `simgsynth`, a fit with
  `method = "ife"`, `r = 2` and `min.T0 = min.T0`, where `min.T0` is 7,
  scored with `fect_mspe(fit, k = 3, seed = 1)`: an MSPE of 2.48 instead of
  2.24; with `W = W` instead, 2.48 instead of 2.38; all four scored with
  the full prediction of the bullet above). A data frame
  local to a function was not found, and an argument such as
  `min.T0 = k + 3` could take `fect_mspe()`'s own `k`. A formula fit made
  inside a function can now be scored outside it.
* For parametric fits (`vartype = "parametric"`, gsynth's default) with
  `ci.method = "basic"`, the p-values of the effects (`est.att`, `est.avg`,
  the placebo test and the other effect slots) now compare the estimate with
  the draws, which are simulated with no effect: each p-value is twice the
  smaller of the shares of the centered draws at or above the estimate and
  at or below it. They compared the draws with zero, which gave values near
  1 whatever the estimate (on gsynth's `simdata`, `r = 2`: an ATT of 5.54
  with S.E. 0.25 had p = 0.97 and now has 0, as with `"normal"`; the placebo
  test's p-value is 0.10 instead of 0.90). The intervals and the coefficient
  p-values do not change, and neither do bootstrap fits or fits with
  `ci.method = "normal"`. The cohort effects of parametric fits with `group`
  (`est.group.att`) get these p-values under `ci.method = "basic"` (see the
  bullet on `est.group.att` below).
* The cohort effects of fits with `group` (`est.group.att`) now follow
  `ci.method`: the normal interval and p-value under `ci.method = "normal"`
  (the default) and the basic ones under `"basic"`. The two were swapped
  since v1.0.5, for bootstrap and parametric fits (on `simdata` with
  `group = 1 + id %% 2`, `method = "fe"`, `nboots = 200`, `seed = 1`:
  group 1 [6.045, 9.645] under the default, instead of the basic interval
  [6.051, 9.397]) (fect #155).
* For bootstrap fits with `ci.method = "basic"`, every p-value of the
  effects (`est.att`, `est.avg`, `est.avg.unit`, `est.att.off`, the placebo
  and carryover tests, the calendar, balanced, weighted, cohort and subgroup
  slots, and the `dloo` pre-trend estimates) and of the coefficients
  (`est.beta`) is now the p-value that goes with the basic interval: it is
  below alpha exactly when the (1 - alpha) basic interval excludes 0, at
  every alpha. It was the percentile p-value (twice the smaller share of
  the replicates on either side of zero), which goes with the percentile
  interval, so a basic interval could exclude 0 while p was above 0.05. On
  `simgsynth`, `method = "gsynth"`, `r = 2`, `vartype = "bootstrap"`,
  `nboots = 200`, `seed = 1`, the basic interval excludes 0 at event times
  -15, -13, -6 and 2, where p was 0.07, 0.08, 0.16 and 0.09 and is now
  0.040, 0, 0.044 and 0.044; 22 of the 30 p-values in `est.att` change.
  Only p-values change. Parametric fits keep their p-values, and so do fits
  with the default `ci.method = "normal"`, except in one slot: the
  switch-off effects of each subgroup (`est.group.output[[g]]$att.off`) now
  have the normal p-value, as every other slot under `"normal"`; they had
  the percentile p-value (on `simdata` with `group = 1 + id %% 2`,
  `method = "fe"`, `nboots = 200`, `seed = 1`: 0.041 instead of 0.035 at
  event time -21 in group 1) (fect #158).
* `att.avg.unit` (the "Tr units equally weighted" line of `print(fit)`) and
  `est.avg.unit` now average each treated unit's effects over its observed
  treated cells. A treated unit with a missing outcome in any period, before
  or after treatment, was left out, and the value was `NaN` when every
  treated unit had one. All methods change in the same way (on `simgsynth`,
  `method = "fe"`, with the period-5 row of unit 101 removed: 5.092 instead
  of 4.701; with that row removed for units 101 to 105: 5.021 instead of
  `NaN`, and with `nboots = 50`, `seed = 1`, an S.E. of 0.440 instead of
  `NA`) (fect #156).
* With `normalize = TRUE`, `fit$Y.dat`, `fit$est.cm` and the covariate
  array stored in the fit are now on the outcome's scale; they were divided
  by sd(Y). So `imputed_outcomes()`, `estimand("aptt")`,
  `estimand("log.att")`, `fect_iden()`, the raw and counterfactual plots and
  `plot(type = "hte")` of such fits now agree with `normalize = FALSE` (on
  `sim_base` with the outcome shifted by 30, `method = "fe"`, `cm = TRUE`:
  the APTT at event time 1 is 0.0102 instead of 0.0542, the `fect_iden()`
  statistic e0 is 6.52 instead of 5423.6, and the log ATT at event time 1
  is 0.0092 instead of an error). The ATT and the effects did not depend on
  `normalize` and do not change (fect #157).
* Parametric SEs with `normalize = TRUE` are no longer multiplied by sd(Y)
  (on `turnout`, 35.80 instead of 2.56; gsynth #14).
* The bootstrap now resamples groups of one unit correctly: with one treated
  unit every draw contains it (most draws lacked it and were dropped
  silently, e.g. 92 of 100), and with one reversal unit, or two never-treated
  units under `vartype = "parametric"`, the right units are drawn.
* `criterion = "pc"` now selects the `r` with the lowest PC for
  `method = "gsynth"` and for `method = "cfe"` with
  `time.component.from = "nevertreated"`, as it did for `"ife"`; these two
  used the MSPE rule (on `turnout`, r = 2 instead of 4; gsynth #24).
* `W.agg` alone no longer enters the model fit or the cross-validation scores
  of `method = "gsynth"` and never-treated `"ife"`/`"cfe"` fits with
  `CV = TRUE`, which now equal the unweighted fit except for the weighted
  averages (gsynth #101).
* `wgt.implied` now follows Xu (2017), `Lco (Lco'Lco)^-1 Ltr'`, whose columns
  rebuild the factor part of each treated counterfactual (the old formula used
  the treated units' Gram matrix). It is an Nco x Ntr matrix with unit ids as
  dimnames, also under `loading.bound = "simplex"`, whose weights were stored
  transposed (gsynth #17, #82).
* `loading.bound = "simplex"` is now applied with `CV = TRUE`, for
  `method = "gsynth"` without SEs, and in the parametric bootstrap replicates;
  it was dropped there silently.
* The `loo = TRUE` pre-trend refits now use the fit's `loading.bound` (with its
  `gamma.loading`), `time.component.from` and `para.error`; they used
  unbounded loadings, the not-yet-treated estimator for never-treated `"cfe"`
  fits, and `para.error = "auto"`.
* `method = "ife"` with `time.component.from = "nevertreated"` and `se = TRUE`
  now fits the never-treated model, as `se = FALSE` does, and reports
  `method = "gsynth"`; with `CV = FALSE` it fitted the not-yet-treated model
  (ATT 5.579 instead of 5.543 on `simgsynth`, `r = 2`).
* `method = "cfe"` with `time.component.from = "nevertreated"` now computes
  its bootstrap and jackknife SEs, and those of its `loo = TRUE` placebos,
  with the never-treated model, as it does the point estimate. They came
  from the not-yet-treated model, so SEs, CIs and p-values were off, mostly
  in the pre-treatment periods (on `simgsynth`, `r = 2`, jackknife: S.E. 0.46
  instead of 0.63 at event time -7).
* With `parallel = FALSE`, `se = TRUE` (or `permute = TRUE`) and `CV = TRUE`,
  `seed` now gives the same cross-validation folds, and so the same `r`, as
  `se = FALSE`; it used the folds of `seed + 1`.
* A factor time index is now used in its level order: levels that are
  increasing numbers give the same fit as the numbers, and levels that are
  numbers out of numeric order (as in `factor(as.character(1:30))`) are used
  in level order with a warning. It was sorted as text ("1", "10", "2", ...),
  which scrambled event time and made gsynth report treatment reversals
  (gsynth #13).
* A character time index that holds numbers is now read as numbers; it was
  also sorted as text.
* Covariates that are exact linear combinations of others, absorbed by the
  fixed effects, or constant on the cells used to fit the model are now
  dropped with one warning and an `NA` coefficient, so the estimates equal
  those of the fit without them. Collinear covariates changed the estimates
  silently (ATT 5.543 -> 6.510 on `simgsynth`) or crashed (gsynth #40, #80,
  #83).

### Calls that now stop

These calls ran, often with wrong numbers. They now stop with a message that
says what to do.

* `fect()` and `interFE()` formulas take bare column names only: `log(Y)`,
  `factor(g)`, `X1:X2`, `X1 * X2` and `I(X^2)` stop, naming the term (they
  were read as their bare variables, so `log(Y + 20) ~ D` fitted `Y ~ D`).
  Intercept terms such as `+ 0` or `- 1` are still accepted and ignored
  (gsynth #13, #23, #62).
* `X` given together with a formula stops (it was ignored), and so do
  duplicated names in `X` and an `X` that names the outcome or treatment.
* Non-numeric covariates (factor, character, Date) stop and ask for numeric
  dummy columns; logical covariates are used as 0/1, as before.
* A character time index must hold numbers; values such as `"t01"` stop.
* `cl` must be one column name, and for the cluster bootstrap (`se = TRUE`,
  `vartype = "bootstrap"`) it must be constant within each unit and have at
  least two clusters; a varying or single cluster gave NA or zero SEs
  (gsynth #41, #86).
* `method = "ife"` with `time.component.from = "nevertreated"` and `se = TRUE`
  stops where the never-treated model cannot be estimated, as `se = FALSE`
  does; it fitted the not-yet-treated model instead.
* `cm = TRUE` with `time.component.from = "nevertreated"` stops. It ran
  without `est.cm`, which that model does not estimate.
* `interFE()` stops, naming the covariate, when a covariate does not vary
  and the model has no fixed effects (`force = "none"`), and when a
  covariate is the sum of a unit-level and a period-level variable under
  `force = "two-way"`. Such a covariate got the coefficient `NaN` (about
  1e-16 on unbalanced panels) without a message.
* `binary = TRUE` in `fect()` and `interFE()` stops at once with a message
  that binary outcome (probit) models are not supported in this version. It
  failed later with unrelated errors such as "no applicable method for
  'predict' applied to an object of class "NULL"" or "non-numeric argument
  to mathematical function" (fect #160).
* `estimand(fit, "att.cumu", ..., cells = ...)` stops and points to
  `window`. With `by = "overall"` it ignored `cells` and returned the value
  over the full window (on `simgsynth` with the outcome shifted by 20,
  `method = "fe"`: 50.85 for any `cells`). The cumulative ATT sums the
  per-period ATTs over a range of event times, so use
  `window = c(L, R)` to choose the range (fect #161).
* `plot(type = "gap")` with an `id` that is a control unit or not in the
  data stops with a message naming the unit. So does `id` together with
  `loo`, `dloo` or `show.group`. Before, the gap plot ignored `id`, except
  that an id not in the data stopped with "Some specified units are not in
  the data." (fect #162).

* `method = "cfe"` now takes each unit's `Z` and `kappa` label from that
  unit's own rows, and each period's `Q` and `gamma` label from that
  period's own rows. It read `Z` and `kappa` from the first period and `Q`
  and `gamma` from the first unit of the filled panel, where an absent row
  holds 0, so one missing row in the first unit or the first period changed
  the model: with `Q.type = "linear"`, the trend was 0 in every period the
  first unit lacked; a unit without a first-period row had `Z = 0`
  throughout; units missing the first period shared one `kappa` group, and
  periods the first unit lacked shared one `gamma` group. Estimates on
  unbalanced panels with `Z`, `Q`, `gamma` or `kappa` change, and so can the
  CFE scores of `fect_mspe()` and `r.cv.rolling()` (on `sim_linear` with
  `Q.type = "linear"` and the period-20 row of unit 1 removed: an ATT of
  1.0062 instead of 1.0959, with 1.0064 on the full data; on `simdata`
  with `Z = "L1"` and the first-period row of unit 101 removed: 3.0740
  instead of 3.1322, with 3.0759 on the full data).
  Relabeling the units no longer changes any estimate. `Z` or `kappa` that
  vary within a unit, or `Q` or `gamma` that vary within a period, now stop
  with a message naming the unit or period; they were read from one row.
  Group labels (`gamma`, `kappa`) are now coded by their sorted unique
  values in R, so character, factor, non-integer and negative labels work
  on unbalanced panels too (they were cast to unsigned integers in C++);
  a non-numeric `Z` or `Q` stops with a message (a row with a missing
  label is dropped like any row with a missing value).
  Balanced panels are unchanged (fect #168).
* With `normalize = TRUE`, the default equivalence-test threshold
  (`fit$tost.threshold`, `0.36 * sqrt(sigma2.fect)`) of `method = "gsynth"`
  fits and of `CV = TRUE` fits was too small by a factor sqrt(sd(Y)):
  `sigma2.fect` was multiplied by sd(Y) once instead of squared. The
  threshold, `test.out$tost.equiv.p` and `plot(type = "equiv")` change (on
  `sim_gsynth`, `method = "gsynth"`, `r = 2`: a threshold of 0.489 instead
  of 0.202, and an equivalence p-value of 0.954 instead of 0.998). And a
  `lambda` given to `method = "mc"` now means the same model with or
  without `normalize`: it is divided by sd(Y) before the fit, and
  `lambda.cv`, `lambda.seq` and `eigen.all` are reported on the outcome's
  scale (on `sim_gsynth` with `lambda = 0.01`: an ATT of 5.118 instead of
  5.085, the two-way fixed effects ATT, because the penalty removed the
  whole low-rank part). `fit$data.long`, which `panelview(fit)` draws, is
  now on the outcome's scale for every method, as are `est$VNT`, gsynth's
  `IC`, and the cross-validation tables and messages (each score by its own
  power of sd(Y)), and so are the CFE coefficients on `Z` (`gamma`) and
  loadings on `Q` (`kappa`); those slots only report, so nothing else
  changes.
  The fold standard errors that the 1-SE rule compares are on the same
  scale as the fold means (Moment, GMoment and Bias were not). An outcome
  whose standard deviation is zero or not finite now stops with a message
  under `normalize = TRUE`; it silently made the outcome `NaN` (fect #166).
* For parametric fits (`vartype = "parametric"`, gsynth's default) with
  `ci.method = "basic"`, every p-value of the effects and of the
  coefficients (`est.beta`) is now the p-value that goes with the basic
  interval, as for bootstrap fits since #158: below alpha exactly when the
  (1 - alpha) interval excludes 0. It was a counting rule that agreed with
  the interval only up to the resolution of the draws (2 / `nboots`), so a
  row could print a 95% interval that excludes 0 beside p = 0.05, and for
  the coefficients the percentile rule. P-values move by at most about one
  step (on `sim_gsynth`, `method = "gsynth"`, `r = 2`, `nboots = 200`,
  `seed = 11`: 0.042 instead of 0.05 at event time 1, where the 95%
  interval is [0.055, 2.709]). Intervals do not change (fect #169).

* Cross-validation of the number of factors now keeps a training floor for
  every held-out unit: with the rolling scheme (`cv.method = "rolling"`, in
  `fect(CV = TRUE)`, `gsynth()` and `r.cv.rolling()`), anchors start after
  `max(min.T0, 2 * (r.max + 1))` observed periods, where `r.max` is the
  largest rank on the grid, so no held-out unit trains its fixed effect and
  loadings on fewer than two observations per parameter, and none is dropped
  by the inner fit and left unscored. Before, a unit could keep 4 or 5
  training periods, its loadings then followed the noise, and one such unit
  set a fold's error; on `sim_gsynth` (two factors) `r.cv.rolling()` picked
  r = 0 at the defaults (MSPE 2.019 at r = 0 against 2.043 at r = 2, with 12
  of 300 held-out cells unscored) and now picks r = 2 (1.922 against 1.613,
  all 300 scored). In a simulation study (48 designs, 50 replications each)
  the floor raised the share of runs picking the true rank from 0.43 to 0.57
  and lowered the ATT error in every design. When no unit can meet the floor
  it is lowered to what the data allow, never below `min.T0`, with a message
  naming the floor used and the ranks it can judge. The fold standard errors
  the selection rule compares are returned as `CV.out.se`, and `fect_cv`
  fits (`method = "ife"`, `"mc"`) now carry `CV.out` under that exact name
  (it was found only through partial matching of `CV.out.ife`). A panel in
  which no unit has `min.T0 + cv.buffer + cv.nobs` observed pre-treatment
  periods now stops with a message; it ran before, training on `min.T0 -
  cv.buffer` periods (fect #167).
* The default `cv.rule` is now `"min"` (the rank or penalty with the lowest
  cross-validated error), not `"1se"`. Fold errors are heavy-tailed, so the
  one-standard-error rule under-selects factors: in the study above it lost
  to `"min"` in every design, by 10 to 15 points of rank recovery and 0.02 to
  0.05 of ATT error, with no sign of over-fitting; for mc's `lambda` the two
  rules differ little (ATT RMSE 0.478 against 0.488 in one design), and
  `"1se"` sometimes picked the pure fixed-effects fit. `"1se"` and `"1pct"`
  are still available; `cv.rule = "1se"` restores the old rule but not the
  old anchors. The chosen `r` or `lambda` of fits with `CV = TRUE` can
  change (fect #167).
* `fect(CV = TRUE)` with `method = "ife"` or `"mc"` now returns the chosen
  model refit at `tol`. It returned the fit made inside the cross-validation
  loop at `max(tol, 1e-3)`, so its estimates differed from a `CV = FALSE`
  fit at the chosen `r` or `lambda` (on `sim_gsynth`, `method = "mc"`: an ATT
  of 5.196 instead of 5.238) (fect #172).
* Extra fixed-effect labels (`index[3:]`, `group.fe`) are now read per
  unit-period from the data. On an unbalanced panel an absent row no longer
  forms a phantom group with label 0: with `time.component.from =
  "nevertreated"`, a treated unit missing period 1 no longer stops with
  "levels in treated units not found in controls: 0" (on `sim_linear` with
  `grp = id %% 5`: an ATT of 2.2891, against 2.2898 for a period-2 drop), and a label
  that varies within a unit is applied to the periods that carry it (the
  period-1 label was applied to every period). A grouping nested in the
  units now gives the least-squares fit of the observed rows. Balanced
  panels with labels constant within units are unchanged (fect #171).
* Rows of a cross-validation table (`CV.out`, `CV.out.ife`, `CV.out.mc`)
  that the loop did not score are now `NA`, and the selection rules read
  `NA` as missing. They held 1e10 or 1e20, and a score at or above 1e9 (an
  outcome with a standard deviation of about 30,000 or more) was read as
  missing too: `method = "gsynth"` then stopped with "object 'r.cv' not
  found", and the chosen `r` could depend on the outcome's scale. On
  `sim_gsynth` with the outcome times 1e5, `r = c(0, 3)` now chooses r = 2,
  as for the outcome itself (fect #175).

## New features

* `plot(fit, type = "gap", id = ...)` now draws the gaps of the chosen
  treated units, each unit's observed outcome minus its predicted untreated
  outcome (`fit$eff`). Before, it ignored `id` and drew the average over all
  treated units. With one unit, the plot shows the unit's gap in each period
  by time relative to its treatment onset, as gsynth 1.2.x did. With several
  units, it shows their unweighted average at each relative time. A control
  unit, or an id not in the data, stops with a message naming it. On a fit
  with parametric bootstrap draws (`vartype = "parametric"` and
  `keep.sims = TRUE`), the plot draws a band around the gaps, formed from
  their draws with the fit's `ci.method` and `alpha`, as gsynth 1.2.x did
  for one unit; fits with another variance type show point estimates only,
  with a message saying why. `?plot.fect` and the user manual explain that
  one unit's gap in one period is a noisy estimate of its effect, which is
  not identified. For the band, fits now record `ci.method` and `ci.alpha`.
  The plot shows no test statistics, and `return.test = TRUE` returns none
  for it. On `simgsynth` (`Y ~ D + X1 + X2`, `method = "ife"`, `r = 2`,
  `CV = FALSE`), the plot with `id = 101` now shows unit 101's gap in its
  first treated period, 0.338; before, it showed the average over the five
  treated units, 1.277 (fect #162; gsynth #106).

## Bug fixes

* `method = "ife"` and `method = "mc"` no longer stop with the Armadillo
  errors `Mat::head_cols(): size out of bounds` (IFE) or
  `Mat::operator(): index out of bounds` (MC) when a singular value
  decomposition fails to converge. LAPACK's default divide-and-conquer
  routine can fail on the ill-conditioned matrices that the EM imputation
  produces on very unbalanced panels; `arma::svd()` then returned empty
  factors, which the code did not check. The decomposition now retries with
  the standard routine and, if that also fails or the matrix has non-finite
  values, stops with a message that names the cause. Fits whose
  decompositions converge are unchanged. Seen in cross-validation on a
  panel of 328 units and 183 periods with 31% of cells missing, where
  both FECT-IFE and FECT-MC failed and now run.
* `method = "cfe"` now warns, before iterating, when a `Q` column is not
  identified from the untreated periods: a unit-specific trend column whose
  mass lies almost entirely in a kappa group's treated or missing periods
  leaves that group's loading fit from imputed cells, and the EM then
  contracts along that direction at the missing-information rate (the
  largest eigenvalue of I - (Q'Q)^-1 Q_obs'Q_obs). The warning names the
  column, the observed share of its mass, the rate, the iteration count the
  tolerance needs, and a remedy (a trend identified from the pre-treatment
  periods, e.g. `Q.type = c("linear", "quadratic")`, or a supplied `Q`); the
  `max.iteration` warning repeats the cause. On `sim_trend` the default
  `Q.type = "bspline"` has its fifth basis function on periods 35 to 50
  while treatment starts at 41, so `tol = 1e-5` needs about 9,000
  iterations (and at `tol = 1e-3` it stops after a few hundred, far from
  the fixed point) and the converged counterfactual is an extrapolation;
  the book's example now uses `Q.type = c("linear", "quadratic")`. No
  estimate changes (fect #173).
* `permute = TRUE` now runs for `method = "fe"`, `"ife"` and `"mc"`. The
  permutation refits were called with an outdated argument list, so every
  permutation stopped with "Not a matrix", was dropped, and the p-value
  was `NaN` with the message "0 permutes". For `method = "gsynth"` and
  `"cfe"`, which have no permutation estimator, `permute = TRUE` now stops
  with a message; it reported p = 0 from all-zero permuted ATTs (fect #174).

* Weights (`W`, `W.est`, `W.agg`) now work with `vartype = "parametric"`
  (fect #73, #150; gsynth #101).
* The cluster bootstrap now handles clusters of unequal size: `keep.sims =
  TRUE` no longer stops (the replicate arrays are padded with `NA`; see
  `fit$colnames.boot`), and no replicate is skipped in the counterfactual
  bands.
* `vartype = "parametric"` now warns that `cl` is ignored, and `print()` no
  longer shows "Cluster SE" for parametric and jackknife fits, which ignore
  `cl`.
* Bootstrap replicates that cannot be estimated are now dropped and counted in
  a message instead of stopping the run; a main fit whose factors are
  collinear stops with a clear message.
* `vartype = "parametric"` with fewer than two never-treated units stops with
  a clear message.
* Cross-validation of `r` for never-treated fits now searches at most
  `r = Nco - 1`, with a message, instead of crashing with
  `Mat::head_cols(): size out of bounds` (gsynth #32, #97).
* When cross-validation is skipped because only `r = 0` was given, or there is
  one never-treated unit, the message now says so instead of blaming too few
  pre-treatment records.
* fect's IFE cross-validation table under `criterion = "pc"` now labels its
  columns correctly.
* `effect()` now works for one unit (`id`) and for fits with one treated unit
  (gsynth #45, #53).
* `method = "cfe"` with `time.component.from = "nevertreated"` now runs with
  a single treated unit; it stopped with "'x' must be an array of at least
  two dimensions" (gsynth #45).
* `att.cumu()` now works on fits without standard errors; it stopped with
  "non-numeric argument to mathematical function".
* A `cells` formula in `estimand()` and `imputed_outcomes()` can now use
  variables of the function where it was written.
* `imputed_outcomes()` now reports the aggregation weights of fits made with
  `W` or `W.agg`, one row per treated cell; it listed every treated cell
  twice, with a `W.agg` column that was mostly `NA`. The fit stores these
  weights in `fit$W.agg`.
* `plot(type = "counterfactual")` now works without SEs, and
  `plot(type = "factors")` with a Date or character time index
  (gsynth #69, #84, #89).
* When dropping the periods without control observations leaves no treated
  observation, fect stops with a plain message instead of an unrelated error
  (gsynth #57).
* `fit$remove.id` now lists the removed units whenever units are removed, not
  only when the first unit is among them.
* `interFE()` now names the fixed effect that absorbs a covariate (the unit and
  time labels were swapped).
* `fect_mspe()` keeps working on fits made with `Y`, `D` and `X` given as
  column names: its refits pass the covariates only in the formula, so the
  new stop for `X` given together with a formula does not affect them.
* `fect_mspe()` now scores a fit whose data has the name of a function where
  `fect_mspe()` is called, such as `df` or `data`; it stopped with "object
  of type 'closure' is not subsettable". It skips a value of that name that
  is not a data frame, and when it finds no data frame, the message says so
  (fect #152).
* `att.cumu(fit, period = c(k, k))` and
  `estimand(fit, "att.cumu", "overall", window = c(k, k))`, a window of one
  event time, now work on fits with standard errors; they stopped with
  "subscript out of bounds" (fect #153).
* Jackknife fits made with `W` or `W.agg` and `placeboTest = TRUE` or
  `carryoverTest = TRUE` no longer stop when the model has covariates
  ("length of 'dimnames' [2] not equal to array extent"). Their
  `est.placebo` and `est.carryover` now have the 90% bounds, as unweighted
  fits do (7 columns; they had 5). On `simgsynth`, `method = "fe"`, unit
  weights `1 + id %% 3`, `placebo.period = c(-2, 0)`, no covariates: 90%
  bounds [-1.491, 4.875] (fect #154).
* `estimand()` on jackknife fits: with `ci.method` left at its default,
  `"att.cumu"`, `"aptt"` and `"log.att"` now use `"normal"`, the only
  method jackknife fits support, instead of stopping (fect #159).
* `estimand()` calls that stop now say why, without version wording: a `by`
  value that is not available (a column name, `"cohort"` or
  `"calendar.time"`, or `"overall"` for `"aptt"` and `"log.att"`) gets a
  message that names the values that work; `cells` or `window` with
  `"aptt"` or `"log.att"`, and the arguments that
  `estimand(fit, "att", "event.time")` does not take, are named; and
  `estimand(fit, "att", "overall")` without `keep.sims = TRUE` says to
  refit with it or to use `vartype = "none"` (fect #161).
* `cm = TRUE` now stores `est.cm` without standard errors and after
  cross-validation of the number of factors (as with `method = "ife"`
  without `r`), so `fect_iden()` and `plot(type = "hte", cm = TRUE)` work on
  those fits; they stopped, saying that `est.cm` was missing.
* `dloo = TRUE` works only with the default
  `time.component.from = "notyettreated"`; with `"nevertreated"`, `fect()`
  stops at once, with a message that names `time.component.from`.

## Documentation

* `?fect`: `seed` is needed for reproducible parallel bootstrap draws, since
  `set.seed()` does not fix them; `formula`, `X`, `index`, `cl`, `W.agg`,
  `criterion`, `loading.bound` and the returned `wgt.implied` are updated.
* `?plot.fect`: `id` applies to the gap, counterfactual and status plots
  only, and `nfactors` to the loadings plot only. The plot chapter of the
  user manual shows the gap plot of chosen units.
* `?fect` (`ci.method`, `normalize`, `binary`, the `att.avg.unit` and
  `est.group.att` values, and the names of `est.avg` and `est.avg.unit`,
  which it gave as `est.att.avg` and `est.att.avg.unit`), `?estimand` (`by`, `cells`, `window`,
  `direction`, `ci.method`), `?att.cumu`, `?fect_mspe`, `?r.cv.rolling`
  (`method`, `min.T0`) and `?interFE` (`binary`) describe the changes
  above. User manual: the comparison of gsynth and CFE in the gsynth
  chapter is rewritten for the new scores, the inference chapter describes
  the basic p-values and the other slots as they now are, and the
  estimands chapter lists which `by` values and filters each type takes.

# fect 2.4.6

Development version on GitHub, not released on CRAN. Its changes are part of 2.4.7.

Several of these also change results; each bullet says which calls.

* Add `dloo` and `dloo.adjust` flags to `fect()`: double (cohort-wise)
  leave-one-out pre-trend placebos, computed as a closed-form overlay on the
  in-sample fit -- **no re-fitting of the imputation model**. Like `loo`,
  `dloo = TRUE` fills the object's `pre.est.att` / `pre.att.bound` /
  `pre.att.boot` slots (and adds `dloo.test.out`), viewed with
  `plot(fit, dloo = TRUE)` and tested through the existing pre-trend machinery.
  The
  double-LOO removes both the attenuation and the staggered-adoption
  contamination bias of the in-sample placebo, and is algebraically identical
  (fixed effects cancel in the DiD) to re-fitting the imputation model on the
  restricted later-adopter control pool for every (cohort, period) -- see the
  Proposition in Li & Strezhnev. With covariates, `X beta` does not cancel in
  that DiD, so the covariate coefficients are re-estimated for each (cohort,
  period) on the same restricted pool (a closed-form two-way fixed-effects
  regression), and the identity with re-fitting holds with covariates too.
  An earlier development build used the full-sample coefficients, which are
  estimated from all untreated observations, including control units'
  observations after a cohort adopts; there, changing one never-treated
  unit's outcome in the last period moved the pre-treatment placebos.
  `dloo.adjust = TRUE` selects Liu (2025)'s
  pre-treatment-average baseline (equivalently, the double-LOO rescaled by
  `(g-2)/(g-1)` per cohort), which is preferable for benchmarking
  period-to-period *changes* in the parallel-trends violation. The flags
  require a staggered-adoption design (no reversal) and a balanced
  pre-treatment panel (post-treatment missingness is allowed); they error
  otherwise. Standard errors reuse `fect`'s own bootstrap: the linear overlay
  is applied to each case-resampled replicate inside the existing bootstrap
  loop (no separate resampler, and no per-replicate panels are retained), and
  the confidence intervals follow `ci.method` exactly as elsewhere in the
  package, so dloo inference matches the rest of `fect`. Only supported for
  `method = "fe"` (additive two-way fixed effects); other methods error. When
  combined with `group`, subgroup-wise placebo series are filled into
  `pre.est.group.output` (viewable via `plot(fit, dloo = TRUE, show.group = ...)`):
  each subgroup averages the same per-unit placebo over its own treated units
  with shared controls, so the subgroups aggregate back to the pooled series.
* `r` now defaults to `NULL`. For `method = "ife"` (or `"gsynth"`) a missing
  `r` means the number of factors is selected by cross-validation over 0 to 5,
  as `method = "mc"` already does for a missing `lambda`. Previously the
  default was `r = 0`, so `method = "ife"` without `r` silently fit the
  two-way fixed-effects model with no factors. With `CV = FALSE` and no `r`,
  the fit falls back to `r = 0` with a message, mirroring MC. An explicit
  `r = 0` is honoured silently. `fe` and `cfe` are unchanged.
* Calls that name the variables as strings, such as
  `fect(Y = "y", D = "d", X = "x", data = df, index = c("id", "time"))`, now
  use the same defaults as formula calls such as `fect(y ~ d + x, ...)`. Two
  defaults were different. First, `cv.method` was `"all_units"` instead of
  `"rolling"`, the documented default since v2.3.0. So when these calls
  cross-validated, they used block cross-validation and printed a deprecation
  note for `"all_units"`. They now use rolling cross-validation, which can
  select a different number of factors `r` (or `lambda`) than before. Set
  `cv.method = "block"` to reproduce earlier results. Second, `nlambda` was 0
  instead of 10, so any of these calls that cross-validated `lambda`, such as
  `method = "mc"` with no `lambda` given, stopped with
  `"nlambda" option misspecified.` They now run; with no `lambda` given they
  try 10 values, as formula calls do. Formula calls are unchanged.
* `seed` now fixes the cross-validation folds when `se = FALSE`. Before,
  `fect()` applied `seed` only to standard errors (`se = TRUE`) and
  permutation tests (`permute = TRUE`). Otherwise the folds were drawn from
  whatever state R's random number generator was in, and `seed` had no
  effect. So two identical calls, such as
  `fect(Y ~ D + X, data = df, index = c("id", "time"), method = "ife", CV = TRUE, r = c(0, 3), seed = 1)`,
  could report different cross-validation results and select a different
  number of factors `r` (or a different `lambda`). Now `seed = s` draws the
  same folds as calling `set.seed(s)` first. This is also what a call with
  `se = TRUE` does by default, so the same `seed` selects the same `r` with
  and without standard errors. Cross-validation results change for calls
  that set `seed` with `se = FALSE`. To reproduce an earlier result that
  relied on a `set.seed()` call before `fect()`, keep that call and drop
  `seed`. Calls without `seed`, and calls with `se = TRUE` or
  `permute = TRUE`, give the same results as before.
* Cross-validation now uses the settings passed to `fect()` in two cases
  where it silently used defaults. With `se = TRUE`, it ignored `cv.rule`,
  `cv.buffer`, `cv.donut`, `min.T0` and `proportion` and ran with `"1se"`,
  1, 1, 5 and 0, so it could select a different number of factors `r` (or a
  different `lambda`) than the same call with `se = FALSE`. And
  `method = "gsynth"`, like `method = "ife"` with
  `time.component.from = "nevertreated"`, always used `cv.rule = "1se"`,
  with or without `se`. Calls that set any of these arguments can now select
  a different `r`. Calls that leave them at their defaults select the same
  `r` as before, with one exception. With `se = TRUE`, the WMSPE, WGMSPE,
  Moment and GMoment columns of the cross-validation table now leave out
  pre-treatment periods with few treated units, as set by the default
  `proportion = 0.3`, as calls without `se` already did. So with
  `criterion = "moment"` the selected `r` can change.
* `method = "cfe"` with `time.component.from = "nevertreated"` now applies
  `cv.rule`. Its cross-validation kept its own rule whatever `cv.rule` was:
  it moved to a larger `r` only when that lowered the error by more than 1%
  relative to the best smaller `r`. With the default `cv.rule = "1se"` it can
  now select a smaller `r`, as the other methods do. `cv.rule = "1pct"`
  (the smallest `r` within 1% of the lowest error) usually gives the old
  selection. The cross-validation table itself is unchanged.
* `cv.donut` is now checked against `cv.nobs` for block cross-validation
  (`cv.method = "block"`). Block folds hold out `cv.nobs` consecutive periods
  and score only the middle `cv.nobs - 2 * cv.donut` of them, so a setting
  such as `cv.nobs = 3, cv.donut = 2` left nothing to score, and the
  cross-validation stopped with the internal message
  `No residuals to score.` It now stops before cross-validating and says
  which values work. `cv.donut` must also be a non-negative whole number.
  Rolling cross-validation, the default, does not use `cv.donut`.
* `effect(plot = TRUE)` now sets line widths with `linewidth`, so it no
  longer triggers ggplot2's warning that `size` for lines is deprecated
  (since ggplot2 3.4.0).
* Fix the equivalence (TOST) test for the leave-one-out pre-trend estimates
  (`loo = TRUE`): the reported p-value now uses the same pre-treatment window
  as the F test, the periods that pass the `proportion` cutoff. It previously
  ranged over every pre-treatment period, so an early period with a handful
  of treated units and a wide standard error could set the reported maximum.
  The in-sample test was not affected.
* User manual, Factor-Based Methods chapter: the LOO pre-trend example now
  fits the IFE model with `r = 2`. The previous call omitted `r` and ran with
  zero factors, so the figure captioned "IFEct" showed the two-way
  fixed-effects pre-trend. The text under the joint-test figures was
  rewritten to match. Thanks to Siyang Zhu (UPF) for the report.
* User manual, Inference chapter: the migration example under "Parametric
  bootstrap: valid regimes" now passes the data by name,
  `fect(data = data, Y = "Y", ...)`. Its three calls passed the data frame
  first without a name, so `fect()` took it as the formula and each call
  stopped with `argument "data" is missing, with no default`.

# fect 2.4.5

* Add `group.fe` to `fect()` for absorbing coarser fixed effects, such as state FE with county-level data. Closes #139. Clustered SE defaults to `group.fe[1]`; override with `cl = "<column>"`.
* Fix `method = "cfe"` with `force = "time"` or `"unit"`, which previously triggered an `Index out of bounds` error. `force = "two-way"` is byte-equivalent.
* Remove unused `sfe` argument and `R/polynomial.R`.

# fect 2.4.4

- `fect()` now returns `$sample`, a logical matrix (same dims as `$Y.dat`) marking cells used in any part of the estimation procedure (main fit, placebo/carryover/balance tests).

# fect 2.4.3

* Fix `future.globals.maxSize` overrun in parallel bootstrap: `quiet_nonpara`
  wrapper no longer captures `fect_boot()`'s full frame.
* Raise `future.globals.maxSize` to 2 GiB locally inside the parallel block.

# fect 2.4.2

## New: `ci.method` argument on `fect()`; legacy `quantile.CI` soft-deprecated

* `fect()` gains a `ci.method = c("normal", "basic")` argument. Default
  `"normal"` (Wald: `θ̂ ± z · SE`) preserves the v2.4.1 default behaviour
  byte-equivalently. `"basic"` (reflected pivot: `2 · θ̂ − quantile(boot, …)`)
  is the literature-standard "percentile" CI per @davison_hinkley1997 §5.2.1
  and what `boot::boot.ci(type = "basic")` returns. All CIs in fect's
  returned `est.*` slots use the requested method uniformly.
* The legacy `quantile.CI` argument is soft-deprecated. Both legacy values
  still work (`quantile.CI = FALSE` → `ci.method = "normal"`; `quantile.CI = TRUE`
  → `ci.method = "basic"`) but emit a one-time deprecation warning when
  user-supplied. Removal targeted for v2.5.0+.
* `ci.method = "basic"` with `nboots < 1000` emits a tail-CI replicate
  warning at fit time (mirrors the `estimand()` `.check_tail_ci_replicates`
  gate). The 5th / 195th order statistics that `basic` reads are unstable
  at small `B` --- @efron1987 §3 and @diciccio_efron1996 §4 recommend
  `B ≥ 1000` for tail-quantile CIs.
* `ci.method = "bca"`, `"bc"`, or `"percentile"` on `fect()` is rejected
  with a clear error pointing the user to `estimand(fit, type, ci.method)`
  for the full 5-method surface. fect's built-in CI machinery covers the
  routine `att` workflow; the alternative estimands (`att.cumu`, `aptt`,
  `log.att`) where bias-corrected CIs matter live on the `estimand()` path.

## New: alternative-estimand additions in `estimand()`

* New `test = c("none", "placebo", "carryover")` argument evaluates the
  requested estimand at pre-treatment placebo cells or early
  post-reversal carryover cells, producing a per-event-time series for
  credibility checks. Closes issue #131. Auto-pairs `direction = "on"`
  with placebo and `direction = "off"` with carryover; auto-validates
  the fit (placebo requires `placeboTest = TRUE` at fit time; carryover
  requires `carryoverTest = TRUE` + a reversal panel).
* `type = "att.cumu"` rejected with a clear error when `test != "none"` ---
  cumulative semantics are defined relative to treatment onset.
* `ci.method` enum extended from `c("basic", "percentile")` to
  `c("basic", "percentile", "bc", "bca", "normal")`. New methods:
  - `"bc"` --- bias-corrected percentile (Efron 1987 minus acceleration)
  - `"bca"` --- bias-corrected accelerated (Efron 1987 in full); cell-level
    jackknife computes the acceleration with no extra refits
  - `"normal"` --- Wald CI `θ̂ ± z · SE`
* `ci.method` now defaults to `NULL`, which triggers a per-type default:
  - `"att"` → `"normal"`
  - `"att.cumu"` → `"basic"` (reflected pivot CI; matches Davison-Hinkley 1997 §5.2.1 and `boot::boot.ci(type = "basic")`)
  - `"aptt"` → `"bca"`
  - `"log.att"` → `"bca"`
  Existing scripts that pass `ci.method` explicitly are unaffected.

## New: `para.error` argument for `vartype = "parametric"`

* `fect()` gains a `para.error = c("auto", "ar", "empirical", "wild")`
  argument selecting the residual-error model the parametric bootstrap
  draws from. Replaces the implicit panel-shape-driven dispatch.
* `"auto"` (default) resolves at fit time and stores the resolved label
  on `fit$para.error`:
  - `"empirical"` on a fully-observed panel
  - `"ar"` on a panel with missing cells
* `"ar"` --- the v2.4.1 behavior: AR(1) error process estimated from
  control residuals. Works on any panel shape.
* `"empirical"` --- i.i.d. column-resample from the main-fit residual
  pool. Requires a fully-observed panel.
* `"wild"` --- Liu 1988 / Mammen 1993 / Cameron-Gelbach-Miller 2008
  unit-level Rademacher sign-flips over the empirical residual pool.
  Requires a fully-observed panel; preserves within-unit dependence.
* `para.error` is silently ignored when `vartype != "parametric"`.

## Changed: tighter EM convergence defaults

* `tol`: default flipped from `1e-3` to **`1e-5`**.
* `max.iteration`: default flipped from `1000` to **`5000`**.

The pre-v2.4.2 default `tol = 1e-3` halted IFE/CFE EM well before
convergence: on factor-DGP simdata the EM stopped at iteration 116
with `att.avg = 2.87`, while running to `tol = 1e-7` (~2000 iters)
produces `att.avg = 2.43` --- an 18% gap between two valid stopping
points of the same procedure on the same data. CFE was worse
(40% gap). The new defaults stop the EM after it has actually
stabilized.

* **Inference at the old default was already correct.** Coverage
  simulations (K=80, known-truth DGP, true τ=3) show empirical
  coverage of 0.96 at both old and new defaults for IFE; bootstrap
  SE matches empirical SE in both. The fix improves
  *reproducibility* and *point-estimate stability across
  versions/machines*, not coverage validity.
* **What this means for users**: numerical output from prior versions
  remains valid inferentially (CIs still cover correctly), but the
  point-estimate values will shift on rerun under v2.4.2 --- typically
  by a few percent on canonical IFE, up to 40% on factor-heavy CFE.
  The new numbers are closer to the EM's actual converged minimum.
* **Speed cost**: ~2-5x slower main fit and bootstrap on
  factor-DGP IFE/CFE because EM iterates more (994 iters at 1e-5
  vs 116 at 1e-3 on simdata). GSC and MC paths unaffected
  (they were already converging within the old defaults).
* New `warning()` when EM hits `max.iteration` without satisfying
  the tol gate --- alerts users to under-converged fits on hard
  cases (e.g., very large N panels, near-collinear factors).

Set `tol = 1e-3, max.iteration = 1000` explicitly to reproduce
pre-v2.4.2 numerical output exactly.

## Bug fixes

* `vartype = "parametric"` × `ci.method ∈ {"basic", "percentile", "bc",
  "bca"}` produced 0% coverage CIs through v2.4.1 (the bootstrap
  distribution is H₀-centered, but reflection-based CIs assume centering
  at θ̂). `estimand()` now applies a variance-preserving location shift
  for parametric fits. The `"normal"` ci.method is byte-stable; the
  other four now produce nominal coverage.
* `vartype = "jackknife"` was previously rejected by `estimand()` with a
  slot-contract error. The slot contract is relaxed; only `ci.method =
  "normal"` is accepted (the Wald-style CI from the Tukey SE), with
  hard-error guidance pointing at `"bootstrap"` for the full ci.method
  surface.
* `log.att` and `aptt` silently dropped bootstrap replicates with
  `Y0_b ≤ 0` via `colMeans(..., na.rm = TRUE)`, contaminating the
  bootstrap distribution. Both now hard-error with actionable guidance
  (pre-transform Y, filter near-zero cells, or use a different
  estimand). `estimand("log.att", ...)` additionally hard-errors at the
  point-estimate level when any treated cell has `Y_obs ≤ 0` or
  `Y0_hat ≤ 0`.
* `vartype = "parametric"` with default `time.component.from =
  "notyettreated"` now produces a clearer error that names the user's
  literal `method` argument (was: "Parametric bootstrap is not valid
  when ..."; now: "vartype = 'parametric' requires time.component.from
  = 'nevertreated'. Your call: method = 'fe', time.component.from =
  'notyettreated'."). The reversal-check gate continues to fire first
  on reversal panels.
* `R/diagtest.R` "F-test Failed" message → "F-test could not be
  computed" --- the test never "failed" in any standard sense; the
  matrix arithmetic was undefined for the input.
* Parallel-worker package version warnings (e.g. "package 'mvtnorm'
  was built under R version X.Y.Z") suppressed via `clusterEvalQ`
  pre-load + targeted `withCallingHandlers`.

## Other changes

* `estimand()` warns when `ci.method` `c("basic", "percentile", "bc",
  "bca")` is requested on a fit with fewer than 1000 bootstrap
  replicates, recommending refit at `nboots = 1000` for stable tail
  quantiles (Efron 1987 §3; DiCiccio & Efron 1996 §4). The point
  estimate and SE are unaffected; the warning fires on every such
  call so the user can decide whether to suppress, refit, or
  proceed with caveat.
* `vartype = "jackknife"` with `Nco > 1000` emits a fit-time warning
  recommending `vartype = "bootstrap"` for tractability (full
  leave-one-out scales linearly in N and is slow at the v2.4.2 EM
  convergence defaults).
* `complex_fe_ub` and `cfe_iter` C++ entries gain optional `fit_init`
  parameter (NULL default preserves pre-existing cold-start behavior).
  This mirrors the existing warm-start infrastructure on
  `inter_fe_ub` / `inter_fe_mc` / inner EM helpers. Not exposed to
  the public API; reserved for future deferred features.

# fect 2.4.1

## New: parametric variance support in `estimand()`

* `estimand()`'s `vartype` argument now accepts `"parametric"` in
  addition to `"bootstrap"`, `"jackknife"`, and `"none"`. When the
  fit was produced with `fect(..., vartype = "parametric",
  keep.sims = TRUE)`, all four `type` values (`"att"`, `"att.cumu"`,
  `"aptt"`, `"log.att"`) work without modification, sourcing
  replicates from the parametric `fit$eff.boot` surface populated
  by the existing fit-time machinery.
* Byte-equality between `estimand(fit, "att", "event.time")` and
  `fit$est.att` is preserved under parametric (asserted by tests).
* The output `vartype` column reports the variance method actually
  used at fit time (read from `fit$vartype`), which may differ from
  the user-supplied `vartype` argument; the argument is informational
  and does not re-aggregate replicates.
* No changes to fit-time machinery, slot semantics, or the v2.4.0
  contract documented in `statsclaw-workspace/fect/ref/po-estimands-contract.md`.

# fect 2.4.0

## New: post-hoc estimands API

* New `estimand(fit, type, by, ...)` typed dispatcher computes
  alternative estimands directly from any fect imputation fit. Shipped
  types: `"att"` (default per-event-time ATT, byte-identical to
  `fit$est.att`), `"att.cumu"` (cumulative ATT, replaces `effect()`),
  `"aptt"` (average proportional treatment effect on the treated;
  Chen & Roth 2024), `"log.att"` (mean log-scale treatment effect).
  Shipped `by` axes: `"event.time"`, `"overall"`, plus reserved
  canonical values `"cohort"` / `"calendar.time"` for future commits.
  Returns a tidy data frame with consistent columns
  `(<by_key>, estimate, se, ci.lo, ci.hi, n_cells, vartype)` regardless
  of `type`. See `?estimand` and the new "Alternative estimands"
  vignette chapter for worked examples and the design rationale.
* New `imputed_outcomes(fit, cells, replicates, direction)` low-level
  accessor returns the cell-level imputed potential-outcome surface as
  a long-form data frame with documented columns
  `(id, time, event.time, cohort, treated, Y_obs, Y0_hat, eff,
  eff_debias, W.agg, [replicate])`. Use this for custom estimands the
  dispatcher does not ship; pipe to dplyr / data.table for arbitrary
  aggregation.
* `cells = ` filter argument on both `imputed_outcomes()` and
  `estimand()` accepts NULL (default), a logical vector, or a one-sided
  formula evaluated against the long-form data
  (e.g. `~ event.time %in% 1:5 & !id %in% bad_ids`). The
  `window = c(L, R)` argument on `estimand()` is sugar over
  `cells = ~ event.time >= L & event.time <= R`.
* `direction = c("on", "off")` on both functions selects the event-time
  grid for reversal panels.
* New `eff_debias` reserved slot on the fit object (NULL for plain
  imputation estimators; populated by future doubly-robust estimators)
  so DR scores can be added to the surface without breaking the
  long-form schema.

## Soft-deprecation: `effect()` and `att.cumu()`

* `effect()` and `att.cumu()` continue to work byte-identically to
  v2.3.x and emit a one-time-per-session message pointing at the
  unified `estimand()` API. Removal not before v3.0.0. Migration:
  - `effect(fit, cumu = TRUE)` → `estimand(fit, "att.cumu", "event.time")`
  - `effect(fit, cumu = FALSE)` → `estimand(fit, "att", "event.time")`
  - `att.cumu(fit, period = c(L, R))` →
    `estimand(fit, "att.cumu", "overall", window = c(L, R))`
  Numerical equality is asserted by package tests.

# fect 2.3.3

## Bug fixes

* Fix `"incorrect number of dimensions"` crash in `diagtest()` that
  surfaced intermittently with `parallel = TRUE` + small `nboots`.
  Two layers: (a) `R/diagtest.R` now uses `drop = FALSE` when filtering
  bootstrap columns by all-non-NA, so a single surviving column stays
  a matrix; (b) the bootstrap parallel path in `R/boot.R` now builds
  the PSOCK cluster via `parallelly::makeClusterPSOCK(rscript_libs =
  .libPaths())` (the same robust pattern used by the CV path),
  wrapped in a 3-attempt retry-with-backoff. If `doParallel` cluster
  init exhausts retries the bootstrap now degrades to sequential
  rather than crashing.
* `carryover.rm` is now stored on the fit object. `plot.fect()` no
  longer reads it from `as.list(x$call)$carryover.rm` (which silently
  gave the wrong K under `do.call()`, programmatic wrappers, or any
  call-rewriting code path). Behaviorally a no-op for fits built via
  named-argument `fect(...)`; correct under any other construction.

## Documentation

* Chapter 2 §Other estimands gains a worked example for post-hoc
  estimands derived from the imputed potential-outcome surface,
  showing APTT (Chen & Roth 2024) with bootstrap CIs from the
  existing fit slots. Issue #126 (ajunquera).

# fect 2.3.2

## Modern visual defaults for `plot.fect()` (visual breaking change)

* Default visual overhaul across all 14 plot types under
  `theme.bw = TRUE`: white panel, plain left-aligned title, thin grey
  reference lines, dashed treatment-onset vline, pre/post lightness
  contrast (`grey50` / `grey20`), publication-sized axis text
  (`cex.main = 11`, `cex.lab = 9`, `cex.axis = 8`, `cex.text = 3.0`),
  and compact legends.
* Placebo / carryover plots render highlighted periods as a single
  accent glyph (orange triangle for placebo, blue diamond for
  carryover, orange triangle for `carryover.rm`) instead of a stacked
  pair of circle + accent. Background rectangle behind each highlight
  period is opt-in via `highlight.fill = TRUE` --- default is glyph
  only, which keeps figures clean for print and grayscale.
* `highlight` argument extended to accept a character subset of
  `c("placebo", "carryover", "carryover.rm")` for selective
  per-test-type highlighting (e.g., `highlight = "placebo"` to
  render carryover periods as plain circles when both tests ran at
  fit time). Backward-compatible: `NULL` / `TRUE` / `FALSE` still
  behave as before.
* Stats annotation block (placebo / carryover / F / equivalence
  p-values) sits at the top-left panel corner with symmetric 2.5%
  inset and `2 × num_stat_lines` top padding so it never grazes the
  leftmost CI. Sized at `cex.text * 1.0` so it does not overpower
  the title. User-supplied `stats.pos` still wins.
* `loadings` (ggpairs) plot: correlation panel reformatted with
  overall + per-group entries; per-group label colors match the
  density-plot fills.
* Migrated off ggplot2 4.0's deprecated `fatten` / `lwd` arguments
  to the `size` / `linewidth` aesthetics. Clears the per-plot
  deprecation warnings.

## `legacy.style = TRUE` escape hatch

New `legacy.style` argument (default `FALSE`). Pass
`legacy.style = TRUE` for byte-identical reproduction of pre-2.3.1
figures (bold centered title, larger axis sizes, solid vline, blue
placebo triangles, no peach rectangle), regardless of `theme.bw`.

## `theme.bw = FALSE` soft-deprecated

Setting `theme.bw = FALSE` now emits a one-time per-session message
flagging removal in v2.5.0. Users who want the gray-panel look
should pass `legacy.style = TRUE` (which honors `theme.bw = FALSE`
exactly), or apply `+ ggplot2::theme_gray()` to the returned plot.

# fect 2.3.1

## New: `W.est` and `W.agg` arguments distinguish survey weights from IPW / balancing weights

`fect()` and `fect.formula()` gain two new arguments that control where
the weight column enters the estimator:

* `W.est` --- weight column for the outcome-model fit (the weighted least
  squares applied inside the IFE / MC / CFE solver).
* `W.agg` --- weight column for the across-treated-obs aggregation
  (`att.on`, `est.avg`, `est.att`).

Both default to `NULL` and fall back to the existing `W` argument when
left unset, so callers who pass only `W = "col"` get the same behavior as
v2.3.0 + the consistency fix below (W enters both fit and aggregation).
Pass the per-role arguments to specify finer behavior:

* Survey / sample weights: `W = "ws"` (or equivalently
  `W.est = W.agg = "ws"`). W enters both fit and aggregation.
* Robust-regression / heteroskedasticity / GLS weights: `W.est = "wr"`
  alone. The fit is weighted, the aggregation is unweighted.
* Inverse-probability / balancing / post-stratification weights:
  `W.agg = "ipw"` alone. The outcome model is fit unweighted (preserving
  doubly-robust properties), and the aggregation is weighted by IPW.

In v2.3.1, `W.est` and `W.agg` (when both supplied) must point to the
same column. Truly distinct columns for fit vs. aggregation (e.g. a
combined survey x IPW design where the outcome model uses survey weights
and the aggregation uses survey x IPW) are scheduled for v2.4.0; the
v2.3.1 design errors with an instructive message if requested.

**Caveat for IPW users.** `W.agg = "ipw"` fits the outcome model
unweighted and applies IPW only at the across-treated-obs aggregation.
This is closer to a doubly-robust estimator than v2.3.0's silent
everywhere-weighting --- but it is not a fully cross-fit doubly-robust
estimator. Residuals on never-treated controls used in any de-bias term
inherit in-sample shrinkage from the outcome fit, which DR theory
requires cross-fitting to eliminate. A fully cross-fit DR path is
scheduled for v3.0.

## Breaking change: weighted fits now have a single, consistent ATT surface

When `W = "<column>"` is supplied to `fect()`, every reported quantity on
the returned fit object now reflects those weights. Prior versions
maintained two parallel ATT pipelines on weighted fits: an unweighted one
(populated into `est.att`, `est.avg`, `att.boot`, `att.vcov`, etc.) and a
W-weighted one (populated into the parallel `est.att.W`, `est.avg.W`,
`att.W.boot`, `att.W.vcov` slots). `plot(fit)` silently substituted the
W-weighted pipeline for rendering while `print(fit)` and `fit$est.att`
returned the unweighted pipeline --- so the same fit object reported
different per-period ATTs and aggregate CIs depending on which surface
the user looked at.

As of 2.3.1, when `W` is non-NULL:

* `fit$est.att`, `fit$est.avg`, `fit$est.att90`, `fit$att.bound`,
  `fit$att.boot`, `fit$att.vcov`, `fit$est.placebo`, `fit$est.carryover`,
  and the `*.off` reverse-treatment counterparts all carry the
  W-weighted aggregations.
* `fit$att`, `fit$time`, `fit$count`, `fit$att.avg`, `fit$att.off`,
  `fit$time.off`, `fit$count.off`, `fit$att.placebo`, `fit$att.carryover`
  similarly carry the W-weighted aggregations from the per-method
  estimator.
* `print(fit)` now labels the obs-level row as `Tr obs sample-weighted (W)`
  (instead of `Tr obs equally weighted`) when W was supplied.
* The redundant `*.W` slots (`est.att.W`, `est.avg.W`, `att.W.boot`,
  `att.W.vcov`, `att.W.bound`, `att.on.W`, `time.on.W`, `count.on.W`,
  `att.avg.W`, `att.on.sum.W`, `W.on.sum`, `att.off.W`, `time.off.W`,
  `count.off.W`, `att.off.sum.W`, `W.off.sum`, `att.placebo.W`,
  `att.carryover.W`, `est.placebo.W`, `est.carryover.W`, `est.att.off.W`,
  `att.off.W.bound`, `att.off.W.vcov`) are no longer present on the
  returned fit object.

If you want the unweighted view of the same fit, refit with `W = NULL`.

The `weight` argument to `plot.fect()` is now a no-op (deprecated),
slated for removal in v2.5.0; passing it emits a deprecation warning.
Internally `plot.fect()` no longer auto-flips between two pipelines ---
it reads the canonical slots, which are already W-weighted when W was
supplied at fit time.

The C++ matrix-completion / IFE / CFE solvers (`inter_fe_mc`,
`inter_fe_ub`, `inter_fe_cfe`) already used W as a fit-time
weighted-least-squares weight in 2.3.0; this release does not change the
fit, only the result-object surface.

# fect 2.3.0

## Rolling-window cross-validation (standard ML design)

* New exported function `r.cv.rolling()`: a standalone user-facing helper
  for picking the number of factors `r` via standard rolling-window CV.
  For each of `k` folds, a fraction `cv.prop` of eligible units (controls
  plus treated pre-treatment) is sampled; only sampled units carry a
  mask in that fold. For each sampled unit, a random anchor time `t*` is
  drawn and the fold's training set excludes:
    1. `cv.nobs` observations starting at `t*` (the held-out, scored block);
    2. `cv.buffer` observations immediately before `t*` (gap buffer, attenuates
       AR-leakage at the past-side train/test boundary --- analogous to
       `cv.donut` for the existing CV strategies, but only on the past side
       since the future side is dropped by construction);
    3. all observations from `t* + cv.nobs` through the unit's
       end-of-eligible (the rolling-window step --- training cannot see
       the future of the held-out block; for treated units, end-of-eligible
       is the cell strictly before treatment onset, so post-treatment
       cells are never masked).
  MSPE is scored at the held-out block only and averaged across folds.
  This is the standard time-series CV design (cf. `forecast::tsCV`,
  `tidymodels::sliding_window`, `caret::createTimeSlices`) adapted to
  panel data.

* Per-fold unit sampling is required: masking every eligible unit at the
  same time would leave no donor data at the masked time points and break
  factor identification at the masked tails. With `cv.prop = 0.2`, every
  eligible unit lands in the holdout roughly `k * cv.prop = 2` times in
  expectation across `k` folds; unsampled units stay fully observed and
  contribute training data at every period.

* New parameters: `cv.buffer` (default 1, past-side buffer length ---
  analogous to `cv.donut` for the existing CV strategies, but only on
  the past side because the future side is dropped by construction);
  `k` (default 10 folds, matching the default for the existing CV
  strategies); `cv.prop` (default 0.2, fraction of eligible units
  sampled per fold; raised from 0.1 after small-panel stability tuning);
  `seed` (optional integer base seed for reproducible per-fold sampling
  and anchor selection).

* Closes the forward-leakage channel that the existing
  `cv.method = "all_units"` / `"treated_units"` (random contiguous-block
  masking) leaves open at `cv.donut = 0 / 1` under serially correlated
  residuals: under rolling-window CV, the train/test boundary on the
  future side is closed by construction.

* Workflow: call
  `r.cv.rolling(formula, data, index, method = "ife", cv.buffer = 1, k = 10, cv.prop = 0.2)`
  to get the chosen `r.cv`, then pass that to
  `fect(..., CV = FALSE, r = r.cv, se = TRUE)` for the inferential fit.

* Identical CV behavior across `method = "ife"` (IFE-EM, internal
  `time.component.from = "notyettreated"`) and `method = "gsynth"` (GSC,
  internal `time.component.from = "nevertreated"`). Both paths populate
  `Y.ct.full` at masked positions: the IFE-EM path via EM imputation,
  the GSC path via the model-implied factor product `F * t(lambda_co)`
  (see "GSC: Y.ct.full populated at control positions" below). Other
  methods (e.g. `"mc"`) are not yet supported.

* Return value is a list with `r.cv`, `cv.rule`, `mspe` (data.frame of
  per-r MSPE averaged across folds, plus fold-SE and held-out cell
  counts), `mspe.per.fold` (r-by-k matrix of per-fold MSPE), and the
  chosen `k`, `cv.nobs`, `cv.buffer`, `cv.prop`. Promoting the design
  to a `cv.method = "rolling"` option inside the main `fect()` CV
  dispatcher is deferred to a future release.

* Empirical motivation: on the Eibl & Hertog (2023) oil-rich panels with
  residual AR(1) of 0.56--0.93, fect's default CV (random anchors,
  `cv.donut` 0 or 1) pegs `r.cv = 5` on every (cell, estimator, rule)
  combination, even at widened `cv.nobs = 6` --- the forward-leakage hides
  the rank overfit. `r.cv.rolling()` recovers ranks consistent with the
  placebo-passing preferred rank for each outcome.

* **Behavior change vs the v2.3.0 development tip's tail-only design**:
  the prior implementation deterministically masked the LAST `cv.nobs`
  observations of each control unit (no folds, no random anchors).
  This was simpler but gave a single MSPE estimate per `r` with no
  fold-to-fold SE. Existing callers' `r.cv.rolling()` invocations will
  produce different numerical results under the new design; the
  selected `r.cv` is typically similar but no longer deterministic for
  a fixed dataset (set `seed` for reproducibility).

## CV API: cv.method = "rolling" in the main dispatcher (additive)

* `fect(CV = TRUE, cv.method = "rolling", ...)` now wires rolling-window
  cross-validation into the main `fect()` CV dispatcher for all factor-model
  methods (ife, cfe, gsynth, mc, both). The same masking logic that powers
  the standalone `r.cv.rolling()` is now available through the standard
  CV API: per-fold sampling of `cv.prop` of eligible units (controls plus
  treated pre-treatment), random anchors per sampled unit, `cv.nobs`-cell
  scored holdout, `cv.buffer`-cell past-side buffer, drop-from-anchor-to-
  end-of-eligible (rolling-window step). Treated post-treatment cells are
  never masked.

* New parameter `cv.buffer` (default 1) controls the past-side buffer for
  rolling CV; replaces the role `cv.donut` plays for block CV. `cv.donut`
  is unchanged for block strategies. Defaults are otherwise unchanged ---
  the existing `cv.method = "all_units"` / `"treated_units"` defaults
  still apply, so this is a fully additive change with no breaking
  defaults.

* `fect_mspe(out, cv.method = "rolling", cv.buffer = 1, ...)` for
  rolling-window-CV-based model comparison.

* `r.cv.rolling(method = "cfe", ...)` extends the standalone helper to
  Complex Fixed Effects. CFE-specific args (Z, gamma, Q, Q.type, kappa,
  extra index columns) are forwarded via `...` and held fixed; rolling
  CV picks `r` only.

* Default `cv.method` flips ("rolling" as the package-wide default),
  `cv.donut → cv.buffer` rename, and `(cv.method, cv.units)` API
  decomposition all remain deferred to a future "CV API unification"
  PR per the plan at statsclaw-workspace/fect/ref/cv-unification-plan.md.

## Bounded factor loadings for GSC

* New argument `loading.bound = "simplex"` (default `"none"`): constrains
  treated-unit factor loadings to the convex hull of control loadings via an
  entropy-regularized simplex projection. Solves, per treated unit `i`:

  ```text
  minimize     (1/gamma) * KL(w || uniform) + || u_pre - F_pre %*% t(Lambda_co) %*% w ||^2
  over w in Delta_{Nco}
  lambda.tr_i = t(Lambda_co) %*% w_i
  ```

  By construction, `Y_hat(0) = F %*% lambda.tr` is a convex combination of
  factor-implied control outcomes, so the counterfactual lies pointwise in
  `conv({Y_hat_co_j})` for every time period. Applies only to
  `method = "ife"` with `time.component.from = "nevertreated"` in this
  version.

* New argument `gamma.loading` (default `NULL`): scalar regularization
  strength for the new `"simplex"` projection. `NULL` triggers 5-fold
  cross-validation over a log-grid. When numeric, `gamma.loading` is used
  directly.

* New argument `gamma.loading.grid` (default `NULL`): user-supplied grid for
  `gamma.loading` CV; `NULL` uses `10^seq(-2, 2, length.out = 9)`.

* The unit-FE scalar `alpha.tr` is NOT bounded; under `loading.bound = "simplex"`
  with `force %in% c("unit", "two-way")`, it is computed as the residual-mean
  `mean(U.tr.pre - F.hat.pre %*% t(lambda.tr))` per treated unit.

* Solver: softmax reparameterization with `stats::optim(method = "L-BFGS-B")`
  and an analytic gradient; mirror-descent fallback on ill-conditioned
  inputs. No new R dependencies.

### Diagnostic outputs (under `loading.bound = "simplex"`)

* `loading.bound`: character, records the setting used.
* `gamma.loading`: the value used (CV-selected or user-supplied).
* `loading.proj.resid`: `Ntr`-vector of `|| U.tr.pre - F.hat.pre %*% lambda.tr ||`
  per treated unit. Values substantially above the control-fit RMSE flag
  treated units lying near or outside `conv(Lambda_co)` (simplex constraint
  binds).

### Semantic change to `wgt.implied` (under `loading.bound = "simplex"` only)

* `wgt.implied` becomes the `Ntr x Nco` simplex-weight matrix: each row sums
  to 1 and is non-negative. This is a direct byproduct of the solver and
  replaces the Moore-Penrose pseudo-inverse representation under the bound.
  When `loading.bound = "none"` (default), `wgt.implied` is unchanged.

### Known caveats

* Percentile bootstrap intervals may under-cover when the simplex constraint
  binds (true treated loading on the boundary of `conv(Lambda_co)`); this is
  the Andrews (1999, 2001) non-standard-limit regime for constrained
  estimators. Detect via `loading.proj.resid`. Boundary-corrected inference
  is deferred to a later release.

* v1 does not support the not-yet-treated IFE dispatch, the MC method, or
  the CFE method. `loading.bound = "simplex"` errors cleanly when combined
  with any of these.

## Parallelism cleanup (Phase A bootstrap)

* Phase A's bootstrap error simulation (`R/boot.R::draw.error`) migrated
  from `foreach %dopar%` to `future.apply::future_lapply`. The old
  `%dopar%` inherited whatever backend was registered globally; after any
  prior parallel fect call, `run_dopar_retry`'s `on.exit` left `doFuture`
  registered, so a subsequent call's Phase A inherited a backend that
  shipped heavy closures per iteration --- producing an ~8x slowdown on
  variant (iii) bootstraps in multi-fit sessions (e.g., a forest plot run).

* The `doFuture::registerDoFuture()` re-registration inside
  `run_dopar_retry`'s `on.exit` was removed; it was the source of the
  global state pollution. The function still falls back to `doParallel`
  if the future backend errors; it just no longer leaves a global
  doFuture registration behind.

* New regression test (`tests/testthat/test-phase-a-future-state.R`):
  asserts two consecutive `fect(parallel = TRUE)` calls in the same R
  process have wall-time ratio < 3x.

## GSC: Y.ct.full populated at control positions

* On the GSC path (`method = "ife"` with
  `time.component.from = "nevertreated"`), `Y.ct.full[, co]` is now
  overwritten with the model-implied factor product `F * t(lambda_co)`
  after the shared `Y.ct.full <- Y.ct` assignment (sourced from
  `est.co.best$factor` and `est.co.best$lambda`, gated on dim agreement
  and non-empty rank). Closes a gap that left `NA` at masked control
  positions because the residual recipe `Y.co - residuals` propagates
  `NA`. Enables user-space rolling CV (`r.cv.rolling()`) for
  `method = "gsynth"`.

* No change to ATT, gap, or `est.avg`: those are computed from
  treated-unit positions and do not consume `Y.ct.full[, co]`. Verified
  on the `simgsynth` anchor (set.seed(11), r=2, force="two-way"):
  ATT.avg unchanged at 4.639593 vs unmodified dev; new control-column
  contents match `F * t(lambda.co)` with max abs diff = 0.

# fect 2.2.1

Parametric-bootstrap fixes (`se = TRUE`, `vartype = "parametric"`):

* Parametric bootstrap on unbalanced panels now correctly reflects
  within-unit serial correlation. Prior versions used a diagonal residual
  covariance in the Gaussian draw, under-estimating ATT standard errors on
  serially correlated data by ≈ √((1+ρ)/(1-ρ)) at AR(1) coefficient ρ.
  Balanced panels and `vartype` ∈ {"bootstrap", "jackknife"} are unaffected.
* Fixed `Unsupported bootstrap method: fe` crash when `method = "gsynth"` or
  `"cfe"` and CV selected `r.cv = 0`. Reported against the `gsynth` wrapper,
  which delegates SE to fect.
* Fixed `one.nonpara` dispatcher so `ife+notyettreated`, `cfe+nevertreated`,
  and `cfe+notyettreated` bootstraps route to the correct Loop-2 estimator;
  previously all three produced incorrect SEs. Introduces internal helpers
  `impute_Y0()` and `valid_controls()`.
* Added hard gate erroring on `ife + notyettreated + parametric`; a coverage
  simulation showed ~80% vs 95% nominal. Use `time.component.from = "nevertreated"`
  or a non-parametric `vartype`.

Parallel cross-validation:

* IFE, MC, and CFE cross-validation now run in parallel via `future_lapply`,
  dispatching `(r, fold)` (or `(lambda, fold)`) flat across workers. Auto-engages
  above `Nco * TT > 20000` for IFE/MC, `> 60000` for CFE.
* The `parallel` argument now accepts five forms: `TRUE`, `FALSE`, `"cv"`,
  `"boot"`, `c("cv", "boot")`. Scalar forms are backward-compatible; string
  forms bypass the auto-threshold.
* MC-only tradeoff: `break_check` short-circuits in serial mode only; parallel
  MC evaluates all candidate lambdas. Prefer `parallel = FALSE` for MC if the
  search typically terminates early.
* The future plan is saved and restored on exit (including error paths), so
  caller-set `future::plan()` is unaffected.
* Internal: `(r, fold)` scoring extracted to `R/cv-helpers.R`;
  `fect_nevertreated.R` parallel CV migrated from `foreach %dopar%` (fold-only)
  to `future_lapply` (flat r × k). The migration also resolves a latent
  worker-visibility issue in the prior `foreach` path.
* Fix: vector `parallel = c("cv", "boot")` no longer errors in `fect_boot`,
  `fit_test`, `permutation`, `fect_sens`, or `did_wrapper` — five sites had
  legacy scalar `parallel == TRUE` / `if (parallel)` checks.

# fect 2.2.0

* Added CFE (Complex Fixed Effects) estimator (`method = "cfe"`)
* Added `time.component.from` parameter for latent factor estimation timing
* Added k-fold cross-validation (`cv.sample`) for nevertreated designs
* Improved plot styling: pre/post shading colors, harmonized `type = "esplot"`
* Fixed EM convergence and solver equivalence issues in CFE routines (C++)
* Fixed bootstrap and parallel setup crashes
* Restructured Quarto book with new CFE chapter

# fect 2.1.1

* Added `codetools` to Imports in DESCRIPTION (required by `trim_closure_env()` in `boot.R`)
* Added `importFrom("utils", "tail")` to NAMESPACE (used in `fect_mspe.R`)
* Bumped version to 2.1.1 and updated Date field for CRAN submission

# fect 2.0.4

* Add new plot `type = "hte"`

# fect 2.0.0

* New syntax
* Merged in **gsynth**

# fect 1.0.0

* First CRAN version
* Fixed bugs

# fect 0.6.5

* Replace fastplm with fixest for fixed effects estimation
* Added plots for heterogeneous treatment effects
* Fixed bugs

# fect 0.4.1

* Added a `NEWS.md` file to track changes to the package.
