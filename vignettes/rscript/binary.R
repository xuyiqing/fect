## ----.common, include = FALSE-------------------------------------------------
source("_common.R")


## ----setup-binary, echo = FALSE-----------------------------------------------
set.seed(1234)


## ----load-binary, message = FALSE, warning = FALSE----------------------------
data(sim_binary)


## ----binary-why---------------------------------------------------------------
## two units whose latent index rises by the same 0.5
p.before <- pnorm(c(treated = -1, never.treated = 0))
p.after <- pnorm(c(treated = -1, never.treated = 0) + 0.5)
round(rbind(before = p.before, after = p.after, change = p.after - p.before), 3)


## ----binary-truth-------------------------------------------------------------
true.att <- mean(sim_binary$eff[sim_binary$D == 1])
round(true.att, 3)


## ----binary-panelview, fig.width = 7, fig.height = 5, message = FALSE, warning = FALSE----
library(panelView)
panelview(Y ~ D, data = sim_binary, index = c("id", "time"),
          axis.lab = "time", xlab = "Time", ylab = "Unit",
          background = "white", main = "Treatment status")


## ----binary-fit, cache = TRUE, message = FALSE--------------------------------
out.bin <- fect(Y ~ D + X1 + X2, data = sim_binary, index = c("id", "time"),
                binary = TRUE, method = "ife", r = 1, CV = FALSE,
                se = TRUE, vartype = "jackknife", parallel = TRUE, cores = 4)
out.bin$est.avg


## ----binary-coef--------------------------------------------------------------
out.bin$est.beta      # on the latent index
out.bin$est.marginal  # on the probability scale


## ----binary-tol, cache = TRUE, message = FALSE--------------------------------
out.tol <- fect(Y ~ D + X1 + X2, data = sim_binary, index = c("id", "time"),
                binary = TRUE, method = "ife", r = 1, CV = FALSE,
                tol = 1e-7, max.iteration = 10000, se = FALSE)
round(c(default.tol = out.bin$att.avg, tol.1e7 = out.tol$att.avg), 3)


## ----binary-cv, cache = TRUE, message = FALSE---------------------------------
out.cv <- fect(Y ~ D + X1 + X2, data = sim_binary, index = c("id", "time"),
               binary = TRUE, method = "ife", r = c(0, 3), CV = TRUE, se = FALSE)
out.cv$CV.out
out.cv$r.cv


## ----binary-boot, cache = TRUE, message = FALSE-------------------------------
out.boot <- fect(Y ~ D + X1 + X2, data = sim_binary, index = c("id", "time"),
                 binary = TRUE, method = "ife", r = 1, CV = FALSE,
                 se = TRUE, vartype = "bootstrap", nboots = 200,
                 parallel = TRUE, cores = 4, seed = 1234)
out.boot$est.avg


## ----binary-gap, fig.width = 7, fig.height = 5--------------------------------
plot(out.bin, main = "Estimated effects on Pr(Y = 1)")


## ----binary-ct, fig.width = 7, fig.height = 5---------------------------------
plot(out.bin, type = "counterfactual")


## ----binary-placebo, cache = TRUE, message = FALSE----------------------------
out.placebo <- fect(Y ~ D + X1 + X2, data = sim_binary, index = c("id", "time"),
                    binary = TRUE, method = "ife", r = 1, CV = FALSE,
                    se = TRUE, vartype = "jackknife", parallel = TRUE, cores = 4,
                    placeboTest = TRUE, placebo.period = c(-2, 0))
out.placebo$est.placebo


## ----binary-placebo-plot, fig.width = 7, fig.height = 5-----------------------
plot(out.placebo)


## ----binary-exit, fig.width = 7, fig.height = 5-------------------------------
plot(out.bin, type = "exit")


## ----binary-linear, cache = TRUE, message = FALSE-----------------------------
out.lin.ife <- fect(Y ~ D + X1 + X2, data = sim_binary, index = c("id", "time"),
                    method = "ife", r = 1, CV = FALSE, se = FALSE)
out.lin.fe <- fect(Y ~ D + X1 + X2, data = sim_binary, index = c("id", "time"),
                   method = "fe", se = FALSE)
round(c(truth = true.att, probit.ife = out.bin$att.avg,
        linear.ife = out.lin.ife$att.avg, linear.fe = out.lin.fe$att.avg), 3)

