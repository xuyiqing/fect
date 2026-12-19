## ----.common, include = FALSE-------------------------------------------------
source("_common.R")


## ----setup-hte, echo = FALSE, message = FALSE, warning = FALSE----------------
set.seed(1234)
data(sim_base)
data(sim_mod)
data(lawall)


## ----hte_setup, eval=TRUE, cache=TRUE, message=FALSE, results='hide'----------
out.fect <- fect(Y ~ D + X1 + X2, data = sim_base, index = c("id","time"),
  method = "fe", force = "two-way", se = TRUE, seed = 1234,
  parallel = TRUE, cores = 16, nboots = 1000)


## ----hte, eval = TRUE, cache = TRUE, warning = FALSE, fig.width = 6, fig.height = 4.5----
plot(out.fect, type = "box", xlim = c(-15, 10))


## ----hte_time, eval = TRUE, cache = TRUE, warning = FALSE, fig.width = 6, fig.height = 4.5----
plot(out.fect, type = "calendar", xlim = c(1, 35))


## ----hte_X1, eval = TRUE, cache = TRUE, warning = FALSE, fig.width = 6, fig.height = 4.5----
plot(out.fect, type = "hte", covariate = "X1")


## ----sim_head-----------------------------------------------------------------
head(sim_mod)


## ----mod_fit, cache = TRUE, message = FALSE-----------------------------------
fit <- fect(Y ~ D, data = sim_mod, index = c("id", "time"), moderator = "M")
fit.common <- fect(Y ~ D, data = sim_mod, index = c("id", "time"),
                   moderator = "M", moderator.fe = "common")


## ----mod_common, cache = TRUE-------------------------------------------------
em <- fect_moderate(fit, nboots = 200, seed = 1)
em.common <- fect_moderate(fit.common, nboots = 200, seed = 1)
em.common$estimates


## ----mod_em, cache = TRUE-----------------------------------------------------
em


## ----mod_em_plot, cache = TRUE, fig.width = 7, fig.height = 3.5---------------
plot(em)


## ----pb_hold, cache = TRUE----------------------------------------------------
pb <- fect_pb(fit, nboots = 200, seed = 1)
pb


## ----pb_hold_plot, cache = TRUE, fig.width = 6, fig.height = 4----------------
plot(pb)


## ----pb_fail, cache = TRUE, message = FALSE, fig.width = 6, fig.height = 4----
fit.fail <- fect(Y_fail ~ D, data = sim_mod, index = c("id", "time"), moderator = "M")
pb.fail <- fect_pb(fit.fail, nboots = 200, seed = 1, margin = 0.5)
pb.fail$wald
plot(pb.fail)


## ----cont_fit, cache = TRUE, message = FALSE----------------------------------
fit.c <- fect(Y_c ~ D, data = sim_mod, index = c("id", "time"), moderator = "Mc")
em.c <- fect_moderate(fit.c, nboots = 200, seed = 1)
em.c


## ----cont_curve, cache = TRUE, fig.width = 8, fig.height = 4.5----------------
plot(em.c, type = "curve")


## ----cont_pb, cache = TRUE----------------------------------------------------
pb.c <- fect_pb(fit.c, nboots = 200, seed = 1)
pb.c$flat


## ----cm_gps, cache = TRUE-----------------------------------------------------
cm <- fect_cm(fit, gps = ~ H, data = sim_mod, nboots = 200, seed = 1)
cm


## ----cm_fe, eval = TRUE, cache = TRUE, message = FALSE, results = 'hide'------
out.cm <- fect(Y ~ D + X1 + X2, data = sim_base, index = c("id", "time"),
               method = "fe", force = "two-way", se = TRUE, seed = 1234,
               cm = TRUE, parallel = TRUE, cores = 16, nboots = 1000)


## ----hte_cm, eval = TRUE, cache = TRUE, warning = FALSE, fig.width = 6, fig.height = 4.5----
plot(out.cm, type = "hte", covariate = "X1", cm = TRUE,
     xlab = "Moderator (X1)", ylab = "Effect on Y", ylim = c(-0.5, 5))


## ----iden_test, eval = TRUE, cache = TRUE, message = FALSE--------------------
iden.test <- fect_iden(out.cm, moderator = "X1")
c(p.treated = iden.test$e1$p, p.control = iden.test$e0$p)


## ----nc, cache = TRUE, message = FALSE----------------------------------------
fit.nc <- fect(Y_nc ~ D, data = sim_mod, index = c("id", "time"), moderator = "M")
nc <- fect_moderate(fit.nc, nboots = 200, seed = 1)
nc$estimates


## ----lawall_long, cache = TRUE------------------------------------------------
days <- c(paste0("don_m", 7:1), paste0("don_", 1:14))
lw <- data.frame(id = rep(lawall$id, each = 21), day = rep(1:21, nrow(lawall)),
                 Y = 100 * as.vector(t(as.matrix(lawall[, days]))),
                 issue = rep(lawall$issue, each = 21))
lw$D <- as.integer(rep(lawall$negative, each = 21) == 1 & lw$day >= 8)


## ----lawall_fit, cache = TRUE, message = FALSE--------------------------------
fit.lw <- fect(Y ~ D, data = lw, index = c("id", "day"), moderator = "issue")
em.lw <- fect_moderate(fit.lw, nboots = 200, seed = 1, cores = 8)
subset(em.lw$by.time, event.time == 7)


## ----lawall_cm, cache = TRUE--------------------------------------------------
cm.lw <- fect_cm(fit.lw, gps = ~ block + member + fundraiser + membership_amount +
                   volunteer + donor_1yr + double_ask + region,
                 data = merge(lw, lawall[, c("id", "block", "member", "fundraiser",
                                             "membership_amount", "volunteer", "donor_1yr",
                                             "double_ask", "region")], by = "id"),
                 nboots = 200, seed = 1, cores = 8)
subset(cm.lw$by.time, event.time == 7)


## ----lawall_pb, cache = TRUE, fig.width = 6, fig.height = 4-------------------
pb.lw <- fect_pb(fit.lw, nboots = 200, seed = 1, cores = 8)
pb.lw$wald
plot(pb.lw, xlim = c(-7, 14))

