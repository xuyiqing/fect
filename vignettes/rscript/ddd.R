## ----.common, include = FALSE-------------------------------------------------
source("_common.R")


## ----setup-ddd, echo = FALSE, message = FALSE, warning = FALSE----------------
set.seed(1234)
data(sim_mod)
data(lawall)


## digraph DAG {
##   graph [rankdir = LR, nodesep = 0.35, ranksep = 0.45, fontname = "Helvetica", fontsize = 12, newrank = true];
##   node [shape = box, style = rounded, fontname = "Helvetica", fontsize = 11, width = 1, height = 0.45];
##   edge [arrowsize = 0.6, color = "grey25"];
##   subgraph cluster_b {
##     label = "(b) Treatment affects the moderator"; labeljust = l; color = white;
##     Hb [label = "History H"]; Mb [label = "Moderator M"];
##     Db [label = "Treatment D"]; Yb [label = "Outcome Y"];
##     Pb [label = "Earlier D"];
##     Ub [label = "Unobserved U", style = "rounded,dashed"];
##     Hb -> Mb; Db -> Yb;
##     Hb -> Db; Hb -> Yb; Mb -> Yb;
##     Ub -> Mb [style = dashed]; Ub -> Db [style = dashed]; Ub -> Yb [style = dashed];
##     Db -> Mb [color = "#a8003b", penwidth = 1.6];
##     Pb -> Mb [color = "#a8003b", penwidth = 1.6];
##   }
##   subgraph cluster_a {
##     label = "(a) Admissible moderator"; labeljust = l; color = white;
##     Ha [label = "History H"]; Ma [label = "Moderator M"];
##     Da [label = "Treatment D"]; Ya [label = "Outcome Y"];
##     Ua [label = "Unobserved U", style = "rounded,dashed"];
##     Ha -> Ma; Ma -> Da; Da -> Ya;
##     Ha -> Da; Ha -> Ya; Ma -> Ya;
##     Ua -> Ma [style = dashed]; Ua -> Da [style = dashed]; Ua -> Ya [style = dashed];
##   }
## }

## ----sim_head-----------------------------------------------------------------
head(sim_mod)


## ----mod_fit, cache = TRUE, message = FALSE-----------------------------------
fit <- fect(Y ~ D, data = sim_mod, index = c("id", "time"), moderator = "M")
fit.common <- fect(Y ~ D, data = sim_mod, index = c("id", "time"),
                   moderator = "M", moderator.fe = "common")


## ----mod_common, cache = TRUE-------------------------------------------------
em.common <- fect_moderate(fit.common, nboots = 200, seed = 1)
em.common$estimates


## ----mod_em, cache = TRUE-----------------------------------------------------
em <- fect_moderate(fit, nboots = 200, seed = 1)
em


## ----em_jack, cache = TRUE----------------------------------------------------
em.jk <- fect_moderate(fit, vartype = "jackknife")
em.jk$estimates


## ----mod_em_plot, cache = TRUE, fig.width = 7, fig.height = 3.5---------------
plot(em)


## ----cont_fit, cache = TRUE, message = FALSE----------------------------------
fit.c <- fect(Y_c ~ D, data = sim_mod, index = c("id", "time"), moderator = "Mc")
em.c <- fect_moderate(fit.c, nboots = 200, seed = 1)
em.c


## ----cont_curve, cache = TRUE, fig.width = 8, fig.height = 4.5----------------
plot(em.c, type = "curve")


## ----nc, cache = TRUE, message = FALSE----------------------------------------
fit.nc <- fect(Y_nc ~ D, data = sim_mod, index = c("id", "time"), moderator = "M")
nc <- fect_moderate(fit.nc, nboots = 200, seed = 1)
nc$estimates


## ----cm_gps, cache = TRUE-----------------------------------------------------
cm <- fect_cm(fit, gps = ~ H, data = sim_mod, nboots = 200, seed = 1)
cm


## ----pb_hold, cache = TRUE----------------------------------------------------
pb <- fect_pb(fit, nboots = 200, seed = 1)
pb


## ----pb_hold_plot, cache = TRUE, fig.width = 6, fig.height = 4----------------
plot(pb)


## ----pb_fail, cache = TRUE, message = FALSE, fig.width = 6, fig.height = 4----
fit.fail <- fect(Y_fail ~ D, data = sim_mod, index = c("id", "time"), moderator = "M")
pb.fail <- fect_pb(fit.fail, nboots = 200, seed = 1)
pb.fail$equiv[c("estimate", "ci90", "margin", "reject")]
pb.fail.m <- fect_pb(fit.fail, nboots = 200, seed = 1, margin = 0.5)
pb.fail.m
plot(pb.fail.m)


## ----cont_pb, cache = TRUE----------------------------------------------------
pb.c <- fect_pb(fit.c, nboots = 200, seed = 1)
pb.c$flat


## ----lawall_long, cache = TRUE------------------------------------------------
days <- c(paste0("don_m", 7:1), paste0("don_", 1:14))
lw <- data.frame(id = rep(lawall$id, each = 21), day = rep(1:21, nrow(lawall)),
                 Y = 100 * as.vector(t(as.matrix(lawall[, days]))),
                 issue = rep(lawall$issue, each = 21))
lw$D <- as.integer(rep(lawall$negative, each = 21) == 1 & lw$day >= 8)
## the four randomized cells, for the bootstrap
cell <- setNames(paste(lawall$negative, lawall$issue), lawall$id)


## ----lawall_fit, cache = TRUE, message = FALSE--------------------------------
fit.lw <- fect(Y ~ D, data = lw, index = c("id", "day"), moderator = "issue")
em.lw <- fect_moderate(fit.lw, nboots = 200, seed = 1, strata = cell, cores = 8)
subset(em.lw$by.time, event.time == 7)


## ----lawall_ddd, cache = TRUE-------------------------------------------------
W <- 100 * as.matrix(lawall[, days])
chg <- W[, "don_7"] - rowMeans(W[, 1:7])  # day 7 minus the mean before the email
m <- tapply(chg, list(negative = lawall$negative, issue = lawall$issue), mean)
(m["1", "1"] - m["0", "1"]) - (m["1", "0"] - m["0", "0"])


## ----lawall_common, cache = TRUE, message = FALSE-----------------------------
fit.lw.common <- fect(Y ~ D, data = lw, index = c("id", "day"),
                      moderator = "issue", moderator.fe = "common")
em.lw.common <- fect_moderate(fit.lw.common, nboots = 0)
subset(em.lw.common$by.time, event.time == 7)
m["0", "1"] - m["0", "0"]  # the cue difference among positive-email recipients


## ----lawall_cm, cache = TRUE--------------------------------------------------
h <- c("block", "member", "fundraiser", "membership_amount", "volunteer",
       "donor_1yr", "double_ask", "region")
cm.lw <- fect_cm(fit.lw, gps = ~ block + member + fundraiser + membership_amount +
                   volunteer + donor_1yr + double_ask + region,
                 data = merge(lw, lawall[, c("id", h)], by = "id"),
                 nboots = 200, seed = 1, strata = cell, cores = 8)
subset(cm.lw$by.time, event.time == 7)
cm.lw$balance


## ----lawall_pb, cache = TRUE, fig.width = 6, fig.height = 4-------------------
pb.lw <- fect_pb(fit.lw, nboots = 200, seed = 1, cores = 8, boot.strata = cell)
pb.lw$wald
plot(pb.lw, xlim = c(-7, 14))

