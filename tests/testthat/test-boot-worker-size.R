## What a parallel bootstrap sends to its workers, and what it attaches there.
##
## The function that runs one replicate is cut down with trim_closure_env()
## before it goes to the workers, so that it carries only the objects it uses. A
## helper it calls must be cut down as well: a function keeps the environment it
## was made in, and one helper that is left as it was takes every object of
## fect_boot() with it. That copy goes to each worker, and on a large panel the
## parallel backend refuses to start.
##
## The tests look at each function that trim_closure_env() returns, and at the one
## that simulates the errors of the parametric bootstrap on the workers, together
## with everything that can be reached from it. None of the calls in progress, and
## fect_boot() is one of them, may be reached.
##
## The backend also has a limit on what it sends, the option
## future.globals.maxSize. fect() raises a low limit while it runs, and leaves
## the user's option as it was.
##
## The workers must not attach fixest. When it is attached in a new RStudio
## project it writes a settings file in the user's configuration folder, and
## workers that start together can read the file while another one writes it.

.bw_said <- function(expr) {
  warned <- character(0)
  value <- withCallingHandlers(suppressMessages(expr), warning = function(w) {
    warned <<- c(warned, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(fit = value, warned = warned)
}

## 40 units, 16 periods; units 1-12 are treated from period 11, 12 or 13 on.
## `lone`: in the last two periods unit 13 is the only untreated unit with data.
.bw_panel <- function(lone) {
  set.seed(1)
  d <- expand.grid(time = 1:16, id = 1:40)
  d$D <- as.integer(d$id <= 12 & d$time > 10 + d$id %% 3)
  d$Y <- rnorm(40)[d$id] + rnorm(16)[d$time] + 2 * d$D + rnorm(nrow(d), sd = 0.3)
  if (lone) d$Y[d$time >= 15 & d$id > 13] <- NA
  d
}

.bw_kinds <- list(
  bootstrap = list(method = "fe", vartype = "bootstrap"),
  jackknife = list(method = "fe", vartype = "jackknife"),
  parametric = list(method = "gsynth", r = 0, vartype = "parametric")
)

## A parallel fit runs in a new project folder with a configuration folder of
## its own, so the user's settings are never touched. `settings`: the files that
## fixest wrote there; `attached`: the packages attached on the workers.
.bw_fit <- function(kind, lone, parallel = FALSE) {
  args <- c(
    list(Y ~ D, data = .bw_panel(lone), index = c("id", "time"), force = "two-way",
         CV = FALSE, se = TRUE, nboots = 8, seed = 1, min.T0 = 1, tol = 1e-9,
         keep.sims = TRUE, parallel = parallel),
    if (parallel) list(cores = 2), .bw_kinds[[kind]]
  )
  if (!parallel) return(.bw_said(do.call(fect, args)))

  project <- withr::local_tempdir()
  file.create(file.path(project, "new.Rproj"))
  config <- file.path(project, "config")
  dir.create(config)
  withr::local_envvar(R_USER_CONFIG_DIR = config)
  withr::local_dir(project)

  start <- fect:::.fect_make_future_cluster
  workers <- NULL
  withr::defer(try(parallel::stopCluster(workers), silent = TRUE))
  testthat::local_mocked_bindings(
    .fect_make_future_cluster = function(cores) workers <<- start(cores),
    .package = "fect"
  )
  r <- .bw_said(do.call(fect, args))
  c(r, list(
    settings = list.files(config, pattern = "fixest", recursive = TRUE),
    attached = unique(unlist(parallel::clusterEvalQ(workers, search())))
  ))
}

.bw_among <- function(e, envs) any(vapply(envs, identical, NA, e))

## Every environment that goes along when `x` is sent: those of functions, of
## list elements and of attributes, their contents and their parents. Packages
## and the global environment are not sent. The search does not enter `stop.at`.
.bw_reached <- function(x, stop.at) {
  found <- list()
  todo <- list(x)
  while (length(todo) > 0) {
    y <- todo[[1]]
    todo <- todo[-1]
    if (is.environment(y)) {
      shared <- isNamespace(y) || !is.null(attr(y, "name")) ||
        .bw_among(y, list(globalenv(), baseenv(), emptyenv()))
      if (shared || .bw_among(y, found)) next
      found <- c(found, list(y))
      if (.bw_among(y, stop.at)) next
      todo <- c(todo, list(parent.env(y)), unname(as.list.environment(y, all.names = TRUE)))
    } else {
      if (typeof(y) == "closure") todo <- c(todo, list(environment(y)))
      if (is.list(y)) todo <- c(todo, unname(unclass(y)))
      if (!is.null(attributes(y))) todo <- c(todo, unname(attributes(y)))
    }
  }
  found
}

## Runs a fit and looks at each function that trim_closure_env() returns, at the
## moment it returns it, and at the function given to future_lapply(). `step`:
## which of the two; `calls`: how many of the calls in progress it carries;
## `share`: its size when sent, relative to all objects of the function that
## trimmed or sent it.
.bw_watch <- function(...) {
  trim <- fect:::trim_closure_env
  send <- future.apply::future_lapply
  size <- function(x) length(serialize(x, NULL))
  seen <- NULL
  look <- function(step, fun, caller, frames) {
    reached <- .bw_reached(fun, frames)
    seen <<- rbind(seen, data.frame(
      step = step, args = paste(names(formals(fun)), collapse = ", "),
      calls = sum(vapply(reached, .bw_among, NA, envs = frames)),
      share = size(fun) / size(as.list(caller, all.names = TRUE))
    ))
  }
  testthat::local_mocked_bindings(
    trim_closure_env = function(fun) {
      caller <- parent.frame()
      out <- trim(fun)
      look("trimmed", out, caller, sys.frames())
      out
    },
    .package = "fect"
  )
  testthat::local_mocked_bindings(
    future_lapply = function(X, FUN, ...) {
      look("sent", FUN, parent.frame(), sys.frames())
      send(X, FUN, ...)
    },
    .package = "future.apply"
  )
  c(.bw_fit(...), list(seen = seen))
}

## The parallel fits on the panel with lone cells, each run once: the bootstrap
## under a user's limit of 1 KiB, the others with the option unset. `after`: the
## option once fect() is done.
.bw_low <- 1024
.bw_kept <- new.env()
.bw_parallel <- function(kind) {
  if (is.null(.bw_kept[[kind]])) {
    limit <- if (kind == "bootstrap") .bw_low
    withr::with_options(list(future.globals.maxSize = limit), {
      r <- .bw_watch(kind, TRUE, parallel = TRUE)
      r["after"] <- list(getOption("future.globals.maxSize"))
    })
    .bw_kept[[kind]] <- r
  }
  .bw_kept[[kind]]
}

test_that("the search finds a frame that a helper of a trimmed function still carries", {
  outer <- function(cut) {
    ballast <- rnorm(10)
    level <- 1
    helper <- function(x) x + level
    if (cut) helper <- fect:::trim_closure_env(helper)
    one <- fect:::trim_closure_env(function(x) helper(x))
    .bw_among(environment(), .bw_reached(list(one), sys.frames()))
  }
  expect_true(outer(cut = FALSE))
  expect_false(outer(cut = TRUE))
})

test_that("the function for one replicate does not carry the objects of fect_boot()", {
  skip_on_cran()
  for (lone in c(FALSE, TRUE)) for (kind in names(.bw_kinds)) {
    r <- .bw_watch(kind, lone)
    info <- paste(kind, if (lone) "with lone cells" else "without lone cells")
    ## the panel is the one meant, and the function for one replicate was seen
    expect_identical(any(r$fit$lone.cells), lone, info = info)
    expect_identical(sum(r$seen$args == "num"), 1L, info = info)
    expect_identical(sum(r$seen$calls), 0L, info = info)
    expect_lt(max(r$seen$share), 0.5, label = paste("share of the frame that is sent,", info))
  }
})

test_that("nor does the function that is sent to the workers", {
  skip_on_cran()
  for (kind in names(.bw_kinds)) {
    seen <- .bw_parallel(kind)$seen
    seen <- seen[seen$step == "trimmed", ]
    ## that function takes the number of the replicate, `j`
    expect_true(any(seen$args == "j"), info = kind)
    expect_identical(sum(seen$calls), 0L, info = kind)
    expect_lt(max(seen$share), 0.5, label = paste("share of the frame that is sent,", kind))
  }
})

test_that("parametric bootstrap: nor does the function that simulates the errors on the workers", {
  skip_on_cran()
  seen <- .bw_parallel("parametric")$seen
  seen <- seen[seen$step == "sent", ]
  expect_identical(nrow(seen), 1L)
  expect_identical(seen$calls, 0L)
  expect_lt(seen$share, 0.5)
})

test_that("a low limit on what is sent stops no parallel bootstrap, and the option is kept", {
  skip_on_cran()
  ## the warning would be "Future backend failed"
  r <- .bw_parallel("bootstrap")
  expect_identical(r$warned, character(0))
  expect_identical(r$after, .bw_low)

  withr::with_options(list(future.globals.maxSize = .bw_low), {
    r <- tryCatch(.bw_fit("parametric", FALSE, parallel = TRUE),
                  error = function(e) list(stopped = conditionMessage(e)))
    expect_null(r$stopped)
    expect_identical(r$warned, character(0))
    expect_true(is.finite(r$fit$est.avg[1, "S.E."]))
    expect_identical(getOption("future.globals.maxSize"), .bw_low)
  })
})

test_that("the option for the limit stays unset if the user has not set it", {
  skip_on_cran()
  for (kind in c("jackknife", "parametric")) expect_null(.bw_parallel(kind)$after, info = kind)
})

test_that("workers do not attach fixest, which would write a settings file in a new project", {
  skip_on_cran()
  for (kind in c("parametric", "bootstrap")) {
    r <- .bw_parallel(kind)
    expect_identical(r$settings, character(0), info = kind)
    expect_true("package:fect" %in% r$attached, info = kind)
    expect_false("package:fixest" %in% r$attached, info = kind)
    expect_identical(r$warned, character(0), info = kind)
  }
})

## One bootstrap replicate worked out here: the drawn `units` (a unit drawn twice
## counts twice), two-way fixed effects by regression on their untreated cells,
## and the mean effect at each event time in `at`. Event times with a cell that
## rests on one untreated unit have no value.
.bw_replicate <- function(d, units, at, lost) {
  z <- do.call(rbind, lapply(seq_along(units), function(k) {
    transform(d[d$id == units[k], ], copy = k)
  }))
  X <- cbind(outer(z$time, 1:16, "=="), outer(z$copy, seq_along(units)[-1], "==")) + 0
  use <- z$D == 0 & !is.na(z$Y)
  b <- lm.fit(X[use, ], z$Y[use])$coefficients
  b[is.na(b)] <- 0
  effect <- z$Y - drop(X %*% b)
  unname(vapply(at, function(e) {
    if (e %in% lost) NA_real_ else mean(effect[z$id <= 12 & z$event == e])
  }, 0))
}

test_that("in parallel, effects that rest on one untreated unit stay marked and replicates are right", {
  skip_on_cran()
  d <- .bw_panel(TRUE)
  d$event <- d$time - 10 - d$id %% 3
  ## periods 15 and 16: the treated units and unit 13, the only untreated one
  rests <- d$time >= 15 & d$id <= 13
  ## an average that includes such an effect has no standard error
  lost <- sort(unique(d$event[rests & d$D == 1]))

  for (kind in names(.bw_kinds)) {
    one <- .bw_fit(kind, TRUE)
    two <- .bw_parallel(kind)
    ## no message about a failed backend: the workers did the work
    if (kind != "bootstrap") expect_identical(two$warned, character(0), info = kind)

    ## the same marks and estimates as without workers
    for (f in list(one$fit, two$fit)) {
      expect_identical(unname(f$lone.cells), matrix(rests, 16), info = kind)
      expect_true(all(is.finite(f$est.att[, "ATT"])), info = kind)
      expect_equal(f$time[is.na(f$est.att[, "S.E."])], lost, info = kind)
      expect_true(is.na(f$est.avg[1, "S.E."]), info = kind)
    }
    expect_equal(two$fit$est.att[, "ATT"], one$fit$est.att[, "ATT"], tolerance = 1e-10, info = kind)

    ## the jackknife draws nothing, so both ways give the same standard errors
    if (kind == "jackknife") {
      expect_equal(two$fit$att.boot, one$fit$att.boot, tolerance = 1e-10)
      expect_equal(two$fit$est.att, one$fit$est.att, tolerance = 1e-10)
    }
    ## the bootstrap uses other random numbers with workers than without, so
    ## each way is compared with the regression for the units it drew
    if (kind == "bootstrap") {
      for (f in list(one$fit, two$fit)) {
        want <- vapply(f$colnames.boot, function(u) {
          .bw_replicate(d, as.numeric(u), f$time, lost)
        }, numeric(length(f$time)))
        expect_equal(unname(f$att.boot), unname(want), tolerance = 1e-6)
      }
    }
  }
})
