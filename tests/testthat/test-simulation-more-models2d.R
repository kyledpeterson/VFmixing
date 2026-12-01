# A small, quick version of the study
small_run = function(seed, progress = FALSE, B = 3, t_end = 4, ...){
  runSimulationStudy_MoreModels2D(seed = seed, error_snr = c(med = 1e4), n_regions = c(low = 1), t_end = t_end,
                                  traj_nsplits = 20, B = B, progress = progress, ...)
}

test_that("the vector fields are rotation, expansion and a current rotating in time", {
  run = small_run(1, keep_fits = FALSE, variants = "2x BIC")

  tau = run$Tau
  expect_true(tau >= 0.1 && tau <= 10)
  expect_equal(run$Results$tau, tau)

  x = 3; y = -4; t = 2.5
  F = run$VectorFields(t, c(x, y))
  expect_equal(dim(F), c(2, 3))
  expect_equal(F[, 1], c(y, -x)/5)
  expect_equal(F[, 2], c(x, y)/5)
  expect_equal(F[, 3], c(cos(t/tau), -sin(t/tau)))
  # the current is uniform in space and turns clockwise in time
  expect_equal(run$VectorFields(t, c(-50, 7))[, 3], F[, 3])
  expect_equal(run$VectorFields(t + pi*tau/2, c(x, y))[, 3], c(F[2, 3], -F[1, 3]))
  # the returned function does not carry the study's data with it
  expect_lt(length(serialize(run$VectorFields, NULL)), 10000)
})

test_that("the true path is RungeKutta()'s at large tau and accurate at small tau", {
  big = small_run(1, keep_fits = FALSE, variants = "2x BIC", tau_range = c(5, 5))
  d = big$Data[[1]]
  ref = RungeKutta(0, unlist(d$TrueData[1, -1]), big$VectorFields, d$TrueTraj$Traj, d$TrueTraj$TimeSplits, 4, 0.01)
  expect_identical(d$TrueData, ref)

  # a current turning a sizable angle per data step (0.01 time units): internal steps of tau/20
  fast = small_run(1, keep_fits = FALSE, variants = "2x BIC", tau_range = c(0.01, 0.01), t_end = 0.5)
  d = fast$Data[[1]]
  fine = RungeKutta(0, unlist(d$TrueData[1, -1]), fast$VectorFields, d$TrueTraj$Traj, d$TrueTraj$TimeSplits, 0.5, 0.01/80)
  at = match(round(d$TrueData$t, 8), round(fine$t, 8))
  expect_lt(max(abs(as.matrix(fine[at, -1]) - as.matrix(d$TrueData[, -1]))), 1e-7)
})

test_that("the within-region diagnostics track how far the current turns", {
  r = do.call(rbind, lapply(c(0.2, 20), function(tau){
    small_run(2, keep_fits = FALSE, variants = "2x BIC", tau_range = c(tau, tau))$Results
  }))
  expect_true(all(c("radians_per_region", "radians_per_fitted_region", "region_identifiability",
                    "fitted_identifiability") %in% names(r)))
  # one true region of 4 time units
  expect_equal(r$radians_per_region, 4/c(0.2, 20))
  expect_equal(r$radians_per_fitted_region, 4/r$traj_regions/r$tau)
  expect_true(all(r$region_identifiability <= 0 & r$fitted_identifiability <= 0))
  # a current that barely turns within a region leaves the trajectories nearly unidentifiable
  expect_gt(r$region_identifiability[1], r$region_identifiability[2] + 1)
})

test_that("the defaults cross tau on [0.1, 10] with low and medium complexity", {
  defaults = formals(runSimulationStudy_MoreModels2D)
  expect_equal(eval(defaults$tau_range), c(0.1, 10))
  expect_equal(eval(defaults$n_regions), c(low = 2, med = 10))
})

test_that("tau is drawn log-uniformly on tau_range", {
  taus = vapply(1:10, function(s){
    set.seed(s)
    exp(stats::runif(1, log(0.1), log(10)))
  }, numeric(1))
  run = small_run(7, keep_fits = FALSE, variants = "2x BIC")
  expect_equal(run$Tau, taus[7])

  fixed = small_run(1, keep_fits = FALSE, variants = "2x BIC", tau_range = c(2, 2))
  expect_equal(fixed$Tau, 2)
})

test_that("one replicate records every metric", {
  run = small_run(1)

  expect_named(run, c("Seed", "Settings", "Tau", "VectorFields", "Results", "Data", "Fits"))
  r = run$Results
  expect_equal(nrow(r), 1)
  expect_true(is.na(r$error))
  expect_true(all(c("tau", "start_radius", "path_length", "path_rmse", "traj_avg_sq_dist", "path_coverage_X2",
                    "traj_coverage_Trajectory3", "traj_width_Trajectory3", "variant", "time_total", "selection_share",
                    "traj_coverage_within_Trajectory3") %in% names(r)))
  expect_equal(r$start_radius, sqrt(sum(unlist(run$Data[[1]]$TrueData[1, -1])^2)))
  expect_true(r$path_length > 0 && r$path_rmse > 0 && r$traj_avg_sq_dist >= 0)
  expect_true(r$path_coverage_X1 > 0.8 && r$traj_width_Trajectory1 > 0)
  # one row of cubic coefficients per field
  expect_equal(nrow(run$Data[[1]]$TrueTraj$Traj[[1]]), 3)
  expect_named(run$Fits[[1]][[1]], c("EstPath", "EstTraj", "Variance"))
  expect_identical(run$Settings$tau_range, c(0.1, 10))
})

test_that("a seed reproduces the replicate", {
  a = small_run(5, keep_fits = FALSE, variants = "2x BIC")
  b = small_run(5, keep_fits = FALSE, variants = "2x BIC")
  c = small_run(6, keep_fits = FALSE, variants = "2x BIC")

  expect_identical(a$Data, b$Data)
  expect_identical(a$Tau, b$Tau)
  drop_time = function(d) d[, !grepl("^time_", names(d))]
  expect_equal(drop_time(a$Results), drop_time(b$Results))
  expect_false(identical(a$Tau, c$Tau))
  expect_null(a$Fits)
})

test_that("the study checks its arguments", {
  expect_error(runSimulationStudy_MoreModels2D(1, error_snr = c(1e4)), "named")
  expect_error(runSimulationStudy_MoreModels2D(1, tau_range = c(0, 1)), "tau_range")
  expect_error(runSimulationStudy_MoreModels2D(1, tau_range = c(5, 1)), "tau_range")
  expect_error(runSimulationStudy_MoreModels2D(1, patience = 0), "patience")
})

test_that("progress is printed as the replicate runs", {
  msgs = testthat::capture_messages(small_run(1, keep_fits = FALSE, variants = "2x BIC", progress = TRUE))
  expect_true(any(grepl("^[[]seed 1 [0-9:]{8}[]] simulating data set 1/1: ", msgs)))
  expect_true(any(grepl("fit 1/1: ", msgs)))
  expect_true(any(grepl("done in [0-9.]+ min", msgs)))
})
