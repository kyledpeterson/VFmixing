skip_if_not_installed("akima")

# A small, quick version of the study
small_run = function(seed, progress = FALSE, continuity = c("discontinuous", "continuous", "differentiable"), B = 3,
                     simulate_with = "interpolated", grid_spacing = 1, ...){
  runSimulationStudy_Continuity2D(seed = seed, error_snr = c(med = 1e4), n_regions = c(low = 2), t_end = 4,
                                  traj_nsplits = 20, continuity = continuity, B = B, progress = progress,
                                  simulate_with = simulate_with, grid_spacing = grid_spacing, ...)
}

test_that("the study draws two grids and builds a field for each continuity", {
  run = small_run(1, continuity = "discontinuous", keep_fits = FALSE)

  expect_named(run$Grids, "1")
  expect_length(run$Grids[["1"]], 2)
  g = run$Grids[["1"]][[1]]
  expect_named(g, c("x", "y", "u", "v"))
  expect_equal(nrow(g), 21^2)
  expect_equal(max(sqrt(g$u^2 + g$v^2)), 1)

  run = small_run(1, keep_fits = FALSE)
  fields = run$VectorFields[["1"]]
  expect_named(fields, c("discontinuous", "continuous", "differentiable"))

  g1 = run$Grids[["1"]][[1]]
  g2 = run$Grids[["1"]][[2]]
  at = function(g, x, y){i = which(g$x == x & g$y == y); c(g$u[i], g$v[i])}

  # every version matches the grid at a grid point
  for(f in fields){
    expect_equal(f(0, c(3, -2)), matrix(c(at(g1, 3, -2), at(g2, 3, -2)), 2), tolerance = 1e-8)
  }

  # nearest grid point is piecewise constant
  expect_equal(fields$discontinuous(0, c(3.4, -1.7)), fields$discontinuous(0, c(3, -2)))

  # bilinear at the centre of a cell is the mean of its corners
  corners = (at(g1, 3, -2) + at(g1, 4, -2) + at(g1, 3, -1) + at(g1, 4, -1))/4
  expect_equal(fields$continuous(0, c(3.5, -1.5))[, 1], corners)

  # the returned functions carry only their grid
  for(f in fields){
    expect_lt(length(serialize(f, NULL)), 30000)
  }
})

test_that("one replicate runs every continuity and records every metric", {
  run = small_run(1)

  expect_named(run, c("Seed", "Settings", "Grids", "VectorFields", "AnalyticFields", "Results", "Data", "Fits"))
  r = run$Results
  expect_equal(nrow(r), 3)
  expect_equal(r$continuity, c("discontinuous", "continuous", "differentiable"))
  expect_true(all(is.na(r$error)))
  expect_equal(r$grid_spacing, rep(1, 3))
  expect_true(all(c("path_attempts", "path_rmse", "traj_avg_sq_dist", "path_coverage_X1", "traj_coverage_Trajectory2",
                    "path_width_X2", "traj_width_Trajectory1", "variant", "time_total", "selection_share", "traj_coverage_within_Trajectory1",
                    "traj_coverage_pseudo_Trajectory1", "traj_coverage_pseudo_Trajectory2", "traj_avg_sq_dist_pseudo",
                    "pseudo_avg_sq_dist") %in% names(r)))
  expect_true(all(r$path_attempts >= 1 & r$path_rmse > 0))
  expect_true(all(is.finite(r$traj_coverage_pseudo_Trajectory1) & r$pseudo_avg_sq_dist >= 0))

  # every true path stays on the grid
  for(d in run$Data){
    expect_true(all(abs(as.matrix(d$TrueData[, -1])) <= 10))
  }
})

test_that("a seed reproduces the replicate", {
  a = small_run(5, continuity = "continuous", keep_fits = FALSE)
  b = small_run(5, continuity = "continuous", keep_fits = FALSE)
  c = small_run(6, continuity = "continuous", keep_fits = FALSE)

  expect_identical(a$Data, b$Data)
  expect_identical(a$Grids, b$Grids)
  drop_time = function(d) d[, !grepl("^time_", names(d))]
  expect_equal(drop_time(a$Results), drop_time(b$Results))
  expect_false(identical(a$Grids, c$Grids))
  expect_null(a$Fits)
})

test_that("the study checks its arguments", {
  expect_error(runSimulationStudy_Continuity2D(1, error_snr = c(1e4)), "named")
  expect_error(runSimulationStudy_Continuity2D(1, continuity = "smooth"), "continuity")
  expect_error(runSimulationStudy_Continuity2D(1, start_range = c(-20, 20)), "start_range")
  expect_error(runSimulationStudy_Continuity2D(1, patience = 0), "patience")
  expect_error(runSimulationStudy_Continuity2D(1, grid_spacing = 0.3), "grid_spacing")
  expect_error(runSimulationStudy_Continuity2D(1, grid_spacing = c(1, 1)), "grid_spacing")
  expect_error(runSimulationStudy_Continuity2D(1, grid_spacing = -1), "grid_spacing")
})

test_that("progress is printed as the replicate runs", {
  msgs = testthat::capture_messages(small_run(1, continuity = "continuous", keep_fits = FALSE, progress = TRUE))
  expect_true(any(grepl("^[[]seed 1 [0-9:]{8}[]] simulating data set 1/1: ", msgs)))
  expect_true(any(grepl("fit 1/1: ", msgs)))
  expect_true(any(grepl("done in [0-9.]+ min", msgs)))

  expect_length(testthat::capture_messages(small_run(1, continuity = "continuous", keep_fits = FALSE)), 0)
})

test_that("the analytic fields are the smooth fields the grids were sampled from", {
  run = small_run(1, continuity = "continuous", keep_fits = FALSE, variants = "2x BIC")
  g1 = run$Grids[["1"]][[1]]
  g2 = run$Grids[["1"]][[2]]
  at = function(g, x, y){i = which(g$x == x & g$y == y); c(g$u[i], g$v[i])}
  f = run$AnalyticFields

  # equal to the grid at grid points
  for(p in list(c(3, -2), c(-10, 10), c(0, 0))){
    expect_equal(f(0, p), matrix(c(at(g1, p[1], p[2]), at(g2, p[1], p[2])), 2), tolerance = 1e-12)
  }
  # smooth between them: a centred difference is close to a one-sided one, unlike bilinear across a grid line
  h = 1e-4
  d = function(fun, x){(fun(0, c(x + h, -1.5)) - fun(0, c(x - h, -1.5)))/(2*h)}
  expect_equal(d(f, 3) , (f(0, c(3 + h, -1.5)) - f(0, c(3, -1.5)))/h, tolerance = 1e-3)
  # constant in time and small to save
  expect_identical(f(0, c(1.3, 2.7)), f(5, c(1.3, 2.7)))
  expect_lt(length(serialize(f, NULL)), 30000)
})

test_that("analytic data are simulated with the smooth fields and fit with the interpolated ones", {
  both = small_run(2, continuity = c("continuous", "differentiable"), keep_fits = FALSE, variants = "2x BIC",
                   simulate_with = c("interpolated", "analytic"))
  r = both$Results
  expect_equal(r$continuity, rep(c("continuous", "differentiable"), 2))
  expect_equal(r$simulate_with, rep(c("interpolated", "analytic"), each = 2))
  expect_true(all(is.na(r$error)))
  expect_equal(both$Settings$simulate_with, c("interpolated", "analytic"))

  d = both$Data[["error_med.complexity_low.continuity_continuous.simulated_analytic.spacing_1"]]
  ref = RungeKutta(0, unlist(d$TrueData[1, -1]), both$AnalyticFields, d$TrueTraj$Traj, d$TrueTraj$TimeSplits, 4, 0.01)
  expect_identical(d$TrueData, ref)

  # adding the analytic settings leaves the interpolated data (and so earlier results) unchanged
  alone = small_run(2, continuity = c("continuous", "differentiable"), keep_fits = FALSE, variants = "2x BIC")
  expect_identical(unname(alone$Data), unname(both$Data[1:2]))
  expect_identical(alone$Grids, both$Grids)
})

test_that("the defaults: low error, medium complexity, both data sources and four spacings", {
  defaults = formals(runSimulationStudy_Continuity2D)
  expect_equal(eval(defaults$simulate_with), c("interpolated", "analytic"))
  expect_equal(eval(defaults$grid_spacing), c(1, 0.5, 0.25, 0.1))
  expect_equal(eval(defaults$error_snr), c(low = 1e8))
  expect_equal(eval(defaults$n_regions), c(med = 10))
  expect_equal(eval(defaults$variants), "2x BIC + bootstrap")
})

test_that("every spacing samples the same smooth fields on its own grid", {
  run = small_run(3, continuity = c("discontinuous", "continuous", "differentiable"), keep_fits = FALSE,
                  variants = "2x BIC", simulate_with = c("interpolated", "analytic"), grid_spacing = c(1, 0.25))
  expect_named(run$Grids, c("1", "0.25"))
  expect_named(run$VectorFields, c("1", "0.25"))
  expect_equal(nrow(run$Grids[["0.25"]][[1]]), 81^2)
  expect_equal(run$Settings$grid_spacing, c(1, 0.25))

  # the fine grid holds the smooth fields at its points, on the scale of the spacing-1 grid
  f = run$AnalyticFields
  fine_1 = run$Grids[["0.25"]][[1]]
  fine_2 = run$Grids[["0.25"]][[2]]
  for(k in c(1, 1234, 4000, 6561)){
    expect_equal(f(0, c(fine_1$x[k], fine_1$y[k])), matrix(c(fine_1$u[k], fine_1$v[k], fine_2$u[k], fine_2$v[k]), 2), tolerance = 1e-12)
  }
  coarse = run$Grids[["1"]][[1]]
  both = merge(coarse, fine_1, by = c("x", "y"))
  expect_equal(both$u.x, both$u.y)
  expect_equal(max(sqrt(coarse$u^2 + coarse$v^2)), 1)

  # the finer grid's interpolations are closer to the smooth fields
  pts = cbind(c(0.37, -4.21, 6.6, 2.05, -7.3), c(1.13, 3.52, -5.9, -0.48, 7.7))
  err = function(field){sum(apply(pts, 1, function(p){sum((field(0, p) - f(0, p))^2)}))}
  for(type in c("continuous", "differentiable")){
    expect_lt(err(run$VectorFields[["0.25"]][[type]]), err(run$VectorFields[["1"]][[type]]))
  }

  # the windowed interpolations equal akima's on the whole grid, including near the edges
  g = sort(unique(fine_1$x))
  U = matrix(fine_1$u, length(g), length(g))
  for(p in list(c(0.37, 1.13), c(-9.9, 9.95), c(10, -10), c(9.6, 2.25))){
    expect_equal(run$VectorFields[["0.25"]]$differentiable(0, p)[1, 1], akima::bicubic(g, g, U, p[1], p[2])$z)
    expect_equal(run$VectorFields[["0.25"]]$continuous(0, p)[1, 1], akima::bilinear(g, g, U, p[1], p[2])$z)
  }

  # every setting is crossed with the spacing, and the spacing varies slowest
  r = run$Results
  expect_equal(nrow(r), 12)
  expect_equal(r$grid_spacing, rep(c(1, 0.25), each = 6))
  expect_true(all(is.na(r$error)))

  # adding a spacing leaves the first spacing's data unchanged
  alone = small_run(3, continuity = c("discontinuous", "continuous", "differentiable"), keep_fits = FALSE,
                    variants = "2x BIC", simulate_with = c("interpolated", "analytic"))
  expect_identical(unname(alone$Data), unname(run$Data[1:6]))
})

test_that("the pseudo-true trajectories are the noise-free fit on the fit's nodes, and the intervals cover them", {
  run = runSimulationStudy_Continuity2D(seed = 3, error_snr = c(low = 1e8), n_regions = c(low = 2), t_end = 5,
                                        traj_nsplits = 30, B = 3, continuity = "continuous",
                                        simulate_with = c("interpolated", "analytic"), grid_spacing = 1,
                                        progress = FALSE)
  r = run$Results
  interp = r[r$simulate_with == "interpolated", ]
  analytic = r[r$simulate_with == "analytic", ]

  # the pseudo-true trajectories are the fixed-node fit of the exact positions
  name = "error_low.complexity_low.continuity_continuous.simulated_analytic.spacing_1"
  fit = run$Fits[[name]][["2x BIC + bootstrap"]]
  d = run$Data[[name]]
  path = runEstPathStep_FullRegression(d$TrueData, fit$EstPath$TimeSplits, V_Smooth = FALSE)
  pseudo = oneShotFixedNodes(path, fit$EstTraj$TimeSplits, run$VectorFields[["1"]]$continuous, V_Smooth = FALSE, with_cov = FALSE)
  expect_equal(unname(unlist(analytic[, c("traj_coverage_pseudo_Trajectory1", "traj_coverage_pseudo_Trajectory2")])),
               unname(coverageRateTraj(fit$EstTraj, pseudo$Traj, pseudo$TimeSplits)))

  # with the fields that generated the data, the pseudo-true trajectories are the true ones
  expect_lt(interp$pseudo_avg_sq_dist, 1e-4)
  # with the smooth fields, the low-error intervals miss the generating trajectories
  # but cover the pseudo-true ones, which carry the approximation bias
  expect_gt(analytic$traj_coverage_pseudo_Trajectory1, analytic$traj_coverage_Trajectory1 + 0.5)
  expect_gt(analytic$pseudo_avg_sq_dist, 10*analytic$traj_avg_sq_dist_pseudo)
})
