#' Continuity 2-D Simulation Study
#'
#' @description
#' One replicate of the simulation study on how the smoothness of the vector
#' fields affects estimation. Each replicate draws two random ocean-like
#' fields over \eqn{[-10, 10]^2}, each made of two eddies and a meandering
#' Gulf Stream-like current, samples them on grids of each spacing in
#' `grid_spacing`, and turns the grid values into vector fields three ways:
#' * `discontinuous`: the value at the nearest grid point (piecewise constant).
#' * `continuous`: bilinear interpolation ([akima::bilinear()]).
#' * `differentiable`: bicubic interpolation ([akima::bicubic()]).
#'
#' Then, for every combination of positional error level, true trajectory
#' complexity, continuity, source of the data (`simulate_with`) and grid
#' spacing, it simulates a data set and fits FullFours paths followed by
#' OneShot trajectories with that continuity's fields, recording accuracy,
#' coverage, interval width and run time.
#'
#' Coverage is recorded against two targets: the trajectories that generated
#' the data, and the fit's pseudo-true trajectories, what its nodes give from
#' the exact, noise-free positions with the fitting fields. When the data come
#' from the smooth fields (`"analytic"`), the gridded fields only approximate
#' them, and the estimate converges to the pseudo-true trajectories rather
#' than the generating ones. Coverage of the pseudo-true trajectories then
#' shows whether the intervals are calibrated for what the method estimates,
#' and the distance between the two targets is the approximation bias of the
#' grid, which shrinks as the spacing does (see Metrics).
#'
#' Run it with seeds 1, 2, ..., N to reproduce the full study. It needs the
#' akima package.
#'
#' This study is self-contained: everything it needs is defined inside this
#' function, apart from the package's estimation and evaluation functions and
#' akima's interpolation.
#'
#' @details
#' **Grids.** Each field is \eqn{10 e_1 + 10 e_2 + 3 g}, where \eqn{e_1, e_2}
#' are eddies (pure rotations about uniformly placed centres, with random
#' direction, decaying with distance, fastest about 1.4 units from the centre)
#' and \eqn{g} is a current that follows a randomly rotated sine curve with
#' random amplitude, frequency, phase and width. It is scaled so the longest of
#' its vectors on the spacing-1 grid has length 1, whatever the spacings used.
#' The two fields are drawn once for the whole replicate, and these smooth
#' (analytic) fields are the same at every spacing. Each spacing samples them
#' on a grid over \eqn{[-10, 10]^2}, so a finer grid is a closer
#' approximation of the same fields: the interpolations' relative error against
#' the smooth fields is about 13% (bilinear) and 11% (bicubic) at spacing 1,
#' 5% and 4% at 0.5, 2% and 1% at 0.25, and 0.4% and 0.05% at 0.1. (On a 1/4
#' degree satellite product, trilinear and tricubic interpolation differ by about 5%, between
#' what they differ by here at spacings 1 and 0.5.)
#'
#' **Data.** For each setting, true trajectories with the complexity's number
#' of equally spaced regions on \eqn{[0, t_{end}]} are drawn with
#' [generateFullTrajectory()] (`sigma`, `k`). The true path is the
#' [RungeKutta()] solution through the trajectory-weighted fields given by
#' `simulate_with`:
#' * `"interpolated"`: the fields of the setting's continuity, the same fields
#'   the method is fit with (a correctly specified model).
#' * `"analytic"`: the smooth fields the grids were sampled from, as real
#'   drifters move through smooth currents while the method only sees their
#'   gridded interpolation (a misspecified model, with no kinks in the truth).
#'
#' The path starts from a position drawn uniformly on
#' `start_range` in each dimension, with time step `t_step`. The fields are
#' only defined on the grid, so if the path leaves \eqn{[-10, 10]^2}, the
#' trajectories and start are drawn again (up to `max_attempts` times); the
#' number of draws is recorded. The observed data add independent normal noise
#' to each position, with each dimension's variance its variance along the
#' true path divided by the error level's signal-to-noise ratio (`error_snr`). All data sets
#' are simulated (in a fixed order) before any fitting.
#'
#' **Variants.** Every variant fits a FullFours path and OneShot trajectories
#' with BIC selection, C1 smoothness and `patience`, and splits
#' each selected trajectory region into `traj_refine` regions (by default 1, so
#' none are split). Each entry of `variants`
#' is one of:
#' * `"BIC"`: the regions BIC selects, for both the path and the trajectories.
#' * `"2x BIC path only"`: twice BIC's path regions, BIC's trajectory regions.
#' * `"2x BIC"`: twice BIC's regions for both (the default undersmoothing).
#' * `"2x BIC + bootstrap"`: `"2x BIC"`, with the node-selection variance from
#'   `B` bootstrap replicates added to OneShot's variance at each time, through the law of
#'   total variance ([getEstimatedTrajectories_Full()]).
#'
#' Each setting is fitted with its own continuity's fields on its own grid,
#' whichever fields simulated its data.
#'
#' **Metrics.** For each setting and variant:
#' * `error_sd`: the noise standard deviation the data set got, averaged over
#'   the dimensions.
#' * `path_attempts`: the number of draws needed for a path inside the grid.
#' * `path_rmse`: root mean squared distance between the estimated and true
#'   positions at the data times.
#' * `traj_avg_sq_dist`: [cubicAvgSquareDist()] between the estimated and true
#'   trajectories.
#' * `path_coverage_*`: [coverageRatePath()] of the data by the prediction
#'   intervals, per dimension.
#' * `traj_coverage_*`: [coverageRateTraj()] of the true trajectories by the
#'   confidence intervals, per trajectory.
#' * `path_width_*`: [avgCIWidthPath()] with prediction intervals, per dimension.
#' * `traj_width_*`: [avgCIWidthTraj()], per trajectory.
#' * `traj_coverage_within_*`, `traj_width_within_*`: for `"2x BIC + bootstrap"`,
#'   the same with OneShot's covariance alone (without the selection part).
#' * `selection_share`: for `"2x BIC + bootstrap"`, the average share of the
#'   trajectory variance that comes from the node selection.
#' * `traj_coverage_pseudo_*`: the coverage of the pseudo-true trajectories by
#'   the same intervals. The pseudo-true trajectories are what the fit's nodes
#'   give from the exact, noise-free positions with the fitting fields (the
#'   fixed-node fit the bootstrap uses for its conditional means). They are
#'   what the estimate targets: when the data come from other fields
#'   (`"analytic"`), the intervals can only be expected to cover these, not the
#'   trajectories that generated the data.
#' * `traj_avg_sq_dist_pseudo`: [cubicAvgSquareDist()] between the estimated
#'   and pseudo-true trajectories (the estimation error).
#' * `pseudo_avg_sq_dist`: [cubicAvgSquareDist()] between the pseudo-true and
#'   true trajectories (the approximation bias of the fitting fields and nodes).
#' * `time_total`: elapsed seconds for the fit (including the bootstrap).
#'
#' If a fit fails, its metrics are `NA` and the error message is recorded.
#'
#' @param seed an integer. The random seed for this replicate.
#' @param error_snr a named numeric vector. The positional signal-to-noise ratios, named by level: each
#' dimension's noise variance is that dimension's variance along the true path divided by the ratio. See Details.
#' @param n_regions a named numeric vector. The number of regions in the true trajectories, named by complexity level.
#' @param continuity a character vector, any of `"discontinuous"`, `"continuous"` and `"differentiable"`.
#' @param simulate_with a character vector, any of `"interpolated"` and `"analytic"`: the fields the true paths
#' are simulated with. See Details. The default runs both.
#' @param grid_spacing a numeric vector of distinct positive spacings that each divide 20, the width of the grid.
#' Each spacing samples the same smooth fields on its own grid over \eqn{[-10, 10]^2}. See Details. Spacing 1 gives
#' the original study.
#' @param variants a character vector of variants. See Details.
#' @param B a whole number of at least 2. The number of bootstrap replicates for `"2x BIC + bootstrap"`.
#' @param traj_refine a positive whole number. Each selected trajectory region is split into this many equal regions
#' and refit (see [getEstimatedTrajectories_OneShot()]). The default, 1, keeps the selected regions.
#' @param cores a positive whole number. The cores each bootstrap runs its replicates on (see
#' [getEstimatedTrajectories_Full()]). Results don't depend on it.
#' @param patience NULL or a positive integer. Passed to the path and trajectory searches.
#' @param t_end a positive number. The end time of the simulation (it starts at 0).
#' @param t_step a positive number. The time step of the data and of the Runge-Kutta solution.
#' @param path_nsplits a positive integer, or NULL for a quarter of the number of data points.
#' The maximum number of splits for the path search.
#' @param traj_nsplits a positive integer. The maximum number of splits for the trajectory search.
#' @param CL a number between 0 and 1. The level of the intervals.
#' @param sigma,k positive numbers. Passed to [generateFullTrajectory()].
#' @param start_range a numeric vector of length 2 within \eqn{[-10, 10]}. The range of the uniform start position.
#' @param max_attempts a positive integer. The most draws allowed for a path that stays inside the grid.
#' @param keep_fits a boolean. If TRUE, the fitted paths and trajectories are returned as well.
#' @param quiet a boolean. If TRUE, the progress output of the estimation functions is suppressed.
#' @param progress a boolean. If TRUE, a time-stamped message is printed as each data set is
#' simulated and each fit finishes, and the total time at the end.
#'
#' @returns a list with:
#' * `Seed`: the seed.
#' * `Settings`: every setting used.
#' * `Grids`: for each spacing (named by it, e.g. `Grids[["0.5"]]`), the two random grids, data frames with
#'   columns `x`, `y`, `u` and `v`.
#' * `VectorFields`: for each spacing, the base vector fields function of each continuity, e.g.
#'   `VectorFields[["0.5"]]$continuous` for [visualizeEstTraj()].
#' * `AnalyticFields`: the smooth fields the grids were sampled from, the base vector fields function the
#'   `"analytic"` data are simulated with.
#' * `Results`: a data frame with one row per setting and variant, holding the metrics and the `grid_spacing`.
#' * `Data`: for each setting, the true trajectory (`TrueTraj`), true path (`TrueData`) and observed data (`SimData`).
#' * `Fits`: if `keep_fits`, the estimated path, trajectory and (with the bootstrap) variance pieces for each setting and variant.
#' @export
#'
#' @examples
#' \donttest{
#' if(requireNamespace("akima", quietly = TRUE)){
#'   # One replicate with a single, quick setting
#'   run = runSimulationStudy_Continuity2D(seed = 1, error_snr = c(med = 1e4),
#'                                         n_regions = c(low = 2), continuity = "continuous",
#'                                         simulate_with = "interpolated", grid_spacing = 1,
#'                                         t_end = 5, variants = "2x BIC")
#'   run$Results
#' }
#'
#' # The full study: one replicate per seed
#' # runs = lapply(1:100, function(s){
#' #   runSimulationStudy_Continuity2D(seed = s, keep_fits = FALSE)
#' # })
#' # results = do.call(rbind, lapply(runs, `[[`, "Results"))
#' }
#'
runSimulationStudy_Continuity2D = function(seed,
                                           error_snr = c(low = 1e8),
                                           n_regions = c(med = 10),
                                           continuity = c("discontinuous", "continuous", "differentiable"),
                                           simulate_with = c("interpolated", "analytic"),
                                           grid_spacing = c(1, 0.5, 0.25, 0.1),
                                           variants = "2x BIC + bootstrap", B = 20, traj_refine = 1, cores = 1,
                                           patience = 10, t_end = 20, t_step = 0.01,
                                           path_nsplits = NULL, traj_nsplits = 300, CL = 0.95,
                                           sigma = 0.5, k = 0.5, start_range = c(-5, 5), max_attempts = 100,
                                           keep_fits = TRUE, quiet = TRUE, progress = TRUE){

  n_dim = 2
  n_models = 2

  # ---- Check the arguments --------------------------------------------------

  if(!requireNamespace("akima", quietly = TRUE)){
    stop("This study needs the akima package. Install it with install.packages(\"akima\").", call. = FALSE)
  }

  if(is.null(names(error_snr)) || any(names(error_snr) == "") || any(!is.finite(error_snr)) || any(error_snr <= 0)){
    stop("error_snr must be a named vector of positive signal-to-noise ratios.", call. = FALSE)
  }

  if(is.null(names(n_regions)) || any(names(n_regions) == "") || any(n_regions < 1) || any(n_regions != round(n_regions))){
    stop("n_regions must be a named vector of positive whole numbers.", call. = FALSE)
  }

  if(length(continuity) < 1 || !all(continuity %in% c("discontinuous", "continuous", "differentiable")) || anyDuplicated(continuity)){
    stop("continuity must be distinct values from \"discontinuous\", \"continuous\" and \"differentiable\".", call. = FALSE)
  }

  if(length(simulate_with) < 1 || !all(simulate_with %in% c("interpolated", "analytic")) || anyDuplicated(simulate_with)){
    stop("simulate_with must be distinct values from \"interpolated\" and \"analytic\".", call. = FALSE)
  }

  if(length(grid_spacing) < 1 || !is.numeric(grid_spacing) || any(!is.finite(grid_spacing)) || any(grid_spacing <= 0) ||
     anyDuplicated(grid_spacing) || any(abs(20/grid_spacing - round(20/grid_spacing)) > 1e-8)){
    stop("grid_spacing must be distinct positive spacings that each divide 20, the width of the grid.", call. = FALSE)
  }

  if(length(start_range) != 2 || start_range[1] > start_range[2] || start_range[1] < -10 || start_range[2] > 10){
    stop("start_range must be an increasing pair within [-10, 10], the grid.", call. = FALSE)
  }

  if(!is.null(patience) && (length(patience) != 1 || !is.numeric(patience) || patience < 1 || patience != round(patience))){
    stop("patience must be NULL or a positive whole number.", call. = FALSE)
  }

  if(length(variants) < 1 || anyDuplicated(variants) || !all(variants %in% c("BIC", "2x BIC path only", "2x BIC", "2x BIC + bootstrap"))){
    stop("variants must be distinct values from \"BIC\", \"2x BIC path only\", \"2x BIC\" and \"2x BIC + bootstrap\".", call. = FALSE)
  }

  if(length(traj_refine) != 1 || !is.numeric(traj_refine) || traj_refine < 1 || traj_refine != round(traj_refine)){
    stop("traj_refine must be a positive whole number.", call. = FALSE)
  }

  if(length(cores) != 1 || !is.numeric(cores) || cores < 1 || cores != round(cores)){
    stop("cores must be a positive whole number.", call. = FALSE)
  }

  if("2x BIC + bootstrap" %in% variants && (length(B) != 1 || !is.numeric(B) || B < 2 || B != round(B))){
    stop("B must be a whole number of at least 2.", call. = FALSE)
  }

  # ---- The random grid: two eddies and a Gulf Stream-like current -----------

  # The smooth field the grid is sampled from, at one point and before
  # scaling: two eddies and a current. p holds the random draws of
  # drawField(). Only base R is used, so it can live in the base
  # environment and carry nothing else with it.
  analyticValue = function(pt, p){

    eddyInfluence = function(loc, dir){
      to_eddy = pt - loc
      dist_sq = sum(to_eddy^2) + 1e-6
      dir * c(-to_eddy[2], to_eddy[1])/(dist_sq*0.5 + 1)
    }

    cos_a = cos(p$stream_angle)
    sin_a = sin(p$stream_angle)

    # Rotate the point into the stream's frame
    rotated_px = pt[1]*cos_a + pt[2]*sin_a
    rotated_py = -pt[1]*sin_a + pt[2]*cos_a

    # Strength falls off with distance from the stream's centre line
    stream_center_y = p$stream_amplitude*sin(p$stream_frequency*rotated_px + p$stream_phase)
    stream_strength = exp(-(rotated_py - stream_center_y)^2/(2*p$stream_width^2))

    # Flow along the tangent of the sine curve, rotated back
    slope = p$stream_amplitude*p$stream_frequency*cos(p$stream_frequency*rotated_px + p$stream_phase)
    tangent_rotated = c(1, slope)/sqrt(1 + slope^2)
    tangent = c(tangent_rotated[1]*cos_a - tangent_rotated[2]*sin_a,
                tangent_rotated[1]*sin_a + tangent_rotated[2]*cos_a)

    10*eddyInfluence(p$eddy1_loc, p$eddy1_dir) +
      10*eddyInfluence(p$eddy2_loc, p$eddy2_dir) +
      3*tangent*stream_strength

  }
  analyticValue = utils::removeSource(analyticValue)
  environment(analyticValue) = baseenv()

  # The grid points of a spacing on [-10, 10] (exact multiples of the spacing)
  gridCoords = function(spacing){
    seq(-10, 10, length.out = round(20/spacing) + 1)
  }

  # The field at every point of a grid with these coordinates, before scaling
  sampleField = function(p, coords){
    grid_df = expand.grid(x = coords, y = coords)
    u = numeric(nrow(grid_df))
    v = numeric(nrow(grid_df))
    for(i in seq_len(nrow(grid_df))){
      final_vec = analyticValue(c(grid_df$x[i], grid_df$y[i]), p)
      u[i] = final_vec[1]
      v[i] = final_vec[2]
    }
    grid_df$u = u
    grid_df$v = v
    grid_df
  }

  # Draws one field's random pieces and its scale: the longest of its vectors
  # on the spacing-1 grid has length 1, so every spacing samples the same field.
  drawField = function(){

    p = list()

    # Random locations and directions for the eddies
    p$eddy1_loc = c(stats::runif(1, -8, 8), stats::runif(1, -8, 8))
    p$eddy2_loc = c(stats::runif(1, -8, 8), stats::runif(1, -8, 8))
    p$eddy1_dir = sample(c(-1, 1), 1)
    p$eddy2_dir = sample(c(-1, 1), 1)

    # The current: a sine wave with random height, bends, shift and width,
    # rotated by a random angle
    p$stream_amplitude = stats::runif(1, 1, 5)
    p$stream_frequency = stats::runif(1, 0.5, 3)
    p$stream_phase = stats::runif(1, 0, 2*pi)
    p$stream_width = stats::runif(1, 1, 5)
    p$stream_angle = stats::runif(1, 0, 2*pi)

    unit_grid = sampleField(p, gridCoords(1))
    p$max_mag = max(sqrt(unit_grid$u^2 + unit_grid$v^2))

    p

  }

  # The scaled field on the grid of one spacing
  createGrid = function(p, spacing){
    grid_df = sampleField(p, gridCoords(spacing))
    grid_df$u = grid_df$u/p$max_mag
    grid_df$v = grid_df$v/p$max_mag
    grid_df
  }

  # The smooth fields the two grids were sampled from, with the grids' scale,
  # so they equal the grid values at the grid points
  analyticFactory = function(p_1, p_2, value){
    p_1 = p_1
    p_2 = p_2
    value = value
    utils::removeSource(function(t, curPos){
      matrix(c(value(curPos, p_1)/p_1$max_mag, value(curPos, p_2)/p_2$max_mag), nrow = 2, byrow = FALSE)
    })
  }
  analyticFactory = utils::removeSource(analyticFactory)
  environment(analyticFactory) = baseenv()

  # ---- The vector fields of each continuity ----------------------------------

  # Builds the field function from the grid values. Its environment is set to
  # the base environment below, so the returned function holds only the grid,
  # and saving it doesn't also save the rest of the study.
  fieldFactory = function(type, coords, grid_x, grid_y, u_1, v_1, u_2, v_2){

    # Replace each argument (a promise, which remembers the calling code) with
    # its plain value, so the frame holds only the grid
    type = type
    coords = coords
    grid_x = grid_x
    grid_y = grid_y
    u_1 = u_1
    v_1 = v_1
    u_2 = u_2
    v_2 = v_2

    # No source references in the returned function, so it stays small once
    # byte-compiled. It is not bound to a name here, so the call frame (its
    # environment) holds only the grid.
    #
    # The interpolations are handed only the cells within 3 of the point's
    # cell. Akima's bicubic estimates each grid point's derivatives from its
    # neighbours 2 away, so this gives the same values as the whole grid, and
    # keeps each call fast on fine grids.
    utils::removeSource(switch(type,

      discontinuous = function(t, curPos){
        nearest_idx = which.min((curPos[1] - grid_x)^2 + (curPos[2] - grid_y)^2)
        matrix(c(u_1[nearest_idx], v_1[nearest_idx], u_2[nearest_idx], v_2[nearest_idx]), nrow = 2, byrow = FALSE)
      },

      continuous = function(t, curPos){
        n = length(coords)
        i = findInterval(curPos[1], coords, all.inside = TRUE)
        j = findInterval(curPos[2], coords, all.inside = TRUE)
        ii = max(1, i - 3):min(n, i + 4)
        jj = max(1, j - 3):min(n, j + 4)
        interp = function(z){akima::bilinear(coords[ii], coords[jj], z[ii, jj], curPos[1], curPos[2])$z}
        matrix(c(interp(u_1), interp(v_1), interp(u_2), interp(v_2)), nrow = 2, byrow = FALSE)
      },

      differentiable = function(t, curPos){
        n = length(coords)
        i = findInterval(curPos[1], coords, all.inside = TRUE)
        j = findInterval(curPos[2], coords, all.inside = TRUE)
        ii = max(1, i - 3):min(n, i + 4)
        jj = max(1, j - 3):min(n, j + 4)
        interp = function(z){akima::bicubic(coords[ii], coords[jj], z[ii, jj], curPos[1], curPos[2])$z}
        matrix(c(interp(u_1), interp(v_1), interp(u_2), interp(v_2)), nrow = 2, byrow = FALSE)
      }))

  }
  fieldFactory = utils::removeSource(fieldFactory)
  environment(fieldFactory) = baseenv()

  makeVectorFields = function(type, grid_1, grid_2){

    if(type == "discontinuous"){
      fieldFactory(type, coords = NULL, grid_x = grid_1$x, grid_y = grid_1$y,
                   u_1 = grid_1$u, v_1 = grid_1$v, u_2 = grid_2$u, v_2 = grid_2$v)
    } else{
      # Rows are x and columns are y, as expand.grid varies x fastest
      coords = sort(unique(grid_1$x))
      n = length(coords)
      fieldFactory(type, coords = coords, grid_x = NULL, grid_y = NULL,
                   u_1 = matrix(grid_1$u, nrow = n, ncol = n), v_1 = matrix(grid_1$v, nrow = n, ncol = n),
                   u_2 = matrix(grid_2$u, nrow = n, ncol = n), v_2 = matrix(grid_2$v, nrow = n, ncol = n))
    }

  }

  # ---- Settings --------------------------------------------------------------

  # The spacing varies slowest, so the data of the first spacing don't depend on the others
  settings = expand.grid(error_level = names(error_snr), complexity = names(n_regions), continuity = continuity,
                         simulate_with = simulate_with, grid_spacing = grid_spacing, stringsAsFactors = FALSE)
  settings$error_snr = unname(error_snr[settings$error_level])
  settings$n_true_regions = unname(n_regions[settings$complexity])
  settings$spacing_name = as.character(settings$grid_spacing)
  settings$name = stringr::str_c("error_", settings$error_level, ".complexity_", settings$complexity,
                                 ".continuity_", settings$continuity, ".simulated_", settings$simulate_with,
                                 ".spacing_", settings$spacing_name)

  # ---- Simulate one data set -------------------------------------------------

  simulateData = function(n_true_regions, error_snr, vectorFields){

    traj_splits = seq(0, t_end, length.out = n_true_regions + 1)

    # Redraw until the path stays on the grid, where the fields are defined
    for(attempt in seq_len(max_attempts)){

      true_traj = generateFullTrajectory(TimeSplits = traj_splits, numModels = n_models, sigma = sigma, k = k)
      start_pos = stats::runif(n_dim, min = start_range[1], max = start_range[2])

      true_data = RungeKutta(startTime = 0, startPos = start_pos, baseVectorFields = vectorFields,
                             TrajList = true_traj, TrajTimeSplits = traj_splits, endTime = t_end, t_step = t_step)

      if(all(abs(as.matrix(true_data[, -1])) <= 10)){
        break
      }

      if(attempt == max_attempts){
        stop("No path stayed inside the grid in ", max_attempts, " attempts.", call. = FALSE)
      }
    }

    sim_data = true_data
    for(d in seq_len(n_dim)){
      sim_data[, d + 1] = sim_data[, d + 1] + stats::rnorm(nrow(sim_data), mean = 0, sd = sqrt(stats::var(true_data[, d + 1])/error_snr))
    }

    list(TrueTraj = list(Traj = true_traj, TimeSplits = traj_splits), TrueData = true_data, SimData = sim_data,
         Attempts = attempt)

  }

  # ---- Fit one variant and compute its metrics -------------------------------

  runQuietly = function(expr){
    if(quiet){
      res = NULL
      utils::capture.output(res <- expr)
      res
    } else{
      expr
    }
  }

  orNA = function(expr, default){
    tryCatch(expr, error = function(e){default})
  }

  # The pseudo-true trajectories of a fit: the fixed-node OneShot fit, on the
  # fit's own path and trajectory nodes and with the fitting fields, of the
  # exact (noise-free) positions, as the bootstrap's conditional means are fit.
  # It is what the estimate targets: with misspecified fields it differs from
  # the trajectories that generated the data.
  pseudoTrueTraj = function(EstPath, EstTraj, TrueData, fitFields){
    path = runEstPathStep_FullRegression(TrueData, EstPath$TimeSplits, V_Smooth = FALSE)
    oneShotFixedNodes(path, EstTraj$TimeSplits, fitFields, V_Smooth = FALSE, with_cov = FALSE)
  }

  # Every variant fits a FullFours path and OneShot trajectories with BIC
  # selection and C1 smoothness. They differ in the number of regions and in
  # the trajectory covariance:
  # * "BIC": the regions BIC selects, for the path and the trajectories.
  # * "2x BIC path only": twice BIC's path regions, BIC's trajectory regions.
  # * "2x BIC": twice BIC's regions for both.
  # * "2x BIC + bootstrap": "2x BIC", with the node-selection variance added to
  #   OneShot's covariance (getEstimatedTrajectories_Full()).
  fitVariant = function(variant, sim, fitFields, extra = list()){

    SimData = sim$SimData
    TrueData = sim$TrueData
    TrueTraj = sim$TrueTraj

    nsplits_path = if(is.null(path_nsplits)) floor(nrow(SimData)/4) else path_nsplits

    EstPath = NULL
    EstTraj = NULL
    Variance = NULL
    error = NA_character_
    time_total = NA_real_

    tryCatch({

      t0 = Sys.time()

      if(variant == "2x BIC + bootstrap"){
        fit = runQuietly(getEstimatedTrajectories_Full(SimData, fitFields, path_nsplits = nsplits_path, traj_nsplits = traj_nsplits,
                                                       patience = patience, undersmooth = TRUE, traj_refine = traj_refine,
                                                       bootstrap = TRUE, B = B, cores = cores, quiet = TRUE))
        EstPath = fit$EstPath
        EstTraj = fit$EstTraj
        Variance = fit$Variance
      } else{
        EstPath = runQuietly(getEstimatedPaths_FullFours(SimData, nsplits = nsplits_path, V_Smooth = F, Model_Selection_Type = "BIC",
                                                         patience = patience, undersmooth = variant != "BIC"))
        EstTraj = runQuietly(getEstimatedTrajectories_OneShot(EstPath = EstPath, nsplits = traj_nsplits, baseVectorFields = fitFields,
                                                              V_Smooth = F, Model_Selection_Type = "BIC", patience = patience,
                                                              undersmooth = variant == "2x BIC", refine = traj_refine))
      }

      time_total = as.numeric(difftime(Sys.time(), t0, units = "secs"))

    }, error = function(e){
      error <<- conditionMessage(e)
    })

    dim_names = stringr::str_c("X", seq_len(n_dim))
    traj_names = stringr::str_c("Trajectory", seq_len(n_models))
    na_dims = stats::setNames(rep(NA_real_, n_dim), dim_names)
    na_trajs = stats::setNames(rep(NA_real_, n_models), traj_names)

    path_rmse = NA_real_
    path_cov = path_width = na_dims
    traj_dist = NA_real_
    traj_cov = traj_width = na_trajs
    traj_cov_within = traj_width_within = na_trajs
    selection_share = NA_real_
    traj_cov_pseudo = na_trajs
    traj_dist_pseudo = pseudo_dist = NA_real_

    if(!is.null(EstPath)){
      est_pos = getEstPathPosition(TrueData$t, EstPath)
      path_rmse = sqrt(mean(rowSums((as.matrix(TrueData[, -1]) - est_pos)^2)))

      path_cov = orNA(stats::setNames(coverageRatePath(EstPath, SimData, CL = CL), dim_names), na_dims)
      path_width = orNA(stats::setNames(avgCIWidthPath(EstPath, CL = CL, P_Int = TRUE, t_grid_size = t_step), dim_names), na_dims)
    }

    if(!is.null(EstTraj)){
      traj_dist = orNA(cubicAvgSquareDist(EstTraj$Traj, TrueTraj$Traj, EstTraj$TimeSplits, TrueTraj$TimeSplits), NA_real_)

      # With the bootstrap, the intervals add the selection variance from EstTraj$SelectionMeans
      traj_cov = orNA(stats::setNames(coverageRateTraj(EstTraj, TrueTraj$Traj, TrueTraj$TimeSplits, CL = CL), traj_names), na_trajs)
      traj_width = orNA(stats::setNames(avgCIWidthTraj(EstTraj, CL = CL, t_grid_size = t_step), traj_names), na_trajs)

      if(!is.null(Variance)){
        # The same fit with OneShot's (within-node) covariance alone
        EstTraj_within = EstTraj
        EstTraj_within$SelectionMeans = NULL
        traj_cov_within = orNA(stats::setNames(coverageRateTraj(EstTraj_within, TrueTraj$Traj, TrueTraj$TimeSplits, CL = CL), traj_names), na_trajs)
        traj_width_within = orNA(stats::setNames(avgCIWidthTraj(EstTraj_within, CL = CL, t_grid_size = t_step), traj_names), na_trajs)
        selection_share = mean(Variance$Pointwise$selection_share)
      }

      # The same intervals against the pseudo-true trajectories, and how far
      # the estimate and the generating trajectories are from them
      pseudo = orNA(pseudoTrueTraj(EstPath, EstTraj, TrueData, fitFields), NULL)
      if(!is.null(pseudo)){
        traj_cov_pseudo = orNA(stats::setNames(coverageRateTraj(EstTraj, pseudo$Traj, pseudo$TimeSplits, CL = CL), traj_names), na_trajs)
        traj_dist_pseudo = orNA(cubicAvgSquareDist(EstTraj$Traj, pseudo$Traj, EstTraj$TimeSplits, pseudo$TimeSplits), NA_real_)
        pseudo_dist = orNA(cubicAvgSquareDist(pseudo$Traj, TrueTraj$Traj, pseudo$TimeSplits, TrueTraj$TimeSplits), NA_real_)
      }
    }

    metrics = data.frame(
      variant = variant,
      path_regions = if(is.null(EstPath)) NA_integer_ else length(EstPath$Path),
      traj_regions = if(is.null(EstTraj)) NA_integer_ else length(EstTraj$Traj),
      path_rmse = path_rmse, traj_avg_sq_dist = traj_dist,
      t(stats::setNames(path_cov, stringr::str_c("path_coverage_", dim_names))),
      t(stats::setNames(traj_cov, stringr::str_c("traj_coverage_", traj_names))),
      t(stats::setNames(path_width, stringr::str_c("path_width_", dim_names))),
      t(stats::setNames(traj_width, stringr::str_c("traj_width_", traj_names))),
      t(stats::setNames(traj_cov_within, stringr::str_c("traj_coverage_within_", traj_names))),
      t(stats::setNames(traj_width_within, stringr::str_c("traj_width_within_", traj_names))),
      selection_share = selection_share,
      t(stats::setNames(traj_cov_pseudo, stringr::str_c("traj_coverage_pseudo_", traj_names))),
      traj_avg_sq_dist_pseudo = traj_dist_pseudo,
      pseudo_avg_sq_dist = pseudo_dist,
      time_total = time_total,
      error = error, check.names = FALSE, stringsAsFactors = FALSE)

    if(length(extra) > 0){
      metrics = data.frame(extra, metrics, check.names = FALSE, stringsAsFactors = FALSE)
    }

    list(metrics = metrics, EstPath = EstPath, EstTraj = EstTraj, Variance = Variance)

  }
  # The noise standard deviation a data set got, averaged over the dimensions
  noiseSD = function(true_data, error_snr){
    mean(sqrt(apply(as.matrix(true_data[, -1]), 2, stats::var)/error_snr))
  }


  # ---- Run the replicate -----------------------------------------------------

  # Progress messages (to stderr, so `quiet` doesn't hide them)
  say = function(...){
    if(progress){
      message("[seed ", seed, " ", format(Sys.time(), "%H:%M:%S"), "] ", ...)
    }
  }
  run_start = Sys.time()

  # Draw the replicate's two fields, sample them on each spacing's grid, then
  # simulate every data set, in a fixed order.
  set.seed(seed)
  params_1 = drawField()
  params_2 = drawField()
  spacing_names = as.character(grid_spacing)

  grids = stats::setNames(lapply(grid_spacing, function(h){list(createGrid(params_1, h), createGrid(params_2, h))}), spacing_names)
  vector_fields = lapply(grids, function(g){
    lapply(stats::setNames(continuity, continuity), makeVectorFields, grid_1 = g[[1]], grid_2 = g[[2]])
  })
  analytic_fields = analyticFactory(params_1, params_2, analyticValue)

  # Each setting is fit with its continuity's fields on its spacing's grid; its
  # data come from those same fields ("interpolated") or from the smooth fields
  # the grids were sampled from ("analytic")
  fitFields = function(i){vector_fields[[settings$spacing_name[i]]][[settings$continuity[i]]]}
  sim_data = lapply(seq_len(nrow(settings)), function(i){
    say("simulating data set ", i, "/", nrow(settings), ": ", settings$name[i])
    simulateData(n_true_regions = settings$n_true_regions[i], error_snr = settings$error_snr[i],
                 vectorFields = if(settings$simulate_with[i] == "analytic") analytic_fields else fitFields(i))
  })
  names(sim_data) = settings$name

  results = list()
  fits = list()

  for(i in seq_len(nrow(settings))){

    fits[[settings$name[i]]] = list()

    for(variant in variants){

      fit = fitVariant(variant, sim_data[[i]], fitFields(i), extra = list(path_attempts = sim_data[[i]]$Attempts))
      say("fit ", length(results) + 1, "/", nrow(settings)*length(variants), ": ", settings$name[i], ", ", variant,
          sprintf(" (%.1f s)", fit$metrics$time_total),
          if(!is.na(fit$metrics$error)) stringr::str_c(" FAILED: ", fit$metrics$error))

      results[[length(results) + 1]] = data.frame(seed = seed, error_sd = noiseSD(sim_data[[i]]$TrueData, settings$error_snr[i]), settings[i, c("error_level", "error_snr", "complexity", "n_true_regions", "continuity", "simulate_with", "grid_spacing")],
                                                  fit$metrics, row.names = NULL, check.names = FALSE)

      if(keep_fits){
        fits[[settings$name[i]]][[variant]] = list(EstPath = fit$EstPath, EstTraj = fit$EstTraj, Variance = fit$Variance)
      }
    }
  }

  # Attempts are reported in Results, not kept in Data
  sim_data = lapply(sim_data, function(s){s$Attempts = NULL; s})

  say("done in ", sprintf("%.1f", as.numeric(difftime(Sys.time(), run_start, units = "mins"))), " min")

  out = list(Seed = seed,
             Settings = list(study = "Continuity2D", error_snr = error_snr, n_regions = n_regions, continuity = continuity, simulate_with = simulate_with,
                             grid_spacing = grid_spacing, variants = variants, B = B, traj_refine = traj_refine, cores = cores, patience = patience, t_end = t_end, t_step = t_step,
                             path_nsplits = path_nsplits, traj_nsplits = traj_nsplits, CL = CL,
                             sigma = sigma, k = k, start_range = start_range, max_attempts = max_attempts),
             Grids = grids,
             VectorFields = vector_fields,
             AnalyticFields = analytic_fields,
             Results = do.call(rbind, results),
             Data = sim_data)

  if(keep_fits){
    out$Fits = fits
  }

  out

}
