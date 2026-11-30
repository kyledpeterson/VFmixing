#' Collinearity 2-D Simulation Study
#'
#' @description
#' One replicate of the simulation study on how the angle between two vector
#' fields affects estimation. The two constant fields in 2-D are
#' \eqn{(1, 0)}, the x-axis, and \eqn{(\cos\theta, \sin\theta)}, so
#' \eqn{\theta} is the angle between them: they are orthogonal at
#' \eqn{\theta = \pi/2} and become collinear, with the trajectories harder to
#' tell apart, as \eqn{\theta} goes to 0. Each replicate draws one angle
#' \eqn{\theta \sim U(0, \pi/2)}. Then, for every combination of positional
#' error level, true trajectory complexity and noise type, it simulates a data set with
#' that angle and fits FullFours paths followed by OneShot trajectories,
#' recording accuracy, coverage, interval width and run time. Run it with
#' seeds 1, 2, ..., N to reproduce the full study.
#'
#' This study is self-contained: everything it needs is defined inside this
#' function, apart from the package's estimation and evaluation functions.
#'
#' @details
#' **Data.** First \eqn{\theta} is drawn uniformly on `theta_range`, once for
#' the whole replicate. Then, for each error level and complexity, true trajectories with the
#' complexity's number of equally spaced regions on \eqn{[0, t_{end}]} are
#' drawn with
#' [generateFullTrajectory()] (`sigma`, `k`). The true path is the
#' [RungeKutta()] solution through the trajectory-weighted fields from a start
#' position drawn uniformly on `start_range` in each dimension, with time step
#' `t_step`. The observed data add independent normal noise to each position,
#' once for each noise type in `error_type`, all to the same true path, so the
#' noise types are compared on the same angle and trajectories:
#' * `"isotropic"`: the same variance in every dimension, like GPS error: the
#'   true path's variance averaged over the dimensions, divided by the error
#'   level's signal-to-noise ratio (`error_snr`). Collinearity costs accuracy:
#'   at small angles the drifter moves little across the x-axis, but the noise
#'   there stays the same.
#' * `"per_dimension"`: each dimension's variance is its own variance along the
#'   true path divided by the ratio, so the noise shrinks with the movement in
#'   that dimension and the angle barely affects accuracy.
#'
#' All data sets are simulated
#' (in a fixed order) before any fitting.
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
#' **Metrics.** For each setting and variant:
#' * `error_sd`: the noise standard deviation the data set got, averaged over
#'   the dimensions (with isotropic noise, the same in every dimension).
#' * `theta`: the replicate's angle, in radians.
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
#' * `time_total`: elapsed seconds for the fit (including the bootstrap).
#'
#' If a fit fails, its metrics are `NA` and the error message is recorded.
#'
#' @param seed an integer. The random seed for this replicate.
#' @param error_snr a named numeric vector. The positional signal-to-noise ratios, named by level: the noise
#' variance is the true path's variance divided by the ratio (see `error_type` and Details).
#' @param error_type a character vector of distinct noise types, from `"isotropic"` (the same noise variance in
#' every dimension) and `"per_dimension"` (each dimension's own variance divided by the ratio). Each type is a
#' separate setting, on the same true path. The default runs both. See Details.
#' @param n_regions a named numeric vector. The number of regions in the true trajectories, named by complexity level.
#' @param theta_range a numeric vector of length 2 within \eqn{[0, \pi/2]}. The range of the uniform angle, in radians.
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
#' @param start_range a numeric vector of length 2. The range of the uniform start position.
#' @param keep_fits a boolean. If TRUE, the fitted paths and trajectories are returned as well.
#' @param quiet a boolean. If TRUE, the progress output of the estimation functions is suppressed.
#' @param progress a boolean. If TRUE, a time-stamped message is printed as each data set is
#' simulated and each fit finishes, and the total time at the end.
#'
#' @returns a list with:
#' * `Seed`: the seed.
#' * `Settings`: every setting used.
#' * `Theta`: the replicate's angle, in radians.
#' * `VectorFields`: the base vector fields function at that angle, e.g. for [visualizeEstTraj()].
#' * `Results`: a data frame with one row per setting (error level, complexity and noise type, in column
#'   `error_type`) and variant, holding \eqn{\theta} and the metrics.
#' * `Data`: for each setting, the true trajectory (`TrueTraj`), true path (`TrueData`) and observed data (`SimData`).
#' * `Fits`: if `keep_fits`, the estimated path, trajectory and (with the bootstrap) variance pieces for each setting and variant.
#' @export
#'
#' @examples
#' \donttest{
#' # One replicate with a single, quick setting
#' run = runSimulationStudy_Collinearity2D(seed = 1, error_snr = c(med = 1e4),
#'                                         n_regions = c(low = 2), t_end = 5, variants = "2x BIC")
#' run$Results
#'
#' # The full study: one replicate per seed
#' # runs = lapply(1:100, function(s){
#' #   runSimulationStudy_Collinearity2D(seed = s, keep_fits = FALSE)
#' # })
#' # results = do.call(rbind, lapply(runs, `[[`, "Results"))
#' }
#'
runSimulationStudy_Collinearity2D = function(seed,
                                             error_snr = c(low = 1e8),
                                             error_type = c("isotropic", "per_dimension"),
                                             n_regions = c(med = 10),
                                             theta_range = c(0, pi/2),
                                             variants = "2x BIC + bootstrap", B = 20, traj_refine = 1, cores = 1,
                                             patience = 10, t_end = 20, t_step = 0.01,
                                             path_nsplits = NULL, traj_nsplits = 300, CL = 0.95,
                                             sigma = 0.5, k = 0.5, start_range = c(-100, 100),
                                             keep_fits = TRUE, quiet = TRUE, progress = TRUE){

  # ---- The vector fields: the x-axis and a unit vector at angle theta -------

  makeVectorFields = function(theta){

    vectorFields = function(t, curPos){

      x_unit = c(1, 0)
      angled = c(cos(theta), sin(theta))

      matrix(c(x_unit, angled), nrow = 2, byrow = FALSE)

    }
    # No source references, and an environment holding only theta, so saving
    # the function doesn't also save the source file or the rest of the study.
    vectorFields = utils::removeSource(vectorFields)
    env = new.env(parent = baseenv())
    env$theta = theta
    environment(vectorFields) = env
    vectorFields

  }

  n_dim = 2
  n_models = 2

  # ---- Check the arguments --------------------------------------------------

  if(is.null(names(error_snr)) || any(names(error_snr) == "") || any(!is.finite(error_snr)) || any(error_snr <= 0)){
    stop("error_snr must be a named vector of positive signal-to-noise ratios.", call. = FALSE)
  }

  if(!is.character(error_type) || length(error_type) < 1 || anyDuplicated(error_type) ||
     !all(error_type %in% c("isotropic", "per_dimension"))){
    stop("error_type must be \"isotropic\", \"per_dimension\" or both.", call. = FALSE)
  }

  if(is.null(names(n_regions)) || any(names(n_regions) == "") || any(n_regions < 1) || any(n_regions != round(n_regions))){
    stop("n_regions must be a named vector of positive whole numbers.", call. = FALSE)
  }

  if(length(theta_range) != 2 || !is.numeric(theta_range) || theta_range[1] > theta_range[2] ||
     theta_range[1] < 0 || theta_range[2] > pi/2){
    stop("theta_range must be an increasing pair of angles within [0, pi/2].", call. = FALSE)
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

  # ---- Settings --------------------------------------------------------------

  # error_type varies fastest: the noise types of one error level and complexity
  # are added to the same true path (see simulateData)
  settings = expand.grid(error_type = error_type, error_level = names(error_snr), complexity = names(n_regions),
                         stringsAsFactors = FALSE)[, c("error_level", "complexity", "error_type")]
  settings$error_snr = unname(error_snr[settings$error_level])
  settings$n_true_regions = unname(n_regions[settings$complexity])
  settings$name = stringr::str_c("error_", settings$error_level, ".complexity_", settings$complexity, ".noise_", settings$error_type)

  # ---- Simulate one data set -------------------------------------------------

  # Each dimension's noise standard deviation: isotropic noise uses the path's
  # variance averaged over the dimensions for all of them
  noiseSDs = function(true_data, error_snr, type){
    v = apply(as.matrix(true_data[, -1]), 2, stats::var)
    if(type == "isotropic"){
      v = rep(mean(v), length(v))
    }
    sqrt(v/error_snr)
  }


  # One true path, then one noisy data set per entry of `types` (all from that path)
  simulateData = function(n_true_regions, error_snr, types, vectorFields){

    traj_splits = seq(0, t_end, length.out = n_true_regions + 1)
    true_traj = generateFullTrajectory(TimeSplits = traj_splits, numModels = n_models, sigma = sigma, k = k)

    start_pos = stats::runif(n_dim, min = start_range[1], max = start_range[2])

    true_data = RungeKutta(startTime = 0, startPos = start_pos, baseVectorFields = vectorFields,
                           TrajList = true_traj, TrajTimeSplits = traj_splits, endTime = t_end, t_step = t_step)

    lapply(types, function(type){
      sim_data = true_data
      sds = noiseSDs(true_data, error_snr, type)
      for(d in seq_len(n_dim)){
        sim_data[, d + 1] = sim_data[, d + 1] + stats::rnorm(nrow(sim_data), mean = 0, sd = sds[d])
      }
      list(TrueTraj = list(Traj = true_traj, TimeSplits = traj_splits), TrueData = true_data, SimData = sim_data)
    })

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
      time_total = time_total,
      error = error, check.names = FALSE, stringsAsFactors = FALSE)

    if(length(extra) > 0){
      metrics = data.frame(extra, metrics, check.names = FALSE, stringsAsFactors = FALSE)
    }

    list(metrics = metrics, EstPath = EstPath, EstTraj = EstTraj, Variance = Variance)

  }
  # The noise standard deviation a data set got, averaged over the dimensions
  noiseSD = function(true_data, error_snr, type){
    mean(noiseSDs(true_data, error_snr, type))
  }


  # ---- Run the replicate -----------------------------------------------------

  # Progress messages (to stderr, so `quiet` doesn't hide them)
  say = function(...){
    if(progress){
      message("[seed ", seed, " ", format(Sys.time(), "%H:%M:%S"), "] ", ...)
    }
  }
  run_start = Sys.time()

  # Draw the replicate's angle, then simulate every data set, in a fixed order.
  set.seed(seed)
  theta = stats::runif(1, min = theta_range[1], max = theta_range[2])
  vectorFields = makeVectorFields(theta)

  # One true path per error level and complexity, with every noise type added to it
  groups = which(!duplicated(settings[, c("error_level", "complexity")]))
  sim_data = do.call(c, lapply(seq_along(groups), function(g){
    i = groups[g]
    say("simulating data set ", g, "/", length(groups), ": error_", settings$error_level[i], ".complexity_",
        settings$complexity[i], " (noise: ", paste(error_type, collapse = ", "), ")")
    simulateData(n_true_regions = settings$n_true_regions[i], error_snr = settings$error_snr[i], types = error_type,
                 vectorFields = vectorFields)
  }))
  names(sim_data) = settings$name

  results = list()
  fits = list()

  for(i in seq_len(nrow(settings))){

    fits[[settings$name[i]]] = list()

    for(variant in variants){

      fit = fitVariant(variant, sim_data[[i]], vectorFields, extra = list(theta = theta))
      say("fit ", length(results) + 1, "/", nrow(settings)*length(variants), ": ", settings$name[i], ", ", variant,
          sprintf(" (%.1f s)", fit$metrics$time_total),
          if(!is.na(fit$metrics$error)) stringr::str_c(" FAILED: ", fit$metrics$error))

      results[[length(results) + 1]] = data.frame(seed = seed, error_sd = noiseSD(sim_data[[i]]$TrueData, settings$error_snr[i], settings$error_type[i]),
                                                  settings[i, c("error_level", "error_snr", "complexity", "n_true_regions", "error_type")],
                                                  fit$metrics, row.names = NULL, check.names = FALSE)

      if(keep_fits){
        fits[[settings$name[i]]][[variant]] = list(EstPath = fit$EstPath, EstTraj = fit$EstTraj, Variance = fit$Variance)
      }
    }
  }

  say("done in ", sprintf("%.1f", as.numeric(difftime(Sys.time(), run_start, units = "mins"))), " min")

  out = list(Seed = seed,
             Settings = list(study = "Collinearity2D", error_snr = error_snr, error_type = error_type, n_regions = n_regions, theta_range = theta_range,
                             variants = variants, B = B, traj_refine = traj_refine, cores = cores, patience = patience, t_end = t_end, t_step = t_step,
                             path_nsplits = path_nsplits, traj_nsplits = traj_nsplits, CL = CL,
                             sigma = sigma, k = k, start_range = start_range),
             Theta = theta,
             VectorFields = vectorFields,
             Results = do.call(rbind, results),
             Data = sim_data)

  if(keep_fits){
    out$Fits = fits
  }

  out

}
