#' More-Models-Than-Dimensions 2-D Simulation Study
#'
#' @description
#' One replicate of the simulation study with more vector fields than
#' dimensions: three fields in 2-D,
#' * a rotation field \eqn{(y, -x)/\|(x, y)\|} (clockwise),
#' * an expansion field \eqn{(x, y)/\|(x, y)\|} (pointing away from the origin),
#' * a rotating current \eqn{(\cos(t/\tau), -\sin(t/\tau))}: a uniform, unit
#'   current turning clockwise with period \eqn{2\pi\tau}, like an inertial
#'   oscillation in the ocean.
#'
#' **Identification.** At every time the three field vectors at the drifter's
#' position span only 2-D, so there is a direction \eqn{c(t)} with
#' \eqn{F(x(t))c(t) = 0}, and the weights \eqn{w(t) + \delta(t)c(t)} give the
#' same velocity, and the same path, for any function \eqn{\delta(t)}. With
#' unrestricted weights the trajectories are not identified at all. They are
#' identified only through their functional form: the weights are piecewise
#' cubic, and \eqn{w + \delta c} must stay piecewise cubic, which rules out every
#' \eqn{\delta \ne 0} when \eqn{c(t)} is not polynomial within a region. Here
#' \eqn{c(t)} turns with the current, so how well the trajectories are identified
#' depends on how far the current turns within each trajectory region,
#' about (region length)\eqn{/\tau} radians, against how flexible the cubics
#' are:
#' * With small \eqn{\tau} the current turns a lot within a region, no cubic
#'   can follow it, and the trajectories are well identified.
#' * As \eqn{\tau} grows the current is nearly constant over a region,
#'   \eqn{\delta c} is nearly cubic, and the trajectories become unidentifiable.
#' * More true regions (higher complexity) mean shorter fitted regions, and
#'   short cubics can follow part of a turn, so the same \eqn{\tau} identifies
#'   the trajectories less well.
#'
#' The study crosses \eqn{\tau} with the complexity and records diagnostics of
#' the identification within a region (see Metrics). The intervals are valid
#' only when the true weights are smooth relative to the current's turning,
#' which holds here by construction; weights that themselves varied with the
#' current's period would be wrongly attributed to it. A second limit is the
#' sampling: when the current turns a sizable angle between two observations
#' (\eqn{\tau} below about 0.1 with the default `t_step`), the path fit can no
#' longer follow the velocity. Each replicate draws one \eqn{\tau},
#' log-uniformly on `tau_range`. Then, for every combination of positional
#' error level and true trajectory complexity, it simulates a data set and fits
#' FullFours paths followed by OneShot trajectories, recording accuracy,
#' coverage, interval width and run time. Run it with seeds 1, 2, ..., N to
#' reproduce the full study.
#'
#' This study is self-contained: everything it needs is defined inside this
#' function, apart from the package's estimation and evaluation functions.
#'
#' @details
#' **Data.** First \eqn{\tau} is drawn log-uniformly on `tau_range`, once for
#' the whole replicate. Then, for each setting, true trajectories with the
#' complexity's number of equally spaced regions on \eqn{[0, t_{end}]} are
#' drawn with [generateFullTrajectory()] (`sigma`, `k`). The true path is the
#' [RungeKutta()] solution through the trajectory-weighted fields from a start
#' position drawn uniformly on `start_range` in each dimension, at the data
#' times \eqn{0, t_{step}, \ldots, t_{end}}, with `substeps` chosen so that its
#' steps are at most \eqn{\tau/20}, so even a fast-turning current is
#' integrated accurately. The observed data add independent normal noise to each position,
#' with each dimension's variance its variance along the true path divided by
#' the error level's signal-to-noise ratio (`error_snr`). All data sets are
#' simulated (in a fixed order) before any fitting.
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
#'   the dimensions.
#' * `tau`: the replicate's time scale of the rotating current.
#' * `start_radius`: the distance of the true path's start from the origin.
#' * `path_length`: the length of the true path.
#' * `radians_per_region`: how far the current turns within a true trajectory
#'   region, its length over \eqn{\tau}.
#' * `radians_per_fitted_region`: the same within a fitted trajectory region
#'   (the regions the weights are estimated within, which with undersmoothing
#'   are shorter than the true ones), averaged over the fitted regions.
#' * `region_identifiability`: how well the true trajectories are determined
#'   within a region by noiseless velocities along the true path: log10 of the
#'   smallest over the largest singular value of the region's design (a
#'   Legendre cubic basis in time times each field at the true positions),
#'   median over the true trajectory regions. 0 is perfectly determined; very
#'   negative is unidentifiable.
#' * `fitted_identifiability`: the same, over the fitted trajectory regions. Of
#'   the diagnostics this one tracks the accuracy best.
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
#' Trajectories 1, 2 and 3 are the weights of the rotation, expansion and
#' rotating current. If a fit fails, its metrics are `NA` and the error message
#' is recorded.
#'
#' @param seed an integer. The random seed for this replicate.
#' @param error_snr a named numeric vector. The positional signal-to-noise ratios, named by level: each
#' dimension's noise variance is that dimension's variance along the true path divided by the ratio. See Details.
#' @param n_regions a named numeric vector. The number of regions in the true trajectories, named by complexity level.
#' @param tau_range a numeric vector of length 2 of positive numbers. The range of the log-uniform time scale of
#' the rotating current (its period is \eqn{2\pi\tau}).
#' @param variants a character vector of variants. See Details.
#' @param B a whole number of at least 2. The number of bootstrap replicates for `"2x BIC + bootstrap"`.
#' @param traj_refine a positive whole number. Each selected trajectory region is split into this many equal regions
#' and refit (see [getEstimatedTrajectories_OneShot()]). The default, 1, keeps the selected regions.
#' @param cores a positive whole number. The cores each bootstrap runs its replicates on (see
#' [getEstimatedTrajectories_Full()]). Results don't depend on it.
#' @param patience NULL or a positive integer. Passed to the path and trajectory searches.
#' @param t_end a positive number. The end time of the simulation (it starts at 0).
#' @param t_step a positive number. The time step of the data.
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
#' * `Tau`: the replicate's time scale.
#' * `VectorFields`: the base vector fields function at that time scale, e.g. for [visualizeEstTraj()].
#' * `Results`: a data frame with one row per setting and variant, holding \eqn{\tau} and the metrics.
#' * `Data`: for each setting, the true trajectory (`TrueTraj`), true path (`TrueData`) and observed data (`SimData`).
#' * `Fits`: if `keep_fits`, the estimated path, trajectory and (with the bootstrap) variance pieces for each setting and variant.
#' @export
#'
#' @examples
#' \donttest{
#' # One replicate with a single, quick setting
#' run = runSimulationStudy_MoreModels2D(seed = 1, error_snr = c(med = 1e4),
#'                                       n_regions = c(low = 2), t_end = 5, variants = "2x BIC")
#' run$Results
#'
#' # The full study: one replicate per seed
#' # runs = lapply(1:100, function(s){
#' #   runSimulationStudy_MoreModels2D(seed = s, keep_fits = FALSE)
#' # })
#' # results = do.call(rbind, lapply(runs, `[[`, "Results"))
#' }
#'
runSimulationStudy_MoreModels2D = function(seed,
                                           error_snr = c(low = 1e8),
                                           n_regions = c(low = 2, med = 10),
                                           tau_range = c(0.1, 10),
                                           variants = "2x BIC + bootstrap", B = 20, traj_refine = 1, cores = 1,
                                           patience = 10, t_end = 20, t_step = 0.01,
                                           path_nsplits = NULL, traj_nsplits = 300, CL = 0.95,
                                           sigma = 0.5, k = 0.5, start_range = c(-100, 100),
                                           keep_fits = TRUE, quiet = TRUE, progress = TRUE){

  # ---- The vector fields: rotation, expansion and a current rotating in time --

  makeVectorFields = function(tau){

    vectorFields = function(t, curPos){

      x = curPos[1]
      y = curPos[2]
      r = sqrt(x^2 + y^2)

      rot = c(y, -x)/r
      ex = c(x, y)/r
      current = c(cos(t/tau), -sin(t/tau))

      matrix(c(rot, ex, current), nrow = 2, byrow = FALSE)

    }
    # No source references, and an environment holding only tau, so saving the
    # function doesn't also save the source file or the rest of the study.
    vectorFields = utils::removeSource(vectorFields)
    env = new.env(parent = baseenv())
    env$tau = tau
    environment(vectorFields) = env
    vectorFields

  }

  n_dim = 2
  n_models = 3

  # ---- Check the arguments --------------------------------------------------

  if(is.null(names(error_snr)) || any(names(error_snr) == "") || any(!is.finite(error_snr)) || any(error_snr <= 0)){
    stop("error_snr must be a named vector of positive signal-to-noise ratios.", call. = FALSE)
  }

  if(is.null(names(n_regions)) || any(names(n_regions) == "") || any(n_regions < 1) || any(n_regions != round(n_regions))){
    stop("n_regions must be a named vector of positive whole numbers.", call. = FALSE)
  }

  if(length(tau_range) != 2 || !is.numeric(tau_range) || any(!is.finite(tau_range)) || tau_range[1] <= 0 || tau_range[1] > tau_range[2]){
    stop("tau_range must be an increasing pair of positive time scales.", call. = FALSE)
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

  settings = expand.grid(error_level = names(error_snr), complexity = names(n_regions), stringsAsFactors = FALSE)
  settings$error_snr = unname(error_snr[settings$error_level])
  settings$n_true_regions = unname(n_regions[settings$complexity])
  settings$name = stringr::str_c("error_", settings$error_level, ".complexity_", settings$complexity)

  # ---- Simulate one data set -------------------------------------------------

  simulateData = function(n_true_regions, error_snr, vectorFields){

    traj_splits = seq(0, t_end, length.out = n_true_regions + 1)
    true_traj = generateFullTrajectory(TimeSplits = traj_splits, numModels = n_models, sigma = sigma, k = k)

    start_pos = stats::runif(n_dim, min = start_range[1], max = start_range[2])

    # internal steps of at most tau/20, so each RK4 step turns the current a small angle
    true_data = RungeKutta(startTime = 0, startPos = start_pos, baseVectorFields = vectorFields,
                           TrajList = true_traj, TrajTimeSplits = traj_splits, endTime = t_end, t_step = t_step,
                           substeps = max(1, ceiling(t_step/(tau/20))))

    sim_data = true_data
    for(d in seq_len(n_dim)){
      sim_data[, d + 1] = sim_data[, d + 1] + stats::rnorm(nrow(sim_data), mean = 0, sd = sqrt(stats::var(true_data[, d + 1])/error_snr))
    }

    list(TrueTraj = list(Traj = true_traj, TimeSplits = traj_splits), TrueData = true_data, SimData = sim_data)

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
    radians_per_fitted_region = fitted_identifiability = NA_real_

    if(!is.null(EstPath)){
      est_pos = getEstPathPosition(TrueData$t, EstPath)
      path_rmse = sqrt(mean(rowSums((as.matrix(TrueData[, -1]) - est_pos)^2)))

      path_cov = orNA(stats::setNames(coverageRatePath(EstPath, SimData, CL = CL), dim_names), na_dims)
      path_width = orNA(stats::setNames(avgCIWidthPath(EstPath, CL = CL, P_Int = TRUE, t_grid_size = t_step), dim_names), na_dims)
    }

    if(!is.null(EstTraj)){
      traj_dist = orNA(cubicAvgSquareDist(EstTraj$Traj, TrueTraj$Traj, EstTraj$TimeSplits, TrueTraj$TimeSplits), NA_real_)

      # The diagnostics on the fitted trajectory regions, the ones the weights are estimated within
      fitted_diagnostics = orNA(regionDiagnostics(TrueData, EstTraj$TimeSplits, fitFields), c(NA_real_, NA_real_))
      radians_per_fitted_region = unname(fitted_diagnostics[1])
      fitted_identifiability = unname(fitted_diagnostics[2])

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
      radians_per_fitted_region = radians_per_fitted_region,
      fitted_identifiability = fitted_identifiability,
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
  noiseSD = function(true_data, error_snr){
    mean(sqrt(apply(as.matrix(true_data[, -1]), 2, stats::var)/error_snr))
  }

  # How much the fields change within each trajectory region (between
  # `splits`), where the weights are one cubic. For each region:
  # * how far the current turns: the region's length over tau, in radians;
  # * how well the region's three cubic weights are determined by noiseless
  #   velocities along the true path: log10 of the smallest over the largest
  #   singular value of the design whose columns are a Legendre cubic basis in
  #   time times each field at the true positions (0 when perfectly
  #   determined, very negative when not).
  # Returns the mean radians per region and the median log10 ratio.
  regionDiagnostics = function(true_data, splits, vectorFields){
    tt = true_data$t
    pos = as.matrix(true_data[, -1])
    region = findInterval(tt, splits, rightmost.closed = TRUE, all.inside = TRUE)

    per_region = vapply(seq_len(length(splits) - 1), function(j){
      k = which(region == j)
      radians = (splits[j + 1] - splits[j])/tau
      if(length(k) < 2*4*n_models){
        return(c(radians, NA_real_))
      }

      s = 2*(tt[k] - splits[j])/(splits[j + 1] - splits[j]) - 1
      basis = cbind(1, s, (3*s^2 - 1)/2, (5*s^3 - 3*s)/2)
      design = do.call(rbind, lapply(seq_along(k), function(q){
        kronecker(basis[q, , drop = FALSE], vectorFields(tt[k[q]], pos[k[q], ]))
      }))
      sv = svd(design, nu = 0, nv = 0)$d
      c(radians, log10(max(min(sv), .Machine$double.xmin)/max(sv)))
    }, numeric(2))

    c(radians_per_region = mean(per_region[1, ], na.rm = TRUE),
      region_identifiability = stats::median(per_region[2, ], na.rm = TRUE))
  }


  # ---- Run the replicate -----------------------------------------------------

  # Progress messages (to stderr, so `quiet` doesn't hide them)
  say = function(...){
    if(progress){
      message("[seed ", seed, " ", format(Sys.time(), "%H:%M:%S"), "] ", ...)
    }
  }
  run_start = Sys.time()

  # Draw the replicate's time scale (log-uniform), then simulate every data
  # set, in a fixed order.
  set.seed(seed)
  tau = exp(stats::runif(1, min = log(tau_range[1]), max = log(tau_range[2])))
  vectorFields = makeVectorFields(tau)

  sim_data = lapply(seq_len(nrow(settings)), function(i){
    say("simulating data set ", i, "/", nrow(settings), ": ", settings$name[i])
    simulateData(n_true_regions = settings$n_true_regions[i], error_snr = settings$error_snr[i], vectorFields = vectorFields)
  })
  names(sim_data) = settings$name

  results = list()
  fits = list()

  for(i in seq_len(nrow(settings))){

    fits[[settings$name[i]]] = list()
    true_pos = as.matrix(sim_data[[i]]$TrueData[, -1])
    start_radius = sqrt(sum(true_pos[1, ]^2))
    path_length = sum(sqrt(rowSums(diff(true_pos)^2)))
    diagnostics = regionDiagnostics(sim_data[[i]]$TrueData, sim_data[[i]]$TrueTraj$TimeSplits, vectorFields)

    for(variant in variants){

      fit = fitVariant(variant, sim_data[[i]], vectorFields,
                       extra = c(list(tau = tau, start_radius = start_radius, path_length = path_length), as.list(diagnostics)))
      say("fit ", length(results) + 1, "/", nrow(settings)*length(variants), ": ", settings$name[i], ", ", variant,
          sprintf(" (%.1f s)", fit$metrics$time_total),
          if(!is.na(fit$metrics$error)) stringr::str_c(" FAILED: ", fit$metrics$error))

      results[[length(results) + 1]] = data.frame(seed = seed, error_sd = noiseSD(sim_data[[i]]$TrueData, settings$error_snr[i]),
                                                  settings[i, c("error_level", "error_snr", "complexity", "n_true_regions")],
                                                  fit$metrics, row.names = NULL, check.names = FALSE)

      if(keep_fits){
        fits[[settings$name[i]]][[variant]] = list(EstPath = fit$EstPath, EstTraj = fit$EstTraj, Variance = fit$Variance)
      }
    }
  }

  say("done in ", sprintf("%.1f", as.numeric(difftime(Sys.time(), run_start, units = "mins"))), " min")

  out = list(Seed = seed,
             Settings = list(study = "MoreModels2D", error_snr = error_snr, n_regions = n_regions, tau_range = tau_range,
                             variants = variants, B = B, traj_refine = traj_refine, cores = cores, patience = patience, t_end = t_end, t_step = t_step,
                             path_nsplits = path_nsplits, traj_nsplits = traj_nsplits, CL = CL,
                             sigma = sigma, k = k, start_range = start_range),
             Tau = tau,
             VectorFields = vectorFields,
             Results = do.call(rbind, results),
             Data = sim_data)

  if(keep_fits){
    out$Fits = fits
  }

  out

}
