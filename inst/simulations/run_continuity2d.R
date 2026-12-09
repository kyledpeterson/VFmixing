# Continuity2D simulation study
#
# Runs runSimulationStudy_Continuity2D() once per seed and saves each replicate to its
# own file, so a long run can be stopped and restarted without redoing finished
# seeds. Then combines every replicate's Results table into one data frame.
#
# Find this script with:
#   system.file("simulations", "run_continuity2d.R", package = "VFmixing")
#
# Each seed draws two random smooth fields, samples them on grids of spacing 1,
# 0.5, 0.25 and 0.1, and fits the low error, medium complexity setting for each of
# the 3 continuities on each grid with 2x BIC + bootstrap (B = 20), once with
# data simulated through the same interpolated fields and once with data
# simulated through the smooth (analytic) fields the grids were sampled from:
# 24 fits per seed. Coverage is recorded against both the trajectories that
# generated the data (traj_coverage_*) and the fits' pseudo-true trajectories
# (traj_coverage_pseudo_*), the targets of the estimates when the fields only
# approximate the truth. It needs the akima package.
# Each seed takes roughly 30 minutes on one core (about 70 s per fit). Seeds are independent,
# so they can be split across machines or cores (for example, seeds 1:50 on one
# and 51:100 on another, or one block of seeds per task of a job array).

library(VFmixing)

seeds = 1:100
out_dir = "continuity2d_spacing_results"   # one .rds file per seed is written here (a seed with a file is skipped)
keep_fits = FALSE        # TRUE also keeps every fitted path, trajectory and variance piece

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

for(seed in seeds){

  file = file.path(out_dir, sprintf("continuity2d_seed%04d.rds", seed))

  if(file.exists(file)){
    next
  }

  run = runSimulationStudy_Continuity2D(seed = seed, keep_fits = keep_fits)
  saveRDS(run, file)

  message(sprintf("seed %d done (%s)", seed, format(Sys.time(), "%H:%M:%S")))

}

# Combine the results of every finished seed
files = list.files(out_dir, pattern = "^continuity2d_seed[0-9]+[.]rds$", full.names = TRUE)
# (files saved before simulate_with existed hold interpolated data only, and
# files saved before grid_spacing existed used spacing 1; files saved before the
# pseudo-true metrics existed get NA for them)
pseudo_cols = c("traj_coverage_pseudo_Trajectory1", "traj_coverage_pseudo_Trajectory2", "traj_avg_sq_dist_pseudo", "pseudo_avg_sq_dist")
results = do.call(rbind, lapply(files, function(f){
  r = readRDS(f)$Results
  if(is.null(r$simulate_with)) r$simulate_with = "interpolated"
  if(is.null(r$grid_spacing)) r$grid_spacing = 1
  for(col in setdiff(pseudo_cols, names(r))) r[[col]] = NA_real_
  r
}))

saveRDS(results, file.path(out_dir, "continuity2d_results_all.rds"))

# Example summary: mean of each metric by error level, complexity, continuity, data source, grid spacing and variant
metric_cols = setdiff(names(results)[vapply(results, is.numeric, logical(1))], c("seed", "error_snr", "n_true_regions", "grid_spacing"))
summary_table = aggregate(results[, metric_cols], by = results[, c("error_level", "complexity", "continuity", "simulate_with", "grid_spacing", "variant")], FUN = mean, na.rm = TRUE)
print(summary_table)

# Monte Carlo standard error of the mean coverage of the first trajectory, true and
# pseudo-true, by the same groups
mc_se = aggregate(results[c("traj_coverage_Trajectory1", "traj_coverage_pseudo_Trajectory1")], by = results[, c("error_level", "complexity", "continuity", "simulate_with", "grid_spacing", "variant")],
                  FUN = function(x){stats::sd(x, na.rm = TRUE)/sqrt(sum(!is.na(x)))})
print(mc_se)
