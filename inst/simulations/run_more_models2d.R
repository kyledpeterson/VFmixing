# MoreModels2D simulation study
#
# Runs runSimulationStudy_MoreModels2D() once per seed and saves each replicate to its
# own file, so a long run can be stopped and restarted without redoing finished
# seeds. Then combines every replicate's Results table into one data frame.
#
# Find this script with:
#   system.file("simulations", "run_more_models2d.R", package = "VFmixing")
#
# Each seed draws one time scale tau for the rotating current (log-uniform on
# [0.1, 10]) and fits the low error setting at low and medium complexity with
# 2x BIC + bootstrap (B = 20), with three fields in 2-D: rotation, expansion
# and a uniform current turning with period 2*pi*tau (an inertial oscillation).
# Each seed takes roughly 2-6 minutes on one core. Seeds are independent,
# so they can be split across machines or cores (for example, seeds 1:50 on one
# and 51:100 on another, or one block of seeds per task of a job array).

library(VFmixing)

seeds = 1:100
out_dir = "more_models2d_results"   # one .rds file per seed is written here
keep_fits = FALSE        # TRUE also keeps every fitted path, trajectory and variance piece

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

for(seed in seeds){

  file = file.path(out_dir, sprintf("more_models2d_seed%04d.rds", seed))

  if(file.exists(file)){
    next
  }

  run = runSimulationStudy_MoreModels2D(seed = seed, keep_fits = keep_fits)
  saveRDS(run, file)

  message(sprintf("seed %d done (%s)", seed, format(Sys.time(), "%H:%M:%S")))

}

# Combine the results of every finished seed
files = list.files(out_dir, pattern = "^more_models2d_seed[0-9]+[.]rds$", full.names = TRUE)
results = do.call(rbind, lapply(files, function(f){readRDS(f)$Results}))

saveRDS(results, file.path(out_dir, "more_models2d_results_all.rds"))

# Example summary: mean of each metric by error level, complexity and variant (to study
# tau, model the metrics in results against log(results$tau) instead)
metric_cols = setdiff(names(results)[vapply(results, is.numeric, logical(1))], c("seed", "error_snr", "n_true_regions", "tau"))
summary_table = aggregate(results[, metric_cols], by = results[, c("error_level", "complexity", "variant")], FUN = mean, na.rm = TRUE)
print(summary_table)

# Monte Carlo standard error of the mean coverage of the first trajectory, by the same groups
mc_se = aggregate(results["traj_coverage_Trajectory1"], by = results[, c("error_level", "complexity", "variant")],
                  FUN = function(x){stats::sd(x, na.rm = TRUE)/sqrt(sum(!is.na(x)))})
print(mc_se)
