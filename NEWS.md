# VFmixing (development version)

* The plots share one look: `theme_bw` with a grey border, no minor grid
  lines, the legend at the bottom, "Time (t)" on time axes and no gaps at
  their ends. Path bands and regions are now neutral grey under a blue path,
  and trajectory curves are dark red and dark blue.
* `visualizeEstTraj()` takes `colors` and an optional dashed `reference_line`
  (none by default), shades only the times where the fields are close to
  collinear (grey), and lists each trajectory once in the legend.
* The parallel bootstrap runs `worker_setup` in one worker at a time, so
  setups that share files can't collide (for example `Rcpp::sourceCpp()` with
  one `cacheDir` in every worker, which could fail with "empty (zero-byte)
  input file"), and no two workers compile at once.

# VFmixing 0.1.0

First release.

## Estimation

* Two-stage estimation of time-varying weights that mix known vector fields
  from noisy positional data: a piecewise-cubic path (FullFours, ByFours,
  full regression or projection) followed by piecewise-cubic trajectories
  (`getEstimatedTrajectories_OneShot()`), with BIC node selection and
  undersmoothing.
* `getEstimatedTrajectories_Full()` adds the node-selection variance from
  bootstrap replicates through the law of total variance, run in parallel on
  separate R processes (`cores`, `worker_setup`, `worker_globals`,
  `worker_recycle`); `refineEstimatedTrajectories_Full()` refits it on split
  regions without rerunning the bootstrap.
* Interval coverage and width, accuracy and visualization helpers for paths
  and trajectories.
* `RungeKutta()` simulates paths through trajectory-weighted fields, with
  optional `substeps` for fields that change quickly.

## Simulation studies

* `runSimulationStudy_RotationExpansion2D()`, `runSimulationStudy_Axis2D()`,
  `runSimulationStudy_Collinearity2D()` (isotropic and per-dimension noise),
  `runSimulationStudy_Continuity2D()` (data simulated with the gridded or the
  smooth analytic fields), `runSimulationStudy_ErrorProcess2D()`,
  `runSimulationStudy_Misspecification2D()`, `runSimulationStudy_MoreModels2D()`
  and `runSimulationStudy_Lorenz3D()`, each with a run script in
  `inst/simulations/`.
