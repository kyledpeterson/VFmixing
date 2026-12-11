# VFmixing (development version)

* `visualizeEstTraj()` has a cleaner look: dark red and dark blue curves
  (or your own `colors`), a dashed reference line at 1 (`reference_line`),
  grey shading only where the fields are close to collinear, a legend at the
  bottom that lists each trajectory once, and no gaps at the plot edges.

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
