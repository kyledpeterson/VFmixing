
<!-- README.md is generated from README.Rmd. Please edit that file -->

# VFmixing

<!-- badges: start -->
<!-- badges: end -->

The goal of VFmixing is to provide methodology specifically designed to
mix vector fields given noisy positional data.

## Installation

You can install the development version of VFmixing from
[GitHub](https://github.com/) with any one of:

``` r
# install.packages("pak")
pak::pak("kyledpeterson/VFmixing")

# or, with remotes:
# install.packages("remotes")
remotes::install_github("kyledpeterson/VFmixing")
```

Or, from a local clone of the repository (run in its top folder):

``` r
# install.packages("devtools")
devtools::install()
```

## Example

This example shows how to use the main set of functions. Let’s look at
the noisy positional data from a particle moving through some unknown
vector field.

``` r
library(VFmixing)

Data <- VFmixing::ExData
visualizeData(Data)
```

<img src="man/figures/README-unnamed-chunk-2-1.png" width="100%" />

The key assumption for this method is that the true unknown vector field
is a linear combination of a set of simpler known vector fields at every
point in time. For this example, the set of mixing vector fields is a
rotational field and an expanding field. To use this set of vector
fields in the mixing process we construct the following function:

``` r
baseVectorFields
#> function (t, curPos) 
#> {
#>     f1 = c(curPos[2], -1 * curPos[1])/sqrt(sum(c(curPos[1], curPos[2])^2))
#>     f2 = c(curPos[1], curPos[2])/sqrt(sum(c(curPos[1], curPos[2])^2))
#>     matrix(c(f1, f2), nrow = 2, byrow = F)
#> }
#> <bytecode: 0x000001d5a600caf8>
#> <environment: namespace:VFmixing>
```

Now that the `baseVectorFields` function has been defined, we can begin
the mixing process. This is broken into two steps: Path and Trajectory.

### Step 1: Estimate the path

The first step estimates the path the particle took through the vector
field. We do this to get better estimates of both position and velocity,
which would otherwise be compromised extremely quickly with only a small
degree of error. The path is estimated with a cubic spline using
`getEstimatedPaths_FullFours()`.

The “FullFours” method works in two stages:

1.  The fast “ByFours” algorithm searches for the spline nodes. Each
    time a region is split, only the four neighboring segments are
    refit, so the search is extremely fast. By default, the number of
    nodes is chosen by BIC.
2.  A single full regression is then fit on the selected nodes. This
    gives stable estimates and an estimable covariance structure for the
    path.

The result is the speed of “ByFours” together with the covariance
structure needed for confidence intervals, random path draws, and the
“One-Shot” trajectory method below.

The criterion used to choose the nodes can be changed with
`Model_Selection_Type`. `"BIC"` (the default) and `"AIC"` are applied
directly to the “ByFours” candidates, so they stay fast. The
covariance-based criteria (`"BICVel"`, `"VarPos"`, `"VarVel"` and
`"VarPosVel"`) need a full regression on every candidate, so they are
slower. Every path method also takes a `patience` argument, which stops
the search once that many candidates in a row fail to improve the
criterion (see Step 2 for an example). It makes the biggest difference
with the slower criteria and with `getEstimatedPaths_FullRegression()`.

By default, every node search also *undersmooths*: it returns the
candidate with twice as many regions as the criterion selects (the “2x
BIC” rule, `undersmooth = TRUE`). The criterion balances fit against
complexity for the path’s positions, but the trajectories are estimated
from the path’s velocity, and at that level the velocity is biased: the
bias is small next to the positional noise, but large next to the
trajectories’ standard errors, so their intervals would undercover.
Twice the regions cuts that bias by roughly a factor of eight for a
modest increase in variance. With `patience`, the criterion’s choice is
fixed when patience runs out, and the search continues until it reaches
twice that many regions. Use `undersmooth = FALSE` for the criterion’s
own choice.

``` r
PathTime <- system.time(
  EstPath <- getEstimatedPaths_FullFours(Data = Data, nsplits = 100)
)
```

The run time, in seconds:

``` r
PathTime
#>    user  system elapsed 
#>    0.47    0.02    0.50
```

Because the “FullFours” path has a covariance structure, the plot can
show its uncertainty. By default these are 95% prediction intervals for
a new observation: the uncertainty in the fitted path plus the
observation noise (`P_Int = FALSE` shows a confidence interval for the
path itself instead). When both axes are positions, the shaded tube is
the joint 95% region for both coordinates, swept along the path:

``` r
visualizeEstPath(Data = Data, EstPath = EstPath, t_grid_size = 0.01,
                 x_var = 'X1', y_var = 'X2')
```

<img src="man/figures/README-unnamed-chunk-6-1.png" width="100%" />

With time on one axis, the interval is drawn as a band:

``` r
visualizeEstPath(Data = Data, EstPath = EstPath, t_grid_size = 0.01,
                 x_var = 't', y_var = 'X1')
```

<img src="man/figures/README-unnamed-chunk-7-1.png" width="100%" />

We can also check how well this uncertainty is calibrated.
`coverageRatePath()` uses the same 95% prediction intervals at each data
time and reports, for each dimension, the share of data points that fall
inside them.

``` r
PathCovRate = coverageRatePath(EstPath = EstPath, Data = Data, CL = 0.95)
PathCovRate
#> [1] 0.9441118 0.9620758
```

The coverage rates for X1 and X2 are 94.4% and 96.2%, near the nominal
95%.

The package includes the BIC version of this path
(`undersmooth = FALSE`) as `ExEstPath_FullFours`.

<details>
<summary>
Other path methods
</summary>

The package also provides the methods that “FullFours” is built from.
They are mainly useful for comparison:

- `getEstimatedPaths_ByFours()`: the node search on its own. Very fast,
  but without a covariance structure.
- `getEstimatedPaths_FullRegression()`: refits the full spline at every
  split. Has a covariance structure, but is much slower.
- `getEstimatedPaths_Projection()`: fits each region separately and
  projects onto the smooth spline space. Has a covariance structure, but
  estimates can be unstable for very complex data.

</details>

### Step 2: Estimate the trajectories

With the path of the particle estimated, we can move to the main event:
the trajectory step. We want to estimate the weight functions for each
mixing vector field. We call the weight functions the Trajectory of each
field. These are also estimated with cubic splines.

Because the “FullFours” path has a covariance structure, we can use the
“One-Shot” method. It uses the path covariance structure to transform
the path coefficients into the trajectory coefficients, which yields a
theoretical covariance structure for the trajectories under the
assumption that the mixing vector fields are relatively constant in a
small window defined by the path error. A faster alternative without a
covariance structure is `getEstimatedTrajectories_ByFours()`.

The trajectory node search undersmooths in the same way by default
(twice the regions BIC selects). A trajectory spline whose nodes don’t
line up with the truth’s can’t follow it exactly; the extra regions let
it bend between misplaced nodes.

If the positional error is low and the trajectories are complex, the
trajectory can be split further than the path supports: `refine = 2`
splits every selected trajectory region in half and refits
(`traj_refine` in `getEstimatedTrajectories_Full()`). It’s a heuristic
that reduces the bias left by misplaced nodes, at the cost of wider
intervals. Because refining happens after the node search,
`refineEstimatedTrajectories_Full()` can refine an existing full-method
fit, bootstrap included, without searching again.

``` r
TrajTime <- system.time(
  EstTraj <- getEstimatedTrajectories_OneShot(EstPath = EstPath, nsplits = 100,
                                              baseVectorFields = baseVectorFields)
)
```

The run time, in seconds:

``` r
TrajTime
#>    user  system elapsed 
#>    2.68    0.11    2.94
```

By default, every candidate up to `nsplits` is fit before the best one
is chosen. The `patience` argument stops the search once that many
candidates in a row have failed to improve the selection criterion. This
is much faster when the best model has few regions, but it can miss a
better model that would only appear after a long run without
improvement, so it is off by default.

``` r
PatienceTime <- system.time(
  EstTrajPatience <- getEstimatedTrajectories_OneShot(EstPath = EstPath, nsplits = 100,
                                                      baseVectorFields = baseVectorFields,
                                                      patience = 10)
)
```

``` r
PatienceTime
#>    user  system elapsed 
#>    0.11    0.00    0.12

# Same trajectory as the full search?
isTRUE(all.equal(EstTrajPatience$Traj, EstTraj$Traj))
#> [1] TRUE
```

``` r
TrueTraj <- VFmixing::ExTraj
visualizeEstTraj(EstTraj = EstTraj, TrueTraj = TrueTraj$Traj,
                 TrueTrajTimeSplits = TrueTraj$TimeSplits, EstPath = EstPath,
                 baseVectorFields = baseVectorFields, t_grid_size = 0.01,
                 CL = 0.95, Cos_Cutoff = 0.91)
```

<img src="man/figures/README-unnamed-chunk-13-1.png" width="100%" />

In the plot above, we can see our estimate of the trajectory (solid
line) next to the true trajectories used to construct the data (dashed
line). We can evaluate the method’s performance more formally using the
average squared distance between the estimated trajectories and the
truth, as well as the coverage rate of each trajectory’s 95% intervals.

``` r
AvgSqDist = cubicAvgSquareDist(EstCubic = EstTraj$Traj,
                               TrueCubic = TrueTraj$Traj,
                               EstTimeSplits = EstTraj$TimeSplits,
                               TrueTimeSplits = TrueTraj$TimeSplits,
                               lower_bound = min(EstTraj$TimeSplits),
                               upper_bound = max(EstTraj$TimeSplits))
AvgSqDist
#> [1] 0.0002711353

TrajCovRate = coverageRateTraj(EstTraj = EstTraj, TrueTraj = TrueTraj$Traj,
                               TrueTrajTimeSplits = TrueTraj$TimeSplits,
                               CL = 0.95)
TrajCovRate
#> [1] 1 1
```

The average squared distance is extremely small, and the coverage rates
for the two trajectories are 100% and 100%, at or above the nominal 95%.
For this example the intervals are, if anything, conservative.

### The full method, with the node-selection uncertainty

`getEstimatedTrajectories_Full()` runs both steps on the data in one
call (“FullFours” path, then “One-Shot” trajectories, both undersmoothed
by default). One-Shot’s covariance treats the selected nodes as fixed,
but they are chosen from the data, so they would vary from data set to
data set. With `bootstrap = TRUE`, that extra uncertainty is added
through the law of total variance:

$$\mathrm{Var}(\hat\beta) = \underbrace{E[\mathrm{Var}(\hat\beta \mid \text{nodes})]}_{\text{One-Shot's covariance}} + \underbrace{\mathrm{Var}(E[\hat\beta \mid \text{nodes}])}_{\text{node selection}}$$

One-Shot provides the first part. For the second, a residual bootstrap
reruns both node searches on `B` resampled data sets, then fits each
replicate’s nodes, without noise, to the fitted path. Each of those
fits, $m_b(t)$, is the conditional mean for that replicate’s nodes, and
the node-selection variance at each time is their sample variance,

$$V_{\text{sel}}(t) = \frac{1}{B - 1}\sum_{b=1}^{B}\big(m_b(t) - \bar m(t)\big)^2,$$

computed pointwise, with no projection onto the original nodes. The
interval at time $t$ is
$\hat\beta(t) \pm z\sqrt{s_w^2(t) + V_{\text{sel}}(t)}$, where
$s_w^2(t)$ comes from One-Shot’s covariance. The residuals are scaled by
$\sqrt{n/(n - p)}$ before resampling, so the replicates’ noise matches
the path’s variance estimate. Because the conditional means have no
noise in them, a small `B` (20 by default) is enough. The replicates are
independent, so `cores = 4` (say) runs them in parallel, with the same
result for any number of cores. On Windows the parallel workers use the
installed package and are given the global objects the vector field
function uses.

``` r
set.seed(1)
FullTime <- system.time(
  Fit <- getEstimatedTrajectories_Full(Data = Data, baseVectorFields = baseVectorFields,
                                       traj_nsplits = 100, bootstrap = TRUE, B = 20,
                                       quiet = TRUE)
)
```

The run time, in seconds, with 20 bootstrap replicates:

``` r
FullTime
#>    user  system elapsed 
#>    9.28    0.30   10.25
```

The returned trajectory keeps One-Shot’s covariance as `Cov` and carries
the conditional means as `SelectionMeans`, and the plotting, coverage
and width functions add the selection variance whenever those are
present. The pointwise pieces on a time grid are in
`Fit$Variance$Pointwise`:

``` r
head(Fit$Variance$Pointwise)
#>      t trajectory  var_within var_selection   var_total selection_share
#> 1 0.00          1 0.009726079  1.281299e-05 0.009738892    0.0013156517
#> 2 0.01          1 0.009121248  1.070437e-05 0.009131953    0.0011721887
#> 3 0.02          1 0.008547730  8.854484e-06 0.008556585    0.0010348152
#> 4 0.03          1 0.008004074  7.241778e-06 0.008011316    0.0009039436
#> 5 0.04          1 0.007488898  5.845938e-06 0.007494744    0.0007800050
#> 6 0.05          1 0.007000885  4.647831e-06 0.007005532    0.0006634516

# Average share of the trajectory variance that comes from the node selection
aggregate(selection_share ~ trajectory, data = Fit$Variance$Pointwise, FUN = mean)
#>   trajectory selection_share
#> 1          1      0.04842388
#> 2          2      0.08282772
```

Coverage of the true trajectories with One-Shot’s covariance alone, and
with the node-selection part added:

``` r
OneShotOnly <- Fit$EstTraj
OneShotOnly$SelectionMeans <- NULL

coverageRateTraj(OneShotOnly, TrueTraj$Traj, TrueTraj$TimeSplits, CL = 0.95)
#> [1] 1 1
coverageRateTraj(Fit$EstTraj, TrueTraj$Traj, TrueTraj$TimeSplits, CL = 0.95)
#> [1] 1 1
```

The estimates and their bands on a time grid, one data frame per
trajectory (`labels` names them; `visualizeEstTraj()` takes the same
`labels`):

``` r
Bands <- getTrajIntervals(Fit$EstTraj, t_grid_size = 0.1, labels = c("Field 1", "Field 2"))
head(Bands[["Field 1"]])
#>     t   estimate       lower      upper
#> 1 0.0 0.05405961 -0.13936105 0.24748027
#> 2 0.1 0.04065146 -0.09692964 0.17823256
#> 3 0.2 0.03038060 -0.06190789 0.12266908
#> 4 0.3 0.02276142 -0.03445314 0.07997597
#> 5 0.4 0.01796689 -0.01975179 0.05568557
#> 6 0.5 0.01488766 -0.02683829 0.05661361
```

``` r
visualizeEstTraj(EstTraj = Fit$EstTraj, TrueTraj = TrueTraj$Traj,
                 TrueTrajTimeSplits = TrueTraj$TimeSplits, EstPath = Fit$EstPath,
                 baseVectorFields = baseVectorFields, t_grid_size = 0.01,
                 CL = 0.95, Cos_Cutoff = 0.91)
```

<img src="man/figures/README-unnamed-chunk-20-1.png" width="100%" />

The selection part still conditions on the base vector fields evaluated
along the estimated path, so the error from the path position in those
evaluations is not included.

## Simulation studies

Each study is one self-contained function that runs one fully seeded
replicate and returns its data, fits and metrics. A matching script in
`inst/simulations/` runs seeds 1 to 100, saving one file per seed so a
run can be stopped and resumed, or split across machines by seed.

| Study | Vector fields | Settings | Variants |
|----|----|----|----|
| `runSimulationStudy_Axis2D()` | constant (0, 1) and (1, 0) | 3 error levels x 3 complexities | BIC, 2x BIC, 2x BIC + bootstrap, and 2x BIC + bootstrap + refine 2 / refine 10 |
| `runSimulationStudy_RotationExpansion2D()` | unit rotation and expansion | 3 error levels x 3 complexities | 2x BIC + bootstrap, 2x BIC + bootstrap + refine 2 |
| `runSimulationStudy_Lorenz3D()` | Lorenz field and two orthogonal companions | 3 error levels x 3 complexities | 2x BIC + bootstrap, 2x BIC + bootstrap + refine 2 |
| `runSimulationStudy_Collinearity2D()` | x-axis and a field at a random angle | low error, medium complexity | 2x BIC + bootstrap |
| `runSimulationStudy_MoreModels2D()` | rotation, expansion and a uniform current rotating in time at a random rate (3 fields in 2-D) | low error, low and medium complexity | 2x BIC + bootstrap |
| `runSimulationStudy_ErrorProcess2D()` | rotation and expansion, noisy velocity at a random SNR | low error, medium complexity | 2x BIC + bootstrap |
| `runSimulationStudy_Misspecification2D()` | data from rotation and expansion, fit with scaled versions | low error, medium complexity | 2x BIC + bootstrap |
| `runSimulationStudy_Continuity2D()` | random gridded fields, nearest / bilinear / bicubic; data simulated with the same fields or the smooth fields the grids sample, on grids of spacing 1, 0.5, 0.25 and 0.1; coverage of the true and the pseudo-true trajectories | low error, medium complexity, 3 continuities, 2 data sources, 4 grid spacings | 2x BIC + bootstrap |

Positional error is set by a signal-to-noise ratio, scaled to how far
each simulated drifter travels: each dimension’s noise variance is that
dimension’s variance along the true path divided by `error_snr` (low
1e8, medium 1e4, high 1e2 by default). Each result records the noise
standard deviation that gave (`error_sd`).

Every study allows up to 300 trajectory regions (`traj_nsplits`) and
takes a `traj_refine` argument (1 by default) that splits each selected
trajectory region before refitting.

The Axis study isolates the effect of each piece: the fields are
constant, so any undercoverage comes from the bias and the node
selection rather than from evaluating the fields along an estimated
path.

``` r
run <- runSimulationStudy_Axis2D(seed = 1, keep_fits = FALSE)
run$Results
```
