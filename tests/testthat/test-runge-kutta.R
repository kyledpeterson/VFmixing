# The implementation before `substeps` was added, kept to check the default is unchanged
old_runge_kutta = function(startTime, startPos, baseVectorFields, TrajList, TrajTimeSplits, endTime, t_step = 0.01){
  n_dim = length(startPos)
  t_sim = seq(startTime, endTime, t_step)
  pos_sim = matrix(startPos, nrow = 1, byrow = T)
  for(i in 1:(length(t_sim)-1)){
    cur_t = t_sim[i]
    cur_pos = pos_sim[i,]
    k1 = TrajWeightedBaseVectorFields(cur_t, cur_pos, baseVectorFields, TrajList, TrajTimeSplits)
    k2 = TrajWeightedBaseVectorFields(cur_t + 0.5*t_step, cur_pos + t_step*0.5*k1, baseVectorFields, TrajList, TrajTimeSplits)
    k3 = TrajWeightedBaseVectorFields(cur_t + 0.5*t_step, cur_pos + t_step*0.5*k2, baseVectorFields, TrajList, TrajTimeSplits)
    k4 = TrajWeightedBaseVectorFields(cur_t + t_step, cur_pos + t_step*k3, baseVectorFields, TrajList, TrajTimeSplits)
    pos_sim = rbind(pos_sim, cur_pos + t_step*(k1+2*k2+2*k3+k4)/6)
  }
  full_sim = data.frame(cbind(t_sim, pos_sim))
  names(full_sim) = c('t', stringr::str_c('X', 1:n_dim))
  full_sim
}

test_that("one substep reproduces the original Runge-Kutta exactly", {
  new = RungeKutta(0, c(1, 1), baseVectorFields, ExTraj$Traj, ExTraj$TimeSplits, 5, 0.01)
  old = old_runge_kutta(0, c(1, 1), baseVectorFields, ExTraj$Traj, ExTraj$TimeSplits, 5, 0.01)
  expect_identical(new, old)
})

test_that("substeps return the same time grid and integrate more accurately", {
  # a field that changes over distances much shorter than one step moves
  wiggly = function(t, p){matrix(c(1, 0, cos(p[1]/0.01), sin(p[2]/0.01)), 2)}
  traj = list(matrix(c(0, 0, 0, 0, 0, 0, 1, 0.5), 2))   # constant weights 1 and 0.5 (Beta4 is the intercept)
  splits = c(0, 1)

  coarse = RungeKutta(0, c(0.3, 0.2), wiggly, traj, splits, 1, 0.01)
  sub = RungeKutta(0, c(0.3, 0.2), wiggly, traj, splits, 1, 0.01, substeps = 20)
  fine = RungeKutta(0, c(0.3, 0.2), wiggly, traj, splits, 1, 0.01/80)
  fine = fine[match(round(sub$t, 8), round(fine$t, 8)), ]

  expect_equal(sub$t, coarse$t)
  expect_named(sub, c("t", "X1", "X2"))
  err = function(a){max(abs(as.matrix(a[, -1]) - as.matrix(fine[, -1])))}
  expect_lt(err(sub), 1e-7)
  expect_gt(err(coarse), 100*err(sub))
})

test_that("substeps must be a positive whole number", {
  expect_error(RungeKutta(0, c(1, 1), baseVectorFields, ExTraj$Traj, ExTraj$TimeSplits, 1, 0.01, substeps = 0), "substeps")
  expect_error(RungeKutta(0, c(1, 1), baseVectorFields, ExTraj$Traj, ExTraj$TimeSplits, 1, 0.01, substeps = 1.5), "substeps")
})
