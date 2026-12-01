#' 4th-Order Runge-Kutta Method
#'
#' @param startTime a numeric scalar.
#' @param startPos a numeric vector.
#' @param baseVectorFields a baseVectorField function.
#' @param TrajList a list of numeric matrices. The list of coefficient matrices of the EstimatedTrajectory object.
#' @param TrajTimeSplits a numeric vector. The nodes of the EstimatedTrajectory object in addition with the starting and ending time.
#' @param endTime a numeric scalar.
#' @param t_step a positive numeric scalar. The time grid size of the returned path.
#' @param substeps a positive whole number. The number of Runge-Kutta steps taken per `t_step`, each of length
#' `t_step/substeps`; only the positions at the `t_step` grid are returned. Use more than 1 when the vector fields
#' change over distances shorter than the path moves in one `t_step`. The default, 1, steps once per `t_step`.
#'
#' @returns a data frame. Each row is a time and position of the path through the trajectory-weighted vector field.
#' @export
#'
#' @examples
#' RungeKutta(startTime = 0, startPos = c(1,1),
#'            baseVectorFields = baseVectorFields,
#'            TrajList = ExTraj$Traj, TrajTimeSplits = ExTraj$TimeSplits,
#'            endTime = 5, t_step = 0.01)
#'
RungeKutta = function(startTime, startPos, baseVectorFields, TrajList, TrajTimeSplits, endTime, t_step = 0.01, substeps = 1){

  if(length(substeps) != 1 || !is.numeric(substeps) || substeps < 1 || substeps != round(substeps)){
    stop("substeps must be a positive whole number.", call. = FALSE)
  }

  n_dim = length(startPos)

  t_sim = seq(startTime, endTime, t_step)
  h = t_step/substeps

  velocity = function(t, pos){
    TrajWeightedBaseVectorFields(t, pos, baseVectorFields, TrajList, TrajTimeSplits)
  }

  pos_sim = matrix(NA_real_, nrow = length(t_sim), ncol = n_dim)
  pos_sim[1, ] = startPos
  cur_pos = pos_sim[1, ]

  for(i in seq_len(length(t_sim) - 1)){

    for(j in seq_len(substeps)){

      cur_t = if(j == 1) t_sim[i] else t_sim[i] + (j - 1)*h

      k1 = velocity(cur_t, cur_pos)
      k2 = velocity(cur_t + 0.5*h, cur_pos + h*0.5*k1)
      k3 = velocity(cur_t + 0.5*h, cur_pos + h*0.5*k2)
      k4 = velocity(cur_t + h, cur_pos + h*k3)

      cur_pos = cur_pos + h*(k1 + 2*k2 + 2*k3 + k4)/6

    }

    pos_sim[i + 1, ] = cur_pos

  }

  full_sim = data.frame(cbind(t_sim, pos_sim))

  names(full_sim) = c('t', stringr::str_c('X', 1:n_dim))

  full_sim
}
