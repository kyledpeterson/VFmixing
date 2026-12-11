#' visualizeEstTraj
#'
#' @description
#' Plots the estimated trajectories with their pointwise confidence bands (from
#' [getTrajIntervals()]), optionally with the true trajectories (dashed) and with
#' the times shaded grey where the base vector fields are close to collinear. A
#' dashed grey line marks `reference_line` (1 by default: a field at its given
#' strength).
#'
#' @param EstTraj an EstimatedTrajectory object.
#' @param TrueTraj a list of numeric matrices. The list of coefficient matrices of a true trajectory. Not required.
#' @param TrueTrajTimeSplits a numeric vector. The nodes of the true trajectory in addition with the starting and ending
#' time. Needed with TrueTraj.
#' @param EstPath an EstimatedPath object, the path used to estimate the trajectories. Not required: with
#' `baseVectorFields`, it is used to shade the times where the fields along the path are close to collinear.
#' @param baseVectorFields a baseVectorFieldFunction. Not required: see `EstPath`.
#' @param t_grid_size a positive numeric scalar. The time grid size of the plotting.
#' @param CL a real number between 0 and 1. The confidence level of the intervals to plot. Only used if EstTraj has a
#' covariance structure (OneShot). The bands are confidence intervals from the trajectory coefficient covariance,
#' plus the node-selection variance if EstTraj comes from [getEstimatedTrajectories_Full()] with the bootstrap. There
#' is no prediction interval: the trajectories are never observed directly.
#' @param Cos_Cutoff a real number between 0 and 1. The cosine value to determine the cutoff for when vector fields
#' are too colinear. Only used with `EstPath` and `baseVectorFields`.
#' @param labels NULL or a character vector with one name per trajectory, shown in the legend. NULL gives
#' "Trajectory1", "Trajectory2", ...
#' @param colors NULL or a character vector of colors, one per trajectory (named by the labels, or in their order).
#' NULL gives dark red and dark blue for the first two trajectories, then other distinct colors.
#' @param reference_line NULL or a number. The height of the dashed reference line; NULL leaves it out.
#'
#' @returns a ggplot2 object.
#' @export
#'
#' @examples
#' visualizeEstTraj(EstTraj = ExEstTraj_OneShot, t_grid_size = 0.05, labels = c("Field A", "Field B"))
#'
#' # With the truth and the collinearity shading
#' # visualizeEstTraj(EstTraj = ExEstTraj_OneShot, TrueTraj = ExTraj$Traj,
#' #                  TrueTrajTimeSplits = ExTraj$TimeSplits,
#' #                  EstPath = ExEstPath_FullFours,
#' #                  baseVectorFields = baseVectorFields, t_grid_size = 0.01,
#' #                  Cos_Cutoff = 0.91)
#'
visualizeEstTraj = function(EstTraj, TrueTraj = NULL, TrueTrajTimeSplits = NULL, EstPath = NULL, baseVectorFields = NULL,
                            t_grid_size = 0.01, CL = 0.95, Cos_Cutoff = 0.91, labels = NULL, colors = NULL,
                            reference_line = 1){

  n_models = nrow(EstTraj$Traj[[1]])
  labels = trajLabels(labels, n_models)
  trajectory_colors = trajColors(colors, labels)

  if(!is.null(TrueTraj) && is.null(TrueTrajTimeSplits)){
    stop("TrueTrajTimeSplits is needed with TrueTraj.", call. = FALSE)
  }
  if(!is.null(reference_line) && (length(reference_line) != 1 || !is.numeric(reference_line) || !is.finite(reference_line))){
    stop("reference_line must be NULL or a single number.", call. = FALSE)
  }

  shade_angles = !is.null(EstPath) && !is.null(baseVectorFields)

  # The estimates and bands (the same values getTrajIntervals() returns)
  intervals = getTrajIntervals(EstTraj, t_grid_size = t_grid_size, CL = CL, labels = labels)
  t_seq = intervals[[1]]$t

  Full_EstTraj_df = do.call(rbind, lapply(labels, function(label){
    d = intervals[[label]]
    # No covariance: a zero-width band at the estimate
    no_band = is.na(d$lower)
    d$lower[no_band] = d$estimate[no_band]
    d$upper[no_band] = d$estimate[no_band]
    data.frame(t = d$t, Trajectory = d$estimate, upper = d$upper, lower = d$lower, Model = label)
  }))
  Full_EstTraj_df$Model = factor(Full_EstTraj_df$Model, levels = labels)

  plot = ggplot2::ggplot()
  shade_fill = NULL

  # Layers from back to front: shading, reference line, bands, estimates, truth
  if(shade_angles){

    # The largest |cos(angle)| between any two fields along the estimated path
    positions = getEstPathPosition(t_seq, EstPath)
    max_cos = vapply(seq_along(t_seq), function(i){
      BaseVel = baseVectorFields(t_seq[i], positions[i, ])
      if(n_models < 2){
        return(0)
      }
      pairs = utils::combn(n_models, 2)
      max(apply(pairs, 2, function(p){
        abs(sum(BaseVel[, p[1]]*BaseVel[, p[2]]))/(sqrt(sum(BaseVel[, p[1]]^2))*sqrt(sum(BaseVel[, p[2]]^2)))
      }))
    }, numeric(1))

    # One grey rectangle per run of grid steps where the fields are close to
    # collinear (each step reaching to the next grid time); the rest stays white
    angle_label = stringr::str_c("Cos(", "\U03B8", ") > ", round(Cos_Cutoff, 2))
    runs = rle(max_cos[-length(max_cos)] >= Cos_Cutoff)
    ends = cumsum(runs$lengths)
    starts = ends - runs$lengths + 1
    shade_df = data.frame(xmin = t_seq[starts[runs$values]], xmax = t_seq[ends[runs$values] + 1])

    if(nrow(shade_df) > 0){
      shade_df$Angle = angle_label
      shade_fill = stats::setNames("grey88", angle_label)
      plot = plot +
        ggplot2::geom_rect(data = shade_df, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = Angle),
                           alpha = 0.6)
    }
  }

  if(!is.null(reference_line)){
    plot = plot + ggplot2::geom_hline(yintercept = reference_line, linetype = "dashed", color = "grey35", linewidth = 0.5)
  }

  # The bands take their trajectory's color with no legend of their own, so the
  # fill legend only shows the shading and the Model legend the curves
  plot = plot +
    ggplot2::geom_ribbon(data = Full_EstTraj_df, ggplot2::aes(x = t, ymin = lower, ymax = upper, fill = Model),
                         alpha = 0.5, show.legend = FALSE) +
    ggplot2::geom_path(data = Full_EstTraj_df, ggplot2::aes(x = t, y = Trajectory, color = Model), linetype = "solid") +
    ggplot2::scale_fill_manual(name = "Model Angle", values = c(trajectory_colors, shade_fill),
                               breaks = names(shade_fill), guide = if(is.null(shade_fill)) "none" else ggplot2::guide_legend(order = 1))

  if(!is.null(TrueTraj)){
    true_values = evaluateTrajAt(t_seq, list(Traj = TrueTraj, TimeSplits = TrueTrajTimeSplits))
    Full_TrueTraj_df = do.call(rbind, lapply(seq_len(n_models), function(m){
      data.frame(t = t_seq, Trajectory = true_values[, m], Model = labels[m])
    }))
    Full_TrueTraj_df$Model = factor(Full_TrueTraj_df$Model, levels = labels)
    plot = plot + ggplot2::geom_path(data = Full_TrueTraj_df, ggplot2::aes(x = t, y = Trajectory, color = Model), linetype = "dashed")
  }

  plot +
    ggplot2::scale_color_manual(name = "Model", values = trajectory_colors, guide = ggplot2::guide_legend(order = 2)) +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::labs(x = "Time (t)", y = "Trajectory Value") +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(panel.border = ggplot2::element_rect(color = "grey40", linewidth = 0.5),
                   panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major.x = ggplot2::element_blank(),
                   legend.position = "bottom",
                   legend.box = "horizontal",
                   legend.title = ggplot2::element_text(face = "bold", size = 10),
                   legend.text = ggplot2::element_text(size = 9.5),
                   legend.key = ggplot2::element_rect(fill = "white", color = NA))

}

# One color per trajectory, named by the labels: the given colors (named by the
# labels or in their order), or dark red and dark blue, then other distinct colors.
trajColors = function(colors, labels){

  n = length(labels)

  if(is.null(colors)){
    palette = c("#B2182B", "#2166AC", "#4DAF4A", "#984EA3", "#FF7F00", "#A65628", "#F781BF", "#999999")
    if(n > length(palette)){
      palette = grDevices::colorRampPalette(palette)(n)
    }
    return(stats::setNames(palette[seq_len(n)], labels))
  }

  if(!is.character(colors) || length(colors) != n){
    stop("colors must be NULL or a character vector with one color per trajectory.", call. = FALSE)
  }
  if(!is.null(names(colors))){
    if(!setequal(names(colors), labels)){
      stop("Named colors must be named by the trajectory labels.", call. = FALSE)
    }
    return(colors[labels])
  }

  stats::setNames(colors, labels)
}
