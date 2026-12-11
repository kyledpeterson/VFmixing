# The look shared by the package's plots: theme_bw with a crisp grey border, no
# minor grid lines, and the legend at the bottom. vertical_grid = FALSE drops the
# vertical grid lines (for time plots with vertical shading).
vfTheme = function(vertical_grid = TRUE){

  ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(panel.border = ggplot2::element_rect(color = "grey40", linewidth = 0.5),
                   panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major.x = if(vertical_grid) ggplot2::element_line(color = "grey92") else ggplot2::element_blank(),
                   legend.position = "bottom",
                   legend.box = "horizontal",
                   legend.title = ggplot2::element_text(face = "bold", size = 10),
                   legend.text = ggplot2::element_text(size = 9.5),
                   legend.key = ggplot2::element_rect(fill = "white", color = NA))
}

# The axis title for a data column: "Time (t)" for t, the column name otherwise.
axisLabel = function(var){
  if(var == "t") "Time (t)" else var
}
