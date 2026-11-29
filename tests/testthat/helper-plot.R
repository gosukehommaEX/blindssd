# Builds the gtable of a plot as printing does, with a null device, so that
# errors and warnings in the layers, scales and legends are found without
# drawing.
render_plot <- function(p) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  ggplot2::ggplotGrob(p)
}
