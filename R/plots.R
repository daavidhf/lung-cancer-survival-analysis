library(ggplot2)

ARM_COLORS <- c(Atezolizumab = "#257de0", Docetaxel = "#f47230")

theme_trial <- function() {
  theme_minimal(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(colour = "#e7e7e7", linewidth = 0.3),
      axis.text = element_text(colour = "#666666"),
      axis.title = element_text(colour = "#666666"),
      strip.text = element_text(colour = "#191919", face = "bold", hjust = 0),
      plot.title = element_text(colour = "#191919", face = "bold"),
      plot.subtitle = element_text(colour = "#666666"),
      plot.title.position = "plot",
      legend.position = "top",
      legend.justification = "left",
      legend.title = element_blank()
    )
}

# Step curves with pointwise 95% confidence bands.
# `curves` needs: time, estimate, lower, upper, treat, panel.
plot_curves <- function(curves, title, subtitle, y_label, max_time = 24) {
  # Close the band at each step so that it follows the curve
  bands <- do.call(rbind, lapply(
    split(curves, list(curves$treat, curves$panel), drop = TRUE),
    function(d) {
      d <- d[order(d$time), ]
      n <- nrow(d)
      steps <- d[rep(seq_len(n), each = 2)[-2 * n], ]
      steps$time <- d$time[rep(seq_len(n), each = 2)[-1]]
      steps
    }
  ))
  ggplot(curves, aes(time, estimate, colour = treat)) +
    geom_ribbon(data = bands, aes(ymin = lower, ymax = upper, fill = treat),
                alpha = 0.15, colour = NA) +
    geom_step(linewidth = 0.8) +
    facet_wrap(~panel) +
    scale_colour_manual(values = ARM_COLORS) +
    scale_fill_manual(values = ARM_COLORS) +
    scale_x_continuous(breaks = seq(0, max_time, 6)) +
    scale_y_continuous(labels = function(x) paste0(100 * x, "%")) +
    coord_cartesian(xlim = c(0, max_time), ylim = c(0, 1), expand = FALSE) +
    labs(title = title, subtitle = subtitle, x = "Months since randomization", y = y_label) +
    theme_trial() +
    theme(panel.spacing = unit(1.4, "lines"), plot.margin = margin(8, 14, 8, 8))
}
