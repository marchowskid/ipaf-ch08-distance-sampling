# Chapter 8.1. Four ways to record distance. Run from the repository root.
dir.create("results", showWarnings = FALSE)

# 1. Example data -----------------------------------------------------------
# Ship: 247 detections. Reconstruct the histogram of the reference figure,
# then simulate individual distances uniformly within each short interval.
# Split the 40-60 m display bin at 50 m to preserve the ship band totals.
set.seed(8101)
ship_edges <- c(0, 20, 40, 50, 60, seq(80, 300, by = 20))
ship_counts <- c(34, 28, 15, 14, 26, 33, 18, 21, 10, 9, 16, 6, 8, 7, 2, 0)
ship_dist <- unlist(Map(runif, ship_counts, head(ship_edges, -1),
                        tail(ship_edges, -1)), use.names = FALSE)
ship_breaks <- c(0, 50, 100, 200, 300)
display_breaks <- seq(0, 300, by = 20)

# Aircraft: a separate hypothetical survey. Edit these four counts to
# explore the effect of fewer or more detections in a particular band.
air_breaks <- c(44, 163, 432, 1000, 1500)
air_counts <- c(A = 62, B = 108, C = 80, D = 3)
unit_m <- 10
stopifnot(length(air_counts) + 1 == length(air_breaks),
          all(diff(air_breaks) > 0), all(air_counts >= 0),
          all(air_counts == round(air_counts)), sum(air_counts) > 0)

band_counts <- function(x, breaks) {
  tabulate(cut(x, breaks, include.lowest = TRUE, labels = FALSE),
           nbins = length(breaks) - 1L)
}
ship_display <- band_counts(ship_dist, display_breaks)
ship_bands <- band_counts(ship_dist, ship_breaks)
stopifnot(sum(ship_display) == length(ship_dist),
          sum(ship_bands) == length(ship_dist))

# 2. Half-normal fits -------------------------------------------------------
# g(x) = exp(-x^2 / (2*sigma^2)). Integrate g over [lower, upper].
# Upper-tail probabilities retain precision even for distant bands.
hn_area <- function(lower, upper, sigma) {
  sigma * sqrt(2 * pi) * (pnorm(lower / sigma, lower.tail = FALSE) -
                          pnorm(upper / sigma, lower.tail = FALSE))
}

# A: conditional likelihood for exact distances in the sampled strip.
fit_exact <- function(x, breaks) {
  left <- min(breaks)
  right <- max(breaks)
  neg_loglik <- function(log_sigma) {
    sigma <- exp(log_sigma)
    sum((x / sigma)^2) / 2 + length(x) * log(hn_area(left, right, sigma))
  }
  exp(optimize(neg_loglik, log(right * c(1/20, 20)))$minimum)
}

# C and D: multinomial conditional likelihood for interval counts.
# For aircraft, condition on [44, 1500] in original flight-line coordinates.
# The blind strip has no observations or fitted line. The scale of g cannot
# establish absolute detection probability there or at the first visible edge.
fit_bands <- function(counts, breaks) {
  used <- counts > 0
  neg_loglik <- function(log_sigma) {
    mass <- hn_area(head(breaks, -1), tail(breaks, -1), exp(log_sigma))
    p <- mass / sum(mass)
    -sum(counts[used] * log(p[used]))
  }
  exp(optimize(neg_loglik, log(max(breaks) * c(1/20, 20)))$minimum)
}
sigma_a <- fit_exact(ship_dist, ship_breaks)
sigma_c <- fit_bands(ship_bands, ship_breaks)
sigma_d <- fit_bands(air_counts, air_breaks)

# Convert the fitted shape to expected detections per 10 m, the unit of
# the bars. The integral of the plotted curve divided by 10 equals N.
fitted_height <- function(x, n, sigma, breaks) {
  unit_m * n * exp(-0.5 * (x / sigma)^2) /
    hn_area(min(breaks), max(breaks), sigma)
}

# 3. Plot ------------------------------------------------------------------
ink <- "#202020"
outline <- "#555555"
grid_colour <- "#DDDDDD"
ship_fill <- "#D5D5D5"
ship_band_fill <- "#BDBDBD"
air_fill <- "#BDBDBD"

draw_bars <- function(breaks, counts, fill) {
  height <- unit_m * counts / diff(breaks)
  rect(head(breaks, -1), 0, tail(breaks, -1), height,
       col = fill, border = outline, lwd = 0.75)
}
draw_curve <- function(n, sigma, breaks) {
  x <- seq(min(breaks), max(breaks), length.out = 600)
  lines(x, fitted_height(x, n, sigma, breaks), col = ink, lwd = 2.1)
}

draw_panel <- function(heading, xmax, ymax, xticks, yticks, y_label = FALSE) {
  plot.new()
  plot.window(xlim = c(0, xmax), ylim = c(0, ymax), xaxs = "i", yaxs = "i")
  abline(h = yticks[yticks > 0], col = grid_colour, lwd = 0.65)
  axis(1, at = xticks, labels = format(xticks, big.mark = ",", trim = TRUE),
       lwd = 0, lwd.ticks = 0.7)
  axis(2, at = yticks, las = 1, lwd = 0, lwd.ticks = 0)
  mtext("Perpendicular distance (m)", side = 1, line = 1.8, cex = 0.86)
  if (y_label) {
    mtext("Detected flocks per 10 m", side = 2, line = 2.35, cex = 0.86, las = 0)
  }
  mtext(heading, side = 3, line = 0.65, adj = 0, font = 2, cex = 1.03)
}
draw_figure <- function() {
  old <- par(no.readonly = TRUE)
  on.exit(par(old))
  par(mfrow = c(2, 2), oma = c(0.35, 0.65, 3.8, 0.9),
      mar = c(3.55, 3.5, 2.2, 0.8), mgp = c(2, 0.48, 0), tcl = -0.22,
      cex = 1, cex.axis = 0.88, col = ink, fg = outline, col.lab = ink,
      col.axis = ink, family = "sans", las = 1)

  ship_xticks <- seq(0, 300, by = 50)
  ship_yticks <- c(0, 5, 10, 15)
  draw_panel("A   Ship  ·  Continuous distances", 300, 18.5,
             ship_xticks, ship_yticks, y_label = TRUE)
  draw_bars(display_breaks, ship_display, ship_fill)
  draw_curve(length(ship_dist), sigma_a, ship_breaks)
  segments(0, 0, 300, 0, col = outline)

  draw_panel("B   Ship  ·  One fixed strip", 300, 18.5,
             ship_xticks, ship_yticks)
  strip_height <- unit_m * length(ship_dist) / diff(range(ship_breaks))
  rect(0, 0, 300, strip_height, col = "#F2F2F2", border = outline, lwd = 0.75)
  rect(0, 0, 300, strip_height, density = 19, angle = 60,
       col = "#CBCBCB", border = NA, lwd = 0.55)
  text(150, strip_height + 0.8, paste(length(ship_dist), "flocks in one strip"),
       cex = 0.91)

  draw_panel("C   Ship  ·  Four distance bands", 300, 18.5,
             ship_xticks, ship_yticks, y_label = TRUE)
  draw_bars(ship_breaks, ship_bands, ship_band_fill)
  draw_curve(sum(ship_bands), sigma_c, ship_breaks)
  text(head(ship_breaks, -1) + diff(ship_breaks)/2, 1.0,
       LETTERS[1:4], font = 2, cex = 0.9)

  # Separate scale for the aerial survey. Leave enough headroom if edited.
  air_peak <- max(unit_m * air_counts / diff(air_breaks),
                  fitted_height(min(air_breaks), sum(air_counts), sigma_d, air_breaks))
  air_top <- max(6.6, air_peak * 1.24)
  air_ticks <- pretty(c(0, air_top), n = 4)
  draw_panel("D   Aircraft  ·  Four distance bands", max(air_breaks), air_top,
             c(0, 250, 500, 1000, 1500), air_ticks[air_ticks <= air_top])
  blind_edge <- min(air_breaks)
  rect(0, 0, blind_edge, air_top, density = 20, angle = 50, col = "#797979",
       border = outline, lwd = 0.6)
  draw_bars(air_breaks, air_counts, air_fill)
  draw_curve(sum(air_counts), sigma_d, air_breaks)
  # A and B have room for labels inside; D's label sits above its low bar.
  mids <- head(air_breaks, -1) + diff(air_breaks) / 2
  text(mids, 0.075 * air_top, names(air_counts), font = 2, cex = 0.9)
  segments(260, 0.93 * air_top, blind_edge/2, 0.93 * air_top,
           col = outline, lwd = 0.7)
  points(blind_edge/2, 0.93 * air_top, pch = 16, cex = 0.38, col = outline)
  text(285, 0.93 * air_top, paste0("Blind strip (0–", blind_edge, " m)"),
       adj = 0, cex = 0.84)

  # Align the headings with the left plotting edge.
  mtext("Distances recorded for Long-tailed Duck flocks", side = 3,
        outer = TRUE, adj = 0, at = 0.062, line = 2.0, cex = 1.50, font = 2)
  mtext("Hypothetical surveys in Pomeranian Bay", side = 3,
        outer = TRUE, adj = 0, at = 0.062, line = 0.45, cex = 0.99)
}

# A vector PDF for print and a 400 dpi PNG for manuscripts.
write_figure <- function(file) {
  if (grepl("\\.pdf$", file)) {
    if (capabilities("cairo")) {
      cairo_pdf(file, width = 8.7, height = 5.85, pointsize = 10)
    } else {
      pdf(file, width = 8.7, height = 5.85, pointsize = 10,
          useDingbats = FALSE, encoding = "WinAnsi.enc")
    }
  } else {
    png(file, width = 8.7, height = 5.85, units = "in", res = 400,
        pointsize = 10, bg = "white")
  }
  on.exit(dev.off())
  draw_figure()
}

write_figure("results/distance-bands.pdf")
write_figure("results/distance-bands.png")
print(data.frame(band = names(air_counts), from_m = head(air_breaks, -1),
                 to_m = tail(air_breaks, -1), detections = unname(air_counts),
                 flocks_per_10m = round(unit_m * air_counts / diff(air_breaks), 2)),
      row.names = FALSE)
