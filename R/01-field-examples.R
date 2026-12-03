# Section 8.1. Independent worked examples, separate from the simulated flight.
dir.create("results/field", recursive=TRUE, showWarnings=FALSE)
# Set distances from eye to ruler and from the surface to eye, in metres.
eye_to_ruler <- 0.67
eye_height <- 1.65 + 3.70
boundary <- c(50, 100, 200, 300, 1000)
horizon <- 3838 * sqrt(eye_height)
mark_cm <- 100 * eye_to_ruler * eye_height * (horizon - boundary) /
  (eye_height^2 + boundary * horizon)
write.csv(data.frame(boundary_m=boundary, mark_below_horizon_cm=mark_cm),
          "results/field/ruler-marks.csv", row.names=FALSE)

# Two independent observers looking at the same example band. Each flock is
# matched once. Assume constant observer-specific perception within this band.
both <- 24
only_1 <- 12
only_2 <- 8
p1 <- both / (both + only_2)
p2 <- both / (both + only_1)
p_either <- 1 - (1 - p1) * (1 - p2)
n_available <- (both + only_1) * (both + only_2) / both
write.csv(data.frame(both, only_1, only_2, p1, p2, p_either, n_available),
          "results/field/paired-band-example.csv", row.names=FALSE)
