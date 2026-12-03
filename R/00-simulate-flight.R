# Optional. Rebuild only the two synthetic tables, keeping the supplied originals.
dir.create("results/simulation", recursive=TRUE, showWarnings=FALSE)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(8203)
segments <- read.csv("data/segments.csv")
rates <- read.csv("data/simulation/encounter_rates.csv")
sizes <- read.csv("data/simulation/flock_sizes.csv")
rates <- rates$expected_primary_flocks_per_side_km[match(segments$segment_id, rates$segment_id)]
stopifnot(!anyNA(rates), all(segments$half_width_m == 432))

# Distance is measured from the actual flight line. Only in this simulated
# observation protocol the trackline is observable. No diving correction.
w <- 432
# Observer 1 on each side has the same detection curve in this exercise.
# Observer 2 is active on the left only. Detections are independent given x.
p1_zero <- 0.81
p2_zero <- 0.72
sigma1 <- 88
sigma2 <- 104
mean_p1 <- p1_zero * sigma1 * sqrt(2 * pi) * (pnorm(w/sigma1) - 0.5) / w
n_available <- rpois(nrow(segments), segments$length_km * rates / mean_p1)
i <- rep(seq_len(nrow(segments)), n_available)
x <- runif(length(i), 0, w)
size <- sample(sizes$flock_size, length(i), replace = TRUE, prob = sizes$frequency)
seen1 <- rbinom(length(i), 1, p1_zero * exp(-0.5 * (x/sigma1)^2))
paired <- segments$double_observer[i] == 1
seen2 <- rep(NA_integer_, length(i))
seen2[paired] <- rbinom(sum(paired), 1, p2_zero * exp(-0.5 * (x[paired]/sigma2)^2))
observed <- seen1 == 1 | (paired & seen2 == 1)
j <- i[observed]
x <- round(x[observed], 2)
flocks <- data.frame(
  flock_id = sprintf("F%04d", seq_along(x)),
  segment_id = segments$segment_id[j],
  species = "CLAHYE",
  flock_size = size[observed],
  distance_m = x,
  band = cut(x, c(0, 91, 163, 260, 432), labels = c("A1", "A2", "B1", "B2"),
             right = FALSE, include.lowest = TRUE),
  seen_o1 = seen1[observed], seen_o2 = seen2[observed]
)
# Unseen flocks (00) are deliberately absent. Blank seen_o2 = no observer 2.
write.csv(flocks, "results/simulation/flocks.csv", row.names = FALSE, na = "")
primary <- flocks$seen_o1 == 1
tally <- function(which_rows, weights) {
  sums <- tapply(weights[which_rows], flocks$segment_id[which_rows], sum)
  result <- as.integer(sums[match(segments$segment_id, names(sums))])
  replace(result, is.na(result), 0L)
}
counts <- data.frame(segment_id = segments$segment_id,
  primary_flocks = tally(primary, rep(1L, nrow(flocks))),
  primary_birds = tally(primary, flocks$flock_size),
  unique_flocks = tally(rep(TRUE, nrow(flocks)), rep(1L, nrow(flocks))),
  unique_birds = tally(rep(TRUE, nrow(flocks)), flocks$flock_size))
write.csv(counts, "results/simulation/segment_counts.csv", row.names = FALSE)

stopifnot(!anyDuplicated(flocks$flock_id), !anyNA(flocks$band),
          all(flocks$segment_id %in% segments$segment_id),
          sum(counts$unique_flocks) == nrow(flocks),
          sum(counts$primary_birds) == sum(flocks$flock_size[primary]))
