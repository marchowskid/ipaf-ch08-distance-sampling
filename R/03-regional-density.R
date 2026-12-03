# Chapter 8.2. Run from the repository root. Base R only.
dir.create("results/regional", recursive=TRUE, showWarnings=FALSE)
segments <- read.csv("data/segments.csv")
flocks <- read.csv("data/flocks.csv")
grid <- read.csv("data/grid.csv")
counts <- read.csv("data/segment_counts.csv")
row <- match(flocks$segment_id, segments$segment_id)
stopifnot(!anyDuplicated(segments$segment_id), !anyDuplicated(flocks$flock_id),
          !anyNA(row), !anyDuplicated(grid$cell_id), all(grid$area_km2 > 0),
          all(flocks$species == "CLAHYE"), all(flocks$flock_size > 0),
          all(flocks$seen_o1 %in% 0:1),
          all(is.na(flocks$seen_o2) == (segments$side[row] == "R")),
          nrow(counts) == nrow(segments), !anyDuplicated(counts$segment_id),
          setequal(counts$segment_id, segments$segment_id))
flocks$line <- segments$transect_id[row]
primary <- subset(flocks, seen_o1 == 1)
trials <- subset(flocks, seen_o2 == 1) # all flocks recorded by left observer 2
stopifnot(nrow(primary) == sum(counts$primary_flocks),
          sum(primary$flock_size) == sum(counts$primary_birds))
w <- unique(segments$half_width_m)
stopifnot(length(w) == 1, all(flocks$distance_m >= 0 & flocks$distance_m <= w),
          all(abs(segments$strip_area_km2 - segments$length_km*w/1000) < 1e-7))
domain_area <- sum(grid$area_km2)
x <- primary$distance_m

# 1. Conditional likelihood of the primary observer's exact distances.
# h(0) = 1 defines the relative shape. The intercept of the absolute
# detection function cancels from this likelihood.
half_normal <- function(x, sigma) exp(-0.5 * (x / sigma)^2)
hn_integral <- function(sigma) sigma * sqrt(2*pi) * (pnorm(w/sigma) - 0.5)
fit_hn <- function(x) {
  nll <- function(log_sigma) {
    sigma <- exp(log_sigma)
    length(x)*log(hn_integral(sigma)) + sum(x^2)/(2*sigma^2)
  }
  fit <- optimize(nll, log(c(w/100, 10*w)), tol = 1e-8)
  list(sigma = exp(fit$minimum), nll = fit$objective)
}
hazard <- function(x, scale, shape) -expm1(-(x/scale)^(-shape))
hr_nll <- function(par) {
  h <- function(x) hazard(x, exp(par[1]), exp(par[2]))
  area <- integrate(h, 0, w, rel.tol = 1e-8)$value
  length(x)*log(area) - sum(log(h(x)))
}
hn <- fit_hn(x)
hr <- optim(log(c(median(x), 3)), hr_nll, method = "L-BFGS-B",
            lower = log(c(w/100, 0.25)), upper = log(c(10*w, 20)))
stopifnot(hr$convergence == 0)
hn_shape <- function(x) half_normal(x, hn$sigma)
hr_shape <- function(x) hazard(x, exp(hr$par[1]), exp(hr$par[2]))
int_hn <- hn_integral(hn$sigma)
int_hr <- integrate(hr_shape, 0, w)$value
comparison <- data.frame(model = c("Half-normal", "Hazard-rate"), parameters = c(1,2),
                         AIC = c(2*hn$nll + 2, 2*hr$value + 4))
comparison$delta_AIC <- comparison$AIC - min(comparison$AIC)
print(comparison, row.names = FALSE)

# 2. Histogram of detected flocks in equal 24 m bins, and empirical
# versus fitted cumulative probabilities. The model uses exact distances.
draw_diagnostics <- function() {
  pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
  pdf_device("results/regional/detection-diagnostics.pdf", width = 8.9, height = 4.25, pointsize = 10)
  on.exit(dev.off())
  par(mfrow = c(1,2), mar = c(4,4.2,2.4,1.3), mgp = c(2.4,0.65,0),
      las = 1, family = "sans", bty = "l", tcl = -0.22, fg = "#555555")
  xx <- seq(0, w, length.out = 700)
  bin_width <- 24
  bin <- hist(x, breaks = seq(0, w, by = bin_width), plot = FALSE)
  y <- bin$counts
  y_hn <- length(x)*bin_width*hn_shape(xx)/int_hn
  y_hr <- length(x)*bin_width*hr_shape(xx)/int_hr
  plot(c(0,w), c(0,1.15*max(y,y_hn,y_hr)), type = "n", xaxs = "i", yaxs = "i",
       xlab = "Perpendicular distance (m)", ylab = "Number of detected flocks")
  title("A   Primary-observer detections", adj = 0, cex.main = 1.04)
  rect(head(bin$breaks,-1), 0, tail(bin$breaks,-1), y,
       col = "#DDDDDD", border = "#888888", lwd = 0.7)
  lines(xx, y_hn, lwd = 2, col = "#141414")
  lines(xx, y_hr, lty = 2, lwd = 1.7, col = "#444444")
  legend("topright", c("Half-normal", "Hazard-rate"), col = c("#141414","#444444"),
         lty = 1:2, lwd = c(2,1.7), bty = "n", cex = 0.86)

  # P-P plot: fitted CDF at the ordered detections vs observed proportions.
  ordered <- sort(x)
  F_hn <- (pnorm(ordered/hn$sigma) - 0.5) / (pnorm(w/hn$sigma) - 0.5)
  F_hr <- vapply(ordered, function(d) integrate(hr_shape,0,d)$value, numeric(1))/int_hr
  plot(c(0,1),c(0,1),type="n",xaxs="i",yaxs="i",
       xlab="Fitted cumulative probability",ylab="Observed cumulative proportion")
  title("B   Cumulative fit", adj = 0, cex.main = 1.04)
  abline(0,1,col = "#aaaaaa",lwd = 1.0)
  lines(F_hn, ppoints(length(x)),col = "#141414",lwd=1.6)
  lines(F_hr, ppoints(length(x)),col = "#444444",lty=2,lwd=1.3)
  # First band boundary: fitted vs observed fraction of primary detections.
  first <- 91
  points((pnorm(first/hn$sigma)-0.5)/(pnorm(w/hn$sigma)-0.5),
         mean(x < first), pch=21, bg="white", cex=1.15)
  legend("bottomright", "91 m (half-normal)", pch=21, pt.bg="white",
         bty="n", cex=0.82)
}
draw_diagnostics()

# 3. Calibrate absolute detection. The simulated observers work independently
# conditional on distance. For a flock detected by observer 2, the success
# probability for observer 1 is q * h(x). Estimate q = g1(0) with the
# shape from primary detections. This is a two-step teaching estimator.
estimate_q <- function(trial, h) {
  prob_shape <- h(trial$distance_m)
  nll <- function(q) -sum(dbinom(trial$seen_o1, 1, q*prob_shape, log = TRUE))
  optimize(nll, c(0,1), tol=1e-8)$minimum
}

# 4. Density first, then abundance over the specified water domain.
# Both sides have identical primary-observer detection by construction.
# Size is independent of detection in the generator. Area already counts
# both sides via the individual side-segments. No extra factor of two.
line_ids <- unique(segments$transect_id)
line_lengths <- tapply(segments$length_km, segments$transect_id, sum)
length_total <- sum(line_lengths)
summarise_fit <- function(nflocks, nbirds, side_km, q, relative_width_m) {
  esw <- q * relative_width_m
  p <- esw / w
  density <- nbirds / (side_km * esw / 1000)
  c(encounter_flocks_per_side_km=nflocks/side_km, mean_flock_size=nbirds/nflocks,
    g1_zero=q, mean_p1=p, effective_width_m=esw, density_flocks_km2=nflocks/(side_km*esw/1000),
    density_birds_km2=density, abundance_birds=density*domain_area)
}
estimate <- summarise_fit(nrow(primary), sum(primary$flock_size), length_total,
                          estimate_q(trials,hn_shape), int_hn)
alternative <- summarise_fit(nrow(primary), sum(primary$flock_size), length_total,
                             estimate_q(trials,hr_shape), int_hr)
print(round(rbind(half_normal=estimate,hazard_rate=alternative),4))

# 5. Whole-transect bootstrap. Conditional on the chosen half-normal family,
# the 17 transects are treated as exchangeable sampling units. All segments,
# both sides, paired histories, distances and flock sizes travel together.
# The same transect may occur multiple times in one replicate.
primary_rows <- split(seq_len(nrow(primary)), factor(primary$line, levels=line_ids))
trial_rows <- split(seq_len(nrow(trials)), factor(trials$line, levels=line_ids))
one_boot <- function() {
  sample_lines <- sample(line_ids, length(line_ids), replace=TRUE)
  pri <- primary[unlist(primary_rows[sample_lines], use.names=FALSE),,drop=FALSE]
  tr <- trials[unlist(trial_rows[sample_lines], use.names=FALSE),,drop=FALSE]
  if (!nrow(pri) || !nrow(tr) || !any(tr$seen_o1 == 1))
    return(c(density_birds_km2=NA_real_, abundance_birds=NA_real_, fixed_detection_density=NA_real_))
  sigma <- fit_hn(pri$distance_m)$sigma
  q <- estimate_q(tr, function(x) half_normal(x,sigma))
  effort_km <- sum(line_lengths[sample_lines])
  bird_count <- sum(pri$flock_size)
  res <- summarise_fit(nrow(pri), bird_count, effort_km, q, hn_integral(sigma))
  # Conditional comparison on the same resampled lines. Do not subtract
  # interval widths to estimate a variance component.
  fixed <- bird_count / (effort_km * unname(estimate["effective_width_m"]) / 1000)
  c(res[c("density_birds_km2","abundance_birds")], fixed_detection_density = fixed)
}
set.seed(8202)
boot <- replicate(1999, one_boot())
stopifnot(all(is.finite(boot)))
ci <- t(apply(boot,1,quantile,probs=c(0.025,0.975)))
print(round(ci,2))
cat("Transects:",length(line_ids),"; side-segments:",nrow(segments),
    "; zero primary counts:",sum(counts$primary_flocks==0),"\n")
cat("Primary distance-band frequencies:\n")
print(table(primary$band))
cat("Primary flocks:", nrow(primary), "; birds:", sum(primary$flock_size),
    "; pooled side-km:", length_total, "\n")
cat("Of", nrow(trials), "left-side observer-2 detections, also seen by observer 1:",
    sum(trials$seen_o1), "\n")
cat("Nominal searched area (km^2):",sum(segments$strip_area_km2),
    "; domain area (km^2):",domain_area,"\n")

out <- "results/regional"
write.csv(comparison, file.path(out, "detection-models.csv"), row.names=FALSE)
write.csv(data.frame(parameter=names(estimate), half_normal=unname(estimate),
                     hazard_rate=unname(alternative)), file.path(out, "estimates.csv"), row.names=FALSE)
values <- c(estimate["density_birds_km2"], estimate["abundance_birds"], estimate["density_birds_km2"])
se <- apply(boot, 1, sd)
intervals <- data.frame(quantity=rownames(ci), estimate=unname(values), se=unname(se),
                        cv=unname(se / values), lower_95=ci[,1], upper_95=ci[,2])
write.csv(intervals, file.path(out, "bootstrap.csv"), row.names=FALSE)
raw_summary <- data.frame(transects=length(line_ids), side_segments=nrow(segments),
  primary_zero_segments=sum(counts$primary_flocks==0), unique_flocks=nrow(flocks),
  primary_flocks=nrow(primary), primary_birds=sum(primary$flock_size), side_km=length_total,
  nominal_km2=sum(segments$strip_area_km2), water_domain_km2=domain_area,
  raw_birds_km2=sum(primary$flock_size)/sum(segments$strip_area_km2))
write.csv(raw_summary, file.path(out, "raw-summary.csv"), row.names=FALSE)
