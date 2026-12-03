# Chapter 8.3. Run from the repository root. Requires mgcv and sf.
library(mgcv)

out <- "results/spatial"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
effort <- read.csv("data/segments.csv")
counts <- read.csv("data/segment_counts.csv")
flocks <- read.csv("data/flocks.csv")
grid <- read.csv("data/grid.csv")
stopifnot(!anyDuplicated(effort$segment_id), !anyDuplicated(counts$segment_id),
          setequal(effort$segment_id, counts$segment_id), !anyDuplicated(flocks$flock_id),
          all(flocks$segment_id %in% effort$segment_id), all(flocks$species == "CLAHYE"),
          !anyDuplicated(grid$cell_id), all(grid$area_km2 > 0))
seg <- merge(effort, counts[c("segment_id", "primary_birds")], by = "segment_id")
stopifnot(all(complete.cases(seg)),
          all(complete.cases(grid)), all(seg$strip_area_km2 > 0))
flocks$line <- seg$transect_id[match(flocks$segment_id, seg$segment_id)]
stopifnot(sum(seg$primary_birds) == sum(flocks$flock_size[flocks$seen_o1 == 1]))
seg$east_km <- seg$e_m / 1000
seg$north_km <- seg$n_m / 1000
grid$east_km <- grid$e_m / 1000
grid$north_km <- grid$n_m / 1000
grid$effective_area <- 1  # Unit-area predictions are birds per square kilometre.
A <- sum(grid$area_km2)
w <- unique(seg$half_width_m)
stopifnot(length(w) == 1)

# Same fitted half-normal shape and paired-observer calibration as in 8.2.
# Refit on training lines in each fold. The absolute scale is shared by the
# primary observers on both sides; no further correction is applied to the grid.
mean_detection <- function(records) {
  x <- records$distance_m[records$seen_o1 == 1]
  int <- function(sigma) sigma * sqrt(2*pi) * (pnorm(w/sigma) - 0.5)
  hn_loss <- function(log_s) {
    sigma <- exp(log_s)
    length(x)*log(int(sigma)) + sum(x^2)/(2*sigma^2)
  }
  sigma <- exp(optimize(hn_loss, log(c(w/100, 10*w)), tol = 1e-8)$minimum)
  pairs <- subset(records, seen_o2 == 1)
  shape <- exp(-0.5*(pairs$distance_m/sigma)^2)
  mr_loss <- function(q) -sum(dbinom(pairs$seen_o1, 1, q*shape, log = TRUE))
  q <- optimize(mr_loss, c(0, 1), tol = 1e-8)$minimum
  q*int(sigma)/w
}

forms <- list(
  Constant = primary_birds ~ offset(log(effective_area)),
  Depth = primary_birds ~ s(depth_m, k = 5) + offset(log(effective_area)),
  Location = primary_birds ~ s(east_km, north_km, k = 18) + offset(log(effective_area)),
  Location_depth = primary_birds ~ s(east_km, north_km, k = 18) + s(depth_m, k = 5) +
    offset(log(effective_area))
)
fit_model <- function(formula, dat) {
  gam(formula, data = dat, family = tw(link = "log"), method = "REML")
}
predict_density <- function(model) as.numeric(predict(model, grid, type = "response"))
p <- mean_detection(flocks)
seg$effective_area <- seg$strip_area_km2*p
models <- lapply(forms, fit_model, dat = seg)
density_regional <- sum(seg$primary_birds)/sum(seg$effective_area)

# Leave out one entire transect at a time: both sides and all its segments.
# Use the same Tweedie unit deviance (power 1.5) for every candidate, even
# though the family power and dispersion are refitted in every training set.
unit_deviance <- function(y, mu) 4*(sqrt(y) - sqrt(mu))^2/sqrt(mu)
ids <- unique(seg$transect_id)
folds <- vector("list", length(ids))
for (i in seq_along(ids)) {
  id <- ids[i]
  training <- seg[seg$transect_id != id, ]
  testing <- seg[seg$transect_id == id, ]
  p_fold <- mean_detection(flocks[flocks$line != id, ])
  training$effective_area <- training$strip_area_km2*p_fold
  testing$effective_area <- testing$strip_area_km2*p_fold
  regional <- sum(training$primary_birds)/sum(training$effective_area)*A
  folds[[i]] <- do.call(rbind, lapply(names(forms), function(name) {
    m <- fit_model(forms[[name]], training)
    pred <- predict(m, testing, type = "response")
    data.frame(line = id, model = name, n_test = nrow(testing),
               loss = sum(unit_deviance(testing$primary_birds, pred)),
               regional = regional, spatial = sum(grid$area_km2*predict_density(m)))
  }))
}
folds <- do.call(rbind, folds)
comparison <- data.frame(
  model = names(models),
  mean_holdout_deviance = vapply(names(models), function(name) {
    scores <- folds[folds$model == name, ]
    sum(scores$loss)/sum(scores$n_test)
  }, numeric(1)),
  AIC = vapply(models, AIC, numeric(1)),
  deviance_explained = vapply(models, function(m) summary(m)$dev.expl, numeric(1)),
  abundance = vapply(models, function(m) sum(grid$area_km2*predict_density(m)), numeric(1))
)
winner <- comparison$model[which.min(comparison$mean_holdout_deviance)]
best <- models[[winner]]
grid$density_birds_km2 <- predict_density(best)
grid$expected_birds <- grid$area_km2*grid$density_birds_km2
total <- sum(grid$expected_birds)
baseline <- A*density_regional

grid$outside_sampled_depth <- grid$depth_m < min(seg$depth_m) | grid$depth_m > max(seg$depth_m)
selected_folds <- subset(folds, model == winner)
selected_folds$difference <- selected_folds$spatial - selected_folds$regional
# Paired delete-one-line sensitivity; the range is not a confidence interval.
write.csv(comparison, file.path(out, "candidate-models.csv"), row.names = FALSE)
write.csv(selected_folds, file.path(out, "paired-leave-one-line-out.csv"), row.names = FALSE)
write.csv(grid[c("cell_id", "e_m", "n_m", "depth_m", "area_km2", "density_birds_km2",
                 "expected_birds", "outside_sampled_depth")],
          file.path(out, "density-grid.csv"), row.names = FALSE)
results <- data.frame(method = c("Regional (8.2)", paste("DSM", winner)),
                      density_birds_km2 = c(density_regional, total/A),
                      abundance = c(baseline, total))
write.csv(results, file.path(out, "regional-comparison.csv"), row.names = FALSE)
print(comparison, row.names = FALSE)
print(results, row.names = FALSE)

# The 8.2 percentile bootstrap remains its primary interval. For a like-for-like
# comparison here, estimate variability of both totals AND their difference
# using the same paired delete-one-line jackknife, with model form held fixed.
omissions <- selected_folds[c("regional", "spatial", "difference")]
m <- nrow(omissions)
jk_se <- vapply(omissions, function(x) sqrt((m-1)/m * sum((x-mean(x))^2)), numeric(1))
theta <- c(baseline, total, total-baseline)
crit <- qt(0.975, df = m-1)
jackknife <- data.frame(quantity=names(omissions), estimate=theta, se=jk_se,
                        lower_95=theta-crit*jk_se, upper_95=theta+crit*jk_se)
write.csv(jackknife, file.path(out, "paired-jackknife.csv"), row.names=FALSE)
print(jackknife, row.names=FALSE)
cat("Mean detection:", p, "\nGrid area (km2):", A, "\nDifference (birds):", total-baseline,
    "\nRelative change (%):", 100*(total/baseline-1), "\nPaired omission range (birds):",
    range(selected_folds$difference), "\n")
print(summary(best)$s.table)

# Map actual clipped polygons rather than painting full squares at the coast.
cells <- sf::st_read("data/survey.gpkg", "prediction_grid", quiet = TRUE)
bay <- sf::st_read("data/survey.gpkg", "spa_boundary", quiet = TRUE)
tracks <- sf::st_read("data/survey.gpkg", "survey_segments", quiet = TRUE)
stopifnot(!anyDuplicated(cells$cell_id), setequal(cells$cell_id, grid$cell_id),
          setequal(tracks$segment_id, seg$segment_id), sf::st_crs(cells)$epsg == 2180)
j <- match(cells$cell_id, grid$cell_id)
cells$density_birds_km2 <- grid$density_birds_km2[j]
cells$expected_birds <- grid$expected_birds[j]
sf::st_write(cells, file.path(out, "density-surface.gpkg"), layer = "density_grid",
             delete_layer = TRUE, quiet = TRUE)

# Fixed 20 birds/km2 steps for this example. Scale from the fitted maximum.
upper <- max(20, 20*ceiling(max(cells$density_birds_km2)/20))
breaks <- seq(0, upper, by = 20)
shades <- gray.colors(length(breaks)-1, start = 0.96, end = 0.20, gamma = 1)
groups <- cut(cells$density_birds_km2, breaks, include.lowest = TRUE, labels = FALSE)

# True north at the plotted arrow, in the PL-1992 projection.
base <- c(311000, 734000)
anchor <- sf::st_sfc(sf::st_point(base), crs = 2180)
lonlat <- unname(sf::st_coordinates(sf::st_transform(anchor, 4326))[1, 1:2])
to_north <- sf::st_sfc(sf::st_point(lonlat+c(0,0.05)), crs = 4326)
delta <- unname(sf::st_coordinates(sf::st_transform(to_north, 2180))[1, 1:2]) - base
tip <- base + delta/sqrt(sum(delta^2))*5200
draw_map <- function() {
  layout(matrix(1:3, ncol=1), heights=c(0.65, 4.1, 0.92))
  par(family="sans", cex=1, mar=c(0,0,0,0), xaxs="i", yaxs="i")
  plot.new()
  plot.window(c(0,1),c(0,1))
  text(0.065,0.68,"Predicted density of Long-tailed Ducks", adj=0, font=2, cex=1.48)
  text(0.065,0.22,"Pomeranian Bay  /  One simulated spring survey", adj=0, cex=0.94)
  par(mar=c(3.2,4.2,0.15,0.65), mgp=c(2.0,0.5,0), tcl=-0.20)
  plot.new()
  plot.window(xlim=c(184000,323000), ylim=c(678500,747800), asp=1)
  plot(sf::st_geometry(cells), add=TRUE, col=shades[groups], border=shades[groups], lwd=0.15)
  plot(sf::st_geometry(bay), add=TRUE, col=NA, border="grey20", lwd=0.95)
  plot(sf::st_geometry(tracks), add=TRUE, col="white", lwd=1.1)
  plot(sf::st_geometry(tracks), add=TRUE, col="grey25", lwd=0.47)
  axis(1, at=(10:16)*20000, labels=(10:16)*20, cex.axis=0.82)
  axis(2, at=(68:74)*10000, labels=(68:74)*10, las=1, cex.axis=0.82)
  title(xlab="Easting (km)", ylab="Northing (km)", cex.lab=0.95)
  arrows(base[1], base[2], tip[1], tip[2], length=0.08, angle=22, lwd=1.3)
  text(tip[1], tip[2]+1500, "N", font=2, cex=0.95)
  segments(281000,687500,301000,687500,lwd=2,lend="butt")
  text(291000,689250,"20 km",cex=0.85)
  par(mar=c(0,0,0,0))
  plot.new()
  plot.window(c(0,1),c(0,1))
  text(0.065,0.73,expression(birds/km^2),adj=0,cex=0.93)
  key <- seq(0.225,0.875,length.out=length(shades))
  rect(key-0.017,0.63,key+0.016,0.83,col=shades,border="grey40",lwd=0.6)
  text(key+0.024,0.73,paste(head(breaks,-1),tail(breaks,-1),sep="-"),adj=0,cex=0.80)
  segments(0.065,0.34,0.102,0.34,lwd=0.8,col="grey25")
  text(0.113,0.34,"On-effort track",adj=0,cex=0.83)
  text(0.065,0.06,"Water grid within PLB990003  /  EPSG:2180  /  Survey geometry: 15 March 2026",
       adj=0,cex=0.75,col="grey25")
}
pdf(file.path(out, "density-surface.pdf"), width=8.6, height=5.67, pointsize=10,
    colormodel="gray", useDingbats=FALSE, title="Predicted density of Long-tailed Ducks")
tryCatch(draw_map(), finally=dev.off())
png(file.path(out, "density-surface.png"), width=8.6, height=5.67, units="in", res=300,
    pointsize=10, bg="white")
tryCatch(draw_map(), finally=dev.off())
