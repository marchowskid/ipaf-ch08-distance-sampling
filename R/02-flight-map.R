# Chapter 8.2. Primary-observer counts at the midpoint of each side-segment.
# Run from the repository root. Coordinates are in metres in EPSG:2180.
dir.create("results", showWarnings = FALSE)
tracks <- sf::st_read("data/survey.gpkg", "survey_segments", quiet = TRUE)
bay <- sf::st_read("data/survey.gpkg", "spa_boundary", quiet = TRUE)
effort <- read.csv("data/segments.csv")
counts <- read.csv("data/segment_counts.csv")
stopifnot(!anyDuplicated(counts$segment_id), !anyDuplicated(effort$segment_id),
          setequal(counts$segment_id, effort$segment_id),
          setequal(tracks$segment_id, effort$segment_id))
s <- merge(effort, counts, by = "segment_id")
birds <- subset(s, primary_birds > 0)
birds <- birds[order(-birds$primary_birds), ]
symbol_radius <- function(n) 210 * sqrt(n) # Plotting size in map units only.
anchor <- c(311000, 734000)
origin <- sf::st_sfc(sf::st_point(anchor), crs=2180)
ll <- unname(sf::st_coordinates(sf::st_transform(origin, 4326))[1,1:2])
north <- sf::st_sfc(sf::st_point(ll + c(0,0.05)), crs=4326)
delta <- unname(sf::st_coordinates(sf::st_transform(north, 2180))[1,1:2]) - anchor
tip <- anchor + 5000 * delta / sqrt(sum(delta^2))
draw_flight <- function() {
  par(mar=c(5.2,4.2,3.8,1.0), mgp=c(2.4,0.55,0), tcl=-0.25, bty="l")
  plot(sf::st_geometry(bay), col="grey95", border="grey35", axes=FALSE,
       xlim=c(184000,323000), ylim=c(678500,747800), xaxs="i", yaxs="i")
  plot(sf::st_geometry(tracks), add=TRUE, col="grey36", lwd=0.9)
  symbols(birds$e_m, birds$n_m, circles=symbol_radius(birds$primary_birds),
          inches=FALSE, add=TRUE, bg="grey42", fg="white", lwd=0.45)
  axis(1, at=(10:16)*20000, labels=(10:16)*20)
  axis(2, at=(68:74)*10000, labels=(68:74)*10, las=1)
  title(xlab="Easting (km)", ylab="Northing (km)")
  mtext("Long-tailed Ducks in Pomeranian Bay", side=3, adj=0, line=2.1, font=2, cex=1.3)
  mtext("Flight geometry, 15 March 2026  /  Simulated primary-observer counts",
        side=3, adj=0, line=0.65, cex=0.88)
  arrows(anchor[1], anchor[2], tip[1], tip[2], length=0.08, angle=22)
  text(tip[1], tip[2]+1800, "N", font=2)
  segments(282000,686000,302000,686000,lwd=2)
  text(292000,688100,"20 km",cex=0.85)
  # Symbols use the same radius function and map-coordinate units as the points.
  xx <- c(246000,257000,270000,286000)
  nn <- c(1,10,50,150)
  yy <- rep(695400, length(nn))
  text(255500,699400,"Birds per side-segment",adj=0,cex=0.8)
  symbols(xx, yy, circles=symbol_radius(nn), inches=FALSE, add=TRUE, fg="grey20", bg="grey42")
  text(xx, yy-4000, nn, cex=0.8)
  mtext("Lines show on-effort tracks. Circles mark segment midpoints.  /  PLB990003, EPSG:2180",
        side=1, line=3.7, adj=0, cex=0.76)
}
device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
device("results/flight-map.pdf", width=9.0, height=5.8)
tryCatch(draw_flight(), finally=dev.off())
