# Start in the repository root with Rscript run-all.R or source("run-all.R").
required <- c("mgcv", "sf")
missing_packages <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing_packages)) stop("Install these R packages first: ", paste(missing_packages, collapse=", "))
if (!file.exists("data/survey.gpkg")) stop("Set the working directory to the project folder containing run-all.R.")
scripts <- c("01-field-examples.R", "01-distance-bands.R", "02-flight-map.R", "03-regional-density.R", "04-density-surface.R")
for (script in scripts) {
  message("Running ", script)
  source(file.path("R", script), local=new.env(parent=globalenv()), encoding="UTF-8")
}
writeLines(capture.output(sessionInfo()), "results/session-info.txt")
message("Finished. Open results/ for the figures and estimates.")
