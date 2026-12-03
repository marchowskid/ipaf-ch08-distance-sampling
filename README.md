# Estimating abundance with distance sampling

**Chapter 8 companion materials · Dominik Marchowski · Working version 0.1.0**

How many Long-tailed Ducks were available to be seen on one flight over Pomeranian Bay? Follow a flock from its field record to the regional population estimate and the density map. The route and depths come from a survey on 15 March 2026. Flock locations relative to the line, sizes and observer detections were simulated. All abundance figures here describe the teaching example.

## Run the example

1. Download and unpack the project. Open `chapter-08.Rproj` in RStudio, or start R in the directory containing `run-all.R`.
2. Install the two additional packages once with `install.packages(c("mgcv", "sf"))`. The two packages are needed for the spatial analysis and maps. R 4.5.0, mgcv 1.9-3 and sf 1.0-19 were used to check this version.
3. In the R console, run `source("run-all.R", encoding = "UTF-8")`. From a terminal use `Rscript run-all.R`. The script reads the supplied data and creates a new `results/` directory. Run it again to refresh the results.

To read the example without installing R, open the PDFs and CSVs in [example-output](example-output/). The four-panel layout of the detection figure compares four *recording methods*. The later figures use the **same single simulated flight** throughout.

| Chapter topic | What to open | What you get |
|---|---|---|
| 8.1 · Measuring distances from a ship | [Excel calculator](field-tools/shipboard-distance-ruler.xlsx) and [ruler diagram](field-tools/ruler-in-use.pdf) | Marks to draw on a ruler for a given station and observer |
| 8.1 · Ruler and two observers in one band | [Field examples in R](R/01-field-examples.R) | Ruler marks in centimetres and the Petersen example with 44 distinct flocks |
| 8.1 · Exact distances, a fixed strip and distance bands | [Four-panel figure](R/01-distance-bands.R) | Ship and aircraft examples, with a fitted curve in the aerial panel |
| 8.2 · Inspect the flight and raw counts | [Flight map](R/02-flight-map.R) | Greyscale map with proportional symbols, north arrow and scale |
| 8.2 · Detection, density, abundance and uncertainty | [Regional estimation](R/03-regional-density.R) | Histogram, P–P plot, half-normal and hazard-rate fits, point estimates, SE, CV and 95% intervals |
| 8.3 · Predict density across the bay | [Density surface](R/04-density-surface.R) | Four candidate GAMs, whole-transect validation, a greyscale map, a GeoPackage for QGIS and a paired comparison with the regional estimate |

The [data guide](data/README.md) explains the survey design, simulation, observer assignments and joins. The [data dictionary](data/data-dictionary.csv) gives the meaning and unit of each variable. The [worked results](example-output/README.md) give the figures to expect at each stage. The [bibliography](references/) is supplied in RIS for Zotero and in BibTeX.

## Rebuild the simulated observations

To regenerate the two tables from seed 8203, run `source("R/00-simulate-flight.R")` from the project directory. It writes `flocks.csv` and `segment_counts.csv` to `results/simulation/`. The regional and spatial scripts always read the fixed, distributed copies in `data/`. These retain the book example if you experiment with the generator.

## Citation and versions

Use [CITATION.cff](CITATION.cff) for the author, title and version. [CHANGELOG.md](CHANGELOG.md) records changes. Version 0.1.0 is a working snapshot. See the [source and rights notes](documentation/sources-and-rights.md) for the provenance of the spatial inputs.
