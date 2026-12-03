# Long-tailed Duck aerial survey in Pomeranian Bay

Teaching dataset for Sections 8.2 and 8.3. The flight geometry is from 15 March 2026. All individual flock records, distances, sizes and detection histories in this dataset are simulated. The example represents one spring survey. Use the same files for the regional estimate and the spatial model.

## Where the data came from

The source material is the author's Pomeranian Bay survey archive, including the March A064 (CLAHYE, Clangula hyemalis) flight and its atlas analysis. GPS-based effort, transect identifiers, depths and the clipped 1 km prediction grid come from that archive. The SPA boundary is from the EEA Natura 2000 spatial dataset (2024); depths are derived from the EMODnet Bathymetry mean elevation layer in the archive. Depth is positive downwards.

The March source table identifies one observer on each side for this species. Each observed a different strip. For the teaching example, two independent observers view the same strip on the left and one observer views the right. The original listeners' names, recordings and individual original sightings are not included. The source flight date describes the route only. The generated totals are teaching examples, unsuitable as empirical March 2026 monitoring results.

## Survey geometry and effort

The primary sampling unit is a transect (17 within the teaching footprint). Each row in segments.csv describes a single on-effort segment on one side of the aircraft. Its actual GPS polyline is in survey.gpkg. Left and right have separate effort windows from the archive and can have slightly different segment end points. Only original, complete on-effort side-segments whose entire one-sided 432 m corridor falls within the water mask are retained; partially overlapping edge segments are omitted. These are a subset of the full flight. The subset contains 564 side-segments (282 on each side). A summed length of 561.53 side-km does not represent the length flown. Area in each row is segment length times 0.432 km. Count that area once even when two observers share the same side. For encounter-rate variance or resampling, preserve the two sides and segments of a transect together.

The map and GIS show the outline of SPA PLB990003. The enclosed teaching prediction domain comprises 3,252 atlas grid cells with positive finite water depth, totalling 3,084.52 km². Edge cells are clipped. Sum the supplied cell areas when integrating density. The atlas grid excludes cells at or below 0.001 km². All projected coordinates are EPSG:2180 (PL-1992), easting and northing in metres. Inference for the full domain from these 17 flight lines requires an explicit representativeness or spatial-model assumption. No design inclusion weights are supplied.

## Distances and double observers

In the March A064 atlas analysis the nominal inner band A1 starts at 0 m. Here the teaching protocol explicitly assumes an observable trackline for available flocks and restricts the surveyed strip to 432 m. The educational band edges in metres are 0, 91, 163, 260 and 432. The bands are A1, A2, B1 and B2. Lower bounds are included, with the last upper bound included. For this simulation, distance_m is a generated perpendicular distance for each detected flock, rounded to 0.01 m. The precision in this column is a simulation convenience. The original March table contains band assignments and representative distances.

For the paired left side, seen_o1 and seen_o2 form the matched capture history of each detected flock. In this example the histories are 44 flocks seen only by observer 1, 44 only by observer 2 and 42 by both. For the right side seen_o2 is blank because no second observer was assigned. The two sides never form an observer pair. A screened-out flock missed by both observers is absent from the sighting file. The generator assumes a flock available throughout the observation window. Availability while diving and associated time corrections are outside the example.

A pooled comparison of the two left observers within A1 yields an estimate for that band. A distance-dependent model of their matched detections on the observable left side can be used to estimate perception at distance zero. The primary observers on both sides share a simulated detection curve, making it possible to use the primary-only counts on both sides with an appropriate calibration. Combining both left observers and the single right observer in a density analysis calls for separate detection probabilities for the two configurations. A protocol with a blind inner strip is a different case. For instance, having simulated exact distances makes an optional 44 m left truncation possible, but it changes the observable area, band definitions and interpretation of detection at the inner edge.

## Files and columns

| File | Contents |
| --- | --- |
| segments.csv | One row per side-segment. survey_id is the teaching survey. segment_id is the unique key. transect_id identifies the sampling line. side is L or R relative to flight direction. double_observer is 1 for the paired side. length_km is the length searched on that side. half_width_m and strip_area_km2 give the nominal width and one-sided area. e_m and n_m locate the GPS track midpoint. depth_m is the source depth at that midpoint. |
| flocks.csv | One row per distinct simulated flock detected by any active observer. flock_id is unique. segment_id links to effort. species is CLAHYE. flock_size is in birds. distance_m and band describe perpendicular distance. seen_o1 and seen_o2 are detection indicators (1 seen, 0 missed, blank not on duty). |
| segment_counts.csv | All segment IDs, including zero counts. primary_flocks and primary_birds count detections by the primary observer on each side. unique_flocks and unique_birds count the union of active observers' detections on that side, with each flock counted once. Counts have no detection correction. |
| grid.csv | One row per water cell, with cell_id, representative location e_m and n_m, clipped area_km2 and depth_m. These are prediction inputs. |
| survey.gpkg | QGIS/R sf layers spa_boundary (outline), survey_segments (actual retained GPS geometry, keyed by segment_id) and prediction_grid (cell polygons, keyed by cell_id). |

The two files in simulation/ calibrate the generator. encounter_rates.csv contains a smoothed primary-observer flock encounter rate by side-segment. It uses March A064 records retained in the source analysis (W, D and OFF), a 9 km Gaussian kernel and six side-km of shrinkage towards the flight mean, then scales the expectation to the primary-observer total in the retained spatial footprint. flock_sizes.csv is the corresponding empirical frequency distribution used to sample artificial flock sizes. Neither calibration table is a predictor for the subsequent GAM. Its inputs are the detected flocks, effort, depth and location in the study files.

## Starting points for the two chapters

For 8.2, join the matched detections to effort by segment_id and keep the effort on segments with no detections. In addition to distance and observer history, use flock_size to distinguish flock density from bird density. For 8.3, the same join at segment level provides uncorrected counts, segment area, coordinates and depth. Bird counts from the primary records give a consistent observation protocol across both sides. The grid enables prediction in birds/km² and aggregation with cell-specific areas. Reference results are in ../example-output/.
