# Expected results for version 0.1.0

| Stage | Result on the distributed files |
|---|---|
| Primary observations | 180 detected flocks, 2,070 birds. Of the 564 side-segments, 413 have zero primary detections. |
| Area and uncorrected density | 561.53 pooled side-km × 0.432 km = 242.58 km². The uncorrected result is 8.53 birds/km². |
| Paired left observers | 44 flocks seen only by primary, 44 only by secondary, 42 by both. The right side has one observer. |
| Detection in the flight example | Primary-observer half-normal model calibrated with the left-side pairs. Estimated perception on the observable line 0.782; mean across 0–432 m 0.210; effective half-width 90.78 m. |
| Regional estimate, 8.2 | 40.61 available birds/km² (95% interval 27.33–57.25). Across 3,084.52 km² this gives 125,261 birds (84,307–176,577), CV 18.5%. |
| Spatial estimate, 8.3 | The geographic smooth had the lowest held-out deviance. The area-weighted result across 3,252 water cells was 39.09 birds/km² or 120,581 birds. |
| Difference, spatial minus regional | −4,679 birds (−3.74%). The paired jackknife 95% interval for this difference is −30,605 to +21,246 birds. |

**Which probability?** The stand-alone exercise in 8.1 gives 0.917 for detection by at least one of two observers in a band. The 8.2 value of 0.782 is a fitted probability for one primary observer at distance zero in a different dataset. The flight example assumes an observable line, conditional independence given distance and equal primary-observer detection curves on the left and right. Its target is flocks available for observation. It makes no adjustment for birds underwater.

**Which bands?** The 8.1 figure uses an illustrative blind strip from 0 to 44 m and aerial boundaries at 44, 163, 432, 1,000 and 1,500 m. The 8.2–8.3 flight records exact perpendicular distances on a visible 0–432 m strip, with teaching bands bounded by 0, 91, 163, 260 and 432 m.

**Which interval?** The regional interval resamples all 17 transects 1,999 times, refitting detection on each draw (seed 8202). The spatial comparison deletes the same transect from both estimators in turn and keeps the selected GAM formula fixed. These intervals describe different calculations. See the corresponding CSVs under `regional/` and `spatial/`.

The reference folder contains PDFs, the key result tables and the tested R session. A complete run also creates PNG graphics, the cell predictions in CSV/GeoPackage and the individual omitted-transect results in `results/`.
