# Adams County | Spectral boundary contrast, 2025

Exploratory pilot, not a segmentation accuracy assessment. No segmentation
model was trained. The fields, crop names and reference lines come from
WSDA, not the imagery. No ownership or harvest events were inferred.

## Results

Across four held-out quadrants, independently choosing the best single date
and best two-date combination on development data gave 62 vs 85 reference
sections above threshold, and 8 vs 17 matched interior controls (141 each).
This is a comparison of budgets, not a nested addition to a fixed image.
For k=3, 4, 5, the corresponding counts were 84/24, 82/26 and 91/29.
Date sets were optimised separately for each k and may differ across folds.
The reference-minus-control count favoured two dates here; this does not
establish an optimal number of images in other locations or models.

Holding the development-selected single date fixed, selecting a second date
by its standalone score yielded 79/14, versus 81/18 when optimising the
combined score. Accounting for the first date therefore gave two extra
reference hits but four extra control hits. Across all 33 possible starts,
the conditional rule won on the net count for 8, tied for 12 and lost for
13. This is a reference-informed diagnostic on development blocks, NOT
the proposed label-free selector. The use of all 33 starts repeats the same
observations. At control quantiles 90%, 95% and 97.5%, the net differences
(conditional minus standalone, with the development-best start) were
-4, -2 and +4. These exploratory results do not establish superiority.

For illustration only, 28 May and 9 July jointly covered 95 sections:
52 on both, 20 in May only and 23 in July only. These dates were examined
after seeing the data. They are not an independent estimate of performance.
Across 33 attempts 127/141 reference and 60/141 control sections crossed
threshold at least once. A single crossing need not mean a real edge.

## Design

* Adams County, Washington, USA. UTM 11N EPSG:32611 bounds 338000,5180000,
  350000,5192000. WSDA 2025, 819 intersecting polygons, 311 eligible.
  Source WSDA with LastSurveyDate in 2025, irrigation specified (not None
  or Unknown), selected field crop groups, at least 2 ha, valid geometry
  and non-empty 25 m erosion. Crop table checked against polygon attributes.
  The survey date does not establish an independent geometry survey.
* 61 neighbouring pairs share at least 100 m within the window. Split each
  connected chain into centred non-overlapping 100 m sections. 159 candidate
  sections, 143 usable at reference lines, 141 with a matched control
  (58 pairs: 28 different and 30 same crop labels). Each section counts once.
* 33 daily Sentinel-2 SR harmonized mosaics (April–October; Cloud Score+
  cs_cdf >= 0.60, AOI clear fraction >= 0.95). Both rasters have an extra
  zero row south of the AOI, excluded. Only native 10 m B2/B3/B4/B8 are
  used, scaled by 1/10000. All dates use identical valid pixels (90.18%
  of the AOI). No subpixel coregistration correction was attempted.
* At 10 positions along each section sample pixels 15 and 25 m either
  side, normal to the local tangent. Use unique pixels with the expected
  field ID. Repeat at offsets of -60 and +60 m as within-field controls.
  Require at least 12 unique common pixels per side; keep the eligible
  control with the larger minimum side count, first in case of a tie.
  Control selection uses only geometry and valid support. These are
  proxies for interior contrast, not counts of falsely split fields.
* Contrast = root mean square across bands of the difference of side means
  divided by sqrt(mean of both sample variances + 0.005 squared), in
  reflectance units. The noise floor and thresholds are exploratory.
* Four 6 km quadrants by section midpoint. In each split, remove development
  sections sharing either field with a held-out section. Use the 95th
  percentile of all development control scores pooled over dates as the
  cutoff. A section counts if any selected date exceeds this cutoff.
  Optimise development reference hits minus control hits; break ties by
  higher reference count and then chronological order. Equal cost is an
  assumption. All combinations of 1–5 dates were considered at 95%.
  The same threshold is retained across budgets to expose accumulated
  control hits. The controls are a small matched sample, not all interiors.
* Spatial blocks and crop labels are imbalanced. Sections may share fields;
  the four splits are not independent replications. One season, one selected
  area, no formal significance claims. Validate on untouched data before
  using for general conclusions.

## Files and reproduction

Place the two original TIFFs, dates CSV and WSDA zip in upload/ relative to
the directory containing the scripts. Unzip the WSDA archive into stage/.
Run extract.py with Python 3 and GDAL/OGR + NumPy, then pilot.py and
figures.py with Python 3, NumPy, pandas and Matplotlib. Use a clean directory;
extract.py caches intermediate arrays. GGIT_Adams_2025.js is the GEE export.
The original large inputs are not duplicated here.

* segment_audit.csv: all candidate sections, including exclusions.
  The x0/y0 and x1/y1 columns are first and last sample centres in metres.
* reference_contrast.csv and control_contrast.csv: continuous scores.
* visibility.csv and control_flags.csv: out-of-fold binary flags.
* spatial_cv.csv: exhaustive, separately selected date sets and sensitivity.
* predictions.csv: per-section hits for these sets at the main threshold.
* all_anchors.csv: all fixed starts, including the best single (first_best).
  blind ignores the first date when scoring the remaining candidates; aware
  scores their union with it. Both use development labels.
* anchors.csv: three illustrative starts with all three excluded from the
  candidate pool so that the remaining 30 candidates are identical.
* All short dates use MM-DD. No map or score here is a predicted boundary.
