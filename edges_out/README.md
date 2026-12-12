# Adams County: independent extraction of raster edges, December 2026

Question: Did the extra spectral contrast found in the visibility experiment
translate to better delineation? This is an exploratory test of automatic
edge detection, not closed field polygons or a pretrained neural network.
It reuses the 2025 site and four 6-km quadrants; no new site or year was tested.

## Design
* Inputs: the 33 selected Sentinel-2 mosaics, cropped to the original 1200 by
  1200 grid. B2/B3/B4/B8 only, same pixels for all dates. Within each
  quadrant exclude a 6-pixel border around invalid pixels and quadrant
  edges; use an additional 3-pixel margin when collecting metrics.
* Prediction does not use parcel boundaries, crop names, or polygon masks.
  Gaussian smooth each band (sigma 1 pixel, radius 3), get horizontal and
  vertical derivatives, sum their outer products across bands (structure
  tensor). For a date set, average tensors; use square root of largest
  eigenvalue; suppress nonmaxima in four directions normal to edges.
  Keep the top 5% of common valid image pixels as edges per quadrant. This
  fixes the overall line budget, not each field's budget. Sensitivities:
  3%/7% at 20 m; 10/30 m tolerance at 5%. The *_peak check takes the
  maximum of individually suppressed single-date strengths before the same
  5% cutoff. It was added after inspecting the main results.
* Prior choices: single, budget_2 to budget_5 and spectral_blind/aware come
  from Pilot 0 at q=.95, selected on other quadrants excluding pairs sharing
  a target field; unchanged in this experiment. Budget alternatives were
  selected separately and are not necessarily nested. Spectral rules fix
  the best first date and use reference information on development data.
* New selectors: edge_blind picks the candidate with most pixels in connected
  components of at least 10 pixels (8-connected ridges). Edge_aware uses the
  same measure but counts only pixels more than two pixels away from first-date
  edges. Max_change maximises mean absolute four-band change on identical
  clear pixels. These second-date selectors read images alone; the first date
  is inherited from the reference-informed development rule. Retrospective
  within-season selection; the second image need not be later in time.
* WSDA is used for evaluation (and previously for development date selection);
  no WSDA geometry is used to propose a line. All 311 eligible surveyed field
  outlines are rasterised as lines on the 10 m grid. Recall = fraction of
  reference line pixels within tolerance of an extracted pixel. Precision =
  fraction of extracted pixels matching reference lines **within the annotated
  field footprint plus a 1-pixel collar around its reference lines**, not a
  whole-scene precision estimate. F1 is their harmonic mean. Matching is
  symmetric distance-tolerant, not unique feature/instance matching.
  Pool pixel counts across held-out quadrants; no pixel-level significance test.
* Shared-boundary recall separately uses boundary intersections of the 61
  eligible neighbouring pairs (at least 100 m total inside site). Interior
  edge density = fraction of mapped field-interior pixels more than 30 m
  from a reference outline predicted as an edge. Not a count of divided
  fields; unrecorded boundaries and reference positional errors are possible.
* Segment diagnostics: same 141 paired segments as Pilot 0; retain only
  those with all ten probe centres inside the stricter common evaluation
  domain. Per segment, report fraction of these ten centres within 20 m.
  Thresholding that fraction at >=0.50 is a sensitivity/diagnostic decision.
  Lines from the same field pair are not independent.
* All_dates = all 33 timestamps, same detector and output density, different
  input budget. No branch retrains a model. Mean fusion and strongest-ridge
  fusion here are not substitutes for every possible segmentation method.

## Deliverables and reproduction
* Main result (5% pixels, 20 m): single versus Pilot 0 complementary pair:
  all-outline F1 0.785 vs 0.843, shared-boundary hits 544 vs 551 of 1511,
  deep-interior edge density 0.386% vs 0.232%. The label-free conditional
  selector did not beat the unconditional selector at this operating point
  (549 vs 575 shared hits). Using the peak ridge instead of tensor averaging
  did not raise shared recall for the complementary pair (36.1%).
* Adams_edge_examples.png shows the largest gain and loss in ten-probe
  section recall (extreme illustrative cases, not a representative sample).
  Each panel covers 370 by 370 m, north up. Run plot_examples.py last.
* pooled.csv and fold_metrics.csv: raw numerators and denominators plus all
  metrics. tol in 10 m pixels. interior_pct in percent; other performance
  columns in [0,1]. dates.csv: choices in each quadrant. segment_recall.csv:
  per-section recall at the main operating point.
* Adams_edge_maps.tif: georeferenced 10 m prediction maps for five primary
  regimes. Band description gives method. 1=edge, 0=no edge, 255=excluded.
* From a fresh directory place the input TIFFs, dates CSV and WSDA ZIP in
  upload/. Extract the WSDA archive into stage/. The needed prior scripts
  and results are in prior/. Run reference_edges.py with GDAL/OGR and NumPy,
  then edge_pilot.py with NumPy, pandas and SciPy, then export_edges.py with
  GDAL and NumPy. The scripts expect this folder structure; create edges_out/
  if it does not exist. Raw imagery not duplicated.
