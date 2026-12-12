# Adams County — controlled 33-date fusion comparison

All methods use the same 33 Sentinel-2 dates, clear-pixel support, 10 m
grid and exact number of output edge pixels per block. Primary
setting: nominal 5% global within-block edge budget, 20 m spatial
tolerance and five of ten reference probes per section. Primary
evaluation is on all 122 sections and 1,511 shared-line pixels.
The 39 previously selected sections are diagnostic only. Alternative
fusion is a fixed raw maximum; no temporal voting is used.

- tensor_mean: average gradient tensors, then thin ridges (legacy).
- ridge_max: thin on individual dates, then take the maximum.
- trained_mean and trained_max: thin scores from an independently fitted
  per-quadrant held-out logistic classifier on each date, then average
  or take the maximum. Features include four smoothed reflectances,
  per-band gradient magnitudes, gradient tensor magnitude and coherence,
  and local mean gradient magnitude. Training uses balanced samples of
  pixels near WSDA outlines vs deeper inside labelled fields, excludes
  the held-out quadrant and field IDs present in it. The same training
  locations are sampled across dates. This is not an independent site,
  a pretrained segmentation model, or a test of polygon topology.

pixels_by_block.csv contains matched/total shared and outline pixels,
count of edges more than 30 m inside mapped fields (not polygon
splits), and the exact edge budget. sections.csv includes the number of
single dates with a section-level match, with the same edge budget.
primary_sections_summary.csv gives transition counts against the tensor
baseline. A single date may match by chance; no physical identity
or causal attribution is established by these counts alone.

score_diagnostic.csv compares responses before thresholding in a
20 m neighbourhood of each probe. The fifth probe score is the
fifth-highest of ten local maxima (directly tied to the match rule).
Its percentile is relative to positive candidate scores in the same
block and method. The raw-response ratio is relative to the local
single-date maximum, using the median of valid probe ratios.
Rank and attenuation are related, not independently identified causes.
Where five unthresholded probes have a candidate but fewer than five
pass the cutoff, the method has local candidates below its rank budget;
this does not establish that the local candidates are the correct line.

Reproduce by restoring the boundary-test and boundary-diagnostic
archives and raw data, running reference_edges.py (GDAL and NumPy),
then season_compare.py (NumPy, pandas, SciPy and scikit-learn).
No pretrained model or FTW global predictions are included.
