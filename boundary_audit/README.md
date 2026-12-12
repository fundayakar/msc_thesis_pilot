# Where did the boundary go? Adams County, 2025

The audit uses the same 122 sections (~100 m each) from 53 neighbouring field
pairs as the previous section-level evaluation. All 33 Sentinel-2 dates are
run separately through the previous four-band detector on the same clear
support. Its 5% edge-pixel budget per quadrant is unchanged. A section counts
as found when at least five of ten evenly spaced reference probes are within
20 m of a detected edge. All reconstructed anchor recalls agree exactly with
the archive. A nearby edge can still be unrelated to the actual field boundary.

| Anchor vs 33-date average of gradient tensors | Sections |
| --- | ---: |
| Found by both | 33 |
| Found only by the anchor | 7 |
| Found only by the 33-date fusion | 6 |
| Found by neither | 76 |

83 sections miss the criterion in the 33-date fusion: 55 pass on at least one
individual date (39 on at least two dates), 22 pass only the prior
across-boundary spectral contrast screen, and six pass neither screen.
The contrast screen compares inter-field difference to within-field
variability against a development-only 95th-percentile pseudo-boundary
threshold. With 33 candidates, one threshold exceedance is not proof of
visibility. Fifty-three of 85 fusion misses pass on an individual date
if six probes are required instead of five; 45 of 85 when seven are required.
These are retrospective, per-section date maxima, not a selection method
that could be deployed or a statistical estimate of recoverability.

The provisional two-date pair shows a similar failure mode: in nine
sections the anchor misses, the chosen companion is sufficient on its own,
but combining them still misses at the same 5-of-10 criterion. This is a
diagnostic of this fusion-and-threshold pipeline, not a controlled comparison
of all possible fusion methods. Date averaging, ridge displacement and
competition for the fixed edge budget may all contribute.

As a coarse offset screen, three of the 28 sections not detected on a single
date within 20 m have at least five probes near a roughly parallel strong
ridge on one side in the 30–50 m strips. This flags candidates for checking
against independent high-resolution imagery, not evidence of registration
error. No same-season independent high-resolution reference was used.

The figure shows two deliberately contrasting cases, not a random sample.
Each panel covers 350 m by 350 m, north up. Circles mark ten reference probes;
cyan pixels are extracted edges. Image colours are Sentinel-2 NIR/red/green
with the same stretch for all displayed dates. The first example has the
largest anchor-to-fusion loss. The second is the weakest case under the two
screens; its second displayed date has the highest contrast among tied
single-date detections. Neither figure establishes reference accuracy.

## Files and reproduction

- sections.csv: one row per section. Anchor and fusion values are probe
  fractions; best_single_hits and max_30m/max_50m are counts out of ten.
  Coordinates are easting/northing in EPSG:32611.
- by_date.csv: section/date scores, with distance in metres and the prior
  spectral contrast statistic. The parallel-ridge count is a separate,
  approximate screen, not direct confirmation of an offset.
- sensitivity.csv: recalculation for four to seven required probes at 20 m.
- audit_boundaries.py: run from the previous boundary test package root.
  Follow its README to recreate references and the two four-band NumPy
  cubes. Also place the first pilot's reference_contrast.csv in prior/.
  Use GDAL bindings to extract band 4 (description all_dates) from
  edges_out/Adams_edge_maps.tif into audit_fusion.npy, then run the script
  with NumPy, pandas, SciPy and matplotlib. Original imagery is not duplicated.
