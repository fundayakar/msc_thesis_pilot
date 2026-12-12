# Adams County 2025 — spatial negative-control test

Decision rule: in the cohort missed by the 33-date fusion at 20 m
(separately for each line), the 20 m paired excess for references
at two or more single dates must have a cluster-bootstrap 95% interval
entirely above zero, the difference must be positive in at least three
of the four blocks, and the pooled paired contrast must remain positive
at 10 m. Ten metres changes the individual-date matching criterion, not
eligibility under the original 20 m fusion rule. Per-line detections
require at least five of ten probes. We also report one and three dates
and two adjacent available acquisitions without a maximum gap, and
the all-lines (unconditioned) comparison.

Translate each reference probe path in both perpendicular directions,
first trying 50 m, then 40 m, then 60 m. Accept only paths inside one
of their associated field polygons on the 10 m raster, in common
evaluation support, and at least 25 m (raster-centre distance) from
any mapped field boundary. Path checked at 1 m spacing. Direction is
fixed by the end-to-end chord. Average eligible flanks within each
reference section, rather than double-weighting sections with two.
The geometry is selected without using edge detections. Following the
fusion-miss filter, a flank can contribute only if it also fails fusion
at 20 m; the same reference subset is used for the paired contrast.
One-flank matches are allowed when the other flank is unavailable;
we additionally report the complete-two-flank sensitivity. The prior
interior-strip control is reconstructed as its midpoint path
(60 m on the archived side, local normal at each probe). It overlaps
the offset range and is a secondary control, not independent evidence.

Point estimates weight each matched section once. Percentile bootstrap
resamples field pairs with replacement (10,000 draws) and keeps all
their sections together. It does not account for dependence between
different pairs sharing a field, or establish generalisation outside
this pilot. The 33-date fusion and all 33 single-date results at 20 m
reproduce the archived section-level results exactly. A positive
contrast shows spatial concentration near reference lines, not proof
that every hit is a physically distinct boundary. The test cannot
exclude a parallel structure within tolerance and does not establish
that fusion causes every missed line.

## Results

At 20 m, 39/80 reference sections (48.75%) and the equivalent of
14.5/80 weighted controls (18.125%) match on at least two dates.
The paired difference is +30.625 percentage points [95% pair-cluster
bootstrap interval: +17.1, +44.2]. All four blocks show a positive
difference (NE 3, NW 28, SE 19 and SW 30 sections); the NE sample is small.
At 10 m the contrast is +25.625 points (26/80 versus 5.5/80).
With two eligible flanks only, the 20 m contrast is +20.5 points
[+6.7, +35.6] across 56 sections. Three-date and adjacent-acquisition
criteria also give positive differences. The pre-specified decision
conditions are met in this pilot. Use independent high-resolution
imagery to investigate the identity of the detected lines.

To reproduce, extract the earlier boundary test and diagnostic packages,
restore their original inputs and run reference_edges.py, then run
control_geometry.py with GDAL/OGR and NumPy, and parallel_control.py
with NumPy, pandas and SciPy. Coordinates are EPSG:32611; CSV hit counts
range from 0 to 10; paired differences and intervals are proportions.
