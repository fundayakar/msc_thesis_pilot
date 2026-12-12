"""Verify pilot-note numbers from archived CSVs, without the raw images."""
from collections import defaultdict
from csv import DictReader
from math import isclose
from pathlib import Path
from statistics import median

root = Path(__file__).resolve().parent

def read(path):
    with (root / path).open(encoding="utf-8", newline="") as f:
        return list(DictReader(f))

sec = read("boundary_audit/sections.csv")
assert len(sec) == 122 and len({r["pair"] for r in sec}) == 53
fusion = {r["segment"] for r in sec if float(r["fusion_33"]) >= .5}
single = defaultdict(set)
for r in read("boundary_audit/by_date.csv"):
    hits = single[r["date"]]
    if int(r["matched_at_20m"]) >= 5:
        hits.add(r["segment"])
counts = list(map(len, single.values()))
assert (len(single), len(fusion), median(counts), min(counts), max(counts)) == (33, 39, 36, 21, 47)
assert sum(n > len(fusion) for n in counts) == 15
assert median(len(a & fusion) for a in single.values()) == 28
july = single["2025-07-17"]
assert (len(july & fusion), len(july - fusion), len(fusion - july)) == (37, 10, 2)
missed = {r["segment"] for r in sec} - fusion
lost = set.union(*single.values()) & missed
assert (len(missed), len(lost)) == (83, 55)
score = [r for r in read("season_results/score_diagnostic.csv")
         if r["method"] == "tensor_mean" and r["segment"] in lost]
assert sum(int(r["probes_any_score"]) >= 5 for r in score) == 53
assert round(100 * median(float(r["median_ratio_to_local_single_max"]) for r in score)) == 37
assert round(100 * median(float(r["fifth_probe_candidate_percentile"]) for r in score)) == 63
primary = {r["method"]: int(r["found"]) for r in read("season_results/primary_sections_summary.csv")}
assert (primary["tensor_mean"], primary["ridge_max"]) == (39, 37)
pool = {r["method"]: (int(r["shared_hit"]), int(r["inside_edge"]))
        for r in read("season_results/pooled.csv") if float(r["budget"]) == .05 and int(r["tol"]) == 2}
assert (pool["tensor_mean"], pool["ridge_max"]) == ((542, 371), (489, 1464))
compare = {(r["control"], r["block"]): r for r in read("parallel_results/comparison.csv")
           if (r["cohort"], r["tolerance_m"], r["required_dates_0_adjacent"]) == ("missed20", "20", "2")}
main = compare["near", "all"]
assert int(main["sections"]) == 80
assert isclose(float(main["reference_hits"]) / 80, .4875)
assert isclose(float(main["control_weighted_hits"]) / 80, .18125)
assert [round(100 * float(main[k]), 1) for k in ("difference", "ci_low", "ci_high")] == [30.6, 17.1, 44.2]
both = compare["near_both", "all"]
assert (int(both["sections"]), round(100 * float(both["difference"]), 1)) == (56, 20.5)
se = compare["near_both", "SE"]
assert int(se["sections"]) == 9 and float(se["difference"]) < 0
print("OK — rapordaki ana sayılar arşiv CSV’leriyle eşleşiyor.")
