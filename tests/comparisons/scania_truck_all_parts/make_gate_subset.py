#!/usr/bin/env python3
"""Pick the gated test's stratified subset from a full study run, and set its bands.

Step 1 — pick (no seed runs given): sort the study's detectors by raytrace dose
(the kept detectors span 0.01–52 rad/day, from the thickest-shielded parts to the
most exposed), split them into --strata equal-count bands, and take from each the
detector whose raytrace/adjoint ratio is the band median — a representative, not
an outlier. The bands written then are provisional (study ratio x 0.8–1.25, or
0.7–1.4 deeper than 20 g/cm2).

    python3 make_gate_subset.py results/dose_compare.csv gate_subset.csv

Step 2 — band from measured scatter: run the gate configuration (the same
`--histories 1000 --curve-histories 5000` the Rust test uses) on several seeds,
then pass their output directories. Each detector's band becomes

    mean ± max(4 sd, 5 % of mean)

over the seed runs. 4 sd keeps a correct engine passing with overwhelming odds
even though sd comes from only a few seeds; the 5 % floor stops a detector whose
seeds happen to agree closely from getting a band narrower than its real
scatter. The study ratio is kept as a column for reference only — the gate runs
at half the study's adjoint histories, so it is the gate's own mean, not the
study's, that the band is centred on.

    python3 make_gate_subset.py results/dose_compare.csv gate_subset.csv \\
        --seed-runs gate_seed1 gate_seed2 gate_seed3 gate_seed4
"""
import argparse
import csv
import statistics


def pick(src, strata):
    rows = [r for r in csv.DictReader(open(src)) if float(r["adjoint_rad"]) > 0]
    rows.sort(key=lambda r: float(r["raytrace_rad"]))
    n = len(rows)
    out = []
    for k in range(strata):
        band = rows[k * n // strata:(k + 1) * n // strata]
        if not band:
            continue
        med = statistics.median(float(r["raytrace_over_adjoint"]) for r in band)
        out.append(min(band, key=lambda r: abs(float(r["raytrace_over_adjoint"]) - med)))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("study_csv")
    ap.add_argument("out_csv")
    ap.add_argument("--strata", type=int, default=12)
    ap.add_argument("--seed-runs", nargs="*", default=[],
                    help="gate-configuration output dirs (each holding dose_compare.csv)")
    ap.add_argument("--n-sd", type=float, default=4.0)
    ap.add_argument("--min-rel", type=float, default=0.05)
    a = ap.parse_args()

    picks = pick(a.study_csv, a.strata)
    seeds = {}
    for d in a.seed_runs:
        for r in csv.DictReader(open(f"{d}/dose_compare.csv")):
            seeds.setdefault(r["detector"], []).append(float(r["raytrace_over_adjoint"]))

    out = []
    for p in picks:
        ratio = float(p["raytrace_over_adjoint"])
        row = {"detector": p["detector"],
               "min_depth_g_cm2": f"{float(p['min_depth_g_cm2']):.2f}",
               "study_ratio": f"{ratio:.4f}"}
        got = seeds.get(p["detector"], [])
        if a.seed_runs:
            if len(got) < 2:
                raise SystemExit(f"{p['detector']}: {len(got)} seed runs, need >= 2")
            mean, sd = statistics.mean(got), statistics.stdev(got)
            half = max(a.n_sd * sd, a.min_rel * mean)
            row.update({"gate_mean": f"{mean:.4f}", "gate_sd": f"{sd:.4f}",
                        "n_seeds": str(len(got)),
                        "lo": f"{mean - half:.3f}", "hi": f"{mean + half:.3f}"})
        else:
            lo, hi = (0.7, 1.4) if float(p["min_depth_g_cm2"]) > 20.0 else (0.8, 1.25)
            row.update({"lo": f"{ratio * lo:.3f}", "hi": f"{ratio * hi:.3f}"})
        out.append(row)
    with open(a.out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    print(f"{len(out)} detectors -> {a.out_csv}")


if __name__ == "__main__":
    main()
