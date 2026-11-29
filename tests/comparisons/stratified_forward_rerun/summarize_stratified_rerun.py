#!/usr/bin/env python3
"""Build stratified forward rerun summary table from validation artifacts."""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
DEFAULT_ROOT = Path(__file__).resolve().parent
SUMMARY_DEPTHS = [0.1, 1.0, 10.0, 50.0, 100.0]
R_S = 0.001
N_SPHERES = 125
SI_VOL_CM3 = N_SPHERES * (4.0 / 3.0) * 3.141592653589793 * R_S**3


def parse_track_fluence_per_source(path: Path) -> float:
    if not path.is_file():
        return float("nan")
    total = 0.0
    in_table = False
    for line in path.read_text().splitlines():
        t = line.strip()
        if t.startswith("#  e-lower"):
            in_table = True
            continue
        if not in_table or not t or t.startswith("#"):
            continue
        if t.startswith("---"):
            break
        parts = t.split()
        if len(parts) >= 3:
            try:
                elo, ehi, flux = float(parts[0]), float(parts[1]), float(parts[2])
            except ValueError:
                continue
            total += flux * max(ehi - elo, 0.0)
    return total


def rustino_gate_passed(log_path: Path) -> str:
    if not log_path.is_file():
        return "unknown"
    text = log_path.read_text()
    if "test result: ok" in text and "FAILED" not in text.split("test result:")[-1]:
        return "pass"
    if "FAILED" in text:
        return "fail"
    return "unknown"


def load_rustino_csv(path: Path) -> dict[float, dict[str, float]]:
    rows: dict[float, dict[str, float]] = {}
    if not path.is_file():
        return rows
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            mm = float(row["shield_mm"])
            rows[mm] = {
                "track_3d": float(row["track_length_3d_per_history"]),
                "phits_track": float(row["phits_track_per_history"])
                if row["phits_track_per_history"] != "n/a"
                else float("nan"),
            }
    return rows


def load_forward_csv(path: Path) -> dict[tuple[str, float], float]:
    out: dict[tuple[str, float], float] = {}
    if not path.is_file():
        return out
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            if row.get("particle") != "proton":
                continue
            mm = float(row.get("shield_mm") or row["shield_mm_al"])
            out[("srtc_3d", mm)] = float(
                row.get("fwd_3d_rad") or row["fwd_3d_si_sphere"]
            )
    return out


def load_phits_compare(path: Path) -> dict[float, tuple[float, float]]:
    """Return depth -> (phits_dose, srtc_dose) for cluster_ap9 cases."""
    out: dict[float, tuple[float, float]] = {}
    if not path.is_file():
        return out
    fields = [
        "case_id",
        "category",
        "description",
        "phits_metric",
        "phits_value",
        "srtc_metric",
        "srtc_value",
        "rel_diff_pct",
        "notes",
    ]
    with path.open(newline="") as f:
        first = f.readline()
        if not first:
            return out
        if first.startswith("case_id,"):
            rows = csv.DictReader([first] + f.readlines())
        else:
            rows = csv.DictReader([first] + f.readlines(), fieldnames=fields)
        for row in rows:
            case = row.get("case_id", "")
            m = re.match(r"cluster_ap9_(\d+p?\d*)mm", case)
            if not m:
                continue
            slug = m.group(1).replace("p", ".")
            mm = float(slug)
            phits_raw = row.get("phits_value", "")
            srtc_raw = row.get("srtc_value", "")
            phits = float(phits_raw) if phits_raw and phits_raw != "NaN" else float("nan")
            srtc = float(srtc_raw) if srtc_raw and srtc_raw != "NaN" else float("nan")
            out[mm] = (phits, srtc)
    return out


def depth_slug(al_mm: float) -> str:
    if al_mm < 1.0:
        return f"{al_mm:.1f}mm".replace(".", "p")
    return f"{int(al_mm)}mm" if al_mm == int(al_mm) else f"{al_mm}mm".replace(".", "p")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=DEFAULT_ROOT)
    args = parser.parse_args()
    root: Path = args.root

    rustino_rows = load_rustino_csv(
        root / "rustino_forward_1d_3d/rustino_forward_1d_3d_rustino_100p000000MeV.csv"
    )
    forward = load_forward_csv(root / "forward_1d_3d/forward_1d_3d_compare.csv")
    phits_cmp = load_phits_compare(root / "phits_compare/phits_compare.csv")
    gate = rustino_gate_passed(root / "rustino_gate.log")

    lines = [
        "# Stratified AP9 forward rerun",
        "",
        "Validation order: rustino gate → PHITS void (mat=0) → SRTC/PHITS forward.",
        "",
        f"Rustino gate (cargo test rustino_gate): **{gate}**",
        "",
        "SRTC mc3d uses proportional multigroup sampling from the full IRENE histogram; "
        "PHITS decks use stratified multi-`<source>` bands (≤2 decades, ~96%/4% for AP9).",
        "",
        "| depth mm | rustino gate | PHITS void track/cm/src | rustino 3D track/hist | "
        "SRTC fwd dose rad/day | PHITS fwd dose rad/day | PHITS/SRTC |",
        "|---------:|:------------:|------------------------:|----------------------:|"
        "----------------------:|-----------------------:|-----------:|",
    ]

    csv_out = root / "stratified_forward_rerun.csv"
    csv_rows: list[dict[str, str | float]] = []

    for al_mm in SUMMARY_DEPTHS:
        slug = depth_slug(al_mm)
        void_track_path = root / f"phits_void_runs/cluster_ap9_void_{slug}/track_si.out"
        void_track = parse_track_fluence_per_source(void_track_path) * SI_VOL_CM3

        rust = rustino_rows.get(al_mm, {})
        srtc_fwd = forward.get(("srtc_3d", al_mm), float("nan"))
        phits_dose, srtc_phits = phits_cmp.get(al_mm, (float("nan"), float("nan")))
        if srtc_phits == srtc_phits:
            srtc_fwd = srtc_phits
        ratio = phits_dose / srtc_fwd if srtc_fwd and srtc_fwd > 0 else float("nan")

        def fmt(v: float) -> str:
            if v != v:
                return "n/a"
            if v == 0.0:
                return "0"
            return f"{v:.4e}"

        lines.append(
            f"| {al_mm:g} | {gate} | {fmt(void_track)} | {fmt(rust.get('track_3d', float('nan')))} | "
            f"{fmt(srtc_fwd)} | {fmt(phits_dose)} | {fmt(ratio)} |"
        )
        csv_rows.append(
            {
                "depth_mm": al_mm,
                "rustino_gate": gate,
                "phits_void_track_cm_per_src": void_track,
                "rustino_3d_track_per_hist": rust.get("track_3d", float("nan")),
                "srtc_fwd_dose_rad_day": srtc_fwd,
                "phits_fwd_dose_rad_day": phits_dose,
                "phits_over_srtc": ratio,
            }
        )

    md_path = root / "stratified_forward_rerun.md"
    md_path.write_text("\n".join(lines) + "\n")
    with csv_out.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        w.writerows(csv_rows)
    print(f"Wrote {md_path.relative_to(REPO)}")
    print(f"Wrote {csv_out.relative_to(REPO)}")


if __name__ == "__main__":
    main()
