#!/usr/bin/env python3
"""Compare SRTC's 3D adjoint Monte Carlo (as run through the web viewer's HTTP
API, i.e. the real product path) against SRTC's 1D forward MC, across a sweep
of Aluminum shield-sphere thicknesses.

Both sides use the SAME IRENE AP9 (proton) / AE9 (electron) 350x350x53
end-of-mission fluence spectra, the SAME solid-Al-sphere shield geometry
(radius = shield thickness, point detector at the center), the SAME thin-Si
detector convention, and the SAME `spherical_4pi` transport geometry (an
isotropic point source at the center of a solid sphere) — so the two sides
differ ONLY in the transport method: 3D coupled-multigroup adjoint MC
(crate::mc3d) vs 1D continuous-energy forward MC (src/transport/mod.rs).

  1D side : POST /api/jobs/dose_depth_curve (one job per species sweeps ALL
            depths at once) — this is the same endpoint the viewer's Raytrace
            tab uses for its 1D reference curve.
  3D side : POST /api/jobs/adjoint_point (one job per species x depth) — the
            same endpoint the Adjoint MC tab's "point detector" mode uses,
            with transport_engine="srtc" (bypassing the Geant4 option).

Prereqs: a running `srtc-viewer` (scripts/restart_viewer.sh) built from a
binary with the `--transport-geometry` dose-depth-curve flag (added alongside
this script) and `data/processed` physics libraries available to it.

Example:
  python3 scripts/compare_viewer_adjoint_vs_1d.py \\
      --depths-mm 0.5,1,2,5,10 --histories-1d 5000 --histories-3d 4000

Caveat (noted, not corrected here): the 1D forward detector is a fixed
0.01 cm Si slab (0.0233 g/cm^2); the 3D adjoint detector uses the areal-density
convention (default 0.1 g/cm^2 Si) shared with the Geant4 comparison harness.
Both are "thin detector" (CPE) conventions but not bit-identical.
"""
import argparse
import csv
import sys
import time
from pathlib import Path

import requests

REPO = Path(__file__).resolve().parents[1]
SPECTRA_DIR = REPO / "test_spectrums" / "350x350x53_export"

CASES = {
    "proton": "350x350x53.AP9.output_mean_fluenceIntv.txt",
    "electron": "350x350x53.AE9.output_mean_fluenceIntv.txt",
}

ALUMINUM_MATERIAL_ID = 182  # data/compendium/materials.csv
ALUMINUM_DENSITY_G_CM3 = 2.6989


def parse_irene_fluence(path: Path):
    """Return [(E_MeV, diff_flux)] from an IRENE 1PtDiff fluence export (last
    data row = mission-mean; first 4 comma fields are datetime,x,y,z)."""
    energies, last = None, None
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith("#"):
            key = "Energy levels (MeV):"
            if key in s:
                energies = [float(x) for x in s.split(key, 1)[1].split()]
            continue
        last = s
    if energies is None or last is None:
        raise SystemExit(f"could not parse energies/data from {path}")
    vals = [float(x) for x in last.replace(",", " ").split()][4:]
    pts = [(e, v) for e, v in zip(energies, vals) if e > 0 and v > 0]
    if len(pts) < 2:
        raise SystemExit(f"{path}: <2 positive (E,flux) points")
    return pts


def spectrum_points(pts):
    return [{"energy_mev": e, "value": v} for e, v in pts]


def poll_job(base_url, job_id, timeout_s=900, label=""):
    t0 = time.time()
    while True:
        r = requests.get(f"{base_url}/api/jobs/{job_id}")
        r.raise_for_status()
        snap = r.json()
        if snap["status"] == "done":
            return snap["result"]
        if snap["status"] == "failed":
            raise RuntimeError(f"job {job_id} ({label}) failed: {snap.get('error')}")
        if time.time() - t0 > timeout_s:
            raise TimeoutError(f"job {job_id} ({label}) timed out after {timeout_s}s")
        time.sleep(0.5)


def sphere_shape(radius_cm):
    return [{
        "kind": "sphere",
        "center": [0.0, 0.0, 0.0],
        "radius": radius_cm,
        "thickness": 0.0,  # solid sphere (matches the Geant4-comparison convention)
        "material_id": ALUMINUM_MATERIAL_ID,
        "density": ALUMINUM_DENSITY_G_CM3,
    }]


POINT_DETECTOR = [{"x": 0.0, "y": 0.0, "z": 0.0, "name": "probe"}]


def learn_point_detector_id(base_url, radius_cm):
    """The adjoint_point endpoint needs point_detector_id to pick a birth
    location; it's assigned server-side from shape/detector order, which is
    constant across our depth sweep (always 1 shape + 1 detector) — so we
    only need to ask once."""
    r = requests.post(
        f"{base_url}/api/geometry/load",
        json={"shapes": sphere_shape(radius_cm), "detectors": POINT_DETECTOR},
    )
    r.raise_for_status()
    scene = r.json()
    for d in scene.get("detectors", []):
        if d.get("kind") == "point":
            return d["id"]
    raise RuntimeError(f"no point detector in scene response: {scene}")


def run_1d_forward(base_url, species, pts, depths_mm, histories):
    body = {
        "sources": [{"particle": species, "spectrum": spectrum_points(pts)}],
        "depths_mm": ",".join(f"{d:g}" for d in depths_mm),
        "histories": histories,
        "name": f"{species}_1d_ref",
        "folder": "viewer_adjoint_vs_1d",
        "material": "aluminum",
        "density": ALUMINUM_DENSITY_G_CM3,
        "detector_material": "silicon",
        "rate": False,  # IRENE files are already mission-integrated fluence -> dose in rad
        "transport_geometry": "spherical_4pi",
    }
    r = requests.post(f"{base_url}/api/jobs/dose_depth_curve", json=body)
    r.raise_for_status()
    result = poll_job(base_url, r.json()["job_id"], label=f"{species} 1D forward")
    # Fetch via the same HTTP endpoint the Raytrace tab's plot uses (not the
    # local filesystem — the server may be a container with no shared mount).
    r = requests.get(f"{base_url}/api/curves/detail", params={"name": result["curve"]})
    r.raise_for_status()
    detail = r.json()
    total_series = detail["series"][0]["points"]  # first y column = total dose
    return {round(x, 6): y for x, y in total_series}


def run_3d_adjoint(base_url, species, pts, depth_mm, histories, point_detector_id):
    radius_cm = depth_mm / 10.0
    body = {
        "shapes": sphere_shape(radius_cm),
        "detectors": POINT_DETECTOR,
        "particle": species,
        "spectrum": spectrum_points(pts),
        "response_material": "silicon",
        "detector_areal_g_cm2": 0.1,
        "n_histories": histories,
        "point_detector_id": point_detector_id,
        "transport_engine": "srtc",
    }
    r = requests.post(f"{base_url}/api/jobs/adjoint_point", json=body)
    r.raise_for_status()
    result = poll_job(base_url, r.json()["job_id"], label=f"{species} 3D adjoint @ {depth_mm}mm")
    for d in result.get("detectors", []):
        if d.get("dose") is not None:
            return d["dose"]
    raise RuntimeError(f"no dose in adjoint_point result for {species} @ {depth_mm}mm: {result}")


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--base-url", default="http://localhost:8080")
    ap.add_argument("--depths-mm", default="0.5,1,2,5,10")
    ap.add_argument("--histories-1d", type=int, default=5000, help="histories/bin, 1D forward")
    ap.add_argument("--histories-3d", type=int, default=4000, help="histories/bin, 3D adjoint")
    ap.add_argument("--species", default="proton,electron")
    ap.add_argument("--output", default=str(REPO / "tests/comparisons/viewer_adjoint_vs_1d"))
    args = ap.parse_args()

    depths = [float(x) for x in args.depths_mm.split(",")]
    species_list = [s.strip() for s in args.species.split(",") if s.strip()]
    out_dir = Path(args.output)
    out_dir.mkdir(parents=True, exist_ok=True)

    try:
        health = requests.get(f"{args.base_url}/api/health", timeout=5).json()
    except requests.exceptions.ConnectionError:
        sys.exit(f"cannot reach viewer at {args.base_url} — is srtc-viewer running?")
    print(f"viewer health: {health}")

    point_detector_id = learn_point_detector_id(args.base_url, depths[0] / 10.0)
    print(f"point_detector_id = {point_detector_id}")

    rows = []
    for species in species_list:
        pts = parse_irene_fluence(SPECTRA_DIR / CASES[species])
        print(f"[{species}] {len(pts)} spectrum points")

        print(f"[{species}] 1D forward reference (spherical_4pi, all depths in one job) ...")
        doses_1d = run_1d_forward(args.base_url, species, pts, depths, args.histories_1d)

        for depth_mm in depths:
            print(f"[{species}] 3D adjoint (viewer) @ {depth_mm} mm Al ...")
            dose_3d = run_3d_adjoint(
                args.base_url, species, pts, depth_mm, args.histories_3d, point_detector_id
            )
            dose_1d = doses_1d.get(round(depth_mm, 6))
            ratio = dose_3d / dose_1d if dose_1d else float("nan")
            rows.append(
                dict(
                    species=species,
                    depth_mm=depth_mm,
                    srtc_1d_forward_rad=dose_1d,
                    srtc_3d_adjoint_rad=dose_3d,
                    ratio_3d_over_1d=ratio,
                )
            )
            print(f"    1D={dose_1d:.4e} rad   3D={dose_3d:.4e} rad   ratio(3D/1D)={ratio:.3f}")

    csv_path = out_dir / "dose_depth_compare.csv"
    with csv_path.open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "species",
                "depth_mm",
                "srtc_1d_forward_rad",
                "srtc_3d_adjoint_rad",
                "ratio_3d_over_1d",
            ],
        )
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {csv_path}")

    md_path = out_dir / "dose_depth_compare.md"
    with md_path.open("w") as f:
        f.write("# SRTC 3D adjoint (viewer) vs SRTC 1D forward MC — Al sphere sweep\n\n")
        f.write(
            "Same IRENE AP9/AE9 350x350x53 spectra, solid Al sphere, thin-Si point "
            "detector, `spherical_4pi` geometry on both sides. 3D adjoint driven "
            "through the viewer's own HTTP API (`/api/jobs/adjoint_point`); 1D "
            "reference via `/api/jobs/dose_depth_curve`.\n\n"
        )
        f.write("| species | depth (mm Al) | 1D forward (rad) | 3D adjoint (rad) | 3D/1D |\n")
        f.write("|---|---|---|---|---|\n")
        for row in rows:
            f.write(
                f"| {row['species']} | {row['depth_mm']:g} | {row['srtc_1d_forward_rad']:.4e} | "
                f"{row['srtc_3d_adjoint_rad']:.4e} | {row['ratio_3d_over_1d']:.3f} |\n"
            )
    print(f"wrote {md_path}")


if __name__ == "__main__":
    main()
