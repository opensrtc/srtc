#!/usr/bin/env python3
"""Compare SRTC and Geant4 adjoint histories, one reverse walk at a time.

A dose number folds three separable ingredients together — how fast the reverse
walk gains energy (CSD), how straight it stays (scattering), and whether it ever
reaches the source to score. This puts them side by side, which is what
`docs/ADJOINT_ELECTRON_SINGLE_TRACK.md` did by hand.

Both engines are reduced to the same schema:

    {engine, track, seed_mev, source_mev, shield_mm, scored, n_steps, path_mm,
     displacement_mm, detour, e_start_mev, e_end_mev, gain_mev_per_mm, steps[]}

SRTC emits it directly (`srtc debug-adjoint-track`, JSONL). Geant4 emits
`/tracking/verbose 1` text, which this converts — no C++ changes, so it works on
the committed example track as well as on a fresh run.

    # both sides from files
    python3 scripts/adjoint_track_diff.py \
        --srtc out/srtc_track.jsonl \
        --geant4 geant4/sphere_dose_adjoint/reference/adjoint_electron_tracks.jsonl

    # run SRTC itself, matching the Geant4 track's own seed/shield
    python3 scripts/adjoint_track_diff.py --run-srtc --n 200 \
        --geant4 geant4/sphere_dose_adjoint/reference/adjoint_electron_tracks.jsonl

Exit status is 1 when an ingredient is outside `--tolerance` (default 25%), so
this can gate a fix rather than only describe one.
"""
import argparse
import json
import math
import os
import re
import subprocess
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))

# The Geant4 adjoint app names its reverse processes Inv_*; `msc` is shared with
# the forward physics. Anything else on an adj_ track is transport/boundary.
G4_HEADER = re.compile(r"^\s*Step#\s+X\(mm\)")
G4_TRACK = re.compile(
    r"Particle\s*=\s*(\S+?),\s*Track ID\s*=\s*(\d+),\s*Parent ID\s*=\s*(\d+)")
# Multithreaded runs prefix every line with the worker that wrote it, and the
# workers interleave — so tracks are demultiplexed per worker, not read in order.
G4_WORKER = re.compile(r"^(G4WT\d+)\s*>\s?")


def parse_g4_verbose(path):
    """`/tracking/verbose 1` output → the shared schema, one dict per adj track."""
    tracks = []
    open_tracks, reading = {}, {}   # per worker ("" for a serial run)
    with open(path) as f:
        for raw in f:
            w = G4_WORKER.match(raw)
            worker = w.group(1) if w else ""
            line = raw[w.end():] if w else raw
            m = G4_TRACK.search(line)
            if m:
                prev = open_tracks.get(worker)
                if prev and prev["steps"]:
                    tracks.append(prev)
                open_tracks[worker] = {
                    "particle": m.group(1), "track_id": int(m.group(2)),
                    "parent_id": int(m.group(3)), "steps": [],
                }
                reading[worker] = False
                continue
            cur = open_tracks.get(worker)
            if cur is None:
                continue
            if G4_HEADER.match(line):
                reading[worker] = True
                continue
            if not reading.get(worker):
                continue
            parts = line.split()
            # Step#, X, Y, Z, KinE, dE, StepLeng, TrackLeng, NextVolume, ProcName…
            if len(parts) < 10 or not parts[0].isdigit():
                if line.strip() and not line.startswith("*"):
                    reading[worker] = False
                continue
            try:
                i, x, y, z, e, de, _slen, tlen = (
                    int(parts[0]), *(float(v) for v in parts[1:8])
                )
            except ValueError:
                continue
            cur["steps"].append({
                "i": i, "x_mm": x, "y_mm": y, "z_mm": z, "e_mev": e, "de_mev": de,
                "path_mm": tlen, "volume": parts[8], "event": " ".join(parts[9:]),
            })
    for cur in open_tracks.values():
        if cur and cur["steps"]:
            tracks.append(cur)
    return [summarize_g4(t, k) for k, t in enumerate(tracks)
            if t["particle"].startswith("adj")]


def summarize_g4(track, index):
    """Reduce a parsed Geant4 track exactly as the Rust side reduces its own."""
    steps = track["steps"]
    first, last = steps[0], steps[-1]
    disp = math.dist((first["x_mm"], first["y_mm"], first["z_mm"]),
                     (last["x_mm"], last["y_mm"], last["z_mm"]))
    path = last["path_mm"]
    # The adjoint history "scores" when it leaves the shield for the external
    # source surface — in this app, when it transports out into the World.
    scored = any(s["volume"] == "World" for s in steps)
    # A track that stops mid-shield with no terminating step is an excerpt (the
    # committed example is trimmed), not a history that failed to score.
    terminated = scored or last["volume"] != first["volume"] or "Transportation" in last["event"]
    return {
        "terminated": terminated,
        "engine": "geant4", "track": index, "particle": track["particle"],
        # Parent 0 is the adjoint primary born at the detector — the population
        # SRTC's one-electron histories correspond to. Secondaries would count
        # extra chances to reach the source that SRTC never launched.
        "parent_id": track.get("parent_id", 0),
        "seed_mev": first["e_mev"], "source_mev": last["e_mev"],
        "shield_mm": None, "scored": scored, "score": 1.0 if scored else 0.0,
        "n_steps": len(steps), "path_mm": path, "displacement_mm": disp,
        "detour": path / disp if disp > 1e-9 else 1.0,
        "e_start_mev": first["e_mev"], "e_end_mev": last["e_mev"],
        "gain_mev_per_mm": (last["e_mev"] - first["e_mev"]) / path if path > 1e-9 else 0.0,
        "steps": steps,
    }


def load_jsonl(path):
    with open(path) as f:
        return [json.loads(l) for l in f if l.strip()]


def load_side(path):
    """A file is JSONL if it parses as such, else Geant4 verbose text."""
    with open(path) as f:
        head = f.readline()
    return load_jsonl(path) if head.lstrip().startswith("{") else parse_g4_verbose(path)


def run_srtc(binary, seed_mev, source_mev, shield_mm, n, seed, data_dir, out_path,
             want_steps=False):
    cmd = [binary, "debug-adjoint-track",
           "--seed-energy", str(seed_mev), "--source-energy", str(source_mev),
           "--shield-mm", str(shield_mm), "--n", str(n), "--seed", str(seed),
           "--data-dir", data_dir, "--output", out_path]
    if n > 1 and not want_steps:
        cmd.append("--summary-only")
    print("  $ " + " ".join(cmd), file=sys.stderr)
    subprocess.run(cmd, cwd=ROOT, check=True)
    return load_jsonl(out_path)


def mean(vals):
    vals = [v for v in vals if v is not None]
    return sum(vals) / len(vals) if vals else float("nan")


def compare(srtc, g4, tolerance):
    """The three-ingredient table. Returns True when every ingredient agrees."""
    rows = [
        ("reverse gain [MeV/mm]  (CSD)",
         mean([t["gain_mev_per_mm"] for t in srtc]),
         mean([t["gain_mev_per_mm"] for t in g4])),
        ("detour path/displacement (scattering)",
         mean([t["detour"] for t in srtc]),
         mean([t["detour"] for t in g4])),
        ("reached the source (scoring)",
         mean([1.0 if t["scored"] else 0.0 for t in srtc]),
         mean([1.0 if t["scored"] else 0.0 for t in g4])),
    ]
    # Excerpted Geant4 tracks cannot speak to scoring either way.
    inconclusive = {2} if not any(t.get("terminated", True) for t in g4) else set()
    print(f"\n{'ingredient':40} {'SRTC':>10} {'Geant4':>10} {'ratio':>8}  verdict")
    print("-" * 82)
    ok = True
    for row_i, (name, a, b) in enumerate(rows):
        if b and abs(b) > 1e-12:
            ratio = a / b
            good = abs(ratio - 1.0) <= tolerance
        else:
            # Geant4 gives zero (e.g. never scores): agreement means SRTC does too.
            ratio = float("nan")
            good = abs(a) <= 1e-12
        if row_i in inconclusive:
            verdict = "INCONCLUSIVE (Geant4 track is an excerpt)"
        else:
            ok &= good
            verdict = "OK" if good else "DIVERGES"
        rs = "     n/a" if math.isnan(ratio) else f"{ratio:8.2f}"
        print(f"{name:40} {a:10.4f} {b:10.4f} {rs}  {verdict}")
    # The gain rate depends on where the walk starts, so an unmatched pair of
    # seed energies makes the CSD row meaningless — say so rather than let it
    # read as a physics verdict.
    e_srtc = mean([t["e_start_mev"] for t in srtc])
    e_g4 = mean([t["e_start_mev"] for t in g4])
    print(f"\nhistories: SRTC {len(srtc)}, Geant4 {len(g4)}   tolerance ±{tolerance:.0%}")
    print(f"mean seed energy: SRTC {e_srtc:.3f} MeV, Geant4 {e_g4:.3f} MeV")
    if e_g4 > 0 and abs(e_srtc / e_g4 - 1.0) > 0.10:
        print("  ! seed energies differ by >10% — the CSD row is not a like-for-like\n"
              "    comparison until they are matched (`--run-srtc` matches the first\n"
              "    Geant4 track, which is only one of several here).")
    return ok


def print_steps(track, label, limit):
    print(f"\n--- {label}: first {limit} steps ---")
    print(f"{'i':>3} {'x':>8} {'y':>8} {'z':>8} {'E(MeV)':>9} {'path':>8}  event")
    for s in track.get("steps", [])[:limit]:
        print(f"{s['i']:3} {s.get('x_mm', 0):8.3f} {s.get('y_mm', 0):8.3f} "
              f"{s['z_mm']:8.3f} {s.get('e_mev', s.get('energy_mev', 0)):9.4f} "
              f"{s['path_mm']:8.3f}  {s.get('event', '')}")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--srtc", help="SRTC JSONL (from `srtc debug-adjoint-track`)")
    ap.add_argument("--geant4", required=True,
                    help="Geant4 /tracking/verbose text, or JSONL in the same schema")
    ap.add_argument("--run-srtc", action="store_true",
                    help="Run SRTC now, matching the Geant4 track's seed energy")
    ap.add_argument("--srtc-bin", default=os.path.join(ROOT, "target/release/srtc"))
    ap.add_argument("--data-dir", default=os.path.join(ROOT, "data/processed/jendl-5"))
    ap.add_argument("--n", type=int, default=1, help="SRTC histories when running it")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--shield-mm", type=float, default=2.0,
                    help="Shield the Geant4 macro used (its verbose output does not say)")
    ap.add_argument("--source-energy", type=float, default=None,
                    help="Defaults to the Geant4 track's final energy")
    ap.add_argument("--particle", default="adj_e-",
                    help="Geant4 particle to compare against (the app also emits "
                         "adj_gamma tracks, which are near-straight and would "
                         "dilute the electron detour). Pass 'all' to keep every track")
    ap.add_argument("--primaries-only", action="store_true", default=True,
                    help="Keep only Geant4 adjoint primaries (Parent ID 0), the "
                         "population SRTC's single-electron histories match")
    ap.add_argument("--all-generations", dest="primaries_only", action="store_false")
    ap.add_argument("--tolerance", type=float, default=0.25)
    ap.add_argument("--steps", type=int, default=0,
                    help="Also print this many steps of the first history on each side")
    ap.add_argument("--out", default=os.path.join(ROOT, "tests/comparisons/adjoint_track"))
    ap.add_argument("--emit-geant4-jsonl", metavar="PATH",
                    help="Write the parsed Geant4 side as JSONL and exit — a committed "
                         "reference lets this run without Geant4 installed")
    args = ap.parse_args()

    g4 = load_side(args.geant4)
    if args.particle != "all":
        g4 = [t for t in g4 if t.get("particle", args.particle) == args.particle]
    if args.primaries_only:
        g4 = [t for t in g4 if t.get("parent_id", 0) == 0]
    if not g4:
        sys.exit(f"no {args.particle} tracks found in {args.geant4}")

    if args.emit_geant4_jsonl:
        os.makedirs(os.path.dirname(os.path.abspath(args.emit_geant4_jsonl)), exist_ok=True)
        with open(args.emit_geant4_jsonl, "w") as f:
            for t in g4:
                f.write(json.dumps(t) + "\n")
        print(f"wrote {len(g4)} Geant4 track(s) -> {args.emit_geant4_jsonl}")
        return

    if args.run_srtc:
        os.makedirs(args.out, exist_ok=True)
        seed_mev = g4[0]["e_start_mev"]
        source_mev = args.source_energy if args.source_energy is not None else g4[0]["e_end_mev"]
        print(f"matching Geant4: seed {seed_mev:.3f} MeV -> source {source_mev:.3f} MeV, "
              f"{args.shield_mm} mm Al", file=sys.stderr)
        srtc = run_srtc(args.srtc_bin, seed_mev, source_mev, args.shield_mm,
                        args.n, args.seed, args.data_dir,
                        os.path.join(args.out, "srtc_track.jsonl"),
                        want_steps=bool(args.steps))
    elif args.srtc:
        srtc = load_side(args.srtc)
    else:
        sys.exit("give --srtc <file> or --run-srtc")

    if args.steps:
        print_steps(srtc[0], "SRTC", args.steps)
        print_steps(g4[0], "Geant4", args.steps)

    sys.exit(0 if compare(srtc, g4, args.tolerance) else 1)


if __name__ == "__main__":
    main()
