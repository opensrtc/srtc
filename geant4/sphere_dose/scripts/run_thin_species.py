#!/usr/bin/env python3
"""Thin-target secondary-species reference: Geant4 `sphere_dose` in GEOMETRY=box.

A mono pencil beam (proton or neutron) at normal incidence on a thin shield slab
(~1 g/cm²) with the 0.2 mm Si detector behind it — the slab of
`run_slab_sweep.py` — run in `--chunks` independent seeds. Writes to `--out-dir`:

  source_spectrum.txt  the mono line fed to SPECTRUM_FILE
  species_totals.csv   per species: integrated Si track length per source [mm],
                       the chunk-to-chunk standard error of that mean, and the
                       Si energy deposit per source (row `si_edep_MeV`)
  spectrum.csv         the chunk-mean per-species spectrum (same columns as the
                       other slab references)

Both CSVs start with `#` lines recording the command, events and physics list.
Consumed by `tests/species_production.rs`.

Usage:
  source "$G4_INSTALL"/bin/geant4.sh
  G4FORCENUMBEROFTHREADS=24 python3 scripts/run_thin_species.py --particle proton \
      --energy 100 --material G4_Al --thick-mm 4 --events-per-chunk 1000000 \
      --chunks 10 --out-dir reference/thin_p100_al
"""
import argparse
import math
import os
import re
import subprocess
import sys


# Species written to spectrum.csv (species_totals.csv keeps every species,
# recoil ions included).
LIGHT_SPECIES = ["e-", "e+", "gamma", "proton", "neutron", "deuteron", "triton", "He3", "alpha"]


def run_chunk(app, env):
    e = dict(os.environ)
    e.update({k: str(v) for k, v in env.items()})
    out = subprocess.run([app], env=e, capture_output=True, text=True).stdout
    res = {}
    for line in out.splitlines():
        if line.startswith("RESULT"):
            for k, v in re.findall(r"(\w+)=([0-9.eE+\-]+)", line):
                res[k] = float(v)
    return res


def read_spectrum(path):
    rows = {}
    with open(path) as f:
        next(f)
        for line in f:
            sp, lo, hi, mid, w = line.strip().split(",")
            rows.setdefault(sp, []).append((float(lo), float(hi), float(mid), float(w)))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--app", default="build/sphere_dose")
    ap.add_argument("--particle", required=True)
    ap.add_argument("--energy", type=float, required=True, help="beam energy [MeV]")
    ap.add_argument("--material", required=True, help="NIST shield material, e.g. G4_Al")
    ap.add_argument("--thick-mm", type=float, required=True)
    ap.add_argument("--det-thick-mm", type=float, default=0.2)
    ap.add_argument("--slab-lateral-mm", type=float, default=200.0)
    ap.add_argument("--events-per-chunk", type=int, default=1_000_000)
    ap.add_argument("--chunks", type=int, default=10)
    ap.add_argument("--seed0", type=int, default=1)
    ap.add_argument("--physlist", default="FTFP_BERT_EMZ")
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()

    os.makedirs(a.out_dir, exist_ok=True)
    src = os.path.join(a.out_dir, "source_spectrum.txt")
    with open(src, "w") as f:
        f.write("# energy_MeV  flux (mono)\n")
        f.write(f"{a.energy:g}  1.0\n{a.energy * 1.00001:g}  1.0\n")
    emax = max(100.0, 2.0 * a.energy)
    tmp = os.path.join(a.out_dir, ".chunk_spectrum.csv")
    per_chunk_totals = []  # [{species: tracklen}]
    per_chunk_edep = []
    spec_sum = {}
    for c in range(a.chunks):
        seed = a.seed0 + c
        env = {
            "GEOMETRY": "box", "SHIELD_THICK_MM": a.thick_mm,
            "DET_THICK_MM": a.det_thick_mm, "SLAB_LATERAL_MM": a.slab_lateral_mm,
            "SHIELD_MATERIAL": a.material, "PARTICLE": a.particle,
            "SPECTRUM_FILE": src, "N_EVENTS": a.events_per_chunk,
            "PHYSLIST": a.physlist, "SEED": seed, "SPEC_EMAX_MEV": emax,
            "SPECTRUM_OUT": tmp,
        }
        res = run_chunk(a.app, env)
        if not res or res.get("n", 0) <= 0:
            sys.exit(f"chunk {c} (seed {seed}): app produced no RESULT")
        rows = read_spectrum(tmp)
        tot = {sp: sum(r[3] for r in v) for sp, v in rows.items()}
        per_chunk_totals.append(tot)
        per_chunk_edep.append(res["edep_MeV"] / res["n"])
        for sp, v in rows.items():
            acc = spec_sum.setdefault(sp, [[r[0], r[1], r[2], 0.0] for r in v])
            for i, r in enumerate(v):
                acc[i][3] += r[3]
        print(f"  chunk {c + 1}/{a.chunks} seed {seed}: edep/src {per_chunk_edep[-1]:.4e} MeV",
              flush=True)
    os.remove(tmp)

    k = a.chunks
    header = [
        f"# Geant4 thin-target species reference: {a.particle} {a.energy:g} MeV mono pencil,"
        f" {a.thick_mm:g} mm {a.material}, {a.det_thick_mm:g} mm G4_Si behind,"
        f" slab {a.slab_lateral_mm:g} mm wide",
        f"# physics list {a.physlist}; {k} chunks x {a.events_per_chunk} events"
        f" (seeds {a.seed0}..{a.seed0 + k - 1}); se = chunk-to-chunk standard error",
        f"# Geant4 install: {os.environ.get('G4INSTALL', os.environ.get('G4_INSTALL', 'unknown'))}",
        "# command: G4FORCENUMBEROFTHREADS=24 python3 scripts/run_thin_species.py"
        f" --particle {a.particle} --energy {a.energy:g} --material {a.material}"
        f" --thick-mm {a.thick_mm:g} --events-per-chunk {a.events_per_chunk}"
        f" --chunks {k} --out-dir {a.out_dir}",
    ]

    def mean_se(xs):
        m = sum(xs) / len(xs)
        if len(xs) < 2:
            return m, 0.0
        var = sum((x - m) ** 2 for x in xs) / (len(xs) - 1)
        return m, math.sqrt(var / len(xs))

    species = sorted({sp for t in per_chunk_totals for sp in t})
    with open(os.path.join(a.out_dir, "species_totals.csv"), "w") as f:
        f.write("\n".join(header) + "\n")
        f.write("species,tracklen_mm_per_src,se_mm_per_src\n")
        m, se = mean_se(per_chunk_edep)
        f.write(f"si_edep_MeV,{m:.6e},{se:.6e}\n")
        for sp in species:
            m, se = mean_se([t.get(sp, 0.0) for t in per_chunk_totals])
            if m > 0.0:
                f.write(f"{sp},{m:.6e},{se:.6e}\n")
    with open(os.path.join(a.out_dir, "spectrum.csv"), "w") as f:
        f.write("\n".join(header) + "\n")
        f.write("species,e_lo_MeV,e_hi_MeV,e_mid_MeV,tracklen_mm_per_src\n")
        for sp in [s for s in LIGHT_SPECIES if s in spec_sum]:
            rows = spec_sum[sp]
            if sum(r[3] for r in rows) <= 0.0:
                continue
            for lo, hi, mid, w in rows:
                f.write(f"{sp},{lo:.6g},{hi:.6g},{mid:.6g},{w / k:.6e}\n")
    print(f"wrote {a.out_dir}/species_totals.csv and spectrum.csv")


if __name__ == "__main__":
    main()
