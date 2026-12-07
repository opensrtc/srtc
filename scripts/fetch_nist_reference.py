#!/usr/bin/env python3
"""Fetch the NIST reference tables the cross-section suite compares against.

Writes data/fixtures/nist/:
  xcom.csv   photon mass attenuation partials (XCOM, standard grid 10 keV-100 MeV)
             for the elements below; compounds follow by Bragg additivity, which
             is exact for photons and is how XCOM itself builds them.
  estar.csv  electron collision / radiative / total stopping and CSDA range
  pstar.csv  proton electronic / nuclear / total stopping and CSDA range
  astar.csv  alpha electronic / nuclear / total stopping and CSDA range

for H, C (graphite), O, Al, Si, Fe, Cu, W and (STAR only) water and
polyethylene — the elements and compounds the CI physics library carries.

  python3 scripts/fetch_nist_reference.py

Sources: https://physics.nist.gov/PhysRefData/Xcom/ and
https://physics.nist.gov/PhysRefData/Star/Text/ (Berger, Coursey, Zucker,
Chang; Berger, Hubbell, Seltzer et al.). Re-running overwrites the files; the
header of each records the date it was fetched.
"""
import datetime
import os
import re
import subprocess

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
OUT = os.path.join(ROOT, "data/fixtures/nist")
NUM = re.compile(r"\d\.\d+E[+-]\d\d")

ELEMENTS = [(1, "H"), (6, "C"), (8, "O"), (13, "Al"), (14, "Si"), (26, "Fe"), (29, "Cu"), (74, "W")]
# STAR material codes
STAR = [("H", "001"), ("C", "906"), ("O", "008"), ("Al", "013"), ("Si", "014"),
        ("Fe", "026"), ("Cu", "029"), ("W", "074"), ("water", "276"), ("polyethylene", "221")]


def post(url, args):
    out = subprocess.run(["curl", "-s", "-m", "120", "-X", "POST", url, *args],
                         check=True, capture_output=True, text=True).stdout
    return re.sub(r"<[^>]*>", " ", out)


def rows(text, ncols):
    """Data rows: lines whose leading tokens are ncols numbers."""
    out = []
    for line in text.splitlines():
        nums = NUM.findall(line.replace(" ", "")) if "E" in line else []
        if len(nums) >= ncols:
            out.append([float(x) for x in nums[:ncols]])
    return out


def xcom(z):
    text = post("https://physics.nist.gov/cgi-bin/Xcom/xcom3_1",
                ["--data", f"ZNum={z}&OutOpt=PIC&Graph0=on&NumAdd=1&Energies=&Output=on"
                           "&WindowXmin=0.01&WindowXmax=100&ResizeFlag=on"])
    out = []
    for line in text.splitlines():
        toks = line.split()
        # optional edge label (e.g. "K") before the energy
        nums = [t for t in toks if NUM.fullmatch(t)]
        if len(nums) == 8:
            out.append([float(x) for x in nums])
    return out


def star(prog, code):
    script = "e_table.pl" if prog == "ESTAR" else "ap_table.pl"
    args = ["-F", f"matno={code}", "-F", "GraphType=None", "-F", "ShowDefault=on", "-F", "Energies="]
    if prog != "ESTAR":
        args += ["-F", f"prog={prog}"]
    text = post(f"https://physics.nist.gov/cgi-bin/Star/{script}", args)
    out = []
    for line in text.splitlines():
        nums = NUM.findall(line.replace(" ", ""))
        if len(nums) >= 5:
            out.append([float(x) for x in nums[:5]])
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    today = datetime.date.today().isoformat()
    with open(os.path.join(OUT, "xcom.csv"), "w") as f:
        f.write(f"# NIST XCOM, standard grid 0.01-100 MeV, fetched {today} by "
                "scripts/fetch_nist_reference.py. cm^2/g.\n")
        f.write("element,z,energy_mev,coherent,incoherent,photoelectric,pair_nuclear,"
                "pair_electron,total_with_coherent,total_without_coherent\n")
        for z, sym in ELEMENTS:
            rs = xcom(z)
            assert len(rs) > 30, f"XCOM {sym}: {len(rs)} rows"
            for r in rs:
                f.write(f"{sym},{z}," + ",".join(f"{v:.4e}" for v in r) + "\n")
            print(f"XCOM {sym}: {len(rs)} rows")
    heads = {
        "ESTAR": "collision,radiative,total,csda_range",
        "PSTAR": "electronic,nuclear,total,csda_range",
        "ASTAR": "electronic,nuclear,total,csda_range",
    }
    for prog, head in heads.items():
        with open(os.path.join(OUT, prog.lower() + ".csv"), "w") as f:
            f.write(f"# NIST {prog}, default grid, fetched {today} by "
                    "scripts/fetch_nist_reference.py. MeV cm^2/g; range g/cm^2.\n")
            f.write(f"material,energy_mev,{head}\n")
            for name, code in STAR:
                rs = star(prog, code)
                assert len(rs) > 50, f"{prog} {name}: {len(rs)} rows"
                for r in rs:
                    f.write(f"{name}," + ",".join(f"{v:.4e}" for v in r) + "\n")
                print(f"{prog} {name}: {len(rs)} rows")


if __name__ == "__main__":
    main()
