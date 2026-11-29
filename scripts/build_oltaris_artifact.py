#!/usr/bin/env python3
"""Build a self-contained HTML page overlaying SRTC 1D / 3D vs OLTARIS
transported proton spectra (one log-log panel per Al depth).

Reads the `overlay_*gcm2.csv` files from `srtc compare-oltaris --emit-3d` and
emits body-only HTML (inline SVG + CSS + JS, no external assets) suitable for
publishing as an Artifact or opening directly in a browser.

    python scripts/build_oltaris_artifact.py tests/comparisons/oltaris/1d -o page.html

No third-party deps (stdlib only).
"""
from __future__ import annotations

import argparse
import csv
import glob
import math
import os
import re

# Fixed categorical order — one CVD-safe hue per source, never cycled.
SOURCES = [
    ("srtc_1d", "SRTC 1D", "#2a78d6"),
    ("srtc_3d", "SRTC 3D", "#1baf7a"),
    ("oltaris", "OLTARIS", "#eda100"),
]
ORDER = [s[0] for s in SOURCES]
COLOR = {s[0]: s[2] for s in SOURCES}
LABEL = {s[0]: s[1] for s in SOURCES}

W, H = 300, 210            # panel plot area
PADL, PADR, PADT, PADB = 44, 10, 12, 30


def read_overlay(path):
    out = {}
    for r in csv.DictReader((l for l in open(path) if not l.startswith("#"))):
        try:
            e, nat, nrm = float(r["energy_MeV"]), float(r["flux_native"]), float(r["flux_unit_norm"])
        except (KeyError, ValueError):
            continue
        out.setdefault(r["source"], []).append((e, nat, nrm))
    return out


def depth_of(path):
    m = re.search(r"overlay_([0-9.]+)gcm2", os.path.basename(path))
    return float(m.group(1)) if m else math.inf


def log_bounds(vals):
    lo = min(vals)
    hi = max(vals)
    if lo <= 0:
        lo = min(v for v in vals if v > 0)
    return math.log10(lo), math.log10(hi)


def panel_svg(data, use_norm):
    curves = {}
    xs_all, ys_all = [], []
    for s in ORDER:
        pts = [(e, (nrm if use_norm else nat)) for (e, nat, nrm) in data.get(s, [])
               if e > 0 and (nrm if use_norm else nat) > 0]
        if pts:
            pts.sort()
            curves[s] = pts
            xs_all += [p[0] for p in pts]
            ys_all += [p[1] for p in pts]
    if not curves:
        return '<text x="150" y="105" text-anchor="middle" fill="#888">no data</text>'

    x0, x1 = log_bounds(xs_all)
    y0, y1 = log_bounds(ys_all)
    if x1 - x0 < 1e-9:
        x1 = x0 + 1
    if y1 - y0 < 1e-9:
        y1 = y0 + 1

    def sx(e):
        return PADL + (math.log10(e) - x0) / (x1 - x0) * W

    def sy(v):
        return PADT + H - (math.log10(v) - y0) / (y1 - y0) * H

    parts = []
    # decade gridlines
    for d in range(math.floor(x0), math.ceil(x1) + 1):
        gx = sx(10 ** d)
        if PADL - 1 <= gx <= PADL + W + 1:
            parts.append(f'<line x1="{gx:.1f}" y1="{PADT}" x2="{gx:.1f}" y2="{PADT+H}" class="grid"/>')
            parts.append(f'<text x="{gx:.1f}" y="{PADT+H+14}" class="tick" text-anchor="middle">1e{d}</text>')
    for d in range(math.floor(y0), math.ceil(y1) + 1):
        gy = sy(10 ** d)
        if PADT - 1 <= gy <= PADT + H + 1:
            parts.append(f'<line x1="{PADL}" y1="{gy:.1f}" x2="{PADL+W}" y2="{gy:.1f}" class="grid"/>')
            parts.append(f'<text x="{PADL-5}" y="{gy+3:.1f}" class="tick" text-anchor="end">1e{d}</text>')
    # curves
    for s in ORDER:
        if s not in curves:
            continue
        pth = " ".join(f'{"M" if i==0 else "L"}{sx(e):.1f},{sy(v):.1f}' for i, (e, v) in enumerate(curves[s]))
        parts.append(f'<path d="{pth}" fill="none" stroke="{COLOR[s]}" stroke-width="1.8"/>')
        for e, v in curves[s]:
            parts.append(f'<circle cx="{sx(e):.1f}" cy="{sy(v):.1f}" r="1.6" fill="{COLOR[s]}"/>')
    return "\n".join(parts)


def build(files, use_norm):
    panels = []
    for p in files:
        data = read_overlay(p)
        depth = depth_of(p)
        svg = panel_svg(data, use_norm)
        tot_w, tot_h = PADL + W + PADR, PADT + H + PADB
        panels.append(f'''<figure class="panel">
  <figcaption>{depth:g} g/cm² Al</figcaption>
  <svg viewBox="0 0 {tot_w} {tot_h}" width="100%" preserveAspectRatio="xMidYMid meet">{svg}</svg>
</figure>''')
    return "\n".join(panels)


def read_dose(dir_):
    """Return [(depth, oltaris, srtc1d, ratio, olt_peak, mc_peak), ...]."""
    path = os.path.join(dir_, "dose_comparison.csv")
    if not os.path.exists(path):
        return []
    rows = []
    for r in csv.DictReader((l for l in open(path) if not l.startswith("#"))):
        try:
            rows.append((
                float(r["depth_g_cm2"]), float(r["oltaris_dose_rad_day"]),
                float(r["rust_mc_dose_rad_day"]), float(r["ratio"]),
                float(r["oltaris_peak_MeV"]), float(r["rust_mc_peak_MeV"]),
            ))
        except (KeyError, ValueError):
            continue
    return sorted(rows)


def dose_ratio_svg(dose):
    """SRTC-1D / OLTARIS dose ratio vs depth (log-x depth, linear ratio)."""
    pts = [(d, ratio) for (d, _, _, ratio, *_ ) in dose if d > 0 and ratio > 0]
    if not pts:
        return ""
    w, h, pl, pr, pt, pb = 560, 190, 46, 14, 10, 28
    xs = [math.log10(d) for d, _ in pts]
    x0, x1 = min(xs), max(xs)
    y0, y1 = 0.0, max(1.05, max(r for _, r in pts) * 1.05)

    def sx(d):
        return pl + (math.log10(d) - x0) / (x1 - x0) * w

    def sy(r):
        return pt + h - (r - y0) / (y1 - y0) * h

    out = []
    # unity reference
    out.append(f'<line x1="{pl}" y1="{sy(1.0):.1f}" x2="{pl+w}" y2="{sy(1.0):.1f}" '
               f'stroke="var(--muted)" stroke-width="1" stroke-dasharray="3 3"/>')
    out.append(f'<text x="{pl+w}" y="{sy(1.0)-4:.1f}" class="tick" text-anchor="end">OLTARIS = 1.0</text>')
    for r in (0.5, 1.0):
        out.append(f'<text x="{pl-6}" y="{sy(r)+3:.1f}" class="tick" text-anchor="end">{r:g}</text>')
    for d in [0.05, 0.5, 5, 50]:
        if x0 <= math.log10(d) <= x1:
            out.append(f'<text x="{sx(d):.1f}" y="{pt+h+16:.1f}" class="tick" text-anchor="middle">{d:g}</text>')
    path = " ".join(f'{"M" if i==0 else "L"}{sx(d):.1f},{sy(r):.1f}' for i, (d, r) in enumerate(pts))
    out.append(f'<path d="{path}" fill="none" stroke="#e34948" stroke-width="2.2"/>')
    for d, r in pts:
        out.append(f'<circle cx="{sx(d):.1f}" cy="{sy(r):.1f}" r="2.6" fill="#e34948"/>')
    out.append(f'<text x="{pl+w/2:.0f}" y="{pt+h+27:.0f}" class="axlab" text-anchor="middle">Al shield depth (g/cm²)</text>')
    return f'<svg viewBox="0 0 {pl+w+pr} {pt+h+pb}" width="100%">{"".join(out)}</svg>'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dir")
    ap.add_argument("-o", "--out", default="oltaris_spectra.html")
    args = ap.parse_args()
    files = sorted(glob.glob(os.path.join(args.dir, "overlay_*gcm2.csv")), key=depth_of)
    if not files:
        raise SystemExit(f"no overlay_*gcm2.csv in {args.dir}")

    dose = read_dose(args.dir)
    ratio_chart = dose_ratio_svg(dose)

    # Differential-peak energy per depth (from the overlays) for the two 1D/reference
    # curves — this is the honest peak, unlike the raw-count peak in dose_comparison.csv.
    def diff_peak(depth_file, src):
        d = read_overlay(depth_file)
        pos = [(e, nat) for (e, nat, _) in d.get(src, []) if e > 0 and nat > 0]
        return max(pos, key=lambda t: t[1])[0] if pos else None

    mid = min(files, key=lambda f: abs(depth_of(f) - 1.0))  # ~1 g/cm² exemplar
    s_mid, o_mid = diff_peak(mid, "srtc_1d"), diff_peak(mid, "oltaris")
    if dose:
        deep = dose[-1]
        peak_line = ""
        if s_mid and o_mid:
            peak_line = (f" After correcting a corrupt sub-5-MeV proton stopping-power table "
                         f"(non-monotonic, ~5× too low near end-of-range), the transmitted "
                         f"spectral shape now tracks OLTARIS — the peak sits at {s_mid:.0f} MeV "
                         f"at {depth_of(mid):g} g/cm² vs OLTARIS {o_mid:.0f} MeV, and the earlier "
                         f"3–4× low-energy pile-up is gone.")
        finding = (f"{peak_line.strip()} What remains is a roughly uniform ~40–50% transmitted-"
                   f"fluence deficit (flat across energy), i.e. an absolute-normalization issue "
                   f"rather than a spectral-shape one — visible as the integral dose deficit that "
                   f"grows with depth to {deep[3]:.2f}× at {deep[0]:g} g/cm². (Differential dΦ/dE "
                   f"throughout; SRTC per-bin/per-group tallies are width-normalized to match "
                   f"OLTARIS per-MeV flux.)")
    else:
        finding = ""

    native = build(files, False)
    shape = build(files, True)
    legend = " ".join(
        f'<span class="lg"><i style="background:{c}"></i>{lbl}</span>' for _, lbl, c in SOURCES
    )

    summary = ""
    if dose:
        summary = f'''<section class="summary">
  <div class="finding">
    <span class="eyebrow">Headline</span>
    <p>{finding}</p>
  </div>
  <figure class="ratio-card">
    <figcaption>SRTC&nbsp;1D&nbsp;/&nbsp;OLTARIS proton dose vs depth</figcaption>
    {ratio_chart}
  </figure>
</section>'''

    html = f'''<style>
:root {{
  --ink:#12130f; --muted:#5c5e54; --surface:#faf9f5; --grid:#e7e6df;
  --card:#ffffff; --border:#e3e2d9; --eyebrow:#8a8c7f;
}}
@media (prefers-color-scheme: dark) {{ :root {{
  --ink:#f4f4ee; --muted:#adaf9f; --surface:#14150f; --grid:#2f302a;
  --card:#1c1d16; --border:#31322a; --eyebrow:#8f9182;
}} }}
:root[data-theme="dark"] {{
  --ink:#f4f4ee; --muted:#adaf9f; --surface:#14150f; --grid:#2f302a;
  --card:#1c1d16; --border:#31322a; --eyebrow:#8f9182;
}}
:root[data-theme="light"] {{
  --ink:#12130f; --muted:#5c5e54; --surface:#faf9f5; --grid:#e7e6df;
  --card:#ffffff; --border:#e3e2d9; --eyebrow:#8a8c7f;
}}
* {{ box-sizing: border-box; }}
body {{ font-family: ui-sans-serif, system-ui, -apple-system, "Segoe UI", sans-serif;
  color: var(--ink); background: var(--surface); margin: 0; padding: 26px 24px 40px;
  line-height: 1.5; }}
.wrap {{ max-width: 1180px; margin: 0 auto; }}
h1 {{ font-size: 21px; letter-spacing: -0.01em; margin: 0 0 5px; text-wrap: balance; }}
p.sub {{ color: var(--muted); margin: 0 0 20px; font-size: 13.5px; max-width: 78ch; }}
.summary {{ display:grid; grid-template-columns: minmax(280px, 1fr) minmax(320px, 1.15fr);
  gap:16px; margin-bottom:22px; align-items:stretch; }}
@media (max-width: 720px) {{ .summary {{ grid-template-columns: 1fr; }} }}
.finding, .ratio-card {{ background:var(--card); border:1px solid var(--border);
  border-radius:12px; padding:16px 18px; margin:0; }}
.ratio-card {{ display:flex; flex-direction:column; }}
.eyebrow {{ font-size:11px; text-transform:uppercase; letter-spacing:0.09em;
  color:var(--eyebrow); font-weight:600; }}
.finding p {{ margin:8px 0 0; font-size:14px; }}
.finding b {{ font-variant-numeric: tabular-nums; }}
figcaption {{ font-size:12.5px; font-weight:600; margin:0 0 6px; color:var(--ink); }}
.bar {{ display:flex; align-items:center; gap:18px; flex-wrap:wrap; margin:0 0 14px;
  position:sticky; top:0; background:var(--surface); padding:8px 0; z-index:2; }}
.lg {{ font-size:13px; color:var(--muted); display:inline-flex; align-items:center; gap:7px;
  font-variant-numeric: tabular-nums; }}
.lg i {{ width:16px; height:3px; border-radius:2px; display:inline-block; }}
button {{ font: inherit; font-size:13px; padding:6px 13px; border:1px solid var(--border);
  background:var(--card); color:var(--muted); border-radius:8px; cursor:pointer;
  transition: color .12s, border-color .12s; }}
button:hover {{ color:var(--ink); }}
button.on {{ border-color:#2a78d6; color:#2a78d6; font-weight:600; }}
button:focus-visible {{ outline:2px solid #2a78d6; outline-offset:2px; }}
.grid-panels {{ display:grid; grid-template-columns: repeat(auto-fill, minmax(230px, 1fr)); gap:12px; }}
.panel {{ margin:0; background:var(--card); border:1px solid var(--border);
  border-radius:10px; padding:9px 9px 3px; }}
.panel figcaption {{ font-size:12.5px; margin:1px 3px 3px;
  font-variant-numeric: tabular-nums; }}
svg {{ display:block; }}
svg .grid {{ stroke: var(--grid); stroke-width:1; }}
svg .tick {{ fill: var(--muted); font-size:9px;
  font-family: ui-monospace, "SF Mono", Menlo, monospace; }}
svg .axlab {{ fill: var(--muted); font-size:10px; }}
</style>

<div class="wrap">
<h1>Transported proton spectrum — SRTC 1D / 3D vs OLTARIS</h1>
<p class="sub">IRENE AP9 (350×350&nbsp;km, 53°) protons through aluminium: transmitted spectrum at each shield
depth. SRTC 1D is the continuous-energy forward Monte Carlo; SRTC 3D is the multigroup solid-Si-sphere forward MC
behind an Al shell; OLTARIS is the reference. Each panel is log–log <b>differential flux dΦ/dE (per MeV)</b> vs
energy — SRTC per-bin/per-group tallies are width-normalized to match OLTARIS. Absolute normalizations still
differ between codes and geometries, so switch to <b>Shape</b> to compare spectral shapes on a unit-integral basis.</p>

{summary}

<div class="bar">
  {legend}
  <span style="flex:1"></span>
  <button id="b-native" class="on" onclick="setMode('native')">Native flux</button>
  <button id="b-shape" onclick="setMode('shape')">Shape (unit-integral)</button>
</div>
<div id="native" class="grid-panels">{native}</div>
<div id="shape" class="grid-panels" hidden>{shape}</div>
</div>
<script>
function setMode(m){{
  document.getElementById('native').hidden = m!=='native';
  document.getElementById('shape').hidden = m!=='shape';
  document.getElementById('b-native').classList.toggle('on', m==='native');
  document.getElementById('b-shape').classList.toggle('on', m==='shape');
}}
</script>'''
    with open(args.out, "w") as fh:
        fh.write(html)
    print(f"wrote {args.out} ({len(files)} depths)")


if __name__ == "__main__":
    main()
