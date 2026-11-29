#!/usr/bin/env python3
"""Accuracy of 3D multigroup electron and photon transport, by configuration.

Builds one table from the `mono ... dose ... e_flux ... g_flux` lines emitted by
`sphere_forward_electron_probe::mono_electron_sphere_forward_dose_depth`, one log
per (SRTC_E_CSD_BRANCH_FIX, SRTC_E_CHMS) setting.

Two metrics, both chosen because they need no cross-code normalisation:

  electron  dose-depth SHAPE against geant4_rad_day, each curve normalised to its
            own 1 mm value. Runs use SRTC_SPHERE_NO_EXIT_CORR=1, so absolute dose
            is not comparable and only shape is.

  photon    the gamma/electron flux ratio at each depth, against Geant4's
            gamma/e- track-length ratio from the same reference's spectrum files.
            A ratio of ratios: independent of either code's source normalisation,
            and a direct read on bremsstrahlung yield and photon transport.
"""
import argparse, csv, math, os, re, sys

MONO = re.compile(
    r'^mono ([\d.]+) MeV, ([\d.]+) mm: dose ([\d.e+-]+)\s+e_flux ([\d.e+-]+).*?g_flux ([\d.e+-]+)')


def read_srtc(path):
    out = {}
    for ln in open(path):
        m = MONO.match(ln)
        if m:
            _, mm, dose, ef, gf = m.groups()
            out[float(mm)] = dict(dose=float(dose), e=float(ef), g=float(gf))
    return out


def read_g4_dose(ref):
    return {float(r['shield_mm']): float(r['geant4_rad_day'])
            for r in csv.DictReader(open(os.path.join(ref, 'dose_depth.csv')))}


def read_g4_species(ref, mm):
    """gamma/e- track-length ratio at one depth, or None if the file is absent."""
    tag = (f'{mm:g}'.replace('.', 'p')) + 'mm'
    path = os.path.join(ref, f'spectrum_{tag}.csv')
    if not os.path.isfile(path):
        return None
    tot = {}
    for r in csv.DictReader(open(path)):
        tot[r['species']] = tot.get(r['species'], 0.0) + float(r['tracklen_mm_per_src'])
    e, g = tot.get('e-', 0.0), tot.get('gamma', 0.0)
    return (g / e) if e > 0 else None


def rms_log_shape(srtc, g4, depths, norm=1.0):
    v = []
    for d in depths:
        if d in srtc and d in g4 and srtc[d]['dose'] > 0 and srtc.get(norm, {}).get('dose', 0) > 0:
            v.append(math.log(srtc[d]['dose'] / srtc[norm]['dose'])
                     - math.log(g4[d] / g4[norm]))
    return math.sqrt(sum(x * x for x in v) / len(v)) if v else float('nan')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ref', default='geant4/sphere_dose/reference/mono_e5')
    ap.add_argument('--label', action='append', required=True,
                    help='NAME=path/to/log, repeatable')
    a = ap.parse_args()

    runs = {}
    for spec in a.label:
        name, _, path = spec.partition('=')
        runs[name] = read_srtc(path)

    g4 = read_g4_dose(a.ref)
    depths = sorted(set(g4) & set.intersection(*[set(r) for r in runs.values()]))
    if not depths:
        sys.exit('no overlapping depths')

    print(f'reference: {a.ref}   depths [mm]: ' + ', '.join(f'{d:g}' for d in depths))
    print('\n== ELECTRON: dose-depth shape vs Geant4 (each curve normalised to its own 1 mm) ==')
    hdr = f'{"config":<22}' + ''.join(f'{d:>8g}' for d in depths) + f'{"RMS log":>10}'
    print(hdr)
    for name, r in runs.items():
        row = f'{name:<22}'
        for d in depths:
            row += f'{(r[d]["dose"]/r[1.0]["dose"])/(g4[d]/g4[1.0]):8.3f}'
        row += f'{rms_log_shape(r, g4, depths):10.3f}'
        print(row)

    g4r = {d: read_g4_species(a.ref, d) for d in depths}
    have = [d for d in depths if g4r[d]]
    if have:
        print('\n== PHOTON: (gamma/e-) flux ratio, SRTC / Geant4 ==')
        print(f'{"config":<22}' + ''.join(f'{d:>8g}' for d in have) + f'{"geo-mean":>10}')
        for name, r in runs.items():
            row, vals = f'{name:<22}', []
            for d in have:
                srtc_ratio = (r[d]['g'] / r[d]['e']) if r[d]['e'] > 0 else float('nan')
                v = srtc_ratio / g4r[d]
                vals.append(v)
                row += f'{v:8.3f}'
            gm = math.exp(sum(math.log(v) for v in vals if v > 0) / len(vals))
            print(row + f'{gm:10.3f}')
        print(f'\n{"Geant4 gamma/e- itself":<22}' + ''.join(f'{g4r[d]:8.3f}' for d in have))


if __name__ == '__main__':
    main()
