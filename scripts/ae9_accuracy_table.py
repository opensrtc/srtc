#!/usr/bin/env python3
"""AE9 electron dose vs depth: SRTC 3D multigroup forward against BOTH external codes.

geant4/sphere_dose/reference/ae9_electron/dose_depth.csv carries a Geant4 column
and a Shield2Dose column for the same geometry and detector convention, so one
SRTC run is scored against both. Where the two references disagree — they do at
8 mm, G4/S2D = 0.66 — neither can arbitrate alone, and the table says so by
showing both.

Shape (normalised to 1 mm) and absolute are both reported: the runs use
SRTC_SPHERE_NO_EXIT_CORR=1, so absolute carries a known offset and is shown for
trend, not as an accuracy claim.
"""
import argparse, csv, math, re, sys

ROW = re.compile(r'^ae9 ([\d.]+) ([\d.e+-]+) ([\d.e+-]+) ([\d.e+-]+)')


def read(path):
    out = {}
    for ln in open(path):
        m = ROW.match(ln)
        if m:
            mm, dose, e, g = m.groups()
            out[float(mm)] = dict(dose=float(dose), e=float(e), g=float(g))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ref', default='geant4/sphere_dose/reference/ae9_electron/dose_depth.csv')
    ap.add_argument('--label', action='append', required=True)
    a = ap.parse_args()

    g4, s2d = {}, {}
    for r in csv.DictReader(open(a.ref)):
        d = float(r['shield_mm'])
        g4[d] = float(r['geant4_rad_day'])
        try:
            v = float(r['shield2dose_rad_day'])
            if v == v:
                s2d[d] = v
        except ValueError:
            pass

    runs = {}
    for spec in a.label:
        name, _, path = spec.partition('=')
        runs[name] = read(path)
    depths = sorted(set(g4) & set.intersection(*[set(r) for r in runs.values()]))
    if not depths:
        sys.exit('no overlapping depths')

    print('AE9 trapped electrons, solid Al sphere, Si point detector')
    print('depths [mm]: ' + ', '.join(f'{d:g}' for d in depths))
    print(f'\nreference agreement, Geant4 / Shield2Dose: ' +
          '  '.join(f'{d:g}mm {g4[d]/s2d[d]:.3f}' for d in depths if d in s2d))

    for title, ref in (('GEANT4', g4), ('SHIELD2DOSE', s2d)):
        have = [d for d in depths if d in ref]
        if not have:
            continue
        print(f'\n== vs {title}: dose-depth SHAPE (each curve normalised to its own 1 mm) ==')
        print(f'{"config":<16}' + ''.join(f'{d:>8g}' for d in have) + f'{"RMS log":>10}')
        for name, r in runs.items():
            row, v = f'{name:<16}', []
            for d in have:
                x = (r[d]['dose'] / r[1.0]['dose']) / (ref[d] / ref[1.0])
                v.append(math.log(x))
                row += f'{x:8.3f}'
            print(row + f'{math.sqrt(sum(y*y for y in v)/len(v)):10.3f}')

    print('\n== photon fraction of total flux in the detector (SRTC) ==')
    print(f'{"config":<16}' + ''.join(f'{d:>8g}' for d in depths))
    for name, r in runs.items():
        row = f'{name:<16}'
        for d in depths:
            tot = r[d]['e'] + r[d]['g']
            row += f'{(r[d]["g"]/tot if tot > 0 else 0):8.3f}'
        print(row)


if __name__ == '__main__':
    main()
