#!/usr/bin/env python3
"""Does the forward CH-MS effect collapse onto a range-scaled depth axis?

Reads the `map` lines emitted by
`sphere_forward_electron_probe::chms_map_energy_vs_range_fraction`, once per
`SRTC_E_CHMS` setting, and asks one question: is the CH-MS on/off dose ratio a
function of depth/range alone, or does it carry an explicit energy scale?

    python3 scripts/chms_map_analyse.py --off map_0.log --on map_1.log

A collapse says the feature is a property of how far through its CSDA range an
electron is. A spread says it is not, and the energy dependence is the clue.
"""
import argparse, math, re, sys

ROW = re.compile(
    r'^map\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+'
    r'([\d.e+-]+)\s+([\d.e+-]+)\s+([\d.e+-]+)')


def read(path):
    out = {}
    for ln in open(path):
        m = ROW.match(ln)
        if m:
            e0, rng, f, mm, dose, ef, gf = (float(x) for x in m.groups())
            out[(round(e0, 2), round(f, 2))] = dict(
                range=rng, mm=mm, dose=dose, e_flux=ef, g_flux=gf)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--off', required=True)
    ap.add_argument('--on', required=True)
    a = ap.parse_args()
    off, on = read(a.off), read(a.on)
    keys = sorted(set(off) & set(on))
    if not keys:
        sys.exit('no overlapping cells')

    energies = sorted({k[0] for k in keys})
    fracs = sorted({k[1] for k in keys})

    print('CSDA range in Al [g/cm2]')
    for e in energies:
        f0 = next(f for f in fracs if (e, f) in off)
        print(f'  {e:5.2f} MeV  {off[(e, f0)]["range"]:.4f}')

    print('\nCH-MS dose ratio (on / off)')
    print('  depth/range |' + ''.join(f'{e:>9.2f}' for e in energies) + '   spread')
    for f in fracs:
        vals = []
        row = f'{f:13.2f} |'
        for e in energies:
            k = (e, f)
            if k in off and off[k]['dose'] > 0:
                r = on[k]['dose'] / off[k]['dose']
                vals.append(r)
                row += f'{r:9.3f}'
            else:
                row += f'{"-":>9}'
        if len(vals) > 1:
            row += f'{max(vals)/min(vals):9.2f}x'
        print(row)

    # Collapse statistic: scatter of log-ratio within a fraction (across energy)
    # against scatter across fractions. If the feature is range-scaled the first
    # is small and the second is not.
    def spread(groups):
        tot = []
        for g in groups:
            if len(g) > 1:
                m = sum(math.log(x) for x in g) / len(g)
                tot.append(sum((math.log(x) - m) ** 2 for x in g) / (len(g) - 1))
        return math.sqrt(sum(tot) / len(tot)) if tot else float('nan')

    by_f = [[on[(e, f)]['dose'] / off[(e, f)]['dose']
             for e in energies if (e, f) in off and off[(e, f)]['dose'] > 0]
            for f in fracs]
    by_e = [[on[(e, f)]['dose'] / off[(e, f)]['dose']
             for f in fracs if (e, f) in off and off[(e, f)]['dose'] > 0]
            for e in energies]

    within_f, within_e = spread(by_f), spread(by_e)
    print(f'\nlog-ratio scatter within a depth/range (across energy): {within_f:.3f}')
    print(f'log-ratio scatter within an energy (across depth/range): {within_e:.3f}')
    if within_f == within_f and within_e == within_e:
        if within_f < 0.5 * within_e:
            print('-> COLLAPSES: the effect is a function of depth/range, not of energy.')
        elif within_e < 0.5 * within_f:
            print('-> does NOT collapse: the effect tracks energy, not depth/range.')
        else:
            print('-> inconclusive: comparable scatter both ways.')


if __name__ == '__main__':
    main()
