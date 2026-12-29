//! ENDF-6 MF5 (secondary-neutron energy distributions) parser.
//!
//! The older evaluation format: MF5 gives the energy spectrum of the neutrons
//! a reaction emits and MF4 their angle; how many there are follows from the MT.
//! JENDL-5 still uses it for the continuum channels (MT16, 22, 28, 32, 33, 91)
//! of B, C, N, O, Mg, P, S and Ar, which is every one of its nuclides that has
//! those channels without MF6. Two laws occur there and are read here:
//!
//! - **LF=1**, an arbitrary tabulated spectrum per incident energy;
//! - **LF=9**, evaporation, `f(E′) ∝ E′·exp(−E′/θ(E))` for `0 ≤ E′ ≤ E − U`.
//!
//! Any other law, or a spectrum split into several partial ones (fission),
//! returns `None` and the caller keeps its nominal products.

use crate::endf_mf6::{mf_lines, Cursor};

/// Emission spectra, `(incident [eV], [(E′ [eV], density)])`, incident
/// energies ascending. The densities are not normalised.
pub type NeutronSpectra = Vec<(f64, Vec<(f64, f64)>)>;

/// Points of an LF=9 spectrum, uniform up to its endpoint or to
/// [`EVAPORATION_TAIL`] temperatures, whichever is lower.
const EVAPORATION_POINTS: usize = 100;
/// Temperatures after which an evaporation spectrum is cut (e⁻¹⁵ of its scale).
const EVAPORATION_TAIL: f64 = 15.0;
/// Incident energies per decade at which an LF=9 law is tabulated.
const EVAPORATION_PER_DECADE: f64 = 60.0;

/// The neutron emission spectra of `(MF=5, MT=mt)`, or `None` when the file
/// has none or gives them in a form this does not read.
pub fn parse_mf5_spectra(text: &str, mt: u32) -> Option<NeutronSpectra> {
    let lines = mf_lines(text, 5, mt);
    if lines.is_empty() {
        return None;
    }
    let mut cur = Cursor { lines, pos: 0 };
    let (_, _, _, _, nk, _) = cur.cont()?;
    if nk != 1 {
        return None;
    }
    // The partial's probability p(E) (1 throughout when NK = 1) carries U and LF.
    let (u_ev, _, _, lf, probability) = cur.tab1()?;
    let tables = match lf {
        1 => {
            let (_, ne) = cur.tab2()?;
            let mut out = Vec::with_capacity(ne.max(0) as usize);
            for _ in 0..ne.max(0) {
                let (_, e_in, _, _, g) = cur.tab1()?;
                out.push((e_in, g));
            }
            out
        }
        9 => {
            let (_, _, _, _, theta) = cur.tab1()?;
            evaporation_tables(u_ev, &theta, probability.last()?.0)
        }
        _ => return None,
    };
    let tables: NeutronSpectra = tables
        .into_iter()
        .filter(|(e, t)| *e > 0.0 && t.len() > 1)
        .collect();
    (!tables.is_empty()).then_some(tables)
}

fn evaporation_tables(u_ev: f64, theta: &[(f64, f64)], top_ev: f64) -> NeutronSpectra {
    let at = |e: f64| -> f64 {
        let k = theta.partition_point(|p| p.0 <= e);
        if k == 0 {
            return theta.first().map_or(0.0, |p| p.1);
        }
        if k == theta.len() {
            return theta[k - 1].1;
        }
        let ((x0, y0), (x1, y1)) = (theta[k - 1], theta[k]);
        y0 + (y1 - y0) * (e - x0) / (x1 - x0)
    };
    // The spectrum has no width at E = U: start just above it.
    let lo = u_ev * 1.002;
    if !(lo > 0.0 && top_ev > lo) {
        return Vec::new();
    }
    let n = ((top_ev / lo).log10() * EVAPORATION_PER_DECADE)
        .ceil()
        .max(1.0) as usize;
    (0..=n)
        .filter_map(|i| {
            let e = lo * (top_ev / lo).powf(i as f64 / n as f64);
            let t = at(e);
            let end = (e - u_ev).min(EVAPORATION_TAIL * t);
            (t > 0.0).then(|| {
                let points = (0..=EVAPORATION_POINTS)
                    .map(|k| {
                        let x = end * k as f64 / EVAPORATION_POINTS as f64;
                        (x, x * (-x / t).exp())
                    })
                    .collect();
                (e, points)
            })
        })
        .collect()
}

/// `(neutrons, protons, light particles in all)` leaving the reaction `mt`,
/// for the reactions with particles in the continuum that a file may describe
/// without MF6. `None` for any other.
pub fn emitted_light(mt: u32) -> Option<(u32, u32, u32)> {
    Some(match mt {
        16 => (2, 0, 2),
        17 => (3, 0, 3),
        37 => (4, 0, 4),
        91 => (1, 0, 1),
        22 | 32 | 33 | 34 => (1, 0, 2),
        24 => (2, 0, 3),
        25 => (3, 0, 4),
        29 => (1, 0, 3),
        23 => (1, 0, 4),
        28 => (1, 1, 2),
        41 => (2, 1, 3),
        42 => (3, 1, 4),
        44 => (1, 2, 3),
        45 => (1, 1, 3),
        111 => (0, 2, 2),
        112 | 115 | 116 => (0, 1, 2),
        _ => return None,
    })
}

/// Energy spectrum [eV] of one of `light` particles that share `available_ev`
/// with a heavy residual, from N-body phase space:
/// `f(E′) ∝ √E′ · (E_avail − E′)^(3·light/2 − 5/2)`, whose mean is
/// `E_avail/light`: the equal share the neutron kerma also assumes for these
/// reactions (`crate::kerma`). Used for the protons of a reaction whose file
/// gives the neutrons in MF5 and says nothing about the protons.
pub fn phase_space_spectrum(available_ev: f64, light: u32) -> Vec<(f64, f64)> {
    const N: usize = 40;
    let power = 1.5 * light as f64 - 2.5;
    (0..=N)
        .map(|k| {
            let x = k as f64 / N as f64;
            (x * available_ev, x.sqrt() * (1.0 - x).max(0.0).powf(power))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mean(t: &[(f64, f64)]) -> f64 {
        let (mut num, mut den) = (0.0, 0.0);
        for w in t.windows(2) {
            let ((x0, f0), (x1, f1)) = (w[0], w[1]);
            den += 0.5 * (f0 + f1) * (x1 - x0);
            num += (x1 - x0) * (f0 * (2.0 * x0 + x1) + f1 * (x0 + 2.0 * x1)) / 6.0;
        }
        num / den
    }

    #[test]
    fn phase_space_shares_the_energy_equally() {
        for light in 2..=4 {
            let m = mean(&phase_space_spectrum(9.0e6, light));
            let want = 9.0e6 / light as f64;
            assert!((m / want - 1.0).abs() < 0.02, "{light}: {m} for {want}");
        }
    }

    /// θ well below the endpoint: an evaporation spectrum's mean is 2θ.
    #[test]
    fn evaporation_mean_is_twice_the_temperature() {
        let t = evaporation_tables(1.0e6, &[(1.0e6, 0.5e6), (2.0e7, 0.5e6)], 2.0e7);
        let (e, table) = t.last().expect("tables");
        assert!((e / 2.0e7 - 1.0).abs() < 1e-9);
        assert!((mean(table) / 1.0e6 - 1.0).abs() < 0.03, "{}", mean(table));
    }

    /// The two laws JENDL-5 uses, from the evaluations themselves.
    #[test]
    fn oxygen_and_carbon_continuum_neutrons_are_read() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../data/reference/endf/jendl-5/n");
        let Ok(files) = std::fs::read_dir(&dir) else {
            return;
        };
        let files: Vec<_> = files.flatten().map(|f| f.path()).collect();
        for (stem, mts) in [
            ("n_008-O-16_", &[16, 22, 28, 91][..]),
            ("n_006-C-12_", &[91]),
        ] {
            let Some(path) = files.iter().find(|p| p.to_string_lossy().contains(stem)) else {
                continue;
            };
            let text = crate::endf6::read_dat_from_zip(path).expect("zip");
            for &mt in mts {
                let t = parse_mf5_spectra(&text, mt).unwrap_or_else(|| panic!("{stem} MT{mt}"));
                for (e, table) in &t {
                    let m = mean(table);
                    assert!(m > 0.0 && m < *e, "{stem} MT{mt} at {e}: mean {m}");
                }
            }
        }
    }
}
