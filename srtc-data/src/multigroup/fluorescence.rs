//! Fluorescence X-rays that follow photoelectric absorption (issue #28).
//!
//! A photoelectric absorption empties a subshell; the atom refills it by
//! emitting X-rays and Auger electrons. The X-rays can travel: tungsten's K
//! lines (58–69 keV, 0.95 photons per K vacancy) have a mean free path of
//! 0.14–0.2 mm in tungsten and several millimetres in silicon. The Auger
//! electrons and the lines below the photon mesh's 1 keV floor stop where they
//! are born, and stay in the local binding-energy deposit.
//!
//! `fluorescence_lines.csv` holds the photons per vacancy of the K and L
//! subshells, the whole cascade included (`scripts/make_fluorescence_table.py`,
//! from EADL). Outer shells emit below 3.5 keV in every element and are left
//! out.

use std::collections::BTreeMap;
use std::sync::OnceLock;

/// `(line energy [eV], photons per vacancy)`.
type Lines = Vec<(f64, f64)>;

fn table() -> &'static BTreeMap<(u32, u32), Lines> {
    static TABLE: OnceLock<BTreeMap<(u32, u32), Lines>> = OnceLock::new();
    TABLE.get_or_init(|| {
        let mut out: BTreeMap<(u32, u32), Lines> = BTreeMap::new();
        for row in include_str!("fluorescence_lines.csv").lines() {
            let f: Vec<&str> = row.split(',').collect();
            let &[z, mt, e, y] = f.as_slice() else {
                continue;
            };
            if let (Ok(z), Ok(mt), Ok(e), Ok(y)) = (z.parse(), mt.parse(), e.parse(), y.parse()) {
                out.entry((z, mt)).or_default().push((e, y));
            }
        }
        out
    })
}

/// The X-ray lines above 1 keV that a vacancy in subshell `mt` (ENDF: 534 = K,
/// 535–537 = L1–L3) of element `z` emits, on average. Empty for other shells.
pub fn lines(z: u32, mt: u32) -> &'static [(f64, f64)] {
    table().get(&(z, mt)).map(Vec::as_slice).unwrap_or(&[])
}

#[cfg(test)]
mod tests {
    use super::*;

    /// K-shell fluorescence yields (photons above the L edges) against the
    /// standard values (Krause 1979): Fe 0.340, Cu 0.440, W 0.958.
    #[test]
    fn k_shell_yields_match_the_standard_values() {
        for (z, l_edge_ev, want) in [(26, 900.0, 0.340), (29, 1100.0, 0.440), (74, 13.0e3, 0.958)] {
            let y: f64 = lines(z, 534)
                .iter()
                .filter(|(e, _)| *e > l_edge_ev)
                .map(|(_, y)| y)
                .sum();
            assert!((y / want - 1.0).abs() < 0.03, "Z={z}: {y} for {want}");
        }
    }

    /// No vacancy radiates more than its binding energy (W K edge 69.5 keV).
    #[test]
    fn a_vacancy_radiates_less_than_its_binding_energy() {
        let e: f64 = lines(74, 534).iter().map(|(e, y)| e * y).sum();
        assert!(e < 69.5e3 && e > 50.0e3, "{e}");
    }
}
