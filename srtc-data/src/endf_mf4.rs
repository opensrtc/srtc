//! ENDF-6 **MF4** (angular distributions of secondary particles) reader, used to
//! get a real elastic-scattering mean cosine instead of a guess.
//!
//! Why this exists: the multigroup builder carried `mu_bar: vec![0.1; n]` — one
//! hard-coded number for every group, every material and both hadron species.
//! `mu_bar` drives the transport correction (`Σ_tr = Σ_t − within-group l=1
//! self-scatter`), so it sets the effective neutron mean free path. The true
//! value is not close to 0.1 and is not even the same order across the periodic
//! table: for isotropic centre-of-mass elastic scattering the lab mean cosine is
//! `2/(3A)` — 0.67 for hydrogen, 0.025 for aluminium, 0.012 for iron, 0.0036 for
//! tungsten. A single constant is therefore ~7× too small for H and ~4–28× too
//! large for the structural metals.
//!
//! JENDL-5 ships MF4 MT2 for every neutron evaluation (and MF4 MT51… for the
//! discrete inelastic levels), so the data was on disk the whole time.
//!
//! Only what the transport correction needs is extracted: the **centre-of-mass
//! mean cosine** `⟨μ⟩_CM` as a function of incident energy. The lab conversion
//! and the group collapse happen in `multigroup::mixing`.

use crate::endf::parse_endf_float;

/// Elastic angular distribution reduced to its first moment.
#[derive(Debug, Clone, Default)]
pub struct AngularMoments {
    /// `(incident E [eV], ⟨μ⟩_CM)`, ascending in energy. Empty when the
    /// evaluation declares the distribution isotropic (LI=1) or carries no MF4
    /// for this MT — both of which mean `⟨μ⟩_CM = 0`, not "unknown".
    pub mu_cm: Vec<(f64, f64)>,
    /// LCT from the evaluation: 1 = the distribution is given in the LAB frame,
    /// 2 = centre-of-mass. Elastic is almost always 2. The caller must not apply
    /// the CM→lab kinematic conversion when this is 1.
    pub lab_frame: bool,
}

impl AngularMoments {
    /// `⟨μ⟩` at `e_ev`, linearly interpolated and clamped to the endpoints.
    /// Zero (isotropic) when there is no data.
    pub fn mu_at(&self, e_ev: f64) -> f64 {
        if self.mu_cm.is_empty() {
            return 0.0;
        }
        if e_ev <= self.mu_cm[0].0 {
            return self.mu_cm[0].1;
        }
        for w in self.mu_cm.windows(2) {
            let ((x0, y0), (x1, y1)) = (w[0], w[1]);
            if e_ev <= x1 {
                if x1 <= x0 {
                    return y1;
                }
                return y0 + (y1 - y0) * (e_ev - x0) / (x1 - x0);
            }
        }
        self.mu_cm[self.mu_cm.len() - 1].1
    }
}

/// Cursor over the `(MF, MT)`-filtered data columns (1–66) of an evaluation.
struct Cursor {
    lines: Vec<String>,
    pos: usize,
}

impl Cursor {
    fn field(line: &str, i: usize) -> &str {
        line.get(i * 11..i * 11 + 11).unwrap_or("")
    }
    fn val(line: &str, i: usize) -> f64 {
        parse_endf_float(Cursor::field(line, i).trim()).unwrap_or(0.0)
    }
    fn int(line: &str, i: usize) -> i64 {
        Cursor::field(line, i).trim().parse().unwrap_or(0)
    }

    fn cont(&mut self) -> Option<(f64, f64, i64, i64, i64, i64)> {
        let line = self.lines.get(self.pos)?.clone();
        self.pos += 1;
        Some((
            Cursor::val(&line, 0),
            Cursor::val(&line, 1),
            Cursor::int(&line, 2),
            Cursor::int(&line, 3),
            Cursor::int(&line, 4),
            Cursor::int(&line, 5),
        ))
    }

    fn read_values(&mut self, n: i64) -> Vec<f64> {
        let need = n.max(0) as usize;
        let mut vals = Vec::with_capacity(need);
        while vals.len() < need {
            let Some(line) = self.lines.get(self.pos) else {
                break;
            };
            for i in 0..6 {
                let f = Cursor::field(line, i);
                if f.trim().is_empty() {
                    continue;
                }
                vals.push(parse_endf_float(f.trim()).unwrap_or(0.0));
                if vals.len() == need {
                    break;
                }
            }
            self.pos += 1;
        }
        vals
    }

    fn skip_values(&mut self, n: i64) {
        if n > 0 {
            self.pos += (n as usize).div_ceil(6);
        }
    }

    /// TAB2 header: CONT then NR interpolation pairs. Returns N2 (sub-record count).
    fn tab2(&mut self) -> Option<i64> {
        let (_, _, _, _, nr, n2) = self.cont()?;
        self.skip_values(2 * nr);
        Some(n2)
    }
}

fn mf4_lines(text: &str, mt: u32) -> Vec<String> {
    let mt_s = mt.to_string();
    text.lines()
        .filter(|l| l.len() >= 75)
        .filter(|l| l[70..72].trim() == "4" && l[72..75].trim() == mt_s)
        .map(|l| l[..66.min(l.len())].to_string())
        .collect()
}

/// Parse `(MF=4, MT=mt)` into per-incident-energy mean cosines.
///
/// Handles the three representations ENDF-6 allows:
/// - **LTT=0 / LI=1** — isotropic; returns an empty curve (`⟨μ⟩ = 0` everywhere).
/// - **LTT=1** — Legendre coefficients. With `f(μ) = Σ_l (2l+1)/2 · a_l · P_l(μ)`
///   and `a_0 ≡ 1`, the first moment is exactly `a_1`, so no quadrature is needed.
/// - **LTT=2** — tabulated `f(μ)`; integrated by trapezoid, then normalized by
///   its own integral so a table that is not exactly unit-normalized (they often
///   aren't, at the 1e-3 level) still yields a correct mean.
/// - **LTT=3** — Legendre below a transition energy, tabulated above; both
///   sub-blocks are read and concatenated.
pub fn parse_mf4_moments(text: &str, mt: u32) -> AngularMoments {
    let lines = mf4_lines(text, mt);
    if lines.is_empty() {
        return AngularMoments::default();
    }
    let mut cur = Cursor { lines, pos: 0 };
    // HEAD: ZA AWR 0 LTT 0 0
    let Some((_, _, _, ltt, _, _)) = cur.cont() else {
        return AngularMoments::default();
    };
    // CONT: 0.0 AWR LI LCT 0 0
    let Some((_, _, li, lct, _, _)) = cur.cont() else {
        return AngularMoments::default();
    };
    let lab_frame = lct == 1;
    if li == 1 || ltt == 0 {
        // Explicitly isotropic — a known zero, not missing data.
        return AngularMoments {
            mu_cm: Vec::new(),
            lab_frame,
        };
    }

    let mut mu_cm: Vec<(f64, f64)> = Vec::new();
    if ltt == 1 || ltt == 3 {
        if let Some(ne) = cur.tab2() {
            for _ in 0..ne.max(0) {
                // LIST: C1 E L1 L2 NL 0 / a_1 … a_NL
                let Some((_, e_ev, _, _, nl, _)) = cur.cont() else {
                    break;
                };
                let a = cur.read_values(nl);
                // a[0] is a_1 (a_0 is implicit and equals 1), and ⟨μ⟩ = a_1.
                mu_cm.push((e_ev, a.first().copied().unwrap_or(0.0)));
            }
        }
    }
    if ltt == 2 || ltt == 3 {
        if let Some(ne) = cur.tab2() {
            for _ in 0..ne.max(0) {
                // TAB1: C1 E L1 L2 NR NP / interp / (μ, f(μ)) pairs
                let Some((_, e_ev, _, _, nr, np)) = cur.cont() else {
                    break;
                };
                cur.skip_values(2 * nr);
                let vals = cur.read_values(2 * np);
                let pts: Vec<(f64, f64)> = vals.chunks_exact(2).map(|c| (c[0], c[1])).collect();
                mu_cm.push((e_ev, tabulated_mean(&pts)));
            }
        }
    }
    mu_cm.sort_by(|a, b| a.0.total_cmp(&b.0));
    mu_cm.dedup_by(|a, b| a.0 == b.0);
    AngularMoments { mu_cm, lab_frame }
}

/// Trapezoid `∫ μ f(μ) dμ / ∫ f(μ) dμ` over a tabulated distribution.
fn tabulated_mean(pts: &[(f64, f64)]) -> f64 {
    if pts.len() < 2 {
        return 0.0;
    }
    let mut num = 0.0;
    let mut den = 0.0;
    for w in pts.windows(2) {
        let ((x0, y0), (x1, y1)) = (w[0], w[1]);
        let dx = x1 - x0;
        if dx <= 0.0 {
            continue;
        }
        den += 0.5 * (y0 + y1) * dx;
        num += 0.5 * (x0 * y0 + x1 * y1) * dx;
    }
    if den.abs() < 1e-30 {
        0.0
    } else {
        (num / den).clamp(-1.0, 1.0)
    }
}

/// Lab-frame mean cosine for two-body elastic scattering off a nucleus of mass
/// number `a`, given the centre-of-mass distribution's mean cosine `mu_cm`:
/// `μ_lab(μ_CM) = (A·μ_CM + 1) / √(A² + 2A·μ_CM + 1)` averaged over a CM
/// distribution with that mean.
///
/// The CM distribution is `f(μ) ∝ exp(κμ)` with `⟨μ⟩ = coth κ − 1/κ =
/// mu_cm` — positive for every mean, and the shape the pointwise two-body
/// kinematics already uses (`evaluated::kappa_for_mean_cosine`). Until
/// 2026-12 it was the two-term Legendre `½ + (3/2)·a₁·μ` clamped at zero,
/// which for a forward-peaked evaluation keeps the linear shape after
/// cutting the negative lobe and drags the mean far down: iron at 100 MeV
/// (μ̄_CM ≈ 0.9) came out μ̄_lab ≈ 0.55, so the multigroup neutron elastic
/// scattered nearly isotropically and the field behind 10 cm of iron read
/// half of PHITS.
///
/// The isotropic limit (`mu_cm = 0`) reproduces the textbook `⟨μ⟩_lab ≈ 2/(3A)`.
pub fn mu_lab_from_cm(mu_cm: f64, a: f64) -> f64 {
    let a = a.max(1.0);
    let m = mu_cm.clamp(-0.999, 0.999);
    let kappa = kappa_exp_mean(m);
    // Midpoint rule over μ_CM; the density is resolved at any κ ≤ 1000 by
    // 8 000 nodes (width 1/κ ≥ 1e-3 against a 2.5e-4 node spacing).
    const N: usize = 8_000;
    let mut num = 0.0;
    let mut den = 0.0;
    for i in 0..N {
        let mu = -1.0 + (2.0 * (i as f64 + 0.5)) / N as f64;
        // exp(κ(μ − 1)) or exp(κ(μ + 1)): the same density, kept ≤ 1.
        let f = if kappa >= 0.0 {
            (kappa * (mu - 1.0)).exp()
        } else {
            (kappa * (mu + 1.0)).exp()
        };
        let denom = (a * a + 2.0 * a * mu + 1.0).max(1e-30).sqrt();
        num += f * (a * mu + 1.0) / denom;
        den += f;
    }
    if den <= 0.0 {
        return 0.0;
    }
    (num / den).clamp(-1.0, 1.0)
}

/// κ with `coth κ − 1/κ = m` (the mean cosine of `exp(κμ)` on [−1, 1]).
fn kappa_exp_mean(m: f64) -> f64 {
    if m.abs() < 1e-9 {
        return 0.0;
    }
    let langevin = |k: f64| {
        if k.abs() < 1e-4 {
            k / 3.0
        } else {
            1.0 / k.tanh() - 1.0 / k
        }
    };
    let (mut lo, mut hi) = if m > 0.0 { (0.0, 1.0e3) } else { (-1.0e3, 0.0) };
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if langevin(mid) < m {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::endf6::read_dat_from_zip;
    use std::path::PathBuf;

    /// A forward-peaked CM distribution stays forward-peaked in the lab: off
    /// a heavy nucleus μ_lab ≈ μ_CM (+ about 2/(3A)·(1 − μ_CM²)). The clamped
    /// two-term reconstruction gave 0.54 for μ_CM = 0.9 at A = 56.
    #[test]
    fn forward_peaked_cm_stays_forward_in_the_lab() {
        for (mu_cm, a) in [(0.9, 55.9), (0.95, 55.9), (0.8, 27.0), (0.6, 12.0)] {
            let got = mu_lab_from_cm(mu_cm, a);
            assert!(
                got >= mu_cm - 0.005 && got <= mu_cm + 1.0 / a,
                "A={a} mu_cm={mu_cm}: lab {got}"
            );
        }
    }

    /// Isotropic CM elastic must give the textbook lab mean cosine 2/(3A).
    #[test]
    fn isotropic_cm_reproduces_two_over_three_a() {
        for a in [1.0, 12.0, 27.0, 56.0, 184.0] {
            let got = mu_lab_from_cm(0.0, a);
            let want = 2.0 / (3.0 * a);
            assert!(
                (got - want).abs() < 0.02 * want.max(1e-3),
                "A={a}: got {got}, want {want}"
            );
        }
    }

    /// The hard-coded 0.1 the builder used is wrong in BOTH directions: far too
    /// small for hydrogen, far too large for every structural metal. This test
    /// documents the magnitude of what it was replacing.
    #[test]
    fn the_old_constant_was_not_close_for_any_material() {
        assert!(
            mu_lab_from_cm(0.0, 1.0) > 0.6,
            "H is strongly forward in lab"
        );
        assert!(
            mu_lab_from_cm(0.0, 27.0) < 0.03,
            "Al is nearly isotropic in lab"
        );
        assert!(mu_lab_from_cm(0.0, 184.0) < 0.005, "W is isotropic in lab");
    }

    /// Forward-peaked CM (a_1 > 0) must push the lab mean cosine up.
    #[test]
    fn forward_peaked_cm_raises_lab_mu() {
        let iso = mu_lab_from_cm(0.0, 27.0);
        let fwd = mu_lab_from_cm(0.5, 27.0);
        assert!(
            fwd > iso,
            "forward CM peak must raise ⟨μ⟩_lab: {fwd} vs {iso}"
        );
    }

    /// Real evaluation: JENDL-5 Al-27 MF4 MT2 must parse to a rising, physical
    /// ⟨μ⟩_CM curve — near-isotropic at thermal, strongly forward at 20 MeV.
    #[test]
    fn al27_elastic_angular_distribution_is_physical() {
        let zip = PathBuf::from("../data/reference/endf/jendl-5/n/n_013-Al-27_1325.zip");
        if !zip.exists() {
            eprintln!("skip: {} not present", zip.display());
            return;
        }
        let text = read_dat_from_zip(&zip).expect("read Al-27 neutron zip");
        let m = parse_mf4_moments(&text, 2);
        assert!(!m.mu_cm.is_empty(), "Al-27 must carry MF4 MT2");
        assert!(!m.lab_frame, "elastic is given in the CM frame");
        for &(e, mu) in &m.mu_cm {
            assert!(
                (-1.0..=1.0).contains(&mu),
                "⟨μ⟩_CM out of range at {e} eV: {mu}"
            );
        }
        assert!(
            m.mu_at(1.0e-3).abs() < 0.05,
            "thermal elastic should be near-isotropic, got {}",
            m.mu_at(1.0e-3)
        );
        assert!(
            m.mu_at(2.0e7) > 0.2,
            "20 MeV elastic should be forward-peaked, got {}",
            m.mu_at(2.0e7)
        );
    }
}
