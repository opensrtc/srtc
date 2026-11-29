//! How far a mesh can be damaged before containment stops being trustworthy.
//!
//! `Containment::Winding` is the automatic fallback for parts an srtc-cad
//! import flags non-watertight, so it decides what material every ray sees
//! inside real CAD. The existing unit test
//! (`mesh::tests::winding_containment_survives_a_hole`) removes **one triangle
//! from a twelve-triangle cube** — but shipped geometry is damaged far harder
//! than that. The Scania-8x4 cab carries 1267 boundary edges and 72 unclosed
//! holes; its engine, chassis and axles are all `degraded` too. Nothing
//! measured where between "one missing facet" and "that" containment breaks.
//!
//! This walks a sphere from intact to heavily perforated and reports the
//! misclassification rate at each step, against ground truth that damage cannot
//! move: a sphere of radius 1 contains exactly the points with |p| < 1. Sample
//! points sit at 0.5 and 1.5 radii, well clear of the surface, so the reference
//! stays valid no matter how many facets are gone.
//!
//! Geant4 cannot serve as the reference here — `G4TessellatedSolid` assumes a
//! closed surface, which is precisely the assumption under test.
//!
//! Scope limit: this characterises **deep-interior and far-exterior**
//! classification. Points within a facet or so of the surface of a perforated
//! mesh are genuinely ambiguous for any method, so they are deliberately not
//! sampled and this says nothing about them.

use geometry::{Containment, DVec3, TriMesh};

/// Deterministic 32-bit PRNG. Facet removal must be reproducible: a flaky
/// damage pattern would make the reported curve unrepeatable.
struct Lcg(u64);

impl Lcg {
    fn next_u32(&mut self) -> u32 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 33) as u32
    }
    /// Uniform in [0, n).
    fn below(&mut self, n: usize) -> usize {
        (self.next_u32() as usize) % n.max(1)
    }
}

/// Closed lat-long unit sphere, ~2*nu*nv triangles.
fn sphere(nu: usize, nv: usize) -> (Vec<DVec3>, Vec<[u32; 3]>) {
    let mut vertices = Vec::new();
    for iv in 0..=nv {
        let theta = std::f64::consts::PI * iv as f64 / nv as f64;
        for iu in 0..nu {
            let phi = 2.0 * std::f64::consts::PI * iu as f64 / nu as f64;
            vertices.push(DVec3::new(
                theta.sin() * phi.cos(),
                theta.sin() * phi.sin(),
                theta.cos(),
            ));
        }
    }
    let idx = |iu: usize, iv: usize| (iv * nu + iu % nu) as u32;
    let mut triangles = Vec::new();
    for iv in 0..nv {
        for iu in 0..nu {
            triangles.push([idx(iu, iv), idx(iu, iv + 1), idx(iu + 1, iv + 1)]);
            triangles.push([idx(iu, iv), idx(iu + 1, iv + 1), idx(iu + 1, iv)]);
        }
    }
    (vertices, triangles)
}

/// Probe points with damage-independent ground truth: deep inside (|p| = 0.5)
/// and well outside (|p| = 1.5). Nothing near the surface, where a hole makes
/// "inside" genuinely ambiguous for any method.
fn probes(n: usize) -> Vec<(DVec3, bool)> {
    let mut rng = Lcg(0x5eed_1234);
    let mut out = Vec::with_capacity(2 * n);
    for _ in 0..n {
        // Direction from three coarse uniforms, rejecting the degenerate case.
        let mut d = DVec3::ZERO;
        while d.length() < 1e-6 {
            d = DVec3::new(
                rng.next_u32() as f64 / u32::MAX as f64 - 0.5,
                rng.next_u32() as f64 / u32::MAX as f64 - 0.5,
                rng.next_u32() as f64 / u32::MAX as f64 - 0.5,
            );
        }
        let d = d.normalize();
        out.push((d * 0.5, true));
        out.push((d * 1.5, false));
    }
    out
}

/// Remove `frac` of the triangles at random, leaving the vertex list intact.
fn perforate(triangles: &[[u32; 3]], frac: f64, seed: u64) -> Vec<[u32; 3]> {
    let mut kept: Vec<[u32; 3]> = triangles.to_vec();
    let n_remove = ((triangles.len() as f64) * frac).round() as usize;
    let mut rng = Lcg(seed);
    for _ in 0..n_remove {
        if kept.is_empty() {
            break;
        }
        let i = rng.below(kept.len());
        kept.swap_remove(i);
    }
    kept
}

fn misclassification_rate(
    vertices: &[DVec3],
    triangles: &[[u32; 3]],
    containment: Containment,
    probes: &[(DVec3, bool)],
) -> f64 {
    let mesh = TriMesh::new(vertices.to_vec(), triangles.to_vec()).with_containment(containment);
    let wrong = probes
        .iter()
        .filter(|(p, expected)| mesh.contains(*p) != *expected)
        .count();
    wrong as f64 / probes.len() as f64
}

/// The characterisation: winding-number containment against progressively
/// heavier facet loss.
#[test]
fn winding_containment_degrades_gracefully_with_facet_loss() {
    let (vertices, triangles) = sphere(48, 24);
    let probes = probes(400);
    let levels = [0.0, 0.01, 0.05, 0.10, 0.20, 0.35, 0.42, 0.46, 0.50];

    let mut rates = Vec::new();
    eprintln!(
        "facets removed -> winding misclassification (n={} probes)",
        probes.len()
    );
    for frac in levels {
        let damaged = perforate(&triangles, frac, 0xC0FFEE);
        let rate = misclassification_rate(&vertices, &damaged, Containment::Winding, &probes);
        eprintln!(
            "  {:>5.1}% ({:>5} of {} tris) -> {:>7.3}%",
            frac * 100.0,
            triangles.len() - damaged.len(),
            triangles.len(),
            rate * 100.0
        );
        rates.push(rate);
    }

    // Intact and lightly damaged meshes must be exact.
    assert_eq!(rates[0], 0.0, "winding is wrong on an undamaged sphere");
    assert_eq!(rates[1], 0.0, "winding is wrong at 1% facet loss");

    // The headline: a fifth of the surface gone and containment still holds.
    // This is the property the truck's degraded parts rely on.
    assert!(
        rates[4] < 0.01,
        "at 20% facet loss winding misclassified {:.2}% of probes",
        rates[4] * 100.0
    );

    // The failure is a cliff at ~50%, not a slope, and the reason is exact:
    // the generalized winding number of an interior point is the fraction of
    // 4pi its surviving facets still subtend, so losing fraction f of the
    // surface drives it to ~1-f. Containment thresholds at 0.5, so errors
    // cannot begin until f ~ 0.5 — and then they begin all at once.
    let half_gone = perforate(&triangles, 0.50, 0xC0FFEE);
    let mesh = TriMesh::new(vertices.clone(), half_gone).with_containment(Containment::Winding);
    let interior: Vec<f64> = probes
        .iter()
        .filter(|(_, inside)| *inside)
        .map(|(p, _)| mesh.winding_number(*p))
        .collect();
    let mean = interior.iter().sum::<f64>() / interior.len() as f64;
    eprintln!("mean interior winding number at 50% facet loss: {mean:.4} (expect ~0.5)");
    assert!(
        (mean - 0.5).abs() < 0.05,
        "interior winding number {mean:.4} at half the surface removed — \
         expected ~0.5, the containment threshold, which is why this is where it breaks"
    );

    // Damage must never *improve* accuracy — a non-monotonic curve would mean
    // the errors are cancelling rather than absent.
    for w in rates.windows(2) {
        assert!(
            w[1] >= w[0] - 1e-12,
            "misclassification fell as damage increased: {rates:?}"
        );
    }
}

/// The contrast that justifies the fallback existing at all: ray-parity, the
/// default for closed meshes, collapses almost immediately once facets go
/// missing, because a ray through a hole flips parity with no surface to cross.
#[test]
fn parity_containment_collapses_where_winding_holds() {
    let (vertices, triangles) = sphere(48, 24);
    let probes = probes(400);

    let intact_parity = misclassification_rate(&vertices, &triangles, Containment::Parity, &probes);
    assert_eq!(
        intact_parity, 0.0,
        "parity should be exact on a closed mesh"
    );

    let damaged = perforate(&triangles, 0.10, 0xC0FFEE);
    let parity = misclassification_rate(&vertices, &damaged, Containment::Parity, &probes);
    let winding = misclassification_rate(&vertices, &damaged, Containment::Winding, &probes);
    eprintln!(
        "at 10% facet loss: parity {:.3}%, winding {:.3}%",
        parity * 100.0,
        winding * 100.0
    );

    assert!(
        parity > winding,
        "parity {parity} did not degrade faster than winding {winding} — \
         the automatic switch to winding for non-watertight parts would be pointless"
    );
}

/// Holes concentrated in one region are the realistic failure — a CAD surface
/// body is missing a whole face, not a scatter of facets. Points *behind* the
/// hole are the ones at risk.
#[test]
fn winding_survives_one_large_contiguous_hole() {
    let (vertices, triangles) = sphere(48, 24);

    // Drop every facet whose centroid is in the +z cap: a single large opening.
    let kept: Vec<[u32; 3]> = triangles
        .iter()
        .copied()
        .filter(|t| {
            let c =
                (vertices[t[0] as usize] + vertices[t[1] as usize] + vertices[t[2] as usize]) / 3.0;
            c.z < 0.7
        })
        .collect();
    let removed = triangles.len() - kept.len();
    assert!(removed > 0, "test built no hole");

    let mesh = TriMesh::new(vertices.clone(), kept).with_containment(Containment::Winding);
    eprintln!(
        "contiguous cap hole: {removed} of {} facets removed",
        triangles.len()
    );

    // Deep interior stays inside, including directly under the opening.
    assert!(mesh.contains(DVec3::ZERO), "centre lost");
    assert!(
        mesh.contains(DVec3::new(0.0, 0.0, 0.5)),
        "under the hole, lost"
    );
    // Outside stays outside, including straight out through the opening.
    assert!(
        !mesh.contains(DVec3::new(0.0, 0.0, 1.5)),
        "through the hole, leaked"
    );
    assert!(
        !mesh.contains(DVec3::new(1.5, 0.0, 0.0)),
        "far field leaked"
    );
}
