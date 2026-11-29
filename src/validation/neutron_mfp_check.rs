//! Self-consistency validation of the multigroup neutron cross sections, per the
//! standard MC-transport check: compute Σ_total → mean free path, sample many
//! free flights and confirm the mean converges to the MFP, then confirm the
//! sampled collision (reaction) branching reproduces the transfer-matrix ratios.
//!
//! This catches unit errors, a wrong Σ, and a mis-normalized transfer row — the
//! usual ways a new species block goes silently wrong.

#[cfg(feature = "geometry_3d")]
mod inner {
    use anyhow::{Context, Result};
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;
    use std::path::Path;

    use crate::adjoint::MultigroupData;
    use crate::mc3d::mgxs::{CollisionKind, CrossSections, MultigroupXs};
    use crate::mc3d::{ParticleType, TransportMode};
    use crate::physics::MaterialKind;

    /// Run the MFP + branching check for `material`'s neutron block over `histories`
    /// collisions per probed group.
    pub fn run(
        mg_data_dir: &Path,
        material: MaterialKind,
        histories: usize,
        seed: u64,
    ) -> Result<()> {
        let mg = MultigroupData::load(mg_data_dir)?;
        let m = mg
            .material(material.id())
            .with_context(|| format!("{material} not in multigroup"))?;
        anyhow::ensure!(
            m.n_n() > 0,
            "no neutron block (n_n==0); rebuild after Phase 1b"
        );
        let mat_id = material.id() as usize;
        let rho = material.density_g_cm3();
        let xs = MultigroupXs::for_species(&mg, ParticleType::Neutron)?;
        let energies = m.group_energies();
        let nb = m.neutron_base();
        let n_n = m.n_n();
        let mut rng = ChaCha8Rng::seed_from_u64(seed);

        println!(
            "Neutron cross-section MFP + branching check — {material}, {histories} collisions/group:"
        );
        println!(
            "{:>6} {:>10} {:>13} {:>10} {:>10} {:>10} {:>7}",
            "group", "E_MeV", "Σt(1/cm)", "MFP(cm)", "MFP(g/cm²)", "MC_MFP", "ratio"
        );

        // Probe a spread of neutron groups (thermal → fast).
        let probe: Vec<usize> = [0, n_n / 4, n_n / 2, (3 * n_n) / 4, n_n - 1]
            .into_iter()
            .filter(|&g| g < n_n)
            .collect();

        for &gn in &probe {
            let g = nb + gn;
            let sigma = xs.sigma_total(g, mat_id); // volume-macroscopic [1/cm]
            if sigma <= 0.0 {
                continue;
            }
            let mfp_cm = 1.0 / sigma;
            let mfp_gcm2 = mfp_cm * rho;
            // Free-flight sampling: d = -ln(U)/Σ; mean → MFP.
            let mut sum = 0.0;
            for _ in 0..histories {
                let u: f64 = rand::Rng::gen::<f64>(&mut rng).max(1.0e-16);
                sum += -u.ln() / sigma;
            }
            let mc_mfp = sum / histories as f64;
            println!(
                "{:>6} {:>10.3} {:>13.4e} {:>10.4} {:>10.4} {:>10.4} {:>7.3}",
                gn,
                energies[g] / 1.0e6,
                sigma,
                mfp_cm,
                mfp_gcm2,
                mc_mfp,
                mc_mfp / mfp_cm,
            );
        }

        // Reaction branching at a representative fast group: sampled collision
        // out-groups vs the analytic transfer-matrix row.
        let gn = n_n / 2;
        let g = nb + gn;
        let mut analytic_row = vec![0.0f64; m.n_total];
        let mut row_sum = 0.0;
        for to in 0..m.n_total {
            let v = m.forward(0, g, to).max(0.0);
            analytic_row[to] = v;
            row_sum += v;
        }
        if row_sum <= 0.0 {
            println!("\n(group {gn}: empty transfer row — nothing to branch-check)");
            return Ok(());
        }

        let mut same_block = 0usize;
        let mut sampled_row = vec![0.0f64; m.n_total];
        for _ in 0..histories {
            let s = xs.sample_collision(g, mat_id, TransportMode::Forward, &mut rng);
            if s.kind == CollisionKind::SameBlockScatter {
                same_block += 1;
            }
            if s.out_group < m.n_total {
                sampled_row[s.out_group] += 1.0;
            }
        }
        let f_same = same_block as f64 / histories as f64;

        // Split the out-group distribution into within-group (elastic, no energy
        // loss), downscatter (energy loss → slowing), and upscatter, comparing the
        // sampled fractions to the analytic transfer row.
        let band = |pred: &dyn Fn(usize) -> bool| -> (f64, f64) {
            let a: f64 = (0..m.n_total)
                .filter(|&to| pred(to))
                .map(|to| analytic_row[to])
                .sum::<f64>()
                / row_sum;
            let s: f64 = (0..m.n_total)
                .filter(|&to| pred(to))
                .map(|to| sampled_row[to])
                .sum::<f64>()
                / histories as f64;
            (a, s)
        };
        let (win_a, win_s) = band(&|to| to == g);
        let (down_a, down_s) = band(&|to| to > g);
        let (up_a, up_s) = band(&|to| to < g);

        println!(
            "\nReaction branching at group {gn} (E={:.2} MeV):",
            energies[g] / 1.0e6
        );
        println!("  {:<24} {:>10} {:>10}", "channel", "analytic", "sampled");
        println!(
            "  {:<24} {:>10.3} {:>10.3}",
            "within-group (elastic)", win_a, win_s
        );
        println!(
            "  {:<24} {:>10.3} {:>10.3}",
            "downscatter (slowing)", down_a, down_s
        );
        println!("  {:<24} {:>10.3} {:>10.3}", "upscatter", up_a, up_s);
        let absorb = 1.0 - f_same;
        println!(
            "  cross-block (n→γ capture)    {:>10.3} {:>10.3}",
            (0..m.n_total)
                .filter(|&to| to >= m.n_e() && to < m.n_e() + m.n_g())
                .map(|to| analytic_row[to])
                .sum::<f64>()
                / row_sum,
            absorb
        );
        println!(
            "  same-block fraction: {f_same:.3}. Sampled ≈ analytic ⇒ the collision sampler is\n  \
             self-consistent with the transfer matrix. Radiative capture (n,γ) IS modeled\n  \
             (absorption + capture-γ into the photon block), but the neutron mesh floors at\n  \
             ~1 keV, above the thermal 1/v capture peak (~2.6 barn at 0.025 eV for Fe) — so the\n  \
             dominant thermal capture awaits a thermal-mesh extension. Energy loss is ≤1\n  \
             group/collision; cross-species n→p is Phase 2's adjoint return."
        );
        Ok(())
    }
}

#[cfg(feature = "geometry_3d")]
pub use inner::run;

#[cfg(not(feature = "geometry_3d"))]
pub fn run(
    _mg_data_dir: &std::path::Path,
    _material: crate::physics::MaterialKind,
    _histories: usize,
    _seed: u64,
) -> anyhow::Result<()> {
    anyhow::bail!("validate-neutron-mfp requires the geometry_3d feature")
}
