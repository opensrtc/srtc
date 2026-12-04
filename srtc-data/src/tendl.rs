use crate::types::ReactionRow;

pub fn mt_to_channel(projectile: &str, target_label: &str, mt: u32) -> String {
    let reaction = match mt {
        2 => "elastic",
        // The discrete levels. MT91 (the continuum) is a channel of its own
        // (`_mt91`): its products are an evaporation-like MF6 spectrum, not a
        // two-body line, and keep their own evaluated data that way.
        4 | 50..=90 => "inelastic",
        102 => "capture",
        103 => "p_prod",
        104 => "d_prod",
        105 => "t_prod",
        106 => "he3_prod",
        107 => "alpha_prod",
        5 => "misc",
        _ => "mt",
    };
    // Normalize the target label to lowercase so reaction channels and their
    // synthesized products share one case convention (material_label returns
    // mixed case, e.g. "Al" vs a lowercase slug — see synthesize::material_label).
    // Without this, e.g. `proton_Al_misc` reactions and `proton_al_misc`
    // reactions coexist and the secondary-neutron product lands on only one,
    // dropping proton→neutron production from the channel the runtime uses.
    let target_label = target_label.to_ascii_lowercase();
    if reaction == "mt" {
        format!("{projectile}_{target_label}_mt{mt}")
    } else {
        format!("{projectile}_{target_label}_{reaction}")
    }
}

pub fn process_tendl_file(
    path: &std::path::Path,
    projectile: &str,
    target_id: u16,
    target_label: &str,
) -> anyhow::Result<Vec<ReactionRow>> {
    let sections = crate::endf::parse_endf_file(path)?;
    let mut rows = Vec::new();
    for section in sections.into_iter().filter(|s| s.mf == 3) {
        let channel = mt_to_channel(projectile, target_label, section.mt);
        for (energy_mev, sigma_barn) in section.points {
            rows.push(ReactionRow {
                projectile: projectile.to_string(),
                target_id,
                energy_mev,
                channel: channel.clone(),
                sigma_barn,
            });
        }
    }
    Ok(rows)
}

pub fn process_jendl_neutron_file(
    path: &std::path::Path,
    target_id: u16,
    target_label: &str,
) -> anyhow::Result<Vec<ReactionRow>> {
    process_tendl_file(path, "neutron", target_id, target_label)
}
