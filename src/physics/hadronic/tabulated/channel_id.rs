use crate::physics::types::{MaterialKind, ParticleKind};

/// Map ENDF MT numbers to normalized channel names used in `reactions.csv`.
pub fn mt_to_channel(projectile: ParticleKind, target: MaterialKind, mt: u32) -> String {
    let reaction = match mt {
        2 => "elastic",
        4 | 51..=91 => "inelastic",
        102 => "capture",
        103 => "p_prod",
        104 => "d_prod",
        105 => "t_prod",
        106 => "he3_prod",
        107 => "alpha_prod",
        5 => "misc",
        _ => "mt",
    };
    if reaction == "mt" {
        format!("{projectile}_{target}_mt{mt}")
    } else {
        format!("{projectile}_{target}_{reaction}")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn maps_elastic_and_inelastic_mt_numbers() {
        assert_eq!(
            mt_to_channel(ParticleKind::Neutron, MaterialKind::Al, 2),
            "neutron_Al_elastic"
        );
        assert_eq!(
            mt_to_channel(ParticleKind::Neutron, MaterialKind::Al, 51),
            "neutron_Al_inelastic"
        );
        assert_eq!(
            mt_to_channel(ParticleKind::Neutron, MaterialKind::Al, 16),
            "neutron_Al_mt16"
        );
    }
}
