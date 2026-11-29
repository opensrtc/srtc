//! Sanity-check the recovered LAW=7 emission anisotropy against intuition.
fn main() {
    let zip = std::path::PathBuf::from("data/reference/endf/jendl-5/p/p_013-AL-27_1325.zip");
    let text = srtc_data::endf6::read_dat_from_zip(&zip).expect("read");
    let spec = srtc_data::endf_mf6::parse_mf6_spectra(&text, 5, &[1]);
    let n = spec.iter().find(|p| p.zap == 1).expect("neutron product");
    println!("(p,xn) neutron emission anisotropy, Al-27, MF6 MT5 LAW=7");
    println!("{:>12} {:>12} {:>9}", "E_p [MeV]", "E_n [MeV]", "<mu>");
    for inc in n.incident.iter().rev().take(2) {
        if inc.secondary_moments.is_empty() {
            println!("  E_p={:.4e}: NO MOMENTS", inc.incident_ev / 1e6);
            continue;
        }
        let m = &inc.secondary_moments;
        for idx in [m.len() - 1, m.len() * 3 / 4, m.len() / 2, m.len() / 4, 0] {
            let (e_out, mom) = &m[idx];
            let mu = if mom[0] > 0.0 { mom[1] / mom[0] } else { 0.0 };
            println!(
                "{:>12.4} {:>12.4} {:>9.4}",
                inc.incident_ev / 1e6,
                e_out / 1e6,
                mu
            );
        }
        println!();
    }
}
