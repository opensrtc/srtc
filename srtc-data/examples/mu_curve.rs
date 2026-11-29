//! Print the parsed MF4 elastic ⟨μ⟩ curve (CM and lab) for an evaluation, so the
//! transport-correction input can be eyeballed against the evaluation.
//! `cargo run -p srtc-data --example mu_curve -- <file.zip> <A>`
fn main() {
    let mut a = std::env::args().skip(1);
    let path = a.next().expect("zip path");
    let mass: f64 = a.next().expect("mass number A").parse().unwrap();
    let text = srtc_data::endf6::read_dat_from_zip(std::path::Path::new(&path)).unwrap();
    let m = srtc_data::endf_mf4::parse_mf4_moments(&text, 2);
    println!("lab_frame={} points={}", m.lab_frame, m.mu_cm.len());
    println!("{:>14} {:>10} {:>10}", "E [MeV]", "<mu>_CM", "<mu>_lab");
    for e_mev in [1e-8, 1e-3, 0.1, 1.0, 5.0, 14.0, 20.0] {
        let mu_cm = m.mu_at(e_mev * 1.0e6);
        println!(
            "{e_mev:>14.4e} {mu_cm:>10.4} {:>10.4}",
            srtc_data::endf_mf4::mu_lab_from_cm(mu_cm, mass)
        );
    }
}
