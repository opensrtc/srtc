//! Ad-hoc inventory tool: list the MF6 products (ZAP) an evaluation carries for
//! a given MT, using the crate's own tested cursor rather than a throwaway
//! parser. `cargo run -p srtc-data --example mf6_products -- <file.dat> <mt>...`
fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (path, mts) = args.split_first().expect("usage: <file.dat> <mt>...");
    let text = std::fs::read_to_string(path).expect("read evaluation");
    for mt in mts {
        let mt: u32 = mt.parse().expect("mt");
        let ys = srtc_data::endf_mf6::parse_mf6_yields(&text, mt);
        println!("MF6 MT{mt}: {} products", ys.len());
        for y in &ys {
            let name = match y.zap {
                0 => "PHOTON",
                1 => "neutron",
                11 => "ELECTRON",
                1001 => "proton",
                1002 => "deuteron",
                1003 => "triton",
                2003 => "he3",
                2004 => "alpha",
                _ => "heavy",
            };
            let n = y.yield_pairs.len();
            let first = y.yield_pairs.first().copied().unwrap_or((0.0, 0.0));
            let last = y.yield_pairs.last().copied().unwrap_or((0.0, 0.0));
            println!(
                "   ZAP={:6} ({name:8}) LAW={} yield pts={n:4}  y({:.4e} eV)={:.4e}  y({:.4e} eV)={:.4e}",
                y.zap, y.law, first.0, first.1, last.0, last.1
            );
        }
    }
}
