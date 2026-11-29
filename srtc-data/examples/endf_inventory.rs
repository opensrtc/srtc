//! Inventory the MF/MT sections an ENDF-6 evaluation carries, so "which JENDL-5
//! data does the pipeline actually use?" can be answered from the files rather
//! than from memory.
//! `cargo run -p srtc-data --example endf_inventory -- <file.zip|file.dat>...`
use std::collections::{BTreeMap, BTreeSet};

fn main() {
    for path in std::env::args().skip(1) {
        let p = std::path::PathBuf::from(&path);
        let text = if path.ends_with(".zip") {
            srtc_data::endf6::read_dat_from_zip(&p).expect("read zip")
        } else {
            std::fs::read_to_string(&p).expect("read dat")
        };
        let mut inv: BTreeMap<u32, BTreeSet<u32>> = BTreeMap::new();
        for line in text.lines() {
            if line.len() < 75 {
                continue;
            }
            let (Ok(mf), Ok(mt)) = (
                line[70..72].trim().parse::<u32>(),
                line[72..75].trim().parse::<u32>(),
            ) else {
                continue;
            };
            if mf == 0 || mt == 0 {
                continue;
            }
            inv.entry(mf).or_default().insert(mt);
        }
        println!("== {path}");
        for (mf, mts) in &inv {
            let list: Vec<String> = mts.iter().take(40).map(|m| m.to_string()).collect();
            let more = if mts.len() > 40 { "…" } else { "" };
            println!("   MF{mf:<3} ({:3} MT) {}{more}", mts.len(), list.join(","));
        }
    }
}
