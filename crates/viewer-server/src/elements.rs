//! Periodic-table element data for the user-material builder: Z, symbol, name,
//! standard atomic weight [g/mol] (CIAAW abridged values; conventional values
//! for elements without stable isotopes). Served to the frontend so the
//! atom-% → weight-fraction conversion has one source of truth.

use serde::Serialize;

#[derive(Debug, Clone, Copy, Serialize)]
pub struct ElementInfo {
    pub z: u32,
    pub symbol: &'static str,
    pub name: &'static str,
    pub atomic_mass_g_mol: f64,
}

pub const ELEMENTS: &[ElementInfo] = &[
    ElementInfo {
        z: 1,
        symbol: "H",
        name: "Hydrogen",
        atomic_mass_g_mol: 1.008,
    },
    ElementInfo {
        z: 2,
        symbol: "He",
        name: "Helium",
        atomic_mass_g_mol: 4.0026,
    },
    ElementInfo {
        z: 3,
        symbol: "Li",
        name: "Lithium",
        atomic_mass_g_mol: 6.94,
    },
    ElementInfo {
        z: 4,
        symbol: "Be",
        name: "Beryllium",
        atomic_mass_g_mol: 9.0122,
    },
    ElementInfo {
        z: 5,
        symbol: "B",
        name: "Boron",
        atomic_mass_g_mol: 10.81,
    },
    ElementInfo {
        z: 6,
        symbol: "C",
        name: "Carbon",
        atomic_mass_g_mol: 12.011,
    },
    ElementInfo {
        z: 7,
        symbol: "N",
        name: "Nitrogen",
        atomic_mass_g_mol: 14.007,
    },
    ElementInfo {
        z: 8,
        symbol: "O",
        name: "Oxygen",
        atomic_mass_g_mol: 15.999,
    },
    ElementInfo {
        z: 9,
        symbol: "F",
        name: "Fluorine",
        atomic_mass_g_mol: 18.998,
    },
    ElementInfo {
        z: 10,
        symbol: "Ne",
        name: "Neon",
        atomic_mass_g_mol: 20.180,
    },
    ElementInfo {
        z: 11,
        symbol: "Na",
        name: "Sodium",
        atomic_mass_g_mol: 22.990,
    },
    ElementInfo {
        z: 12,
        symbol: "Mg",
        name: "Magnesium",
        atomic_mass_g_mol: 24.305,
    },
    ElementInfo {
        z: 13,
        symbol: "Al",
        name: "Aluminum",
        atomic_mass_g_mol: 26.982,
    },
    ElementInfo {
        z: 14,
        symbol: "Si",
        name: "Silicon",
        atomic_mass_g_mol: 28.085,
    },
    ElementInfo {
        z: 15,
        symbol: "P",
        name: "Phosphorus",
        atomic_mass_g_mol: 30.974,
    },
    ElementInfo {
        z: 16,
        symbol: "S",
        name: "Sulfur",
        atomic_mass_g_mol: 32.06,
    },
    ElementInfo {
        z: 17,
        symbol: "Cl",
        name: "Chlorine",
        atomic_mass_g_mol: 35.45,
    },
    ElementInfo {
        z: 18,
        symbol: "Ar",
        name: "Argon",
        atomic_mass_g_mol: 39.95,
    },
    ElementInfo {
        z: 19,
        symbol: "K",
        name: "Potassium",
        atomic_mass_g_mol: 39.098,
    },
    ElementInfo {
        z: 20,
        symbol: "Ca",
        name: "Calcium",
        atomic_mass_g_mol: 40.078,
    },
    ElementInfo {
        z: 21,
        symbol: "Sc",
        name: "Scandium",
        atomic_mass_g_mol: 44.956,
    },
    ElementInfo {
        z: 22,
        symbol: "Ti",
        name: "Titanium",
        atomic_mass_g_mol: 47.867,
    },
    ElementInfo {
        z: 23,
        symbol: "V",
        name: "Vanadium",
        atomic_mass_g_mol: 50.942,
    },
    ElementInfo {
        z: 24,
        symbol: "Cr",
        name: "Chromium",
        atomic_mass_g_mol: 51.996,
    },
    ElementInfo {
        z: 25,
        symbol: "Mn",
        name: "Manganese",
        atomic_mass_g_mol: 54.938,
    },
    ElementInfo {
        z: 26,
        symbol: "Fe",
        name: "Iron",
        atomic_mass_g_mol: 55.845,
    },
    ElementInfo {
        z: 27,
        symbol: "Co",
        name: "Cobalt",
        atomic_mass_g_mol: 58.933,
    },
    ElementInfo {
        z: 28,
        symbol: "Ni",
        name: "Nickel",
        atomic_mass_g_mol: 58.693,
    },
    ElementInfo {
        z: 29,
        symbol: "Cu",
        name: "Copper",
        atomic_mass_g_mol: 63.546,
    },
    ElementInfo {
        z: 30,
        symbol: "Zn",
        name: "Zinc",
        atomic_mass_g_mol: 65.38,
    },
    ElementInfo {
        z: 31,
        symbol: "Ga",
        name: "Gallium",
        atomic_mass_g_mol: 69.723,
    },
    ElementInfo {
        z: 32,
        symbol: "Ge",
        name: "Germanium",
        atomic_mass_g_mol: 72.630,
    },
    ElementInfo {
        z: 33,
        symbol: "As",
        name: "Arsenic",
        atomic_mass_g_mol: 74.922,
    },
    ElementInfo {
        z: 34,
        symbol: "Se",
        name: "Selenium",
        atomic_mass_g_mol: 78.971,
    },
    ElementInfo {
        z: 35,
        symbol: "Br",
        name: "Bromine",
        atomic_mass_g_mol: 79.904,
    },
    ElementInfo {
        z: 36,
        symbol: "Kr",
        name: "Krypton",
        atomic_mass_g_mol: 83.798,
    },
    ElementInfo {
        z: 37,
        symbol: "Rb",
        name: "Rubidium",
        atomic_mass_g_mol: 85.468,
    },
    ElementInfo {
        z: 38,
        symbol: "Sr",
        name: "Strontium",
        atomic_mass_g_mol: 87.62,
    },
    ElementInfo {
        z: 39,
        symbol: "Y",
        name: "Yttrium",
        atomic_mass_g_mol: 88.906,
    },
    ElementInfo {
        z: 40,
        symbol: "Zr",
        name: "Zirconium",
        atomic_mass_g_mol: 91.224,
    },
    ElementInfo {
        z: 41,
        symbol: "Nb",
        name: "Niobium",
        atomic_mass_g_mol: 92.906,
    },
    ElementInfo {
        z: 42,
        symbol: "Mo",
        name: "Molybdenum",
        atomic_mass_g_mol: 95.95,
    },
    ElementInfo {
        z: 43,
        symbol: "Tc",
        name: "Technetium",
        atomic_mass_g_mol: 97.0,
    },
    ElementInfo {
        z: 44,
        symbol: "Ru",
        name: "Ruthenium",
        atomic_mass_g_mol: 101.07,
    },
    ElementInfo {
        z: 45,
        symbol: "Rh",
        name: "Rhodium",
        atomic_mass_g_mol: 102.91,
    },
    ElementInfo {
        z: 46,
        symbol: "Pd",
        name: "Palladium",
        atomic_mass_g_mol: 106.42,
    },
    ElementInfo {
        z: 47,
        symbol: "Ag",
        name: "Silver",
        atomic_mass_g_mol: 107.87,
    },
    ElementInfo {
        z: 48,
        symbol: "Cd",
        name: "Cadmium",
        atomic_mass_g_mol: 112.41,
    },
    ElementInfo {
        z: 49,
        symbol: "In",
        name: "Indium",
        atomic_mass_g_mol: 114.82,
    },
    ElementInfo {
        z: 50,
        symbol: "Sn",
        name: "Tin",
        atomic_mass_g_mol: 118.71,
    },
    ElementInfo {
        z: 51,
        symbol: "Sb",
        name: "Antimony",
        atomic_mass_g_mol: 121.76,
    },
    ElementInfo {
        z: 52,
        symbol: "Te",
        name: "Tellurium",
        atomic_mass_g_mol: 127.60,
    },
    ElementInfo {
        z: 53,
        symbol: "I",
        name: "Iodine",
        atomic_mass_g_mol: 126.90,
    },
    ElementInfo {
        z: 54,
        symbol: "Xe",
        name: "Xenon",
        atomic_mass_g_mol: 131.29,
    },
    ElementInfo {
        z: 55,
        symbol: "Cs",
        name: "Cesium",
        atomic_mass_g_mol: 132.91,
    },
    ElementInfo {
        z: 56,
        symbol: "Ba",
        name: "Barium",
        atomic_mass_g_mol: 137.33,
    },
    ElementInfo {
        z: 57,
        symbol: "La",
        name: "Lanthanum",
        atomic_mass_g_mol: 138.91,
    },
    ElementInfo {
        z: 58,
        symbol: "Ce",
        name: "Cerium",
        atomic_mass_g_mol: 140.12,
    },
    ElementInfo {
        z: 59,
        symbol: "Pr",
        name: "Praseodymium",
        atomic_mass_g_mol: 140.91,
    },
    ElementInfo {
        z: 60,
        symbol: "Nd",
        name: "Neodymium",
        atomic_mass_g_mol: 144.24,
    },
    ElementInfo {
        z: 61,
        symbol: "Pm",
        name: "Promethium",
        atomic_mass_g_mol: 145.0,
    },
    ElementInfo {
        z: 62,
        symbol: "Sm",
        name: "Samarium",
        atomic_mass_g_mol: 150.36,
    },
    ElementInfo {
        z: 63,
        symbol: "Eu",
        name: "Europium",
        atomic_mass_g_mol: 151.96,
    },
    ElementInfo {
        z: 64,
        symbol: "Gd",
        name: "Gadolinium",
        atomic_mass_g_mol: 157.25,
    },
    ElementInfo {
        z: 65,
        symbol: "Tb",
        name: "Terbium",
        atomic_mass_g_mol: 158.93,
    },
    ElementInfo {
        z: 66,
        symbol: "Dy",
        name: "Dysprosium",
        atomic_mass_g_mol: 162.50,
    },
    ElementInfo {
        z: 67,
        symbol: "Ho",
        name: "Holmium",
        atomic_mass_g_mol: 164.93,
    },
    ElementInfo {
        z: 68,
        symbol: "Er",
        name: "Erbium",
        atomic_mass_g_mol: 167.26,
    },
    ElementInfo {
        z: 69,
        symbol: "Tm",
        name: "Thulium",
        atomic_mass_g_mol: 168.93,
    },
    ElementInfo {
        z: 70,
        symbol: "Yb",
        name: "Ytterbium",
        atomic_mass_g_mol: 173.05,
    },
    ElementInfo {
        z: 71,
        symbol: "Lu",
        name: "Lutetium",
        atomic_mass_g_mol: 174.97,
    },
    ElementInfo {
        z: 72,
        symbol: "Hf",
        name: "Hafnium",
        atomic_mass_g_mol: 178.49,
    },
    ElementInfo {
        z: 73,
        symbol: "Ta",
        name: "Tantalum",
        atomic_mass_g_mol: 180.95,
    },
    ElementInfo {
        z: 74,
        symbol: "W",
        name: "Tungsten",
        atomic_mass_g_mol: 183.84,
    },
    ElementInfo {
        z: 75,
        symbol: "Re",
        name: "Rhenium",
        atomic_mass_g_mol: 186.21,
    },
    ElementInfo {
        z: 76,
        symbol: "Os",
        name: "Osmium",
        atomic_mass_g_mol: 190.23,
    },
    ElementInfo {
        z: 77,
        symbol: "Ir",
        name: "Iridium",
        atomic_mass_g_mol: 192.22,
    },
    ElementInfo {
        z: 78,
        symbol: "Pt",
        name: "Platinum",
        atomic_mass_g_mol: 195.08,
    },
    ElementInfo {
        z: 79,
        symbol: "Au",
        name: "Gold",
        atomic_mass_g_mol: 196.97,
    },
    ElementInfo {
        z: 80,
        symbol: "Hg",
        name: "Mercury",
        atomic_mass_g_mol: 200.59,
    },
    ElementInfo {
        z: 81,
        symbol: "Tl",
        name: "Thallium",
        atomic_mass_g_mol: 204.38,
    },
    ElementInfo {
        z: 82,
        symbol: "Pb",
        name: "Lead",
        atomic_mass_g_mol: 207.2,
    },
    ElementInfo {
        z: 83,
        symbol: "Bi",
        name: "Bismuth",
        atomic_mass_g_mol: 208.98,
    },
    ElementInfo {
        z: 84,
        symbol: "Po",
        name: "Polonium",
        atomic_mass_g_mol: 209.0,
    },
    ElementInfo {
        z: 85,
        symbol: "At",
        name: "Astatine",
        atomic_mass_g_mol: 210.0,
    },
    ElementInfo {
        z: 86,
        symbol: "Rn",
        name: "Radon",
        atomic_mass_g_mol: 222.0,
    },
    ElementInfo {
        z: 87,
        symbol: "Fr",
        name: "Francium",
        atomic_mass_g_mol: 223.0,
    },
    ElementInfo {
        z: 88,
        symbol: "Ra",
        name: "Radium",
        atomic_mass_g_mol: 226.0,
    },
    ElementInfo {
        z: 89,
        symbol: "Ac",
        name: "Actinium",
        atomic_mass_g_mol: 227.0,
    },
    ElementInfo {
        z: 90,
        symbol: "Th",
        name: "Thorium",
        atomic_mass_g_mol: 232.04,
    },
    ElementInfo {
        z: 91,
        symbol: "Pa",
        name: "Protactinium",
        atomic_mass_g_mol: 231.04,
    },
    ElementInfo {
        z: 92,
        symbol: "U",
        name: "Uranium",
        atomic_mass_g_mol: 238.03,
    },
    ElementInfo {
        z: 93,
        symbol: "Np",
        name: "Neptunium",
        atomic_mass_g_mol: 237.0,
    },
    ElementInfo {
        z: 94,
        symbol: "Pu",
        name: "Plutonium",
        atomic_mass_g_mol: 244.0,
    },
    ElementInfo {
        z: 95,
        symbol: "Am",
        name: "Americium",
        atomic_mass_g_mol: 243.0,
    },
    ElementInfo {
        z: 96,
        symbol: "Cm",
        name: "Curium",
        atomic_mass_g_mol: 247.0,
    },
    ElementInfo {
        z: 97,
        symbol: "Bk",
        name: "Berkelium",
        atomic_mass_g_mol: 247.0,
    },
    ElementInfo {
        z: 98,
        symbol: "Cf",
        name: "Californium",
        atomic_mass_g_mol: 251.0,
    },
];

pub fn by_z(z: u32) -> Option<&'static ElementInfo> {
    ELEMENTS.iter().find(|e| e.z == z)
}

/// Elements the raw evaluations have no proton file for. A material with one is
/// built, and transported, without proton nuclear reactions on it. Checked
/// against the raw files by a test where they are present.
const NO_PROTON_DATA: [u32; 7] = [10, 57, 58, 63, 64, 78, 90];

/// Whether SRTC has the nuclear data to build a material that holds this
/// element: the elements `srtc-data` knows the natural isotopes of.
pub fn buildable(z: u32) -> bool {
    static KNOWN: std::sync::OnceLock<std::collections::HashSet<u32>> = std::sync::OnceLock::new();
    KNOWN
        .get_or_init(|| {
            include_str!("../../../data/reference/isotopes.csv")
                .lines()
                .skip(1)
                .filter_map(|l| l.split(',').next()?.trim().parse().ok())
                .collect()
        })
        .contains(&z)
}

/// Whether the build has proton reaction data for this element.
pub fn has_proton_data(z: u32) -> bool {
    buildable(z) && !NO_PROTON_DATA.contains(&z)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn common_elements_can_be_built_and_neodymium_cannot() {
        for z in [1, 6, 8, 13, 14, 26, 29, 74, 82] {
            assert!(buildable(z) && has_proton_data(z), "Z={z}");
        }
        assert!(!buildable(60) && !has_proton_data(60));
        assert!(buildable(78) && !has_proton_data(78));
    }

    /// The list above against the raw evaluations, where they are on disk.
    #[test]
    fn the_elements_without_proton_data_are_the_ones_listed() {
        let root =
            std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/reference/endf");
        if !root.join("jendl-5/p").is_dir() || !root.join("tendl-2025/p").is_dir() {
            eprintln!("no raw evaluations here; not checked");
            return;
        }
        let mut have = std::collections::HashSet::new();
        for lib in ["jendl-5", "endf-b-viii.1", "tendl-2025"] {
            for entry in std::fs::read_dir(root.join(lib).join("p"))
                .into_iter()
                .flatten()
            {
                // p_013-AL-27_1325.zip
                let name = entry.unwrap().file_name().to_string_lossy().to_string();
                if let Some(z) = name.get(2..5).and_then(|t| t.parse::<u32>().ok()) {
                    have.insert(z);
                }
            }
        }
        for e in ELEMENTS.iter().filter(|e| buildable(e.z)) {
            assert_eq!(has_proton_data(e.z), have.contains(&e.z), "{}", e.symbol);
        }
    }
}
