//! Locates evaluated files on disk (`data/reference/endf/<library>/<sublibrary>`)
//! and resolves an element into its natural-isotope evaluations with abundance
//! shares (`EndfCatalog::resolve_element`), for one library or the composite
//! cascade.

use anyhow::{Context, Result};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::str::FromStr;
use std::sync::{Arc, Mutex, OnceLock};

pub const DEFAULT_LIBRARY: &str = "jendl-5";
pub const FALLBACK_LIBRARY: &str = "endf-b-viii.1";

/// The citation JAEA asks for in any publication that uses JENDL-5, SRTC's
/// default evaluation (<https://wwwndc.jaea.go.jp/jendl/j5/j5.html>). Written into
/// every library's `pointwise_provider.toml` and printed by `srtc` when it loads
/// a JENDL-5 library. See THIRD_PARTY.md.
pub const JENDL5_CITATION: &str = "O. Iwamoto, N. Iwamoto, S. Kunieda, F. Minato, \
    S. Nakayama, Y. Abe, et al., \"Japanese evaluated nuclear data library version 5: \
    JENDL-5\", J. Nucl. Sci. Technol. 60(1), 1-60 (2023), doi:10.1080/00223131.2022.2141903";

/// Attribution for an on-disk library directory name. Only JENDL-5's is the
/// evaluator's own requested citation; the others name the evaluator, whose
/// project page gives the citation for the version used.
pub fn library_attribution(library: &str) -> &'static str {
    match library {
        "jendl-5" => JENDL5_CITATION,
        "endf-b-viii.1" => {
            "ENDF/B-VIII.1, Cross Section Evaluation Working Group (CSEWG), \
            National Nuclear Data Center, Brookhaven National Laboratory"
        }
        "jeff-4.0" => {
            "JEFF-4.0, Joint Evaluated Fission and Fusion project, OECD Nuclear Energy Agency"
        }
        "tendl-2025" => "TENDL-2025, TALYS-based Evaluated Nuclear Data Library",
        _ => "unknown evaluated library",
    }
}

/// Every evaluation this process took from a library OTHER than the selection's
/// primary one (e.g. a nuclide JENDL-5 lacks, filled from ENDF/B-VIII.1), as
/// `"<sublibrary> <Symbol>-<A> from <library>"`. Logged once as it happens and
/// written into the provider file, so a library states exactly where it departs
/// from its named evaluation.
static FALLBACK_EVALUATIONS: OnceLock<Mutex<std::collections::BTreeSet<String>>> = OnceLock::new();

fn record_fallback(folder: &str, z: u32, mass_number: u32, library: &str) {
    let key = format!(
        "{folder} {}-{} from {library}",
        element_symbol(z),
        if mass_number == 0 {
            "nat".to_string()
        } else {
            mass_number.to_string()
        }
    );
    let set = FALLBACK_EVALUATIONS.get_or_init(|| Mutex::new(Default::default()));
    if let Ok(mut set) = set.lock() {
        if set.insert(key.clone()) {
            eprintln!(
                "srtc-data: evaluation not in the primary library; using {key} ({})",
                library_attribution(library)
            );
        }
    }
}

/// The fallback evaluations recorded so far in this process (sorted).
pub fn fallback_evaluations() -> Vec<String> {
    FALLBACK_EVALUATIONS
        .get()
        .and_then(|s| s.lock().ok().map(|s| s.iter().cloned().collect()))
        .unwrap_or_default()
}

/// Which evaluated nuclear data library (or combination) to use when building
/// HDF5 physics tables.
///
/// Composite cascades through all available libraries in priority order
/// (JENDL-5 → JEFF-4.0 → ENDF-B-VIII.1 → TENDL-2025) and uses the first
/// library that has data for each nuclide/reaction, giving the broadest
/// element and reaction coverage.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum LibrarySelection {
    /// JENDL-5 (primary), then ENDF-B-VIII.1, then TENDL-2025 — the default.
    #[default]
    Jendl5,
    /// JEFF-4.0 (primary), then ENDF-B-VIII.1, then TENDL-2025.
    Jeff40,
    /// TENDL-2025 (primary) with ENDF-B-VIII.1 fallback.
    Tendl2025,
    /// ENDF-B-VIII.1, then TENDL-2025 for nuclides it does not evaluate.
    EndfB8,
    /// Cascade across all libraries: JENDL-5 → JEFF-4.0 → ENDF-B-VIII.1 → TENDL-2025.
    Composite,
}

impl LibrarySelection {
    /// Ordered list of on-disk library directory names to search for each nuclide.
    pub fn search_order(self) -> &'static [&'static str] {
        match self {
            // TENDL-2025 closes every cascade: it is the only library with a
            // proton evaluation for every stable nuclide (B-11, S-32, La-139,
            // ...). Without it the charged-particle sublibraries dropped ten
            // elements outright and renormalized B, Cd, Ba and Te over the
            // isotopes that happened to be evaluated (B: B-10 alone, 20% of
            // natural boron, standing in for all of it). Each TENDL pick is
            // reported through `record_fallback`.
            Self::Jendl5 => &["jendl-5", "endf-b-viii.1", "tendl-2025"],
            Self::Jeff40 => &["jeff-4.0", "endf-b-viii.1", "tendl-2025"],
            Self::Tendl2025 => &["tendl-2025", "endf-b-viii.1"],
            Self::EndfB8 => &["endf-b-viii.1", "tendl-2025"],
            Self::Composite => &["jendl-5", "jeff-4.0", "endf-b-viii.1", "tendl-2025"],
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::Jendl5 => "JENDL-5",
            Self::Jeff40 => "JEFF-4.0",
            Self::Tendl2025 => "TENDL-2025",
            Self::EndfB8 => "ENDF-B-VIII.1",
            Self::Composite => "composite (JENDL-5/JEFF-4.0/ENDF-B-VIII.1/TENDL-2025)",
        }
    }
}

impl std::fmt::Display for LibrarySelection {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.label())
    }
}

impl FromStr for LibrarySelection {
    type Err = anyhow::Error;

    fn from_str(s: &str) -> Result<Self> {
        match s.to_ascii_lowercase().as_str() {
            "jendl5" | "jendl-5" | "jendl" => Ok(Self::Jendl5),
            "jeff40" | "jeff-40" | "jeff-4.0" | "jeff4" | "jeff" => Ok(Self::Jeff40),
            "tendl2025" | "tendl-2025" | "tendl" => Ok(Self::Tendl2025),
            "endf8" | "endf-8" | "endf-b-viii.1" | "endfb8" | "endf" => Ok(Self::EndfB8),
            "composite" | "all" => Ok(Self::Composite),
            other => anyhow::bail!(
                "unknown library {:?}; valid: jendl5, jeff40, tendl2025, endf8, composite",
                other
            ),
        }
    }
}

pub struct EndfCatalog {
    root: PathBuf,
    /// Ordered list of library directory names to try for each nuclide.
    libraries: Vec<String>,
    /// False for a charged-particle ("light") library: the neutron sublibrary is
    /// deliberately absent, every element resolves to NO neutron evaluation, and
    /// the tables built from it carry no neutron interaction at all. Neutrons are
    /// still produced (by proton reactions, from the `p` sublibrary) and leave
    /// without depositing; the library says so (`neutron_data = "omitted"`).
    neutrons: bool,
}

/// One nuclide's contribution to an element, as resolved by
/// [`EndfCatalog::resolve_element`].
#[derive(Debug, Clone)]
pub struct NuclideShare {
    pub z: u32,
    /// Mass number, or 0 for an elemental (A=0) evaluation.
    pub a: u32,
    /// Share of the element's **atoms** this evaluation carries. Sums to 1
    /// across the returned set. Use for per-collision quantities (yields,
    /// mean cosines).
    pub atom_share: f64,
    /// Share of the element's **mass** this evaluation carries
    /// (`atom_share · A_nuclide / A_element`). Sums to 1 across the returned
    /// set. Use for macroscopic cross sections, which pair with the per-nuclide
    /// `N_A / A` inside `barn_to_cm2_g`.
    pub weight_share: f64,
    /// Mass [g/mol] to use in the barn -> cm^2/g conversion for this share.
    pub mass: f64,
    /// Library directory that supplied the evaluation.
    pub library: String,
    pub path: PathBuf,
}

/// Warn once per (sublibrary, Z) when the natural isotopes that have
/// evaluations do not cover the element.
///
/// Deduplicated because materials build in parallel across 412 compendium
/// entries: without this the same missing nuclide would be reported hundreds of
/// times. Silent below the threshold — a 99.9%-covered element is not worth
/// interrupting a build over, but a 60%-covered one is a real accuracy loss the
/// user must know about.
fn report_partial_coverage(
    folder: &str,
    z: u32,
    covered: f64,
    found: &[(crate::isotopes::Nuclide, PathBuf)],
) {
    const REPORT_BELOW: f64 = 0.999;
    if covered >= REPORT_BELOW {
        return;
    }
    use std::collections::HashSet;
    use std::sync::Mutex;
    static SEEN: Mutex<Option<HashSet<(String, u32)>>> = Mutex::new(None);
    let mut guard = match SEEN.lock() {
        Ok(g) => g,
        Err(poisoned) => poisoned.into_inner(),
    };
    let seen = guard.get_or_insert_with(HashSet::new);
    if !seen.insert((folder.to_string(), z)) {
        return;
    }
    let have: Vec<String> = found.iter().map(|(n, _)| n.a.to_string()).collect();
    let missing: Vec<String> = crate::isotopes::natural_composition(z)
        .iter()
        .filter(|n| !found.iter().any(|(f, _)| f.a == n.a))
        .map(|n| format!("{}({:.3}%)", n.a, n.abundance * 100.0))
        .collect();
    eprintln!(
        "srtc-data: {folder} evaluations for {} (Z={z}) cover {:.2}% of natural abundance \
         — using A = [{}]; missing A = [{}]. Abundances are renormalized over what is present.",
        element_symbol(z),
        covered * 100.0,
        have.join(", "),
        missing.join(", ")
    );
}

/// `(Z, A) -> path` index of one `<library>/<folder>` directory, built once.
///
/// This used to be a fresh `read_dir` scan on every lookup. That was already
/// wasteful — 412 materials x 67 elements x 4 sublibraries — and isotopic
/// expansion multiplies the lookup count by the isotope multiplicity (Sn has 10
/// natural isotopes, Xe 9, Cd 8). The JENDL-5 neutron directory alone holds 796
/// entries, so the scans dominated resolution time.
///
/// Entries whose mass number does not parse are skipped, which correctly
/// excludes metastable files (`ag-106m`): they are not ground-state
/// evaluations. A directory that does not exist indexes empty.
fn directory_index(dir: &Path) -> Result<Arc<HashMap<(u32, u32), PathBuf>>> {
    static CACHE: OnceLock<Mutex<HashMap<PathBuf, Arc<HashMap<(u32, u32), PathBuf>>>>> =
        OnceLock::new();
    let cache = CACHE.get_or_init(|| Mutex::new(HashMap::new()));
    {
        let guard = cache.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(index) = guard.get(dir) {
            return Ok(Arc::clone(index));
        }
    }

    let mut index: HashMap<(u32, u32), PathBuf> = HashMap::new();
    if dir.is_dir() {
        for entry in std::fs::read_dir(dir).with_context(|| format!("reading {}", dir.display()))? {
            let entry = entry?;
            let path = entry.path();
            if path.extension().and_then(|ext| ext.to_str()) != Some("zip") {
                continue;
            }
            let name = entry.file_name().to_string_lossy().to_ascii_lowercase();
            // `<folder>_<zzz>-<symbol>-<a>_<mat>.zip`
            let Some((z, a)) = parse_z_and_mass(&name) else {
                continue;
            };
            index.entry((z, a)).or_insert(path);
        }
    }

    let index = Arc::new(index);
    let mut guard = cache.lock().unwrap_or_else(|e| e.into_inner());
    Ok(Arc::clone(guard.entry(dir.to_path_buf()).or_insert(index)))
}

/// Parse `(Z, A)` from a lowercased ENDF zip filename such as
/// `n_026-fe-56_2631.zip`. Returns `None` for metastable or malformed names.
fn parse_z_and_mass(name: &str) -> Option<(u32, u32)> {
    let stem = name.strip_suffix(".zip")?;
    let (_prefix, rest) = stem.split_once('_')?;
    let mut parts = rest.split('-');
    let z: u32 = parts.next()?.parse().ok()?;
    let _symbol = parts.next()?;
    let a: u32 = parts.next()?.split('_').next()?.parse().ok()?;
    Some((z, a))
}

/// Extract the library directory from `<root>/<library>/<folder>/<file>.zip`.
fn library_of(path: &Path) -> String {
    path.parent()
        .and_then(|p| p.parent())
        .and_then(|p| p.file_name())
        .map(|f| f.to_string_lossy().into_owned())
        .unwrap_or_default()
}

impl EndfCatalog {
    /// Construct with an explicit ordered search list.
    pub fn new(
        root: impl AsRef<Path>,
        libraries: impl IntoIterator<Item = impl Into<String>>,
    ) -> Self {
        Self {
            root: root.as_ref().to_path_buf(),
            libraries: libraries.into_iter().map(Into::into).collect(),
            neutrons: true,
        }
    }

    /// `false` builds a charged-particle library: see the `neutrons` field.
    pub fn with_neutrons(mut self, neutrons: bool) -> Self {
        self.neutrons = neutrons;
        self
    }

    /// Whether neutron evaluations are read at all (see [`Self::with_neutrons`]).
    pub fn has_neutrons(&self) -> bool {
        self.neutrons
    }

    /// Backward-compatible constructor: JENDL-5 primary, ENDF-B-VIII.1 fallback.
    pub fn from_repo(repo: &Path) -> Self {
        Self::for_selection(repo, LibrarySelection::default())
    }

    /// Construct using the given library selection strategy.
    pub fn for_selection(repo: &Path, selection: LibrarySelection) -> Self {
        let root = repo.join("data/reference/endf");
        Self::new(root, selection.search_order().iter().copied())
    }

    /// Resolve the nuclide set that represents element `z` in `folder`.
    ///
    /// **This is the single seam every transport stack shares** — 1D pointwise,
    /// 3D multigroup forward and 3D adjoint all go through here, so they cannot
    /// disagree about which nuclide "Fe" means. Callers iterate the returned
    /// shares and weight each evaluation by `fraction`.
    ///
    /// `e` and `photo` ship genuine natural-element (A=0) evaluations and
    /// resolve to a single elemental share. `n` and `p` are evaluated per
    /// nuclide, so the element is represented by its natural composition
    /// ([`crate::isotopes`]).
    ///
    /// Returns the element's **full natural isotopic mixture** for `n` and `p`:
    /// one share per naturally occurring nuclide that has an evaluation, with
    /// abundances renormalized over those found and each share carrying its own
    /// nuclidic mass. `e` and `photo` return a single elemental share.
    ///
    /// The two share fields are not interchangeable:
    /// - `weight_share` for macroscopic cross sections, which pair with the
    ///   per-nuclide `N_A / A` in `barn_to_cm2_g`.
    /// - `atom_share` for per-collision averages (mean cosine, reaction yields),
    ///   which weight by how often a collision lands on each nuclide.
    pub fn resolve_element(&self, folder: &str, z: u32) -> Result<Vec<NuclideShare>> {
        if folder == "n" && !self.neutrons {
            return Ok(Vec::new());
        }
        // Elemental sublibraries: a real A=0 evaluation exists.
        if let Some(path) = self.find_exact(folder, z, 0)? {
            return Ok(vec![NuclideShare {
                z,
                a: 0,
                atom_share: 1.0,
                weight_share: 1.0,
                mass: crate::evaluated::element_atomic_mass(z),
                library: library_of(&path),
                path,
            }]);
        }

        // Isotopic sublibraries: take every naturally occurring nuclide that has
        // an evaluation. Abundance order only sets the returned order.
        let composition = crate::isotopes::natural_composition(z);
        if composition.is_empty() {
            anyhow::bail!(
                "no natural isotopic composition tabulated for Z={z} \
                 (add it to data/reference/isotopes.csv)"
            );
        }

        let mut found = Vec::new();
        let mut covered = 0.0;
        for nuclide in composition {
            if let Some(path) = self.find_exact(folder, z, nuclide.a)? {
                covered += nuclide.abundance;
                found.push((*nuclide, path));
            }
        }
        if found.is_empty() {
            anyhow::bail!(
                "no {folder} evaluation for any naturally occurring isotope of Z={z} \
                 (tried A = {}) in [{}] under {}; fetch them with \
                 `scripts/fetch_evaluations.py --library <library>` (element {})",
                composition
                    .iter()
                    .map(|n| n.a.to_string())
                    .collect::<Vec<_>>()
                    .join(", "),
                self.libraries.join(", "),
                self.root.display(),
                element_symbol(z)
            );
        }

        // Renormalize over the isotopes actually available. Dropping a nuclide
        // without renormalizing would silently thin the material; renormalizing
        // instead redistributes its abundance over its siblings, which is the
        // better approximation — but it is still an approximation, so anything
        // materially incomplete is reported.
        report_partial_coverage(folder, z, covered, &found);

        // weight_share_j = f_j·A_j / Σ_k f_k·A_k — the nuclide's share of the
        // element's MASS, which is what the macroscopic sum needs.
        let mass_denom: f64 = found.iter().map(|(n, _)| n.abundance * n.mass).sum();
        Ok(found
            .into_iter()
            .map(|(n, path)| NuclideShare {
                z,
                a: n.a,
                atom_share: n.abundance / covered,
                weight_share: n.abundance * n.mass / mass_denom,
                mass: n.mass,
                library: library_of(&path),
                path,
            })
            .collect())
    }

    /// Look for an exact (folder, Z, A) evaluation across the library cascade,
    /// with **no** substitution. Unlike [`Self::resolve_zip`] this never falls
    /// back to a different nuclide.
    fn find_exact(&self, folder: &str, z: u32, mass_number: u32) -> Result<Option<PathBuf>> {
        for (rank, library) in self.libraries.iter().enumerate() {
            let index = directory_index(&self.root.join(library).join(folder))?;
            if let Some(path) = index.get(&(z, mass_number)) {
                if rank > 0 {
                    record_fallback(folder, z, mass_number, library);
                }
                return Ok(Some(path.clone()));
            }
        }
        Ok(None)
    }

    /// Return the path to the best-available zip for (folder, Z, A), searching
    /// through the library list in priority order.
    ///
    /// Prefer [`Self::resolve_element`]: this entry point substitutes a
    /// different nuclide when the requested one is absent, which is how the
    /// multigroup build silently ended up on Al-26 and Fe-54.
    pub fn resolve_zip(&self, folder: &str, z: u32, mass_number: u32) -> Result<PathBuf> {
        if folder == "n" && !self.neutrons {
            anyhow::bail!(
                "neutron evaluations are omitted from this (charged-particle) library; \
                 Z={z} A={mass_number} has none by design"
            );
        }
        for (rank, library) in self.libraries.iter().enumerate() {
            if let Some(path) = self.find_in_library(library, folder, z, mass_number)? {
                if rank > 0 {
                    record_fallback(folder, z, mass_number, library);
                }
                return Ok(path);
            }
        }
        anyhow::bail!(
            "no ENDF zip for folder={folder} Z={z} A={mass_number} in [{}]",
            self.libraries.join(", ")
        )
    }

    fn find_in_library(
        &self,
        library: &str,
        folder: &str,
        z: u32,
        mass_number: u32,
    ) -> Result<Option<PathBuf>> {
        let dir = self.root.join(library).join(folder);
        if !dir.is_dir() {
            return Ok(None);
        }
        let symbol = element_symbol(z).to_ascii_lowercase();
        let mut candidates = Vec::new();
        for entry in
            std::fs::read_dir(&dir).with_context(|| format!("reading {}", dir.display()))?
        {
            let entry = entry?;
            let path = entry.path();
            if path.extension().and_then(|ext| ext.to_str()) != Some("zip") {
                continue;
            }
            let name = entry.file_name().to_string_lossy().to_ascii_lowercase();
            if !name.starts_with(&format!("{folder}_{z:03}")) {
                continue;
            }
            if !name.contains(&format!("-{symbol}-")) {
                continue;
            }
            candidates.push((parse_mass_number(&name).unwrap_or(999), path));
        }
        if candidates.is_empty() {
            return Ok(None);
        }
        candidates.sort_by_key(|(mass, _)| *mass);
        if mass_number == 0 {
            if let Some((_, path)) = candidates.iter().find(|(mass, _)| *mass == 0) {
                return Ok(Some(path.clone()));
            }
            if let Some((_, path)) = candidates.first() {
                return Ok(Some(path.clone()));
            }
        }
        if let Some((_, path)) = candidates.iter().find(|(mass, _)| *mass == mass_number) {
            return Ok(Some(path.clone()));
        }
        if let Some((_, path)) = candidates.iter().find(|(mass, _)| *mass == 0) {
            return Ok(Some(path.clone()));
        }
        Ok(Some(candidates[0].1.clone()))
    }
}

/// Parse the mass number out of a lowercased ENDF zip filename
/// (`n_026-fe-56_2631.zip` -> 56). Metastable names (`ag-106m`) fail to parse
/// and yield `None`, which sorts them last in candidate selection.
pub fn parse_mass_number(name: &str) -> Option<u32> {
    let stem = name.strip_suffix(".zip")?;
    let mut parts = stem.split('-');
    let _prefix = parts.next()?;
    let _z = parts.next()?;
    let mass_and_suffix = parts.next()?;
    mass_and_suffix.split('_').next()?.parse().ok()
}

pub fn element_symbol(z: u32) -> &'static str {
    static SYMBOLS: [&str; 119] = [
        "", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S",
        "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga",
        "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd",
        "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm",
        "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os",
        "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa",
        "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg",
        "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
    ];
    SYMBOLS.get(z as usize).copied().unwrap_or("Xx")
}

pub fn projectile_folder(projectile: &str) -> Option<&'static str> {
    match projectile {
        "proton" => Some("p"),
        "neutron" => Some("n"),
        "electron" => Some("e"),
        "photon" => Some("photo"),
        _ => None,
    }
}

#[cfg(test)]
mod neutron_mode_tests {
    use super::*;

    fn empty_root(tag: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("srtc-catalog-{tag}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    #[test]
    fn a_charged_only_catalog_resolves_no_neutron_evaluation_by_design() {
        let root = empty_root("charged");
        let catalog = EndfCatalog::new(&root, ["jendl-5"]).with_neutrons(false);
        assert!(!catalog.has_neutrons());
        // Empty, not an error: the builders then write no neutron interaction.
        assert!(catalog.resolve_element("n", 26).unwrap().is_empty());
        // A direct lookup names the reason instead of "not found".
        let err = catalog.resolve_zip("n", 26, 56).unwrap_err().to_string();
        assert!(err.contains("omitted"), "{err}");
        let _ = std::fs::remove_dir_all(&root);
    }

    #[test]
    fn a_full_catalog_still_requires_neutron_evaluations() {
        let root = empty_root("full");
        let catalog = EndfCatalog::new(&root, ["jendl-5"]);
        assert!(catalog.has_neutrons());
        // Nothing on disk: a full library must fail, never come back empty.
        assert!(catalog.resolve_element("n", 26).is_err());
        let _ = std::fs::remove_dir_all(&root);
    }
}
