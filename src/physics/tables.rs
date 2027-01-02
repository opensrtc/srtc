//! [`PhysicsTables`]: every continuous-energy table the 1D engine reads, loaded
//! once from a pointwise library directory.
//!
//! * Stopping powers [MeV·cm²/g] for protons, alphas and electrons, per
//!   material, from `em_stopping.h5` (built from the Geant4 ICRU 49 / PSTAR /
//!   ASTAR / ESTAR database in `data/reference/stopping`). Helium ions (α, ³He)
//!   read the alpha curve at equal velocity; ions with z > 2 are scaled off the
//!   proton curve; see [`PhysicsTables::stopping_power`].
//! * CSDA range tables [g/cm²] integrated from those curves at load
//!   ([`RangeTable`]), one per (particle, material).
//! * Electron elastic transport cross sections [cm²/g] (JENDL MF23/MF26).
//! * Photon partial cross sections [cm²/g] (`em_photon.h5`).
//! * Hadronic reaction channels, products, MF6-style yields and emission
//!   spectra (`hadronic.h5`) — see [`HadronicTables`].
//!
//! A material the library lacks is refused ([`PhysicsTables::require_material`]),
//! never substituted by another material's data.

use anyhow::{Context, Result};
use std::collections::HashMap;

/// Per-step lookups (`stopping_power`) hash small enum keys; see `crate::fxhash`.
type FxMap<K, V> = HashMap<K, V, crate::fxhash::FxBuild>;
use std::path::Path;
use std::str::FromStr;

use super::hadronic::heavy_ion::Ion;
use super::hadronic::HadronicTables;
use super::interpolate::LogCurve;
use super::lepton::photon::mechanisms::{compton, pair_production, photoelectric};
use super::lepton::photon::PhotonProcess;
use super::lepton::photon::PhotonTables;
use super::types::{MaterialKind, ParticleKind, ProductRow};

/// ⁴He nuclear rest mass [MeV] (CODATA 2018).
pub const ALPHA_MASS_MEV: f64 = 3_727.379_406_6;
/// ³He nuclear (helion) rest mass [MeV] (CODATA 2018).
pub const HELION_MASS_MEV: f64 = 2_808.391_607_43;

/// Rest mass [MeV] of the helium isotope of mass number `a`: the measured
/// nuclear masses for ³He and ⁴He, and `a` alpha-quarters otherwise (⁶He,
/// ⁸He — rare GCR fragments, where the 0.1% binding difference is immaterial
/// to a velocity match).
pub fn helium_mass_mev(a: u16) -> f64 {
    match a {
        3 => HELION_MASS_MEV,
        4 => ALPHA_MASS_MEV,
        _ => a as f64 * ALPHA_MASS_MEV / 4.0,
    }
}

/// Which materials, and whether the nuclear reactions, a set of tables was
/// asked to hold. A run names what it uses and the rest stays on disk: the
/// whole library is 79 materials and 700 MB in memory.
///
/// Asking for something left out is a fault in the caller. It panics: the
/// lookups answer "no data" as zero stopping or no interaction, which is a
/// wrong dose and not an error.
#[derive(Debug, Clone, Default)]
pub struct MaterialScope {
    /// Sorted; `None` holds every material.
    only: Option<std::sync::Arc<[MaterialKind]>>,
    without_reactions: bool,
}

impl MaterialScope {
    fn of(materials: &[MaterialKind], reactions: bool) -> Self {
        let mut only: Vec<MaterialKind> = materials.iter().map(|m| m.library()).collect();
        // LET is always LET in silicon (`raytrace::let_si_kev_um`).
        only.push(MaterialKind::Si);
        only.sort_by_key(|m| m.id());
        only.dedup();
        Self {
            only: Some(only.into()),
            without_reactions: !reactions,
        }
    }

    pub(crate) fn is_everything(&self) -> bool {
        self.only.is_none()
    }

    pub(crate) fn holds(&self, material: MaterialKind) -> bool {
        self.only.as_ref().is_none_or(|only| {
            let id = material.library().id();
            only.binary_search_by_key(&id, |m| m.id()).is_ok()
        })
    }

    /// Called where a lookup found nothing: is that the library's answer?
    #[cold]
    pub(crate) fn assert_holds(&self, material: MaterialKind) {
        assert!(
            self.holds(material),
            "physics data for {material:?} (id {}) were not loaded for this run",
            material.id()
        );
    }

    #[cold]
    pub(crate) fn assert_holds_reactions(&self, material: MaterialKind) {
        assert!(
            !self.without_reactions,
            "nuclear reaction data were not loaded for this run"
        );
        self.assert_holds(material);
    }

    /// Key for `library_cache`, which keeps each scope's tables apart.
    fn cache_part(&self) -> u64 {
        use std::hash::{Hash, Hasher};
        let Some(only) = &self.only else { return 0 };
        let mut h = std::collections::hash_map::DefaultHasher::new();
        self.without_reactions.hash(&mut h);
        only.iter().for_each(|m| m.id().hash(&mut h));
        h.finish().max(1)
    }
}

/// Cumulative CSDA range of one particle in one material, `R(E) = ∫ dE / S(E)`,
/// tabulated once on a fixed log grid when the library loads.
///
/// This is the 1D engine's per-material interpolation table: every range or
/// energy-after-thickness question (`csda_range_g_cm2`, `energy_after_g_cm2`)
/// for a (particle, material) pair reads the same table, so the answers are
/// mutually consistent — `R(E₁) − R(E₂)` is exactly the path between the two
/// energies — and a lookup costs one binary search instead of the 65 stopping
/// interpolations the integral used to redo on every call (once per electron
/// step, via the energy cut). A multi-material stack uses each layer's own
/// table; nothing is borrowed across materials.
///
/// The grid starts at [`RANGE_TABLE_EMIN_MEV`] with `R = 0` there (the range
/// below 1 keV is neglected, as the direct integral always did) and runs to the
/// top of the stopping curve at [`RANGE_TABLE_PER_DECADE`] points per decade,
/// each interval integrated with [`RANGE_TABLE_SUBSTEPS`] log-spaced trapezoids.
#[derive(Debug, Clone)]
pub struct RangeTable {
    /// `ln E` at the grid points.
    ln_e: Vec<f64>,
    /// `R` at the grid points [g/cm²], non-decreasing.
    range: Vec<f64>,
}

/// Lower end of every range table [MeV]; `R(RANGE_TABLE_EMIN_MEV) = 0`.
pub const RANGE_TABLE_EMIN_MEV: f64 = 1.0e-3;
/// Range-table grid density, points per decade of energy.
pub const RANGE_TABLE_PER_DECADE: usize = 50;
/// Trapezoids per range-table interval.
pub const RANGE_TABLE_SUBSTEPS: usize = 4;

impl RangeTable {
    /// Integrate `1/S` from [`RANGE_TABLE_EMIN_MEV`] to `e_max`. `None` when the
    /// stopping power is missing anywhere on the grid.
    fn build(e_max: f64, stopping: impl Fn(f64) -> Option<f64>) -> Option<Self> {
        let (lo, hi) = (RANGE_TABLE_EMIN_MEV.ln(), e_max.ln());
        if hi <= lo {
            return None;
        }
        let n = (((hi - lo) / std::f64::consts::LN_10) * RANGE_TABLE_PER_DECADE as f64)
            .ceil()
            .max(1.0) as usize;
        let mut ln_e = Vec::with_capacity(n + 1);
        let mut range = Vec::with_capacity(n + 1);
        let inv = |e: f64| stopping(e).map(|s| 1.0 / s.max(1.0e-12));
        let (mut acc, mut prev_e) = (0.0, RANGE_TABLE_EMIN_MEV);
        let mut prev_inv = inv(prev_e)?;
        ln_e.push(lo);
        range.push(0.0);
        let m = n * RANGE_TABLE_SUBSTEPS;
        for k in 1..=m {
            let e = (lo + (hi - lo) * k as f64 / m as f64).exp();
            let i = inv(e)?;
            acc += 0.5 * (prev_inv + i) * (e - prev_e);
            prev_e = e;
            prev_inv = i;
            if k % RANGE_TABLE_SUBSTEPS == 0 {
                ln_e.push(e.ln());
                range.push(acc);
            }
        }
        Some(Self { ln_e, range })
    }

    /// Highest tabulated energy [MeV].
    pub fn e_max(&self) -> f64 {
        self.ln_e
            .last()
            .copied()
            .unwrap_or(RANGE_TABLE_EMIN_MEV.ln())
            .exp()
    }

    /// `R(E)` [g/cm²] for `E` inside the table (linear in `ln E`; the grid is
    /// fine enough that this is exact to well under 0.1%). `None` outside.
    pub fn range_at(&self, e: f64) -> Option<f64> {
        if !(e > 0.0) {
            return None;
        }
        let x = e.ln();
        let (first, last) = (self.ln_e[0], *self.ln_e.last()?);
        if x < first || x > last + 1e-12 {
            return None;
        }
        let i = self
            .ln_e
            .partition_point(|&v| v <= x)
            .clamp(1, self.ln_e.len() - 1);
        let t = (x - self.ln_e[i - 1]) / (self.ln_e[i] - self.ln_e[i - 1]);
        Some(self.range[i - 1] + t * (self.range[i] - self.range[i - 1]))
    }

    /// Inverse: the energy whose range is `r` [g/cm²]. `r ≤ 0` gives the table
    /// floor; `r` beyond the top gives `None`.
    pub fn energy_at_range(&self, r: f64) -> Option<f64> {
        if r <= 0.0 {
            return Some(RANGE_TABLE_EMIN_MEV);
        }
        if r > *self.range.last()? {
            return None;
        }
        let i = self
            .range
            .partition_point(|&v| v < r)
            .clamp(1, self.range.len() - 1);
        let (r0, r1) = (self.range[i - 1], self.range[i]);
        let t = if r1 > r0 { (r - r0) / (r1 - r0) } else { 0.0 };
        Some((self.ln_e[i - 1] + t * (self.ln_e[i] - self.ln_e[i - 1])).exp())
    }
}

#[derive(Debug, Clone)]
pub struct PhysicsTables {
    stopping_curves: FxMap<(ParticleKind, MaterialKind), LogCurve>,
    /// Per-(particle, material) CSDA range tables, built from `stopping_curves`
    /// once at load (see [`RangeTable`]); alpha and ³He tables come from the
    /// alpha curve. Ions with z > 2 have none: their stopping is scaled off the
    /// proton curve, and their range is integrated directly.
    range_tables: FxMap<(ParticleKind, MaterialKind), RangeTable>,
    /// Electron elastic transport cross section [cm^2/g] vs energy [MeV], by material.
    electron_transport: FxMap<MaterialKind, LogCurve>,
    /// Electron RADIATIVE mass stopping power [MeV cm²/g] vs energy [MeV], by
    /// material (`em_stopping.h5` `<id>/electron_radiative`: the weight-fraction
    /// sum of its elements' Seltzer–Berger radiative stopping). Read only through
    /// [`electron_radiative_fraction`](Self::electron_radiative_fraction).
    electron_radiative: FxMap<MaterialKind, LogCurve>,
    /// Neutron kerma factor [MeV·cm²/g] vs neutron energy, per material
    /// (`em_stopping.h5` `<id>/neutron_kerma`, built per nuclide by
    /// `srtc_data::kerma`): read by [`neutron_kerma`](Self::neutron_kerma).
    neutron_kerma: FxMap<MaterialKind, LogCurve>,
    hadronic: HadronicTables,
    photons: PhotonTables,
    /// A charged-particle library (`neutron_data = "omitted"` in its provider
    /// file): it holds no neutron interaction and no neutron kerma BY DESIGN, so
    /// neutrons made by proton reactions cross every material without
    /// interacting and deposit nothing. Not an error, and not a substitution.
    neutrons_omitted: bool,
    scope: MaterialScope,
}

/// Electron elastic transport cross section per material, energy-sorted.
/// Optional: libraries older than the table read as empty.
fn load_electron_transport(
    path: &Path,
    scope: &MaterialScope,
) -> Result<FxMap<MaterialKind, LogCurve>> {
    let mut out: FxMap<MaterialKind, LogCurve> = FxMap::default();
    if !path.is_file() {
        return Ok(out);
    }
    let file = hdf5::File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let materials = file.group("materials")?;
    for name in materials.member_names()? {
        let Ok(material) = MaterialKind::from_id(name.parse()?) else {
            continue;
        };
        if !scope.holds(material) {
            continue;
        }
        let group = materials.group(&name)?;
        let energy: Vec<f64> = group.dataset("energy_mev")?.read_raw()?;
        let transport: Vec<f64> = group.dataset("transport_cm2_g")?.read_raw()?;
        let mut points: Vec<(f64, f64)> = energy.into_iter().zip(transport).collect();
        points.sort_by(|a, b| a.0.total_cmp(&b.0));
        if !points.is_empty() {
            out.insert(material, LogCurve::new(&points));
        }
    }
    Ok(out)
}

/// The curves of `em_stopping.h5`, each sorted by energy.
struct StoppingTables {
    curves: FxMap<(ParticleKind, MaterialKind), LogCurve>,
    electron_radiative: FxMap<MaterialKind, LogCurve>,
    neutron_kerma: FxMap<MaterialKind, LogCurve>,
}

impl StoppingTables {
    fn new(rows: &[srtc_data::types::StoppingRow], scope: &MaterialScope) -> Self {
        #[derive(PartialEq, Eq, Hash)]
        enum Curve {
            Stopping(ParticleKind),
            Radiative,
            Kerma,
        }
        let mut points: FxMap<(Curve, MaterialKind), Vec<(f64, f64)>> = FxMap::default();
        for row in rows {
            let curve = match row.particle.as_str() {
                "neutron_kerma" => Curve::Kerma,
                "electron_radiative" => Curve::Radiative,
                name => match ParticleKind::from_str(name) {
                    Ok(particle) => Curve::Stopping(particle),
                    Err(_) => continue,
                },
            };
            // Skip materials this process doesn't know, e.g. user-defined ones
            // synthesized by another session (SRTC_USER_MATERIALS_DIR unset here).
            let Ok(material) = MaterialKind::from_id(row.material_id) else {
                continue;
            };
            if scope.holds(material) {
                points
                    .entry((curve, material))
                    .or_default()
                    .push((row.energy_mev, row.dedx_mev_cm2_g));
            }
        }
        let mut out = Self {
            curves: FxMap::default(),
            electron_radiative: FxMap::default(),
            neutron_kerma: FxMap::default(),
        };
        for ((curve, material), mut points) in points {
            points.sort_by(|a, b| a.0.total_cmp(&b.0));
            let table = LogCurve::new(&points);
            match curve {
                Curve::Stopping(p) => drop(out.curves.insert((p, material), table)),
                Curve::Radiative => drop(out.electron_radiative.insert(material, table)),
                Curve::Kerma => drop(out.neutron_kerma.insert(material, table)),
            }
        }
        out
    }
}

impl PhysicsTables {
    /// A curve of `material`, or what a missing one means (see [`MaterialScope`]).
    #[inline]
    fn of<'a, T>(
        &self,
        table: &'a FxMap<MaterialKind, T>,
        material: MaterialKind,
    ) -> Option<&'a T> {
        let found = table.get(&material.library());
        if found.is_none() {
            self.scope.assert_holds(material);
        }
        found
    }

    #[inline]
    fn of_particle<'a, T>(
        &self,
        table: &'a FxMap<(ParticleKind, MaterialKind), T>,
        particle: ParticleKind,
        material: MaterialKind,
    ) -> Option<&'a T> {
        let found = table.get(&(particle, material.library()));
        if found.is_none() {
            self.scope.assert_holds(material);
        }
        found
    }

    /// Load ONLY the stopping-power tables, leaving every other table empty.
    ///
    /// For callers whose entire question is dE/dx — LET evaluation
    /// (`raytrace::let_si_kev_um`) is stopping power and nothing else. [`load`]
    /// reads and parses the whole library set (67 MB for jendl-5, dominated by
    /// `hadronic.h5` and its MF6 product spectra); this reads 2.7 MB.
    ///
    /// **The returned tables are not a general `PhysicsTables`.** Only
    /// [`stopping_power`](Self::stopping_power) (and anything built solely on it)
    /// is valid; reaction, photon and electron-transport queries all answer as if
    /// the libraries were empty. Use [`load`] for anything that transports.
    pub fn load_stopping_only(data_dir: impl AsRef<Path>) -> Result<Self> {
        let data_dir = data_dir.as_ref();
        let rows = srtc_data::load_stopping_library(data_dir)
            .with_context(|| format!("loading stopping library from {}", data_dir.display()))?;
        let StoppingTables {
            curves: stopping_curves,
            ..
        } = StoppingTables::new(&rows, &MaterialScope::default());
        Ok(Self {
            stopping_curves,
            range_tables: FxMap::default(),
            electron_transport: FxMap::default(),
            electron_radiative: FxMap::default(),
            neutron_kerma: FxMap::default(),
            hadronic: HadronicTables::default(),
            photons: PhotonTables::default(),
            neutrons_omitted: srtc_data::library_omits_neutrons(data_dir),
            scope: MaterialScope::default(),
        }
        .with_range_tables())
    }

    /// Load the whole library: every material and its nuclear reactions.
    pub fn load(data_dir: impl AsRef<Path>) -> Result<Self> {
        Self::load_scope(data_dir.as_ref(), MaterialScope::default())
    }

    /// Load what a run on `materials` reads (any order, repeats allowed). A
    /// lookup in any other material panics; see [`MaterialScope`].
    pub fn load_for(data_dir: impl AsRef<Path>, materials: &[MaterialKind]) -> Result<Self> {
        Self::load_scope(data_dir.as_ref(), MaterialScope::of(materials, true))
    }

    /// [`Self::load_for`] without the nuclear reactions, which are most of the
    /// library: the 3D engine takes its reactions from the multigroup matrices.
    pub fn load_for_3d(data_dir: impl AsRef<Path>, materials: &[MaterialKind]) -> Result<Self> {
        Self::load_scope(data_dir.as_ref(), MaterialScope::of(materials, false))
    }

    fn load_scope(data_dir: &Path, scope: MaterialScope) -> Result<Self> {
        crate::library_cache::cached_part("pointwise", scope.cache_part(), data_dir, || {
            Self::load_uncached(data_dir, scope)
        })
    }

    fn load_uncached(data_dir: &Path, scope: MaterialScope) -> Result<Self> {
        let context = || format!("loading HDF5 libraries from {}", data_dir.display());
        // The whole set must be there, as `srtc_data::load_libraries` requires,
        // though `materials.h5` and `fragmentation.h5` hold nothing used here.
        for name in [
            "materials.h5",
            "em_stopping.h5",
            "em_photon.h5",
            "hadronic.h5",
            "fragmentation.h5",
        ] {
            let path = data_dir.join(name);
            anyhow::ensure!(
                path.is_file(),
                "missing physics library {} (run `cargo build` or set SRTC_SKIP_DATA_BUILD after \
                 building data)",
                path.display()
            );
        }
        let stopping = srtc_data::load_stopping_library(data_dir).with_context(context)?;
        let hadronic = if scope.without_reactions {
            HadronicTables::without_data(&scope)
        } else {
            super::hadronic::library::load_hadronic(&data_dir.join("hadronic.h5"), &scope)
                .with_context(context)?
        };
        let photons =
            PhotonTables::load(&data_dir.join("em_photon.h5"), &scope).with_context(context)?;
        let electron_transport =
            load_electron_transport(&data_dir.join("em_electron_scatter.h5"), &scope)
                .with_context(context)?;
        let StoppingTables {
            curves: stopping_curves,
            electron_radiative,
            neutron_kerma,
        } = StoppingTables::new(&stopping, &scope);

        Ok(Self {
            stopping_curves,
            range_tables: FxMap::default(),
            electron_transport,
            electron_radiative,
            neutron_kerma,
            hadronic,
            photons,
            neutrons_omitted: srtc_data::library_omits_neutrons(data_dir),
            scope,
        }
        .with_range_tables())
    }

    /// Whether these tables were loaded with `material` ([`Self::load_for`]).
    pub fn holds(&self, material: MaterialKind) -> bool {
        self.scope.holds(material)
    }

    /// True for a charged-particle library: see the `neutrons_omitted` field.
    pub fn neutrons_omitted(&self) -> bool {
        self.neutrons_omitted
    }

    /// Macroscopic elastic transport cross section [cm^2/g] for electrons, i.e.
    /// `Sigma_tr/rho = (N/rho) * sigma_el * (1 - mu_bar)`, from JENDL MF23/MF26.
    /// Returns `None` when the run library has no electron transport data for
    /// the material, so callers can fall back to a radiation-length estimate.
    pub fn electron_transport_cm2_g(&self, material: MaterialKind, energy_mev: f64) -> Option<f64> {
        self.of(&self.electron_transport, material)?.at(energy_mev)
    }

    /// Fraction of an electron's continuous energy loss that is radiative
    /// (bremsstrahlung) at `energy_mev` in `material`: its own radiative stopping
    /// over its total, both from the library. `None` when the library carries no
    /// radiative curve for the material (a library built before 2026-12-02).
    pub fn electron_radiative_fraction(
        &self,
        material: MaterialKind,
        energy_mev: f64,
    ) -> Option<f64> {
        let rad = self
            .of(&self.electron_radiative, material)?
            .at(energy_mev)?;
        let total = self.stopping_power(ParticleKind::Electron, material, energy_mev)?;
        (total > 0.0).then(|| (rad / total).clamp(0.0, 1.0))
    }

    /// Neutron kerma factor [MeV·cm²/g] at `energy_mev`: the energy handed to
    /// charged particles per unit neutron fluence per gram, summed over every
    /// nuclide's own reactions (`srtc_data::kerma`). Zero below the first and
    /// above the last tabulated energy; `None` when the library carries no
    /// kerma for the material (built before 2026-12).
    pub fn neutron_kerma(&self, material: MaterialKind, energy_mev: f64) -> Option<f64> {
        if self.neutrons_omitted {
            return Some(0.0);
        }
        let curve = self.of(&self.neutron_kerma, material)?;
        let (first, last) = (curve.first_x()?, curve.last_x()?);
        if energy_mev < first || energy_mev > last {
            return Some(0.0);
        }
        curve.at(energy_mev).map(|k| k.max(0.0))
    }

    pub fn stopping_power(
        &self,
        particle: ParticleKind,
        material: MaterialKind,
        energy_mev: f64,
    ) -> Option<f64> {
        // Helium (z = 2: alpha, ³He, and helium met in GCR transport) reads the
        // material's own ASTAR alpha curve (`helium_stopping_power`); ions with
        // z > 2 are scaled off the proton curve, z²·S_p(E/A).
        //
        // Until 2026-11-28 helium was scaled off the proton curve too. Against
        // ASTAR (Si) that was within 2% above ~0.3 MeV/n but 1.4× high at
        // 0.1 MeV/n and 2–2.7× high below 0.01 MeV/n, where the alpha is no
        // longer fully stripped — and it was the proton table standing in for a
        // table the library already carried.
        if particle.is_charged() && particle != ParticleKind::Electron {
            let ion = particle.to_ion();
            if ion.z == 2 {
                return self.helium_stopping_power(ion, material, energy_mev);
            }
            if ion.z > 2 {
                return self.ion_stopping_from_proton(ion, material, energy_mev);
            }
        }
        let exact = self
            .of_particle(&self.stopping_curves, particle, material)
            .and_then(|curve| curve.at(energy_mev));
        if exact.is_some() {
            return exact;
        }
        if particle.is_charged() && particle != ParticleKind::Electron {
            let ion = particle.to_ion();
            if ion.z > 0 {
                return self.ion_stopping_from_proton(ion, material, energy_mev);
            }
        }
        // A material without its own curve has no stopping power here: never a
        // curve borrowed from another material. `require_material` refuses a run
        // that would need it, before the first history.
        None
    }

    /// Mass stopping power [MeV·cm²/g] for an ion, scaled off the proton curve.
    ///
    /// Bethe: `-dE/dx ∝ z²/β² · L(β)`, so at equal velocity the MASS stopping
    /// power of a bare ion is `z²` times the proton's — there is no `1/A`. An ion
    /// of total energy `E` has the same β as a proton of `E/A`, giving
    ///
    ///   S_ion(E) = z² · S_p(E/A)
    ///
    /// and hence range `R_ion(E) = (A/z²) · R_p(E/A)`, the textbook scaling.
    ///
    /// This used to divide by A as well. The consequences were large and all in
    /// the same direction: Fe-56 stopping and LET came out 56× low (4.7 keV/µm at
    /// 1 GeV/n against a published ~1.1 MeV·cm²/mg ≈ 260 keV/µm) and Fe range 56×
    /// long (~1670 g/cm² of Al against the standard ~30). Ion dose, which folds
    /// the same stopping through the detector response, was low by A as well.
    ///
    /// Used for z > 2 (helium reads its own ASTAR curve, and z = 1 ions without
    /// a curve of their own). Approximation that remains: bare-ion charge.
    /// Below ~1 MeV/n an ion is only partially stripped and the effective charge
    /// falls, so the true stopping is below z²·S_p there (this is what read
    /// alphas in Si 1.4× high at 0.1 MeV/n against ASTAR before helium got its
    /// own curve; within 2% above 0.3 MeV/n). That matters for the last microns
    /// of a track, not for GCR transport, which cuts ions at 10 MeV/n.
    fn ion_stopping_from_proton(
        &self,
        ion: Ion,
        material: MaterialKind,
        energy_mev: f64,
    ) -> Option<f64> {
        let energy_per_nucleon = energy_mev / ion.a as f64;
        let proton_dedx = self.proton_stopping_power(material, energy_per_nucleon)?;
        Some(proton_dedx * (ion.z as f64).powi(2))
    }

    /// Mass stopping power [MeV·cm²/g] of a helium ion (z = 2) from the
    /// material's own ASTAR alpha curve (`data/reference/stopping`, tabulated
    /// against the alpha's total kinetic energy, 4 keV – 400 GeV).
    ///
    /// Another helium isotope reads the same curve at the same velocity: equal
    /// β means equal `E/m`, so `S(E) = S_α(E·m_α/m)` — for ³He,
    /// `S_He3(E) = S_α(1.327·E)`. That is the same projectile charge on the
    /// same material's table, not a scaling of the material: the stopping
    /// number depends on the projectile only through z and β, and ASTAR's
    /// low-energy effective-charge and nuclear-stopping terms are an alpha's,
    /// which ³He shares to within its small mass difference in the nuclear
    /// term (negligible above a few keV/n).
    ///
    /// `None` when the library carries no alpha curve for the material —
    /// never a proton curve scaled in its place (`require_material` refuses
    /// the run first).
    fn helium_stopping_power(
        &self,
        ion: Ion,
        material: MaterialKind,
        energy_mev: f64,
    ) -> Option<f64> {
        let curve = self.of_particle(&self.stopping_curves, ParticleKind::Alpha, material)?;
        let alpha_energy = energy_mev * ALPHA_MASS_MEV / helium_mass_mev(ion.a);
        curve.at(alpha_energy)
    }

    fn proton_stopping_power(&self, material: MaterialKind, energy_mev: f64) -> Option<f64> {
        self.of_particle(&self.stopping_curves, ParticleKind::Proton, material)?
            .at(energy_mev)
    }

    /// Refuse a material the library has no data of its own for.
    ///
    /// Every table here is the material's own — stopping from the database in
    /// `data/reference/stopping`, photon and hadronic data from its evaluated
    /// files. Nothing is borrowed from aluminium any more (it used to be, scaled
    /// by Z/A, which read copper's proton stopping 19–38% high), so a material
    /// missing from the library must stop the run rather than transport as
    /// nothing at all. `hadronic` is skipped for a detector-response-only use.
    pub fn require_material(&self, material: MaterialKind, hadronic: bool) -> anyhow::Result<()> {
        self.scope.assert_holds(material);
        let mut missing = Vec::new();
        for (p, label) in [
            (ParticleKind::Proton, "proton stopping"),
            (ParticleKind::Electron, "electron stopping"),
            // Helium (α, ³He, GCR He) reads only this curve.
            (ParticleKind::Alpha, "alpha stopping"),
        ] {
            if !self.stopping_curves.contains_key(&(p, material.library())) {
                missing.push(label);
            }
        }
        if !self.electron_radiative.contains_key(&material.library()) {
            // The 1D electron step splits its loss into collision and
            // bremsstrahlung by this curve; a library built before 2026-12-02
            // lacks it and is rebuilt, not run with a guessed split.
            missing.push("electron radiative stopping");
        }
        if self.photons.partials_cm2_g(material, 1.0).is_none() {
            missing.push("photon cross sections");
        }
        if hadronic
            && !(self.hadronic.has_target(ParticleKind::Proton, material)
                || self.hadronic.has_target(ParticleKind::Neutron, material))
        {
            missing.push("evaluated hadronic data");
        }
        if !self.neutrons_omitted && !self.neutron_kerma.contains_key(&material.library()) {
            // Every neutron dose response reads it (1D detector, 3D adjoint,
            // raytrace), detector-only use included; a library built before
            // 2026-12 lacks it. Like the photon tables it exists for every
            // material the pointwise library was built for.
            missing.push("neutron kerma");
        }
        if missing.is_empty() {
            return Ok(());
        }
        anyhow::bail!(
            "the physics library has no {} for material {:?} (id {}). Build it into the \
             library (`srtc data process-run --materials ...`, or let a source checkout \
             build it on demand); SRTC no longer substitutes scaled aluminium",
            missing.join(", "),
            material,
            material.id()
        )
    }

    /// Build every (particle, material) range table the stopping curves allow.
    /// Called once by each constructor; the tables are then read-only.
    fn with_range_tables(mut self) -> Self {
        let mut keys: Vec<(ParticleKind, MaterialKind, f64)> = self
            .stopping_curves
            .iter()
            // z > 2 ions are scaled off the proton curve by `stopping_power`,
            // so a table built from their own curve would disagree with it.
            .filter(|((p, _), _)| {
                !(p.is_charged() && *p != ParticleKind::Electron && p.to_ion().z > 2)
            })
            .map(|(&(p, m), c)| (p, m, c.last_x().unwrap_or(0.0)))
            .collect();
        // ³He reads the alpha curve at the same velocity, so its table spans
        // the alpha curve's top scaled down by the mass ratio.
        let he3: Vec<_> = keys
            .iter()
            .filter(|(p, _, _)| *p == ParticleKind::Alpha)
            .map(|&(_, m, e)| (ParticleKind::He3, m, e * HELION_MASS_MEV / ALPHA_MASS_MEV))
            .collect();
        keys.extend(he3);
        let mut tables = FxMap::default();
        for (particle, material, e_max) in keys {
            if let Some(t) =
                RangeTable::build(e_max, |e| self.stopping_power(particle, material, e))
            {
                tables.insert((particle, material), t);
            }
        }
        self.range_tables = tables;
        self
    }

    /// The cached range table for `particle` in `material`, if one was built.
    pub fn range_table(
        &self,
        particle: ParticleKind,
        material: MaterialKind,
    ) -> Option<&RangeTable> {
        self.of_particle(&self.range_tables, particle, material)
    }

    /// Kinetic energy [MeV] left after crossing `thickness_g_cm2` of `material`
    /// in the continuous-slowing-down approximation, `R⁻¹(R(E) − t)`, from the
    /// material's cached range table. `Some(0.0)` when the particle ranges out;
    /// `None` when no table covers `energy_mev`.
    pub fn energy_after_g_cm2(
        &self,
        particle: ParticleKind,
        material: MaterialKind,
        energy_mev: f64,
        thickness_g_cm2: f64,
    ) -> Option<f64> {
        let table = self.range_table(particle, material)?;
        let r = table.range_at(energy_mev)?;
        let left = r - thickness_g_cm2.max(0.0);
        if left <= 0.0 {
            return Some(0.0);
        }
        table.energy_at_range(left)
    }

    /// CSDA range [g/cm²] of `particle` at `energy_mev` in `material`,
    /// `∫ dE/S` from 1 keV.
    ///
    /// Read from the material's cached [`RangeTable`] when one covers the
    /// energy (every proton, electron, alpha and ³He table); otherwise integrated
    /// directly with 64 log-spaced trapezoids (ions with z > 2, and energies above the
    /// top of a curve, where the interpolator holds the top stopping value
    /// constant). `None` when the material has no stopping power.
    pub fn csda_range_g_cm2(
        &self,
        particle: ParticleKind,
        material: MaterialKind,
        energy_mev: f64,
    ) -> Option<f64> {
        if energy_mev <= 0.0 {
            return Some(0.0);
        }
        if energy_mev > RANGE_TABLE_EMIN_MEV {
            if let Some(r) = self
                .range_table(particle, material)
                .and_then(|t| t.range_at(energy_mev))
            {
                return Some(r);
            }
        }
        let min_energy = energy_mev.min(1.0e-3);
        let steps = 64;
        let log_min = min_energy.ln();
        let log_max = energy_mev.ln();
        if log_max <= log_min {
            let dedx = self.stopping_power(particle, material, energy_mev)?;
            return Some(energy_mev / dedx.max(1.0e-12));
        }
        let mut range = 0.0;
        let mut prev_e = min_energy;
        let mut prev_inv = 1.0
            / self
                .stopping_power(particle, material, prev_e)?
                .max(1.0e-12);
        for i in 1..=steps {
            let t = i as f64 / steps as f64;
            let e = (log_min + t * (log_max - log_min)).exp();
            let inv = 1.0 / self.stopping_power(particle, material, e)?.max(1.0e-12);
            range += 0.5 * (prev_inv + inv) * (e - prev_e);
            prev_e = e;
            prev_inv = inv;
        }
        Some(range)
    }

    pub fn reaction_channels(
        &self,
        projectile: ParticleKind,
        target: MaterialKind,
        energy_mev: f64,
    ) -> Vec<(String, f64)> {
        self.hadronic
            .reaction_channels(projectile, target, energy_mev)
    }

    pub fn reaction_sigma_total_barn(
        &self,
        projectile: ParticleKind,
        target: MaterialKind,
        energy_mev: f64,
    ) -> f64 {
        self.hadronic
            .reaction_sigma_total_barn(projectile, target, energy_mev)
    }

    pub fn sample_reaction_products<R: rand::Rng>(
        &self,
        projectile: ParticleKind,
        target: MaterialKind,
        energy_mev: f64,
        rng: &mut R,
    ) -> Option<&[ProductRow]> {
        self.hadronic
            .sample_reaction_products(projectile, target, energy_mev, rng)
    }

    pub fn channel_products(&self, channel: &str) -> &[ProductRow] {
        self.hadronic.channel_products(channel)
    }

    /// The projectile kind and energy whose reaction table answers for
    /// `projectile` at `energy_mev` on `target` (same-Z isotope mapping for
    /// heavy ions; see `HadronicTables::resolve`).
    pub fn resolve_reaction_projectile(
        &self,
        projectile: ParticleKind,
        target: MaterialKind,
        energy_mev: f64,
    ) -> (ParticleKind, f64) {
        self.hadronic.resolve(projectile, target, energy_mev)
    }

    /// Sample a reaction channel, returning its products and any absolute
    /// energy-dependent secondary yields (MF6, e.g. proton→neutron). Takes an
    /// already-resolved projectile (see [`Self::resolve_reaction_projectile`]).
    #[allow(clippy::type_complexity)]
    pub fn sample_reaction<R: rand::Rng>(
        &self,
        projectile: ParticleKind,
        target: MaterialKind,
        energy_mev: f64,
        rng: &mut R,
    ) -> Option<(
        &[ProductRow],
        &[(ParticleKind, crate::physics::hadronic::tables::YieldCurve)],
        &[(
            ParticleKind,
            crate::physics::hadronic::tables::EmissionSpectra,
        )],
    )> {
        self.hadronic
            .sample_reaction(projectile, target, energy_mev, rng)
    }

    pub fn photon_total_cm2_g(&self, material: MaterialKind, energy_mev: f64) -> Option<f64> {
        if let Some(total) = self.photons.total_cm2_g(material, energy_mev) {
            return Some(total);
        }
        let (photoelectric, compton, pair) = self.photon_partials_cm2_g(material, energy_mev)?;
        Some(photoelectric + compton + pair)
    }

    pub fn photon_partials_cm2_g(
        &self,
        material: MaterialKind,
        energy_mev: f64,
    ) -> Option<(f64, f64, f64)> {
        // The material's own evaluated partials, or nothing (see `require_material`).
        self.photons.partials_cm2_g(material, energy_mev)
    }

    pub fn sample_photon_process<R: rand::Rng>(
        &self,
        material: MaterialKind,
        energy_mev: f64,
        rng: &mut R,
    ) -> Option<super::lepton::photon::PhotonProcess> {
        let (photoelectric, compton, pair) = self.photon_partials_cm2_g(material, energy_mev)?;
        let pair = if energy_mev >= pair_production::THRESHOLD_MEV {
            pair
        } else {
            0.0
        };
        let total = photoelectric + compton + pair;
        if total <= 0.0 {
            return None;
        }
        let pick = rng.gen::<f64>() * total;
        if pick < photoelectric {
            Some(PhotonProcess::Photoelectric)
        } else if pick < photoelectric + compton {
            Some(PhotonProcess::Compton)
        } else {
            Some(PhotonProcess::PairProduction)
        }
    }

    pub fn photon_expected_edep_mev(&self, material: MaterialKind, energy_mev: f64) -> f64 {
        let Some((photoelectric_xs, compton_xs, pair_xs)) =
            self.photon_partials_cm2_g(material, energy_mev)
        else {
            return 0.0;
        };
        let pair_xs = if energy_mev >= pair_production::THRESHOLD_MEV {
            pair_xs
        } else {
            0.0
        };
        let total = photoelectric_xs + compton_xs + pair_xs;
        if total <= 0.0 {
            return 0.0;
        }
        (photoelectric_xs * photoelectric::expected_edep_mev(energy_mev)
            + compton_xs * compton::expected_edep_mev(energy_mev)
            + pair_xs * pair_production::expected_edep_mev(energy_mev))
            / total
    }

    pub fn hadronic(&self) -> &HadronicTables {
        &self.hadronic
    }

    pub fn photons(&self) -> &PhotonTables {
        &self.photons
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The direct 64-trapezoid integral `csda_range_g_cm2` used before range
    /// tables were cached; the reference the tables are checked against.
    fn direct_range(tables: &PhysicsTables, p: ParticleKind, m: MaterialKind, e: f64) -> f64 {
        let (lo, hi) = (e.min(1.0e-3).ln(), e.ln());
        let steps = 4096;
        let mut acc = 0.0;
        let mut prev_e = lo.exp();
        let mut prev = 1.0 / tables.stopping_power(p, m, prev_e).unwrap();
        for i in 1..=steps {
            let x = (lo + (hi - lo) * i as f64 / steps as f64).exp();
            let inv = 1.0 / tables.stopping_power(p, m, x).unwrap();
            acc += 0.5 * (prev + inv) * (x - prev_e);
            prev_e = x;
            prev = inv;
        }
        acc
    }

    fn materials() -> Vec<MaterialKind> {
        vec![
            MaterialKind::Al,
            MaterialKind::Si,
            MaterialKind::from_id(271).expect("iron id"),
            MaterialKind::from_id(269).expect("tungsten id"),
        ]
    }

    #[test]
    fn cached_range_tables_match_a_fine_direct_integral() {
        // Every proton and electron curve gets a table at load, and each table
        // reproduces a 4096-step integral of its own stopping power to 0.2%.
        let Ok(tables) = PhysicsTables::load("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        for m in materials() {
            for p in [ParticleKind::Proton, ParticleKind::Electron] {
                let table = tables
                    .range_table(p, m)
                    .unwrap_or_else(|| panic!("no range table for {p} in {m:?}"));
                for e in [0.01, 0.1, 1.0, 10.0, 100.0, 1000.0] {
                    if e > table.e_max() {
                        continue;
                    }
                    let cached = tables.csda_range_g_cm2(p, m, e).unwrap();
                    let direct = direct_range(&tables, p, m, e);
                    assert!(
                        (cached / direct - 1.0).abs() < 2e-3,
                        "{p} {e} MeV in {m:?}: cached {cached:e} vs direct {direct:e}"
                    );
                }
            }
        }
    }

    #[test]
    fn range_table_inverse_round_trips() {
        let Ok(tables) = PhysicsTables::load("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        for m in materials() {
            let t = tables.range_table(ParticleKind::Proton, m).unwrap();
            for e in [0.05, 2.0, 30.0, 400.0] {
                let back = t.energy_at_range(t.range_at(e).unwrap()).unwrap();
                assert!((back / e - 1.0).abs() < 1e-9, "{m:?} {e} MeV -> {back}");
            }
        }
    }

    #[test]
    fn energy_after_is_additive_across_a_split_slab() {
        // Crossing t then t' must equal crossing t + t' in one go: the
        // consistency the cached table gives and a per-call integral on an
        // energy-dependent grid did not guarantee.
        let Ok(tables) = PhysicsTables::load("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        for m in materials() {
            let p = ParticleKind::Proton;
            let whole = tables.energy_after_g_cm2(p, m, 150.0, 5.0).unwrap();
            let half = tables.energy_after_g_cm2(p, m, 150.0, 2.0).unwrap();
            let split = tables.energy_after_g_cm2(p, m, half, 3.0).unwrap();
            assert!(
                (whole / split - 1.0).abs() < 1e-9,
                "{m:?}: {whole} vs {split}"
            );
            assert_eq!(tables.energy_after_g_cm2(p, m, 10.0, 50.0), Some(0.0));
        }
    }

    #[test]
    fn each_material_has_its_own_range_table() {
        // A g/cm² of tungsten stops protons less than a g/cm² of aluminium
        // (fewer electrons per gram): the tables must differ in that direction,
        // so no material is reading another's.
        let Ok(tables) = PhysicsTables::load("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        let w = MaterialKind::from_id(269).unwrap();
        let r_al = tables
            .csda_range_g_cm2(ParticleKind::Proton, MaterialKind::Al, 100.0)
            .unwrap();
        let r_w = tables
            .csda_range_g_cm2(ParticleKind::Proton, w, 100.0)
            .unwrap();
        assert!(r_w > 1.2 * r_al, "W {r_w} vs Al {r_al} g/cm²");
    }

    /// 100 MeV protons on aluminium: the non-elastic channels add up to
    /// 0.446 b in the evaluated library and 0.55 b in the seed library (which
    /// names its channels differently).
    #[test]
    fn proton_reaction_channels_of_aluminium_add_up() {
        let Ok(tables) = PhysicsTables::load("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        let channels = tables.reaction_channels(ParticleKind::Proton, MaterialKind::Al, 100.0);
        let sum = |pick: &dyn Fn(&str) -> bool| -> f64 {
            channels
                .iter()
                .filter(|(name, _)| pick(name))
                .map(|(_, sigma)| sigma)
                .sum()
        };
        let nonelastic = sum(&|name| !name.contains("_elastic"));
        assert!(
            (0.43..0.57).contains(&nonelastic),
            "non-elastic {nonelastic} b from {channels:?}"
        );
        let total = tables.reaction_sigma_total_barn(ParticleKind::Proton, MaterialKind::Al, 100.0);
        assert!(
            (sum(&|_| true) / total - 1.0).abs() < 1e-9,
            "total {total} b"
        );
    }

    fn evaluated_proton_channels(
        target: MaterialKind,
        energy_mev: f64,
    ) -> Option<(PhysicsTables, f64, f64)> {
        let Ok(tables) = PhysicsTables::load("data/processed/jendl-5") else {
            crate::testsupport::note_skip("library data/processed/jendl-5 unavailable");
            return None;
        };
        let (mut elastic, mut rest) = (0.0, 0.0);
        for (name, sigma) in tables.reaction_channels(ParticleKind::Proton, target, energy_mev) {
            if name.contains("_elastic") {
                elastic += sigma;
            } else {
                rest += sigma;
            }
        }
        Some((tables, elastic, rest))
    }

    /// Per atom of CH₂ at 100 MeV: p–p scatters with 0.033 b, p–C with about
    /// 0.2 b, so a third of 0.27 b.
    #[test]
    #[ignore = "known fault: 0.668 b, right value about 0.1 b: JENDL-5's p + H-1 file gives MF3 MT2 as 1.0 b, the format's placeholder for charged-particle elastic (the values are in MF6 LAW 5), and the library takes it as data; water the same; srtc-data proton MT2 collapse into hadronic.h5"]
    fn polyethylene_proton_elastic_is_a_nuclear_cross_section() {
        let Some((_, elastic, _)) = evaluated_proton_channels(MaterialKind::Polyethylene, 100.0)
        else {
            return;
        };
        assert!((0.03..0.2).contains(&elastic), "{elastic} b per atom");
    }

    /// Nuclear-plus-interference elastic is negative at some energies (tungsten
    /// −0.52 b at 50 MeV, iron −0.36 b at 20 MeV) and must not cancel reactions.
    #[test]
    fn elastic_interference_does_not_cancel_reactions() {
        for (target, energy) in [(MaterialKind::Tungsten, 50.0), (MaterialKind::Iron, 20.0)] {
            let Some((tables, _, rest)) = evaluated_proton_channels(target, energy) else {
                return;
            };
            let total = tables.reaction_sigma_total_barn(ParticleKind::Proton, target, energy);
            assert!(total >= rest, "{target:?}: {total} b of {rest} b");
        }
    }

    /// Proton stopping at 100 MeV [MeV cm²/g], Geant4's PSTAR
    /// (`data/reference/stopping`).
    #[test]
    fn proton_stopping_is_each_materials_own() {
        let Ok(tables) = PhysicsTables::load("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        for (material, want) in [
            (MaterialKind::Al, 5.676),
            (MaterialKind::Iron, 5.009),
            (MaterialKind::Tungsten, 3.684),
            (MaterialKind::Water, 7.25),
        ] {
            let dedx = tables
                .stopping_power(ParticleKind::Proton, material, 100.0)
                .expect("proton stopping at 100 MeV");
            assert!(
                (dedx / want - 1.0).abs() < 0.01,
                "{material:?}: {dedx} vs {want}"
            );
        }
    }

    #[test]
    fn electron_transport_xs_decreases_with_energy_when_available() {
        // Only runs against an evaluated JENDL run library that carries the
        // electron transport-scatter table (data/processed/jendl-5).
        let Ok(tables) = PhysicsTables::load("data/processed/jendl-5") else {
            crate::testsupport::note_skip("library data/processed/jendl-5 unavailable");
            return;
        };
        let Some(low) = tables.electron_transport_cm2_g(MaterialKind::Al, 0.5) else {
            crate::testsupport::note_skip("no electron transport-scatter table in jendl-5");
            return;
        };
        let high = tables
            .electron_transport_cm2_g(MaterialKind::Al, 10.0)
            .expect("transport xs at 10 MeV");
        assert!(low > 0.0 && high > 0.0);
        assert!(
            low > high,
            "electron transport xs should fall with energy: 0.5 MeV={low:.3e}, 10 MeV={high:.3e}"
        );
    }

    #[test]
    fn loads_photon_interactions_from_sample_data() {
        let Ok(tables) = PhysicsTables::load("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        let total = tables
            .photon_total_cm2_g(MaterialKind::Al, 1.0)
            .expect("photon attenuation at 1 MeV");
        let (photoelectric, compton, pair) = tables
            .photon_partials_cm2_g(MaterialKind::Al, 1.0)
            .expect("photon partials at 1 MeV");
        assert!((total - (photoelectric + compton + pair)).abs() < 1e-12);
        assert_eq!(pair, 0.0);
        // NIST: 0.0615 cm²/g. The seed library holds 0.0605, the evaluated one
        // 0.0613.
        assert!((total / 0.0615 - 1.0).abs() < 0.02, "Al at 1 MeV: {total}");
    }

    #[test]
    fn materials_use_their_own_data_and_are_refused_without_it() {
        use std::str::FromStr;

        let Ok(tables) = PhysicsTables::load("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        // Every compendium material carries its own database stopping power...
        let lead = MaterialKind::from_str("Lead").unwrap();
        let s_pb = tables
            .stopping_power(ParticleKind::Proton, lead, 100.0)
            .expect("lead stopping from the database");
        // ...which is lead's, not aluminium's scaled by Z/A (Geant4's PSTAR,
        // 100 MeV: 3.54 MeV cm²/g; Z/A-scaled Al gives 4.6).
        assert!((3.4..3.9).contains(&s_pb), "lead proton stopping {s_pb}");
        // Where a library has lead's photon data they are lead's too: NIST
        // 0.0710 cm²/g at 1 MeV, 0.0680 of it without coherent scattering;
        // aluminium has 0.061.
        if let Some(mu) = tables.photon_total_cm2_g(lead, 1.0) {
            assert!((mu / 0.0680 - 1.0).abs() < 0.02, "lead at 1 MeV: {mu}");
        }
        // A material without photon data of its own has none, and the run is
        // refused instead of borrowing aluminium's.
        let bare = (0..crate::physics::materials::material_count() as u16)
            .filter_map(|id| MaterialKind::from_id(id).ok())
            .find(|m| tables.photon_total_cm2_g(*m, 1.0).is_none());
        let Some(bare) = bare else {
            crate::testsupport::note_skip("every compendium material has photon data here");
            return;
        };
        let err = tables.require_material(bare, true).unwrap_err().to_string();
        assert!(err.contains("photon"), "{bare:?}: {err}");
    }

    #[test]
    fn proton_mass_stopping_increases_with_decreasing_effective_z() {
        let Ok(tables) = PhysicsTables::load("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        let energy_mev = 100.0;
        let w = tables
            .stopping_power(ParticleKind::Proton, MaterialKind::Tungsten, energy_mev)
            .unwrap();
        let fe = tables
            .stopping_power(ParticleKind::Proton, MaterialKind::Iron, energy_mev)
            .unwrap();
        let al = tables
            .stopping_power(ParticleKind::Proton, MaterialKind::Al, energy_mev)
            .unwrap();
        let water = tables
            .stopping_power(ParticleKind::Proton, MaterialKind::Water, energy_mev)
            .unwrap();
        let pe = tables
            .stopping_power(ParticleKind::Proton, MaterialKind::Polyethylene, energy_mev)
            .unwrap();

        assert!(w < fe, "tungsten should stop less per g/cm2 than iron");
        assert!(fe < al, "iron should stop less per g/cm2 than aluminium");
        assert!(
            al < water,
            "water should stop more per g/cm2 than aluminium"
        );
        assert!(
            al < pe,
            "polyethylene should stop more per g/cm2 than aluminium"
        );
    }

    #[test]
    fn water_stops_protons_slightly_more_per_g_cm2_than_aluminium() {
        let Ok(tables) = PhysicsTables::load("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        let areal_g_cm2 = 0.5;
        let mut al_energy = 100.0;
        let mut water_energy = 100.0;
        for _ in 0..8 {
            let al_dedx = tables
                .stopping_power(ParticleKind::Proton, MaterialKind::Al, al_energy)
                .unwrap();
            let water_dedx = tables
                .stopping_power(ParticleKind::Proton, MaterialKind::Water, water_energy)
                .unwrap();
            al_energy -= (al_dedx * areal_g_cm2).min(al_energy);
            water_energy -= (water_dedx * areal_g_cm2).min(water_energy);
        }
        assert!(
            water_energy < al_energy,
            "water should leave protons with less energy after equal areal steps"
        );
    }

    #[test]
    fn heavy_ion_stopping_scales_from_proton_bethe_bloch() {
        let Ok(tables) = PhysicsTables::load("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        let material = MaterialKind::Al;
        let energy_mev = 120.0;
        let carbon = ParticleKind::HeavyIon { z: 6, a: 12 };
        let carbon_dedx = tables
            .stopping_power(carbon, material, energy_mev)
            .expect("carbon stopping");
        let proton_dedx = tables
            .stopping_power(ParticleKind::Proton, material, energy_mev / 12.0)
            .expect("proton stopping at E/A");
        // Mass stopping power at equal velocity scales as z², with NO 1/A: this
        // test previously asserted z²/A, which is what the implementation did.
        let expected = proton_dedx * 6.0_f64.powi(2);
        assert!(
            (carbon_dedx - expected).abs() / expected < 1e-9,
            "carbon dedx {carbon_dedx} expected {expected}"
        );
    }

    /// NIST ASTAR total stopping [MeV cm²/g] and CSDA range [g/cm²] at 1 / 10 /
    /// 100 MeV, fetched from physics.nist.gov (`apdata.pl`, matno 013 / 014)
    /// on 2026-11-28 — the published database, not the Geant4 tables the
    /// library is built from.
    const ASTAR: [(MaterialKind, [(f64, f64, f64); 3]); 2] = [
        (
            MaterialKind::Al,
            [
                (1.0, 1226.0, 9.343e-4),
                (10.0, 376.2, 1.666e-2),
                (100.0, 65.73, 0.8575),
            ],
        ),
        (
            MaterialKind::Si,
            [
                (1.0, 1296.0, 8.944e-4),
                (10.0, 384.7, 1.625e-2),
                (100.0, 67.47, 0.8361),
            ],
        ),
    ];

    /// Alphas read the material's own ASTAR curve, not z²·S_p(E/4).
    ///
    /// Measured 2026-11-28: Al +0.05 / +0.26 / −0.53 %, Si +0.07 / +0.56 / −0.69 %
    /// of NIST at 1 / 10 / 100 MeV (Geant4's ASTAR reproduction plus log-linear
    /// interpolation on a 20-per-decade grid). ±1.5%: the database's own quoted
    /// agreement with NIST, about twice the worst measured point.
    #[test]
    fn alpha_stopping_matches_astar() {
        let Ok(tables) = PhysicsTables::load_stopping_only("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        for (material, rows) in ASTAR {
            for (e, s_nist, _) in rows {
                let s = tables
                    .stopping_power(ParticleKind::Alpha, material, e)
                    .expect("alpha stopping");
                assert!(
                    (s / s_nist - 1.0).abs() < 0.015,
                    "{material:?} alpha {e} MeV: {s:.2} vs ASTAR {s_nist} MeV cm²/g"
                );
                // It is the alpha curve itself, interpolated — not the proton one.
                let own = tables.stopping_curves[&(ParticleKind::Alpha, material)]
                    .at(e)
                    .unwrap();
                assert_eq!(s, own);
            }
        }
    }

    /// CSDA range of alphas from the ASTAR curve against NIST's own CSDA range.
    /// Measured 2026-11-28: Al −1.4 / −0.2 / +0.8 %, Si −1.5 / −0.2 / +0.7 % at
    /// 1 / 10 / 100 MeV. The 1 MeV shortfall is mostly the range below 1 keV,
    /// which the table neglects (NIST: 1.0e-5 g/cm², 1.1% of 9e-4). ±2.5%.
    #[test]
    fn alpha_range_matches_astar() {
        let Ok(tables) = PhysicsTables::load_stopping_only("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        for (material, rows) in ASTAR {
            assert!(tables.range_table(ParticleKind::Alpha, material).is_some());
            for (e, _, r_nist) in rows {
                let r = tables
                    .csda_range_g_cm2(ParticleKind::Alpha, material, e)
                    .expect("alpha range");
                assert!(
                    (r / r_nist - 1.0).abs() < 0.025,
                    "{material:?} alpha {e} MeV: range {r:.4e} vs ASTAR {r_nist:.4e} g/cm²"
                );
            }
        }
    }

    /// ³He reads the alpha curve at the same velocity: `S_He3(E) = S_α(E·m_α/m_He3)`,
    /// so `R_He3(E) = (m_He3/m_α)·R_α(E·m_α/m_He3)`.
    #[test]
    fn helion_is_the_alpha_curve_at_equal_velocity() {
        let Ok(tables) = PhysicsTables::load_stopping_only("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        let k = ALPHA_MASS_MEV / HELION_MASS_MEV;
        assert!((k - 1.3272).abs() < 1e-4, "mass ratio {k}");
        for material in [MaterialKind::Al, MaterialKind::Si] {
            assert!(tables.range_table(ParticleKind::He3, material).is_some());
            for e in [0.5, 3.0, 30.0, 300.0, 3000.0] {
                let he3 = tables
                    .stopping_power(ParticleKind::He3, material, e)
                    .unwrap();
                let alpha = tables
                    .stopping_power(ParticleKind::Alpha, material, e * k)
                    .unwrap();
                assert_eq!(he3, alpha, "{material:?} {e} MeV");
                // The same ion spelled as `ion:2:3` takes the same path.
                let generic = tables
                    .stopping_power(ParticleKind::HeavyIon { z: 2, a: 3 }, material, e)
                    .unwrap();
                assert_eq!(he3, generic);

                // Both tables start at R(1 keV) = 0, and a 1 keV ³He is a
                // 1.327 keV alpha, so the alpha's range is taken from there.
                // The tables are integrated independently on their own grids;
                // measured 1.8e-4 – 4.8e-4 apart (Al, Si, 0.5 MeV – 3 GeV,
                // 2026-11-28), so 1e-3.
                let r_he3 = tables
                    .csda_range_g_cm2(ParticleKind::He3, material, e)
                    .unwrap();
                let r_alpha = tables
                    .csda_range_g_cm2(ParticleKind::Alpha, material, e * k)
                    .unwrap()
                    - tables
                        .csda_range_g_cm2(ParticleKind::Alpha, material, RANGE_TABLE_EMIN_MEV * k)
                        .unwrap();
                assert!(
                    (r_he3 / (r_alpha / k) - 1.0).abs() < 1e-3,
                    "{material:?} {e} MeV: R_He3 {r_he3:.5e} vs R_α/k {:.5e}",
                    r_alpha / k
                );
            }
        }
    }

    /// Range must follow the textbook `R_ion(E) = (A/z²)·R_p(E/A)`, and for iron
    /// land on the value the heavy-ion literature quotes: about 30 g/cm² of
    /// aluminium at 1 GeV/n (~11 cm). The old z²/A stopping put this at ~1670
    /// g/cm², i.e. Fe sailing through any realistic spacecraft wall.
    #[test]
    fn iron_range_matches_the_literature() {
        let Ok(tables) = PhysicsTables::load("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        let fe = ParticleKind::HeavyIon { z: 26, a: 56 };
        let range = tables
            .csda_range_g_cm2(fe, MaterialKind::Al, 1000.0 * 56.0)
            .expect("Fe range");
        assert!(
            (20.0..45.0).contains(&range),
            "Fe-56 at 1 GeV/n should range ~30 g/cm² in Al, got {range:.1}"
        );
        let proton_range = tables
            .csda_range_g_cm2(ParticleKind::Proton, MaterialKind::Al, 1000.0)
            .expect("proton range");
        let expected = (56.0 / 26.0_f64.powi(2)) * proton_range;
        assert!(
            (range / expected - 1.0).abs() < 0.05,
            "Fe range {range:.2} vs (A/z²)·R_p = {expected:.2} g/cm²"
        );
    }

    /// A run's own tables are the library's, and nothing it did not ask for
    /// reads as "no data".
    #[test]
    fn loading_some_materials_gives_the_same_tables() {
        let dir = Path::new("data/processed/jendl-5");
        if !dir.join("hadronic.h5").is_file() {
            crate::testsupport::note_skip("data/processed/jendl-5 unavailable");
            return;
        }
        let full = PhysicsTables::load(dir).expect("full load");
        let material = |name| MaterialKind::from_str(name).unwrap();
        let (w, polyethylene) = (material("tungsten"), material("polyethylene"));
        let some = [w, polyethylene, w];
        let part = PhysicsTables::load_for(dir, &some).expect("partial load");
        let for_3d = PhysicsTables::load_for_3d(dir, &some).expect("3D load");
        part.hadronic().assert_part_of(full.hadronic());
        // Silicon is always there: LET is in silicon.
        for m in [w, polyethylene, MaterialKind::Si] {
            for t in [&part, &for_3d] {
                assert!(t.holds(m));
                for k in 0..120 {
                    let e = 1.0e-4 * 10f64.powf(k as f64 / 12.0);
                    for p in [
                        ParticleKind::Proton,
                        ParticleKind::Electron,
                        ParticleKind::Alpha,
                        ParticleKind::He3,
                        ParticleKind::HeavyIon { z: 26, a: 56 },
                    ] {
                        assert_eq!(t.stopping_power(p, m, e), full.stopping_power(p, m, e));
                        assert_eq!(t.csda_range_g_cm2(p, m, e), full.csda_range_g_cm2(p, m, e));
                    }
                    assert_eq!(t.photon_total_cm2_g(m, e), full.photon_total_cm2_g(m, e));
                    assert_eq!(
                        t.photons().partials_cm2_g(m, e),
                        full.photons().partials_cm2_g(m, e)
                    );
                    assert_eq!(t.neutron_kerma(m, e), full.neutron_kerma(m, e));
                }
            }
        }

        let panics =
            |f: &dyn Fn()| std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)).is_err();
        let p = ParticleKind::Proton;
        let cu = material("copper");
        assert!(!part.holds(cu));
        assert!(panics(&|| _ = part.stopping_power(p, cu, 10.0)));
        assert!(panics(&|| _ = part.csda_range_g_cm2(p, cu, 10.0)));
        assert!(panics(&|| _ = part.photon_total_cm2_g(cu, 1.0)));
        // A charged-only library answers zero neutron kerma for every material.
        assert_eq!(
            panics(&|| _ = part.neutron_kerma(cu, 1.0)),
            !full.neutrons_omitted
        );
        assert!(panics(&|| _ = part.reaction_sigma_total_barn(p, cu, 100.0)));
        assert!(panics(&|| _ = part.require_material(cu, false)));
        assert!(!panics(&|| _ = part.reaction_sigma_total_barn(p, w, 100.0)));
        assert!(panics(&|| _ = for_3d.reaction_sigma_total_barn(p, w, 100.0)));
    }

    /// The stopping-only loader must be a strictly cheaper route to the SAME
    /// numbers, not a different approximation. It exists because the viewer's
    /// heavy-ion LET path was reading and parsing 67 MB of libraries to answer a
    /// dE/dx question that needs 2.7 MB; the saving is worthless if the answer
    /// moves.
    #[test]
    fn stopping_only_load_matches_the_full_load() {
        let Ok(full) = PhysicsTables::load("data/processed") else {
            crate::testsupport::note_skip("physics libraries (data/processed) unavailable");
            return;
        };
        let light =
            PhysicsTables::load_stopping_only("data/processed").expect("stopping-only load");
        let fe = ParticleKind::HeavyIon { z: 26, a: 56 };
        let mut compared = 0;
        for particle in [ParticleKind::Proton, ParticleKind::Alpha, fe] {
            for material in [MaterialKind::Si, MaterialKind::Al] {
                for e_per_nucleon in [10.0, 100.0, 1000.0] {
                    let e = e_per_nucleon * particle.mass_number();
                    match (
                        full.stopping_power(particle, material, e),
                        light.stopping_power(particle, material, e),
                    ) {
                        (Some(a), Some(b)) => {
                            assert!(
                                (a - b).abs() <= 1e-12 * a.abs().max(1.0),
                                "{particle:?} in {material:?} at {e} MeV: {a} vs {b}"
                            );
                            compared += 1;
                        }
                        (None, None) => {}
                        (a, b) => panic!("{particle:?} in {material:?} at {e} MeV: {a:?} vs {b:?}"),
                    }
                }
            }
        }
        assert!(compared > 0, "no stopping powers were actually compared");
    }
}
