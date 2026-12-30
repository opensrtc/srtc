#import "../template.typ": caveat

= Physics <sec-physics>

Two levels of physics fidelity sit inside one binary, and they are not
interchangeable. The 1D solver transports in continuous energy on pointwise tables;
the two 3D solvers transport on a coupled multigroup library built from the same
evaluations by different code. A 1D dose and a 3D dose for the same shield
therefore differ by method as well as by geometry, and a reader comparing them is
comparing two models of the same physics. This section states what each model is,
where it departs from the evaluation it was built from, and which of those
departures are measured.

== Units, coordinates and transport-geometry conventions <sec-phys-conventions>

Energies are in MeV, stopping powers are mass stopping powers in MeV·cm#super[2]/g,
and macroscopic cross sections are stored per unit mass, in cm#super[2]/g; the 3D
solvers multiply by the density assigned to each cell at query time. The 1D solver
works in areal depth along a stack of layers, in g/cm#super[2], with a silicon
detector slab behind it; its source spectra are differential fluences per
cm#super[2]·MeV·day and its doses are in rad/day (`docs/physics-references.md`).
The 3D solvers work in centimetres on CSG or imported CAD geometry. 3D forward
tallies are per source particle --- flux in cm#super[-2] per source, dose in MeV/g
per source, the PHITS convention --- while adjoint and surface-coupled results are
absolute, in the units of the environment they were folded against (`CLAUDE.md`).
A thin-detector dose computed from a width-free response carries a fluence scale
of 0.25 for a one-sided slab current and 1.0 for an isotropic $4 pi$ environment
(`TransportGeometry::fluence_scale`, `docs/adjoint-multigroup.md` §5).

The 1D solver also carries a choice that is easy to miss and large in effect. It
transports straight through areal depth, and `TRANSPORT GEOMETRY=` decides what
happens to electrons at the exit. `straight_ahead` applies nothing. `infinite_slab`
applies a Highland multiple-scattering and residual-range correction with a $pi slash 2$
acceptance; `spherical_4pi` applies the same estimate, blended in with radiation
depth, and gives exiting bremsstrahlung photons a solid-angle factor of 0.35
(`docs/physics-references.md`, "Electron geometry corrections"). Protons are
insensitive to the choice. Electrons are not: on the Geant4 AE9 solid-sphere
reference, `straight_ahead` reads 2.53 of Geant4 at 3 mm aluminium and 3.64 at
5 mm, where `spherical_4pi` reads 0.99 and 1.11
(`docs/ELECTRON_ADJOINT_CAMPAIGN_STATUS.md`, "Two traps"). A straight chord omits
the detour a real electron takes near the end of its range.

#caveat[
  `dose-depth-curve` defaults to `straight_ahead`, but the Geant4 sphere
  references, the 3D adjoint point detector and the validation scripts all use
  `spherical_4pi`. The deterministic ray-trace transports straight along each ray
  and so inherits the `straight_ahead` behaviour for electrons. An electron dose
  compared across the two conventions is wrong by a factor of up to 3.6 before any
  physics is considered.
]

== 1D continuous-energy transport <sec-phys-1d>

The 1D solver is a conventional condensed-history Monte Carlo in one dimension.
Charged particles lose energy continuously at the tabulated mass stopping power,
$Delta E = S(E) Delta x$ with $Delta x$ in g/cm#super[2], on steps limited to a
fraction of the kinetic energy (`step_fraction`, default 0.03). Electrons carry
energy-loss straggling on every step, default on since PR \#175: a Landau-shaped
collision fluctuation built as a restricted Gaussian of width $xi$ plus a
Poisson-sampled $1 slash T^2$ tail on $[xi, E slash 2]$, with the tail's analytic mean
subtracted so the CSDA mean loss is preserved exactly, and a Gaussian radiative
term on top (`sample_electron_collision_fluctuation`, `src/transport/mod.rs`).
Protons have no straggling in this solver. The radiative share of each electron
step is split off by the Rossi rule, $S_"rad" slash S_"col" approx (Z + 1.2) E slash 800$,
and emitted as a weighted photon from a Bethe--Heitler $1 slash k$ number spectrum
(`src/physics/lepton/electron/mechanisms/bremsstrahlung.rs`). It replaced a form
that over-estimated the radiative fraction about 1.3-fold per step and about
twofold in integrated yield against ESTAR.

Nuclear reactions are sampled as discrete events. A distance to collision is drawn
from the total macroscopic cross section and compared with the continuous step; at
a collision a channel is chosen in proportion to its partial cross section and its
products are pushed onto a secondary stack. Where the evaluation provides them,
secondaries carry the ENDF MF6 multiplicity as weight --- so a spallation yield
above one is a true multiplicity --- and an energy sampled from the MF6 LAW=7
angle-integrated spectrum (`src/physics/hadronic/tabulated/products.rs`).

Tracking stops at per-species cuts: an electron energy and range cut, a photon
energy cut, a hadron minimum energy, and for ions with $A >= 2$ a cut per nucleon
(@sec-phys-ions). On the AE9 sphere reference with `spherical_4pi`, this solver
reads 0.88--1.14 of Geant4 over 0.5--8 mm aluminium (`dose_depth_materials`,
`docs/VALIDATION.md`).

== The multigroup construction <sec-phys-multigroup>

The 3D library, `multigroup_coupled.h5`, is synthesised at build time by
`srtc-data/src/multigroup/` from the evaluated files and the NIST stopping tables.
Nothing in it is fitted to a reference code, with the exceptions named below. It
is not a standard group library in the reactor sense, and four of its choices
matter for reading any 3D result: the coupled block layout, the group collapse,
the treatment of slowing-down as a group transfer, and the transport correction.

=== Coupled blocks and group meshes

Each material's operator is one matrix over a concatenated group space:
electron groups, then photon, then proton, then neutron
(`CoupledLayout`, `matrices.rs`). Within a block, group 0 is the highest energy.
The transfer matrix is stored as $T_l [g -> g']$ for Legendre moments
$l = 0 dots l_"max"$, with the row as the source group, so every physical
coupling --- bremsstrahlung (e→γ), Compton recoil, photo-electrons and pair
leptons (γ→e), (p,xn) neutrons (p→n), the (n,xp) return channel (n→p), and
prompt de-excitation photons from both hadron blocks (p→γ, n→γ) --- is an
off-diagonal block of a single operator. A cascade such as a photon that Compton
scatters to an electron that radiates again is then followed without any
species-specific bookkeeping.

The meshes are log-uniform, equal in lethargy. In the shipped library
(`data/processed/jendl-5/multigroup_coupled.h5`, every material) the electron and
photon blocks each have 200 groups from 100 MeV down to 1 keV, a ratio of 1.059
per group, and the proton and neutron blocks share a 100-group mesh from 2 GeV
down to 1 keV, a ratio of 1.156 per group, with $l_"max" = 3$. These are the
defaults of `srtc data build-multigroup` (`energy_spec.rs`); a deck may override
any block with a `GROUPS` card, and the upper bound otherwise follows the source
spectrum (`docs/energy-groups.md`). Every material shares one grid, which is what
lets a group index mean the same energy band on both sides of a material interface.

=== Collapse from the evaluation's own grid

Each channel is mixed and then collapsed per group with a flat-lethargy weight:

$ Sigma_g = (integral_(E_(g+1))^(E_g) Sigma(E) E^(-1) dif E)
            / (integral_(E_(g+1))^(E_g) E^(-1) dif E),
  quad
  Sigma(E) / rho = sum_i w_i sigma_i (E) N_A / A_i , $

evaluated by a 32-node midpoint rule in lethargy inside each group
(`GroupStructure::group_average`, `collapse_macroscopic_weight`). Two details are
load-bearing. Mass-macroscopic cross sections mix by *weight* fraction $w_i$; only
per-collision averages --- mean cosines and reaction yields --- mix by atom
fraction. An earlier atom-fraction mix was exact for a pure element and wrong for
every compound, putting water's photon cross section at 1.47 of NIST while Al, Si,
Fe and W, the whole historical validation set, stayed correct
(`mixing.rs`; now gated by `nist_photon_attenuation`). And every quantity derived by
subtraction is built per nuclide on the union of its parent tables' own energy
grids, before mixing. No JENDL-5 neutron evaluation carries MT3, so non-elastic is
$max(sigma_"tot" - sigma_"el", 0)$; taking that difference after the collapse put
the clamp at group level, which is non-linear and broke additivity for compounds
(`nonelastic_from`). The collapse reads the full evaluation, not the thinned
point list stored in the runtime pointwise tables: that decimation had biased
group values high, by 6--28% in aggregate over a nuclide and up to 380% in a
single resonance group
(`STORED_TAB1_POINTS` note, `srtc-data/src/endf6.rs`).

The elastic mean cosine is the lab-frame value from each nuclide's MF4 angular
distribution, weighted by its macroscopic elastic rate. It replaced a constant 0.1
for every material and group; the isotropic-CM lab value $2 slash (3A)$ alone spans
0.67 for hydrogen to 0.0036 for tungsten (`collapse_elastic_mu_lab`).

=== Slowing-down as a group transfer

A group library has no continuous variable to slow down in, so charged-particle
energy loss enters the matrix as a transfer to the next lower group at the rate

$ Sigma_("down", g) = ⟨S⟩_g / (Delta E_g), $

the 1/E-weighted group-average stopping power divided by the group width
(`electron_slowdown_groups`, `stopping_lookup.rs`). Electrons use the NIST *total*
stopping power: the bremsstrahlung block is production-only and does not decrement
the primary, so the radiative share of the mean loss has to ride this channel.
Protons use the collision stopping power. The transfer is deposited with a
forward-peaked angular shape ($overline(mu) = 0.95$). Without it a proton would
interact only through nuclear channels, with a mean free path near 30 g/cm#super[2],
and escape any practical shield (`build_coupled`).

This element is the coarsest thing in the library --- a 1.156 energy ratio per
proton group turns a continuous range into a staircase --- and the 3D tracker
therefore removes it from the matrix at run time and replaces it with a continuous
step (@sec-phys-charged). It stays in the stored operator because the transpose
must contain it.

=== Transport correction, and the bug that pinned its form

Forward-peaked elastic scattering drives the within-group scattering ratio toward
one, where transport stalls. The library applies the standard transport-corrected
P#sub[0] treatment, subtracting the forward peak from both the removal and the
within-group self-scatter:

$ Sigma_("tr", g) = Sigma_(t, g) - T_1 [g -> g]. $

Only the diagonal is subtracted. An earlier version subtracted the whole
same-block $l = 1$ row, which includes the strongly forward slowing-down
transfer; that cut $Sigma_"tr"$ for electrons to about 1 cm#super[2]/g while leaving
the full down-scatter source, so each electron group amplified the flux about
2.5-fold and the coupled solve diverged by roughly $10^60$ over the electron mesh.
`matrices::tests::electron_slowing_down_cascade_is_subcritical` holds the
corrected form. The 3D solver samples free flights on $Sigma_"tr"$; within-group
scatter is isotropic, since its forward peak is already folded into the removal;
for electrons and protons it carries no angle at all, and a condensed-history
deflection supplies it instead (@sec-phys-charged).

=== Hadron blocks: what the evaluation supplies and what is calibrated

The proton block reads elastic (MT2) and lumped non-elastic (MT5) cross sections
from the proton sublibrary. Since 2026-11-25 a non-elastic reaction *removes* the
primary and emits the evaluated secondaries at their evaluated multiplicities:
(p,xp) protons from MF6 MT5 ZAP=1001, (p,xn) neutrons from ZAP=1 into the neutron
block, and prompt photons from ZAP=0 into the photon block, each carrying a
per-(incident, emitted) group mean cosine from the LAW=7 angular grid
(`proton_secondary_production`, `matrices.rs`). Until then, a placeholder dating
from the generator's first commit modelled the reaction as the proton surviving
one group lower. Once the tracker began carrying slowing-down continuously it
discarded that element as slowing-down, so primaries were never removed; the
forward lost them only through the p→n branch and the adjoint almost not at
all. A 300 MeV pencil beam's primaries now survive 24 g/cm#super[2] of aluminium at
0.81 against an expected 0.79, where they read 0.96
(commit `f96c67e`; `docs/VALIDATION.md`).

JENDL-5 proton evaluations stop near 200 MeV. Above that cap the cross sections
are held at their last tabulated value --- the table lookup clamps --- and the two
secondary channels are treated differently. The (p,xp) multiplicity is held, with
the emission spectrum of the highest evaluated incident energy. The (p,xn)
multiplicity is extended linearly in incident energy, capped at $A slash 4$, and this
is the one place in the library calibrated against another code: 15% of the extra
neutrons form a hard tail spread over $(E_"cap", E_p]$, and the evaluated
spectrum is blended 40% toward a 2 MeV evaporation Maxwellian because the JENDL
MF6 emission is about 2.8 times harder above 20 MeV than the PHITS thick-target
benchmark. Both constants are stated in `mixing.rs` with their rationale; neither
is applied to protons, whose evaporation is Coulomb-suppressed. The neutron block
is described in @sec-phys-neutrons.

#caveat[
  The (p,xn) spectrum softening and above-cap multiplicity growth are
  calibrations, not evaluated data. They govern secondary-neutron production
  above 200 MeV, which is uncertain to a factor of a few
  (@sec-secondaries).
]

=== Build-time gates

Every material is checked as it is built (`verify_transfer_matrix`): the
same-block scatter out of a group may not exceed its scattering cross section,
every $overline(mu) = T_1 slash T_0$ must lie in $[-1, 1]$, the stored adjoint must equal
the per-moment transpose to $10^(-9)$, and forward row sums must equal adjoint
column sums. A failure is reported in the build log for that material.

== The adjoint operator as a transpose <sec-phys-adjoint>

The adjoint library is not derived separately. It is the per-moment transpose of
the forward one,

$ T^dagger_l [g -> g'] = T_l [g' -> g], $

which also swaps the off-diagonal blocks, so bremsstrahlung production becomes
photon-to-electron importance transfer and p→n becomes n→p importance
(`TransferMatrix::transpose`). The two modes read the same removal, the same
cross sections and the same tracking loop; only the matrix differs. The identity
is checked on the built library element by element
(`adjoint_regression::matrix_t_adjoint_is_exact_transpose`), and forward and
adjoint Monte Carlo on a two-group volumetric problem agree within 5% and four
standard errors, measured at about 0.2%
(`adjoint_verification::test_reciprocity_multigroup_volumetric`).

That is the exact part. Two things make the production operator less than an
exact transpose, and both are stated here because @sec-cap-adjoint relies on the
property. First, continuous slowing-down is carried outside the matrix
(@sec-phys-charged); its adjoint is an energy *gain* with a weight factor that
restores reciprocity only as well as the factor's derivation holds. Measured on
the internal forward--adjoint probes, it brings the electron shape ratio at 1 mm
from 0.40 to 0.90 and the proton slope ratio from 0.59 to 0.90
(`docs/ADJOINT_FIX_STRATEGY.md`), and neutron-source reciprocity reads 1.10--1.17
(commit `f96c67e`). The target that asserts a flat electron shape ratio,
`adjoint_regression::electron_reciprocity_shape_ratio_is_flat`, is `#[ignore]`d.
Second, the angular treatment is not fully mode-symmetric. Cross-group transfers
sample a direction from the stored Legendre moments in both modes for electrons and
hadrons, but the adjoint samples photon transfers isotropically, because switching
the adjoint photon to Legendre sampling moved the pinned 10 mm electron ratio out of
its band (`src/mc3d/mgxs.rs`; adjoint hadrons can be forced isotropic only as a
diagnostic, `SRTC_ADJ_HADRON_MU=iso`). For photons the adjoint angular model is
calibrated, not transposed.

== Charged-particle slowing in 3D <sec-phys-charged>

The multigroup slowing-down element is too coarse to give a range, so for protons
and electrons the 3D tracker operator-splits it out. The particle carries a
continuous energy inside its group; on every step it loses $S(E) rho s$ evaluated
at that energy from the pointwise stopping tables, and the matrix's
next-group element is either subtracted from the free-flight rate (electrons, and
adjoint protons) or drawn and ignored (forward protons) so that it is not counted
twice (`apply_electron_mg_csd`, `apply_proton_mg_csd`, `src/mc3d/track.rs`).
Proton steps are capped at a 2% energy loss so $integral dif E slash S$ is resolved
toward the Bragg peak. With the split and a Highland small-angle deflection in place
of isotropic within-group scatter, forward protons reach a projected-to-path ratio
of 1.0 and a range of 1.01 of Geant4, where the group-jump transport gave about 0.3
and 0.26 (`TrackOptions::default`). Forward electrons add a Landau-shaped
fluctuation of the same construction as the 1D solver's, and radiative loss taken
at discrete bremsstrahlung forks rather than as a continuous mean.

Electron angular transport is a condensed-history split, default on since
2026-11-23: soft elastic scattering below a cosine of 0.9 becomes a continuous
small-angle deflection, and the large-angle tail stays discrete, with both parts
built from partial-wave (ELSEPA) cross sections summed over the material's elements,
with recoil off the atomic electrons; the strength follows the electron's energy along
the step. Until 2026-12-30 both parts came from the Molière-screened Wentzel law with a
first-order Mott (McKinley--Feshbach) correction. With that law, single-particle stopping
depth agreed with Geant4 within about 5% across Al, Si, Fe and W from 0.5 to
10 MeV, where the matrix-elastic walk it replaces back-scattered 24--31% of 5 MeV
electrons from aluminium against Geant4's 2% (`docs/ELECTRON_ADJOINT_CHMS_LOG.md`
M8). The Highland width it replaced is 12% too strong in aluminium at 5 MeV and
42% at 1 MeV against the Molière first transport cross section. With these
defaults the 3D forward AE9 dose behind 0.5--8 mm aluminium reads 0.99--1.10 of
Geant4 (M9; `sphere_forward_electron_probe`, a probe rather than a gated test).

=== The adjoint climb and its measure factor

In adjoint mode the continuous step runs the other way: the particle *gains*
$S rho s$. The weight then needs a factor, and the reason is the source fold. An
adjoint history that reaches the environment boundary at energy $E$ is scored as
$W^dagger J_g$, where $J_g = integral_g phi dif E$ is the source integrated over the
group containing $E$ (`adjoint_score_at_source`, `src/mc3d/source.rs`). The
importance was born as a per-group quantity at the detector and has since moved
continuously; contracting a group *integral* at the arrival point over-counts by
the ratio of arrival to birth group widths, which on a log-uniform mesh is
$E_"arr" slash E_"birth"$. The stopping-power ratio comes from the discrete chain the
continuous step replaces: an adjoint particle in group $g$ climbs at the transposed
rate $Sigma_("down", g-1) = S_(g-1) slash Delta E_(g-1)$ while being removed at
$S_g slash Delta E_g$, so each collision would have carried that ratio. Per step,

$ w <- w dot (E_"low") / (E_"high") dot (S(E_"high")) / (S(E_"low")), $

which telescopes over a climb to $(E_"birth" slash E_"arr")(S_"arr" slash S_"birth")$. The
derivation is checked in isolation by two stochastic toys with no transport
engine (`adjoint_csd_toy::channel_a_continuous_group_fold_needs_the_width_factor`,
`..::channel_b_lattice_chain_needs_the_measure_factor`). The stopping-power leg is
not negligible for electrons: AE9 adjoint electrons are born at 0.05--0.3 MeV,
where aluminium stopping is two to four times its value at arrival (comment at
`apply_electron_mg_csd`). The weight window decays with the weight, so roulette
does not fire along a deterministic climb.

Since 2026-11-25 the same $E_"before" slash E_"after"$ factor is applied to every
adjoint hadron energy *jump* that the matrix makes --- nuclear transfers within
the proton or neutron block, and p↔n conversions --- under
`adj_hadron_jump_measure`. Before it, a 1 MeV adjoint neutron converting to a
300 MeV adjoint proton carried about 300 times too much weight, and the
p→n→p lineage alone read 0.5--2.9 of the Geant4 deep AP9 dose. With both
the removal fix of @sec-phys-multigroup and this factor, the 3D adjoint reads 1.05
and 1.13 of Geant4 at 100 and 200 mm aluminium, gated by
`reference_deep_proton`; at 300 mm it reads 1.64, pinned, with about 0.46 of
that attributed to the p→n→p lineage the forward engine does not show.

== Photons <sec-phys-photons>

Photon cross sections come from the photo-atomic evaluation (ENDF MF23:
photoelectric, Compton, pair) of the selected library; NIST XCOM is the reference
they are tested against, not their source. In the multigroup library, Compton
scattering uses the exact Klein--Nishina differential cross section for both the
scattered photon and the recoil electron; pair production emits two leptons
sharing $E - 2 m_e c^2$; the photoelectric effect gives the full photon energy to a
photo-electron, with no fluorescence photon (`kernels.rs`). The multigroup photon
block is weight-additive and agrees with XCOM to sub-percent for elements and
compounds (`nist_photon_attenuation`). Coherent scattering is omitted, about 0.1%
of XCOM at 1 MeV.

The 1D pointwise table is built by separate code and was not additive until
2026-11-25: it weighted elements by atom fraction and summed them on disjoint
grids, so polyethylene read 1.4--1.5 of XCOM above 50 keV and its photoelectric
cross section interpolated to nearly zero above 30 keV. It now mixes by weight
fraction on the union grid with log-log interpolation; polyethylene matches XCOM
to 0.97--1.03 from 10 keV to 10 MeV (commit `6fd063e`), and
`pointwise_photon_cross_sections_are_weight_additive` holds the identity to 0.2%
from 1 keV to 1 GeV. Single-element shields were unaffected; any earlier 1D result
behind a compound was not. The Klein--Nishina mean energy transfer to the recoil
electron, used by every photon dose response, replaced on 2026-11-24 an
$alpha slash (1 + alpha)$ form that ran 1.19 to 1.50 times too high between 0.1 and
3 MeV (`compton.rs`).

Bremsstrahlung in the multigroup library uses the evaluation's own tabulated
spectra (MF26/MT527, Seltzer--Berger-derived), mixed across elements in the
reduced energy $y = k slash E$ and averaged over three points per source group; the
analytic Bethe--Heitler shape is only a fallback. The 1D solver does not use these
tables (@sec-phys-1d). One correction was needed to use them: the MT527 cross
section counts every photon the evaluation emits, down to 0.1 eV, and in aluminium
only 20--46% of those lie above the 1 keV photon mesh floor while carrying over 91%
of the energy. Depositing the full cross section over the mesh made the block
radiate 2.4--4.6 times the ESTAR radiative stopping power. Each element's table is
now scaled by its spectrum's number fraction above the floor, and the block reads
0.95--1.07 of ESTAR at every electron energy (`brems_number_fraction_above`;
`docs/ELECTRON_ADJOINT_CHMS_LOG.md` M7--M8).

== Neutrons <sec-phys-neutrons>

The neutron block shares the hadron mesh and has no continuous slowing-down. Elastic
scattering is split by the mixture's mean logarithmic decrement $xi$: a fraction
$xi slash Delta u_g$ of the elastic cross section moves the neutron to the next group,
the rest scatters within it, and both carry the MF4 mean cosine. Non-elastic
reactions remove the neutron and emit $nu$ neutrons with the MF6 MT5 ZAP=1
multiplicity and spectrum --- 2.41 per reaction for #super[27]Al at 200 MeV ---
floored at one below the MF6 range, where an earlier fixed $nu = 1$ lost every
extra (n,2n) and (n,3n) neutron above about 14 MeV. Radiative capture (MT102)
removes the neutron and emits a single 7 MeV photon line; the n→p return channel
and n→γ de-excitation come from MF6 MT5 ZAP=1001 and ZAP=0, with an MT103 kinematic
first cut for (n,p) below 20 MeV (`build_coupled`).

Inside the resolved resonance region an ENDF evaluation gives resonance parameters
in MF2 and only a background in MF3. Read alone, MF3 left aluminium's multigroup
neutron cross section at essentially zero across 31 groups from 1 to 90 keV
(1.4#sym.times;10#super[-4] barn at 10 keV against a true total of order barns), so
epithermal neutrons streamed through it. `srtc-data/src/endf_mf2.rs` reconstructs
SLBW, MLBW and Reich--Moore (in Breit--Wigner form) for 216 of the 221 nuclides the
resolver uses, at 0 K and without the unresolved range; `resonance_reconstruction`
checks it against thermal capture values.

The mesh stops at 1 keV, so there is no thermal group. MF6 photon production is
populated mainly above about 20 MeV, and the MF12--15 photon files that carry
low-energy de-excitation are not read; in a 100 MeV neutron beam on 10 cm of iron
the photon flux in the silicon detector is 0.152 of PHITS, while the neutron flux,
which carries 95% of the dose there, is 0.856
(`tests/comparisons/forward3d_phits_neutron/results.txt`; dose share from
`site/physics.html`). The 3D detector
response for neutrons is an elastic-recoil kerma, $2A slash (A+1)^2 dot E$ per elastic
collision plus the full energy per non-elastic reaction (`detector_response`,
`src/adjoint/data.rs`). The 1D detector still deposits a fixed $0.2 E$ per neutron
interaction, a placeholder. The adjoint neutron pass has no external benchmark.

== Heavy ions <sec-phys-ions>

Heavy ions are transported by the deterministic engine in straight-ahead
characteristics, not by either Monte Carlo (`src/raytrace/deterministic.rs`,
`hi_depth.rs`). Helium slows on the material's own ASTAR alpha stopping curve
(#super[3]He at the same velocity, $S_"He3"(E) = S_alpha (E dot m_alpha slash m_"He3")$);
each heavier ion on the proton stopping curve at the same energy per
nucleon scaled by $Z^2$, with no effective-charge correction
(`ion_stopping_from_proton`). Each is depleted by $exp(-Delta lambda)$ from the
Tripathi or Kox total reaction cross section. The removed weight is discarded:
*no fragments are produced*. The consequences --- surviving primaries over-read,
light ions under-read, transmitted #super[56]Fe at 1.56 of OLTARIS through
39 g/cm#super[2] of iron --- are in @sec-limitations. The 1D Monte Carlo carries an
unvalidated abrasion placeholder for an ion projectile with no tables
(`approximate_fragment_yields`); it is not on the GCR path.

Ions with $A >= 2$ are cut at 10 MeV/nucleon by default, CREME96's convention
(`TRANSPORT ION_EMIN_MEV_PER_NUCLEON`). Below it an ion is neither transported nor
scored into a LET spectrum: #super[56]Fe at 10 MeV/u has a residual range of about
0.03 g/cm#super[2], so it cannot cross a shield, but its LET sits at the top of the
spectrum where single-event rate integrals are most sensitive (`cuts.rs`).
Protons are exempt, since a 10 MeV proton cut would discard most shallow dose. On
the shipped BON2020 environment the cut is nearly a no-op, because that
environment begins at 10.99 MeV/n for #super[56]Fe (`hi_depth.rs`, measured
2026-07-29). A CREME96 flux, per m#super[2]·s·sr·(MeV/nuc), is converted to SRTC's
per-cm#super[2]-per-day convention by a factor of about 108.6, and the conversion is
always reported (`src/io/hi_env.rs`).

== Detector response and the detector convention <sec-phys-detector>

SRTC scores dose on a point detector with a thin-detector response: dose
proportional to $dif E slash dif x$ under charged-particle equilibrium, the convention
Shield2Dose uses. For the adjoint the response per group is

$ r_g = min(S(E_g) rho t, E_g) / (rho t) $

for charged particles, the stopping power in silicon capped at the particle
energy so that a particle stopping in the detector deposits everything and no
more, and $(mu slash rho) dot overline(E)_"dep"$ for photons
(`MultigroupData::si_detector_response`). Without the cap the adjoint over-credits
low-energy stoppers. The 1D detector scores the same quantity directly as
$min(S rho t, E)$ per crossing.

A finite volume detector is a different measurement. An electron that stops inside
it deposits its whole energy rather than contributing a path-length sample, and
the total is then diluted by the volume's mass. On a 2 mm aluminium sphere, moving
from a point detector to a 1 mm silicon ball costs Geant4 a factor of 2.45 and
SRTC only 1.46, so the same problem reads SRTC/Geant4 = 1.01 with a point detector
and 1.70 with the ball (`docs/VALIDATION.md`). The asymmetry is itself a
diagnostic: a thick detector is diluted by exactly the electrons that stop in it,
so a smaller penalty means SRTC's arriving electron spectrum is too hard. The 3D
forward solver also offers cell tallies, the MCNP F4 and F6 analogues normalised
by region volume; against PHITS on a 100 MeV proton beam they read 0.971 in flux
and 1.013 in dose (`reference_forward_3d`).

== Data provenance <sec-phys-data>

SRTC ships no cross sections and no fitted coefficients beyond those named in this
section. `srtc-data` reads evaluations the user fetches and writes the HDF5
libraries the solvers read, and nothing at run time writes to them.

- *Nuclear, electro-atomic and photo-atomic data:* JENDL-5 by default;
  ENDF/B-VIII.1, JEFF-4.0 and TENDL-2025 selectable with `--library`, or a
  composite that takes each nuclide from the first of JENDL-5, JEFF-4.0,
  ENDF/B-VIII.1 and TENDL-2025 that has it.
- *Stopping powers:* NIST PSTAR and ESTAR.
- *Photon reference:* NIST XCOM, used as a test anchor.
- *Compositions:* PNNL-15870 Rev. 2, 411 materials, composition and density only.
- *Isotopes:* CIAAW 2021 abundances and AME2020 masses.

(`THIRD_PARTY.md` §2.) Two gaps in that chain are worth knowing. Ten elements
(Ne, S, La, Ce, Eu, Gd, Lu, Pt, Tl, Th) have no proton evaluation in any of the
four libraries; they appear in 114 compendium materials, and their contribution is
missing from those materials' proton blocks, with a build-time warning
(`charged_hadron_group_xs`). And tabulated NIST stopping curves exist for only
seven materials --- Al, Fe, Si, W, polyethylene, stainless steel and water
(`data/xs_sample/stopping_power.csv`). Every other compendium material's curve is
aluminium's scaled by $Z slash A$, which carries no change in mean excitation energy;
copper's proton stopping in the built library is aluminium's times 0.947. A
user-defined material instead gets Bragg additivity over elemental Bethe and
Berger--Seltzer stopping (`srtc-data/src/multigroup/bragg.rs`). Copper is the one
shield where both solvers read low against Geant4 for protons at once, 0.63--0.86
in 1D and 0.64--0.83 in the 3D adjoint (`docs/REFERENCE_CURVES.md` row 8); the
$Z slash A$ scaling is consistent with that sign but has not been shown to cause it.
Separately, electron stopping for water and polyethylene runs about 14% high above
a few MeV, the signature of a missing density-effect correction
(`docs/ELECTRON_ADJOINT_CHMS_LOG.md` M8).

Every built library carries a stamp of the cross-section code that built each
layer and a digest of its own bytes, and the solvers refuse a stale or altered
library (@sec-cap-repro). A dose from SRTC is a number from the evaluation the
user built, as processed by `srtc-data`, and should be cited as such.
