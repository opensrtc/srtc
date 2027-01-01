// Forward 3D transport: a beam or environment source, volumetric F4/F6 scoring
// cells bound to shapes in the model, and an optional Cartesian mesh tally
// written as VTK for ParaView.
//
// Deliberately its own top-level panel rather than a third chip under Run. It
// shares nothing with the raytrace/adjoint forms: the source is a beam rather
// than an environment spectrum, the detectors are volumetric cells rather than
// points, and the primary output is a .vti file opened in another application.
//
// Everything it needs about the geometry arrives as props — `base`, `shapes`,
// `scene` — and goes back out with the request, exactly like every other run
// tab. There is no separate geometry state to keep in sync.
import { countsCrossings } from "./detectorTally";
import { newBatchId, recordRun } from "./runRecord";
import { useEffect, useMemo, useState } from "react";

import {
  getJobTracks,
  startForward3d,
  type Forward3dJobRequest,
  type Forward3dSourceKind,
  type Forward3dSpecies,
  type PointDetector,
  type Track,
  type UserShape,
} from "./api";
import { CollapsibleSection } from "./CollapsibleSection";
import { JobRunner } from "./JobRunner";
import { NumField } from "./NumField";
import type { TrackBatchKey } from "./trackBuffer";
import { usePersisted } from "./usePersisted";

// The four species the coupled multigroup library actually transports.
const SPECIES: Forward3dSpecies[] = ["proton", "electron", "photon", "neutron"];

// Source species: the four physical ones plus the rustino, a zero-cross-section
// ray used to verify geometry, volumes and normalization against a hand calc.
// It is a source-only choice — nothing produces one as a secondary.
const SOURCE_SPECIES: Forward3dSpecies[] = [...SPECIES, "rustino"];

const SOURCE_KINDS: { id: Forward3dSourceKind; label: string; hint: string }[] = [
  { id: "point", label: "Point (isotropic)", hint: "Monoenergetic, 4π from one point." },
  { id: "pencil", label: "Pencil beam", hint: "Monoenergetic, one direction." },
  { id: "surface", label: "Surface", hint: "Emitted from a surface in the model." },
  { id: "region", label: "Environment", hint: "Spectrum filling a void region." },
];

/** A shape in the model that can be used as a scoring cell. */
export interface ScoringChoice {
  nodeId: string;
  name: string;
  regionId: number;
}

/** Matches App's BaseSource: a deck path or inline text plus the deck-point flag. */
type BaseSource = { path?: string; deck_text?: string; omit_deck_point_detectors?: boolean };

interface Props {
  base: BaseSource | null;
  shapes: UserShape[];
  detectors: PointDetector[];
  /** Every shape the user could score in, with its resolved region id. */
  scoringChoices: ScoringChoice[];
  onResult: (result: unknown, jobId?: string) => void;
  /** Flush recorded tracks into the shared 3D overlay (see trackBuffer.ts). */
  addTracks: (tracks: Track[], key: TrackBatchKey) => void;
}

export function Forward3dTab({
  base,
  shapes,
  detectors,
  scoringChoices,
  onResult,
  addTracks,
}: Props) {
  // Which shapes to score in. Held by NODE id, not region id: region ids are
  // positional and shift when the geometry is edited, so a node id that no
  // longer exists is simply dropped rather than silently pointing at the wrong
  // shape.
  const [scoringNodes, setScoringNodes] = useState<string[]>([]);
  const volumeRegions = useMemo(
    () =>
      scoringChoices
        .filter((c) => scoringNodes.includes(c.nodeId))
        .map((c) => ({ region_id: c.regionId, name: c.name })),
    [scoringChoices, scoringNodes],
  );
  // Drop selections whose shape has gone away.
  useEffect(() => {
    const live = new Set(scoringChoices.map((c) => c.nodeId));
    setScoringNodes((sel) => {
      const kept = sel.filter((id) => live.has(id));
      return kept.length === sel.length ? sel : kept;
    });
  }, [scoringChoices]);
  // Run-config knobs persist across an accidental refresh; results never do.
  // Region/surface ids are deliberately excluded — they are scene-relative and
  // go stale the moment the geometry is edited.
  const [kind, setKind] = usePersisted<Forward3dSourceKind>("srtc.fwd3d.kind", "pencil");
  const [particle, setParticle] = usePersisted<Forward3dSpecies>("srtc.fwd3d.particle", "proton");
  const [energy, setEnergy] = usePersisted("srtc.fwd3d.energy", 100);
  const [histories, setHistories] = usePersisted("srtc.fwd3d.histories", 20000);
  const [seed, setSeed] = usePersisted("srtc.fwd3d.seed", 1);

  const [px, setPx] = usePersisted("srtc.fwd3d.px", 0);
  const [py, setPy] = usePersisted("srtc.fwd3d.py", 0);
  const [pz, setPz] = usePersisted("srtc.fwd3d.pz", -20);
  const [dx, setDx] = usePersisted("srtc.fwd3d.dx", 0);
  const [dy, setDy] = usePersisted("srtc.fwd3d.dy", 0);
  const [dz, setDz] = usePersisted("srtc.fwd3d.dz", 1);

  const [surfaceId, setSurfaceId] = useState<number>(1);
  const [radius, setRadius] = usePersisted("srtc.fwd3d.radius", 5);
  const [hemisphere, setHemisphere] = usePersisted<"cosine" | "isotropic">(
    "srtc.fwd3d.hemisphere",
    "cosine",
  );

  const [sigmaPos, setSigmaPos] = usePersisted("srtc.fwd3d.sigmaPos", 0);
  const [sigmaE, setSigmaE] = usePersisted("srtc.fwd3d.sigmaE", 0);
  const [sigmaAng, setSigmaAng] = usePersisted("srtc.fwd3d.sigmaAng", 0);

  const [meshOn, setMeshOn] = usePersisted("srtc.fwd3d.meshOn", true);
  const [meshScoreDose, setMeshScoreDose] = usePersisted("srtc.fwd3d.meshDose", true);
  const [mOx, setMOx] = usePersisted("srtc.fwd3d.mOx", -5);
  const [mOy, setMOy] = usePersisted("srtc.fwd3d.mOy", -5);
  const [mOz, setMOz] = usePersisted("srtc.fwd3d.mOz", -5);
  const [mSx, setMSx] = usePersisted("srtc.fwd3d.mSx", 10);
  const [mSy, setMSy] = usePersisted("srtc.fwd3d.mSy", 10);
  const [mSz, setMSz] = usePersisted("srtc.fwd3d.mSz", 10);
  const [mNx, setMNx] = usePersisted("srtc.fwd3d.mNx", 40);
  const [mNy, setMNy] = usePersisted("srtc.fwd3d.mNy", 40);
  const [mNz, setMNz] = usePersisted("srtc.fwd3d.mNz", 40);

  // Species to score in the mesh. Empty = all, which is the default and what
  // most runs want; a filter is for isolating one component.
  const [scoreSpecies, setScoreSpecies] = usePersisted<Forward3dSpecies[]>(
    "srtc.fwd3d.scoreSpecies",
    [],
  );

  // Debug track overlay. Recording runs on the serial transport path, so this is
  // a small subset of the histories — a look at where particles go, never a
  // tally. Off by default.
  const [recordTracks, setRecordTracks] = usePersisted("srtc.fwd3d.tracks", false);
  // Number of PRIMARY histories traced in full — the primary plus every secondary
  // it spawns. (Was a per-species track quota, whose counts read as physics but
  // were really the cap: a saturated run showed exactly N of each species.)
  const [traceHistories, setTraceHistories] = usePersisted("srtc.fwd3d.traceHistories", 40);

  // Keep the surface id in range as the deck changes.
  useEffect(() => {
    if (surfaceId < 1) setSurfaceId(1);
  }, [surfaceId]);

  const voxels = mNx * mNy * mNz;

  const blockers: string[] = [];
  // A base deck is optional: a scene built entirely from GUI shapes has none, and
  // the deck emitted for the run is assembled from `shapes` alone. Only a scene
  // with neither is unrunnable.
  if (!base && shapes.length === 0)
    blockers.push("No geometry — insert a shape (Geometry tab) or load a deck (File ▸ Load).");
  if (volumeRegions.length === 0)
    blockers.push(
      "Pick at least one shape to score in — F4 flux and F6 dose are cell tallies, so they need a volume.",
    );
  if (kind !== "region" && !(energy > 0)) blockers.push("Energy must be positive.");
  if (kind === "pencil" && dx === 0 && dy === 0 && dz === 0)
    blockers.push("A pencil beam needs a non-zero direction.");
  if (meshOn && voxels > 8_000_000)
    blockers.push(`Mesh is ${voxels.toLocaleString()} voxels — reduce the bin counts.`);
  if (meshOn && (mSx <= 0 || mSy <= 0 || mSz <= 0))
    blockers.push("Mesh size must be positive on every axis.");

  const start = async () => {
    const req: Forward3dJobRequest = {
      ...(base ?? {}),
      shapes,
      detectors,
      source_kind: kind,
      particle,
      n_histories: histories,
      seed,
      volume_detectors: volumeRegions,
    };
    if (kind !== "region") req.energy_mev = energy;
    if (kind === "point" || kind === "pencil") req.position = [px, py, pz];
    if (kind === "pencil") req.direction = [dx, dy, dz];
    if (kind === "surface") {
      req.surface_id = surfaceId;
      req.radius_cm = radius;
      req.hemisphere = hemisphere;
    }
    if (sigmaPos > 0) req.spatial_sigma_cm = sigmaPos;
    if (sigmaE > 0) req.energy_sigma_mev = sigmaE;
    if (sigmaAng > 0) req.angular_sigma_deg = sigmaAng;
    if (meshOn) {
      req.mesh = {
        name: "mesh",
        origin: [mOx, mOy, mOz],
        size: [mSx, mSy, mSz],
        bins: [mNx, mNy, mNz],
        score: meshScoreDose ? ["flux", "dose"] : ["flux"],
        particles: scoreSpecies,
      };
    }
    if (recordTracks) {
      req.record_tracks = true;
      req.trace_histories = traceHistories;
    }
    const { job_id } = await startForward3d(req);
    void recordRun(job_id, "forward_3d", {
      perSource: true,
      sourceNote:
        kind === "region"
          ? `${particle}, source region of the deck, ${histories.toLocaleString()} histories`
          : `${particle} ${kind} source, ${energy} MeV` +
            (sigmaE > 0 ? ` (σ ${sigmaE} MeV)` : "") +
            `, ${histories.toLocaleString()} histories; no spectrum file`,
      label: `${particle} ${kind}`,
      batch: newBatchId(),
    });
    return job_id;
  };

  const toggleScoreSpecies = (s: Forward3dSpecies) =>
    setScoreSpecies(
      scoreSpecies.includes(s) ? scoreSpecies.filter((x) => x !== s) : [...scoreSpecies, s],
    );

  return (
    <CollapsibleSection title="Forward 3D" className="tabpanel">
      <div className="hint">
        Forward Monte Carlo on the CSG geometry. Flux and dose are reported{" "}
        <b>per source particle</b> — 1/cm²/source and MeV/g/source, the same
        convention as PHITS.
      </div>

      {/* ── Source ──────────────────────────────────────────────────────── */}
      <div className="builder-head">Source</div>
      <div className="fieldrow">
        <label>Kind</label>
        <select value={kind} onChange={(e) => setKind(e.target.value as Forward3dSourceKind)}>
          {SOURCE_KINDS.map((k) => (
            <option key={k.id} value={k.id}>
              {k.label}
            </option>
          ))}
        </select>
      </div>
      <div className="hint">{SOURCE_KINDS.find((k) => k.id === kind)?.hint}</div>

      <div className="fieldrow">
        <label>Particle</label>
        <select
          value={particle}
          onChange={(e) => setParticle(e.target.value as Forward3dSpecies)}
        >
          {SOURCE_SPECIES.map((s) => (
            <option key={s} value={s}>
              {s}
            </option>
          ))}
        </select>
      </div>
      {particle === "rustino" && (
        <div className="hint">
          Zero cross section, no stopping, no reactions — a straight ray that
          scores track length and nothing else. Dose is exactly zero and the cell
          flux is (chord × weight) / volume, so you can check geometry, region
          volumes and per-source normalization against a hand calculation. An
          on-axis pencil beam through a sphere of radius R gives 2R / V. Any
          disagreement is geometry or normalization, never physics. Note the
          detector spectrum plot bins it in the proton block (the rustino shares
          those group indices), so read the total, not the spectrum.
        </div>
      )}

      {kind !== "region" && (
        <div className="fieldrow">
          <label>Energy (MeV)</label>
          <NumField value={energy} onCommit={setEnergy} min={0} />
        </div>
      )}

      {(kind === "point" || kind === "pencil") && (
        <>
          <div className="fieldrow">
            <label>Position (cm)</label>
            <NumField value={px} onCommit={setPx} title="x" />
            <NumField value={py} onCommit={setPy} title="y" />
            <NumField value={pz} onCommit={setPz} title="z" />
          </div>
          <div className="hint">
            May sit outside the parts — the run deck gets a void region reaching
            this point, so the beam flies in from here. (A particle born where no
            cell claims it is killed at birth and scores nothing; that is what a
            run with zero dose and no tracks means.)
          </div>
        </>
      )}

      {kind === "pencil" && (
        <div className="fieldrow">
          <label>Direction</label>
          <NumField value={dx} onCommit={setDx} title="x" />
          <NumField value={dy} onCommit={setDy} title="y" />
          <NumField value={dz} onCommit={setDz} title="z" />
        </div>
      )}

      {kind === "surface" && (
        <>
          <div className="fieldrow">
            <label>Surface id</label>
            <NumField value={surfaceId} onCommit={setSurfaceId} min={1} />
          </div>
          <div className="fieldrow">
            <label>Radius (cm)</label>
            <NumField value={radius} onCommit={setRadius} min={0} />
          </div>
          <div className="hint">
            A plane is infinite, so the emitting area is a disc of this radius. A
            sphere ignores it.
          </div>
          <div className="fieldrow">
            <label>Angular</label>
            <select
              value={hemisphere}
              onChange={(e) => setHemisphere(e.target.value as "cosine" | "isotropic")}
            >
              <option value="cosine">Cosine (Lambert)</option>
              <option value="isotropic">Isotropic</option>
            </select>
          </div>
        </>
      )}

      {/* ── Gaussian spread ─────────────────────────────────────────────── */}
      {kind !== "region" && (
        <>
          <div className="builder-head">Gaussian spread (0 = exact)</div>
          <div className="fieldrow">
            <label>Spot σ (cm)</label>
            <NumField value={sigmaPos} onCommit={setSigmaPos} min={0} />
          </div>
          <div className="fieldrow">
            <label>Energy σ (MeV)</label>
            <NumField value={sigmaE} onCommit={setSigmaE} min={0} />
          </div>
          <div className="fieldrow">
            <label>Divergence σ (°)</label>
            <NumField value={sigmaAng} onCommit={setSigmaAng} min={0} />
          </div>
        </>
      )}

      {/* ── Scoring cells ───────────────────────────────────────────────── */}
      <div className="builder-head">Scoring cells (F4 flux / F6 dose)</div>
      <div className="hint">
        Pick the shapes to score in — usually a cube or sphere added for the
        purpose. Each becomes one volumetric tally.
      </div>
      {scoringChoices.length === 0 ? (
        <div className="hint">No shapes in the model yet.</div>
      ) : (
        <div className="checkrow checkcol">
          {scoringChoices.map((c) => (
            <label key={c.nodeId}>
              <input
                type="checkbox"
                checked={scoringNodes.includes(c.nodeId)}
                onChange={() =>
                  setScoringNodes((sel) =>
                    sel.includes(c.nodeId)
                      ? sel.filter((x) => x !== c.nodeId)
                      : [...sel, c.nodeId],
                  )
                }
              />{" "}
              {c.name} <span className="dim">(region {c.regionId})</span>
            </label>
          ))}
        </div>
      )}

      {/* ── Mesh ────────────────────────────────────────────────────────── */}
      <div className="builder-head">3D mesh (VTK for ParaView)</div>
      <div className="checkrow">
        <label>
          <input type="checkbox" checked={meshOn} onChange={(e) => setMeshOn(e.target.checked)} />{" "}
          Write a mesh tally
        </label>
      </div>
      {meshOn && (
        <>
          <div className="fieldrow">
            <label>Origin (cm)</label>
            <NumField value={mOx} onCommit={setMOx} title="x" />
            <NumField value={mOy} onCommit={setMOy} title="y" />
            <NumField value={mOz} onCommit={setMOz} title="z" />
          </div>
          <div className="fieldrow">
            <label>Size (cm)</label>
            <NumField value={mSx} onCommit={setMSx} title="x" min={0} />
            <NumField value={mSy} onCommit={setMSy} title="y" min={0} />
            <NumField value={mSz} onCommit={setMSz} title="z" min={0} />
          </div>
          <div className="fieldrow">
            <label>Bins</label>
            <NumField value={mNx} onCommit={setMNx} title="nx" min={1} />
            <NumField value={mNy} onCommit={setMNy} title="ny" min={1} />
            <NumField value={mNz} onCommit={setMNz} title="nz" min={1} />
          </div>
          <div className="hint">{voxels.toLocaleString()} voxels</div>
          <div className="checkrow">
            <label>
              <input
                type="checkbox"
                checked={meshScoreDose}
                onChange={(e) => setMeshScoreDose(e.target.checked)}
              />{" "}
              Score dose as well as flux
            </label>
          </div>
        </>
      )}

      {/* ── Scoring particles ───────────────────────────────────────────── */}
      <div className="builder-head">Scoring particles</div>
      <div className="hint">
        None checked scores every species (the usual case). Check some to isolate
        one component in the mesh.
      </div>
      <div className="checkrow">
        {SOURCE_SPECIES.map((s) => (
          <label key={s}>
            <input
              type="checkbox"
              checked={scoreSpecies.includes(s)}
              onChange={() => toggleScoreSpecies(s)}
            />{" "}
            {s}
          </label>
        ))}
      </div>

      {/* ── Run ─────────────────────────────────────────────────────────── */}
      <div className="builder-head">Run</div>
      <div className="fieldrow">
        <label>Histories</label>
        <NumField value={histories} onCommit={setHistories} min={1} />
      </div>
      <div className="fieldrow">
        <label>Seed</label>
        <NumField value={seed} onCommit={setSeed} min={0} />
      </div>
      <label className="checkrow">
        <input
          type="checkbox"
          checked={recordTracks}
          onChange={(e) => setRecordTracks(e.target.checked)}
        />
        <span>trace particle paths (debug)</span>
      </label>
      {recordTracks && (
        <>
          <div className="fieldrow">
            <label>Primary histories to trace</label>
            <NumField value={traceHistories} onCommit={setTraceHistories} min={1} max={500} />
          </div>
          <div className="hint">
            Draws the first {traceHistories} source particles <em>and the full
            secondary cascade of each</em> — a debug view of where particles go,
            not a tally. Electrons red, protons blue, photons green, neutrons
            yellow; secondaries appear under their own species (proton/electron →
            bremsstrahlung photons → knock-on electrons). So the legend counts are
            physics: the primary species count equals this number, and every other
            species count is how many of that secondary those histories actually
            made. Wireframe or hide the shell to see them.
          </div>
        </>
      )}

      <JobRunner
        runLabel="Run forward 3D"
        blockers={blockers}
        start={start}
        persistKey="srtc.job.forward3d"
        onResult={(r, jobId) => {
          // Tracks are never in `r` — fetch them separately, only when the run
          // recorded any. Keyed by job id so JobRunner's re-poll on remount
          // replaces the batch instead of appending a duplicate.
          if ((r as any)?.tracks_available && jobId) {
            getJobTracks(jobId, traceHistories)
              .then((t) => addTracks(t, { runId: jobId }))
              .catch(() => {});
          }
          onResult(r, jobId);
        }}
        renderResult={(r) => <Forward3dResult result={r} />}
      />
    </CollapsibleSection>
  );
}

/** Per-detector averages plus the VTK files a run produced. */
function Forward3dResult({ result }: { result: unknown }) {
  const r = result as
    | {
        detectors?: {
          detector_id: number;
          detector_name: string;
          detector_type?: string;
          flux_total?: number;
          flux_total_unc?: number;
          dose?: number;
          dose_unc?: number;
          region_volume_cm3?: number;
          region_mass_g?: number;
          region_volume_rel_err?: number;
        }[];
        vtk_files?: string[];
      }
    | null;
  if (!r) return null;
  const dets = r.detectors ?? [];
  return (
    <div className="result">
      {dets.length > 0 && (
        <table className="restable">
          <thead>
            <tr>
              <th>Cell</th>
              <th>Volume (cm³)</th>
              <th>Mass (g)</th>
              <th>Flux (1/cm²/source)</th>
              <th>Dose (MeV/g/source)</th>
            </tr>
          </thead>
          <tbody>
            {dets.map((d) => (
              <tr key={d.detector_id}>
                <td>{d.detector_name}</td>
                <td>
                  {d.region_volume_cm3?.toPrecision(4) ?? "—"}
                  {d.region_volume_rel_err != null && d.region_volume_rel_err > 0.05 && (
                    <span className="warn"> ±{(d.region_volume_rel_err * 100).toFixed(0)}%</span>
                  )}
                </td>
                <td>{d.region_mass_g?.toPrecision(4) ?? "—"}</td>
                <td>
                  {d.flux_total?.toExponential(3) ?? "—"}
                  {d.flux_total != null && countsCrossings(d) && " particles crossing/source (not per cm²)"}
                  {d.flux_total_unc != null && d.flux_total != null && d.flux_total > 0 && (
                    <span className="dim">
                      {" "}
                      ±{((d.flux_total_unc / d.flux_total) * 100).toFixed(1)}%
                    </span>
                  )}
                </td>
                <td>
                  {d.dose?.toExponential(3) ?? "—"}
                  {d.dose_unc != null && d.dose != null && d.dose > 0 && (
                    <span className="dim"> ±{((d.dose_unc / d.dose) * 100).toFixed(1)}%</span>
                  )}
                </td>
              </tr>
            ))}
          </tbody>
        </table>
      )}
      {(r.vtk_files?.length ?? 0) > 0 && (
        <div className="hint">
          Wrote {r.vtk_files!.join(", ")} — open in ParaView. Find them under the
          run folder in the Results tab.
        </div>
      )}
    </div>
  );
}
