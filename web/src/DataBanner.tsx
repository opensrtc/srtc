import { useCallback, useEffect, useState } from "react";
import {
  getDataStatus,
  startDataRebuild,
  waitForJob,
  type DataLayerStatus,
  type DataStatus,
  type HealthInfo,
} from "./api";

interface Props {
  info: HealthInfo;
  /** Re-poll /api/health after a rebuild, so the banner clears itself. */
  onRefresh: () => void;
}

/**
 * What to do about a physics library this build has disowned.
 *
 * The old banner said only that there was a mismatch, and left the reader with a
 * directory-level digest and no next step. Two things it could not say, both of
 * which decide the next step:
 *
 *  - **Which layer.** A library holds two independently-built halves, and they
 *    block different work: `pointwise` stops 1D forward runs, `multigroup` stops
 *    3D forward and adjoint. Rebuilding the wrong one leaves the run blocked.
 *  - **Whether this server can fix it.** A deployed runtime image has the
 *    libraries but not the source checkout the synthesis reads, so a rebuild
 *    there cannot succeed; the remedy is on the host, followed by a volume
 *    reload. Offering a button that always fails is worse than saying so.
 *
 * `/api/data/status` answers both, and this offers exactly the action that can
 * work.
 */
export function DataBanner({ info, onRefresh }: Props) {
  const [status, setStatus] = useState<DataStatus | null>(null);
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [progress, setProgress] = useState<string | null>(null);

  // Two independent reasons to refuse a run, and the second is invisible to the
  // aggregate: a library can carry the right version stamp and no longer be the
  // data that stamp describes. `data_status` stays "current" for that, so the
  // banner has to look at the layers itself or the user meets the refusal as a
  // 409 on their first job with nothing on screen explaining it.
  const drifted = (info.data_layers ?? []).filter((l) => l.content === "mismatch");
  const versionBad = info.data_status === "stale" || info.data_status === "unstamped";
  const blocked = versionBad || drifted.length > 0;

  useEffect(() => {
    if (!blocked) return;
    let cancelled = false;
    getDataStatus()
      .then((s) => !cancelled && setStatus(s))
      // A failed probe only costs the rebuild button; the banner still explains
      // the mismatch from what /api/health already carries.
      .catch(() => undefined);
    return () => {
      cancelled = true;
    };
  }, [blocked, info.data_version]);

  const rebuild = useCallback(async () => {
    setBusy(true);
    setError(null);
    setProgress("starting…");
    try {
      const { job_id } = await startDataRebuild();
      setProgress("rebuilding cross-section tables — this can take several minutes");
      // Generous: a stale stamp makes build-multigroup decline to reuse the
      // existing tables and rebuild every material in the file, which on a
      // full library is tens of minutes rather than the ~30 s an incremental
      // single-material add takes.
      await waitForJob(job_id, { intervalMs: 2000, timeoutMs: 3 * 3600_000 });
      setProgress(null);
      onRefresh();
      setStatus(await getDataStatus());
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
      setProgress(null);
    } finally {
      setBusy(false);
    }
  }, [onRefresh]);

  if (!blocked) return null;

  // Layers actually holding the run back. Falls back to the whole list when the
  // server is older than per-layer reporting.
  const bad: DataLayerStatus[] = (info.data_layers ?? status?.layers ?? []).filter(
    (l) => l.status === "stale" || l.status === "unstamped" || l.content === "mismatch",
  );
  const canRebuild = status?.can_rebuild === true && status?.data_dir_writable !== false;
  const pointwiseBad = bad.some((l) => l.layer === "pointwise");

  return (
    <div className="overlay data-banner">
      <div>
        <strong>
          {!versionBad
            ? "Physics data changed after it was stamped."
            : info.data_status === "unstamped"
              ? "Physics data provenance unknown."
              : "Physics data mismatch."}
        </strong>{" "}
        {!versionBad ? (
          <>
            The libraries carry the version this build expects (
            <code>{info.data_version_expected}</code>), but their files no longer hash to
            the digest recorded beside them — so the stamp describes data this directory
            no longer holds. A partial or interrupted rebuild leaves exactly this.
          </>
        ) : info.data_status === "unstamped" ? (
          <>
            The cross-section libraries carry no version stamp, so there is no way to tell
            whether they match this build (which expects{" "}
            <code>{info.data_version_expected}</code>).
          </>
        ) : (
          <>
            The libraries were built from cross-section sources{" "}
            <code>{info.data_version}</code>; this server expects{" "}
            <code>{info.data_version_expected}</code>.
          </>
        )}{" "}
        Transport runs are refused until this is fixed; geometry editing, STEP import and
        deck authoring are unaffected.
      </div>

      {bad.length > 0 && (
        <ul className="data-banner-layers">
          {bad.map((l) => (
            <li key={l.layer}>
              <b>{l.layer}</b>
              {l.content === "mismatch" && l.status === "current"
                ? " — right version, wrong bytes; blocks "
                : " — blocks "}
              {l.read_by}
              <div className="k">
                <code>{l.rebuild_command}</code>
              </div>
            </li>
          ))}
        </ul>
      )}

      {canRebuild && !pointwiseBad ? (
        <div className="data-banner-actions">
          <button onClick={() => void rebuild()} disabled={busy}>
            {busy ? "Rebuilding…" : "Rebuild now"}
          </button>
          {progress && <span className="k">{progress}</span>}
        </div>
      ) : (
        <div className="k data-banner-actions">
          {pointwiseBad && canRebuild
            ? "The pointwise layer is evaluated from the raw ENDF/JENDL store, so rebuild it from a source checkout with the command above."
            : status?.cannot_rebuild_reason
              ? `This server cannot rebuild in place: ${status.cannot_rebuild_reason}.`
              : status?.data_dir_writable === false
                ? "This server cannot rebuild in place: its data volume is mounted read-only."
                : "This server cannot rebuild in place — a deployed image carries the libraries but not the source checkout and raw ENDF store a build reads."}{" "}
          Run the command(s) above on the host, then reload this deployment's volume with{" "}
          <code>docker compose --profile init up data-init</code>.
        </div>
      )}

      {error && <div className="save-err">{error}</div>}
    </div>
  );
}
