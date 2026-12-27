import { useCallback, useEffect, useRef, useState } from "react";
import { getJob, startBuildMaterials } from "./api";
import { buildStage, elapsed, setMaterialGate, usedBy, type MissingMaterial, type NotBuilt } from "./materialGate";

/** A material to build: from the refusal of a run, or picked by hand. */
export interface ToBuild {
  id: number;
  name: string;
}

interface Build {
  names: string[];
  startedAt: number;
  log: string;
  status: "running" | "done" | "failed";
  error?: string;
}

/** What the dialog is waiting to answer: a refused run. */
interface Ask {
  info: NotBuilt;
  answer: (run: boolean) => void;
}

export interface MaterialBuilds {
  /** Build these now, showing the progress. */
  build: (materials: ToBuild[]) => void;
  /** Names being built. */
  building: string[];
}

/** The build of physics data, and the dialog that offers it when a run is refused
 *  for want of it. Mounted once. */
export function useMaterialGate(onBuilt: () => void): { builds: MaterialBuilds; dialog: JSX.Element | null } {
  const [ask, setAsk] = useState<Ask | null>(null);
  const [build, setBuild] = useState<Build | null>(null);
  const [open, setOpen] = useState(false);
  const [now, setNow] = useState(() => Date.now());
  const running = useRef(false);
  const askRef = useRef<Ask | null>(null);
  askRef.current = ask;
  // The run to start when the build ends, if the user asked for that.
  const thenRun = useRef<((run: boolean) => void) | null>(null);
  const onBuiltRef = useRef(onBuilt);
  onBuiltRef.current = onBuilt;

  useEffect(() => {
    setMaterialGate(
      (info) =>
        new Promise<boolean>((resolve) => {
          setAsk((prev) => {
            prev?.answer(false);
            return { info, answer: resolve };
          });
          setOpen(true);
        }),
    );
    return () => setMaterialGate(null);
  }, []);

  useEffect(() => {
    if (build?.status !== "running") return;
    const t = setInterval(() => setNow(Date.now()), 1000);
    return () => clearInterval(t);
  }, [build?.status]);

  const start = useCallback(async (materials: ToBuild[], run: ((run: boolean) => void) | null) => {
    if (running.current || materials.length === 0) return;
    running.current = true;
    thenRun.current = run;
    const names = materials.map((m) => m.name);
    setAsk(null);
    setNow(Date.now());
    setBuild({ names, startedAt: Date.now(), log: "", status: "running" });
    setOpen(true);
    let error: string | undefined;
    try {
      const id = await startBuildMaterials(materials.map((m) => m.id));
      for (;;) {
        // A build takes minutes: one lost poll is not a failed build.
        const snap = await getJob(id).catch(() => null);
        if (snap) {
          setBuild((b) => b && { ...b, log: snap.log_tail ?? "" });
          if (snap.status === "failed") throw new Error(snap.error ?? "the build failed");
          if (snap.status === "done") break;
        }
        await new Promise((r) => setTimeout(r, 1500));
      }
    } catch (e) {
      error = e instanceof Error ? e.message : String(e);
    }
    running.current = false;
    onBuiltRef.current();
    setBuild((b) => b && { ...b, status: error ? "failed" : "done", error });
    const waiting = thenRun.current;
    thenRun.current = null;
    waiting?.(!error);
    if (error) {
      setOpen(true);
      return;
    }
    // A run refused while this was going: send it again. It is refused, and
    // asked about, once more if it needs something else.
    const asked = askRef.current;
    setAsk(null);
    asked?.answer(true);
    if (waiting || asked) setOpen(false);
  }, []);

  const close = useCallback(() => {
    // The run is off; a build already going carries on.
    ask?.answer(false);
    setAsk(null);
    thenRun.current?.(false);
    thenRun.current = null;
    setOpen(false);
    setBuild((b) => (b?.status === "running" ? b : null));
  }, [ask]);

  useEffect(() => {
    if (!open) return;
    const onKey = (e: KeyboardEvent) => e.key === "Escape" && close();
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, [open, close]);

  const builds: MaterialBuilds = {
    build: (materials) => void start(materials, null),
    building: build?.status === "running" ? build.names : [],
  };

  if (!open) {
    const dialog = build ? (
      <div className="overlay preparing-materials">
        {build.status === "running" && <span className="spinner-dot" />}
        <span>
          {build.status === "running"
            ? `Building physics data for ${build.names.join(", ")} (${elapsed(now - build.startedAt)})`
            : `Physics data built for ${build.names.join(", ")}.`}
        </span>
        {build.status === "running" ? (
          <button className="mini" onClick={() => setOpen(true)}>
            show
          </button>
        ) : (
          <button className="rm" title="dismiss" onClick={() => setBuild(null)}>
            ✕
          </button>
        )}
      </div>
    ) : null;
    return { builds, dialog };
  }

  const busy = build?.status === "running";
  const title = ask
    ? ask.info.missing.length > 1
      ? `${ask.info.missing.length} materials need physics data before this run`
      : `${ask.info.missing[0].name} needs physics data before this run`
    : busy
      ? "Building physics data"
      : build?.status === "failed"
        ? "The build failed"
        : "Physics data built";

  const dialog = (
    <div className="matbuilder-overlay" onMouseDown={(e) => e.target === e.currentTarget && !busy && close()}>
      <div className="matbuilder material-gate" role="dialog" aria-modal="true" aria-label={title}>
        <div className="popup-head">
          <span className="popup-title">{title}</span>
          <button className="rm" title={busy ? "hide; the build carries on" : "close"} onClick={close}>
            ✕
          </button>
        </div>
        {ask ? (
          <AskBody
            info={ask.info}
            otherBuild={busy ? build!.names : null}
            onCancel={close}
            onBuild={(run) => {
              const { info, answer } = ask;
              if (!run) answer(false);
              void start(info.missing, run ? answer : null);
            }}
          />
        ) : build ? (
          <>
            <div className="material-gate-list">{build.names.join(", ")}</div>
            {busy && (
              <div className="material-gate-progress">
                <span className="spinner-dot" />
                <span className="material-gate-stage">{buildStage(build.log)}</span>
                <span className="k">{elapsed(now - build.startedAt)}</span>
              </div>
            )}
            {build.error && <div className="matbuilder-error">{build.error}</div>}
            {build.log && (
              <details open={build.status === "failed"}>
                <summary>log</summary>
                <pre className="material-gate-log">{build.log}</pre>
              </details>
            )}
            <div className="material-gate-actions">
              {busy && (
                <span className="rayhint">
                  {thenRun.current ? "The run starts when the build is done." : "Runs that need it have to wait."}
                </span>
              )}
              <button onClick={close}>
                {busy ? (thenRun.current ? "Cancel the run, keep building" : "Hide") : "Close"}
              </button>
            </div>
          </>
        ) : null}
      </div>
    </div>
  );
  return { builds, dialog };
}

function AskBody({
  info,
  otherBuild,
  onBuild,
  onCancel,
}: {
  info: NotBuilt;
  otherBuild: string[] | null;
  onBuild: (run: boolean) => void;
  onCancel: () => void;
}) {
  return (
    <>
      <ul className="material-gate-list">
        {info.missing.map((m) => (
          <MissingRow key={m.id} material={m} />
        ))}
      </ul>
      {info.can_build ? (
        <p className="rayhint">
          Building usually takes several minutes for each material. It is done once: the data is added
          to this server's physics library, for every later run.
        </p>
      ) : (
        <div className="dosewarning">
          This server cannot build it: {info.cannot_build_reason ?? "no nuclear data here"}. On a machine
          with the source checkout and the raw nuclear data, run
          <pre className="material-gate-log">{info.command}</pre>
          then reload this server's library (in a Docker install,{" "}
          <code>docker compose --profile init up data-init</code>).
        </div>
      )}
      {otherBuild && (
        <div className="rayhint">A build of {otherBuild.join(", ")} is running. When it is done this run is tried again by itself.</div>
      )}
      <div className="material-gate-actions">
        <button onClick={onCancel}>{info.can_build ? "Cancel" : "Close"}</button>
        {info.can_build && (
          <>
            <button disabled={otherBuild !== null} onClick={() => onBuild(false)}>
              Build only
            </button>
            <button className="main" autoFocus disabled={otherBuild !== null} onClick={() => onBuild(true)}>
              Build and run
            </button>
          </>
        )}
      </div>
    </>
  );
}

function MissingRow({ material: m }: { material: MissingMaterial }) {
  return (
    <li>
      <b>{m.name}</b> <span className="k">used by {usedBy(m.used_by)}</span>
      {m.reason === "changed" && (
        <div className="rayhint">The library's data is for another density or composition of this material.</div>
      )}
    </li>
  );
}
