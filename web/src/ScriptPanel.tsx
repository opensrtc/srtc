// The Script panel: paste a Python script, run it on the machine SRTC is
// installed on, read what it prints and collect the files it writes.
//
// It is the Python package (docs/python) behind a text box. The server sets the
// script up so `import srtc` finds this viewer's engine and physics library; the
// model open in the viewer can be handed over as a deck file.
import { lazy, Suspense, useCallback, useEffect, useRef, useState } from "react";
import {
  cancelJob,
  getScriptApi,
  fileDownloadUrl,
  getJobWithLog,
  getScriptStatus,
  listFiles,
  startScript,
  type FileEntry,
  type JobSnapshot,
  type ScriptStatus,
} from "./api";
import { formatBytes, imageType, STARTER_SCRIPT } from "./scriptConsole";
import type { PackageApi, SessionNames } from "./scriptComplete";

// The editor brings CodeMirror with it, which only this panel needs.
const ScriptEditor = lazy(() => import("./ScriptEditor"));

const NO_API: PackageApi = { members: {} };
import { usePersisted } from "./usePersisted";

/** How much of the end of a script's output to ask for. */
const LOG_BYTES = 200_000;

interface Props {
  /** The open model as deck text, or null when there is none. Asked for only
   *  when a run starts, so an edit made a moment ago is in it. */
  currentDeck: () => Promise<string | null>;
  /** Whether there is a model to hand over at all. */
  hasModel: boolean;
  /** Names from the viewer's session that the editor offers inside quotes. */
  names: SessionNames;
}

interface Run {
  jobId: string;
  /** The script's folder, relative to the user's files. */
  dir: string;
}

/** One picture a script wrote, fetched so it can be shown without navigating. */
function Picture({ entry }: { entry: FileEntry }) {
  const [url, setUrl] = useState<string | null>(null);
  useEffect(() => {
    let made: string | null = null;
    let live = true;
    fetch(fileDownloadUrl(entry.path))
      .then((r) => (r.ok ? r.blob() : Promise.reject(new Error(String(r.status)))))
      .then((b) => {
        if (!live) return;
        made = URL.createObjectURL(new Blob([b], { type: imageType(entry.name) ?? undefined }));
        setUrl(made);
      })
      .catch(() => undefined);
    return () => {
      live = false;
      if (made) URL.revokeObjectURL(made);
    };
  }, [entry.path, entry.name, entry.modified_unix]);
  if (!url) return null;
  return (
    <figure className="script-picture">
      <img src={url} alt={entry.name} />
      <figcaption>{entry.name}</figcaption>
    </figure>
  );
}

export function ScriptPanel({ currentDeck, hasModel, names }: Props) {
  const [status, setStatus] = useState<ScriptStatus | null>(null);
  const [statusError, setStatusError] = useState<string | null>(null);
  const [code, setCode] = usePersisted("srtc.script.code", STARTER_SCRIPT);
  const [withModel, setWithModel] = usePersisted("srtc.script.withModel", false);
  // The run is remembered by id, so a reload picks the same job up again.
  const [run, setRun] = usePersisted<Run | null>("srtc.script.run", null);
  const [job, setJob] = useState<JobSnapshot | null>(null);
  const [files, setFiles] = useState<FileEntry[]>([]);
  const [error, setError] = useState<string | null>(null);
  const [starting, setStarting] = useState(false);
  const [stopping, setStopping] = useState(false);
  const [api, setApi] = useState<PackageApi>(NO_API);
  const output = useRef<HTMLPreElement>(null);
  const fileInput = useRef<HTMLInputElement>(null);

  useEffect(() => {
    getScriptStatus()
      .then((st) => {
        setStatus(st);
        // What the editor completes from. Without it the editor still works.
        if (st.available) getScriptApi().then(setApi).catch(() => undefined);
      })
      .catch((e) => setStatusError(e instanceof Error ? e.message : String(e)));
  }, []);

  // Follow the run: its output while it runs, its files as they appear.
  useEffect(() => {
    if (!run) {
      setJob(null);
      setFiles([]);
      return;
    }
    let live = true;
    let timer: number | undefined;
    const tick = async () => {
      let snap: JobSnapshot | null = null;
      try {
        snap = await getJobWithLog(run.jobId, LOG_BYTES);
      } catch {
        // The server restarted and no longer knows the job. Its folder is still
        // there, so keep showing the files.
      }
      const listed = await listFiles(run.dir).catch(() => [] as FileEntry[]);
      if (!live) return;
      setJob(snap);
      setFiles(listed);
      if (snap?.status === "running") timer = window.setTimeout(tick, 1000);
      else setStopping(false);
    };
    tick();
    return () => {
      live = false;
      if (timer !== undefined) window.clearTimeout(timer);
    };
  }, [run]);

  // Keep the newest output in view, unless the reader has scrolled up to look.
  const pinned = useRef(true);
  useEffect(() => {
    const el = output.current;
    if (el && pinned.current) el.scrollTop = el.scrollHeight;
  }, [job?.log_tail]);

  const running = job?.status === "running";
  const available = status?.available === true;

  const start = useCallback(async () => {
    if (starting || running || !available) return;
    setError(null);
    setStarting(true);
    try {
      const deck = withModel && hasModel ? await currentDeck() : null;
      const started = await startScript(code, deck ?? undefined);
      pinned.current = true;
      setRun({ jobId: started.job_id, dir: started.dir });
    } catch (e) {
      setError(e instanceof Error ? e.message : String(e));
    } finally {
      setStarting(false);
    }
  }, [starting, running, available, withModel, hasModel, currentDeck, code, setRun]);

  const stop = useCallback(async () => {
    if (!run) return;
    setStopping(true);
    try {
      await cancelJob(run.jobId);
    } catch (e) {
      setStopping(false);
      setError(e instanceof Error ? e.message : String(e));
    }
  }, [run]);

  const openFile = async (file: File | undefined) => {
    if (!file) return;
    setCode(await file.text());
    if (fileInput.current) fileInput.current.value = "";
  };

  if (statusError) return <div className="script-panel"><p className="error">{statusError}</p></div>;
  if (!status) return <div className="script-panel"><p className="script-muted">Checking for Python…</p></div>;
  if (!status.available) {
    return (
      <div className="script-panel">
        <p className="script-unavailable">{status.reason}</p>
      </div>
    );
  }

  const outputFiles = files.filter((f) => f.name !== "script.py");
  const pictures = outputFiles.filter((f) => f.kind === "file" && imageType(f.name));

  return (
    <div className="script-panel">
      <p className="script-muted script-intro">
        Python, run on the machine SRTC is installed on with the <code>srtc</code> package
        {status.package_version ? ` ${status.package_version}` : ""} ({status.python_version}). A script can do
        whatever you could do at a terminal there.
      </p>
      {status.package_problem && <p className="script-unavailable">{status.package_problem}</p>}

      <Suspense fallback={<div className="script-editor script-muted">Loading the editor…</div>}>
        <ScriptEditor value={code} onChange={setCode} onRun={start} api={api} names={names} />
      </Suspense>
      <p className="script-muted script-hint">
        Ctrl+Space lists what fits: after <code>srtc.</code> or a variable made from it, inside a call's brackets, and
        inside quotes for materials and the open model's detectors and parts.
      </p>

      <div className="script-actions">
        <button
          className="btn script-run"
          onClick={start}
          disabled={starting || running || !code.trim()}
          title="Run the script (Ctrl+Enter)"
        >
          {running ? "Running…" : starting ? "Starting…" : "Run"}
        </button>
        <button className="btn danger" onClick={stop} disabled={!running || stopping}>
          {stopping ? "Stopping…" : "Stop"}
        </button>
        <span className="script-spacer" />
        <button className="btn" onClick={() => fileInput.current?.click()} title="Replace the text with a .py file">
          Open file…
        </button>
        <button
          className="btn"
          onClick={() => {
            if (code.trim() === "" || code === STARTER_SCRIPT || window.confirm("Replace the script with the example?"))
              setCode(STARTER_SCRIPT);
          }}
        >
          Example
        </button>
        <input
          ref={fileInput}
          type="file"
          accept=".py,text/x-python,text/plain"
          hidden
          onChange={(e) => openFile(e.target.files?.[0])}
        />
      </div>

      <label
        className="script-model"
        title={
          hasModel
            ? "Writes the model open in the viewer beside the script as model.deck. Its path is in os.environ['SRTC_VIEWER_DECK']."
            : "There is no model open in the viewer."
        }
      >
        <input
          type="checkbox"
          checked={withModel && hasModel}
          disabled={!hasModel}
          onChange={(e) => setWithModel(e.target.checked)}
        />
        include the open model (<code>model.deck</code>)
      </label>

      {error && <p className="error">{error}</p>}

      {run && (
        <>
          <div className="script-output-head">
            <span>
              Output
              {job && (
                <span className={`script-state ${job.status}`}>
                  {job.status === "running"
                    ? "running"
                    : job.status === "done"
                      ? "finished"
                      : job.error?.startsWith("stopped")
                        ? "stopped"
                        : "failed"}
                </span>
              )}
            </span>
            <span className="script-muted" title="The script's folder, under your files">
              {run.dir}
            </span>
          </div>
          <pre
            ref={output}
            className="script-output"
            onScroll={(e) => {
              const el = e.currentTarget;
              pinned.current = el.scrollHeight - el.scrollTop - el.clientHeight < 24;
            }}
          >
            {job ? job.log_tail || (running ? "(no output yet)" : "(no output)") : "The server no longer has this run's output; its files are below."}
          </pre>

          {outputFiles.length > 0 && (
            <div className="script-files">
              <div className="script-output-head">
                <span>Files</span>
              </div>
              <ul>
                {outputFiles.map((f) => (
                  <li key={f.path}>
                    {f.kind === "file" ? (
                      <a href={fileDownloadUrl(f.path)} download={f.name}>
                        {f.name}
                      </a>
                    ) : (
                      <span title="A folder; open it from the server's files">{f.name}/</span>
                    )}
                    {f.kind === "file" && <span className="script-muted">{formatBytes(f.bytes)}</span>}
                  </li>
                ))}
              </ul>
              {pictures.map((f) => (
                <Picture key={f.path} entry={f} />
              ))}
            </div>
          )}
        </>
      )}
    </div>
  );
}
