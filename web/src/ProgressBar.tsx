// Small labelled progress bar (reuses the JobRunner progress styles). `pct === null`
// renders an indeterminate/animated bar.
export function ProgressBar({ label, pct }: { label: string; pct: number | null }) {
  return (
    <div className="progresswrap">
      <div className="progresslabel">{label}</div>
      <div className={`progressbar${pct == null ? " indeterminate" : ""}`}>
        <div
          className="progressfill"
          style={pct == null ? undefined : { width: `${Math.max(0, Math.min(100, pct))}%` }}
        />
      </div>
    </div>
  );
}
