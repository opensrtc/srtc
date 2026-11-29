import { ReactNode, useState } from "react";

interface Props {
  title: string;
  className?: string;
  defaultOpen?: boolean;
  children: ReactNode;
}

// A side-panel wrapper with a clickable header that minimizes/expands its body,
// so the user can collapse menus they're done with while setting up a run.
export function CollapsibleSection({ title, className, defaultOpen = true, children }: Props) {
  const [open, setOpen] = useState(defaultOpen);
  return (
    <div className={`collapsible ${className ?? ""}`}>
      <div className="collapsible-head" onClick={() => setOpen((o) => !o)}>
        <span className="collapse-chevron">{open ? "▾" : "▸"}</span>
        <span className="builder-head collapse-title">{title}</span>
      </div>
      {open && <div className="collapsible-body">{children}</div>}
    </div>
  );
}
