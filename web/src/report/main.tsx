import { createRoot } from "react-dom/client";
import { ReportApp, ReportData } from "./ReportApp";
import "./report.css";

declare global {
  interface Window {
    // Injected by the SRTC viewer when it exports a report; the raw string token is the
    // placeholder present in the un-injected template.
    __REPORT_DATA__?: ReportData | string;
  }
}

const data = window.__REPORT_DATA__;
const root = createRoot(document.getElementById("report-root")!);
if (!data || typeof data === "string") {
  root.render(
    <div className="report">
      <p className="rhint" style={{ padding: 24 }}>
        No report data — this file is a template. Export a report from the SRTC viewer to
        populate it.
      </p>
    </div>,
  );
} else {
  root.render(<ReportApp data={data} />);
}
