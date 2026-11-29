import type { DetectorView, RegionView } from "./api";
import { ChainRow, TransformChain } from "./TransformChain";
import type { V3 } from "./transform";

interface Props {
  region: RegionView | null;
  detector: DetectorView | null;
  /// True while the right dock is open — shifts the panel left so it never
  /// covers the dock's run buttons (both sit bottom-right otherwise).
  shifted?: boolean;
  /// Root→selection transform chain, one row per assembly level. Empty when the
  /// selection is not a viewer-owned shape (a deck cell has no tree node).
  chain?: ChainRow[];
  /// A selected detector's offset within the last chain row's frame.
  detectorLocal?: V3;
  onTranslate?: (id: string, t: V3) => void;
  onRotate?: (id: string, r: V3) => void;
  onDetectorLocal?: (t: V3) => void;
}

function Row({ k, v }: { k: string; v: string }) {
  return (
    <div className="info-row">
      <span className="k">{k}</span>
      <span className="v">{v}</span>
    </div>
  );
}

// Bottom-right details for the current selection.
export function InfoPanel({
  region,
  detector,
  shifted,
  chain,
  detectorLocal,
  onTranslate,
  onRotate,
  onDetectorLocal,
}: Props) {
  const cls = `overlay info-panel${shifted ? " info-panel-shifted" : ""}`;
  if (detector) {
    return (
      <div className={cls}>
        <h3>Detector</h3>
        <Row k="id" v={String(detector.id)} />
        <Row k="name" v={detector.name} />
        <Row k="kind" v={detector.kind} />
        {detector.kind === "point" && (
          <Row k="position" v={detector.position.map((c) => c.toFixed(2)).join(", ")} />
        )}
        {detector.kind === "surface" && <Row k="surface" v={String(detector.surface_id)} />}
        {detector.kind === "volume" && <Row k="region" v={String(detector.region_id)} />}
        {chain && chain.length > 0 && (
          <TransformChain
            rows={chain}
            detectorLocal={detectorLocal}
            onTranslate={onTranslate}
            onRotate={onRotate}
            onDetectorLocal={onDetectorLocal}
          />
        )}
      </div>
    );
  }
  if (region) {
    return (
      <div className={cls}>
        <h3>{region.cell !== null ? `Cell ${region.cell}` : region.name}</h3>
        <Row k="region id" v={String(region.id)} />
        <Row k="material" v={region.material_name} />
        <Row k="density" v={`${region.density_g_cm3.toFixed(4)} g/cm³`} />
        {region.is_void && <Row k="type" v="void" />}
        {chain && chain.length > 0 && (
          <TransformChain rows={chain} onTranslate={onTranslate} onRotate={onRotate} />
        )}
      </div>
    );
  }
  return (
    <div className={cls}>
      <h3>No selection</h3>
      <div className="info-row">
        <span className="k">Click a cell or detector.</span>
      </div>
    </div>
  );
}
