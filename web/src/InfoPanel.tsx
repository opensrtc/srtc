import type { DetectorView, RegionView } from "./api";
import { ChainRow, TransformChain } from "./TransformChain";
import type { V3 } from "./transform";
import { isNonConforming, OUTCOME_HINT, type PartInfo } from "./partFilter";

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
  /// What the CAD import recorded for the selected region's part, if it is one.
  part?: PartInfo | null;
  /// The selected part's own name in the tree, when it differs from the region's.
  partLabel?: string;
}

function Row({ k, v }: { k: string; v: string }) {
  return (
    <div className="info-row">
      <span className="k">{k}</span>
      <span className="v">{v}</span>
    </div>
  );
}

const formatMass = (g: number) => (g >= 1000 ? `${(g / 1000).toPrecision(4)} kg` : `${g.toPrecision(4)} g`);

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
  part,
  partLabel,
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
        <h3>{region.cell !== null ? `Cell ${region.cell}` : partLabel ?? region.name}</h3>
        <Row k="region id" v={String(region.id)} />
        {region.is_void && part ? (
          <Row k="material" v="none assigned" />
        ) : (
          <>
            <Row k="material" v={region.material_name} />
            <Row k="density" v={`${region.density_g_cm3.toFixed(4)} g/cm³`} />
            {region.is_void && <Row k="type" v="void" />}
          </>
        )}
        {part && (
          <>
            <Row k="CAD file" v={part.sourceFile} />
            <Row k="CAD part" v={`${part.partName} (${part.partId})`} />
            <Row k="import" v={`${part.outcome}${part.watertight ? ", watertight" : ", not watertight"}`} />
            <Row k="triangles" v={part.triangles.toLocaleString()} />
            <Row k="volume" v={`${part.volumeCm3.toPrecision(4)} cm³${part.watertight ? "" : " (approximate)"}`} />
            {!region.is_void && (
              <Row k="mass" v={formatMass(part.volumeCm3 * region.density_g_cm3)} />
            )}
            <Row k="instances" v={`${part.instances} in the import`} />
            {isNonConforming(part.outcome) && (
              <div className="info-warn">▲ {OUTCOME_HINT[part.outcome]}</div>
            )}
            {part.warnings.map((w, i) => (
              <div className="info-warn" key={i}>
                {w}
              </div>
            ))}
          </>
        )}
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
