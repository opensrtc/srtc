// Rigid-transform math shared by the geometry tree and the transform-chain UI.
//
// The Euler convention here is not a free choice: it must match
// `rotated_box_surface` in crates/viewer-server/src/shapes.rs and
// `euler_xyz_rows` in crates/geometry/src/mesh_io.rs, because the same three
// numbers travel from this file into a BOX macrobody or a MESH `rotate=` card.
// Degrees, about the FIXED world axes, applied X → Y → Z, i.e. R = Rz · Ry · Rx.

export type V3 = [number, number, number];
/// Row-major 3×3: [r00 r01 r02 r10 r11 r12 r20 r21 r22].
export type Mat3 = [number, number, number, number, number, number, number, number, number];

export const IDENTITY: Mat3 = [1, 0, 0, 0, 1, 0, 0, 0, 1];

/// True when a rotation triple is absent or all-zero — the case every project
/// saved before rotations existed is in, and the one that must stay on the
/// exact arithmetic path it always used.
export function isNoRotation(deg?: V3 | null): boolean {
  return !deg || (deg[0] === 0 && deg[1] === 0 && deg[2] === 0);
}

export function eulerToMat(deg: V3): Mat3 {
  const [rx, ry, rz] = [deg[0], deg[1], deg[2]].map((d) => (d * Math.PI) / 180);
  const [sx, cx] = [Math.sin(rx), Math.cos(rx)];
  const [sy, cy] = [Math.sin(ry), Math.cos(ry)];
  const [sz, cz] = [Math.sin(rz), Math.cos(rz)];
  return [
    cz * cy, cz * sy * sx - sz * cx, cz * sy * cx + sz * sx,
    sz * cy, sz * sy * sx + cz * cx, sz * sy * cx - cz * sx,
    -sy,     cy * sx,                cy * cx,
  ];
}

/// Inverse of `eulerToMat`. At gimbal lock (|sin ry| = 1) the X and Z rotations
/// act about the same axis, so the split between them is arbitrary; z is pinned
/// to 0 and the whole rotation folded into x. The matrix still round-trips.
export function matToEuler(m: Mat3): V3 {
  const deg = (r: number) => (r * 180) / Math.PI;
  const sy = -m[6];
  const clamped = Math.min(1, Math.max(-1, sy));
  const ry = Math.asin(clamped);
  if (Math.abs(clamped) < 1 - 1e-9) {
    return [deg(Math.atan2(m[7], m[8])), deg(ry), deg(Math.atan2(m[3], m[0]))];
  }
  return [deg(Math.atan2(-m[5], m[4])), deg(ry), 0];
}

export function matMul(a: Mat3, b: Mat3): Mat3 {
  const out = new Array(9).fill(0) as Mat3;
  for (let i = 0; i < 3; i++) {
    for (let j = 0; j < 3; j++) {
      out[i * 3 + j] = a[i * 3] * b[j] + a[i * 3 + 1] * b[3 + j] + a[i * 3 + 2] * b[6 + j];
    }
  }
  return out;
}

export function matApply(m: Mat3, v: V3): V3 {
  return [
    m[0] * v[0] + m[1] * v[1] + m[2] * v[2],
    m[3] * v[0] + m[4] * v[1] + m[5] * v[2],
    m[6] * v[0] + m[7] * v[1] + m[8] * v[2],
  ];
}

/// A rigid placement `p_parent = rot · p_child + trans`.
///
/// `rot === null` means "no rotation" and is deliberately distinct from an
/// identity matrix: it marks the branch where translations simply add, so a
/// tree with no rotations anywhere produces bit-identical results to the
/// pre-rotation implementation instead of results that merely round to it.
export interface Frame {
  rot: Mat3 | null;
  trans: V3;
}

export const IDENTITY_FRAME: Frame = { rot: null, trans: [0, 0, 0] };

export function composeFrame(parent: Frame, child: Frame): Frame {
  if (!parent.rot) {
    return {
      rot: child.rot,
      trans: [
        parent.trans[0] + child.trans[0],
        parent.trans[1] + child.trans[1],
        parent.trans[2] + child.trans[2],
      ],
    };
  }
  const t = matApply(parent.rot, child.trans);
  return {
    rot: child.rot ? matMul(parent.rot, child.rot) : parent.rot,
    trans: [t[0] + parent.trans[0], t[1] + parent.trans[1], t[2] + parent.trans[2]],
  };
}

/// Map a point through a frame.
export function applyFrame(f: Frame, p: V3): V3 {
  const r = f.rot ? matApply(f.rot, p) : p;
  return [r[0] + f.trans[0], r[1] + f.trans[1], r[2] + f.trans[2]];
}

/// Map a direction through a frame (rotation only — no translation).
export function applyFrameDir(f: Frame, d: V3): V3 {
  return f.rot ? matApply(f.rot, d) : d;
}

/// Compose a frame's rotation onto a shape's own Euler rotation, returning the
/// Euler triple to store. `undefined` when the result is no rotation at all, so
/// shapes stay free of redundant zero-rotation fields.
export function composeEuler(f: Frame, own?: V3 | null): V3 | undefined {
  if (!f.rot) return isNoRotation(own) ? undefined : (own as V3);
  const combined = isNoRotation(own) ? f.rot : matMul(f.rot, eulerToMat(own as V3));
  const euler = matToEuler(combined);
  return isNoRotation(euler) ? undefined : euler;
}

/// Row-major 3×4 (the wire format for a placed STEP instance) → Frame.
export function frameFrom3x4(m: number[]): Frame {
  return {
    rot: [m[0], m[1], m[2], m[4], m[5], m[6], m[8], m[9], m[10]],
    trans: [m[3], m[7], m[11]],
  };
}
