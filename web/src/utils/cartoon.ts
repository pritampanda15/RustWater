import * as THREE from 'three';
import type { SoluteRenderAtom } from '../types';

type SecStruct = 'H' | 'E' | 'C';

interface ResidueFrame {
  chain: string;
  resSeq: number;
  ca: THREE.Vector3;
  o: THREE.Vector3 | null;
  ss: SecStruct;
}

const COLOR_HELIX = new THREE.Color('#38bdf8'); // luminous cyan-blue
const COLOR_SHEET = new THREE.Color('#818cf8'); // crisp indigo-violet
const COLOR_COIL = new THREE.Color('#64748b');  // muted slate

/**
 * Build a single merged, vertex-colored PyMOL/ChimeraX-style protein Cartoon BufferGeometry
 * featuring flat helical ribbons, beta-strand ribbons with arrowheads, and smooth coil tubes.
 */
export function buildProteinCartoonGeometry(
  soluteAtoms: SoluteRenderAtom[]
): THREE.BufferGeometry | null {
  // 1) Group CA and backbone O atoms by (chain_id, res_seq)
  const resMap = new Map<string, { chain: string; resSeq: number; ca?: THREE.Vector3; o?: THREE.Vector3 }>();
  for (const a of soluteAtoms) {
    if (a.name !== 'CA' && a.name !== 'O') continue;
    const key = `${a.chain_id}:${a.res_seq}`;
    let entry = resMap.get(key);
    if (!entry) {
      entry = { chain: a.chain_id, resSeq: a.res_seq };
      resMap.set(key, entry);
    }
    if (a.name === 'CA') {
      entry.ca = new THREE.Vector3(a.pos[0], a.pos[1], a.pos[2]);
    } else if (a.name === 'O') {
      entry.o = new THREE.Vector3(a.pos[0], a.pos[1], a.pos[2]);
    }
  }

  // Sort by chain then residue number
  const allRes: ResidueFrame[] = Array.from(resMap.values())
    .filter((r): r is { chain: string; resSeq: number; ca: THREE.Vector3; o?: THREE.Vector3 } => !!r.ca)
    .sort((a, b) => (a.chain === b.chain ? a.resSeq - b.resSeq : a.chain.localeCompare(b.chain)))
    .map((r) => ({
      chain: r.chain,
      resSeq: r.resSeq,
      ca: r.ca,
      o: r.o ?? null,
      ss: 'C' as SecStruct,
    }));

  if (allRes.length < 2) return null;

  // 2) Split into contiguous polypeptide segments (chain break if CA-CA > 4.6 Å or seq gap > 2)
  const segments: ResidueFrame[][] = [];
  let cur: ResidueFrame[] = [allRes[0]];
  for (let i = 1; i < allRes.length; i++) {
    const prev = allRes[i - 1];
    const curr = allRes[i];
    if (
      curr.chain === prev.chain &&
      curr.resSeq - prev.resSeq <= 2 &&
      curr.ca.distanceTo(prev.ca) <= 4.7
    ) {
      cur.push(curr);
    } else {
      if (cur.length >= 2) segments.push(cur);
      cur = [curr];
    }
  }
  if (cur.length >= 2) segments.push(cur);
  if (segments.length === 0) return null;

  // 3) Assign secondary structure (Helix 'H', Sheet 'E', Coil 'C') per segment via CA geometry (P-SEA style)
  for (const seg of segments) {
    classifySecondaryStructure(seg);
  }

  // 4) Extrude smooth ribbon cross-sections along each segment into a single merged mesh
  const positions: number[] = [];
  const colors: number[] = [];
  const indices: number[] = [];

  const profileSteps = 10; // smooth rounded-ribbon cross-section
  const subPerRes = 7;

  for (const seg of segments) {
    const nRes = seg.length;
    if (nRes < 2) continue;

    // Slight smoothing of helix CA centerline so helical ribbons look silky (like PyMOL cartoon_smooth_loops)
    const ctrlPts: THREE.Vector3[] = seg.map((r, i) => {
      if (r.ss === 'E' && i > 0 && i < nRes - 1) {
        // Pleat-flatten beta strands slightly for sleek flat arrows
        return seg[i - 1].ca
          .clone()
          .multiplyScalar(0.22)
          .add(r.ca.clone().multiplyScalar(0.56))
          .add(seg[i + 1].ca.clone().multiplyScalar(0.22));
      }
      return r.ca.clone();
    });

    const curve = new THREE.CatmullRomCurve3(ctrlPts, false, 'centripetal', 0.5);
    const totalSamples = (nRes - 1) * subPerRes;

    // Precompute per-residue guide normal vectors (perpendicular to backbone & aligned with peptide plane)
    const resGuides: THREE.Vector3[] = [];
    for (let i = 0; i < nRes; i++) {
      const tVec =
        i < nRes - 1
          ? ctrlPts[i + 1].clone().sub(ctrlPts[i]).normalize()
          : ctrlPts[i].clone().sub(ctrlPts[i - 1]).normalize();

      let guide: THREE.Vector3 | null = null;
      if (seg[i].o) {
        const co = seg[i].o!.clone().sub(seg[i].ca);
        // Project CO orthogonal to tangent
        const ortho = co.sub(tVec.clone().multiplyScalar(co.dot(tVec)));
        if (ortho.lengthSq() > 1e-4) {
          guide = ortho.normalize();
        }
      }
      if (!guide) {
        // Fallback: curvature binormal from neighbors
        if (i > 0 && i < nRes - 1) {
          const v1 = ctrlPts[i].clone().sub(ctrlPts[i - 1]);
          const v2 = ctrlPts[i + 1].clone().sub(ctrlPts[i]);
          const b = v1.cross(v2);
          if (b.lengthSq() > 1e-4) {
            guide = b.normalize();
          }
        }
      }
      if (!guide) {
        const up = Math.abs(tVec.y) < 0.9 ? new THREE.Vector3(0, 1, 0) : new THREE.Vector3(1, 0, 0);
        guide = tVec.clone().cross(up).normalize();
      }
      // Prevent 180-degree ribbon flips between adjacent residues (especially in alternating beta-strands!)
      if (i > 0 && guide.dot(resGuides[i - 1]) < 0) {
        guide.negate();
      }
      resGuides.push(guide);
    }

    const baseVertex = positions.length / 3;
    let prevNormal = resGuides[0].clone();

    for (let s = 0; s <= totalSamples; s++) {
      const u = s / totalSamples;
      const fRes = u * (nRes - 1);
      const rIdx = Math.min(nRes - 2, Math.floor(fRes));
      const frac = fRes - rIdx;

      const pos = curve.getPoint(u);
      const tangent = curve.getTangent(u).normalize();

      // Interpolate guide normal smoothly and re-orthogonalize against tangent
      const rawN = resGuides[rIdx].clone().lerp(resGuides[rIdx + 1], frac);
      if (rawN.dot(prevNormal) < 0) rawN.negate();
      const normal = rawN.sub(tangent.clone().multiplyScalar(rawN.dot(tangent)));
      if (normal.lengthSq() < 1e-6) {
        normal.copy(prevNormal);
      } else {
        normal.normalize();
      }
      prevNormal = normal.clone();
      const binormal = new THREE.Vector3().crossVectors(tangent, normal).normalize();

      // Determine secondary structure, ribbon dimensions (width, thickness), and color
      const ss0 = seg[rIdx].ss;
      const ss1 = seg[rIdx + 1].ss;
      const activeSS = frac < 0.5 ? ss0 : ss1;

      const dims0 = sectionDims(seg, rIdx, 0);
      const dims1 = sectionDims(seg, rIdx + 1, 0);
      let width: number;
      let thickness: number;

      // Special PyMOL beta-strand arrowhead flare at the C-terminal end of a sheet ('E' -> not 'E')
      const isArrowEnd =
        ss0 === 'E' && (rIdx + 1 === nRes - 1 || seg[rIdx + 1].ss !== 'E');
      if (isArrowEnd) {
        // Flare wide right at frac = 0.05 then taper linearly to a crisp tip at frac = 0.92
        const tipT = Math.min(1, frac / 0.92);
        width = 1.62 * (1 - tipT) + 0.16 * tipT;
        thickness = 0.22 * (1 - tipT) + 0.16 * tipT;
      } else {
        const smooth = frac * frac * (3 - 2 * frac);
        width = dims0.w * (1 - smooth) + dims1.w * smooth;
        thickness = dims0.t * (1 - smooth) + dims1.t * smooth;
      }

      const col0 = ssColor(ss0);
      const col1 = ssColor(ss1);
      const col = col0.clone().lerp(col1, frac);

      // Extrude rounded-ribbon ring around (pos, normal, binormal)
      for (let p = 0; p < profileSteps; p++) {
        const theta = (p / profileSteps) * Math.PI * 2;
        const ct = Math.cos(theta);
        const st = Math.sin(theta);
        // Superellipse slightly squarer for flat ribbons (H / E), circular for coils (C)
        const pow = activeSS === 'C' ? 1.0 : 0.72;
        const wOff = Math.sign(ct) * Math.pow(Math.abs(ct), pow) * (width * 0.5);
        const tOff = Math.sign(st) * Math.pow(Math.abs(st), pow) * (thickness * 0.5);

        const vx = pos.x + normal.x * wOff + binormal.x * tOff;
        const vy = pos.y + normal.y * wOff + binormal.y * tOff;
        const vz = pos.z + normal.z * wOff + binormal.z * tOff;
        positions.push(vx, vy, vz);
        colors.push(col.r, col.g, col.b);
      }
    }

    // Connect adjacent rings with triangles
    for (let s = 0; s < totalSamples; s++) {
      const r0 = baseVertex + s * profileSteps;
      const r1 = baseVertex + (s + 1) * profileSteps;
      for (let p = 0; p < profileSteps; p++) {
        const pNext = (p + 1) % profileSteps;
        const a = r0 + p;
        const b = r0 + pNext;
        const c = r1 + pNext;
        const d = r1 + p;
        indices.push(a, b, c, a, c, d);
      }
    }
  }

  if (positions.length === 0) return null;

  const geom = new THREE.BufferGeometry();
  geom.setAttribute('position', new THREE.Float32BufferAttribute(positions, 3));
  geom.setAttribute('color', new THREE.Float32BufferAttribute(colors, 3));
  geom.setIndex(indices);
  geom.computeVertexNormals();
  return geom;
}

function sectionDims(seg: ResidueFrame[], i: number, _pad: number): { w: number; t: number } {
  const ss = seg[i].ss;
  if (ss === 'H') return { w: 1.24, t: 0.24 };
  if (ss === 'E') return { w: 1.12, t: 0.20 };
  return { w: 0.28, t: 0.28 };
}

function ssColor(ss: SecStruct): THREE.Color {
  if (ss === 'H') return COLOR_HELIX;
  if (ss === 'E') return COLOR_SHEET;
  return COLOR_COIL;
}

/**
 * Fast P-SEA / CA-geometry secondary structure classifier.
 * Detects alpha-helices (H) and beta-strands (E) directly from CA coordinates with zero dependencies.
 */
function classifySecondaryStructure(seg: ResidueFrame[]) {
  const n = seg.length;
  if (n < 4) return;

  const raw: SecStruct[] = new Array(n).fill('C');

  for (let i = 0; i < n; i++) {
    const d2 = i + 2 < n ? seg[i].ca.distanceTo(seg[i + 2].ca) : 0;
    const d3 = i + 3 < n ? seg[i].ca.distanceTo(seg[i + 3].ca) : 0;
    const d4 = i + 4 < n ? seg[i].ca.distanceTo(seg[i + 4].ca) : 0;
    const dih =
      i >= 1 && i + 2 < n
        ? virtualDihedralDeg(seg[i - 1].ca, seg[i].ca, seg[i + 1].ca, seg[i + 2].ca)
        : 0;

    // Alpha-helix signature: compact i->i+3 (~5.1 Å) and i->i+4 (~6.2 Å), positive right-handed twist
    const isHelix =
      d2 >= 4.7 &&
      d2 <= 6.2 &&
      d3 >= 4.4 &&
      d3 <= 6.1 &&
      (d4 === 0 || (d4 >= 5.2 && d4 <= 7.4)) &&
      (i === 0 || (dih >= 10 && dih <= 115));

    // Beta-strand signature: extended i->i+2 (~6.5 Å) and i->i+3 (~9.7 Å)
    const isSheet = d2 >= 5.9 && d2 <= 7.5 && d3 >= 8.3 && d3 <= 11.4;

    if (isHelix) {
      raw[i] = 'H';
      if (i + 1 < n && raw[i + 1] === 'C') raw[i + 1] = 'H';
      if (i + 2 < n && raw[i + 2] === 'C') raw[i + 2] = 'H';
    } else if (isSheet && raw[i] === 'C') {
      raw[i] = 'E';
      if (i + 1 < n && raw[i + 1] === 'C') raw[i + 1] = 'E';
    }
  }

  // Smooth short isolated runs (require >= 4 for H, >= 3 for E)
  let i = 0;
  while (i < n) {
    const cur = raw[i];
    let j = i;
    while (j < n && raw[j] === cur) j++;
    const runLen = j - i;
    const keep = (cur === 'H' && runLen >= 4) || (cur === 'E' && runLen >= 3);
    for (let k = i; k < j; k++) {
      seg[k].ss = keep ? cur : 'C';
    }
    i = j;
  }
}

function virtualDihedralDeg(
  p0: THREE.Vector3,
  p1: THREE.Vector3,
  p2: THREE.Vector3,
  p3: THREE.Vector3
): number {
  const b0 = p0.clone().sub(p1);
  const b1 = p2.clone().sub(p1).normalize();
  const b2 = p3.clone().sub(p2);
  const v = b0.sub(b1.clone().multiplyScalar(b0.dot(b1)));
  const w = b2.sub(b1.clone().multiplyScalar(b2.dot(b1)));
  const x = v.dot(w);
  const y = new THREE.Vector3().crossVectors(b1, v).dot(w);
  return (Math.atan2(y, x) * 180) / Math.PI;
}
