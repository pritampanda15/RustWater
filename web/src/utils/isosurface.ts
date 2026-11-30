import * as THREE from 'three';
import type { GistGridData, IsoField } from '../types';

/**
 * 6-tetrahedron Kuhn decomposition of a unit cube (0..7) sharing the main diagonal (0->7),
 * ensuring crack-free manifold isosurfaces across neighboring voxels.
 *
 * Cube corner numbering:
 * 0:(0,0,0) 1:(1,0,0) 2:(1,1,0) 3:(0,1,0)
 * 4:(0,0,1) 5:(1,0,1) 6:(1,1,1) 7:(0,1,1)
 */
const TETRAHEDRA: readonly [number, number, number, number][] = [
  [0, 5, 1, 6],
  [0, 1, 2, 6],
  [0, 2, 3, 6],
  [0, 3, 7, 6],
  [0, 7, 4, 6],
  [0, 4, 5, 6],
];

const CORNER_OFFSETS: readonly [number, number, number][] = [
  [0, 0, 0],
  [1, 0, 0],
  [1, 1, 0],
  [0, 1, 0],
  [0, 0, 1],
  [1, 0, 1],
  [1, 1, 1],
  [0, 1, 1],
];

/**
 * Extract the selected scalar field array and whether we invert sign (for negative ΔG happy surfaces).
 */
export function selectScalarField(
  grid: GistGridData,
  field: IsoField
): { values: Float32Array; invert: boolean; color: number } | null {
  const n = grid.g_o.length;
  if (field === 'none' || n === 0) return null;

  if (field === 'g_o') {
    return { values: Float32Array.from(grid.g_o), invert: false, color: 0x22d3ee };
  }
  if (field === 'dg_unhappy') {
    return { values: Float32Array.from(grid.delta_g_dens), invert: false, color: 0xf43f5e };
  }
  if (field === 'dg_happy') {
    // Negate so positive threshold slider extracts negative (favorable) ΔG regions
    const out = new Float32Array(n);
    for (let i = 0; i < n; i++) out[i] = -grid.delta_g_dens[i];
    return { values: out, invert: true, color: 0x10b981 };
  }
  if (field === 'dh') {
    return { values: Float32Array.from(grid.delta_h_dens), invert: false, color: 0xf97316 };
  }
  if (field === 'neg_tds') {
    const out = new Float32Array(n);
    for (let i = 0; i < n; i++) {
      out[i] = grid.neg_tds_trans_dens[i] + grid.neg_tds_orient_dens[i];
    }
    return { values: out, invert: false, color: 0xa855f7 };
  }
  return null;
}

/**
 * Build a smooth 3D BufferGeometry isosurface from a 3D GIST voxel grid using Marching Tetrahedra.
 */
export function buildIsosurfaceGeometry(
  grid: GistGridData,
  values: Float32Array,
  isoLevel: number
): THREE.BufferGeometry {
  const [nx, ny, nz] = grid.meta.dims;
  const [ox, oy, oz] = grid.meta.origin;
  const h = grid.meta.spacing;
  const idx = (x: number, y: number, z: number) => (x * ny + y) * nz + z;

  const positions: number[] = [];

  const cVals = new Float32Array(8);
  const cPos: [number, number, number][] = [
    [0, 0, 0],
    [0, 0, 0],
    [0, 0, 0],
    [0, 0, 0],
    [0, 0, 0],
    [0, 0, 0],
    [0, 0, 0],
    [0, 0, 0],
  ];

  const interp = (
    p1: [number, number, number],
    p2: [number, number, number],
    v1: number,
    v2: number
  ): [number, number, number] => {
    const dv = v2 - v1;
    const t = Math.abs(dv) > 1e-8 ? Math.max(0, Math.min(1, (isoLevel - v1) / dv)) : 0.5;
    return [
      p1[0] + t * (p2[0] - p1[0]),
      p1[1] + t * (p2[1] - p1[1]),
      p1[2] + t * (p2[2] - p1[2]),
    ];
  };

  const pushTri = (
    a: [number, number, number],
    b: [number, number, number],
    c: [number, number, number]
  ) => {
    positions.push(a[0], a[1], a[2], b[0], b[1], b[2], c[0], c[1], c[2]);
  };

  for (let x = 0; x < nx - 1; x++) {
    const wx = ox + (x + 0.5) * h;
    for (let y = 0; y < ny - 1; y++) {
      const wy = oy + (y + 0.5) * h;
      for (let z = 0; z < nz - 1; z++) {
        // Quick reject cube if all corners are strictly below or strictly above isoLevel
        let maskCube = 0;
        for (let c = 0; c < 8; c++) {
          const [dx, dy, dz] = CORNER_OFFSETS[c];
          const v = values[idx(x + dx, y + dy, z + dz)];
          cVals[c] = v;
          if (v >= isoLevel) maskCube |= 1 << c;
        }
        if (maskCube === 0 || maskCube === 255) continue;

        const wz = oz + (z + 0.5) * h;
        for (let c = 0; c < 8; c++) {
          const [dx, dy, dz] = CORNER_OFFSETS[c];
          cPos[c][0] = wx + dx * h;
          cPos[c][1] = wy + dy * h;
          cPos[c][2] = wz + dz * h;
        }

        for (let t = 0; t < 6; t++) {
          const [i0, i1, i2, i3] = TETRAHEDRA[t];
          const v0 = cVals[i0];
          const v1 = cVals[i1];
          const v2 = cVals[i2];
          const v3 = cVals[i3];

          const inside: number[] = [];
          const outside: number[] = [];
          if (v0 >= isoLevel) inside.push(i0);
          else outside.push(i0);
          if (v1 >= isoLevel) inside.push(i1);
          else outside.push(i1);
          if (v2 >= isoLevel) inside.push(i2);
          else outside.push(i2);
          if (v3 >= isoLevel) inside.push(i3);
          else outside.push(i3);

          if (inside.length === 0 || inside.length === 4) continue;

          if (inside.length === 1) {
            const a = inside[0];
            const [b, c, d] = outside;
            const p0 = interp(cPos[a], cPos[b], cVals[a], cVals[b]);
            const p1 = interp(cPos[a], cPos[c], cVals[a], cVals[c]);
            const p2 = interp(cPos[a], cPos[d], cVals[a], cVals[d]);
            pushTri(p0, p1, p2);
          } else if (inside.length === 3) {
            const a = outside[0];
            const [b, c, d] = inside;
            const p0 = interp(cPos[a], cPos[b], cVals[a], cVals[b]);
            const p1 = interp(cPos[a], cPos[c], cVals[a], cVals[c]);
            const p2 = interp(cPos[a], cPos[d], cVals[a], cVals[d]);
            pushTri(p0, p2, p1);
          } else {
            // 2 inside, 2 outside -> quad split into 2 triangles
            const [a, b] = inside;
            const [c, d] = outside;
            const pac = interp(cPos[a], cPos[c], cVals[a], cVals[c]);
            const pad = interp(cPos[a], cPos[d], cVals[a], cVals[d]);
            const pbc = interp(cPos[b], cPos[c], cVals[b], cVals[c]);
            const pbd = interp(cPos[b], cPos[d], cVals[b], cVals[d]);
            pushTri(pac, pad, pbd);
            pushTri(pac, pbd, pbc);
          }
        }
      }
    }
  }

  const geom = new THREE.BufferGeometry();
  geom.setAttribute('position', new THREE.Float32BufferAttribute(positions, 3));
  geom.computeVertexNormals();
  return geom;
}
