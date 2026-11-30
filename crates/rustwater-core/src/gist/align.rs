use crate::topology::is_standard_protein_residue;
use crate::types::{Quat, Topology, Vec3};

/// 3x3 orthogonal rotation matrix.
#[derive(Debug, Clone, Copy)]
pub struct Mat3 {
    pub m: [[f64; 3]; 3],
}

impl Mat3 {
    pub const fn identity() -> Self {
        Self {
            m: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        }
    }

    #[inline]
    pub fn mul_vec(&self, v: Vec3) -> Vec3 {
        Vec3::new(
            self.m[0][0] * v.x + self.m[0][1] * v.y + self.m[0][2] * v.z,
            self.m[1][0] * v.x + self.m[1][1] * v.y + self.m[1][2] * v.z,
            self.m[2][0] * v.x + self.m[2][1] * v.y + self.m[2][2] * v.z,
        )
    }

    #[inline]
    pub fn mul_transpose_vec(&self, v: Vec3) -> Vec3 {
        Vec3::new(
            self.m[0][0] * v.x + self.m[1][0] * v.y + self.m[2][0] * v.z,
            self.m[0][1] * v.x + self.m[1][1] * v.y + self.m[2][1] * v.z,
            self.m[0][2] * v.x + self.m[1][2] * v.y + self.m[2][2] * v.z,
        )
    }

    /// Convert a unit quaternion (w, x, y, z) to its 3x3 rotation matrix.
    pub fn from_quat(q: Quat) -> Self {
        let q = q.normalize();
        let (w, x, y, z) = (q.w, q.x, q.y, q.z);
        Self {
            m: [
                [
                    1.0 - 2.0 * (y * y + z * z),
                    2.0 * (x * y - w * z),
                    2.0 * (x * z + w * y),
                ],
                [
                    2.0 * (x * y + w * z),
                    1.0 - 2.0 * (x * x + z * z),
                    2.0 * (y * z - w * x),
                ],
                [
                    2.0 * (x * z - w * y),
                    2.0 * (y * z + w * x),
                    1.0 - 2.0 * (x * x + y * y),
                ],
            ],
        }
    }
}

/// Optimal rigid-body superposition transform mapping mobile coordinates -> reference frame:
/// `p_aligned = rotation * min_image(p - mob_center) + ref_center`.
#[derive(Debug, Clone, Copy)]
pub struct RigidTransform {
    pub rotation: Mat3,
    pub mob_center: Vec3,
    pub ref_center: Vec3,
    pub rmsd: f64,
}

impl RigidTransform {
    pub fn identity(center: Vec3) -> Self {
        Self {
            rotation: Mat3::identity(),
            mob_center: center,
            ref_center: center,
            rmsd: 0.0,
        }
    }

    #[inline]
    pub fn apply_point(&self, p: Vec3, box_dims: Option<Vec3>) -> Vec3 {
        let d = p.min_image_delta(self.mob_center, box_dims);
        self.rotation.mul_vec(d) + self.ref_center
    }

    /// Map a point in the reference frame (e.g. GIST grid center) back into the current mobile frame.
    #[inline]
    pub fn inverse_point(&self, p_ref: Vec3) -> Vec3 {
        self.rotation.mul_transpose_vec(p_ref - self.ref_center) + self.mob_center
    }

    /// Transform a rigid water molecule while preserving exact intramolecular O-H1/O-H2 bond geometry.
    #[inline]
    pub fn apply_water(&self, o: Vec3, h1: Vec3, h2: Vec3, box_dims: Option<Vec3>) -> (Vec3, Vec3, Vec3) {
        let d_o = o.min_image_delta(self.mob_center, box_dims);
        let oh1 = h1.min_image_delta(o, box_dims);
        let oh2 = h2.min_image_delta(o, box_dims);

        let o_new = self.rotation.mul_vec(d_o) + self.ref_center;
        let h1_new = o_new + self.rotation.mul_vec(oh1);
        let h2_new = o_new + self.rotation.mul_vec(oh2);
        (o_new, h1_new, h2_new)
    }
}

/// Pocket backbone aligner built once from the reference topology.
pub struct PocketAligner {
    anchor_indices: Vec<usize>,
    ref_centered: Vec<Vec3>,
    ref_center: Vec3,
    seed_index: usize,
}

impl PocketAligner {
    /// Select binding-site backbone CA anchors around `pocket_center` (radius 16 Å, expanding if needed).
    /// Returns None if fewer than 4 anchor atoms exist (e.g. pure water box or tiny fragment).
    pub fn from_topology(topo: &Topology, pocket_center: Vec3) -> Option<Self> {
        let mut anchors: Vec<usize> = Vec::new();
        for &radius in &[16.0, 24.0, f64::INFINITY] {
            anchors.clear();
            for &idx in &topo.solute_indices {
                let a = &topo.atoms[idx];
                if a.name == "CA"
                    && is_standard_protein_residue(&a.res_name)
                    && a.position.dist(pocket_center) <= radius
                {
                    anchors.push(idx);
                }
            }
            if anchors.len() >= 8 {
                break;
            }
        }

        // Fallback for non-protein solutes (e.g. nucleic acids or small hosts): heavy solute atoms near pocket
        if anchors.len() < 4 {
            anchors.clear();
            for &idx in &topo.solute_indices {
                let a = &topo.atoms[idx];
                if a.element != "H" && a.position.dist(pocket_center) <= 16.0 {
                    anchors.push(idx);
                }
            }
        }

        if anchors.len() < 4 {
            return None;
        }

        // Subsample deterministically if > 240 anchors so per-frame Kabsch takes microseconds
        if anchors.len() > 240 {
            let step = (anchors.len() / 200).max(1);
            anchors = anchors.into_iter().step_by(step).collect();
        }

        let n = anchors.len() as f64;
        let mut ref_center = Vec3::zero();
        for &idx in &anchors {
            ref_center = ref_center + topo.atoms[idx].position;
        }
        ref_center = ref_center / n;

        let ref_centered: Vec<Vec3> = anchors
            .iter()
            .map(|&idx| topo.atoms[idx].position - ref_center)
            .collect();

        // Pick anchor closest to pocket_center as PBC unwrap seed
        let seed_index = *anchors
            .iter()
            .min_by(|&&a, &&b| {
                topo.atoms[a]
                    .position
                    .dist_sq(pocket_center)
                    .total_cmp(&topo.atoms[b].position.dist_sq(pocket_center))
            })
            .unwrap_or(&anchors[0]);

        Some(Self {
            anchor_indices: anchors,
            ref_centered,
            ref_center,
            seed_index,
        })
    }

    pub fn n_anchors(&self) -> usize {
        self.anchor_indices.len()
    }

    /// Compute the exact Horn/Kabsch optimal rigid-body transform aligning this frame's pocket onto reference.
    pub fn align_frame(&self, coords: &[Vec3], box_dims: Option<Vec3>) -> RigidTransform {
        let seed_pos = coords[self.seed_index];
        let n = self.anchor_indices.len();

        // 1) Unwrap all anchor atoms relative to seed_pos using PBC minimum image
        let mut mob_unwrapped = Vec::with_capacity(n);
        let mut mob_center = Vec3::zero();
        for &idx in &self.anchor_indices {
            let p = seed_pos + coords[idx].min_image_delta(seed_pos, box_dims);
            mob_center = mob_center + p;
            mob_unwrapped.push(p);
        }
        mob_center = mob_center / (n as f64);

        // 2) Cross-covariance matrix S = sum_i (p_i * q_i^T), where p = mobile centered, q = ref centered
        let mut s = [[0.0f64; 3]; 3];
        for (p_raw, &q) in mob_unwrapped.iter().zip(self.ref_centered.iter()) {
            let p = *p_raw - mob_center;
            s[0][0] += p.x * q.x;
            s[0][1] += p.x * q.y;
            s[0][2] += p.x * q.z;
            s[1][0] += p.y * q.x;
            s[1][1] += p.y * q.y;
            s[1][2] += p.y * q.z;
            s[2][0] += p.z * q.x;
            s[2][1] += p.z * q.y;
            s[2][2] += p.z * q.z;
        }

        // 3) Horn (1987) 4x4 symmetric Davenport N-matrix whose maximum eigenvector is the optimal unit quaternion
        let (sxx, sxy, sxz) = (s[0][0], s[0][1], s[0][2]);
        let (syx, syy, syz) = (s[1][0], s[1][1], s[1][2]);
        let (szx, szy, szz) = (s[2][0], s[2][1], s[2][2]);

        let n_mat = [
            [sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
            [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
            [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
            [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz],
        ];

        let best_q = max_eigenvector_4x4(n_mat);
        let rotation = Mat3::from_quat(best_q);

        // 4) Compute aligned pocket RMSD
        let mut sum_sq = 0.0;
        for (p_raw, &q) in mob_unwrapped.iter().zip(self.ref_centered.iter()) {
            let aligned = rotation.mul_vec(*p_raw - mob_center);
            sum_sq += aligned.dist_sq(q);
        }
        let rmsd = (sum_sq / (n as f64)).sqrt();

        RigidTransform {
            rotation,
            mob_center,
            ref_center: self.ref_center,
            rmsd,
        }
    }
}

/// Exact Jacobi eigensolver for a 4x4 symmetric matrix; returns the unit eigenvector with the largest eigenvalue.
fn max_eigenvector_4x4(mut a: [[f64; 4]; 4]) -> Quat {
    let mut v = [
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ];

    for _ in 0..40 {
        // Find largest off-diagonal element
        let mut p = 0;
        let mut q = 1;
        let mut max_off = a[0][1].abs();
        for i in 0..4 {
            for j in (i + 1)..4 {
                if a[i][j].abs() > max_off {
                    max_off = a[i][j].abs();
                    p = i;
                    q = j;
                }
            }
        }
        if max_off < 1e-14 {
            break;
        }

        let app = a[p][p];
        let aqq = a[q][q];
        let apq = a[p][q];
        let tau = (aqq - app) / (2.0 * apq);
        let t = if tau >= 0.0 {
            1.0 / (tau + (1.0 + tau * tau).sqrt())
        } else {
            -1.0 / (-tau + (1.0 + tau * tau).sqrt())
        };
        let c = 1.0 / (1.0 + t * t).sqrt();
        let s = t * c;

        a[p][p] = app - t * apq;
        a[q][q] = aqq + t * apq;
        a[p][q] = 0.0;
        a[q][p] = 0.0;

        for r in 0..4 {
            if r != p && r != q {
                let arp = a[r][p];
                let arq = a[r][q];
                a[r][p] = c * arp - s * arq;
                a[p][r] = a[r][p];
                a[r][q] = s * arp + c * arq;
                a[q][r] = a[r][q];
            }
        }

        for r in 0..4 {
            let vrp = v[r][p];
            let vrq = v[r][q];
            v[r][p] = c * vrp - s * vrq;
            v[r][q] = s * vrp + c * vrq;
        }
    }

    let mut best_col = 0;
    let mut best_val = a[0][0];
    for i in 1..4 {
        if a[i][i] > best_val {
            best_val = a[i][i];
            best_col = i;
        }
    }

    Quat {
        w: v[0][best_col],
        x: v[1][best_col],
        y: v[2][best_col],
        z: v[3][best_col],
    }
    .normalize()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::topology::make_atom;

    #[test]
    fn test_kabsch_exact_rigid_recovery() {
        // Build 6 non-coplanar CA anchors
        let ref_pts = [
            Vec3::new(10.0, 12.0, 14.0),
            Vec3::new(14.0, 12.5, 13.0),
            Vec3::new(12.0, 16.0, 15.5),
            Vec3::new(11.0, 13.0, 19.0),
            Vec3::new(16.0, 15.0, 18.0),
            Vec3::new(9.5, 17.5, 12.5),
        ];
        let mut atoms = Vec::new();
        let mut solute_indices = Vec::new();
        for (i, &p) in ref_pts.iter().enumerate() {
            let mut a = make_atom(
                i,
                i + 1,
                "CA".to_string(),
                "ALA".to_string(),
                "A".to_string(),
                (i + 1) as i32,
                "C".to_string(),
                p,
            );
            a.is_solute = true;
            atoms.push(a);
            solute_indices.push(i);
        }
        let topo = Topology {
            name: "test".to_string(),
            atoms,
            waters: vec![],
            solute_indices,
            box_dims: None,
        };

        let aligner = PocketAligner::from_topology(&topo, Vec3::new(12.0, 14.0, 15.0))
            .expect("Aligner should initialize");

        // Apply a known arbitrary 3D rotation + huge translation (+45, -30, +120 Å)
        let q_true = Quat {
            w: 0.72,
            x: 0.31,
            y: -0.48,
            z: 0.39,
        }
        .normalize();
        let r_true = Mat3::from_quat(q_true);
        let shift = Vec3::new(45.0, -30.0, 120.0);

        let mob_pts: Vec<Vec3> = ref_pts.iter().map(|&p| r_true.mul_vec(p) + shift).collect();
        let xform = aligner.align_frame(&mob_pts, None);

        assert!(
            xform.rmsd < 1e-9,
            "Exact rigid transform should recover 0 RMSD, got {}",
            xform.rmsd
        );
        for (&orig, &mob) in ref_pts.iter().zip(mob_pts.iter()) {
            let rec = xform.apply_point(mob, None);
            assert!(
                rec.dist(orig) < 1e-8,
                "Recovered point {rec:?} did not match {orig:?}"
            );
        }
    }
}
