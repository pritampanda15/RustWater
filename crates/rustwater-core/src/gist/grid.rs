use crate::types::{GridMetadata, Vec3};
use std::collections::HashMap;

/// 3D uniform voxel grid for GIST calculations.
#[derive(Debug, Clone)]
pub struct VoxelGrid {
    pub origin: Vec3,
    pub dims: [usize; 3],
    pub spacing: f64,
    pub inv_spacing: f64,
    pub voxel_volume: f64,
}

impl VoxelGrid {
    pub fn from_center_and_box(center: Vec3, box_size: [f64; 3], spacing: f64) -> Self {
        let nx = (box_size[0] / spacing).ceil().max(1.0) as usize;
        let ny = (box_size[1] / spacing).ceil().max(1.0) as usize;
        let nz = (box_size[2] / spacing).ceil().max(1.0) as usize;
        let origin = Vec3::new(
            center.x - 0.5 * (nx as f64) * spacing,
            center.y - 0.5 * (ny as f64) * spacing,
            center.z - 0.5 * (nz as f64) * spacing,
        );
        Self {
            origin,
            dims: [nx, ny, nz],
            spacing,
            inv_spacing: 1.0 / spacing,
            voxel_volume: spacing * spacing * spacing,
        }
    }

    #[inline]
    pub fn n_voxels(&self) -> usize {
        self.dims[0] * self.dims[1] * self.dims[2]
    }

    #[inline]
    pub fn flat_index(&self, ix: usize, iy: usize, iz: usize) -> usize {
        (ix * self.dims[1] + iy) * self.dims[2] + iz
    }

    #[inline]
    pub fn unflatten(&self, idx: usize) -> (usize, usize, usize) {
        let ny = self.dims[1];
        let nz = self.dims[2];
        let iz = idx % nz;
        let iy = (idx / nz) % ny;
        let ix = idx / (ny * nz);
        (ix, iy, iz)
    }

    /// Map a 3D point in Angstroms to its voxel flat index, or None if outside the grid.
    #[inline]
    pub fn point_to_voxel(&self, p: Vec3) -> Option<usize> {
        let fx = (p.x - self.origin.x) * self.inv_spacing;
        let fy = (p.y - self.origin.y) * self.inv_spacing;
        let fz = (p.z - self.origin.z) * self.inv_spacing;
        if fx < 0.0 || fy < 0.0 || fz < 0.0 {
            return None;
        }
        let ix = fx as usize;
        let iy = fy as usize;
        let iz = fz as usize;
        if ix < self.dims[0] && iy < self.dims[1] && iz < self.dims[2] {
            Some(self.flat_index(ix, iy, iz))
        } else {
            None
        }
    }

    #[inline]
    pub fn voxel_center(&self, ix: usize, iy: usize, iz: usize) -> Vec3 {
        Vec3::new(
            self.origin.x + (ix as f64 + 0.5) * self.spacing,
            self.origin.y + (iy as f64 + 0.5) * self.spacing,
            self.origin.z + (iz as f64 + 0.5) * self.spacing,
        )
    }

    pub fn metadata(&self) -> GridMetadata {
        GridMetadata {
            origin: self.origin.to_array(),
            dims: self.dims,
            spacing: self.spacing,
        }
    }
}

/// Fast 3D spatial hash cell-list for O(1) neighbor lookups within a cutoff radius.
pub struct SpatialHash {
    inv_cell: f64,
    cells: HashMap<(i32, i32, i32), Vec<usize>>,
}

impl SpatialHash {
    pub fn build(points: &[Vec3], cell_size: f64) -> Self {
        let inv_cell = 1.0 / cell_size.max(0.5);
        let mut cells: HashMap<(i32, i32, i32), Vec<usize>> =
            HashMap::with_capacity(points.len() / 2 + 16);
        for (i, p) in points.iter().enumerate() {
            let key = (
                (p.x * inv_cell).floor() as i32,
                (p.y * inv_cell).floor() as i32,
                (p.z * inv_cell).floor() as i32,
            );
            cells.entry(key).or_default().push(i);
        }
        Self { inv_cell, cells }
    }

    /// Invoke `f(neighbor_idx)` for every item in the 27 neighboring cells around `p`.
    #[inline]
    pub fn for_each_neighbor<F: FnMut(usize)>(&self, p: Vec3, mut f: F) {
        let cx = (p.x * self.inv_cell).floor() as i32;
        let cy = (p.y * self.inv_cell).floor() as i32;
        let cz = (p.z * self.inv_cell).floor() as i32;
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(bucket) = self.cells.get(&(cx + dx, cy + dy, cz + dz)) {
                        for &idx in bucket {
                            f(idx);
                        }
                    }
                }
            }
        }
    }
}
