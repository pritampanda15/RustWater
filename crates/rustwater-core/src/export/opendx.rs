use crate::types::GridMetadata;
use anyhow::{Context, Result};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// Write a standard OpenDX (`.dx`) volumetric density map compatible with PyMOL, ChimeraX, VMD, and AutoDock/PandaDock.
pub fn write_opendx(
    path: &Path,
    meta: &GridMetadata,
    values: &[f32],
    comment: &str,
) -> Result<()> {
    let file =
        File::create(path).with_context(|| format!("Failed to create OpenDX {}", path.display()))?;
    let mut w = BufWriter::with_capacity(128 * 1024, file);
    let [nx, ny, nz] = meta.dims;
    let total = nx * ny * nz;

    writeln!(w, "# RustWater OpenDX volumetric map: {comment}")?;
    writeln!(w, "object 1 class gridpositions counts {nx} {ny} {nz}")?;
    writeln!(
        w,
        "origin {:.6} {:.6} {:.6}",
        meta.origin[0] + 0.5 * meta.spacing,
        meta.origin[1] + 0.5 * meta.spacing,
        meta.origin[2] + 0.5 * meta.spacing
    )?;
    writeln!(w, "delta {:.6} 0.000000 0.000000", meta.spacing)?;
    writeln!(w, "delta 0.000000 {:.6} 0.000000", meta.spacing)?;
    writeln!(w, "delta 0.000000 0.000000 {:.6}", meta.spacing)?;
    writeln!(w, "object 2 class gridconnections counts {nx} {ny} {nz}")?;
    writeln!(
        w,
        "object 3 class array type double rank 0 items {total} data follows"
    )?;

    for (i, &val) in values.iter().take(total).enumerate() {
        if i % 3 == 0 {
            write!(w, "{val:.5}")?;
        } else {
            write!(w, " {val:.5}")?;
        }
        if i % 3 == 2 || i + 1 == total {
            writeln!(w)?;
        }
    }

    writeln!(w, "attribute \"dep\" string \"positions\"")?;
    writeln!(
        w,
        "object \"regular positions regular connections\" class field"
    )?;
    writeln!(w, "component \"positions\" value 1")?;
    writeln!(w, "component \"connections\" value 2")?;
    writeln!(w, "component \"data\" value 3")?;
    w.flush()?;
    Ok(())
}
