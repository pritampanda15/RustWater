pub mod dcd;
pub mod xtc;

use crate::types::Frame;
use anyhow::{bail, Result};
use std::path::Path;

/// Streaming frame-by-frame trajectory reader trait (constant memory in trajectory length).
pub trait TrajectoryReader: Send {
    fn n_atoms(&self) -> usize;
    fn n_frames_hint(&self) -> Option<usize>;
    fn read_next_frame(&mut self) -> Result<Option<Frame>>;
    /// Skip the next frame without decoding all coordinates (defaults to read_next_frame).
    fn skip_next_frame(&mut self) -> Result<bool> {
        Ok(self.read_next_frame()?.is_some())
    }
}

/// Open a `.dcd` or `.xtc` trajectory file for streaming frame iteration.
pub fn open_trajectory(path: &Path) -> Result<Box<dyn TrajectoryReader>> {
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_lowercase();

    match ext.as_str() {
        "dcd" => Ok(Box::new(dcd::DcdReader::open(path)?)),
        "xtc" => Ok(Box::new(xtc::XtcReader::open(path)?)),
        other => bail!("Unsupported trajectory format '.{other}'. Expected .dcd or .xtc"),
    }
}
