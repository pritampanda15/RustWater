use crate::trajectory::TrajectoryReader;
use crate::types::{Frame, Vec3};
use anyhow::{bail, Context, Result};
use byteorder::{BigEndian, ByteOrder, LittleEndian, ReadBytesExt, WriteBytesExt};
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;

/// Streaming CHARMM / NAMD / OpenMM `.dcd` binary trajectory reader.
/// Automatically detects little-endian vs big-endian Fortran record headers and crystal unit-cell blocks.
pub struct DcdReader {
    reader: BufReader<File>,
    little_endian: bool,
    n_atoms: usize,
    n_frames_header: usize,
    has_unit_cell: bool,
    has_4dims: bool,
    delta_ps: f64,
    frame_idx: usize,
    x_buf: Vec<f32>,
    y_buf: Vec<f32>,
    z_buf: Vec<f32>,
}

impl DcdReader {
    pub fn open(path: &Path) -> Result<Self> {
        let file =
            File::open(path).with_context(|| format!("Failed to open DCD {}", path.display()))?;
        let mut reader = BufReader::with_capacity(256 * 1024, file);

        // First Fortran record should be 84 bytes
        let mut rec_len_bytes = [0u8; 4];
        reader
            .read_exact(&mut rec_len_bytes)
            .context("Failed to read DCD header length")?;
        let le_len = LittleEndian::read_u32(&rec_len_bytes);
        let be_len = BigEndian::read_u32(&rec_len_bytes);

        let little_endian = if le_len == 84 {
            true
        } else if be_len == 84 {
            false
        } else {
            bail!("Invalid DCD header block size (LE={le_len}, BE={be_len}; expected 84)");
        };

        let mut hdr = [0u8; 84];
        reader.read_exact(&mut hdr)?;
        if &hdr[0..4] != b"CORD" {
            bail!("DCD magic mismatch: expected 'CORD'");
        }

        let read_i32 = |slice: &[u8]| -> i32 {
            if little_endian {
                LittleEndian::read_i32(slice)
            } else {
                BigEndian::read_i32(slice)
            }
        };
        let read_f32 = |slice: &[u8]| -> f32 {
            if little_endian {
                LittleEndian::read_f32(slice)
            } else {
                BigEndian::read_f32(slice)
            }
        };

        let n_frames_header = read_i32(&hdr[4..8]).max(0) as usize;
        let is_charmm = read_i32(&hdr[80..84]) != 0;
        let has_unit_cell = is_charmm && read_i32(&hdr[44..48]) != 0;
        let has_4dims = is_charmm && read_i32(&hdr[48..52]) != 0;
        let n_fixed = read_i32(&hdr[36..40]);
        if n_fixed != 0 {
            bail!("DCD files with fixed-atom subsets (n_fixed={n_fixed}) are not currently supported");
        }
        let delta_raw = read_f32(&hdr[40..44]) as f64;
        // CHARMM AKMA time unit is ~0.04888821 ps; OpenMM often stores ps directly if small
        let delta_ps = if delta_raw > 0.0 { delta_raw } else { 1.0 };

        // Read trailing header length
        let _trail = Self::read_u32_e(&mut reader, little_endian)?;

        // Title block
        let title_len = Self::read_u32_e(&mut reader, little_endian)? as i64;
        reader.seek(SeekFrom::Current(title_len + 4))?;

        // Natoms block
        let natom_rec_len = Self::read_u32_e(&mut reader, little_endian)?;
        if natom_rec_len != 4 {
            bail!("Unexpected DCD natoms block size {natom_rec_len}");
        }
        let n_atoms = Self::read_u32_e(&mut reader, little_endian)? as usize;
        let _natom_trail = Self::read_u32_e(&mut reader, little_endian)?;

        Ok(Self {
            reader,
            little_endian,
            n_atoms,
            n_frames_header,
            has_unit_cell,
            has_4dims,
            delta_ps,
            frame_idx: 0,
            x_buf: vec![0.0; n_atoms],
            y_buf: vec![0.0; n_atoms],
            z_buf: vec![0.0; n_atoms],
        })
    }

    fn read_u32_e(reader: &mut BufReader<File>, little_endian: bool) -> std::io::Result<u32> {
        if little_endian {
            reader.read_u32::<LittleEndian>()
        } else {
            reader.read_u32::<BigEndian>()
        }
    }

    fn read_f32_block(&mut self, dst: &mut [f32]) -> Result<bool> {
        let mut len_bytes = [0u8; 4];
        match self.reader.read_exact(&mut len_bytes) {
            Ok(()) => {}
            Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => return Ok(false),
            Err(e) => return Err(e.into()),
        }
        let rec_len = if self.little_endian {
            LittleEndian::read_u32(&len_bytes)
        } else {
            BigEndian::read_u32(&len_bytes)
        } as usize;

        let expected = dst.len() * 4;
        if rec_len != expected {
            bail!("DCD coordinate record size mismatch: got {rec_len}, expected {expected}");
        }

        let mut raw = vec![0u8; rec_len];
        self.reader.read_exact(&mut raw)?;
        if self.little_endian {
            for (i, chunk) in raw.chunks_exact(4).enumerate() {
                dst[i] = LittleEndian::read_f32(chunk);
            }
        } else {
            for (i, chunk) in raw.chunks_exact(4).enumerate() {
                dst[i] = BigEndian::read_f32(chunk);
            }
        }
        let _trail = Self::read_u32_e(&mut self.reader, self.little_endian)?;
        Ok(true)
    }
}

impl TrajectoryReader for DcdReader {
    fn n_atoms(&self) -> usize {
        self.n_atoms
    }

    fn n_frames_hint(&self) -> Option<usize> {
        if self.n_frames_header > 0 {
            Some(self.n_frames_header)
        } else {
            None
        }
    }

    fn read_next_frame(&mut self) -> Result<Option<Frame>> {
        let mut box_dims = None;

        if self.has_unit_cell {
            let mut len_bytes = [0u8; 4];
            match self.reader.read_exact(&mut len_bytes) {
                Ok(()) => {}
                Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => return Ok(None),
                Err(e) => return Err(e.into()),
            }
            let rec_len = if self.little_endian {
                LittleEndian::read_u32(&len_bytes)
            } else {
                BigEndian::read_u32(&len_bytes)
            };
            if rec_len == 48 {
                let mut uc = [0.0f64; 6];
                for v in &mut uc {
                    *v = if self.little_endian {
                        self.reader.read_f64::<LittleEndian>()?
                    } else {
                        self.reader.read_f64::<BigEndian>()?
                    };
                }
                let _trail = Self::read_u32_e(&mut self.reader, self.little_endian)?;
                // Standard CHARMM/NAMD/OpenMM layout: [A, cos(gamma) or gamma, B, cos(beta) or beta, cos(alpha) or alpha, C]
                let a = uc[0];
                let b = uc[2];
                let c = uc[5];
                if a > 1.0 && b > 1.0 && c > 1.0 {
                    box_dims = Some(Vec3::new(a, b, c));
                }
            } else {
                self.reader.seek(SeekFrom::Current(rec_len as i64 + 4))?;
            }
        }

        let mut x = std::mem::take(&mut self.x_buf);
        let mut y = std::mem::take(&mut self.y_buf);
        let mut z = std::mem::take(&mut self.z_buf);

        let ok_x = self.read_f32_block(&mut x)?;
        if !ok_x {
            self.x_buf = x;
            self.y_buf = y;
            self.z_buf = z;
            return Ok(None);
        }
        let ok_y = self.read_f32_block(&mut y)?;
        let ok_z = self.read_f32_block(&mut z)?;
        if !ok_y || !ok_z {
            self.x_buf = x;
            self.y_buf = y;
            self.z_buf = z;
            return Ok(None);
        }

        if self.has_4dims {
            let skip_len = Self::read_u32_e(&mut self.reader, self.little_endian)? as i64;
            self.reader.seek(SeekFrom::Current(skip_len + 4))?;
        }

        let mut coords = Vec::with_capacity(self.n_atoms);
        for i in 0..self.n_atoms {
            coords.push(Vec3::new(x[i] as f64, y[i] as f64, z[i] as f64));
        }

        self.x_buf = x;
        self.y_buf = y;
        self.z_buf = z;

        let idx = self.frame_idx;
        self.frame_idx += 1;

        Ok(Some(Frame {
            index: idx,
            time_ps: idx as f64 * self.delta_ps,
            coords,
            box_dims,
        }))
    }
}

/// Streaming CHARMM-compatible `.dcd` binary trajectory writer (used by demo generator & tests).
pub struct DcdWriter {
    writer: BufWriter<File>,
    n_atoms: usize,
    has_unit_cell: bool,
}

impl DcdWriter {
    pub fn create(
        path: &Path,
        n_atoms: usize,
        n_frames: usize,
        delta_ps: f32,
        has_unit_cell: bool,
        title: &str,
    ) -> Result<Self> {
        let file = File::create(path)
            .with_context(|| format!("Failed to create DCD {}", path.display()))?;
        let mut writer = BufWriter::with_capacity(256 * 1024, file);

        // 84-byte CHARMM CORD header
        writer.write_u32::<LittleEndian>(84)?;
        writer.write_all(b"CORD")?;
        writer.write_i32::<LittleEndian>(n_frames as i32)?; // nset
        writer.write_i32::<LittleEndian>(1)?; // istart
        writer.write_i32::<LittleEndian>(1)?; // nsavc
        for _ in 0..5 {
            writer.write_i32::<LittleEndian>(0)?;
        }
        writer.write_i32::<LittleEndian>(0)?; // nfixed
        writer.write_f32::<LittleEndian>(delta_ps)?;
        writer.write_i32::<LittleEndian>(if has_unit_cell { 1 } else { 0 })?; // crystal unit cell
        for _ in 0..8 {
            writer.write_i32::<LittleEndian>(0)?;
        }
        writer.write_i32::<LittleEndian>(24)?; // CHARMM version 24
        writer.write_u32::<LittleEndian>(84)?;

        // Title block (1 x 80-byte line)
        let mut title_line = [b' '; 80];
        let tb = title.as_bytes();
        let copy_len = tb.len().min(80);
        title_line[..copy_len].copy_from_slice(&tb[..copy_len]);
        writer.write_u32::<LittleEndian>(84)?;
        writer.write_i32::<LittleEndian>(1)?;
        writer.write_all(&title_line)?;
        writer.write_u32::<LittleEndian>(84)?;

        // Natoms block
        writer.write_u32::<LittleEndian>(4)?;
        writer.write_i32::<LittleEndian>(n_atoms as i32)?;
        writer.write_u32::<LittleEndian>(4)?;

        Ok(Self {
            writer,
            n_atoms,
            has_unit_cell,
        })
    }

    pub fn write_frame(&mut self, coords: &[Vec3], box_dims: Option<Vec3>) -> Result<()> {
        if coords.len() != self.n_atoms {
            bail!(
                "DcdWriter atom count mismatch: got {}, expected {}",
                coords.len(),
                self.n_atoms
            );
        }
        if self.has_unit_cell {
            let b = box_dims.unwrap_or(Vec3::new(40.0, 40.0, 40.0));
            writer_write_uc(&mut self.writer, b)?;
        }
        let byte_len = (self.n_atoms * 4) as u32;
        // X
        self.writer.write_u32::<LittleEndian>(byte_len)?;
        for c in coords {
            self.writer.write_f32::<LittleEndian>(c.x as f32)?;
        }
        self.writer.write_u32::<LittleEndian>(byte_len)?;
        // Y
        self.writer.write_u32::<LittleEndian>(byte_len)?;
        for c in coords {
            self.writer.write_f32::<LittleEndian>(c.y as f32)?;
        }
        self.writer.write_u32::<LittleEndian>(byte_len)?;
        // Z
        self.writer.write_u32::<LittleEndian>(byte_len)?;
        for c in coords {
            self.writer.write_f32::<LittleEndian>(c.z as f32)?;
        }
        self.writer.write_u32::<LittleEndian>(byte_len)?;
        Ok(())
    }

    pub fn flush(&mut self) -> Result<()> {
        self.writer.flush()?;
        Ok(())
    }
}

fn writer_write_uc(writer: &mut BufWriter<File>, b: Vec3) -> Result<()> {
    writer.write_u32::<LittleEndian>(48)?;
    writer.write_f64::<LittleEndian>(b.x)?;
    writer.write_f64::<LittleEndian>(0.0)?; // cos(90)
    writer.write_f64::<LittleEndian>(b.y)?;
    writer.write_f64::<LittleEndian>(0.0)?;
    writer.write_f64::<LittleEndian>(0.0)?;
    writer.write_f64::<LittleEndian>(b.z)?;
    writer.write_u32::<LittleEndian>(48)?;
    Ok(())
}
