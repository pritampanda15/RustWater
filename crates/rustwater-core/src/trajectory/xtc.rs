use crate::trajectory::TrajectoryReader;
use crate::types::{Frame, Vec3};
use anyhow::{bail, Context, Result};
use byteorder::{BigEndian, ReadBytesExt};
use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::Path;

const XTC_MAGIC: i32 = 1995;
const FIRSTIDX: i32 = 9;

/// Official GROMACS XTC `magicints` compression table (xdrfile / libxtc).
const MAGICINTS: [i32; 73] = [
    0, 0, 0, 0, 0, 0, 0, 0, 0, 8, 10, 12, 16, 20, 25, 32, 40, 50, 64, 80, 101, 128, 161, 203, 256,
    322, 406, 512, 645, 812, 1024, 1290, 1625, 2048, 2580, 3250, 4096, 5060, 6501, 8192, 10321,
    13003, 16384, 20642, 26007, 32768, 41285, 52015, 65536, 82570, 104031, 131072, 165140, 208063,
    262144, 330280, 416127, 524287, 660561, 832255, 1048576, 1321122, 1664510, 2097152, 2642245,
    3329021, 4194304, 5284491, 6658042, 8388607, 10568983, 13316085, 16777216,
];

/// Pure-Rust streaming GROMACS `.xtc` (XDR 3dfcoord compressed) trajectory reader.
/// Converts GROMACS nm coordinates to Angstroms (`* 10.0`).
pub struct XtcReader {
    reader: BufReader<File>,
    n_atoms: usize,
    frame_idx: usize,
    eof: bool,
    // Peeked header of first frame so `n_atoms()` is immediately known on `open()`
    first_frame: Option<Frame>,
}

impl XtcReader {
    pub fn open(path: &Path) -> Result<Self> {
        let file =
            File::open(path).with_context(|| format!("Failed to open XTC {}", path.display()))?;
        let mut reader = BufReader::with_capacity(256 * 1024, file);

        let first = Self::decode_frame(&mut reader, 0)?;
        let n_atoms = first.as_ref().map(|f| f.coords.len()).unwrap_or(0);
        let eof = first.is_none();

        Ok(Self {
            reader,
            n_atoms,
            frame_idx: if first.is_some() { 1 } else { 0 },
            eof,
            first_frame: first,
        })
    }

    fn decode_frame(reader: &mut BufReader<File>, frame_idx: usize) -> Result<Option<Frame>> {
        let magic = match reader.read_i32::<BigEndian>() {
            Ok(m) => m,
            Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => return Ok(None),
            Err(e) => return Err(e.into()),
        };
        if magic != XTC_MAGIC {
            bail!("Invalid XTC magic {magic} at frame {frame_idx} (expected {XTC_MAGIC})");
        }

        let natoms = reader.read_i32::<BigEndian>()? as usize;
        let _step = reader.read_i32::<BigEndian>()?;
        let time_ps = reader.read_f32::<BigEndian>()? as f64;

        let mut box_mat = [0.0f32; 9];
        for v in &mut box_mat {
            *v = reader.read_f32::<BigEndian>()?;
        }
        // GROMACS box is 3x3 in nm -> orthorhombic diagonal * 10.0 Å
        let bx = (box_mat[0] as f64) * 10.0;
        let by = (box_mat[4] as f64) * 10.0;
        let bz = (box_mat[8] as f64) * 10.0;
        let box_dims = if bx > 1.0 && by > 1.0 && bz > 1.0 {
            Some(Vec3::new(bx, by, bz))
        } else {
            None
        };

        let lsize = reader.read_i32::<BigEndian>()? as usize;
        if lsize != natoms {
            bail!("XTC lsize ({lsize}) != natoms ({natoms})");
        }

        let mut coords = Vec::with_capacity(natoms);

        // Uncompressed fast path for <= 9 atoms
        if natoms <= 9 {
            for _ in 0..natoms {
                let x = (reader.read_f32::<BigEndian>()? as f64) * 10.0;
                let y = (reader.read_f32::<BigEndian>()? as f64) * 10.0;
                let z = (reader.read_f32::<BigEndian>()? as f64) * 10.0;
                coords.push(Vec3::new(x, y, z));
            }
            return Ok(Some(Frame {
                index: frame_idx,
                time_ps,
                coords,
                box_dims,
            }));
        }

        // Compressed 3dfcoord block
        let precision = reader.read_f32::<BigEndian>()? as f64;
        if precision <= 0.0 {
            bail!("Invalid XTC precision {precision}");
        }
        let inv_prec_angstrom = 10.0 / precision;

        let minint = [
            reader.read_i32::<BigEndian>()?,
            reader.read_i32::<BigEndian>()?,
            reader.read_i32::<BigEndian>()?,
        ];
        let maxint = [
            reader.read_i32::<BigEndian>()?,
            reader.read_i32::<BigEndian>()?,
            reader.read_i32::<BigEndian>()?,
        ];
        let mut smallidx = reader.read_i32::<BigEndian>()?;
        let nbytes = reader.read_i32::<BigEndian>()? as usize;

        let padded_len = (nbytes + 3) & !3;
        let mut buf = vec![0u8; padded_len];
        reader.read_exact(&mut buf)?;

        let sizeint = [
            (maxint[0] - minint[0] + 1) as u32,
            (maxint[1] - minint[1] + 1) as u32,
            (maxint[2] - minint[2] + 1) as u32,
        ];

        let (bitsize, bitsizeint) = if (sizeint[0] | sizeint[1] | sizeint[2]) > 0xffffff {
            (
                0usize,
                [
                    sizeofint(sizeint[0]),
                    sizeofint(sizeint[1]),
                    sizeofint(sizeint[2]),
                ],
            )
        } else {
            (sizeofints(3, &sizeint), [0, 0, 0])
        };

        let lastidx = MAGICINTS.len() as i32 - 1;
        let mut smallnum = MAGICINTS[smallidx.clamp(0, lastidx) as usize] / 2;
        let mut sizesmall = [
            MAGICINTS[smallidx.clamp(0, lastidx) as usize] as u32,
            MAGICINTS[smallidx.clamp(0, lastidx) as usize] as u32,
            MAGICINTS[smallidx.clamp(0, lastidx) as usize] as u32,
        ];
        let mut larger = MAGICINTS[(smallidx + 1).clamp(0, lastidx) as usize] / 2;
        let mut smaller = MAGICINTS[(smallidx - 1).max(FIRSTIDX).clamp(0, lastidx) as usize] / 2;
        let mut is_smaller: i32;
        let mut run: i32 = 0;

        let mut bit_reader = BitReader::new(&buf);
        let mut prevcoord: [i32; 3];
        let mut thiscoord = [0i32; 3];

        let mut i = 0usize;
        while i < natoms {
            if bitsize == 0 {
                thiscoord[0] = bit_reader.receive_bits(bitsizeint[0]) as i32;
                thiscoord[1] = bit_reader.receive_bits(bitsizeint[1]) as i32;
                thiscoord[2] = bit_reader.receive_bits(bitsizeint[2]) as i32;
            } else {
                bit_reader.receive_ints(3, bitsize, &sizeint, &mut thiscoord);
            }
            i += 1;

            thiscoord[0] += minint[0];
            thiscoord[1] += minint[1];
            thiscoord[2] += minint[2];

            prevcoord = thiscoord;

            let flag = bit_reader.receive_bits(1);
            is_smaller = 0;
            if flag == 1 {
                run = bit_reader.receive_bits(5) as i32;
                is_smaller = run % 3;
                run -= is_smaller;
                is_smaller -= 1;
            }

            if run > 0 {
                let mut cur = [0i32; 3];
                let mut k = 0;
                while k < run {
                    bit_reader.receive_ints(3, smallidx as usize, &sizesmall, &mut cur);
                    i += 1;
                    cur[0] += prevcoord[0] - smallnum;
                    cur[1] += prevcoord[1] - smallnum;
                    cur[2] += prevcoord[2] - smallnum;

                    if k == 0 {
                        // Interchange first with second atom for better compression (GROMACS spec)
                        std::mem::swap(&mut cur, &mut prevcoord);
                        coords.push(Vec3::new(
                            prevcoord[0] as f64 * inv_prec_angstrom,
                            prevcoord[1] as f64 * inv_prec_angstrom,
                            prevcoord[2] as f64 * inv_prec_angstrom,
                        ));
                    } else {
                        prevcoord = cur;
                    }
                    coords.push(Vec3::new(
                        cur[0] as f64 * inv_prec_angstrom,
                        cur[1] as f64 * inv_prec_angstrom,
                        cur[2] as f64 * inv_prec_angstrom,
                    ));
                    k += 3;
                }
            } else {
                coords.push(Vec3::new(
                    thiscoord[0] as f64 * inv_prec_angstrom,
                    thiscoord[1] as f64 * inv_prec_angstrom,
                    thiscoord[2] as f64 * inv_prec_angstrom,
                ));
            }

            smallidx += is_smaller;
            if is_smaller < 0 {
                smallnum = smaller;
                if smallidx > FIRSTIDX {
                    smaller = MAGICINTS[(smallidx - 1) as usize] / 2;
                } else {
                    smaller = 0;
                }
            } else if is_smaller > 0 {
                smaller = smallnum;
                smallnum = larger;
            }
            let clamped = smallidx.clamp(0, lastidx) as usize;
            let next_clamped = (smallidx + 1).clamp(0, lastidx) as usize;
            larger = MAGICINTS[next_clamped] / 2;
            let sz = MAGICINTS[clamped] as u32;
            sizesmall = [sz, sz, sz];
        }

        coords.truncate(natoms);
        Ok(Some(Frame {
            index: frame_idx,
            time_ps,
            coords,
            box_dims,
        }))
    }
}

impl TrajectoryReader for XtcReader {
    fn n_atoms(&self) -> usize {
        self.n_atoms
    }

    fn n_frames_hint(&self) -> Option<usize> {
        None
    }

    fn read_next_frame(&mut self) -> Result<Option<Frame>> {
        if let Some(frame) = self.first_frame.take() {
            return Ok(Some(frame));
        }
        if self.eof {
            return Ok(None);
        }
        let next = Self::decode_frame(&mut self.reader, self.frame_idx)?;
        if next.is_some() {
            self.frame_idx += 1;
        } else {
            self.eof = true;
        }
        Ok(next)
    }

    fn skip_next_frame(&mut self) -> Result<bool> {
        if self.first_frame.take().is_some() {
            return Ok(true);
        }
        if self.eof {
            return Ok(false);
        }
        let magic = match self.reader.read_i32::<BigEndian>() {
            Ok(m) => m,
            Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => {
                self.eof = true;
                return Ok(false);
            }
            Err(e) => return Err(e.into()),
        };
        if magic != XTC_MAGIC {
            bail!("Invalid XTC magic {magic} while skipping frame {}", self.frame_idx);
        }
        let natoms = self.reader.read_i32::<BigEndian>()? as usize;
        // Skip step(4) + time(4) + box(36) + lsize(4) = 48 bytes
        self.reader.seek(SeekFrom::Current(48))?;
        if natoms <= 9 {
            self.reader.seek(SeekFrom::Current((natoms * 12) as i64))?;
        } else {
            // Skip precision(4) + minint(12) + maxint(12) + smallidx(4) = 32 bytes
            self.reader.seek(SeekFrom::Current(32))?;
            let nbytes = self.reader.read_i32::<BigEndian>()? as usize;
            let padded_len = (nbytes + 3) & !3;
            self.reader.seek(SeekFrom::Current(padded_len as i64))?;
        }
        self.frame_idx += 1;
        Ok(true)
    }
}

struct BitReader<'a> {
    buf: &'a [u8],
    cnt: usize,
    lastbits: u32,
    lastbyte: u32,
}

impl<'a> BitReader<'a> {
    fn new(buf: &'a [u8]) -> Self {
        Self {
            buf,
            cnt: 0,
            lastbits: 0,
            lastbyte: 0,
        }
    }

    #[inline]
    fn next_byte(&mut self) -> u32 {
        if self.cnt < self.buf.len() {
            let b = self.buf[self.cnt] as u32;
            self.cnt += 1;
            b
        } else {
            0
        }
    }

    fn receive_bits(&mut self, mut num_of_bits: usize) -> u32 {
        let mask = if num_of_bits >= 32 {
            u32::MAX
        } else {
            (1u32 << num_of_bits) - 1
        };
        let mut num = 0u32;
        while num_of_bits >= 8 {
            self.lastbyte = (self.lastbyte << 8) | self.next_byte();
            num |= (self.lastbyte >> self.lastbits) << (num_of_bits - 8);
            num_of_bits -= 8;
        }
        if num_of_bits > 0 {
            if (self.lastbits as usize) < num_of_bits {
                self.lastbits += 8;
                self.lastbyte = (self.lastbyte << 8) | self.next_byte();
            }
            self.lastbits -= num_of_bits as u32;
            num |= (self.lastbyte >> self.lastbits) & ((1u32 << num_of_bits) - 1);
        }
        num & mask
    }

    fn receive_ints(&mut self, num_of_ints: usize, mut num_of_bits: usize, sizes: &[u32; 3], nums: &mut [i32; 3]) {
        let mut bytes = [0u32; 32];
        let mut num_of_bytes = 0usize;
        while num_of_bits > 8 {
            bytes[num_of_bytes] = self.receive_bits(8);
            num_of_bytes += 1;
            num_of_bits -= 8;
        }
        if num_of_bits > 0 {
            bytes[num_of_bytes] = self.receive_bits(num_of_bits);
            num_of_bytes += 1;
        }
        for i in (1..num_of_ints).rev() {
            let mut num = 0u32;
            for j in (0..num_of_bytes).rev() {
                num = (num << 8) | bytes[j];
                let p = num / sizes[i];
                bytes[j] = p;
                num -= p * sizes[i];
            }
            nums[i] = num as i32;
        }
        nums[0] = (bytes[0] | (bytes[1] << 8) | (bytes[2] << 16) | (bytes[3] << 24)) as i32;
    }
}

fn sizeofint(size: u32) -> usize {
    let mut num = 1u32;
    let mut num_of_bits = 0usize;
    while size >= num && num_of_bits < 32 {
        num_of_bits += 1;
        num <<= 1;
    }
    num_of_bits
}

fn sizeofints(num_of_ints: usize, sizes: &[u32; 3]) -> usize {
    let mut bytes = [0u32; 32];
    let mut num_of_bytes = 1usize;
    bytes[0] = 1;
    for &sz in sizes.iter().take(num_of_ints) {
        let mut tmp = 0u64;
        for byte in bytes.iter_mut().take(num_of_bytes) {
            tmp += (*byte as u64) * (sz as u64);
            *byte = (tmp & 0xff) as u32;
            tmp >>= 8;
        }
        while tmp != 0 {
            bytes[num_of_bytes] = (tmp & 0xff) as u32;
            num_of_bytes += 1;
            tmp >>= 8;
        }
    }
    let mut num = 1u32;
    let mut num_of_bits = 0usize;
    num_of_bytes -= 1;
    while bytes[num_of_bytes] >= num {
        num_of_bits += 1;
        num <<= 1;
    }
    num_of_bits + num_of_bytes * 8
}
