use anyhow::{bail, Result};
use libdeflater::{CompressionLvl, Compressor, Crc};

pub const BGZF_INPUT_CHUNK: usize = 65_280;
pub const BGZF_MAX_PAYLOAD: usize = 65_536 - 26;

/// Standard 28-byte empty BGZF EOF marker block.
pub const BGZF_EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02,
    0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CompressionMode {
    None,
    Gzip { level: u32, block_size: usize },
    Bgzf { level: u32 },
}

impl CompressionMode {
    pub fn is_bgzf(self) -> bool {
        matches!(self, CompressionMode::Bgzf { .. })
    }
}

pub struct BlockCompressor {
    mode: CompressionMode,
    compressor: Option<Compressor>,
    scratch: Vec<u8>,
}

impl BlockCompressor {
    pub fn new(mode: CompressionMode) -> Result<Self> {
        let compressor = match mode {
            CompressionMode::None => None,
            CompressionMode::Gzip { level, .. } | CompressionMode::Bgzf { level } => {
                let lvl = CompressionLvl::new(level as i32)
                    .map_err(|e| anyhow::anyhow!("invalid compression level {level}: {e:?}"))?;
                Some(Compressor::new(lvl))
            }
        };
        Ok(Self {
            mode,
            compressor,
            scratch: Vec::new(),
        })
    }

    pub fn compress(&mut self, input: &[u8]) -> Result<Vec<u8>> {
        if input.is_empty() {
            return Ok(Vec::new());
        }
        match self.mode {
            CompressionMode::None => Ok(input.to_vec()),
            CompressionMode::Gzip { block_size, .. } => {
                let comp = self.compressor.as_mut().expect("compressor initialized");
                let mut out = Vec::with_capacity(input.len() / 3 + 256);
                for chunk in input.chunks(block_size) {
                    let bound = comp.gzip_compress_bound(chunk.len());
                    if self.scratch.len() < bound {
                        self.scratch.resize(bound, 0);
                    }
                    let written = comp
                        .gzip_compress(chunk, &mut self.scratch)
                        .map_err(|e| anyhow::anyhow!("gzip_compress failed: {e:?}"))?;
                    out.extend_from_slice(&self.scratch[..written]);
                }
                Ok(out)
            }
            CompressionMode::Bgzf { .. } => {
                let mut out = Vec::with_capacity(input.len() / 3 + 256);
                for chunk in input.chunks(BGZF_INPUT_CHUNK) {
                    self.compress_bgzf_chunk(chunk, &mut out)?;
                }
                Ok(out)
            }
        }
    }

    fn compress_bgzf_chunk(&mut self, chunk: &[u8], out: &mut Vec<u8>) -> Result<()> {
        let comp = self.compressor.as_mut().expect("compressor initialized");
        let bound = comp.deflate_compress_bound(chunk.len());
        if self.scratch.len() < bound {
            self.scratch.resize(bound, 0);
        }
        let c_len = comp
            .deflate_compress(chunk, &mut self.scratch)
            .map_err(|e| anyhow::anyhow!("deflate_compress failed: {e:?}"))?;

        if c_len > BGZF_MAX_PAYLOAD {
            if chunk.len() <= 1 {
                bail!("BGZF block overflow for 1-byte chunk");
            }
            let mid = chunk.len() / 2;
            self.compress_bgzf_chunk(&chunk[..mid], out)?;
            self.compress_bgzf_chunk(&chunk[mid..], out)?;
            return Ok(());
        }

        let bsize = (18 + c_len + 8 - 1) as u16;
        let mut crc = Crc::new();
        crc.update(chunk);
        let crc_val = crc.sum();
        let isize_val = chunk.len() as u32;

        // 18-byte BGZF header
        out.extend_from_slice(&[
            0x1f, 0x8b, 0x08, 0x04, // ID1, ID2, CM=deflate, FLG=FEXTRA
            0x00, 0x00, 0x00, 0x00, // MTIME
            0x00, 0xff, // XFL, OS=unknown
            0x06, 0x00, // XLEN=6
            b'B', b'C', 0x02, 0x00, // SI1='B', SI2='C', SLEN=2
        ]);
        out.extend_from_slice(&bsize.to_le_bytes());
        out.extend_from_slice(&self.scratch[..c_len]);
        out.extend_from_slice(&crc_val.to_le_bytes());
        out.extend_from_slice(&isize_val.to_le_bytes());
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use std::io::Read;

    use flate2::read::MultiGzDecoder;

    use super::*;

    #[test]
    fn gzip_multi_member_roundtrip() {
        let data: Vec<u8> = (0..600_000).map(|i| b"ACGTN\n"[i % 6]).collect();
        let mut comp = BlockCompressor::new(CompressionMode::Gzip {
            level: 4,
            block_size: 131_072,
        })
        .unwrap();
        let gz = comp.compress(&data).unwrap();
        assert!(gz.len() < data.len());

        let mut decoded = Vec::new();
        MultiGzDecoder::new(&gz[..]).read_to_end(&mut decoded).unwrap();
        assert_eq!(decoded, data);
    }

    #[test]
    fn bgzf_blocks_have_valid_bc_subfield_and_roundtrip() {
        let data: Vec<u8> = (0..200_000).map(|i| ((i * 37) % 95 + 32) as u8).collect();
        let mut comp = BlockCompressor::new(CompressionMode::Bgzf { level: 6 }).unwrap();
        let mut bgzf = comp.compress(&data).unwrap();
        bgzf.extend_from_slice(&BGZF_EOF_BLOCK);

        // Verify BGZF block framing and BSIZE pointers walk cleanly to EOF
        let mut pos = 0usize;
        while pos < bgzf.len() {
            assert_eq!(&bgzf[pos..pos + 4], &[0x1f, 0x8b, 0x08, 0x04]);
            assert_eq!(&bgzf[pos + 10..pos + 16], &[0x06, 0x00, b'B', b'C', 0x02, 0x00]);
            let bsize = u16::from_le_bytes([bgzf[pos + 16], bgzf[pos + 17]]) as usize + 1;
            assert!(bsize <= 65_536);
            pos += bsize;
        }
        assert_eq!(pos, bgzf.len());

        let mut decoded = Vec::new();
        MultiGzDecoder::new(&bgzf[..]).read_to_end(&mut decoded).unwrap();
        assert_eq!(decoded, data);
    }

    #[test]
    fn bgzf_handles_incompressible_data_split() {
        // Pseudo-random incompressible payload > BGZF_INPUT_CHUNK
        let mut x: u64 = 0x1234_5678_9abc_def0;
        let data: Vec<u8> = (0..100_000)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                (x & 0xff) as u8
            })
            .collect();
        let mut comp = BlockCompressor::new(CompressionMode::Bgzf { level: 6 }).unwrap();
        let mut bgzf = comp.compress(&data).unwrap();
        bgzf.extend_from_slice(&BGZF_EOF_BLOCK);

        let mut decoded = Vec::new();
        MultiGzDecoder::new(&bgzf[..]).read_to_end(&mut decoded).unwrap();
        assert_eq!(decoded, data);
    }
}
