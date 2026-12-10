use std::collections::BTreeMap;

use anyhow::{bail, Result};

use crate::cli::SplitMode;

pub const READ_TYPE_BIOLOGICAL: u8 = 1;
pub const READ_TYPE_REVERSE: u8 = 4;

pub const QUAL_TO_ASCII: [u8; 256] = {
    let mut lut = [b'~'; 256];
    let mut i = 0;
    while i < 256 {
        let q = i + 33;
        lut[i] = if q >= b'~' as usize { b'~' } else { q as u8 };
        i += 1;
    }
    lut
};

const X4NA_TO_ASCII_FWD: [u8; 16] = *b"NACNGNNNTNNNNNNN";
const X4NA_TO_ASCII_REV: [u8; 16] = *b"NTGNCNNNANNNNNNN";

/// Pack unpacked INSDC:4na:bin bytes (0..=15 per byte) into 2 nibbles per byte.
#[inline]
pub fn pack_4na_bin(src: &[u8], dst: &mut Vec<u8>) {
    dst.clear();
    let pairs = src.chunks_exact(2);
    let rem = pairs.remainder();
    dst.reserve(src.len().div_ceil(2));
    for chunk in pairs {
        dst.push(((chunk[0] & 0x0F) << 4) | (chunk[1] & 0x0F));
    }
    if let Some(&last) = rem.first() {
        dst.push((last & 0x0F) << 4);
    }
}

/// Unpack 4na-packed bytes to ASCII DNA, optionally reverse-complementing.
#[inline]
pub fn unpack_4na_to_ascii(packed: &[u8], dna_len: usize, reverse: bool, dst: &mut Vec<u8>) {
    dst.clear();
    if dna_len == 0 {
        return;
    }
    dst.resize(dna_len, b'N');
    if !reverse {
        let mut out_idx = 0usize;
        for &byte in packed {
            if out_idx >= dna_len {
                break;
            }
            dst[out_idx] = X4NA_TO_ASCII_FWD[((byte >> 4) & 0x0F) as usize];
            out_idx += 1;
            if out_idx >= dna_len {
                break;
            }
            dst[out_idx] = X4NA_TO_ASCII_FWD[(byte & 0x0F) as usize];
            out_idx += 1;
        }
    } else {
        let mut out_idx = dna_len;
        for &byte in packed {
            if out_idx == 0 {
                break;
            }
            out_idx -= 1;
            dst[out_idx] = X4NA_TO_ASCII_REV[((byte >> 4) & 0x0F) as usize];
            if out_idx == 0 {
                break;
            }
            out_idx -= 1;
            dst[out_idx] = X4NA_TO_ASCII_REV[(byte & 0x0F) as usize];
        }
    }
}

/// Convert raw phred quality bytes in-place to ASCII (phred+33, clamped at '~').
#[inline]
pub fn phred_to_ascii_into(raw_qual: &[u8], dst: &mut Vec<u8>) {
    dst.clear();
    dst.reserve(raw_qual.len());
    for &q in raw_qual {
        dst.push(QUAL_TO_ASCII[q as usize]);
    }
}

#[derive(Debug, Clone)]
enum DeflinePart {
    Literal(Vec<u8>),
    Accession,
    SpotName,
    SpotId,
    ReadId,
    ReadLen,
    SpotGroup,
}

#[derive(Debug, Clone)]
pub struct DeflineTemplate {
    parts: Vec<DeflinePart>,
    pub needs_name: bool,
    pub needs_spot_group: bool,
    pub needs_read_id: bool,
}

pub struct DeflineCtx<'a> {
    pub accession: &'a [u8],
    pub spot_id: i64,
    pub read_id: u32,
    pub read_len: usize,
    pub spot_name: &'a [u8],
    pub spot_group: &'a [u8],
}

impl DeflineTemplate {
    pub fn parse(template: &str) -> Self {
        let bytes = template.as_bytes();
        let mut parts = Vec::new();
        let mut lit = Vec::new();
        let mut needs_name = false;
        let mut needs_spot_group = false;
        let mut needs_read_id = false;
        let mut i = 0;

        while i < bytes.len() {
            if bytes[i] == b'$' && i + 2 < bytes.len() {
                let token = match &bytes[i + 1..i + 3] {
                    b"ac" => Some(DeflinePart::Accession),
                    b"sn" => {
                        needs_name = true;
                        Some(DeflinePart::SpotName)
                    }
                    b"si" => Some(DeflinePart::SpotId),
                    b"ri" => {
                        needs_read_id = true;
                        Some(DeflinePart::ReadId)
                    }
                    b"rl" => Some(DeflinePart::ReadLen),
                    b"sg" => {
                        needs_spot_group = true;
                        Some(DeflinePart::SpotGroup)
                    }
                    _ => None,
                };
                if let Some(part) = token {
                    if !lit.is_empty() {
                        parts.push(DeflinePart::Literal(std::mem::take(&mut lit)));
                    }
                    parts.push(part);
                    i += 3;
                    continue;
                }
            }
            lit.push(bytes[i]);
            i += 1;
        }
        if !lit.is_empty() {
            parts.push(DeflinePart::Literal(lit));
        }

        Self {
            parts,
            needs_name,
            needs_spot_group,
            needs_read_id,
        }
    }

    pub fn default_seq(has_name: bool, use_read_id: bool, fasta: bool) -> Self {
        let tpl = match (fasta, has_name, use_read_id) {
            (true, true, true) => ">$ac.$si/$ri $sn length=$rl",
            (true, true, false) => ">$ac.$si $sn length=$rl",
            (true, false, true) => ">$ac.$si/$ri length=$rl",
            (true, false, false) => ">$ac.$si length=$rl",
            (false, true, true) => "@$ac.$si/$ri $sn length=$rl",
            (false, true, false) => "@$ac.$si $sn length=$rl",
            (false, false, true) => "@$ac.$si/$ri length=$rl",
            (false, false, false) => "@$ac.$si length=$rl",
        };
        Self::parse(tpl)
    }

    pub fn default_qual(has_name: bool, use_read_id: bool) -> Self {
        let tpl = match (has_name, use_read_id) {
            (true, true) => "+$ac.$si/$ri $sn length=$rl",
            (true, false) => "+$ac.$si $sn length=$rl",
            (false, true) => "+$ac.$si/$ri length=$rl",
            (false, false) => "+$ac.$si length=$rl",
        };
        Self::parse(tpl)
    }

    #[inline]
    pub fn render_into(&self, buf: &mut Vec<u8>, ctx: &DeflineCtx<'_>) {
        let mut int_buf = itoa::Buffer::new();
        for part in &self.parts {
            match part {
                DeflinePart::Literal(lit) => buf.extend_from_slice(lit),
                DeflinePart::Accession => buf.extend_from_slice(ctx.accession),
                DeflinePart::SpotName => {
                    if ctx.spot_name.is_empty() {
                        buf.extend_from_slice(int_buf.format(ctx.spot_id).as_bytes());
                    } else {
                        buf.extend_from_slice(ctx.spot_name);
                    }
                }
                DeflinePart::SpotId => buf.extend_from_slice(int_buf.format(ctx.spot_id).as_bytes()),
                DeflinePart::ReadId => buf.extend_from_slice(int_buf.format(ctx.read_id).as_bytes()),
                DeflinePart::ReadLen => buf.extend_from_slice(int_buf.format(ctx.read_len).as_bytes()),
                DeflinePart::SpotGroup => buf.extend_from_slice(ctx.spot_group),
            }
        }
    }
}

#[derive(Debug, Clone)]
pub struct SpotFormatter {
    pub accession: Vec<u8>,
    pub seq_defline: DeflineTemplate,
    pub qual_defline: Option<DeflineTemplate>,
    pub split_mode: SplitMode,
    pub fasta: bool,
    pub skip_technical: bool,
    pub min_read_len: u32,
}

impl SpotFormatter {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        accession_short: &str,
        has_name: bool,
        split_mode: SplitMode,
        fasta: bool,
        skip_technical: bool,
        min_read_len: u32,
        custom_seq_defline: Option<&str>,
        custom_qual_defline: Option<&str>,
    ) -> Self {
        let use_read_id = split_mode == SplitMode::SplitSpot;
        let seq_defline = match custom_seq_defline {
            Some(tpl) => DeflineTemplate::parse(tpl),
            None => DeflineTemplate::default_seq(has_name, use_read_id, fasta),
        };
        let qual_defline = if fasta {
            None
        } else {
            Some(match custom_qual_defline {
                Some(tpl) => DeflineTemplate::parse(tpl),
                None => DeflineTemplate::default_qual(has_name, use_read_id),
            })
        };

        Self {
            accession: accession_short.as_bytes().to_vec(),
            seq_defline,
            qual_defline,
            split_mode,
            fasta,
            skip_technical,
            min_read_len,
        }
    }

    pub fn needs_name(&self) -> bool {
        self.seq_defline.needs_name
            || self
                .qual_defline
                .as_ref()
                .is_some_and(|q| q.needs_name)
    }

    pub fn needs_spot_group(&self) -> bool {
        self.seq_defline.needs_spot_group
            || self
                .qual_defline
                .as_ref()
                .is_some_and(|q| q.needs_spot_group)
    }

    #[inline]
    fn write_record(
        &self,
        dst: &mut Vec<u8>,
        ctx: &DeflineCtx<'_>,
        seq: &[u8],
        qual_ascii: &[u8],
    ) {
        self.seq_defline.render_into(dst, ctx);
        dst.push(b'\n');
        dst.extend_from_slice(seq);
        dst.push(b'\n');
        if let Some(qdef) = &self.qual_defline {
            qdef.render_into(dst, ctx);
            dst.push(b'\n');
            dst.extend_from_slice(qual_ascii);
            dst.push(b'\n');
        }
    }

    /// Format a spot whose read slices are already assembled into contiguous `seq` and `qual_ascii`
    /// buffers, indexed by `read_starts` and `read_lens`.
    #[allow(clippy::too_many_arguments)]
    pub fn emit_spot(
        &self,
        streams: &mut BTreeMap<u32, Vec<u8>>,
        spot_id: i64,
        seq: &[u8],
        qual_ascii: &[u8],
        read_starts: &[i32],
        read_lens: &[u32],
        read_types: &[u8],
        spot_name: &[u8],
        spot_group: &[u8],
    ) -> Result<(u64, u64)> {
        if !self.fasta && seq.len() != qual_ascii.len() {
            bail!(
                "spot #{spot_id}: READ.len({}) != QUALITY.len({})",
                seq.len(),
                qual_ascii.len()
            );
        }

        let num_reads = if !read_lens.is_empty() {
            read_lens.len()
        } else {
            1
        };

        if self.split_mode == SplitMode::ConcatenateReads {
            let min_len = self.min_read_len.max(1) as usize;
            if seq.len() >= min_len {
                let dst = streams.entry(0).or_default();
                let ctx = DeflineCtx {
                    accession: &self.accession,
                    spot_id,
                    read_id: 1,
                    read_len: seq.len(),
                    spot_name,
                    spot_group,
                };
                self.write_record(dst, &ctx, seq, qual_ascii);
                return Ok((num_reads as u64, 1));
            }
            return Ok((num_reads as u64, 0));
        }

        // Single-read fast path or missing READ_LEN column
        if read_lens.is_empty() || num_reads == 1 {
            let len = if read_lens.is_empty() {
                seq.len()
            } else {
                read_lens[0] as usize
            };
            let start = if read_starts.is_empty() {
                0
            } else {
                usize::try_from(read_starts[0].max(0)).unwrap_or(0)
            };
            if start + len > seq.len() {
                bail!(
                    "spot #{spot_id}: slice [{start}..{}) exceeds READ.len({})",
                    start + len,
                    seq.len()
                );
            }
            if len == 0 || len < self.min_read_len as usize {
                return Ok((num_reads as u64, 0));
            }
            if self.skip_technical
                && !read_types.is_empty()
                && (read_types[0] & READ_TYPE_BIOLOGICAL) != READ_TYPE_BIOLOGICAL
            {
                return Ok((num_reads as u64, 0));
            }
            let dst_id = match self.split_mode {
                SplitMode::SplitFiles => 1,
                SplitMode::Split3 | SplitMode::SplitSpot | SplitMode::ConcatenateReads => 0,
            };
            let s_slice = &seq[start..start + len];
            let q_slice = if self.fasta {
                &[][..]
            } else {
                &qual_ascii[start..start + len]
            };
            let dst = streams.entry(dst_id).or_default();
            let ctx = DeflineCtx {
                accession: &self.accession,
                spot_id,
                read_id: 1,
                read_len: s_slice.len(),
                spot_name,
                spot_group,
            };
            self.write_record(dst, &ctx, s_slice, q_slice);
            return Ok((num_reads as u64, 1));
        }

        // Multi-read spot
        let min_len = self.min_read_len as usize;
        let is_singleton_split3 = if self.split_mode == SplitMode::Split3 {
            let mut valid_bio = 0u32;
            for (i, &rlen) in read_lens.iter().enumerate() {
                let len = rlen as usize;
                if len == 0 {
                    continue;
                }
                let is_bio = read_types
                    .get(i)
                    .is_none_or(|&t| (t & READ_TYPE_BIOLOGICAL) == READ_TYPE_BIOLOGICAL);
                if is_bio && (min_len == 0 || len >= min_len) {
                    valid_bio += 1;
                }
            }
            if valid_bio == 0 {
                return Ok((num_reads as u64, 0));
            }
            valid_bio < 2
        } else {
            false
        };

        let mut reads_written = 0u64;
        let mut write_id_1 = 1u32;

        for (i, &rlen) in read_lens.iter().enumerate() {
            let len = rlen as usize;
            let start = usize::try_from(read_starts.get(i).copied().unwrap_or(0).max(0)).unwrap_or(0);
            if start + len > seq.len() {
                bail!(
                    "spot #{spot_id}: read #{i} slice [{start}..{}) exceeds READ.len({})",
                    start + len,
                    seq.len()
                );
            }

            if len == 0 {
                if self.split_mode == SplitMode::SplitFiles {
                    write_id_1 += 1;
                }
                continue;
            }

            let is_bio = read_types
                .get(i)
                .is_none_or(|&t| (t & READ_TYPE_BIOLOGICAL) == READ_TYPE_BIOLOGICAL);
            let passes_tech = !self.skip_technical || is_bio;
            let passes_len = len >= min_len;

            if passes_tech && passes_len {
                let dst_id = match self.split_mode {
                    SplitMode::SplitSpot => 0,
                    SplitMode::SplitFiles => write_id_1,
                    SplitMode::Split3 => {
                        if is_singleton_split3 {
                            0
                        } else {
                            write_id_1
                        }
                    }
                    SplitMode::ConcatenateReads => 0,
                };
                let s_slice = &seq[start..start + len];
                let q_slice = if self.fasta {
                    &[][..]
                } else {
                    &qual_ascii[start..start + len]
                };
                let dst = streams.entry(dst_id).or_default();
                let ctx = DeflineCtx {
                    accession: &self.accession,
                    spot_id,
                    read_id: (i + 1) as u32,
                    read_len: s_slice.len(),
                    spot_name,
                    spot_group,
                };
                self.write_record(dst, &ctx, s_slice, q_slice);
                reads_written += 1;

                if self.split_mode == SplitMode::Split3 {
                    write_id_1 += 1;
                }
            }

            if self.split_mode == SplitMode::SplitFiles {
                write_id_1 += 1;
            }
        }

        Ok((num_reads as u64, reads_written))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pack_and_unpack_4na_even_and_odd_fwd_and_rev() {
        // A=1, C=2, G=4, T=8, N=0/15
        let raw_even = [1u8, 2, 4, 8, 15, 1];
        let mut packed = Vec::new();
        pack_4na_bin(&raw_even, &mut packed);
        assert_eq!(packed, vec![0x12, 0x48, 0xF1]);

        let mut fwd = Vec::new();
        unpack_4na_to_ascii(&packed, raw_even.len(), false, &mut fwd);
        assert_eq!(&fwd, b"ACGTNA");

        let mut rev = Vec::new();
        unpack_4na_to_ascii(&packed, raw_even.len(), true, &mut rev);
        assert_eq!(&rev, b"TNACGT");

        let raw_odd = [1u8, 2, 4, 8, 1];
        pack_4na_bin(&raw_odd, &mut packed);
        assert_eq!(packed, vec![0x12, 0x48, 0x10]);

        unpack_4na_to_ascii(&packed, raw_odd.len(), false, &mut fwd);
        assert_eq!(&fwd, b"ACGTA");

        unpack_4na_to_ascii(&packed, raw_odd.len(), true, &mut rev);
        assert_eq!(&rev, b"TACGT");
    }

    #[test]
    fn quality_lut_clamps_at_tilde() {
        assert_eq!(QUAL_TO_ASCII[0], b'!');
        assert_eq!(QUAL_TO_ASCII[30], b'?');
        assert_eq!(QUAL_TO_ASCII[93], b'~');
        assert_eq!(QUAL_TO_ASCII[94], b'~');
        assert_eq!(QUAL_TO_ASCII[255], b'~');
    }

    #[test]
    fn defline_template_renders_all_variables_and_name_fallback() {
        let tpl = DeflineTemplate::parse("@$ac.$si/$ri $sn sg=$sg length=$rl");
        assert!(tpl.needs_name);
        assert!(tpl.needs_spot_group);
        assert!(tpl.needs_read_id);

        let mut out = Vec::new();
        let ctx1 = DeflineCtx {
            accession: b"SRR123",
            spot_id: 42,
            read_id: 2,
            read_len: 150,
            spot_name: b"READNAME",
            spot_group: b"RG1",
        };
        tpl.render_into(&mut out, &ctx1);
        assert_eq!(
            String::from_utf8(out.clone()).unwrap(),
            "@SRR123.42/2 READNAME sg=RG1 length=150"
        );

        out.clear();
        let ctx2 = DeflineCtx {
            accession: b"SRR123",
            spot_id: 42,
            read_id: 2,
            read_len: 150,
            spot_name: b"",
            spot_group: b"",
        };
        tpl.render_into(&mut out, &ctx2);
        assert_eq!(
            String::from_utf8(out).unwrap(),
            "@SRR123.42/2 42 sg= length=150"
        );
    }

    #[test]
    fn split_3_routes_paired_to_1_2_and_single_to_0() {
        let fmt = SpotFormatter::new(
            "SRR1",
            true,
            SplitMode::Split3,
            false,
            true,
            0,
            None,
            None,
        );
        let mut streams = BTreeMap::new();
        let mut qual = Vec::new();
        phred_to_ascii_into(&[30; 8], &mut qual);

        // Paired biological reads (2 reads) -> streams 1 and 2
        fmt.emit_spot(
            &mut streams,
            1,
            b"AAAACCCC",
            &qual,
            &[0, 4],
            &[4, 4],
            &[READ_TYPE_BIOLOGICAL, READ_TYPE_BIOLOGICAL],
            b"spot1",
            b"",
        )
        .unwrap();
        assert!(streams.contains_key(&1));
        assert!(streams.contains_key(&2));
        assert!(!streams.contains_key(&0));

        // 1 technical + 1 biological -> singleton -> stream 0
        let mut streams2 = BTreeMap::new();
        fmt.emit_spot(
            &mut streams2,
            2,
            b"AAAACCCC",
            &qual,
            &[0, 4],
            &[4, 4],
            &[0, READ_TYPE_BIOLOGICAL],
            b"spot2",
            b"",
        )
        .unwrap();
        assert!(streams2.contains_key(&0));
        assert!(!streams2.contains_key(&1));
        assert!(!streams2.contains_key(&2));
    }
}
