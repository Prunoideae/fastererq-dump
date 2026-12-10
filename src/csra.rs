use std::collections::BTreeMap;
use std::fs::{self, File, OpenOptions};
use std::io::{Read, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

use anyhow::{bail, Context, Result};
use fg_sra_vdb::cursor::BlobColumn;
use fg_sra_vdb::manager::VdbManager;
use tempfile::TempDir;

use crate::cli::RunConfig;
use crate::compress::BlockCompressor;
use crate::format::{
    pack_4na_bin, phred_to_ascii_into, unpack_4na_to_ascii, SpotFormatter, READ_TYPE_REVERSE,
};
use crate::inspect::ArchiveInfo;
use crate::writer::{check_existing_outputs, ChunkOutput, ChunkStats, OrderedWriter, RunStats, WindowGate};

#[derive(Debug, Clone, Copy)]
struct PackedEntry {
    key: u64,
    offset: u64,
    dna_len: u32,
}

#[derive(Default)]
struct MemBucket {
    entries: Vec<PackedEntry>,
    arena: Vec<u8>,
}

enum BucketStorage {
    Memory(Vec<Mutex<MemBucket>>),
    Disk {
        _temp_dir: TempDir,
        paths: Vec<PathBuf>,
        files: Vec<Mutex<File>>,
    },
}

struct BucketRange {
    start_row: i64,
    end_row: i64,
    seq_id_start: u64,
}

#[inline]
fn make_key(spot_id: i64, read_id: u32) -> u64 {
    ((spot_id as u64) << 8) | ((read_id.min(255)) as u64)
}

#[inline]
fn lookup_entry<'a>(
    entries: &'a [PackedEntry],
    cursor: &mut usize,
    target_key: u64,
) -> Option<&'a PackedEntry> {
    while *cursor < entries.len() && entries[*cursor].key < target_key {
        *cursor += 1;
    }
    if *cursor < entries.len() && entries[*cursor].key == target_key {
        let entry = &entries[*cursor];
        *cursor += 1;
        return Some(entry);
    }
    if let Ok(idx) = entries.binary_search_by_key(&target_key, |e| e.key) {
        *cursor = idx + 1;
        return Some(&entries[idx]);
    }
    None
}

pub fn run_csra(mgr: &VdbManager, info: &ArchiveInfo, cfg: &RunConfig) -> Result<RunStats> {
    check_existing_outputs(&cfg.base_output, cfg.use_stdout, cfg.force)?;

    if info.seq_row_count == 0 {
        return Ok(RunStats::default());
    }

    let formatter = SpotFormatter::new(
        &cfg.accession_short,
        info.has_name,
        cfg.split_mode,
        cfg.fasta,
        cfg.skip_technical,
        cfg.min_read_len,
        cfg.seq_defline.as_deref(),
        cfg.qual_defline.as_deref(),
    );

    // Estimate packed 4na alignment lookup footprint
    let est_bytes = info
        .align_row_count
        .saturating_mul(info.avg_align_read_len.max(100) / 2 + 24);
    let in_memory = (est_bytes as u128) <= (cfg.mem_limit as u128);

    let max_buckets_by_chunks = info
        .seq_row_count
        .div_ceil(cfg.chunk_spots.max(1))
        .max(1) as usize;
    let num_buckets = if in_memory {
        (cfg.threads * 4)
            .clamp(16, 256)
            .min(max_buckets_by_chunks)
            .max(1)
    } else {
        let per_thread_mem =
            (cfg.mem_limit / cfg.threads.max(1)).max(16 * 1024 * 1024) as u64;
        ((est_bytes / per_thread_mem) as usize + 1)
            .clamp(32, 256)
            .min(max_buckets_by_chunks)
            .max(1)
    };

    // Exact bijection boundaries with bucket_of(rel) = floor(rel * num_buckets / seq_row_count)
    let mut bucket_ranges = Vec::with_capacity(num_buckets);
    let mut next_seq_id = 0u64;
    let total_rows = info.seq_row_count as u128;
    let n_b = num_buckets as u128;
    for b in 0..num_buckets {
        let rel_start = ((b as u128) * total_rows).div_ceil(n_b) as i64;
        let rel_end = (((b + 1) as u128) * total_rows).div_ceil(n_b) as i64;
        let start_row = info.seq_first_row + rel_start;
        let end_row = info.seq_first_row + rel_end;
        let count = (end_row - start_row).max(0) as u64;
        let sub_chunks = count.div_ceil(cfg.chunk_spots);
        bucket_ranges.push(BucketRange {
            start_row,
            end_row,
            seq_id_start: next_seq_id,
        });
        next_seq_id += sub_chunks;
    }

    let storage = if in_memory {
        let mut buckets = Vec::with_capacity(num_buckets);
        for _ in 0..num_buckets {
            buckets.push(Mutex::new(MemBucket::default()));
        }
        BucketStorage::Memory(buckets)
    } else {
        let temp_dir = match &cfg.temp_dir {
            Some(base) => {
                fs::create_dir_all(base).with_context(|| {
                    format!("failed to create temp dir '{}'", base.display())
                })?;
                tempfile::Builder::new()
                    .prefix("fastererq_")
                    .tempdir_in(base)
                    .context("failed to create temp bucket directory")?
            }
            None => tempfile::Builder::new()
                .prefix("fastererq_")
                .tempdir()
                .context("failed to create temp bucket directory")?,
        };
        let mut paths = Vec::with_capacity(num_buckets);
        let mut files = Vec::with_capacity(num_buckets);
        for b in 0..num_buckets {
            let p = temp_dir.path().join(format!("bucket_{b:03}.bin"));
            let f = OpenOptions::new()
                .create(true)
                .truncate(true)
                .read(true)
                .write(true)
                .open(&p)
                .with_context(|| format!("failed to create bucket file '{}'", p.display()))?;
            paths.push(p);
            files.push(Mutex::new(f));
        }
        BucketStorage::Disk {
            _temp_dir: temp_dir,
            paths,
            files,
        }
    };

    if cfg.progress {
        eprintln!(
            "cSRA phase 1: scanning {} alignments into {} {} buckets...",
            info.align_row_count,
            num_buckets,
            if in_memory { "in-memory" } else { "disk-backed" }
        );
    }

    // Phase 1: Parallel PRIMARY_ALIGNMENT scan & 4na bucket partitioning
    run_phase1_align_scan(mgr, info, cfg, num_buckets, &storage)?;

    if cfg.progress {
        eprintln!(
            "cSRA phase 2: sorting buckets, joining {} spots, and compressing...",
            info.seq_row_count
        );
    }

    // Phase 2: Parallel bucket sort + SEQUENCE join + compression -> OrderedWriter
    run_phase2_join(mgr, info, cfg, &formatter, &bucket_ranges, &storage)
}

fn run_phase1_align_scan(
    mgr: &VdbManager,
    info: &ArchiveInfo,
    cfg: &RunConfig,
    num_buckets: usize,
    storage: &BucketStorage,
) -> Result<()> {
    if info.align_row_count == 0 {
        return Ok(());
    }

    let num_workers = cfg.threads.min(info.align_row_count as usize).max(1);
    let align_first = info.align_first_row;
    let align_total = info.align_row_count;
    let seq_first = info.seq_first_row;
    let seq_end = info.seq_first_row + info.seq_row_count as i64;
    let seq_total_u128 = info.seq_row_count as u128;
    let num_buckets_u128 = num_buckets as u128;

    let worker_err: Mutex<Option<anyhow::Error>> = Mutex::new(None);
    const STAGE_FLUSH_BYTES: usize = 256 * 1024;

    std::thread::scope(|s| {
        for tid in 0..num_workers {
            let worker_err = &worker_err;
            s.spawn(move || {
                let res = (|| -> Result<()> {
                    let start =
                        align_first + ((tid as u128 * align_total as u128) / num_workers as u128) as i64;
                    let end = align_first
                        + (((tid + 1) as u128 * align_total as u128) / num_workers as u128) as i64;
                    if start >= end {
                        return Ok(());
                    }

                    let db = mgr.open_db_read(&cfg.accession).with_context(|| {
                        format!("failed to open database '{}'", cfg.accession)
                    })?;
                    let align_tbl = db
                        .open_table_read("PRIMARY_ALIGNMENT")
                        .context("failed to open PRIMARY_ALIGNMENT")?;
                    let cursor = align_tbl
                        .create_cursor_read()
                        .context("failed to create alignment cursor")?;

                    let mut spot_col = BlobColumn::new(
                        cursor
                            .add_column("(I64)SEQ_SPOT_ID")
                            .context("missing SEQ_SPOT_ID")?,
                    );
                    let mut read_id_col = cursor
                        .add_column_optional("(INSDC:coord:one)SEQ_READ_ID")
                        .map(BlobColumn::new);
                    let mut read_col = BlobColumn::new(
                        cursor
                            .add_column("(INSDC:4na:bin)READ")
                            .context("missing (INSDC:4na:bin)READ")?,
                    );
                    cursor.open().context("failed to open alignment cursor")?;

                    let mut spot_buf = Vec::<i64>::with_capacity(2);
                    let mut rid_buf = Vec::<i32>::with_capacity(2);
                    let mut read_4na = Vec::<u8>::with_capacity(512);
                    let mut packed_tmp = Vec::<u8>::with_capacity(256);

                    match storage {
                        BucketStorage::Memory(buckets) => {
                            let mut stage: Vec<MemBucket> =
                                (0..num_buckets).map(|_| MemBucket::default()).collect();

                            for row_id in start..end {
                                spot_col.read_i64_slice_into(&cursor, row_id, &mut spot_buf)?;
                                let Some(&spot_id) = spot_buf.first() else {
                                    continue;
                                };
                                if spot_id < seq_first || spot_id >= seq_end {
                                    continue;
                                }

                                read_col.read_u8_slice_into(&cursor, row_id, &mut read_4na)?;
                                if read_4na.is_empty() {
                                    continue;
                                }

                                let read_id = if let Some(rc) = read_id_col.as_mut() {
                                    rc.read_i32_slice_into(&cursor, row_id, &mut rid_buf)?;
                                    rid_buf.first().copied().unwrap_or(1).max(0) as u32
                                } else {
                                    1
                                };

                                let rel = (spot_id - seq_first) as u128;
                                let b = ((rel * num_buckets_u128) / seq_total_u128)
                                    .min(num_buckets_u128 - 1) as usize;

                                pack_4na_bin(&read_4na, &mut packed_tmp);
                                let sb = &mut stage[b];
                                let offset = sb.arena.len() as u64;
                                sb.arena.extend_from_slice(&packed_tmp);
                                sb.entries.push(PackedEntry {
                                    key: make_key(spot_id, read_id),
                                    offset,
                                    dna_len: read_4na.len() as u32,
                                });

                                if sb.arena.len() >= STAGE_FLUSH_BYTES {
                                    flush_mem_stage(&buckets[b], sb);
                                }
                            }

                            for b in 0..num_buckets {
                                if !stage[b].entries.is_empty() {
                                    flush_mem_stage(&buckets[b], &mut stage[b]);
                                }
                            }
                        }
                        BucketStorage::Disk { files, .. } => {
                            let mut stage: Vec<Vec<u8>> = vec![Vec::new(); num_buckets];

                            for row_id in start..end {
                                spot_col.read_i64_slice_into(&cursor, row_id, &mut spot_buf)?;
                                let Some(&spot_id) = spot_buf.first() else {
                                    continue;
                                };
                                if spot_id < seq_first || spot_id >= seq_end {
                                    continue;
                                }

                                read_col.read_u8_slice_into(&cursor, row_id, &mut read_4na)?;
                                if read_4na.is_empty() {
                                    continue;
                                }

                                let read_id = if let Some(rc) = read_id_col.as_mut() {
                                    rc.read_i32_slice_into(&cursor, row_id, &mut rid_buf)?;
                                    rid_buf.first().copied().unwrap_or(1).max(0) as u32
                                } else {
                                    1
                                };

                                let rel = (spot_id - seq_first) as u128;
                                let b = ((rel * num_buckets_u128) / seq_total_u128)
                                    .min(num_buckets_u128 - 1) as usize;

                                pack_4na_bin(&read_4na, &mut packed_tmp);
                                let sb = &mut stage[b];
                                sb.extend_from_slice(&make_key(spot_id, read_id).to_le_bytes());
                                sb.extend_from_slice(&(read_4na.len() as u32).to_le_bytes());
                                sb.extend_from_slice(&packed_tmp);

                                if sb.len() >= STAGE_FLUSH_BYTES {
                                    flush_disk_stage(&files[b], sb)?;
                                }
                            }

                            for b in 0..num_buckets {
                                if !stage[b].is_empty() {
                                    flush_disk_stage(&files[b], &mut stage[b])?;
                                }
                            }
                        }
                    }

                    Ok(())
                })();

                if let Err(e) = res {
                    let mut guard = worker_err.lock().unwrap_or_else(|p| p.into_inner());
                    if guard.is_none() {
                        *guard = Some(e);
                    }
                }
            });
        }
    });

    if let Some(e) = worker_err.into_inner().unwrap_or_else(|p| p.into_inner()) {
        return Err(e);
    }
    Ok(())
}

fn flush_mem_stage(dst_mutex: &Mutex<MemBucket>, src: &mut MemBucket) {
    let mut dst = dst_mutex.lock().unwrap_or_else(|p| p.into_inner());
    let base_offset = dst.arena.len() as u64;
    dst.arena.extend_from_slice(&src.arena);
    dst.entries.reserve(src.entries.len());
    for mut entry in src.entries.drain(..) {
        entry.offset += base_offset;
        dst.entries.push(entry);
    }
    src.arena.clear();
}

fn flush_disk_stage(file_mutex: &Mutex<File>, src: &mut Vec<u8>) -> Result<()> {
    let mut f = file_mutex.lock().unwrap_or_else(|p| p.into_inner());
    f.write_all(src)
        .context("failed writing packed alignment bucket to temp file")?;
    src.clear();
    Ok(())
}

fn load_and_remove_disk_bucket(path: &PathBuf, file_mutex: &Mutex<File>) -> Result<MemBucket> {
    let mut raw = Vec::new();
    {
        use std::io::Seek;
        let mut f = file_mutex.lock().unwrap_or_else(|p| p.into_inner());
        f.flush().context("failed flushing bucket temp file")?;
        f.seek(std::io::SeekFrom::Start(0))
            .context("failed seeking bucket temp file")?;
        f.read_to_end(&mut raw)
            .context("failed reading bucket temp file")?;
    }
    let _ = fs::remove_file(path);

    let mut bucket = MemBucket::default();
    let mut pos = 0usize;
    while pos < raw.len() {
        if pos + 12 > raw.len() {
            bail!("corrupt bucket file '{}': truncated record header", path.display());
        }
        let key = u64::from_le_bytes(raw[pos..pos + 8].try_into().unwrap());
        let dna_len = u32::from_le_bytes(raw[pos + 8..pos + 12].try_into().unwrap());
        pos += 12;
        let packed_len = (dna_len as usize).div_ceil(2);
        if pos + packed_len > raw.len() {
            bail!("corrupt bucket file '{}': truncated packed DNA", path.display());
        }
        let offset = bucket.arena.len() as u64;
        bucket.arena.extend_from_slice(&raw[pos..pos + packed_len]);
        bucket.entries.push(PackedEntry {
            key,
            offset,
            dna_len,
        });
        pos += packed_len;
    }

    Ok(bucket)
}

fn run_phase2_join(
    mgr: &VdbManager,
    info: &ArchiveInfo,
    cfg: &RunConfig,
    formatter: &SpotFormatter,
    bucket_ranges: &[BucketRange],
    storage: &BucketStorage,
) -> Result<RunStats> {
    let num_buckets = bucket_ranges.len();
    let num_workers = cfg.threads.min(num_buckets).max(1);
    let max_subchunks_per_bucket = bucket_ranges
        .iter()
        .map(|r| ((r.end_row - r.start_row).max(0) as u64).div_ceil(cfg.chunk_spots))
        .max()
        .unwrap_or(1);
    let max_in_flight = (num_workers as u64 * max_subchunks_per_bucket).max(num_workers as u64 * 2 + 2);
    let gate = Arc::new(WindowGate::new(max_in_flight));
    let (tx, rx) = crossbeam_channel::bounded::<ChunkOutput>((num_workers * 4 + 4).max(8));

    let next_bucket = AtomicUsize::new(0);
    let worker_err: Mutex<Option<anyhow::Error>> = Mutex::new(None);

    let writer = OrderedWriter::new(
        cfg.base_output.clone(),
        cfg.use_stdout,
        cfg.force,
        cfg.compression.is_bgzf(),
        info.seq_row_count,
        cfg.progress,
        Arc::clone(&gate),
    );

    let writer_res = std::thread::scope(|s| {
        let writer_handle = s.spawn(move || writer.run(rx));

        for _ in 0..num_workers {
            let tx = tx.clone();
            let gate = Arc::clone(&gate);
            let next_bucket = &next_bucket;
            let worker_err = &worker_err;

            s.spawn(move || {
                let res = (|| -> Result<()> {
                    let db = mgr.open_db_read(&cfg.accession).with_context(|| {
                        format!("failed to open database '{}'", cfg.accession)
                    })?;
                    let seq_tbl = db.open_table_read(&info.seq_table).with_context(|| {
                        format!("failed to open table '{}'", info.seq_table)
                    })?;
                    let cursor = seq_tbl
                        .create_cursor_read()
                        .context("failed to create SEQUENCE cursor")?;

                    let cmp_col_name = if info.has_cmp_read {
                        "(INSDC:dna:text)CMP_READ"
                    } else {
                        "(INSDC:dna:text)READ"
                    };
                    let mut cmp_col = BlobColumn::new(
                        cursor
                            .add_column(cmp_col_name)
                            .with_context(|| format!("missing {cmp_col_name}"))?,
                    );
                    let mut prim_col = BlobColumn::new(
                        cursor
                            .add_column("(I64)PRIMARY_ALIGNMENT_ID")
                            .context("missing PRIMARY_ALIGNMENT_ID")?,
                    );
                    let mut qual_col = if !cfg.fasta {
                        Some(BlobColumn::new(
                            cursor
                                .add_column("(INSDC:quality:phred)QUALITY")
                                .context("missing QUALITY")?,
                        ))
                    } else {
                        None
                    };
                    let mut read_start_col = if info.has_read_start {
                        Some(BlobColumn::new(
                            cursor
                                .add_column("(INSDC:coord:zero)READ_START")
                                .context("missing READ_START")?,
                        ))
                    } else {
                        None
                    };
                    let mut read_len_col = if info.has_read_len {
                        Some(BlobColumn::new(
                            cursor
                                .add_column("(INSDC:coord:len)READ_LEN")
                                .context("missing READ_LEN")?,
                        ))
                    } else {
                        None
                    };
                    let mut read_type_col = if info.has_read_type {
                        Some(BlobColumn::new(
                            cursor
                                .add_column("(INSDC:SRA:xread_type)READ_TYPE")
                                .context("missing READ_TYPE")?,
                        ))
                    } else {
                        None
                    };
                    let mut name_col = if info.has_name && formatter.needs_name() {
                        Some(BlobColumn::new(
                            cursor.add_column("NAME").context("missing NAME")?,
                        ))
                    } else {
                        None
                    };
                    let mut sg_col = if info.has_spot_group && formatter.needs_spot_group() {
                        Some(BlobColumn::new(
                            cursor
                                .add_column("SPOT_GROUP")
                                .context("missing SPOT_GROUP")?,
                        ))
                    } else {
                        None
                    };
                    cursor.open().context("failed to open SEQUENCE cursor")?;

                    let mut compressor = BlockCompressor::new(cfg.compression)?;
                    let mut streams: BTreeMap<u32, Vec<u8>> = BTreeMap::new();
                    let mut cmp_read_buf = Vec::<u8>::with_capacity(512);
                    let mut prim_buf = Vec::<i64>::with_capacity(4);
                    let mut qual_raw = Vec::<u8>::with_capacity(512);
                    let mut qual_ascii = Vec::<u8>::with_capacity(512);
                    let mut starts_buf = Vec::<i32>::with_capacity(4);
                    let mut lens_buf = Vec::<u32>::with_capacity(4);
                    let mut types_buf = Vec::<u8>::with_capacity(4);
                    let mut name_buf = Vec::<u8>::with_capacity(128);
                    let mut sg_buf = Vec::<u8>::with_capacity(64);
                    let mut assembled_seq = Vec::<u8>::with_capacity(512);
                    let mut assembled_starts = Vec::<i32>::with_capacity(4);
                    let mut tmp_unpacked = Vec::<u8>::with_capacity(256);

                    loop {
                        if gate.is_cancelled() {
                            break;
                        }
                        let b = next_bucket.fetch_add(1, Ordering::Relaxed);
                        let Some(range) = bucket_ranges.get(b) else {
                            break;
                        };

                        if !gate.wait_turn(range.seq_id_start) {
                            break;
                        }

                        let mut bucket = match storage {
                            BucketStorage::Memory(buckets) => {
                                let mut guard = buckets[b].lock().unwrap_or_else(|p| p.into_inner());
                                std::mem::take(&mut *guard)
                            }
                            BucketStorage::Disk { paths, files, .. } => {
                                load_and_remove_disk_bucket(&paths[b], &files[b])?
                            }
                        };

                        bucket.entries.sort_unstable_by_key(|e| e.key);
                        let mut lookup_cursor = 0usize;

                        let mut seq_id = range.seq_id_start;
                        let mut cur = range.start_row;
                        while cur < range.end_row {
                            if gate.is_cancelled() || !gate.wait_turn(seq_id) {
                                break;
                            }
                            let sub_end = (cur + cfg.chunk_spots as i64).min(range.end_row);

                            for buf in streams.values_mut() {
                                buf.clear();
                            }
                            let mut c_stats = ChunkStats::default();

                            for row_id in cur..sub_end {
                                cmp_col.read_u8_slice_into(&cursor, row_id, &mut cmp_read_buf)?;
                                prim_col.read_i64_slice_into(&cursor, row_id, &mut prim_buf)?;
                                if let Some(qc) = qual_col.as_mut() {
                                    qc.read_u8_slice_into(&cursor, row_id, &mut qual_raw)?;
                                    phred_to_ascii_into(&qual_raw, &mut qual_ascii);
                                } else {
                                    qual_ascii.clear();
                                }
                                if let Some(sc) = read_start_col.as_mut() {
                                    sc.read_i32_slice_into(&cursor, row_id, &mut starts_buf)?;
                                } else {
                                    starts_buf.clear();
                                }
                                if let Some(lc) = read_len_col.as_mut() {
                                    lc.read_u32_slice_into(&cursor, row_id, &mut lens_buf)?;
                                } else {
                                    lens_buf.clear();
                                }
                                if let Some(tc) = read_type_col.as_mut() {
                                    tc.read_u8_slice_into(&cursor, row_id, &mut types_buf)?;
                                } else {
                                    types_buf.clear();
                                }
                                if let Some(nc) = name_col.as_mut() {
                                    nc.read_u8_slice_into(&cursor, row_id, &mut name_buf)?;
                                } else {
                                    name_buf.clear();
                                }
                                if let Some(gc) = sg_col.as_mut() {
                                    gc.read_u8_slice_into(&cursor, row_id, &mut sg_buf)?;
                                } else {
                                    sg_buf.clear();
                                }

                                let total_read_len: usize =
                                    lens_buf.iter().map(|&l| l as usize).sum();
                                let use_local_directly =
                                    lens_buf.is_empty() || cmp_read_buf.len() == total_read_len;

                                let (reads_in_spot, reads_out) = if use_local_directly {
                                    formatter.emit_spot(
                                        &mut streams,
                                        row_id,
                                        &cmp_read_buf,
                                        &qual_ascii,
                                        &starts_buf,
                                        &lens_buf,
                                        &types_buf,
                                        &name_buf,
                                        &sg_buf,
                                    )?
                                } else {
                                    assembled_seq.clear();
                                    assembled_starts.clear();
                                    let mut cmp_offset = 0usize;
                                    let mut cur_start = 0i32;

                                    for (i, &rlen_u32) in lens_buf.iter().enumerate() {
                                        let rlen = rlen_u32 as usize;
                                        assembled_starts.push(cur_start);
                                        cur_start += rlen as i32;
                                        if rlen == 0 {
                                            continue;
                                        }
                                        let align_id = prim_buf.get(i).copied().unwrap_or(0);
                                        if align_id > 0 {
                                            let target_key = make_key(row_id, (i + 1) as u32);
                                            let entry = lookup_entry(
                                                &bucket.entries,
                                                &mut lookup_cursor,
                                                target_key,
                                            )
                                            .with_context(|| {
                                                format!(
                                                    "missing aligned read for spot #{row_id} read #{}",
                                                    i + 1
                                                )
                                            })?;
                                            if entry.dna_len as usize != rlen {
                                                bail!(
                                                    "spot #{row_id} read #{}: alignment len({}) != READ_LEN({rlen})",
                                                    i + 1,
                                                    entry.dna_len
                                                );
                                            }
                                            let rev = (types_buf.get(i).copied().unwrap_or(0)
                                                & READ_TYPE_REVERSE)
                                                != 0;
                                            let off = entry.offset as usize;
                                            let packed_len = rlen.div_ceil(2);
                                            unpack_4na_to_ascii(
                                                &bucket.arena[off..off + packed_len],
                                                rlen,
                                                rev,
                                                &mut tmp_unpacked,
                                            );
                                            assembled_seq.extend_from_slice(&tmp_unpacked);
                                        } else {
                                            if cmp_offset + rlen > cmp_read_buf.len() {
                                                bail!(
                                                    "spot #{row_id} read #{}: CMP_READ underflow ({} + {rlen} > {})",
                                                    i + 1,
                                                    cmp_offset,
                                                    cmp_read_buf.len()
                                                );
                                            }
                                            assembled_seq.extend_from_slice(
                                                &cmp_read_buf[cmp_offset..cmp_offset + rlen],
                                            );
                                            cmp_offset += rlen;
                                        }
                                    }

                                    formatter.emit_spot(
                                        &mut streams,
                                        row_id,
                                        &assembled_seq,
                                        &qual_ascii,
                                        &assembled_starts,
                                        &lens_buf,
                                        &types_buf,
                                        &name_buf,
                                        &sg_buf,
                                    )?
                                };

                                c_stats.spots_read += 1;
                                c_stats.reads_read += reads_in_spot;
                                c_stats.reads_written += reads_out;
                            }

                            let mut out_streams = Vec::with_capacity(streams.len());
                            for (&dst_id, raw) in &mut streams {
                                if raw.is_empty() {
                                    continue;
                                }
                                c_stats.uncompressed_bytes += raw.len() as u64;
                                let compressed = compressor.compress(raw)?;
                                c_stats.compressed_bytes += compressed.len() as u64;
                                raw.clear();
                                out_streams.push((dst_id, compressed));
                            }

                            if tx
                                .send(ChunkOutput {
                                    seq_id,
                                    streams: out_streams,
                                    stats: c_stats,
                                })
                                .is_err()
                            {
                                break;
                            }

                            seq_id += 1;
                            cur = sub_end;
                        }
                    }

                    Ok(())
                })();

                if let Err(e) = res {
                    gate.cancel();
                    let mut guard = worker_err.lock().unwrap_or_else(|p| p.into_inner());
                    if guard.is_none() {
                        *guard = Some(e);
                    }
                }
            });
        }

        drop(tx);
        writer_handle.join().expect("ordered writer panicked")
    });

    if let Some(e) = worker_err.into_inner().unwrap_or_else(|p| p.into_inner()) {
        return Err(e);
    }
    writer_res
}
