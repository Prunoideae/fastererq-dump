use std::collections::BTreeMap;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

use anyhow::{Context, Result};
use fg_sra_vdb::cursor::BlobColumn;
use fg_sra_vdb::manager::VdbManager;

use crate::cli::{RunConfig, SplitMode};
use crate::compress::BlockCompressor;
use crate::format::{phred_to_ascii_into, SpotFormatter};
use crate::inspect::{ArchiveInfo, ArchiveKind};
use crate::writer::{check_existing_outputs, ChunkOutput, ChunkStats, OrderedWriter, RunStats, WindowGate};

pub fn run_unaligned(mgr: &VdbManager, info: &ArchiveInfo, cfg: &RunConfig) -> Result<RunStats> {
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

    let mut chunks = Vec::new();
    let mut seq_id = 0u64;
    let mut cur = info.seq_first_row;
    let end_row = info.seq_first_row + info.seq_row_count as i64;
    while cur < end_row {
        let next = (cur + cfg.chunk_spots as i64).min(end_row);
        chunks.push((seq_id, cur, next));
        seq_id += 1;
        cur = next;
    }

    let num_workers = cfg.threads.min(chunks.len()).max(1);
    let max_in_flight = (num_workers * 2 + 2) as u64;
    let gate = Arc::new(WindowGate::new(max_in_flight));
    let (tx, rx) = crossbeam_channel::bounded::<ChunkOutput>(max_in_flight as usize);
    let next_chunk = AtomicUsize::new(0);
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

    let need_split_cols =
        cfg.split_mode != SplitMode::ConcatenateReads || cfg.min_read_len > 0;
    let need_read_type =
        info.has_read_type && (cfg.skip_technical || cfg.split_mode == SplitMode::Split3);

    let writer_res = std::thread::scope(|s| {
        let writer_handle = s.spawn(move || writer.run(rx));

        for _ in 0..num_workers {
            let tx = tx.clone();
            let gate = Arc::clone(&gate);
            let formatter = &formatter;
            let chunks = &chunks;
            let next_chunk = &next_chunk;
            let worker_err = &worker_err;

            s.spawn(move || {
                let res = (|| -> Result<()> {
                    let tbl = match info.kind {
                        ArchiveKind::FlatTable => mgr
                            .open_table_read(&cfg.accession)
                            .with_context(|| format!("failed to open table '{}'", cfg.accession))?,
                        ArchiveKind::SraDb | ArchiveKind::Csra => {
                            let db = mgr.open_db_read(&cfg.accession).with_context(|| {
                                format!("failed to open database '{}'", cfg.accession)
                            })?;
                            db.open_table_read(&info.seq_table).with_context(|| {
                                format!("failed to open table '{}'", info.seq_table)
                            })?
                        }
                    };

                    let cursor = tbl
                        .create_cursor_read()
                        .context("failed to create sequence read cursor")?;

                    let mut read_col = BlobColumn::new(
                        cursor
                            .add_column("(INSDC:dna:text)READ")
                            .context("missing READ column")?,
                    );
                    let mut qual_col = if !cfg.fasta {
                        Some(BlobColumn::new(
                            cursor
                                .add_column("(INSDC:quality:phred)QUALITY")
                                .context("missing QUALITY column")?,
                        ))
                    } else {
                        None
                    };
                    let mut read_start_col = if need_split_cols && info.has_read_start {
                        Some(BlobColumn::new(
                            cursor
                                .add_column("(INSDC:coord:zero)READ_START")
                                .context("missing READ_START column")?,
                        ))
                    } else {
                        None
                    };
                    let mut read_len_col = if need_split_cols && info.has_read_len {
                        Some(BlobColumn::new(
                            cursor
                                .add_column("(INSDC:coord:len)READ_LEN")
                                .context("missing READ_LEN column")?,
                        ))
                    } else {
                        None
                    };
                    let mut read_type_col = if need_read_type {
                        Some(BlobColumn::new(
                            cursor
                                .add_column("(INSDC:SRA:xread_type)READ_TYPE")
                                .context("missing READ_TYPE column")?,
                        ))
                    } else {
                        None
                    };
                    let mut name_col = if info.has_name && formatter.needs_name() {
                        Some(BlobColumn::new(
                            cursor.add_column("NAME").context("missing NAME column")?,
                        ))
                    } else {
                        None
                    };
                    let mut sg_col = if info.has_spot_group && formatter.needs_spot_group() {
                        Some(BlobColumn::new(
                            cursor
                                .add_column("SPOT_GROUP")
                                .context("missing SPOT_GROUP column")?,
                        ))
                    } else {
                        None
                    };

                    cursor.open().context("failed to open sequence cursor")?;

                    let mut compressor = BlockCompressor::new(cfg.compression)?;
                    let mut streams: BTreeMap<u32, Vec<u8>> = BTreeMap::new();
                    let mut read_buf = Vec::<u8>::with_capacity(512);
                    let mut qual_raw = Vec::<u8>::with_capacity(512);
                    let mut qual_ascii = Vec::<u8>::with_capacity(512);
                    let mut starts_buf = Vec::<i32>::with_capacity(8);
                    let mut lens_buf = Vec::<u32>::with_capacity(8);
                    let mut types_buf = Vec::<u8>::with_capacity(8);
                    let mut name_buf = Vec::<u8>::with_capacity(128);
                    let mut sg_buf = Vec::<u8>::with_capacity(64);

                    loop {
                        if gate.is_cancelled() {
                            break;
                        }
                        let idx = next_chunk.fetch_add(1, Ordering::Relaxed);
                        let Some(&(seq_id, start_row, end_row)) = chunks.get(idx) else {
                            break;
                        };
                        if !gate.wait_turn(seq_id) {
                            break;
                        }

                        for buf in streams.values_mut() {
                            buf.clear();
                        }
                        let mut c_stats = ChunkStats::default();

                        for row_id in start_row..end_row {
                            read_col.read_u8_slice_into(&cursor, row_id, &mut read_buf)?;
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

                            let (reads_in_spot, reads_out) = formatter.emit_spot(
                                &mut streams,
                                row_id,
                                &read_buf,
                                &qual_ascii,
                                &starts_buf,
                                &lens_buf,
                                &types_buf,
                                &name_buf,
                                &sg_buf,
                            )?;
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
