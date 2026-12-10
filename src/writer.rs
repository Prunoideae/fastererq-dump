use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Condvar, Mutex};
use std::time::Instant;

use anyhow::{bail, Context, Result};
use crossbeam_channel::Receiver;

use crate::cli::split_output_path;
use crate::compress::BGZF_EOF_BLOCK;

#[derive(Debug, Default, Clone)]
pub struct ChunkStats {
    pub spots_read: u64,
    pub reads_read: u64,
    pub reads_written: u64,
    pub uncompressed_bytes: u64,
    pub compressed_bytes: u64,
}

#[derive(Debug)]
pub struct ChunkOutput {
    pub seq_id: u64,
    pub streams: Vec<(u32, Vec<u8>)>,
    pub stats: ChunkStats,
}

#[derive(Debug, Default, Clone)]
pub struct RunStats {
    pub spots_read: u64,
    pub reads_read: u64,
    pub reads_written: u64,
    pub uncompressed_bytes: u64,
    pub compressed_bytes: u64,
    pub output_files: Vec<(PathBuf, u64)>,
}

struct GateState {
    next_seq_id: u64,
    cancelled: bool,
}

pub struct WindowGate {
    state: Mutex<GateState>,
    cvar: Condvar,
    max_in_flight: u64,
}

impl WindowGate {
    pub fn new(max_in_flight: u64) -> Self {
        Self {
            state: Mutex::new(GateState {
                next_seq_id: 0,
                cancelled: false,
            }),
            cvar: Condvar::new(),
            max_in_flight: max_in_flight.max(1),
        }
    }

    /// Block until `seq_id` enters the allowed in-flight window. Returns `false` if cancelled.
    pub fn wait_turn(&self, seq_id: u64) -> bool {
        let mut guard = self.state.lock().unwrap_or_else(|e| e.into_inner());
        while !guard.cancelled && seq_id >= guard.next_seq_id.saturating_add(self.max_in_flight) {
            guard = self.cvar.wait(guard).unwrap_or_else(|e| e.into_inner());
        }
        !guard.cancelled
    }

    pub fn advance(&self, next_seq_id: u64) {
        let mut guard = self.state.lock().unwrap_or_else(|e| e.into_inner());
        if next_seq_id > guard.next_seq_id {
            guard.next_seq_id = next_seq_id;
            self.cvar.notify_all();
        }
    }

    pub fn cancel(&self) {
        let mut guard = self.state.lock().unwrap_or_else(|e| e.into_inner());
        guard.cancelled = true;
        self.cvar.notify_all();
    }

    pub fn is_cancelled(&self) -> bool {
        let guard = self.state.lock().unwrap_or_else(|e| e.into_inner());
        guard.cancelled
    }
}

pub fn check_existing_outputs(base_output: &Path, use_stdout: bool, force: bool) -> Result<()> {
    if use_stdout || force {
        return Ok(());
    }
    for dst_id in [0u32, 1, 2] {
        let p = split_output_path(base_output, dst_id);
        if p.exists() {
            bail!(
                "output file '{}' already exists (use -f/--force to overwrite)",
                p.display()
            );
        }
    }
    Ok(())
}

struct OpenStream {
    path: PathBuf,
    writer: BufWriter<File>,
    bytes_written: u64,
}

pub struct OrderedWriter {
    base_output: PathBuf,
    use_stdout: bool,
    force: bool,
    is_bgzf: bool,
    total_spots: u64,
    progress: bool,
    gate: Arc<WindowGate>,
}

impl OrderedWriter {
    pub fn new(
        base_output: PathBuf,
        use_stdout: bool,
        force: bool,
        is_bgzf: bool,
        total_spots: u64,
        progress: bool,
        gate: Arc<WindowGate>,
    ) -> Self {
        Self {
            base_output,
            use_stdout,
            force,
            is_bgzf,
            total_spots,
            progress,
            gate,
        }
    }

    pub fn run(self, rx: Receiver<ChunkOutput>) -> Result<RunStats> {
        let res = self.run_inner(&rx);
        if res.is_err() {
            self.gate.cancel();
        }
        res
    }

    fn run_inner(&self, rx: &Receiver<ChunkOutput>) -> Result<RunStats> {
        let mut pending: BTreeMap<u64, ChunkOutput> = BTreeMap::new();
        let mut next_seq_id: u64 = 0;
        let mut file_streams: BTreeMap<u32, OpenStream> = BTreeMap::new();
        let mut stdout_writer: Option<BufWriter<io::Stdout>> = None;
        let mut stdout_bytes: u64 = 0;
        let mut stats = RunStats::default();
        let start = Instant::now();
        let mut last_report = Instant::now();

        for chunk in rx.iter() {
            pending.insert(chunk.seq_id, chunk);
            while let Some(ready) = pending.remove(&next_seq_id) {
                stats.spots_read += ready.stats.spots_read;
                stats.reads_read += ready.stats.reads_read;
                stats.reads_written += ready.stats.reads_written;
                stats.uncompressed_bytes += ready.stats.uncompressed_bytes;
                stats.compressed_bytes += ready.stats.compressed_bytes;

                for (dst_id, data) in ready.streams {
                    if data.is_empty() {
                        continue;
                    }
                    if self.use_stdout {
                        let w = stdout_writer.get_or_insert_with(|| {
                            BufWriter::with_capacity(1024 * 1024, io::stdout())
                        });
                        w.write_all(&data).context("failed writing to stdout")?;
                        stdout_bytes += data.len() as u64;
                    } else {
                        let stream = match file_streams.get_mut(&dst_id) {
                            Some(s) => s,
                            None => {
                                let path = split_output_path(&self.base_output, dst_id);
                                if !self.force && path.exists() {
                                    bail!(
                                        "output file '{}' already exists (use -f/--force to overwrite)",
                                        path.display()
                                    );
                                }
                                if let Some(parent) = path.parent() {
                                    if !parent.as_os_str().is_empty() {
                                        fs::create_dir_all(parent).with_context(|| {
                                            format!(
                                                "failed to create output directory '{}'",
                                                parent.display()
                                            )
                                        })?;
                                    }
                                }
                                let file = File::create(&path).with_context(|| {
                                    format!("failed to create output file '{}'", path.display())
                                })?;
                                file_streams.insert(
                                    dst_id,
                                    OpenStream {
                                        path,
                                        writer: BufWriter::with_capacity(1024 * 1024, file),
                                        bytes_written: 0,
                                    },
                                );
                                file_streams.get_mut(&dst_id).unwrap()
                            }
                        };
                        stream.writer.write_all(&data).with_context(|| {
                            format!("failed writing to '{}'", stream.path.display())
                        })?;
                        stream.bytes_written += data.len() as u64;
                    }
                }

                next_seq_id += 1;
                self.gate.advance(next_seq_id);

                if self.progress && last_report.elapsed().as_millis() >= 500 {
                    let pct = if self.total_spots > 0 {
                        (stats.spots_read as f64 / self.total_spots as f64) * 100.0
                    } else {
                        100.0
                    };
                    let elapsed = start.elapsed().as_secs_f64().max(0.001);
                    let mb_s = (stats.uncompressed_bytes as f64 / (1024.0 * 1024.0)) / elapsed;
                    eprint!(
                        "\rprogress: {}/{} spots ({:.1}%) | {:.1} MB/s raw",
                        stats.spots_read, self.total_spots, pct, mb_s
                    );
                    let _ = io::stderr().flush();
                    last_report = Instant::now();
                }
            }
        }

        if self.progress && stats.spots_read > 0 {
            eprintln!();
        }

        if let Some(mut w) = stdout_writer {
            if self.is_bgzf {
                w.write_all(&BGZF_EOF_BLOCK)
                    .context("failed writing BGZF EOF marker to stdout")?;
                stdout_bytes += BGZF_EOF_BLOCK.len() as u64;
                stats.compressed_bytes += BGZF_EOF_BLOCK.len() as u64;
            }
            w.flush().context("failed to flush stdout")?;
            stats
                .output_files
                .push((PathBuf::from("<stdout>"), stdout_bytes));
        }

        for (_, mut stream) in file_streams {
            if self.is_bgzf {
                stream
                    .writer
                    .write_all(&BGZF_EOF_BLOCK)
                    .with_context(|| {
                        format!(
                            "failed writing BGZF EOF marker to '{}'",
                            stream.path.display()
                        )
                    })?;
                stream.bytes_written += BGZF_EOF_BLOCK.len() as u64;
                stats.compressed_bytes += BGZF_EOF_BLOCK.len() as u64;
            }
            stream
                .writer
                .flush()
                .with_context(|| format!("failed to flush '{}'", stream.path.display()))?;
            stats
                .output_files
                .push((stream.path, stream.bytes_written));
        }

        Ok(stats)
    }
}
