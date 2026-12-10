use std::time::Instant;

use anyhow::Result;
use clap::Parser;

use fastererq_dump::cli::{Cli, RunConfig};
use fastererq_dump::run;

fn main() {
    if let Err(err) = try_main() {
        eprintln!("error: {err:#}");
        std::process::exit(1);
    }
}

fn try_main() -> Result<()> {
    let cli = Cli::parse();
    let cfg = RunConfig::from_cli(cli)?;
    let start = Instant::now();
    let stats = run(&cfg)?;
    let elapsed = start.elapsed();

    if cfg.progress {
        let secs = elapsed.as_secs_f64().max(0.000_001);
        let raw_mb = stats.uncompressed_bytes as f64 / (1024.0 * 1024.0);
        let out_mb = stats.compressed_bytes as f64 / (1024.0 * 1024.0);
        let ratio = if stats.uncompressed_bytes > 0 {
            (stats.compressed_bytes as f64 / stats.uncompressed_bytes as f64) * 100.0
        } else {
            0.0
        };
        eprintln!("spots read      : {}", stats.spots_read);
        eprintln!("reads read      : {}", stats.reads_read);
        eprintln!("reads written   : {}", stats.reads_written);
        eprintln!(
            "raw size        : {:.2} MiB ({:.2} MiB/s)",
            raw_mb,
            raw_mb / secs
        );
        eprintln!(
            "output size     : {:.2} MiB ({:.1}% of raw) in {:.2}s",
            out_mb, ratio, secs
        );
        for (path, bytes) in &stats.output_files {
            eprintln!("wrote           : {} ({} bytes)", path.display(), bytes);
        }
    }

    Ok(())
}
