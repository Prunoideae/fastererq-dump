use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use clap::{ArgAction, Parser};

use crate::compress::CompressionMode;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SplitMode {
    Split3,
    SplitFiles,
    SplitSpot,
    ConcatenateReads,
}

#[derive(Debug, Parser)]
#[command(
    name = "fastererq-dump",
    version,
    about = "Fast SRA-to-FASTQ/FASTA dumper with streaming parallel gzip/BGZF output"
)]
pub struct Cli {
    /// SRA accession ID, local .sra file, or VDB directory path
    pub accession: String,

    /// Gzip-compress output (enabled by default; accepted for compatibility)
    #[arg(short = 'g', long = "gzip", action = ArgAction::SetTrue)]
    pub gzip: bool,

    /// Disable gzip compression and write uncompressed FASTQ/FASTA
    #[arg(long = "no-gzip", alias = "uncompressed", action = ArgAction::SetTrue)]
    pub no_gzip: bool,

    /// Emit BGZF-compatible blocked gzip output (64 KiB blocks + EOF marker)
    #[arg(long = "bgzf", action = ArgAction::SetTrue)]
    pub bgzf: bool,

    /// Compression level for libdeflate (1..=12)
    #[arg(short = 'l', long = "level", default_value_t = 4, value_parser = clap::value_parser!(u32).range(1..=12))]
    pub level: u32,

    /// Uncompressed bytes per independent gzip member (ignored when --bgzf is set)
    #[arg(long = "block-size", default_value_t = 262_144)]
    pub block_size: usize,

    /// Split spots into separate files for paired biological reads, singletons in unsuffixed file (default)
    #[arg(short = '3', long = "split-3", action = ArgAction::SetTrue)]
    pub split_3: bool,

    /// Write each read index into a separate file (_1, _2, ...)
    #[arg(short = 'S', long = "split-files", action = ArgAction::SetTrue)]
    pub split_files: bool,

    /// Split spots into individual reads in a single output file
    #[arg(short = 's', long = "split-spot", action = ArgAction::SetTrue)]
    pub split_spot: bool,

    /// Write whole unsplit spots into a single output file
    #[arg(long = "concatenate-reads", action = ArgAction::SetTrue)]
    pub concatenate_reads: bool,

    /// Produce FASTA output instead of FASTQ
    #[arg(long = "fasta", action = ArgAction::SetTrue)]
    pub fasta: bool,

    /// Write output to stdout (requires --split-spot or --concatenate-reads)
    #[arg(short = 'Z', long = "stdout", action = ArgAction::SetTrue)]
    pub stdout: bool,

    /// Skip technical reads (default)
    #[arg(long = "skip-technical", action = ArgAction::SetTrue)]
    pub skip_technical: bool,

    /// Include technical reads
    #[arg(long = "include-technical", action = ArgAction::SetTrue)]
    pub include_technical: bool,

    /// Minimum read length filter
    #[arg(short = 'M', long = "min-read-len", default_value_t = 0)]
    pub min_read_len: u32,

    /// Custom defline template for sequences ($ac, $sn, $si, $ri, $rl, $sg)
    #[arg(long = "seq-defline")]
    pub seq_defline: Option<String>,

    /// Custom defline template for qualities ($ac, $sn, $si, $ri, $rl, $sg)
    #[arg(long = "qual-defline")]
    pub qual_defline: Option<String>,

    /// Output directory (created if missing)
    #[arg(short = 'O', long = "outdir")]
    pub outdir: Option<PathBuf>,

    /// Custom base output file path
    #[arg(short = 'o', long = "outfile")]
    pub outfile: Option<PathBuf>,

    /// Overwrite existing output files
    #[arg(short = 'f', long = "force", action = ArgAction::SetTrue)]
    pub force: bool,

    /// Number of worker threads
    #[arg(short = 'e', long = "threads")]
    pub threads: Option<usize>,

    /// Memory budget for cSRA alignment lookup (supports K/M/G/T suffixes)
    #[arg(short = 'm', long = "mem", default_value = "2G")]
    pub mem: String,

    /// Temporary directory (used only when cSRA lookup exceeds --mem)
    #[arg(short = 't', long = "temp")]
    pub temp: Option<PathBuf>,

    /// Number of SEQUENCE spots per compressed work chunk
    #[arg(long = "chunk-spots", default_value_t = 32_768)]
    pub chunk_spots: u64,

    /// Show progress and summary metrics on stderr
    #[arg(short = 'p', long = "progress", action = ArgAction::SetTrue)]
    pub progress: bool,

    /// Disable remote VDB network resolution (local files/repositories only)
    #[arg(long = "local-only", action = ArgAction::SetTrue)]
    pub local_only: bool,

    /// Sequence table name override (e.g. SEQUENCE or CONSENSUS)
    #[arg(long = "table")]
    pub table: Option<String>,
}

#[derive(Debug, Clone)]
pub struct RunConfig {
    pub accession: String,
    pub accession_short: String,
    pub compression: CompressionMode,
    pub split_mode: SplitMode,
    pub fasta: bool,
    pub use_stdout: bool,
    pub skip_technical: bool,
    pub min_read_len: u32,
    pub seq_defline: Option<String>,
    pub qual_defline: Option<String>,
    pub base_output: PathBuf,
    pub force: bool,
    pub threads: usize,
    pub mem_limit: usize,
    pub temp_dir: Option<PathBuf>,
    pub chunk_spots: u64,
    pub progress: bool,
    pub local_only: bool,
    pub table: Option<String>,
}

impl RunConfig {
    pub fn from_cli(cli: Cli) -> Result<Self> {
        if cli.chunk_spots == 0 {
            bail!("--chunk-spots must be greater than 0");
        }
        if cli.block_size == 0 {
            bail!("--block-size must be greater than 0");
        }
        if cli.split_spot && cli.split_files {
            bail!("--split-spot and --split-files exclude each other");
        }

        let mut split_mode = if cli.split_3 {
            SplitMode::Split3
        } else if cli.split_files {
            SplitMode::SplitFiles
        } else if cli.split_spot {
            SplitMode::SplitSpot
        } else if cli.concatenate_reads {
            SplitMode::ConcatenateReads
        } else {
            SplitMode::Split3
        };

        let skip_technical = !cli.include_technical;
        if split_mode == SplitMode::Split3 && !skip_technical {
            eprintln!(
                "split-3-mode cannot be combined with include-technical -> switching to split-file-mode"
            );
            split_mode = SplitMode::SplitFiles;
        }

        if cli.stdout && matches!(split_mode, SplitMode::Split3 | SplitMode::SplitFiles) {
            bail!(
                "--stdout (-Z) cannot be used with --split-3 or --split-files; use --split-spot or --concatenate-reads"
            );
        }

        let compression = if cli.no_gzip {
            CompressionMode::None
        } else if cli.bgzf {
            CompressionMode::Bgzf { level: cli.level }
        } else {
            CompressionMode::Gzip {
                level: cli.level,
                block_size: cli.block_size,
            }
        };

        let accession_short = derive_short_accession(&cli.accession);
        let default_ext = match (cli.fasta, compression) {
            (true, CompressionMode::None) => "fasta",
            (true, _) => "fasta.gz",
            (false, CompressionMode::None) => "fastq",
            (false, _) => "fastq.gz",
        };

        let base_output = match (cli.outdir.as_ref(), cli.outfile.as_ref()) {
            (Some(dir), Some(file)) => {
                if file.is_absolute() {
                    file.clone()
                } else {
                    dir.join(file)
                }
            }
            (Some(dir), None) => dir.join(format!("{accession_short}.{default_ext}")),
            (None, Some(file)) => file.clone(),
            (None, None) => PathBuf::from(format!("{accession_short}.{default_ext}")),
        };

        let threads = cli
            .threads
            .unwrap_or_else(|| {
                std::thread::available_parallelism()
                    .map(|n| n.get().min(16))
                    .unwrap_or(6)
            })
            .max(1);

        let mem_limit = parse_mem_size(&cli.mem)
            .with_context(|| format!("invalid --mem value '{}'", cli.mem))?;

        Ok(Self {
            accession: cli.accession,
            accession_short,
            compression,
            split_mode,
            fasta: cli.fasta,
            use_stdout: cli.stdout,
            skip_technical,
            min_read_len: cli.min_read_len,
            seq_defline: cli.seq_defline,
            qual_defline: cli.qual_defline,
            base_output,
            force: cli.force,
            threads,
            mem_limit,
            temp_dir: cli.temp,
            chunk_spots: cli.chunk_spots,
            progress: cli.progress,
            local_only: cli.local_only,
            table: cli.table,
        })
    }
}

pub fn derive_short_accession(path: &str) -> String {
    let trimmed = path.trim_end_matches(['/', '\\']);
    let base = Path::new(trimmed)
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or(trimmed);
    for suffix in [".sralite", ".sra"] {
        if let Some(stripped) = base.strip_suffix(suffix) {
            if !stripped.is_empty() {
                return stripped.to_string();
            }
        }
    }
    if base.is_empty() {
        "output".to_string()
    } else {
        base.to_string()
    }
}

pub fn split_output_path(base: &Path, dst_id: u32) -> PathBuf {
    if dst_id == 0 {
        return base.to_path_buf();
    }
    let Some(name) = base.file_name().and_then(|s| s.to_str()) else {
        return base.to_path_buf();
    };
    let parent = base.parent();
    let known_suffixes = [
        ".fastq.gz",
        ".fq.gz",
        ".fasta.gz",
        ".fa.gz",
        ".fastq",
        ".fq",
        ".fasta",
        ".fa",
    ];
    let new_name = if let Some(ext) = known_suffixes.iter().find(|ext| name.ends_with(*ext)) {
        let stem = &name[..name.len() - ext.len()];
        format!("{stem}_{dst_id}{ext}")
    } else if let Some(dot_idx) = name.rfind('.') {
        if dot_idx > 0 {
            let (stem, ext) = name.split_at(dot_idx);
            format!("{stem}_{dst_id}{ext}")
        } else {
            format!("{name}_{dst_id}")
        }
    } else {
        format!("{name}_{dst_id}")
    };

    match parent {
        Some(p) if !p.as_os_str().is_empty() => p.join(new_name),
        _ => PathBuf::from(new_name),
    }
}

pub fn parse_mem_size(s: &str) -> Result<usize> {
    let trimmed = s.trim();
    if trimmed.is_empty() {
        bail!("empty memory size");
    }
    let (num_str, mult): (&str, u128) = match trimmed.as_bytes().last().copied() {
        Some(b'k' | b'K') => (&trimmed[..trimmed.len() - 1], 1024),
        Some(b'm' | b'M') => (&trimmed[..trimmed.len() - 1], 1024 * 1024),
        Some(b'g' | b'G') => (&trimmed[..trimmed.len() - 1], 1024 * 1024 * 1024),
        Some(b't' | b'T') => (&trimmed[..trimmed.len() - 1], 1024 * 1024 * 1024 * 1024),
        Some(b'b' | b'B') => (&trimmed[..trimmed.len() - 1], 1),
        _ => (trimmed, 1),
    };
    let val: u128 = num_str.trim().parse().context("expected integer size")?;
    let bytes = val.checked_mul(mult).context("memory size overflow")?;
    usize::try_from(bytes).context("memory size exceeds platform address space")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn short_accession_strips_dirs_and_sra_suffix() {
        assert_eq!(derive_short_accession("SRR000001"), "SRR000001");
        assert_eq!(derive_short_accession("/tmp/foo/SRR139146.sra"), "SRR139146");
        assert_eq!(
            derive_short_accession("/tmp/foo/MultiPlatform_Long.sra/"),
            "MultiPlatform_Long"
        );
        assert_eq!(derive_short_accession("foo/bar.sralite"), "bar");
    }

    #[test]
    fn split_output_path_inserts_before_known_extensions() {
        assert_eq!(
            split_output_path(Path::new("out/SRR000001.fastq.gz"), 0),
            PathBuf::from("out/SRR000001.fastq.gz")
        );
        assert_eq!(
            split_output_path(Path::new("out/SRR000001.fastq.gz"), 1),
            PathBuf::from("out/SRR000001_1.fastq.gz")
        );
        assert_eq!(
            split_output_path(Path::new("SRR000001.fastq"), 2),
            PathBuf::from("SRR000001_2.fastq")
        );
        assert_eq!(
            split_output_path(Path::new("custom.fasta.gz"), 1),
            PathBuf::from("custom_1.fasta.gz")
        );
        assert_eq!(
            split_output_path(Path::new("custom.txt"), 2),
            PathBuf::from("custom_2.txt")
        );
        assert_eq!(
            split_output_path(Path::new("noext"), 1),
            PathBuf::from("noext_1")
        );
    }

    #[test]
    fn parse_mem_size_handles_suffixes() {
        assert_eq!(parse_mem_size("1024").unwrap(), 1024);
        assert_eq!(parse_mem_size("512K").unwrap(), 512 * 1024);
        assert_eq!(parse_mem_size("50m").unwrap(), 50 * 1024 * 1024);
        assert_eq!(parse_mem_size("2G").unwrap(), 2 * 1024 * 1024 * 1024);
        assert!(parse_mem_size("abc").is_err());
    }
}
