use std::fs::{self, File};
use std::io::Read;
use std::path::{Path, PathBuf};

use flate2::read::MultiGzDecoder;

use fastererq_dump::cli::{RunConfig, SplitMode};
use fastererq_dump::compress::{CompressionMode, BGZF_EOF_BLOCK};
use fastererq_dump::csra::run_csra;
use fastererq_dump::inspect::inspect_accession;
use fastererq_dump::unaligned::run_unaligned;
use fastererq_dump::{run, run_with_manager};
use fg_sra_vdb::manager::VdbManager;

fn test_sra_path(rel: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("external/sra-tools")
        .join(rel)
}

fn decode_gz(path: &Path) -> Vec<u8> {
    let f = File::open(path).expect("open gz output");
    let mut dec = MultiGzDecoder::new(f);
    let mut out = Vec::new();
    dec.read_to_end(&mut out).expect("decode gz");
    out
}

fn assert_valid_fastq(bytes: &[u8]) {
    let text = std::str::from_utf8(bytes).expect("FASTQ must be UTF-8");
    let lines: Vec<&str> = text.lines().collect();
    assert!(!lines.is_empty(), "FASTQ output must not be empty");
    assert_eq!(lines.len() % 4, 0, "FASTQ line count must be divisible by 4");
    for chunk in lines.chunks_exact(4) {
        assert!(chunk[0].starts_with('@'), "bad seq header: {}", chunk[0]);
        assert!(chunk[2].starts_with('+'), "bad qual header: {}", chunk[2]);
        assert_eq!(
            chunk[1].len(),
            chunk[3].len(),
            "seq len != qual len for {}",
            chunk[0]
        );
    }
}

fn assert_valid_fasta(bytes: &[u8]) {
    let text = std::str::from_utf8(bytes).expect("FASTA must be UTF-8");
    let lines: Vec<&str> = text.lines().collect();
    assert!(!lines.is_empty(), "FASTA output must not be empty");
    assert_eq!(lines.len() % 2, 0, "FASTA line count must be divisible by 2");
    for chunk in lines.chunks_exact(2) {
        assert!(chunk[0].starts_with('>'), "bad fasta header: {}", chunk[0]);
        assert!(!chunk[1].is_empty(), "empty fasta sequence");
    }
}

fn base_cfg(accession: &Path, out_base: &Path) -> RunConfig {
    RunConfig {
        accession: accession.to_string_lossy().into_owned(),
        accession_short: accession
            .file_stem()
            .unwrap()
            .to_string_lossy()
            .into_owned(),
        compression: CompressionMode::Gzip {
            level: 4,
            block_size: 65_536,
        },
        split_mode: SplitMode::Split3,
        fasta: false,
        use_stdout: false,
        skip_technical: true,
        min_read_len: 0,
        seq_defline: None,
        qual_defline: None,
        base_output: out_base.to_path_buf(),
        force: true,
        threads: 4,
        mem_limit: 2 * 1024 * 1024 * 1024,
        temp_dir: None,
        chunk_spots: 4096,
        progress: false,
        local_only: true,
        table: None,
    }
}

#[test]
fn flat_table_deterministic_across_threads_and_bgzf() {
    let sra = test_sra_path("test/external/vdb-validate/db/subdir/SRR139146/SRR139146.sra");
    let tmp = tempfile::tempdir().unwrap();

    let mut cfg1 = base_cfg(&sra, &tmp.path().join("t1.fastq.gz"));
    cfg1.threads = 1;
    cfg1.chunk_spots = 500;
    let stats1 = run(&cfg1).unwrap();
    assert!(stats1.spots_read > 0);

    let mut cfg8 = base_cfg(&sra, &tmp.path().join("t8.fastq.gz"));
    cfg8.threads = 8;
    cfg8.chunk_spots = 500;
    let stats8 = run(&cfg8).unwrap();
    assert_eq!(stats1.spots_read, stats8.spots_read);
    assert_eq!(stats1.reads_written, stats8.reads_written);
    assert_eq!(stats1.output_files.len(), stats8.output_files.len());

    for (f1, f8) in stats1.output_files.iter().zip(stats8.output_files.iter()) {
        let d1 = decode_gz(&f1.0);
        let d8 = decode_gz(&f8.0);
        assert_valid_fastq(&d1);
        assert_eq!(d1, d8, "t1 vs t8 mismatch for {:?}", f1.0);
    }

    // BGZF mode matches decompressed bytes and has valid framing + EOF marker
    let mut cfg_bgzf = base_cfg(&sra, &tmp.path().join("bgzf.fastq.gz"));
    cfg_bgzf.compression = CompressionMode::Bgzf { level: 4 };
    let stats_bgzf = run(&cfg_bgzf).unwrap();
    for (f1, fb) in stats1.output_files.iter().zip(stats_bgzf.output_files.iter()) {
        let raw_bgzf = fs::read(&fb.0).unwrap();
        assert!(raw_bgzf.ends_with(&BGZF_EOF_BLOCK));
        assert_eq!(decode_gz(&f1.0), decode_gz(&fb.0));
    }

    // FASTA mode
    let mut cfg_fa = base_cfg(&sra, &tmp.path().join("out.fasta.gz"));
    cfg_fa.fasta = true;
    let stats_fa = run(&cfg_fa).unwrap();
    for (p, _) in &stats_fa.output_files {
        assert_valid_fasta(&decode_gz(p));
    }
}

#[test]
fn csra_bucketed_matches_canonical_vdb_read_and_disk_buckets() {
    let sra = test_sra_path("libs/ngs-vdb/test/data/seq_spot_id_0.sra");
    let tmp = tempfile::tempdir().unwrap();

    let mgr = VdbManager::make_read().unwrap();
    mgr.disable_pagemap_thread().unwrap();
    let info = inspect_accession(&mgr, sra.to_str().unwrap(), None).unwrap();
    assert!(info.align_row_count > 0, "expected PRIMARY_ALIGNMENT rows");

    for mode in [
        SplitMode::Split3,
        SplitMode::SplitFiles,
        SplitMode::SplitSpot,
        SplitMode::ConcatenateReads,
    ] {
        let tag = format!("{mode:?}");

        // 1. In-memory cSRA 2-phase bucketed path (multi-threaded)
        let mut cfg_mem = base_cfg(&sra, &tmp.path().join(format!("{tag}_mem.fastq.gz")));
        cfg_mem.split_mode = mode;
        cfg_mem.threads = 6;
        cfg_mem.chunk_spots = 2048;
        let s_mem = run_csra(&mgr, &info, &cfg_mem).unwrap();

        // 2. Canonical VDB SEQUENCE.READ restoration via unaligned engine
        let mut cfg_canon = base_cfg(&sra, &tmp.path().join(format!("{tag}_canon.fastq.gz")));
        cfg_canon.split_mode = mode;
        cfg_canon.threads = 4;
        cfg_canon.chunk_spots = 2048;
        let s_canon = run_unaligned(&mgr, &info, &cfg_canon).unwrap();

        assert_eq!(s_mem.spots_read, s_canon.spots_read, "{tag} spots_read");
        assert_eq!(s_mem.reads_written, s_canon.reads_written, "{tag} reads_written");
        assert_eq!(
            s_mem.output_files.len(),
            s_canon.output_files.len(),
            "{tag} stream count"
        );

        for (fm, fc) in s_mem.output_files.iter().zip(s_canon.output_files.iter()) {
            let dm = decode_gz(&fm.0);
            let dc = decode_gz(&fc.0);
            assert_valid_fastq(&dm);
            assert_eq!(
                dm, dc,
                "cSRA bucketed output diverged from VDB SEQUENCE.READ for {tag} ({:?})",
                fm.0
            );
        }
    }

    // 3. Forced disk-backed bucket mode (--mem 1B) matches in-memory byte-for-byte
    let temp_bucket_root = tmp.path().join("buckets");
    let mut cfg_disk = base_cfg(&sra, &tmp.path().join("disk.fastq.gz"));
    cfg_disk.threads = 4;
    cfg_disk.mem_limit = 1;
    cfg_disk.temp_dir = Some(temp_bucket_root.clone());
    cfg_disk.chunk_spots = 2048;
    let s_disk = run_csra(&mgr, &info, &cfg_disk).unwrap();

    let mut cfg_ref = base_cfg(&sra, &tmp.path().join("ref.fastq.gz"));
    cfg_ref.threads = 1;
    cfg_ref.chunk_spots = 2048;
    let s_ref = run_csra(&mgr, &info, &cfg_ref).unwrap();

    assert_eq!(s_disk.output_files.len(), s_ref.output_files.len());
    for (fd, fr) in s_disk.output_files.iter().zip(s_ref.output_files.iter()) {
        assert_eq!(decode_gz(&fd.0), decode_gz(&fr.0));
    }

    // Confirm bucket temp directory was cleaned up
    let leftover: Vec<_> = fs::read_dir(&temp_bucket_root).unwrap().collect();
    assert!(leftover.is_empty(), "temp bucket dir not cleaned up: {leftover:?}");
}

#[test]
fn handles_directory_vdb_tables_small_dbs_and_overwrite_guard() {
    let tmp = tempfile::tempdir().unwrap();
    let mgr = VdbManager::make_read().unwrap();

    for rel in [
        "test/external/sra-info/input/MultiPlatform_Long.sra",
        "test/internal/sra-add-fp/input/Test_DB.sra",
        "test/internal/sra-add-fp/input/Test_Table.sra",
        "test/internal/read-filter-redact/input/2reads.sra",
        "test/internal/read-filter-redact/input/2spots.sra",
    ] {
        let sra = test_sra_path(rel);
        let name = sra.file_stem().unwrap().to_string_lossy().into_owned();
        let mut cfg = base_cfg(&sra, &tmp.path().join(format!("{name}.fastq.gz")));
        cfg.compression = CompressionMode::None;
        cfg.base_output = tmp.path().join(format!("{name}.fastq"));
        let stats = run_with_manager(&mgr, &cfg).unwrap();
        assert!(stats.spots_read > 0, "no spots read for {rel}");
        for (p, _) in &stats.output_files {
            let bytes = fs::read(p).unwrap();
            assert_valid_fastq(&bytes);
        }

        // Without force, second run must fail
        cfg.force = false;
        assert!(run_with_manager(&mgr, &cfg).is_err());
    }
}

#[test]
fn custom_deflines_and_min_read_len_filtering() {
    let sra = test_sra_path("test/external/vdb-validate/db/subdir/SRR139146/SRR139146.sra");
    let tmp = tempfile::tempdir().unwrap();
    let mgr = VdbManager::make_read().unwrap();

    let mut cfg = base_cfg(&sra, &tmp.path().join("custom.fastq.gz"));
    cfg.seq_defline = Some("@$ac_$si/$ri".to_string());
    cfg.qual_defline = Some("+".to_string());
    cfg.split_mode = SplitMode::SplitSpot;
    let stats_all = run_with_manager(&mgr, &cfg).unwrap();
    let decoded = decode_gz(&stats_all.output_files[0].0);
    assert_valid_fastq(&decoded);
    let text = std::str::from_utf8(&decoded).unwrap();
    let mut lines = text.lines();
    // In SRR139146, spot 1 read 1 is technical (skipped by default), so first biological read is read_id=2
    assert_eq!(lines.next().unwrap(), "@SRR139146_1/2");
    lines.next().unwrap();
    assert_eq!(lines.next().unwrap(), "+");

    // With include-technical (skip_technical = false), read 1 is emitted as read_id=1
    let mut cfg_tech = base_cfg(&sra, &tmp.path().join("tech.fastq.gz"));
    cfg_tech.seq_defline = Some("@$ac_$si/$ri".to_string());
    cfg_tech.qual_defline = Some("+".to_string());
    cfg_tech.split_mode = SplitMode::SplitSpot;
    cfg_tech.skip_technical = false;
    let stats_tech = run_with_manager(&mgr, &cfg_tech).unwrap();
    let decoded_tech = decode_gz(&stats_tech.output_files[0].0);
    assert_valid_fastq(&decoded_tech);
    assert!(stats_tech.reads_written > stats_all.reads_written);
    let text_tech = std::str::from_utf8(&decoded_tech).unwrap();
    assert_eq!(text_tech.lines().next().unwrap(), "@SRR139146_1/1");

    // Huge min_read_len filters out all reads
    let mut cfg_min = base_cfg(&sra, &tmp.path().join("filtered.fastq.gz"));
    cfg_min.min_read_len = 10_000;
    let stats_filtered = run_with_manager(&mgr, &cfg_min).unwrap();
    assert_eq!(stats_filtered.reads_written, 0);
    assert!(stats_filtered.output_files.is_empty());
}
