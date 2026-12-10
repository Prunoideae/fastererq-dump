pub mod cli;
pub mod compress;
pub mod csra;
pub mod format;
pub mod inspect;
pub mod unaligned;
pub mod writer;

use anyhow::{bail, Context, Result};
use fg_sra_vdb::manager::{disable_remote_access, VdbManager};

use crate::cli::RunConfig;
use crate::inspect::{inspect_accession, ArchiveKind};
use crate::writer::RunStats;

pub fn run(cfg: &RunConfig) -> Result<RunStats> {
    if cfg.local_only {
        disable_remote_access().context("failed to disable VDB remote access")?;
    }
    let mgr = VdbManager::make_read().context("failed to initialize VDBManager")?;
    mgr.disable_pagemap_thread()
        .context("failed to disable VDB pagemap thread")?;
    run_with_manager(&mgr, cfg)
}

pub fn run_with_manager(mgr: &VdbManager, cfg: &RunConfig) -> Result<RunStats> {
    let info = inspect_accession(mgr, &cfg.accession, cfg.table.as_deref())?;
    if !cfg.fasta && !info.has_quality {
        bail!(
            "sequence table '{}' has no QUALITY column (use --fasta)",
            info.seq_table
        );
    }

    match info.kind {
        ArchiveKind::FlatTable | ArchiveKind::SraDb => unaligned::run_unaligned(mgr, &info, cfg),
        ArchiveKind::Csra => csra::run_csra(mgr, &info, cfg),
    }
}
