use std::collections::HashSet;

use anyhow::{bail, Context, Result};
use fg_sra_vdb::database::VTable;
use fg_sra_vdb::manager::{PathType, VdbManager};

/// Minimum alignment row count to use the two-phase cSRA lookup engine (matches fasterq-dump).
pub const CSRA_MIN_ALIGN_ROWS: u64 = 10_000;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ArchiveKind {
    FlatTable,
    SraDb,
    Csra,
}

#[derive(Debug, Clone)]
pub struct ArchiveInfo {
    pub kind: ArchiveKind,
    pub seq_table: String,
    pub seq_first_row: i64,
    pub seq_row_count: u64,
    pub align_first_row: i64,
    pub align_row_count: u64,
    pub avg_align_read_len: u64,
    pub has_read: bool,
    pub has_cmp_read: bool,
    pub has_quality: bool,
    pub has_name: bool,
    pub has_spot_group: bool,
    pub has_read_type: bool,
    pub has_read_start: bool,
    pub has_read_len: bool,
    pub has_primary_alignment_id: bool,
}

pub fn inspect_accession(
    mgr: &VdbManager,
    accession_path: &str,
    requested_table: Option<&str>,
) -> Result<ArchiveInfo> {
    let path_type = mgr
        .path_type(accession_path)
        .with_context(|| format!("failed to inspect path type for '{accession_path}'"))?;

    match path_type {
        PathType::Table => {
            let tbl = mgr
                .open_table_read(accession_path)
                .with_context(|| format!("failed to open VDB table '{accession_path}'"))?;
            inspect_table_only(&tbl, ArchiveKind::FlatTable, "SEQUENCE")
        }
        PathType::Database => {
            let db = mgr
                .open_db_read(accession_path)
                .with_context(|| format!("failed to open VDB database '{accession_path}'"))?;
            let tables: HashSet<String> = db
                .list_tables()
                .context("failed to list VDB database tables")?
                .into_iter()
                .collect();

            let has_prim = tables.contains("PRIMARY_ALIGNMENT");
            let has_ref = tables.contains("REFERENCE");

            let seq_table = if let Some(req) = requested_table {
                req.to_string()
            } else if !has_prim && !has_ref && tables.contains("CONSENSUS") {
                "CONSENSUS".to_string()
            } else if tables.contains("SEQUENCE") {
                "SEQUENCE".to_string()
            } else if tables.contains("CONSENSUS") {
                "CONSENSUS".to_string()
            } else {
                bail!(
                    "database '{accession_path}' has neither SEQUENCE nor CONSENSUS table (tables: {:?})",
                    tables
                );
            };

            let seq_tbl = db
                .open_table_read(&seq_table)
                .with_context(|| format!("failed to open sequence table '{seq_table}'"))?;
            let mut info = inspect_table_only(&seq_tbl, ArchiveKind::SraDb, &seq_table)?;

            if has_prim && has_ref && info.has_primary_alignment_id {
                if let Ok(align_tbl) = db.open_table_read("PRIMARY_ALIGNMENT") {
                    if let Ok((align_first, align_count, avg_len)) =
                        inspect_alignment_table(&align_tbl)
                    {
                        info.align_first_row = align_first;
                        info.align_row_count = align_count;
                        info.avg_align_read_len = avg_len;
                        if align_count >= CSRA_MIN_ALIGN_ROWS {
                            info.kind = ArchiveKind::Csra;
                        }
                    }
                }
            }

            Ok(info)
        }
        PathType::NotFound => bail!("accession or path not found: '{accession_path}'"),
        PathType::Other(code) => {
            bail!("unsupported VDB object type ({code}) for '{accession_path}'")
        }
    }
}

fn inspect_table_only(tbl: &VTable, kind: ArchiveKind, seq_table: &str) -> Result<ArchiveInfo> {
    let readable: HashSet<String> = tbl
        .list_readable_columns()
        .context("failed to list readable columns")?
        .into_iter()
        .collect();
    let physical: HashSet<String> = tbl
        .list_physical_columns()
        .unwrap_or_default()
        .into_iter()
        .collect();

    let has_read = readable.contains("READ");
    let has_cmp_read = physical.contains("CMP_READ") && readable.contains("CMP_READ");
    let has_quality = readable.contains("QUALITY");
    let has_name = readable.contains("NAME");
    let has_spot_group = readable.contains("SPOT_GROUP");
    let has_read_type = readable.contains("READ_TYPE");
    let has_read_start = readable.contains("READ_START");
    let has_read_len = readable.contains("READ_LEN");
    let has_primary_alignment_id = readable.contains("PRIMARY_ALIGNMENT_ID");

    if !has_read && !has_cmp_read {
        bail!("sequence table '{seq_table}' has no readable READ or CMP_READ column");
    }

    let cursor = tbl
        .create_cursor_read()
        .context("failed to create inspection cursor")?;
    let range_col = if has_primary_alignment_id {
        cursor.add_column("(I64)PRIMARY_ALIGNMENT_ID")
    } else if has_read {
        cursor.add_column("(INSDC:dna:text)READ")
    } else {
        cursor.add_column("(INSDC:dna:text)CMP_READ")
    }
    .context("failed to add range column during inspection")?;

    cursor
        .open()
        .context("failed to open inspection cursor on sequence table")?;
    let (seq_first_row, seq_row_count) = cursor
        .id_range(range_col)
        .context("failed to query sequence row range")?;

    Ok(ArchiveInfo {
        kind,
        seq_table: seq_table.to_string(),
        seq_first_row,
        seq_row_count,
        align_first_row: 0,
        align_row_count: 0,
        avg_align_read_len: 0,
        has_read,
        has_cmp_read,
        has_quality,
        has_name,
        has_spot_group,
        has_read_type,
        has_read_start,
        has_read_len,
        has_primary_alignment_id,
    })
}

fn inspect_alignment_table(tbl: &VTable) -> Result<(i64, u64, u64)> {
    let cursor = tbl
        .create_cursor_read()
        .context("failed to create PRIMARY_ALIGNMENT inspection cursor")?;
    let read_col = cursor
        .add_column("(INSDC:4na:bin)READ")
        .context("PRIMARY_ALIGNMENT missing (INSDC:4na:bin)READ")?;
    cursor
        .open()
        .context("failed to open PRIMARY_ALIGNMENT inspection cursor")?;
    let (first_row, row_count) = cursor
        .id_range(read_col)
        .context("failed to query PRIMARY_ALIGNMENT id_range")?;

    let sample_n = row_count.min(64) as i64;
    let mut sum_len: u64 = 0;
    let mut sampled: u64 = 0;
    let mut buf = Vec::new();
    for offset in 0..sample_n {
        if cursor
            .read_u8_slice_into(first_row + offset, read_col, &mut buf)
            .is_ok()
        {
            sum_len += buf.len() as u64;
            sampled += 1;
        }
    }
    let avg_len = if sampled > 0 {
        (sum_len / sampled).max(1)
    } else {
        100
    };
    Ok((first_row, row_count, avg_len))
}
