# fastererq-dump

**Repository generated using `gemini-4-neon` in Antigravity**

A fast Rust SRA-to-FASTQ/FASTA extractor designed to solve `fasterq-dump`'s main disk-space and compression bottleneck: **streaming multi-threaded gzip / BGZF output with zero uncompressed temporary FASTQ files**.

## Why fastererq-dump?

`fasterq-dump` writes uncompressed per-thread FASTQ scratch files and concatenates them into uncompressed FASTQ files on disk (typically requiring 8–10x the `.sra` archive size in free space), forcing users to compress separately afterward with `pigz`/`gzip`.

`fastererq-dump` eliminates that overhead:

- **Zero uncompressed temp FASTQ files**: Worker threads format spots in memory into bounded chunks (`--chunk-spots`) and compress each chunk in parallel with SIMD-accelerated `libdeflater` before sending bytes to a dedicated `OrderedWriter` thread.
- **Parallel gzip & BGZF output**: Emits standard concatenatable gzip streams (`256 KiB` members by default) or BGZF-compatible blocked gzip (`--bgzf`, `64 KiB` blocks + 28-byte EOF marker) directly to `.fastq.gz` / `.fasta.gz` files (or `--stdout`).
- **Fast VDB I/O**: Links vendored `libncbi-vdb` with `zlib-ng` via `fg-sra-vdb`, disables background pagemap thread contention, and reads sequential columns directly from VDB blobs (`BlobColumn`).
- **Range-bucketed cSRA lookup**: For aligned cSRA archives (`PRIMARY_ALIGNMENT` >= 10,000 rows), reads `(INSDC:4na:bin)READ` directly, partitions 4na-packed records into `SEQ_SPOT_ID` range buckets (in RAM within `--mem`, or single-pass bucket files under `--temp` that are unlinked as each bucket finishes), avoiding multi-pass merge-sorts.

## Building

Requires a Rust toolchain, C/C++ compiler, `cmake`, `make`, `patch`, and `libclang`.

```bash
cargo build --release
```

On Linux distributions where `libclang.so.1` is installed without Clang's builtin resource headers (no unversioned `libclang.so` or `clang` include dir), pass `LIBCLANG_PATH` and GCC's include directory to `bindgen`:

```bash
LIBCLANG_PATH=/usr/lib/llvm-18/lib \
BINDGEN_EXTRA_CLANG_ARGS="-isystem /usr/lib/gcc/x86_64-linux-gnu/13/include" \
cargo build --release
```

The compiled binary is at `target/release/fastererq-dump`.

## Usage

```bash
# Default: split-3 gzipped FASTQ output (*_1.fastq.gz, *_2.fastq.gz, *.fastq.gz)
fastererq-dump SRR000001 -O ./out -p

# BGZF output (samtools/htslib compatible) at compression level 6 with 8 threads
fastererq-dump path/to/run.sra --bgzf -l 6 -e 8 -O ./out -p

# Stream split-spot gzipped FASTQ to stdout
fastererq-dump path/to/run.sra --split-spot -Z > reads.fastq.gz

# Uncompressed FASTQ or FASTA output
fastererq-dump path/to/run.sra --no-gzip -O ./out
fastererq-dump path/to/run.sra --fasta -O ./out

# Constrain cSRA lookup memory budget and specify scratch dir for spill buckets
fastererq-dump path/to/csra.sra -m 512M -t /tmp/scratch -O ./out

# Local-only mode (disable remote NCBI network lookups)
fastererq-dump path/to/run.sra --local-only -O ./out
```

### Key Options

- `-g, --gzip` / `--no-gzip`: Gzip compression is enabled by default; pass `--no-gzip` for plain FASTQ/FASTA.
- `--bgzf`: Emit BGZF blocks (`65,280` raw bytes/block + 28-byte EOF block).
- `-l, --level <1..=12>`: `libdeflate` compression level (default `4`).
- `-3, --split-3` (default), `-S, --split-files`, `-s, --split-spot`, `--concatenate-reads`: Read splitting modes matching `fasterq-dump`.
- `--fasta`, `-Z, --stdout`, `-O, --outdir`, `-o, --outfile`, `-f, --force`: Output format and path controls.
- `-e, --threads`: Worker thread count (defaults to `min(available_parallelism, 16)`).
- `-m, --mem`: Memory budget for cSRA alignment lookup (default `2G`; spills to range buckets in `-t, --temp` if exceeded).
- `--skip-technical` (default) / `--include-technical`, `-M, --min-read-len`, `--seq-defline`, `--qual-defline`: Read filtering and deflines (`$ac`, `$sn`, `$si`, `$ri`, `$rl`, `$sg`).
