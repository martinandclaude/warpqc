use std::path::PathBuf;
use std::process::ExitCode;

use clap::{Args, Parser, Subcommand};

use warpqc::error::{Result, input};
use warpqc::metrics::Params;
use warpqc::pipeline::{DEFAULT_THRESHOLDS, RunConfig, TARGETED_THRESHOLDS, run};
use warpqc::reference::{DEFAULT_BIN_SIZE, Reference};
use warpqc::report::{Outputs, write_all};

#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

/// WarpQC: sequencing QC in one pass over aligner output (short reads) or a
/// BAM (long reads).
#[derive(Parser)]
#[command(name = "warpqc", version)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
#[allow(clippy::large_enum_variant)] // parsed once at startup
enum Cmd {
    /// Compute QC metrics and write the report files: from name-grouped
    /// SAM/BAM (short reads), or with --long-reads from a BAM in any order.
    Run(RunArgs),
    /// Scan a reference FASTA once and write the .warpqc cache.
    PrepareRef {
        /// Reference FASTA (with .fai).
        #[arg(long)]
        reference: PathBuf,
        /// Cache file to write.
        #[arg(long)]
        out: PathBuf,
        /// Bin size for the per-bin GC table (must match `run --bin-size`).
        #[arg(long, default_value_t = DEFAULT_BIN_SIZE)]
        bin_size: u32,
    },
    /// Rebuild the HTML and MultiQC files from a report (both, unless --html
    /// or --multiqc picks one), optionally re-evaluating qc_status with new
    /// thresholds (rewrites the JSON then).
    Render {
        /// Write only <prefix>.qc.html (with --multiqc: both).
        #[arg(long)]
        html: bool,
        /// Write only the MultiQC files (with --html: both).
        #[arg(long)]
        multiqc: bool,
        /// A <prefix>.qc.json written by `warpqc run`.
        #[arg(long)]
        json: PathBuf,
        /// Thresholds YAML to apply.
        #[arg(long)]
        thresholds: Option<PathBuf>,
        /// Output prefix [default: the JSON path without .qc.json].
        #[arg(long)]
        out: Option<PathBuf>,
    },
}

#[derive(Args)]
struct RunArgs {
    /// Sample name for the report.
    #[arg(long)]
    sample: String,
    /// Reference FASTA (with .fai); must match the @SQ lines. Required
    /// unless the input is an unaligned BAM (--long-reads).
    #[arg(long)]
    reference: Option<PathBuf>,
    /// Long-read mode (ONT, PacBio): the input is a BAM, coordinate-sorted
    /// or in any other order, aligned or unaligned. Adds read length,
    /// quality and identity; duplicates, insert size and lanes do not apply.
    #[arg(long)]
    long_reads: bool,
    /// Cache from `warpqc prepare-ref`, checked against the reference.
    #[arg(long)]
    ref_cache: Option<PathBuf>,
    /// Worker threads.
    #[arg(long, default_value_t = 8)]
    threads: usize,
    /// Analysis contigs: comma-separated list or a file with one per line
    /// [default: chr1-22, chrX, chrY, chrM].
    #[arg(long)]
    contigs: Option<String>,
    #[arg(long, default_value_t = 20)]
    min_mapq: u8,
    /// Base-quality filter for filtered depth [default: 20; 0 with
    /// --long-reads].
    #[arg(long)]
    min_bq: Option<u8>,
    /// Optical duplicate distance in pixels, per axis.
    #[arg(long, default_value_t = 2500)]
    optical_distance: u32,
    /// Do not keep the raw depth array (saves 2 bytes per analysis base).
    #[arg(long)]
    no_raw: bool,
    /// Depth thresholds for the "% of bases >= X" fields.
    #[arg(long, value_delimiter = ',')]
    depth_thresholds: Option<Vec<u32>>,
    /// Library name for the report [default: the sample name].
    #[arg(long)]
    library: Option<String>,
    /// Expected template (read pair) count; a mismatch fails the run.
    /// Also pre-sizes the duplicate table. With --long-reads: the expected
    /// number of reads (primary records).
    #[arg(long)]
    expect_reads: Option<u64>,
    /// Warn/fail bounds per JSON path (YAML); sets qc_status.
    #[arg(long)]
    thresholds: Option<PathBuf>,
    /// Bin size for PMAD and the GC curve.
    #[arg(long, default_value_t = DEFAULT_BIN_SIZE)]
    bin_size: u32,
    /// Targeted mode (WES, panels): BED of target intervals. Coverage is then
    /// over the targets and the report gains a `targets` section.
    #[arg(long)]
    targets: Option<PathBuf>,
    /// SNP panel for the sample-ID fingerprint (BED of 1-bp sites, or VCF).
    #[arg(long)]
    fingerprint_sites: Option<PathBuf>,
    /// Minimum depth for a fingerprint genotype call.
    #[arg(long, default_value_t = 10)]
    fingerprint_min_depth: u32,
    /// Common SNPs with population AF (VCF, e.g. GATK small_exac_common_3)
    /// for the contamination estimate.
    #[arg(long)]
    contamination_sites: Option<PathBuf>,
    /// Targeted mode: also write <out>.targets.tsv, one row per merged target.
    #[arg(long)]
    per_target: bool,
    /// Bases added to each side of every target.
    #[arg(long, default_value_t = 0)]
    target_padding: u64,
    /// Targeted mode: Picard's NEAR_DISTANCE for on/near/off-target bases.
    #[arg(long, default_value_t = 250)]
    near_distance: u64,
    /// BED of regions whose bins are left out of PMAD (blacklist, low mappability).
    #[arg(long)]
    exclude_bed: Option<PathBuf>,
    /// Also write <out>.qc.html.
    #[arg(long)]
    html: bool,
    /// Also write the MultiQC custom content (<out>.general_mqc.json,
    /// <out>.insert_mqc.json, <out>.coverage_mqc.json).
    #[arg(long)]
    multiqc: bool,
    /// Output prefix: writes <out>.qc.json, plus the --html / --multiqc files.
    #[arg(long)]
    out: PathBuf,
    /// Block size in bytes handed to each worker.
    #[arg(long, default_value_t = 4 << 20, hide = true)]
    block_size: usize,
    /// SAM or BAM path, or - for stdin (BAM only with --long-reads).
    input: String,
}

fn run_cmd(a: RunArgs) -> Result<()> {
    if a.threads == 0 {
        return Err(input("--threads must be at least 1"));
    }
    if a.per_target && a.targets.is_none() {
        return Err(input("--per-target needs --targets"));
    }
    let _ = rayon::ThreadPoolBuilder::new()
        .num_threads(a.threads)
        .build_global();
    if a.reference.is_none() && !a.long_reads {
        return Err(input("--reference is required"));
    }
    // An empty path means "none": only an unaligned BAM can do without.
    let mut cfg = RunConfig::new(
        &a.sample,
        a.reference.unwrap_or_default(),
        (a.input != "-").then(|| PathBuf::from(&a.input)),
    );
    cfg.long_reads = a.long_reads;
    cfg.ref_cache = a.ref_cache;
    cfg.contigs = a.contigs;
    cfg.threads = a.threads;
    cfg.params = Params {
        min_mapq: a.min_mapq,
        min_bq: a.min_bq.unwrap_or(if a.long_reads { 0 } else { 20 }),
        optical_distance: a.optical_distance,
        raw: !a.no_raw,
        near_distance: a.near_distance,
    };
    let default_thresholds = if a.targets.is_some() {
        TARGETED_THRESHOLDS
    } else {
        DEFAULT_THRESHOLDS
    };
    cfg.depth_thresholds = a
        .depth_thresholds
        .unwrap_or_else(|| default_thresholds.to_vec());
    cfg.library = a.library.unwrap_or_default();
    cfg.expect_reads = a.expect_reads;
    cfg.block_size = a.block_size;
    cfg.thresholds = a.thresholds;
    cfg.bin_size = a.bin_size;
    cfg.exclude_bed = a.exclude_bed;
    cfg.targets = a.targets;
    cfg.target_padding = a.target_padding;
    cfg.fingerprint_sites = a.fingerprint_sites;
    cfg.fingerprint_min_depth = a.fingerprint_min_depth;
    cfg.contamination_sites = a.contamination_sites;
    cfg.command = std::env::args().collect::<Vec<_>>().join(" ");
    let out = run(&cfg)?;
    let outputs = Outputs {
        html: a.html,
        multiqc: a.multiqc,
    };
    write_all(&out.report, &a.out, outputs)?;
    if a.per_target {
        let tsv = out
            .per_target_tsv
            .as_deref()
            .ok_or_else(|| input("--per-target needs --targets"))?;
        warpqc::report::write_atomic(
            &warpqc::report::with_suffix(&a.out, ".targets.tsv"),
            tsv.as_bytes(),
        )?;
    }
    Ok(())
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    let res = match cli.cmd {
        Cmd::Run(a) => run_cmd(a),
        Cmd::PrepareRef {
            reference,
            out,
            bin_size,
        } => Reference::from_fasta(&reference, bin_size).and_then(|r| r.write_cache(&out)),
        Cmd::Render {
            json,
            thresholds,
            out,
            html,
            multiqc,
        } => {
            let outputs = if html || multiqc {
                Outputs { html, multiqc }
            } else {
                Outputs::ALL
            };
            warpqc::report::render(&json, thresholds.as_deref(), out.as_deref(), outputs)
                .map(|_| ())
        }
    };
    match res {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("warpqc: {e}");
            ExitCode::from(e.exit_code() as u8)
        }
    }
}
