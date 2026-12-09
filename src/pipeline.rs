//! `warpqc run`: reader thread -> N workers -> merge -> final sweep.

use std::collections::BTreeMap;
use std::io::{BufRead, BufReader};
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, Ordering};

use crate::error::{IoContext, Result, input};
use crate::input::bamraw::{BamReader, RecordBlock, decode, for_each_record};
use crate::input::group::Grouper;
use crate::input::header::Header;
use crate::input::sam::{Blocker, LineSource, OrderStats, SamSource};
use crate::metrics::bins::BinLayout;
use crate::metrics::coverage::Coverage;
use crate::metrics::dups::DupTable;
use crate::metrics::long::{self, DiffCoverage, LongReadsReport, bin_depth_sums};
use crate::metrics::optical::{DupAnalysis, analyze_group};
use crate::metrics::pileup::{Pileup, PileupRule};
use crate::metrics::{Lanes, Layout, Local, Params, Shared, UNKNOWN_LANE, process};
use crate::record::{Aln, TidMap};
use crate::reference::{AnalysisSet, Reference};
use crate::report::json::*;
use crate::report::thresholds::Thresholds;
use crate::sites::SiteSet;
use crate::summary::identity::{self, IdentityReport};
use crate::summary::{depth, library, targets, uniformity};
use crate::targets::TargetSet;

pub const DEFAULT_THRESHOLDS: [u32; 8] = [1, 5, 10, 15, 20, 30, 50, 100];
/// Depth thresholds for targeted runs when none are given.
pub const TARGETED_THRESHOLDS: [u32; 8] = [1, 10, 20, 30, 50, 100, 250, 500];
/// With more unparseable read names than this fraction, optical duplicate
/// detection is reported as disabled.
const MAX_UNPARSED_FOR_OPTICAL: f64 = 0.5;

#[derive(Debug, Clone)]
pub struct RunConfig {
    pub sample: String,
    /// `None` reads stdin.
    pub input: Option<PathBuf>,
    pub reference: PathBuf,
    pub ref_cache: Option<PathBuf>,
    pub contigs: Option<String>,
    pub threads: usize,
    pub params: Params,
    pub depth_thresholds: Vec<u32>,
    pub library: String,
    pub expect_reads: Option<u64>,
    pub block_size: usize,
    pub bin_size: u32,
    pub exclude_bed: Option<PathBuf>,
    /// Targeted mode: BED of target intervals.
    pub targets: Option<PathBuf>,
    pub target_padding: u64,
    pub fingerprint_sites: Option<PathBuf>,
    pub fingerprint_min_depth: u32,
    pub contamination_sites: Option<PathBuf>,
    pub thresholds: Option<PathBuf>,
    pub command: String,
    /// Keep copies of the depth arrays in the outcome (tests).
    pub keep_depth: bool,
    /// Long-read mode: the input is a BAM in any order, aligned or not.
    pub long_reads: bool,
}

impl RunConfig {
    pub fn new(sample: &str, reference: PathBuf, input: Option<PathBuf>) -> RunConfig {
        RunConfig {
            sample: sample.into(),
            input,
            reference,
            ref_cache: None,
            contigs: None,
            threads: 4,
            params: Params::default(),
            depth_thresholds: DEFAULT_THRESHOLDS.to_vec(),
            library: String::new(),
            expect_reads: None,
            block_size: 4 << 20,
            bin_size: crate::reference::DEFAULT_BIN_SIZE,
            exclude_bed: None,
            targets: None,
            target_padding: 0,
            fingerprint_sites: None,
            fingerprint_min_depth: crate::summary::identity::FP_MIN_DEPTH,
            contamination_sites: None,
            thresholds: None,
            command: String::new(),
            keep_depth: false,
            long_reads: false,
        }
    }
}

pub struct Outcome {
    pub report: Report,
    /// Header tid order, analysis contigs only: (name, filtered, raw).
    pub depth: Vec<(String, Vec<u16>, Option<Vec<u16>>)>,
    /// Binned contigs: (name, read-start counts, usable).
    pub bins: Vec<(String, Vec<u32>, Vec<bool>)>,
    /// Targeted mode: the per-target table (`--per-target`).
    pub per_target_tsv: Option<String>,
}

impl<S: LineSource + ?Sized> LineSource for Box<S> {
    fn header(&self) -> &str {
        (**self).header()
    }
    fn next_line(&mut self, buf: &mut Vec<u8>) -> Result<bool> {
        (**self).next_line(buf)
    }
}

fn open_input(path: Option<&PathBuf>) -> Result<Box<dyn LineSource>> {
    let (mut r, name): (Box<dyn BufRead + Send>, String) = match path {
        None => (
            Box::new(BufReader::with_capacity(1 << 22, std::io::stdin())),
            "stdin".into(),
        ),
        Some(p) => (
            Box::new(BufReader::with_capacity(
                1 << 22,
                std::fs::File::open(p).ctx(format!("opening {}", p.display()))?,
            )),
            p.display().to_string(),
        ),
    };
    let head = r.fill_buf().ctx(format!("reading {name}"))?;
    if head.starts_with(&[0x1f, 0x8b]) {
        return crate::input::bam::open(r);
    }
    Ok(Box::new(SamSource::new(r)?))
}

pub fn run(cfg: &RunConfig) -> Result<Outcome> {
    if cfg.long_reads {
        run_long(cfg)
    } else {
        run_short(cfg)
    }
}

fn load_reference(cfg: &RunConfig) -> Result<(Reference, Option<String>, AnalysisSet)> {
    if cfg.reference.as_os_str().is_empty() {
        return Err(input("--reference is required for aligned input"));
    }
    let (reference, warning) =
        Reference::load(&cfg.reference, cfg.ref_cache.as_deref(), cfg.bin_size)?;
    let set = AnalysisSet::resolve(&reference, cfg.contigs.as_deref())?;
    Ok((reference, warning, set))
}

struct Prepared {
    shared: Shared,
    targets: Option<TargetSet>,
    thresholds: Option<Thresholds>,
    warnings: Vec<String>,
}

/// Everything that is built from the header and the options before the
/// first record is read. Threshold paths are checked here.
fn prepare(
    cfg: &RunConfig,
    header: &Header,
    tid_to_ref: &[usize],
    reference: &Reference,
    set: &AnalysisSet,
    ref_warning: Option<String>,
    mode: Mode,
) -> Result<Prepared> {
    let targets = match &cfg.targets {
        Some(p) => {
            let names = header.names();
            let lens: Vec<u64> = header.sq.iter().map(|(_, l)| *l).collect();
            let analysis: Vec<bool> = tid_to_ref.iter().map(|r| set.contigs.contains(r)).collect();
            Some(TargetSet::load(
                p,
                &names,
                &lens,
                &analysis,
                cfg.target_padding,
            )?)
        }
        None => None,
    };
    let layout = Layout::new(reference, set, tid_to_ref, targets.as_ref())?;

    let thresholds = match &cfg.thresholds {
        Some(p) => {
            let t = Thresholds::load(p)?;
            let names: Vec<String> = layout
                .analysis
                .iter()
                .map(|&t| layout.names[t as usize].clone())
                .collect();
            t.validate(&Report::skeleton(
                mode,
                &cfg.depth_thresholds,
                &names,
                cfg.params.raw,
                layout.targeted,
                cfg.fingerprint_sites.is_some(),
                cfg.contamination_sites.is_some(),
            ))?;
            Some(t)
        }
        None => None,
    };

    let mut warnings: Vec<String> = ref_warning.into_iter().collect();
    if let (Some(t), Some(p)) = (&targets, &cfg.targets)
        && let Some(w) = t.warning(p)
    {
        warnings.push(w);
    }
    let mut bins = BinLayout::new(&layout, reference, tid_to_ref);
    if let Some(bed) = &cfg.exclude_bed
        && let Some(w) = bins.exclude_bed(bed, &layout)?
    {
        warnings.push(w);
    }
    if !set.missing_defaults.is_empty() {
        warnings.push(format!(
            "default analysis contigs not in the reference: {}",
            set.missing_defaults.join(", ")
        ));
    }

    let load_sites =
        |p: &PathBuf, rule: PileupRule, warnings: &mut Vec<String>| -> Result<Pileup> {
            let sites = SiteSet::load(p, &header.names(), &cfg.reference)?;
            if let Some(w) = sites.warning() {
                warnings.push(w);
            }
            Ok(Pileup { sites, rule })
        };
    let fingerprint = match &cfg.fingerprint_sites {
        Some(p) => Some(load_sites(
            p,
            PileupRule::filtered(cfg.params.min_mapq, cfg.params.min_bq),
            &mut warnings,
        )?),
        None => None,
    };
    let contamination = match &cfg.contamination_sites {
        Some(p) => Some(load_sites(p, PileupRule::gatk(), &mut warnings)?),
        None => None,
    };
    let n_target_segs = if layout.targeted {
        layout.seg_count()
    } else {
        0
    };
    let long = mode != Mode::Short;
    let shared = Shared {
        // Long reads fill difference arrays; the depth arrays are made from
        // them at end of stream.
        coverage: if long {
            Coverage::empty()
        } else {
            Coverage::new(&layout, cfg.params.raw)
        },
        diff: long.then(|| DiffCoverage::new(&layout, cfg.params.raw)),
        layout,
        params: cfg.params.clone(),
        library: 0,
        lanes: Lanes::default(),
        dups: DupTable::new(if long { None } else { cfg.expect_reads }),
        bins,
        fingerprint,
        contamination,
        target_reads: (0..n_target_segs)
            .map(|_| std::sync::atomic::AtomicU32::new(0))
            .collect(),
    };
    Ok(Prepared {
        shared,
        targets,
        thresholds,
        warnings,
    })
}

fn check_expected(cfg: &RunConfig, got: u64, what: &str) -> Result<()> {
    if let Some(expect) = cfg.expect_reads
        && got != expect
    {
        return Err(input(format!(
            "read {got} {what} but --expect-reads is {expect}; the stream was truncated or the count is wrong"
        )));
    }
    Ok(())
}

fn run_short(cfg: &RunConfig) -> Result<Outcome> {
    let (reference, ref_warning, set) = load_reference(cfg)?;
    let src = open_input(cfg.input.as_ref())?;
    let header = Header::parse(src.header())?;
    let tid_to_ref = header.check(&reference)?;
    let p = prepare(
        cfg,
        &header,
        &tid_to_ref,
        &reference,
        &set,
        ref_warning,
        Mode::Short,
    )?;
    let tids = TidMap::new(&header.names());
    let (order, local) = stream(src, &p.shared, &tids, cfg)?;
    check_expected(cfg, order.templates, "templates")?;
    let mut out = finish(
        p.shared,
        local,
        order,
        &reference,
        cfg,
        p.targets.as_ref(),
        p.warnings,
        None,
    )?;
    if let Some(t) = &p.thresholds {
        out.report.apply_thresholds(t);
    }
    Ok(out)
}

fn open_bam(cfg: &RunConfig) -> Result<BamReader> {
    let src: Box<dyn std::io::Read + Send> = match &cfg.input {
        None => Box::new(std::io::stdin()),
        Some(p) => Box::new(std::fs::File::open(p).ctx(format!("opening {}", p.display()))?),
    };
    BamReader::open(src, cfg.threads.max(1), cfg.block_size)
}

fn run_long(cfg: &RunConfig) -> Result<Outcome> {
    let reader = open_bam(cfg)?;
    let header = Header::parse(&reader.header)?;
    if header.sq.is_empty() {
        return run_unaligned(cfg, reader);
    }
    let (reference, ref_warning, set) = load_reference(cfg)?;
    let tid_to_ref = header.check_sq(&reference)?;
    let mut p = prepare(
        cfg,
        &header,
        &tid_to_ref,
        &reference,
        &set,
        ref_warning,
        Mode::Long,
    )?;
    // Bases are decoded only where something reads them: the pileups, and
    // the rule that an N base has quality 0.
    let need_seq =
        p.shared.fingerprint.is_some() || p.shared.contamination.is_some() || cfg.params.min_bq > 0;
    let mut local = stream_long(reader, Some(&p.shared), need_seq, cfg)?;
    check_expected(cfg, local.long.reads, "reads")?;

    let sh = &mut p.shared;
    let diff = sh.diff.take().expect("long-read mode has diff arrays");
    let (filtered, capped) = diff.filtered.into_depth(&sh.layout);
    local.excl.capped += capped;
    let raw = diff.raw.map(|r| r.into_depth(&sh.layout).0);
    sh.coverage = Coverage { filtered, raw };
    local.bin_counts = bin_depth_sums(&sh.bins, &sh.layout, sh.coverage.filtered.as_slice());

    let order = OrderStats {
        templates: local.long.reads,
        incomplete: 0,
    };
    let long = local.long.report(true);
    let mut out = finish(
        p.shared,
        local,
        order,
        &reference,
        cfg,
        p.targets.as_ref(),
        p.warnings,
        Some(long),
    )?;
    if let Some(t) = &p.thresholds {
        out.report.apply_thresholds(t);
    }
    Ok(out)
}

/// An unaligned BAM (no reference sequences in the header): read-level
/// metrics only, and no reference is needed.
fn run_unaligned(cfg: &RunConfig, reader: BamReader) -> Result<Outcome> {
    let thresholds = match &cfg.thresholds {
        Some(p) => {
            let t = Thresholds::load(p)?;
            t.validate(&Report::skeleton(
                Mode::LongUnaligned,
                &[],
                &[],
                false,
                false,
                false,
                false,
            ))?;
            Some(t)
        }
        None => None,
    };
    let mut ignored = Vec::new();
    for (given, name) in [
        (!cfg.reference.as_os_str().is_empty(), "--reference"),
        (cfg.targets.is_some(), "--targets"),
        (cfg.exclude_bed.is_some(), "--exclude-bed"),
        (cfg.fingerprint_sites.is_some(), "--fingerprint-sites"),
        (cfg.contamination_sites.is_some(), "--contamination-sites"),
    ] {
        if given {
            ignored.push(name);
        }
    }
    let mut warnings = Vec::new();
    if !ignored.is_empty() {
        warnings.push(format!(
            "the input is an unaligned BAM (no reference sequences in its header): only read-level metrics are reported, and {} had no effect",
            ignored.join(", ")
        ));
    }
    let local = stream_long(reader, None, false, cfg)?;
    check_expected(cfg, local.long.reads, "reads")?;
    let mut report = Report {
        schema_version: SCHEMA_VERSION.into(),
        tool: Tool {
            name: "warpqc".into(),
            version: env!("CARGO_PKG_VERSION").into(),
            command: cfg.command.clone(),
        },
        sample: cfg.sample.clone(),
        inputs: Inputs {
            input: cfg
                .input
                .as_ref()
                .map_or("-".into(), |p| p.display().to_string()),
            ..Default::default()
        },
        definitions: long_definitions(false),
        warnings,
        long_reads: Some(local.long.report(false)),
        qc_status: QcStatus::not_evaluated(),
        ..Default::default()
    };
    if let Some(t) = &thresholds {
        report.apply_thresholds(t);
    }
    Ok(Outcome {
        report,
        depth: Vec::new(),
        bins: Vec::new(),
        per_target_tsv: None,
    })
}

/// Long-read streaming: the reader thread cuts the inflated BAM into blocks
/// of whole records, and each worker decodes and counts its records. No
/// state spans records, so there is nothing to group or to check for order.
fn stream_long(
    mut reader: BamReader,
    sh: Option<&Shared>,
    need_seq: bool,
    cfg: &RunConfig,
) -> Result<Local> {
    let n_ref = reader.n_ref;
    let abort = AtomicBool::new(false);
    let threads = cfg.threads.max(1);
    let (tx, rx) = crossbeam_channel::bounded::<RecordBlock>(threads * 2);
    std::thread::scope(|s| {
        let abort = &abort;
        let read = s.spawn(move || -> Result<()> {
            let res = (|| {
                while !abort.load(Ordering::Relaxed) {
                    match reader.next_block()? {
                        Some(b) => {
                            if tx.send(b).is_err() {
                                break;
                            }
                        }
                        None => break,
                    }
                }
                Ok(())
            })();
            if res.is_err() {
                abort.store(true, Ordering::Relaxed);
            }
            res
        });
        let workers: Vec<_> = (0..threads)
            .map(|_| {
                let rx = rx.clone();
                s.spawn(move || -> Result<Local> {
                    let mut lo = Local::default();
                    let mut aln = Aln::default();
                    for block in rx {
                        if abort.load(Ordering::Relaxed) {
                            continue;
                        }
                        let res = for_each_record(&block.data, |rec| {
                            let raw = decode(rec, n_ref, need_seq, &mut aln)?;
                            long::process(&aln, &raw, sh, &mut lo)
                        });
                        if let Err(e) = res {
                            abort.store(true, Ordering::Relaxed);
                            return Err(e);
                        }
                    }
                    Ok(lo)
                })
            })
            .collect();
        drop(rx);
        let read = read.join().expect("reader thread panicked");
        let mut merged = Local::default();
        let mut worker_err = None;
        for w in workers {
            match w.join().expect("worker thread panicked") {
                Ok(lo) => merged.merge(&lo),
                Err(e) => {
                    worker_err.get_or_insert(e);
                }
            }
        }
        read?;
        if let Some(e) = worker_err {
            return Err(e);
        }
        if merged.long.reads == 0 {
            return Err(input(
                "the BAM has a header but no primary records; nothing to report",
            ));
        }
        Ok(merged)
    })
}

fn stream(
    src: Box<dyn LineSource>,
    sh: &Shared,
    tids: &TidMap,
    cfg: &RunConfig,
) -> Result<(OrderStats, Local)> {
    let mut blocker = Blocker::new(src, cfg.block_size);
    let abort = AtomicBool::new(false);
    let threads = cfg.threads.max(1);
    let (tx, rx) = crossbeam_channel::bounded(threads * 2);
    std::thread::scope(|s| {
        let abort = &abort;
        let reader = s.spawn(move || -> Result<OrderStats> {
            let res = (|| {
                while !abort.load(Ordering::Relaxed) {
                    match blocker.next_block()? {
                        Some(b) => {
                            if tx.send(b).is_err() {
                                break;
                            }
                        }
                        None => break,
                    }
                }
                Ok(blocker.stats)
            })();
            if res.is_err() {
                abort.store(true, Ordering::Relaxed);
            }
            res
        });
        let workers: Vec<_> = (0..threads)
            .map(|_| {
                let rx = rx.clone();
                let mut tids = tids.clone();
                s.spawn(move || -> Result<Local> {
                    let mut lo = Local::default();
                    let mut g = Grouper::default();
                    for block in rx {
                        if abort.load(Ordering::Relaxed) {
                            continue;
                        }
                        if let Err(e) =
                            g.for_each_template(&block.data, &mut tids, |t| process(t, sh, &mut lo))
                        {
                            abort.store(true, Ordering::Relaxed);
                            return Err(e);
                        }
                    }
                    Ok(lo)
                })
            })
            .collect();
        drop(rx);
        let order = reader.join().expect("reader thread panicked");
        let mut merged = Local::default();
        let mut worker_err = None;
        for w in workers {
            match w.join().expect("worker thread panicked") {
                Ok(lo) => merged.merge(&lo),
                Err(e) => {
                    worker_err.get_or_insert(e);
                }
            }
        }
        let order = order?;
        if let Some(e) = worker_err {
            return Err(e);
        }
        Ok((order, merged))
    })
}

fn rate(n: u64, d: u64) -> f64 {
    if d == 0 { 0.0 } else { n as f64 / d as f64 }
}

#[allow(clippy::too_many_arguments)] // one call per mode, all of it needed
fn finish(
    mut sh: Shared,
    lo: Local,
    order: OrderStats,
    reference: &Reference,
    cfg: &RunConfig,
    targets: Option<&TargetSet>,
    mut warnings: Vec<String>,
    long: Option<LongReadsReport>,
) -> Result<Outcome> {
    let lane_names = sh.lanes.names();
    let nl = lane_names.len();
    let d = cfg.params.optical_distance;
    let parts = sh
        .dups
        .for_each_group(|| DupAnalysis::new(nl), |acc, m| analyze_group(m, d, acc));
    let mut da = DupAnalysis::new(nl);
    for p in &parts {
        da.merge(p);
    }
    debug_assert_eq!(da.dup_pairs, lo.dup.dup_pairs);

    if order.incomplete > 0 {
        warnings.push(format!(
            "{} of {} templates are missing a primary mate (tolerated below {} %)",
            order.incomplete,
            order.templates,
            crate::input::sam::MAX_INCOMPLETE_FRACTION * 100.0
        ));
    }
    let optical_ok =
        (lo.unparsed_names as f64) <= MAX_UNPARSED_FOR_OPTICAL * lo.align.templates as f64;
    if lo.unparsed_names > 0 {
        warnings.push(format!(
            "{} of {} read names are not Illumina instrument:run:flowcell:lane:tile:x:y; they are pooled in lane \"{}\" \
             and excluded from optical duplicate detection{}",
            lo.unparsed_names,
            lo.align.templates,
            String::from_utf8_lossy(UNKNOWN_LANE),
            if optical_ok { "" } else { "; optical duplicate detection is disabled" }
        ));
    }

    let dc = &lo.dup;
    let denom = 2 * dc.pairs_examined + dc.frags_examined;
    let dup_rate = rate(2 * dc.dup_pairs + dc.dup_frags, denom);
    let optical_rate = optical_ok.then(|| rate(2 * da.optical, denom));
    // Long reads: duplicates are not looked for, and there are no pairs.
    let duplicates = long.is_none().then(|| Duplicates {
        rate: dup_rate,
        optical_rate,
        non_optical_rate: optical_rate.map(|o| dup_rate - o),
        cross_lane_fraction: rate(da.cross_lane_dup_pairs, da.dup_pairs),
        est_library_size: library::estimate_library_size(
            dc.pairs_examined - if optical_ok { da.optical } else { 0 },
            dc.pairs_examined - dc.dup_pairs,
        ),
        pairs_examined: dc.pairs_examined,
        duplicate_pairs: dc.dup_pairs,
        optical_duplicate_pairs: optical_ok.then_some(da.optical),
        fragments_examined: dc.frags_examined,
        duplicate_fragments: dc.dup_frags,
        duplicate_groups: da.groups,
        distinct_pair_signatures: sh.dups.distinct_pairs(),
    });

    let mut per_lane = BTreeMap::new();
    for (i, name) in lane_names.iter().enumerate() {
        let ls = lo.lanes.get(i).cloned().unwrap_or_default();
        per_lane.insert(
            name.clone(),
            Lane {
                templates: ls.templates,
                reads: ls.reads,
                mapped_fraction: rate(ls.mapped, ls.reads),
                pairs_examined: ls.pairs_examined,
                duplicate_pairs: da.lane_dups(i),
                duplicate_rate: if ls.pairs_examined > 0 {
                    da.lane_dups(i) / ls.pairs_examined as f64
                } else {
                    0.0
                },
                optical_duplicate_pairs: optical_ok.then_some(da.lane_optical[i]),
                optical_rate: optical_ok.then(|| rate(da.lane_optical[i], ls.pairs_examined)),
                insert_median: ls.insert_median(),
                mismatch_rate: ls.mismatch_rate(),
            },
        );
    }

    let layout = &sh.layout;
    let fsweep = depth::sweep(sh.coverage.filtered.as_slice(), layout);
    let counted: u64 = fsweep.per_contig.iter().map(|p| p.0).sum();
    let filtered = depth::report(&fsweep, layout, &cfg.depth_thresholds);
    let filtered_territory = filtered.territory;
    let filtered_per_contig = filtered.per_contig.clone();
    let filtered_autosomal = filtered.autosomal_mean;
    let (target_summary, per_target_tsv) = match targets {
        Some(t) => {
            let mut regions = Vec::new();
            for &tid in &layout.analysis {
                for s in &layout.segs[tid as usize] {
                    regions.push((layout.names[tid as usize].as_str(), s.start, s.end));
                }
            }
            let gc = crate::reference::region_gc(&cfg.reference, &regions)?;
            let per = targets::per_target(
                layout,
                sh.coverage.filtered.as_slice(),
                t,
                &gc,
                &sh.target_reads,
            );
            (
                Some(targets::summarize(&per, filtered.mean, &fsweep.hist)),
                Some(targets::tsv(&per, filtered.mean)),
            )
        }
        None => (None, None),
    };
    let raw = sh.coverage.raw.as_ref().map(|r| {
        depth::report(
            &depth::sweep(r.as_slice(), layout),
            layout,
            &cfg.depth_thresholds,
        )
    });

    let uniformity = uniformity::report(
        &sh.bins,
        &lo.bin_counts,
        &fsweep.hist,
        uniformity::MIN_STRATUM_BINS,
    );

    let mut depth_copy = Vec::new();
    let mut bins_copy = Vec::new();
    if cfg.keep_depth {
        for c in &sh.bins.contigs {
            let r = c.first..c.first + c.n;
            bins_copy.push((
                c.name.clone(),
                if lo.bin_counts.is_empty() {
                    vec![0; c.n]
                } else {
                    lo.bin_counts[r.clone()].to_vec()
                },
                r.map(|i| sh.bins.usable(i)).collect(),
            ));
        }
        let f = sh.coverage.filtered.snapshot();
        let r = sh.coverage.raw.as_ref().map(|r| r.snapshot());
        // Full-length per contig; positions not held in the arrays read 0.
        for &tid in &layout.analysis {
            let len = layout.lens[tid as usize] as usize;
            let mut fc = vec![0u16; len];
            let mut rc = r.as_ref().map(|_| vec![0u16; len]);
            for s in &layout.segs[tid as usize] {
                let (o, a, b) = (s.off as usize, s.start as usize, s.end as usize);
                fc[a..b].copy_from_slice(&f[o..o + b - a]);
                if let (Some(rc), Some(r)) = (rc.as_mut(), r.as_ref()) {
                    rc[a..b].copy_from_slice(&r[o..o + b - a]);
                }
            }
            depth_copy.push((layout.names[tid as usize].clone(), fc, rc));
        }
    }

    let mut lanes_sorted = lane_names.clone();
    lanes_sorted.sort();
    let report = Report {
        schema_version: SCHEMA_VERSION.into(),
        tool: Tool {
            name: "warpqc".into(),
            version: env!("CARGO_PKG_VERSION").into(),
            command: cfg.command.clone(),
        },
        sample: cfg.sample.clone(),
        inputs: Inputs {
            input: cfg
                .input
                .as_ref()
                .map_or("-".into(), |p| p.display().to_string()),
            reference: cfg.reference.display().to_string(),
            reference_md5: reference.digest(),
            lanes: lanes_sorted,
        },
        parameters: Parameters {
            min_mapq: cfg.params.min_mapq,
            min_bq: cfg.params.min_bq,
            optical_distance: cfg.params.optical_distance,
            depth_thresholds: cfg.depth_thresholds.clone(),
            raw_depth: cfg.params.raw,
            library: if cfg.library.is_empty() {
                cfg.sample.clone()
            } else {
                cfg.library.clone()
            },
            analysis_contigs: layout
                .analysis
                .iter()
                .map(|&t| layout.names[t as usize].clone())
                .collect(),
        },
        definitions: {
            let mut d = if long.is_some() {
                long_definitions(true)
            } else {
                definitions()
            };
            if targets.is_some() {
                d.extend(target_definitions());
            }
            d.extend(identity_definitions());
            d
        },
        warnings,
        alignment: Some(Alignment {
            stats: lo.align.report(),
            incomplete_templates: order.incomplete,
        }),
        insert_size: long.is_none().then(|| lo.insert.report().into()),
        duplicates,
        coverage: Some(CoverageSection {
            filtered,
            raw,
            exclusions: ExclusionReport::new(&lo.excl, counted),
        }),
        uniformity,
        identity: {
            let names = &layout.names;
            IdentityReport {
                sex: identity::sex(&filtered_per_contig, filtered_autosomal),
                mtdna_copy_number: if layout.targeted {
                    None
                } else {
                    identity::mtdna_copy_number(&filtered_per_contig, filtered_autosomal)
                },
                fingerprint: sh.fingerprint.as_ref().map(|p| {
                    identity::fingerprint(
                        &p.sites,
                        &lo.fingerprint_counts,
                        names,
                        cfg.fingerprint_min_depth,
                    )
                }),
                contamination: sh
                    .contamination
                    .as_ref()
                    .map(|p| identity::contamination(&p.sites, &lo.contamination_counts)),
            }
        },
        targets: targets.map(|t| {
            let c = &lo.targets;
            TargetsReport {
                bed: cfg
                    .targets
                    .as_ref()
                    .map_or(String::new(), |p| p.display().to_string()),
                padding: t.padding,
                intervals: t.targets.len() as u64,
                merged_intervals: t.merged.iter().map(|m| m.len() as u64).sum(),
                span: t.span(),
                territory: filtered_territory,
                reads: c.reads,
                on_target_reads: c.on_reads,
                on_target_read_fraction: rate(c.on_reads, c.reads),
                unique_reads: c.unique_reads,
                unique_on_target_reads: c.unique_on_reads,
                unique_on_target_read_fraction: rate(c.unique_on_reads, c.unique_reads),
                near_distance: cfg.params.near_distance,
                aligned_bases: c.aligned_bases,
                on_target_bases: c.on_bases,
                near_target_bases: c.near_bases,
                off_target_bases: c.off_bases,
                selected_bases_fraction: rate(c.on_bases + c.near_bases, c.aligned_bases),
                off_target_bases_fraction: rate(c.off_bases, c.aligned_bases),
                on_vs_selected: rate(c.on_bases, c.on_bases + c.near_bases),
                fold_enrichment: {
                    let genome = layout.lens.iter().sum::<u64>();
                    if t.span() > 0 && c.aligned_bases > 0 {
                        rate(c.on_bases, c.aligned_bases) / (t.span() as f64 / genome as f64)
                    } else {
                        0.0
                    }
                },
                genome_size: layout.lens.iter().sum::<u64>(),
                coverage: target_summary.clone().unwrap_or_default(),
            }
        }),
        long_reads: long,
        per_lane,
        qc_status: QcStatus::not_evaluated(),
    };
    Ok(Outcome {
        report,
        depth: depth_copy,
        bins: bins_copy,
        per_target_tsv,
    })
}
