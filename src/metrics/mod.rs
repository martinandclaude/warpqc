//! Per-template metric updates. Shared state lives in `Shared`; every
//! histogram and counter is thread-local in `Local` and merged at the end.

pub mod align;
pub mod bins;
pub mod coverage;
pub mod dups;
pub mod insert;
pub mod long;
pub mod optical;
pub mod pileup;

use std::collections::HashMap;

use parking_lot::Mutex;

use crate::error::{Result, input};
use crate::input::group::Template;
use crate::readname::parse_illumina;
use crate::record::{Aln, flag};
use crate::reference::{AnalysisSet, Reference};
use align::AlignStats;
use coverage::{Class, Coverage, Exclusions, Scratch};
use dups::{DupTable, M_LOCATED, M_R1_REVERSE, Member, PairKey, frag_key, pack_end};
use insert::InsertStats;

#[derive(Debug, Clone)]
pub struct Params {
    pub min_mapq: u8,
    pub min_bq: u8,
    pub optical_distance: u32,
    pub raw: bool,
    /// Targeted mode: Picard's NEAR_DISTANCE for on/near/off bases.
    pub near_distance: u64,
}

impl Default for Params {
    fn default() -> Self {
        Params {
            min_mapq: 20,
            min_bq: 20,
            optical_distance: 2500,
            raw: true,
            near_distance: 250,
        }
    }
}

/// A run of reference positions held in the depth arrays.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Seg {
    /// 0-based half-open reference interval.
    pub start: u64,
    pub end: u64,
    /// Depth-array index of `start`.
    pub off: u64,
    /// Index over all segments, in layout order (per-target statistics).
    pub id: u32,
}

/// Header contigs and which reference positions the depth arrays hold:
/// whole analysis contigs (WGS), or the padded, merged targets (targeted
/// mode), as sorted segments per contig.
pub struct Layout {
    /// Header order (tid order).
    pub names: Vec<String>,
    pub lens: Vec<u64>,
    /// Depth-array segments per tid, sorted; empty for contigs not held.
    pub segs: Vec<Vec<Seg>>,
    /// Analysis tids, in reference order.
    pub analysis: Vec<u32>,
    in_analysis: Vec<bool>,
    pub total: u64,
    pub targeted: bool,
    /// One bit per depth-array position, set where the reference is N.
    nmask: Vec<u64>,
}

impl Layout {
    pub fn new(
        reference: &Reference,
        set: &AnalysisSet,
        tid_to_ref: &[usize],
        targets: Option<&crate::targets::TargetSet>,
    ) -> Result<Layout> {
        if tid_to_ref.len() > u16::MAX as usize + 1 {
            return Err(input("more than 65,536 @SQ contigs are not supported"));
        }
        let names: Vec<String> = tid_to_ref
            .iter()
            .map(|&r| reference.contigs[r].name.clone())
            .collect();
        let lens: Vec<u64> = tid_to_ref
            .iter()
            .map(|&r| reference.contigs[r].len)
            .collect();
        let mut segs = vec![Vec::new(); names.len()];
        let mut in_analysis = vec![false; names.len()];
        let mut analysis = Vec::new();
        let mut total = 0u64;
        let mut n_segs = 0u32;
        for &ri in &set.contigs {
            let tid = tid_to_ref
                .iter()
                .position(|&r| r == ri)
                .expect("header covers the reference");
            in_analysis[tid] = true;
            analysis.push(tid as u32);
            let intervals = match targets {
                Some(t) => t.merged[tid].clone(),
                None => vec![(0, lens[tid])],
            };
            for (start, end) in intervals {
                segs[tid].push(Seg {
                    start,
                    end,
                    off: total,
                    id: n_segs,
                });
                total += end - start;
                n_segs += 1;
            }
        }
        let mut nmask = vec![0u64; (total as usize).div_ceil(64)];
        for &tid in &analysis {
            for &(a, b) in &reference.contigs[tid_to_ref[tid as usize]].n_runs {
                for s in &segs[tid as usize] {
                    let (lo, hi) = (a.max(s.start), b.min(s.end));
                    for pos in lo..hi {
                        let g = s.off + pos - s.start;
                        nmask[(g / 64) as usize] |= 1 << (g % 64);
                    }
                }
            }
        }
        Ok(Layout {
            names,
            lens,
            segs,
            analysis,
            in_analysis,
            total,
            targeted: targets.is_some(),
            nmask,
        })
    }

    pub fn seg_count(&self) -> usize {
        self.segs.iter().map(Vec::len).sum()
    }

    /// Calls `f(seg)` for each segment overlapping [start, end), in order.
    #[inline]
    pub fn for_each_seg(&self, tid: i32, start: i64, end: i64, mut f: impl FnMut(&Seg)) {
        if tid < 0 || end <= start {
            return;
        }
        let segs = &self.segs[tid as usize];
        let mut i = segs.partition_point(|s| (s.end as i64) <= start);
        while i < segs.len() && (segs[i].start as i64) < end {
            f(&segs[i]);
            i += 1;
        }
    }

    /// The analysis tids, as a per-tid mask.
    pub fn analysis_mask(&self) -> &[bool] {
        &self.in_analysis
    }

    #[inline]
    pub fn is_analysis(&self, tid: i32) -> bool {
        tid >= 0 && self.in_analysis[tid as usize]
    }

    #[inline]
    pub fn is_n(&self, g: u64) -> bool {
        self.nmask[(g / 64) as usize] >> (g % 64) & 1 == 1
    }

    /// Non-N positions among the depth-array indices [g0, g1).
    #[inline]
    pub fn count_non_n(&self, g0: u64, g1: u64) -> u64 {
        if g1 <= g0 {
            return 0;
        }
        let (w0, w1) = ((g0 / 64) as usize, ((g1 - 1) / 64) as usize);
        let lo = !0u64 << (g0 % 64);
        let hi = !0u64 >> (63 - (g1 - 1) % 64);
        let n = if w0 == w1 {
            (self.nmask[w0] & lo & hi).count_ones() as u64
        } else {
            (self.nmask[w0] & lo).count_ones() as u64
                + self.nmask[w0 + 1..w1]
                    .iter()
                    .map(|w| w.count_ones() as u64)
                    .sum::<u64>()
                + (self.nmask[w1] & hi).count_ones() as u64
        };
        g1 - g0 - n
    }

    /// True if [start, end) comes within `d` bases of a held segment
    /// (Picard's padded-bait overlap test).
    #[inline]
    pub fn near(&self, tid: i32, start: i64, end: i64, d: i64) -> bool {
        if tid < 0 || end <= start {
            return false;
        }
        let segs = &self.segs[tid as usize];
        let i = segs.partition_point(|s| s.end as i64 + d <= start);
        i < segs.len() && (segs[i].start as i64) - d < end
    }

    /// True if any position of [start, end) is held in the depth arrays.
    #[inline]
    pub fn overlaps(&self, tid: i32, start: i64, end: i64) -> bool {
        if tid < 0 || end <= start {
            return false;
        }
        let segs = &self.segs[tid as usize];
        let i = segs.partition_point(|s| (s.end as i64) <= start);
        i < segs.len() && (segs[i].start as i64) < end
    }

    /// Calls `f(pos, g)` for each position of [start, end) held in the depth
    /// arrays, in order; `g` is the depth-array index.
    #[inline]
    pub fn for_each_global(&self, tid: i32, start: i64, end: i64, mut f: impl FnMut(i64, u64)) {
        if tid < 0 || end <= start {
            return;
        }
        let segs = &self.segs[tid as usize];
        let mut i = segs.partition_point(|s| (s.end as i64) <= start);
        while i < segs.len() && (segs[i].start as i64) < end {
            let s = segs[i];
            let lo = start.max(s.start as i64);
            let hi = end.min(s.end as i64);
            for pos in lo..hi {
                f(pos, s.off + (pos as u64 - s.start));
            }
            i += 1;
        }
    }
}

pub const UNKNOWN_LANE: &[u8] = b"unknown";

/// Lane keys (`flowcell:lane`) in the order first seen; the id is the index.
#[derive(Default)]
pub struct Lanes(Mutex<Vec<Vec<u8>>>);

impl Lanes {
    fn id(&self, key: &[u8]) -> Result<u8> {
        let mut v = self.0.lock();
        if let Some(i) = v.iter().position(|k| k == key) {
            return Ok(i as u8);
        }
        if v.len() == 255 {
            return Err(input("more than 255 flowcell:lane keys in the read names"));
        }
        v.push(key.to_vec());
        Ok((v.len() - 1) as u8)
    }

    pub fn names(&self) -> Vec<String> {
        self.0
            .lock()
            .iter()
            .map(|k| String::from_utf8_lossy(k).into_owned())
            .collect()
    }
}

pub struct Shared {
    pub layout: Layout,
    pub params: Params,
    pub library: u8,
    pub lanes: Lanes,
    pub dups: DupTable,
    pub coverage: Coverage,
    /// Long-read mode: depth is collected here and turned into `coverage`
    /// at end of stream.
    pub diff: Option<long::DiffCoverage>,
    pub bins: bins::BinLayout,
    /// Targeted mode: filtered reads per target segment.
    pub target_reads: Vec<std::sync::atomic::AtomicU32>,
    /// `--fingerprint-sites` and `--contamination-sites`.
    pub fingerprint: Option<pileup::Pileup>,
    pub contamination: Option<pileup::Pileup>,
}

#[derive(Debug, Clone, Default)]
pub struct DupCounts {
    pub pairs_examined: u64,
    pub dup_pairs: u64,
    pub frags_examined: u64,
    pub dup_frags: u64,
}

#[derive(Debug, Clone, Default)]
pub struct LaneStats {
    pub templates: u64,
    pub reads: u64,
    pub mapped: u64,
    pub pairs_examined: u64,
    /// FR insert sizes of first-seen pairs: dense up to 2,000 bp, sparse above.
    pub insert_dense: Vec<u64>,
    pub insert_big: std::collections::BTreeMap<u64, u64>,
    pub nm_aligned_bases: u64,
    pub mismatches: u64,
}

const LANE_INSERT_DENSE: usize = 2_001;

impl LaneStats {
    fn add_insert(&mut self, v: u64) {
        if (v as usize) < LANE_INSERT_DENSE {
            if self.insert_dense.is_empty() {
                self.insert_dense.resize(LANE_INSERT_DENSE, 0);
            }
            self.insert_dense[v as usize] += 1;
        } else {
            *self.insert_big.entry(v).or_default() += 1;
        }
    }

    pub fn insert_median(&self) -> Option<f64> {
        let mut bins = crate::summary::hist::sparse(&self.insert_dense);
        bins.extend(self.insert_big.iter().map(|(&v, &c)| (v, c)));
        (!bins.is_empty()).then(|| crate::summary::hist::median(&bins))
    }

    pub fn mismatch_rate(&self) -> Option<f64> {
        (self.nm_aligned_bases > 0).then(|| self.mismatches as f64 / self.nm_aligned_bases as f64)
    }
}

#[derive(Default)]
pub struct Local {
    pub align: AlignStats,
    pub insert: InsertStats,
    pub dup: DupCounts,
    pub excl: Exclusions,
    pub lanes: Vec<LaneStats>,
    pub unparsed_names: u64,
    /// Targeted mode only.
    pub targets: TargetCounts,
    pub fingerprint_counts: pileup::Counts,
    pub contamination_counts: pileup::Counts,
    /// Long-read mode only.
    pub long: long::LongStats,
    pileup_obs: Vec<(usize, u8, u8)>,
    /// Read starts per bin (see `bins`); empty until the first count.
    pub bin_counts: Vec<u32>,
    lane_cache: HashMap<Vec<u8>, u8>,
    scratch: Scratch,
}

impl Local {
    fn lane_id(&mut self, key: &[u8], shared: &Shared) -> Result<u8> {
        let id = match self.lane_cache.get(key) {
            Some(&id) => id,
            None => {
                let id = shared.lanes.id(key)?;
                self.lane_cache.insert(key.to_vec(), id);
                id
            }
        };
        if self.lanes.len() <= id as usize {
            self.lanes.resize(id as usize + 1, LaneStats::default());
        }
        Ok(id)
    }

    pub fn merge(&mut self, o: &Local) {
        self.align.merge(&o.align);
        self.insert.merge(&o.insert);
        self.dup.pairs_examined += o.dup.pairs_examined;
        self.dup.dup_pairs += o.dup.dup_pairs;
        self.dup.frags_examined += o.dup.frags_examined;
        self.dup.dup_frags += o.dup.dup_frags;
        self.excl.merge(&o.excl);
        if self.lanes.len() < o.lanes.len() {
            self.lanes.resize(o.lanes.len(), LaneStats::default());
        }
        for (a, b) in self.lanes.iter_mut().zip(&o.lanes) {
            a.templates += b.templates;
            a.reads += b.reads;
            a.mapped += b.mapped;
            a.pairs_examined += b.pairs_examined;
            if !b.insert_dense.is_empty() {
                if a.insert_dense.is_empty() {
                    a.insert_dense.resize(LANE_INSERT_DENSE, 0);
                }
                for (x, y) in a.insert_dense.iter_mut().zip(&b.insert_dense) {
                    *x += y;
                }
            }
            for (&v, &c) in &b.insert_big {
                *a.insert_big.entry(v).or_default() += c;
            }
            a.nm_aligned_bases += b.nm_aligned_bases;
            a.mismatches += b.mismatches;
        }
        self.unparsed_names += o.unparsed_names;
        self.long.merge(&o.long);
        self.targets.merge(&o.targets);
        pileup::merge(&mut self.fingerprint_counts, &o.fingerprint_counts);
        pileup::merge(&mut self.contamination_counts, &o.contamination_counts);
        if !o.bin_counts.is_empty() {
            if self.bin_counts.is_empty() {
                self.bin_counts = o.bin_counts.clone();
            } else {
                for (a, b) in self.bin_counts.iter_mut().zip(&o.bin_counts) {
                    *a += b;
                }
            }
        }
    }
}

/// Read-level counts for targeted mode: primary, mapped, not QC-fail reads.
#[derive(Debug, Clone, Default)]
pub struct TargetCounts {
    pub reads: u64,
    pub on_reads: u64,
    pub unique_reads: u64,
    pub unique_on_reads: u64,
    /// Picard CollectHsMetrics bait-style bases: M/=/X bases of mapped,
    /// non-secondary, not QC-fail records, duplicates and supplementary
    /// included.
    pub aligned_bases: u64,
    pub on_bases: u64,
    pub near_bases: u64,
    pub off_bases: u64,
}

impl TargetCounts {
    fn merge(&mut self, o: &TargetCounts) {
        self.reads += o.reads;
        self.on_reads += o.on_reads;
        self.unique_reads += o.unique_reads;
        self.unique_on_reads += o.unique_on_reads;
        self.aligned_bases += o.aligned_bases;
        self.on_bases += o.on_bases;
        self.near_bases += o.near_bases;
        self.off_bases += o.off_bases;
    }

    /// Picard's rule: if the read's span is within `near` bases of a target,
    /// its in-target bases are on and all its other bases near; otherwise
    /// every base is off.
    fn add_bases(&mut self, a: &Aln, layout: &Layout, near: i64) {
        let mut aligned = 0u64;
        let mut on = 0u64;
        a.for_each_match_block(|r, _, l| {
            aligned += l as u64;
            layout.for_each_global(a.tid, r, r + l as i64, |_, _| on += 1);
        });
        self.aligned_bases += aligned;
        if layout.near(a.tid, a.pos, a.end(), near) {
            self.on_bases += on;
            self.near_bases += aligned - on;
        } else {
            self.off_bases += aligned;
        }
    }
}

/// A read is on-target if any aligned (M/=/X) base lies in a target.
fn on_target(a: &Aln, layout: &Layout) -> bool {
    let mut on = false;
    a.for_each_match_block(|r, _, l| on |= layout.overlaps(a.tid, r, r + l as i64));
    on
}

fn end_of(a: &Aln) -> u64 {
    pack_end(a.tid as u16, a.unclipped_5p(), a.is_reverse())
}

/// Updates every metric for one template.
pub fn process(t: &Template, sh: &Shared, lo: &mut Local) -> Result<()> {
    lo.align.add_template(t, &sh.layout);

    let name = parse_illumina(t.qname);
    let lane = match &name {
        Some(n) => lo.lane_id(n.lane_key, sh)?,
        None => {
            lo.unparsed_names += 1;
            lo.lane_id(UNKNOWN_LANE, sh)?
        }
    };
    {
        let ls = &mut lo.lanes[lane as usize];
        ls.templates += 1;
        for a in t.primaries() {
            ls.reads += 1;
            if a.is_mapped() {
                ls.mapped += 1;
                if let Some((aligned, mm)) = align::nm_counts(a) {
                    ls.nm_aligned_bases += aligned;
                    ls.mismatches += mm;
                }
            }
        }
    }

    let r1 = t.get(t.r1);
    let r2 = t.get(t.r2);
    // Duplicate verdicts, indexed like `primaries`: r1, r2, single.
    let mut dup = [false; 3];
    match (r1, r2) {
        (Some(a), Some(b)) if a.is_mapped() && b.is_mapped() => {
            let key = PairKey::new(sh.library, end_of(a), end_of(b));
            let mut member = Member {
                lane,
                flags: if a.is_reverse() { M_R1_REVERSE } else { 0 },
                ..Default::default()
            };
            if let Some(n) = name.filter(|n| n.tile <= u16::MAX as u32) {
                member.flags |= M_LOCATED;
                member.tile = n.tile as u16;
                member.x = n.x;
                member.y = n.y;
            }
            let first = sh.dups.insert_pair(key, member);
            lo.dup.pairs_examined += 1;
            lo.lanes[lane as usize].pairs_examined += 1;
            if first {
                if a.tid == b.tid {
                    lo.insert.add(a, b);
                    if b.tlen != 0 && insert::orientation(a, b) == insert::Orientation::Fr {
                        lo.lanes[lane as usize].add_insert(b.tlen.unsigned_abs());
                    }
                }
            } else {
                lo.dup.dup_pairs += 1;
                dup = [true, true, false];
            }
        }
        _ => {
            for (k, a) in [r1, r2, t.get(t.single)].into_iter().enumerate() {
                if let Some(a) = a.filter(|a| a.is_mapped()) {
                    lo.dup.frags_examined += 1;
                    if !sh.dups.insert_frag(frag_key(sh.library, end_of(a))) {
                        lo.dup.dup_frags += 1;
                        dup[k] = true;
                    }
                }
            }
        }
    }

    if sh.layout.targeted {
        for a in t.alns {
            if a.is_mapped() && !a.has(flag::SECONDARY | flag::QC_FAIL) {
                lo.targets
                    .add_bases(a, &sh.layout, sh.params.near_distance as i64);
            }
        }
        for (k, a) in [r1, r2, t.get(t.single)].into_iter().enumerate() {
            if let Some(a) = a.filter(|a| a.is_mapped() && !a.has(flag::QC_FAIL)) {
                let on = on_target(a, &sh.layout);
                lo.targets.reads += 1;
                lo.targets.on_reads += on as u64;
                if !dup[k] {
                    lo.targets.unique_reads += 1;
                    lo.targets.unique_on_reads += on as u64;
                }
            }
        }
    }

    if sh.fingerprint.is_some() || sh.contamination.is_some() {
        let mut with_dup: [(&Aln, bool); 3] = [(&t.alns[0], false); 3];
        let mut n = 0;
        for (k, a) in [r1, r2, t.get(t.single)].into_iter().enumerate() {
            if let Some(a) = a.filter(|a| a.is_mapped() && !a.has(flag::QC_FAIL)) {
                with_dup[n] = (a, dup[k]);
                n += 1;
            }
        }
        if let Some(p) = &sh.fingerprint {
            p.add_template(
                &with_dup[..n],
                &mut lo.fingerprint_counts,
                &mut lo.pileup_obs,
            );
        }
        if let Some(p) = &sh.contamination {
            p.add_template(
                &with_dup[..n],
                &mut lo.contamination_counts,
                &mut lo.pileup_obs,
            );
        }
    }

    let mut reads: [(&Aln, Class); 2] = [(&t.alns[0], Class::Pass); 2];
    let mut n = 0;
    for (k, a) in [r1, r2, t.get(t.single)].into_iter().enumerate() {
        if let Some(a) = a.filter(|a| a.is_mapped() && !a.has(flag::QC_FAIL))
            && n < 2
        {
            let class = coverage::classify(a, dup[k], &sh.params);
            if class == Class::Pass && sh.layout.targeted {
                // Each target the read touches counts it once.
                let mut last = u32::MAX;
                a.for_each_match_block(|r, _, l| {
                    sh.layout.for_each_seg(a.tid, r, r + l as i64, |s| {
                        if s.id != last {
                            sh.target_reads[s.id as usize]
                                .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            last = s.id;
                        }
                    });
                });
            }
            if class == Class::Pass
                && let Some(i) = sh.bins.index(a.tid, a.pos)
            {
                if lo.bin_counts.is_empty() {
                    lo.bin_counts = vec![0; sh.bins.len()];
                }
                lo.bin_counts[i] += 1;
            }
            reads[n] = (a, class);
            n += 1;
        }
    }
    coverage::add_template(
        &reads[..n],
        &sh.coverage,
        &sh.layout,
        &sh.params,
        &mut lo.excl,
        &mut lo.scratch,
    );
    Ok(())
}
