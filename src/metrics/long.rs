//! Long-read mode (`--long-reads`): one record at a time, in any order.
//!
//! A long read has no mate, so nothing needs the records of a read name to
//! be adjacent, and a coordinate-sorted BAM is fine. Per record:
//! - primary records give the read-level numbers (length, quality, GC,
//!   identity) and the alignment stats;
//! - primary and supplementary records add depth, since a supplementary
//!   alignment is a real part of a long read;
//! - secondary records are only counted.
//!
//! Depth goes into difference arrays: +1 where a run of aligned bases starts
//! and -1 after it ends, two atomic updates per CIGAR match block instead of
//! one per base. A prefix sum at end of stream turns them into the same
//! per-base depth arrays the short-read path fills directly.

use std::collections::BTreeMap;
use std::sync::LazyLock;
use std::sync::atomic::{AtomicI32, AtomicU16, Ordering::Relaxed};

use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::error::Result;
use crate::input::bamraw::Raw;
use crate::metrics::bins::BinLayout;
use crate::metrics::coverage::{self, Class, Depth, Exclusions};
use crate::metrics::{Layout, Local, Shared, on_target};
use crate::record::{Aln, flag, op};
use crate::summary::hist;

/// Depth as differences: element g holds (runs starting at g) - (runs
/// ending at g). One element longer than the depth array, for runs that
/// end at its last position.
pub struct DiffDepth(Box<[AtomicI32]>);

const CHUNK: usize = 1 << 22;

impl DiffDepth {
    pub fn zeroed(n: usize) -> DiffDepth {
        // vec![0; n] comes from calloc, so untouched pages stay unmapped.
        let b: Box<[i32]> = vec![0i32; n + 1].into_boxed_slice();
        let len = b.len();
        let p = Box::into_raw(b) as *mut AtomicI32;
        // SAFETY: AtomicI32 has the same size, alignment and bit validity as
        // i32, and the allocation came from a Box<[i32]> of the same length.
        DiffDepth(unsafe { Box::from_raw(std::ptr::slice_from_raw_parts_mut(p, len)) })
    }

    /// Adds 1 to the depth of [g0, g1).
    #[inline]
    pub fn add(&self, g0: u64, g1: u64) {
        self.0[g0 as usize].fetch_add(1, Relaxed);
        self.0[g1 as usize].fetch_sub(1, Relaxed);
    }

    /// The per-base depth array, saturating at 65,535, and the number of
    /// increments lost to saturation at non-N positions.
    pub fn into_depth(self, layout: &Layout) -> (Depth, u64) {
        let n = self.0.len() - 1;
        let diffs = &self.0[..n];
        // Two-pass parallel prefix sum: chunk totals, then each chunk from
        // its carry-in.
        let sums: Vec<i64> = diffs
            .par_chunks(CHUNK)
            .map(|c| c.iter().map(|a| a.load(Relaxed) as i64).sum())
            .collect();
        let mut carry = Vec::with_capacity(sums.len());
        let mut run = 0i64;
        for s in &sums {
            carry.push(run);
            run += s;
        }
        let depth = Depth::zeroed(n);
        let capped = depth
            .as_slice()
            .par_chunks(CHUNK)
            .zip(diffs.par_chunks(CHUNK))
            .zip(carry.par_iter())
            .enumerate()
            .map(|(k, ((out, d), &c0))| {
                let mut run = c0;
                let mut capped = 0u64;
                for (i, (o, x)) in out.iter().zip(d).enumerate() {
                    run += x.load(Relaxed) as i64;
                    debug_assert!(run >= 0);
                    if run > u16::MAX as i64 {
                        o.store(u16::MAX, Relaxed);
                        if !layout.is_n((k * CHUNK + i) as u64) {
                            capped += (run - u16::MAX as i64) as u64;
                        }
                    } else if run > 0 {
                        o.store(run as u16, Relaxed);
                    }
                }
                capped
            })
            .sum();
        (depth, capped)
    }
}

pub struct DiffCoverage {
    pub filtered: DiffDepth,
    pub raw: Option<DiffDepth>,
}

impl DiffCoverage {
    pub fn new(layout: &Layout, raw: bool) -> DiffCoverage {
        let n = layout.total as usize;
        DiffCoverage {
            filtered: DiffDepth::zeroed(n),
            raw: raw.then(|| DiffDepth::zeroed(n)),
        }
    }
}

/// Adds one mapped, not QC-fail, primary or supplementary record.
fn add_depth(
    a: &Aln,
    class: Class,
    cov: &DiffCoverage,
    layout: &Layout,
    min_bq: u8,
    ex: &mut Exclusions,
) {
    if !layout.is_analysis(a.tid) {
        return;
    }
    a.for_each_match_block(|r, q, l| {
        let end = r + l as i64;
        layout.for_each_seg(a.tid, r, end, |s| {
            let lo = r.max(s.start as i64);
            let hi = end.min(s.end as i64);
            let g0 = s.off + (lo as u64 - s.start);
            let g1 = g0 + (hi - lo) as u64;
            if let Some(raw) = &cov.raw {
                raw.add(g0, g1);
            }
            let non_n = layout.count_non_n(g0, g1);
            match class {
                Class::LowMapq => ex.mapq += non_n,
                Class::Duplicate => ex.dupe += non_n,
                Class::Pass if min_bq == 0 => cov.filtered.add(g0, g1),
                Class::Pass => {
                    // Runs of bases that pass the base-quality filter.
                    let q0 = q + (lo - r) as usize;
                    let n = (hi - lo) as usize;
                    let mut passed = 0u64;
                    let mut i = 0;
                    while i < n {
                        if a.bq(q0 + i) < min_bq {
                            i += 1;
                            continue;
                        }
                        let start = i;
                        while i < n && a.bq(q0 + i) >= min_bq {
                            i += 1;
                        }
                        let (r0, r1) = (g0 + start as u64, g0 + i as u64);
                        cov.filtered.add(r0, r1);
                        passed += layout.count_non_n(r0, r1);
                    }
                    ex.baseq += non_n - passed;
                }
            }
        });
    });
}

/// Bin values for PMAD and the GC curve in long-read mode: the summed
/// filtered depth of each bin (aligned bases), not read starts. A 1 kb bin
/// holds only a couple of long-read starts at 30X, too few for a ratio.
pub fn bin_depth_sums(bins: &BinLayout, layout: &Layout, depth: &[AtomicU16]) -> Vec<u32> {
    let size = bins.size as usize;
    let mut out = vec![0u32; bins.len()];
    let mut rest = out.as_mut_slice();
    let mut parts = Vec::new();
    for c in &bins.contigs {
        let (head, tail) = rest.split_at_mut(c.n);
        rest = tail;
        // Whole-genome layout: one segment per contig, from position 0.
        let seg = layout.segs[c.tid as usize][0];
        debug_assert_eq!(seg.start, 0);
        parts.push((seg.off as usize, head));
    }
    parts.into_par_iter().for_each(|(off, vals)| {
        vals.par_iter_mut().enumerate().for_each(|(b, v)| {
            let s: u64 = depth[off + b * size..off + (b + 1) * size]
                .iter()
                .map(|d| d.load(Relaxed) as u64)
                .sum();
            *v = s.min(u32::MAX as u64) as u32;
        });
    });
    out
}

/// Read lengths are counted exactly: densely below this, sparsely above.
const LEN_DENSE: usize = 100_000;
/// Mean read quality in 0.1 steps; the last bin holds >= 60.
const Q_BINS: usize = 601;
/// Identity in 0.1 % steps.
const ID_BINS: usize = 1001;

pub const LENGTH_BIN: u64 = 500;
pub const LENGTH_THRESHOLDS: [u64; 6] = [1_000, 5_000, 10_000, 20_000, 50_000, 100_000];
pub const READ_Q_THRESHOLDS: [usize; 5] = [7, 10, 15, 20, 30];
pub const BASE_Q_THRESHOLDS: [usize; 3] = [10, 20, 30];

/// Error probability per Phred value.
static ERR: LazyLock<[f64; 256]> =
    LazyLock::new(|| std::array::from_fn(|q| 10f64.powf(-(q as f64) / 10.0)));

/// G+C and A+C+G+T per byte of 4-bit packed bases (A=1, C=2, G=4, T=8).
const fn nibble_counts() -> ([u8; 256], [u8; 256]) {
    let mut gc = [0u8; 256];
    let mut acgt = [0u8; 256];
    let mut b = 0;
    while b < 256 {
        let mut k = 0;
        while k < 2 {
            let n = if k == 0 { b >> 4 } else { b & 0xf };
            if n == 2 || n == 4 {
                gc[b] += 1;
            }
            if n == 1 || n == 2 || n == 4 || n == 8 {
                acgt[b] += 1;
            }
            k += 1;
        }
        b += 1;
    }
    (gc, acgt)
}
const NIBBLES: ([u8; 256], [u8; 256]) = nibble_counts();

/// Read-level accumulators, one per worker.
#[derive(Default)]
pub struct LongStats {
    pub reads: u64,
    pub bases: u64,
    len_dense: Vec<u64>,
    len_big: BTreeMap<u64, u64>,
    reads_with_qual: u64,
    read_q: Vec<u64>,
    base_q: Vec<u64>,
    gc: u64,
    acgt: u64,
    identity: Vec<u64>,
    id_matches: u64,
    id_columns: u64,
    pub duplicate_flagged: u64,
    scratch: Vec<[u32; 256]>,
}

fn add_vec(a: &mut Vec<u64>, b: &[u64]) {
    if a.len() < b.len() {
        a.resize(b.len(), 0);
    }
    for (x, y) in a.iter_mut().zip(b) {
        *x += y;
    }
}

impl LongStats {
    pub fn merge(&mut self, o: &LongStats) {
        self.reads += o.reads;
        self.bases += o.bases;
        add_vec(&mut self.len_dense, &o.len_dense);
        for (&l, &c) in &o.len_big {
            *self.len_big.entry(l).or_default() += c;
        }
        self.reads_with_qual += o.reads_with_qual;
        add_vec(&mut self.read_q, &o.read_q);
        add_vec(&mut self.base_q, &o.base_q);
        self.gc += o.gc;
        self.acgt += o.acgt;
        add_vec(&mut self.identity, &o.identity);
        self.id_matches += o.id_matches;
        self.id_columns += o.id_columns;
        self.duplicate_flagged += o.duplicate_flagged;
    }

    /// One primary record: length, base composition and quality.
    fn add_read(&mut self, a: &Aln, raw: &Raw) {
        // SEQ is `*` only in odd files; fall back to the CIGAR then.
        let len = if raw.l_seq > 0 {
            raw.l_seq as u64
        } else {
            a.cigar
                .iter()
                .filter(|(o, _)| op::consumes_query(*o) || *o == op::H)
                .map(|&(_, l)| l as u64)
                .sum()
        };
        self.reads += 1;
        self.bases += len;
        if (len as usize) < LEN_DENSE {
            if self.len_dense.is_empty() {
                self.len_dense.resize(LEN_DENSE, 0);
            }
            self.len_dense[len as usize] += 1;
        } else {
            *self.len_big.entry(len).or_default() += 1;
        }

        let (mut gc, mut acgt) = (0u64, 0u64);
        for &b in raw.seq4 {
            gc += NIBBLES.0[b as usize] as u64;
            acgt += NIBBLES.1[b as usize] as u64;
        }
        self.gc += gc;
        self.acgt += acgt;

        if raw.qual.is_empty() {
            return;
        }
        // Four interleaved histograms: consecutive bases often share a
        // quality, and one table would make each add wait for the last.
        if self.scratch.is_empty() {
            self.scratch.resize(4, [0; 256]);
            self.base_q.resize(256, 0);
            self.read_q.resize(Q_BINS, 0);
        }
        for h in self.scratch.iter_mut() {
            h.fill(0);
        }
        let (h, _) = self.scratch.split_at_mut(4);
        let mut chunks = raw.qual.chunks_exact(4);
        for c in &mut chunks {
            h[0][c[0] as usize] += 1;
            h[1][c[1] as usize] += 1;
            h[2][c[2] as usize] += 1;
            h[3][c[3] as usize] += 1;
        }
        for &q in chunks.remainder() {
            h[0][q as usize] += 1;
        }
        let mut err = 0f64;
        for q in 0..256 {
            let n = h[0][q] + h[1][q] + h[2][q] + h[3][q];
            if n > 0 {
                err += n as f64 * ERR[q];
                self.base_q[q] += n as u64;
            }
        }
        let mean_q = -10.0 * (err / raw.qual.len() as f64).log10();
        let bin = ((mean_q * 10.0).floor().max(0.0) as usize).min(Q_BINS - 1);
        self.read_q[bin] += 1;
        self.reads_with_qual += 1;
    }

    /// Gap-compressed identity of a primary mapped record: matches over
    /// matches + mismatches + insertion events + deletion events.
    fn add_identity(&mut self, a: &Aln) {
        let (mut m, mut eq, mut x) = (0u64, 0u64, 0u64);
        let (mut gap_events, mut gap_bases) = (0u64, 0u64);
        for &(o, l) in &a.cigar {
            let l = l as u64;
            match o {
                op::M => m += l,
                op::EQ => eq += l,
                op::X => x += l,
                op::I | op::D => {
                    gap_events += 1;
                    gap_bases += l;
                }
                _ => {}
            }
        }
        let mismatches = match a.nm {
            Some(nm) => (nm as u64).saturating_sub(gap_bases),
            // Without NM, =/X operations still tell matches from mismatches.
            None if m == 0 => x,
            None => return,
        };
        let aligned = m + eq + x;
        let columns = aligned + gap_events;
        if columns == 0 {
            return;
        }
        let matches = aligned.saturating_sub(mismatches);
        if self.identity.is_empty() {
            self.identity.resize(ID_BINS, 0);
        }
        self.identity[(matches * 1000 / columns) as usize] += 1;
        self.id_matches += matches;
        self.id_columns += columns;
    }

    pub fn report(&self, aligned: bool) -> LongReadsReport {
        let mut lens = hist::sparse(&self.len_dense);
        lens.extend(self.len_big.iter().map(|(&l, &c)| (l, c)));
        let frac = |n: u64, d: u64| if d == 0 { 0.0 } else { n as f64 / d as f64 };
        // Shortest length L such that reads >= L hold at least `share` of
        // the bases.
        let nx = |share: f64| -> u64 {
            let need = share * self.bases as f64;
            let mut acc = 0u64;
            for &(l, c) in lens.iter().rev() {
                acc += l * c;
                if acc as f64 >= need {
                    return l;
                }
            }
            0
        };
        let mut bins: BTreeMap<u64, (u64, u64)> = BTreeMap::new();
        for &(l, c) in &lens {
            let e = bins.entry(l / LENGTH_BIN * LENGTH_BIN).or_default();
            e.0 += c;
            e.1 += l * c;
        }
        let ge = |t: u64| -> (u64, u64) {
            lens.iter()
                .filter(|(l, _)| *l >= t)
                .fold((0, 0), |(r, b), &(l, c)| (r + c, b + l * c))
        };
        let length = LengthReport {
            mean: frac(self.bases, self.reads),
            median: if lens.is_empty() {
                0.0
            } else {
                hist::median(&lens)
            },
            n50: nx(0.5),
            n90: nx(0.9),
            min: lens.first().map_or(0, |x| x.0),
            max: lens.last().map_or(0, |x| x.0),
            reads_ge: LENGTH_THRESHOLDS
                .iter()
                .map(|&t| (t.to_string(), frac(ge(t).0, self.reads)))
                .collect(),
            bases_ge: LENGTH_THRESHOLDS
                .iter()
                .map(|&t| (t.to_string(), frac(ge(t).1, self.bases)))
                .collect(),
            bin_width: LENGTH_BIN,
            histogram: bins
                .into_iter()
                .map(|(start, (reads, bases))| LengthBin {
                    start,
                    reads,
                    bases,
                })
                .collect(),
        };

        let quality = (self.reads_with_qual > 0).then(|| {
            let rq = hist::sparse(&self.read_q);
            let total_bases: u64 = self.base_q.iter().sum();
            let err: f64 = self
                .base_q
                .iter()
                .enumerate()
                .map(|(q, &n)| n as f64 * ERR[q])
                .sum();
            let mut histogram = vec![0u64; 61];
            for (i, &c) in self.read_q.iter().enumerate() {
                histogram[i / 10] += c;
            }
            QualityReport {
                reads: self.reads_with_qual,
                median_read_q: hist::median(&rq) / 10.0,
                mean_base_q: -10.0 * (err / total_bases.max(1) as f64).log10(),
                reads_ge_q: READ_Q_THRESHOLDS
                    .iter()
                    .map(|&t| {
                        let n: u64 = self.read_q[t * 10..].iter().sum();
                        (t.to_string(), frac(n, self.reads_with_qual))
                    })
                    .collect(),
                bases_ge_q: BASE_Q_THRESHOLDS
                    .iter()
                    .map(|&t| {
                        let n: u64 = self.base_q[t..].iter().sum();
                        (t.to_string(), frac(n, total_bases))
                    })
                    .collect(),
                histogram,
            }
        });

        let id_reads: u64 = self.identity.iter().sum();
        let identity = (aligned && id_reads > 0).then(|| {
            let h = hist::sparse(&self.identity);
            let mut coarse: BTreeMap<u64, u64> = BTreeMap::new();
            for &(b, c) in &h {
                *coarse.entry(b / 5 * 5).or_default() += c;
            }
            AlignmentIdentity {
                reads: id_reads,
                median: hist::median(&h) / 1000.0,
                mean: frac(self.id_matches, self.id_columns),
                histogram: coarse
                    .into_iter()
                    .map(|(b, reads)| IdentityBin {
                        identity: b as f64 / 1000.0,
                        reads,
                    })
                    .collect(),
            }
        });

        LongReadsReport {
            aligned,
            reads: self.reads,
            bases: self.bases,
            length,
            quality,
            gc_fraction: (self.acgt > 0).then(|| frac(self.gc, self.acgt)),
            identity,
            duplicate_flagged_reads: self.duplicate_flagged,
        }
    }
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct LongReadsReport {
    /// False for an unaligned BAM: only this section is filled then.
    pub aligned: bool,
    /// Primary records, mapped or not.
    pub reads: u64,
    pub bases: u64,
    pub length: LengthReport,
    /// Null when no read carries base qualities.
    pub quality: Option<QualityReport>,
    pub gc_fraction: Option<f64>,
    /// Aligned input only.
    pub identity: Option<AlignmentIdentity>,
    /// Primary records with the duplicate flag (0x400) set.
    pub duplicate_flagged_reads: u64,
}

impl LongReadsReport {
    /// The shape of a real section with every optional part present, for
    /// checking threshold paths before a run.
    pub fn skeleton(aligned: bool) -> LongReadsReport {
        let mut r = LongStats::default().report(aligned);
        r.quality = Some(QualityReport {
            reads_ge_q: READ_Q_THRESHOLDS
                .iter()
                .map(|t| (t.to_string(), 0.0))
                .collect(),
            bases_ge_q: BASE_Q_THRESHOLDS
                .iter()
                .map(|t| (t.to_string(), 0.0))
                .collect(),
            ..Default::default()
        });
        r.gc_fraction = Some(0.0);
        r.identity = aligned.then(Default::default);
        r
    }
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct LengthBin {
    pub start: u64,
    pub reads: u64,
    pub bases: u64,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct LengthReport {
    pub mean: f64,
    pub median: f64,
    pub n50: u64,
    pub n90: u64,
    pub min: u64,
    pub max: u64,
    /// Fraction of reads, and of bases, in reads of at least this length.
    pub reads_ge: BTreeMap<String, f64>,
    pub bases_ge: BTreeMap<String, f64>,
    pub bin_width: u64,
    /// Non-empty `bin_width` bins.
    pub histogram: Vec<LengthBin>,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct QualityReport {
    /// Reads with base qualities.
    pub reads: u64,
    pub median_read_q: f64,
    pub mean_base_q: f64,
    pub reads_ge_q: BTreeMap<String, f64>,
    pub bases_ge_q: BTreeMap<String, f64>,
    /// Reads per integer mean quality 0..=60 (60 also holds above).
    pub histogram: Vec<u64>,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct IdentityBin {
    /// Lower edge of a 0.005-wide bin.
    pub identity: f64,
    pub reads: u64,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct AlignmentIdentity {
    pub reads: u64,
    pub median: f64,
    /// Matches over alignment columns, summed over reads.
    pub mean: f64,
    pub histogram: Vec<IdentityBin>,
}

/// Updates every metric for one record. `sh` is `None` for an unaligned BAM.
pub fn process(a: &Aln, raw: &Raw, sh: Option<&Shared>, lo: &mut Local) -> Result<()> {
    let primary = a.is_primary();
    if primary {
        lo.long.add_read(a, raw);
        if a.has(flag::DUPLICATE) {
            lo.long.duplicate_flagged += 1;
        }
    }
    let Some(sh) = sh else {
        return Ok(());
    };
    lo.align.add_record(a, &sh.layout);
    if !a.is_mapped() {
        return Ok(());
    }
    if primary {
        lo.long.add_identity(a);
    }
    if a.has(flag::SECONDARY | flag::QC_FAIL) {
        return Ok(());
    }
    let dup = a.has(flag::DUPLICATE);
    if sh.layout.targeted {
        lo.targets
            .add_bases(a, &sh.layout, sh.params.near_distance as i64);
        if primary {
            let on = on_target(a, &sh.layout) as u64;
            lo.targets.reads += 1;
            lo.targets.on_reads += on;
            if !dup {
                lo.targets.unique_reads += 1;
                lo.targets.unique_on_reads += on;
            }
        }
    }
    if let Some(p) = &sh.fingerprint {
        p.add_template(&[(a, dup)], &mut lo.fingerprint_counts, &mut lo.pileup_obs);
    }
    if let Some(p) = &sh.contamination {
        p.add_template(
            &[(a, dup)],
            &mut lo.contamination_counts,
            &mut lo.pileup_obs,
        );
    }
    let class = coverage::classify(a, dup, &sh.params);
    if class == Class::Pass && sh.layout.targeted {
        let mut last = u32::MAX;
        a.for_each_match_block(|r, _, l| {
            sh.layout.for_each_seg(a.tid, r, r + l as i64, |s| {
                if s.id != last {
                    sh.target_reads[s.id as usize].fetch_add(1, Relaxed);
                    last = s.id;
                }
            });
        });
    }
    let diff = sh.diff.as_ref().expect("long-read mode has diff arrays");
    add_depth(a, class, diff, &sh.layout, sh.params.min_bq, &mut lo.excl);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nibble_tables() {
        // 0x12 = A,C; 0x48 = G,T; 0xf0 = N,=.
        assert_eq!((NIBBLES.0[0x12], NIBBLES.1[0x12]), (1, 2));
        assert_eq!((NIBBLES.0[0x48], NIBBLES.1[0x48]), (1, 2));
        assert_eq!((NIBBLES.0[0x24], NIBBLES.1[0x24]), (2, 2));
        assert_eq!((NIBBLES.0[0xf0], NIBBLES.1[0xf0]), (0, 0));
    }

    fn read(len: usize, q: u8) -> (Aln, Vec<u8>, Vec<u8>) {
        (Aln::default(), vec![0x12; len.div_ceil(2)], vec![q; len])
    }

    fn stats(reads: &[(usize, u8)]) -> LongStats {
        let mut s = LongStats::default();
        for &(len, q) in reads {
            let (a, seq4, qual) = read(len, q);
            s.add_read(
                &a,
                &Raw {
                    qname: b"r",
                    seq4: &seq4,
                    l_seq: len,
                    qual: &qual,
                },
            );
        }
        s
    }

    #[test]
    fn length_statistics() {
        // 10 kb of bases: N50 is the length at which the longest reads
        // reach 5 kb, N90 9 kb.
        let r = stats(&[(1000, 20), (2000, 20), (3000, 20), (4000, 20)]).report(false);
        assert_eq!((r.reads, r.bases), (4, 10_000));
        let l = &r.length;
        assert_eq!((l.n50, l.n90, l.min, l.max), (3000, 2000, 1000, 4000));
        assert_eq!((l.mean, l.median), (2500.0, 2500.0));
        assert_eq!(l.reads_ge["1000"], 1.0);
        assert_eq!(l.reads_ge["5000"], 0.0);
        assert_eq!(l.histogram.len(), 4);
        assert_eq!(
            l.histogram[3],
            LengthBin {
                start: 4000,
                reads: 1,
                bases: 4000
            }
        );
        assert_eq!(r.gc_fraction, Some(0.5));
        // A read over the dense limit is still counted exactly.
        let big = stats(&[(250_001, 20), (10, 20)]).report(false);
        assert_eq!((big.length.max, big.length.n50), (250_001, 250_001));
        assert_eq!(big.length.bases_ge["100000"], 250_001.0 / 250_011.0);
    }

    #[test]
    fn read_quality_is_the_mean_error_rate() {
        // Half the bases at Q10, half at Q30: mean error 0.0505 -> Q12.97,
        // not the arithmetic mean of 20.
        let mut s = LongStats::default();
        let qual: Vec<u8> = (0..1000)
            .map(|i| if i % 2 == 0 { 10 } else { 30 })
            .collect();
        s.add_read(
            &Aln::default(),
            &Raw {
                qname: b"r",
                seq4: &[],
                l_seq: 1000,
                qual: &qual,
            },
        );
        let q = s.report(false).quality.unwrap();
        assert_eq!(q.median_read_q, 12.9);
        assert_eq!(q.histogram[12], 1);
        assert_eq!(q.reads_ge_q["10"], 1.0);
        assert_eq!(q.reads_ge_q["15"], 0.0);
        assert_eq!(q.bases_ge_q["20"], 0.5);
        assert!((q.mean_base_q - 12.967).abs() < 1e-3);
        // No qualities at all: the section is null.
        let none = stats(&[(100, 0)]);
        assert!(none.report(false).quality.is_some());
        let mut s = LongStats::default();
        s.add_read(
            &Aln::default(),
            &Raw {
                qname: b"r",
                seq4: &[],
                l_seq: 5,
                qual: &[],
            },
        );
        assert!(s.report(false).quality.is_none());
    }

    #[test]
    fn identity_is_gap_compressed() {
        let mut s = LongStats::default();
        // 90M 10D 10M, NM 12: 2 mismatches, one deletion event.
        // matches 98, columns 101.
        let a = Aln {
            cigar: vec![(op::M, 90), (op::D, 10), (op::M, 10)],
            nm: Some(12),
            ..Default::default()
        };
        s.add_identity(&a);
        // =/X without NM: 95 matches, 5 mismatches, one insertion.
        let b = Aln {
            cigar: vec![(op::EQ, 95), (op::I, 3), (op::X, 5)],
            nm: None,
            ..Default::default()
        };
        s.add_identity(&b);
        // M without NM cannot be scored.
        let c = Aln {
            cigar: vec![(op::M, 50)],
            nm: None,
            ..Default::default()
        };
        s.add_identity(&c);
        let id = s.report(true).identity.unwrap();
        assert_eq!(id.reads, 2);
        assert_eq!(id.mean, (98.0 + 95.0) / (101.0 + 101.0));
        // Bins 970 (98/101) and 940 (95/101): the median is their mean.
        assert_eq!(id.median, 0.955);
    }
}
