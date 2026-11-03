//! Targeted mode, end of stream: per-target depth, GC and read counts, and
//! the target-level summary (zero-coverage targets, uniformity, AT/GC
//! dropout, GC curve, distribution of normalised target coverage).

use std::sync::atomic::{AtomicU16, AtomicU32, Ordering::Relaxed};

use serde::{Deserialize, Serialize};

use crate::metrics::Layout;
use crate::targets::TargetSet;

/// One merged (padded) target.
#[derive(Debug, Clone, PartialEq)]
pub struct PerTarget {
    pub contig: String,
    pub start: u64,
    pub end: u64,
    pub name: String,
    /// Non-N bases: the positions depth statistics are taken over.
    pub non_n: u64,
    /// Filtered depth over the non-N bases.
    pub depth_sum: u64,
    pub min: u16,
    pub max: u16,
    pub zero_bases: u64,
    /// G+C over length, N in the denominator (Picard).
    pub gc: f64,
    /// Filtered reads with an aligned base in the target.
    pub reads: u32,
}

impl PerTarget {
    pub fn len(&self) -> u64 {
        self.end - self.start
    }

    pub fn is_empty(&self) -> bool {
        self.end == self.start
    }

    pub fn mean(&self) -> f64 {
        if self.non_n == 0 {
            0.0
        } else {
            self.depth_sum as f64 / self.non_n as f64
        }
    }
}

/// Per-target statistics, in layout order (segments are the merged targets).
pub fn per_target(
    layout: &Layout,
    depth: &[AtomicU16],
    targets: &TargetSet,
    gc: &[f64],
    reads: &[AtomicU32],
) -> Vec<PerTarget> {
    let mut out = Vec::new();
    for &tid in &layout.analysis {
        for (k, s) in layout.segs[tid as usize].iter().enumerate() {
            let (mut sum, mut non_n, mut zero, mut min, mut max) =
                (0u64, 0u64, 0u64, u16::MAX, 0u16);
            for pos in s.start..s.end {
                let g = s.off + pos - s.start;
                if layout.is_n(g) {
                    continue;
                }
                let d = depth[g as usize].load(Relaxed);
                non_n += 1;
                sum += d as u64;
                zero += (d == 0) as u64;
                min = min.min(d);
                max = max.max(d);
            }
            out.push(PerTarget {
                contig: layout.names[tid as usize].clone(),
                start: s.start,
                end: s.end,
                name: targets.merged_names[tid as usize][k].clone(),
                non_n,
                depth_sum: sum,
                min: if non_n == 0 { 0 } else { min },
                max,
                zero_bases: zero,
                gc: gc[s.id as usize],
                reads: reads[s.id as usize].load(Relaxed),
            });
        }
    }
    out
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct TargetGcPoint {
    pub gc: u8,
    pub targets: u64,
    /// Target length in this GC bin (N included, as Picard).
    pub target_bases: u64,
    /// (depth per target base in this bin) / (depth per target base overall).
    pub normalized_coverage: f64,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct TargetCoverageSummary {
    pub zero_coverage_targets: u64,
    /// Over the merged targets.
    pub zero_coverage_target_fraction: f64,
    /// Fraction of target territory with filtered depth > 0.2 x mean.
    pub uniformity_gt_0_2_mean: f64,
    /// Picard HsMetrics AT/GC dropout, as fractions (Picard prints x 100).
    pub at_dropout: f64,
    pub gc_dropout: f64,
    pub gc_curve: Vec<TargetGcPoint>,
    /// Targets by mean coverage / overall mean: 0.05-wide bins from 0 to 2,
    /// the last bin holding everything >= 2.
    pub normalized_coverage_histogram: Vec<u64>,
}

pub const NORM_BINS: usize = 41;
pub const NORM_WIDTH: f64 = 0.05;

/// `mean` is the overall filtered mean target coverage; `hist` the filtered
/// depth histogram over the target territory.
pub fn summarize(per: &[PerTarget], mean: f64, hist: &[u64]) -> TargetCoverageSummary {
    let zero = per
        .iter()
        .filter(|t| t.non_n > 0 && t.depth_sum == 0)
        .count() as u64;
    let total: u64 = hist.iter().sum();
    let above: u64 = hist
        .iter()
        .enumerate()
        .filter(|(d, _)| *d as f64 > 0.2 * mean)
        .map(|(_, c)| c)
        .sum();

    // Picard calculateGcMetrics: per GC% bin, share of summed depth versus
    // share of target length; negative differences sum to the dropouts.
    let mut tb = [0u64; 101];
    let mut ab = [0u64; 101];
    let mut nt = [0u64; 101];
    for t in per {
        let g = (t.gc * 100.0 + 0.5).floor() as usize;
        tb[g] += t.len();
        ab[g] += t.depth_sum;
        nt[g] += 1;
    }
    let (tt, ta): (u64, u64) = (tb.iter().sum(), ab.iter().sum());
    let (mut at, mut gcd) = (0.0, 0.0);
    let mut gc_curve = Vec::new();
    for i in 0..=100 {
        if nt[i] == 0 {
            continue;
        }
        let target_pct = tb[i] as f64 / tt as f64;
        let aligned_pct = if ta > 0 {
            ab[i] as f64 / ta as f64
        } else {
            0.0
        };
        let d = aligned_pct - target_pct;
        if d < 0.0 {
            if i <= 50 {
                at -= d;
            }
            if i >= 50 {
                gcd -= d;
            }
        }
        gc_curve.push(TargetGcPoint {
            gc: i as u8,
            targets: nt[i],
            target_bases: tb[i],
            normalized_coverage: if target_pct > 0.0 {
                aligned_pct / target_pct
            } else {
                0.0
            },
        });
    }

    let mut norm = vec![0u64; NORM_BINS];
    if mean > 0.0 {
        for t in per.iter().filter(|t| t.non_n > 0) {
            let b = ((t.mean() / mean) / NORM_WIDTH).floor() as usize;
            norm[b.min(NORM_BINS - 1)] += 1;
        }
    }
    TargetCoverageSummary {
        zero_coverage_targets: zero,
        zero_coverage_target_fraction: if per.is_empty() {
            0.0
        } else {
            zero as f64 / per.len() as f64
        },
        uniformity_gt_0_2_mean: if total > 0 {
            above as f64 / total as f64
        } else {
            0.0
        },
        at_dropout: at,
        gc_dropout: gcd,
        gc_curve,
        normalized_coverage_histogram: norm,
    }
}

/// `<prefix>.targets.tsv`: one row per merged target, BED coordinates.
pub fn tsv(per: &[PerTarget], mean: f64) -> String {
    let mut s = String::from(
        "chrom\tstart\tend\tname\tlength\tnon_n_bases\tgc\tmean_coverage\tnormalized_coverage\tmin_coverage\tmax_coverage\tzero_fraction\treads\n",
    );
    for t in per {
        let norm = if mean > 0.0 { t.mean() / mean } else { 0.0 };
        let zf = if t.non_n > 0 {
            t.zero_bases as f64 / t.non_n as f64
        } else {
            0.0
        };
        s.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{}\t{}\t{:.4}\t{}\n",
            t.contig,
            t.start,
            t.end,
            t.name,
            t.len(),
            t.non_n,
            t.gc,
            t.mean(),
            norm,
            t.min,
            t.max,
            zf,
            t.reads
        ));
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    fn t(len: u64, sum: u64, gc: f64) -> PerTarget {
        PerTarget {
            contig: "c".into(),
            start: 0,
            end: len,
            name: "t".into(),
            non_n: len,
            depth_sum: sum,
            min: 0,
            max: 0,
            zero_bases: 0,
            gc,
            reads: 0,
        }
    }

    #[test]
    fn dropout_follows_picard() {
        // Two equal-length targets at GC 30 and 70; all depth on the GC 30
        // target: GC 70 holds 50 % of target bases and 0 % of depth.
        let s = summarize(
            &[t(100, 1000, 0.30), t(100, 0, 0.70)],
            5.0,
            &[100, 0, 0, 0, 0, 0, 0, 0, 0, 0, 100],
        );
        assert!((s.gc_dropout - 0.5).abs() < 1e-12);
        assert_eq!(s.at_dropout, 0.0);
        assert_eq!(s.zero_coverage_targets, 1);
        assert_eq!(
            s.gc_curve.iter().map(|p| p.gc).collect::<Vec<_>>(),
            [30, 70]
        );
        assert!((s.gc_curve[0].normalized_coverage - 2.0).abs() < 1e-12);
        // Mean 5, 0.2 x mean = 1: positions at depth 10 count, zeros do not.
        assert!((s.uniformity_gt_0_2_mean - 0.5).abs() < 1e-12);
        // Target means 10 and 0 against overall 5: normalised 2.0 (last
        // bin) and 0.
        assert_eq!(
            (
                s.normalized_coverage_histogram[40],
                s.normalized_coverage_histogram[0]
            ),
            (1, 1)
        );
    }
}
