//! Sample identity at end of stream: sex check, mtDNA copy number, the SNP
//! fingerprint and the contamination estimate.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::metrics::pileup::Counts;
use crate::sites::{BASES, SiteSet, base_index};

// ---------------------------------------------------------------- sex check

/// Provisional bounds, to be calibrated on the first production samples.
pub const XX_X: (f64, f64) = (0.75, 1.25);
pub const XX_MAX_Y: f64 = 0.05;
pub const XY_X: (f64, f64) = (0.35, 0.65);
pub const XY_MIN_Y: f64 = 0.15;

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct SexReport {
    /// Filtered mean depth of chrX / autosomal mean.
    pub x_ratio: f64,
    /// Filtered mean depth of chrY / autosomal mean.
    pub y_ratio: f64,
    /// "XX", "XY" or "other".
    pub call: String,
}

fn contig<'a>(per_contig: &'a BTreeMap<String, f64>, names: &[&str]) -> Option<&'a f64> {
    names.iter().find_map(|n| per_contig.get(*n))
}

pub fn sex(per_contig: &BTreeMap<String, f64>, autosomal_mean: Option<f64>) -> Option<SexReport> {
    let a = autosomal_mean.filter(|a| *a > 0.0)?;
    let x = contig(per_contig, &["chrX", "X"])? / a;
    let y = contig(per_contig, &["chrY", "Y"])? / a;
    let call = if (XX_X.0..=XX_X.1).contains(&x) && y < XX_MAX_Y {
        "XX"
    } else if (XY_X.0..=XY_X.1).contains(&x) && y >= XY_MIN_Y {
        "XY"
    } else {
        "other"
    };
    Some(SexReport {
        x_ratio: x,
        y_ratio: y,
        call: call.into(),
    })
}

/// 2 x chrM mean / autosomal mean (whole-genome runs only).
pub fn mtdna_copy_number(
    per_contig: &BTreeMap<String, f64>,
    autosomal_mean: Option<f64>,
) -> Option<f64> {
    let a = autosomal_mean.filter(|a| *a > 0.0)?;
    Some(2.0 * contig(per_contig, &["chrM", "MT", "chrMT", "M"])? / a)
}

// -------------------------------------------------------------- fingerprint

pub const FP_MIN_DEPTH: u32 = 10;
/// Minor-allele fraction below this: homozygous.
pub const FP_HOM_MAX: f64 = 0.10;
/// Second-allele fraction in this range (and little else): heterozygous.
pub const FP_HET: (f64, f64) = (0.30, 0.70);

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct FingerprintSite {
    pub id: String,
    pub contig: String,
    /// 1-based.
    pub pos: u64,
    pub ref_base: String,
    pub depth: u32,
    pub a: u32,
    pub c: u32,
    pub g: u32,
    pub t: u32,
    /// "A/G" style with alleles sorted, "no_call" or "ambiguous".
    pub genotype: String,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct FingerprintReport {
    pub sites_file: String,
    pub min_depth: u32,
    pub sites: u64,
    pub called: u64,
    pub heterozygous: u64,
    pub no_call: u64,
    pub ambiguous: u64,
    pub genotypes: Vec<FingerprintSite>,
}

pub fn call_genotype(c: [u32; 4], min_depth: u32) -> String {
    let depth: u32 = c.iter().sum();
    if depth < min_depth || depth == 0 {
        return "no_call".into();
    }
    let mut order = [0usize, 1, 2, 3];
    // Most frequent first; ties in A, C, G, T order.
    order.sort_by(|&i, &j| c[j].cmp(&c[i]).then(i.cmp(&j)));
    let d = depth as f64;
    let (b1, b2) = (order[0], order[1]);
    let rest = (depth - c[b1]) as f64 / d;
    if rest < FP_HOM_MAX {
        let b = BASES[b1] as char;
        return format!("{b}/{b}");
    }
    let second = c[b2] as f64 / d;
    let others = (depth - c[b1] - c[b2]) as f64 / d;
    if (FP_HET.0..=FP_HET.1).contains(&second) && others < FP_HOM_MAX {
        let (x, y) = (b1.min(b2), b1.max(b2));
        return format!("{}/{}", BASES[x] as char, BASES[y] as char);
    }
    "ambiguous".into()
}

pub fn fingerprint(
    set: &SiteSet,
    counts: &Counts,
    names: &[String],
    min_depth: u32,
) -> FingerprintReport {
    let mut r = FingerprintReport {
        sites_file: set.path.clone(),
        min_depth,
        sites: set.sites.len() as u64,
        ..Default::default()
    };
    for (i, s) in set.sites.iter().enumerate() {
        let c = counts.get(i).copied().unwrap_or([0; 4]);
        let genotype = call_genotype(c, min_depth);
        match genotype.as_str() {
            "no_call" => r.no_call += 1,
            "ambiguous" => r.ambiguous += 1,
            g => {
                r.called += 1;
                if g.as_bytes()[0] != g.as_bytes()[2] {
                    r.heterozygous += 1;
                }
            }
        }
        r.genotypes.push(FingerprintSite {
            id: s.id.clone(),
            contig: names[s.tid as usize].clone(),
            pos: s.pos + 1,
            ref_base: (s.ref_base as char).to_string(),
            depth: c.iter().sum(),
            a: c[0],
            c: c[1],
            g: c[2],
            t: c[3],
            genotype,
        });
    }
    r
}

// ------------------------------------------------------------ contamination
//
// GATK GetPileupSummaries + CalculateContamination (source read 2026-11-03),
// with one simplification for germline samples: GATK segments the genome by
// minor-allele fraction to avoid loss-of-heterozygosity regions in tumours;
// here the minor-allele fraction is 0.5 everywhere, so one maximum-likelihood
// fit of the genotyping contamination replaces GATK's three
// segment-and-refit iterations.

pub const MIN_AF: f64 = 0.01;
pub const MAX_AF: f64 = 0.2;
pub const MIN_COVERAGE: u32 = 10;
pub const LOW_COVERAGE_RATIO: f64 = 0.5;
pub const HIGH_COVERAGE_RATIO: f64 = 3.0;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PileupSummary {
    pub ref_count: u32,
    pub alt_count: u32,
    pub total: u32,
    pub af: f64,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct ContaminationReport {
    pub sites_file: String,
    /// Biallelic SNPs loaded, and those with population AF in (0.01, 0.2).
    pub sites: u64,
    pub sites_in_af_range: u64,
    /// Sites with population AF in (0.01, 0.2) and at least one read.
    pub sites_with_reads: u64,
    /// ... passing the coverage filter.
    pub sites_used: u64,
    pub hom_alt_sites: u64,
    pub error_rate: f64,
    pub contamination: Option<f64>,
    pub error: Option<f64>,
}

/// Site summaries as GetPileupSummaries writes them.
pub fn pileup_summaries(set: &SiteSet, counts: &Counts) -> Vec<PileupSummary> {
    set.sites
        .iter()
        .enumerate()
        .filter_map(|(i, s)| {
            let af = s.af.filter(|f| MIN_AF < *f && *f < MAX_AF)?;
            let c = counts.get(i).copied().unwrap_or([0; 4]);
            let total: u32 = c.iter().sum();
            if total == 0 {
                return None;
            }
            Some(PileupSummary {
                ref_count: c[base_index(s.ref_base)?],
                alt_count: c[base_index(s.alt_base?)?],
                total,
                af,
            })
        })
        .collect()
}

fn median(v: &mut [f64]) -> f64 {
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n == 0 {
        0.0
    } else if n.is_multiple_of(2) {
        (v[n / 2 - 1] + v[n / 2]) / 2.0
    } else {
        v[n / 2]
    }
}

/// CalculateContamination.filterSitesByCoverage.
pub fn filter_by_coverage(sites: &[PileupSummary]) -> Vec<PileupSummary> {
    let covered: Vec<PileupSummary> = sites
        .iter()
        .copied()
        .filter(|s| s.total > MIN_COVERAGE)
        .collect();
    if covered.is_empty() {
        return covered;
    }
    let mut depths: Vec<f64> = covered.iter().map(|s| s.total as f64).collect();
    let mean = depths.iter().sum::<f64>() / depths.len() as f64;
    let low = median(&mut depths) * LOW_COVERAGE_RATIO;
    let high = mean * HIGH_COVERAGE_RATIO;
    covered
        .into_iter()
        .filter(|s| (s.total as f64) > low && (s.total as f64) < high)
        .collect()
}

fn ln_binom_kernel(n: u32, k: u32, p: f64) -> f64 {
    let p = p.clamp(1e-12, 1.0 - 1e-12);
    k as f64 * p.ln() + (n - k) as f64 * (1.0 - p).ln()
}

/// Log of the genotype-mixture likelihood of one site (binomial coefficient
/// dropped; it does not depend on the contamination).
fn site_log_likelihood(s: &PileupSummary, c: f64, err: f64) -> f64 {
    let f = s.af;
    let (k, n) = (s.alt_count, s.alt_count + s.ref_count);
    let priors = [(1.0 - f) * (1.0 - f), f * (1.0 - f), f * (1.0 - f), f * f];
    let afs = [err / 3.0, 0.5, 0.5, 1.0 - err];
    let logs: Vec<f64> = (0..4)
        .map(|g| priors[g].max(1e-300).ln() + ln_binom_kernel(n, k, (1.0 - c) * afs[g] + c * f))
        .collect();
    let m = logs.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    m + logs.iter().map(|l| (l - m).exp()).sum::<f64>().ln()
}

/// Contamination in [0, 0.5] maximising the summed site likelihood: a
/// 0.005 grid, then golden-section refinement around the best point.
pub fn fit_contamination(sites: &[PileupSummary], err: f64) -> f64 {
    let ll = |c: f64| {
        sites
            .iter()
            .map(|s| site_log_likelihood(s, c, err))
            .sum::<f64>()
    };
    if sites.is_empty() {
        return 0.0;
    }
    let step = 0.005;
    let best = (0..=100)
        .map(|i| i as f64 * step)
        .max_by(|a, b| ll(*a).total_cmp(&ll(*b)))
        .unwrap();
    let (mut lo, mut hi) = ((best - step).max(0.0), (best + step).min(0.5));
    let g = (5f64.sqrt() - 1.0) / 2.0;
    for _ in 0..60 {
        let (x1, x2) = (hi - g * (hi - lo), lo + g * (hi - lo));
        if ll(x1) < ll(x2) {
            lo = x1;
        } else {
            hi = x2;
        }
    }
    (lo + hi) / 2.0
}

/// Posterior that a site is hom-alt (ContaminationModel genotype
/// likelihoods, minor-allele fraction 0.5).
fn hom_alt_posterior(s: &PileupSummary, c: f64, err: f64) -> f64 {
    let f = s.af;
    let (k, n) = (s.alt_count, s.alt_count + s.ref_count);
    let priors = [(1.0 - f) * (1.0 - f), f * (1.0 - f), f * (1.0 - f), f * f];
    let afs = [err / 3.0, 0.5, 0.5, 1.0 - err];
    let logs: Vec<f64> = (0..4)
        .map(|g| priors[g].max(1e-300).ln() + ln_binom_kernel(n, k, (1.0 - c) * afs[g] + c * f))
        .collect();
    let m = logs.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let w: Vec<f64> = logs.iter().map(|l| (l - m).exp()).collect();
    w[3] / w.iter().sum::<f64>()
}

/// GATK's binarySearchFindZero: a zero of `f` in [lo, hi] if the sign
/// changes, to within `tol`.
fn find_zero(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64, tol: f64) -> Option<f64> {
    let (mut flo, fhi) = (f(lo), f(hi));
    if flo.signum() == fhi.signum() && flo != 0.0 && fhi != 0.0 {
        return None;
    }
    while hi - lo > tol {
        let mid = (lo + hi) / 2.0;
        let fm = f(mid);
        if fm.signum() == flo.signum() {
            lo = mid;
            flo = fm;
        } else {
            hi = mid;
        }
    }
    Some((lo + hi) / 2.0)
}

/// The closed-form HOM_ALT estimate and its standard error.
fn from_hom_alts(homs: &[PileupSummary], err: f64) -> Option<(f64, f64)> {
    if homs.is_empty() {
        return None;
    }
    let total: u64 = homs.iter().map(|s| s.total as u64).sum();
    let opposite: u64 = homs.iter().map(|s| s.ref_count as u64).sum();
    let error_depth = (total as f64 * err / 3.0).round() as u64;
    let numerator = opposite.saturating_sub(error_depth) as f64;
    let denom: f64 = homs.iter().map(|s| s.total as f64 * (1.0 - s.af)).sum();
    if denom <= 0.0 {
        return None;
    }
    let est = (numerator / denom).min(1.0);
    let coeff1: f64 = homs.iter().map(|s| (1.0 - s.af) * s.total as f64).sum();
    let coeff2: f64 = homs
        .iter()
        .map(|s| (1.0 - s.af) * s.af * (s.total as f64).powi(2))
        .sum();
    let error_of = |c: f64| (coeff1 * c * (1.0 - c) + coeff2 * c * c).max(0.0).sqrt() / denom;
    let upper = find_zero(|c| c - error_of(c) - est, est, 1.0, 1e-6);
    let lower = find_zero(|c| c + error_of(c) - est, 0.0, est, 1e-6);
    let se = match (upper, lower) {
        (Some(u), Some(l)) => (u - est).max(est - l),
        _ => error_of(est),
    };
    Some((est, se))
}

pub fn contamination(set: &SiteSet, counts: &Counts) -> ContaminationReport {
    let all = pileup_summaries(set, counts);
    let sites = filter_by_coverage(&all);
    let (sum_total, sum_other): (u64, u64) = sites.iter().fold((0, 0), |(t, o), s| {
        (
            t + s.total as u64,
            o + (s.total - s.ref_count - s.alt_count) as u64,
        )
    });
    let err = if sum_total > 0 {
        1.5 * sum_other as f64 / sum_total as f64
    } else {
        0.0
    };
    // Genotyping contamination: maximum likelihood over all sites (GATK
    // ContaminationModel), then the closed form over the hom-alt sites.
    let c = fit_contamination(&sites, err);
    let homs: Vec<PileupSummary> = sites
        .iter()
        .copied()
        .filter(|s| hom_alt_posterior(s, c, err) > 0.5)
        .collect();
    let n_homs = homs.len();
    let result = from_hom_alts(&homs, err);
    ContaminationReport {
        sites_file: set.path.clone(),
        sites: set.sites.len() as u64,
        sites_in_af_range: set
            .sites
            .iter()
            .filter(|s| s.af.is_some_and(|f| MIN_AF < f && f < MAX_AF))
            .count() as u64,
        sites_with_reads: all.len() as u64,
        sites_used: sites.len() as u64,
        hom_alt_sites: n_homs as u64,
        error_rate: err,
        contamination: result.map(|r| r.0),
        error: result.map(|r| r.1),
    }
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct IdentityReport {
    pub sex: Option<SexReport>,
    pub mtdna_copy_number: Option<f64>,
    pub fingerprint: Option<FingerprintReport>,
    pub contamination: Option<ContaminationReport>,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn genotype_calls() {
        assert_eq!(call_genotype([0, 6, 0, 6], 10), "C/T");
        assert_eq!(call_genotype([0, 0, 11, 0], 10), "G/G");
        assert_eq!(call_genotype([0, 5, 0, 0], 10), "no_call");
        assert_eq!(call_genotype([2, 0, 0, 8], 10), "ambiguous");
        // 1 of 12 other (8 %) is still homozygous.
        assert_eq!(call_genotype([1, 0, 11, 0], 10), "G/G");
        // Het needs the third and fourth alleles below 10 %.
        assert_eq!(call_genotype([4, 4, 2, 0], 10), "ambiguous");
    }

    #[test]
    fn sex_calls() {
        let pc = |x: f64, y: f64| -> BTreeMap<String, f64> {
            [
                ("chr1".to_string(), 30.0),
                ("chrX".to_string(), x),
                ("chrY".to_string(), y),
            ]
            .into_iter()
            .collect()
        };
        assert_eq!(sex(&pc(30.0, 0.3), Some(30.0)).unwrap().call, "XX");
        assert_eq!(sex(&pc(15.0, 9.0), Some(30.0)).unwrap().call, "XY");
        assert_eq!(sex(&pc(30.0, 9.0), Some(30.0)).unwrap().call, "other"); // XXY-like
        assert_eq!(sex(&pc(15.0, 0.3), Some(30.0)).unwrap().call, "other"); // X0-like
        let no_y: BTreeMap<String, f64> = [("chrX".to_string(), 30.0)].into_iter().collect();
        assert!(sex(&no_y, Some(30.0)).is_none());
        let mt: BTreeMap<String, f64> = [("chrM".to_string(), 3000.0)].into_iter().collect();
        assert_eq!(mtdna_copy_number(&mt, Some(30.0)), Some(200.0));
    }

    fn s(r: u32, a: u32, other: u32, af: f64) -> PileupSummary {
        PileupSummary {
            ref_count: r,
            alt_count: a,
            total: r + a + other,
            af,
        }
    }

    #[test]
    fn coverage_filter_matches_gatk_bounds() {
        // Depths 5 (< 11), 40, 40, 40, 400 (> 3 x mean): median 40 -> low 20,
        // mean of covered (40, 40, 40, 400) = 130 -> high 390.
        let v = vec![
            s(5, 0, 0, 0.1),
            s(40, 0, 0, 0.1),
            s(20, 20, 0, 0.1),
            s(0, 40, 0, 0.1),
            s(400, 0, 0, 0.1),
        ];
        let kept: Vec<u32> = filter_by_coverage(&v).iter().map(|x| x.total).collect();
        assert_eq!(kept, vec![40, 40, 40]);
    }

    #[test]
    fn hom_alt_estimate_matches_independent_computation() {
        // Expected values from a separate Python implementation of the GATK
        // closed form, error formula and binary search: 16 ref reads over
        // 365 depth-weighted opposite-allele bases.
        let homs = vec![s(5, 95, 0, 0.1), s(3, 97, 0, 0.15), s(8, 192, 0, 0.05)];
        let (est, se) = from_hom_alts(&homs, 0.0).unwrap();
        assert!((est - PY_EST).abs() < 1e-12, "{est}");
        assert!((se - PY_SE).abs() < 1e-5, "{se}");
    }
    /// 100 hom-alt sites (AF 0.1, depth 100), 18 het, 82 hom-ref, in
    /// proportion to the population frequencies; `ref_at_hom_alt` ref reads
    /// at each hom-alt site.
    fn sample(ref_at_hom_alt: u32) -> Vec<PileupSummary> {
        let mut v = Vec::new();
        for _ in 0..100 {
            v.push(s(ref_at_hom_alt, 100 - ref_at_hom_alt, 0, 0.1));
        }
        for _ in 0..18 {
            v.push(s(50, 50, 0, 0.1));
        }
        for _ in 0..82 {
            v.push(s(100, 0, 0, 0.1));
        }
        v
    }

    #[test]
    fn fitted_genotyping_finds_hom_alts_and_estimates() {
        // 5 ref reads per hom-alt site: 500 / (100 x 100 x 0.9) = 0.0556.
        let v = sample(5);
        let c = fit_contamination(&v, 0.0);
        assert!(c > 0.0 && c < 0.2, "{c}");
        let homs: Vec<_> = v
            .iter()
            .copied()
            .filter(|x| hom_alt_posterior(x, c, 0.0) > 0.5)
            .collect();
        assert_eq!(homs.len(), 100);
        let (est, _) = from_hom_alts(&homs, 0.0).unwrap();
        assert!((est - 500.0 / 9000.0).abs() < 1e-12);
        // A clean sample: 0.
        let clean = sample(0);
        let c0 = fit_contamination(&clean, 0.0);
        let homs: Vec<_> = clean
            .iter()
            .copied()
            .filter(|x| hom_alt_posterior(x, c0, 0.0) > 0.5)
            .collect();
        assert_eq!(from_hom_alts(&homs, 0.0).unwrap().0, 0.0);
    }

    const PY_EST: f64 = 0.043835616438356165;
    const PY_SE: f64 = 0.016291003031273413;
}
