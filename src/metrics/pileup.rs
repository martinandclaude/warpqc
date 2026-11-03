//! Allele counts at SNP sites, per template, into thread-local A/C/G/T
//! counters. Each site table has its own read and base rules: the
//! fingerprint uses WarpQC's filtered-read rules, contamination uses GATK
//! GetPileupSummaries' defaults.

use crate::record::Aln;
use crate::sites::{SiteSet, base_index};

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PileupRule {
    pub min_mapq: u8,
    pub min_bq: u8,
    /// Count a site covered by both mates once (the higher-quality base).
    pub dedupe_overlap: bool,
    /// Skip reads whose mate is mapped to another contig (GATK
    /// MATE_ON_SAME_CONTIG_OR_NO_MAPPED_MATE).
    pub mate_same_contig: bool,
}

impl PileupRule {
    /// WarpQC's filtered reads: non-duplicate, MAPQ >= min_mapq, BQ >= min_bq,
    /// mate overlap counted once.
    pub fn filtered(min_mapq: u8, min_bq: u8) -> PileupRule {
        PileupRule {
            min_mapq,
            min_bq,
            dedupe_overlap: true,
            mate_same_contig: false,
        }
    }

    /// GATK GetPileupSummaries defaults: MAPQ >= 50, no base-quality
    /// minimum, both mates counted.
    pub fn gatk() -> PileupRule {
        PileupRule {
            min_mapq: 50,
            min_bq: 0,
            dedupe_overlap: false,
            mate_same_contig: true,
        }
    }
}

pub struct Pileup {
    pub sites: SiteSet,
    pub rule: PileupRule,
}

/// A, C, G, T counts per site.
pub type Counts = Vec<[u32; 4]>;

impl Pileup {
    /// `reads`: the template's primary, mapped, not QC-fail reads with their
    /// duplicate verdicts.
    pub fn add_template(
        &self,
        reads: &[(&Aln, bool)],
        counts: &mut Counts,
        obs: &mut Vec<(usize, u8, u8)>,
    ) {
        obs.clear();
        for &(a, dup) in reads {
            if dup || a.mapq < self.rule.min_mapq || a.seq.is_empty() {
                continue;
            }
            if self.rule.mate_same_contig
                && a.has(crate::record::flag::PAIRED)
                && !a.has(crate::record::flag::MATE_UNMAPPED)
                && a.mate_tid != a.tid
            {
                continue;
            }
            a.for_each_match_block(|r, q, l| {
                for i in self.sites.in_range(a.tid, r, r + l as i64) {
                    let qi = q + (self.sites.sites[i].pos as i64 - r) as usize;
                    let (Some(&b), bq) = (a.seq.get(qi), a.bq(qi)) else {
                        continue;
                    };
                    if let Some(bi) = base_index(b)
                        && bq >= self.rule.min_bq
                    {
                        obs.push((i, bi as u8, bq));
                    }
                }
            });
        }
        if obs.is_empty() {
            return;
        }
        if counts.is_empty() {
            counts.resize(self.sites.sites.len(), [0; 4]);
        }
        if self.rule.dedupe_overlap {
            // Highest base quality first per site; the first mate wins ties.
            obs.sort_by(|x, y| x.0.cmp(&y.0).then(y.2.cmp(&x.2)));
            obs.dedup_by_key(|o| o.0);
        }
        for &(i, b, _) in obs.iter() {
            counts[i][b as usize] += 1;
        }
    }
}

pub fn merge(into: &mut Counts, from: &Counts) {
    if from.is_empty() {
        return;
    }
    if into.is_empty() {
        into.resize(from.len(), [0; 4]);
    }
    for (a, b) in into.iter_mut().zip(from) {
        for k in 0..4 {
            a[k] += b[k];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::record::{TidMap, parse_sam};
    use crate::sites::Site;

    fn set() -> SiteSet {
        let mut s = SiteSet::default();
        s.sites = vec![Site {
            tid: 0,
            pos: 5,
            id: "s".into(),
            ref_base: b'C',
            alt_base: Some(b'T'),
            af: Some(0.1),
        }];
        s.set_starts(1);
        s
    }

    fn aln(line: &str) -> Aln {
        let mut a = Aln::default();
        parse_sam(
            line.as_bytes(),
            &mut TidMap::new(&["chr1".into(), "chr2".into()]),
            &mut a,
        )
        .unwrap();
        a
    }

    #[test]
    fn overlap_is_counted_once_with_the_better_base() {
        let p = Pileup {
            sites: set(),
            rule: PileupRule::filtered(20, 20),
        };
        // Both mates cover 0-based 5: R1 has T at Q40, R2 C at Q30.
        let r1 = aln("p\t99\tchr1\t1\t60\t10M\t=\t3\t12\tAAAAATAAAA\tIIIIIIIIII");
        let r2 = aln("p\t147\tchr1\t3\t60\t10M\t=\t1\t-12\tAAACAAAAAA\tIII?IIIIII");
        let (mut c, mut obs) = (Counts::new(), Vec::new());
        p.add_template(&[(&r1, false), (&r2, false)], &mut c, &mut obs);
        assert_eq!(c[0], [0, 0, 0, 1]);
        // GATK rule: both mates counted, no BQ minimum.
        let g = Pileup {
            sites: set(),
            rule: PileupRule::gatk(),
        };
        let mut c = Counts::new();
        let r1 = aln("p\t99\tchr1\t1\t60\t10M\t=\t3\t12\tAAAAATAAAA\tIIIIIIIIII");
        let r2 = aln("p\t147\tchr1\t3\t60\t10M\t=\t1\t-12\tAAACAAAAAA\tIII#IIIIII");
        g.add_template(&[(&r1, false), (&r2, false)], &mut c, &mut obs);
        assert_eq!(c[0], [0, 1, 0, 1]);
    }

    #[test]
    fn read_rules() {
        let p = Pileup {
            sites: set(),
            rule: PileupRule::gatk(),
        };
        let mut obs = Vec::new();
        let ok = aln("a\t0\tchr1\t1\t60\t10M\t*\t0\t0\tAAAAACAAAA\tIIIIIIIIII");
        let lowq = aln("b\t0\tchr1\t1\t49\t10M\t*\t0\t0\tAAAAACAAAA\tIIIIIIIIII");
        let other_contig_mate = aln("c\t65\tchr1\t1\t60\t10M\tchr2\t5\t0\tAAAAACAAAA\tIIIIIIIIII");
        let deletion = aln("d\t0\tchr1\t1\t60\t5M1D4M\t*\t0\t0\tAAAAAAAAA\tIIIIIIIII");
        let mut c = Counts::new();
        for (a, dup) in [
            (&ok, false),
            (&ok, true),
            (&lowq, false),
            (&other_contig_mate, false),
            (&deletion, false),
        ] {
            p.add_template(&[(a, dup)], &mut c, &mut obs);
        }
        // Only `ok` counts: duplicate, MAPQ 49, mate on chr2 and the deleted
        // base are all skipped.
        assert_eq!(c[0], [0, 1, 0, 0]);
    }
}
