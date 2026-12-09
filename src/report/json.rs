//! The `<prefix>.qc.json` schema (1.x). Fractions are 0-1 floats.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::metrics::align::AlignReport;
use crate::metrics::coverage::Exclusions;
use crate::metrics::insert::{InsertReport, OrientationReport};
use crate::summary::depth::DepthReport;

pub const SCHEMA_VERSION: &str = "1.4";

/// What kind of run a report describes; it decides which sections exist.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Mode {
    /// Paired or single short reads in aligner order.
    Short,
    /// `--long-reads` on an aligned BAM.
    Long,
    /// `--long-reads` on an unaligned BAM: read-level metrics only.
    LongUnaligned,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Report {
    pub schema_version: String,
    pub tool: Tool,
    pub sample: String,
    pub inputs: Inputs,
    pub parameters: Parameters,
    pub definitions: BTreeMap<String, String>,
    pub warnings: Vec<String>,
    /// Null for an unaligned BAM.
    pub alignment: Option<Alignment>,
    /// Null in long-read mode, as is `duplicates`.
    pub insert_size: Option<InsertSize>,
    pub duplicates: Option<Duplicates>,
    /// Null for an unaligned BAM.
    pub coverage: Option<CoverageSection>,
    /// Absent in schema 1.0 reports.
    #[serde(default)]
    pub uniformity: crate::summary::uniformity::UniformityReport,
    /// Targeted mode only (`--targets`); null for whole-genome runs.
    #[serde(default)]
    pub targets: Option<TargetsReport>,
    /// Sex check, mtDNA copy number, fingerprint, contamination (schema 1.3).
    #[serde(default)]
    pub identity: crate::summary::identity::IdentityReport,
    /// Long-read mode only (`--long-reads`, schema 1.4); null otherwise.
    #[serde(default)]
    pub long_reads: Option<crate::metrics::long::LongReadsReport>,
    pub per_lane: BTreeMap<String, Lane>,
    pub qc_status: QcStatus,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Tool {
    pub name: String,
    pub version: String,
    pub command: String,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Inputs {
    pub input: String,
    pub reference: String,
    /// MD5 over the ordered "name<TAB>length<TAB>M5" lines of the reference.
    pub reference_md5: String,
    pub lanes: Vec<String>,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Parameters {
    pub min_mapq: u8,
    pub min_bq: u8,
    pub optical_distance: u32,
    pub depth_thresholds: Vec<u32>,
    pub raw_depth: bool,
    pub library: String,
    pub analysis_contigs: Vec<String>,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Alignment {
    #[serde(flatten)]
    pub stats: AlignReport,
    pub incomplete_templates: u64,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct InsertSize {
    /// FR is the headline orientation.
    #[serde(flatten)]
    pub fr: OrientationReport,
    pub orientation_fractions: BTreeMap<String, f64>,
    pub rf: OrientationReport,
    pub tandem: OrientationReport,
}

impl From<InsertReport> for InsertSize {
    fn from(r: InsertReport) -> InsertSize {
        let orientation_fractions = [
            ("fr", r.fr.fraction),
            ("rf", r.rf.fraction),
            ("tandem", r.tandem.fraction),
        ]
        .into_iter()
        .map(|(k, v)| (k.to_string(), v))
        .collect();
        let mut rf = r.rf;
        let mut tandem = r.tandem;
        rf.histogram.clear();
        tandem.histogram.clear();
        InsertSize {
            fr: r.fr,
            orientation_fractions,
            rf,
            tandem,
        }
    }
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Duplicates {
    /// Picard PERCENT_DUPLICATION.
    pub rate: f64,
    pub optical_rate: Option<f64>,
    pub non_optical_rate: Option<f64>,
    pub cross_lane_fraction: f64,
    /// Picard ESTIMATED_LIBRARY_SIZE (optical duplicates excluded).
    pub est_library_size: Option<u64>,
    pub pairs_examined: u64,
    pub duplicate_pairs: u64,
    pub optical_duplicate_pairs: Option<u64>,
    pub fragments_examined: u64,
    pub duplicate_fragments: u64,
    pub duplicate_groups: u64,
    pub distinct_pair_signatures: u64,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct CoverageSection {
    pub filtered: DepthReport,
    pub raw: Option<DepthReport>,
    pub exclusions: ExclusionReport,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct ExclusionReport {
    pub mapq: f64,
    pub dupe: f64,
    pub baseq: f64,
    pub overlap: f64,
    pub capped: f64,
    pub total: f64,
    pub bases: BTreeMap<String, u64>,
}

impl ExclusionReport {
    /// Denominator as Picard: counted bases plus every exclusion.
    pub fn new(e: &Exclusions, counted: u64) -> ExclusionReport {
        let excluded = e.mapq + e.dupe + e.baseq + e.overlap + e.capped;
        let denom = (counted + excluded) as f64;
        let f = |x: u64| if denom > 0.0 { x as f64 / denom } else { 0.0 };
        ExclusionReport {
            mapq: f(e.mapq),
            dupe: f(e.dupe),
            baseq: f(e.baseq),
            overlap: f(e.overlap),
            capped: f(e.capped),
            total: f(excluded),
            bases: [
                ("counted", counted),
                ("mapq", e.mapq),
                ("dupe", e.dupe),
                ("baseq", e.baseq),
                ("overlap", e.overlap),
                ("capped", e.capped),
            ]
            .into_iter()
            .map(|(k, v)| (k.to_string(), v))
            .collect(),
        }
    }
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Lane {
    pub templates: u64,
    pub reads: u64,
    pub mapped_fraction: f64,
    pub pairs_examined: u64,
    /// Fractional: each member of a group of n counts (n - 1)/n here.
    pub duplicate_pairs: f64,
    pub duplicate_rate: f64,
    pub optical_duplicate_pairs: Option<u64>,
    pub optical_rate: Option<f64>,
    /// FR pairs, non-duplicate (absent in schema 1.0).
    #[serde(default)]
    pub insert_median: Option<f64>,
    /// As alignment.mismatch_rate, for this lane (absent in schema 1.0).
    #[serde(default)]
    pub mismatch_rate: Option<f64>,
}

pub use crate::report::thresholds::QcStatus;

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct TargetsReport {
    pub bed: String,
    pub padding: u64,
    /// BED intervals on analysis contigs, and after padding and merging.
    pub intervals: u64,
    pub merged_intervals: u64,
    /// Padded, merged target bases, N included ...
    pub span: u64,
    /// ... and without N: the coverage territory.
    pub territory: u64,
    /// Primary, mapped, not QC-fail reads, and those with an aligned base
    /// in a target.
    pub reads: u64,
    pub on_target_reads: u64,
    pub on_target_read_fraction: f64,
    /// The same without duplicates.
    pub unique_reads: u64,
    pub unique_on_target_reads: u64,
    pub unique_on_target_read_fraction: f64,
    /// Picard CollectHsMetrics-style bases (see definitions).
    pub near_distance: u64,
    pub aligned_bases: u64,
    pub on_target_bases: u64,
    pub near_target_bases: u64,
    pub off_target_bases: u64,
    /// (on + near) / aligned: Picard PCT_SELECTED_BASES.
    pub selected_bases_fraction: f64,
    /// off / aligned: Picard PCT_OFF_BAIT.
    pub off_target_bases_fraction: f64,
    /// on / (on + near): Picard ON_BAIT_VS_SELECTED.
    pub on_vs_selected: f64,
    /// (on / aligned) / (span / genome size): Picard FOLD_ENRICHMENT.
    pub fold_enrichment: f64,
    pub genome_size: u64,
    #[serde(flatten)]
    pub coverage: crate::summary::targets::TargetCoverageSummary,
}

impl Report {
    /// Reads a report written by any 1.x version.
    pub fn from_json(bytes: &[u8]) -> crate::error::Result<Report> {
        let r: Report = serde_json::from_slice(bytes)
            .map_err(|e| crate::error::input(format!("not a WarpQC report: {e}")))?;
        if !r.schema_version.starts_with("1.") {
            return Err(crate::error::input(format!(
                "report schema {} is not supported (expected 1.x)",
                r.schema_version
            )));
        }
        Ok(r)
    }

    pub fn to_json(&self) -> Vec<u8> {
        let mut b = serde_json::to_vec_pretty(self).expect("report serialises");
        b.push(b'\n');
        b
    }

    pub fn apply_thresholds(&mut self, t: &crate::report::thresholds::Thresholds) {
        let v = serde_json::to_value(&*self).expect("report serialises");
        self.qc_status = t.evaluate(&v);
    }

    /// A report with the shape of a real one for this configuration (all
    /// values zero or null), used to check threshold paths before a run.
    pub fn skeleton(
        mode: Mode,
        thresholds: &[u32],
        contigs: &[String],
        raw: bool,
        targeted: bool,
        fingerprint: bool,
        contamination: bool,
    ) -> serde_json::Value {
        let depth = DepthReport {
            pct_ge: thresholds.iter().map(|t| (t.to_string(), 0.0)).collect(),
            per_contig: contigs.iter().map(|c| (c.clone(), 0.0)).collect(),
            ..Default::default()
        };
        let aligned = mode != Mode::LongUnaligned;
        let r = Report {
            alignment: aligned.then(Default::default),
            insert_size: (mode == Mode::Short).then(Default::default),
            duplicates: (mode == Mode::Short).then(Default::default),
            coverage: aligned.then(|| CoverageSection {
                filtered: depth.clone(),
                raw: raw.then_some(depth),
                ..Default::default()
            }),
            targets: targeted.then(TargetsReport::default),
            identity: crate::summary::identity::IdentityReport {
                sex: aligned.then(Default::default),
                fingerprint: fingerprint.then(Default::default),
                contamination: contamination.then(Default::default),
                ..Default::default()
            },
            long_reads: (mode != Mode::Short)
                .then(|| crate::metrics::long::LongReadsReport::skeleton(aligned)),
            ..Default::default()
        };
        serde_json::to_value(&r).expect("report serialises")
    }
}

/// Definitions for a long-read run: the short-read ones that still hold,
/// with the entries that change replaced.
pub fn long_definitions(aligned: bool) -> BTreeMap<String, String> {
    let mut d: BTreeMap<String, String> = if aligned {
        definitions()
            .into_iter()
            .filter(|(k, _)| {
                ![
                    "insert_size",
                    "duplicates.",
                    "per_lane.",
                    "alignment.chimeric",
                ]
                .iter()
                .any(|p| k.starts_with(p))
            })
            .collect()
    } else {
        BTreeMap::new()
    };
    let mut add = |k: &str, v: &str| {
        d.insert(k.to_string(), v.to_string());
    };
    add(
        "long_reads.reads",
        "primary records (not secondary, not supplementary), mapped or not; each record is handled on its own, so the BAM may be in any order",
    );
    add(
        "long_reads.length",
        "read length = SEQ length. N50 / N90: the length L such that reads of at least L hold 50 % / 90 % of the bases. \
         Median as htsjdk (mean of the two middle values); histogram in 500 bp bins",
    );
    add(
        "long_reads.quality",
        "mean read quality = -10 log10 of the mean per-base error probability from QUAL (the convention of dorado and NanoPlot), \
         not the arithmetic mean of the Phred values; binned at 0.1, so median_read_q is exact to 0.1. \
         mean_base_q is the same over all bases. Reads without QUAL are left out",
    );
    add(
        "long_reads.gc_fraction",
        "G+C over A+C+G+T bases of primary records",
    );
    add(
        "long_reads.duplicate_flagged_reads",
        "primary records with the duplicate flag (0x400) set, e.g. by pbmarkdup. WarpQC does not look for duplicates among long reads",
    );
    if aligned {
        add(
            "long_reads.identity",
            "gap-compressed identity per primary mapped record: matches / (matches + mismatches + insertion events + deletion events), \
             mismatches = NM - inserted - deleted bases (X operations when NM is absent and the CIGAR uses =/X). \
             median from 0.001-wide bins; mean = summed matches / summed columns",
        );
        add(
            "alignment.total_templates",
            "long-read mode: primary records; the paired-read fields are 0",
        );
        add(
            "coverage.filtered",
            "long-read mode: primary and supplementary records, not QC-fail, not flagged duplicate, MAPQ >= min_mapq; M,=,X bases with BQ >= min_bq \
             (min_bq defaults to 0 here: no base-quality filter). Deletions are not counted. A reference position covered by both a primary and \
             a supplementary record of one read counts twice",
        );
        add(
            "coverage.raw",
            "long-read mode: primary and supplementary records, not QC-fail, any MAPQ, flagged duplicates included, M,=,X bases (mosdepth default with -F 772)",
        );
        add(
            "coverage.exclusions",
            "per base at non-N analysis positions, first matching reason in the order MAPQ, duplicate flag, base quality, cap; overlap is always 0 in long-read mode",
        );
        add(
            "uniformity.bins",
            "long-read mode: the value of a bin is its summed filtered depth (aligned bases), not read starts, because a 1 kb bin holds only a few \
             long-read starts. Neighbouring bins share reads, so PMAD is much lower than for short reads and not comparable with it or with DRAGEN",
        );
        add(
            "identity.fingerprint",
            "as for short reads, from primary and supplementary records; no mate overlap. With the long-read default min_bq 0 every base counts",
        );
    }
    d
}

pub fn identity_definitions() -> BTreeMap<String, String> {
    [
        ("identity.sex",
         "x_ratio and y_ratio = filtered mean depth of chrX and chrY over the autosomal mean (over targets in targeted mode). \
          XX: x 0.75-1.25 and y < 0.05; XY: x 0.35-0.65 and y >= 0.15; otherwise other. Provisional bounds, to be calibrated"),
        ("identity.mtdna_copy_number", "2 x filtered chrM mean depth / autosomal mean; whole-genome runs only"),
        ("identity.fingerprint",
         "A/C/G/T counts at the --fingerprint-sites positions from filtered reads (non-duplicate, MAPQ >= min_mapq), bases with BQ >= min_bq, \
          a site covered by both mates counted once (higher BQ). Genotype: depth >= min_depth; other alleles < 10 % -> homozygous; \
          second allele 30-70 % with the rest < 10 % -> heterozygous; otherwise ambiguous. Alleles sorted alphabetically"),
        ("identity.contamination",
         "GATK GetPileupSummaries + CalculateContamination: sites with population AF in (0.01, 0.2), primary non-duplicate reads with MAPQ >= 50 and \
          the mate on the same contig, no BQ minimum, both mates counted; sites with depth > 10, > 0.5 x median and < 3 x mean; \
          error rate = 1.5 x other-allele fraction; hom-alt sites by posterior > 0.5; contamination = (ref reads at hom-alt sites - depth x error / 3) \
          / sum(depth x (1 - AF)), with GATK's standard error. Germline simplification: minor-allele fraction 0.5 everywhere (no LOH segmentation) \
          and one maximum-likelihood fit of the genotyping contamination over [0, 0.5]"),
    ]
    .into_iter()
    .map(|(k, v)| (k.to_string(), v.to_string()))
    .collect()
}

/// Extra definitions for targeted runs.
pub fn target_definitions() -> BTreeMap<String, String> {
    [
        ("targets.intervals",
         "BED intervals on analysis contigs, padded by --target-padding on both sides and merged where they overlap or touch \
          (Picard merges overlapping and abutting intervals too, without padding)"),
        ("targets.territory",
         "non-N bases of the merged targets; coverage.filtered and coverage.raw are over this territory. Picard counts N bases in TARGET_TERRITORY"),
        ("targets.on_target_read_fraction",
         "primary, mapped, not QC-fail reads with at least one aligned (M/=/X) base in a target; unique_* excludes duplicates. \
          Picard has no read-level equivalent"),
        ("targets.bases",
         "Picard CollectHsMetrics bait rule: M/=/X bases of mapped, non-secondary, not QC-fail records, duplicates and supplementary included, \
          no MAPQ filter; if the record's span is within near_distance of a target, its in-target bases are on and the rest near, otherwise all off. \
          selected_bases_fraction = PCT_SELECTED_BASES, off_target_bases_fraction = PCT_OFF_BAIT, fold_enrichment = FOLD_ENRICHMENT"),
        ("targets.coverage",
         "filtered depth as in coverage.filtered (supplementary excluded, mate overlap once); Picard keeps supplementary and clips the left mate. \
          zero_coverage_target_fraction is over merged targets (Picard divides by the unmerged count)"),
        ("targets.uniformity_gt_0_2_mean", "fraction of the target territory with filtered depth > 0.2 x mean target depth"),
        ("targets.dropout",
         "Picard HsMetrics AT/GC dropout as fractions (Picard prints x 100): per target GC = G+C over length with N included, \
          per GC% bin the share of summed filtered depth minus the share of target length, negative values summed over GC 0-50 and 50-100"),
        ("targets.reads_per_target",
         "in <prefix>.targets.tsv: filtered reads (non-duplicate, MAPQ >= min_mapq) with an aligned base in the target, once per target"),
    ]
    .into_iter()
    .map(|(k, v)| (k.to_string(), v.to_string()))
    .collect()
}

pub fn definitions() -> BTreeMap<String, String> {
    [
        ("alignment.chimeric_read_fraction",
         "primary reads with the mate on another contig and own MAPQ >= 5 (samtools flagstat), over primary reads with both mates mapped"),
        ("alignment.chimeric_pair_fraction",
         "templates with mates on different contigs and both MAPQ >= 5, over templates with both mates mapped"),
        ("alignment.mismatch_rate",
         "(NM - inserted - deleted bases) / M,=,X bases, primary mapped reads carrying NM"),
        ("alignment.indel_rate_per_100", "insertion and deletion events per 100 M,=,X bases, primary mapped reads"),
        ("alignment.off_target_fraction", "primary mapped reads on non-analysis contigs / primary mapped reads"),
        ("insert_size",
         "one count per pair from R2 |TLEN|: both mates mapped, same contig, non-duplicate, TLEN != 0 (Picard); \
          orientation as htsjdk >= 5.0.0 / Picard >= 3.5.0 (forward start <= reverse end; Picard 3.4.0 differs on dovetailed pairs); \
          mean and sd over inserts <= median + 10 MAD (Picard's upper-only trim); percentiles as htsjdk getPercentile"),
        ("duplicates.signature",
         "library + per mate (contig, unclipped 5' position, strand), ends in canonical order (Picard)"),
        ("duplicates.kept_member",
         "the first-seen member of a group is kept for coverage and insert size; Picard keeps the highest base-quality sum"),
        ("duplicates.fragments",
         "fragments (mate unmapped or unpaired) are compared with fragments only; Picard also marks fragments at pair-end positions"),
        ("duplicates.optical",
         "same lane (Picard: read group) and tile, |dx| <= d and |dy| <= d, split by R1 orientation as Picard; single linkage, k - 1 per cluster. Picard's keeper-based pass can count slightly fewer in chains (0.17 % fewer on a synthetic test set)"),
        ("duplicates.optical_rate", "2 x optical duplicate pairs over the PERCENT_DUPLICATION denominator"),
        ("duplicates.cross_lane_fraction",
         "duplicate pairs in groups whose members span more than one flowcell:lane / all duplicate pairs"),
        ("per_lane.duplicates",
         "pairs only; each member of a duplicate group of n counts (n - 1)/n duplicates in its own lane (expected value under a random keeper), so no lane is favoured and lanes sum to the total"),
        ("coverage.filtered",
         "primary, non-duplicate, not QC-fail, MAPQ >= min_mapq; M,=,X bases with BQ >= min_bq and not N; mate overlap counted once. \
          Supplementary records excluded (Picard CollectWgsMetrics includes them); reads with an unmapped mate included \
          (Picard's default COUNT_UNPAIRED=false excludes them)"),
        ("coverage.raw",
         "primary, not QC-fail, any MAPQ, duplicates included, no BQ filter, M,=,X bases, mate overlap counted once (mosdepth default with -F 2820)"),
        ("coverage.territory", "non-N reference positions of the analysis contigs; depth saturates at 65,535 (Picard caps at 250)"),
        ("coverage.fold80", "mean / 20th-percentile depth with zero-depth positions included (Picard); null if that percentile is 0"),
        ("coverage.exclusions",
         "per base at non-N analysis positions, first matching reason in Picard order (MAPQ, duplicate, base quality, overlap, cap), \
          over counted + excluded bases. Picard charges whole reads for MAPQ and duplicates"),
    ]
    .into_iter()
    .map(|(k, v)| (k.to_string(), v.to_string()))
    .collect()
}
