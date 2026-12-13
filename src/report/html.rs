//! `<prefix>.qc.html`: one self-contained page rendered from the report
//! alone (so `warpqc render` can rebuild it from the JSON). No external
//! requests, no JavaScript; the full JSON is embedded for re-extraction.

use askama::Template;

use crate::metrics::long::LongReadsReport;
use crate::report::json::{CoverageSection, Duplicates, Report};
use crate::report::multiqc::cumulative;
use crate::report::svg::{Mark, Plot, Series, render};

struct Row {
    label: String,
    value: String,
    status: String,
    rule: String,
}

/// One of the headline numbers above the summary table.
struct Tile {
    label: &'static str,
    value: String,
    unit: &'static str,
    /// The threshold check on this metric, if there is one.
    status: String,
}

struct PlotHtml {
    heading: String,
    svg: String,
}

#[derive(Template)]
#[template(path = "report.html")]
struct Page {
    sample: String,
    version: String,
    input: String,
    reference: String,
    reference_md5: String,
    lanes: String,
    mode: String,
    overall_class: String,
    overall_label: String,
    quip: &'static str,
    tiles: Vec<Tile>,
    summary: Vec<Row>,
    warnings: Vec<String>,
    plots: Vec<PlotHtml>,
    lane_header: Vec<&'static str>,
    lane_rows: Vec<Vec<String>>,
    fp_rows: Vec<Vec<String>>,
    definitions: Vec<(String, String)>,
    json: String,
}

fn pct(x: f64) -> String {
    format!("{:.2} %", 100.0 * x)
}

fn num(x: f64, digits: usize) -> String {
    format!("{x:.digits$}")
}

fn opt(x: Option<f64>, f: impl Fn(f64) -> String) -> String {
    x.map_or("n/a".into(), f)
}

fn thousands(n: u64) -> String {
    let s = n.to_string();
    let mut o = String::new();
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i).is_multiple_of(3) {
            o.push(',');
        }
        o.push(c);
    }
    o
}

fn is_mito(name: &str) -> bool {
    matches!(name, "chrM" | "MT" | "chrMT" | "M")
}

/// JSON safe inside a `<script>` element: `<` becomes `<`, so no
/// `</script>` or `<!--` can appear.
pub fn script_json(r: &Report) -> String {
    serde_json::to_string(r)
        .expect("report serialises")
        .replace('<', "\\u003c")
}

/// "warn_above 0.08" shown in the unit of the value it sits next to:
/// "warn above 8.00 %" beside a percentage, "fail below 25X" beside a depth.
fn fmt_rule(rule: &str, value: &str) -> String {
    let Some((kind, t)) = rule.split_once(' ') else {
        return rule.to_string();
    };
    let Ok(t) = t.parse::<f64>() else {
        return rule.to_string();
    };
    let shown = if value.ends_with(" %") {
        pct(t)
    } else if value.ends_with('X') {
        format!("{t}X")
    } else {
        format!("{t}")
    };
    format!("{} {shown}", kind.replace('_', " "))
}

/// Summary rows for the `long_reads` section.
fn long_rows(l: &LongReadsReport) -> Vec<(String, &'static str, String)> {
    let mut rows = vec![
        ("long_reads.reads".into(), "Reads", thousands(l.reads)),
        (
            "long_reads.bases".into(),
            "Yield",
            format!("{} Gb", num(l.bases as f64 / 1e9, 2)),
        ),
        (
            "long_reads.length.n50".into(),
            "Read length N50",
            format!("{} bp", thousands(l.length.n50)),
        ),
        (
            "long_reads.length.mean".into(),
            "Read length mean, median",
            format!(
                "{} bp, {} bp",
                thousands(l.length.mean.round() as u64),
                thousands(l.length.median.round() as u64)
            ),
        ),
        (
            "long_reads.length.max".into(),
            "Longest read",
            format!("{} bp", thousands(l.length.max)),
        ),
    ];
    if let Some(q) = &l.quality {
        rows.push((
            "long_reads.quality.median_read_q".into(),
            "Median read quality",
            format!("Q{}", num(q.median_read_q, 1)),
        ));
        if let Some(v) = q.reads_ge_q.get("20") {
            rows.push((
                "long_reads.quality.reads_ge_q.20".into(),
                "Reads with mean quality ≥ Q20",
                pct(*v),
            ));
        }
    }
    if let Some(id) = &l.identity {
        rows.push((
            "long_reads.identity.median".into(),
            "Median read identity",
            pct(id.median),
        ));
    }
    if let Some(gc) = l.gc_fraction {
        rows.push(("long_reads.gc_fraction".into(), "GC content", pct(gc)));
    }
    if l.duplicate_flagged_reads > 0 {
        rows.push((
            "long_reads.duplicate_flagged_reads".into(),
            "Reads flagged duplicate",
            thousands(l.duplicate_flagged_reads),
        ));
    }
    rows
}

fn summary(r: &Report) -> Vec<Row> {
    // Rows are built from every section (defaults where one is null) and
    // the rows of null sections are dropped below.
    let (cov0, al0, dup0, ins0) = Default::default();
    let cov: &CoverageSection = r.coverage.as_ref().unwrap_or(&cov0);
    let f = &cov.filtered;
    let a = &r.alignment.as_ref().unwrap_or(&al0).stats;
    let d: &Duplicates = r.duplicates.as_ref().unwrap_or(&dup0);
    let i = &r.insert_size.as_ref().unwrap_or(&ins0).fr;
    let u = &r.uniformity;
    let mito = f
        .per_contig
        .iter()
        .find(|(k, _)| is_mito(k))
        .map(|(_, v)| *v);
    let mut rows: Vec<(String, &str, String)> = vec![
        (
            "coverage.filtered.mean".into(),
            "Mean depth, filtered",
            format!("{}X", num(f.mean, 2)),
        ),
        (
            "coverage.raw.mean".into(),
            "Mean depth, raw",
            opt(cov.raw.as_ref().map(|x| x.mean), |v| {
                format!("{}X", num(v, 2))
            }),
        ),
        (
            "coverage.filtered.median".into(),
            "Median depth, filtered",
            format!("{}X", num(f.median, 1)),
        ),
        (
            "coverage.filtered.autosomal_mean".into(),
            "Autosomal mean depth",
            opt(f.autosomal_mean, |v| format!("{}X", num(v, 2))),
        ),
        (
            "coverage.filtered.fold80".into(),
            "Fold-80 penalty",
            opt(f.fold80, |v| num(v, 2)),
        ),
    ];
    for (t, v) in &f.pct_ge {
        rows.push((format!("coverage.filtered.pct_ge.{t}"), "", pct(*v)));
    }
    rows.sort_by_key(|(p, _, _)| {
        // Keep pct_ge rows in numeric order after the depth rows.
        p.strip_prefix("coverage.filtered.pct_ge.")
            .and_then(|t| t.parse::<u32>().ok())
            .map_or(0, |t| t + 1)
    });
    rows.extend([
        (
            "alignment.primary_mapped_fraction".into(),
            "Primary reads mapped",
            pct(a.primary_mapped_fraction),
        ),
        (
            "alignment.properly_paired_fraction".into(),
            "Properly paired",
            pct(a.properly_paired_fraction),
        ),
        (
            "alignment.mismatch_rate".into(),
            "Mismatch rate",
            opt(a.mismatch_rate, pct),
        ),
        (
            "alignment.chimeric_read_fraction".into(),
            "Mate on another contig (MAPQ ≥ 5)",
            pct(a.chimeric_read_fraction),
        ),
        (
            "alignment.off_target_fraction".into(),
            "Reads on non-analysis contigs",
            pct(a.off_target_fraction),
        ),
        ("duplicates.rate".into(), "Duplicate rate", pct(d.rate)),
        (
            "duplicates.optical_rate".into(),
            "Optical duplicate rate",
            opt(d.optical_rate, pct),
        ),
        (
            "duplicates.cross_lane_fraction".into(),
            "Duplicates spanning lanes",
            pct(d.cross_lane_fraction),
        ),
        (
            "duplicates.est_library_size".into(),
            "Estimated library size",
            d.est_library_size.map_or("n/a".into(), thousands),
        ),
        (
            "insert_size.median".into(),
            "Insert size median (FR)",
            format!("{} bp (MAD {})", num(i.median, 0), num(i.mad, 0)),
        ),
        (
            "insert_size.mean".into(),
            "Insert size mean ± SD (FR)",
            format!("{} ± {} bp", num(i.mean, 1), num(i.sd, 1)),
        ),
    ]);
    match &r.targets {
        Some(t) => rows.extend([
            (
                "targets.on_target_read_fraction".into(),
                "Reads on target",
                pct(t.on_target_read_fraction),
            ),
            (
                "targets.unique_on_target_read_fraction".into(),
                "Reads on target, duplicates excluded",
                pct(t.unique_on_target_read_fraction),
            ),
            (
                "targets.selected_bases_fraction".into(),
                "Selected bases, on + near target (Picard)",
                pct(t.selected_bases_fraction),
            ),
            (
                "targets.off_target_bases_fraction".into(),
                "Off-target bases",
                pct(t.off_target_bases_fraction),
            ),
            (
                "targets.fold_enrichment".into(),
                "Fold enrichment",
                num(t.fold_enrichment, 1),
            ),
            (
                "targets.zero_coverage_target_fraction".into(),
                "Targets with zero coverage",
                pct(t.coverage.zero_coverage_target_fraction),
            ),
            (
                "targets.uniformity_gt_0_2_mean".into(),
                "Target bases > 0.2 × mean depth",
                pct(t.coverage.uniformity_gt_0_2_mean),
            ),
            (
                "targets.at_dropout".into(),
                "AT dropout",
                pct(t.coverage.at_dropout),
            ),
            (
                "targets.gc_dropout".into(),
                "GC dropout",
                pct(t.coverage.gc_dropout),
            ),
            (
                "uniformity.evenness".into(),
                "Evenness score",
                opt(u.evenness, |v| num(v, 3)),
            ),
        ]),
        None => rows.extend([
            ("uniformity.pmad".into(), "PMAD", opt(u.pmad, |v| num(v, 3))),
            (
                "uniformity.pmad_gc".into(),
                "PMAD, GC-corrected",
                opt(u.pmad_gc, |v| num(v, 3)),
            ),
            (
                "uniformity.evenness".into(),
                "Evenness score",
                opt(u.evenness, |v| num(v, 3)),
            ),
            (
                "uniformity.cv".into(),
                if r.long_reads.is_some() {
                    "CV of bin depth"
                } else {
                    "CV of bin counts"
                },
                opt(u.cv, |v| num(v, 3)),
            ),
        ]),
    }
    let id = &r.identity;
    if let Some(sx) = &id.sex {
        rows.push((
            "identity.sex.call".into(),
            "Sex (chrX / autosomes, chrY / autosomes)",
            format!(
                "{} ({}, {})",
                sx.call,
                num(sx.x_ratio, 2),
                num(sx.y_ratio, 3)
            ),
        ));
    }
    if let Some(cn) = id.mtdna_copy_number {
        rows.push((
            "identity.mtdna_copy_number".into(),
            "mtDNA copy number",
            num(cn, 0),
        ));
    }
    if let Some(ct) = &id.contamination {
        rows.push((
            "identity.contamination.contamination".into(),
            "Contamination (GATK method)",
            match (ct.contamination, ct.error) {
                (Some(c), Some(e)) => format!(
                    "{} ± {} ({} hom-alt sites)",
                    pct(c),
                    pct(e),
                    ct.hom_alt_sites
                ),
                _ => format!("n/a ({} hom-alt sites)", ct.hom_alt_sites),
            },
        ));
    }
    if let Some(fp) = &id.fingerprint {
        rows.push((
            "identity.fingerprint.called".into(),
            "Fingerprint sites called",
            format!(
                "{} of {} ({} heterozygous)",
                fp.called, fp.sites, fp.heterozygous
            ),
        ));
    }
    if let Some(m) = mito.filter(|_| r.targets.is_none()) {
        rows.push((
            "coverage.filtered.per_contig.chrM".into(),
            "chrM mean depth",
            format!("{}X", num(m, 1)),
        ));
    }
    let long = r.long_reads.is_some();
    rows.retain(|(p, _, _)| {
        let absent = |section: &str, null: bool| null && p.starts_with(section);
        !(absent("coverage.", r.coverage.is_none())
            || absent("uniformity.", r.coverage.is_none())
            || absent("alignment.", r.alignment.is_none())
            || absent("duplicates.", r.duplicates.is_none())
            || absent("insert_size.", r.insert_size.is_none())
            // Long reads have no mates.
            || (long
                && matches!(
                    p.as_str(),
                    "alignment.properly_paired_fraction" | "alignment.chimeric_read_fraction"
                )))
    });
    if let Some(l) = &r.long_reads {
        rows.splice(0..0, long_rows(l));
    }
    // Checks on metrics not in the list above get their own rows.
    for c in &r.qc_status.checks {
        if !rows.iter().any(|(p, _, _)| *p == c.metric) {
            rows.push((c.metric.clone(), "", opt(c.value, |v| format!("{v}"))));
        }
    }
    rows.into_iter()
        .map(|(path, label, value)| {
            let check = r.qc_status.checks.iter().find(|c| c.metric == path);
            let targeted = r.targets.is_some();
            let label = if label.is_empty() {
                match path.strip_prefix("coverage.filtered.pct_ge.") {
                    Some(t) if targeted => format!("Target bases at filtered depth ≥ {t}X"),
                    Some(t) => format!("Bases at filtered depth ≥ {t}X"),
                    None => path.clone(),
                }
            } else if targeted && path.starts_with("coverage.") {
                // Coverage is over the targets in targeted runs.
                label
                    .replace("Mean depth", "Mean target depth")
                    .replace("Median depth", "Median target depth")
                    .replace("Autosomal mean depth", "Autosomal mean target depth")
            } else {
                label.to_string()
            };
            let rule = check
                .and_then(|c| c.rule.as_deref())
                .map_or(String::new(), |rule| fmt_rule(rule, &value));
            Row {
                label,
                value,
                status: check.map_or(String::new(), |c| c.status.clone()),
                rule,
            }
        })
        .collect()
}

/// Read length (share of bases per bin) and read quality, for long reads.
fn long_plots(l: &LongReadsReport, out: &mut Vec<PlotHtml>) {
    // Up to the length below which 99.5 % of the bases lie.
    let w = l.length.bin_width.max(1);
    let mut acc = 0u64;
    let mut last = 0u64;
    for b in &l.length.histogram {
        acc += b.bases;
        last = b.start / w;
        if acc as f64 >= 0.995 * l.bases as f64 {
            break;
        }
    }
    let mut share = vec![0f64; last as usize + 1];
    for b in &l.length.histogram {
        if let Some(v) = share.get_mut((b.start / w) as usize) {
            *v = 100.0 * b.bases as f64 / l.bases.max(1) as f64;
        }
    }
    let pts = share
        .iter()
        .enumerate()
        .map(|(i, &v)| ((i as f64 + 0.5) * w as f64 / 1000.0, Some(v)))
        .collect();
    out.push(PlotHtml {
        heading: "Read length".into(),
        svg: render(&Plot {
            id: "plot-length".into(),
            x_label: "Read length (kb)".into(),
            y_label: format!("% of bases per {w} bp"),
            series: vec![Series::new("Bases", 1, Mark::Line, pts)],
            x_range: Some((0.0, (last + 1) as f64 * w as f64 / 1000.0)),
            ..Default::default()
        }),
    });
    if let Some(q) = &l.quality {
        let hi = q
            .histogram
            .iter()
            .rposition(|&c| c > 0)
            .unwrap_or(0)
            .max(10);
        let mut bars = Series::new(
            "Reads",
            1,
            Mark::Bars,
            (0..=hi)
                .map(|i| (i as f64 + 0.5, Some(q.histogram[i] as f64)))
                .collect(),
        );
        bars.tips = (0..=hi)
            .map(|i| format!("Q{i}–{}: {} reads", i + 1, thousands(q.histogram[i])))
            .collect();
        out.push(PlotHtml {
            heading: "Read quality".into(),
            svg: render(&Plot {
                id: "plot-quality".into(),
                x_label: "Mean read quality (Phred)".into(),
                y_label: "Reads".into(),
                series: vec![bars],
                x_range: Some((0.0, (hi + 1) as f64)),
                ..Default::default()
            }),
        });
    }
}

/// The numbers to read first: up to six, by run type.
fn tiles(r: &Report) -> Vec<Tile> {
    let mut out = Vec::new();
    let mut add = |path: &str, label: &'static str, value: String, unit: &'static str| {
        let status = r
            .qc_status
            .checks
            .iter()
            .find(|c| c.metric == path)
            .map_or(String::new(), |c| c.status.clone());
        out.push(Tile {
            label,
            value,
            unit,
            status,
        });
    };
    if let Some(l) = &r.long_reads {
        let gb = l.bases as f64 / 1e9;
        if gb >= 0.1 {
            add("long_reads.bases", "Yield", num(gb, 2), "Gb");
        } else {
            add(
                "long_reads.bases",
                "Yield",
                num(l.bases as f64 / 1e6, 2),
                "Mb",
            );
        }
        add(
            "long_reads.length.n50",
            "Read N50",
            thousands(l.length.n50),
            "bp",
        );
        if let Some(q) = &l.quality {
            add(
                "long_reads.quality.median_read_q",
                "Median read quality",
                format!("Q{}", num(q.median_read_q, 1)),
                "",
            );
        }
        if let Some(id) = &l.identity {
            add(
                "long_reads.identity.median",
                "Median identity",
                num(100.0 * id.median, 2),
                "%",
            );
        }
    }
    if let Some(c) = &r.coverage {
        let f = &c.filtered;
        add(
            "coverage.filtered.mean",
            if r.targets.is_some() {
                "Mean target depth"
            } else {
                "Mean depth"
            },
            num(f.mean, 1),
            "X",
        );
        // The highest threshold up to 30X that the run reports.
        if let Some((t, v)) = f
            .pct_ge
            .iter()
            .filter_map(|(t, v)| Some((t.parse::<u32>().ok()?, *v)))
            .filter(|(t, _)| *t <= 30)
            .max_by_key(|(t, _)| *t)
        {
            let label: &'static str = match t {
                30 => "Bases at ≥ 30X",
                20 => "Bases at ≥ 20X",
                10 => "Bases at ≥ 10X",
                _ => "Bases covered",
            };
            add(
                &format!("coverage.filtered.pct_ge.{t}"),
                label,
                num(100.0 * v, 1),
                "%",
            );
        }
    }
    if let Some(t) = &r.targets {
        add(
            "targets.on_target_read_fraction",
            "Reads on target",
            num(100.0 * t.on_target_read_fraction, 1),
            "%",
        );
    }
    if let Some(d) = &r.duplicates {
        add("duplicates.rate", "Duplicates", num(100.0 * d.rate, 2), "%");
    }
    if let Some(i) = &r.insert_size {
        add(
            "insert_size.median",
            "Insert median",
            num(i.fr.median, 0),
            "bp",
        );
    }
    if let (Some(a), None) = (&r.alignment, &r.long_reads) {
        add(
            "alignment.primary_mapped_fraction",
            "Reads mapped",
            num(100.0 * a.stats.primary_mapped_fraction, 1),
            "%",
        );
    }
    out.truncate(6);
    out
}

fn plots(r: &Report) -> Vec<PlotHtml> {
    let mut out = Vec::new();
    if let Some(l) = &r.long_reads {
        long_plots(l, &mut out);
    }
    let Some(cov) = &r.coverage else {
        return out;
    };
    let f = &cov.filtered;
    let raw = cov.raw.as_ref();

    if let Some(ins) = &r.insert_size {
        let ins: Vec<(f64, Option<f64>)> = ins
            .fr
            .histogram
            .iter()
            .enumerate()
            .map(|(x, &c)| (x as f64, Some(c as f64)))
            .collect();
        out.push(PlotHtml {
            heading: "Insert size".into(),
            svg: render(&Plot {
                id: "plot-insert".into(),
                x_label: "Insert size (bp)".into(),
                y_label: "Pairs".into(),
                series: vec![Series::new("FR pairs", 1, Mark::Line, ins)],
                ..Default::default()
            }),
        });
    }

    let cum = |h: &[u64]| -> Vec<(f64, Option<f64>)> {
        cumulative(h)
            .into_iter()
            .map(|(d, p)| (d as f64, Some(p)))
            .collect()
    };
    let mut series = vec![Series::new("Filtered", 1, Mark::Line, cum(&f.histogram))];
    if let Some(rw) = raw {
        series.push(Series::new("Raw", 2, Mark::Line, cum(&rw.histogram)));
    }
    out.push(PlotHtml {
        heading: "Cumulative coverage".into(),
        svg: render(&Plot {
            id: "plot-cumulative".into(),
            x_label: "Depth (X)".into(),
            y_label: "% bases ≥ depth".into(),
            series,
            y_range: Some((0.0, 100.0)),
            ..Default::default()
        }),
    });

    // Depth histogram up to the depth that covers 99.5 % of the territory.
    let total: u64 = f.histogram.iter().sum();
    let mut acc = 0u64;
    let mut xmax = f.histogram.len().saturating_sub(1);
    for (d, &c) in f.histogram.iter().enumerate() {
        acc += c;
        if total > 0 && acc as f64 >= 0.995 * total as f64 {
            xmax = d;
            break;
        }
    }
    let xmax = xmax.max(10);
    let hist = |h: &[u64]| -> Vec<(f64, Option<f64>)> {
        let t: u64 = h.iter().sum::<u64>().max(1);
        (0..=xmax)
            .map(|d| {
                (
                    d as f64,
                    Some(100.0 * *h.get(d).unwrap_or(&0) as f64 / t as f64),
                )
            })
            .collect()
    };
    let mut series = vec![Series::new("Filtered", 1, Mark::Line, hist(&f.histogram))];
    if let Some(rw) = raw {
        series.push(Series::new("Raw", 2, Mark::Line, hist(&rw.histogram)));
    }
    out.push(PlotHtml {
        heading: "Depth distribution".into(),
        svg: render(&Plot {
            id: "plot-depth".into(),
            x_label: "Depth (X)".into(),
            y_label: "% of bases".into(),
            series,
            x_range: Some((0.0, xmax as f64)),
            ..Default::default()
        }),
    });

    // Per-contig mean depth; chrM is in the summary table (its depth would
    // flatten every other bar).
    let contigs: Vec<&String> = f.per_contig.keys().filter(|k| !is_mito(k)).collect();
    let mut ordered = contigs.clone();
    ordered.sort_by_key(|k| {
        let s = k.strip_prefix("chr").unwrap_or(k);
        match s.parse::<u32>() {
            Ok(n) => (0, n, String::new()),
            Err(_) => (1, 0, s.to_string()),
        }
    });
    let bars = |name: &str, slot: usize, m: &std::collections::BTreeMap<String, f64>| {
        let mut s = Series::new(
            name,
            slot,
            Mark::Bars,
            ordered
                .iter()
                .enumerate()
                .map(|(i, k)| (i as f64, m.get(*k).copied()))
                .collect(),
        );
        s.tips = ordered
            .iter()
            .map(|k| format!("{k} {name}: {:.2}X", m.get(*k).copied().unwrap_or(0.0)))
            .collect();
        s
    };
    let mut series = vec![bars("Filtered", 1, &f.per_contig)];
    if let Some(rw) = raw {
        series.push(bars("Raw", 2, &rw.per_contig));
    }
    out.push(PlotHtml {
        heading: if r.targets.is_some() {
            "Mean target depth per contig"
        } else {
            "Mean depth per contig"
        }
        .into(),
        svg: render(&Plot {
            id: "plot-contigs".into(),
            x_label: "Contig".into(),
            y_label: "Mean depth (X)".into(),
            series,
            x_categories: ordered
                .iter()
                .map(|k| k.strip_prefix("chr").unwrap_or(k).to_string())
                .collect(),
            ..Default::default()
        }),
    });

    let u = &r.uniformity;
    // Targeted runs: GC per target; whole genome: GC per bin.
    let (pts, tips): (Vec<(f64, Option<f64>)>, Vec<String>) = match &r.targets {
        Some(t) => t
            .coverage
            .gc_curve
            .iter()
            .map(|g| {
                (
                    (g.gc as f64, Some(g.normalized_coverage)),
                    format!(
                        "GC {} %: {:.3} ({} targets)",
                        g.gc,
                        g.normalized_coverage,
                        thousands(g.targets)
                    ),
                )
            })
            .unzip(),
        None => u
            .gc_curve
            .iter()
            .map(|g| {
                (
                    (g.gc as f64, Some(g.normalized_coverage)),
                    format!(
                        "GC {} %: {:.3} ({} bins)",
                        g.gc,
                        g.normalized_coverage,
                        thousands(g.bins)
                    ),
                )
            })
            .unzip(),
    };
    let mut line = Series::new("Normalised coverage", 1, Mark::Line, pts.clone());
    line.legend = false;
    let mut dots = Series::new("Normalised coverage", 1, Mark::Dots, pts);
    dots.tips = tips;
    out.push(PlotHtml {
        heading: "GC bias".into(),
        svg: render(&Plot {
            id: "plot-gc".into(),
            x_label: "GC (%)".into(),
            y_label: "Normalised coverage".into(),
            series: vec![line, dots],
            x_range: Some((0.0, 100.0)),
            y_ref: Some(1.0),
            ..Default::default()
        }),
    });

    if let Some(t) = &r.targets {
        // Targeted runs: how target mean depths spread around the overall mean.
        let w = crate::summary::targets::NORM_WIDTH;
        let n = t.coverage.normalized_coverage_histogram.len();
        let mut bars = Series::new(
            "Targets",
            1,
            Mark::Bars,
            t.coverage
                .normalized_coverage_histogram
                .iter()
                .enumerate()
                .map(|(i, &c)| ((i as f64 + 0.5) * w, Some(c as f64)))
                .collect(),
        );
        bars.tips = t
            .coverage
            .normalized_coverage_histogram
            .iter()
            .enumerate()
            .map(|(i, &c)| {
                if i + 1 == n {
                    format!("≥ {:.2}: {} targets", i as f64 * w, thousands(c))
                } else {
                    format!(
                        "{:.2}–{:.2}: {} targets",
                        i as f64 * w,
                        (i + 1) as f64 * w,
                        thousands(c)
                    )
                }
            })
            .collect();
        out.push(PlotHtml {
            heading: "Target coverage distribution".into(),
            svg: render(&Plot {
                id: "plot-targets".into(),
                x_label: "Target mean depth / overall mean".into(),
                y_label: "Targets".into(),
                series: vec![bars],
                x_range: Some((0.0, n as f64 * w)),
                ..Default::default()
            }),
        });
        return out;
    }

    // Genome profile: contigs laid end to end, one line per contig.
    let mut series = Vec::new();
    let mut segments = Vec::new();
    let mut x = 0f64;
    for c in &u.profile.contigs {
        segments.push((x, c.name.strip_prefix("chr").unwrap_or(&c.name).to_string()));
        let pts: Vec<(f64, Option<f64>)> = c
            .values
            .iter()
            .enumerate()
            .map(|(i, v)| (x + i as f64, *v))
            .collect();
        let mut s = Series::new("Coverage", 1, Mark::Line, pts);
        s.legend = false;
        series.push(s);
        x += c.values.len() as f64;
    }
    out.push(PlotHtml {
        heading: format!(
            "Coverage along the genome ({} Mb windows)",
            u.profile.window_bp / 1_000_000
        ),
        svg: render(&Plot {
            id: "plot-profile".into(),
            x_label: "Autosome".into(),
            y_label: if r.long_reads.is_some() {
                "Normalised depth"
            } else {
                "Normalised read starts"
            }
            .into(),
            series,
            x_range: Some((0.0, x.max(1.0))),
            y_range: Some((0.0, 2.0)),
            x_segments: segments,
            y_ref: Some(1.0),
            ..Default::default()
        }),
    });
    out
}

pub fn render_html(r: &Report) -> String {
    let overall = r.qc_status.overall.clone();
    let lane_header = vec![
        "Lane",
        "Templates",
        "Reads",
        "Mapped",
        "Pairs",
        "Duplicates",
        "Optical",
        "Insert median",
        "Mismatch rate",
    ];
    let lane_rows = r
        .per_lane
        .iter()
        .map(|(name, l)| {
            vec![
                name.clone(),
                thousands(l.templates),
                thousands(l.reads),
                pct(l.mapped_fraction),
                thousands(l.pairs_examined),
                pct(l.duplicate_rate),
                opt(l.optical_rate, pct),
                opt(l.insert_median, |v| format!("{} bp", num(v, 0))),
                opt(l.mismatch_rate, pct),
            ]
        })
        .collect();
    let page = Page {
        sample: r.sample.clone(),
        version: r.tool.version.clone(),
        input: r.inputs.input.clone(),
        reference: r.inputs.reference.clone(),
        reference_md5: r.inputs.reference_md5.clone(),
        lanes: r.inputs.lanes.join(", "),
        mode: match &r.long_reads {
            Some(l) if l.aligned => "long reads",
            Some(_) => "long reads, unaligned",
            None => "",
        }
        .into(),
        overall_class: overall.clone(),
        overall_label: overall.replace('_', " "),
        quip: match overall.as_str() {
            "pass" => "Make it so.",
            "warn" => "Shields up.",
            "fail" => "Red alert.",
            _ => "",
        },
        tiles: tiles(r),
        summary: summary(r),
        warnings: r.warnings.clone(),
        plots: plots(r),
        lane_header,
        lane_rows,
        fp_rows: r.identity.fingerprint.as_ref().map_or(Vec::new(), |fp| {
            fp.genotypes
                .iter()
                .map(|g| {
                    vec![
                        g.id.clone(),
                        format!("{}:{}", g.contig, thousands(g.pos)),
                        g.ref_base.clone(),
                        g.depth.to_string(),
                        g.a.to_string(),
                        g.c.to_string(),
                        g.g.to_string(),
                        g.t.to_string(),
                        g.genotype.replace('_', " "),
                    ]
                })
                .collect()
        }),
        definitions: r
            .definitions
            .iter()
            .map(|(k, v)| (k.clone(), v.clone()))
            .collect(),
        json: script_json(r),
    };
    page.render().expect("template renders")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn script_json_cannot_close_the_script_element() {
        let r = Report {
            sample: "</script><script>alert(1)</script>".into(),
            ..Default::default()
        };
        let j = script_json(&r);
        assert!(!j.contains("</"));
        let back: Report = serde_json::from_str(&j).unwrap();
        assert_eq!(back.sample, r.sample);
    }

    #[test]
    fn rules_use_the_value_unit() {
        assert_eq!(fmt_rule("warn_above 0.08", "10.02 %"), "warn above 8.00 %");
        assert_eq!(fmt_rule("fail_below 25", "6.57X"), "fail below 25X");
        assert_eq!(fmt_rule("warn_above 0.25", "0.234"), "warn above 0.25");
    }

    #[test]
    fn thousands_separators() {
        assert_eq!(thousands(0), "0");
        assert_eq!(thousands(1234567), "1,234,567");
        assert_eq!(thousands(999), "999");
    }
}
