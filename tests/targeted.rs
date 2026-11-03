mod common;
use common::*;
use warpqc::pipeline::RunConfig;

fn targeted(name: &str) -> RunConfig {
    let mut c = config(name);
    c.targets = Some(root().join("tests/fixtures/targets/mini.bed"));
    c
}

/// Runs at 1 thread and at 4 threads with tiny blocks; the reports must match.
fn run_both(c: &RunConfig) -> (serde_json::Value, Depth) {
    let mut one = c.clone();
    one.threads = 1;
    one.block_size = 1 << 20;
    let mut many = c.clone();
    many.threads = 4;
    many.block_size = 64;
    let (a, da) = run_cfg(&one);
    let (b, db) = run_cfg(&many);
    assert_eq!(a, b, "1 and 4 threads disagree");
    assert_eq!(da, db);
    (a, da)
}

#[test]
fn on_target_reads() {
    let (r, _) = run_both(&targeted("targeted.sam"));
    let t = |p: &str| format!("/targets/{p}");
    assert_eq!(u(&r, &t("intervals")), 3);
    assert_eq!(u(&r, &t("merged_intervals")), 3);
    assert_eq!(u(&r, &t("span")), 130);
    assert_eq!(u(&r, &t("territory")), 110);
    assert_eq!(u(&r, &t("reads")), 13);
    assert_eq!(u(&r, &t("on_target_reads")), 6);
    close(&r, &t("on_target_read_fraction"), 6.0 / 13.0);
    assert_eq!(u(&r, &t("unique_reads")), 11);
    assert_eq!(u(&r, &t("unique_on_target_reads")), 4);
    close(&r, &t("unique_on_target_read_fraction"), 4.0 / 11.0);
    let w = get(&r, "/warnings").as_array().unwrap();
    assert!(
        w.iter()
            .any(|w| w.as_str().unwrap().contains("chrUn_decoy")),
        "{w:?}"
    );
}

#[test]
fn picard_style_on_near_off_bases() {
    let (r, _) = run_both(&targeted("targeted.sam"));
    let t = |p: &str| format!("/targets/{p}");
    assert_eq!(u(&r, &t("aligned_bases")), 130);
    assert_eq!(u(&r, &t("on_target_bases")), 54);
    assert_eq!(u(&r, &t("near_target_bases")), 46);
    assert_eq!(u(&r, &t("off_target_bases")), 30);
    close(&r, &t("selected_bases_fraction"), 100.0 / 130.0);
    close(&r, &t("off_target_bases_fraction"), 30.0 / 130.0);
    close(&r, &t("on_vs_selected"), 54.0 / 100.0);
    assert_eq!(u(&r, &t("genome_size")), 900);
    close(&r, &t("fold_enrichment"), (54.0 / 130.0) / (130.0 / 900.0));
    // A 20 bp near distance: b R1 (80-89) and c R2 (250-259) are now off.
    let mut c = targeted("targeted.sam");
    c.params.near_distance = 20;
    let (r, _) = run_both(&c);
    // c's R2 at 250 is 25 bases past T2's end (225): off. b R1 ends 10
    // bases before T1: still near. e R2 (chr2 120-129) is 20 bases past
    // T3's end (100): off at exactly the distance (Picard's padded interval
    // [30, 120) does not reach 120).
    assert_eq!(u(&r, &t("off_target_bases")), 30 + 10 + 10);
}

#[test]
fn coverage_is_over_targets_only() {
    let (r, d) = run_both(&targeted("targeted.sam"));
    assert_eq!(u(&r, "/coverage/filtered/territory"), 110);
    close(&r, "/coverage/filtered/mean", 34.0 / 110.0);
    close(&r, "/coverage/raw/mean", 54.0 / 110.0);
    // chr1 100-103 (1-based 101-104): a and c overlap there.
    assert_eq!(depth_at(&d, "chr1", 101), (2, Some(3)));
    assert_eq!(depth_at(&d, "chr1", 105), (1, Some(2)));
    // Off-target bases are not held at all.
    assert_eq!(depth_at(&d, "chr1", 85), (0, Some(0)));
    assert_eq!(depth_at(&d, "chr1", 155), (0, Some(0)));
    let pc = get(&r, "/coverage/filtered/per_contig")
        .as_object()
        .unwrap();
    assert_eq!(pc.keys().cloned().collect::<Vec<_>>(), ["chr1", "chr2"]);
    close(&r, "/coverage/filtered/per_contig/chr1", 24.0 / 60.0);
    assert_eq!(u(&r, "/coverage/exclusions/bases/dupe"), 20);
    // No PMAD in targeted mode.
    assert_eq!(u(&r, "/uniformity/bins_total"), 0);
    assert!(get(&r, "/uniformity/pmad").is_null());
}

#[test]
fn whole_genome_runs_have_no_targets_section() {
    let (r, _) = run_cfg(&config("coverage.sam"));
    assert!(get(&r, "/targets").is_null());
}

#[test]
fn padding_widens_targets() {
    let mut c = targeted("targeted.sam");
    c.target_padding = 10;
    let (r, _) = run_both(&c);
    // T1 padded is 0-based [90, 160): b's R2 (1-based 151-160) is now on;
    // b's R1 (1-based 81-90 = 0-based 80-89) stops one base short.
    assert_eq!(u(&r, "/targets/on_target_reads"), 7);
}

#[test]
fn per_target_summary() {
    let (r, _) = run_both(&targeted("targeted.sam"));
    let t = |p: &str| format!("/targets/{p}");
    assert_eq!(u(&r, &t("zero_coverage_targets")), 1);
    close(&r, &t("zero_coverage_target_fraction"), 1.0 / 3.0);
    // 0.2 x mean (34/110) = 0.06: every covered position counts.
    close(&r, &t("uniformity_gt_0_2_mean"), 30.0 / 110.0);
    // From an independent Python computation with Picard's formula (see the
    // fixture); Picard prints these x 100.
    close(&r, &t("at_dropout"), 0.3212669683257919);
    close(&r, &t("gc_dropout"), 0.0904977375565611);
    let gc: Vec<u64> = get(&r, &t("gc_curve"))
        .as_array()
        .unwrap()
        .iter()
        .map(|p| p["gc"].as_u64().unwrap())
        .collect();
    assert_eq!(gc, [13, 50, 52]);
    let h = get(&r, &t("normalized_coverage_histogram"))
        .as_array()
        .unwrap();
    assert_eq!(h.len(), 41);
    assert_eq!(
        (h[0].as_u64(), h[12].as_u64(), h[31].as_u64()),
        (Some(1), Some(1), Some(1))
    );
}

#[test]
fn per_target_tsv_through_the_binary() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("S");
    let o = std::process::Command::new(env!("CARGO_BIN_EXE_warpqc"))
        .args([
            "run",
            "--sample",
            "S",
            "--contigs",
            "chr1,chr2,chrM",
            "--per-target",
            "--reference",
        ])
        .arg(reference())
        .arg("--targets")
        .arg(root().join("tests/fixtures/targets/mini.bed"))
        .arg("--out")
        .arg(&out)
        .arg(fixture("targeted.sam"))
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let tsv = std::fs::read_to_string(dir.path().join("S.targets.tsv")).unwrap();
    let rows: Vec<&str> = tsv.lines().collect();
    assert_eq!(
        rows,
        [
            "chrom\tstart\tend\tname\tlength\tnon_n_bases\tgc\tmean_coverage\tnormalized_coverage\tmin_coverage\tmax_coverage\tzero_fraction\treads",
            "chr1\t100\t150\tT1\t50\t50\t0.5200\t0.4800\t1.5529\t0\t2\t0.6000\t3",
            "chr1\t195\t225\tT2_spans_N\t30\t10\t0.1333\t0.0000\t0.0000\t0\t0\t1.0000\t0",
            "chr2\t50\t100\tT3\t50\t50\t0.5000\t0.2000\t0.6471\t0\t1\t0.8000\t1",
        ]
    );
    // Targeted runs default to the WES depth thresholds.
    let r: serde_json::Value =
        serde_json::from_slice(&std::fs::read(dir.path().join("S.qc.json")).unwrap()).unwrap();
    assert_eq!(
        get(&r, "/parameters/depth_thresholds"),
        &serde_json::json!([1, 10, 20, 30, 50, 100, 250, 500])
    );
}

#[test]
fn per_target_needs_targets() {
    let dir = tempfile::tempdir().unwrap();
    let o = std::process::Command::new(env!("CARGO_BIN_EXE_warpqc"))
        .args(["run", "--sample", "S", "--per-target", "--reference"])
        .arg(reference())
        .arg("--out")
        .arg(dir.path().join("S"))
        .arg(fixture("targeted.sam"))
        .output()
        .unwrap();
    assert_eq!(o.status.code(), Some(2));
}

#[test]
fn html_and_multiqc_in_targeted_mode() {
    let out = warpqc::pipeline::run(&targeted("targeted.sam")).unwrap();
    let dir = tempfile::tempdir().unwrap();
    warpqc::report::write_all(
        &out.report,
        &dir.path().join("S"),
        warpqc::report::Outputs::ALL,
    )
    .unwrap();
    let html = std::fs::read_to_string(dir.path().join("S.qc.html")).unwrap();
    for needle in [
        "Reads on target",
        "Fold enrichment",
        "Mean target depth, filtered",
        "Autosomal mean target depth",
        "Mean target depth per contig",
        r#"id="plot-targets""#,
    ] {
        assert!(html.contains(needle), "{needle} missing");
    }
    assert!(
        !html.contains(r#"id="plot-profile""#),
        "no genome profile in targeted runs"
    );
    assert!(!html.contains(">PMAD<"));
    let g: serde_json::Value =
        serde_json::from_slice(&std::fs::read(dir.path().join("S.general_mqc.json")).unwrap())
            .unwrap();
    close(&g, "/data/T/on_target_reads", 100.0 * 6.0 / 13.0);
    assert!(
        g["pconfig"]
            .as_array()
            .unwrap()
            .iter()
            .any(|c| c.get("on_target_reads").is_some())
    );
}

#[test]
fn thresholds_can_use_target_metrics() {
    let dir = tempfile::tempdir().unwrap();
    let yaml = dir.path().join("t.yaml");
    std::fs::write(
        &yaml,
        "targets.on_target_read_fraction: {warn_below: 0.6, fail_below: 0.3}\n",
    )
    .unwrap();
    let mut c = targeted("targeted.sam");
    c.thresholds = Some(yaml.clone());
    let (r, _) = run_cfg(&c);
    assert_eq!(get(&r, "/qc_status/overall").as_str(), Some("warn"));
    // The same thresholds on a whole-genome run: rejected before streaming.
    let mut w = config("coverage.sam");
    w.thresholds = Some(yaml);
    let e = warpqc::pipeline::run(&w).err().unwrap();
    assert_eq!(e.exit_code(), 2);
}
