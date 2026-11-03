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
