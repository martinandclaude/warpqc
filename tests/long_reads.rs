//! Long-read mode: BAM input in any order, aligned or unaligned.

mod common;
use common::*;

use std::path::{Path, PathBuf};

use serde_json::Value;
use warpqc::pipeline::{RunConfig, run};

fn long_config(bam: PathBuf) -> RunConfig {
    let mut c = RunConfig::new("L", reference(), Some(bam));
    c.contigs = Some("chr1,chr2,chrM".into());
    c.keep_depth = true;
    c.long_reads = true;
    // The command-line default for long reads.
    c.params.min_bq = 0;
    c
}

/// One worker with everything in one block, then four workers with one
/// record per block: the reports and depth arrays must be identical.
fn run_long(c: &RunConfig) -> (Value, Depth) {
    let mut one = c.clone();
    one.threads = 1;
    one.block_size = 1 << 20;
    let mut many = c.clone();
    many.threads = 4;
    many.block_size = 1;
    let (a, da) = run_cfg(&one);
    let (b, db) = run_cfg(&many);
    assert_eq!(a, b, "1 thread and 4 threads disagree");
    assert_eq!(da, db, "depth arrays disagree");
    (a, da)
}

fn fixture_bam(dir: &Path, name: &str) -> PathBuf {
    let bam = dir.join(name.replace(".sam", ".bam"));
    sam_to_bam(&fixture(name), &bam);
    bam
}

#[test]
fn coordinate_sorted_bam() {
    let dir = tempfile::tempdir().unwrap();
    let (v, d) = run_long(&long_config(fixture_bam(dir.path(), "long.sam")));
    assert_eq!(get(&v, "/schema_version"), "1.4");

    // Read-level numbers come from the 7 primary records.
    let l = get(&v, "/long_reads");
    assert_eq!(l["aligned"], true);
    assert_eq!((u(l, "/reads"), u(l, "/bases")), (7, 600));
    // Lengths 50, 60, 90 and 4 x 100.
    assert_eq!((u(l, "/length/n50"), u(l, "/length/n90")), (100, 60));
    assert_eq!((u(l, "/length/min"), u(l, "/length/max")), (50, 100));
    close(l, "/length/median", 100.0);
    close(l, "/length/mean", 600.0 / 7.0);
    close(l, "/length/reads_ge/1000", 0.0);
    // Read qualities 10, 20, 30, 30, 40, 40, 40.
    close(l, "/quality/median_read_q", 30.0);
    close(l, "/quality/reads_ge_q/20", 6.0 / 7.0);
    close(l, "/quality/bases_ge_q/30", 440.0 / 600.0);
    close(l, "/gc_fraction", 0.5);
    // Identities 0.95, 88/91, 79/80, 1, 1, 1 (bins 950, 967, 987, 1000 x 3).
    assert_eq!(u(l, "/identity/reads"), 6);
    close(l, "/identity/median", 0.9935);
    close(
        l,
        "/identity/mean",
        (100.0 + 88.0 + 95.0 + 79.0 + 100.0 + 50.0) / (100.0 + 91.0 + 100.0 + 80.0 + 100.0 + 50.0),
    );
    assert_eq!(u(l, "/duplicate_flagged_reads"), 1);

    let a = get(&v, "/alignment");
    assert_eq!(u(a, "/total_records"), 9);
    assert_eq!((u(a, "/total_reads"), u(a, "/total_templates")), (7, 7));
    assert_eq!(u(a, "/primary_mapped"), 6);
    assert_eq!(
        (u(a, "/supplementary_records"), u(a, "/secondary_records")),
        (1, 1)
    );
    assert_eq!(u(a, "/qc_fail_reads"), 1);

    // Sections that do not apply are null, not zero.
    assert!(get(&v, "/duplicates").is_null());
    assert!(get(&v, "/insert_size").is_null());
    assert_eq!(get(&v, "/per_lane"), &serde_json::json!({}));

    // Filtered depth: r1, r2 (not its deletion) and both records of r4.
    assert_eq!(depth_at(&d, "chr1", 50), (1, Some(1)));
    assert_eq!(depth_at(&d, "chr1", 51), (2, Some(2)));
    assert_eq!(depth_at(&d, "chr1", 90), (2, Some(2)));
    assert_eq!(depth_at(&d, "chr1", 91), (1, Some(1)));
    assert_eq!(depth_at(&d, "chr1", 101), (1, Some(1)));
    assert_eq!(depth_at(&d, "chr1", 150), (1, Some(1)));
    // r3 has MAPQ 10: raw only.
    assert_eq!(depth_at(&d, "chr1", 151), (0, Some(1)));
    assert_eq!(depth_at(&d, "chr1", 250), (0, Some(1)));
    assert_eq!(depth_at(&d, "chr1", 251), (0, Some(0)));
    // The supplementary record of r4 counts.
    assert_eq!(depth_at(&d, "chr1", 300), (0, Some(0)));
    assert_eq!(depth_at(&d, "chr1", 301), (1, Some(1)));
    assert_eq!(depth_at(&d, "chr1", 320), (1, Some(1)));
    assert_eq!(depth_at(&d, "chr1", 321), (0, Some(0)));
    assert_eq!(depth_at(&d, "chr2", 80), (1, Some(1)));
    assert_eq!(depth_at(&d, "chr2", 81), (0, Some(0)));
    // r7 is flagged duplicate: raw only. r8 is QC-fail: nothing.
    assert_eq!(depth_at(&d, "chr2", 150), (0, Some(1)));
    assert_eq!(depth_at(&d, "chr2", 201), (0, Some(0)));

    // 100 + 90 + 20 + 80 filtered bases over 780 non-N positions.
    close(&v, "/coverage/filtered/mean", 290.0 / 780.0);
    // Raw adds r3 (80 non-N of its 100 bases) and r7.
    close(&v, "/coverage/raw/mean", 470.0 / 780.0);
    let b = get(&v, "/coverage/exclusions/bases");
    assert_eq!(
        (u(b, "/counted"), u(b, "/mapq"), u(b, "/dupe")),
        (290, 80, 100)
    );
    assert_eq!(
        (u(b, "/baseq"), u(b, "/overlap"), u(b, "/capped")),
        (0, 0, 0)
    );
}

#[test]
fn base_quality_filter_splits_runs() {
    // With --min-bq 35 the Q30 read r2 loses all its bases; r1 and r4 (Q40)
    // keep theirs.
    let dir = tempfile::tempdir().unwrap();
    let mut c = long_config(fixture_bam(dir.path(), "long.sam"));
    c.params.min_bq = 35;
    let (v, d) = run_long(&c);
    assert_eq!(depth_at(&d, "chr1", 51), (1, Some(2)));
    assert_eq!(depth_at(&d, "chr1", 101), (0, Some(1)));
    let b = get(&v, "/coverage/exclusions/bases");
    assert_eq!((u(b, "/counted"), u(b, "/baseq")), (200, 90));
}

#[test]
fn targets_and_fingerprint() {
    // Targets (0-based): chr1 100-150, chr1 195-225 (20 N), chr2 50-100.
    let dir = tempfile::tempdir().unwrap();
    let mut c = long_config(fixture_bam(dir.path(), "long.sam"));
    c.targets = Some(root().join("tests/fixtures/targets/mini.bed"));
    c.fingerprint_sites = Some(root().join("tests/fixtures/sites/fingerprint.bed"));
    c.fingerprint_min_depth = 1;
    let (v, d) = run_long(&c);
    let t = get(&v, "/targets");
    // Primary, mapped, not QC-fail: r1, r2, r3, r4, r7; r2, r3 and r4 touch
    // a target. r7 is flagged duplicate.
    assert_eq!((u(t, "/reads"), u(t, "/on_target_reads")), (5, 3));
    assert_eq!(
        (u(t, "/unique_reads"), u(t, "/unique_on_target_reads")),
        (4, 3)
    );
    assert_eq!(u(t, "/territory"), 110);
    // r2 covers the first target, r4 30 bases of the third; r3 (MAPQ 10)
    // is on the second target in raw depth only.
    close(&v, "/coverage/filtered/mean", 80.0 / 110.0);
    close(&v, "/coverage/raw/mean", 90.0 / 110.0);
    assert_eq!(depth_at(&d, "chr1", 101), (1, Some(1)));
    assert_eq!(depth_at(&d, "chr1", 100), (0, Some(0)));
    assert!(get(&v, "/uniformity/pmad").is_null());
    // Sites: chr1:105 and chr1:146 on r2, chr2:65 on r4, and chr1:301 on
    // the supplementary record of r4.
    let g = get(&v, "/identity/fingerprint/genotypes");
    let depth = |id: &str| {
        g.as_array()
            .unwrap()
            .iter()
            .find(|x| x["id"] == id)
            .unwrap()["depth"]
            .as_u64()
            .unwrap()
    };
    assert_eq!(
        [
            "S1_het",
            "S2_homalt",
            "S3_lowdepth",
            "S4_nocov",
            "S5_ambiguous"
        ]
        .map(depth),
        [1, 1, 1, 1, 0]
    );
}

#[test]
fn unaligned_bam_needs_no_reference() {
    let dir = tempfile::tempdir().unwrap();
    let mut c = long_config(fixture_bam(dir.path(), "long_unaligned.sam"));
    c.reference = PathBuf::new();
    let (v, d) = run_long(&c);
    assert!(d.is_empty());
    let l = get(&v, "/long_reads");
    assert_eq!(l["aligned"], false);
    assert_eq!((u(l, "/reads"), u(l, "/bases")), (4, 10_000));
    assert_eq!((u(l, "/length/n50"), u(l, "/length/n90")), (3000, 2000));
    close(l, "/quality/median_read_q", 20.0);
    close(l, "/quality/bases_ge_q/20", 0.9);
    assert!(l["identity"].is_null());
    for section in ["/alignment", "/coverage", "/duplicates", "/insert_size"] {
        assert!(get(&v, section).is_null(), "{section}");
    }
    assert_eq!(get(&v, "/warnings"), &serde_json::json!([]));

    // A reference given anyway is reported as unused.
    c.reference = reference();
    let (v, _) = run_long(&c);
    let w = get(&v, "/warnings")[0].as_str().unwrap();
    assert!(
        w.contains("unaligned BAM") && w.contains("--reference"),
        "{w}"
    );
}

#[test]
fn aligned_bam_needs_a_reference() {
    let dir = tempfile::tempdir().unwrap();
    let mut c = long_config(fixture_bam(dir.path(), "long.sam"));
    c.reference = PathBuf::new();
    let e = run(&c).err().unwrap();
    assert_eq!(e.exit_code(), 2);
    assert!(e.to_string().contains("--reference"), "{e}");
}

#[test]
fn expect_reads_counts_primary_records() {
    let dir = tempfile::tempdir().unwrap();
    let mut c = long_config(fixture_bam(dir.path(), "long.sam"));
    c.expect_reads = Some(7);
    assert!(run(&c).is_ok());
    c.expect_reads = Some(9);
    let e = run(&c).err().unwrap();
    assert_eq!(e.exit_code(), 2);
    assert!(e.to_string().contains("read 7 reads"), "{e}");
}

#[test]
fn truncated_and_non_bam_input() {
    let dir = tempfile::tempdir().unwrap();
    let bam = fixture_bam(dir.path(), "long.sam");
    let bytes = std::fs::read(&bam).unwrap();
    let check = |name: &str, data: &[u8], want: &str| {
        let p = dir.path().join(name);
        std::fs::write(&p, data).unwrap();
        let e = run(&long_config(p)).err().unwrap();
        assert_eq!(e.exit_code(), 2, "{name}: {e}");
        assert!(e.to_string().contains(want), "{name}: {e}");
    };
    // Without the 28-byte BGZF end-of-file block.
    check(
        "no_eof.bam",
        &bytes[..bytes.len() - 28],
        "end-of-file block",
    );
    // Cut inside the last data block.
    check("cut.bam", &bytes[..bytes.len() - 40], "truncated");
    // SAM text is refused with a pointer to samtools.
    check(
        "text.sam",
        &std::fs::read(fixture("long.sam")).unwrap(),
        "needs BAM input",
    );
}

/// A 300 kb contig as FASTA + .fai in `dir`.
fn big_reference(dir: &Path, len: usize) -> PathBuf {
    let fa = dir.join("big.fa");
    let seq: String = (0..len)
        .map(|i| ['A', 'C', 'G', 'T'][(i * 7 + i / 3) % 4])
        .collect();
    std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    std::fs::write(
        dir.join("big.fa.fai"),
        format!("chr1\t{len}\t6\t{len}\t{}\n", len + 1),
    )
    .unwrap();
    fa
}

#[test]
fn ultra_long_read_with_more_than_65535_cigar_operations() {
    // 200 kb read, 160,000 CIGAR operations: BAM stores such a CIGAR in the
    // CG tag, and the record spans several BGZF blocks.
    let dir = tempfile::tempdir().unwrap();
    let fa = big_reference(dir.path(), 300_000);
    let units = 40_000;
    let cigar = "2M1I2M1D".repeat(units);
    let seq = "ACGTA".repeat(units);
    let qual = "5".repeat(seq.len());
    let sam = dir.path().join("ul.sam");
    std::fs::write(
        &sam,
        format!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:300000\n\
             ul\t0\tchr1\t1001\t60\t{cigar}\t*\t0\t0\t{seq}\t{qual}\tNM:i:{}\n\
             short\t0\tchr1\t250001\t60\t100M\t*\t0\t0\t{}\t{}\tNM:i:0\n",
            2 * units,
            "A".repeat(100),
            "I".repeat(100),
        ),
    )
    .unwrap();
    let bam = dir.path().join("ul.bam");
    sam_to_bam(&sam, &bam);
    let mut c = RunConfig::new("UL", fa, Some(bam));
    c.contigs = Some("chr1".into());
    c.keep_depth = true;
    c.long_reads = true;
    c.params.min_bq = 0;
    let (v, d) = run_long(&c);
    let l = get(&v, "/long_reads");
    assert_eq!((u(l, "/reads"), u(l, "/length/max")), (2, 200_000));
    assert_eq!(u(l, "/length/n50"), 200_000);
    // Each unit covers reference bases 1-4 of 5; the fifth is deleted.
    assert_eq!(depth_at(&d, "chr1", 1000), (0, Some(0)));
    assert_eq!(depth_at(&d, "chr1", 1001), (1, Some(1)));
    assert_eq!(depth_at(&d, "chr1", 1004), (1, Some(1)));
    assert_eq!(depth_at(&d, "chr1", 1005), (0, Some(0)));
    assert_eq!(depth_at(&d, "chr1", 201_000), (0, Some(0)));
    assert_eq!(depth_at(&d, "chr1", 200_999), (1, Some(1)));
    close(
        &v,
        "/coverage/filtered/mean",
        (160_000.0 + 100.0) / 300_000.0,
    );
    // Identity: no mismatches (NM = inserted + deleted bases), two gap
    // events per unit: 4 matches of 6 columns.
    close(
        l,
        "/identity/mean",
        (160_000.0 + 100.0) / (240_000.0 + 100.0),
    );
}

#[test]
fn html_multiqc_and_thresholds() {
    let dir = tempfile::tempdir().unwrap();
    let bam = fixture_bam(dir.path(), "long.sam");
    let th = dir.path().join("qc.yaml");
    std::fs::write(
        &th,
        "long_reads.length.n50: {warn_below: 5000}\n\
         long_reads.quality.median_read_q: {fail_below: 10}\n\
         coverage.filtered.mean: {fail_below: 0.1}\n",
    )
    .unwrap();
    let mut c = long_config(bam.clone());
    c.thresholds = Some(th);
    let out = run(&c).unwrap();
    assert_eq!(out.report.qc_status.overall, "warn");
    let html = warpqc::report::html::render_html(&out.report);
    for want in [
        "Read length N50",
        "Median read quality",
        "Median read identity",
        "plot-length",
        "plot-quality",
        "long reads",
    ] {
        assert!(html.contains(want), "{want}");
    }
    for absent in [
        "Duplicate rate",
        "Insert size",
        "Per lane",
        "Properly paired",
    ] {
        assert!(!html.contains(absent), "{absent}");
    }
    let files: Vec<&str> = warpqc::report::multiqc::files(&out.report)
        .iter()
        .map(|f| f.0)
        .collect();
    assert_eq!(
        files,
        [
            ".general_mqc.json",
            ".readlen_mqc.json",
            ".coverage_mqc.json"
        ]
    );
    let row = &warpqc::report::multiqc::general(&out.report)["data"]["L"];
    assert_eq!(row["read_n50"], 100);
    assert!(row.get("duplicate_rate").is_none());

    // Short-read-only paths fail before any record is read.
    let bad = dir.path().join("bad.yaml");
    std::fs::write(&bad, "duplicates.rate: {warn_above: 0.1}\n").unwrap();
    let mut c = long_config(bam);
    c.thresholds = Some(bad);
    let e = run(&c).err().unwrap();
    assert_eq!(e.exit_code(), 2);
    assert!(e.to_string().contains("duplicates"), "{e}");
}

#[test]
fn command_line() {
    let dir = tempfile::tempdir().unwrap();
    let exe = env!("CARGO_BIN_EXE_warpqc");
    let ubam = fixture_bam(dir.path(), "long_unaligned.sam");
    let out = dir.path().join("u");
    let o = std::process::Command::new(exe)
        .args([
            "run",
            "--sample",
            "U",
            "--long-reads",
            "--html",
            "--multiqc",
            "--out",
        ])
        .arg(&out)
        .arg(&ubam)
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let v: Value =
        serde_json::from_slice(&std::fs::read(dir.path().join("u.qc.json")).unwrap()).unwrap();
    assert_eq!(u(&v, "/long_reads/reads"), 4);
    assert!(dir.path().join("u.qc.html").exists());
    assert!(dir.path().join("u.readlen_mqc.json").exists());
    assert!(!dir.path().join("u.coverage_mqc.json").exists());
    // The report can be rendered again from the JSON alone.
    let o = std::process::Command::new(exe)
        .args(["render", "--json"])
        .arg(dir.path().join("u.qc.json"))
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));

    // Aligned BAM on stdin; min_bq defaults to 0 with --long-reads.
    let bam = fixture_bam(dir.path(), "long.sam");
    let out = dir.path().join("a");
    let o = std::process::Command::new(exe)
        .args([
            "run",
            "--sample",
            "A",
            "--long-reads",
            "--contigs",
            "chr1,chr2,chrM",
        ])
        .arg("--reference")
        .arg(reference())
        .arg("--out")
        .arg(&out)
        .arg("-")
        .stdin(std::fs::File::open(&bam).unwrap())
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let v: Value =
        serde_json::from_slice(&std::fs::read(dir.path().join("a.qc.json")).unwrap()).unwrap();
    assert_eq!(u(&v, "/parameters/min_bq"), 0);
    assert_eq!(u(&v, "/long_reads/reads"), 7);

    // Without --long-reads a coordinate-sorted BAM is still refused, and
    // the message points at the flag.
    let o = std::process::Command::new(exe)
        .args(["run", "--sample", "A", "--reference"])
        .arg(reference())
        .arg("--out")
        .arg(&out)
        .arg(&bam)
        .output()
        .unwrap();
    assert_eq!(o.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&o.stderr).contains("--long-reads"));
}
