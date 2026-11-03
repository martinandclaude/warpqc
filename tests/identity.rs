mod common;
use common::*;
use warpqc::pipeline::RunConfig;

fn run_both(c: &RunConfig) -> serde_json::Value {
    let mut one = c.clone();
    one.threads = 1;
    one.block_size = 1 << 20;
    let mut many = c.clone();
    many.threads = 4;
    many.block_size = 64;
    let (a, _) = run_cfg(&one);
    let (b, _) = run_cfg(&many);
    assert_eq!(a, b, "1 and 4 threads disagree");
    a
}

#[test]
fn fingerprint_genotypes() {
    let mut c = config("fingerprint.sam");
    c.fingerprint_sites = Some(root().join("tests/fixtures/sites/fingerprint.bed"));
    let r = run_both(&c);
    let fp = get(&r, "/identity/fingerprint");
    let g: Vec<(String, String, u64)> = fp["genotypes"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| {
            (
                s["id"].as_str().unwrap().to_string(),
                s["genotype"].as_str().unwrap().to_string(),
                s["depth"].as_u64().unwrap(),
            )
        })
        .collect();
    let want: Vec<(String, String, u64)> = [
        ("S1_het", "C/T", 12),
        ("S2_homalt", "G/G", 11),
        ("S4_nocov", "no_call", 0),
        ("S3_lowdepth", "no_call", 5),
        ("S5_ambiguous", "ambiguous", 10),
    ]
    .iter()
    .map(|(a, b, d)| (a.to_string(), b.to_string(), *d))
    .collect();
    assert_eq!(g, want);
    assert_eq!(
        (
            u(fp, "/called"),
            u(fp, "/heterozygous"),
            u(fp, "/no_call"),
            u(fp, "/ambiguous")
        ),
        (2, 1, 2, 1)
    );
    assert_eq!(get(fp, "/genotypes/1/g").as_u64(), Some(11));
    assert_eq!(get(fp, "/genotypes/1/pos").as_u64(), Some(146));
    let w = get(&r, "/warnings").as_array().unwrap();
    assert!(
        w.iter().any(|w| w
            .as_str()
            .unwrap()
            .contains("1 on contigs not in the reference")),
        "{w:?}"
    );
}

#[test]
fn mtdna_copy_number_and_no_sex_call_without_x_and_y() {
    let (r, _) = run_cfg(&config("coverage.sam"));
    // chrM filtered mean 20/100, autosomal mean 83/680.
    close(
        &r,
        "/identity/mtdna_copy_number",
        2.0 * 0.2 / (83.0 / 680.0),
    );
    assert!(
        get(&r, "/identity/sex").is_null(),
        "mini reference has no chrX/chrY"
    );
    assert!(get(&r, "/identity/fingerprint").is_null());
}

fn mini() -> std::collections::HashMap<String, String> {
    let mut m = std::collections::HashMap::new();
    let mut name = String::new();
    for l in std::fs::read_to_string(reference()).unwrap().lines() {
        if let Some(n) = l.strip_prefix('>') {
            name = n.to_string();
            m.insert(name.clone(), String::new());
        } else {
            m.get_mut(&name).unwrap().push_str(l);
        }
    }
    m
}

/// 12 sites at AF 0.1, 40 reads each: 8 hom-alt sites carrying 4 reference
/// reads (10 % contamination x (1 - 0.1) x 40 = 3.6), 2 het, 2 hom-ref.
/// GATK's estimate: 32 ref reads / (8 x 40 x 0.9) = 0.1111.
#[test]
fn contamination_from_hom_alt_sites() {
    let seq = mini();
    let dir = tempfile::tempdir().unwrap();
    let sites: Vec<(&str, usize)> = vec![
        ("chr1", 30),
        ("chr1", 70),
        ("chr1", 110),
        ("chr1", 150),
        ("chr1", 190),
        ("chr1", 250),
        ("chr2", 30),
        ("chr2", 70),
        ("chr2", 110),
        ("chr2", 150),
        ("chr2", 190),
        ("chr2", 230),
    ];
    let alt_of = |b: u8| -> u8 { if b == b'A' { b'C' } else { b'A' } };
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n##INFO=<ID=AF,Number=A,Type=Float,Description=\"x\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    );
    let mut sam = std::fs::read_to_string(fixture("header.txt")).unwrap();
    let mut n = 0;
    for (k, &(contig, pos)) in sites.iter().enumerate() {
        let s = seq[contig].as_bytes();
        let (r, a) = (s[pos], alt_of(s[pos]));
        vcf.push_str(&format!(
            "{contig}\t{}\t.\t{}\t{}\t.\t.\tAF=0.1\n",
            pos + 1,
            r as char,
            a as char
        ));
        // Genotype at this site: hom-alt (k < 8), het (8, 9), hom-ref (10, 11).
        for i in 0..40usize {
            let base = match k {
                0..=7 => {
                    if i < 4 {
                        r
                    } else {
                        a
                    }
                }
                8 | 9 => {
                    if i < 20 {
                        r
                    } else {
                        a
                    }
                }
                _ => r,
            };
            let start = pos - (i % 20);
            let mut read: Vec<u8> = s[start..start + 20].to_vec();
            read[pos - start] = base;
            // Mates far away on the same contig, two positions: distinct pairs.
            let m = if contig == "chr1" {
                330 + (i / 20) * 25
            } else {
                270 + (i / 20) * 5
            };
            let mate: Vec<u8> = s[m..m + 20].to_vec();
            n += 1;
            let q = "I".repeat(20);
            sam.push_str(&format!(
                "c{n}:1:FCA:1:1101:{n}:{n}\t99\t{contig}\t{}\t60\t20M\t=\t{}\t0\t{}\t{q}\n",
                start + 1,
                m + 1,
                String::from_utf8(read).unwrap()
            ));
            sam.push_str(&format!(
                "c{n}:1:FCA:1:1101:{n}:{n}\t147\t{contig}\t{}\t60\t20M\t=\t{}\t0\t{}\t{q}\n",
                m + 1,
                start + 1,
                String::from_utf8(mate).unwrap()
            ));
        }
    }
    let vcf_path = dir.path().join("sites.vcf");
    std::fs::write(&vcf_path, vcf).unwrap();
    let sam_path = dir.path().join("mix.sam");
    std::fs::write(&sam_path, sam).unwrap();
    let mut c = config("coverage.sam");
    c.input = Some(sam_path);
    c.contamination_sites = Some(vcf_path);
    let r = run_both(&c);
    let ct = get(&r, "/identity/contamination");
    assert_eq!((u(ct, "/sites"), u(ct, "/sites_in_af_range")), (12, 12));
    assert_eq!(u(ct, "/sites_with_reads"), 12);
    assert_eq!(u(ct, "/sites_used"), 12);
    assert_eq!(u(ct, "/hom_alt_sites"), 8);
    close(ct, "/error_rate", 0.0);
    close(ct, "/contamination", 32.0 / 288.0);
    let se = get(ct, "/error").as_f64().unwrap();
    assert!(se > 0.0 && se < 0.05, "{se}");
}

/// A small chr1/chrX/chrY reference: reads give chrX and chrY half the
/// chr1 depth, so the call is XY; dropping the chrY reads gives "other"
/// (X0-like).
#[test]
fn sex_check_on_an_xy_reference() {
    let dir = tempfile::tempdir().unwrap();
    let fa = dir.path().join("xy.fa");
    let mut fasta = String::new();
    let mut fai = String::new();
    let mut offset = 0usize;
    let mut rng = 7u64;
    for name in ["chr1", "chrX", "chrY"] {
        let header = format!(">{name}\n");
        offset += header.len();
        let seq: String = (0..600)
            .map(|_| {
                rng = rng
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(rng >> 33) as usize % 4] as char
            })
            .collect();
        fai.push_str(&format!("{name}\t600\t{offset}\t60\t61\n"));
        fasta.push_str(&header);
        for chunk in seq.as_bytes().chunks(60) {
            fasta.push_str(std::str::from_utf8(chunk).unwrap());
            fasta.push('\n');
        }
        offset += 600 + 10;
    }
    std::fs::write(&fa, fasta).unwrap();
    std::fs::write(dir.path().join("xy.fa.fai"), fai).unwrap();
    let mut sam = String::from(
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:600\n@SQ\tSN:chrX\tLN:600\n@SQ\tSN:chrY\tLN:600\n",
    );
    let mut sam_no_y = sam.clone();
    let mut n = 0;
    // Distinct single-end reads (no duplicates): every start on chr1, every
    // second start on chrX and chrY.
    for (contig, every) in [("chr1", 1), ("chrX", 2), ("chrY", 2)] {
        for start in (0..580).step_by(every) {
            n += 1;
            let line = format!(
                "r{n}:1:FCA:1:1101:{n}:{n}\t0\t{contig}\t{}\t60\t20M\t*\t0\t0\t{}\t{}\n",
                start + 1,
                "A".repeat(20),
                "I".repeat(20)
            );
            sam.push_str(&line);
            if contig != "chrY" {
                sam_no_y.push_str(&line);
            }
        }
    }
    let run = |text: &str| {
        let p = dir.path().join("x.sam");
        std::fs::write(&p, text).unwrap();
        let mut c = warpqc::pipeline::RunConfig::new("S", fa.clone(), Some(p));
        c.contigs = Some("chr1,chrX,chrY".into());
        run_cfg(&c).0
    };
    let r = run(&sam);
    assert_eq!(get(&r, "/identity/sex/call").as_str(), Some("XY"));
    let x = get(&r, "/identity/sex/x_ratio").as_f64().unwrap();
    assert!((x - 0.5).abs() < 0.03, "{x}");
    let r = run(&sam_no_y);
    assert_eq!(get(&r, "/identity/sex/call").as_str(), Some("other"));
    close(&r, "/identity/sex/y_ratio", 0.0);
}

#[test]
fn identity_in_html_multiqc_and_thresholds() {
    let mut c = config("fingerprint.sam");
    c.fingerprint_sites = Some(root().join("tests/fixtures/sites/fingerprint.bed"));
    let out = warpqc::pipeline::run(&c).unwrap();
    let dir = tempfile::tempdir().unwrap();
    warpqc::report::write_all(
        &out.report,
        &dir.path().join("S"),
        warpqc::report::Outputs::ALL,
    )
    .unwrap();
    let html = std::fs::read_to_string(dir.path().join("S.qc.html")).unwrap();
    for needle in [
        "<h2>Fingerprint</h2>",
        "S1_het",
        "C/T",
        "Fingerprint sites called",
        "2 of 5 (1 heterozygous)",
        "mtDNA copy number",
    ] {
        assert!(html.contains(needle), "{needle} missing");
    }
    let g: serde_json::Value =
        serde_json::from_slice(&std::fs::read(dir.path().join("S.general_mqc.json")).unwrap())
            .unwrap();
    assert!(g["data"]["T"].get("mtdna_cn").is_some());

    // Threshold paths: fingerprint paths are valid with --fingerprint-sites,
    // contamination paths are not without --contamination-sites.
    let yaml = dir.path().join("t.yaml");
    std::fs::write(&yaml, "identity.fingerprint.called: {fail_below: 3}\n").unwrap();
    c.thresholds = Some(yaml.clone());
    let (r, _) = run_cfg(&c);
    assert_eq!(get(&r, "/qc_status/overall").as_str(), Some("fail"));
    std::fs::write(
        &yaml,
        "identity.contamination.contamination: {warn_above: 0.02}\n",
    )
    .unwrap();
    assert_eq!(warpqc::pipeline::run(&c).err().unwrap().exit_code(), 2);
}
