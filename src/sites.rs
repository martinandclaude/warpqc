//! SNP site tables for allele counting: the fingerprint panel
//! (`--fingerprint-sites`) and the contamination sites
//! (`--contamination-sites`).
//!
//! Accepted formats, by file name:
//! - VCF (`.vcf`, `.vcf.gz` bgzipped): biallelic SNPs only; `INFO/AF` is
//!   read when present; the ID column names the site.
//! - BED (anything else): 1-bp intervals; an optional 4th column names the
//!   site; there is no alt allele.
//!
//! The reference base always comes from the FASTA. Sites on contigs that are
//! not in the header are skipped and counted; so are VCF records that are
//! not biallelic SNPs, and VCF records whose REF disagrees with the FASTA.

use std::io::{BufRead, BufReader};
use std::path::Path;

use crate::error::{IoContext, Result, input};

#[derive(Debug, Clone, PartialEq)]
pub struct Site {
    pub tid: u32,
    /// 0-based.
    pub pos: u64,
    pub id: String,
    pub ref_base: u8,
    pub alt_base: Option<u8>,
    /// Population allele frequency of the alt allele.
    pub af: Option<f64>,
}

#[derive(Debug, Clone, Default)]
pub struct SiteSet {
    pub path: String,
    /// Sorted by (tid, pos), unique positions.
    pub sites: Vec<Site>,
    /// `starts[tid]..starts[tid + 1]` are the sites on `tid`.
    starts: Vec<usize>,
    pub skipped_contig: u64,
    pub skipped_not_snp: u64,
    pub skipped_ref_mismatch: u64,
    pub duplicates: u64,
}

pub const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];

#[inline]
pub fn base_index(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

fn open_text(path: &Path) -> Result<Box<dyn BufRead>> {
    let f = std::fs::File::open(path).ctx(format!("opening {}", path.display()))?;
    if path.to_string_lossy().ends_with(".gz") {
        Ok(Box::new(BufReader::new(noodles::bgzf::io::Reader::new(f))))
    } else {
        Ok(Box::new(BufReader::new(f)))
    }
}

struct Raw {
    tid: u32,
    pos: u64,
    id: String,
    ref_base: Option<u8>,
    alt_base: Option<u8>,
    af: Option<f64>,
}

impl SiteSet {
    /// `names`: header contig names in tid order.
    pub fn load(path: &Path, names: &[String], fasta: &Path) -> Result<SiteSet> {
        let is_vcf = {
            let p = path.to_string_lossy();
            p.ends_with(".vcf") || p.ends_with(".vcf.gz")
        };
        let mut set = SiteSet {
            path: path.display().to_string(),
            ..Default::default()
        };
        let mut raw: Vec<Raw> = Vec::new();
        let reader = open_text(path)?;
        for (i, line) in reader.lines().enumerate() {
            let line = line.ctx(format!("reading {}", path.display()))?;
            let line = line.trim_end_matches('\r');
            if line.is_empty()
                || line.starts_with('#')
                || line.starts_with("track")
                || line.starts_with("browser")
            {
                continue;
            }
            let f: Vec<&str> = line.split('\t').collect();
            let bad = |why: &str| input(format!("{}: line {}: {why}", path.display(), i + 1));
            let Some(tid) = names.iter().position(|n| n == f[0]) else {
                set.skipped_contig += 1;
                continue;
            };
            if is_vcf {
                if f.len() < 8 {
                    return Err(bad("expected at least 8 VCF columns"));
                }
                let pos: u64 = f[1].parse().map_err(|_| bad("POS is not a number"))?;
                let (r, a) = (f[3].as_bytes(), f[4].as_bytes());
                if pos == 0
                    || r.len() != 1
                    || a.len() != 1
                    || base_index(r[0].to_ascii_uppercase()).is_none()
                    || base_index(a[0].to_ascii_uppercase()).is_none()
                {
                    set.skipped_not_snp += 1;
                    continue;
                }
                let af = f[7]
                    .split(';')
                    .find_map(|kv| kv.strip_prefix("AF="))
                    .and_then(|v| v.parse::<f64>().ok());
                raw.push(Raw {
                    tid: tid as u32,
                    pos: pos - 1,
                    id: if f[2] == "." {
                        format!("{}:{}", f[0], pos)
                    } else {
                        f[2].to_string()
                    },
                    ref_base: Some(r[0].to_ascii_uppercase()),
                    alt_base: Some(a[0].to_ascii_uppercase()),
                    af,
                });
            } else {
                if f.len() < 3 {
                    return Err(bad("expected at least 3 BED columns"));
                }
                let s: u64 = f[1]
                    .trim()
                    .parse()
                    .map_err(|_| bad("start is not a number"))?;
                let e: u64 = f[2]
                    .trim()
                    .parse()
                    .map_err(|_| bad("end is not a number"))?;
                if e != s + 1 {
                    return Err(bad("BED sites must be 1-bp intervals"));
                }
                raw.push(Raw {
                    tid: tid as u32,
                    pos: s,
                    id: f
                        .get(3)
                        .map_or_else(|| format!("{}:{}", f[0], s + 1), |n| n.trim().to_string()),
                    ref_base: None,
                    alt_base: None,
                    af: None,
                });
            }
        }
        raw.sort_by_key(|r| (r.tid, r.pos));
        let before = raw.len();
        raw.dedup_by_key(|r| (r.tid, r.pos));
        set.duplicates = (before - raw.len()) as u64;

        let positions: Vec<(&str, u64)> = raw
            .iter()
            .map(|r| (names[r.tid as usize].as_str(), r.pos))
            .collect();
        let refs = crate::reference::bases_at(fasta, &positions)?;
        for (r, fasta_base) in raw.into_iter().zip(refs) {
            if r.ref_base.is_some_and(|b| b != fasta_base) {
                set.skipped_ref_mismatch += 1;
                continue;
            }
            set.sites.push(Site {
                tid: r.tid,
                pos: r.pos,
                id: r.id,
                ref_base: fasta_base,
                alt_base: r.alt_base,
                af: r.af,
            });
        }
        if set.sites.is_empty() {
            return Err(input(format!("{}: no usable sites", path.display())));
        }
        set.set_starts(names.len());
        Ok(set)
    }

    /// Builds the per-contig index; `sites` must be sorted by (tid, pos).
    pub fn set_starts(&mut self, n_contigs: usize) {
        self.starts = vec![0; n_contigs + 1];
        for s in &self.sites {
            self.starts[s.tid as usize + 1] += 1;
        }
        for t in 0..n_contigs {
            self.starts[t + 1] += self.starts[t];
        }
    }

    /// Indices of the sites at 0-based positions in [start, end) on `tid`.
    #[inline]
    pub fn in_range(&self, tid: i32, start: i64, end: i64) -> std::ops::Range<usize> {
        if tid < 0 || end <= start || self.starts.is_empty() {
            return 0..0;
        }
        let (a, b) = (self.starts[tid as usize], self.starts[tid as usize + 1]);
        let s = &self.sites[a..b];
        let lo = s.partition_point(|x| (x.pos as i64) < start);
        let hi = s.partition_point(|x| (x.pos as i64) < end);
        a + lo..a + hi
    }

    pub fn warning(&self) -> Option<String> {
        let mut parts = Vec::new();
        if self.skipped_contig > 0 {
            parts.push(format!(
                "{} on contigs not in the reference",
                self.skipped_contig
            ));
        }
        if self.skipped_ref_mismatch > 0 {
            parts.push(format!(
                "{} with a REF that differs from the FASTA",
                self.skipped_ref_mismatch
            ));
        }
        if self.duplicates > 0 {
            parts.push(format!("{} duplicate positions", self.duplicates));
        }
        (!parts.is_empty()).then(|| format!("{}: sites skipped: {}", self.path, parts.join(", ")))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn root() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
    }

    fn names() -> Vec<String> {
        ["chr1", "chr2", "chrM", "chrUn_decoy"]
            .map(String::from)
            .to_vec()
    }

    #[test]
    fn loads_bed_sites_with_fasta_refs() {
        let s = SiteSet::load(
            &root().join("tests/fixtures/sites/fingerprint.bed"),
            &names(),
            &root().join("tests/fixtures/ref/mini.fa"),
        )
        .unwrap();
        let got: Vec<(u32, u64, &str, u8)> = s
            .sites
            .iter()
            .map(|x| (x.tid, x.pos, x.id.as_str(), x.ref_base))
            .collect();
        assert_eq!(
            got,
            [
                (0, 104, "S1_het", b'C'),
                (0, 145, "S2_homalt", b'T'),
                (0, 300, "S4_nocov", b'G'),
                (1, 64, "S3_lowdepth", b'C'),
                (2, 4, "S5_ambiguous", b'T'),
            ]
        );
        assert_eq!(s.skipped_contig, 1);
        assert_eq!(s.in_range(0, 100, 146), 0..2);
        assert_eq!(s.in_range(0, 105, 145), 1..1);
        assert_eq!(s.in_range(2, 0, 10), 4..5);
        assert!(
            s.warning()
                .unwrap()
                .contains("1 on contigs not in the reference")
        );
    }

    #[test]
    fn loads_vcf_snps_and_af() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("s.vcf");
        std::fs::write(
            &p,
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             chr1\t105\trs1\tC\tT\t.\t.\tAF=0.25\n\
             chr1\t146\t.\tT\tG,A\t.\t.\tAF=0.1,0.2\n\
             chr1\t147\t.\tAT\tA\t.\t.\tAF=0.3\n\
             chr2\t65\t.\tG\tA\t.\t.\tAF=0.4\n\
             chr2\t66\t.\tG\tT\t.\t.\tDP=3\n",
        )
        .unwrap();
        let s = SiteSet::load(&p, &names(), &root().join("tests/fixtures/ref/mini.fa")).unwrap();
        assert_eq!(s.sites.len(), 1 + 1);
        assert_eq!(
            (s.sites[0].id.as_str(), s.sites[0].af, s.sites[0].alt_base),
            ("rs1", Some(0.25), Some(b'T'))
        );
        // chr2:66 has no AF: kept, AF None.
        assert_eq!((s.sites[1].pos, s.sites[1].af), (65, None));
        assert_eq!(s.skipped_not_snp, 2);
        // chr2:65 REF G disagrees with the FASTA (C).
        assert_eq!(s.skipped_ref_mismatch, 1);
    }

    #[test]
    fn reads_the_bgzipped_gatk_resource_format() {
        // A bgzipped VCF, as small_exac_common_3.hg38.vcf.gz is.
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("s.vcf.gz");
        let text = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t105\t.\tC\tT\t.\tPASS\tAF=0.136\n";
        let mut w = noodles::bgzf::io::Writer::new(std::fs::File::create(&p).unwrap());
        std::io::Write::write_all(&mut w, text.as_bytes()).unwrap();
        w.finish().unwrap();
        let s = SiteSet::load(&p, &names(), &root().join("tests/fixtures/ref/mini.fa")).unwrap();
        assert_eq!((s.sites[0].pos, s.sites[0].af), (104, Some(0.136)));
    }
}
