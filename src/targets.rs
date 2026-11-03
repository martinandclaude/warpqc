//! Targeted mode (WES, panels): the `--targets` BED.
//!
//! Intervals are 0-based half-open as in BED, expanded by `--target-padding`
//! on both sides (clamped to the contig), then merged where they overlap or
//! touch. The merged intervals are the target territory used for coverage
//! and for the on-target classification. Intervals on contigs outside the
//! analysis set are dropped with a warning.

use std::path::Path;

use crate::error::{IoContext, Result, input};

/// One BED line as given (before padding and merging), for per-target output.
#[derive(Debug, Clone, PartialEq)]
pub struct Target {
    pub tid: u32,
    pub start: u64,
    pub end: u64,
    pub name: String,
}

#[derive(Debug, Clone, Default)]
pub struct TargetSet {
    /// As given, sorted by (tid, start, end); used for per-target statistics.
    pub targets: Vec<Target>,
    /// Per tid: padded, merged, sorted half-open intervals.
    pub merged: Vec<Vec<(u64, u64)>>,
    /// Names of the BED intervals in each merged interval, joined with `|`
    /// (as Picard names merged targets).
    pub merged_names: Vec<Vec<String>>,
    pub padding: u64,
    /// Contigs named in the BED that are not analysis contigs.
    pub dropped_contigs: Vec<String>,
    pub dropped_intervals: u64,
}

impl TargetSet {
    /// `names`/`lens` in header (tid) order; `analysis[tid]` marks analysis
    /// contigs.
    pub fn load(
        path: &Path,
        names: &[String],
        lens: &[u64],
        analysis: &[bool],
        padding: u64,
    ) -> Result<TargetSet> {
        let text = std::fs::read_to_string(path).ctx(format!("reading {}", path.display()))?;
        let mut set = TargetSet {
            merged: vec![Vec::new(); names.len()],
            merged_names: vec![Vec::new(); names.len()],
            padding,
            ..Default::default()
        };
        for (i, line) in text.lines().enumerate() {
            let line = line.trim_end_matches('\r');
            if line.trim().is_empty()
                || line.starts_with('#')
                || line.starts_with("track")
                || line.starts_with("browser")
            {
                continue;
            }
            let f: Vec<&str> = line.split('\t').collect();
            let bad =
                |why: &str| input(format!("{}: line {}: {why}: {line}", path.display(), i + 1));
            if f.len() < 3 {
                return Err(bad("expected at least 3 tab-separated columns"));
            }
            let start: u64 = f[1]
                .trim()
                .parse()
                .map_err(|_| bad("start is not a number"))?;
            let end: u64 = f[2]
                .trim()
                .parse()
                .map_err(|_| bad("end is not a number"))?;
            if end <= start {
                return Err(bad("end must be greater than start"));
            }
            let Some(tid) = names.iter().position(|n| n == f[0]) else {
                return Err(bad(&format!("contig {} is not in the reference", f[0])));
            };
            if end > lens[tid] {
                return Err(bad(&format!(
                    "end is beyond the length of {} ({})",
                    f[0], lens[tid]
                )));
            }
            if !analysis[tid] {
                set.dropped_intervals += 1;
                if !set.dropped_contigs.iter().any(|c| c == f[0]) {
                    set.dropped_contigs.push(f[0].to_string());
                }
                continue;
            }
            let name = f.get(3).map_or_else(
                || format!("{}:{}-{}", f[0], start + 1, end),
                |s| s.trim().to_string(),
            );
            set.targets.push(Target {
                tid: tid as u32,
                start,
                end,
                name,
            });
        }
        if set.targets.is_empty() {
            return Err(input(format!(
                "{}: no target intervals on the analysis contigs",
                path.display()
            )));
        }
        set.targets.sort_by_key(|t| (t.tid, t.start, t.end));
        for t in &set.targets {
            let s = t.start.saturating_sub(padding);
            let e = (t.end + padding).min(lens[t.tid as usize]);
            let m = &mut set.merged[t.tid as usize];
            let n = &mut set.merged_names[t.tid as usize];
            match m.last_mut() {
                Some(last) if s <= last.1 => {
                    last.1 = last.1.max(e);
                    let joined = n.last_mut().expect("names parallel to intervals");
                    joined.push('|');
                    joined.push_str(&t.name);
                }
                _ => {
                    m.push((s, e));
                    n.push(t.name.clone());
                }
            }
        }
        Ok(set)
    }

    /// Total padded, merged bases (N bases included).
    pub fn span(&self) -> u64 {
        self.merged.iter().flatten().map(|(a, b)| b - a).sum()
    }

    pub fn warning(&self, path: &Path) -> Option<String> {
        (!self.dropped_contigs.is_empty()).then(|| {
            format!(
                "{}: {} target intervals on non-analysis contigs were ignored ({})",
                path.display(),
                self.dropped_intervals,
                self.dropped_contigs.join(", ")
            )
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn names() -> (Vec<String>, Vec<u64>, Vec<bool>) {
        (
            vec!["chr1".into(), "chr2".into(), "chrUn_decoy".into()],
            vec![400, 300, 100],
            vec![true, true, false],
        )
    }

    fn load(text: &str, padding: u64) -> Result<TargetSet> {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("t.bed");
        std::fs::write(&p, text).unwrap();
        let (n, l, a) = names();
        TargetSet::load(&p, &n, &l, &a, padding)
    }

    #[test]
    fn sorts_pads_and_merges() {
        let t = load(
            "track name=x\n# c\nchr2\t100\t150\tB\nchr1\t10\t20\tA1\nchr1\t15\t30\tA2\nchr1\t40\t50\nchr1\t395\t400\tend\n",
            0,
        )
        .unwrap();
        assert_eq!(
            t.targets
                .iter()
                .map(|t| t.name.as_str())
                .collect::<Vec<_>>(),
            ["A1", "A2", "chr1:41-50", "end", "B"]
        );
        assert_eq!(t.merged[0], vec![(10, 30), (40, 50), (395, 400)]);
        assert_eq!(t.merged_names[0], vec!["A1|A2", "chr1:41-50", "end"]);
        assert_eq!(t.merged[1], vec![(100, 150)]);
        assert_eq!(t.span(), 20 + 10 + 5 + 50);
        // Padding 5: (5,35) and (35,55) touch and merge; the end is clamped.
        let p = load(
            "chr1\t10\t30\nchr1\t40\t50\nchr1\t395\t400\nchr1\t0\t2\n",
            5,
        )
        .unwrap();
        assert_eq!(p.merged[0], vec![(0, 55), (390, 400)]);
    }

    #[test]
    fn drops_non_analysis_contigs_with_a_warning() {
        let t = load("chr1\t10\t20\nchrUn_decoy\t1\t5\nchrUn_decoy\t6\t9\n", 0).unwrap();
        assert_eq!(
            (t.dropped_intervals, t.dropped_contigs.clone()),
            (2, vec!["chrUn_decoy".to_string()])
        );
        assert!(
            t.warning(Path::new("t.bed"))
                .unwrap()
                .contains("2 target intervals")
        );
    }

    #[test]
    fn rejects_bad_lines() {
        for bad in [
            "chr1\t20\t10\n",
            "chr1\t10\n",
            "chr9\t1\t5\n",
            "chr1\t390\t401\n",
            "chr1\tx\t5\n",
            "chrUn_decoy\t1\t5\n",
        ] {
            let e = load(bad, 0).unwrap_err();
            assert_eq!(e.exit_code(), 2, "{bad:?}");
        }
    }
}
