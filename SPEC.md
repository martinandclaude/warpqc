# WarpQC — Rust WGS QC tool: spec & handoff

Oct 25, 2026 · @Martin

## Purpose and scope

WarpQC is one Rust binary that reads a sample's alignments straight from the aligner and writes one QC report per sample, as HTML and JSON. It replaces the GATK, Picard and samtools QC steps in the WGS service pipeline.

- **Context:** we sequence for groups that do their own analysis and deliver FASTQ. Alignment exists only to produce QC, so no BAM is kept.
- **Input:** minibwa SAM output for all lanes of one sample, streamed through a pipe in aligner order.
- **Output:** `<sample>.qc.json`; optionally `<sample>.qc.html` (`--html`) and MultiQC custom content (`--multiqc`).
- **Target data:** human WGS, NovaSeq X Plus, 2x151, PCR-free and PCR libraries, GRCh38.
- **Out of scope for v1:** variant calling and BAM/CRAM writing. Long reads were out of scope until v0.5.
- **Targeted mode (added 3 November 2026):** exomes and panels, at a colleague's request. As for WGS, the FASTQs go to the client and WarpQC reads the aligner output directly; there are no existing BAMs to process. See *Targeted mode* under Metric definitions.

- **Long-read mode (added 9 December 2026):** ONT and PacBio samples arrive as BAM, aligned or straight from the basecaller, so here WarpQC reads a BAM file and not an aligner stream. This is a step away from the FASTQ-delivery frame, and locked decisions 1–4 don't apply to it. See *Long-read mode* under Metric definitions.

## Locked decisions

These were agreed on 25 October 2026 and should not be reopened during the build without a reason.

| # | Decision | Consequence for the build |
| --- | --- | --- |
| 1 | Groups receive FASTQ only | No BAM is written or kept; the tool never needs an index |
| 2 | Aligner is minibwa | Input is minibwa SAM; any SAM/BAM in aligner order must also work |
| 3 | One job per sample, aligner piped into WarpQC | All lanes go through one minibwa run; lane comes from the read name |
| 4 | Streaming over name-grouped pairs, no sorting | No `samtools sort`, `fixmate` or `MC`/`ms` tags needed |
| 5 | Run-to-run coverage variation in the 4th decimal is acceptable | Single-pass duplicate exclusion; no deterministic two-pass mode in v0.1 |
| 6 | No BAM output option | No `--tee-bam`; problem samples are simply re-run |
| 7 | Coverage denominator = non-N genome | Default contigs chr1–22, X, Y, M; other contigs reported as a fraction of reads |
| 8 | PMAD follows the DRAGEN definition | log-scale normalized bin counts, median absolute deviation of adjacent-bin differences |

## Architecture

WarpQC is a single streaming pass over name-grouped pairs. It never sorts, never indexes and never writes alignments; all state lives in memory, about 24 GB for a 30× sample.

```
Lane FASTQs ──▶ minibwa map ──SAM on stdin──▶ Block reader ──▶ Workers × N
(R1, R2/lane)   (all lanes, one run)          (template-safe)    (one template at a time)
                                                                       │
                ┌──────────────────────────────┬───────────────────────┤
                ▼                              ▼                       ▼
        Duplicate table               Depth arrays            Thread-local stats
   (first-seen verdict per pair)   (filtered + raw, per base)  (insert, MAPQ, bins, lanes)
                │                              │                       │
                └──────────────┬───────────────┴───────────────────────┘
                               ▼
                         Final sweep ──▶ S01.qc.json ──▶ HTML + MultiQC
                 (depth histogram, PMAD, GC)  (source of truth)  (rendered from JSON)
```

The duplicate table is the hinge. Each worker asks it whether a pair's signature is new, and only first-seen pairs add to filtered depth and the insert-size histogram.

- **Shared state:** the duplicate table (sharded, mutex per shard) and two per-base depth arrays (atomic counters). Both are sized from the reference at startup.
- **Thread-local state:** every histogram and counter. These are merged once at end of stream.
- **End of stream:** one parallel sweep over the arrays and the duplicate table produces the summary numbers. The JSON is written first, and the HTML and MultiQC files are rendered from it.
- **Why it's possible:** both mates of a pair arrive together. That gives each pair its full signature, its mate overlap and its insert size without seeing any other record. Only cross-pair facts (duplicates, depth) need shared state.

## Input handling

WarpQC reads SAM (or BAM) from stdin or a path, in aligner order, and fails loudly on anything else.

**Accepted input**

- SAM text from stdin (`-`), the primary mode, or a SAM/BAM file path for tests.
- Records in aligner order: all records for one read name are adjacent. That covers the primary R1 and R2 plus any supplementary and secondary records.
- `@SQ` header lines must match the reference FASTA given with `--reference`, by name and length.
- A header with `@HD SO:coordinate` is rejected with a clear error. So is a read name that reappears after its group was closed: the tool detects this with a recent-names check (the last 65,536 closed names) and exits non-zero. `SO:queryname` and collated input keep templates together and are accepted.
- **Completeness check:** each paired template must contain both primary mates. Coordinate-sorted input without an `SO` tag shows up as nearly every template incomplete, which a recent-names window can miss. If more than 1% of templates are incomplete (checked every 10,000 templates and at end of input), the run fails with exit code 2; below that, the count is reported with a warning.
- **Truncation:** a final line without a newline, a final template missing a mate (checked even if earlier templates were incomplete), or a header with no records is an input error (exit 2). For BAM input, a stream that ends mid-record is also exit 2. `--expect-reads N` fails the run unless exactly N templates were read; it also pre-sizes the duplicate table.

**Pair grouping**

- Group consecutive records by QNAME into a template: one primary record per mate, plus supplementary and secondary records.
- Secondary records are counted in the alignment stats only. Supplementary records count towards stats and chimera rates, but not towards coverage, duplicates or insert size.
- Unpaired reads and pairs with one mate unmapped are counted and handled as single-end fragments, following Picard's rules.

**Lane and tile from the read name**

- Parse the Illumina name `instrument:run:flowcell:lane:tile:x:y`, optionally with an eighth UMI field and a `/1` `/2` suffix. The lane key is `flowcell:lane`.
- Names that don't parse are pooled into one "unknown" lane and excluded from optical detection, and the JSON carries a warning with the count. If more than half the templates have unparseable names, optical duplicate detection is reported as disabled (optical fields `null`). All other metrics still run.
- The library is a single library per sample by default. `--library` can override the name used in the report.

**Reference and contig set**

- `--reference GRCh38.fa` (with `.fai`) is required. It's used once at startup to build the non-N mask and the per-bin GC content (v0.2). In v0.1 it is read through the `.fai` directly; noodles is used only for BAM input.
- The default analysis contigs are chr1–22, chrX, chrY and chrM. `--contigs` takes a list or file to override this.
- Reads on other contigs (decoys, ALT, HLA, EBV, unplaced) are counted and reported as a fraction of mapped reads. They're excluded from coverage.
- The mask, GC table and contig list can be cached to a small sidecar file (`--ref-cache`) so startup takes seconds. The cache stores contig lengths, N runs and per-contig M5, and is checked against the MD5 of the FASTA's `.fai`; GC is added in v0.2.
- `reference_md5` in the JSON is the MD5 over the ordered `name<TAB>length<TAB>M5` lines, so it doesn't depend on FASTA line width.

## Metric definitions

Every metric is computed in the single streaming pass or in one sweep over the accumulators afterwards. Where a definition departs from Picard, the JSON says so in a `definitions` block.

### Alignment stats

- **Counts:** total templates, total reads, primary mapped %, both mates mapped %, properly paired %, singletons %, secondary and supplementary records, and QC-fail reads.
- **MAPQ:** a 0–60 histogram, plus fractions at MAPQ 0, ≥20 and ≥60.
- **Chimeras:** two numbers. `chimeric_read_fraction` is the samtools flagstat convention: primary reads whose mate is on another contig and whose *own* MAPQ is ≥5, over reads with both mates mapped. `chimeric_pair_fraction` counts templates with mates on different contigs and *both* MAPQ ≥5, over templates with both mates mapped. (The original text called the both-mates rule "the samtools convention"; samtools checks only the read's own MAPQ.)
- **Clipping and errors:** soft-clipped base fraction, mismatch rate ((NM − inserted and deleted bases) / aligned bases, over primary mapped reads that carry NM; minibwa always writes NM), and indel rate as insertion plus deletion *events* per 100 aligned bases (Picard PF\_INDEL\_RATE).
- **Off-target contigs:** the fraction of mapped reads on non-analysis contigs.

### Insert size

- **Pairs used:** both mates mapped, primary, same contig, not a duplicate, TLEN ≠ 0. Each pair is counted once, using R2's |TLEN| (Picard). No MAPQ filter. minibwa's TLEN is 5′-to-5′.
- **Orientation:** split into FR, RF and TANDEM as htsjdk `SamPairUtil.getPairOrientation` in htsjdk ≥ 5.0.0 / Picard ≥ 3.5.0: FR when the forward read's start ≤ the reverse read's end, using both mates' alignments (the MC tag in htsjdk). Picard 3.4.0 (htsjdk 4.2.0) used a strict `<` and R2's start + TLEN, and calls some dovetailed short-insert pairs RF. The concordance run must therefore use Picard ≥ 3.5.0. FR is the headline; the others are reported as fractions.
- **Histogram:** 1 bp resolution up to 2,000 bp, plus an overflow bin.
- **Reported:** median, MAD, mode, 10th/25th/75th/90th percentiles, and mean ± SD, all with htsjdk `Histogram` semantics (median of an even count = mean of the two middle values; percentile = first value whose cumulative fraction reaches p; SD with n − 1). Mean and SD use only inserts ≤ median + 10 × MAD: Picard trims from above only, so a long tail can't inflate the SD. Inserts are binned densely up to 100 kb and sparsely above it, so all statistics are exact and don't depend on the 2,000 bp report cut-off.

### Duplicates

- **Pair signature:** library, plus (contig, unclipped 5′ position, strand) for each mate. The two ends are ordered canonically by the full (contig, position, strand) tuple, so swapping R1 and R2 never changes the key, including when both ends share a position. This matches Picard's set criterion, where a same-position RF pair is forced to FR.
- **Unclipped 5′ position:** for a forward read, POS minus the leading soft and hard clips. For a reverse read, the alignment end plus the trailing clips (htsjdk `getUnclippedStart/End`). It can be negative or beyond the contig end, so it is stored with a 2³¹ bias.
- **Fragments:** reads whose mate is unmapped, and unpaired reads, get their own one-end signature table. In v0.1 they are deduplicated only against other fragments, not against pair ends; this is a documented deviation from Picard (under 1% of reads).
- **Counting:** a group of n members contributes n − 1 duplicates. The duplicate rate = (2 × duplicate pairs + duplicate fragments) / (2 × pairs examined + fragments examined), which is Picard's PERCENT\_DUPLICATION.
- **Optical:** as Picard MarkDuplicates, except that WarpQC uses true single linkage. Picard's keeper-based pass can count slightly fewer in chains (0.17 % fewer on a synthetic set). A group is first split by which end R1 is on (`orientationForOpticalDuplicates`; pairs from opposite strands of a molecule can't be optical copies). Within each part, members on the same flowcell, lane and tile are clustered by single linkage. Two members link when |dx| ≤ d **and** |dy| ≤ d, a per-axis box rather than a Euclidean distance, with d = `--optical-distance` (default 2500, the patterned-flowcell value). A cluster of size k contributes k − 1 optical duplicates. Groups over 300,000 members get no optical calls (Picard's `MAX_OPTICAL_DUPLICATE_SET_SIZE`).
- **Reported:** total, optical and non-optical duplicate rates; the same rates per lane; the cross-lane fraction; and estimated library size (Picard's Lander–Waterman estimate, optical duplicates excluded, reproduced step for step).
- **Optical rate:** 2 × optical duplicate pairs over the PERCENT\_DUPLICATION denominator.
- **Cross-lane fraction:** duplicate pairs (n − 1 per group) in groups whose members span more than one `flowcell:lane`, over all duplicate pairs.
- **Per-lane rates:** pairs only, attributed at end of stream so they don't depend on thread timing. A group of n has n − 1 duplicates but no natural keeper, so each member counts (n − 1)/n duplicates in its own lane: the expected value under a randomly chosen keeper. The lanes sum to the total, and no lane is favoured. A fixed keeper rule (for example the lowest lane name) would make the first lane look clean and the last lane dirty whenever most duplicates are cross-lane. The value is kept as integer member counts per group size, so it is exact and order-independent.
- **Which member counts:** the first-seen member of a group is kept for coverage and insert size; later members are excluded. Counts are deterministic, but which member is kept depends on thread timing. That's accepted (locked decision 5).

### Coverage

- **Filtered depth (headline):** primary, non-duplicate, not QC-fail, MAPQ ≥20. Only M, = and X bases count, and only those with BQ ≥20.
- **Mate overlap:** a position covered by both mates is counted once, if at least one mate's base passes BQ.
- **Raw depth:** primary mapped M, = and X bases, not QC-fail, duplicates included, with no MAPQ or BQ filter. Mate overlap is counted once, so raw depth matches mosdepth's default mode run with `-F 2820` (which excludes supplementary and QC-fail reads and keeps duplicates); mosdepth also counts overlap once and doesn't count deletions. It's on by default; `--no-raw` turns it off and saves 6.2 GB.
- **Supplementary and unpaired reads:** supplementary records never add depth. Reads whose mate is unmapped do count in filtered depth. Both differ from Picard CollectWgsMetrics, which keeps supplementary reads (it filters only secondary) and by default drops reads with an unmapped mate (`COUNT_UNPAIRED=false`).
- **Denominator:** non-N positions of the analysis contigs. Depth saturates at 65,535.
- **Reported:** mean, median, SD and MAD, and % of bases at ≥1, 5, 10, 15, 20, 30, 50 and 100× (the list is configurable with `--depth-thresholds`). Also the fold-80 penalty (mean / 20th-percentile depth, zero-depth positions included as in Picard; `null` when that percentile is 0), a per-contig mean, an autosomal mean, and the full depth histogram up to the highest depth seen.
- **Exclusion breakdown:** Picard-style fractions of bases lost to MAPQ, duplicates, BQ, overlap and the depth cap. These show at a glance *why* filtered coverage is lower than raw. Each base is counted at non-N analysis positions under the first reason that applies, in Picard's order (MAPQ, duplicate, BQ, overlap, cap), and the denominator is counted bases plus all excluded bases. One difference: Picard charges MAPQ and duplicate exclusions as whole-read aligned bases.

### Uniformity and PMAD

- **Bins:** 1,000 bp (`--bin-size`) on autosomes only, so sex-chromosome copy number doesn't inflate the result. Only full bins are used; the partial last bin of a contig is dropped. A bin is skipped if it contains an N, or if it overlaps the optional `--exclude-bed` by at least 1 bp (low mappability or blacklist). BED contigs not in the reference are ignored with a warning.
- **Bin count:** filtered reads (primary, not QC-fail, first-seen non-duplicate, MAPQ ≥20) whose leftmost aligned base falls in the bin. Counting is per read, not per pair. Both mates of a pair often land in the same 1 kb bin, which inflates bin variance: on simulated Poisson data at 54 reads per bin, PMAD came out 0.23, against about 0.19 for independent reads. This doesn't matter for the DRAGEN calibration, which is by rank, but it is why PMAD never reaches the pure-Poisson floor.
- **Normalization:** v\[i\] = log2(count\[i\] / median count). The median is taken over all retained bins, zeros included. Bins with a zero count are then dropped from the log step, and the number dropped is reported. If the median is 0, PMAD is null. Medians of an even count are the mean of the two middle values.
- **GC-corrected variant:** before the log, divide each count by the median count of bins in its integer GC% stratum, GC% = round(100 × G+C / bin size) from the reference. Strata with fewer than 100 bins are merged with their neighbour: walking up from 0 % GC, strata join the current group until it holds 100 bins, and a short tail joins the group before it. Then v = log2(c′ / median c′). Bins whose group median is 0 are dropped and counted (`gc_dropped_bins`).
- **Differences:** d\[i\] = v\[i\] − v\[i+1\] over consecutive retained bins *within* a contig. There is never a difference across a contig boundary.
- **PMAD:** Median(|d\[i\] − Median(d)|), with no 1.4826 scaling. Reported raw and GC-corrected. The GC-corrected value is the one to compare with DRAGEN.
- **Also reported:**
  - **CV of bin counts:** SD with n − 1, over retained bins.
  - **Evenness score E** (Mokry et al. 2010; Oexle 2016): E = 1 − (\|D2\| − ΣD2 / C) / N, with C = round(mean depth) (half to even, as the Sequana implementation) and D2 = positions with depth ≤ C. It is computed from the filtered per-base depth histogram over the whole analysis territory, and is null when C is 0.
  - **GC-bias curve:** normalised read starts per GC%, as reads per bin at that GC over reads per bin overall.
  - **AT and GC dropout:** Picard's formula, the sum of positive (% of bins − % of reads) over GC 0–50 and GC 50–100, reported as fractions. These are computed on our 1 kb bins, *not* on Picard's 100 bp sliding windows at read 5′ ends, so the numbers are not comparable with CollectGcBiasMetrics. Exact Picard parity would need per-position GC (about 3 GB) or the reference in memory.
  - **Coverage profile:** the mean of count / median count per 1 Mb window, for the HTML plot. The JSON holds only this resolution, since 2.9 million bins is too large for it.

### Targeted mode (v0.3)

`--targets capture.bed` turns it on. Everything above still applies, except where this section says otherwise. The definitions follow Picard CollectHsMetrics where Picard has an equivalent, read from Picard master and htsjdk 5.0.0 source on 3 November 2026. The one BED serves as both Picard's bait and target intervals.

- **Intervals:**
  - BED intervals on analysis contigs only; intervals on other contigs are dropped with a warning, and an interval past a contig end is an input error.
  - `--target-padding` (default 0) widens each interval on both sides, clamped to the contig.
  - Intervals are then merged where they overlap or touch, as Picard merges overlapping and abutting intervals; Picard has no padding.
  - Merged targets take the names of their parts joined with `|`, as Picard does.
- **Depth arrays:** they hold only the merged targets, as sorted segments per contig, so an exome needs a few hundred MB instead of 12.4 GB. Whole-genome mode is the same code with one segment per contig.
- **Coverage:** `coverage.filtered` and `coverage.raw` keep their definitions, but over the non-N target bases. Differences from Picard:
  - Picard counts N bases in TARGET_TERRITORY.
  - Picard includes supplementary alignments in target coverage.
  - Picard handles mate overlap by clipping the leftmost mate before the base-quality check; WarpQC counts a position once if either mate's base passes.
  - Fold-80 includes zero-depth bases in both tools.
  - Picard's COVERAGE_CAP of 200 doesn't affect these statistics.
- **Default depth thresholds:** 1, 10, 20, 30, 50, 100, 250 and 500X, unless `--depth-thresholds` is given.
- **Reads on target** (`targets.on_target_read_fraction`): primary, mapped, not QC-fail reads with at least one aligned M/=/X base in a target, over all such reads. It is reported with duplicates and without (`unique_*`). Picard has no read-level equivalent; this is the number the request asked for.
- **Bases on, near and off target**, exactly Picard's rule:
  - The counted bases are the M/=/X bases of mapped, non-secondary, not QC-fail records, duplicates and supplementary included, with no MAPQ or base-quality filter.
  - If a record's aligned span lies within `--near-distance` (default 250) of a target, its bases inside targets are *on* and **all** its other bases are *near*, even ones more than 250 bp away. Otherwise every base is *off*.
  - Reported ratios: `selected_bases_fraction` = (on + near) / aligned (PCT_SELECTED_BASES), `off_target_bases_fraction` (PCT_OFF_BAIT), `on_vs_selected` (ON_BAIT_VS_SELECTED), and `fold_enrichment` = (on / aligned) / (target span / genome size) (FOLD_ENRICHMENT). Genome size is the sum of all `@SQ` lengths, and the span includes N bases, as Picard.
- **Per target**, over merged targets:
  - mean, min and max filtered depth over the non-N bases, and the zero-depth fraction;
  - GC = G+C over the target length, N included (htsjdk `calculateGc`);
  - filtered reads (non-duplicate, MAPQ ≥ 20) with an aligned base in the target, counted once per target. Picard counts only reads with a high-quality base, after overlap clipping.
- **Target summary:**
  - **Zero-coverage targets:** merged targets with no filtered depth. The fraction is over merged targets; Picard divides by the unmerged count.
  - **`uniformity_gt_0_2_mean`:** the fraction of target bases with filtered depth > 0.2 × the mean target depth.
  - **Normalised-coverage histogram:** per-target mean / overall mean in 0.05-wide bins up to 2, with a final ≥ 2 bin.
  - **AT/GC dropout:** Picard's per-target formula. Per integer GC% bin, the share of summed filtered depth minus the share of target length (N included); negative values are summed over GC 0–50 for AT and 50–100 for GC, with bin 50 in both. Reported as fractions, where Picard prints ×100.
  - **GC curve:** for each GC% bin, the depth per target base over the overall depth per target base.
- **Uniformity section:** PMAD, CV and the 1 Mb profile are whole-genome CNV measures and stay empty (null) in targeted mode. Evenness is computed over the target territory.
- **Outputs:**
  - JSON: a `targets` section, with `targets.*` definitions added.
  - HTML: on-target rows, and the per-target GC curve and target coverage distribution in place of the bin GC curve and genome profile.
  - MultiQC: an "On target" column.
  - `--per-target` writes `<prefix>.targets.tsv`.
  - Thresholds may use `targets.*` paths; on a whole-genome run those paths fail validation (exit 2).

### Sample identity (v0.4)

These results go in the JSON `identity` section.

- **Sex check:**
  - x_ratio and y_ratio are the filtered mean depths of chrX and chrY over the autosomal mean. In targeted mode they are taken over the X and Y targets, and there's no call without them.
  - The call is XX when x is 0.75–1.25 and y < 0.05, XY when x is 0.35–0.65 and y ≥ 0.15, and otherwise "other" (e.g. XXY, X0, mosaic). The ratios are always reported.
  - These bounds are provisional. Set them from the first production samples, like the QC thresholds.
  - The PARs are N in the no-ALT analysis set, so they don't affect the ratios.
- **mtDNA copy number:** 2 × filtered chrM mean / autosomal mean, for whole-genome runs only. In targeted mode the autosomal mean is a target mean, so the ratio would be meaningless.
- **Site tables:** `--fingerprint-sites` and `--contamination-sites` take a VCF (biallelic SNPs, `INFO/AF` read when present; bgzipped or plain) or a BED of 1-bp sites. The reference base always comes from the FASTA. Sites on unknown contigs, VCF records that aren't SNPs, and VCF REFs that disagree with the FASTA are skipped and counted in a warning.
- **SNP fingerprint:**
  - **Counting:** A/C/G/T counts at each site from WarpQC's filtered reads (non-duplicate, MAPQ ≥ min_mapq), using bases with BQ ≥ min_bq. A site covered by both mates is counted once, taking the higher-quality base.
  - **Genotype:** a call needs depth ≥ `--fingerprint-min-depth` (default 10). If the other alleles are < 10 % it is homozygous. If the second allele is 30–70 % and the rest < 10 % it is heterozygous. Anything else is "ambiguous". Alleles are sorted (`C/T`).
  - **The panel:** NimaGen's EasySeq panel (37 sites, 3 on chrX, BED without alleles) is in `~/Documents/refs/panels/`. chrX sites read as homozygous in XY samples.
- **Contamination:** GATK GetPileupSummaries + CalculateContamination, read from GATK master source on 3 November 2026.
  - **Counting (GetPileupSummaries):**
    - reads: primary, non-duplicate, not QC-fail, MAPQ ≥ 50, mate on the same contig or unmapped;
    - no base-quality minimum, and both mates of an overlapping pair are counted;
    - sites: biallelic SNPs with population AF strictly in (0.01, 0.2), and only sites with at least one read.
  - **Site filter:** depth > 10, > 0.5 × median depth and < 3 × mean depth.
  - **Error rate:** 1.5 × other-allele reads / depth.
  - **Hom-alt sites:** those with posterior > 0.5 under GATK's genotype model, using its priors (1−f)², f(1−f), f(1−f), f² and allele fractions error/3, MAF, 1−MAF, 1−error, mixed with contamination c at the population frequency.
  - **Estimate:** c = (reference reads at hom-alt sites − depth × error / 3) / Σ depth × (1 − AF), with GATK's standard error (its error function and binary search).
  - **Germline simplification:** GATK segments tumours by minor-allele fraction to avoid loss-of-heterozygosity regions and runs three segment-and-refit iterations. Here the MAF is fixed at 0.5 and the genotyping contamination is one maximum-likelihood fit over [0, 0.5] (a 0.005 grid, then golden-section search; GATK uses Brent's method). GATK's fallback strategies (hom-ref and "unscrupulous" hom-ref) are not implemented. With no hom-alt sites the estimate is null.
  - **Resource:** GATK's `small_exac_common_3.hg38.vcf.gz` is in `~/Documents/refs/gatk/`. 33,779 of its 59,295 SNPs fall in the AF window, which at 30× should give a few hundred hom-alt sites.

### Long-read mode (v0.5)

`--long-reads` turns it on. The input is a BAM path or a BAM on stdin, with no index.

- **Input:**
  - Any record order. A long read has no mate, so each record is handled on its own; `SO:coordinate` is accepted and nothing is grouped by read name.
  - Aligned or not is read from the header: a BAM without reference sequences is unaligned, gets the `long_reads` section only, and needs no `--reference`. For an aligned BAM the binary reference list must match the FASTA by name and length.
  - Truncation is an input error (exit 2): a stream ending inside a BGZF block or a record, or without the 28-byte BGZF end-of-file block. htslib only warns about a missing end-of-file block; WarpQC fails, as it does for a truncated SAM stream.
  - CIGARs with more than 65,535 operations are read from the `CG` tag (SAM spec 4.2.2).
  - SAM and CRAM are refused with a pointer to `samtools view -b`.
- **Record roles:**
  - Primary records give the read-level numbers and the alignment stats; a primary record is one read and one template.
  - Primary and supplementary records add depth, target bases and pileup counts. A reference position covered by both a primary and a supplementary record of one read counts twice, as in mosdepth.
  - Secondary records are only counted.
- **Read length:** SEQ length of primary records. Counted exactly (densely below 100 kb, sparsely above), so mean, median, N50, N90, min and max are exact. N50 is the length L such that reads of at least L hold half the bases. The JSON histogram has 500 bp bins with reads and bases per bin.
- **Read quality:** −10 log10 of the mean per-base error probability from QUAL, the convention of dorado and NanoPlot. It is binned at 0.1, so the median is exact to 0.1. Also the fraction of reads at mean quality ≥ 7, 10, 15, 20 and 30, the fraction of bases at ≥ Q10, Q20 and Q30, and `mean_base_q` over all bases. Reads without QUAL are left out. The basecaller's `qs` tag is not used.
- **Identity** (aligned input): gap-compressed, per primary mapped record: matches / (matches + mismatches + insertion events + deletion events), with mismatches = NM − inserted − deleted bases. Without NM, a CIGAR that uses `=`/`X` gives the mismatches; a CIGAR with `M` and no NM is not scored. Median from 0.001-wide bins; `mean` is summed matches over summed columns.
- **Duplicates:** not detected. Records with the duplicate flag (e.g. from pbmarkdup) are left out of filtered depth and counted in `long_reads.duplicate_flagged_reads`.
- **Coverage:** as for short reads, with these differences:
  - supplementary records count;
  - `--min-bq` defaults to 0, so there is no base-quality filter; ONT qualities are too low for a Q20 cut to be the convention. `--min-bq N` applies one;
  - raw depth matches mosdepth's default mode with `-F 772`.
- **Uniformity:** the value of a bin is its summed filtered depth, not its read starts; a 1 kb bin holds about two long-read starts at 30×. Neighbouring bins share reads, so adjacent differences are small and PMAD is far below short-read values. It is not comparable with short-read PMAD or with DRAGEN.
- **Targets and identity:** `--targets`, the sex check, mtDNA copy number, the fingerprint and the contamination estimate work as for short reads. The fingerprint and contamination rules are unchanged apart from there being no mate; they have not been checked on long-read data.
- **Null sections:** `duplicates` and `insert_size` are null and `per_lane` is empty. For an unaligned BAM `alignment` and `coverage` are null too. A threshold on a null section fails validation before any record is read.

**How it stays fast**

- BGZF blocks are inflated on a thread pool (noodles' multithreaded reader, libdeflate). The reader thread only copies the inflated bytes into blocks of about 4 MB that end on a record boundary.
- Workers decode BAM records directly. Bases are unpacked only when a pileup or a base-quality filter needs them; GC content is counted from the packed bases.
- Depth goes into difference arrays (`AtomicI32`): +1 where a run of aligned bases starts and −1 after it ends, two updates per CIGAR match block instead of one per base. A two-pass parallel prefix sum at end of stream turns them into the same `u16` depth arrays the short-read path fills, so the sweep and everything after it are shared. Saturation at 65,535 is applied in that step and counted as `capped`.
- With a base-quality filter, filtered depth gets one run per stretch of passing bases.
- **Memory:** 4 bytes per analysis base per array while reading, then 2 bytes per base for the final arrays; the peak is one difference array pair plus one final array, about 31 GB for a human genome (19 GB with `--no-raw`). No duplicate table.
- **Measured** (9 December 2026, 4 cores, synthetic coordinate-sorted BAM, 4.7 Gb in 267,000 reads, 4.5 GB file): 10 s wall and 26 s CPU aligned, 8 s wall unaligned. The single reader thread limits throughput to a few GB of inflated bytes per second.

## Outputs

Each run writes `<prefix>.qc.json`. The HTML (`--html`) and MultiQC (`--multiqc`) files are opt-in, a decision made on 25 October 2026 so that the default output is the JSON alone. The JSON is the source of truth; the HTML and MultiQC files are rendered from it, at run time or later with `warpqc render`, which writes both unless `--html` or `--multiqc` picks one.

**`<prefix>.qc.json`** — a versioned schema, with fractions as 0–1 floats, not percentages:

```json
{
  "schema_version": "1.0",
  "tool": {"name": "warpqc", "version": "0.1.0", "command": "..."},
  "sample": "S01",
  "inputs": {"reference": "GRCh38.fa", "reference_md5": "...", "lanes": ["22XYZLT3:1", "22XYZLT3:2"]},
  "parameters": {"min_mapq": 20, "min_bq": 20, "optical_distance": 2500, "bin_size": 1000},
  "definitions": {"duplicates.fragments": "fragment-vs-fragment only"},
  "alignment": {...},
  "insert_size": {"median": 0, "mad": 0, "mean": 0, "sd": 0, "histogram": [...]},
  "duplicates": {"rate": 0, "optical_rate": 0, "cross_lane_fraction": 0, "est_library_size": 0},
  "coverage": {"filtered": {"mean": 0, "pct_ge": {"5": 0, "10": 0}}, "raw": {...}, "per_contig": {...}},
  "uniformity": {"pmad": 0, "pmad_gc": 0, "cv": 0, "evenness": 0, "fold80": 0, "gc_curve": [...]},
  "per_lane": {"22XYZLT3:1": {...}},
  "qc_status": {"overall": "pass", "checks": [{"metric": "coverage.filtered.mean", "value": 0, "status": "pass"}]}
}
```

**`<prefix>.qc.html`** — a single self-contained file with no external requests:

- A summary table at the top with pass/warn/fail badges from the thresholds.
- A plot for each of: insert size distribution, cumulative coverage (% bases ≥ X), depth histogram, per-contig mean depth, GC-bias curve, and the binned-coverage profile along the genome. Plus a per-lane table.
- Plots are inline SVG generated in Rust. Short axis labels and a legend only: no chart titles and no in-plot annotations.
- The full JSON is embedded in a `<script type="application/json">` tag, so the HTML alone is enough to re-extract every number. `<` is written as `\u003c` there, so no sample name can close the element.
- **As built:**
  - No JavaScript. Bars and GC points carry SVG `<title>` tooltips.
  - Light and dark themes come from CSS variables, and the per-lane rows add the FR insert median and mismatch rate.
  - chrM is left out of the per-contig plot, because its depth would flatten every other bar; its mean depth is in the summary table.
  - Threshold rules are shown in the unit of the value beside them, e.g. "warn above 8.00 %".
  - **Look (13 December 2026):** styled after the aquarium, in space. A header band with the logo and wordmark (inline SVG), the sample name and the QC verdict; up to six stat tiles for the numbers to read first; a status is always an icon and a word, never colour alone. Stars, reads at warp and a ship move in the header by CSS only: still under `prefers-reduced-motion` and hidden in print. The page is still one file with no scripts, images or external requests.

**`<prefix>.general_mqc.json`, `<prefix>.insert_mqc.json`, `<prefix>.coverage_mqc.json`** — MultiQC custom content. MultiQC reads one section per custom-content file, so this is three files rather than one `_mqc.json`:
- a general-stats row: mean coverage, % ≥ 30×, duplicate rate, median insert, GC-corrected PMAD and the QC status;
- line graphs for insert size and cumulative coverage.

Percentages are shown as percentages there (MultiQC convention). MultiQC over a run directory then gives the cross-sample view. CI checks these files against the real MultiQC.

**Thresholds** — an optional `--thresholds qc.yaml` sets warn and fail bounds per JSON path:

```yaml
coverage.filtered.mean: {fail_below: 25, warn_below: 30}
coverage.filtered.pct_ge.20: {fail_below: 0.90, warn_below: 0.95}
duplicates.rate: {warn_above: 0.10, fail_above: 0.20}
uniformity.pmad_gc: {warn_above: 0.25, fail_above: 0.40}
```

The numbers above are placeholders. Real bounds should be set from the first 20–30 production samples.

How the bounds are applied:
- A value equal to a bound passes.
- A path is dot-separated JSON object keys. Every path except `per_lane.*` is checked against a skeleton report before any input is read, so a typo fails the run at once with exit 2.
- An unknown bound name is an error, and so is a path to a non-numeric value.
- A metric that comes out null gets status "missing", which counts as warn.
- `qc_status.overall` is the worst check: fail, then warn, then pass. Without thresholds it is "not_evaluated".

**Schema 1.1** adds `uniformity`, a real `qc_status` and the two per-lane fields; **schema 1.2** adds `targets`; **schema 1.3** adds `identity`; **schema 1.4** adds `long_reads` and lets `alignment`, `insert_size`, `duplicates` and `coverage` be null. `render` reads all 1.x reports. Floats round-trip exactly (serde_json `float_roundtrip`), so re-rendering never changes a number.

**Exit codes**

- **0:** report written, whatever the QC status. In v0.1 there are no thresholds, so `qc_status.overall` is `"not_evaluated"`.
- **2:** input error: bad header, coordinate-sorted input, or a reference mismatch.
- **3:** I/O or resource error.

Failing QC never makes the job fail. The pipeline reads `qc_status.overall` instead.

## CLI and Snakemake integration

One Snakemake rule per sample: minibwa reads every lane's FASTQs and pipes SAM into WarpQC. Nothing is written but the reports.

**CLI**

```
warpqc run \
  --sample S01 \
  --reference GRCh38_no_alt.fa \
  --ref-cache GRCh38_no_alt.warpqc \
  --threads 16 \
  --thresholds qc.yaml \
  [--contigs chr1,...,chrM] [--exclude-bed lowmap.bed] [--bin-size 1000] \
  [--min-mapq 20] [--min-bq 20] [--optical-distance 2500] [--no-raw] \
  [--html] [--multiqc] \
  [--targets capture.bed] [--target-padding 0] [--near-distance 250] [--per-target] \
  --out results/S01/S01 \
  -                        # SAM on stdin, or a SAM/BAM path

warpqc run --long-reads --sample S01 [--reference GRCh38_no_alt.fa] --out results/S01/S01 S01.bam   # long reads: BAM in any order; no reference for an unaligned BAM

warpqc prepare-ref --reference GRCh38_no_alt.fa --out GRCh38_no_alt.warpqc
warpqc render --json S01.qc.json [--html] [--multiqc] [--thresholds qc.yaml] [--out S01]   # render HTML and/or MultiQC (both by default); with --thresholds, re-evaluate qc_status and rewrite the JSON
```

**Snakemake rule (sketch)**

```python
rule align_qc:
    input:
        r1=lambda w: sorted(lanes_r1(w.sample)),
        r2=lambda w: sorted(lanes_r2(w.sample)),
        idx="ref/GRCh38_no_alt.fa.mbw",
        cache="ref/GRCh38_no_alt.warpqc",
    output:
        json="qc/{sample}/{sample}.qc.json",
        html="qc/{sample}/{sample}.qc.html",  # needs --html
        mqc=multiext("qc/{sample}/{sample}", ".general_mqc.json", ".insert_mqc.json", ".coverage_mqc.json"),  # needs --multiqc
    threads: 64
    resources: mem_mb=64000, runtime=180
    shell:
        "set -o pipefail; "
        "minibwa map -t {threads} ref/GRCh38_no_alt.fa "
        "  <(cat {input.r1}) <(cat {input.r2}) "
        "| warpqc run --sample {wildcards.sample} --reference ref/GRCh38_no_alt.fa "
        "    --ref-cache {input.cache} --threads 8 --html --multiqc "
        "    --out qc/{wildcards.sample}/{wildcards.sample} -"
```

**Notes for the rule**

- R1 and R2 lane lists must be sorted identically, so pairs stay in step. Concatenated `.fastq.gz` files are valid multi-member gzip, so `cat` is enough.
- minibwa doesn't handle ALT contigs, so the reference must be a no-ALT analysis set ([minibwa README](https://github.com/lh3/minibwa)). The same FASTA is passed to WarpQC.
- Most threads go to minibwa. WarpQC's 8 threads are for SAM parsing and accumulator updates, and it should keep up with minibwa's output rate.
- `set -o pipefail` makes the job fail if minibwa fails, instead of leaving a report built from a truncated stream. WarpQC also checks that the template count matches the FASTQ read count when `--expect-reads` is given.
- The memory budget is about 25 GB for WarpQC (see Architecture) plus minibwa's index. The figures in the sketch are a starting point; record the real values from the first runs.

## Rust implementation notes

The hot path is parsing SAM text and updating three shared structures: two depth arrays and the duplicate table. Everything else is per-thread histograms merged at the end.

**Crates**

| Need | Crate | Why |
| --- | --- | --- |
| SAM text parsing | hand-rolled on `memchr` | Zero-copy field splitting; a general SAM library would allocate per record |
| BAM input (test path), FASTA + `.fai` | `noodles` (bam, bgzf, fasta) | Pure Rust, no htslib build dependency |
| CLI | `clap` (derive) |  |
| Threads and channels | `crossbeam-channel`, `std::thread` | Fixed pipeline of reader → workers; `rayon` only for the final sweep |
| Duplicate table | `hashbrown` + `parking_lot::Mutex`, 256 shards | Shard picked by signature hash; low contention |
| JSON, YAML | `serde`, `serde_json`, `serde_yaml` |  |
| HTML | `askama` templates + hand-written SVG | No JS charting library, nothing fetched at view time |
| Allocator | `mimalloc` | Many short-lived per-batch buffers |

**Module layout**

```
src/
  main.rs            CLI: run, prepare-ref, render
  input/sam.rs       block reader: splits stdin into ~4 MB blocks ending on a template boundary
  input/bam.rs       BAM reader for tests and file input
  input/bamraw.rs    long-read mode: parallel BGZF, record-aligned blocks, direct BAM decoding
  metrics/long.rs    long-read mode: per-record metrics, difference arrays, read length/quality/identity
  input/group.rs     template grouping, order validation
  record.rs          borrowed light record: flag, tid, pos, mapq, cigar, qual, tlen, NM, read-name fields
  reference.rs       non-N bitmask, contig set, per-bin GC; .warpqc cache read/write
  metrics/align.rs   flagstat, MAPQ, clipping, mismatch, chimeras
  metrics/insert.rs  insert-size histogram and stats
  metrics/dups.rs    signature packing, sharded table, fragment table
  metrics/optical.rs single-linkage clustering per group
  metrics/coverage.rs depth arrays, overlap handling, exclusion counters
  metrics/bins.rs    read-start bin counts (v0.2)
  summary/hist.rs    htsjdk-compatible histogram statistics
  summary/*.rs       final sweep: depth histogram, PMAD, GC curve, evenness, library size
  pipeline.rs        reader thread, workers, merge, report assembly
  report/{json,html,svg,multiqc,thresholds}.rs
```

**Concurrency model**

- One reader thread cuts stdin into blocks that never split a template, and sends them to N worker threads.
- Each worker handles whole templates. It updates its own thread-local histograms (alignment, insert size, bins, per lane).
- To decide duplicate status, the worker inserts the pair's signature into the duplicate-table shard. The insert returns "first seen" or "duplicate".
- Only first-seen pairs add to the filtered depth array and the insert-size histogram. The raw array is updated for every pair.
- Depth arrays are `[AtomicU16]`, saturating at 65,535 through a relaxed compare-exchange loop (`fetch_update` with `checked_add`). A check followed by a `fetch_add` can wrap to 0 when threads race. Reads spread across the genome, so contention is negligible.
- At end of stream, the thread-local accumulators are merged, then `rayon` sweeps the arrays per contig for the histogram, bins and GC.

**Duplicate table encoding**

- **Key:** packed into a `u128`. Each end gets 16 bits of contig index (decoy-containing references have thousands of contigs), 32 bits of unclipped 5′ position and 1 strand bit; library takes 8 bits. That is 106 bits, with no hashing collisions possible.
- **Value:** the first member's (lane u8, flags u8, tile u16, x u32, y u32): 12 bytes. The flags hold the R1-orientation bit for optical detection and "has a location". The key is stored as `[u32; 4]`, so a table slot is 28 bytes plus one control byte. No count is stored; counts come from the per-thread counters and the side list.
- **Further members:** the second and later members go into an append-only `(key, member)` list per shard (28 bytes each). At end of stream that list is sorted by key, and each group is assembled from it plus the first member in the table.
- **Optical clustering:** runs at end of stream over those groups only.
- **Shard choice:** bits 40–47 of the hash, which hashbrown uses neither for the bucket index nor for its 7-bit tag.

**Memory budget at 30× (estimate, to be measured)**

| Structure | Size |
| --- | --- |
| Filtered depth array (u16 × 3.1 Gb) | 6.2 GB |
| Raw depth array (`--no-raw` drops it) | 6.2 GB |
| Duplicate table, about 310 M pairs × 29 B per slot ÷ load factor (0.44–0.87) | \~10–20 GB |
| Side list of duplicate members, 28 B each (\~31 M at 10% duplicates) | \~0.9 GB |
| Non-N bitmask + bins + GC | \~0.5 GB |
| **Total** | **\~24–34 GB** |

The duplicate table grows linearly with depth, to roughly 20–40 GB at 60×. hashbrown's power-of-two bucket counts set where in the range a sample lands; `--expect-reads` reserves capacity up front, which avoids the transient copy during growth but not the load-factor spread. These are estimates to replace with measured RSS.

**Performance targets**

- Parse at least 300 MB/s of SAM on 8 worker threads, so WarpQC is never the slower end of the pipe.
- Total wall time should be minibwa's runtime plus under 2 minutes for the final sweep and rendering.
- Peak RSS stays within the budget above.

**Build and deploy:** a static `x86_64-unknown-linux-musl` release binary. Ship it in an Apptainer image together with a pinned minibwa, pinned by digest, the same way Theseus does.

## Testing and validation

Correctness is shown in three layers: synthetic unit fixtures, a small golden dataset, and full-genome concordance against Picard, mosdepth and DRAGEN. The acceptance bounds below are proposals to confirm before the build.

**Unit fixtures (hand-written SAM, a few records each)**

- [x] Overlapping mates: an overlap is counted once; a base failing BQ in one mate is still counted from the other.
- [x] Duplicates where the reverse read carries trailing soft clips, so the alignment ends differ but the unclipped 5′ ends match. They must group together.
- [x] Mate order invariance: the same pair with R1 and R2 swapped gives the same signature (property test with `proptest`).
- [x] Optical chain: A–B and B–C within the distance but A–C not, giving one cluster of 3 and 2 optical duplicates. A second lane carries a copy, which must count as a cross-lane duplicate.
- [x] Fragment duplicates; supplementary and secondary records excluded from coverage and duplicates.
- [x] Depth saturation at 65,535; N-masked positions excluded from the denominator.
- [ ] (v0.2) PMAD: no difference across a contig boundary; zero-count bins dropped; a hand-computed vector matches exactly.
- [x] Input errors: `SO:coordinate` header, a reappearing read name, `@SQ` mismatch against the reference, unparseable read names (warning, run continues).

**Golden dataset**

- HG002 reads from two lanes, restricted to chr20 (about 2 GB of FASTQ), aligned with the pinned minibwa.
- The expected JSON is committed; CI fails on any change outside stated float tolerances.

**Full-genome concordance (one PCR-free GIAB sample, then 10 production samples)**

The reference run takes the same minibwa output, merges it, coordinate-sorts it and runs the classic tools on it. The PMAD comparison uses DRAGEN 4.5 on the same FASTQ.

Settings the reference run needs so that it measures the same things:
- **Read groups:** one per lane (minibwa runs once for all lanes, so add RGs by lane). Picard compares tiles only within a read group, and tile numbers repeat across lanes.
- **Picard version:** ≥ 3.5.0 (htsjdk ≥ 5.0.0), for the pair-orientation rule (see Insert size).
- **MarkDuplicates first:** CollectInsertSizeMetrics and CollectWgsMetrics must run on its output.
- **Restrict to analysis contigs:** CollectWgsMetrics with `INTERVALS` set to the analysis contigs, otherwise its territory includes decoys and unplaced contigs.
- **Match WarpQC's read selection:** `COUNT_UNPAIRED=true`. Supplementary reads still differ (Picard keeps them), and the gap should be measured.
- **mosdepth for raw depth:** `-F 2820 -Q 0`, default mode, not `--fast-mode`.

| WarpQC metric | Compared against | Proposed acceptance |
| --- | --- | --- |
| Duplicate rate | Picard MarkDuplicates PERCENT\_DUPLICATION | within ±0.2 percentage points |
| Optical duplicates | Picard (OPTICAL\_DUPLICATE\_PIXEL\_DISTANCE=2500) | within ±5% relative |
| Estimated library size | Picard ESTIMATED\_LIBRARY\_SIZE | within ±5% relative |
| Filtered mean coverage | Picard CollectWgsMetrics MEAN\_COVERAGE | within ±1% (Picard caps at 250×) |
| % bases ≥ 5…100× | Picard PCT\_xX | within ±0.5 percentage points |
| Raw mean coverage | mosdepth (MAPQ 0, duplicates kept) | within ±0.5% |
| Insert median; mean and SD | Picard CollectInsertSizeMetrics | median exact; mean and SD within ±1% |
| PMAD (GC-corrected) | DRAGEN `cnv_metrics` PMAD, 10 samples | Spearman ρ ≥ 0.9, and the linear fit reported |

**Targeted-mode concordance (one WES sample, then a panel)**

Run on the same minibwa output, merged, coordinate-sorted and with duplicates marked by MarkDuplicates.

| WarpQC metric | Compared against | Proposed acceptance |
| --- | --- | --- |
| `targets.selected_bases_fraction`, `off_target_bases_fraction`, `fold_enrichment` | Picard ≥ 3.5.0 CollectHsMetrics, the BED as both BAIT_INTERVALS and TARGET_INTERVALS, `--target-padding 0` | within ±0.1 percentage points / ±1 % relative (same rule, so near-exact) |
| Filtered mean target coverage, PCT_TARGET_BASES_xX | MEAN_TARGET_COVERAGE, PCT_TARGET_BASES_xX | within ±1 % / ±0.5 pp; residual from N bases, supplementary records and overlap handling |
| `at_dropout`, `gc_dropout` (×100) | AT_DROPOUT, GC_DROPOUT (REFERENCE_SEQUENCE given) | within ±0.5 points |
| `zero_coverage_target_fraction` | ZERO_CVG_TARGETS_PCT | only comparable when the BED has no overlapping intervals |

**Robustness and performance**

- [ ] Kill minibwa mid-stream: the job must fail, with no report written. If the stream stops cleanly between records, WarpQC sees a normal EOF, so this is guaranteed by `set -o pipefail` plus Snakemake deleting the outputs of failed jobs, not by WarpQC alone. WarpQC's share: write to a temporary file and rename at the end; exit 2 on a partial last line or an incomplete last template; and exit 2 on an `--expect-reads` mismatch. The rule should always pass `--expect-reads`, taken from the bcl-convert demultiplexing stats.
- [ ] A 30× sample on a worker node: record wall time and peak RSS for minibwa alone and for minibwa piped into WarpQC. Use them to set the rule's SLURM defaults.
- [ ] A 60× sample, to check that duplicate-table memory scales as estimated.

## Roadmap and open items

v0.1 is the scope of the first Claude Code handoff. Each later version was meant to start only after the gate before it passed; v0.2 and v0.3 were built before Gate 1 at the user's request, so Gate 1 also covers them.

1. **v0.1 Core engine** (this handoff): streaming reader and grouping; alignment stats and insert size; duplicates incl. optical; depth arrays; JSON output.
    - **Gate 1:** unit fixtures and golden tests pass; Picard/mosdepth concordance within the bounds above.
2. **v0.2 Report and PMAD:** bins, PMAD raw and GC-corrected; HTML report and MultiQC output; thresholds YAML; per-lane tables. *(Built 25 October 2026; Gate 1 concordance still to be run.)*
    - **Gate 2:** PMAD calibrated against DRAGEN; SLURM defaults recorded from real runs.
3. **v0.3 Targeted mode:** `--targets` BED; on-target reads and Picard-style on/near/off bases; coverage over the targets; per-target statistics, AT/GC dropout and the per-target TSV. *(Built 3 November 2026.)*
    - **Gate 3:** the targeted-mode concordance above, on one WES sample and one panel.
4. **v0.4 Sample identity:** sex check, mtDNA copy number, SNP fingerprint (NimaGen EasySeq panel), contamination estimate (GATK method). *(Built 3 November 2026.)*
    - **Gate 4:**
      - fingerprint genotypes match NimaGen's wet-lab calls on the first samples;
      - contamination is recovered within its standard error on in-silico mixtures (e.g. HG002 reads spiked with 1, 2 and 5 % HG001 reads);
      - the sex-call bounds are set from the first production samples.

5. **v0.5 Long-read mode:** `--long-reads` on an aligned or unaligned BAM in any order; read length, quality and identity; depth through difference arrays. *(Built 9 December 2026.)*
    - **Gate 5:**
      - read length, N50 and read quality agree with NanoPlot or cramino on one ONT and one HiFi sample;
      - raw depth agrees with mosdepth `-F 772` within ±0.5 %;
      - wall time and peak RSS recorded for a 30× ONT BAM with methylation tags.

**Open items**

- [ ] Long reads: decide whether PMAD on bin depth is worth keeping, or needs larger bins and read starts.
- [ ] Long reads: check the fingerprint and contamination estimates on ONT data (error rates are higher than the short-read rules assume).
- [ ] The static musl build with libdeflate (a C dependency, like mimalloc) has to pass in CI; it was not built locally.

- [ ] Confirm the proposed acceptance bounds in Testing and validation.
- [ ] Choose the reference build: GRCh38 no-ALT analysis set, with or without the hs38d1 decoys. minibwa needs no-ALT.
- [ ] Choose the `--exclude-bed` for PMAD bins (ENCODE blacklist, a mappability track, or both).
- [ ] Decide whether fragment duplicates should also match pair ends (full Picard parity) in v0.2.
- [ ] Measure the filtered-coverage gap from excluding supplementary records (Picard CollectWgsMetrics keeps them) on the golden and concordance runs; decide whether to keep the exclusion.
- [ ] Golden dataset: HG002 Illumina reads for chr20 and a pinned minibwa are not on the analysis machine yet; the expected JSON can't be committed until they are.
- [ ] Set real QC thresholds from the first 20–30 production samples.
- [x] Contamination method for v0.4: GATK CalculateContamination, germline simplification (3 November 2026).
- [ ] Calibrate the sex-call bounds and the fingerprint genotype fractions on the first production samples.
- [x] Name settled on 25 October 2026: WarpQC (`warpqc` on the command line).
