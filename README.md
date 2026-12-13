# WarpQC - Quality control at warp speed

WarpQC computes sequencing QC for whole genomes, exomes and targeted panels in
one streaming pass over aligner output. It reads name-grouped SAM straight from the aligner on stdin, never sorts,
indexes or writes alignments, and writes one JSON report per sample, plus an
optional self-contained HTML page and MultiQC custom content. Its job is to
replace the Picard, GATK and samtools QC steps in a FASTQ-delivery pipeline.
The name is a nod to Picard.

Long reads (ONT, PacBio) take a different route: `--long-reads` reads a BAM
file, coordinate-sorted or not, aligned or unaligned, instead of an aligner
stream. See [Long reads](#long-reads-ont-pacbio).

This is **v0.5.1**. It covers:
- alignment stats, insert size, and duplicates (including optical and cross-lane);
- filtered and raw per-base depth;
- uniformity: PMAD raw and GC-corrected (DRAGEN definition), CV, evenness, the
  GC-bias curve and a 1 Mb coverage profile;
- QC thresholds, the HTML report, MultiQC output and `warpqc render`;
- **targeted mode** for exomes and panels (`--targets`): reads and bases on
  target, coverage over the targets, per-target statistics;
- **sample identity:** sex check, mtDNA copy number, a SNP fingerprint for
  sample tracking (e.g. the NimaGen EasySeq panel) and a contamination
  estimate (GATK CalculateContamination method);
- **long reads:** read length (N50), read quality, identity and yield from an
  aligned or unaligned BAM, with the coverage, uniformity, targeted and
  identity metrics above on an aligned one.
[SPEC.md](SPEC.md) is the design document and states every metric definition.

## How it works

```mermaid
flowchart TD
    REF[("Reference FASTA<br/>or .warpqc cache")]
    ALN["minibwa map<br/>all lanes, one run"] -->|"SAM on stdin, aligner order"| RD

    subgraph PASS["Streaming pass"]
        RD["Reader thread<br/>cuts ~4 MB blocks on template boundaries<br/>checks order, completeness, truncation"]
        RD -->|"bounded channel"| WK["Workers × N<br/>group records by read name,<br/>one template at a time"]
        WK <-->|"signature: first seen?"| DT
        WK -->|"filtered: first-seen, MAPQ ≥ 20, BQ ≥ 20<br/>raw: all primary bases"| DA
        WK --> TL["Thread-local stats<br/>alignment, MAPQ, insert size,<br/>PMAD bins, SNP allele counts, per lane"]
        DT[("Shared duplicate table<br/>256 sharded hash tables")]
        DA[("Shared depth arrays<br/>filtered + raw, atomic u16 per base")]
    end

    subgraph END["End of stream"]
        OP["Optical clustering and<br/>per-lane attribution, per duplicate group"]
        SW["Depth sweep<br/>histogram, % ≥ X, fold-80, evenness"]
        UN["PMAD raw + GC-corrected,<br/>GC curve, 1 Mb profile"]
        MG["Merge thread-local stats;<br/>sex, mtDNA, fingerprint, contamination"]
        AS["Assemble report<br/>qc_status from<br/>--thresholds, if given"]
    end

    DT --> OP
    DA --> SW
    TL --> UN
    TL --> MG
    REF -.->|"N mask"| SW
    REF -.->|"GC per bin"| UN
    OP & SW & UN & MG --> AS
    AS --> JS["prefix.qc.json"]
    JS -->|"--html, or warpqc render later"| HT["prefix.qc.html"]
    JS -->|"--multiqc, or warpqc render later"| MQ["prefix.*_mqc.json"]
```

- **The reader thread** cuts the stream into blocks that never split a template.
  It is also where aligner order is checked: coordinate-sorted input, a read name
  that reappears, missing mates and truncation all stop the run with exit 2.
- **Each worker handles whole templates**, so a pair's signature, mate overlap
  and insert size are known without seeing any other record. Only facts that span
  pairs go through shared state:
  - the duplicate table answers "first time this signature is seen?";
  - the depth arrays take atomic per-base increments.
- **Only first-seen pairs** add to filtered depth, insert size and the PMAD bins.
  Raw depth counts every primary base, duplicates included.
- **At end of stream**, one parallel sweep turns the accumulators into summary
  numbers. The JSON is the source of truth, and the HTML and MultiQC files are
  rendered from it, at run time or later.

## Install

Static Linux x86_64 binaries are attached to each
[GitHub release](https://github.com/martinandclaude/warpqc/releases):

```bash
curl -LO https://github.com/martinandclaude/warpqc/releases/download/v0.5.1/warpqc-v0.5.1-x86_64-unknown-linux-musl.tar.gz
```

Every push to `main` also builds the static binary as a CI artifact.

To build from source:

```bash
cargo build --release
```

## Usage

Prepare the reference cache once per FASTA (it needs a `.fai` next to it):

```bash
warpqc prepare-ref --reference GRCh38_no_alt.fa --out GRCh38_no_alt.warpqc  # --bin-size 1000
```

Pipe the aligner straight in:

```bash
set -o pipefail
minibwa map -t 56 GRCh38_no_alt.fa <(cat S01_L*_R1.fastq.gz) <(cat S01_L*_R2.fastq.gz) \
  | warpqc run --sample S01 --reference GRCh38_no_alt.fa \
      --ref-cache GRCh38_no_alt.warpqc --threads 8 \
      --expect-reads 412345678 --out results/S01/S01 -
```

By default this writes only `results/S01/S01.qc.json`. Add `--html` for
`S01.qc.html` and `--multiqc` for the MultiQC files; either can also be made later
from the JSON with `warpqc render`. A SAM or BAM path can be given instead of
`-`, which is useful for tests.

| Option | Default | Meaning |
| --- | --- | --- |
| `--contigs` | chr1–22, X, Y, M | Analysis contigs: a comma list or a file with one per line |
| `--min-mapq` / `--min-bq` | 20 / 20 | Filters for filtered depth (`--min-bq` defaults to 0 with `--long-reads`) |
| `--optical-distance` | 2500 | Optical duplicate distance in pixels, per axis (Picard) |
| `--depth-thresholds` | 1,5,10,15,20,30,50,100 | Thresholds for `pct_ge` |
| `--no-raw` | off | Skip the raw depth array (saves 2 bytes per analysis base) |
| `--expect-reads` | none | Expected read pairs. A mismatch fails the run. Also pre-sizes the duplicate table |
| `--library` | sample name | Library name in the report |
| `--html` | off | Also write `<prefix>.qc.html` |
| `--multiqc` | off | Also write the three MultiQC custom-content files |
| `--thresholds` | none | YAML of warn/fail bounds per JSON path; sets `qc_status` (see below) |
| `--bin-size` | 1000 | Bin size for PMAD and the GC curve; match `prepare-ref --bin-size` |
| `--exclude-bed` | none | Regions whose bins are left out of PMAD (blacklist, low mappability) |

### Thresholds

```yaml
coverage.filtered.mean: {fail_below: 25, warn_below: 30}
coverage.filtered.pct_ge.20: {fail_below: 0.90, warn_below: 0.95}
duplicates.rate: {warn_above: 0.10, fail_above: 0.20}
uniformity.pmad_gc: {warn_above: 0.25, fail_above: 0.40}
```

How thresholds are applied:
- Keys are dot-separated paths into the JSON, and values are in JSON units (fractions, not percentages).
- Paths are checked before any input is read, so a typo fails at once with exit 2.
- A metric that comes out null counts as a warning.
- Failing QC never changes the exit code; read `qc_status.overall` (pass, warn or fail).

### Re-rendering

```bash
warpqc render --json results/S01/S01.qc.json --thresholds qc.yaml
```

This rebuilds the HTML and MultiQC files from the JSON (both by default;
`--html` or `--multiqc` picks one). With `--thresholds` it
also re-evaluates `qc_status` and rewrites the JSON, so thresholds set after the
first production samples can be applied to them without re-aligning.

### Sample identity

```bash
warpqc run … \
  --fingerprint-sites NimaGenEasySeq_hg38.bed \
  --contamination-sites small_exac_common_3.hg38.vcf.gz -
```

| Option | Default | Meaning |
| --- | --- | --- |
| `--fingerprint-sites` | none | SNP panel: BED of 1-bp sites (no alleles needed) or VCF |
| `--fingerprint-min-depth` | 10 | Minimum depth for a fingerprint genotype |
| `--contamination-sites` | none | Common SNPs with population AF (VCF, plain or bgzipped) |

The `identity` section of the JSON holds four results:
- **Sex check** (always computed): the ratios of chrX and chrY depth to autosomal
  depth, and a call of XX, XY or other.
  - The bounds are provisional: XX needs X/A 0.75–1.25 and Y/A < 0.05; XY needs
    X/A 0.35–0.65 and Y/A ≥ 0.15.
  - In targeted mode it uses the X and Y targets, and there's no call without Y
    targets.
- **mtDNA copy number** (whole genome only): 2 × chrM depth / autosomal depth.
- **Fingerprint:** per site, the A/C/G/T counts from filtered reads and a
  genotype (e.g. `C/T`), `no_call` (below the minimum depth) or `ambiguous`.
  The reference base comes from the FASTA, so a BED of positions is enough.
- **Contamination:** GATK's GetPileupSummaries counting rules and its
  CalculateContamination estimate, with a standard error. It is based on
  reference reads at homozygous-alt common SNPs.
  - For germline samples the tumour copy-number segmentation is left out; SPEC.md
    describes this.
  - With GATK's `small_exac_common_3.hg38.vcf.gz`, 33,779 of its 59,295 sites fall
    in the AF window GATK uses (0.01–0.2).

### Targeted sequencing (WES, panels)

Add the capture BED. The input is the same as for WGS: aligner output on stdin.

```bash
minibwa map -t 56 GRCh38_no_alt.fa <(cat S01_L*_R1.fastq.gz) <(cat S01_L*_R2.fastq.gz) \
  | warpqc run --sample S01 --reference GRCh38_no_alt.fa --ref-cache GRCh38_no_alt.warpqc \
      --targets exome_targets.bed --threads 8 --out results/S01/S01 -
```

| Option | Default | Meaning |
| --- | --- | --- |
| `--targets` | none | BED of target intervals; turns on targeted mode |
| `--target-padding` | 0 | Bases added to each side of every target before merging |
| `--near-distance` | 250 | Picard's NEAR_DISTANCE for the on/near/off-target base split |
| `--per-target` | off | Also write `<prefix>.targets.tsv`, one row per merged target |

What changes in targeted mode:
- **Coverage is over the targets.** `coverage.filtered` and `coverage.raw` are
  over the non-N bases of the padded, merged targets, and the depth arrays hold
  only those bases: a few hundred MB for an exome instead of 12 GB.
  - The default depth thresholds become 1, 10, 20, 30, 50, 100, 250 and 500X.
- **A `targets` section** is added:
  - **reads on target:** the fraction of primary mapped reads with an aligned
    base in a target, with and without duplicates;
  - **Picard CollectHsMetrics-style bases:** on, near and off target, selected-
    bases fraction (PCT_SELECTED_BASES) and fold enrichment;
  - **per-target summary:** zero-coverage targets, the fraction of target bases
    above 0.2 × mean depth, AT/GC dropout per target, the GC curve and the
    spread of per-target depth.
- **No PMAD or genome profile.** Those are whole-genome measures. The HTML shows
  the per-target GC curve and the target coverage distribution instead.
- **The read-level on-target fraction is WarpQC's own.** Picard has no read-level
  equivalent; the base fractions follow Picard's rules exactly, so they can be
  checked against CollectHsMetrics. The `definitions` block in the JSON lists
  where target coverage differs from Picard.

### Long reads (ONT, PacBio)

```bash
# aligned BAM, coordinate-sorted or in any other order
warpqc run --long-reads --sample S01 --reference GRCh38_no_alt.fa \
  --ref-cache GRCh38_no_alt.warpqc --threads 16 --out results/S01/S01 S01.sorted.bam

# unaligned BAM straight from the basecaller: no reference needed
warpqc run --long-reads --sample S01 --threads 16 --out results/S01/S01 S01.ubam
```

The input is a BAM path, or `-` for a BAM on stdin; no index is used. Whether
the BAM is aligned is read from its header: without reference sequences it is
treated as unaligned.

How it differs from the short-read pass:
- **Any record order.** A long read has no mate, so each record is handled on
  its own and nothing has to be adjacent. Coordinate-sorted BAMs are fine.
- **A `long_reads` section** is added to the JSON, from the primary records:
  - reads, yield, read length mean, median, N50, N90 and a length histogram;
  - mean read quality (from the mean error probability, as dorado and NanoPlot
    report it), its median and distribution, and base-level Q10/Q20/Q30 fractions;
  - GC content, and reads carrying the duplicate flag;
  - on aligned input, the gap-compressed identity per read.
- **Coverage counts supplementary alignments**, because they are real parts of
  a long read. `--min-bq` defaults to 0, so there is no base-quality filter
  unless you set one; MAPQ ≥ 20 still applies to filtered depth.
- **Not computed:** duplicates (reads already flagged as duplicates are left
  out of filtered depth and counted), insert size, lanes and optical
  duplicates. `duplicates` and `insert_size` are null and `per_lane` is empty.
- **PMAD and the GC curve use bin depth**, not read starts: a 1 kb bin holds
  only a couple of long-read starts at 30×. Neighbouring bins share reads, so
  PMAD comes out much lower than for short reads and the two are not comparable.
- **An unaligned BAM** gives the `long_reads` section only; `alignment`,
  `coverage` and the other alignment-based sections are null.
- `--targets`, `--fingerprint-sites`, `--contamination-sites`, the sex check,
  mtDNA copy number and `--thresholds` work as for short reads on an aligned
  BAM. `--expect-reads` is the expected number of reads (primary records).
- **Output files:** the HTML shows read length and read quality in place of
  insert size, and MultiQC gets `<prefix>.readlen_mqc.json` in place of
  `.insert_mqc.json`.

**Speed.** BGZF blocks are inflated on `--threads` threads and the records are
decoded from BAM directly, with `--threads` more workers counting. Depth is
recorded as two updates per CIGAR match block and summed up at the end, instead
of one update per base. On a synthetic coordinate-sorted BAM of 4.7 Gb in
267,000 reads (4.5 GB file), a 4-core machine took 10 s for the aligned run
(26 s of CPU time) and 8 s for the unaligned one. Scaled by bases, a 30× human
genome is about 9 core-minutes; that figure is an extrapolation, not a
measurement, and real BAMs with methylation tags have more bytes per base to
inflate.

**Memory.** The depth arrays take 4 bytes per analysis base each while reading
(12.4 GB each for a human genome; `--no-raw` drops one), plus 2 bytes per base
for the final arrays, so the peak is about 31 GB for whole-genome runs, or 19 GB
with `--no-raw`. There is no duplicate table. An unaligned run needs a few tens
of MB.

## Input requirements

In long-read mode the input must be a complete BAM: a file that ends inside a
BGZF block or a record, or without the BGZF end-of-file block, fails with exit
code 2, as does an `@SQ` mismatch with the reference. The rest of this section
is about short reads.

WarpQC needs **aligner order**: all records of one read name adjacent. It fails
with exit code 2 if:
- the header says `@HD SO:coordinate`;
- a read name reappears after its records were closed;
- more than 1 % of templates are missing a primary mate;
- the stream ends mid-record or mid-template;
- `@SQ` doesn't match the reference.

Read names are parsed as Illumina `instrument:run:flowcell:lane:tile:x:y` for
lanes and optical duplicates. Names that don't parse produce a warning, and the
run continues.

## Exit codes

- **0:** report written.
- **2:** input error (bad or coordinate-sorted input, truncation, reference mismatch).
- **3:** I/O or resource error.

The report is written to a temporary file and renamed at the end, so a failed run
leaves no report behind.

## Output

Each run writes `<prefix>.qc.json`; the HTML (`--html`) and MultiQC
(`--multiqc`) files are optional. The JSON is written first and the others are
rendered from it, so `warpqc render` can produce them at any time later.

- **`<prefix>.qc.json`** (schema 1.4, which reads all 1.x reports). Fractions are 0–1 floats. Sections:
  - `alignment`, `insert_size`, `duplicates`
  - `coverage.filtered`, `coverage.raw` and `coverage.exclusions`
  - `uniformity`, `per_lane`, `qc_status`, `warnings`
  - `targets` in targeted mode (null otherwise)
  - `identity`: sex check, mtDNA copy number, fingerprint, contamination
  - `long_reads` with `--long-reads` (null otherwise); sections that don't apply to a run are null
  - a `definitions` block stating each metric's exact definition and where it differs from Picard
- **`<prefix>.qc.html`**: one self-contained page with no external requests and no JavaScript. It has:
  - a header with the sample, the QC verdict and the run's inputs, and stat tiles for the headline numbers;
  - a summary table with pass/warn/fail badges, including the identity results;
  - six plots: insert size, cumulative coverage, depth distribution, per-contig depth, GC bias and the genome profile (in targeted mode: the target coverage distribution);
  - a per-lane table, and a fingerprint table when `--fingerprint-sites` is given;
  - the full JSON embedded in `<script type="application/json" id="warpqc-report">`.
- **`<prefix>.general_mqc.json`, `.insert_mqc.json`, `.coverage_mqc.json`**:
  MultiQC custom content. These are three files because MultiQC reads one section
  per custom-content file. Running `multiqc` over a run directory gives the
  cross-sample view, with WarpQC columns in General Statistics (plus "On target"
  for targeted runs).
- **`<prefix>.targets.tsv`** (targeted mode, `--per-target`): one row per merged
  target with BED coordinates, name (merged names joined with `|`), GC, mean,
  normalised, minimum and maximum depth, the zero-depth fraction and the
  filtered read count. It is not in the JSON, so `render` cannot rebuild it.

## Memory

At 30× human WGS, expect about:
- 6.2 GB for each depth array;
- 10–20 GB for the duplicate table;
- about 0.5 GB for the reference mask.

These are estimates still to be replaced by measured values (see SPEC.md).
Long-read runs differ; see [Long reads](#long-reads-ont-pacbio). In
targeted mode the depth arrays only cover the targets (2 bytes per target base
each), so an exome needs a few hundred MB for them; the duplicate table still
scales with the number of read pairs.

## Tests

```bash
cargo test
```

The unit fixtures are hand-written SAM files in `tests/fixtures/sam/` (the
long-read ones are converted to BAM by the tests). Each one
lists its hand-derived expected values in `@CO` header lines. Every fixture is run
with 1 worker and with 4 workers on tiny blocks, and the two reports must be
identical. Some tests also cross-check against `samtools` and run the real
MultiQC on the output when they are installed (set `WARPQC_MULTIQC` to point at
MultiQC); CI installs both.

## License

Apache-2.0, see [LICENSE](LICENSE).
