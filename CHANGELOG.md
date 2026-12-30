# Changelog

All notable changes to ProleTRact are documented in this file.

## [2.3.1] - 2026-12-30

Release notes: [release-notes/v2.3.1.md](release-notes/v2.3.1.md)

### Added
- **Read view for ExpansionHunter**: the reads of `<prefix>_realigned.bam`, lined up along each allele with the sequence beside the repeat. Reads that fit both alleles, and reads with more copies than the longest allele, have their own groups. Bases that differ from the motif are marked, also where most reads show them. The view can be saved as a figure and is part of the batch export. `GET /api/vcf/reads` returns it as `pileup`.

### Changed
- The alleles of ExpansionHunter and GangSTR are drawn as numbered copies without bases, because the files have none. Before, the motif was repeated as if it were the sequence of the sample.

## [2.3.0] - 2026-12-30

Release notes: [release-notes/v2.3.0.md](release-notes/v2.3.0.md)

### Added
- **TRGT**: ProleTRact opens the VCF files of TRGT (1.0 or newer), one sample or a cohort. Interpretation, allele tracks, methylation, Sample QC, reports, export and Compare Runs work as with TandemTwister, so two genotypers can be compared at the same loci. Files without an index are sorted into ProleTRact's cache folder; the files themselves are not changed.
- **LongTR, STRdust, ATaRVa, STRkit, TREAT, vamos, Straglr and inquiSTR** (`call --vcf`): their VCF files open as these tools write them. ProleTRact says on each locus page what a file does not contain:
  - LongTR, STRdust, ATaRVa, STRkit and TREAT (`assembly`) give the bases of each allele, ATaRVa also the methylation. ProleTRact finds the motif copies, and for STRdust also the motif where the file names none.
  - vamos gives only the order of the motifs; the bases are put together from them.
  - Straglr, inquiSTR and TREAT (`reads`) give only lengths. Disease loci are "Not classified": the length alone does not say which motif an allele has.
- **Short reads: HipSTR, ExpansionHunter and GangSTR**. HipSTR gives the bases of each allele. ExpansionHunter and GangSTR give copy numbers with a confidence interval: the locus page shows the range, and warns if it covers two disease categories or if no read crosses the repeat, because the allele can then be much longer.
- **Supported tools** on the welcome page and the features page, with what each file contains.
- **Files of other tools** are refused with a message that names the supported ones. Before, they were read as if TandemTwister had written them.
- **Read view for TRGT**: from the `.spanning.bam` file next to the VCF.
- The locus page, Sample QC and the report name the genotyper and its version. The TSV report has a new last column, `caller`.

## [2.2.0] - 2026-12-29

Release notes: [release-notes/v2.2.0.md](release-notes/v2.2.0.md)

### Added
- **Read view** (Locus → Reads): the motifs and bases of every read below the allele it supports, on one scale. Also reads that end inside the repeat, and reads used for no allele. Needs TandemTwister v0.8.1 with `-rs true`. Endpoint `GET /api/vcf/reads`.
- **Alleles corrected by a model** (TandemTwister v0.8.1, ONT and CLR reads): the locus page, the read view and Sample QC show where the stutter model made two alleles one, and where the homopolymer model set the length of a run. Compare Runs names the model when it explains a difference.
- **Batch export** (Export, at the top): figures, a CSV table and HTML reports of many loci and samples in one ZIP file.
- **Figures**: every allele plot can be saved as SVG or 300 dpi PNG, sized for a journal column, a page or a slide.
- **Quick search** (⌘K or `/`): genes, diseases, positions, bookmarks and pages.
- A new welcome screen, and an illustrated [getting-started guide](docs/getting-started.md) with example data.
- Test data in `test_vcfs/tt_v0.8.1/` (real reads of HG002 and HG001).

### Changed
- **New interface**, in light and dark: one header with search, bookmarks, sessions and export, a simpler sidebar, and messages in the page instead of browser pop-ups.
- **Locus page**: verdict, sizes and threshold at the top; one size plot with gnomAD and the clinical ranges; reference and alleles on one scale, from the whole allele down to single bases.
- **Cohort page**: the tabs Locus, Outlier scan and Trios, with the same plots and motif colours as the locus page.
- Large cohorts open faster: a locus of 1,000 simulated people takes about 3 seconds instead of 17.

### Fixed
- **ProleTRact could freeze after about a thousand requests** when it was started with the `proletract` command: its log went to a pipe that was never read. All earlier versions have this problem.
- **Files from TandemTwister before v0.4.0 and from v2.0.x: sizes and structures can change.** These files list one ALT per haplotype. ProleTRact showed the reference instead when the genotype was `0`, and now shows the ALT sequence. It affects the locus and cohort pages, the interpretation, Sample QC and Compare Runs. Files from v0.4.0 on are read as before.
- Sizes in bp were one too small in files without an anchor base.
- The anchor base was drawn as an interruption, and position labels of the ruler could be wrong.
- Searching for a gene in a cohort could open another one (ATXN10 for ATXN1).
- Reloading a cohort folder now finds new files.
- `run.sh` stopped right after the start with the bash of macOS, and could leave the web server running.

## [2.1.0] - 2026-12-25

Release notes: [release-notes/v2.1.0.md](release-notes/v2.1.0.md)

### Added
- **TandemTwister v0.6.0 somatic mode.** ProleTRact finds `<output>.somatic.tsv.gz`, `<output>.error_model.tsv` and `<output>.molecules.tsv.gz` next to the VCF.
  - New **Somatic** tab:
    - the outcome of every copy, with a plain-language reason for each status;
    - the fraction of changed reads against −log10 p, with the `-sp` cutoff;
    - the mosaic copies sorted by q, with the catalog gene;
    - the learned error model as a heatmap, and the wrong-haplotype-tag rate.
  - Locus → **Somatic & reads**:
    - per copy, a read-length histogram around the inherited length (square-root scale, changed reads coloured longer/shorter, one bp axis for both copies);
    - the fraction of changed reads with its 95% interval against the expected error fraction;
    - p, q, the phasing method, and the reads by strand × base quality.
  - The Locus page notes that a somatic-run VCF holds only the inherited alleles.
- **Molecule table** (`-mol true`): every read at its repeat length per haplotype, reads that end inside the repeat as "≥ length" markers, and the unused reads counted by reason.
- **Homopolymer model** (TandemTwister v0.5.0, `-hpm`): an `HPM` badge on the Locus page (explained as a ranking, not a calibrated probability), and a homopolymer card in Sample QC (HPM distribution, share heterozygous, length change). The somatic panel explains why the inherited length can differ from the VCF allele by about 1 bp.
- **`NOT_SPANNING`** (TandemTwister v0.4.1): a Locus header warning that an allele may be longer than reported, and a Sample QC list of the loci with reads cut off inside the repeat.
- Sample QC shows the TandemTwister subcommand (germline / somatic).
- Endpoints `GET /api/vcf/somatic/status`, `/summary`, `/region` and `/error-model` (optional `somatic_path`, `molecules_path`, `error_model_path`). The molecule table is indexed by BGZF offset, so whole-genome tables are read per locus.
- Test data are in `test_vcfs/tt_v0.6.0/` (real output from TandemTwister's test BAM, plus a simulated HG002 set); tests are in `tests/test_somatic.py`.

## [2.0.0] - 2026-12-19

Release notes: [release-notes/v2.0.0.md](release-notes/v2.0.0.md)

### Documentation
- Citation updated to the published article: NAR Genomics and Bioinformatics 2026; 8(3): lqag096 (doi:10.1093/nargab/lqag096).

### Packaging
- `pyproject.toml` (setuptools) and `MANIFEST.in` are now in the repository. The wheel includes the built web app (without source maps), the STRchive catalog and the gnomAD background.
- `proletract` serves the bundled web app on one port (8502) when the frontend development setup (`frontend/node_modules`) is not present, so a pip install needs no Node.js. `proletract --install-deps` keeps the two-server development setup.
- `proletract --version`; optional extras `parquet` and `dev`.
- Requires Python 3.10 or newer (3.9 reached end of life in October 2025); tested on 3.10–3.14.
- `run.sh`: starts the backend and the React dev server together (ports via `BACKEND_PORT` / `FRONTEND_PORT`, `--no-reload`, `--open`), installs the frontend dependencies on first run, and stops both on Ctrl+C.
- GitHub Actions workflow `.github/workflows/publish.yml` builds the web app, runs the tests and publishes to PyPI (trusted publishing) when a `v*` tag is pushed. See `RELEASING.md`.

### Added
- **Population view, redesigned** (Locus → Population). It now answers "how unusual is this sample's allele, and who else carries something like it?":
  - *Where this sample stands*: each allele's size, mid-rank percentile and how many cohort alleles are longer, with a "compare with" ancestry selector and an alleles CSV.
  - *Allele sizes in the cohort*: one dot per cohort allele (beeswarm, log scale for wide ranges) over the normal / intermediate / pathogenic bands, this sample drawn as a line, optional split by ancestry or sex and colour by category or sex. Columns of identical sizes are labelled with their count.
  - *Carriers* (with Wilson 95 % CI) and *Unusual alleles in the cohort* side by side.
  - *Allele structures*: by default the sample, the reference, the longest alleles and the alleles closest in size to the sample; "all" lists every allele longest first.
  - The sample being viewed is left out of its own population when the population folder contains it (`exclude_sample` on `/api/population/locus-stats`, which now also returns every called allele).
  - **Cohort mode uses the same view**, with a "Focus on" sample picker: click a dot, an unusual allele or pick a sample to see where it stands, drawn as lines and compared with the rest of the cohort, and its allele structures on top. The summary cards, genotype-frequency bars, threshold gauge, motif-count bars, cohort statistics block and sample table were removed from cohort mode.
  - Removed: genotype-frequency bars and the genotype matrix (GT indices like 0/1 differ between VCFs, so they cannot be compared across samples), the cluster plot, the threshold gauge (shown in the interpretation already), the motif-count bars and the sample table.
- **Sample QC tab** (replaces Statistics; `GET /api/vcf/qc`, `proletract/backend/qc.py`), for deciding whether a run can be trusted before reading single loci:
  - Status cards: call rate and LOWQUAL share, read support (median reads per allele, loci with an allele under 8 reads), sex check, CpG methylation coverage.
  - Sex check from the data, compared with TandemTwister's `-s`: share of non-PAR chrY loci called, and chrX/autosome read depth. chrX heterozygosity is used only when `-s` was not male, because a male run writes chrX as one allele.
  - Reads-per-allele histogram, genotype against the reference by allele length (both = reference / two different / both ≠ reference / no call), and the length change against the reference (contractions left, expansions right), with the largest expansions and contractions. Click a row to open the locus; catalog genes are labelled.
  - Methylation of reliable alleles with the sample baseline, the run's command and catalog, and the catalog composition (motif lengths, loci per chromosome with no-calls).
  - The old dashboard (genotype-code counts, rainbow motif-size bars) is no longer shown.
- **CpG methylation** (TandemTwister v0.4.0 `-meth`: `MF`/`MC`/`MR`), `proletract/backend/methylation.py`:
  - Each allele is compared with the sample's own baseline (median/IQR of well-covered alleles), because MF is a mean of soft probabilities (HG002 baseline 28 %).
  - Flags: expanded and hypermethylated (silencing; FMR1, AFF2, XYLT1, DIP2B, ZNF713, C9orf72 …), expanded but unmethylated (possible unmethylated/mosaic full mutation), allele-specific methylation (skewed X inactivation in females, with the X that carries the expansion; imprinting), few CpG calls, and repeats without CpG (`-mflank`).
  - Locus tab: methylation card with the alleles against the baseline, gene notes and, with a population folder, the cohort's repeat size vs 5mC (colour by category or sex; `GET /api/population/locus-methylation`). Header badges "5mC ↑" and "Allele-specific 5mC".
  - Overview: per-locus chart of both alleles' 5mC, flagged and methylation-relevant loci first.
  - The HTML report lists methylation flags under each finding.
  - The simulator models X inactivation (random and skewed) and methylated expansions, including unmethylated FMR1/AFF2 full mutations.
- Population coverage: when the population shares no loci, the note gives where its loci lie, the closest distance, and whether any locus is within 10 bp (a sign of a 0-/1-based offset).
- **Locus bar** (top of the Locus tab, replaces the floating filter button and floating navigation): previous/next (also ←/→), a locus picker showing gene, verdict and genotype, an editable "N of M" position, a scope switch (All loci / Catalog loci / Outside normal), and a Filters button with a count badge. Active filters appear as removable chips.
- **Filter drawer**: a clinical-verdict section, and filters apply automatically as you edit them. `/api/vcf/filter*` records now carry `gene` and `clinical_verdict`.
- **Population coverage** (`GET /api/population/coverage`): when the loaded population does not genotype the open locus, the Population tab says so. It shows how many of the sample's loci the population shares, warns about a TandemTwister version mismatch, and lists the shared loci to jump to. The sidebar shows the coverage under the population header ("60 files · covers 68 of your 73 loci").
- **Distance-to-threshold map** (Overview): one dot per allele at units ÷ the locus pathogenic minimum (log scale), coloured by category, with the loci nearest the threshold labelled. Click a dot to open the locus. Contraction loci are left out.
- **Compare Runs**: Browse… buttons for VCF B and B2, plus one-click chips for the other VCFs in sample A's folder.
- "Copy summary" in the interpretation panel: plain-text locus, verdict and per-allele units, category and gnomAD percentile, for notes or a report.
- The app reopens the last VCF, population and locus after a reload.

### Fixed
- The backend accepted requests only from a frontend on port 3000, so `proletract --port` with another port failed (CORS). Any localhost port is now allowed; other origins can be added with `PROLETRACT_CORS_ORIGINS`.
- The Overview and the report returned "VCF not loaded" when requested before the VCF was loaded (e.g. right after a server restart); they now load it on demand.
- Category chips ("Pathogenic range · 302") on the longest allele bars were cut off at the right edge; they now sit inside the end of the bar when there is no room after it.
- Cohort mode reopened the first region instead of the last one after a reload.
- After a reload the locus bar showed "No locus" when the restored locus was not on the first page; the page that contains it is now loaded.
- MUC1 (frameshift-unit VNTR): a normal 60-bp unit followed by one base matched a rotation of the 61-bp dupC unit, so every allele was reported with 1 pathogenic unit. Only sequence unique to the pathogenic unit now counts. HG002: 0 units; a synthetic dupC allele: 1 unit, with a warning.
- Long VNTR motifs no longer overflow the interpretation panel: units are abbreviated (`CCGGGG…(61 bp)`), the allele structure writes the unit as `U` with a legend, and motif facts wrap.

### Changed
- The Overview is the landing tab. The tabs are now Overview, Locus, Sample QC, Compare Runs.
- The Locus page is more compact: one locus header (gene, disease, inheritance, verdict, genotype, links), the interpretation summary above the allele tracks, details below, one alleles toolbar, and smaller tracks. Alleles start about 440 px higher, and the page is about a third shorter.
- Compact sidebar header and population panel.

### Added (earlier in this release)
- **Long alleles** (C9orf72, RFC1, FMR1 full mutations): consecutive copies of a motif collapse into `(MOTIF)n` blocks (default above 2 kb, toggle per track, click a block to expand it). Above 2 kb the bar view draws on a single `<canvas>` with hover details.
- **Stats worker**: k-means and silhouette for the allele-vs-population clustering run in a Web Worker for 200+ alleles (silhouette subsampled to 1,500 points).
- **Shared plot components**: `CombinedStackHeatmap`, `MotifCountBarPlot`, `ClusterPlot` and `GenotypeComparisonMatrix` in `components/shared/`, used by both the population and cohort views.
- Per-region cohort views (`/api/population/region/{r}/samples`) read catalog loci from the cohort index; the index now stores one row per file and locus.
- **Sample report** (`GET /api/vcf/report`; "📄 Report" and "⬇ TSV" in the Pathogenic Overview).
  - HTML one-pager: findings first, each with a threshold gauge, allele structure (`(CTG)8 TTG (CTG)4 …`), read support, 5mC methylation and gnomAD percentile. Then every genotyped locus, the methods (catalog and TandemTwister versions, sex) and a disclaimer. It prints to PDF from the browser (A4 styles).
  - TSV: one row per locus and allele, for LIMS import.
- **Trio view** (`GET /api/population/trios`, cohort mode).
  - For every trio in the cohort manifest and every catalog locus, the child's alleles are traced to the parents (a son's chrX allele comes from the mother). Each transmission is labelled stable (±1 unit), expanded or contracted.
  - Expansions into a more severe category are flagged, e.g. normal → pathogenic (anticipation).
  - When both parents carry the child's other allele, the parent of origin is reported as unresolved, with both candidate changes.
- **Run comparison** (`GET /api/compare`, "Compare Runs" tab). Compares two TandemTwister runs of the same sample, or reads-based against assembly-based calls (two haplotype VCFs).
  - Reports locus overlap, identical sequence and length, a histogram of length differences, the most discordant loci (CSV), and the catalog loci whose units or verdict differ.
  - Male chrX `1/1` in reads VCFs matches the single assembly haplotype.
  - HG002 `default` vs `mst`: 43,008 loci, 99.96 % identical, 13 discordant, no catalog verdict changes.
- **Persistent cohort index** (`proletract/backend/cohort_index.py`): interpreted catalog loci per VCF are stored in SQLite (`$PROLETRACT_CACHE_DIR`, default `~/.cache/proletract`).
  - The key is file path, mtime and size, plus a fingerprint of the catalog, the reference background and the interpretation code. After a restart only new or changed files are parsed (60-sample outlier scan: 2.3 s → 0.3 s).
  - `proletract --index-cohort DIR [--export-matrix m.tsv|m.parquet]` builds it ahead of time and writes the long locus × haplotype matrix.
- **Single-port mode**: `proletract --single-port` serves the built frontend from the backend (one process, one port; builds the frontend once if missing). The frontend takes its API address from one place (`src/lib/api.ts`). `GET /api/health`.
- **Reference population background** (gnomAD STR, 18,511 genomes, CC0; `proletract/backend/data/reference_background.json`, built by `proletract/tools/build_background.py`). It covers 74 of the 82 catalog loci. Each allele gets a percentile, the share of population alleles at least as long, and a rarity class. It is measured in the motif and interval gnomAD typed: catalog/gnomAD boundary differences are corrected with the record's REF allele, and alleles beyond short-read range are never flagged. Shown in the Pathogenicity panel (histogram per ancestry group with ranges and allele markers), in the Pathogenic Overview (percentile column, ancestry selector, "rare in population" filter), and through `GET /api/population/frequency` (replaces the old, broken endpoint) and `GET /api/background/sources`.
- **Cohort statistics** (`proletract/backend/cohort.py`, `GET /api/population/locus-stats`): allele-size distributions per superpopulation, a carrier table with Wilson 95 % CIs (CSV export), verdict counts, interruption frequencies, an outlier list (cohort robust z ≥3.5, rare in gnomAD, or outside the normal range) and a waterfall plot. Shown in cohort and population mode, with the cohort distribution overlaid on gnomAD's.
- **Outlier scan** (`GET /api/population/outlier-scan`): every catalog locus across the cohort, loci with outliers first, with CSV export and "Open" to jump to the locus. Scans are cached until a VCF changes.
- **Cohort manifest** `cohort.tsv` (`sample`, `vcf` or `vcf_h1`/`vcf_h2`, `type`, `superpopulation`, `sex`, `family`, `father`, `mother`; `GET /api/population/manifest`). Haplotype VCFs are paired per sample; without a manifest, `_h1`/`_hap1` file names are used. The simulator writes one per folder.
- Repeat counting: motifs of 8 bp and longer match with up to 15 % mismatches (PRNP octarepeats: 4 units, as TandemTwister reports). The main tract is the best-scoring stretch, where known interruptions from STRchive are free and other gaps are penalised. This means degenerate flanks are no longer chained in: HG002 AFF2 goes from 49 (falsely intermediate) to 26, and XYLT1 from 35 to 15.
- **Interpretation engine** (`proletract/backend/interpret.py`): the disease motif is counted in the allele sequence (any phase, reverse orientation, IUPAC `N`), not taken from the total copy number. The repeat size follows the clinical convention (the whole tract, interruptions included; pure units are reported as well). It also reports the longest pure run, interruptions, purity and distance to the threshold. Alleles are classified against published ranges: normal, intermediate, premutation (FMR1, DMPK, AFF2), reduced penetrance (HTT 36-39), pathogenic, between ranges, and contraction loci (MIR7-2). Genotype verdicts take the inheritance mode into account (AD/XD, AR carrier, XR hemizygous male), with warnings for LOWQUAL, low read support, a missing allele and motif mismatches. `/api/vcf/region` and population records return an `interpretation`.
- **New pathogenic catalog** from STRchive (MIT, `proletract/backend/data/pathogenic_catalog.json`, 82 loci): benign, intermediate and pathogenic ranges, pathogenic and benign motifs, inheritance, onset, mechanism, OMIM and GeneReviews IDs. Rebuild with `python -m proletract.tools.build_catalog STRchive-loci.json -o ... --version <commit>`. The legacy BED still loads via `PROLETRACT_PATHOGENIC_CATALOG`.
- **Pathogenicity panel** rewritten around the interpretation: verdict, a threshold gauge (ranges in disease-motif units with allele markers), a per-allele table (units, category, distance to threshold, longest pure run, interruptions, purity), run-length allele structure such as `(CGG)10 AGG (CGG)9 AGG (CGG)10`, catalog facts, and STRchive/OMIM/GeneReviews/ClinVar links.
- **Pathogenic Overview tab**: every catalog locus for the loaded sample, worst verdict first, with a compact gauge per row, verdict filter chips, CSV export and "Open" to jump to the locus (`GET /api/vcf/pathogenic-overview`).
- Population and cohort views: a locus box with gauge and verdict counts for the population. Cohort mode adds a clickable "samples to review" list. Row flags use each allele's interpretation.
- Advanced filter: `clinical_verdicts` and `catalog_only`.
- The simulator uses the STRchive ranges; its truth categories come from the same classifier.
- **TandemTwister v0.4.0 support**: the repeat interval is read from `ID` (POS is now the anchor base); `./.` no-calls with ALT `.`; per-allele CpG methylation (`MF`/`MC`/`MR`) shown in the allele tracks; male chrX/chrY shown as hemizygous (sex from `-s` in `##command`); `FILTER=LOWQUAL` badge; TandemTwister version shown per region.
- **Simulated cohorts**: `proletract/tools/simulate_cohort.py` writes TandemTwister v0.4.0 VCFs (reads and assembly) with a truth table, for testing population and cohort modes.
- **Tests**: pytest suite in `tests/` (synthetic cohort vs truth, overlap/no-call/multi-ALT regressions, catalog, filters, real v0.4.0 golden checks).
- Stable motif colours (same colour for a motif and its rotations/reverse complement at every locus).
- Recessive loci with one expanded allele are labelled "carrier" instead of "pathogenic".

### Fixed
- Population data button: typing a path no longer collapses the section or shows "Loaded"; the badge appears only after a successful load, and a "Clear population data" button was added.
- Sequence-view ruler drifted from the bases (segment padding was ignored); ticks are now placed on the rendered bases.
- Cohort genotype counts treated a no-call haplotype (`.`) as reference (the cohort view now uses the shared genotype function).
- Large cohorts could overflow the call stack in `Math.max(...array)`.

### Removed
- Sample clustering in cohort mode.
- Assembly cohorts: the verdict of a sample merged from two haplotype VCFs now uses the same inheritance rules as single VCFs. Before, AD loci with one expanded haplotype were labelled "single allele" instead of "pathogenic range".
- Simulator: ATXN1/ATXN2 interruptions were written in gene orientation (CAT/CAA) instead of reference orientation (ATG/TTG).
- Removed `PopulationFrequencyPanel`, which called a `/api/population/frequency` endpoint that did not exist (B17).
- One classification everywhere (B7): allele frames, population and cohort flags, the pathogenic filter and the overview no longer use three different metrics (all MI ids, `cn_max`, total bp against threshold × motif length). Interrupted and benign-motif alleles are no longer over-called. On HG002 this removes the false pathogenic flags at MUC1, MIR7-2, RAI1 and the polyalanine (GCN) loci.
- Bar view: reference and alleles share one bp axis, so expansions are visible (B18).
- Cohort: the "Load Cohort" button passed the click event as the folder path (runtime error on a second click).
- `.gitignore` excluded `frontend/src/lib/` (Python `lib/` rule).
- The wrong record could be shown when TRs overlap (first overlapping record instead of the exact locus).
- `./.` calls returned "Region not found"; genotypes were indexed as `None/None`.
- Haploid calls were shown as "Allele 2 deleted"; ALT indices shifted when an ALT was `.`.
- Pathogenic filter counted the reference copy number (every sample flagged at MUC1/VWA1); catalog BED start treated as 1-based; neighbouring TRs attached to catalog loci within ±10 bp.
- Population statistics counted genotype categories instead of samples, counted no-calls as `0/0`, and included the reference and the current sample; bar and cluster plots used only the visible rows.
- Cohort: motif ids of different samples were mapped to the wrong motif names/colours; stale batches from a previous region were merged into the new one; failed batches were retried forever.
- Region, catalog and population requests could be overtaken by a slower response for an older region.
- Advanced filters were dropped when paging or using next/previous; an empty annotation set disabled the filter instead of matching nothing.
- Annotations were duplicated on every region change.
- Ctrl+F no longer blocks the browser's find when there is no search box; DECIPHER links use GRCh38.
- Sample names: TandemTwister's default `SAMPLE` header name falls back to the file name, duplicates are not overwritten.
- `pandas` is no longer needed; removed a hard-coded private catalog path, debug prints and debug telemetry requests.

## [1.1.0] - 2026-02-04

### Added
- **File browser**: Browse for VCF files and folders via graphical file picker instead of typing paths. Browse button next to VCF path, population folder, and cohort folder inputs.
- **Advanced filtering**: Filter panel with criteria for motif size, copy number, chromosomes, genotypes, and pathogenic-only regions.
- **Filter presets**: Save and load filter configurations (stored in `localStorage`).
- **Mode cache**: Switching between Individual and Cohort modes preserves VCF paths, filters, and navigation state.
- **Region jump by number**: Jump directly to region N from the floating navigation bar.
- **Resizable sidebar**: Adjustable sidebar width with saved preference.
- **Pathogenicity gene search**: Search pathogenic catalog by gene name via `/api/pathogenic/search`.
- **Pathogenicity panel**: Improved layout for gene, disease, inheritance, and threshold display.
- **Documentation**: bioRxiv citation (ProleTRact/TandemTwister preprint) and updated installation instructions with `proletract --install-deps`.

---

## [1.0.1] - 2026-01-01

### Added
- **Pathogenic TR catalog**: Built-in `pathogenic_TRs.bed` with context for known disease-associated loci (gene, disease, inheritance, thresholds). Pathogenicity panel overlays this information when viewing overlapping regions.

---

## [1.0.0] - 2025-12-01

### Added
- **React frontend**: Complete rewrite from Streamlit to React and TypeScript.
- **Individual mode**: Load and analyze single VCF files.
- **Cohort mode**: Reads-based and Assembly-based VCF views for cohort analysis.
- **Region visualization**: Color-coded motifs, interruption highlighting, allele comparison.
- **Pathogenicity reference**: Overlay for known pathogenic TR loci.
- **Fast navigation**: Previous/Next controls or jump to region via coordinates.
- **PyPI package**: `pip install proletract` for easy installation.

### Changed
- **Breaking**: Streamlit-based interface replaced with React. Backend API remains FastAPI-based and compatible.

---
