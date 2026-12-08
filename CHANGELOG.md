# Changelog

All notable changes to PyWombat will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Fixed

- **PP3 and BP4 never fire together.** A missense variant with REVEL in a PP3 interval and a
  SpliceAI score of 0.1 or less got both PP3 (from REVEL) and BP4 (from SpliceAI), and their
  points were netted (PP3_Strong + BP4_Supporting = 3). BP4 now needs the absence of a PP3,
  and on a variant that changes the protein (missense, in-frame, stop-lost) it comes from the
  missense predictor alone: no predicted splice effect is not evidence against such a variant.
  Synonymous, intronic and non-coding variants keep the splice BP4. `acmg_splice` still shows
  the raw splice value.
- **The frequency status reads gnomAD's allele number where there is no `AN_joint`.** Tables
  that carry `AN_genomes` and `AN_exomes` only (ghfc-ngs's) reported `AN_joint` in
  `acmg_missing`, and every variant with a filtering AF of 0 was `absent`. The joint AN is now
  the sum of its two parts (a missing part counts as 0; checked equal on 52,656 gnomAD 4.1
  joint records; `an_sum_columns` in the ruleset), so:
  - a variant gnomAD counts (AC > 0) with a filtering AF of 0, a singleton for instance, is
    `rare`, not `absent`;
  - a record with no allele counted is `absent` or `absent_low_coverage` by its AN;
  - a variant with no gnomAD record is `absent_no_record`, a new value: it was not seen, and
    a sites table does not say how well the site was covered (it was `absent_low_coverage`
    when `AN_joint` existed, `absent` when it did not).
- **No splice PP3/BP4 on loss-of-function consequences.** Frameshift, stop-gained and
  start-lost variants got BP4 for a low SpliceAI score (and PP3 for a high one), as only
  canonical splice sites were left out. They are assessed through PVS1.

## [1.9.0] - 2026-12-08

### Fixed

- **ACMG phase partners are looked up in the family Parquet**, as designed. `acmg_partners`
  listed only the other rows of the filtered table, so a second hit kept by another config,
  or by none, was missed. With a Parquet input, `wombat filter --acmg-ruleset` now also reads
  the family Parquet for the genes and samples of the table: variants the sample carries
  (DP >= 10, GQ >= 19) of HIGH or MODERATE impact, with SpliceAI at the ruleset's PP3 cut-off,
  or (likely) pathogenic in ClinVar, each labelled with its inheritance. A `partners` block in
  the ruleset overrides these defaults (`impacts`, `splice_min`, `clinvar`, `sample_dp_min`,
  `sample_gq_min`). `wombat acmg` takes `--family-parquet` (with `-p`) for the same lookup;
  a TSV input still sees the table's rows only.
- **A de novo variant and an inherited one are no longer called `trans`.** A de novo variant
  arises on either parental haplotype, so the phase is `unknown`, unless the table has a
  `denovo_origin` column (`paternal` or `maternal`, from read-backed phasing), which gives
  `cis` or `trans`; two de novo variants with origins are phased the same way.
- A variant on several transcript rows of a gene is no longer listed as its own partner, and
  each partner is listed once, in position order.

### Changed

- Partners are grouped by `VEP_Gene` (Ensembl ID) when the table has it, by `VEP_SYMBOL`
  otherwise.
- Tests: the `wombat freq` reference (`tests/freq/tables/C.results.L.sites_join.*`, formerly
  `C.results.L.freq_tables.*`, identical content) is written by `tests/freq/build_fixture.py`
  with a plain Polars join, since ghfc-ngs dropped `freq_tables wombat` when `FREQ_WOMBAT` moved
  to `wombat freq` (bourgeron-lab/ghfc-ngs#91).

## [1.8.0] - 2026-12-04

### Added

- **Cohort frequencies from the ghfc-ngs `freq` step** (`src/pywombat/freq.py`, accumulator
  format 2): internal allele frequencies with true denominators, without a cohort VCF.
  - **`wombat filter --freq DATA/cohorts/<cohort>/freq/<label>`** (its `current` version, or a
    pinned `.../v<N>`) adds `freq_ac freq_an freq_af freq_n_families`, the founders' `freq_f_*`
    and the ancestry group maximum (`freq_grpmax freq_grpmax_af freq_f_grpmax freq_f_grpmax_af`),
    the names of the ghfc-ngs cohort Wombat tables, before the samples are melted, so the
    expression can filter on them.
  - **`freq_ex_*`**: the same counts outside the table's own family (its share subtracted; its
    AN from its own called genotypes). The family is found from the table's samples, or
    `--freq-family`.
  - A counted variant with no site gets its AN from the per-base AN arrays (AC 0); a variant
    the accumulators do not count (chrY, chrM, multi-allelic) gets nulls.
  - A `freq:` config block adds any other `sites.parquet` column (`columns`) or a stratum's
    columns (`strata`), or turns off `outside_family`.
  - `<output>.freq.json` beside the output names the version joined.
  - An expression naming `freq_*` runs twice on Parquet input (its `freq_*` terms relaxed to
    true before the join, then in full), so only the survivors are joined; the de novo path
    does the same per chromosome.
- **`wombat freq`**: adds the same columns to any Wombat results TSV, matching ghfc-ngs
  `freq_tables wombat` on every variant with a site (plus the AN of counted variants with none).
- `parse_impact_filter_expression(..., relax_prefix=...)`.
- Synthetic test fixture `tests/freq/`, built by ghfc-ngs `freq_tables` (`tests/freq/build_fixture.py`).
- Dependency: `zstandard`.

### Changed

- An expression naming `freq_*` columns is an error without `--freq`, and when it names a column
  the table lacks (the early filter used to be skipped with a warning only).
- `wombat filter` usage errors (such as MNV detection without `--bcf`) now exit as click usage
  errors (exit code 2) instead of `Error: ... Aborted!`.

## [1.7.0] - 2026-11-25

### Added

- **ACMG/AMP variant-level evidence module** (`src/pywombat/acmg.py`):
  - Frequency status (absent, rare, BA1) from gnomAD FAF columns
  - PP3/BP4 missense predictor evidence (REVEL thresholds from Pejaver 2022)
  - Splice PP3/BP4 from SpliceAI (Walker 2023) and BP7 for synonymous/deep intronic
  - PM4/BP3 candidates for in-frame length changes
  - PVS1 candidate assessment via LOFTEE (HC/LC/OS) with exon tracking
  - De novo inheritance labeling (sex-aware, PAR/Y-aware)
  - Compound het partner detection with phase from transmission
  - Criteria summary and partial points (Tavtigian 2020 framework)
  - Ships with `acmg-svi-2024.1` default ruleset
- **`wombat filter --acmg-ruleset`**: adds 12 `acmg_*` evidence columns to filtered output
- **`wombat acmg` command**: re-annotates ACMG evidence on an existing filtered table without re-filtering
- Stable output columns contract for all `acmg_*` columns in README

### Changed

- `cli.py` split into 6 domain modules (formatting, filters, expression, denovo, pedigree, prepare) for maintainability

## [1.6.3] - 2026-11-12

### Fixed

- **Polars 2 compatibility**: `wombat filter` failed under polars 2.x, which removed
  APIs pywombat still called. `LazyFrame.collect(streaming=True)` is now
  `collect(engine="streaming")`, `DataFrame.melt` is now `DataFrame.unpivot`, and the
  DNM verbose row count uses `pl.len()` instead of `pl.count()`. Outputs are unchanged.

### Changed

- Requires `polars>=1.30.0` (was `>=0.19.0`), the oldest release tested to work.

## [1.6.2] - 2026-11-12

### Fixed

- **Headerless pedigree files lost their first member**: `read_pedigree` always read the
  first line as column names, so in a pedigree without a header the member on line 1 was
  dropped. Their parents and sex never reached the output, and a child listed first got
  no de novo calls. The first line is now taken as a header only when it holds a known
  column name (`FID`, `IID`, `sample_id`, `FatherBarcode`, `sex`, ...); otherwise it is
  read as a member and the columns are named by position.

## [1.6.1] - 2026-02-12

### Added

- **Y chromosome excluded regions in DNM filter** (`dnm.y_excluded_regions`):
  - Variants in Y ampliconic (palindromes P1-P8), PAR, and XTR regions are removed from DNM output (unreliable for de novo evaluation)
  - Y PAR regions are already evaluated on the X chromosome (redundant)
  - Y ampliconic and XTR regions produce unreliable variant calls due to repetitive/homologous structures
  - GRCh38 coordinates from SexChrLab chrY genomic features (ref: https://doi.org/10.1101/2025.04.29.651297)
  - Configurable via `y_excluded_regions` in DNM YAML config

## [1.6.0] - 2026-02-12

### Added

- **Three-mode MNV annotation** (`mnv.annotate`): The `annotate` option now supports three modes:
  - `false` (default) — No annotation
  - `vep_api` — Annotate via Ensembl VEP REST API (previously `true`)
  - `external` — Produce a `.to_annotate.vcf` file for offline VEP annotation, with placeholder MNV rows in the output TSV
  - Backward compatible: `true`/`false` still work as before

- **`wombat merge-annotations` command**: New subcommand to merge external VEP tab-delimited output back into a filtered TSV
  - Matches annotations by variant ID (`chr:pos:ref:alt`) and transcript base ID (ENST without version)
  - Fills VEP columns in placeholder rows created by `annotate: external`
  - Supports TSV, TSV.gz, and Parquet output formats

- **New VEP module functions** (`src/pywombat/vep.py`):
  - `VEP_FILE_COLUMN_MAPPING` — Maps VEP tab output column names to DataFrame `VEP_*` columns
  - `create_mnv_placeholders_and_vcf()` — Creates placeholder rows and VCF for external annotation
  - `parse_vep_annotation_file()` — Parses VEP tab-delimited output into a lookup dict
  - `merge_vep_annotations()` — Merges VEP annotations back into TSV with placeholders

### Changed

- **`annotate: true` is now `annotate: vep_api`**: Existing configs with `annotate: true` continue to work (backward compatible)
- Updated example configs (`rare_coding_mnvs.yml`, `rare_homalt_mnv.yml`) to use `annotate: vep_api`

### Testing

- Added 30 new tests:
  - `TestNormalizeAnnotateMode` (8 tests) — Annotate mode normalization
  - `TestCreateMnvPlaceholdersAndVcf` (10 tests) — Placeholder creation and VCF output
  - `TestParseVepAnnotationFile` (6 tests) — VEP file parsing
  - `TestMergeVepAnnotations` (5 tests) — Annotation merging with real example data
  - `TestNormalizeAnnotateMode` in test_filter.py (3 tests) — Filter context validation
- Total test suite: 160 passed, 2 skipped

## [1.5.3] - 2026-02-11

### Fixed

- **MNV module import error**: Fixed `'NoneType' object has no attribute 'VCF'` crash when `cyvcf2` is not installed, caused by runtime evaluation of type annotations referencing optional dependencies

## [1.5.2] - 2026-02-11

### Added

- **MHC region exclusion** (`mnv.exclude_mhc`): New YAML option to exclude variants in the MHC / HLA region before MNV detection
  - The MHC region on chromosome 6 has extremely high variant density and complex haplotype structure, leading to unreliable variant calling and many spurious MNV candidates
  - Configurable coordinates with GRCh38 xMHC defaults (chr6:28,510,120-33,480,577)
  - Matches both `chr6` and `6` chromosome naming conventions

### Changed

- **Renamed `examples/rare_coding.yml` to `examples/rare_coding_mnvs.yml`**: Updated example config with MNV detection, VEP annotation, MNV-only output, and MHC exclusion enabled

### Testing

- Added 5 new tests for MHC exclusion in `tests/test_filter.py`

## [1.5.1] - 2026-02-11

### Added

- **MNV-only output filter** (`mnv.only: true`): New YAML option to keep only MNV candidates in the output
  - Filters to variants with a non-null `mnv_proba` value (both SNV and indel MNV candidates)
  - Applied after MNV detection and optional VEP annotation
  - Useful for focused MNV analysis without non-MNV variants

### Testing

- Added 4 new tests for `mnv.only` filter in `tests/test_filter.py`

## [1.5.0] - 2026-02-11

### Added

- **VEP Annotation CLI** (`wombat vep`): New command to query the Ensembl VEP REST API for individual variants
  - Accepts variant format `chr:pos:ref:alt` (e.g., `chr17:43094464:G:A`)
  - Annotates on GRCh38 with LOFTEE support (LoF, LoF_filter, LoF_flags, LoF_info)
  - Shows canonical transcript by default; use `--all` for all transcripts
  - Displays gene symbol, consequence, impact, SIFT, PolyPhen, and LOFTEE annotations

- **MNV VEP Annotation** (`mnv.annotate: true`): Automatic re-annotation of MNV candidates via VEP
  - When enabled in YAML config, queries VEP for SNV-based MNV candidates (`mnv_variant` column)
  - Matches VEP response to the same transcript (`VEP_Feature`) as the original variant
  - Appends new annotated rows to the output with MNV variant coordinates
  - Batches API calls (up to 200 per request) with configurable timeout
  - Non-fatal error handling: API failures produce warnings, not aborts

- **New VEP Module** (`src/pywombat/vep.py`):
  - `parse_variant()` - Parses `chr:pos:ref:alt` variant strings
  - `query_vep()` - Queries VEP REST API with batching support
  - `extract_annotations()` - Extracts transcript annotations from VEP responses
  - `format_annotations()` - Formats annotations for CLI display
  - `annotate_mnv_variants()` - Annotates MNV candidates in DataFrames
  - `VEP_COLUMN_MAPPING` - Maps VEP API keys to DataFrame column names

### Changed

- **Renamed `mnv_candidate` to `mnv_proba`**: The MNV phasing probability column has been renamed for clarity
  - Updated across all source files, tests, examples, and documentation
  - The column now consistently represents the phasing probability (0.0-1.0)

### Testing

- Added 61 new tests in `tests/test_vep.py`:
  - `TestParseVariant` (12 tests) - Variant string parsing
  - `TestFormatVariantForVep` (3 tests) - VEP API format conversion
  - `TestExtractAnnotations` (8 tests) - VEP response extraction
  - `TestFormatAnnotations` (6 tests) - CLI display formatting
  - `TestQueryVep` (5 tests) - API querying with mocked responses
  - `TestVepCLICommand` (6 tests) - CLI integration
  - `TestVepColumnMapping` (2 tests) - Column mapping validation
  - `TestFindTranscriptAnnotation` (4 tests) - Transcript matching
  - `TestAnnotateMnvVariants` (15 tests) - MNV annotation pipeline

## [1.3.4] - 2026-02-10

### Fixed

- **`homalt_only` missing on the lazy path**: The `homalt_only` quality filter was not
  applied when filtering Parquet input through the lazy evaluation path, only on the
  eager (TSV) path.

## [1.3.3] - 2026-02-09

### Added

- **Dotted column names in expressions**: Column names containing dots (e.g., `cadd_v1.7`,
  `faf95.joint`) are now supported in filter expressions.
- **`not_empty` predicate**: New expression predicate that is the logical negation of
  `is_empty` (true when the value is not null, not empty string, and not ".").
- **New example config**: `rare_missense_plp.yml` for missense variants with pathogenicity
  score filters (MPC, REVEL, popEVE, AlphaMissense, CADD).

## [1.3.1] - 2026-02-09

### Added

- **`homalt_only` quality filter**: New YAML option to keep only homozygous alternative
  (1/1) genotypes, for recessive analysis workflows.

## [1.3.0] - 2026-02-07

### Added

- **New expression predicates**: `is_snv` (REF and ALT are single nucleotides), `is_indel`
  (not a SNV), and `is_empty` (null, empty string, or ".").
- **Extended `contains` predicate**: Now performs case-insensitive substring matching.

## [1.2.1] - 2026-02-05

### Fixed

- **Missing Dependency**: Added `pyarrow>=14.0.0` as an explicit dependency
  - Required for Parquet file operations (`scan_parquet`, `write_parquet`)
  - Previously was an implicit dependency through Polars
  - Ensures proper installation on all systems

## [1.2.0] - 2026-02-05

### Added

- **Per-Chromosome DNM Processing**: Dramatically reduced memory usage for de novo mutation (DNM) filtering
  - Processes one chromosome at a time instead of loading all variants into memory
  - Reduces peak memory from (total_variants × samples) to (max_chr_variants × samples)
  - Example: 38 samples, 4.2M variants
    - Before: 200GB+ (OOM failure)
    - After: ~24GB (completes successfully in 20 seconds)
  - **88% memory reduction** for DNM workflows

- **Early Frequency Filtering for DNM**: Applies population frequency filters BEFORE melting
  - Frequency filters (fafmax_faf95_max_genomes) applied on wide-format data
  - Quality filters (genomes_filters PASS) applied before melting
  - Reduces data expansion by filtering variants early in the pipeline

- **New Helper Functions**:
  - `get_unique_chromosomes()`: Discovers and naturally sorts chromosomes from Parquet files
  - `apply_dnm_prefilters()`: Applies variant-level filters before melting
  - `process_dnm_by_chromosome()`: Orchestrates per-chromosome DNM filtering

### Changed

- **DNM Filter Architecture**: Refactored `apply_de_novo_filter()` to support `skip_prefilters` parameter
  - Allows separation of variant-level filters (applied before melting) from sample-level filters
  - Prevents double-filtering when prefilters already applied

- **Filter Command Routing**: Automatically detects DNM mode and routes to per-chromosome processing
  - Transparent to users - no command syntax changes required
  - Optimized memory usage is automatic when using DNM config with Parquet input

### Performance

- **DNM Memory Usage**: 88% reduction in peak memory (200GB+ → ~24GB)
- **DNM Processing Time**: 20 seconds for 38-sample, 4.2M variant dataset (previously failed with OOM)
- **Throughput**: Successfully processes 6,788 DNM variants from 4.2M input variants

### Testing

- Added 3 new test cases for DNM optimization:
  - `test_get_unique_chromosomes()`: Verifies chromosome discovery and natural sorting
  - `test_apply_dnm_prefilters()`: Validates frequency prefiltering logic
  - `test_dnm_skip_prefilters()`: Ensures skip_prefilters parameter works correctly
- Total test suite: 25 tests (all passing)

## [1.1.0] - 2026-02-05

### Added

- **Memory-Optimized Two-Step Workflow**: New `wombat prepare` command for preprocessing large files
  - Converts TSV/TSV.gz to Parquet format with pre-expanded INFO fields
  - Processes files in chunks (50k rows default) to handle files of any size
  - Applies memory-efficient data types (Categorical, UInt32, etc.)
  - Reduces file size by ~30% compared to gzipped TSV

- **Parquet Input Support**: `wombat filter` now accepts both TSV and Parquet input
  - Auto-detects input format (TSV, TSV.gz, or Parquet)
  - Pre-filtering optimization: Applies expression filters BEFORE melting samples
  - Reduces memory usage by 95%+ for large files (e.g., 200GB → 1.2GB for 38-sample, 4.2M variant dataset)
  - Processing time improved from minutes/OOM to <1 second for filtered datasets

- **Subcommand Architecture**: Converted CLI to use Click groups
  - `wombat prepare`: Preprocess TSV to Parquet
  - `wombat filter`: Process and filter data (replaces old direct command)
  - **Breaking Change**: Old syntax `wombat input.tsv` no longer works, use `wombat filter input.tsv`

- **Test Suite**: Added comprehensive pytest test suite
  - 22 tests covering CLI structure, prepare command, and filter command
  - Test fixtures for creating synthetic test data
  - Integration tests with real data validation
  - Added pytest and pytest-cov to dev dependencies

### Changed

- **CLI Architecture**: Restructured from single command to group-based subcommands
- **Filter Command**: Now applies expression filters before melting when using Parquet input
- **Sample Column Detection**: Improved heuristics to work with both TSV and Parquet formats
- **Documentation**: Updated README with two-step workflow examples and memory comparison table

### Fixed

- **INFO Field Extraction**: Fixed column index detection in `prepare` command (was using hardcoded index)
- **Type Casting**: Added explicit `.cast(pl.Utf8)` to preserve string types when all values are NULL
- **Parquet Processing**: Fixed `format_bcftools_tsv_minimal` to work without `(null)` column

### Performance

- **Memory Usage**: 95%+ reduction for large files with expression filters
  - Example: 38 samples, 4.2M variants
  - Before: 200GB+ (OOM failure)
  - After: ~1.2GB peak memory
- **Processing Speed**: <1 second for filtered datasets (vs minutes or failure before)
- **Pre-filtering**: Expression filters applied before melting reduces data expansion

### Documentation

- Added memory optimization workflow section to README
- Added performance comparison table showing memory/time improvements
- Updated all examples to use new `wombat filter` syntax
- Added section explaining when to use `prepare` command
- Documented two-step workflow benefits and use cases

## [1.0.1] - 2026-01-24

### Added

- **Boolean Flag Support in INFO Fields**: INFO field entries without `=` signs (e.g., `PASS`, `DB`, `SOMATIC`) are now extracted as boolean columns with `True`/`False` values instead of being ignored. This enables filtering on VCF flag fields.

### Fixed

- INFO field parsing now handles all field types correctly, including standalone boolean flags commonly used in VCF files.

## [1.0.0] - 2026-01-23

First stable release of PyWombat! 🎉

### Added

#### Core Features

- **Fast TSV Processing**: Efficient processing of bcftools tabulated TSV files using Polars
- **Flexible Output Formats**: Support for TSV, compressed TSV (`.gz`), and Parquet formats
- **Streaming Mode**: Memory-efficient processing for large files
- **Pedigree Support**: Trio and family analysis with automatic parent genotype joining
- **Multiple Sample Formats**: Handles various genotype formats (GT:DP:GQ:AD and variants)

#### Filtering Capabilities

- **Quality Filters**: Configurable thresholds for depth (DP), genotype quality (GQ), and variant allele frequency (VAF)
- **Genotype-Specific VAF Filters**: Separate thresholds for heterozygous, homozygous alternate, and homozygous reference calls
- **Expression-Based Filtering**: Complex logical expressions with comparison operators (`=`, `!=`, `<`, `>`, `<=`, `>=`) and logical operators (`&`, `|`)
- **Parent Quality Filtering**: Optional quality filter application to parent genotypes

#### De Novo Mutation Detection

- **Sex-Chromosome Aware Logic**: Proper handling of X and Y chromosomes in males
- **PAR Region Support**: Configurable pseudo-autosomal region (PAR) coordinates for GRCh37 and GRCh38
- **Hemizygous Variant Detection**: Specialized VAF thresholds for X chromosome in males (non-PAR) and Y chromosome
- **Homozygous VAF Thresholds**: Higher VAF requirements (≥85%) for homozygous variants
- **Parent Genotype Validation**: Ensures parents are homozygous reference with low VAF (<2%)
- **Missing Genotype Filtering**: Removes variants with partial/missing genotypes (`./.`, `0/.`, etc.)
- **Population Frequency Filtering**: Maximum allele frequency thresholds (gnomAD fafmax_faf95_max_genomes)
- **Quality Filter Support**: gnomAD genomes_filters PASS-only option

#### User Experience

- **Debug Mode**: Inspect specific variants by chromosome:position for troubleshooting
- **Verbose Mode**: Detailed filtering step information with variant counts
- **Automatic Output Naming**: Intelligent output file naming based on input and filter config
- **Configuration Examples**: Two comprehensive example configurations with extensive documentation
  - `rare_variants_high_impact.yml`: Ultra-rare, high-impact variant filtering
  - `de_novo_mutations.yml`: De novo mutation detection with full documentation

#### Documentation

- **Comprehensive README**: Complete usage guide with examples for all features
- **Example Workflows**: Real-world usage scenarios (rare disease, autism trios, etc.)
- **Input Requirements**: Detailed bcftools command examples for generating input files
- **VEP Annotation Guide**: Complete workflow from VEP annotation to PyWombat processing
- **Examples Directory**: Dedicated directory with configuration files and detailed README
- **Troubleshooting Section**: Common issues and solutions

#### Installation Methods

- **uvx Support**: One-line execution without installation (`uvx pywombat`)
- **uv Development Mode**: Local installation for repeated use (`uv sync`, `uv run wombat`)

### Changed

- Improved performance with streaming lazy operations
- Optimized parent genotype lookup (excludes 0/0 genotypes from storage)
- Enhanced error messages for better user experience
- Normalized chromosome names for PAR region matching (handles both 'X' and 'chrX')

### Fixed

- Sex column reading from pedigree file
- Parent genotype column naming consistency (father_id/mother_id)
- Genotype filtering to catch all partial genotypes (`./.`, `0/.`, `1/.`)
- PAR region matching for different chromosome naming conventions
- Empty chunk handling in output to avoid blank lines

### Performance Optimizations

- Delayed annotation expansion (filter before expanding `(null)` field)
- Vectorized filtering operations (no Python loops)
- Early genotype filtering (skip 0/0 before parent lookup)
- Optimized parent lookup (stores only non-reference genotypes)
- Streaming mode by default for memory efficiency

### Removed

- **Progress bar options**: Removed `--progress`/`--no-progress` and `--chunk-size` options for simplicity
- **Chunked processing mode**: Simplified to use only efficient streaming mode

## [0.5.0] - 2026-01-20

### Added

- Initial de novo mutation detection implementation
- Pedigree file support
- Basic quality filtering
- Expression-based filtering

### Known Issues

- Progress bar had reliability issues (removed in 1.0.0)
- Chunked processing was complex (simplified in 1.0.0)

---

## Release Notes

### v1.0.0 - Production Ready

This release marks PyWombat as production-ready for:

- Rare disease gene discovery
- De novo mutation detection in autism and developmental disorders
- Trio and family-based variant analysis
- High-throughput variant filtering workflows

**Recommended for**: Research groups working with rare variants, de novo mutations, and family-based genomic studies.

**Breaking Changes**: None from 0.5.0, but removed progress bar options for cleaner interface.

---

[1.6.3]: https://github.com/bourgeron-lab/pywombat/releases/tag/v1.6.3
[1.6.2]: https://github.com/bourgeron-lab/pywombat/releases/tag/v1.6.2
[1.6.1]: https://github.com/bourgeron-lab/pywombat/releases/tag/v1.6.1
[1.6.0]: https://github.com/bourgeron-lab/pywombat/releases/tag/v1.6.0
[1.5.3]: https://github.com/bourgeron-lab/pywombat/releases/tag/v1.5.3
[1.5.2]: https://github.com/bourgeron-lab/pywombat/releases/tag/v1.5.2
[1.5.1]: https://github.com/bourgeron-lab/pywombat/releases/tag/v1.5.1
[1.5.0]: https://github.com/bourgeron-lab/pywombat/releases/tag/v1.5.0
[1.3.4]: https://github.com/bourgeron-lab/pywombat/releases/tag/v1.3.4
[1.3.3]: https://github.com/bourgeron-lab/pywombat/releases/tag/v1.3.3
[1.3.1]: https://github.com/bourgeron-lab/pywombat/releases/tag/v1.3.1
[1.3.0]: https://github.com/bourgeron-lab/pywombat/releases/tag/v1.3.0
[1.2.1]: https://github.com/bourgeron-lab/pywombat/releases/tag/v1.2.1
[1.2.0]: https://github.com/bourgeron-lab/pywombat/releases/tag/v1.2.0
[1.1.0]: https://github.com/bourgeron-lab/pywombat/releases/tag/v1.1.0
[1.0.1]: https://github.com/bourgeron-lab/pywombat/releases/tag/v1.0.1
[1.0.0]: https://github.com/bourgeron-lab/pywombat/releases/tag/v1.0.0
[0.5.0]: https://github.com/bourgeron-lab/pywombat/releases/tag/v0.5.0
