# Changelog

## 2026-12-07 — fine-mapping step (`--finemap`, `--finemap-region`, `--finemap-only`)

**Added**
- Statistical fine-mapping of any trait's loci: SuSiE-RSS credible sets (1000G EUR LD) plus the
  single-causal-variant ABF as a cross-check, with per-locus plots, gene annotation of each credible
  set, and one PDF (added to the combined report when run alongside the other steps).
  New scripts: `prepare_finemap_inputs.py`, `run_finemap.R`, `generate_finemap_report.py`.
- Every locus reports an LD/z-score consistency measure and whether SuSiE converged; loci that fail
  are labelled `UNRELIABLE` rather than reported as results.
- Variants with much lower per-variant N than the rest of the locus are dropped: in the AUD DRD2
  test they made z-scores disagree with the reference LD and produced single-variant credible sets
  with PIP 1.0 at p = 0.0004.
- Credible sets whose best variant has marginal p > 1e-4 are flagged and not counted: next to a very
  strong signal (AUD ADH1B, p = 1.8e-204) SuSiE invented single-variant "secondary signals" at
  variants with p = 0.98. A locus that uses every allowed signal is labelled `UNRELIABLE`.

## 2026-12-06 — genome-build fix in the overlap screen; `--eqtl-disease-only`

**Fixed**
- `find_overlaps.py` compared the trait's hg19 `pos19` with the protein table's hg38 gene
  coordinates. Where the builds differ by hundreds of kb to a few Mb this missed proteins
  (e.g. ADH4 for AUD, RNF43 and SMAD2 for prostate cancer) and picked others that were far away.
  It now uses `pos38`; significant SNPs with no `pos38` are skipped and counted. The output column
  is now `trait_pos38`. Candidate lists made before this date should be regenerated, and proteins
  newly listed need the coloc step. The coloc stage itself was not affected.

**Added**
- `run_full_pipeline.sh --eqtl-disease-only`: runs only the standalone eQTL-vs-disease steps and
  produces just that report.

## 2026-12-06 — eQTL data moved to Parquet; `--tissues` option

**Changed**
- eQTL data is now read from Parquet (`scripts/gtex_store.py`) instead of one DuckDB file per
  tissue. The same 12 tissues take about a quarter of the disk space (49 tissues ≈ 190 GB).
- New `--tissues all|A,B|@file` option controls every eQTL step. The default is all tissues.
  New `--eqtl-disease` runs the standalone eQTL-vs-disease scan on the same selection.
- Reports name the tissues tested, and list separately proteins with no eQTL evidence,
  proteins that could not be tested (chrX, or gene absent from a tissue), and proteins with
  evidence but no colocalisation result. An empty result no longer crashes the report.
- `run_full_pipeline.sh` works with macOS's bash 3.2, checks tissue names and the tissue-list
  file before the long colocalisation stage, and takes `--help`.

**Fixed**
- The old per-tissue DuckDB gene tables put genes on chr10–19 under chr1 and chr20–22 under
  chr2. This created false eQTL-vs-disease candidates and hid real ones. Results made from them
  should be rerun without `--skip-eqtl-disease-existing`. Protein screens and protein
  colocalisation inputs matched exactly between the old and new data.
- A stale candidate list could carry one trait's proteins into another trait's eQTL run.
  Candidate lists are now per trait.
- `run_coloc_mr.R` (protein stage): HEIDI no longer builds the full LD matrix for the window, which
  ran out of memory on large runs, and PLINK is capped at 1 thread / 2 GB per call. A shard with no
  proteins now exits cleanly. `run_triangulation.R`, `run_pqtl_eqtl_coloc.R` and
  `run_eqtl_disease_coloc.R` still use the full-matrix HEIDI.

**Added**
- `scripts/build_gtex_parquet.py` — converts GTEx all-pairs files to Parquet; skips tissues
  already done. `scripts/gtex_store.py` — read access, `--list`, `--resolve`.
