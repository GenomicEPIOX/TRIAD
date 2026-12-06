# Changelog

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
