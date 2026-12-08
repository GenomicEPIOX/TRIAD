# TRIAD

**T**riangulating **R**NA, **I**nherited proteins, **A**nd **D**isease

A genetic-evidence-first pipeline that triangulates plasma protein QTLs (pQTL, e.g. UKB-PPP),
tissue-specific expression QTLs (eQTL, e.g. GTEx v8), and disease/trait GWAS to find proteins
and genes with genuine causal evidence for a phenotype — colocalization + HEIDI + Mendelian
Randomization, all the way from raw summary stats to one combined PDF report.

## Why "genetic evidence first"

Running coloc/HEIDI/MR on every protein or every gene against every outcome is expensive and
mostly wasted: most (protein, disease) or (gene, disease) pairs have no shared signal at all.
TRIAD screens first — cheap Parquet/DuckDB queries, no PLINK — to find candidates where both
sides of a comparison already have a genome-wide-significant signal in the same locus, and only
runs the expensive stages (colocalization, HEIDI, LD lookups, MR, plotting) on those candidates.

## What it does

1. **pQTL vs disease** — genome-wide overlap scan, then sharded `coloc.abf` + HEIDI + MR with a
   window-size sensitivity sweep (150kb / 500kb / 1Mb), for every protein with genetic evidence
   on both the exposure and outcome side.
2. **Protein pQTL × eQTL × disease triangulation** — for proteins with pQTL-disease evidence,
   screens the chosen GTEx tissues (all 49 by default, or your own list with `--tissues`) for
   cis-eQTL evidence at that locus, then runs full 3-way
   harmonization + pairwise coloc/HEIDI (pQTL-disease, pQTL-eQTL, eQTL-disease) + MR in both
   directions (pQTL→disease, eQTL→disease, TWAS-style) for every tissue with evidence. Reports
   the best tissue per protein, and separately lists proteins with **no** eQTL evidence in any
   of the tested tissues and proteins that **could not be tested** (chrX, or gene absent from
   a tissue's data).
3. **Standalone eQTL vs disease (genome-wide, no protein layer)** — independently of the
   UKB-PPP protein panel (~2,940 proteins), scans the whole genome (~20,000+ genes, using
   `TSS = pos - tss_distance` derived directly from the eQTL table) for genes near
   genome-wide-significant disease loci, per tissue, then runs the same coloc/HEIDI/MR/plotting
   stage on those candidates only.
4. **Report generation** — every stage above produces its own PDF (summary tables, LD-colored
   regional plots, HEIDI plots, MR scatter plots, Z×Z plots); a final stage merges all
   available sections into one combined PDF with a cover page and section dividers.

Everything (screening, coloc/HEIDI/MR stages) is shardable across N cores via `--shard-index`/
`--shard-count`, and `run_full_pipeline.sh` orchestrates the whole thing end-to-end, including
resuming from partially-completed runs.

## Requirements

**Data** (not included — bring your own):
- A pQTL summary-stats catalog (built for UKB-PPP; any large-scale pQTL panel with per-protein
  cis/trans summary stats would work with light adaptation of the DuckDB catalog schema).
- GTEx v8 eQTL all-pairs files (`<Tissue>.allpairs.txt.gz`, from the GTEx portal) plus the GTEx
  variant reference with rsIDs and a gene table. `scripts/build_gtex_parquet.py` converts them
  once into the Parquet layout the pipeline reads (about 4 GB per tissue; about 3 minutes per
  tissue; layout in `docs/gscan_coloc_mr_pipeline.md`). Set `GTEX_PARQUET_DIR` to point at the
  result. Adding a tissue later is: drop its file in the raw folder and rerun the build script.
- Outcome GWAS summary stats (disease or continuous trait) in hg19 or hg38. Tell the loader which
  (`build_gwas_parquet.py --build hg19|hg38`); it fills in both `pos19` and `pos38` by looking up
  each rsID in the variant map, so rows without an rsID have no position in the other build. The
  pQTL and GTEx data are hg38. The coloc stage windows the pQTL in hg38 and takes the outcome
  window from the pQTL's own converted hg19 positions, so that stage never applies a window across
  builds (see gotcha 11 in `docs/gscan_coloc_mr_pipeline.md`).
- A PLINK-compatible LD reference panel matching your GWAS population, for the HEIDI test and
  LD-colored regional plots.

**Software**:
- Python 3.9+, packages in `requirements.txt`
- R 4.x with packages installed by `scripts/install_r_packages.R`
  (`coloc`, `TwoSampleMR`, `genetics.binaRies`, `ieugwasr`, `data.table`, `ggplot2`, `dplyr`)
- PLINK (via `genetics.binaRies` or your own install) on `PATH`

## Usage

```bash
Rscript scripts/install_r_packages.R
pip install -r requirements.txt

bash scripts/run_full_pipeline.sh \
  --trait-view my_trait \
  --outcome-label "My Trait" \
  --outcome-type cc \
  --outcome-case-fraction 0.15 \
  --n-cores 20 \
  --tissues Liver,Whole_Blood \
  --eqtl-disease
```

Choosing eQTL tissues — `--tissues` applies to every eQTL step:

```bash
python3 scripts/gtex_store.py --list              # tissue names and sample sizes
--tissues all                                     # default: every converted tissue
--tissues Liver,Whole_Blood                       # a list
--tissues @my_tissues.txt                         # one name per line, # for comments
```

Key flags: `--skip-overlaps` / `--skip-coloc-mr` / `--skip-eqtl` to resume a partially-completed
run without redoing finished stages; `--tissues` to choose the eQTL tissues (see above);
`--eqtl-disease` to also run the standalone genome-wide eQTL comparison on those tissues
(`--eqtl-disease-tissue <list>` gives it a different list; `--eqtl-disease-only` runs just that scan and
produces just its report); `--skip-eqtl-disease-existing` to
skip any standalone eQTL tissue whose results already exist on disk.
`--finemap` (every genome-wide-significant locus of the trait) or `--finemap-region 11:113073031-114073031:DRD2` (named hg38 regions) adds
SuSiE-RSS fine-mapping with credible sets, `--finemap-only` runs just that; see the fine-mapping section of the pipeline doc. Tissue names are checked
before anything runs, so a typo stops the run immediately. Re-running a trait overwrites its
earlier reports. See `scripts/run_full_pipeline.sh` for the full flag
list and `docs/gscan_coloc_mr_pipeline.md` for a detailed methods write-up (HEIDI test internals,
window-sensitivity sweep, three-way triangulation walkthrough, LD-coloring, gotchas encountered
while building this).

## Layout

```
scripts/   all pipeline scripts (Python + R + orchestrator shell script)
docs/      methods writeup + pipeline diagram
CHANGELOG.md
```

Only chromosomes 1–22 are analysed for eQTLs: chrX has no rsIDs in the GTEx reference, and
variants are matched across datasets by rsID.

Scripts assume a working directory with `db/` (DuckDB catalogs + intermediate Parquet/CSV) and
an LD reference directory alongside them — adjust `ROOT` in `run_full_pipeline.sh` and the
DuckDB paths in `scripts/query_helpers.py` for your own layout.
