# TRIAD

**T**riangulating **R**NA, **I**nherited proteins, **A**nd **D**isease

A genetic-evidence-first pipeline that triangulates plasma protein QTLs (pQTL, e.g. UKB-PPP),
tissue-specific expression QTLs (eQTL, e.g. GTEx v8), and disease/trait GWAS to find proteins
and genes with genuine causal evidence for a phenotype — colocalization + HEIDI + Mendelian
Randomization, all the way from raw summary stats to one combined PDF report.

## Why "genetic evidence first"

Running coloc/HEIDI/MR on every protein or every gene against every outcome is expensive and
mostly wasted: most (protein, disease) or (gene, disease) pairs have no shared signal at all.
TRIAD screens first — cheap, indexed DuckDB queries, no PLINK — to find candidates where both
sides of a comparison already have a genome-wide-significant signal in the same locus, and only
runs the expensive stages (colocalization, HEIDI, LD lookups, MR, plotting) on those candidates.

## What it does

1. **pQTL vs disease** — genome-wide overlap scan, then sharded `coloc.abf` + HEIDI + MR with a
   window-size sensitivity sweep (150kb / 500kb / 1Mb), for every protein with genetic evidence
   on both the exposure and outcome side.
2. **Protein pQTL × eQTL × disease triangulation** — for proteins with pQTL-disease evidence,
   screens all GTEx tissues for cis-eQTL evidence at that locus, then runs full 3-way
   harmonization + pairwise coloc/HEIDI (pQTL-disease, pQTL-eQTL, eQTL-disease) + MR in both
   directions (pQTL→disease, eQTL→disease, TWAS-style) for every tissue with evidence. Reports
   the best tissue per protein, and separately flags proteins with **no** eQTL evidence in any
   of the tested tissues.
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
- Per-tissue GTEx (or other eQTL) DuckDBs, each with an `eqtls` table
  (`tissue, gene_id, rsid, chr, pos, ref, alt, slope, slope_se, pval_nominal, maf, ma_samples,
  ma_count, tss_distance`) and a `genes` table (`gene_id, gene_name, biotype, description`),
  indexed on `(chr, pos)`, `gene_id`, and `rsid`.
- Outcome GWAS summary stats (disease or continuous trait), harmonized to hg19 `pos19` (the
  pipeline derives comparison windows from the exposure's own observed position range to avoid
  build-mismatch bugs — see `docs/gscan_coloc_mr_pipeline.md`).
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
  --eqtl-disease-tissue all
```

Key flags: `--skip-overlaps` / `--skip-coloc-mr` / `--skip-eqtl` to resume a partially-completed
run without redoing finished stages; `--eqtl-disease-tissue <name|all|comma-list>` to opt into
the standalone genome-wide eQTL comparison; `--skip-eqtl-disease-existing` to skip any
standalone eQTL tissue whose results already exist on disk (useful when re-running at larger
scope, e.g. adding more tissues later). See `scripts/run_full_pipeline.sh` for the full flag
list and `docs/gscan_coloc_mr_pipeline.md` for a detailed methods write-up (HEIDI test internals,
window-sensitivity sweep, three-way triangulation walkthrough, LD-coloring, gotchas encountered
while building this).

## Layout

```
scripts/   all pipeline scripts (Python + R + orchestrator shell script)
docs/      methods writeup + pipeline diagram
```

Scripts assume a working directory with `db/` (DuckDB catalogs + intermediate Parquet/CSV) and
an LD reference directory alongside them — adjust `ROOT` in `run_full_pipeline.sh` and the
DuckDB paths in `scripts/query_helpers.py` for your own layout.
