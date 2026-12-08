# UKB-PPP × outcome-trait coloc + MR pipeline

**Status:** pipeline built, generalized, and validated end-to-end. First full run was
against GSCAN `DrinksPerWeek` on a 19-protein pilot; every script now takes the
trait as a parameter, so running it on a different trait is a documented,
copy-pasteable sequence of commands — see
[Running this on a new trait](#running-this-on-a-new-trait), written for Kurt.
Since the prostate cancer run, the pipeline also runs a HEIDI test per protein
(see [The HEIDI test](#the-heidi-test)), defaults to a narrower ±150kb coloc
window (see [Choosing a window size](#choosing-a-window-size)), and supports
`--direction reverse` for locus-restricted reverse MR (see
[Reverse MR](#reverse-mr---direction-reverse)).

Everything is wired together by `scripts/run_full_pipeline.sh` (protein
colocalisation, an eQTL screen across tissues, three-way triangulation, an
optional standalone eQTL-vs-disease scan, one combined PDF). eQTL data comes
from Parquet files read through `scripts/gtex_store.py`, and `--tissues`
chooses which tissues to use — see [eQTL data and tissue selection](#eqtl-data-and-tissue-selection).

## What this does

For a chosen outcome GWAS trait, against the UKB-PPP Olink pQTL panel:

1. **Find candidate proteins** — collapse the trait's genome-wide significant SNPs
   to independent lead loci, then check every gene in the full 2940-protein panel
   for proximity to one of those loci (no pQTL data needs to be loaded yet).
2. **Load pQTL data** for the candidates that look worth it.
3. **Colocalization** (`coloc::coloc.abf`) — does the protein's cis-pQTL signal and
   the trait's signal in this region share a single causal variant? Default window
   is now **±150kb around the gene body (300kb total)** — see
   [Choosing a window size](#choosing-a-window-size) for why, and the trade-off it
   creates.
4. **Mendelian Randomization** (`TwoSampleMR`) — using the protein's genome-wide
   significant, LD-clumped cis-pQTLs as instruments, is there evidence the protein
   causally affects the trait? Default direction is **protein → trait**; pass
   `--direction reverse` to instead test **trait → protein** (locus-restricted, see
   [Reverse MR](#reverse-mr---direction-reverse)).
5. **HEIDI test** — an independent check of the same shared-causal-variant question
   coloc asks, using the SMR-style ratio test (Zhu et al. 2016) instead of coloc's
   Bayesian model. See [The HEIDI test](#the-heidi-test).
6. **Plots** — a stacked regional association plot (pQTL vs GWAS, sentinel SNP in
   red), an MR scatter plot (≥2 instruments), a Z×Z standardized-effect scatter,
   and a HEIDI plot (SMR ratio vs LD r² to the top SNP).

"Significant" hits (candidates worth writing up) require **both**: coloc
`PP.H4 > 0.8` *and* an MR p-value below a Bonferroni threshold (`0.05 / n_proteins
tested`). A non-significant HEIDI test (p ≥ 0.01) on top of that is the strongest
possible combined evidence — see [The HEIDI test](#the-heidi-test).

## Pipeline diagram

![Pipeline logic diagram](pipeline_diagram.png)

Source: `docs/pipeline_diagram.dot` (Graphviz — `dot -Tpng pipeline_diagram.dot -o pipeline_diagram.png` to regenerate after editing). Drawn for the GSCAN run specifically, but every box generalizes — "GSCAN" in the diagram means "whichever trait view you point the pipeline at."

## Running this on a new trait

Everything below is copy-pasteable. Replace `MY_TRAIT` with a short name of your
choosing (used as a folder name and catalog view name — stick to letters,
numbers, underscores). All commands run from `/Volumes/Elements/protein_PPP/`.

**0. One-time environment check** (skip if you've already run this pipeline once
and nothing's changed): R, the R packages, and the LD reference should already
be in place from the first run. Sanity check:

```bash
env PATH="/opt/homebrew/bin:/opt/homebrew/sbin:/usr/bin:/bin:/usr/sbin:/sbin" \
  Rscript -e 'for (p in c("coloc","TwoSampleMR","ieugwasr","genetics.binaRies","data.table","ggplot2","dplyr")) cat(p, ":", requireNamespace(p, quietly=TRUE), "\n")'
ls ld_reference/EUR.bed ld_reference/EUR.bim ld_reference/EUR.fam
```
If any package prints `FALSE`, see `scripts/install_r_packages.R` and gotcha #4
below (the conda `curl-config` issue) before troubleshooting further.

**1. Convert your trait's summary stats into the database.**

```bash
python3 scripts/build_gwas_parquet.py /path/to/your_trait_sumstats.tsv.gz \
  --trait-name MY_TRAIT --build hg19 \
  --chrom-col CHR --pos-col BP --rsid-col SNP \
  --effect-allele-col A1 --other-allele-col A2 --eaf-col FREQ \
  --beta-col BETA --se-col SE --pval-col P --n-col N
```
Run with `--dry-run` first if you're not sure your `--*-col` flags are right —
it prints what it resolved without touching any data. If your file already
matches GSCAN's exact column layout, use `--preset gscan` instead of the
`--*-col` flags. `--build hg38` if that's what your file is in — either way,
the tool backfills the position you're missing via `variant_map`, so this step
matters: it's what lets the harmonization step in stage 4 match variants by
rsid regardless of which build your trait shipped in.

This registers a `MY_TRAIT` view in the catalog — confirm it worked:
```bash
python3 -c "import duckdb; con = duckdb.connect('/Users/josh/.ukbppp/catalog.duckdb', read_only=True); print(con.sql('SELECT count(*) FROM MY_TRAIT').fetchone())"
```

**2. Find candidate proteins.**

```bash
python3 scripts/find_overlaps.py --trait-view MY_TRAIT --out db/MY_TRAIT_candidate_proteins.csv
```
Prints the candidate table and saves it. If it prints 0 candidates, your trait
may have very few genome-wide-significant loci, or `--window-bp` (default
1Mb) may need to be wider — check `trait_log10p` in the printed table to see
whether the trait has any strong loci at all first.

**3. Load pQTL data for the candidates.** Look at the CSV from step 2, pick the
proteins worth analyzing (all of them, or a curated subset — tight `dist_bp` and/or
known trait biology are good filters, same as was done for GSCAN), find their
tar files, and load them:

```bash
ls *"OID12345"*.tar   # repeat per candidate protein's OID (from the candidates CSV) to find its tar filename
python3 scripts/build_assoc_batch.py --batch-id NNNN <tar files, space separated>
```
Pick a `--batch-id` you haven't used before (check `ls db/assoc/chrom=1/` for
existing `batch_*.parquet` names). Skip any protein already loaded — check with
`python3 -c "import duckdb; print(duckdb.connect('/Users/josh/.ukbppp/catalog.duckdb', read_only=True).sql(\"SELECT DISTINCT protein_id FROM assoc\").df())"`.

**4. Harmonize.**

```bash
python3 scripts/prepare_coloc_mr_inputs.py --trait-view MY_TRAIT \
  --candidates-csv db/MY_TRAIT_candidate_proteins.csv
```
Writes one CSV per protein to `db/coloc_mr_inputs/MY_TRAIT/`, skipping any
candidate not yet loaded in `assoc` (it tells you which, so you can go back to
step 3). Default `--cis-window-bp` is `150000` (±150kb, 300kb total) — see
[Choosing a window size](#choosing-a-window-size) if a locus needs wider
context (widen with e.g. `--cis-window-bp 500000`).

**5. Coloc + MR + plots.**

```bash
env PATH="/opt/homebrew/bin:/opt/homebrew/sbin:/usr/bin:/bin:/usr/sbin:/sbin" \
  Rscript scripts/run_coloc_mr.R --input-dir db/coloc_mr_inputs/MY_TRAIT \
    --outcome-name "My Trait" --outcome-id MY_TRAIT
```
The `PATH` override matters — see gotcha #4. Add `--outcome-type cc
--outcome-case-fraction <cases/total>` if the outcome is a binary/disease
trait rather than continuous (see [Case-control outcome traits](#case-control-outcome-traits)
below). Add `--direction reverse` to test trait → protein instead of the
default protein → trait (see [Reverse MR](#reverse-mr---direction-reverse)).
Writes `db/results/MY_TRAIT/{coloc_results.csv, mr_results.csv,
heidi_results.csv, summary_table.csv, coloc_and_mr_hits.csv}` and
`db/results/MY_TRAIT/plots/*_regional.png` / `*_mr_scatter.png` /
`*_heidi_plot.png`. Read `summary_table.csv` first — it's the coloc+MR+HEIDI
results joined into one table, sorted by MR p-value. MR method names are
abbreviated here (`IVW`, `WR`) to keep the table narrow; the raw
`mr_results.csv` still has the full TwoSampleMR method names.

**6. PDF report (recommended - this is what to hand someone to read).**

```bash
python3 scripts/generate_report_pdf.py --trait-view MY_TRAIT --outcome-label "My Trait"
```

Writes `db/results/MY_TRAIT/report.pdf`: a title/methods page, a summary
table of every protein tested, and one page per "protein of interest" with
its regional plot, MR scatter plot, and a Z×Z diagnostic plot (generated
automatically here if missing - no need to run step 6b separately for these
proteins). "Of interest" = `pval < bonferroni` OR `PP.H4.abf > 0.5`
(deliberately looser than the strict hit bar - see
[Why zero hits](#why-zero-hits-and-what-to-do-about-it)); tune with
`--pp4-threshold`.

**6b. (Optional) Z×Z diagnostic plot for one specific protein** not already
covered by the PDF (e.g. to sanity-check a candidate that didn't make the
"of interest" cut):

```bash
python3 scripts/plot_zz.py db/coloc_mr_inputs/MY_TRAIT/<protein>.csv \
  --protein-label <SYMBOL> --outcome-label "My Trait" \
  --out db/results/MY_TRAIT/plots/<protein>_zz_plot.png
```

**7. Interpret.** Start with `report.pdf` (or `db/results/MY_TRAIT/summary_table.csv`
directly). Anything with `PP.H4.abf > 0.8` and `pval < p_bonferroni_threshold`
is a strict hit (`coloc_and_mr_hits.csv` has these pre-filtered). If nothing
clears that bar — which is what happened on the GSCAN pilot, both at 19 and
at full 129-candidate scale — don't stop there: check the regional plots for
the best near-misses (high PP4, low MR p) for the two-peak pattern described
below, and check the Z×Z plots as a second opinion before concluding there's
really nothing there.

### How long this takes

Timed end-to-end on GSCAN DrinksPerWeek against the full 2940-protein
database (129 candidate proteins from `find_overlaps.py`, 121 with usable
overlap): **step 4 (extraction) took 396s, step 5 (coloc+MR+plots) took
314s - 710s (~12 min) total**, i.e. roughly **5.5s/protein** end-to-end. Step
5 is fast regardless of database size (it works from the small
already-extracted CSVs, not the network drive). Step 4's rate is
network/file-count bound - see the compaction note below if it's slower than
this for a new trait.

This pipeline is candidate-driven (only proteins near a genome-wide-
significant locus for the trait go through steps 4-5), not "run coloc/MR
against all 2940 proteins unconditionally" - the number of candidates depends
on how many loci the trait has, not on the size of the protein panel. Use the
~5.5s/protein rate above to estimate a new trait's runtime once
`find_overlaps.py` tells you its candidate count.

**A performance note for future large batch loads:** `db/assoc/` currently
has ~60 Parquet files per chromosome (one per load batch from
`build_full_database.py`, which loaded the panel in batches of 25). DuckDB
has to open/plan across all of them for any query against that chromosome,
which is most of where step 4's 396s goes. `scripts/compact_assoc.py`
consolidates each chromosome down to one file - a good idea to run once
(one-time, ~1.1TB rewrite, expect a similar order of magnitude to the
original load) before the next trait, since it speeds up every future query,
not just this pipeline's.

## Result on the GSCAN DrinksPerWeek pilot (19 proteins)

**Zero proteins clear the strict PP4>0.8 AND Bonferroni-MR bar.** That is a real,
reportable outcome, not a pipeline failure — see [Why zero hits](#why-zero-hits-and-what-to-do-about-it) below for exactly why, and what to change to fix it.

The standout is **APOBR** (Apolipoprotein B receptor):

| protein | mr_method | n_instruments | beta | se | pval | coloc PP4 | coloc PP3 |
|---|---|---|---|---|---|---|---|
| **APOBR** | IVW | 8 | 0.0130 | 0.0019 | **2.3×10⁻¹²** | **0.726** | 0.274 |
| SULT1A1 | Wald ratio | 1 | 0.127 | 0.021 | 1.2×10⁻⁹ | 0.134 | 0.866 |
| TP53 | Wald ratio | 1 | -0.149 | 0.033 | 7.3×10⁻⁶ | 0.449 | 0.536 |
| KLB | IVW | 8 | 0.040 | 0.016 | 0.012 (n.s. after correction) | 0.000 | 1.000 |

Full table: [`db/results/gscan_drinksperweek/summary_table.csv`](../db/results/gscan_drinksperweek/summary_table.csv).
All 19 proteins' plots: [`db/results/gscan_drinksperweek/plots/`](../db/results/gscan_drinksperweek/plots/).

APOBR has a highly consistent MR signal across IVW, MR-Egger, and weighted median
(all same direction and similar magnitude — see
`APOBR_Q0VD83_OID30246_v1_mr_scatter.png`), and a coloc PP4 of 0.73 — short of the
0.8 cutoff, but the closest of any protein tested, and for a concrete, addressable
reason (below).

### Why zero hits, and what to do about it

The regional plot for APOBR
(`db/results/gscan_drinksperweek/plots/APOBR_Q0VD83_OID30246_v1_regional.png`)
shows the actual cause: the ±1Mb window used for every protein contains **two
distinct association peaks** in both the pQTL and the GWAS track, not one.
`coloc.abf` assumes a single causal variant per window — when a window
genuinely contains more than one independent signal, probability mass gets
pulled from PP4 (shared single variant) into PP3 (both traits have a signal,
but not the same variant), even when the *lead* peaks visually line up. This
is a well-known limitation of `coloc.abf` specifically (not of colocalization
testing in general), and it's consistent with what's in this data: 8 of 19
proteins show PP3 ≈ 1.0.

Two concrete fixes, in order of effort:

1. **Narrow the window.** Re-run with `--cis-window-bp 200000` (or similar) in
   step 4 above, centered on each locus's own lead SNP, instead of the full
   gene-body ±1Mb used here. Cheap to try, no new dependencies.
2. **Use `coloc.susie`** instead of `coloc.abf`. This allows multiple causal
   variants per window and reports PP4 per variant pair rather than one number for
   the whole region. It needs an LD matrix for both traits — the 1000G EUR
   reference downloaded for this pipeline (`ld_reference/EUR.{bed,bim,fam}`) can
   supply that. More faithful, more work to wire up.

Given how close APOBR already is (0.73) and how textbook its multi-peak structure
looks, **option 1 on APOBR alone is the highest-value next step** — a very
plausible way to cross the 0.8 threshold with an hour of work.

### Choosing a window size

The default cis window changed from ±1Mb to **±150kb (300kb total)** around
the gene body. Rationale: `coloc.abf` assumes one causal variant per window,
so a wide window is more likely to catch a second, independent signal and
pull probability mass from PP4 into PP3 (see
[Why zero hits](#why-zero-hits-and-what-to-do-about-it) above — this is
exactly the APOBR problem). Narrowing the window is the cheapest fix for
that, and 150kb is a reasonable default: wide enough to hold most cis-pQTL
LD blocks, narrow enough to usually exclude a second locus.

**The trade-off: a locus whose GWAS signal peaks more than 150kb from the
gene body will get 0 overlapping variants and be silently skipped** —
`prepare_coloc_mr_inputs.py` prints `0 overlapping variants in cis window -
skipped` for each one, and it never reaches the R stage, so it won't appear
in `summary_table.csv` at all (not even as a poor result — it's just absent).
This is a real cost, not a hypothetical one: on the prostate cancer rerun
with the new default, 2 of the 3 previously-confirmed 1Mb-window hits
(TSPAN1, LIF — signal peaks 239kb and 224kb from the gene body) disappeared
for exactly this reason, while the third (BTN2A1, 516kb away but with a wide
LD tail reaching into the narrower window) survived and got *better* (PP4
0.944 → 0.984) plus a passing HEIDI test.

**If a candidate matters and doesn't show up in the narrow-window run**,
check its `dist_bp` in the candidates CSV from step 2 (`find_overlaps.py`'s
output already has this) before assuming it's a true negative — a large
`dist_bp` means the narrow window is the reason, not the biology, and it's
worth a one-off re-run with a wider `--cis-window-bp` for that protein alone
rather than concluding there's no signal.

### Window sensitivity sweep (`--window-sizes`)

Rather than trust one window size, `run_coloc_mr.R --window-sizes
"150000,500000,1000000"` runs coloc+MR+HEIDI at all three radii for every
protein and reports all three numbers, so "is this hit real" doesn't depend
on having guessed the right window up front:

```bash
python3 scripts/prepare_coloc_mr_inputs.py --trait-view MY_TRAIT \
  --candidates-csv db/MY_TRAIT_candidate_proteins.csv --cis-window-bp 1000000
env PATH="/opt/homebrew/bin:/opt/homebrew/sbin:/usr/bin:/bin:/usr/sbin:/sbin" \
  Rscript scripts/run_coloc_mr.R --input-dir db/coloc_mr_inputs/MY_TRAIT \
    --outcome-name "My Trait" --outcome-id MY_TRAIT \
    --window-sizes "150000,500000,1000000"
```

Extraction must be pulled at (at least) the **widest** radius you plan to
test - `run_coloc_mr.R` subsets that same extraction down to each smaller
radius itself (via each variant's `pos38` against the `gene_start`/
`gene_end` columns `prepare_coloc_mr_inputs.py` now writes into every
protein's CSV), it does not re-query the catalog per window size. Radii are
bp **radius** (±each side), matching `--cis-window-bp`'s existing meaning -
`"150000,500000,1000000"` means 300kb/1Mb/2Mb total windows.

Output: `window_sensitivity.csv` (one row per protein × window size - PP4,
PP3, primary MR method/nsnp/beta/pval, HEIDI p/nsnp; `n_variants=0` marks a
window where extraction found no overlap at all) alongside the usual
`coloc_results.csv`/`mr_results.csv`/`heidi_results.csv`/`summary_table.csv`.
Full plots (regional/scatter/Z×Z/HEIDI) are only generated once per protein,
at whichever window actually shows a signal there - **not** always the
smallest/primary one. Concretely: if a protein is "of interest" (PP4>0.5 or
MR p<Bonferroni) at the primary window, that's the one shown, exactly as in
single-window mode; if it's *only* of interest at a wider window, the
narrowest window where it qualifies gets the full plot treatment instead, so
a protein whose real signal only shows up outside the default window still
gets a page in the report rather than silently vanishing (a `Plots shown at
Xkb window - not of interest at the default window` note appears on its
page). This costs real compute - clumping and HEIDI's LD-neighbor selection
are genuinely rerun per window, since the available variant pool differs -
budget roughly 2-3x a single-window run's R-stage time for a 3-window sweep.
`summary_table.csv` gains `featured_window_bp`/`is_primary_window` columns
in sweep mode so it's always clear which window a given row's plots/stats
came from; `generate_report_pdf.py` picks these up automatically (no flags
needed) and prints a compact per-window comparison line on every protein
page it renders.

### The HEIDI test

`run_coloc_mr.R` runs a HEIDI test (Zhu et al. 2016 SMR/HEIDI methodology —
see `/Users/josh/Downloads/MR_Coloc_HEIDI_Guide.pdf` for the full writeup)
for every protein, independent of coloc and MR, as a second opinion on the
same underlying question: does the protein's pQTL signal and the outcome
trait's signal here share one causal variant?

Unlike coloc (which uses the whole window) and MR (which uses LD-clumped,
near-independent instruments), HEIDI deliberately uses **LD-correlated**
neighbors of the pQTL's own top SNP — SNPs with r² between 0.05 and 0.9
against the top SNP, capped at 20 total (ranked by pQTL significance when
there are more candidates than that). For each one it computes an SMR-style
ratio `b_xy = beta_outcome / beta_exposure` (the delta-method variance is in
`bxy_stats()`); if there's truly one shared causal variant, LD makes every
neighbor's ratio estimate the same underlying effect, so the ratios cluster
tightly. If there are two distinct causal variants nearby, the ratios drift
apart as r² to the top SNP decreases. The test statistic is a weighted sum of
correlated chi-squares (correlated because the neighbor SNPs are themselves
in LD with each other, not just with the top SNP) — this needs the
**Davies method** (`CompQuadForm::davies()`) for an exact p-value; a naive
independent-chi-square sum would be wrong.

**p < 0.01 = FAIL** (reject the shared-variant hypothesis — ratios drifted
more than LD alone explains, consistent with two distinct causal variants).
**p ≥ 0.01 = PASS** (consistent with one shared variant). Needs ≥3 usable
SNPs (top + 2 neighbors) or it's not computed (`heidi_pvalue` is blank) — a
locus with very little nearby LD-correlated signal just doesn't have enough
information for this specific test, independent of whether coloc/MR found
something.

HEIDI always anchors on the protein's **own top cis-pQTL SNP**, regardless of
`--direction` — it's testing a property of the pQTL/outcome signal pair
itself, not of whichever direction MR happens to be run in.

**Reading coloc and HEIDI together**: if PP4 is high *and* HEIDI is
non-significant, that's stronger combined evidence than either alone (they
ask the same question with different assumptions and agree). If they
disagree — e.g. high PP4 but HEIDI fails — treat it as worth a closer manual
look (regional plot, wider window) rather than trusting either number
blindly.

### Reverse MR (`--direction reverse`)

Default (`--direction forward`, or omit the flag) is **protein → outcome**:
cis-pQTLs are the instruments, the outcome trait is what's being tested for
a causal effect. `--direction reverse` flips this to **outcome → protein**:
genome-wide-significant instruments from the *outcome* trait, clumped the
same way, restricted to the protein's own cis window, testing whether the
outcome trait causally affects the protein's expression level.

This is a **locus-restricted** reverse MR (only instruments inside this one
protein's cis window are considered), not a genome-wide reverse MR scan — it
answers "at this specific locus, does the relationship look more like
protein→trait or trait→protein", not "does this trait affect this protein
anywhere in the genome." Useful as a companion sanity check on a forward-MR
hit (classic MR logic: if the reverse direction shows an equally strong or
stronger effect, reverse causation is a live concern for interpreting the
forward result), not a replacement for a proper genome-wide bidirectional MR
study.

### Supporting diagnostic: the Z×Z plot

`scripts/plot_zz.py` gives a second, independent look at the same question,
outside of `coloc.abf`'s single-causal-variant assumption. For every harmonized
SNP in a protein's cis window it computes a genotype-SD-standardized effect,
`z = beta × sqrt(2·af·(1-af))`, per trait (using each trait's own allele
frequency), then plots exposure-z vs outcome-z. If two traits share a causal
signal, LD drags every SNP in the region onto the same line through the origin
(the slope approximating the underlying causal effect); if they don't, the two
z's are uncorrelated.

For APOBR (`APOBR_Q0VD83_OID30246_v1_zz_plot.png`, 4930 SNPs, 263 genome-wide-
significant in both traits) the fit is strikingly tight — not just at the
genome-wide-significant tails, but through the *entire* cloud of sub-threshold
SNPs, which is exactly the pattern a single shared causal variant produces via
LD. This is arguably more convincing by eye than the PP4=0.726 number, and
reinforces that the coloc window-size issue above (not a real absence of shared
signal) is what's holding APOBR under the 0.8 cutoff.

All 19 proteins have a Z×Z plot in `db/results/gscan_drinksperweek/plots/*_zz_plot.png`,
and the cross-check is reassuring rather than contradictory:

- **KLB** (`KLB_Q86Z14_OID20888_v1_zz_plot.png`) is loose and shows two
  separate clusters among the 163 both-significant SNPs with visibly different
  slopes — this visually confirms coloc's PP3≈1.0 call (genuinely two distinct
  signals in the window), rather than the window-size artifact seen in APOBR. So
  despite KLB being the strongest *prior* candidate (beta-Klotho is the most
  established alcohol-consumption gene in the literature), this data doesn't
  support treating it as a coloc window-size false negative the way APOBR is.
- **SULT1A1** (`SULT1A1_P50225_OID21031_v1_zz_plot.png`) sits in between: its
  263 both-significant SNPs (red) do fall on a fairly tight line, consistent
  with its moderate PP4=0.134, but a second, off-diagonal cluster among the
  sub-threshold SULT1A1-only SNPs (blue) explains why PP4 isn't higher — a
  narrower window might resolve this one similarly to APOBR.
- Most of the remaining 16 proteins have few or zero SNPs significant in both
  traits (0-30), i.e. weak or absent pQTL signal overlapping the DrinksPerWeek
  locus at all — not really coloc candidates regardless of window size.

Net: **APOBR remains the one clear case where the low PP4 looks like a
`coloc.abf` artifact rather than a true negative** — worth prioritizing for the
window-narrowing re-run before spending `coloc.susie` effort on anything else
in this batch.

## Data and environment

- **Exposure**: UKB-PPP Olink pQTL summary stats, queryable via a DuckDB catalog
  at `/Users/josh/.ukbppp/catalog.duckdb` (views over Parquet on the external
  drive — see `scripts/query_helpers.py` for the Python query API). Currently
  loaded: **all 2940/2940 proteins** (full panel load completed - see
  `db/etl_state.json` and `scripts/build_full_database.py` for how, including
  a memory-safety fix worth reading if reloading is ever needed).
- **Outcome traits**: any GWAS summary stats file, converted via
  `scripts/build_gwas_parquet.py` into `db/outcome_gwas/<trait-name>/` and
  registered as a catalog view of the same name (see
  [Running this on a new trait](#running-this-on-a-new-trait)). GSCAN
  `DrinksPerWeek.txt.gz` (hg19/GRCh37, confirmed via the ADH1B rs1229984
  coordinate) is loaded as `gscan_drinksperweek`.
- **LD reference**: 1000 Genomes Phase 3, EUR subset (503 samples, 8.55M
  variants), at `ld_reference/EUR.{bed,bim,fam}` — downloaded from
  `fileserve.mrcieu.ac.uk` (the standard reference used by `ieugwasr`/
  `TwoSampleMR`), full 5-population bundle discarded after extracting EUR.
- **R packages**: `coloc`, `TwoSampleMR`, `ieugwasr`, `genetics.binaRies`,
  `data.table`, `ggplot2`, `dplyr`, `CompQuadForm` (Davies method, for the
  HEIDI p-value). R 4.6.1 via Homebrew.
- **PLINK**: the x86_64 PLINK 1.9 binary bundled by `genetics.binaRies` (runs
  fine under Rosetta on Apple Silicon) — **not** the native ARM `plink2` from
  Homebrew, which was tried first but produces clump output in a format
  `ieugwasr::ld_clump()` can't parse (see gotchas below).

## Gotchas found and fixed (read before changing anything)

These cost real time to diagnose; worth knowing before extending the pipeline.

1. **DuckDB can't write to this drive.** It's an SMB share (`//josh@192.168.1.116/Elements`)
   and doesn't support the file locks DuckDB's writer requires — even a plain
   `COPY ... TO 'file.parquet'` fails with an `IO Error`. Fix: use DuckDB only for
   reads/transforms (`.sql(...).to_arrow_table()`), write with `pyarrow`/`pandas`
   instead. Already handled everywhere in `scripts/`.
2. **AppleDouble junk files.** macOS silently creates `._<name>` sidecar files
   when writing to this share. A naive `glob("*.parquet")` picks them up as fake
   (empty/corrupt) parquet files and DuckDB chokes on them. Fix: filter/delete
   `._*` after every write (see `real_parquet_files()` in
   `build_assoc_batch.py`).
3. **Hive-partition type inference bug.** DuckDB infers a partition column's type
   from the directory names themselves. `assoc`/`sig_hits`/`variant_map` have a
   `chrom=X` directory so DuckDB correctly infers VARCHAR; an autosomes-only
   outcome trait has no chrom=X, so *every* directory name looks numeric and
   DuckDB silently infers BIGINT — breaking `"4" == 4`-style string comparisons
   against other tables. Fix: always pass `hive_types={'chrom':'VARCHAR'}`
   explicitly when creating a `read_parquet` view. Applied to every view in
   `/Users/josh/.ukbppp/catalog.duckdb`.
4. **conda's `curl-config` breaks R package compilation.** `curl-config` resolves
   to `/opt/homebrew/Caskroom/miniconda/base/bin/curl-config` (ahead of the
   system one on `PATH`), which reports conda's lib directory as a link path.
   The R `curl` package then links against conda's *relocatable* `libz`
   (`@rpath/libz.1.dylib`) without getting the matching rpath, so it fails to
   load — which cascades to `httr`, `ieugwasr`, and `TwoSampleMR` all failing to
   install with unhelpful "dependency not available" errors. Fix: install (and
   always run) R with conda's bin directories stripped from `PATH`:
   `env PATH="/opt/homebrew/bin:/opt/homebrew/sbin:/usr/bin:/bin:/usr/sbin:/sbin" Rscript ...`
5. **PLINK2's `--clump` output isn't what `ieugwasr` expects.** `ieugwasr::ld_clump()`
   was written against PLINK 1.9's `.clumped` output format. The native ARM
   `plink2` (installed via `brew install plink-ng`) writes `.clumps` (different
   name, different columns) and `ld_clump()` fails with a cryptic "cannot open
   the connection" — silently falling back to a single instrument for every
   protein if you don't check for it, which defeats the entire point of having
   an LD reference. Fix: use the x86_64 PLINK 1.9 binary bundled by
   `genetics.binaRies::get_plink_binary()` — it runs fine under Rosetta and
   produces the format `ieugwasr` expects.
6. **Fusion-protein names break naive filename parsing.** The tar file for the
   EBI3/IL27 heterodimer is `EBI3_IL27_Q14213_Q8NEV9_OID21389_v1_Oncology.tar` —
   both the gene-symbol and UniProt fields contain underscores, so splitting the
   filename positionally (`gene_uniprot_OID_v#_panel`) mis-parses it. Fix:
   extract just the `OID#####` token (always unique, never contains an
   underscore) and look up `protein_id` from `db/protein.parquet` by that —
   see `_load_oid_to_protein_id()` in `build_assoc_batch.py`.
7. **DuckDB's CSV type inference gives a numeric `chrom` column too.** Same
   family of bug as #3, different code path: DuckDB's CSV reader infers a
   column's type from a sample of the data, not just directory names — an
   autosomes-only sumstats file (chr1-22, no chrX) makes the raw `chrom`
   column look purely numeric, so DuckDB infers `BIGINT` and any string
   function (`regexp_replace`, etc.) on it fails until it's explicitly
   `CAST(... AS VARCHAR)` first. Fixed in `build_gwas_parquet.py`'s
   `normalize_chrom_expr()`.
8. **A join can silently reorder rows — never carry a pre-join array past a
   join.** `build_gwas_parquet.py`'s variant_map-enrichment step originally
   captured the native position column as a PyArrow array *before* running
   the enrichment `LEFT JOIN`, then appended that same array onto the
   *post-join* table. DuckDB doesn't guarantee a join preserves the left
   table's row order, so this silently misaligned positions against the wrong
   rows in some runs — individually each side of a downstream merge looked
   fine (sane row counts, valid-looking rsids), but the rsid-based
   exposure/outcome merge in `prepare_coloc_mr_inputs.py` collapsed by ~100x
   because the shuffled positions broke the implicit row alignment used to
   build the table. Caught by comparing merge counts before/after a rebuild
   and finding APOBR's overlap crash from 4930 to 43 variants. Fix: derive
   `pos19`/`pos38` only from columns read off the **final**, post-join table
   (`tbl.column("pos_native")` / `tbl.column("vm_pos19")` etc., all resolved
   *after* the join completes), never from an array captured earlier. If you
   ever add another derived column here, resolve it from the final table the
   same way — this bug class is easy to reintroduce.
9. **rsid is not always unique within a GWAS file - merging on it without
   deduplicating first can silently duplicate rows.** `coloc.abf` explicitly
   rejects any dataset with duplicate `snp` values, so the failure mode is
   loud in principle - but on the first full-scale run against the prostate
   cancer GWAS-SSF file, `prepare_coloc_mr_inputs.py`'s `harmonize()` merged
   exposure and outcome data on `rsid` without checking uniqueness on either
   side first. A rsid that maps to two genuinely different variants (common
   in files with many indels/multi-allelic sites, or historically-merged
   dbSNP identifiers - much more prevalent in a 25M-row cancer GWAS-SSF file
   than in GSCAN's) fans out into 2+ rows sharing one rsid. `coloc.abf`'s
   `tryCatch` swallowed the resulting error silently per-protein, so the run
   *completed* and *looked* fine (no crash, plausible-looking row counts) -
   757 of 778 proteins simply produced no coloc result, and the true
   biological hits (TSPAN1, LIF, BTN2A1) were invisible until a second look
   at `coloc_results.csv`'s row count against `mr_results.csv`'s caught the
   mismatch. Fix: `harmonize()` now does
   `exp.drop_duplicates(subset="rsid", keep=False)` and the same for `out`
   *before* merging, so a shared key can never fan out - a handful of
   ambiguous variants lost per protein, never a silently wrong or duplicated
   row. **Lesson for future traits**: after any `run_coloc_mr.R` run, sanity
   check `wc -l coloc_results.csv` against `mr_results.csv`'s distinct
   protein count - a large gap (much more than the "no genome-wide-
   significant instrument" attrition you'd expect) means coloc is failing
   silently for most proteins, and the actual reason is only in the R
   script's own stdout/stderr, not in any CSV.
11. **A locus's hg19/hg38 coordinate offset can exceed the coloc window
    radius, silently zeroing out the outcome side.** `prepare_coloc_mr_inputs.py`
    computed the cis window once in hg38 (`lo, hi` from the protein's
    `gene_start`/`gene_end`) and used those SAME numeric bounds to filter
    both the exposure's `pos38` (correct - same build) and the outcome's
    `pos19` (wrong - hg19). Most loci have only a small (tens to low
    hundreds of bp) hg19/hg38 offset, so this was invisible in practice for
    almost every protein - but a handful of loci sit in a region with a
    large, near-constant, locus-specific offset (almost certainly a
    GRCh37->GRCh38 assembly patch there), and once the window radius is
    narrower than that offset, the outcome query silently returns nothing
    for that entire locus - not "weak signal," zero rows, indistinguishable
    from "no data here" without checking. Confirmed on TSPAN1 (~+466kb
    constant offset) and LIF (~+396kb): both got "0 overlapping variants -
    skipped" at the new 150kb default, while the old ±1Mb window happened to
    be wide enough to absorb the offset by accident and never exposed the
    bug. **Fix**: derive the outcome's pos19 window from the exposure's own
    already-build-converted `pos19` values (`exp["pos19"].min()/.max()`)
    instead of re-deriving hg19 bounds from the hg38 gene window - this is
    correct regardless of how large a locus's build offset is, since it's
    anchored on real converted positions rather than a blind coordinate
    translation. **Lesson**: never reuse one coordinate system's window
    bounds to filter a different build's position column, even as an
    approximation "for now" - a locus with an assembly-patch-sized offset
    will eventually hit it, and the failure mode (a clean "0 variants" line
    that looks exactly like a real absence of overlap) gives no hint that
    it's a bug rather than biology. Caught by comparing standalone
    single-window extraction against the `--window-sizes` sensitivity
    sweep's wide-then-subset approach for the same protein and finding they
    disagreed (1032 vs 0 variants at the "same" 150kb window) - not by any
    error or warning, since neither code path raised one.
12. **Narrowing the default window makes real hits vanish silently, not just
    score worse.** Going from ±1Mb to ±150kb (see
    [Choosing a window size](#choosing-a-window-size)) means any candidate
    whose GWAS peak sits further than 150kb from the gene body now gets 0
    overlapping variants in `prepare_coloc_mr_inputs.py` and never reaches
    `run_coloc_mr.R` at all - it's just absent from `summary_table.csv`, not
    present with a bad score. This isn't a bug (it's the direct, expected
    consequence of a narrower window) but it's easy to miss if you only
    compare `summary_table.csv` row counts between runs without checking
    the extraction step's own stdout for `0 overlapping variants - skipped`
    lines. Confirmed on the prostate cancer rerun: TSPAN1 and LIF (239kb and
    224kb away) dropped out this way going from the 1Mb to the 150kb default.

## Case-control outcome traits

Coloc's `dataset2` (the outcome) needs `type="cc"` and a case fraction `s`
when the outcome is a binary disease trait rather than a continuous one -
`type="quant"` (the default) uses the wrong variance model. Pass:

```bash
Rscript scripts/run_coloc_mr.R --input-dir ... --outcome-name ... \
  --outcome-type cc --outcome-case-fraction 0.1655
```

`--outcome-case-fraction` = cases / (cases + controls) for the outcome GWAS,
required when `--outcome-type cc` is set (the script errors if you forget
it). The exposure side (protein NPX levels) is always `type="quant"` -
pQTLs are continuous regardless of what the outcome is.

Many GWAS-SSF case-control files (e.g. GWAS Catalog harmonized downloads)
have no per-row sample size column - the N is a fixed study-level number
that build_gwas_parquet.py needs supplied explicitly:

```bash
python3 scripts/build_gwas_parquet.py file.tsv.gz --trait-name ... \
  ... --n-constant 944762
```

Worked example (prostate cancer, GCST90274714, GWAS Catalog GWAS-SSF, hg38,
944,762 total sample size / 156,319 cases from the study's author notes -
note the YAML's structured `samples:` field understated this as 726,828,
European-only; the free-text notes described the true multi-ancestry
meta-analysis total, which is what the actual beta/se columns represent -
worth reading a new trait's full metadata file, not just the structured
fields, before picking N): 215 independent loci, 778 candidate proteins.

**First run (±1Mb window, no HEIDI): 3 strict hits** - TSPAN1, LIF, BTN2A1,
all higher-protein-level-lowers-risk, all PP4>0.85.

**Second run (±150kb default window + HEIDI, same candidates): 2 strict
hits** - BTN2A1 and VAMP8, with TSPAN1 and LIF apparently dropping out. At
the time this looked like the expected
[window-size trade-off](#choosing-a-window-size) (their GWAS peaks were
239kb/224kb from the gene body, just outside the new window) - **but this
diagnosis was wrong**. Building the `--window-sizes` sensitivity sweep (next
section) surfaced gotcha #11: a real coordinate-system bug was silently
zeroing out both proteins' outcome data at any window narrower than their
locus's hg19/hg38 offset (~466kb and ~396kb respectively), not a genuine
absence of signal. After the fix, both are strict hits again *at the
150kb default itself* (TSPAN1 PP4=0.939, LIF PP4=0.980 - see gotcha #11 for
the full story). A corrected full rerun (with the fix and the sensitivity
sweep both applied) supersedes this run - see below once complete.

| protein | mr_method | n_instruments | beta | pval | coloc PP4 | coloc PP3 | HEIDI p (PASS if ≥0.01) |
|---|---|---|---|---|---|---|---|
| **VAMP8** | WR | 1 | 0.432 | 2.53×10⁻¹⁷ | 0.861 | 0.139 | 0.252 (n=20) |
| **BTN2A1** | IVW | 5 | -0.112 | 2.43×10⁻⁸ | 0.984 | 0.016 | 0.757 (n=20) |

Both hits have a non-significant (passing) HEIDI test *in agreement* with
their high PP4 - per [The HEIDI test](#the-heidi-test), this concordance is
stronger combined evidence than either number alone. Sanity-checked visually
against the regional, Z×Z, and HEIDI plots before reporting (VAMP8 in
particular: single clean peak in both tracks, tight Z×Z line, tight HEIDI
ratio clustering across the full r² range - a textbook single-shared-variant
signature). 12/441 extracted proteins failed `coloc.abf` with `MAF should be
a numeric, strictly >0 & <1` (a handful of outcome variants with an allele
frequency of exactly 0/1 or NA in that protein's window) - caught and
logged per-protein by the existing `tryCatch`, not a silent failure, ~2.7%
attrition. Full results in `db/results/prostate_cancer_gcst90274714/`
(`report.pdf` has both runs' worth of individual protein pages for anything
still "of interest" under the new window).

## pQTL vs GTEx eQTL comparison (prototype)

A third layer of evidence on top of coloc+MR+HEIDI: for a candidate protein,
does its cis-pQTL signal (UKB-PPP, blood plasma) share a causal variant with
its own gene's cis-eQTL signal in a chosen tissue (GTEx v8)? High PP4 +
passing HEIDI = plausibly transcriptionally driven; low PP4 = either
post-transcriptional regulation (translation/secretion/stability) or - a
known Olink failure mode - the "pQTL" reflects an epitope-binding artifact
(a coding variant changing antibody affinity) rather than a true abundance
change, not something the pQTL-vs-disease pipeline alone can distinguish.

**Data** (since 5 Dec 2026): Parquet under
`/Volumes/Elements/GTEX_duckdb/GTEx_v8_parquet` (override with
`GTEX_PARQUET_DIR`), built from the raw `*.allpairs.txt.gz` files in
`GTEx_v8/` by `build_gtex_parquet.py` and read only through `gtex_store.py`.
To add a tissue, drop its raw file in `GTEx_v8/` and rerun the build script.
Chromosomes 1-22 only are analysed (chrX has no rsIDs). GTEx v8 is hg38,
matching `assoc`'s `pos38`. Sample size is `ma_count / (2 * maf)`, stored in
`tissues.csv`.

**Tissue choice**: `run_full_pipeline.sh --tissues all|A,B|@file` applies to
every eQTL step; `--eqtl-disease` adds the standalone eQTL-vs-disease steps.
`python3 scripts/gtex_store.py --list` shows the names.

**Do not use the old per-tissue `*.duckdb` files for gene positions**: genes on
chr10-19 are duplicated there labelled chr1, and chr20-22 labelled chr2 (empty
rsid). Standalone eQTL-vs-disease results made from them (before 5 Dec 2026)
miss genes and should be rerun without `--skip-eqtl-disease-existing`.

**Scripts** (`prepare_eqtl_inputs.py` + `run_pqtl_eqtl_coloc.R`, both
deliberately self-contained rather than sharing code with
`prepare_coloc_mr_inputs.py`/`run_coloc_mr.R` while this is still a v1):

```bash
python3 scripts/prepare_eqtl_inputs.py --tissue Prostate \
  --candidates-csv db/MY_TRAIT_candidate_proteins.csv
env PATH="/opt/homebrew/bin:/opt/homebrew/sbin:/usr/bin:/bin:/usr/sbin:/sbin" \
  Rscript scripts/run_pqtl_eqtl_coloc.R --input-dir db/eqtl_mr_inputs/Prostate --tissue Prostate
```

Writes `db/results/Prostate_vs_pqtl/{pqtl_eqtl_coloc_results.csv,
heidi_results.csv, summary_table.csv}` and `plots/*_regional.png`,
`*_heidi_plot.png` (no MR, no case/control handling, no window sweep yet -
both sides are always `type="quant"`, a pQTL/eQTL comparison isn't a causal
question the way pQTL->disease MR is, it's "do these two signals share one
causal variant", so it's coloc+HEIDI only, same as the core question the
main pipeline's coloc.abf call answers).

**Gotcha**: GTEx occasionally retains a row for a variant that's
monomorphic within a tissue's specific sample subset (`maf=0`,
`slope_se=NaN`) even though it cleared whatever genome-wide filter produced
the file - the same class of issue as the "MAF strictly >0 & <1" gotcha
already seen on the disease-GWAS side. `prepare_eqtl_inputs.py` drops these
rows at extraction time (logged) rather than letting 1-2 bad rows fail
`coloc.abf` for the whole protein.

**Status**: this was the first two-way prototype, run for Prostate against
the prostate cancer trait. It is superseded by the three-way triangulation
below, which `run_full_pipeline.sh` runs for every tissue that shows evidence;
see [File map](#file-map) for where results land.

### Three-way triangulation (pQTL x eQTL x disease, one report)

The two-way pQTL-vs-eQTL comparison above and the main pQTL-vs-disease
pipeline are separate runs with separate results - which turned out to be
confusing in practice: the same protein can have a pQTL-disease HEIDI
result AND a completely different pQTL-eQTL HEIDI result, and reading them
from two different files/reports makes it easy to mix them up (this
happened once already - see the note on MSMB below). `prepare_triangulation_inputs.py`
+ `run_triangulation.R` fix this by harmonizing pQTL, eQTL, and outcome
GWAS **together** on one shared rsid set (not two separate pairwise
harmonizations that could silently disagree on which variants survive), and
testing all three pairwise coloc+HEIDI combinations plus two MR arms in one
pass:

```bash
python3 scripts/prepare_triangulation_inputs.py \
  --trait-view prostate_cancer_gcst90274714 --tissue Prostate \
  --candidates-csv db/prostate_cancer_gcst90274714_candidate_proteins.csv
env PATH="/opt/homebrew/bin:/opt/homebrew/sbin:/usr/bin:/bin:/usr/sbin:/sbin" \
  Rscript scripts/run_triangulation.R \
    --input-dir db/triangulation_inputs/prostate_cancer_gcst90274714_Prostate \
    --tissue Prostate --outcome-name "Prostate Cancer" --outcome-id GCST90274714 \
    --outcome-type cc --outcome-case-fraction 0.16545
python3 scripts/generate_triangulation_report.py \
  --results-dir db/results/prostate_cancer_gcst90274714_Prostate \
  --tissue Prostate --outcome-label "Prostate Cancer"
```

All three sources are windowed on **pos38 (hg38)** - `assoc`, GTEx, and the
outcome view all carry it - which sidesteps gotcha #11 entirely rather than
working around it (no pos19/pos38 mismatch is possible when nothing is ever
filtered by pos19).

- **Three pairwise tests**: pQTL-disease (the same question the main
  pipeline asks), pQTL-eQTL (is the protein effect transcriptionally
  driven?), eQTL-disease (does the gene's expression itself, not the
  protein, share a variant with the disease signal?).
- **Two MR arms**: pQTL->disease (as in the main pipeline) and
  eQTL->disease (TWAS-style - GTEx-instrumented MR on the outcome). The
  eQTL arm is very often `NA` - GTEx's per-tissue N (in the hundreds) is far
  smaller than UKB-PPP's, so most genes simply have no genome-wide-
  significant eQTL instrument to clump. That's expected underpowering, not
  a bug.
- **`generate_triangulation_report.py`** puts a combined verdict for all
  three pairs on one page per protein, plus a 3-panel regional plot
  (pQTL/eQTL/disease stacked on the same hg38 axis, one sentinel SNP) and
  all three HEIDI plots + both MR scatter plots on a second page.

**MSMB is the reference example for why this exists**: PP4 is high for all
three pairs (pQTL-disease=1.000, pQTL-eQTL=0.999, eQTL-disease=0.999), but
HEIDI **passes** for pQTL-disease (p=0.108) while **failing** for both pairs
involving the eQTL (p≈1e-300 each). Read individually (as the two-way
comparison above and the main report do separately), it's easy to see one
HEIDI result and assume it's "the" HEIDI result for MSMB. The three-way
report makes the split explicit: MSMB's pQTL and the disease signal share a
single clean variant; the eQTL signal, despite falling in the same broad
LD block, most likely comes from a distinct nearby variant - visible
directly in the HEIDI ratio-vs-r² plots (tight clustering for pQTL-disease,
visible drift/outliers for both eQTL pairs).

**Also surfaced by this**: VAMP8, reported earlier in this pipeline's
history as a strict disease hit (PP4=0.86 from an early, narrower
extraction), does not hold up under the complete/corrected variant set - its
pQTL-disease PP4 is ~0 (PP3=1.0, i.e. two distinct causal variants) once the
window-sweep's more complete harmonization is used. It was correctly
excluded from the final 6-hit list; this triangulation run independently
reproduces that exclusion. A large MR p-value alone (VAMP8's is 1.4e-29)
is not sufficient evidence of colocalization - always check PP4.

## eQTL data and tissue selection

**Storage.** GTEx v8 `*.allpairs.txt.gz` files are converted once to Parquet by
`scripts/build_gtex_parquet.py` and then read only through `scripts/gtex_store.py`
(no script opens the eQTL files directly). 49 tissues come to about 190 GB,
about a quarter of the size of the same data as per-tissue DuckDB files.

```
GTEx_v8_parquet/
├── genes.parquet                          gene_id, gene_name, biotype, description
├── variants/chrom=N/part.parquet          variant_id, pos, ref, alt, rsid (hg38)
├── eqtl/tissue=T/chrom=N/part.parquet     every tested gene-variant pair, sorted by gene_id, pos
├── sig/tissue=T/part.parquet              pairs with p < 1e-5 (fast screening)
├── tissue_genes/tissue=T/part.parquet     one row per gene: chrom, tss, n_variants, min_pval, n_gws
└── tissues.csv                            one row per tissue, including sample size
```

- **Location**: `$GTEX_PARQUET_DIR`, or the default set in `gtex_store.py`.
- **Chromosomes**: 1-22 only. chrX is stored but has no rsIDs, and variants are
  matched between datasets by rsID, so chrX genes are reported as "not analysed".
- **Sample size** per tissue is `ma_count / (2 * maf)`, stored in `tissues.csv`.
- **Only files named `part.parquet` are data.** The network share can add
  AppleDouble `._*` files beside them.

**Adding tissues.** Put `<Tissue>.allpairs.txt.gz` in the raw folder (default
`GTEX_duckdb/GTEx_v8/`) and run `python3 scripts/build_gtex_parquet.py`. It
skips tissues already converted (`--overwrite` redoes them; `--tissues` limits
it to some). Each tissue takes about 3 minutes. Set `GTEX_STAGING_DIR` to a
fast local disk with 30+ GB free; the script stops if less than that is free.

**Choosing tissues.** `--tissues` applies to every eQTL step of
`run_full_pipeline.sh` (the screen, the triangulation, and the standalone scan):

| Value | Meaning |
|---|---|
| `all` (default) | every tissue in the Parquet folder |
| `Liver,Whole_Blood` | those tissues |
| `@my_tissues.txt` | one name per line; `#` starts a comment; blank lines ignored |

Names are checked against the data before anything runs; a typo stops the run
and lists the valid names (`python3 scripts/gtex_store.py --list`). Add
`--eqtl-disease` to also run the standalone eQTL-vs-disease scan on the same
tissues, or `--eqtl-disease-tissue LIST` to give that scan its own list.
Reports state which tissues were tested and list separately the proteins with
no eQTL evidence, the proteins that could not be tested (chrX, or the gene
isn't in that tissue's data), and those with evidence but no colocalisation
result.

**Old per-tissue DuckDB files — do not use for gene positions.** Their gene
table put genes on chr10-19 under chr1 and chr20-22 under chr2 (with empty
rsids). Standalone eQTL-vs-disease results made from them (before 5 Dec 2026)
added false candidates (genes on another chromosome matched to a chr1/chr2
locus) and missed real ones (about a quarter of gene-tissue pairs in the
checked traits). Rerun them without `--skip-eqtl-disease-existing`. Protein
screens and protein colocalisation inputs were unaffected: they gave identical
results from both sources.

## Fine-mapping

Colocalisation says two traits share a signal; fine-mapping asks which *variants* carry it. The
step is opt-in and works on any trait view, independent of the coloc/MR steps:

```bash
# every independent genome-wide-significant locus of the trait
bash scripts/run_full_pipeline.sh --trait-view aud_eur_aug2023 --outcome-label "Alcohol Use Disorder" \
  --outcome-type cc --outcome-case-fraction 0.0808 --finemap --finemap-only
# one named region (hg38, CHR:START-END[:LABEL]); alone it fine-maps only that region
bash scripts/run_full_pipeline.sh ... --finemap-region 11:113073031-114073031:DRD2 --finemap-only
```

Without `--finemap-only` the step runs before the other steps and its report becomes a section of
the combined PDF. Three scripts: `prepare_finemap_inputs.py` (regional stats per locus; loci are the
trait's own genome-wide-significant SNPs collapsed by 1 Mb on hg38, window +/-500 kb),
`run_finemap.R` (sharded) and `generate_finemap_report.py` (merge, gene annotation, PDF).
Results: `db/results/<trait>_finemap/` (or `_finemap_regions/`) with `pip_table.csv` (every variant),
`credible_sets.csv` and `credible_sets_annotated.csv`, `locus_summary.csv`, `plots/`, `finemap_report.pdf`.

**Methods.** SuSiE-RSS (several independent signals; 95% credible sets, purity r >= 0.5) using LD
from the 1000G EUR reference (`ld_reference/EUR`, 503 samples), plus the single-causal-variant ABF
from `coloc::finemap.abf` as a cross-check (it is only valid where SuSiE finds one signal). Case-control
traits use effective N = 4 N s (1-s).

**Filters and checks - read before trusting a result.**
- **Variants with much lower per-variant N than the locus (below 90% of the 95th percentile) are dropped.**
  In a meta-analysis they have z-scores that do not match the reference LD. On the AUD DRD2 locus,
  keeping them gave an LD/z inconsistency `s` of 0.50 and nonsense output (four credible sets of one
  variant each with PIP 1.0, one at p = 0.0004, no convergence); dropping them (40% of the variants)
  gave `s` = 0.01, convergence and four credible sets of 4, 24, 5 and 111 variants.
- Every locus reports `s_rss` (0 = z-scores agree with the LD, 1 = they do not) and whether SuSiE
  converged. Loci with `s` > 0.2 or no convergence are labelled `UNRELIABLE` in `locus_summary.csv`,
  their plots and their credible-set rows; do not interpret them.
- **Credible sets whose best variant has marginal p > 1e-4 are flagged `marginal_support = FALSE` and not
  counted.** Next to a very strong signal, imperfect reference LD makes SuSiE invent "secondary
  signals" at variants with no association of their own: at the ADH1B locus of the AUD GWAS (lead
  p = 1.8e-204) it reported single-variant sets with PIP ~1.0 at p = 0.98, 0.22 and 0.005. A genuine
  independent signal can be hidden by a stronger neighbour, so the flag is a warning, not proof; the
  threshold is `--min-set-p` in `run_finemap.R`. A locus where SuSiE uses every allowed signal
  (L = 10) is labelled `UNRELIABLE`.
- Only SNVs with MAF >= 0.5% are used, strand-ambiguous palindromes (EAF within 0.08 of 0.5) are
  dropped, and variants absent from the reference are dropped. **A causal variant that is not in the
  reference or was filtered out cannot be found**, and PIPs are conditional on the causal variant being
  in the data.
- LD comes from 503 Europeans, not from the GWAS cohort. Large, multi-ancestry or admixed
  cohorts will match poorly; check `s_rss`.
- A credible set says which variants carry a signal, not which gene it acts on. The report lists the
  genes whose start site lies inside each set and the gene nearest the lead variant, as pointers only.
- Loci with more than 9,000 usable variants are skipped (dense LD matrix). Narrow the region, or call
  `run_finemap.R` directly with a higher `--maf-min` (not exposed in `run_full_pipeline.sh`).

## Scaling up

All 2940 proteins are loaded, so a new trait needs no further pQTL loading: the
overlap step already checks the full panel, and `run_full_pipeline.sh` only runs
coloc/HEIDI/MR for proteins with genetic evidence on both sides. To run a new
trait, load it with `scripts/build_gwas_parquet.py` and then run
`run_full_pipeline.sh` (see the README). If you load a new pQTL panel instead,
`build_assoc_batch.py --glob "*.tar" --batch-id NNNN` loads it in batches
(network-bound; allow many hours) and `compact_assoc.py` merges small files.

## File map

```
protein_PPP/
├── db/
│   ├── protein.parquet, variant_map/                    # reference tables, full 2940-panel + genome-wide
│   ├── assoc/, sig_hits/                                 # pQTL data, chrom-partitioned (2940/2940 proteins loaded)
│   ├── outcome_gwas/<trait-name>/                        # one folder per outcome trait, chrom-partitioned
│   ├── <trait-name>_candidate_proteins.csv                # find_overlaps.py output
│   ├── coloc_mr_inputs/<trait-name>/<protein>.csv         # prepare_coloc_mr_inputs.py output, one per protein
│   └── results/<trait-name>/
│       ├── coloc_results.csv, mr_results.csv, heidi_results.csv, summary_table.csv, coloc_and_mr_hits.csv
│       ├── window_sensitivity.csv, featured_windows.csv  # only when run with --window-sizes
│       ├── report.pdf                                    # generate_report_pdf.py output - start here
│       └── plots/*_regional.png, *_mr_scatter.png, *_zz_plot.png, *_heidi_plot.png
├── GTEX_duckdb/GTEx_v8/*.allpairs.txt.gz                 # raw GTEx v8 files (input to build_gtex_parquet.py)
├── GTEX_duckdb/GTEx_v8_parquet/                          # eQTL Parquet (see "eQTL data and tissue selection")
├── ld_reference/EUR.{bed,bim,fam}                        # 1000G EUR, for LD clumping (shared across traits)
├── scripts/
│   ├── build_gwas_parquet.py                             # any new outcome trait -> queryable Parquet + catalog view
│   ├── find_overlaps.py         --trait-view <name>       # step 2
│   ├── build_assoc_batch.py                                # step 3 (loads pQTL data)
│   ├── prepare_coloc_mr_inputs.py --trait-view <name>      # step 4
│   ├── run_coloc_mr.R            --input-dir ...           # step 5
│   ├── generate_report_pdf.py    --trait-view <name>       # step 6 (PDF report)
│   ├── run_full_pipeline.sh                                # everything below in one command, one combined PDF
│   ├── prepare_finemap_inputs.py, run_finemap.R, generate_finemap_report.py   # fine-mapping (--finemap)
│   ├── gtex_store.py                                       # the only reader of eQTL Parquet; --list, --resolve
│   ├── build_gtex_parquet.py                               # raw GTEx allpairs -> Parquet (adds tissues)
│   ├── screen_eqtl_tissues.py                              # which tissues have eQTL evidence per protein
│   ├── prepare_triangulation_inputs.py / run_triangulation.R / generate_triangulation_report.py
│   ├── generate_multitissue_report.py                      # best tissue per protein + proteins with no evidence
│   ├── find_eqtl_overlaps.py, screen_eqtl_disease_genes.py, prepare_eqtl_disease_inputs.py,
│   │   run_eqtl_disease_coloc.R, generate_eqtl_disease_report.py,
│   │   generate_eqtl_disease_multitissue_report.py          # standalone eQTL vs disease (--eqtl-disease)
│   ├── merge_coloc_shards.py, merge_reports.py             # combine shards / reports
│   ├── plot_zz.py                                          # step 6b (optional single-protein diagnostic)
│   ├── compact_assoc.py                                    # one-time file-count perf fix, see "How long this takes"
│   └── install_r_packages.R
└── docs/
    ├── gscan_coloc_mr_pipeline.md                          # this file
    ├── pipeline_diagram.png / .dot
```
