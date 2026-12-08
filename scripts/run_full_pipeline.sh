#!/usr/bin/env bash
# End-to-end pQTL x eQTL x disease pipeline: given an already-registered
# outcome trait (see "0. Load your trait" below), runs every stage built up
# over the course of developing this pipeline, ending in one combined
# report - only spending coloc/MR/HEIDI/PLINK compute on proteins that
# actually show genetic evidence, not the whole panel:
#
#   1. find_overlaps.py         - candidate proteins near a genome-wide-
#                                  significant disease locus (evidence from
#                                  the OUTCOME side)
#   2. prepare_coloc_mr_inputs.py + sharded run_coloc_mr.R --window-sizes
#                                - pQTL vs disease coloc/MR/HEIDI, window
#                                  sweep, N_CORES-way parallel (evidence from
#                                  the EXPOSURE side - this determines the
#                                  real "of interest" set used from here on)
#   3. generate_report_pdf.py   - main pQTL-disease report
#   4. screen_eqtl_tissues.py   - fast (no PLINK) pre-screen of each selected
#                                  GTEx tissue for the "of interest" proteins only
#   5. prepare_triangulation_inputs.py + run_triangulation.R, one process per
#                                  tissue, run only for (protein, tissue)
#                                  pairs the screen found evidence for
#   6. generate_multitissue_report.py - combined report: best tissue per
#                                  protein (regional + all HEIDI + all Z x Z
#                                  plots) and an explicit list of proteins
#                                  with no eQTL evidence in any tissue
#
# Optional, only when --eqtl-disease is given (opt-in: this scope is
# far larger than the protein-anchored stages above - a single tissue's
# candidate count typically runs into the thousands, not hundreds, since it
# isn't limited to the ~2940-protein UKB-PPP panel):
#   7. find_eqtl_overlaps.py + screen_eqtl_disease_genes.py +
#      prepare_eqtl_disease_inputs.py + sharded run_eqtl_disease_coloc.R -
#      standalone eQTL vs disease, genome-wide, no protein/pQTL layer at all
#   8. generate_eqtl_disease_report.py - its own report
#
# Tissues: --tissues applies to EVERY eQTL step (4, 5, 7). It takes 'all'
# (default: every tissue in the GTEx Parquet folder), a list 'Liver,Whole_Blood',
# or @file with one name per line. Names: python3 scripts/gtex_store.py --list
# eQTL data is read from $GTEX_PARQUET_DIR (default in scripts/gtex_store.py).
#   --eqtl-disease               run steps 7-8 on the --tissues selection
#   --eqtl-disease-tissue LIST   run steps 7-8 on a different list instead
#   --eqtl-disease-only          run ONLY steps 7-8 (skips the protein steps 1-6 and the
#                                combined merge); the one PDF is the standalone
#                                eQTL-vs-disease report. Implies --eqtl-disease.
#
# Optional fine-mapping (opt-in; independent of the coloc/MR steps, works for any trait view):
#   prepare_finemap_inputs.py + sharded run_finemap.R + generate_finemap_report.py -
#   SuSiE-RSS credible sets (1000G EUR LD) and single-variant ABF for each locus, one PDF.
#   --finemap                    fine-map every independent genome-wide-significant locus of the trait
#   --finemap-region SPEC        fine-map specific hg38 regions: CHR:START-END[:LABEL], comma-separated,
#                                e.g. 11:113073031-114073031:DRD2. Alone, it fine-maps ONLY those regions;
#                                with --finemap, it adds them to the automatic loci.
#   --finemap-only               run only fine-mapping, nothing else (needs --finemap and/or --finemap-region)
#   Case-control traits use effective N = 4*N*s*(1-s) from --outcome-case-fraction.
#
# Final step, always: merge_reports.py concatenates every report actually
# produced (1, 2, or 3 of them depending on --skip-eqtl / --eqtl-disease-tissue)
# into one combined PDF.
#
# 0. Load your trait (one-off per trait, not done by this script - column
#    mapping needs a human to sanity-check --dry-run first):
#      python3 scripts/build_gwas_parquet.py /path/to/sumstats.tsv.gz \
#        --trait-name my_trait --build hg19 --chrom-col ... [--dry-run first]
#
# Usage (python3 on your PATH needs duckdb, pandas, numpy, pyarrow, matplotlib and
# PyMuPDF - see requirements.txt; the
# script sets its own PATH for Rscript):
#   bash scripts/run_full_pipeline.sh --trait-view my_trait \
#     --outcome-label "My Trait" --outcome-type cc --outcome-case-fraction 0.15
#   bash scripts/run_full_pipeline.sh ... --tissues Liver,Whole_Blood --eqtl-disease
#
# Re-running the same command after a failure skips stages whose output
# already exists (see --skip-* below and each stage's own existence check) -
# this is NOT automatic idempotency, it trusts that existing output is
# complete; delete a stage's output directory to force a redo of just that
# stage.

set -euo pipefail

# SMB shares occasionally leave an AppleDouble ._* sidecar file in a state
# the client reports as "Resource busy" / "Bad file descriptor" even though
# no process holds it open - a known flakiness class on this drive (see
# docs/gscan_coloc_mr_pipeline.md gotcha #2). It's harmless orphaned junk,
# not something worth a hard pipeline failure over (a plain `rm -rf` under
# `set -e` would kill an unattended multi-hour run for this alone) - clean
# up best-effort and move on regardless of whether every file was removed.
safe_rm_rf() {
  rm -rf "$1" 2>/dev/null || true
}

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
export PIPELINE_ROOT="${PIPELINE_ROOT:-/Volumes/Elements/protein_PPP}"
ROOT="$PIPELINE_ROOT"
R_ENV="env PATH=/opt/homebrew/bin:/opt/homebrew/sbin:/usr/bin:/bin:/usr/sbin:/sbin"

TRAIT_VIEW=""
OUTCOME_LABEL=""
OUTCOME_TYPE="quant"
OUTCOME_CASE_FRACTION=""
N_CORES=20
TISSUES="all"
PP4_THRESHOLD=0.5
WINDOW_SIZES="150000,500000,1000000"
CIS_WINDOW_BP=1000000
SKIP_OVERLAPS=0
SKIP_COLOC_MR=0
SKIP_EQTL=0
EQTL_DISEASE=0
EQTL_DISEASE_ONLY=0
EQTL_DISEASE_TISSUE=""
EQTL_DISEASE_WINDOW_BP=150000
SKIP_EQTL_DISEASE_EXISTING=0
FINEMAP=0
FINEMAP_REGION=""
FINEMAP_ONLY=0

while [ $# -gt 0 ]; do
  case "$1" in
    --trait-view) TRAIT_VIEW="$2"; shift 2 ;;
    --outcome-label) OUTCOME_LABEL="$2"; shift 2 ;;
    --outcome-type) OUTCOME_TYPE="$2"; shift 2 ;;
    --outcome-case-fraction) OUTCOME_CASE_FRACTION="$2"; shift 2 ;;
    --n-cores) N_CORES="$2"; shift 2 ;;
    --tissues) TISSUES="$2"; shift 2 ;;
    --pp4-threshold) PP4_THRESHOLD="$2"; shift 2 ;;
    --window-sizes) WINDOW_SIZES="$2"; shift 2 ;;
    --skip-overlaps) SKIP_OVERLAPS=1; shift ;;
    --skip-coloc-mr) SKIP_COLOC_MR=1; shift ;;
    --skip-eqtl) SKIP_EQTL=1; shift ;;
    --eqtl-disease) EQTL_DISEASE=1; shift ;;
    --eqtl-disease-only) EQTL_DISEASE=1; EQTL_DISEASE_ONLY=1; shift ;;
    --eqtl-disease-tissue) EQTL_DISEASE_TISSUE="$2"; shift 2 ;;
    --eqtl-disease-window-bp) EQTL_DISEASE_WINDOW_BP="$2"; shift 2 ;;
    --skip-eqtl-disease-existing) SKIP_EQTL_DISEASE_EXISTING=1; shift ;;
    --finemap) FINEMAP=1; shift ;;
    --finemap-region) FINEMAP_REGION="$2"; shift 2 ;;
    --finemap-only) FINEMAP_ONLY=1; shift ;;
    -h|--help) sed -n '2,/^set -euo/p' "$0" | sed '$d'; exit 0 ;;
    *) echo "Unknown argument: $1" >&2; exit 1 ;;
  esac
done

if [ -z "$TRAIT_VIEW" ] || [ -z "$OUTCOME_LABEL" ]; then
  echo "Error: --trait-view and --outcome-label are required (--help for usage)" >&2
  exit 1
fi
if [ "$EQTL_DISEASE_ONLY" = "1" ] && [ "$SKIP_EQTL" = "1" ]; then
  echo "Error: --eqtl-disease-only and --skip-eqtl contradict each other" >&2
  exit 1
fi
if [ "$FINEMAP_ONLY" = "1" ] && [ "$FINEMAP" = "0" ] && [ -z "$FINEMAP_REGION" ]; then
  echo "Error: --finemap-only needs --finemap and/or --finemap-region" >&2
  exit 1
fi
if [ "$OUTCOME_TYPE" = "cc" ] && [ -z "$OUTCOME_CASE_FRACTION" ]; then
  echo "Error: --outcome-type cc requires --outcome-case-fraction" >&2
  exit 1
fi

# Check the tissue names now (before cd, so a relative @file works), not hours in
if [ "$SKIP_EQTL" = "0" ] && [ "$FINEMAP_ONLY" = "0" ]; then
  TISSUES=$(python3 "$SCRIPT_DIR/gtex_store.py" --resolve "$TISSUES")
  if [ "$EQTL_DISEASE" = "1" ] && [ -z "$EQTL_DISEASE_TISSUE" ]; then EQTL_DISEASE_TISSUE="all"; fi
  if [ "$EQTL_DISEASE_TISSUE" = "all" ]; then
    EQTL_DISEASE_TISSUE="$TISSUES"
  elif [ -n "$EQTL_DISEASE_TISSUE" ]; then
    EQTL_DISEASE_TISSUE=$(python3 "$SCRIPT_DIR/gtex_store.py" --resolve "$EQTL_DISEASE_TISSUE")
  fi
  echo "eQTL tissues: $TISSUES"
elif [ "$EQTL_DISEASE" = "1" ] || [ -n "$EQTL_DISEASE_TISSUE" ]; then
  echo "Note: --skip-eqtl stops before every eQTL step, including the eQTL-vs-disease one" >&2
fi

cd "$ROOT"
CANDIDATES_CSV="db/${TRAIT_VIEW}_candidate_proteins.csv"
COLOC_INPUT_DIR="db/coloc_mr_inputs/${TRAIT_VIEW}"
COLOC_RESULTS_DIR="db/results/${TRAIT_VIEW}"
SCREEN_CSV="db/${TRAIT_VIEW}_eqtl_tissue_screen.csv"
BYTISSUE_ROOT="db/results/${TRAIT_VIEW}_bytissue"

OUTCOME_ARGS=(--outcome-name "$OUTCOME_LABEL" --outcome-id "$(echo "$TRAIT_VIEW" | tr '[:lower:]' '[:upper:]')" --outcome-type "$OUTCOME_TYPE")
if [ "$OUTCOME_TYPE" = "cc" ]; then OUTCOME_ARGS+=(--outcome-case-fraction "$OUTCOME_CASE_FRACTION"); fi

FINEMAP_REPORT=""
if [ "$FINEMAP" = "1" ] || [ -n "$FINEMAP_REGION" ]; then
  echo "=== fine-mapping (SuSiE-RSS + ABF) ==="
  if [ "$FINEMAP" = "1" ]; then FM_SUFFIX="_finemap"; FM_AUTO_ARGS=(); else FM_SUFFIX="_finemap_regions"; FM_AUTO_ARGS=(--no-auto-loci); fi
  FM_IN="db/finemap_inputs/${TRAIT_VIEW}${FM_SUFFIX}"
  FM_OUT="db/results/${TRAIT_VIEW}${FM_SUFFIX}"
  python3 scripts/prepare_finemap_inputs.py --trait-view "$TRAIT_VIEW" --out-dir "$FM_IN" \
    ${FM_AUTO_ARGS[@]+"${FM_AUTO_ARGS[@]}"} ${FINEMAP_REGION:+--region "$FINEMAP_REGION"}
  safe_rm_rf "$FM_OUT"
  FM_SHARDS=$N_CORES; if [ "$FM_SHARDS" -gt 8 ]; then FM_SHARDS=8; fi   # each shard builds a dense LD matrix (up to ~0.7 GB)
  pids=()
  for i in $(seq 1 "$FM_SHARDS"); do
    $R_ENV Rscript scripts/run_finemap.R --input-dir "$FM_IN" --results-dir "$FM_OUT" \
      --outcome-type "$OUTCOME_TYPE" ${OUTCOME_CASE_FRACTION:+--outcome-case-fraction "$OUTCOME_CASE_FRACTION"} \
      --shard-index "$i" --shard-count "$FM_SHARDS" > "/tmp/${TRAIT_VIEW}_finemap_shard_$i.log" 2>&1 &
    pids+=($!)
  done
  fail=0
  for pid in "${pids[@]}"; do wait "$pid" || fail=1; done
  if [ "$fail" = "1" ]; then
    echo "One or more fine-mapping shards failed - check /tmp/${TRAIT_VIEW}_finemap_shard_*.log" >&2
    exit 1
  fi
  python3 scripts/generate_finemap_report.py --results-dir "$FM_OUT" --input-dir "$FM_IN" --trait-label "$OUTCOME_LABEL"
  FINEMAP_REPORT="$FM_OUT/finemap_report.pdf"
  if [ "$FINEMAP_ONLY" = "1" ]; then
    echo ""
    echo "=== DONE (--finemap-only) ==="
    echo "fine-mapping report: $FINEMAP_REPORT"
    exit 0
  fi
fi

if [ "$EQTL_DISEASE_ONLY" = "1" ]; then
  echo "=== --eqtl-disease-only: skipping the protein steps 1-6 ==="
else

echo "=== 1. find_overlaps.py ==="
if [ "$SKIP_OVERLAPS" = "1" ] && [ -f "$CANDIDATES_CSV" ]; then
  echo "skipped (--skip-overlaps, $CANDIDATES_CSV exists)"
else
  python3 scripts/find_overlaps.py --trait-view "$TRAIT_VIEW" --out "$CANDIDATES_CSV"
fi

echo "=== 2. pQTL vs disease: extraction + sharded coloc/MR/HEIDI window sweep ($N_CORES-way) ==="
if [ "$SKIP_COLOC_MR" = "1" ] && [ -f "$COLOC_RESULTS_DIR/summary_table.csv" ]; then
  echo "skipped (--skip-coloc-mr, $COLOC_RESULTS_DIR/summary_table.csv exists)"
else
  python3 scripts/prepare_coloc_mr_inputs.py --trait-view "$TRAIT_VIEW" \
    --candidates-csv "$CANDIDATES_CSV" --cis-window-bp "$CIS_WINDOW_BP" \
    --out-dir "$COLOC_INPUT_DIR"

  safe_rm_rf "$COLOC_RESULTS_DIR"
  pids=()
  for i in $(seq 1 "$N_CORES"); do
    $R_ENV Rscript scripts/run_coloc_mr.R \
      --input-dir "$COLOC_INPUT_DIR" "${OUTCOME_ARGS[@]}" \
      --window-sizes "$WINDOW_SIZES" \
      --shard-index "$i" --shard-count "$N_CORES" \
      --results-dir "$COLOC_RESULTS_DIR/shard_$i" \
      > "/tmp/${TRAIT_VIEW}_coloc_shard_$i.log" 2>&1 &
    pids+=($!)
  done
  fail=0
  for pid in "${pids[@]}"; do wait "$pid" || fail=1; done
  if [ "$fail" = "1" ]; then
    echo "One or more coloc/MR shards failed - check /tmp/${TRAIT_VIEW}_coloc_shard_*.log" >&2
    exit 1
  fi
  python3 scripts/merge_coloc_shards.py \
    --shard-glob "$COLOC_RESULTS_DIR/shard_*" --out-dir "$COLOC_RESULTS_DIR"
fi

echo "=== 3. main pQTL-disease report ==="
python3 scripts/generate_report_pdf.py --trait-view "$TRAIT_VIEW" \
  --outcome-label "$OUTCOME_LABEL" --pp4-threshold "$PP4_THRESHOLD"

if [ "$SKIP_EQTL" = "1" ]; then
  echo "=== --skip-eqtl set - stopping after the pQTL-disease report ==="
  exit 0
fi

echo "=== 4. eQTL pre-screen of the selected tissues (no PLINK) ==="
python3 scripts/screen_eqtl_tissues.py \
  --disease-results "$COLOC_RESULTS_DIR/summary_table.csv" \
  --pp4-threshold "$PP4_THRESHOLD" \
  --tissues "$TISSUES" \
  --out "$SCREEN_CSV"

echo "=== 5. per-tissue triangulation (only screen-passing pairs, tissue-parallel) ==="
safe_rm_rf "$BYTISSUE_ROOT"
mkdir -p "$BYTISSUE_ROOT"
# Candidate lists are kept per trait, and only the tissues named by THIS screen are
# run, so files left over from an earlier run can't be picked up.
CAND_DIR="db/triangulation_inputs/${TRAIT_VIEW}_candidates"
safe_rm_rf "$CAND_DIR"
EVIDENCE=$(python3 - "$SCREEN_CSV" "$CAND_DIR" <<'PYEOF'
import sys, os, pandas as pd
screen_csv, cand_dir = sys.argv[1], sys.argv[2]
df = pd.read_csv(screen_csv)
ev = df[df["has_evidence"]]
os.makedirs(cand_dir, exist_ok=True)
for tissue, grp in ev.groupby("tissue"):
    grp[["protein_id", "hgnc_symbol"]].to_csv(f"{cand_dir}/{tissue}.csv", index=False)
print(",".join(sorted(ev["tissue"].unique())))
PYEOF
)

IFS=',' read -ra TISSUE_LIST <<< "$TISSUES"
EVIDENCE_TISSUES=()
if [ -n "$EVIDENCE" ]; then IFS=',' read -ra EVIDENCE_TISSUES <<< "$EVIDENCE"; fi
echo "${#EVIDENCE_TISSUES[@]} of ${#TISSUE_LIST[@]} tissues have >=1 (protein,tissue) pair with eQTL evidence"

pids=()
for t in ${EVIDENCE_TISSUES[@]+"${EVIDENCE_TISSUES[@]}"}; do
  (
    python3 scripts/prepare_triangulation_inputs.py \
      --trait-view "$TRAIT_VIEW" --tissue "$t" \
      --candidates-csv "$CAND_DIR/$t.csv" \
      --out-dir "db/triangulation_inputs/${TRAIT_VIEW}_bytissue/$t" \
      > "/tmp/${TRAIT_VIEW}_eqtl_extract_$t.log" 2>&1
    $R_ENV Rscript scripts/run_triangulation.R \
      --input-dir "db/triangulation_inputs/${TRAIT_VIEW}_bytissue/$t" \
      --tissue "$t" "${OUTCOME_ARGS[@]}" \
      --results-dir "$BYTISSUE_ROOT/$t" \
      > "/tmp/${TRAIT_VIEW}_eqtl_coloc_$t.log" 2>&1
  ) &
  pids+=($!)
done
fail=0
for pid in ${pids[@]+"${pids[@]}"}; do wait "$pid" || fail=1; done
if [ "$fail" = "1" ]; then
  echo "One or more tissue runs failed - check /tmp/${TRAIT_VIEW}_eqtl_*.log" >&2
  exit 1
fi

echo "=== 6. combined eQTL report ==="
python3 - "$BYTISSUE_ROOT" ${EVIDENCE_TISSUES[@]+"${EVIDENCE_TISSUES[@]}"} <<'PYEOF'
import sys, pandas as pd
out_root, tissues = sys.argv[1], sys.argv[2:]
frames = [pd.read_csv(f"{out_root}/{t}/triangulation_results.csv") for t in tissues]
combined = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=["protein_id", "hgnc_symbol", "tissue"])
combined.to_csv(f"{out_root}/all_tissues_combined.csv", index=False)
PYEOF

python3 scripts/generate_multitissue_report.py \
  --screen "$SCREEN_CSV" \
  --combined-results "$BYTISSUE_ROOT/all_tissues_combined.csv" \
  --results-root "$BYTISSUE_ROOT" \
  --outcome-label "$OUTCOME_LABEL" \
  --out "$BYTISSUE_ROOT/multitissue_report.pdf"

fi  # end of the protein steps (skipped by --eqtl-disease-only)

EQTL_DISEASE_REPORT=""
if [ -n "$EQTL_DISEASE_TISSUE" ]; then
  IFS=',' read -ra EQTL_TISSUE_LIST <<< "$EQTL_DISEASE_TISSUE"
  EQTL_BYTISSUE_ROOT="db/results/${TRAIT_VIEW}_eqtl_bytissue"

  echo "=== 7. standalone eQTL vs disease (${#EQTL_TISSUE_LIST[@]} tissue(s), genome-wide, $N_CORES-way per tissue) ==="
  echo "tissues: ${EQTL_TISSUE_LIST[*]}"
  # One tissue at a time (not all-tissues-parallel): each tissue's coloc
  # stage already uses the full $N_CORES via its own 20-way sharding, so
  # running tissues concurrently too would massively oversubscribe the
  # machine (N_CORES x n_tissues shard processes at once).
  DONE_TISSUES=()
  for t in "${EQTL_TISSUE_LIST[@]}"; do
    echo "--- tissue: $t ---"
    EQTL_CANDIDATES_CSV="db/${TRAIT_VIEW}_${t}_eqtl_candidate_genes.csv"
    EQTL_SCREEN_CSV="db/${TRAIT_VIEW}_${t}_eqtl_screen.csv"
    EQTL_SCREENED_CSV="db/${TRAIT_VIEW}_${t}_eqtl_candidates_screened.csv"
    EQTL_INPUT_DIR="db/eqtl_disease_inputs/${TRAIT_VIEW}_${t}"
    EQTL_RESULTS_DIR="$EQTL_BYTISSUE_ROOT/$t"

    if [ "$SKIP_EQTL_DISEASE_EXISTING" = "1" ] && [ -f "$EQTL_RESULTS_DIR/summary_table.csv" ]; then
      echo "$t: skipped (--skip-eqtl-disease-existing, $EQTL_RESULTS_DIR/summary_table.csv exists)"
      DONE_TISSUES+=("$t")
      continue
    fi

    python3 scripts/find_eqtl_overlaps.py --trait-view "$TRAIT_VIEW" --tissue "$t" --out "$EQTL_CANDIDATES_CSV"
    python3 scripts/screen_eqtl_disease_genes.py --candidates-csv "$EQTL_CANDIDATES_CSV" \
      --cis-window-bp "$EQTL_DISEASE_WINDOW_BP" --out "$EQTL_SCREEN_CSV"
    python3 - "$EQTL_SCREEN_CSV" "$EQTL_SCREENED_CSV" <<'PYEOF'
import sys, pandas as pd
screen_csv, out_csv = sys.argv[1], sys.argv[2]
df = pd.read_csv(screen_csv)
df[df["has_evidence"]].to_csv(out_csv, index=False)
PYEOF
    N_SCREENED_T=$(( $(wc -l < "$EQTL_CANDIDATES_CSV") - 1 ))
    N_EVIDENCE_T=$(( $(wc -l < "$EQTL_SCREENED_CSV") - 1 ))
    if [ "$N_EVIDENCE_T" -eq 0 ]; then
      echo "$t: 0 candidate genes with eQTL evidence - skipping coloc stage for this tissue"
      continue
    fi
    python3 scripts/prepare_eqtl_disease_inputs.py --trait-view "$TRAIT_VIEW" --tissue "$t" \
      --candidates-csv "$EQTL_SCREENED_CSV" --cis-window-bp "$EQTL_DISEASE_WINDOW_BP" --out-dir "$EQTL_INPUT_DIR"

    safe_rm_rf "$EQTL_RESULTS_DIR"
    pids=()
    for i in $(seq 1 "$N_CORES"); do
      $R_ENV Rscript scripts/run_eqtl_disease_coloc.R \
        --input-dir "$EQTL_INPUT_DIR" --tissue "$t" "${OUTCOME_ARGS[@]}" \
        --shard-index "$i" --shard-count "$N_CORES" \
        --results-dir "$EQTL_RESULTS_DIR/shard_$i" \
        > "/tmp/${TRAIT_VIEW}_eqtl_disease_${t}_shard_$i.log" 2>&1 &
      pids+=($!)
    done
    fail=0
    for pid in "${pids[@]}"; do wait "$pid" || fail=1; done
    if [ "$fail" = "1" ]; then
      echo "One or more eQTL-disease shards failed for tissue $t - check /tmp/${TRAIT_VIEW}_eqtl_disease_${t}_shard_*.log" >&2
      exit 1
    fi
    python3 scripts/merge_coloc_shards.py --shard-glob "$EQTL_RESULTS_DIR/shard_*" --out-dir "$EQTL_RESULTS_DIR" \
      --csv-names "coloc_results.csv,heidi_results.csv,mr_results.csv,summary_table.csv,eqtl_disease_hits.csv"
    DONE_TISSUES+=("$t")
  done

  if [ "${#DONE_TISSUES[@]}" -gt 0 ]; then
    echo "=== 8. standalone eQTL-disease report (selected tissues combined) ==="
    python3 scripts/generate_eqtl_disease_multitissue_report.py \
      --results-root "$EQTL_BYTISSUE_ROOT" --tissues "$(IFS=,; echo "${DONE_TISSUES[*]}")" \
      --outcome-label "$OUTCOME_LABEL" --pp4-threshold "$PP4_THRESHOLD" \
      --out "$EQTL_BYTISSUE_ROOT/eqtl_disease_multitissue_report.pdf"
    EQTL_DISEASE_REPORT="$EQTL_BYTISSUE_ROOT/eqtl_disease_multitissue_report.pdf"
  else
    echo "No tissue had any candidate gene with eQTL evidence - skipping the standalone eQTL report"
  fi
fi

if [ "$EQTL_DISEASE_ONLY" = "1" ]; then
  echo ""
  echo "=== DONE (--eqtl-disease-only) ==="
  if [ -n "$EQTL_DISEASE_REPORT" ]; then
    echo "standalone eQTL-disease report: $EQTL_DISEASE_REPORT"
  else
    echo "No report was produced (no candidate gene had eQTL evidence in any selected tissue)"
  fi
  exit 0
fi

echo "=== 9. merge all reports into one combined PDF ==="
COMBINED_PDF="db/results/${TRAIT_VIEW}_combined_report.pdf"
MERGE_ARGS=(--out "$COMBINED_PDF" --title "$OUTCOME_LABEL - Combined Report"
  --section "pQTL vs Disease" "$COLOC_RESULTS_DIR/report.pdf"
  --section "Protein pQTL x eQTL x Disease (by tissue)" "$BYTISSUE_ROOT/multitissue_report.pdf")
if [ -n "$EQTL_DISEASE_REPORT" ]; then
  MERGE_ARGS+=(--section "Standalone eQTL vs Disease (genome-wide, ${#EQTL_TISSUE_LIST[@]} tissue(s))" "$EQTL_DISEASE_REPORT")
fi
if [ -n "$FINEMAP_REPORT" ]; then
  MERGE_ARGS+=(--section "Fine-mapping (SuSiE-RSS credible sets)" "$FINEMAP_REPORT")
fi
python3 scripts/merge_reports.py "${MERGE_ARGS[@]}"

echo ""
echo "=== DONE ==="
echo "Combined report (everything, one PDF): $COMBINED_PDF"
echo "pQTL-disease report:                   $COLOC_RESULTS_DIR/report.pdf"
echo "protein eQTL cross-tissue report:       $BYTISSUE_ROOT/multitissue_report.pdf"
if [ -n "$EQTL_DISEASE_REPORT" ]; then
  echo "standalone eQTL-disease report:         $EQTL_DISEASE_REPORT"
fi
if [ -n "$FINEMAP_REPORT" ]; then
  echo "fine-mapping report:                    $FINEMAP_REPORT"
fi
