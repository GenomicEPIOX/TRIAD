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
#   4. screen_eqtl_tissues.py   - fast (no PLINK) pre-screen of every GTEx
#                                  tissue for the "of interest" proteins only
#   5. prepare_triangulation_inputs.py + run_triangulation.R, one process per
#                                  tissue, run only for (protein, tissue)
#                                  pairs the screen found evidence for
#   6. generate_multitissue_report.py - combined report: best tissue per
#                                  protein (regional + all HEIDI + all Z x Z
#                                  plots) and an explicit list of proteins
#                                  with no eQTL evidence in any tissue
#
# Optional, only when --eqtl-disease-tissue is given (opt-in: this scope is
# far larger than the protein-anchored stages above - a single tissue's
# candidate count typically runs into the thousands, not hundreds, since it
# isn't limited to the ~2940-protein UKB-PPP panel):
#   7. find_eqtl_overlaps.py + screen_eqtl_disease_genes.py +
#      prepare_eqtl_disease_inputs.py + sharded run_eqtl_disease_coloc.R -
#      standalone eQTL vs disease, genome-wide, no protein/pQTL layer at all
#   8. generate_eqtl_disease_report.py - its own report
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
# Usage:
#   env PATH="/opt/homebrew/bin:/opt/homebrew/sbin:/usr/bin:/bin:/usr/sbin:/sbin" \
#     bash scripts/run_full_pipeline.sh --trait-view my_trait \
#       --outcome-label "My Trait" --outcome-type cc --outcome-case-fraction 0.15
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

ROOT=/Volumes/Elements/protein_PPP
R_ENV="env PATH=/opt/homebrew/bin:/opt/homebrew/sbin:/usr/bin:/bin:/usr/sbin:/sbin"
ALL_TISSUES="Brain_Caudate_basal_ganglia,Brain_Cerebellar_Hemisphere,Brain_Cerebellum,Brain_Hippocampus,Brain_Nucleus_accumbens_basal_ganglia,Brain_Putamen_basal_ganglia,Breast_Mammary_Tissue,Liver,Lung,Prostate,Small_Intestine_Terminal_Ileum,Stomach,Testis,Thyroid,Whole_Blood"

TRAIT_VIEW=""
OUTCOME_LABEL=""
OUTCOME_TYPE="quant"
OUTCOME_CASE_FRACTION=""
N_CORES=20
TISSUES="$ALL_TISSUES"
PP4_THRESHOLD=0.5
WINDOW_SIZES="150000,500000,1000000"
CIS_WINDOW_BP=1000000
SKIP_OVERLAPS=0
SKIP_COLOC_MR=0
SKIP_EQTL=0
EQTL_DISEASE_TISSUE=""
EQTL_DISEASE_WINDOW_BP=150000
SKIP_EQTL_DISEASE_EXISTING=0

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
    --eqtl-disease-tissue) EQTL_DISEASE_TISSUE="$2"; shift 2 ;;
    --eqtl-disease-window-bp) EQTL_DISEASE_WINDOW_BP="$2"; shift 2 ;;
    --skip-eqtl-disease-existing) SKIP_EQTL_DISEASE_EXISTING=1; shift ;;
    -h|--help) sed -n '2,45p' "$0"; exit 0 ;;
    *) echo "Unknown argument: $1" >&2; exit 1 ;;
  esac
done

if [ -z "$TRAIT_VIEW" ] || [ -z "$OUTCOME_LABEL" ]; then
  echo "Error: --trait-view and --outcome-label are required (--help for usage)" >&2
  exit 1
fi
if [ "$OUTCOME_TYPE" = "cc" ] && [ -z "$OUTCOME_CASE_FRACTION" ]; then
  echo "Error: --outcome-type cc requires --outcome-case-fraction" >&2
  exit 1
fi

cd "$ROOT"
CANDIDATES_CSV="db/${TRAIT_VIEW}_candidate_proteins.csv"
COLOC_INPUT_DIR="db/coloc_mr_inputs/${TRAIT_VIEW}"
COLOC_RESULTS_DIR="db/results/${TRAIT_VIEW}"
SCREEN_CSV="db/${TRAIT_VIEW}_eqtl_tissue_screen.csv"
BYTISSUE_ROOT="db/results/${TRAIT_VIEW}_bytissue"

OUTCOME_ARGS=(--outcome-name "$OUTCOME_LABEL" --outcome-id "$(echo "$TRAIT_VIEW" | tr '[:lower:]' '[:upper:]')" --outcome-type "$OUTCOME_TYPE")
if [ "$OUTCOME_TYPE" = "cc" ]; then OUTCOME_ARGS+=(--outcome-case-fraction "$OUTCOME_CASE_FRACTION"); fi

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

echo "=== 4. all-tissue eQTL pre-screen (no PLINK) ==="
python3 scripts/screen_eqtl_tissues.py \
  --disease-results "$COLOC_RESULTS_DIR/summary_table.csv" \
  --pp4-threshold "$PP4_THRESHOLD" \
  --out "$SCREEN_CSV"

echo "=== 5. per-tissue triangulation (only screen-passing pairs, tissue-parallel) ==="
safe_rm_rf "$BYTISSUE_ROOT"
python3 - "$SCREEN_CSV" "$BYTISSUE_ROOT" <<'PYEOF'
import sys, os, pandas as pd
screen_csv, out_root = sys.argv[1], sys.argv[2]
df = pd.read_csv(screen_csv)
ev = df[df["has_evidence"]]
os.makedirs("/tmp/pipeline_tissue_candidates", exist_ok=True)
for tissue, grp in ev.groupby("tissue"):
    grp[["protein_id", "hgnc_symbol"]].to_csv(f"/tmp/pipeline_tissue_candidates/{tissue}.csv", index=False)
print(",".join(sorted(ev["tissue"].unique())))
PYEOF

IFS=',' read -ra TISSUE_LIST <<< "$TISSUES"
EVIDENCE_TISSUES=()
for t in "${TISSUE_LIST[@]}"; do
  if [ -f "/tmp/pipeline_tissue_candidates/$t.csv" ]; then EVIDENCE_TISSUES+=("$t"); fi
done
echo "${#EVIDENCE_TISSUES[@]} of ${#TISSUE_LIST[@]} tissues have >=1 (protein,tissue) pair with eQTL evidence"

pids=()
for t in "${EVIDENCE_TISSUES[@]}"; do
  (
    python3 scripts/prepare_triangulation_inputs.py \
      --trait-view "$TRAIT_VIEW" --tissue "$t" \
      --candidates-csv "/tmp/pipeline_tissue_candidates/$t.csv" \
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
for pid in "${pids[@]}"; do wait "$pid" || fail=1; done
if [ "$fail" = "1" ]; then
  echo "One or more tissue runs failed - check /tmp/${TRAIT_VIEW}_eqtl_*.log" >&2
  exit 1
fi

echo "=== 6. combined eQTL report ==="
python3 - "$BYTISSUE_ROOT" "${EVIDENCE_TISSUES[@]}" <<'PYEOF'
import sys, pandas as pd
out_root, tissues = sys.argv[1], sys.argv[2:]
frames = [pd.read_csv(f"{out_root}/{t}/triangulation_results.csv") for t in tissues]
pd.concat(frames, ignore_index=True).to_csv(f"{out_root}/all_tissues_combined.csv", index=False)
PYEOF

python3 scripts/generate_multitissue_report.py \
  --screen "$SCREEN_CSV" \
  --combined-results "$BYTISSUE_ROOT/all_tissues_combined.csv" \
  --results-root "$BYTISSUE_ROOT" \
  --outcome-label "$OUTCOME_LABEL" \
  --out "$BYTISSUE_ROOT/multitissue_report.pdf"

EQTL_DISEASE_REPORT=""
if [ -n "$EQTL_DISEASE_TISSUE" ]; then
  if [ "$EQTL_DISEASE_TISSUE" = "all" ]; then EQTL_DISEASE_TISSUE="$ALL_TISSUES"; fi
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
    echo "=== 8. standalone eQTL-disease report (all tissues combined) ==="
    python3 scripts/generate_eqtl_disease_multitissue_report.py \
      --results-root "$EQTL_BYTISSUE_ROOT" --tissues "$(IFS=,; echo "${DONE_TISSUES[*]}")" \
      --outcome-label "$OUTCOME_LABEL" --pp4-threshold "$PP4_THRESHOLD" \
      --out "$EQTL_BYTISSUE_ROOT/eqtl_disease_multitissue_report.pdf"
    EQTL_DISEASE_REPORT="$EQTL_BYTISSUE_ROOT/eqtl_disease_multitissue_report.pdf"
  else
    echo "No tissue had any candidate gene with eQTL evidence - skipping the standalone eQTL report"
  fi
fi

echo "=== 9. merge all reports into one combined PDF ==="
COMBINED_PDF="db/results/${TRAIT_VIEW}_combined_report.pdf"
MERGE_ARGS=(--out "$COMBINED_PDF" --title "$OUTCOME_LABEL - Combined Report"
  --section "pQTL vs Disease" "$COLOC_RESULTS_DIR/report.pdf"
  --section "Protein pQTL x eQTL x Disease (by tissue)" "$BYTISSUE_ROOT/multitissue_report.pdf")
if [ -n "$EQTL_DISEASE_REPORT" ]; then
  MERGE_ARGS+=(--section "Standalone eQTL vs Disease (genome-wide, all tissues)" "$EQTL_DISEASE_REPORT")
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
