#!/usr/bin/env python3
"""
Fast pre-screen: for a list of disease-associated proteins, check every
GTEx tissue for whether the gene has ANY genome-wide-significant eQTL SNP
in its cis window - a cheap, indexed DuckDB query (no PLINK, no coloc), so
all 14 tissues x N proteins can be checked in well under a minute. This
tells us which (protein, tissue) pairs are actually worth running the full
triangulation pipeline (extraction + coloc + HEIDI + MR + plots) on,
instead of running all 14 tissues in full for every protein regardless of
whether that tissue has any eQTL signal for that gene at all (most won't -
eQTL detection is famously tissue-specific and GTEx's per-tissue N is
modest).

Usage:
    python3 scripts/screen_eqtl_tissues.py \\
      --disease-results db/results/prostate_cancer_gcst90274714/summary_table.csv \\
      --out db/prostate_cancer_gcst90274714_eqtl_tissue_screen.csv
"""
import argparse
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd

CATALOG_PATH = "/Users/josh/.ukbppp/catalog.duckdb"
GTEX_DIR = Path("/Volumes/Duckdbs/GTEX_duckdb")
GWS_LOG10P = -np.log10(5e-8)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--disease-results", required=True,
                     help="summary_table.csv from run_coloc_mr.R - screens every row in it")
    ap.add_argument("--pp4-threshold", type=float, default=0.5)
    ap.add_argument("--cis-window-bp", type=int, default=150_000)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    disease = pd.read_csv(args.disease_results)
    bonf = disease["p_bonferroni_threshold"].iloc[0]
    interesting = disease[(disease["pval"] < bonf) | (disease["PP.H4.abf"] > args.pp4_threshold)]
    symbol_col = "hgnc_symbol.x" if "hgnc_symbol.x" in interesting.columns else "hgnc_symbol"
    print(f"{len(interesting)} disease-associated proteins (of {len(disease)} tested) to screen")
    # summary_table.csv only carries hgnc_symbol, not protein_id (a gap worth
    # fixing in run_coloc_mr.R later) - look up by symbol instead, which the
    # `protein` table also supports and which is unambiguous for this panel

    tissues = sorted(p.stem for p in GTEX_DIR.glob("*.duckdb"))
    print(f"{len(tissues)} GTEx tissues: {tissues}")

    con = duckdb.connect(CATALOG_PATH, read_only=True)
    for t in tissues:
        con.sql(f"ATTACH '{GTEX_DIR / (t + '.duckdb')}' AS gtex_{t} (READ_ONLY)")

    rows = []
    for symbol in interesting[symbol_col].unique():
        gene = con.sql(f"SELECT protein_id, gene_chr, gene_start, gene_end FROM protein WHERE hgnc_symbol = '{symbol}'").fetchone()
        if gene is None:
            print(f"{symbol}: no protein table entry - skipped")
            continue
        protein_id, chrom, start, end = gene
        lo, hi = start - args.cis_window_bp, end + args.cis_window_bp

        any_evidence = False
        for t in tissues:
            gene_row = con.sql(f"SELECT gene_id FROM gtex_{t}.genes WHERE gene_name = '{symbol}'").fetchone()
            if gene_row is None:
                rows.append({"protein_id": protein_id, "hgnc_symbol": symbol, "tissue": t,
                             "max_log10p": np.nan, "has_evidence": False, "note": "no GTEx gene match"})
                continue
            max_p = con.sql(f"""
                SELECT max(-log10(pval_nominal)) FROM gtex_{t}.eqtls
                WHERE gene_id = '{gene_row[0]}' AND chr = 'chr{chrom}' AND pos BETWEEN {lo} AND {hi}
            """).fetchone()[0]
            has_ev = (max_p is not None) and (max_p >= GWS_LOG10P)
            any_evidence = any_evidence or has_ev
            rows.append({"protein_id": protein_id, "hgnc_symbol": symbol, "tissue": t,
                         "max_log10p": max_p, "has_evidence": has_ev, "note": ""})
        print(f"{symbol}: evidence in {sum(1 for x in rows if x['protein_id'] == protein_id and x['has_evidence'])}/{len(tissues)} tissues"
              + ("" if any_evidence else "  <- NO EVIDENCE IN ANY TISSUE"))

    out_df = pd.DataFrame(rows)
    out_df.to_csv(args.out, index=False)
    n_prot = out_df["protein_id"].nunique()
    n_pairs = int(out_df["has_evidence"].sum())
    n_zero = out_df.groupby("protein_id")["has_evidence"].any()
    n_zero = int((~n_zero).sum())
    print(f"\n{out_df.shape[0]} protein x tissue checks -> {args.out}")
    print(f"{n_pairs} (protein, tissue) pairs have genome-wide-significant eQTL evidence, "
          f"out of {n_prot} proteins x {len(tissues)} tissues")
    print(f"{n_zero} protein(s) have NO eQTL evidence in ANY of the {len(tissues)} tissues")


if __name__ == "__main__":
    main()
