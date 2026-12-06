#!/usr/bin/env python3
"""
Fast pre-screen: for a list of disease-associated proteins, check each
selected GTEx tissue for whether the gene has ANY genome-wide-significant eQTL SNP
in its cis window - a cheap Parquet query (no PLINK, no coloc), so all
tissues x N proteins can be checked quickly. This
tells us which (protein, tissue) pairs are actually worth running the full
triangulation pipeline (extraction + coloc + HEIDI + MR + plots) on,
instead of running every tissue in full for every protein regardless of
whether that tissue has any eQTL signal for that gene at all (most won't -
eQTL detection is famously tissue-specific and GTEx's per-tissue N is
modest).

Usage:
    python3 scripts/screen_eqtl_tissues.py \\
      --disease-results db/results/prostate_cancer_gcst90274714/summary_table.csv \\
      --out db/prostate_cancer_gcst90274714_eqtl_tissue_screen.csv
"""
import argparse
import sys
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import gtex_store  # noqa: E402

CATALOG_PATH = "/Users/josh/.ukbppp/catalog.duckdb"
GWS_LOG10P = -np.log10(5e-8)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--disease-results", required=True,
                     help="summary_table.csv from run_coloc_mr.R - screens every row in it")
    ap.add_argument("--pp4-threshold", type=float, default=0.5)
    ap.add_argument("--cis-window-bp", type=int, default=150_000)
    ap.add_argument("--tissues", default="all", help="'all' (default), 'A,B', or @file with one per line")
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

    tissues = gtex_store.resolve_tissues(args.tissues)
    print(f"{len(tissues)} GTEx tissues: {tissues}")

    con = duckdb.connect(CATALOG_PATH, read_only=True)

    rows = []
    for symbol in interesting[symbol_col].unique():
        gene = con.sql(f"SELECT protein_id, gene_chr, gene_start, gene_end FROM protein WHERE hgnc_symbol = '{symbol}'").fetchone()
        if gene is None:
            print(f"{symbol}: no protein table entry - skipped")
            continue
        protein_id, chrom, start, end = gene
        chrom = str(chrom)
        lo, hi = start - args.cis_window_bp, end + args.cis_window_bp

        ids = {}
        if chrom in gtex_store.AUTOSOMES:
            ids = {t: gtex_store.gene_id_for_symbol(t, symbol, chrom) for t in tissues}
            ids = {t: g for t, g in ids.items() if g is not None}

        min_p = {}
        if ids:
            files = [str(gtex_store.eqtl_path(t, chrom)) for t in ids]
            wanted = ", ".join(f"'{g}'" for g in sorted(set(ids.values())))
            for t, g, p in con.sql(f"""
                SELECT tissue, gene_id, min(pval_nominal)
                FROM read_parquet({files}, hive_partitioning=true,
                                  hive_types={{'tissue': VARCHAR, 'chrom': VARCHAR}})
                WHERE gene_id IN ({wanted}) AND pos BETWEEN {lo} AND {hi}
                GROUP BY tissue, gene_id
            """).fetchall():
                min_p[(t, g)] = p

        n_ev = 0
        for t in tissues:
            if chrom not in gtex_store.AUTOSOMES:
                note = f"chr{chrom} not analysed (no rsIDs)"
            elif t not in ids:
                note = "gene not tested in this tissue"
            else:
                note = ""
            p = min_p.get((t, ids.get(t)))
            max_p = np.nan if p is None else -np.log10(p)
            has_ev = bool(max_p >= GWS_LOG10P)
            n_ev += has_ev
            rows.append({"protein_id": protein_id, "hgnc_symbol": symbol, "tissue": t,
                         "max_log10p": max_p, "has_evidence": has_ev, "note": note})
        print(f"{symbol}: evidence in {n_ev}/{len(tissues)} tissues"
              + ("" if n_ev else "  <- NO EVIDENCE IN ANY TISSUE TESTED"))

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
