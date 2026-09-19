#!/usr/bin/env python3
"""
Find candidate proteins for coloc/MR against any outcome trait already
registered in the catalog: collapse the trait's genome-wide significant SNPs
to independent lead loci, then check EVERY protein in the full UKB-PPP panel
(by gene coordinates, from the `protein` table - no pQTL data needs to be
loaded yet) for proximity to one of those loci.

This is step 1 for a new trait - its output tells you which protein tars are
worth loading with build_assoc_batch.py before running
prepare_coloc_mr_inputs.py / run_coloc_mr.R.

Usage:
    python3 find_overlaps.py --trait-view gscan_drinksperweek
    python3 find_overlaps.py --trait-view my_new_trait --window-bp 1000000
"""
import argparse

import duckdb
import pandas as pd

CATALOG_PATH = "/Users/josh/.ukbppp/catalog.duckdb"


def collapse_to_lead_loci(df: pd.DataFrame, score_col: str, locus_window_bp: int) -> pd.DataFrame:
    leads = []
    for chrom, sub in df.groupby("chrom"):
        remaining = sub.sort_values(score_col, ascending=False).copy()
        while len(remaining):
            lead = remaining.iloc[0]
            leads.append(lead)
            remaining = remaining[
                (remaining["pos19"] < lead["pos19"] - locus_window_bp)
                | (remaining["pos19"] > lead["pos19"] + locus_window_bp)
            ]
    return pd.DataFrame(leads).sort_values(["chrom", "pos19"]).reset_index(drop=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trait-view", required=True,
                     help="catalog view name for the outcome trait (e.g. gscan_drinksperweek)")
    ap.add_argument("--sig-p", type=float, default=5e-8, help="genome-wide significance threshold")
    ap.add_argument("--locus-clump-bp", type=int, default=1_000_000,
                     help="distance-based clumping window for collapsing the trait's significant SNPs to independent loci")
    ap.add_argument("--window-bp", type=int, default=1_000_000,
                     help="how far a gene body may sit from a trait locus to count as a candidate")
    ap.add_argument("--out", default=None,
                     help="default: db/<trait-view>_candidate_proteins.csv")
    args = ap.parse_args()
    out_path = args.out or f"db/{args.trait_view}_candidate_proteins.csv"

    con = duckdb.connect(CATALOG_PATH, read_only=True)

    trait_sig = con.sql(f"""
        SELECT chrom, pos19, rsid, log10p
        FROM {args.trait_view} WHERE pvalue < {args.sig_p}
    """).df()
    if trait_sig.empty:
        raise SystemExit(f"No rows in '{args.trait_view}' pass pvalue < {args.sig_p} - check the view/threshold.")
    leads = collapse_to_lead_loci(trait_sig, "log10p", args.locus_clump_bp)
    print(f"{args.trait_view}: {len(trait_sig)} genome-wide-sig SNPs -> {len(leads)} independent lead loci")

    proteins = con.sql("SELECT protein_id, hgnc_symbol, gene_chr, gene_start, gene_end FROM protein").df()

    rows = []
    for _, locus in leads.iterrows():
        nearby = proteins[
            (proteins.gene_chr == locus.chrom)
            & (proteins.gene_start - args.window_bp <= locus.pos19)
            & (proteins.gene_end + args.window_bp >= locus.pos19)
        ]
        for _, p in nearby.iterrows():
            dist = int(min(abs(p.gene_start - locus.pos19), abs(p.gene_end - locus.pos19)))
            rows.append({
                "trait_chrom": locus.chrom, "trait_pos19": locus.pos19, "trait_rsid": locus.rsid,
                "trait_log10p": locus.log10p, "protein_id": p.protein_id, "hgnc_symbol": p.hgnc_symbol,
                "dist_bp": dist,
            })

    df = pd.DataFrame(rows).sort_values("trait_log10p", ascending=False)
    print(f"{len(df)} candidate protein-near-locus pairs across the full panel "
          f"({df['protein_id'].nunique() if len(df) else 0} distinct proteins)")
    print(df.to_string(index=False) if len(df) else "(none within window - try a larger --window-bp)")
    df.to_csv(out_path, index=False)
    print(f"\nSaved -> {out_path}")


if __name__ == "__main__":
    main()
