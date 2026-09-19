#!/usr/bin/env python3
"""
Fast pre-screen for find_eqtl_overlaps.py's candidate list: TSS-proximity
alone (its only filter) means most candidates have no real eQTL signal at
all - this checks each one for a genome-wide-significant eQTL SNP in its
own cis window (cheap, indexed DuckDB query, no PLINK) before the expensive
coloc/HEIDI/MR/PLINK pipeline runs on it. The outcome side needs no
screening here (unlike screen_eqtl_tissues.py's protein-based candidates) -
every candidate already sits next to a genome-wide-significant disease
locus by construction (that's how find_eqtl_overlaps.py found it).

Usage:
    python3 scripts/screen_eqtl_disease_genes.py \\
      --candidates-csv db/my_trait_Whole_Blood_eqtl_candidate_genes.csv \\
      --cis-window-bp 150000 --out db/my_trait_Whole_Blood_eqtl_screen.csv
"""
import argparse
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd

GTEX_DIR = Path("/Volumes/Duckdbs/GTEX_duckdb")
GWS_LOG10P = -np.log10(5e-8)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--candidates-csv", required=True, help="output of find_eqtl_overlaps.py")
    ap.add_argument("--cis-window-bp", type=int, default=150_000)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    candidates = pd.read_csv(args.candidates_csv).drop_duplicates("gene_id")
    tissue = candidates["tissue"].iloc[0]
    print(f"{len(candidates)} candidate genes to screen (tissue: {tissue})")

    gtex_path = GTEX_DIR / f"{tissue}.duckdb"
    con = duckdb.connect()
    con.sql(f"ATTACH '{gtex_path}' AS gtex (READ_ONLY)")

    rows = []
    for _, r in candidates.iterrows():
        lo, hi = int(r["tss"]) - args.cis_window_bp, int(r["tss"]) + args.cis_window_bp
        max_p = con.sql(f"""
            SELECT max(-log10(pval_nominal)) FROM gtex.eqtls
            WHERE gene_id = '{r['gene_id']}' AND chr = 'chr{r['trait_chrom']}' AND pos BETWEEN {lo} AND {hi}
        """).fetchone()[0]
        has_ev = (max_p is not None) and (max_p >= GWS_LOG10P)
        rows.append({**r.to_dict(), "max_log10p": max_p, "has_evidence": has_ev})

    out_df = pd.DataFrame(rows)
    out_df.to_csv(args.out, index=False)
    n_ev = int(out_df["has_evidence"].sum())
    print(f"{n_ev} of {len(out_df)} candidate genes have a genome-wide-significant eQTL "
          f"in their own cis window -> {args.out}")


if __name__ == "__main__":
    main()
