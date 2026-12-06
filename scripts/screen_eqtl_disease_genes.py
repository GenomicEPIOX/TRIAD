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
import sys
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import gtex_store  # noqa: E402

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

    gtex_store.check_tissue(tissue)
    # One query against the tissue's p<1e-5 table, which holds everything that can
    # pass the 5e-8 test. So max_log10p is left blank for genes with nothing below 1e-5.
    window = pd.DataFrame({
        "gene_id": candidates["gene_id"],
        "chrom": candidates["trait_chrom"].astype(str),
        "lo": candidates["tss"].astype(int) - args.cis_window_bp,
        "hi": candidates["tss"].astype(int) + args.cis_window_bp,
    })
    con = duckdb.connect()
    con.register("cand", window)
    min_p = dict(con.sql(f"""
        SELECT c.gene_id, min(s.pval_nominal)
        FROM cand c JOIN read_parquet('{gtex_store.sig_path(tissue)}', hive_partitioning=false) s
          ON s.gene_id = c.gene_id AND s.chrom = c.chrom AND s.pos BETWEEN c.lo AND c.hi
        GROUP BY c.gene_id
    """).fetchall())

    rows = []
    for _, r in candidates.iterrows():
        p = min_p.get(r["gene_id"])
        max_p = np.nan if p is None else -np.log10(p)
        has_ev = bool(max_p >= GWS_LOG10P)
        rows.append({**r.to_dict(), "max_log10p": max_p, "has_evidence": has_ev})

    out_df = pd.DataFrame(rows)
    out_df.to_csv(args.out, index=False)
    n_ev = int(out_df["has_evidence"].sum())
    print(f"{n_ev} of {len(out_df)} candidate genes have a genome-wide-significant eQTL "
          f"in their own cis window -> {args.out}")


if __name__ == "__main__":
    main()
