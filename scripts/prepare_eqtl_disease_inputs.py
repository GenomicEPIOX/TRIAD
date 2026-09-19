#!/usr/bin/env python3
"""
For each candidate gene (from find_eqtl_overlaps.py, restricted to genes
that tissue actually has eQTL data for), pull its cis-window eQTL summary
stats and the matching region from an outcome trait, harmonize by rsid, and
write one merged CSV per gene under db/eqtl_disease_inputs/<trait>_<tissue>/
for run_eqtl_disease_coloc.R - the standalone-eQTL counterpart to
prepare_coloc_mr_inputs.py, with no pQTL/protein layer at all.

Both sides window on pos38 (hg38) - GTEx's own build, and the outcome view's
own pos38 (backfilled by build_gwas_parquet.py for every trait) - so this
has no hg19/hg38 window-mismatch risk (gotcha #11 doesn't apply here, same
reason prepare_triangulation_inputs.py avoids it).

Usage:
    python3 scripts/prepare_eqtl_disease_inputs.py \\
      --trait-view my_trait --tissue Whole_Blood \\
      --candidates-csv db/my_trait_Whole_Blood_eqtl_candidate_genes.csv
"""
import argparse
import re
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd

CATALOG_PATH = "/Users/josh/.ukbppp/catalog.duckdb"
GTEX_DIR = Path("/Volumes/Duckdbs/GTEX_duckdb")


def safe_name(gene_id: str, symbol: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", f"{symbol}_{gene_id}")


def harmonize(eqtl: pd.DataFrame, outc: pd.DataFrame) -> pd.DataFrame:
    """Same rsid-dedup-then-merge pattern as every other harmonize() in this
    pipeline (gotcha #9) - drop any rsid duplicated within a source before
    merging, align outcome alleles/sign to the eQTL's.

    Every column is already renamed to its final, source-specific name at
    the SQL SELECT (ref_e/alt_e/... vs ref_o/alt_o/...) before this is
    called, so the merge is purely on rsid with zero suffix ambiguity - the
    first version of this function relied on pandas' merge(suffixes=...) to
    disambiguate, which only suffixes columns that collide BETWEEN the two
    frames; eqtl's beta column here is named "slope" (no "beta" column to
    collide with), so outc's own "beta" passed through unsuffixed and
    "beta_o" never existed - the same bug class prepare_eqtl_inputs.py hit
    and prepare_triangulation_inputs.py was written to avoid outright.
    """
    eqtl = eqtl.drop_duplicates(subset="rsid", keep=False)
    outc = outc.drop_duplicates(subset="rsid", keep=False)
    m = eqtl.merge(outc, on="rsid", how="inner")
    same = (m["ref_e"] == m["ref_o"]) & (m["alt_e"] == m["alt_o"])
    swap = (m["ref_e"] == m["alt_o"]) & (m["alt_e"] == m["ref_o"])
    m = m[same | swap].copy()
    flip = swap & ~same
    m.loc[flip, "beta_o"] = -m.loc[flip, "beta_o"]
    m["effect_allele"] = m["alt_e"]
    m["other_allele"] = m["ref_e"]
    return m


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trait-view", required=True)
    ap.add_argument("--tissue", required=True)
    ap.add_argument("--candidates-csv", required=True)
    ap.add_argument("--cis-window-bp", type=int, default=150_000)
    ap.add_argument("--out-dir", default=None)
    args = ap.parse_args()
    out_dir = Path(args.out_dir) if args.out_dir else \
        Path(f"/Volumes/Elements/protein_PPP/db/eqtl_disease_inputs/{args.trait_view}_{args.tissue}")

    gtex_path = GTEX_DIR / f"{args.tissue}.duckdb"
    if not gtex_path.exists():
        raise SystemExit(f"No GTEx database for tissue '{args.tissue}' at {gtex_path}")

    con = duckdb.connect(CATALOG_PATH, read_only=True)
    con.sql(f"ATTACH '{gtex_path}' AS gtex (READ_ONLY)")

    n_sample = con.sql("SELECT maf, ma_count FROM gtex.eqtls WHERE maf > 0.05 USING SAMPLE 2000").df()
    tissue_n = int(round((n_sample["ma_count"] / (2 * n_sample["maf"])).median()))
    print(f"Derived N={tissue_n} for GTEx tissue '{args.tissue}'")

    candidates = pd.read_csv(args.candidates_csv).drop_duplicates("gene_id")
    print(f"{len(candidates)} candidate genes to extract")

    out_dir.mkdir(parents=True, exist_ok=True)
    manifest = []
    counts = {"no_eqtl": 0, "no_outc": 0, "no_overlap": 0}
    for _, row in candidates.iterrows():
        gene_id, symbol, tss, chrom = row["gene_id"], row["hgnc_symbol"], int(row["tss"]), str(row["trait_chrom"])
        lo, hi = tss - args.cis_window_bp, tss + args.cis_window_bp

        eqtl = con.sql(f"""
            SELECT rsid, pos AS pos38, ref AS ref_e, alt AS alt_e, maf AS maf_eqtl,
                   slope AS beta_eqtl, slope_se AS se_eqtl, pval_nominal AS pval_eqtl
            FROM gtex.eqtls WHERE gene_id = '{gene_id}'
              AND chr = 'chr{chrom}' AND pos BETWEEN {lo} AND {hi} AND rsid IS NOT NULL
        """).df()
        if eqtl.empty:
            print(f"{symbol} ({gene_id}): 0 eQTL variants in cis window - skipped")
            counts["no_eqtl"] += 1
            continue

        outc = con.sql(f"""
            SELECT rsid, effect_allele AS alt_o, other_allele AS ref_o, eaf AS eaf_outcome,
                   beta AS beta_o, se AS se_outcome, pvalue AS pval_outcome,
                   log10p AS log10p_outcome, n AS n_outcome
            FROM {args.trait_view} WHERE chrom = '{chrom}'
              AND pos38 BETWEEN {lo} AND {hi} AND rsid IS NOT NULL AND rsid != '.'
        """).df()
        if outc.empty:
            print(f"{symbol} ({gene_id}): 0 outcome variants in cis window - skipped")
            counts["no_outc"] += 1
            continue

        merged = harmonize(eqtl, outc)
        merged = merged.rename(columns={"beta_o": "beta_outcome"})
        merged = merged[(merged["maf_eqtl"] > 0) & merged["se_eqtl"].notna() & (merged["se_eqtl"] > 0)]
        if merged.empty:
            print(f"{symbol} ({gene_id}): 0 overlapping variants after harmonization - skipped")
            counts["no_overlap"] += 1
            continue

        merged["log10p_eqtl"] = -np.log10(merged["pval_eqtl"].clip(lower=1e-300))
        merged["n_eqtl"] = tissue_n
        merged["gene_id"] = gene_id
        merged["hgnc_symbol"] = symbol
        merged["chrom"] = chrom
        merged["gene_tss"] = tss
        merged["tissue"] = args.tissue

        safe_id = safe_name(gene_id, symbol)
        out_path = out_dir / f"{safe_id}.csv"
        merged.to_csv(out_path, index=False)
        manifest.append({"gene_id": gene_id, "hgnc_symbol": symbol, "n_variants": len(merged), "path": str(out_path)})
        print(f"{symbol} ({gene_id}): {len(merged)} harmonized eQTL/outcome variants -> {out_path}")

    pd.DataFrame(manifest).to_csv(out_dir / "_manifest.csv", index=False)
    print(f"\n{len(manifest)} genes prepared -> {out_dir}/_manifest.csv (skipped: {counts})")


if __name__ == "__main__":
    main()
