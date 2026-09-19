#!/usr/bin/env python3
"""
Three-way harmonization: for each candidate protein, pull its cis-window
pQTL (UKB-PPP), cis-eQTL (GTEx, one tissue), and outcome-GWAS summary stats
and inner-join all three by rsid, so run_triangulation.R can test all three
pairwise colocalizations (pQTL-disease, pQTL-eQTL, eQTL-disease) plus both
MR arms (pQTL->disease, eQTL->disease/TWAS-style) on a SINGLE consistent
variant set - not three separately-harmonized pairs that could silently
disagree on which rsids survive.

Every column is renamed to its final name immediately at the SQL SELECT
(ref_p/alt_p/beta_p/... for pQTL, _e for eQTL, _o for outcome) before any
merge, specifically to avoid the column-suffix ambiguity bug hit in
prepare_eqtl_inputs.py's first version (pandas only suffixes columns that
collide between the CURRENT two frames being merged - across a three-way
merge that's easy to get wrong, so here every source's columns are already
uniquely named going in, and merges are on rsid alone).

All three sources are windowed on pos38 (hg38) - `assoc`, GTEx, and (as of
build_gwas_parquet.py's backfill) the outcome-trait view all carry it, so
this sidesteps gotcha #11's hg19/hg38 window-mismatch bug entirely rather
than working around it.

Usage:
    python3 scripts/prepare_triangulation_inputs.py \\
      --trait-view prostate_cancer_gcst90274714 --tissue Prostate \\
      --candidates-csv db/prostate_cancer_gcst90274714_candidate_proteins.csv
"""
import argparse
import re
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd

CATALOG_PATH = "/Users/josh/.ukbppp/catalog.duckdb"
GTEX_DIR = Path("/Volumes/Duckdbs/GTEX_duckdb")


def safe_name(protein_id: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", protein_id)


def harmonize_three(exp: pd.DataFrame, eqtl: pd.DataFrame, outc: pd.DataFrame) -> pd.DataFrame:
    """Drop any rsid duplicated within a single source before merging
    (gotcha #9 - same rationale as the two-way harmonize() functions), then
    inner-join all three on rsid (no suffix collisions possible - every
    column already has its final, source-specific name). Align eQTL and
    outcome alleles/signs to the pQTL's (ref_p, alt_p); drop a variant if
    either side's alleles don't match either orientation against the pQTL.
    """
    exp = exp.drop_duplicates(subset="rsid", keep=False)
    eqtl = eqtl.drop_duplicates(subset="rsid", keep=False)
    outc = outc.drop_duplicates(subset="rsid", keep=False)
    m = exp.merge(eqtl, on="rsid", how="inner").merge(outc, on="rsid", how="inner")

    e_same = (m["ref_p"] == m["ref_e"]) & (m["alt_p"] == m["alt_e"])
    e_swap = (m["ref_p"] == m["alt_e"]) & (m["alt_p"] == m["ref_e"])
    o_same = (m["ref_p"] == m["ref_o"]) & (m["alt_p"] == m["alt_o"])
    o_swap = (m["ref_p"] == m["alt_o"]) & (m["alt_p"] == m["ref_o"])
    m = m[(e_same | e_swap) & (o_same | o_swap)].copy()

    e_flip = e_swap & ~e_same
    o_flip = o_swap & ~o_same
    # re-derive on the filtered frame (index-aligned boolean masks from above
    # still apply since we only dropped rows, never reordered)
    m.loc[e_flip.reindex(m.index, fill_value=False), "beta_e"] *= -1
    m.loc[o_flip.reindex(m.index, fill_value=False), "beta_o"] *= -1
    m["effect_allele"] = m["alt_p"]
    m["other_allele"] = m["ref_p"]
    return m


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trait-view", required=True, help="outcome catalog view name, e.g. prostate_cancer_gcst90274714")
    ap.add_argument("--tissue", required=True, help="GTEx tissue name, matching <tissue>.duckdb")
    ap.add_argument("--candidates-csv", required=True)
    ap.add_argument("--cis-window-bp", type=int, default=150_000)
    ap.add_argument("--out-dir", default=None, help="default: db/triangulation_inputs/<trait-view>_<tissue>")
    args = ap.parse_args()
    out_dir = Path(args.out_dir) if args.out_dir else \
        Path(f"/Volumes/Elements/protein_PPP/db/triangulation_inputs/{args.trait_view}_{args.tissue}")

    gtex_path = GTEX_DIR / f"{args.tissue}.duckdb"
    if not gtex_path.exists():
        raise SystemExit(f"No GTEx database for tissue '{args.tissue}' at {gtex_path}")

    con = duckdb.connect(CATALOG_PATH, read_only=True)
    con.sql(f"ATTACH '{gtex_path}' AS gtex (READ_ONLY)")

    n_sample = con.sql("SELECT maf, ma_count FROM gtex.eqtls WHERE maf > 0.05 USING SAMPLE 2000").df()
    tissue_n = int(round((n_sample["ma_count"] / (2 * n_sample["maf"])).median()))
    print(f"Derived N={tissue_n} for GTEx tissue '{args.tissue}'")

    candidates = pd.read_csv(args.candidates_csv)
    loaded = set(con.sql("SELECT DISTINCT protein_id FROM sig_hits").df()["protein_id"])
    candidates = candidates[candidates["protein_id"].isin(loaded)]

    out_dir.mkdir(parents=True, exist_ok=True)
    manifest = []
    counts = {"no_gene": 0, "no_exp": 0, "no_eqtl": 0, "no_outc": 0, "no_overlap": 0}
    for protein_id, grp in candidates.groupby("protein_id"):
        gene = con.sql(f"""
            SELECT gene_chr, gene_start, gene_end, hgnc_symbol FROM protein
            WHERE protein_id = '{protein_id}'
        """).fetchone()
        chrom, start, end, symbol = gene
        lo, hi = start - args.cis_window_bp, end + args.cis_window_bp

        gene_row = con.sql(f"SELECT gene_id FROM gtex.genes WHERE gene_name = '{symbol}'").fetchone()
        if gene_row is None:
            print(f"{protein_id} ({symbol}): no matching GTEx gene_id - skipped")
            counts["no_gene"] += 1
            continue
        gtex_gene_id = gene_row[0]

        exp = con.sql(f"""
            SELECT rsid, pos38, ref AS ref_p, alt AS alt_p, af_alt AS af_p,
                   beta AS beta_p, se AS se_p, log10p AS log10p_p, n AS n_p
            FROM assoc WHERE protein_id = '{protein_id}' AND chrom = '{chrom}'
              AND pos38 BETWEEN {lo} AND {hi} AND rsid IS NOT NULL
        """).df()
        if exp.empty:
            print(f"{protein_id} ({symbol}): 0 pQTL variants in cis window - skipped")
            counts["no_exp"] += 1
            continue

        eqtl = con.sql(f"""
            SELECT rsid, ref AS ref_e, alt AS alt_e, maf AS maf_e,
                   slope AS beta_e, slope_se AS se_e, pval_nominal AS pval_e
            FROM gtex.eqtls WHERE gene_id = '{gtex_gene_id}'
              AND chr = 'chr{chrom}' AND pos BETWEEN {lo} AND {hi} AND rsid IS NOT NULL
        """).df()
        if eqtl.empty:
            print(f"{protein_id} ({symbol}): 0 GTEx {args.tissue} eQTL variants in cis window - skipped")
            counts["no_eqtl"] += 1
            continue

        outc = con.sql(f"""
            SELECT rsid, effect_allele AS alt_o, other_allele AS ref_o, eaf AS af_o,
                   beta AS beta_o, se AS se_o, pvalue AS pval_o, log10p AS log10p_o, n AS n_o
            FROM {args.trait_view} WHERE chrom = '{chrom}'
              AND pos38 BETWEEN {lo} AND {hi} AND rsid IS NOT NULL AND rsid != '.'
        """).df()
        if outc.empty:
            print(f"{protein_id} ({symbol}): 0 outcome variants in cis window - skipped")
            counts["no_outc"] += 1
            continue

        merged = harmonize_three(exp, eqtl, outc)
        if merged.empty:
            print(f"{protein_id} ({symbol}): 0 variants shared by all three sources - skipped")
            counts["no_overlap"] += 1
            continue
        merged = merged[(merged["maf_e"] > 0) & merged["se_e"].notna() & (merged["se_e"] > 0)]
        if merged.empty:
            print(f"{protein_id} ({symbol}): 0 usable variants after dropping monomorphic eQTL rows - skipped")
            counts["no_overlap"] += 1
            continue

        merged["log10p_e"] = -np.log10(merged["pval_e"].clip(lower=1e-300))
        merged = merged.rename(columns={
            "beta_p": "beta_exposure", "se_p": "se_exposure", "af_p": "eaf_exposure",
            "log10p_p": "log10p_exposure", "n_p": "n_exposure",
            "beta_e": "beta_eqtl", "se_e": "se_eqtl", "pval_e": "pval_eqtl",
            "log10p_e": "log10p_eqtl", "maf_e": "maf_eqtl",
            "beta_o": "beta_outcome", "se_o": "se_outcome", "af_o": "eaf_outcome",
            "pval_o": "pval_outcome", "log10p_o": "log10p_outcome", "n_o": "n_outcome",
        })
        merged["n_eqtl"] = tissue_n
        merged["protein_id"] = protein_id
        merged["hgnc_symbol"] = symbol
        merged["chrom"] = chrom
        merged["gene_start"] = start
        merged["gene_end"] = end
        merged["tissue"] = args.tissue

        out_path = out_dir / f"{safe_name(protein_id)}.csv"
        merged.to_csv(out_path, index=False)
        manifest.append({"protein_id": protein_id, "hgnc_symbol": symbol,
                          "n_variants": len(merged), "path": str(out_path)})
        print(f"{protein_id} ({symbol}): {len(merged)} variants shared by pQTL+eQTL+outcome -> {out_path}")

    pd.DataFrame(manifest).to_csv(out_dir / "_manifest.csv", index=False)
    print(f"\n{len(manifest)} proteins prepared -> {out_dir}/_manifest.csv "
          f"(skipped: {counts})")


if __name__ == "__main__":
    main()
