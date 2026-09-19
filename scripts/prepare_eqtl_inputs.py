#!/usr/bin/env python3
"""
For each candidate protein (from a find_overlaps.py-style candidates CSV,
restricted to proteins actually loaded in `assoc`), pull its cis-window pQTL
summary stats and the matching cis-eQTL summary stats for the same gene from
a GTEx tissue database, harmonize by rsid, and write one merged CSV per
protein under db/eqtl_mr_inputs/<tissue>/<protein_id_safe>.csv for
run_pqtl_eqtl_coloc.R to test whether the pQTL and eQTL signals share a
causal variant (i.e. is the protein-level association transcriptionally
driven, or something else - post-transcriptional regulation, or an Olink
epitope-binding artifact).

Unlike prepare_coloc_mr_inputs.py (pQTL vs an outcome GWAS, which may be
hg19), both sides here are hg38 - `assoc`'s pos38 and GTEx v8's own `pos` -
so there's no build-conversion step and no risk of gotcha #11's coordinate
mismatch (see docs/gscan_coloc_mr_pipeline.md).

GTEx tissue databases live at /Volumes/Duckdbs/GTEX_duckdb/<Tissue>.duckdb
(one file per tissue, ~8-31GB each, already indexed on gene_id/rsid/chr+pos -
attached read-only into the same DuckDB connection as the catalog, not
copied).

Usage:
    python3 scripts/prepare_eqtl_inputs.py --tissue Prostate \\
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


def harmonize(exp: pd.DataFrame, eqtl: pd.DataFrame) -> pd.DataFrame:
    """exp, eqtl both indexed by rsid; align eQTL slope sign to the pQTL's
    effect allele. Same rsid-non-uniqueness handling as
    prepare_coloc_mr_inputs.py's harmonize() (gotcha #9) - drop every
    duplicated rsid from BOTH sides before merging, rather than risk
    coloc.abf silently choking on (or a merge silently fanning out into)
    duplicate "snp" entries.

    GTEx's `maf` is minor-allele frequency, which is allele-assignment-
    invariant (it's already min(af, 1-af)) - unlike the pQTL/outcome-GWAS
    eaf columns elsewhere in this pipeline, it needs no flip on an allele
    swap, only `slope` (the eQTL beta) does.
    """
    exp = exp.drop_duplicates(subset="rsid", keep=False)
    eqtl = eqtl.drop_duplicates(subset="rsid", keep=False)
    m = exp.merge(eqtl, on="rsid", how="inner", suffixes=("_exp", "_eqtl"))
    same = (m["ref_exp"] == m["ref_eqtl"]) & (m["alt_exp"] == m["alt_eqtl"])
    swapped = (m["ref_exp"] == m["alt_eqtl"]) & (m["alt_exp"] == m["ref_eqtl"])
    m = m[same | swapped].copy()
    flip = swapped & ~same
    m.loc[flip, "slope"] = -m.loc[flip, "slope"]
    m["effect_allele"] = m["alt_exp"]
    m["other_allele"] = m["ref_exp"]
    return m


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tissue", required=True,
                     help="GTEx tissue name, matching <tissue>.duckdb under " + str(GTEX_DIR))
    ap.add_argument("--candidates-csv", required=True,
                     help="output of find_overlaps.py (or any CSV with a protein_id column)")
    ap.add_argument("--cis-window-bp", type=int, default=150_000,
                     help="+/- window around each protein's gene body to pull (default 150kb, "
                          "matching prepare_coloc_mr_inputs.py's default)")
    ap.add_argument("--out-dir", default=None,
                     help="default: db/eqtl_mr_inputs/<tissue>")
    args = ap.parse_args()
    out_dir = Path(args.out_dir) if args.out_dir else Path(f"/Volumes/Elements/protein_PPP/db/eqtl_mr_inputs/{args.tissue}")

    gtex_path = GTEX_DIR / f"{args.tissue}.duckdb"
    if not gtex_path.exists():
        available = sorted(p.stem for p in GTEX_DIR.glob("*.duckdb"))
        raise SystemExit(f"No GTEx database for tissue '{args.tissue}' at {gtex_path}\n"
                          f"Available tissues: {available}")

    con = duckdb.connect(CATALOG_PATH, read_only=True)
    con.sql(f"ATTACH '{gtex_path}' AS gtex (READ_ONLY)")

    # GTEx's eqtls table has no direct sample-size column, but N is a
    # tissue-wide constant (the same donor set is tested for every gene) and
    # is exactly recoverable from ma_count = round(2 * N * maf) on any row -
    # verified against GTEx v8's published per-tissue N (Whole_Blood=670,
    # Testis=322, Prostate=221, all recovered exactly this way).
    n_sample = con.sql("SELECT maf, ma_count FROM gtex.eqtls WHERE maf > 0.05 USING SAMPLE 2000").df()
    tissue_n = int(round((n_sample["ma_count"] / (2 * n_sample["maf"])).median()))
    print(f"Derived N={tissue_n} for GTEx tissue '{args.tissue}' from ma_count/(2*maf)")

    candidates = pd.read_csv(args.candidates_csv)
    loaded = set(con.sql("SELECT DISTINCT protein_id FROM sig_hits").df()["protein_id"])
    candidates = candidates[candidates["protein_id"].isin(loaded)]
    not_loaded = set(pd.read_csv(args.candidates_csv)["protein_id"]) - loaded
    if not_loaded:
        print(f"{len(not_loaded)} candidate protein(s) not yet loaded in `assoc`, skipping: "
              f"{sorted(not_loaded)[:5]}{' ...' if len(not_loaded) > 5 else ''}")

    out_dir.mkdir(parents=True, exist_ok=True)
    manifest = []
    n_no_gene, n_no_exp, n_no_eqtl, n_no_overlap = 0, 0, 0, 0
    for protein_id, grp in candidates.groupby("protein_id"):
        gene = con.sql(f"""
            SELECT gene_chr, gene_start, gene_end, hgnc_symbol FROM protein
            WHERE protein_id = '{protein_id}'
        """).fetchone()
        chrom, start, end, symbol = gene
        lo, hi = start - args.cis_window_bp, end + args.cis_window_bp

        gene_row = con.sql(f"SELECT gene_id FROM gtex.genes WHERE gene_name = '{symbol}'").fetchone()
        if gene_row is None:
            print(f"{protein_id} ({symbol}): no matching GTEx gene_id for symbol '{symbol}' - skipped")
            n_no_gene += 1
            continue
        gtex_gene_id = gene_row[0]

        exp = con.sql(f"""
            SELECT rsid, pos38, ref, alt, af_alt AS af, beta, se, log10p, n
            FROM assoc WHERE protein_id = '{protein_id}' AND chrom = '{chrom}'
              AND pos38 BETWEEN {lo} AND {hi} AND rsid IS NOT NULL
        """).df()
        if exp.empty:
            print(f"{protein_id} ({symbol}): 0 pQTL variants in cis window - skipped")
            n_no_exp += 1
            continue

        eqtl = con.sql(f"""
            SELECT rsid, pos AS pos38, ref, alt, maf, slope, slope_se, pval_nominal
            FROM gtex.eqtls WHERE gene_id = '{gtex_gene_id}'
              AND chr = 'chr{chrom}' AND pos BETWEEN {lo} AND {hi} AND rsid IS NOT NULL
        """).df()
        if eqtl.empty:
            print(f"{protein_id} ({symbol}): 0 GTEx {args.tissue} eQTL variants in cis window - skipped")
            n_no_eqtl += 1
            continue

        merged = harmonize(exp, eqtl)
        if merged.empty:
            print(f"{protein_id} ({symbol}): 0 overlapping pQTL/eQTL variants after harmonization - skipped")
            n_no_overlap += 1
            continue
        # GTEx occasionally retains rows for a variant that's monomorphic
        # within this tissue's sample subset (maf=0, slope_se=NaN) even
        # though it cleared whatever genome-wide filter produced this file -
        # same class of edge case as the "MAF strictly >0 & <1" gotcha
        # already documented for the disease-GWAS side. A couple of bad rows
        # would otherwise fail coloc.abf for the whole protein, so drop them
        # here rather than downstream.
        n_before = len(merged)
        merged = merged[(merged["maf"] > 0) & merged["slope_se"].notna() & (merged["slope_se"] > 0)]
        if len(merged) < n_before:
            print(f"{protein_id} ({symbol}): dropped {n_before - len(merged)} monomorphic-in-tissue "
                  f"eQTL row(s) (maf=0 or slope_se missing)")
        if merged.empty:
            print(f"{protein_id} ({symbol}): 0 usable variants after dropping monomorphic rows - skipped")
            n_no_overlap += 1
            continue

        merged["log10p_eqtl"] = -np.log10(merged["pval_nominal"].clip(lower=1e-300))
        # only rsid/pos38/ref/alt exist on both sides pre-merge and get
        # pandas' _exp/_eqtl suffix treatment; af/beta/se/log10p/n have no
        # eqtl-side counterpart with the same raw name (eqtl's analogous
        # columns are maf/slope/slope_se/pval_nominal) so they pass through
        # the merge unsuffixed - map from their actual (unsuffixed) names.
        cols = {
            "rsid": "rsid", "pos38_exp": "pos38", "effect_allele": "effect_allele",
            "other_allele": "other_allele",
            "beta": "beta_exposure", "se": "se_exposure", "af": "eaf_exposure",
            "log10p": "log10p_exposure", "n": "n_exposure",
            "slope": "beta_eqtl", "slope_se": "se_eqtl", "pval_nominal": "pval_eqtl",
            "log10p_eqtl": "log10p_eqtl", "maf": "maf_eqtl",
        }
        merged = merged.rename(columns=cols)
        merged["protein_id"] = protein_id
        merged["hgnc_symbol"] = symbol
        merged["chrom"] = chrom
        merged["gene_start"] = start
        merged["gene_end"] = end
        merged["tissue"] = args.tissue
        merged["n_eqtl"] = tissue_n
        # aliases so plot_zz.py (written for pQTL-vs-outcome-GWAS) works
        # unchanged here - geno_sd() only uses af via sqrt(2*af*(1-af)),
        # which is symmetric in af vs 1-af, so GTEx's already-minor af
        # (maf_eqtl) is a safe drop-in for what plot_zz.py calls eaf_outcome
        merged["beta_outcome"] = merged["beta_eqtl"]
        merged["eaf_outcome"] = merged["maf_eqtl"]
        merged["log10p_outcome"] = merged["log10p_eqtl"]

        out_path = out_dir / f"{safe_name(protein_id)}.csv"
        merged.to_csv(out_path, index=False)
        manifest.append({"protein_id": protein_id, "hgnc_symbol": symbol,
                          "n_variants": len(merged), "path": str(out_path)})
        print(f"{protein_id} ({symbol}): {len(merged)} harmonized pQTL/eQTL variants -> {out_path}")

    pd.DataFrame(manifest).to_csv(out_dir / "_manifest.csv", index=False)
    print(f"\n{len(manifest)} proteins prepared -> {out_dir}/_manifest.csv "
          f"(skipped: {n_no_gene} no GTEx gene match, {n_no_exp} no pQTL variants, "
          f"{n_no_eqtl} no eQTL variants, {n_no_overlap} no rsid overlap)")


if __name__ == "__main__":
    main()
