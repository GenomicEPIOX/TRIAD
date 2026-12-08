#!/usr/bin/env python3
"""
Fine-mapping step, part 1: pull regional summary stats for one outcome/exposure trait and write one
CSV per locus for run_finemap.R.

Loci come from two places (use either or both):
  * automatic: the trait's own genome-wide-significant SNPs (--sig-p, default 5e-8), collapsed to
    independent leads by distance on hg38 (--locus-clump-bp, default 1 Mb) - the same rule as
    find_overlaps.py, but it needs no candidate-protein file, so it works for any trait view;
  * manual:    --region CHR:START-END[:LABEL] (hg38, comma-separated for several), e.g. a candidate
    gene such as DRD2:  --region 11:113000000-114100000:DRD2

Each locus is the lead SNP +/- --half-window-bp (default 500 kb); manual regions are used as given.
Output: <out-dir>/<locus>.csv (rsid, pos, effect_allele, other_allele, eaf, beta, se, pvalue, n)
        <out-dir>/_manifest.csv

Usage:
    python3 scripts/prepare_finemap_inputs.py --trait-view aud_eur_aug2023 --out-dir db/finemap_inputs/aud_eur_aug2023
    python3 scripts/prepare_finemap_inputs.py --trait-view aud_eur_aug2023 --no-auto-loci \\
        --region 11:113000000-114100000:DRD2 --out-dir db/finemap_inputs/aud_drd2
"""
import argparse
import re
from pathlib import Path

import duckdb
import pandas as pd

CATALOG_PATH = "/Users/josh/.ukbppp/catalog.duckdb"
AUTOSOMES = [str(i) for i in range(1, 23)]


def lead_loci(sig: pd.DataFrame, clump_bp: int) -> pd.DataFrame:
    leads = []
    for chrom, sub in sig.groupby("chrom"):
        rem = sub.sort_values("pvalue")
        while len(rem):
            lead = rem.iloc[0]
            leads.append(lead)
            rem = rem[(rem["pos38"] - lead["pos38"]).abs() > clump_bp]
    return pd.DataFrame(leads).sort_values(["chrom", "pos38"]).reset_index(drop=True)


def parse_regions(spec: str):
    out = []
    for item in [s for s in spec.split(",") if s.strip()]:
        m = re.fullmatch(r"(?:chr)?(\d+):(\d+)-(\d+)(?::(.+))?", item.strip())
        if not m:
            raise SystemExit(f"Bad --region '{item}': expected CHR:START-END[:LABEL] (hg38, autosomes)")
        chrom, start, end, label = m.groups()
        if int(end) <= int(start):
            raise SystemExit(f"Bad --region '{item}': END must be greater than START")
        out.append((chrom, int(start), int(end), label or f"chr{chrom}_{start}_{end}"))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trait-view", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--sig-p", type=float, default=5e-8)
    ap.add_argument("--locus-clump-bp", type=int, default=1_000_000)
    ap.add_argument("--half-window-bp", type=int, default=500_000)
    ap.add_argument("--no-auto-loci", action="store_true", help="only fine-map the --region(s)")
    ap.add_argument("--region", default="", help="CHR:START-END[:LABEL] in hg38, comma-separated")
    ap.add_argument("--min-variants", type=int, default=100)
    args = ap.parse_args()

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for old in out.glob("*.csv"):          # includes macOS '._' AppleDouble files on the SMB share
        old.unlink(missing_ok=True)
    con = duckdb.connect(CATALOG_PATH, read_only=True)

    loci = []  # (label, chrom, start, end, lead_rsid, lead_p)
    if not args.no_auto_loci:
        sig = con.sql(f"""SELECT chrom, pos38, rsid, pvalue FROM {args.trait_view}
                          WHERE pvalue < {args.sig_p} AND pos38 IS NOT NULL
                            AND chrom IN ({", ".join(repr(c) for c in AUTOSOMES)})""").df()
        leads = lead_loci(sig, args.locus_clump_bp) if len(sig) else sig
        print(f"{args.trait_view}: {len(sig)} genome-wide-significant SNPs -> {len(leads)} independent loci (hg38)")
        for _, L in leads.iterrows():
            loci.append((f"chr{L.chrom}_{int(L.pos38)}", L.chrom, int(L.pos38) - args.half_window_bp,
                         int(L.pos38) + args.half_window_bp, L.rsid, float(L.pvalue)))
    for chrom, start, end, label in parse_regions(args.region):
        loci.append((label, chrom, start, end, None, None))
    if not loci:
        raise SystemExit("No loci to fine-map (no genome-wide-significant SNPs and no --region given)")

    rows = []
    for label, chrom, start, end, lead_rsid, lead_p in loci:
        d = con.sql(f"""SELECT rsid, pos38 AS pos, effect_allele, other_allele, eaf, beta, se, pvalue, n
                        FROM {args.trait_view}
                        WHERE chrom = '{chrom}' AND pos38 BETWEEN {start} AND {end}
                          AND rsid IS NOT NULL AND se > 0 AND beta IS NOT NULL AND eaf IS NOT NULL""").df()
        n_raw = len(d)
        d = d.drop_duplicates("rsid", keep=False)  # an rsid pointing at two variants cannot be matched safely
        if lead_rsid is None and len(d):
            lead = d.sort_values("pvalue").iloc[0]
            lead_rsid, lead_p = lead.rsid, float(lead.pvalue)
        if len(d) < args.min_variants:
            print(f"  {label}: only {len(d)} usable variants - skipped")
            continue
        d.to_csv(out / f"{label}.csv", index=False)
        rows.append(dict(locus=label, chrom=chrom, start=start, end=end, lead_rsid=lead_rsid, lead_p=lead_p,
                         n_variants=len(d), n_dropped_duplicate_rsid=n_raw - len(d)))
        print(f"  {label}: chr{chrom}:{start}-{end}, {len(d)} variants, lead {lead_rsid} (p={lead_p:.1e})")
    pd.DataFrame(rows).to_csv(out / "_manifest.csv", index=False)
    print(f"{len(rows)} loci written -> {out}")


if __name__ == "__main__":
    main()
