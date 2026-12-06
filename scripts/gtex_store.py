#!/usr/bin/env python3
"""
Read access to the GTEx v8 Parquet layout built by build_gtex_parquet.py.
Every pipeline script that needs eQTL data goes through this module, so the
data location and the tissue list are defined in one place.

Data location: $GTEX_PARQUET_DIR, or the default below.

Only chromosomes 1-22 are used: chrX is in the Parquet files but has no rsIDs,
and this pipeline matches variants between datasets by rsID.

Command line:
    python3 scripts/gtex_store.py --list
    python3 scripts/gtex_store.py --resolve all
    python3 scripts/gtex_store.py --resolve Liver,Whole_Blood
    python3 scripts/gtex_store.py --resolve @my_tissues.txt   # one name per line, # for comments
"""
import argparse
import csv
import os
from functools import lru_cache
from pathlib import Path

PARQUET_DIR = Path(os.environ.get("GTEX_PARQUET_DIR", "/Volumes/Elements/GTEX_duckdb/GTEx_v8_parquet"))
AUTOSOMES = [str(i) for i in range(1, 23)]


def available_tissues():
    root = PARQUET_DIR / "eqtl"
    if not root.is_dir():
        raise SystemExit(f"No eQTL data at {root} - is the drive mounted? (set GTEX_PARQUET_DIR to override)")
    return sorted(p.name.split("=", 1)[1] for p in root.glob("tissue=*")
                  if p.is_dir() and not p.name.endswith(".tmp"))


def resolve_tissues(spec=None):
    """'all' (default), 'A,B', or '@file' -> list of tissue names, checked against the data."""
    available = available_tissues()
    if spec is None or spec.strip() in ("", "all"):
        return available
    if spec.startswith("@"):
        path = Path(spec[1:]).expanduser()
        if not path.is_file():
            raise SystemExit(f"Tissue list file not found: {path}")
        names = [line.split("#")[0] for line in path.read_text().splitlines()]
    else:
        names = spec.split(",")
    names = list(dict.fromkeys(n.strip() for n in names if n.strip()))
    if not names:
        raise SystemExit(f"No tissue names in '{spec}'")
    unknown = [n for n in names if n not in available]
    if unknown:
        raise SystemExit(f"No eQTL data for tissue(s): {', '.join(unknown)}\n"
                         f"Available: {', '.join(available)}\n"
                         f"To add one, put its .allpairs.txt.gz in GTEx_v8 and run build_gtex_parquet.py")
    return names


def check_tissue(tissue):
    if tissue not in available_tissues():
        resolve_tissues(tissue)  # raises with the list of what is available
    return tissue


def sample_size(tissue):
    with open(PARQUET_DIR / "tissues.csv", newline="") as fh:
        for row in csv.DictReader(fh):
            if row["tissue"] == tissue:
                return int(row["n_samples"])
    raise SystemExit(f"No sample size for '{tissue}' in {PARQUET_DIR / 'tissues.csv'}")


def eqtl_path(tissue, chrom):
    return PARQUET_DIR / "eqtl" / f"tissue={tissue}" / f"chrom={chrom}" / "part.parquet"


def sig_path(tissue):
    """Rows with pval_nominal < 1e-5 only, with a chrom column."""
    return PARQUET_DIR / "sig" / f"tissue={tissue}" / "part.parquet"


def eqtl_source(tissue, chrom):
    """SQL subquery for one tissue and chromosome, usable after FROM. Filter on gene_id and pos."""
    path = eqtl_path(tissue, chrom)
    if str(chrom) not in AUTOSOMES or not path.is_file():
        raise SystemExit(f"No usable eQTL data for {tissue} chromosome {chrom} ({path})")
    return (f"(SELECT gene_id, rsid, pos, ref, alt, slope::DOUBLE AS slope, slope_se::DOUBLE AS slope_se, "
            f"pval_nominal, maf::DOUBLE AS maf, ma_samples, ma_count, tss_distance "
            f"FROM read_parquet('{path}', hive_partitioning=false))")


@lru_cache(maxsize=None)
def tissue_genes(tissue):
    """One row per gene tested in the tissue: gene_id, hgnc_symbol, chrom, tss, min_pval."""
    import duckdb

    path = PARQUET_DIR / "tissue_genes" / f"tissue={tissue}" / "part.parquet"
    autosomes = ", ".join(f"'{c}'" for c in AUTOSOMES)
    con = duckdb.connect()
    try:
        return con.sql(f"""
            SELECT t.gene_id, g.gene_name AS hgnc_symbol, t.chrom, t.tss, t.min_pval
            FROM read_parquet('{path}', hive_partitioning=false) t
            JOIN read_parquet('{PARQUET_DIR / "genes.parquet"}') g USING (gene_id)
            WHERE t.chrom IN ({autosomes})
            ORDER BY t.gene_id
        """).df()
    finally:
        con.close()


def gene_id_for_symbol(tissue, symbol, chrom):
    """The gene_id for a symbol on this chromosome in this tissue, or None if it wasn't tested.
    If a symbol has several ids, take the one with the strongest eQTL."""
    genes = tissue_genes(tissue)
    hit = genes[(genes["hgnc_symbol"] == symbol) & (genes["chrom"] == str(chrom))]
    if hit.empty:
        return None
    return hit.sort_values(["min_pval", "gene_id"])["gene_id"].iloc[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--list", action="store_true", help="print available tissues and sample sizes")
    group.add_argument("--resolve", metavar="SPEC", help="print the comma-separated tissue names for SPEC")
    args = ap.parse_args()
    if args.list:
        for t in available_tissues():
            print(f"{t}\tN={sample_size(t)}")
    else:
        print(",".join(resolve_tissues(args.resolve)))


if __name__ == "__main__":
    main()
