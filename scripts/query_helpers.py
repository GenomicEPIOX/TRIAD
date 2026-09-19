#!/usr/bin/env python3
"""
Thin query layer over the UKB-PPP catalog, meant to be wrapped as tool calls
for a local LLM (e.g. one Python function per public function here).

Connects read-only to the local views-only catalog (/Users/josh/.ukbppp/catalog.duckdb),
which itself points at Parquet data on the external drive:
    protein      - one row per protein: gene symbol, UniProt, gene coords, panel
    variant_map  - variant_id -> rsid, hg19 pos, hg38 pos (genome-wide)
    assoc        - protein-variant associations: beta, se, af, info, n, log10p, ...
"""
import math
from pathlib import Path

import duckdb
import pandas as pd

CATALOG_PATH = "/Users/josh/.ukbppp/catalog.duckdb"
GENOME_WIDE_SIG_LOG10P = -math.log10(5e-8)  # ~7.30, standard GWAS significance threshold


def _connect() -> duckdb.DuckDBPyConnection:
    return duckdb.connect(CATALOG_PATH, read_only=True)


def run_sql(sql: str) -> pd.DataFrame:
    """Run arbitrary read-only SQL against the catalog and return a DataFrame."""
    with _connect() as con:
        return con.sql(sql).df()


def find_protein(query: str) -> pd.DataFrame:
    """Look up protein_id(s) by gene symbol, UniProt ID, or OlinkID substring."""
    sql = f"""
        SELECT protein_id, full_name, hgnc_symbol, uniprot, olink_id, panel,
               gene_chr, gene_start, gene_end
        FROM protein
        WHERE hgnc_symbol ILIKE '%{query}%'
           OR uniprot ILIKE '%{query}%'
           OR olink_id ILIKE '%{query}%'
           OR protein_id ILIKE '%{query}%'
    """
    return run_sql(sql)


def get_cis_window(protein: str, window_bp: int = 1_000_000) -> pd.DataFrame:
    """All variants within +/- window_bp of a protein's gene body (cis pQTL window).

    `protein` accepts a gene symbol (e.g. "ABL1"), UniProt ID, or exact protein_id.
    """
    protein_id = resolve_protein_id(protein)
    with _connect() as con:
        gene = con.sql(f"""
            SELECT gene_chr, gene_start, gene_end
            FROM protein WHERE protein_id = '{protein_id}'
        """).fetchone()
        chrom, start, end = gene
        return con.sql(f"""
            SELECT protein_id, variant_id, rsid, pos19, pos38, ref, alt,
                   af_alt, info, n, beta, se, chisq, log10p
            FROM assoc
            WHERE chrom = '{chrom}' AND protein_id = '{protein_id}'
              AND pos38 BETWEEN {start - window_bp} AND {end + window_bp}
            ORDER BY pos38
        """).df()


def resolve_protein_id(identifier: str) -> str:
    """Resolve a gene symbol, UniProt ID, or exact protein_id to one protein_id.

    Tries an exact (case-insensitive) match on protein_id/hgnc_symbol/uniprot
    first; if nothing matches exactly, falls back to a substring match on
    hgnc_symbol and requires it to be unique.
    """
    with _connect() as con:
        exact = con.sql(f"""
            SELECT protein_id FROM protein
            WHERE lower(protein_id) = lower('{identifier}')
               OR lower(hgnc_symbol) = lower('{identifier}')
               OR lower(uniprot) = lower('{identifier}')
        """).df()
        if len(exact) == 1:
            return exact["protein_id"].iloc[0]
        if len(exact) > 1:
            raise ValueError(f"'{identifier}' matches multiple proteins: {exact['protein_id'].tolist()}")

        fuzzy = con.sql(f"""
            SELECT protein_id FROM protein WHERE hgnc_symbol ILIKE '%{identifier}%'
        """).df()
        if len(fuzzy) == 1:
            return fuzzy["protein_id"].iloc[0]
        if len(fuzzy) > 1:
            raise ValueError(f"'{identifier}' matches multiple proteins: {fuzzy['protein_id'].tolist()}")
        raise ValueError(f"No protein found matching '{identifier}'")


def get_region(chrom: str, start: int, end: int, protein: str | None = None) -> pd.DataFrame:
    """All variant-protein associations in a hg38 chr:start-end window.

    `protein` accepts a gene symbol (e.g. "ABL1"), UniProt ID, or exact
    protein_id - resolved via resolve_protein_id(). Omit it to scan across
    every protein currently loaded in the database (trans-pQTL /
    colocalization screen at a locus).
    """
    where = f"chrom = '{chrom}' AND pos38 BETWEEN {start} AND {end}"
    if protein:
        protein_id = resolve_protein_id(protein)
        where += f" AND protein_id = '{protein_id}'"
    return run_sql(f"""
        SELECT protein_id, variant_id, rsid, pos19, pos38, ref, alt,
               af_alt, info, n, beta, se, chisq, log10p
        FROM assoc
        WHERE {where}
        ORDER BY protein_id, pos38
    """)


def get_protein_hits(protein: str, log10p_threshold: float = GENOME_WIDE_SIG_LOG10P,
                      cis_window_bp: int = 1_000_000) -> pd.DataFrame:
    """Genome-wide significant variants for one protein, labeled cis vs trans.

    Scans every chromosome for this protein (not a single window) and keeps
    only variants at or above log10p_threshold. Reads from the small
    precomputed sig_hits index (floor: log10p >= 5.0), not the full assoc
    table, so this stays fast no matter how large the database gets -
    log10p_threshold can only be raised above that floor, not lowered below it.
    cis = same chromosome as the protein's own gene and within cis_window_bp
    of the gene body; everything else is trans.

    `protein` accepts a gene symbol (e.g. "ABL1"), UniProt ID, or exact protein_id.
    """
    protein_id = resolve_protein_id(protein)
    with _connect() as con:
        gene = con.sql(f"""
            SELECT gene_chr, gene_start, gene_end
            FROM protein WHERE protein_id = '{protein_id}'
        """).fetchone()
        gene_chrom, gene_start, gene_end = gene
        df = con.sql(f"""
            SELECT protein_id, chrom, variant_id, rsid, pos19, pos38, ref, alt,
                   af_alt, info, n, beta, se, chisq, log10p
            FROM sig_hits
            WHERE protein_id = '{protein_id}' AND log10p >= {log10p_threshold}
            ORDER BY chrom, pos38
        """).df()
    is_cis = (df["chrom"] == gene_chrom) & df["pos38"].between(
        gene_start - cis_window_bp, gene_end + cis_window_bp
    )
    df["locus_type"] = is_cis.map({True: "cis", False: "trans"})
    return df


def get_trans_hits(protein: str, log10p_threshold: float = GENOME_WIDE_SIG_LOG10P,
                    cis_window_bp: int = 1_000_000) -> pd.DataFrame:
    """Genome-wide significant TRANS variants for one protein (cis window excluded)."""
    df = get_protein_hits(protein, log10p_threshold, cis_window_bp)
    return df[df["locus_type"] == "trans"].reset_index(drop=True)


def collapse_to_lead_loci(df: pd.DataFrame, locus_window_bp: int = 1_000_000) -> pd.DataFrame:
    """Greedily reduce a hits table to one lead (max log10p) variant per locus.

    This is simple genomic-distance clumping, not LD-aware: two truly
    independent signals closer than locus_window_bp on the same chromosome
    get merged into one row (the more significant of the two). Good enough
    to turn a flat significance-threshold scan into a candidate locus list
    before handing regions off to a proper coloc tool.
    """
    leads = []
    for chrom, sub in df.groupby("chrom"):
        remaining = sub.sort_values("log10p", ascending=False).copy()
        while len(remaining):
            lead = remaining.iloc[0]
            leads.append(lead)
            remaining = remaining[
                (remaining["pos38"] < lead["pos38"] - locus_window_bp)
                | (remaining["pos38"] > lead["pos38"] + locus_window_bp)
            ]
    return pd.DataFrame(leads).sort_values(["chrom", "pos38"]).reset_index(drop=True)


def loaded_proteins() -> pd.DataFrame:
    """Which proteins currently have data in the assoc table (prototype subset so far)."""
    return run_sql("""
        SELECT p.protein_id, p.hgnc_symbol, p.panel, count(a.protein_id) AS n_variants
        FROM protein p
        JOIN assoc a USING (protein_id)
        GROUP BY p.protein_id, p.hgnc_symbol, p.panel
        ORDER BY p.hgnc_symbol
    """)


if __name__ == "__main__":
    print(find_protein("ABL1"))
    print(get_cis_window("ABL1:P00519:OID21280:v1", window_bp=500_000).head())
