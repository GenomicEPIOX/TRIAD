#!/usr/bin/env python3
"""
Convert GTEx v8 *.allpairs.txt.gz files into a Parquet layout built for the
lookups this pipeline makes (one gene in one chromosome, in one or all tissues).

Layout under --out:
    genes.parquet                      gene_id, gene_name, biotype, description
    variants/chrom=N/part.parquet      variant_id, pos, ref, alt, rsid
    eqtl/tissue=T/chrom=N/part.parquet every tested gene-variant pair, sorted by gene_id, pos
    sig/tissue=T/part.parquet          pairs with pval_nominal < 1e-5
    tissue_genes/tissue=T/part.parquet one row per gene: chrom, tss, n_variants, min_pval, ...
    tissues.csv                        one row per converted tissue (incl. sample size)

Only files named part.parquet are data - always glob for that exact name, because
the network share can add AppleDouble "._*" files next to them.

Usage:
    python3 scripts/build_gtex_parquet.py                      # every raw file not yet converted
    python3 scripts/build_gtex_parquet.py --tissues Liver,Lung
    python3 scripts/build_gtex_parquet.py --tissues @my_tissues.txt   # one name per line
    python3 scripts/build_gtex_parquet.py --tissues Liver --overwrite

To add tissues later: drop <Tissue>.allpairs.txt.gz into --raw-dir and rerun.
"""
import argparse
import csv
import datetime as dt
import os
import shutil
import sys
import time
from pathlib import Path

import duckdb

RAW_DIR = Path("/Volumes/Elements/GTEX_duckdb/GTEx_v8")
OUT_DIR = Path("/Volumes/Elements/GTEX_duckdb/GTEx_v8_parquet")
GENES_FROM = Path("/Volumes/Elements/GTEX_duckdb")   # any existing *.duckdb has the `genes` table
STAGING = Path(os.environ.get("GTEX_STAGING_DIR", str(Path.home() / ".ukbppp/staging/gtex_parquet")))  # fast local disk, not the share
SIG_FLOOR = 1e-5
MIN_FREE_GB = 30
PARQUET_OPTS = "(FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 100000)"
CHROMS = [str(i) for i in range(1, 23)] + ["X"]


def log(msg):
    print(f"[{dt.datetime.now():%H:%M:%S}] {msg}", flush=True)


def connect(db_path, memory_gb, threads):
    con = duckdb.connect(str(db_path))
    con.execute(f"SET memory_limit='{memory_gb}GB'")
    con.execute(f"SET threads={threads}")
    con.execute(f"SET temp_directory='{STAGING / 'duck_tmp'}'")
    return con


def publish(local_dir: Path, final_dir: Path):
    """Copy a finished local folder to the share, then rename it into place."""
    tmp = final_dir.with_name(final_dir.name + ".tmp")
    if tmp.exists():
        shutil.rmtree(tmp)
    for f in sorted(local_dir.rglob("part.parquet")):
        dest = tmp / f.relative_to(local_dir)
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(f, dest)
        if dest.stat().st_size != f.stat().st_size:
            raise IOError(f"size mismatch after copying {f} -> {dest}")
    if final_dir.exists():
        shutil.rmtree(final_dir)
    tmp.rename(final_dir)


def build_genes(out: Path):
    target = out / "genes.parquet"
    if target.exists():
        return
    sources = sorted(p for p in GENES_FROM.glob("*.duckdb") if not p.name.startswith("._"))
    if not sources:
        raise SystemExit(f"No *.duckdb under {GENES_FROM} to take gene names from")
    local = STAGING / "genes.parquet"
    con = duckdb.connect()
    con.execute(f"ATTACH '{sources[0]}' AS g (READ_ONLY)")
    con.execute(f"COPY (SELECT * FROM g.genes ORDER BY gene_id) TO '{local}' (FORMAT parquet, COMPRESSION zstd)")
    con.close()
    shutil.copyfile(local, target)
    local.unlink()
    log(f"genes.parquet written (from {sources[0].name})")


def build_variants(raw_dir: Path, out: Path, memory_gb, threads):
    """ref_GTEX_hg38_chrN.txt -> variants/chrom=N/part.parquet (rsid '.' becomes NULL)."""
    for chrom in CHROMS:
        src = raw_dir / "gtex_ref" / f"ref_GTEX_hg38_chr{chrom}.txt"
        final = out / "variants" / f"chrom={chrom}" / "part.parquet"
        if final.exists() or not src.exists():
            continue
        local = STAGING / f"variants_chr{chrom}.parquet"
        con = connect(":memory:", memory_gb, threads)
        con.execute(f"""
            CREATE TABLE v AS SELECT variant_id, variant_pos::INTEGER AS pos, ref, alt,
                   nullif("rs_id_dbSNP151_GRCh38p7", '.') AS rsid
            FROM read_csv('{src}', delim='\t', header=true, all_varchar=true)
        """)
        n, n_ids = con.execute("SELECT count(*), count(DISTINCT variant_id) FROM v").fetchone()
        if n != n_ids:
            raise SystemExit(f"{src.name}: variant_id is not unique ({n} rows, {n_ids} ids)")
        con.execute(f"COPY (SELECT * FROM v ORDER BY pos, ref, alt) TO '{local}' {PARQUET_OPTS}")
        con.close()
        final.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(local, final)
        local.unlink()
        log(f"variants chr{chrom}: {n:,} rows")


def convert_tissue(tissue, raw_dir: Path, out: Path, memory_gb, threads):
    started = time.time()
    src = raw_dir / f"{tissue}.allpairs.txt.gz"
    work = STAGING / tissue
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    con = connect(work / "stage.duckdb", memory_gb, threads)

    log(f"{tissue}: reading {src.stat().st_size / 1e9:.1f} GB raw file")
    con.execute(f"""
        CREATE TABLE raw AS
        SELECT split_part(gene_id, '.', 1)                    AS gene_id,
               variant_id,
               replace(split_part(variant_id, '_', 1), 'chr', '') AS chrom,
               split_part(variant_id, '_', 2)::INTEGER        AS pos,
               split_part(variant_id, '_', 3)                 AS ref,
               split_part(variant_id, '_', 4)                 AS alt,
               tss_distance, ma_samples, ma_count, maf, pval_nominal, slope, slope_se
        FROM read_csv('{src}', delim='\t', header=true, auto_detect=false, compression='gzip',
             columns={{'gene_id':'VARCHAR','variant_id':'VARCHAR','tss_distance':'INTEGER',
                       'ma_samples':'INTEGER','ma_count':'INTEGER','maf':'FLOAT',
                       'pval_nominal':'DOUBLE','slope':'FLOAT','slope_se':'FLOAT'}})
    """)
    per_chrom = dict(con.execute("SELECT chrom, count(*) FROM raw GROUP BY chrom").fetchall())
    n_rows = sum(per_chrom.values())
    log(f"{tissue}: {n_rows:,} rows on {len(per_chrom)} chromosomes")

    # sample size: ma_count is the number of minor alleles, so N = ma_count / (2 * maf)
    n_samples = int(round(con.execute(
        "SELECT median(ma_count / (2 * maf)) FROM (SELECT * FROM raw WHERE maf > 0.05 LIMIT 200000)"
    ).fetchone()[0]))

    con.execute("CREATE TABLE sig (chrom VARCHAR, gene_id VARCHAR, rsid VARCHAR, pos INTEGER, ref VARCHAR, "
                "alt VARCHAR, slope FLOAT, slope_se FLOAT, pval_nominal DOUBLE, maf FLOAT, "
                "ma_samples INTEGER, ma_count INTEGER, tss_distance INTEGER)")
    n_written, n_no_rsid = 0, 0
    order = [c for c in CHROMS if c in per_chrom] + sorted(set(per_chrom) - set(CHROMS))
    for chrom in order:
        vfile = out / "variants" / f"chrom={chrom}" / "part.parquet"
        join = (f"LEFT JOIN read_parquet('{vfile}', hive_partitioning=false) v USING (variant_id)"
                if vfile.exists() else "")
        rsid = "v.rsid" if vfile.exists() else "NULL::VARCHAR"
        con.execute(f"""
            CREATE OR REPLACE TABLE one AS
            SELECT r.gene_id, {rsid} AS rsid, r.pos, r.ref, r.alt, r.slope, r.slope_se,
                   r.pval_nominal, r.maf, r.ma_samples, r.ma_count, r.tss_distance
            FROM (SELECT * FROM raw WHERE chrom = '{chrom}') r {join}
        """)
        n, missing = con.execute("SELECT count(*), count(*) - count(rsid) FROM one").fetchone()
        if n != per_chrom[chrom]:
            raise SystemExit(f"{tissue} chr{chrom}: rsID join changed row count {per_chrom[chrom]} -> {n}")
        dest = work / "eqtl" / f"chrom={chrom}"
        dest.mkdir(parents=True)
        con.execute(f"COPY (SELECT * FROM one ORDER BY gene_id, pos, ref, alt) TO '{dest / 'part.parquet'}' {PARQUET_OPTS}")
        con.execute(f"INSERT INTO sig SELECT '{chrom}', * FROM one WHERE pval_nominal < {SIG_FLOOR}")
        n_written += n
        n_no_rsid += missing
    con.execute("DROP TABLE one")
    if n_written != n_rows:
        raise SystemExit(f"{tissue}: wrote {n_written} of {n_rows} rows")

    (work / "sig").mkdir()
    con.execute(f"COPY (SELECT * FROM sig ORDER BY chrom, gene_id, pos) TO '{work / 'sig' / 'part.parquet'}' {PARQUET_OPTS}")
    n_sig = con.execute("SELECT count(*) FROM sig").fetchone()[0]

    (work / "tissue_genes").mkdir()
    con.execute("""
        CREATE TABLE tg AS
        SELECT gene_id, any_value(chrom) AS chrom, any_value(pos - tss_distance) AS tss,
               count(DISTINCT chrom) AS n_chrom, count(DISTINCT pos - tss_distance) AS n_tss,
               count(*) AS n_variants, min(pval_nominal) AS min_pval,
               count(*) FILTER (WHERE pval_nominal < 5e-8) AS n_gws
        FROM raw GROUP BY gene_id
    """)
    bad = con.execute("SELECT count(*) FROM tg WHERE n_chrom > 1 OR n_tss > 1").fetchone()[0]
    if bad:
        raise SystemExit(f"{tissue}: {bad} genes map to more than one chromosome or TSS")
    n_genes = con.execute("SELECT count(*) FROM tg").fetchone()[0]
    con.execute(f"COPY (SELECT * EXCLUDE (n_chrom, n_tss) FROM tg ORDER BY chrom, tss) TO "
                f"'{work / 'tissue_genes' / 'part.parquet'}' (FORMAT parquet, COMPRESSION zstd)")
    con.close()

    size_gb = sum(f.stat().st_size for f in (work / "eqtl").rglob("part.parquet")) / 1e9
    log(f"{tissue}: copying {size_gb:.1f} GB to the share")
    for kind in ("sig", "tissue_genes", "eqtl"):   # eqtl last: its folder marks the tissue as done
        (out / kind).mkdir(parents=True, exist_ok=True)
        publish(work / kind, out / kind / f"tissue={tissue}")
    shutil.rmtree(work)

    record = dict(tissue=tissue, n_samples=n_samples, n_rows=n_rows, n_genes=n_genes, n_sig_1e5=n_sig,
                  n_rows_without_rsid=n_no_rsid, parquet_gb=round(size_gb, 2), source=src.name,
                  source_bytes=src.stat().st_size, converted=f"{dt.datetime.now():%Y-%m-%d %H:%M}",
                  minutes=round((time.time() - started) / 60, 1))
    update_manifest(out / "tissues.csv", record)
    log(f"{tissue}: done in {record['minutes']} min (N={n_samples}, {n_genes:,} genes, {n_sig:,} rows p<1e-5)")


def update_manifest(path: Path, record: dict):
    rows = []
    if path.exists():
        with open(path, newline="") as fh:
            rows = [r for r in csv.DictReader(fh) if r["tissue"] != record["tissue"]]
    rows.append(record)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(record))
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: r["tissue"]))


def parse_tissues(arg, raw_dir: Path):
    available = sorted(p.name[: -len(".allpairs.txt.gz")] for p in raw_dir.glob("*.allpairs.txt.gz")
                       if not p.name.startswith("._"))
    if not arg or arg == "all":
        return available
    names = (Path(arg[1:]).read_text().split() if arg.startswith("@")
             else [t.strip() for t in arg.split(",") if t.strip()])
    unknown = [t for t in names if t not in available]
    if unknown:
        raise SystemExit(f"No raw file for: {unknown}\nAvailable: {available}")
    return names


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw-dir", default=str(RAW_DIR))
    ap.add_argument("--out", default=str(OUT_DIR))
    ap.add_argument("--tissues", default="all", help="'all' (default), 'A,B', or @file with one per line")
    ap.add_argument("--overwrite", action="store_true", help="reconvert tissues that are already done")
    ap.add_argument("--memory-gb", type=int, default=24)
    ap.add_argument("--threads", type=int, default=12)
    args = ap.parse_args()

    raw_dir, out = Path(args.raw_dir), Path(args.out)
    tissues = parse_tissues(args.tissues, raw_dir)
    out.mkdir(parents=True, exist_ok=True)
    STAGING.mkdir(parents=True, exist_ok=True)

    build_genes(out)
    build_variants(raw_dir, out, args.memory_gb, args.threads)

    failed = []
    for i, tissue in enumerate(tissues, 1):
        if (out / "eqtl" / f"tissue={tissue}").exists() and not args.overwrite:
            log(f"[{i}/{len(tissues)}] {tissue}: already converted, skipping")
            continue
        free_gb = shutil.disk_usage(STAGING).free / 1e9
        if free_gb < MIN_FREE_GB:
            raise SystemExit(f"Only {free_gb:.0f} GB free on the internal disk (need {MIN_FREE_GB}) - stopping")
        log(f"[{i}/{len(tissues)}] {tissue} (internal disk free: {free_gb:.0f} GB)")
        try:
            convert_tissue(tissue, raw_dir, out, args.memory_gb, args.threads)
        except (Exception, SystemExit) as e:
            log(f"{tissue}: FAILED - {e}")
            failed.append(tissue)
    log(f"finished; failed: {failed if failed else 'none'}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
