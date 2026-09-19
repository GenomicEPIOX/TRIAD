#!/usr/bin/env python3
"""
Merge N shards of a sharded run_coloc_mr.R run (--shard-index/--shard-count)
into one combined results directory - concatenate each shard's CSVs
(they're already computed against the correct GLOBAL Bonferroni threshold,
since run_coloc_mr.R takes N_TOTAL_PROTEINS from the un-sharded manifest
count, not the shard's own row count - see the --shard-count fix in
run_coloc_mr.R) and consolidate every shard's plots/ directory into one
(safe - filenames are per-protein, so shards can't collide).

Usage:
    python3 scripts/merge_coloc_shards.py \\
      --shard-glob "db/results/my_trait/shard_*" \\
      --out-dir db/results/my_trait
"""
import argparse
import shutil
from glob import glob
from pathlib import Path

import pandas as pd

DEFAULT_CSV_NAMES = ["coloc_results.csv", "mr_results.csv", "heidi_results.csv",
                      "summary_table.csv", "coloc_and_mr_hits.csv",
                      "window_sensitivity.csv", "featured_windows.csv"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--shard-glob", required=True, help="glob matching every shard's results-dir, e.g. 'db/results/my_trait/shard_*'")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--csv-names", default=None,
                     help="comma-separated CSV filenames to merge (default: the run_coloc_mr.R set; "
                          "pass e.g. 'coloc_results.csv,heidi_results.csv,mr_results.csv,summary_table.csv,eqtl_disease_hits.csv' "
                          "for run_eqtl_disease_coloc.R's output set)")
    args = ap.parse_args()
    CSV_NAMES = args.csv_names.split(",") if args.csv_names else DEFAULT_CSV_NAMES

    shard_dirs = sorted(Path(p) for p in glob(args.shard_glob))
    if not shard_dirs:
        raise SystemExit(f"No shard directories matched {args.shard_glob!r}")
    print(f"Merging {len(shard_dirs)} shards -> {args.out_dir}")

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_plots = out_dir / "plots"
    out_plots.mkdir(exist_ok=True)

    for csv_name in CSV_NAMES:
        frames = []
        n_empty = 0
        for sd in shard_dirs:
            p = sd / csv_name
            if not p.exists():
                continue
            try:
                frames.append(pd.read_csv(p))
            except pd.errors.EmptyDataError:
                # legitimate: a shard whose protein subset had zero rows to
                # report for this file (e.g. no "of interest" protein at all,
                # or coloc_and_mr_hits.csv with zero strict hits) writes a
                # genuinely columnless file via R's fwrite() on a 0x0
                # data.table - not an error, just nothing to contribute
                n_empty += 1
        if not frames:
            if n_empty:
                print(f"  {csv_name}: skipped (all {n_empty} shard(s) with this file were empty)")
            continue
        merged = pd.concat(frames, ignore_index=True)
        merged.to_csv(out_dir / csv_name, index=False)
        if n_empty:
            print(f"  ({n_empty} shard(s) had an empty {csv_name}, contributing 0 rows)")
        print(f"  {csv_name}: {len(merged)} rows from {len(frames)} shards")

    n_plots = 0
    for sd in shard_dirs:
        shard_plots = sd / "plots"
        if not shard_plots.exists():
            continue
        for f in shard_plots.iterdir():
            shutil.copy2(f, out_plots / f.name)
            n_plots += 1
    print(f"  plots/: {n_plots} files copied")

    # clean up shard directories now that everything is merged
    for sd in shard_dirs:
        shutil.rmtree(sd)
    print(f"Removed {len(shard_dirs)} shard directories after merge")


if __name__ == "__main__":
    main()
