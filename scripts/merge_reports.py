#!/usr/bin/env python3
"""
Concatenate this pipeline's separate report PDFs into one combined file, with
a title/section-divider page inserted before each part - the "single PDF
with everything" a user gets after running run_full_pipeline.sh (with
--eqtl-disease enabled).

Usage:
    python3 scripts/merge_reports.py --out db/results/my_trait_combined_report.pdf \\
      --section "pQTL vs Disease" db/results/my_trait/report.pdf \\
      --section "Protein pQTL x eQTL x Disease (by tissue)" db/results/my_trait_bytissue/multitissue_report.pdf \\
      --section "Standalone eQTL vs Disease (genome-wide)" db/results/my_trait_Prostate_eqtl/eqtl_disease_report.pdf
"""
import argparse
from datetime import datetime
from pathlib import Path

import fitz  # PyMuPDF


def divider_page(doc: "fitz.Document", title: str, subtitle: str, page_count: int):
    page = doc.new_page(width=612, height=792)  # US letter, points
    page.insert_text((72, 300), title, fontsize=24, fontname="helv")
    page.insert_text((72, 340), subtitle, fontsize=12, fontname="helv", color=(0.35, 0.35, 0.35))
    page.insert_text((72, 370), f"{page_count} pages follow", fontsize=10, fontname="helv", color=(0.5, 0.5, 0.5))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--title", default="Combined Report")
    ap.add_argument("--section", nargs=2, action="append", metavar=("TITLE", "PDF_PATH"), required=True,
                     help="repeatable: a section title and its source PDF path, in the order they should appear")
    args = ap.parse_args()

    combined = fitz.open()
    cover = combined.new_page(width=612, height=792)
    cover.insert_text((72, 300), args.title, fontsize=28, fontname="helv")
    cover.insert_text((72, 340), f"Generated {datetime.now().strftime('%Y-%m-%d %H:%M')}", fontsize=11,
                       fontname="helv", color=(0.4, 0.4, 0.4))
    toc_y = 400
    cover.insert_text((72, toc_y - 20), "Contents:", fontsize=13, fontname="helv")
    missing = []
    for i, (title, path) in enumerate(args.section):
        p = Path(path)
        if not p.exists():
            missing.append((title, path))
            cover.insert_text((90, toc_y + i * 22), f"{i+1}. {title} - MISSING ({path})", fontsize=10,
                               fontname="helv", color=(0.7, 0.1, 0.1))
        else:
            n = fitz.open(str(p)).page_count
            cover.insert_text((90, toc_y + i * 22), f"{i+1}. {title} ({n} pages)", fontsize=10, fontname="helv")

    for title, path in args.section:
        p = Path(path)
        if not p.exists():
            print(f"SKIPPING missing section '{title}': {path}")
            continue
        src = fitz.open(str(p))
        n_pages = src.page_count
        divider_page(combined, title, f"({path})", n_pages)
        combined.insert_pdf(src)
        src.close()
        print(f"Added section '{title}': {n_pages} pages from {path}")

    combined.save(args.out)
    print(f"\nCombined report -> {args.out} ({combined.page_count} total pages)")
    if missing:
        print(f"WARNING: {len(missing)} section(s) were missing and skipped: {[m[0] for m in missing]}")


if __name__ == "__main__":
    main()
