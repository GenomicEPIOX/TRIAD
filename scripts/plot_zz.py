#!/usr/bin/env python3
"""
Z x Z plot for one protein vs one outcome GWAS: for every harmonized SNP in the
cis window, z = beta * sqrt(2*af*(1-af)) (beta scaled to per-genotype-SD units,
computed separately per trait from its own allele frequency), plotted exposure
vs outcome. SNPs sharing a causal signal should fall along a line through the
origin; the slope approximates the (simple, unclumped) MR effect.
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

GWS_LOG10P = -np.log10(5e-8)


def geno_sd(af):
    return np.sqrt(2 * af * (1 - af))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input_csv")
    ap.add_argument("--protein-label", default=None)
    ap.add_argument("--outcome-label", default="DrinksPerWeek")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    d = pd.read_csv(args.input_csv)
    label = args.protein_label or d["hgnc_symbol"].iloc[0]

    d["z_exposure"] = d["beta_exposure"] * geno_sd(d["eaf_exposure"])
    d["z_outcome"] = d["beta_outcome"] * geno_sd(d["eaf_outcome"])

    both_sig = (d["log10p_exposure"] >= GWS_LOG10P) & (d["log10p_outcome"] >= GWS_LOG10P)
    exp_only = (d["log10p_exposure"] >= GWS_LOG10P) & ~both_sig
    out_only = (d["log10p_outcome"] >= GWS_LOG10P) & ~both_sig
    neither = ~(both_sig | exp_only | out_only)

    fig, ax = plt.subplots(figsize=(6.5, 6))
    ax.scatter(d.loc[neither, "z_exposure"], d.loc[neither, "z_outcome"],
               s=10, alpha=0.35, color="#999999", label="neither GW-sig")
    ax.scatter(d.loc[exp_only, "z_exposure"], d.loc[exp_only, "z_outcome"],
               s=14, alpha=0.6, color="#4C72B0", label=f"{label}-sig only")
    ax.scatter(d.loc[out_only, "z_exposure"], d.loc[out_only, "z_outcome"],
               s=14, alpha=0.6, color="#DD8452", label=f"{args.outcome_label}-sig only")
    ax.scatter(d.loc[both_sig, "z_exposure"], d.loc[both_sig, "z_outcome"],
               s=22, alpha=0.9, color="#C44E52", label="both GW-sig")

    if both_sig.sum() >= 2:
        slope, intercept = np.polyfit(d.loc[both_sig, "z_exposure"], d.loc[both_sig, "z_outcome"], 1)
        xs = np.linspace(d["z_exposure"].min(), d["z_exposure"].max(), 50)
        ax.plot(xs, slope * xs + intercept, "--", color="#C44E52", linewidth=1,
                label=f"fit (both-sig), slope={slope:.3f}")

    ax.axhline(0, color="black", linewidth=0.5)
    ax.axvline(0, color="black", linewidth=0.5)
    ax.set_xlabel(f"z = beta × genotype SD  ({label} pQTL)")
    ax.set_ylabel(f"z = beta × genotype SD  ({args.outcome_label})")
    ax.set_title(f"{label} vs {args.outcome_label}: per-SNP standardized effect")
    ax.legend(fontsize=8, loc="best")
    fig.tight_layout()
    fig.savefig(args.out, dpi=300)
    print(f"{len(d)} SNPs plotted -> {args.out}")
    print(f"both genome-wide-significant: {both_sig.sum()}")


if __name__ == "__main__":
    main()
