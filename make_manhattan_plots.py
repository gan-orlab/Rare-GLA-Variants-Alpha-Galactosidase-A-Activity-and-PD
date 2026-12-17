#!/usr/bin/env python3
"""
Manhattan plots for XWAS and GWAS of alpha-Galactosidase A activity
Generates Supplementary Figures 1-4:
  Fig 1: Combined XWAS
  Fig 2: Males XWAS
  Fig 3: Females XWAS
  Fig 4: GWAS (autosomal)

Usage:
  python make_manhattan_plots.py

Input files (set paths below):
  combined XWAS: .assoc.linear output from PLINK
  males XWAS:    .assoc.linear output from PLINK
  females XWAS:  .assoc.linear output from PLINK
  GWAS:          .assoc.linear output from PLINK
"""

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

# ---- File paths (edit these) ----
COMBINED_FILE = "path/to/combined_sexfixed.assoc.linear"
MALES_FILE    = "path/to/males_sexfixed.assoc.linear"
FEMALES_FILE  = "path/to/females_sexfixed.assoc.linear"
GWAS_FILE     = "path/to/gwas_activity.assoc.linear"
OUTDIR        = "."

# ---- Thresholds ----
GWAS_SIG   = 5e-8   # genome-wide significance
NOMINAL    = 1e-5   # nominal threshold (P < 1e-5)

# ---- Top loci to annotate (SNP: gene label) ----
ANNOT_COMBINED = {"rs16997471": "PTCHD1"}
ANNOT_MALES    = {
    "rs6418634":    "MOSPD2",
    "rs142894551":  "EFHC2",
    "rs150241951":  "SPIN3",
    "rs2071225":    "GLA",
    "chrX:151470588": "VMA21"
}
ANNOT_FEMALES = {"rs112642073": "PDK3"}
ANNOT_GWAS    = {
    "rs73209081":  "ATP13A3",
    "rs1051374":   "DDX47",
    "rs2936542":   "CTBP2",
    "rs8072896":   "SCPEP1",
    "rs117058225": "UBL3"
}


def load_assoc(filepath, is_xwas=True):
    """Load PLINK assoc.linear file, filter to X chrom if XWAS."""
    df = pd.read_csv(filepath, sep=r'\s+', usecols=["CHR", "SNP", "BP", "P"])
    df = df.dropna(subset=["P"])
    df = df[df["P"] > 0]
    if is_xwas:
        df = df[df["CHR"].isin([23, "X", "23"])]
        df["CHR"] = 23
    df["CHR"] = df["CHR"].astype(int)
    df["-log10P"] = -np.log10(df["P"].astype(float))
    return df


def manhattan(df, ax, color, nominal=NOMINAL, gwas_sig=GWAS_SIG,
              annot_dict=None, label=None, ylim=None):
    """Draw Manhattan plot on ax."""
    # Sort and assign x positions
    df = df.sort_values(["CHR", "BP"]).reset_index(drop=True)
    df["x"] = df.index

    ax.scatter(df["x"], df["-log10P"], c=color, s=4, linewidths=0, rasterized=True)

    # Significance lines
    ax.axhline(-np.log10(gwas_sig), color="red",   lw=0.8, ls="--", label=f"P < {gwas_sig:.0e}")
    ax.axhline(-np.log10(nominal),  color="gray",  lw=0.8, ls="--", label=f"P < {nominal:.0e}")

    # Annotate top hits
    if annot_dict:
        hits = df[df["SNP"].isin(annot_dict.keys())]
        for _, row in hits.iterrows():
            gene = annot_dict[row["SNP"]]
            ax.annotate(gene, xy=(row["x"], row["-log10P"]),
                        xytext=(0, 6), textcoords="offset points",
                        ha="center", fontsize=6, fontstyle="italic")
            ax.plot([row["x"], row["x"]], [row["-log10P"] - 0.3, row["-log10P"] + 0.1],
                    color="black", lw=0.6)

    ax.set_ylabel(r"$-\log_{10}(P)$", fontsize=8)
    ax.set_xticks([])
    ax.set_xlabel("Genomic position (chrX)", fontsize=8)
    if ylim:
        ax.set_ylim(0, ylim)
    if label:
        ax.text(-0.02, 1.02, label, transform=ax.transAxes,
                fontsize=10, fontweight="bold", va="bottom")


# ---- Figure 1: Combined XWAS ----
print("Generating Supplementary Figure 1: Combined XWAS...")
df_comb = load_assoc(COMBINED_FILE, is_xwas=True)
fig, ax = plt.subplots(figsize=(8, 2.5))
manhattan(df_comb, ax, color="#888888", annot_dict=ANNOT_COMBINED, label="A")
plt.tight_layout()
plt.savefig(f"{OUTDIR}/suppfig1_manhattan_combined.png", dpi=300)
plt.close()

# ---- Figure 2: Males XWAS ----
print("Generating Supplementary Figure 2: Males XWAS...")
df_males = load_assoc(MALES_FILE, is_xwas=True)
fig, ax = plt.subplots(figsize=(8, 2.5))
manhattan(df_males, ax, color="#2166ac", annot_dict=ANNOT_MALES, label="A")
plt.tight_layout()
plt.savefig(f"{OUTDIR}/suppfig2_manhattan_males.png", dpi=300)
plt.close()

# ---- Figure 3: Females XWAS ----
print("Generating Supplementary Figure 3: Females XWAS...")
df_fem = load_assoc(FEMALES_FILE, is_xwas=True)
fig, ax = plt.subplots(figsize=(8, 2.5))
manhattan(df_fem, ax, color="#e8aab8", annot_dict=ANNOT_FEMALES, label="A")
plt.tight_layout()
plt.savefig(f"{OUTDIR}/suppfig3_manhattan_females.png", dpi=300)
plt.close()

# ---- Figure 4: GWAS ----
print("Generating Supplementary Figure 4: GWAS...")
df_gwas = load_assoc(GWAS_FILE, is_xwas=False)
fig, ax = plt.subplots(figsize=(10, 2.5))
manhattan(df_gwas, ax, color="#888888", annot_dict=ANNOT_GWAS, label=None)
ax.set_xlabel("Genomic position", fontsize=8)
plt.tight_layout()
plt.savefig(f"{OUTDIR}/suppfig4_manhattan_gwas.png", dpi=300)
plt.close()

print("Done. Figures saved to:", OUTDIR)
