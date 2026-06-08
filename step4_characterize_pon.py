#!/usr/bin/env python3
"""
AfriPON — Step 4: Characterize the Main and Ethnic PONs

Purpose:
  Produce descriptive statistics and initial figures for the PON:
  1. Total sites (SNPs vs indels) in main PON
  2. NS (number of supporting samples) distribution
  3. Chromosome-level breakdown
  4. Summary table for all 28 ethnic PONs
  5. Overlap/uniqueness across ethnic PONs vs main PON

Input:
  results/main_pon/AfriPON_n449.vcf.gz
  results/ethnic_pons/AfriPON_*_n*.vcf.gz (28 files)

Output:
  results/step4_characterization/
    main_pon_summary.tsv
    main_pon_by_chromosome.tsv
    ethnic_pon_summary.tsv
    Fig_NS_distribution.pdf
    Fig_chromosome_distribution.pdf
    Fig_ethnic_pon_sizes.pdf
    Fig_sites_per_sample.pdf

Runtime: ~10-15 minutes
Memory: ~2-3 GB
"""

import gzip
import subprocess
import os
import sys
import re
from pathlib import Path
from collections import defaultdict
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.ticker import FuncFormatter

# ==============================================================================
# 0. Configuration
# ==============================================================================
project_dir = "/afripon_project"
main_pon = os.path.join(project_dir, "results/main_pon/AfriPON_n449.vcf.gz")
ethnic_dir = os.path.join(project_dir, "results/ethnic_pons")
out_dir = os.path.join(project_dir, "results/step4_characterization")

os.makedirs(out_dir, exist_ok=True)

print("=" * 80)
print("AfriPON Step 4: PON Characterization")
print("=" * 80)
print(f"Main PON: {main_pon}")
print(f"Ethnic PON dir: {ethnic_dir}")
print(f"Output dir: {out_dir}\n")

# ==============================================================================
# 1. Read the main PON
# ==============================================================================
print("Reading main PON ... ", end="", flush=True)

data = []
with gzip.open(main_pon, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        fields = line.strip().split("\t")
        if len(fields) >= 8:
            data.append({
                "CHROM": fields[0],
                "POS": int(fields[1]),
                "ID": fields[2],
                "REF": fields[3],
                "ALT": fields[4],
                "QUAL": fields[5],
                "FILTER": fields[6],
                "INFO": fields[7]
            })

pon_df = pd.DataFrame(data)
print(f"done. {len(pon_df):,} sites loaded.\n")

# ==============================================================================
# 2. Parse key fields
# ==============================================================================
# Extract NS from INFO column
pon_df["NS"] = pon_df["INFO"].str.extract(r"NS=(\d+)")[0].astype(int)

# Classify variant type
pon_df["var_type"] = pon_df.apply(
    lambda row: "SNP" if len(row["REF"]) == 1 and len(row["ALT"]) == 1 else "Indel",
    axis=1
)

# ==============================================================================
# 3. Main PON summary statistics
# ==============================================================================
total_sites = len(pon_df)
n_snps = sum(pon_df["var_type"] == "SNP")
n_indels = sum(pon_df["var_type"] == "Indel")

# NS distribution summary
ns_min = pon_df["NS"].min()
ns_q25 = pon_df["NS"].quantile(0.25)
ns_median = pon_df["NS"].median()
ns_mean = pon_df["NS"].mean()
ns_q75 = pon_df["NS"].quantile(0.75)
ns_max = pon_df["NS"].max()

# NS bins
bins = [1, 2, 5, 10, 20, 50, 100, 200, 449]
labels = ["2", "3-5", "6-10", "11-20", "21-50", "51-100", "101-200", "201-449"]
pon_df["NS_category"] = pd.cut(pon_df["NS"], bins=bins, labels=labels, include_lowest=True)

ns_bins = pon_df["NS_category"].value_counts().sort_index()
ns_bins_pct = (ns_bins / total_sites * 100).round(2)

print("=" * 80)
print("Main PON Summary")
print("=" * 80)
print(f"  Total sites:  {total_sites:,}")
print(f"  SNPs:         {n_snps:,} ({n_snps/total_sites*100:.1f}%)")
print(f"  Indels:       {n_indels:,} ({n_indels/total_sites*100:.1f}%)")
print(f"\n  NS distribution:")
print(f"    min:    {ns_min}")
print(f"    Q1:     {ns_q25:.0f}")
print(f"    median: {ns_median:.0f}")
print(f"    mean:   {ns_mean:.1f}")
print(f"    Q3:     {ns_q75:.0f}")
print(f"    max:    {ns_max}")
print(f"\n  NS category breakdown:")
for cat in ns_bins.index:
    count = ns_bins[cat]
    pct = ns_bins_pct[cat]
    print(f"    {cat:>8}  {count:>10,}  ({pct:>6.2f}%)")

# Save main summary
main_summary = pd.DataFrame({
    "metric": ["total_sites", "n_snps", "n_indels", "pct_snps", "pct_indels",
               "min_NS", "median_NS", "mean_NS", "max_NS"],
    "value": [total_sites, n_snps, n_indels,
              round(n_snps/total_sites*100, 1), round(n_indels/total_sites*100, 1),
              ns_min, int(ns_median), round(ns_mean, 1), ns_max]
})
main_summary.to_csv(
    os.path.join(out_dir, "main_pon_summary.tsv"),
    sep="\t", index=False
)

ns_bins_df = pd.DataFrame({
    "NS_category": ns_bins.index,
    "n_sites": ns_bins.values,
    "pct": ns_bins_pct.values
})
ns_bins_df.to_csv(
    os.path.join(out_dir, "main_pon_NS_bins.tsv"),
    sep="\t", index=False
)

# ==============================================================================
# 3. Chromosome-level breakdown
# ==============================================================================
chr_summary = pon_df.groupby("CHROM").agg({
    "CHROM": "size",
    "var_type": lambda x: (x == "SNP").sum(),
    "NS": "median"
}).rename(columns={"CHROM": "n_sites", "var_type": "n_snps"})
chr_summary["n_indels"] = chr_summary["n_sites"] - chr_summary["n_snps"]

# Proper chromosome ordering
chr_order = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
chr_summary = chr_summary.reindex([c for c in chr_order if c in chr_summary.index])

print("\n" + "=" * 80)
print("Sites by Chromosome")
print("=" * 80)
for chrom in chr_summary.index:
    row = chr_summary.loc[chrom]
    print(f"  {chrom:>5}  {int(row['n_sites']):>10,}  SNPs: {int(row['n_snps']):>8,}  Indels: {int(row['n_indels']):>8,}  median_NS: {int(row['NS']):>3}")

chr_summary_out = chr_summary.reset_index()
chr_summary_out.columns = ["CHROM", "n_sites", "n_snps", "n_indels", "median_NS"]
chr_summary_out = chr_summary_out[["CHROM", "n_sites", "n_snps", "n_indels", "median_NS"]]
chr_summary_out.to_csv(
    os.path.join(out_dir, "main_pon_by_chromosome.tsv"),
    sep="\t", index=False
)

# ==============================================================================
# 4. Read and summarize all 28 ethnic PONs
# ==============================================================================
print("\nReading 28 ethnic PONs...\n")

ethnic_files = sorted([
    f for f in os.listdir(ethnic_dir)
    if f.startswith("AfriPON_") and f.endswith(".vcf.gz")
])

print(f"  Found {len(ethnic_files)} ethnic PON files\n")

ethnic_results = []

for ethnic_file in ethnic_files:
    filepath = os.path.join(ethnic_dir, ethnic_file)
    
    # Parse filename: AfriPON_{GROUP}_n{N}.vcf.gz
    match = re.match(r"AfriPON_(.+)_n(\d+)\.vcf\.gz", ethnic_file)
    if not match:
        continue
    
    group_name = match.group(1)
    n_samples = int(match.group(2))
    
    print(f"  {group_name} (n={n_samples})... ", end="", flush=True)
    
    # Count total sites
    count_result = subprocess.run(
        f"gunzip -c {filepath} | grep -vc '^#'",
        shell=True, capture_output=True, text=True
    )
    n_sites = int(count_result.stdout.strip())
    
    # Read sample for stats (first 100k lines)
    sample_size = min(n_sites, 100000)
    read_result = subprocess.run(
        f"gunzip -c {filepath} | grep -v '^#' | head -n {sample_size}",
        shell=True, capture_output=True, text=True
    )
    
    sample_data = []
    for line in read_result.stdout.strip().split("\n"):
        if not line:
            continue
        fields = line.split("\t")
        if len(fields) >= 8:
            ns = int(re.search(r"NS=(\d+)", fields[7]).group(1))
            ref, alt = fields[3], fields[4]
            var_type = "SNP" if len(ref) == 1 and len(alt) == 1 else "Indel"
            sample_data.append({"NS": ns, "var_type": var_type})
    
    sample_df = pd.DataFrame(sample_data)
    pct_snp = (sample_df["var_type"] == "SNP").sum() / len(sample_df) * 100
    median_ns = sample_df["NS"].median()
    mean_ns = sample_df["NS"].mean()
    
    print(f"{n_sites:,} sites")
    
    ethnic_results.append({
        "group": group_name,
        "n_samples": n_samples,
        "n_sites": n_sites,
        "sites_per_sample": round(n_sites / n_samples),
        "pct_snp": round(pct_snp, 1),
        "median_NS": int(median_ns),
        "mean_NS": round(mean_ns, 1)
    })

ethnic_df = pd.DataFrame(ethnic_results)
ethnic_df = ethnic_df.sort_values("n_sites", ascending=False)

print("\n" + "=" * 80)
print("Ethnic PON Summary")
print("=" * 80)
for _, row in ethnic_df.iterrows():
    print(f"  {row['group']:>20}  n={row['n_samples']:>3}  sites={row['n_sites']:>9,}  "
          f"per_sample={row['sites_per_sample']:>6}  SNP%={row['pct_snp']:>5.1f}  "
          f"median_NS={row['median_NS']:>3}")

ethnic_df.to_csv(
    os.path.join(out_dir, "ethnic_pon_summary.tsv"),
    sep="\t", index=False
)

# ==============================================================================
# 5. Figures
# ==============================================================================
print("\nGenerating figures...\n")

# Set style
plt.style.use("seaborn-v0_8-darkgrid")

# --- Figure A: NS distribution ---
fig, ax = plt.subplots(figsize=(10, 6))
ns_counts = pon_df["NS"].value_counts().sort_index()
ax.bar(ns_counts.index, ns_counts.values, width=1, color="#4575b4", edgecolor="none")
ax.set_xlabel("Number of supporting samples (NS)", fontsize=12)
ax.set_ylabel("Number of PON sites", fontsize=12)
ax.set_title("Distribution of supporting sample counts in AfriPON", fontsize=13, fontweight="bold")
ax.text(0.5, 0.95, f"Total: {total_sites:,} sites across 449 samples",
        transform=ax.transAxes, ha="center", va="top", fontsize=11, style="italic")
ax.yaxis.set_major_formatter(FuncFormatter(lambda x, p: f"{int(x):,}"))
ax.grid(axis="y", alpha=0.3)
plt.tight_layout()
plt.savefig(os.path.join(out_dir, "Fig_NS_distribution.pdf"), dpi=150, bbox_inches="tight")
print("  Saved: Fig_NS_distribution.pdf")
plt.close()

# --- Figure B: Chromosome distribution ---
fig, ax = plt.subplots(figsize=(12, 6))
x = np.arange(len(chr_summary))
width = 0.35
snps = chr_summary["n_snps"].astype(int).values
indels = chr_summary["n_indels"].astype(int).values

ax.bar(x - width/2, snps, width, label="SNP", color="#4575b4", edgecolor="none")
ax.bar(x + width/2, indels, width, label="Indel", color="#d73027", edgecolor="none")

ax.set_ylabel("Number of sites", fontsize=12)
ax.set_title("PON sites by chromosome", fontsize=13, fontweight="bold")
ax.set_xticks(x)
ax.set_xticklabels(chr_summary.index, rotation=45, ha="right")
ax.legend(fontsize=11, loc="upper left")
ax.yaxis.set_major_formatter(FuncFormatter(lambda x, p: f"{int(x):,}"))
ax.grid(axis="y", alpha=0.3)
plt.tight_layout()
plt.savefig(os.path.join(out_dir, "Fig_chromosome_distribution.pdf"), dpi=150, bbox_inches="tight")
print("  Saved: Fig_chromosome_distribution.pdf")
plt.close()

# --- Figure C: Ethnic PON sizes ---
fig, ax = plt.subplots(figsize=(10, 7))
ax.scatter(ethnic_df["n_samples"], ethnic_df["n_sites"], s=100, color="#e7298a", alpha=0.7, edgecolors="black", linewidth=0.5)

for _, row in ethnic_df.iterrows():
    ax.text(row["n_samples"] + 1, row["n_sites"], row["group"], fontsize=8, va="center")

# Add trend line
z = np.polyfit(ethnic_df["n_samples"], ethnic_df["n_sites"], 1)
p = np.poly1d(z)
x_trend = np.linspace(ethnic_df["n_samples"].min(), ethnic_df["n_samples"].max(), 100)
ax.plot(x_trend, p(x_trend), "--", color="grey", alpha=0.5, linewidth=1.5, label="Trend")

ax.set_xlabel("Number of samples in group", fontsize=12)
ax.set_ylabel("Total PON sites (NS ≥ 2)", fontsize=12)
ax.set_title("Ethnic PON size vs number of samples", fontsize=13, fontweight="bold")
ax.text(0.5, 0.05, "Groups above the trend line have higher per-sample diversity",
        transform=ax.transAxes, ha="center", fontsize=10, style="italic")
ax.yaxis.set_major_formatter(FuncFormatter(lambda x, p: f"{int(x):,}"))
ax.grid(alpha=0.3)
ax.legend(fontsize=10)
plt.tight_layout()
plt.savefig(os.path.join(out_dir, "Fig_ethnic_pon_sizes.pdf"), dpi=150, bbox_inches="tight")
print("  Saved: Fig_ethnic_pon_sizes.pdf")
plt.close()

# --- Figure D: Sites per sample ---
fig, ax = plt.subplots(figsize=(9, 8))
ethnic_sorted = ethnic_df.sort_values("sites_per_sample")
y_pos = np.arange(len(ethnic_sorted))

ax.barh(y_pos, ethnic_sorted["sites_per_sample"].values, color="#4575b4", edgecolor="none")
ax.set_yticks(y_pos)
ax.set_yticklabels(ethnic_sorted["group"].values, fontsize=9)
ax.set_xlabel("PON sites per sample", fontsize=12)
ax.set_title("PON sites per sample by ethnolinguistic group", fontsize=13, fontweight="bold")
ax.text(0.5, 0.02, "Higher = more unique genetic variation per individual",
        transform=ax.transAxes, ha="center", fontsize=10, style="italic")
ax.xaxis.set_major_formatter(FuncFormatter(lambda x, p: f"{int(x):,}"))
ax.grid(axis="x", alpha=0.3)
plt.tight_layout()
plt.savefig(os.path.join(out_dir, "Fig_sites_per_sample.pdf"), dpi=150, bbox_inches="tight")
print("  Saved: Fig_sites_per_sample.pdf")
plt.close()

# ==============================================================================
# 6. Summary
# ==============================================================================
print("\n" + "=" * 80)
print("Step 4 Complete")
print("=" * 80)
print(f"Output files in: {out_dir}\n")
print("Key results:")
print(f"  Main PON: {total_sites:,} total sites ({n_snps:,} SNPs + {n_indels:,} indels)")
print(f"  Median NS: {int(ns_median)} (range: {ns_min} – {ns_max})")
print(f"  Ethnic PONs: {len(ethnic_df)} groups, range {ethnic_df['n_sites'].min():,} – {ethnic_df['n_sites'].max():,} sites")
print("\nAll outputs successfully generated!")
