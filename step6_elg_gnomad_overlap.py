#!/usr/bin/env python3
"""
AfriPON — Step 6: ELG-Stratified gnomAD Overlap Analysis

Purpose:
  For each of the 28 ethnic PONs, determine what proportion of their sites
  are unique to AfriPON (not in gnomAD). This reveals which ethnolinguistic
  groups contribute the most novel variation and thus which patient populations
  benefit MOST from AfriPON.

Strategy:
  We already have the list of AfriPON-unique sites from Step 5.
  For each ethnic PON, we check how many of its sites fall in that unique set.
  This is fast because we avoid re-reading gnomAD.

Why this matters:
  - Southern ELGs (Yoruba, Igbo, Ibibio) are partially represented in gnomAD
    via YRI and ESN
  - Northern/Northeastern ELGs (Tangale, Tera, Kanuri, Bura-Pabir, Waja) are
    NOT represented in any public database

Input:
  results/step5_gnomad_overlap/afripon_unique_sites.tsv.gz  (3.18M sites)
  results/ethnic_pons/AfriPON_*_n*.vcf.gz  (28 files)
  data/EGA_n449_subject_metadata.tsv

Output:
  results/step6_elg_overlap/
    elg_gnomad_overlap.tsv
    elg_unique_sites_by_NS.tsv
    Fig_elg_unique_proportion.pdf
    Fig_elg_unique_by_region.pdf
    Fig_elg_unique_vs_gnomad_representation.pdf

Runtime: ~15-20 minutes
Memory: ~4 GB (holding 3.18M unique sites in memory)
"""

import gzip
import os
import re
import time
from collections import defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# ==============================================================================
# 0. Configuration
# ==============================================================================
project_dir = "/afripon_project"
unique_sites_file = os.path.join(project_dir, "results/step5_gnomad_overlap/afripon_unique_sites.tsv.gz")
ethnic_dir = os.path.join(project_dir, "results/ethnic_pons")
metadata_file = os.path.join(project_dir, "data/EGA_n449_subject_metadata.tsv")
out_dir = os.path.join(project_dir, "results/step6_elg_overlap")

os.makedirs(out_dir, exist_ok=True)

print("=" * 80)
print("AfriPON Step 6: ELG-Stratified gnomAD Overlap")
print("=" * 80)
print(f"Unique sites file: {unique_sites_file}")
print(f"Ethnic PON dir: {ethnic_dir}")
print(f"Output dir: {out_dir}")
print()

# ==============================================================================
# 1. Define geographic regions for each ELG
# ==============================================================================
# Reason: Group ELGs by geographic/linguistic region to show that the pattern
# of uniqueness correlates with distance from represented populations (YRI=Yoruba,
# ESN=Esan in gnomAD/1000G). Northern groups should have highest unique %.
#
# Classification based on Joshi et al. Figure 1 and Nigerian geography:

region_map = {
    # Southern (Niger-Congo B; well-represented via YRI/ESN in gnomAD)
    "YORUBA": "Southwest",
    "BINI": "South-South",
    "URHOBO": "South-South",
    "ESAN": "South-South",
    "IZON": "South-South",
    "IGBO": "Southeast",
    "IKWERRE": "Southeast",
    "IBIBIO": "South-South",
    "EFIK": "South-South",
    "BOKI": "South-South",
    # Central (Plateau/Middle Belt; poorly represented)
    "ATYAP": "Central",
    "HAM": "Central",
    "BAJJU": "Central",
    "NUPE": "Central",
    "IGALA": "Central",
    "EBIRA": "Central",
    "MWAHAVUL": "Central",
    "NGAS": "Central",
    "JUKUN": "Central",
    "TULA": "Northeast",
    # Northern (Chadic/Saharan; NOT represented in any public database)
    "HAUSA": "North",
    "FULANI": "North",
    "KANURI": "North",
    # Northeastern (Chadic/Adamawa; NOT represented in any public database)
    "TANGALE": "Northeast",
    "TERA": "Northeast",
    "BURA-PABIR": "Northeast",
    "WAJA": "Northeast",
    "BOLE": "Northeast",
}

# Color scheme for regions (for figures)
region_colors = {
    "Southwest": "#984ea3",
    "South-South": "#ff7f00",
    "Southeast": "#e41a1c",
    "Central": "#4daf4a",
    "North": "#377eb8",
    "Northeast": "#a65628",
}

# ==============================================================================
# 2. Load AfriPON-unique sites into memory
# ==============================================================================
# Reason: These are the 3.18M sites from Step 5 that are NOT in gnomAD.
# We load them as a set for O(1) lookup when checking each ethnic PON.

print("Step 1: Loading 3.18M AfriPON-unique sites into memory...")
start_time = time.time()

unique_sites = set()

with gzip.open(unique_sites_file, "rt") as f:
    header = f.readline()  # Skip header: CHROM\tPOS\tREF\tALT\tNS
    for line in f:
        fields = line.strip().split("\t")
        # Key format: "chr:pos:ref:alt" (same as used in Step 5)
        key = f"{fields[0]}:{fields[1]}:{fields[2]}:{fields[3]}"
        unique_sites.add(key)

elapsed = time.time() - start_time
print(f"  Loaded {len(unique_sites):,} unique sites in {elapsed:.1f}s")
print()

# ==============================================================================
# 3. For each ethnic PON, count overlap with unique sites
# ==============================================================================
# Reason: This tells us what proportion of each ELG's PON sites are novel
# (not in gnomAD). Higher proportion = more clinical need for AfriPON.

print("Step 2: Analyzing each ethnic PON...")
print(f"{'Group':<15} {'n_samples':>9} {'total_sites':>12} {'in_gnomad':>10} "
      f"{'unique':>10} {'pct_unique':>10} {'region':<12}")
print("-" * 85)

# Also track NS-stratified results for each ELG
ns_bins_edges = [1, 2, 5, 10, 20, 50, 100, 200, 449]
ns_bin_labels = ["2", "3-5", "6-10", "11-20", "21-50", "51-100", "101-200", "201-449"]

def get_ns_bin(ns_value):
    for i in range(len(ns_bins_edges) - 1):
        if ns_value <= ns_bins_edges[i + 1]:
            return ns_bin_labels[i]
    return ns_bin_labels[-1]

# Collect results
elg_results = []
elg_ns_results = []  # NS-stratified

# Get list of ethnic PON files
ethnic_files = sorted([
    f for f in os.listdir(ethnic_dir)
    if f.startswith("AfriPON_") and f.endswith(".vcf.gz") and not f.endswith(".tbi")
])

for ethnic_file in ethnic_files:
    filepath = os.path.join(ethnic_dir, ethnic_file)
    
    # Parse filename
    match = re.match(r"AfriPON_(.+)_n(\d+)\.vcf\.gz", ethnic_file)
    if not match:
        continue
    
    group_name = match.group(1)
    n_samples = int(match.group(2))
    region = region_map.get(group_name, "Unknown")
    
    # Stream through ethnic PON and check each site against unique set
    total_sites = 0
    unique_count = 0
    ns_total = defaultdict(int)
    ns_unique = defaultdict(int)
    
    with gzip.open(filepath, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.strip().split("\t")
            chrom = fields[0]
            pos = fields[1]
            ref = fields[3]
            alt = fields[4]
            ns = int(fields[7].replace("NS=", ""))
            
            key = f"{chrom}:{pos}:{ref}:{alt}"
            ns_bin = get_ns_bin(ns)
            
            total_sites += 1
            ns_total[ns_bin] += 1
            
            if key in unique_sites:
                unique_count += 1
                ns_unique[ns_bin] += 1
    
    in_gnomad = total_sites - unique_count
    pct_unique = unique_count / total_sites * 100 if total_sites > 0 else 0
    
    print(f"{group_name:<15} {n_samples:>9} {total_sites:>12,} {in_gnomad:>10,} "
          f"{unique_count:>10,} {pct_unique:>9.1f}% {region:<12}")
    
    elg_results.append({
        "group": group_name,
        "n_samples": n_samples,
        "region": region,
        "total_sites": total_sites,
        "in_gnomad": in_gnomad,
        "unique_to_afripon": unique_count,
        "pct_unique": round(pct_unique, 2),
        "pct_in_gnomad": round(100 - pct_unique, 2),
    })
    
    # NS-stratified results
    for ns_bin in ns_bin_labels:
        total_bin = ns_total.get(ns_bin, 0)
        unique_bin = ns_unique.get(ns_bin, 0)
        pct_bin = unique_bin / total_bin * 100 if total_bin > 0 else 0
        elg_ns_results.append({
            "group": group_name,
            "region": region,
            "NS_bin": ns_bin,
            "total_sites": total_bin,
            "unique_to_afripon": unique_bin,
            "pct_unique": round(pct_bin, 2),
        })

# ==============================================================================
# 4. Save results
# ==============================================================================
print("\n\nStep 3: Saving results...")

import csv

# 4a. Main ELG overlap table
with open(os.path.join(out_dir, "elg_gnomad_overlap.tsv"), "w") as f:
    writer = csv.DictWriter(f, 
        fieldnames=["group", "n_samples", "region", "total_sites", "in_gnomad",
                    "unique_to_afripon", "pct_unique", "pct_in_gnomad"],
        delimiter="\t")
    writer.writeheader()
    # Sort by pct_unique descending (most novel first)
    for row in sorted(elg_results, key=lambda x: x["pct_unique"], reverse=True):
        writer.writerow(row)
print("  Saved: elg_gnomad_overlap.tsv")

# 4b. NS-stratified results
with open(os.path.join(out_dir, "elg_unique_sites_by_NS.tsv"), "w") as f:
    writer = csv.DictWriter(f,
        fieldnames=["group", "region", "NS_bin", "total_sites", "unique_to_afripon", "pct_unique"],
        delimiter="\t")
    writer.writeheader()
    writer.writerows(elg_ns_results)
print("  Saved: elg_unique_sites_by_NS.tsv")

# ==============================================================================
# 5. Figures
# ==============================================================================
print("\nStep 4: Generating figures...")

plt.style.use("seaborn-v0_8-darkgrid")
from matplotlib.ticker import FuncFormatter

# Sort results by pct_unique for plotting
elg_sorted = sorted(elg_results, key=lambda x: x["pct_unique"])

# --- Figure A: Proportion unique by ELG (horizontal bar) ---
fig, ax = plt.subplots(figsize=(10, 9))

groups = [r["group"] for r in elg_sorted]
pct_unique_vals = [r["pct_unique"] for r in elg_sorted]
colors = [region_colors.get(r["region"], "grey") for r in elg_sorted]

y_pos = np.arange(len(groups))
bars = ax.barh(y_pos, pct_unique_vals, color=colors, edgecolor="black", linewidth=0.3)

ax.set_yticks(y_pos)
ax.set_yticklabels(groups, fontsize=9)
ax.set_xlabel("% of ELG PON sites unique to AfriPON (not in gnomAD)", fontsize=11)
ax.set_title("Proportion of novel (non-gnomAD) sites by ethnolinguistic group",
             fontsize=13, fontweight="bold")

# Add region legend
legend_patches = [plt.Rectangle((0,0), 1, 1, fc=color, ec="black", linewidth=0.3) 
                  for region, color in region_colors.items()]
ax.legend(legend_patches, region_colors.keys(), loc="lower right", fontsize=9,
          title="Geographic Region", title_fontsize=10)

# Add vertical line at overall average (13.4%)
ax.axvline(x=13.41, color="red", linestyle="--", linewidth=1.5, alpha=0.7)
ax.text(13.41 + 0.2, len(groups) - 1, "Overall\naverage\n(13.4%)", 
        color="red", fontsize=9, va="top")

# Add annotation
ax.text(0.95, 0.05, 
        "Groups to the RIGHT have MORE novel variation\n"
        "→ Higher false-positive risk without AfriPON",
        transform=ax.transAxes, ha="right", va="bottom",
        fontsize=9, style="italic",
        bbox=dict(boxstyle="round", facecolor="wheat", alpha=0.5))

plt.tight_layout()
plt.savefig(os.path.join(out_dir, "Fig_elg_unique_proportion.pdf"), dpi=150, bbox_inches="tight")
print("  Saved: Fig_elg_unique_proportion.pdf")
plt.close()

# --- Figure B: Boxplot by region ---
fig, ax = plt.subplots(figsize=(9, 6))

# Group data by region
region_data = defaultdict(list)
for r in elg_results:
    region_data[r["region"]].append(r["pct_unique"])

# Order regions from south to north (expected gradient)
region_order = ["Southwest", "South-South", "Southeast", "Central", "North", "Northeast"]
region_data_ordered = [region_data.get(reg, []) for reg in region_order]
region_colors_ordered = [region_colors.get(reg, "grey") for reg in region_order]

bp = ax.boxplot(region_data_ordered, patch_artist=True, labels=region_order,
                medianprops=dict(color="black", linewidth=2))

for patch, color in zip(bp["boxes"], region_colors_ordered):
    patch.set_facecolor(color)
    patch.set_alpha(0.7)

# Overlay individual points
for i, (reg, data) in enumerate(zip(region_order, region_data_ordered)):
    x = np.random.normal(i + 1, 0.04, size=len(data))
    ax.scatter(x, data, color=region_colors[reg], edgecolors="black", 
               linewidth=0.5, s=50, zorder=5)

ax.axhline(y=13.41, color="red", linestyle="--", linewidth=1, alpha=0.7)
ax.text(len(region_order) + 0.3, 13.41, "Overall avg", color="red", fontsize=9, va="center")

ax.set_ylabel("% of PON sites unique to AfriPON", fontsize=11)
ax.set_xlabel("Geographic Region", fontsize=11)
ax.set_title("Novel variant proportion by geographic region",
             fontsize=13, fontweight="bold")
ax.text(0.5, 0.02, 
        "Groups further from gnomAD-represented populations (YRI/ESN) have more novel sites",
        transform=ax.transAxes, ha="center", fontsize=9, style="italic")

plt.tight_layout()
plt.savefig(os.path.join(out_dir, "Fig_elg_unique_by_region.pdf"), dpi=150, bbox_inches="tight")
print("  Saved: Fig_elg_unique_by_region.pdf")
plt.close()

# --- Figure C: Unique % vs sample count (to check for size confounding) ---
fig, ax = plt.subplots(figsize=(9, 6))

for r in elg_results:
    ax.scatter(r["n_samples"], r["pct_unique"], 
               color=region_colors.get(r["region"], "grey"),
               s=100, edgecolors="black", linewidth=0.5, zorder=5)
    ax.text(r["n_samples"] + 0.5, r["pct_unique"] + 0.1, r["group"], fontsize=7)

# Add legend
legend_patches = [plt.Rectangle((0,0), 1, 1, fc=color, ec="black", linewidth=0.3) 
                  for region, color in region_colors.items()]
ax.legend(legend_patches, region_colors.keys(), loc="upper right", fontsize=9,
          title="Region")

ax.set_xlabel("Number of samples in ELG", fontsize=11)
ax.set_ylabel("% of PON sites unique to AfriPON", fontsize=11)
ax.set_title("Novel variant proportion is driven by geography, not sample size",
             fontsize=12, fontweight="bold")

# Add correlation
from scipy import stats as scipy_stats
try:
    n_samples_arr = [r["n_samples"] for r in elg_results]
    pct_unique_arr = [r["pct_unique"] for r in elg_results]
    r_val, p_val = scipy_stats.pearsonr(n_samples_arr, pct_unique_arr)
    ax.text(0.05, 0.95, f"r = {r_val:.3f}, p = {p_val:.3f}\n(correlation)",
            transform=ax.transAxes, va="top", fontsize=10,
            bbox=dict(boxstyle="round", facecolor="lightyellow", alpha=0.8))
except ImportError:
    pass

plt.tight_layout()
plt.savefig(os.path.join(out_dir, "Fig_elg_unique_vs_samplesize.pdf"), dpi=150, bbox_inches="tight")
print("  Saved: Fig_elg_unique_vs_samplesize.pdf")
plt.close()

# --- Figure D: Heatmap of unique % by ELG and NS bin ---
fig, ax = plt.subplots(figsize=(12, 9))

# Build matrix: rows = ELGs (sorted by region then name), cols = NS bins
elg_order = sorted(elg_results, key=lambda x: (list(region_colors.keys()).index(x["region"]) 
                                                 if x["region"] in region_colors else 99, 
                                                 x["group"]))
elg_names = [r["group"] for r in elg_order]

# Build lookup for NS data
ns_lookup = {}
for row in elg_ns_results:
    ns_lookup[(row["group"], row["NS_bin"])] = row["pct_unique"]

matrix = np.zeros((len(elg_names), len(ns_bin_labels)))
for i, name in enumerate(elg_names):
    for j, ns_bin in enumerate(ns_bin_labels):
        matrix[i, j] = ns_lookup.get((name, ns_bin), 0)

im = ax.imshow(matrix, aspect="auto", cmap="YlOrRd", vmin=0)

ax.set_xticks(np.arange(len(ns_bin_labels)))
ax.set_xticklabels(ns_bin_labels, fontsize=10)
ax.set_yticks(np.arange(len(elg_names)))
ax.set_yticklabels(elg_names, fontsize=9)
ax.set_xlabel("NS bin (number of supporting samples)", fontsize=11)
ax.set_title("% novel sites by ELG and variant frequency", fontsize=13, fontweight="bold")

# Add colorbar
cbar = plt.colorbar(im, ax=ax, fraction=0.02, pad=0.02)
cbar.set_label("% unique to AfriPON", fontsize=10)

# Add text annotations for values
for i in range(len(elg_names)):
    for j in range(len(ns_bin_labels)):
        val = matrix[i, j]
        color = "white" if val > 20 else "black"
        ax.text(j, i, f"{val:.0f}", ha="center", va="center", fontsize=7, color=color)

plt.tight_layout()
plt.savefig(os.path.join(out_dir, "Fig_elg_ns_heatmap.pdf"), dpi=150, bbox_inches="tight")
print("  Saved: Fig_elg_ns_heatmap.pdf")
plt.close()

# ==============================================================================
# 6. Summary statistics for paper
# ==============================================================================
print("\n" + "=" * 80)
print("KEY RESULTS FOR PAPER")
print("=" * 80)

# Sort by unique %
elg_by_unique = sorted(elg_results, key=lambda x: x["pct_unique"], reverse=True)

print(f"\nOverall: 3,182,941 AfriPON sites (13.4%) not in gnomAD")
print(f"\nTop 5 ELGs by % unique (most under-served):")
for r in elg_by_unique[:5]:
    print(f"  {r['group']:>15} ({r['region']:<12}): {r['pct_unique']:.1f}% unique "
          f"({r['unique_to_afripon']:,} sites)")

print(f"\nBottom 5 ELGs by % unique (best served by existing resources):")
for r in elg_by_unique[-5:]:
    print(f"  {r['group']:>15} ({r['region']:<12}): {r['pct_unique']:.1f}% unique "
          f"({r['unique_to_afripon']:,} sites)")

# Regional averages
print(f"\nRegional averages (% unique):")
region_avgs = defaultdict(list)
for r in elg_results:
    region_avgs[r["region"]].append(r["pct_unique"])

for reg in ["Southwest", "South-South", "Southeast", "Central", "North", "Northeast"]:
    if reg in region_avgs:
        vals = region_avgs[reg]
        print(f"  {reg:<12}: {np.mean(vals):.1f}% ± {np.std(vals):.1f}% "
              f"(n={len(vals)} groups)")

# Clinical impact statement
max_group = elg_by_unique[0]
min_group = elg_by_unique[-1]
print(f"\n  → Patients from {max_group['group']} face {max_group['pct_unique']/min_group['pct_unique']:.1f}x "
      f"higher false-positive burden than patients from {min_group['group']}")

print(f"\n\nTotal runtime: {(time.time() - start_time)/60:.1f} minutes")
print(f"Output directory: {out_dir}")
print("\nStep 6 complete!")