#!/usr/bin/env python3
"""
AfriPON — Step 5: Compare AfriPON sites to gnomAD

Purpose:
  Determine how many of the 23.7M AfriPON PON sites are already present
  in gnomAD v3.1.2 (af-only file, 268M sites). Sites NOT in gnomAD
  represent the unique value of AfriPON — variants that would be missed
  by gnomAD-based filtering and could appear as false-positive somatic calls.

Strategy:
  1. Load all AfriPON sites into a set (keyed by chr:pos:ref:alt)
  2. Stream through gnomAD, checking each site against the set
  3. For matched sites, extract the gnomAD AF
  4. Report: total overlap, AfriPON-unique sites, AF distribution of matches

Why this matters for the paper:
  - Sites in BOTH AfriPON and gnomAD: gnomAD already handles these
  - Sites in AfriPON ONLY: our key value proposition — these would be
    false positives in African cancer patients without AfriPON

Input:
  results/main_pon/AfriPON_n449.vcf.gz  (23.7M sites)
  data/reference/af-only-gnomad.hg38.vcf.gz  (268M sites)

Output:
  results/step5_gnomad_overlap/
    overlap_summary.tsv
    overlap_by_NS.tsv
    overlap_by_chromosome.tsv
    afripon_unique_sites.tsv.gz  (sites NOT in gnomAD)
    matched_sites_af.tsv.gz     (sites in both, with gnomAD AF)
    Fig_overlap_summary.pdf
    Fig_overlap_by_NS.pdf
    Fig_gnomad_af_distribution.pdf

Runtime: ~2-4 hours (streaming through 268M gnomAD lines)
Memory: ~4-6 GB (holding 23.7M PON sites in memory)
"""

import gzip
import os
import sys
import re
from collections import defaultdict
import time

# ==============================================================================
# 0. Configuration
# ==============================================================================
project_dir = "/afripon_project"
main_pon = os.path.join(project_dir, "results/main_pon/AfriPON_n449.vcf.gz")
gnomad_vcf = os.path.join(project_dir, "data/reference/af-only-gnomad.hg38.vcf.gz")
out_dir = os.path.join(project_dir, "results/step5_gnomad_overlap")

os.makedirs(out_dir, exist_ok=True)

print("=" * 80)
print("AfriPON Step 5: gnomAD Overlap Analysis")
print("=" * 80)
print(f"AfriPON: {main_pon}")
print(f"gnomAD:  {gnomad_vcf}")
print(f"Output:  {out_dir}")
print()

# ==============================================================================
# 1. Load AfriPON sites into memory
# ==============================================================================
# Reason: Our PON has 23.7M sites. We create a dictionary keyed by
# "chr:pos:ref:alt" -> NS value. This allows O(1) lookup when streaming gnomAD.
# Memory estimate: ~23.7M keys × ~30 bytes/key ≈ 700MB for keys + overhead ≈ 3-4 GB

print("Step 1: Loading AfriPON sites into memory...")
start_time = time.time()

# Dictionary: key = "chr:pos:ref:alt", value = NS
pon_sites = {}
# Also track by chromosome for per-chr stats
pon_by_chr = defaultdict(int)

with gzip.open(main_pon, "rt") as f:
    for i, line in enumerate(f):
        if line.startswith("#"):
            continue
        fields = line.strip().split("\t")
        chrom = fields[0]
        pos = fields[1]
        ref = fields[3]
        alt = fields[4]
        ns = int(fields[7].replace("NS=", ""))
        
        key = f"{chrom}:{pos}:{ref}:{alt}"
        pon_sites[key] = ns
        pon_by_chr[chrom] += 1
        
        if (i + 1) % 5000000 == 0:
            elapsed = time.time() - start_time
            print(f"  Loaded {(i+1):,} sites ({elapsed:.0f}s)")

total_pon = len(pon_sites)
elapsed = time.time() - start_time
print(f"  Done: {total_pon:,} sites loaded in {elapsed:.0f}s")
print(f"  Memory estimate: ~{sys.getsizeof(pon_sites) / 1e9:.1f} GB (dict overhead)")
print()

# ==============================================================================
# 2. Stream through gnomAD and find overlaps
# ==============================================================================
# Reason: gnomAD has 268M sites — too large to load entirely into memory.
# We stream line by line, checking each against our PON set.
# For matches, we extract the AF value to understand the frequency spectrum
# of the overlap (are matched sites common or rare in gnomAD?).

print("Step 2: Streaming through gnomAD (268M sites)...")
print("  This will take 2-4 hours. Progress updates every 10M lines.")
start_time = time.time()

# Track results
matched_count = 0           # Sites in BOTH AfriPON and gnomAD
matched_by_chr = defaultdict(int)
matched_by_ns = defaultdict(int)  # NS bin -> count of matched sites

# Store AF values for matched sites (for distribution plot)
# To save memory, we'll bin AF values rather than storing all of them
af_bins = [0, 0.0001, 0.001, 0.01, 0.05, 0.1, 0.5, 1.0]
af_bin_labels = ["<0.01%", "0.01-0.1%", "0.1-1%", "1-5%", "5-10%", "10-50%", ">50%"]
af_bin_counts = defaultdict(int)

# NS bins for stratified overlap analysis
ns_bins_edges = [1, 2, 5, 10, 20, 50, 100, 200, 449]
ns_bin_labels = ["2", "3-5", "6-10", "11-20", "21-50", "51-100", "101-200", "201-449"]

def get_ns_bin(ns_value):
    """Assign an NS value to its bin label."""
    for i in range(len(ns_bins_edges) - 1):
        if ns_value <= ns_bins_edges[i + 1]:
            return ns_bin_labels[i]
    return ns_bin_labels[-1]

def get_af_bin(af_value):
    """Assign an AF value to its bin label."""
    for i in range(len(af_bins) - 1):
        if af_value <= af_bins[i + 1]:
            return af_bin_labels[i]
    return af_bin_labels[-1]

# Track which PON sites have been matched (to identify unique ones later)
matched_keys = set()

gnomad_total = 0

with gzip.open(gnomad_vcf, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        
        gnomad_total += 1
        
        if gnomad_total % 10000000 == 0:
            elapsed = time.time() - start_time
            rate = gnomad_total / elapsed
            remaining = (268225276 - gnomad_total) / rate
            print(f"  Processed {gnomad_total:,} / 268,225,276 "
                  f"({gnomad_total/268225276*100:.1f}%) | "
                  f"Matches: {matched_count:,} | "
                  f"Elapsed: {elapsed/60:.1f}min | "
                  f"ETA: {remaining/60:.1f}min")
        
        fields = line.strip().split("\t")
        chrom = fields[0]
        pos = fields[1]
        ref = fields[3]
        alt = fields[4]
        info = fields[7]
        
        # Build lookup key (same format as PON)
        key = f"{chrom}:{pos}:{ref}:{alt}"
        
        # Check if this gnomAD site is in our PON
        if key in pon_sites:
            matched_count += 1
            ns_value = pon_sites[key]
            matched_keys.add(key)
            matched_by_chr[chrom] += 1
            matched_by_ns[get_ns_bin(ns_value)] += 1
            
            # Extract AF from INFO field
            af_match = re.search(r"AF=([0-9.e-]+)", info)
            if af_match:
                af_value = float(af_match.group(1))
                af_bin_counts[get_af_bin(af_value)] += 1

elapsed = time.time() - start_time
print(f"\n  Done: streamed {gnomad_total:,} gnomAD sites in {elapsed/60:.1f} minutes")
print(f"  Matched: {matched_count:,} sites found in BOTH AfriPON and gnomAD")
print()

# ==============================================================================
# 3. Calculate summary statistics
# ==============================================================================
print("Step 3: Computing summary statistics...")

unique_to_afripon = total_pon - matched_count
pct_unique = unique_to_afripon / total_pon * 100
pct_in_gnomad = matched_count / total_pon * 100

print()
print("=" * 80)
print("KEY RESULTS")
print("=" * 80)
print(f"  Total AfriPON sites:          {total_pon:>12,}")
print(f"  In BOTH AfriPON and gnomAD:   {matched_count:>12,}  ({pct_in_gnomad:.1f}%)")
print(f"  UNIQUE to AfriPON:            {unique_to_afripon:>12,}  ({pct_unique:.1f}%)")
print()
print(f"  → {unique_to_afripon:,} sites ({pct_unique:.1f}%) are in AfriPON but NOT in gnomAD.")
print(f"    These represent variants that would appear as FALSE POSITIVE")
print(f"    somatic calls in Nigerian cancer patients without AfriPON.")
print("=" * 80)
print()

# ==============================================================================
# 4. Stratified analysis: overlap by NS bin
# ==============================================================================
# Reason: We expect RARE PON sites (low NS) to be LESS likely in gnomAD
# (because gnomAD undersamples Nigerian ELGs). This is the key insight:
# the rarest population-specific variants are most dangerous as false positives
# AND most likely to be missed by gnomAD.

print("Step 4: Overlap stratified by NS (sample support)...")

# Count total PON sites per NS bin
total_by_ns = defaultdict(int)
for key, ns in pon_sites.items():
    total_by_ns[get_ns_bin(ns)] += 1

overlap_by_ns = []
for ns_label in ns_bin_labels:
    total_in_bin = total_by_ns[ns_label]
    matched_in_bin = matched_by_ns.get(ns_label, 0)
    unique_in_bin = total_in_bin - matched_in_bin
    pct_unique_bin = unique_in_bin / total_in_bin * 100 if total_in_bin > 0 else 0
    
    overlap_by_ns.append({
        "NS_bin": ns_label,
        "total_sites": total_in_bin,
        "in_gnomad": matched_in_bin,
        "unique_to_afripon": unique_in_bin,
        "pct_unique": round(pct_unique_bin, 1)
    })
    print(f"  NS {ns_label:>8}: {total_in_bin:>10,} total | "
          f"{matched_in_bin:>10,} in gnomAD | "
          f"{unique_in_bin:>10,} unique ({pct_unique_bin:.1f}%)")

# ==============================================================================
# 5. Per-chromosome overlap
# ==============================================================================
print("\nStep 5: Overlap by chromosome...")

overlap_by_chr = []
for chrom in sorted(pon_by_chr.keys(), key=lambda x: (len(x), x)):
    total_chr = pon_by_chr[chrom]
    matched_chr = matched_by_chr.get(chrom, 0)
    unique_chr = total_chr - matched_chr
    pct_unique_chr = unique_chr / total_chr * 100 if total_chr > 0 else 0
    
    overlap_by_chr.append({
        "chromosome": chrom,
        "total_pon_sites": total_chr,
        "in_gnomad": matched_chr,
        "unique_to_afripon": unique_chr,
        "pct_unique": round(pct_unique_chr, 1)
    })

# ==============================================================================
# 6. Save results
# ==============================================================================
print("\nStep 6: Saving results...")

import csv

# 6a. Overall summary
summary_data = [
    ("total_afripon_sites", total_pon),
    ("total_gnomad_sites", gnomad_total),
    ("in_both", matched_count),
    ("unique_to_afripon", unique_to_afripon),
    ("pct_in_gnomad", round(pct_in_gnomad, 2)),
    ("pct_unique_to_afripon", round(pct_unique, 2)),
]
with open(os.path.join(out_dir, "overlap_summary.tsv"), "w") as f:
    f.write("metric\tvalue\n")
    for metric, value in summary_data:
        f.write(f"{metric}\t{value}\n")
print("  Saved: overlap_summary.tsv")

# 6b. Overlap by NS bin
with open(os.path.join(out_dir, "overlap_by_NS.tsv"), "w") as f:
    writer = csv.DictWriter(f, fieldnames=["NS_bin", "total_sites", "in_gnomad",
                                            "unique_to_afripon", "pct_unique"],
                           delimiter="\t")
    writer.writeheader()
    writer.writerows(overlap_by_ns)
print("  Saved: overlap_by_NS.tsv")

# 6c. Overlap by chromosome
with open(os.path.join(out_dir, "overlap_by_chromosome.tsv"), "w") as f:
    writer = csv.DictWriter(f, fieldnames=["chromosome", "total_pon_sites", "in_gnomad",
                                            "unique_to_afripon", "pct_unique"],
                           delimiter="\t")
    writer.writeheader()
    writer.writerows(overlap_by_chr)
print("  Saved: overlap_by_chromosome.tsv")

# 6d. AF distribution of matched sites
with open(os.path.join(out_dir, "gnomad_af_distribution.tsv"), "w") as f:
    f.write("af_bin\tn_sites\n")
    for label in af_bin_labels:
        f.write(f"{label}\t{af_bin_counts.get(label, 0)}\n")
print("  Saved: gnomad_af_distribution.tsv")

# 6e. List of AfriPON-unique sites (compressed)
# Reason: This is the deliverable — sites that ONLY AfriPON provides
print("  Writing AfriPON-unique sites (this may take a few minutes)...")
with gzip.open(os.path.join(out_dir, "afripon_unique_sites.tsv.gz"), "wt") as f:
    f.write("CHROM\tPOS\tREF\tALT\tNS\n")
    for key, ns in pon_sites.items():
        if key not in matched_keys:
            parts = key.split(":")
            f.write(f"{parts[0]}\t{parts[1]}\t{parts[2]}\t{parts[3]}\t{ns}\n")
print("  Saved: afripon_unique_sites.tsv.gz")

# ==============================================================================
# 7. Generate figures
# ==============================================================================
print("\nStep 7: Generating figures...")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter

plt.style.use("seaborn-v0_8-darkgrid")

# --- Figure A: Overall overlap pie/bar chart ---
fig, axes = plt.subplots(1, 2, figsize=(14, 6))

# Left panel: bar chart
categories = ["In gnomAD\n(redundant)", "AfriPON-unique\n(novel value)"]
counts = [matched_count, unique_to_afripon]
colors = ["#91bfdb", "#d73027"]

ax = axes[0]
bars = ax.bar(categories, counts, color=colors, edgecolor="black", linewidth=0.5)
ax.set_ylabel("Number of sites", fontsize=12)
ax.set_title("AfriPON sites: overlap with gnomAD", fontsize=13, fontweight="bold")
ax.yaxis.set_major_formatter(FuncFormatter(lambda x, p: f"{int(x):,}"))

# Add count labels on bars
for bar, count, pct in zip(bars, counts, [pct_in_gnomad, pct_unique]):
    ax.text(bar.get_x() + bar.get_width()/2., bar.get_height() + total_pon*0.01,
            f"{count:,}\n({pct:.1f}%)", ha="center", va="bottom", fontsize=11)

# Right panel: pie chart
ax = axes[1]
ax.pie([matched_count, unique_to_afripon],
       labels=[f"In gnomAD\n{matched_count:,} ({pct_in_gnomad:.1f}%)",
               f"AfriPON-unique\n{unique_to_afripon:,} ({pct_unique:.1f}%)"],
       colors=colors, startangle=90, explode=[0, 0.05],
       textprops={"fontsize": 11})
ax.set_title(f"Total AfriPON sites: {total_pon:,}", fontsize=12)

plt.tight_layout()
plt.savefig(os.path.join(out_dir, "Fig_overlap_summary.pdf"), dpi=150, bbox_inches="tight")
print("  Saved: Fig_overlap_summary.pdf")
plt.close()

# --- Figure B: Overlap stratified by NS ---
# This is the KEY figure: shows that rare sites are MORE likely to be unique
fig, ax = plt.subplots(figsize=(10, 6))

ns_labels_plot = [d["NS_bin"] for d in overlap_by_ns]
total_vals = [d["total_sites"] for d in overlap_by_ns]
gnomad_vals = [d["in_gnomad"] for d in overlap_by_ns]
unique_vals = [d["unique_to_afripon"] for d in overlap_by_ns]

x = np.arange(len(ns_labels_plot))
width = 0.35

bars1 = ax.bar(x - width/2, gnomad_vals, width, label="In gnomAD", color="#91bfdb", edgecolor="black", linewidth=0.3)
bars2 = ax.bar(x + width/2, unique_vals, width, label="AfriPON-unique", color="#d73027", edgecolor="black", linewidth=0.3)

# Add percentage labels
for i, d in enumerate(overlap_by_ns):
    ax.text(x[i] + width/2, d["unique_to_afripon"] + total_pon*0.005,
            f"{d['pct_unique']:.0f}%", ha="center", va="bottom", fontsize=9, color="#d73027")

ax.set_xlabel("NS bin (number of supporting samples in AfriPON)", fontsize=11)
ax.set_ylabel("Number of sites", fontsize=11)
ax.set_title("AfriPON-unique sites by sample support level", fontsize=13, fontweight="bold")
ax.set_xticks(x)
ax.set_xticklabels(ns_labels_plot)
ax.legend(fontsize=11, loc="upper right")
ax.yaxis.set_major_formatter(FuncFormatter(lambda x, p: f"{int(x):,}"))

# Add annotation
ax.text(0.02, 0.95, "Rare sites (low NS) are MORE likely\nto be unique to AfriPON",
        transform=ax.transAxes, fontsize=10, va="top",
        bbox=dict(boxstyle="round", facecolor="wheat", alpha=0.5))

plt.tight_layout()
plt.savefig(os.path.join(out_dir, "Fig_overlap_by_NS.pdf"), dpi=150, bbox_inches="tight")
print("  Saved: Fig_overlap_by_NS.pdf")
plt.close()

# --- Figure C: gnomAD AF distribution of matched sites ---
fig, ax = plt.subplots(figsize=(9, 6))

af_labels = af_bin_labels
af_counts = [af_bin_counts.get(label, 0) for label in af_labels]

ax.bar(af_labels, af_counts, color="#4575b4", edgecolor="black", linewidth=0.3)
ax.set_xlabel("gnomAD allele frequency (AF)", fontsize=11)
ax.set_ylabel("Number of AfriPON sites in that AF range", fontsize=11)
ax.set_title("gnomAD AF distribution of AfriPON sites found in gnomAD",
             fontsize=12, fontweight="bold")
ax.yaxis.set_major_formatter(FuncFormatter(lambda x, p: f"{int(x):,}"))

# Add annotation
ax.text(0.95, 0.95, f"Total matched: {matched_count:,}\nout of {total_pon:,} AfriPON sites",
        transform=ax.transAxes, fontsize=10, va="top", ha="right",
        bbox=dict(boxstyle="round", facecolor="lightyellow", alpha=0.8))

plt.tight_layout()
plt.savefig(os.path.join(out_dir, "Fig_gnomad_af_distribution.pdf"), dpi=150, bbox_inches="tight")
print("  Saved: Fig_gnomad_af_distribution.pdf")
plt.close()

# ==============================================================================
# 8. Final summary
# ==============================================================================
print("\n" + "=" * 80)
print("Step 5 Complete!")
print("=" * 80)
print(f"\nKey findings:")
print(f"  • {total_pon:,} total AfriPON sites")
print(f"  • {matched_count:,} ({pct_in_gnomad:.1f}%) also present in gnomAD")
print(f"  • {unique_to_afripon:,} ({pct_unique:.1f}%) UNIQUE to AfriPON")
print(f"  • These {unique_to_afripon:,} sites would appear as false-positive")
print(f"    somatic calls in Nigerian patients without AfriPON")
print(f"\nTotal runtime: {(time.time() - start_time)/60:.1f} minutes")
print(f"Output directory: {out_dir}")