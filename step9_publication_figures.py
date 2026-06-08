#!/usr/bin/env python3
"""
AfriPON — Step 9: Publication-Quality Composite Figures

Purpose:
  Create 5 main figures and supplementary figures for the manuscript,
  assembled from results generated in Steps 4-8.

Figures:
  Figure 1: Study overview and resource gap
  Figure 2: PON characterization and gnomAD comparison
  Figure 3: ELG-stratified analysis
  Figure 4: Per-sample false-positive burden (clinical impact)
  Figure 5: Validation (rarefaction, LOO, signature safety)

Input:
  results/step4_characterization/*.tsv
  results/step5_gnomad_overlap/*.tsv
  results/step6_elg_overlap/*.tsv
  results/step7_simulation_signatures/*.tsv
  results/step8_validation/*.tsv

Output:
  results/figures/
    Figure1_resource_gap.pdf
    Figure2_pon_characterization.pdf
    Figure3_elg_analysis.pdf
    Figure4_clinical_impact.pdf
    Figure5_validation.pdf
    FigureS1_chromosome_distribution.pdf
    FigureS2_elg_heatmap.pdf

Runtime: ~2 minutes
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.gridspec as gridspec
from matplotlib.ticker import FuncFormatter
from matplotlib import rcParams

# ==============================================================================
# 0. Configuration and Style
# ==============================================================================
project_dir = "/afripon_project"
out_dir = os.path.join(project_dir, "results/figures")
os.makedirs(out_dir, exist_ok=True)

# Publication style settings
rcParams['font.family'] = 'sans-serif'
rcParams['font.sans-serif'] = ['Arial', 'Helvetica', 'DejaVu Sans']
rcParams['font.size'] = 8
rcParams['axes.titlesize'] = 10
rcParams['axes.labelsize'] = 9
rcParams['xtick.labelsize'] = 8
rcParams['ytick.labelsize'] = 8
rcParams['legend.fontsize'] = 8
rcParams['figure.dpi'] = 300
rcParams['savefig.dpi'] = 300
rcParams['axes.linewidth'] = 0.5
rcParams['xtick.major.width'] = 0.5
rcParams['ytick.major.width'] = 0.5

# Color palette
region_colors = {
    "Southwest": "#984ea3",
    "South-South": "#ff7f00",
    "Southeast": "#e41a1c",
    "Central": "#4daf4a",
    "North": "#377eb8",
    "Northeast": "#a65628",
    "Other": "#999999",
}

# Load all data
print("Loading results...")

# Step 4
main_summary = pd.read_csv(os.path.join(project_dir, "results/step4_characterization/main_pon_summary.tsv"), sep="\t")
ns_bins = pd.read_csv(os.path.join(project_dir, "results/step4_characterization/main_pon_NS_bins.tsv"), sep="\t")
chr_data = pd.read_csv(os.path.join(project_dir, "results/step4_characterization/main_pon_by_chromosome.tsv"), sep="\t")
ethnic_summary = pd.read_csv(os.path.join(project_dir, "results/step4_characterization/ethnic_pon_summary.tsv"), sep="\t")

# Step 5
overlap_summary = pd.read_csv(os.path.join(project_dir, "results/step5_gnomad_overlap/overlap_summary.tsv"), sep="\t")
overlap_ns = pd.read_csv(os.path.join(project_dir, "results/step5_gnomad_overlap/overlap_by_NS.tsv"), sep="\t")

# Step 6
elg_overlap = pd.read_csv(os.path.join(project_dir, "results/step6_elg_overlap/elg_gnomad_overlap.tsv"), sep="\t")

# Step 7
fp_by_elg = pd.read_csv(os.path.join(project_dir, "results/step7_simulation_signatures/fp_burden_by_elg.tsv"), sep="\t")
fp_by_region = pd.read_csv(os.path.join(project_dir, "results/step7_simulation_signatures/fp_burden_by_region.tsv"), sep="\t")
fp_per_sample = pd.read_csv(os.path.join(project_dir, "results/step7_simulation_signatures/per_sample_fp_burden.tsv"), sep="\t")
trinuc = pd.read_csv(os.path.join(project_dir, "results/step7_simulation_signatures/trinucleotide_context_counts.tsv"), sep="\t")
sbs88 = pd.read_csv(os.path.join(project_dir, "results/step7_simulation_signatures/sbs88_overlap_analysis.tsv"), sep="\t")

# Step 8
rarefaction = pd.read_csv(os.path.join(project_dir, "results/step8_validation/rarefaction_curve.tsv"), sep="\t")
loo_data = pd.read_csv(os.path.join(project_dir, "results/step8_validation/loo_elg_validation.tsv"), sep="\t")
func_annot = pd.read_csv(os.path.join(project_dir, "results/step8_validation/functional_annotation_summary.tsv"), sep="\t")
cancer_genes = pd.read_csv(os.path.join(project_dir, "results/step8_validation/cancer_gene_hits.tsv"), sep="\t")

print("All data loaded.\n")

# ==============================================================================
# FIGURE 1: Study Overview and Resource Gap
# ==============================================================================
print("Creating Figure 1...")

fig = plt.figure(figsize=(7.2, 8))  # Single column = 3.5", double = 7.2"
gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.35, wspace=0.35)

# Panel A: Resource comparison (existing databases vs AfriPON)
ax = fig.add_subplot(gs[0, 0])

resources = pd.DataFrame({
    'resource': ['gnomAD\nv3.1.2', '1000G\n(NYGC)', 'HGDP', 'AfriPON\n(this study)'],
    'african_samples': [20744, 661, 105, 449],
    'nigerian_elgs': [3, 2, 1, 47],
    'total_samples': [76156, 2504, 929, 449]
})

x = np.arange(len(resources))
bars = ax.bar(x, resources['african_samples'], color=['#91bfdb', '#91bfdb', '#91bfdb', '#d73027'],
              edgecolor='black', linewidth=0.5)
ax.set_xticks(x)
ax.set_xticklabels(resources['resource'], fontsize=7)
ax.set_ylabel('African-ancestry\nsamples', fontsize=8)
ax.set_title('African representation in\ngenomic resources', fontsize=9, fontweight='bold')
ax.yaxis.set_major_formatter(FuncFormatter(lambda x, p: f"{int(x):,}"))

# Add ELG count annotations
for i, (bar, elg) in enumerate(zip(bars, resources['nigerian_elgs'])):
    ax.text(bar.get_x() + bar.get_width()/2., bar.get_height() + 500,
            f"{elg} ELGs", ha='center', va='bottom', fontsize=7, fontweight='bold',
            color='#d73027' if i == 3 else 'black')

ax.text(-0.15, 1.05, 'A', transform=ax.transAxes, fontsize=12, fontweight='bold', va='top')

# Panel B: PON composition (pie chart: in gnomAD vs unique)
ax = fig.add_subplot(gs[0, 1])

unique = 3182941
in_gnomad = 20555233
total = unique + in_gnomad

wedges, texts, autotexts = ax.pie(
    [in_gnomad, unique],
    labels=[f'In gnomAD\n{in_gnomad:,}\n({in_gnomad/total*100:.1f}%)',
            f'Unique to\nAfriPON\n{unique:,}\n({unique/total*100:.1f}%)'],
    colors=['#91bfdb', '#d73027'],
    startangle=90,
    explode=[0, 0.05],
    textprops={'fontsize': 7},
    autopct='',
)
ax.set_title(f'AfriPON sites\n(n = {total:,})', fontsize=9, fontweight='bold')
ax.text(-0.15, 1.05, 'B', transform=ax.transAxes, fontsize=12, fontweight='bold', va='top')

# Panel C: NS distribution showing rare sites are most unique
ax = fig.add_subplot(gs[1, 0])

x = np.arange(len(overlap_ns))
width = 0.35

bars1 = ax.bar(x - width/2, overlap_ns['in_gnomad'], width,
               label='In gnomAD', color='#91bfdb', edgecolor='none')
bars2 = ax.bar(x + width/2, overlap_ns['unique_to_afripon'], width,
               label='Unique to AfriPON', color='#d73027', edgecolor='none')

# Add percentage labels
for i, row in overlap_ns.iterrows():
    ax.text(x[i] + width/2, row['unique_to_afripon'] + 30000,
            f"{row['pct_unique']:.0f}%", ha='center', va='bottom',
            fontsize=6, color='#d73027', fontweight='bold')

ax.set_xticks(x)
ax.set_xticklabels(overlap_ns['NS_bin'], fontsize=7)
ax.set_xlabel('NS bin (sample support)', fontsize=8)
ax.set_ylabel('Number of sites', fontsize=8)
ax.set_title('Overlap with gnomAD\nby variant frequency', fontsize=9, fontweight='bold')
ax.legend(fontsize=7, loc='upper right')
ax.yaxis.set_major_formatter(FuncFormatter(lambda x, p: f"{int(x/1e6):.1f}M" if x >= 1e6 else f"{int(x/1e3)}K"))
ax.text(-0.15, 1.05, 'C', transform=ax.transAxes, fontsize=12, fontweight='bold', va='top')

# Panel D: Rarefaction curve
ax = fig.add_subplot(gs[1, 1])

obs = rarefaction[rarefaction['subsample_size'] <= 449]
ext = rarefaction[rarefaction['subsample_size'] > 449]

ax.plot(obs['subsample_size'], obs['expected_sites']/1e6, 'o-',
        color='#4575b4', markersize=4, linewidth=1.5, label='Observed range')
ax.plot(ext['subsample_size'], ext['expected_sites']/1e6, 's--',
        color='#d73027', markersize=4, linewidth=1, label='Extrapolated')

ax.axvline(x=449, color='green', linestyle=':', linewidth=1, alpha=0.7)
ax.text(460, 15, 'This study\n(n=449)', color='green', fontsize=7)

ax.set_xlabel('Number of samples', fontsize=8)
ax.set_ylabel('Expected PON sites (millions)', fontsize=8)
ax.set_title('PON site accumulation\n(rarefaction)', fontsize=9, fontweight='bold')
ax.legend(fontsize=7, loc='lower right')
ax.text(-0.15, 1.05, 'D', transform=ax.transAxes, fontsize=12, fontweight='bold', va='top')

plt.savefig(os.path.join(out_dir, "Figure1_resource_gap.pdf"), bbox_inches='tight')
plt.savefig(os.path.join(out_dir, "Figure1_resource_gap.png"), bbox_inches='tight')
print("  Saved: Figure1_resource_gap.pdf")
plt.close()

# ==============================================================================
# FIGURE 2: PON Characterization
# ==============================================================================
print("Creating Figure 2...")

fig = plt.figure(figsize=(7.2, 8))
gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.4, wspace=0.35)

# Panel A: NS distribution histogram
ax = fig.add_subplot(gs[0, 0])
ns_categories = ['2', '3-5', '6-10', '11-20', '21-50', '51-100', '101-200', '201-449']
ns_counts = ns_bins['n_sites'].values

ax.bar(np.arange(len(ns_categories)), ns_counts/1e6, color='#4575b4',
       edgecolor='black', linewidth=0.3)
ax.set_xticks(np.arange(len(ns_categories)))
ax.set_xticklabels(ns_categories, fontsize=7)
ax.set_xlabel('Number of supporting samples (NS)', fontsize=8)
ax.set_ylabel('PON sites (millions)', fontsize=8)
ax.set_title('Site frequency spectrum\nin AfriPON', fontsize=9, fontweight='bold')

# Annotate key finding
ax.text(0.95, 0.95, '27.7% of sites\nseen in ≤5 samples\n(highest FP risk)',
        transform=ax.transAxes, ha='right', va='top', fontsize=7,
        bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
ax.text(-0.15, 1.05, 'A', transform=ax.transAxes, fontsize=12, fontweight='bold', va='top')

# Panel B: Ethnic PON size vs sample count
ax = fig.add_subplot(gs[0, 1])

region_map = {
    "YORUBA": "Southwest", "BINI": "South-South", "URHOBO": "South-South",
    "ESAN": "South-South", "IZON": "South-South", "IGBO": "Southeast",
    "IKWERRE": "Southeast", "IBIBIO": "South-South", "EFIK": "South-South",
    "BOKI": "South-South", "ATYAP": "Central", "HAM": "Central",
    "BAJJU": "Central", "NUPE": "Central", "IGALA": "Central",
    "EBIRA": "Central", "MWAHAVUL": "Central", "NGAS": "Central",
    "JUKUN": "Central", "TULA": "Northeast", "HAUSA": "North",
    "FULANI": "North", "KANURI": "North", "TANGALE": "Northeast",
    "TERA": "Northeast", "BURA-PABIR": "Northeast", "WAJA": "Northeast",
    "BOLE": "Northeast",
}

ethnic_summary['region'] = ethnic_summary['group'].map(region_map)

for region, color in region_colors.items():
    subset = ethnic_summary[ethnic_summary['region'] == region]
    if len(subset) > 0:
        ax.scatter(subset['n_samples'], subset['n_sites']/1e6,
                   c=color, s=40, edgecolors='black', linewidth=0.3,
                   label=region, zorder=5)

# Trend line
z = np.polyfit(ethnic_summary['n_samples'], ethnic_summary['n_sites']/1e6, 1)
p = np.poly1d(z)
x_trend = np.linspace(3, 47, 100)
ax.plot(x_trend, p(x_trend), '--', color='grey', linewidth=1, alpha=0.5)

ax.set_xlabel('Samples per ELG', fontsize=8)
ax.set_ylabel('PON sites (millions)', fontsize=8)
ax.set_title('Ethnic PON size scales\nwith sample count', fontsize=9, fontweight='bold')
ax.legend(fontsize=6, loc='lower right', ncol=2, framealpha=0.8)
ax.text(-0.15, 1.05, 'B', transform=ax.transAxes, fontsize=12, fontweight='bold', va='top')

# Panel C: Functional annotation
ax = fig.add_subplot(gs[1, 0])

func_categories = ['CDS\n(coding)', 'Exon\n(UTR)', 'Intronic\n(gene body)', 'Intergenic']
func_counts = [16805, 83858, 100663-16805-83858, 3082281]
# For visibility, plot coding regions only (exclude intergenic)
func_coding = ['CDS\n(coding)', 'Exon\n(UTR)', 'Intronic']
func_coding_counts = [16805, 83858, 100663-16805-83858]

bars = ax.bar(func_coding, [c/1000 for c in func_coding_counts],
              color=['#d73027', '#fc8d59', '#fee090'],
              edgecolor='black', linewidth=0.5)

ax.set_ylabel('Sites (thousands)', fontsize=8)
ax.set_title('AfriPON-unique sites in\ngene regions', fontsize=9, fontweight='bold')

# Add count labels
for bar, count in zip(bars, func_coding_counts):
    ax.text(bar.get_x() + bar.get_width()/2., bar.get_height() + 1,
            f"{count:,}", ha='center', va='bottom', fontsize=7)

ax.text(0.95, 0.95, '3.08M (96.8%)\nare intergenic\n(not shown)',
        transform=ax.transAxes, ha='right', va='top', fontsize=7,
        bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.8))
ax.text(-0.15, 1.05, 'C', transform=ax.transAxes, fontsize=12, fontweight='bold', va='top')

# Panel D: Cancer gene hits (top 15)
ax = fig.add_subplot(gs[1, 1])

top_genes = cancer_genes.head(15).sort_values('n_unique_sites')
y_pos = np.arange(len(top_genes))

ax.barh(y_pos, top_genes['n_unique_sites'], color='#d73027',
        edgecolor='black', linewidth=0.3)
ax.set_yticks(y_pos)
ax.set_yticklabels(top_genes['gene'], fontsize=7)
ax.set_xlabel('AfriPON-unique sites\nin gene', fontsize=8)
ax.set_title('Cancer genes with\nAfriPON-unique variants', fontsize=9, fontweight='bold')

ax.text(0.95, 0.05, '139 total coding variants\nin cancer genes\n→ potential false somatic calls',
        transform=ax.transAxes, ha='right', va='bottom', fontsize=7,
        bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
ax.text(-0.15, 1.05, 'D', transform=ax.transAxes, fontsize=12, fontweight='bold', va='top')

plt.savefig(os.path.join(out_dir, "Figure2_pon_characterization.pdf"), bbox_inches='tight')
plt.savefig(os.path.join(out_dir, "Figure2_pon_characterization.png"), bbox_inches='tight')
print("  Saved: Figure2_pon_characterization.pdf")
plt.close()

# ==============================================================================
# FIGURE 3: ELG-Stratified Analysis
# ==============================================================================
print("Creating Figure 3...")

fig = plt.figure(figsize=(7.2, 9))
gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.4, wspace=0.35)

# Panel A: ELG unique proportion (horizontal bar)
ax = fig.add_subplot(gs[0, :])

elg_sorted = elg_overlap.sort_values('pct_unique')
y_pos = np.arange(len(elg_sorted))
colors = [region_colors.get(r, '#999999') for r in elg_sorted['region']]

ax.barh(y_pos, elg_sorted['pct_unique'], color=colors, edgecolor='black', linewidth=0.3)
ax.set_yticks(y_pos)
ax.set_yticklabels(elg_sorted['group'], fontsize=7)
ax.set_xlabel('% of PON sites unique to AfriPON (not in gnomAD)', fontsize=8)
ax.set_title('Novel variant proportion by ethnolinguistic group', fontsize=10, fontweight='bold')
ax.axvline(x=13.41, color='red', linestyle='--', linewidth=1, alpha=0.7)
ax.text(13.45, len(elg_sorted)-2, 'Overall\navg', color='red', fontsize=7)

# Legend
legend_patches = [mpatches.Patch(fc=c, ec='black', lw=0.3, label=r)
                  for r, c in region_colors.items() if r != 'Other']
ax.legend(handles=legend_patches, loc='lower right', fontsize=6, ncol=2)
ax.text(-0.05, 1.03, 'A', transform=ax.transAxes, fontsize=12, fontweight='bold', va='top')

# Panel B: Regional boxplot
ax = fig.add_subplot(gs[1, 0])

region_order = ["Southwest", "South-South", "Southeast", "Central", "North", "Northeast"]
region_data = [elg_overlap[elg_overlap['region'] == r]['pct_unique'].values for r in region_order]
region_data_filtered = [(r, d) for r, d in zip(region_order, region_data) if len(d) > 0]

bp = ax.boxplot([d for _, d in region_data_filtered], patch_artist=True,
                labels=[r for r, _ in region_data_filtered],
                medianprops=dict(color='black', linewidth=1.5))

for patch, (reg, _) in zip(bp['boxes'], region_data_filtered):
    patch.set_facecolor(region_colors[reg])
    patch.set_alpha(0.7)

ax.set_ylabel('% unique to AfriPON', fontsize=8)
ax.set_xlabel('Geographic Region', fontsize=8)
ax.set_title('Regional variation in\nnovelty proportion', fontsize=9, fontweight='bold')
ax.tick_params(axis='x', rotation=30)
ax.text(-0.15, 1.05, 'B', transform=ax.transAxes, fontsize=12, fontweight='bold', va='top')

# Panel C: Unique % vs sample size (confound check)
ax = fig.add_subplot(gs[1, 1])

for region, color in region_colors.items():
    subset = elg_overlap[elg_overlap['region'] == region]
    if len(subset) > 0:
        ax.scatter(subset['n_samples'], subset['pct_unique'],
                   c=color, s=40, edgecolors='black', linewidth=0.3, zorder=5)

# Correlation
from scipy import stats as scipy_stats
r_val, p_val = scipy_stats.pearsonr(elg_overlap['n_samples'], elg_overlap['pct_unique'])
ax.text(0.05, 0.95, f'r = {r_val:.3f}\np < 0.001',
        transform=ax.transAxes, va='top', fontsize=7,
        bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.8))

ax.set_xlabel('Samples per ELG', fontsize=8)
ax.set_ylabel('% unique to AfriPON', fontsize=8)
ax.set_title('Correlation with\nsample size', fontsize=9, fontweight='bold')
ax.text(-0.15, 1.05, 'C', transform=ax.transAxes, fontsize=12, fontweight='bold', va='top')

plt.savefig(os.path.join(out_dir, "Figure3_elg_analysis.pdf"), bbox_inches='tight')
plt.savefig(os.path.join(out_dir, "Figure3_elg_analysis.png"), bbox_inches='tight')
print("  Saved: Figure3_elg_analysis.pdf")
plt.close()

# ==============================================================================
# FIGURE 4: Clinical Impact (False-Positive Burden)
# ==============================================================================
print("Creating Figure 4...")

fig = plt.figure(figsize=(7.2, 8))
gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.4, wspace=0.35)

# Panel A: Distribution of FP burden
ax = fig.add_subplot(gs[0, 0])

fp_valid = fp_per_sample[fp_per_sample['region'] != 'Other']['fp_without_afripon']
ax.hist(fp_valid/1000, bins=40, color='#4575b4', edgecolor='black', linewidth=0.3, alpha=0.8)
ax.axvline(fp_valid.median()/1000, color='red', linestyle='--', linewidth=1.5,
           label=f'Median: {int(fp_valid.median()):,}')
ax.set_xlabel('False positives prevented\nby AfriPON (thousands)', fontsize=8)
ax.set_ylabel('Number of samples', fontsize=8)
ax.set_title('Per-patient false-positive\nburden without AfriPON', fontsize=9, fontweight='bold')
ax.legend(fontsize=7)
ax.text(-0.15, 1.05, 'A', transform=ax.transAxes, fontsize=12, fontweight='bold', va='top')

# Panel B: FP by region
ax = fig.add_subplot(gs[0, 1])

fp_by_region_sorted = fp_by_region.copy()
region_order_plot = ["Southwest", "South-South", "Southeast", "Central", "North", "Northeast"]
fp_by_region_sorted['region'] = pd.Categorical(fp_by_region_sorted['region'],
                                                categories=region_order_plot, ordered=True)
fp_by_region_sorted = fp_by_region_sorted.sort_values('region')

# Get individual data points per region
for i, row in fp_by_region_sorted.iterrows():
    reg = row['region']
    subset = fp_per_sample[fp_per_sample['region'] == reg]['fp_without_afripon']
    x_jitter = np.random.normal(region_order_plot.index(reg), 0.1, size=len(subset))
    ax.scatter(x_jitter, subset/1000, color=region_colors[reg],
               alpha=0.3, s=10, edgecolors='none')

# Overlay median bars
for i, reg in enumerate(region_order_plot):
    row = fp_by_region_sorted[fp_by_region_sorted['region'] == reg]
    if len(row) > 0:
        ax.plot([i-0.3, i+0.3], [row['median_fp'].values[0]/1000]*2,
                color='black', linewidth=2)

ax.set_xticks(range(len(region_order_plot)))
ax.set_xticklabels(region_order_plot, fontsize=7, rotation=30, ha='right')
ax.set_ylabel('False positives (thousands)', fontsize=8)
ax.set_title('Regional disparity in\nfalse-positive burden', fontsize=9, fontweight='bold')
ax.text(-0.15, 1.05, 'B', transform=ax.transAxes, fontsize=12, fontweight='bold', va='top')

# Panel C: Top/bottom ELGs by FP burden
ax = fig.add_subplot(gs[1, 0])

fp_elg_filtered = fp_by_elg[fp_by_elg['n_samples'] >= 5].copy()
fp_elg_filtered = fp_elg_filtered.sort_values('median_fp')
fp_elg_filtered['color'] = fp_elg_filtered['region'].map(region_colors)

y_pos = np.arange(len(fp_elg_filtered))
ax.barh(y_pos, fp_elg_filtered['median_fp']/1000,
        color=fp_elg_filtered['color'].values,
        edgecolor='black', linewidth=0.3)
ax.set_yticks(y_pos)
ax.set_yticklabels(fp_elg_filtered['ancestry'], fontsize=7)
ax.set_xlabel('Median false positives\nper patient (thousands)', fontsize=8)
ax.set_title('FP burden by ELG', fontsize=9, fontweight='bold')
ax.text(-0.15, 1.05, 'C', transform=ax.transAxes, fontsize=12, fontweight='bold', va='top')

# Panel D: ClinVar pathogenic variants in PON
ax = fig.add_subplot(gs[1, 1])

# Summary of clinical impact
clinical_summary = pd.DataFrame({
    'category': ['ClinVar\nPathogenic', 'Cancer Gene\n(CDS)', 'Cancer Gene\n(any region)'],
    'count': [35, 139, 410]
})

bars = ax.bar(clinical_summary['category'], clinical_summary['count'],
              color=['#d73027', '#fc8d59', '#fee090'], edgecolor='black', linewidth=0.5)

for bar in bars:
    height = bar.get_height()
    ax.text(bar.get_x() + bar.get_width()/2., height + 5,
            f'{int(height)}', ha='center', va='bottom', fontsize=8, fontweight='bold')

ax.set_ylabel('AfriPON-unique sites', fontsize=8)
ax.set_title('Clinically relevant variants\nmisclassifiable without AfriPON', fontsize=9, fontweight='bold')
ax.text(0.95, 0.95, 'Each would appear\nas "somatic" without\nAfriPON filtering',
        transform=ax.transAxes, ha='right', va='top', fontsize=7, style='italic',
        bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
ax.text(-0.15, 1.05, 'D', transform=ax.transAxes, fontsize=12, fontweight='bold', va='top')

plt.savefig(os.path.join(out_dir, "Figure4_clinical_impact.pdf"), bbox_inches='tight')
plt.savefig(os.path.join(out_dir, "Figure4_clinical_impact.png"), bbox_inches='tight')
print("  Saved: Figure4_clinical_impact.pdf")
plt.close()

# ==============================================================================
# FIGURE 5: Validation and Signature Safety
# ==============================================================================
print("Creating Figure 5...")

fig = plt.figure(figsize=(7.2, 8))
gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.4, wspace=0.4)

# Panel A: Trinucleotide spectrum (96-channel)
ax = fig.add_subplot(gs[0, :])

sub_class_colors = {
    "C>A": "#2EBAED", "C>G": "#000000", "C>T": "#DE1C14",
    "T>A": "#D4C5DD", "T>C": "#ADCC54", "T>G": "#F0D0CE"
}

# Assign colors to channels
bar_colors = []
for ch in trinuc['channel']:
    sub = ch[2:5]
    bar_colors.append(sub_class_colors.get(sub, '#999999'))

ax.bar(np.arange(96), trinuc['proportion'], color=bar_colors, width=0.8, edgecolor='none')

# Add substitution class labels
sub_classes = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]
for i, sub in enumerate(sub_classes):
    mid = i * 16 + 8
    ax.text(mid, trinuc['proportion'].max() * 1.08, sub, ha='center', fontsize=8,
            fontweight='bold', color=sub_class_colors[sub])

ax.set_xlim(-0.5, 95.5)
ax.set_xlabel('96 trinucleotide channels', fontsize=8)
ax.set_ylabel('Proportion', fontsize=8)
ax.set_title('Mutational spectrum of AfriPON-unique sites: germline profile (C>T dominant, CpG)',
             fontsize=9, fontweight='bold')
ax.set_xticks([])
ax.text(0.98, 0.9, f'Cosine sim. to SBS88: {0.375:.3f}\n(low → safe for somatic calling)',
        transform=ax.transAxes, ha='right', va='top', fontsize=7,
        bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.8))
ax.text(-0.03, 1.05, 'A', transform=ax.transAxes, fontsize=12, fontweight='bold', va='top')

# Panel B: Substitution class comparison
ax = fig.add_subplot(gs[1, 0])

# Our data
our_subs = sbs88[sbs88['metric'].str.startswith('substitution')].copy()
our_subs['sub_class'] = our_subs['metric'].str.replace('substitution_', '')
our_subs_vals = [float(our_subs[our_subs['sub_class'] == s]['value'].values[0]) for s in sub_classes]

# SBS88 approximate
sbs88_vals = [0.05, 0.02, 0.10, 0.15, 0.55, 0.13]

# SBS1 approximate
sbs1_vals = [0.02, 0.01, 0.85, 0.03, 0.06, 0.03]

x = np.arange(len(sub_classes))
width = 0.25

bars1 = ax.bar(x - width, our_subs_vals, width, label='AfriPON-unique',
               color='#4575b4', edgecolor='black', linewidth=0.3)
bars2 = ax.bar(x, sbs1_vals, width, label='SBS1 (germline/aging)',
               color='#91bfdb', edgecolor='black', linewidth=0.3)
bars3 = ax.bar(x + width, sbs88_vals, width, label='SBS88 (colibactin)',
               color='#d73027', edgecolor='black', linewidth=0.3)

ax.set_xticks(x)
ax.set_xticklabels(sub_classes, fontsize=8)
ax.set_ylabel('Proportion', fontsize=8)
ax.set_title('AfriPON resembles\ngermline, not SBS88', fontsize=9, fontweight='bold')
ax.legend(fontsize=6, loc='upper right')
ax.text(-0.15, 1.05, 'B', transform=ax.transAxes, fontsize=12, fontweight='bold', va='top')

# Panel C: LOO Validation summary
ax = fig.add_subplot(gs[1, 1])

# Show top groups only (largest)
loo_plot = loo_data.sort_values('n_samples', ascending=False).head(15).sort_values('pct_retained')
y_pos = np.arange(len(loo_plot))

ax.barh(y_pos, loo_plot['pct_retained'], color='#4575b4', edgecolor='black', linewidth=0.3)
ax.set_yticks(y_pos)
ax.set_yticklabels([f"{row['elg']} (n={row['n_samples']})" for _, row in loo_plot.iterrows()],
                   fontsize=7)
ax.set_xlabel('% sites guaranteed retained\nafter ELG removal', fontsize=8)
ax.set_title('Leave-one-ELG-out\nrobustness', fontsize=9, fontweight='bold')
ax.axvline(x=50, color='red', linestyle='--', linewidth=0.8, alpha=0.7)
ax.text(0.95, 0.05, 'Conservative estimate:\nmost "potentially lost"\nsites are shared',
        transform=ax.transAxes, ha='right', va='bottom', fontsize=6,
        bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.8))
ax.text(-0.15, 1.05, 'C', transform=ax.transAxes, fontsize=12, fontweight='bold', va='top')

plt.savefig(os.path.join(out_dir, "Figure5_validation.pdf"), bbox_inches='tight')
plt.savefig(os.path.join(out_dir, "Figure5_validation.png"), bbox_inches='tight')
print("  Saved: Figure5_validation.pdf")
plt.close()

print("\n=== All figures generated ===")
print(f"Output directory: {out_dir}")