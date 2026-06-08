# ==============================================================================
# AfriPON — Publication Figures (R Script for Local RStudio)
# ==============================================================================
# 
# Purpose: Generate 5 main figures and 2 supplementary figures from the
#          AfriPON analysis results stored locally.
#
# Input: Results TSV files in ~/afripon_project/results/
# Output: PDF figures in ~/afripon_project/results/figures/
#
# Panel arrangement :
#   Figure 1: Resource gap & PON overview
#   Figure 2: ELG-stratified analysis
#   Figure 3: Clinical impact / FP burden
#   Figure 4: PON characterization
#   Figure 5: Validation & safety
# ==============================================================================

# --- 0. Load packages --------------------------------------------------------
if (!require("pacman")) install.packages("pacman")
pacman::p_load(
  tidyverse, patchwork, scales, ggrepel, 
  RColorBrewer, grid, gridExtra
)

# --- 1. Set paths ------------------------------------------------------------
# Adjust this base path to match your local system
base_dir <- "~/Documents/afripon_project/results"
out_dir  <- file.path(base_dir, "figures")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# --- 2. Load all data --------------------------------------------------------
message("Loading data...")

# Step 4: PON Characterization
main_summary <- read_tsv(file.path(base_dir, "step4_characterization/main_pon_summary.tsv"), show_col_types = FALSE)
ns_bins      <- read_tsv(file.path(base_dir, "step4_characterization/main_pon_NS_bins.tsv"), show_col_types = FALSE)
chr_data     <- read_tsv(file.path(base_dir, "step4_characterization/main_pon_by_chromosome.tsv"), show_col_types = FALSE)
ethnic_summary <- read_tsv(file.path(base_dir, "step4_characterization/ethnic_pon_summary.tsv"), show_col_types = FALSE)

# Step 5: gnomAD overlap
overlap_summary <- read_tsv(file.path(base_dir, "step5_gnomad_overlap/overlap_summary.tsv"), show_col_types = FALSE)
overlap_ns      <- read_tsv(file.path(base_dir, "step5_gnomad_overlap/overlap_by_NS.tsv"), show_col_types = FALSE)

# Step 6: ELG overlap
elg_overlap  <- read_tsv(file.path(base_dir, "step6_elg_overlap/elg_gnomad_overlap.tsv"), show_col_types = FALSE)
elg_ns_data  <- read_tsv(file.path(base_dir, "step6_elg_overlap/elg_unique_sites_by_NS.tsv"), show_col_types = FALSE)

# Step 7: Simulation & signatures
fp_per_sample <- read_tsv(file.path(base_dir, "step7_simulation_signatures/per_sample_fp_burden.tsv"), show_col_types = FALSE)
fp_by_elg     <- read_tsv(file.path(base_dir, "step7_simulation_signatures/fp_burden_by_elg.tsv"), show_col_types = FALSE)
fp_by_region  <- read_tsv(file.path(base_dir, "step7_simulation_signatures/fp_burden_by_region.tsv"), show_col_types = FALSE)
trinuc        <- read_tsv(file.path(base_dir, "step7_simulation_signatures/trinucleotide_context_counts.tsv"), show_col_types = FALSE)
sbs88         <- read_tsv(file.path(base_dir, "step7_simulation_signatures/sbs88_overlap_analysis.tsv"), show_col_types = FALSE)

# Step 8: Validation
rarefaction  <- read_tsv(file.path(base_dir, "step8_validation/rarefaction_curve.tsv"), show_col_types = FALSE)
loo_data     <- read_tsv(file.path(base_dir, "step8_validation/loo_elg_validation.tsv"), show_col_types = FALSE)
func_annot   <- read_tsv(file.path(base_dir, "step8_validation/functional_annotation_summary.tsv"), show_col_types = FALSE)
cancer_genes <- read_tsv(file.path(base_dir, "step8_validation/cancer_gene_hits.tsv"), show_col_types = FALSE)

message("All data loaded successfully.")

# --- 3. Define common aesthetics ---------------------------------------------
region_colors <- c(
  "Southwest"  = "#984ea3",
  "South-South" = "#ff7f00",
  "Southeast"  = "#e41a1c",
  "Central"    = "#4daf4a",
  "North"      = "#377eb8",
  "Northeast"  = "#a65628",
  "Other"      = "#999999"
)

region_map <- c(
  "YORUBA" = "Southwest",
  "BINI" = "South-South", "URHOBO" = "South-South", "ESAN" = "South-South",
  "IZON" = "South-South", "IBIBIO" = "South-South", "EFIK" = "South-South",
  "BOKI" = "South-South",
  "IGBO" = "Southeast", "IKWERRE" = "Southeast",
  "ATYAP" = "Central", "HAM" = "Central", "BAJJU" = "Central",
  "NUPE" = "Central", "IGALA" = "Central", "EBIRA" = "Central",
  "MWAHAVUL" = "Central", "NGAS" = "Central", "JUKUN" = "Central",
  "HAUSA" = "North", "FULANI" = "North", "KANURI" = "North",
  "TANGALE" = "Northeast", "TERA" = "Northeast", "BURA-PABIR" = "Northeast",
  "WAJA" = "Northeast", "BOLE" = "Northeast", "TULA" = "Northeast"
)

sub_class_colors <- c(
  "C>A" = "#2EBAED", "C>G" = "#000000", "C>T" = "#DE1C14",
  "T>A" = "#D4C5DD", "T>C" = "#ADCC54", "T>G" = "#F0D0CE"
)

theme_pub <- theme_minimal(base_size = 9) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 10),
    axis.title = element_text(size = 9),
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 7)
  )

# --- 4. Add region column where needed --------------------------------------
ethnic_summary <- ethnic_summary %>%
  mutate(region = region_map[group])

# ==============================================================================
# FIGURE 1: Resource Gap & PON Overview
# Panels: resource comparison), ethnic PON size vs samples),
#         gnomAD overlap pie, overlap by NS
# ==============================================================================
message("Generating Figure 1...")

# Panel A (old 1A): Resource comparison
resources <- tibble(
  resource = c("gnomAD\nv3.1.2", "1000G\n(NYGC)", "HGDP", "AfriPON\n(this study)"),
  african_samples = c(20744, 661, 105, 449),
  nigerian_elgs = c(3, 2, 1, 47),
  is_afripon = c(FALSE, FALSE, FALSE, TRUE)
)

p1a <- ggplot(resources, aes(x = reorder(resource, african_samples), y = african_samples)) +
  geom_col(aes(fill = is_afripon), width = 0.7, show.legend = FALSE) +
  geom_text(aes(label = paste0(nigerian_elgs, " ELGs")), 
            vjust = -0.5, size = 2.8, fontface = "bold") +
  scale_fill_manual(values = c("TRUE" = "#d73027", "FALSE" = "#91bfdb")) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.15))) +
  coord_flip() +
  labs(x = NULL, y = "African-ancestry samples",
       title = "African representation in\ngenomic resources") +
  theme_pub

# Panel B (old 2B): Ethnic PON size vs sample count
p1b <- ggplot(ethnic_summary, aes(x = n_samples, y = n_sites/1e6)) +
  geom_smooth(method = "lm", se = TRUE, color = "grey60", linetype = "dashed", linewidth = 0.5) +
  geom_point(aes(color = region), size = 2.5, stroke = 0.3) +
  geom_text_repel(aes(label = group), size = 2, max.overlaps = 20, segment.size = 0.2) +
  scale_color_manual(values = region_colors, name = "Region") +
  labs(x = "Samples per ELG", y = "PON sites (millions)",
       title = "Ethnic PON size scales with\nsample count") +
  theme_pub +
  theme(legend.position = c(0.75, 0.25), legend.key.size = unit(0.3, "cm"))

# Panel C (old 1B): gnomAD overlap pie
overlap_for_pie <- tibble(
  category = c("In gnomAD", "Unique to\nAfriPON"),
  count = c(20555233, 3182941),
  pct = c(86.6, 13.4)
)

p1c <- ggplot(overlap_for_pie, aes(x = "", y = count, fill = category)) +
  geom_col(width = 1, color = "white") +
  coord_polar(theta = "y") +
  scale_fill_manual(values = c("In gnomAD" = "#91bfdb", "Unique to\nAfriPON" = "#d73027"),
                    name = NULL) +
  geom_text(aes(label = paste0(format(count, big.mark = ","), "\n(", pct, "%)")),
            position = position_stack(vjust = 0.5), size = 2.5) +
  labs(title = "AfriPON sites (n = 23,738,174)") +
  theme_void(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 10, hjust = 0.5),
        legend.position = "bottom", legend.text = element_text(size = 7))

# Panel D (old 1C): Overlap by NS
overlap_ns_long <- overlap_ns %>%
  pivot_longer(cols = c(in_gnomad, unique_to_afripon),
               names_to = "category", values_to = "count") %>%
  mutate(
    category = ifelse(category == "in_gnomad", "In gnomAD", "Unique to AfriPON"),
    NS_bin = factor(NS_bin, levels = c("2", "3-5", "6-10", "11-20", "21-50", "51-100", "101-200", "201-449"))
  )

p1d <- ggplot(overlap_ns_long, aes(x = NS_bin, y = count/1e6, fill = category)) +
  geom_col(position = "dodge", width = 0.7) +
  geom_text(data = overlap_ns, aes(x = NS_bin, y = unique_to_afripon/1e6 + 0.1,
                                   label = paste0(pct_unique, "%"), fill = NULL),
            size = 2.3, color = "#d73027", fontface = "bold") +
  scale_fill_manual(values = c("In gnomAD" = "#91bfdb", "Unique to AfriPON" = "#d73027"),
                    name = NULL) +
  labs(x = "NS bin (sample support)", y = "Sites (millions)",
       title = "gnomAD overlap by variant\nfrequency") +
  theme_pub +
  theme(legend.position = "top", legend.key.size = unit(0.3, "cm"))

# Assemble Figure 1
fig1 <- (p1a | p1b) / (p1c | p1d) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(face = "bold", size = 12))

ggsave(file.path(out_dir, "Figure1_resource_gap_overview.pdf"), fig1, 
       width = 7.2, height = 7, dpi = 300)
message("  Saved: Figure1_resource_gap_overview.pdf")

# ==============================================================================
# FIGURE 2: ELG-Stratified Analysis
# Panels: ELG unique proportion bar, regional boxplot, 
#         unique% vs sample size
# ==============================================================================
message("Generating Figure 2...")

# Panel A (old 3A): ELG unique proportion horizontal bar
elg_sorted <- elg_overlap %>%
  arrange(pct_unique) %>%
  mutate(group = factor(group, levels = group))

p2a <- ggplot(elg_sorted, aes(x = group, y = pct_unique, fill = region)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 13.41, linetype = "dashed", color = "red", linewidth = 0.5) +
  annotate("text", x = 26, y = 13.5, label = "Overall avg\n(13.4%)", 
           color = "red", size = 2.5, hjust = 0) +
  scale_fill_manual(values = region_colors, name = "Geographic\nRegion") +
  coord_flip() +
  labs(x = NULL, y = "% of PON sites unique to AfriPON (not in gnomAD)",
       title = "Novel variant proportion by ethnolinguistic group") +
  theme_pub +
  theme(legend.position = c(0.8, 0.3))

# Panel B (old 3B): Regional boxplot
region_order <- c("Southwest", "South-South", "Southeast", "Central", "North", "Northeast")

elg_for_box <- elg_overlap %>%
  filter(region %in% region_order) %>%
  mutate(region = factor(region, levels = region_order))

p2b <- ggplot(elg_for_box, aes(x = region, y = pct_unique, fill = region)) +
  geom_boxplot(alpha = 0.7, outlier.size = 0.5, show.legend = FALSE) +
  geom_jitter(aes(color = region), width = 0.15, size = 1.5, alpha = 0.7, show.legend = FALSE) +
  scale_fill_manual(values = region_colors) +
  scale_color_manual(values = region_colors) +
  geom_hline(yintercept = 13.41, linetype = "dashed", color = "red", linewidth = 0.5) +
  labs(x = "Geographic Region", y = "% unique to AfriPON",
       title = "Regional variation in novelty") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

# Panel C (old 3C): Unique % vs sample size
cor_test <- cor.test(elg_overlap$n_samples, elg_overlap$pct_unique)

p2c <- ggplot(elg_overlap, aes(x = n_samples, y = pct_unique)) +
  geom_smooth(method = "lm", se = TRUE, color = "grey60", linetype = "dashed", linewidth = 0.5) +
  geom_point(aes(color = region), size = 2.5, stroke = 0.3) +
  scale_color_manual(values = region_colors, name = "Region") +
  annotate("text", x = 5, y = 13.15, 
           label = paste0("r = ", round(cor_test$estimate, 3), "\np < 0.001"),
           size = 2.8, hjust = 0, vjust = 1,
           fontface = "italic") +
  labs(x = "Samples per ELG", y = "% unique to AfriPON",
       title = "Correlation with sample size") +
  theme_pub +
  theme(legend.position = "none")

# Assemble Figure 2
fig2 <- p2a / (p2b | p2c) +
  plot_layout(heights = c(2, 1)) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(face = "bold", size = 12))

ggsave(file.path(out_dir, "Figure2_elg_analysis.pdf"), fig2, 
       width = 7.2, height = 9, dpi = 300)
message("  Saved: Figure2_elg_analysis.pdf")

# ==============================================================================
# FIGURE 3: Clinical Impact (False-Positive Burden)
# Panels:  FP distribution, FP by region, 
#         FP by ELG, ClinVar/cancer gene hits
# ==============================================================================
message("Generating Figure 3...")

# Panel A (old 4A): FP distribution histogram
fp_valid <- fp_per_sample %>% filter(region != "Other")
median_fp <- median(fp_valid$fp_without_afripon)

p3a <- ggplot(fp_valid, aes(x = fp_without_afripon / 1000)) +
  geom_histogram(bins = 40, fill = "#4575b4", color = "black", linewidth = 0.2, alpha = 0.8) +
  geom_vline(xintercept = median_fp / 1000, linetype = "dashed", color = "red", linewidth = 1) +
  annotate("text", x = median_fp/1000 + 2, y = Inf, vjust = 2,
           label = paste0("Median:\n", format(round(median_fp), big.mark = ",")),
           color = "red", size = 2.8) +
  labs(x = "False positives prevented by AfriPON (thousands)", 
       y = "Number of samples",
       title = "Per-patient false-positive burden\nwithout AfriPON") +
  theme_pub

# Panel B (old 4B): FP by region (strip chart with median bars)
fp_region_plot <- fp_valid %>%
  mutate(region = factor(region, levels = region_order))

p3b <- ggplot(fp_region_plot, aes(x = region, y = fp_without_afripon / 1000)) +
  geom_jitter(aes(color = region), width = 0.2, size = 0.8, alpha = 0.5, show.legend = FALSE) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.6, color = "black") +
  scale_color_manual(values = region_colors) +
  labs(x = "Geographic Region", y = "False positives (thousands)",
       title = "Regional disparity in\nfalse-positive burden") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

# Panel C (old 4C): FP by ELG (for groups with n>=5)
fp_elg_plot <- fp_by_elg %>%
  filter(n_samples >= 5, region != "Other") %>%
  arrange(median_fp) %>%
  mutate(ancestry = factor(ancestry, levels = ancestry))

p3c <- ggplot(fp_elg_plot, aes(x = ancestry, y = median_fp / 1000, fill = region)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = region_colors, name = "Region") +
  coord_flip() +
  labs(x = NULL, y = "Median FPs per patient (thousands)",
       title = "FP burden by ELG") +
  theme_pub +
  theme(legend.position = c(0.8, 0.3), legend.key.size = unit(0.3, "cm"))

# Panel D (old 4D): Clinical impact bar chart
clinical_data <- tibble(
  category = c("ClinVar\nPathogenic", "Cancer Gene\n(CDS)", "Cancer Gene\n(any region)"),
  count = c(35, 139, 410)
) %>%
  mutate(category = factor(category, levels = category))

p3d <- ggplot(clinical_data, aes(x = category, y = count, fill = category)) +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_text(aes(label = count), vjust = -0.5, size = 3, fontface = "bold") +
  scale_fill_manual(values = c("#d73027", "#fc8d59", "#fee090")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "AfriPON-unique sites",
       title = "Clinically relevant variants\nmisclassifiable without AfriPON") +
  theme_pub

# Assemble Figure 3
fig3 <- (p3a | p3b) / (p3c | p3d) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(face = "bold", size = 12))

ggsave(file.path(out_dir, "Figure3_clinical_impact.pdf"), fig3, 
       width = 7.2, height = 8, dpi = 300)
message("  Saved: Figure3_clinical_impact.pdf")

# ==============================================================================
# FIGURE 4: PON Characterization
# Panels: NS distribution, functional annotation, 
#         cancer gene hits
# ==============================================================================
message("Generating Figure 4...")

# Panel A (old 2A): NS distribution
ns_bins_plot <- ns_bins %>%
  mutate(NS_category = factor(NS_category, 
                              levels = c("2", "3-5", "6-10", "11-20", "21-50", "51-100", "101-200", "201-449")))

p4a <- ggplot(ns_bins_plot, aes(x = NS_category, y = n_sites / 1e6)) +
  geom_col(fill = "#4575b4", width = 0.7) +
  geom_text(aes(label = paste0(pct, "%")), vjust = -0.5, size = 2.5) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = "Number of supporting samples (NS)", y = "PON sites (millions)",
       title = "Site frequency spectrum in AfriPON") +
  annotate("label", x = 7, y = 3.5, 
           label = "27.7% of sites seen in\n≤5 samples (highest FP risk)",
           size = 2.5, fill = "lightyellow") +
  theme_pub

# Panel B (old 2C): Functional annotation
func_coding <- tibble(
  category = c("CDS\n(coding)", "Exon\n(UTR)", "Intronic"),
  count = c(16805, 83858, 100663 - 16805 - 83858)
) %>%
  mutate(category = factor(category, levels = category))

p4b <- ggplot(func_coding, aes(x = category, y = count / 1000, fill = category)) +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_text(aes(label = format(count, big.mark = ",")), vjust = -0.5, size = 2.5) +
  scale_fill_manual(values = c("#d73027", "#fc8d59", "#fee090")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "Sites (thousands)",
       title = "AfriPON-unique sites in\ngene regions") +
  annotate("label", x = 2.5, y = 80, 
           label = "3.08M (96.8%)\nare intergenic\n(not shown)",
           size = 2.3, fill = "lightyellow") +
  theme_pub

# Panel C (old 2D): Cancer gene hits (top 15)
top_genes <- cancer_genes %>%
  slice_head(n = 15) %>%
  arrange(n_unique_sites) %>%
  mutate(gene = factor(gene, levels = gene))

p4c <- ggplot(top_genes, aes(x = gene, y = n_unique_sites)) +
  geom_col(fill = "#d73027", width = 0.7) +
  coord_flip() +
  labs(x = NULL, y = "AfriPON-unique sites in gene",
       title = "Cancer genes with AfriPON-\nunique coding variants") +
  annotate("label", x = 3, y = 12, 
           label = "139 total coding variants\nin cancer genes",
           size = 2.3, fill = "wheat") +
  theme_pub

# Assemble Figure 4
fig4 <- p4a / (p4b | p4c) +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(face = "bold", size = 12))

ggsave(file.path(out_dir, "Figure4_pon_characterization.pdf"), fig4, 
       width = 7.2, height = 7, dpi = 300)
message("  Saved: Figure4_pon_characterization.pdf")

# ==============================================================================
# FIGURE 5: Validation & Signature Safety
# Panels: trinucleotide spectrum, substitution class comparison,
#         LOO validation, rarefaction curve
# ==============================================================================
message("Generating Figure 5...")

# Panel A (old 5A): 96-channel trinucleotide spectrum
trinuc_plot <- trinuc %>%
  mutate(
    sub_class = str_sub(channel, 3, 5),
    index = row_number()
  )

p5a <- ggplot(trinuc_plot, aes(x = index, y = proportion, fill = sub_class)) +
  geom_col(width = 0.8) +
  scale_fill_manual(values = sub_class_colors, name = "Substitution") +
  scale_x_continuous(breaks = seq(8, 88, 16), 
                     labels = c("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")) +
  annotate("label", x = 80, y = max(trinuc_plot$proportion) * 0.9,
           label = paste0("Cosine sim. to SBS88: 0.375\n(low → safe for somatic calling)"),
           size = 2.3, fill = "lightyellow", hjust = 1) +
  labs(x = "96 trinucleotide channels", y = "Proportion",
       title = "Mutational spectrum of AfriPON-unique sites: germline profile (C>T at CpG dominant)") +
  theme_pub +
  theme(legend.position = "top", legend.key.size = unit(0.3, "cm"))

# Panel B (old 5B): Substitution class comparison
sub_classes <- c("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")

our_data <- sbs88 %>%
  filter(str_detect(metric, "^substitution_")) %>%
  mutate(sub_class = str_remove(metric, "substitution_"),
         source = "AfriPON-unique") %>%
  select(sub_class, value, source)

sbs1_data <- tibble(
  sub_class = sub_classes,
  value = c(0.02, 0.01, 0.85, 0.03, 0.06, 0.03),
  source = "SBS1 (germline)"
)

sbs88_data <- tibble(
  sub_class = sub_classes,
  value = c(0.05, 0.02, 0.10, 0.15, 0.55, 0.13),
  source = "SBS88 (colibactin)"
)

compare_data <- bind_rows(our_data, sbs1_data, sbs88_data) %>%
  mutate(
    sub_class = factor(sub_class, levels = sub_classes),
    source = factor(source, levels = c("AfriPON-unique", "SBS1 (germline)", "SBS88 (colibactin)"))
  )

p5b <- ggplot(compare_data, aes(x = sub_class, y = value, fill = source)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  scale_fill_manual(values = c("AfriPON-unique" = "#4575b4", 
                               "SBS1 (germline)" = "#91bfdb",
                               "SBS88 (colibactin)" = "#d73027"),
                    name = NULL) +
  labs(x = "Substitution class", y = "Proportion",
       title = "AfriPON resembles germline,\nnot SBS88") +
  theme_pub +
  theme(legend.position = "top", legend.key.size = unit(0.3, "cm"),
        legend.text = element_text(size = 6))

# Panel C (old 5C): LOO validation
loo_plot <- loo_data %>%
  arrange(pct_retained) %>%
  mutate(label = paste0(elg, " (n=", n_samples, ")"),
         label = factor(label, levels = label))

p5c <- ggplot(loo_plot, aes(x = label, y = pct_retained)) +
  geom_col(fill = "#4575b4", width = 0.7) +
  geom_hline(yintercept = 50, linetype = "dashed", color = "red", linewidth = 0.5) +
  coord_flip() +
  labs(x = NULL, y = "% sites guaranteed retained\nafter ELG removal",
       title = "Leave-one-ELG-out\nrobustness") +
  theme_pub +
  theme(axis.text.y = element_text(size = 6))

# Panel D (old 1D): Rarefaction curve
rare_plot <- rarefaction %>%
  mutate(category = ifelse(subsample_size <= 449, "Observed", "Extrapolated"))

p5d <- ggplot(rare_plot, aes(x = subsample_size, y = expected_sites / 1e6)) +
  geom_line(data = filter(rare_plot, category == "Observed"), 
            color = "#4575b4", linewidth = 1) +
  geom_point(data = filter(rare_plot, category == "Observed"), 
             color = "#4575b4", size = 2) +
  geom_line(data = filter(rare_plot, category == "Extrapolated"), 
            color = "#d73027", linewidth = 0.8, linetype = "dashed") +
  geom_point(data = filter(rare_plot, category == "Extrapolated"), 
             color = "#d73027", size = 2, shape = 17) +
  geom_vline(xintercept = 449, linetype = "dotted", color = "darkgreen", linewidth = 0.8) +
  annotate("text", x = 500, y = 15, label = "This study\n(n=449)", 
           color = "darkgreen", size = 2.5, hjust = 0) +
  labs(x = "Number of samples", y = "Expected PON sites (millions)",
       title = "PON site accumulation\n(rarefaction)") +
  theme_pub

# Assemble Figure 5
fig5 <- p5a / (p5b | p5c | p5d) +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(face = "bold", size = 12))

ggsave(file.path(out_dir, "Figure5_validation_safety.pdf"), fig5, 
       width = 7.2, height = 8, dpi = 300)
message("  Saved: Figure5_validation_safety.pdf")

# ==============================================================================
# SUPPLEMENTARY FIGURE S1: Detailed Chromosome Distribution
# ==============================================================================
message("Generating Figure S1...")

# Fix column interpretation from chr_data
# Based on the actual data: CHROM, n_sites, n_snps, n_indels, median_NS
# But n_indels column has values like 20.0 (which is actually median_NS)
# and median_NS column has values like 194811 (which is actually n_indels)
chr_fixed <- chr_data %>%
  rename(actual_median_ns = n_indels, actual_indels = median_NS) %>%
  mutate(
    actual_indels = as.integer(actual_indels),
    actual_median_ns = as.numeric(actual_median_ns),
    n_snps = as.integer(n_snps),
    n_sites = as.integer(n_sites)
  ) %>%
  filter(str_detect(CHROM, "^chr[0-9]+$")) %>%
  mutate(chr_num = as.integer(str_remove(CHROM, "chr"))) %>%
  arrange(chr_num)

# Panel A: Sites by chromosome
chr_long <- chr_fixed %>%
  select(CHROM, chr_num, SNPs = n_snps, Indels = actual_indels) %>%
  pivot_longer(cols = c(SNPs, Indels), names_to = "type", values_to = "count")

ps1a <- ggplot(chr_long, aes(x = reorder(CHROM, chr_num), y = count, fill = type)) +
  geom_col() +
  scale_fill_manual(values = c("SNPs" = "#4575b4", "Indels" = "#d73027"), name = "Type") +
  scale_y_continuous(labels = label_comma()) +
  labs(x = "Chromosome", y = "Number of PON sites",
       title = "A. AfriPON sites by chromosome (SNPs + Indels)") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Panel B: Median NS by chromosome
ps1b <- ggplot(chr_fixed, aes(x = reorder(CHROM, chr_num), y = actual_median_ns)) +
  geom_col(fill = "#4daf4a") +
  geom_hline(yintercept = 20, linetype = "dashed", color = "red") +
  labs(x = "Chromosome", y = "Median NS",
       title = "B. Median number of supporting samples by chromosome") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

fig_s1 <- ps1a / ps1b +
  plot_layout(heights = c(1, 0.7))

ggsave(file.path(out_dir, "FigureS1_chromosome_distribution.pdf"), fig_s1, 
       width = 10, height = 8, dpi = 300)
message("  Saved: FigureS1_chromosome_distribution.pdf")

# ==============================================================================
# SUPPLEMENTARY FIGURE S2: ELG x NS Heatmap
# ==============================================================================
message("Generating Figure S2...")

# Prepare heatmap data
elg_ns_heatmap <- elg_ns_data %>%
  filter(total_sites > 0) %>%
  mutate(
    NS_bin = factor(NS_bin, levels = c("2", "3-5", "6-10", "11-20", "21-50", "51-100", "101-200", "201-449")),
    region_order = match(region, c("Southwest", "South-South", "Southeast", "Central", "North", "Northeast"))
  ) %>%
  arrange(region_order, group) %>%
  mutate(group = factor(group, levels = unique(group)))

ps2 <- ggplot(elg_ns_heatmap, aes(x = NS_bin, y = group, fill = pct_unique)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = round(pct_unique, 1)), size = 2.2) +
  scale_fill_gradient(low = "#fee8c8", high = "#e34a33", 
                      name = "% unique\nto AfriPON", na.value = "grey90") +
  labs(x = "NS bin (number of supporting samples in ethnic PON)", 
       y = "Ethnolinguistic Group",
       title = "Percentage of sites unique to AfriPON by ELG and variant frequency") +
  theme_minimal(base_size = 9) +
  theme(panel.grid = element_blank(),
        axis.text.y = element_text(size = 7))

ggsave(file.path(out_dir, "FigureS2_elg_ns_heatmap.pdf"), ps2, 
       width = 8, height = 9, dpi = 300)
message("  Saved: FigureS2_elg_ns_heatmap.pdf")

# ==============================================================================
# COMPLETE
# ==============================================================================
message("\n", paste(rep("=", 60), collapse = ""))
message("All figures generated successfully!")
message(paste(rep("=", 60), collapse = ""))
message("\nOutput directory: ", out_dir)
message("\nFiles:")
message("  Figure1_resource_gap_overview.pdf")
message("  Figure2_elg_analysis.pdf")
message("  Figure3_clinical_impact.pdf")
message("  Figure4_pon_characterization.pdf")
message("  Figure5_validation_safety.pdf")
message("  FigureS1_chromosome_distribution.pdf")
message("  FigureS2_elg_ns_heatmap.pdf")