# ==============================================================================
# AfriPON — Step 10: Re-annotate Regions and Make Supplementary Tables
# ==============================================================================
#
# Purpose:
#   1. Apply corrected geographic region annotations to all TSV files
#   2. Overwrite the original TSVs with corrected regions
#   3. Generate Supplementary Tables (Excel) in figure order
#
# Corrected Region Assignments:
#   North-West:    Hausa, Fulani, Bajju, Atyap, Ham
#   North-East:    Kanuri, Bura-Pabir, Tera, Tula, Tangale, Waja, Ngas, Bole, Jukun
#   North-Central: Nupe, Ebira, Igala, Mwahavul
#   South-West:    Yoruba
#   South-East:    Igbo
#   South-South:   Efik, Ibibio, Urhobo, Esan, Bini, Izon, Ikwerre, Boki
# ==============================================================================

# --- 0. Load packages ---------------------------------------------------------
if (!require("pacman")) install.packages("pacman")
pacman::p_load(tidyverse, openxlsx)

# --- 1. Set paths -------------------------------------------------------------
base_dir <- "~/Documents/afripon_project/results"
out_dir  <- file.path(base_dir, "supplementary")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# --- 2. Define the CORRECTED region map ---------------------------------------
region_map <- c(
  # North-West
  "HAUSA"      = "North-West",
  "FULANI"     = "North-West",
  "BAJJU"      = "North-West",
  "ATYAP"      = "North-West",
  "HAM"        = "North-West",
  # North-East
  "KANURI"     = "North-East",
  "BURA-PABIR" = "North-East",
  "TERA"       = "North-East",
  "TULA"       = "North-East",
  "TANGALE"    = "North-East",
  "WAJA"       = "North-East",
  "NGAS"       = "North-East",
  "BOLE"       = "North-East",
  "JUKUN"      = "North-East",
  # North-Central (Middle Belt)
  "NUPE"       = "North-Central",
  "EBIRA"      = "North-Central",
  "IGALA"      = "North-Central",
  "MWAHAVUL"   = "North-Central",
  # South-West
  "YORUBA"     = "South-West",
  # South-East
  "IGBO"       = "South-East",
  # South-South (Niger Delta)
  "EFIK"       = "South-South",
  "IBIBIO"     = "South-South",
  "URHOBO"     = "South-South",
  "ESAN"       = "South-South",
  "BINI"       = "South-South",
  "IZON"       = "South-South",
  "IKWERRE"    = "South-South",
  "BOKI"       = "South-South"
)

# Helper function to map group/ancestry to region
assign_region <- function(group_col) {
  region_map[group_col] %>% replace_na("Other")
}

message("=== Step 10: Re-annotate Regions ===\n")

# ==============================================================================
# 3. Re-annotate each TSV file that contains a "region" column
# ==============================================================================

# --- 3a. Step 6: elg_gnomad_overlap.tsv ---------------------------------------
message("Re-annotating: step6_elg_overlap/elg_gnomad_overlap.tsv")
f <- file.path(base_dir, "step6_elg_overlap/elg_gnomad_overlap.tsv")
df <- read_tsv(f, show_col_types = FALSE)
df$region <- assign_region(df$group)
write_tsv(df, f)
message("  Done. Regions updated for ", nrow(df), " rows.")

# --- 3b. Step 6: elg_unique_sites_by_NS.tsv ----------------------------------
message("Re-annotating: step6_elg_overlap/elg_unique_sites_by_NS.tsv")
f <- file.path(base_dir, "step6_elg_overlap/elg_unique_sites_by_NS.tsv")
df <- read_tsv(f, show_col_types = FALSE)
df$region <- assign_region(df$group)
write_tsv(df, f)
message("  Done. Regions updated for ", nrow(df), " rows.")

# --- 3c. Step 7: per_sample_fp_burden.tsv -------------------------------------
message("Re-annotating: step7_simulation_signatures/per_sample_fp_burden.tsv")
f <- file.path(base_dir, "step7_simulation_signatures/per_sample_fp_burden.tsv")
df <- read_tsv(f, show_col_types = FALSE)
df$region <- assign_region(df$ancestry)
write_tsv(df, f)
message("  Done. Regions updated for ", nrow(df), " rows.")

# --- 3d. Step 7: fp_burden_by_elg.tsv -----------------------------------------
message("Re-annotating: step7_simulation_signatures/fp_burden_by_elg.tsv")
f <- file.path(base_dir, "step7_simulation_signatures/fp_burden_by_elg.tsv")
df <- read_tsv(f, show_col_types = FALSE)
df$region <- assign_region(df$ancestry)
write_tsv(df, f)
message("  Done. Regions updated for ", nrow(df), " rows.")

# --- 3e. Step 7: fp_burden_by_region.tsv (REBUILD from per_sample) ------------
message("Rebuilding: step7_simulation_signatures/fp_burden_by_region.tsv")
per_sample <- read_tsv(
  file.path(base_dir, "step7_simulation_signatures/per_sample_fp_burden.tsv"),
  show_col_types = FALSE
)

fp_by_region_new <- per_sample %>%
  filter(region != "Other") %>%
  group_by(region) %>%
  summarise(
    n_samples = n(),
    median_fp = median(fp_without_afripon),
    mean_fp   = round(mean(fp_without_afripon)),
    std_fp    = round(sd(fp_without_afripon)),
    .groups   = "drop"
  ) %>%
  arrange(factor(region, levels = c("South-West", "South-South", "South-East",
                                    "North-Central", "North-West", "North-East")))

write_tsv(fp_by_region_new, 
          file.path(base_dir, "step7_simulation_signatures/fp_burden_by_region.tsv"))
message("  Done. New fp_burden_by_region.tsv written with ", nrow(fp_by_region_new), " regions.")

# ==============================================================================
# 4. Verify: Print the new region summaries
# ==============================================================================
message("\n=== Verification: New Region Assignments ===\n")

elg_overlap <- read_tsv(
  file.path(base_dir, "step6_elg_overlap/elg_gnomad_overlap.tsv"),
  show_col_types = FALSE
)

message("ELG by Region:")
elg_overlap %>%
  group_by(region) %>%
  summarise(
    n_elgs = n(),
    groups = paste(group, collapse = ", "),
    .groups = "drop"
  ) %>%
  arrange(region) %>%
  print(n = 10)

message("\nFP Burden by New Regions:")
print(fp_by_region_new)

# ==============================================================================
# 5. Regenerate Supplementary Tables (Excel) — Ordered by Figures
# ==============================================================================
message("\n=== Generating Supplementary Tables (Excel) ===\n")

# Reload all data with corrected annotations
main_summary   <- read_tsv(file.path(base_dir, "step4_characterization/main_pon_summary.tsv"), show_col_types = FALSE)
ns_bins        <- read_tsv(file.path(base_dir, "step4_characterization/main_pon_NS_bins.tsv"), show_col_types = FALSE)
chr_data       <- read_tsv(file.path(base_dir, "step4_characterization/main_pon_by_chromosome.tsv"), show_col_types = FALSE)
ethnic_summary <- read_tsv(file.path(base_dir, "step4_characterization/ethnic_pon_summary.tsv"), show_col_types = FALSE)

overlap_summary <- read_tsv(file.path(base_dir, "step5_gnomad_overlap/overlap_summary.tsv"), show_col_types = FALSE)
overlap_ns      <- read_tsv(file.path(base_dir, "step5_gnomad_overlap/overlap_by_NS.tsv"), show_col_types = FALSE)

elg_overlap  <- read_tsv(file.path(base_dir, "step6_elg_overlap/elg_gnomad_overlap.tsv"), show_col_types = FALSE)
elg_ns_data  <- read_tsv(file.path(base_dir, "step6_elg_overlap/elg_unique_sites_by_NS.tsv"), show_col_types = FALSE)

fp_per_sample <- read_tsv(file.path(base_dir, "step7_simulation_signatures/per_sample_fp_burden.tsv"), show_col_types = FALSE)
fp_by_elg     <- read_tsv(file.path(base_dir, "step7_simulation_signatures/fp_burden_by_elg.tsv"), show_col_types = FALSE)
fp_by_region  <- read_tsv(file.path(base_dir, "step7_simulation_signatures/fp_burden_by_region.tsv"), show_col_types = FALSE)
trinuc        <- read_tsv(file.path(base_dir, "step7_simulation_signatures/trinucleotide_context_counts.tsv"), show_col_types = FALSE)
sbs88         <- read_tsv(file.path(base_dir, "step7_simulation_signatures/sbs88_overlap_analysis.tsv"), show_col_types = FALSE)

rarefaction  <- read_tsv(file.path(base_dir, "step8_validation/rarefaction_curve.tsv"), show_col_types = FALSE)
loo_data     <- read_tsv(file.path(base_dir, "step8_validation/loo_elg_validation.tsv"), show_col_types = FALSE)
func_annot   <- read_tsv(file.path(base_dir, "step8_validation/functional_annotation_summary.tsv"), show_col_types = FALSE)
cancer_genes <- read_tsv(file.path(base_dir, "step8_validation/cancer_gene_hits.tsv"), show_col_types = FALSE)
clinvar_hits <- read_tsv(file.path(base_dir, "step8_validation/clinvar_hits.tsv"), show_col_types = FALSE)

# Load metadata
metadata <- read_tsv("~/Documents/afripon_project/data/EGA_n449_subject_metadata.tsv", show_col_types = FALSE)

# Add region to ethnic_summary
ethnic_summary$region <- assign_region(ethnic_summary$group)

# Add region to loo_data
loo_data$region <- assign_region(loo_data$elg)

# --- Create Excel Workbook ---
wb <- createWorkbook()

# ---- FIGURE 1 related tables ----
# Table S1: Resource comparison (Figure 1A)
addWorksheet(wb, "S1_Resource_Comparison")
s1 <- tibble(
  Resource = c("gnomAD v3.1.2", "1000 Genomes (NYGC)", "HGDP", 
               "TOPMed", "UK Biobank (WGS)", "AfriPON (this study)"),
  Total_Samples = c(76156, 2504, 929, 97691, 500000, 449),
  African_Ancestry_Samples = c(20744, 661, 105, NA, 8000, 449),
  African_Proportion = c("27.2%", "26.4%", "11.3%", "~20%", "1.6%", "100%"),
  Nigerian_ELGs_Represented = c(3, 2, 1, NA, NA, 47),
  Access = c("Open", "Open", "Open", "Controlled", "Controlled", "Open"),
  Notes = c(
    "AFR includes African-American; YRI, ESN + admixed",
    "ESN and YRI only from Nigeria",
    "Yoruba only from Nigeria",
    "Includes African Americans; limited access",
    "Array + limited WGS; mostly diaspora",
    "47 unique ELGs from Nigeria; this study"
  )
)
writeData(wb, "S1_Resource_Comparison", s1)
message("  S1: Resource comparison")

# Table S2: Main PON summary (Figure 1B, 1C)
addWorksheet(wb, "S2_Main_PON_Summary")
s2 <- tibble(
  Metric = c("Total samples", "Ethnolinguistic groups", "ELG-specific sub-PONs",
             "Sequencing platform", "Target coverage", "Reference genome",
             "Total PON sites", "SNPs", "Indels", "% SNPs", "% Indels",
             "Minimum NS", "Median NS", "Mean NS", "Maximum NS",
             "Sites in gnomAD", "Sites unique to AfriPON", "% unique to AfriPON"),
  Value = c("449", "47", "28", "Illumina NovaSeq 6000", "30x (min 20x)", "GRCh38",
            "23,738,174", "21,326,607", "2,411,567", "89.8", "10.2",
            "2", "20", "80.2", "449",
            "20,555,233", "3,182,941", "13.41%")
)
writeData(wb, "S2_Main_PON_Summary", s2)
message("  S2: Main PON summary")

# Table S3: gnomAD overlap by NS (Figure 1D)
addWorksheet(wb, "S3_gnomAD_Overlap_by_NS")
s3 <- overlap_ns %>%
  mutate(
    interpretation = case_when(
      NS_bin == "2" ~ "Rarest sites (20.9% unique) — highest FP risk",
      NS_bin == "3-5" ~ "13.1% unique",
      NS_bin == "6-10" ~ "11.2% unique — lowest bin",
      NS_bin == "11-20" ~ "11.3% unique",
      NS_bin == "21-50" ~ "11.8% unique",
      NS_bin == "51-100" ~ "12.5% unique",
      NS_bin == "101-200" ~ "13.1% unique",
      NS_bin == "201-449" ~ "Common African variants missing from gnomAD (13.2%)",
      TRUE ~ ""
    )
  )
writeData(wb, "S3_gnomAD_Overlap_by_NS", s3)
message("  S3: gnomAD overlap by NS")

# Table S4: Ethnic PON summary (Figure 1B)
addWorksheet(wb, "S4_Ethnic_PON_Summary")
s4 <- ethnic_summary %>%
  select(group, region, n_samples, n_sites, sites_per_sample, pct_snp, median_NS, mean_NS) %>%
  rename(
    ethnolinguistic_group = group,
    geographic_region = region,
    total_pon_sites = n_sites
  ) %>%
  arrange(geographic_region, desc(n_samples))
writeData(wb, "S4_Ethnic_PON_Summary", s4)
message("  S4: Ethnic PON summary")

# ---- FIGURE 2 related tables ----
# Table S5: ELG gnomAD overlap (Figure 2A, 2B, 2C)
addWorksheet(wb, "S5_ELG_gnomAD_Overlap")
s5 <- elg_overlap %>%
  arrange(desc(pct_unique))
writeData(wb, "S5_ELG_gnomAD_Overlap", s5)
message("  S5: ELG gnomAD overlap")

# Table S6: ELG unique sites by NS (Figure S2 heatmap)
addWorksheet(wb, "S6_ELG_Unique_by_NS")
s6 <- elg_ns_data %>%
  filter(total_sites > 0) %>%
  arrange(region, group, NS_bin)
writeData(wb, "S6_ELG_Unique_by_NS", s6)
message("  S6: ELG unique by NS")

# ---- FIGURE 3 related tables ----
# Table S7: FP burden by region (Figure 3A, 3B)
addWorksheet(wb, "S7_FP_Burden_by_Region")
s7 <- fp_by_region %>%
  mutate(
    interpretation = case_when(
      region == "South-West" ~ "Yoruba — partially represented in gnomAD (YRI)",
      region == "South-South" ~ "Includes Ibibio, Bini, Efik, Izon, etc.",
      region == "South-East" ~ "Igbo — partially represented in gnomAD (nearby ESN)",
      region == "North-Central" ~ "Nupe, Ebira, Igala, Mwahavul — poorly represented",
      region == "North-West" ~ "Hausa, Fulani, Atyap, Ham, Bajju",
      region == "North-East" ~ "Tangale, Tera, Kanuri, Bura-Pabir — NOT in any database",
      TRUE ~ ""
    )
  )
writeData(wb, "S7_FP_Burden_by_Region", s7)
message("  S7: FP burden by region")

# Table S8: FP burden by ELG (Figure 3C)
addWorksheet(wb, "S8_FP_Burden_by_ELG")
s8 <- fp_by_elg %>%
  filter(region != "Other") %>%
  arrange(region, desc(median_fp))
writeData(wb, "S8_FP_Burden_by_ELG", s8)
message("  S8: FP burden by ELG")

# Table S9: ClinVar and cancer gene hits (Figure 3D)
addWorksheet(wb, "S9_Clinical_Variants")
s9_header <- tibble(
  category = c("ClinVar pathogenic/likely pathogenic", "Cancer gene CDS variants", 
               "Cancer gene (any region)"),
  count = c(35, 139, 410),
  description = c(
    "Known disease-causing germline variants misclassifiable as somatic",
    "Variants in coding regions of 76 established cancer genes",
    "Any variant overlapping cancer gene body"
  )
)
writeData(wb, "S9_Clinical_Variants", s9_header, startRow = 1)
# Add cancer gene details below
writeData(wb, "S9_Clinical_Variants", cancer_genes %>% rename(gene_symbol = gene), 
          startRow = 6, startCol = 1)
message("  S9: Clinical variants")

# ---- FIGURE 4 related tables ----
# Table S10: NS distribution (Figure 4A)
addWorksheet(wb, "S10_NS_Distribution")
s10 <- ns_bins %>%
  rename(NS_bin = NS_category) %>%
  mutate(
    cumulative_pct = cumsum(pct),
    description = case_when(
      NS_bin == "2" ~ "Seen in exactly 2 samples (rarest, highest FP risk)",
      NS_bin == "3-5" ~ "Seen in 3-5 samples",
      NS_bin == "6-10" ~ "Seen in 6-10 samples",
      NS_bin == "11-20" ~ "Seen in 11-20 samples",
      NS_bin == "21-50" ~ "Seen in 21-50 samples",
      NS_bin == "51-100" ~ "Seen in 51-100 samples",
      NS_bin == "101-200" ~ "Seen in 101-200 samples",
      NS_bin == "201-449" ~ "Seen in 201-449 samples (most common)",
      TRUE ~ ""
    )
  )
writeData(wb, "S10_NS_Distribution", s10)
message("  S10: NS distribution")

# Table S11: Functional annotation (Figure 4B)
addWorksheet(wb, "S11_Functional_Annotation")
s11 <- func_annot %>%
  mutate(
    description = case_when(
      category == "total_unique_sites" ~ "Total AfriPON-unique sites analyzed",
      category == "in_cds" ~ "In protein-coding sequence (CDS)",
      category == "in_exon_non_cds" ~ "In exon but not CDS (UTR regions)",
      category == "in_gene_body" ~ "In gene body (intronic + exonic)",
      category == "intergenic" ~ "Not in any annotated gene region",
      category == "in_clinvar_pathogenic" ~ "Matches ClinVar pathogenic/likely pathogenic",
      category == "in_cancer_gene_cds" ~ "In CDS of cancer predisposition gene",
      category == "in_cancer_gene_any" ~ "In any region of cancer predisposition gene",
      TRUE ~ ""
    )
  )
writeData(wb, "S11_Functional_Annotation", s11)
message("  S11: Functional annotation")

# Table S12: Cancer gene hits detail (Figure 4C)
addWorksheet(wb, "S12_Cancer_Gene_Hits")
s12 <- cancer_genes %>%
  rename(gene_symbol = gene, n_afripon_unique_sites = n_unique_sites) %>%
  mutate(
    clinical_relevance = case_when(
      gene_symbol %in% c("BRCA1", "BRCA2", "TP53", "APC", "MLH1", "MSH2", "MSH6",
                         "PMS2", "MUTYH", "RB1", "RET", "VHL", "MEN1", "PTEN",
                         "STK11", "CDH1", "BMPR1A", "SMAD4", "NF2", "TSC1", "TSC2",
                         "SDHB", "SDHC", "SDHD") ~ "ACMG SF v3.1 gene",
      gene_symbol %in% c("ATM", "CHEK2", "PALB2", "RAD51C", "RAD51D", "NBN",
                         "BRIP1") ~ "High/moderate penetrance cancer gene",
      TRUE ~ "Cancer Gene Census / other"
    )
  )
writeData(wb, "S12_Cancer_Gene_Hits", s12)
message("  S12: Cancer gene hits")

# ---- FIGURE 5 related tables ----
# Table S13: Trinucleotide context (Figure 5A)
addWorksheet(wb, "S13_Trinucleotide_Counts")
s13 <- trinuc %>%
  mutate(substitution_class = str_sub(channel, 3, 5))
writeData(wb, "S13_Trinucleotide_Counts", s13)
message("  S13: Trinucleotide counts")

# Table S14: SBS88 analysis (Figure 5B)
addWorksheet(wb, "S14_SBS88_Analysis")
s14 <- sbs88 %>%
  mutate(
    interpretation = case_when(
      metric == "cosine_similarity_sbs88" ~ "Low (0.375): AfriPON does NOT resemble colibactin signature",
      metric == "total_snvs_analyzed" ~ "Number of SNVs sampled for context analysis",
      str_detect(metric, "substitution_C>T") ~ "Dominant — consistent with germline CpG deamination (SBS1/5)",
      str_detect(metric, "substitution_T>C") ~ "Second — but much lower than SBS88's 55%",
      TRUE ~ ""
    )
  )
writeData(wb, "S14_SBS88_Analysis", s14)
message("  S14: SBS88 analysis")

# Table S15: LOO validation (Figure 5C)
addWorksheet(wb, "S15_LOO_Validation")
s15 <- loo_data %>%
  arrange(desc(pct_retained))
writeData(wb, "S15_LOO_Validation", s15)
message("  S15: LOO validation")

# Table S16: Rarefaction curve (Figure 5D)
addWorksheet(wb, "S16_Rarefaction_Curve")
s16 <- rarefaction %>%
  mutate(category = ifelse(subsample_size <= 449, "Observed", "Extrapolated"))
writeData(wb, "S16_Rarefaction_Curve", s16)
message("  S16: Rarefaction curve")

# ---- SUPPLEMENTARY FIGURE related tables ----
# Table S17: Sites by chromosome (Figure S1)
addWorksheet(wb, "S17_Sites_by_Chromosome")
s17 <- chr_data %>%
  mutate(n_indels_calc = n_sites - n_snps)
writeData(wb, "S17_Sites_by_Chromosome", s17)
message("  S17: Sites by chromosome")

# Table S18: ELG unique by NS — full (Figure S2)
addWorksheet(wb, "S18_ELG_NS_Heatmap_Data")
# Already saved as S6, but duplicate for Figure S2 reference
writeData(wb, "S18_ELG_NS_Heatmap_Data", s6)
message("  S18: ELG NS heatmap data (same as S6)")

# Table S19: Per-sample FP burden — all 449 (comprehensive)
addWorksheet(wb, "S19_Per_Sample_FP_All")
s19 <- fp_per_sample %>%
  arrange(desc(fp_without_afripon))
writeData(wb, "S19_Per_Sample_FP_All", s19)
message("  S19: Per-sample FP (all 449)")

# Table S20: ClinVar pathogenic variants (detail)
addWorksheet(wb, "S20_ClinVar_Pathogenic")
s20 <- clinvar_hits %>%
  mutate(
    significance = "Pathogenic/Likely pathogenic",
    note = "Germline variant in AfriPON; would be false-positive somatic without AfriPON"
  )
writeData(wb, "S20_ClinVar_Pathogenic", s20)
message("  S20: ClinVar pathogenic hits")

# Table S21: Sample metadata
addWorksheet(wb, "S21_Sample_Metadata")
s21 <- metadata %>%
  mutate(geographic_region = assign_region(ancestry)) %>%
  arrange(geographic_region, ancestry) %>%
  rename(
    sample_id = subject_id,
    ethnolinguistic_group = ancestry,
    sequencing_center = source
  )
writeData(wb, "S21_Sample_Metadata", s21)
message("  S21: Sample metadata")

# --- Save Excel file ---
excel_path <- file.path(out_dir, "Supplementary_Tables.xlsx")
saveWorkbook(wb, excel_path, overwrite = TRUE)
message("\n=== Excel file saved: ", excel_path, " ===")

# ==============================================================================
# 6. Print table-to-figure mapping
# ==============================================================================
message("\n=== Supplementary Table → Figure Mapping ===\n")

mapping <- tibble(
  Sheet = paste0("S", 1:21),
  Title = c(
    "Resource Comparison",
    "Main PON Summary",
    "gnomAD Overlap by NS",
    "Ethnic PON Summary",
    "ELG gnomAD Overlap",
    "ELG Unique Sites by NS",
    "FP Burden by Region",
    "FP Burden by ELG",
    "Clinical Variants Summary",
    "NS Distribution",
    "Functional Annotation",
    "Cancer Gene Hits",
    "Trinucleotide Counts (96-ch)",
    "SBS88 Cosine Similarity",
    "LOO Validation",
    "Rarefaction Curve",
    "Sites by Chromosome",
    "ELG×NS Heatmap Data",
    "Per-Sample FP (all 449)",
    "ClinVar Pathogenic Variants",
    "Sample Metadata"
  ),
  Figure = c(
    "Figure 1A",
    "Figure 1B, 1C",
    "Figure 1D",
    "Figure 1B",
    "Figure 2A, 2B, 2C",
    "Figure S2",
    "Figure 3A, 3B",
    "Figure 3C",
    "Figure 3D",
    "Figure 4A",
    "Figure 4B",
    "Figure 4C",
    "Figure 5A",
    "Figure 5B",
    "Figure 5C",
    "Figure 5D",
    "Figure S1",
    "Figure S2",
    "Figure 3A (underlying data)",
    "Figure 3D (detail)",
    "Methods / Table 1"
  )
)

print(mapping, n = 21)

message("\n=== Step 10 Complete ===")
message("Corrected files:")
message("  step6_elg_overlap/elg_gnomad_overlap.tsv")
message("  step6_elg_overlap/elg_unique_sites_by_NS.tsv")
message("  step7_simulation_signatures/per_sample_fp_burden.tsv")
message("  step7_simulation_signatures/fp_burden_by_elg.tsv")
message("  step7_simulation_signatures/fp_burden_by_region.tsv (rebuilt)")
message("\nSupplementary Tables:")
message("  ", excel_path)
message("  21 sheets, ordered by figure appearance")
