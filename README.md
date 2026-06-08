# AfriPON: African Panel of Normals for Cancer Genomics

This repository contains the analysis pipeline for building and evaluating a **Panel of Normals (PON)** from whole‑genome sequencing data of 449 healthy individuals from **47 ethnolinguistic groups in Nigeria**. The PON identifies recurrent germline variants that would otherwise appear as false‑positive somatic mutations in cancer patients.

## Overview

The pipeline performs the following steps:

1. **Extract per‑sample VCFs** from multi‑sample chromosome VCFs.
2. **Build main PON** – recurrent sites present in ≥2 samples.
3. **Build ethnic‑group‑specific PONs** for groups with ≥5 samples.
4. **Characterise the PON** – NS distribution, chromosome breakdown, ethnic PON sizes.
5. **Compare to gnomAD** – identify variants unique to AfriPON.
6. **ELG‑stratified gnomAD overlap** – quantify novelty per ethnolinguistic group.
7. **Simulate false‑positive burden** – estimate clinical impact.
8. **Validation** – leave‑one‑ELG‑out, rarefaction, functional annotation.
9. **Generate publication figures** (main and supplementary).
10. **Create supplementary tables** (Excel).

## Requirements

### Software
- **GATK 4.2.4.1** (for VCF extraction and merging)
- **Python 3.8+** with packages: `pandas`, `numpy`, `matplotlib`, `scipy`, `openpyxl`
- **R 4.0+** with packages: `tidyverse`, `patchwork`, `ggplot2`, `openxlsx`

### Input data (not included)
- Multi‑sample chromosome VCFs (chr1–chr22, chrX, chrY)
- Sample metadata (CSV/TSV) with columns: sample ID, alias, ethnic group, etc.
- Reference genome (GRCh38) with `.fai` index
- gnomAD v3.1.2 AF‑only VCF (optional for overlap analysis)
- GENCODE annotation GTF (optional for functional annotation)

## Pipeline structure

All scripts are designed to be run in order:
step1_extract_per_sample_vcfs.sh
step2_create_main_pon.sh
step3_create_ethnic_pons.sh
step4_characterize_pon.py
step5_gnomad_overlap.py
step6_elg_gnomad_overlap.py
step7_simulation_and_signatures.py
step8_validation_rarefaction_annotation.py
step9_publication_figures.py
step10_reannotate_and_tables.R
step11_final_figures.R

text

## Configuration

Before running, edit the following variables in each script:

- `project_dir` – path to your project root
- Paths to reference genome, GATK, and input VCFs
- SLURM parameters (if using a cluster) – adjust array sizes, memory, and time limits
- Ethnic group mapping (if different from the provided 47 groups)

## Outputs

- `results/per_sample_vcfs/` – single‑sample VCFs
- `results/main_pon/` – main AfriPON VCF
- `results/ethnic_pons/` – VCFs for each ethnic group
- `results/step4_characterization/` – summary tables and initial figures
- `results/step5_gnomad_overlap/` – overlap statistics, unique site list
- `results/step6_elg_overlap/` – ELG‑stratified overlap
- `results/step7_simulation_signatures/` – false‑positive burden, trinucleotide context
- `results/step8_validation/` – rarefaction, LOO, functional annotation
- `results/figures/` – final publication‑ready figures (PDF)
- `results/supplementary/` – Excel file with 21 supplementary tables

## Customisation

- **NS threshold** – change `MIN_SAMPLE_COUNT` in step2/step3 (default 2)
- **Minimum group size** – change `MIN_GROUP_SIZE` in step3 (default 5)
- **Ethnic groups** – automatically extracted from metadata column 7; adjust column index if needed

## Citation

If you use this pipeline or the AfriPON resource, please cite:


text

## License

[Specify your license, e.g., MIT, GPL‑3.0, or Creative Commons]
