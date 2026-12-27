# Reproducing the article

Run the commands from the repository folder after unpacking `data.tar.gz` (see `README.md`).

## 1. Analyses
Run in this order. Each script writes to `results/`.

| Script | Output |
|---|---|
| `Rscript scripts/DE_stages_voomQWB.R` | stage-to-stage DE for miRNAs and mRNAs (limma voomWithQualityWeights) |
| `Rscript scripts/figure1_panel_data.R` | class (known, variant, novel) of each predicted sequence, and the data behind Figure 1 (also read by Figures S2 and S4) |
| `Rscript scripts/TableS9_paired_Zem_FG.R` | paired test of zygotic embryo against female gametophyte, with abundance percentiles (Table S9; Figure 3) |
| `Rscript scripts/embryo_signature_index.R` | embryo signature index of each library (Figure S5A) |
| `Rscript scripts/shared_novel_miRNAs.R` | novel miRNAs DE at both S2 to S3 and Zem8-9 to Zem10 (Figure S6) |
| `Rscript scripts/correlation_support.R` | within-dataset correlation of DE miRNAs with their predicted target genes |
| `Rscript scripts/TableS10_supported_pairs.R` | predicted pairs with expression support, their annotation and miRNA family (Table S10) |
| `Rscript scripts/miR159_GAMYB_tables.R` | miR159-GAMYB pairs, and expression of miR159 and GAMYB in each library (Figure 6C) |
| `Rscript scripts/TableS11_chance_comparisons.R` | expression support of predicted pairs compared with shuffled targets and random genes (Table S11; Figure 6A, B) |
| `Rscript scripts/stage_mapping_miRNA.R` | miRNA stage mapping between the somatic and zygotic series (Figure 5, upper panel) |
| `Rscript scripts/stage_mapping_mRNA.R` | mRNA stage mapping between the somatic and zygotic series (Figure 5, lower panel) |
| `Rscript scripts/stage_mapping_stability.R` | stage mapping of single somatic replicates, resampling of features and random gene sets (Methods S1); writes `results/stage_mapping_replicates.tsv` and `results/stage_mapping_resampling_*.tsv` |
| `Rscript scripts/S5_mapping_all_Zem_stages.R` | correlation of S5 with every zygotic embryo stage for miRNA and target gene sets (Figure S5B) |
| `Rscript scripts/TableS7_overlap.R` | overlap of DE miRNAs between somatic culture transitions and zygotic transitions (Table S7) |
| `Rscript scripts/TableS8_consistent_direction.R` | change at the matching developmental phase of the other series for miRNAs DE in only one series (Table S8) |
| `Rscript scripts/desiccation_change.R` | change of the 147 embryo-enriched miRNAs at the somatic desiccation treatment and during zygotic desiccation in the cone |
| `Rscript scripts/stage_mapping_contributions.R` | contributions of single miRNAs and enrichment classes to the miRNA stage mapping |
| `Rscript scripts/S6_FG89_GO.R` | GO enrichment of the genes behind the mRNA match of S6 with FG8-9 |
| `Rscript scripts/GO_enrichment.R` | GO enrichment of target genes of supported pairs by series and by miRNA family (Tables S4, S5, S6; Figure 4) |
| `Rscript scripts/sensitivity_P11601_123.R` | sensitivity check: zygotic-series miRNA DE with the unpaired library P11601_123 (stage uncertain, not quantified) added as a third Zem6 replicate (Table S1 legend, Methods S1); writes `results/sensitivity_P11601_123/` |
| `Rscript scripts/sensitivity_S2_rep3.R` | sensitivity check: somatic-series miRNA DE without S2 replicate 3 (Methods S1); writes `results/sensitivity_S2_rep3.tsv` |
| `Rscript scripts/TableS11_modules_excl_miR159MYB.R` | shuffled-target comparison for the conserved transcription-factor modules without the miR159-MYB pairs; writes `results/target_support_modules_excl_miR159.tsv` |
| `Rscript scripts/catalogue_counts.R` | catalogue counts: replicate-checked sequences, their split by series, novel sequences, reads of the removed low-read library, sequences predicted only from unquantified libraries; writes `results/catalogue_counts.tsv` |

## 2. Figures
Each script writes a PDF and a PNG to `figures/`.

| Script | Figure |
|---|---|
| `Rscript scripts/figure1.R` | Figure 1 |
| `Rscript scripts/figure2.R` | Figure 2 |
| `Rscript scripts/figure3.R` | Figure 3 |
| `Rscript scripts/figure4.R` | Figure 4 |
| `Rscript scripts/figure5.R` | Figure 5 |
| `Rscript scripts/figure6.R` | Figure 6 |
| `Rscript scripts/figureS1_S6.R` | Supplementary Figures S1 and S6 |
| `Rscript scripts/figureS2.R` | Supplementary Figure S2 |
| `Rscript scripts/figureS3.R` | Supplementary Figure S3 |
| `Rscript scripts/figureS4.R` | Supplementary Figure S4 |
| `Rscript scripts/figureS5.R` | Supplementary Figure S5 |
| `Rscript scripts/figureS7.R` | Supplementary Figure S7 |

`scripts/fig_style.R` holds the shared figure style and is sourced by every figure script.

## 3. Files not written by these scripts
`data/miRNA_counts_P11601_123.tsv` was made from the per-library count file of the upstream pipeline with
`upstream/R/build_P11601_123_counts.R`.
`data/miRNA_counts_all_sequences.tsv.gz`, `data/miRNA_libraries_all.tsv` and `data/predicted_sequences_by_library.tsv.gz`
were made from the count table and the miRDeep-P2 predictions of the upstream pipeline with
`upstream/R/build_full_count_table.R`.

`data/target_gene_annotation.tsv.gz` holds the *P. abies* v2.0 annotation of the predicted target genes, used in Table S10.

Two sets of files in `results/` are not written by a script in this repository:
- `results/variant_miRNA_DE_end_comparison.tsv` compares each DE variant miRNA with its best-matching reference sequence.
- `results/target_protein_matches/` holds the output of the `blastp` and `hmmsearch` runs that name the ERF genes and the
  conserved targets after their closest Arabidopsis proteins.

The scripts write the same values as the deposited tables, but the order of rows can differ, and
`results/Zem_vs_FG_enrichment.tsv` in the archive has one more column (`family_source`, the origin of the family name).
Resampled values are reproducible because the random seed is set in the script.

## 4. Software versions
R 4.4.3 with DESeq2 1.46.0, limma 3.62.1, edgeR 4.4.0, topGO 2.58.0, GO.db 3.20.0 and
org.At.tair.db 3.20.0 (Bioconductor 3.20); `environment.yml` gives all versions. Other Bioconductor releases can change the
differential expression and GO results slightly.
