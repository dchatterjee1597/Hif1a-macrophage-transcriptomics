# A Bioinformatics Study of the Transcriptional Response of the Hif1a Genotype on LPS-Activated Mouse Macrophages

December 2026 benchmark (v1.1.0, 75 pages) • Supplementary data and reproduction guide

The experiment is the control and 18-hour LPS subset of [GSE131364](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131364). WT denotes the Cre-bearing comparator. Library identifiers do not imply paired animals. All effects depend on the retained unstranded count matrix. The manuscript retains the historical processing limitations.

## Reading the data

Filenames below are in the supplementary ZIP under S1–S4. In the source tree, the derived thesis tables are in `manuscript/assets/tables`. Inference and signature tables are in expected. Controlled GO, threshold, partial strand and sensitivity summaries are in history. Files ending in .csv.gz are gzip-compressed CSV. TSV files use tab separators. Read gene symbols as strings and preserve missing values and very small probabilities. data/counts.tsv.gz contains integer inputs. Counts in S3 are normalised by the fitted DESeq2 size factors. A zero probability can reflect numerical precision.

| Display | Source |
|---|---|
| Figures 1–2, Tables 1 and 7 | S1 samples.tsv, processing.tsv and identity_exception.tsv. Table 7 defines the measurements. |
| Figure 3a and Table 2 | S1 alignment_summary.tsv and sample_qc.tsv. Use the sample sheet for the run identifier. FastQC module labels refer to historical input files. |
| Figure 3b | S2 dispersion.tsv contains gene-wise, fitted and final dispersion estimates. |
| Figures 4a, 4b and 5 | S2 PCA_variance.tsv, PCA_label_layout.tsv, PCA_selected_genes.tsv and heatmap_values.tsv. The heatmap uses historical fitted column names in the order of samples.tsv. |
| Figures 6, 7a, 7b and 8 and Table 3 | S2 model_summary.tsv and ten model tables. Use ordinary, unshrunken WT and KO treatment effects for Figure 8, joined by gene to interaction BH-adjusted P. |
| Figures 9–12 and Table 4 | S2 hallmark_all_contrasts.csv, five signed Wald rankings, and the original mouse Hallmark resource identified by hallmark-source.json. The star marks the raw P floor. |
| Figures 13, 14a–c, 15a–c and 16a–c | S3 pathway_overlap.tsv, pathway_membership_complete.tsv, pathway_driver_complete.tsv, pathway_driver_selection.tsv, driver_effects.tsv and driver_sample_expression.tsv. |
| Table 5 | S2 original_gene_evidence.tsv and S4 historical chart evidence. |
| Figure 17 and Table 6 | S2 GO_sensitivity.tsv for the fixed historical lower list. |
| Figure 18 | S2 GO_lower_LPS_complete.tsv and GO_display.tsv, ranked by BH-adjusted P and term identifier. |

**S3 joins.** For each signature, panel a uses S2/model/genotype_LPS__ordinary.csv.gz and S3 membership and selection records. Panels b and c show effects and sample expression. Match the driver records to driver_ranks.tsv on gene and contrast. Rank 1 has the largest signed Wald statistic. Join all_driver_normalised_counts.tsv by gene. The 814 records represent 278 distinct genes. The 13 displayed genes are a descriptive selection. Points show log2(normalised count + 1), with fixed horizontal offsets for replicates. The two lines join genotype-specific group means of displayed values. Intervals describe unshrunken effects.

**S4 audit.** In corrections.tsv, C rows identify historical claims and anchor pages in the 2023 source PDF. The anchor can also occur elsewhere. R rows are editorial checks. The 2023 thesis, raw sequencing data, private logs and fitted models are excluded from this supplement.

WORKFLOWS.md is included at the root of this archive. Its links and commands refer to the complete repository. S4/comparison_checks.tsv records 256 comparisons with the earlier fitted outputs.
