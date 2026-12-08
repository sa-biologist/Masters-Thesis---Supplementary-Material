# DIA PROTEOMICS R ANALYSIS
# FragPipe v22 output msstats.csv 
# R 4.6 
# FILE PATHS TO EDIT PER COHORT: SECTIONS 1 & 2 (paths needed, set cohort name)

library(MSstats)
library(tidyverse)
library(data.table)
library(gtools)
library(ggrepel)
library(org.Hs.eg.db)
library(ggplot2)

set.seed(123)


#1. Read in FragPipe input 

mstats_csv <- "path"
msstats_input <- fread(mstats_csv)
cohortname <- "CohortA"

### for cohort c only, to rename runs for better plot visuals 
run_map_file <- "path/to/CohortC_run_names.csv"
if (cohortname == "CohortC") {
  run_map <- fread(run_map_file)
  stopifnot(all(run_map$NewName != ""),                          
            !any(duplicated(run_map$NewName)),                   
            all(unique(msstats_input$Run) %in% run_map$Run))     
  msstats_input$Run <- run_map$NewName[match(msstats_input$Run, run_map$Run)]
}
###

# group sizes are calculated from data (one row per run)
run_info <- unique(as.data.frame(msstats_input)[, c("Run", "Condition")])
# each run must belong to exactly one condition
stopifnot(!any(duplicated(run_info$Run)))   
control_size <- sum(run_info$Condition == "Control")
LC_size      <- sum(run_info$Condition == "LC")


#-------------------------
#2. Contaminant removal (keratins, non-human contaminants)

# remove isoform suffix and check whether a protein group contains a given accession
strip_iso <- function(x) sub("-[0-9]+$", "", x)
group_has <- function(groups, acc) vapply(strsplit(groups, ";"), function(x) any(strip_iso(x) %in% acc), logical(1))

pn <- unique(as.character(msstats_input$ProteinName))
all_acc <- unique(strip_iso(unlist(strsplit(pn, ";"))))
sym <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = all_acc, column = "SYMBOL", keytype = "UNIPROT", multiVals = "first")
keratin_acc <- names(sym)[!is.na(sym) & grepl("^KRT[0-9]", sym)]

# non-human contaminants: read from the same FASTA (with decoys and contam) used for FragPipe 
fasta_file  <- "path/to/your_database.fas"     
fasta_lines <- readLines(fasta_file)
# find all contaminant headers and only keep non-human ones + their acessions
contam_hdr  <- grep("^>contam_", fasta_lines, value = TRUE)       
contam_hdr  <- contam_hdr[!grepl("_HUMAN", contam_hdr)]           
nonhuman_contam <- sub("^>contam_[a-z]+\\|([^|]+)\\|.*", "\\1", contam_hdr)   

remove_acc <- unique(c(nonhuman_contam, keratin_acc))
removed_groups <- pn[group_has(pn, remove_acc)]

msstats_input <- msstats_input[!group_has(as.character(msstats_input$ProteinName), remove_acc), ]
writeLines(removed_groups, paste0(cohortname, "_contaminant_groups_removed.txt"))


#---------------------------
#3. Assign bioreplicate as unique interger per run (assumption: one run per sample)

msstats_input$BioReplicate <- as.numeric(factor(msstats_input$Run))
# stop run unless all rows have a valid biorep value
stopifnot(!any(is.na(msstats_input$BioReplicate)))


#--------------------------
#4. Data processing (no imputation)

processed_data <- dataProcess(
  msstats_input,
  normalization   = "equalizeMedians",
  summaryMethod   = "TMP",
  censoredInt     = "NA",
  MBimpute        = FALSE,          
  featureSubset   = "all",          
  remove_uninformative_feature_outlier = FALSE,  
  remove50missing = FALSE          
)
saveRDS(processed_data, paste0(cohortname, "_processed_data.rds"))


#------------------------
#5. QC 

feature_lev <- processed_data$FeatureLevelData
run_order <- gtools::mixedsort(unique(as.character(feature_lev$originalRUN)))

# per run
qc_table <- feature_lev %>%
  dplyr::mutate(originalRUN = as.character(originalRUN)) %>%
  dplyr::group_by(originalRUN, GROUP) %>%
  dplyr::summarise(
    n_features  = sum(!is.na(newABUNDANCE)),                          
    median_pre  = median(log2(INTENSITY[INTENSITY > 0]), na.rm = TRUE), 
    median_post = median(newABUNDANCE, na.rm = TRUE),                  
    iqr_post    = IQR(newABUNDANCE, na.rm = TRUE),                     
    .groups = "drop"
  ) %>%
  dplyr::mutate(originalRUN = factor(originalRUN, levels = run_order)) %>%
  dplyr::arrange(originalRUN)

print(qc_table, n = Inf)
write.csv(qc_table, paste0(cohortname, "_QC_run_table.csv"), row.names = FALSE)

# group summary
qc_group_summary <- qc_table %>%
  dplyr::group_by(GROUP) %>%
  dplyr::summarise(
    n_runs              = dplyr::n(),
    median_features     = median(n_features),
    min_features        = min(n_features),
    max_features        = max(n_features),
    median_pre_norm     = median(median_pre),
    median_iqr          = median(iqr_post),
    .groups = "drop"
  )

print(qc_group_summary)
write.csv(qc_group_summary, paste0(cohortname, "_QC_group_summary.csv"), row.names = FALSE)

# figure settings
fig_w      <- 16 / 2.54
txt_size   <- 11                 
txt_small  <- 10                 
label_size <- 8 / ggplot2::.pt     

theme_thesis <- theme_bw(base_size = txt_size) +
  theme(axis.text    = element_text(size = txt_small),
        legend.text  = element_text(size = txt_small),
        legend.title = element_text(size = txt_size),
        plot.title   = element_text(size = txt_size, face = "bold"))

# QC plot
qc_plot_data <- processed_data$FeatureLevelData %>%
  dplyr::filter(!is.na(newABUNDANCE)) %>%
  dplyr::mutate(originalRUN = factor(as.character(originalRUN), levels = run_order))

qc_plot <- ggplot(qc_plot_data, aes(x = originalRUN, y = newABUNDANCE, fill = GROUP)) +
  geom_boxplot(outlier.size = 0.2, linewidth = 0.3) +
  theme_thesis +
  theme(axis.text.x = element_text(angle = 90, size = txt_small, vjust = 0.5, hjust = 1),
        legend.position = "bottom") +
  labs(x = "MS run", y = "Log2 feature intensity (normalised)", fill = "Group",
       title = paste0(cohortname, ": feature intensities after normalisation"))
ggsave(paste0(cohortname, "_QC_boxplot.pdf"), plot = qc_plot, width = fig_w, height = 10 / 2.54)


#--------------------------
#6. Presence/absence per group (before valid-value filter)

# for summary table (nr proteins quantified before valid-value filter)
n_quantified <- length(unique(processed_data$ProteinLevelData$Protein))

# count in how many runs per group each protein was quantified
# (columns Control and LC = number of runs with a protein estimate)
protein_detection <- processed_data$ProteinLevelData %>%
  dplyr::group_by(Protein, GROUP) %>%
  dplyr::summarise(
    n_detected = sum(!is.na(LogIntensities)),
    .groups = "drop"
  ) %>%
  tidyr::pivot_wider(
    names_from = GROUP,
    values_from = n_detected,
    values_fill = 0
  ) %>%
  dplyr::mutate(
    Protein      = as.character(Protein),
    Protein_lead = sub(";.*$", "", Protein),
    Protein_base = strip_iso(Protein_lead),
    GeneSymbol   = unname(sym[Protein_base])
  )

# Fisher's exact test on detection (detected / not detected x LC / Control), exploratory
protein_detection$Fisher_p <- mapply(function(lc, ctrl) {
  fisher.test(matrix(c(lc, LC_size - lc, ctrl, control_size - ctrl), nrow = 2))$p.value
}, protein_detection$LC, protein_detection$Control)
protein_detection$Fisher_BH <- p.adjust(protein_detection$Fisher_p, method = "BH")

write.csv(protein_detection, paste0(cohortname, "_protein_detection_all.csv"), row.names = FALSE)

# all proteins quantified in at least one control run
control_proteins <- protein_detection %>% dplyr::filter(Control > 0)
write.csv(control_proteins, paste0(cohortname, "_proteins_Control_runs.csv"), row.names = FALSE)

# all proteins quantified in at least one LC run
lc_proteins <- protein_detection %>% dplyr::filter(LC > 0)
write.csv(lc_proteins, paste0(cohortname, "_proteins_LC_runs.csv"), row.names = FALSE)

# proteins only quantified in LC runs (not in any control run)
lc_only <- protein_detection %>%
  dplyr::filter(LC > 0, Control == 0) %>%
  dplyr::arrange(dplyr::desc(LC))
write.csv(lc_only, paste0(cohortname, "_proteins_LC_only.csv"), row.names = FALSE)

# proteins only quantified in control runs (not in any LC run)
control_only <- protein_detection %>%
  dplyr::filter(Control > 0, LC == 0) %>%
  dplyr::arrange(dplyr::desc(Control))
write.csv(control_only, paste0(cohortname, "_proteins_Control_only.csv"), row.names = FALSE)


#--------------------------
#7. Valid-value filter: keep proteins with >=60% in both groups

valid_proteins <- protein_detection %>%
  dplyr::filter(
    Control >= (control_size * 0.6),
    LC      >= (LC_size * 0.6)
  ) %>%
  dplyr::pull(Protein)

# apply to the processed data, so #9 + #10 only uses these proteins
processed_data$ProteinLevelData <- processed_data$ProteinLevelData %>% dplyr::filter(Protein %in% valid_proteins)
processed_data$FeatureLevelData <- processed_data$FeatureLevelData %>% dplyr::filter(PROTEIN %in% valid_proteins)

# exploratory analysis of valid-value filter
# proteins excluded by the filter: did any differ in detection frequency between groups?
excluded <- protein_detection %>%
  dplyr::filter(!(Protein %in% valid_proteins)) %>%
  dplyr::mutate(
    pct_C     = round(100 * Control / control_size),
    pct_LC    = round(100 * LC / LC_size),
    Higher_in = dplyr::case_when(pct_LC > pct_C ~ "LC",
                                 pct_LC < pct_C ~ "Control",
                                 TRUE           ~ "equal"),
    Nominal   = Fisher_p < 0.05,
    BH        = Fisher_BH < 0.05
  ) %>%
  dplyr::arrange(Fisher_p) %>%
  dplyr::select(Protein_base, GeneSymbol, Control, LC, pct_C, pct_LC,
                Higher_in, Fisher_p, Fisher_BH, Nominal, BH)

write.csv(excluded, paste0(cohortname, "_filter_excluded_proteins.csv"), row.names = FALSE)
cat("Excluded by filter:", nrow(excluded),
    "| nominally different:", sum(excluded$Nominal, na.rm = TRUE),
    "| BH-significant:", sum(excluded$BH, na.rm = TRUE), "\n")

#-------------------------
#8. Define contrasts (Long COVID vs Control)
# assumes condition column contains exactly "Control" and "LC"

contrast_matrix <- matrix(
  c(-1, 1),
  nrow = 1,
  dimnames = list(
    "LC_vs_Control",
    c("Control", "LC")
  )
)

#------------------------
#9. Statistical testing 

model_results <- groupComparison(
  contrast.matrix = contrast_matrix,
  data = processed_data
)

#------------------------
#10. Results table (significance, direction, protein IDs)

final_results <- model_results$ComparisonResult %>%
  dplyr::filter(!is.na(pvalue)) %>%            
  dplyr::mutate(
    abs_log2FC          = abs(log2FC),
    Significant_BH      = adj.pvalue < 0.05,   
    Significant_Nominal = pvalue < 0.05,
    Direction = dplyr::case_when(
      log2FC > 0 ~ "Up_in_LC",
      log2FC < 0 ~ "Down_in_LC",
      TRUE       ~ "No_change"
    ),
    Protein_lead = sub(";.*$", "", Protein),   
    Protein_base = strip_iso(Protein_lead)    
  ) %>%
  dplyr::select(-ImputationPercentage) %>%
  dplyr::arrange(pvalue)

# gene symbol per protein (from the mapping in section 2)
final_results$GeneSymbol <- unname(sym[final_results$Protein_base])

write.csv(final_results, paste0(cohortname, "_MSstats_FinalResults.csv"), row.names = FALSE)


#------------------------
#11. Summary table

summary_stats <- data.frame(
  Cohort                     = cohortname,
  Contaminant_groups_removed = length(removed_groups),
  Proteins_quantified        = n_quantified,
  Proteins_in_Control_runs   = nrow(control_proteins),
  Proteins_in_LC_runs        = nrow(lc_proteins),
  Proteins_LC_only           = nrow(lc_only),
  Proteins_Control_only      = nrow(control_only),
  Proteins_tested            = nrow(final_results),   
  BH_significant             = sum(final_results$Significant_BH),
  Nominal_significant        = sum(final_results$Significant_Nominal),
  Tested_up_in_LC            = sum(final_results$Direction == "Up_in_LC"),
  Tested_down_in_LC          = sum(final_results$Direction == "Down_in_LC")
)
print(summary_stats)
write.csv(summary_stats, paste0(cohortname, "_summary_stats.csv"), row.names = FALSE)


#------------------------
#12. Visualization 

# PCA of protein abundances (only proteins quantified in all runs)

# one row per run, one column per protein
pca_input <- processed_data$ProteinLevelData %>%
  dplyr::select(originalRUN, Protein, LogIntensities) %>%
  tidyr::pivot_wider(names_from = Protein, values_from = LogIntensities)

pca_matrix <- as.matrix(pca_input[, -1])
rownames(pca_matrix) <- pca_input$originalRUN

# keep proteins without missing values
pca_matrix <- pca_matrix[, colSums(is.na(pca_matrix)) == 0]
cat("Proteins used for PCA:", ncol(pca_matrix), "\n")

pca <- prcomp(pca_matrix, center = TRUE, scale. = TRUE)
var_explained <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)

# PC1 and PC2 per run, with group
pca_data <- data.frame(Run = rownames(pca$x), PC1 = pca$x[, 1], PC2 = pca$x[, 2])
pca_data$Condition <- run_info$Condition[match(pca_data$Run, run_info$Run)]

pca_plot <- ggplot(pca_data, aes(x = PC1, y = PC2, colour = Condition)) +
  geom_point(size = 2) +
  ggrepel::geom_text_repel(aes(label = Run), size = label_size, colour = "black") +
  theme_thesis +
  theme(legend.position = "bottom") +
  labs(x = paste0("PC1 (", var_explained[1], "%)"),
       y = paste0("PC2 (", var_explained[2], "%)"),
       colour = "Group",
       title = paste0(cohortname, ": PCA of protein abundances"))
ggsave(paste0(cohortname, "_PCA.pdf"), plot = pca_plot, width = fig_w, height = 12 / 2.54)

# does PC1 reflect measurement depth? (correlation of PC1 with nr of features per run)
pca_data$n_features <- qc_table$n_features[match(pca_data$Run, as.character(qc_table$originalRUN))]

depth_cor <- cor.test(pca_data$PC1, pca_data$n_features, method = "spearman")
print(depth_cor)

# loadings: contribution of each protein to PC1 and PC2
loadings <- data.frame(
  Protein = colnames(pca_matrix),
  PC1     = round(pca$rotation[, 1], 4),
  PC2     = round(pca$rotation[, 2], 4),
  row.names = NULL
)
loadings$Protein_base <- strip_iso(sub(";.*$", "", loadings$Protein))
loadings$GeneSymbol   <- unname(sym[loadings$Protein_base])
loadings <- loadings[order(loadings$PC1), ]
write.csv(loadings, paste0(cohortname, "_PCA_loadings.csv"), row.names = FALSE)

# number of proteins loading in the majority direction on PC1
n_pos         <- sum(pca$rotation[, 1] > 0)
one_sided_PC1 <- max(n_pos, nrow(loadings) - n_pos)

# does PC2 reflect the width of the intensity distribution?
pca_data$iqr_post <- qc_table$iqr_post[match(pca_data$Run, as.character(qc_table$originalRUN))]
iqr_cor <- cor.test(pca_data$PC2, pca_data$iqr_post, method = "spearman")
print(iqr_cor)

pca_summary <- data.frame(
  Cohort          = cohortname,
  Proteins_in_PCA = ncol(pca_matrix),
  PC1_variance    = var_explained[1],
  PC2_variance    = var_explained[2],
  rho_PC1_depth   = round(unname(depth_cor$estimate), 2),
  p_PC1_depth     = signif(depth_cor$p.value, 2),
  one_sided_PC1   = one_sided_PC1,
  rho_PC2_iqr     = round(unname(iqr_cor$estimate), 2),
  p_PC2_iqr       = signif(iqr_cor$p.value, 2)
)
print(pca_summary)
write.csv(pca_summary, paste0(cohortname, "_PCA_summary.csv"), row.names = FALSE)
write.csv(pca_data, paste0(cohortname, "_PCA_scores.csv"), row.names = FALSE)

# profile plots for BH significant proteins

bh_proteins <- as.character(final_results$Protein[final_results$Significant_BH])

for (prot in bh_proteins) {
  
  processed_one <- processed_data
  processed_one$ProteinLevelData <- processed_data$ProteinLevelData %>% dplyr::filter(Protein == prot)
  processed_one$FeatureLevelData <- processed_data$FeatureLevelData %>% dplyr::filter(PROTEIN == prot)
  
  MSstats::dataProcessPlots(
    data        = processed_one,
    type        = "Profileplot",
    address     = paste0(cohortname, "_Profile_", gsub("[;|]", "_", prot), "_"),
    x.axis.size = 5,
    text.angle  = 90
  )
}

# volcano plot using ggplot2

volcano_data <- final_results %>%
  dplyr::mutate(
    neg_log10_p = -log10(pvalue),
    Significance = dplyr::case_when(
      adj.pvalue < 0.05 ~ "BH significant",
      pvalue < 0.05     ~ "Nominal p<0.05",
      TRUE              ~ "Not significant"
    ),
    Label = dplyr::case_when(
      Significance == "BH significant" ~ Protein_lead,
      Significance == "Nominal p<0.05" &
        rank(pvalue) <= 20 ~ Protein_lead,
      TRUE ~ NA_character_
    )
  )

volcano_plot <- ggplot(volcano_data, aes(x = log2FC, y = neg_log10_p,
                                         colour = Significance)) +
  geom_point(alpha = 0.7, size = 1.5) +
  ggrepel::geom_text_repel(
    data = dplyr::filter(volcano_data, !is.na(Label)),
    aes(label = Label),
    size          = label_size,
    max.overlaps  = Inf,
    box.padding   = 0.4,
    point.padding = 0.3,
    segment.colour = "grey40",
    segment.size  = 0.3,
    segment.alpha = 0.7,
    colour        = "black",
    fontface      = "plain",
    min.segment.length = 0.2
  ) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed",
             colour = "grey50", linewidth = 0.5) +
  scale_colour_manual(values = c(
    "BH significant"   = "#C0392B",
    "Nominal p<0.05"   = "#E67E22",
    "Not significant"  = "#95A5A6"
  )) +
  labs(
    title = paste0(cohortname, ": Long COVID vs Control"),
    x = "log2 Fold Change (Long COVID / Control)",
    y = "-log10(unadjusted p-value)",
    colour = "Significance"
  ) +
  theme_thesis +
  theme(legend.position = "bottom")

ggsave(paste0(cohortname, "_Volcano.pdf"), plot = volcano_plot, width = fig_w, height = 12 / 2.54)


#------------------------
#13. Protein lists for DAVID

up_candidates   <- unique(final_results$Protein_base[final_results$pvalue < 0.05 & final_results$log2FC > 0])
down_candidates <- unique(final_results$Protein_base[final_results$pvalue < 0.05 & final_results$log2FC < 0])
# custom background for DAVID, all tested proteins
background      <- unique(final_results$Protein_base)

writeLines(up_candidates,   paste0(cohortname, "_DAVID_up_candidates.txt"))
writeLines(down_candidates, paste0(cohortname, "_DAVID_down_candidates.txt"))
writeLines(background,      paste0(cohortname, "_DAVID_background.txt"))
writeLines(capture.output(sessionInfo()), paste0(cohortname, "_sessionInfo.txt"))
