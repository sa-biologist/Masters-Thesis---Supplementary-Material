# CROSS-COHORT COMPARISON
# uses the output files of the MSstats script 
# FILE PATHS TO EDIT: SECTION 1

library(tidyverse)
library(ggvenn)

#1. File paths and settings

file_A <- "CohortA_MSstats_FinalResults.csv"
file_B <- "CohortB_MSstats_FinalResults.csv"
file_C <- "CohortC_MSstats_FinalResults.csv"

#folder with msstats outputs
folder_A <- "/path/to/msstats/outputs/"     
folder_B <- "/path/to/msstats/outputs/"
folder_C <- "/path/to/msstats/outputs/"

# figure settings 
txt_size  <- 9
txt_small <- 8
venn_size <- 9 / 2.54     # 9 x 9 cm


#-------------------------
#2. Functions

# read one cohort's results, one row per protein
prep <- function(file, tag) {
  res <- read.csv(file, stringsAsFactors = FALSE)
  res %>%
    dplyr::select(Protein_base, GeneSymbol, log2FC, pvalue, adj.pvalue) %>%
    dplyr::group_by(Protein_base) %>%
    # if one cohort has several isoforms of the same protein, keep the one with the lowest p
    dplyr::slice_min(pvalue, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::rename_with(~ paste0(.x, "_", tag), c(GeneSymbol, log2FC, pvalue, adj.pvalue))
}

# read one protein list from the exploratiry analysis for all three cohorts,
# and combine into one table: one row per protein, which cohorts it was found in
compare_lists <- function(list_name) {
  read_one <- function(folder, cohort, tag) {
    read.csv(paste0(folder, cohort, "_", list_name, ".csv"), stringsAsFactors = FALSE) %>%
      dplyr::transmute(Protein_base = as.character(Protein_base), GeneSymbol = as.character(GeneSymbol), cohort = tag) %>%
      dplyr::distinct(Protein_base, .keep_all = TRUE)
  }
  dplyr::bind_rows(read_one(folder_A, "CohortA", "A"),
                   read_one(folder_B, "CohortB", "B"),
                   read_one(folder_C, "CohortC", "C")) %>%
    dplyr::group_by(Protein_base) %>%
    dplyr::summarise(
      GeneSymbol = dplyr::first(na.omit(GeneSymbol)),
      found_in   = paste(sort(cohort), collapse = ""),
      n_cohorts  = dplyr::n_distinct(cohort),
      .groups = "drop"
    ) %>%
    # found in all three cohorts = core protein
    dplyr::mutate(In_all_cohorts = n_cohorts == 3) %>%
    dplyr::arrange(dplyr::desc(n_cohorts), Protein_base)
}

# split a combined table back into one protein set per cohort (for the Venn diagram)
cohort_sets <- function(tab) {
  list("Cohort A" = tab$Protein_base[grepl("A", tab$found_in)],
       "Cohort B" = tab$Protein_base[grepl("B", tab$found_in)],
       "Cohort C" = tab$Protein_base[grepl("C", tab$found_in)])
}

# Venn diagram for 2 or 3 sets
make_venn <- function(sets, title, file) {
  names(sets) <- paste0(names(sets), "\n(n = ", lengths(sets), ")")
  p <- ggvenn::ggvenn(
    sets,
    fill_color      = c("#4E79A7", "#F28E2B", "#59A14F")[seq_along(sets)],
    fill_alpha      = 0.4,
    stroke_size     = 0.4,
    set_name_size   = txt_size / ggplot2::.pt,
    text_size       = txt_small / ggplot2::.pt,
    show_percentage = FALSE
  ) +
    ggplot2::ggtitle(title) +
    # extra space around the circles so the set names fit
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.2)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.15)) +
    ggplot2::coord_fixed(clip = "off") +
    ggplot2::theme(plot.title  = ggplot2::element_text(size = txt_size, face = "bold", hjust = 0.5),
                   plot.margin = ggplot2::margin(10, 10, 10, 10))
  ggsave(file, plot = p, width = venn_size, height = venn_size)
}

#-------------------------
#3. Tested proteins: combine all cohorts, one row per protein

A <- prep(file_A, "A")
B <- prep(file_B, "B")
C <- prep(file_C, "C")

all_cohorts <- A %>%
  dplyr::full_join(B, by = "Protein_base") %>%
  dplyr::full_join(C, by = "Protein_base") %>%
  dplyr::mutate(GeneSymbol = dplyr::coalesce(GeneSymbol_A, GeneSymbol_B, GeneSymbol_C)) %>%
  dplyr::select(-dplyr::starts_with("GeneSymbol_")) %>%
  dplyr::mutate(
    tested_in      = paste0(ifelse(!is.na(pvalue_A), "A", ""), ifelse(!is.na(pvalue_B), "B", ""), ifelse(!is.na(pvalue_C), "C", "")),
    n_tested       = rowSums(!is.na(cbind(pvalue_A, pvalue_B, pvalue_C))),
    n_nominal      = rowSums(cbind(pvalue_A, pvalue_B, pvalue_C) < 0.05, na.rm = TRUE),
    n_BH           = rowSums(cbind(adj.pvalue_A, adj.pvalue_B, adj.pvalue_C) < 0.05, na.rm = TRUE),
    n_up           = rowSums(cbind(log2FC_A, log2FC_B, log2FC_C) > 0, na.rm = TRUE),
    same_direction = n_up == n_tested | n_up == 0
  ) %>%
  dplyr::relocate(Protein_base, GeneSymbol, tested_in)

# count overlaps
sA <- A$Protein_base; sB <- B$Protein_base; sC <- C$Protein_base

# nominally significant in at least two cohorts
shared <- all_cohorts %>%
  dplyr::filter(n_nominal >= 2) %>%
  dplyr::arrange(dplyr::desc(n_nominal), dplyr::desc(n_BH))

write.csv(all_cohorts, "CrossCohort_all_proteins.csv", row.names = FALSE)
write.csv(shared,      "CrossCohort_shared_candidates.csv", row.names = FALSE)

make_venn(list("Cohort A" = sA, "Cohort B" = sB, "Cohort C" = sC), "Tested proteins", "Venn_Tested_proteins.pdf")


#-------------------------
#4. Control and LC proteome across cohorts (regardless of significance)

ctrl_all <- compare_lists("proteins_Control_runs")
lc_all   <- compare_lists("proteins_LC_runs")

write.csv(ctrl_all, "CrossCohort_Control_proteome.csv", row.names = FALSE)
write.csv(lc_all,   "CrossCohort_LC_proteome.csv", row.names = FALSE)

make_venn(cohort_sets(ctrl_all), "Control proteome", "Venn_Control_proteome.pdf")
make_venn(cohort_sets(lc_all),   "LC proteome",      "Venn_LC_proteome.pdf")


#-------------------------
#5. Core proteome (proteins found in all three cohorts): LC vs control

core_ctrl <- ctrl_all$Protein_base[ctrl_all$In_all_cohorts]
core_lc   <- lc_all$Protein_base[lc_all$In_all_cohorts]

make_venn(list("LC" = core_lc, "Control" = core_ctrl), "Detected in all three cohorts", "Venn_Core_LC_vs_Control.pdf")

# in all three cohorts in one group but not the other
core_lc_not_ctrl <- lc_all %>% dplyr::filter(In_all_cohorts, !Protein_base %in% core_ctrl)
core_ctrl_not_lc <- ctrl_all %>% dplyr::filter(In_all_cohorts, !Protein_base %in% core_lc)

write.csv(core_lc_not_ctrl, "CrossCohort_Core_LC_not_Control.csv", row.names = FALSE)
write.csv(core_ctrl_not_lc, "CrossCohort_Core_Control_not_LC.csv", row.names = FALSE)


#-------------------------
#6. Proteins only in LC runs (per cohort)

lconly_all <- compare_lists("proteins_LC_only")
write.csv(lconly_all, "CrossCohort_LC_only_proteins.csv", row.names = FALSE)

make_venn(cohort_sets(lconly_all), "Proteins only in LC runs", "Venn_LC_only_proteins.pdf")


#-------------------------
#7. Summary table

overlap_summary <- data.frame(
  Comparison      = c("Control proteome", "LC proteome", "LC-only proteins"),
  Total_proteins  = c(nrow(ctrl_all), nrow(lc_all), nrow(lconly_all)),
  In_two_cohorts  = c(sum(ctrl_all$n_cohorts == 2), sum(lc_all$n_cohorts == 2), sum(lconly_all$n_cohorts == 2)),
  In_all_cohorts  = c(sum(ctrl_all$In_all_cohorts), sum(lc_all$In_all_cohorts), sum(lconly_all$In_all_cohorts))
)

write.csv(overlap_summary, "CrossCohort_overlap_summary.csv", row.names = FALSE)
