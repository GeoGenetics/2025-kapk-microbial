library(tidyverse)
library(readxl)
library(janitor)
library(openxlsx)
library(data.table)

# ── Metadata ──────────────────────────────────────────────────────────────────

kapk_cdata       <- read_tsv("./data/cdata/KapK-cdata-manuscript-20221211.tsv")
kapk_cdata_agg   <- read_tsv("./data/cdata/KapK-cdata-agg-manuscript-20221211.tsv")
samples_to_keep  <- read_tsv("./data/cdata/KapK-cdata-manuscript-20221211-labels-nobloom.tsv")
label_to_file    <- read_tsv("./data/cdata/KapK-label-to-file-20221211.tsv")
control_samples  <- read_tsv("./data/cdata/KapK_samples-controls-20221211.tsv")
dmg_thresholds   <- read_tsv("./results/damage/dmg_thresholds.tsv")

tax_info <- fread("./data/taxonomy/hires-organelles-viruses-arctic.tax.tsv",
                  col.names = c("reference", "tax_string"), showProgress = FALSE) |>
    as_tibble() |>
    mutate(
        domain  = str_extract(tax_string, "d__[^;]+"),
        lineage = str_extract(tax_string, "l__[^;]+"),
        kingdom = str_extract(tax_string, "k__[^;]+"),
        phylum  = str_extract(tax_string, "p__[^;]+"),
        class   = str_extract(tax_string, "c__[^;]+"),
        order   = str_extract(tax_string, "o__[^;]+"),
        family  = str_extract(tax_string, "f__[^;]+"),
        genus   = str_extract(tax_string, "g__[^;]+"),
        species = str_extract(tax_string, "s__[^;]+")
    ) |>
    select(-tax_string)

sample_meta_dart <- kapk_cdata |>
    filter(figure_names %in% samples_to_keep$label) |>
    mutate(
        sample      = substr(label, 1, 10),
        short_label = paste(site, sub(".*-", "", figure_names), sep = "_")
    ) |>
    select(sample, short_label, label)

# ── Stats ─────────────────────────────────────────────────────────────────────

initial_stats <- read_tsv("./data/stats/all.stats-initial-summary.tsv.gz") |>
    select(label, initial_num_reads = num_seqs)

derep_stats <- read_tsv("./data/stats/all.stats-derep-summary.tsv.gz") |>
    select(label, derep_num_reads = num_seqs)

reads_mapped <- read_tsv("./data/cdata/all.tp-classified-reads.tsv",
                         col_names = c("file", "reads_mapped")) |>
    inner_join(label_to_file)

# ── Supplementary Table 1 ─────────────────────────────────────────────────────
# S1: Sample information
# S2: Control samples
# S3: Uplift model data
# S5: Re-extraction metadata
# S6: Re-extraction taxonomy
# S7: Lipid biomarkers

sup_table_1_s1 <- kapk_cdata |>
    inner_join(initial_stats) |>
    inner_join(derep_stats) |>
    inner_join(reads_mapped) |>
    left_join(samples_to_keep |> mutate(used_in_analysis = "Yes") |> rename(figure_names = label)) |>
    mutate(used_in_analysis = ifelse(is.na(used_in_analysis), "No", "Yes")) |>
    inner_join(kapk_cdata) |>
    select(-label) |>
    mutate(label = paste0(str_split_i(figure_names, "_", i = 1), "_",
                          str_split_i(figure_names, "-", i = -1))) |>
    select(label, label_orig, member_unit, site, figure_names,
           initial_num_reads, derep_num_reads, reads_mapped, used_in_analysis)

control_stats <- initial_stats |>
    inner_join(derep_stats) |>
    inner_join(reads_mapped) |>
    inner_join(control_samples) |>
    select(label_orig, initial_num_reads, derep_num_reads, reads_mapped)

sup_table_1_s1 <- sup_table_1_s1 |>
    bind_rows(control_stats) |>
    mutate(used_in_analysis = case_when(
        grepl("EC", label_orig) ~ "Extraction control",
        grepl("LB", label_orig) ~ "Library blank",
        TRUE ~ used_in_analysis
    ))

mapping_columns <- c(
    "reference", "n_reads", "n_alns", "read_length_mean", "read_length_std",
    "gc_content", "read_aligned_length", "read_aln_score", "mapping_quality",
    "edit_distances", "read_ani_mean", "read_ani_std", "bases_covered",
    "max_covered_bases", "mean_covered_bases", "coverage_mean",
    "coverage_mean_trunc", "coverage_mean_trunc_len", "coverage_covered_mean",
    "reference_length", "breadth", "exp_breadth", "breadth_exp_ratio",
    "norm_entropy", "norm_gini", "cov_evenness", "tax_abund_read",
    "tax_abund_aln", "tax_abund_tad", "n_reads_tad"
)

# Control taxonomy (S2)
tax_data <- read_tsv("./data/taxonomy/tp-mapping-filtered.summary.tsv.gz") |>
    filter(breadth >= 0.01) |>
    mutate(abundance = ifelse(tax_abund_tad == 0, tax_abund_read, tax_abund_tad)) |>
    inner_join(tax_info)

dmg_local <- read_csv("./data/taxonomy/tp-mdmg.weight-1.csv.gz") |>
    rename(reference = tax_id) |>
    select(label, reference, damage, significance)

sup_table_1_s2 <- control_samples |>
    select(label_orig, label) |>
    inner_join(tax_data) |>
    inner_join(dmg_local) |>
    select(-label)

# Uplift model (S3) — pre-computed TSV
sup_table_1_s3 <- read_tsv("./manuscript/tables/sup_table_1_s3.tsv")

# Taxonomy and damage (S4)
tax_data_s4 <- read_tsv("./results/taxonomy/tp-mapping-filtered.nocontam.tax.tsv.gz",
                         show_col_types = FALSE) |>
    inner_join(kapk_cdata |> select(label, figure_names), by = "label") |>
    inner_join(tax_info, by = "reference") |>
    filter(figure_names %in% kapk_cdata_agg$label)

dmg_local_s4 <- read_csv("./data/taxonomy/tp-mdmg.weight-1.csv.gz",
                          show_col_types = FALSE) |>
    rename(reference = tax_id) |>
    inner_join(kapk_cdata |> select(label, figure_names), by = "label") |>
    filter(figure_names %in% kapk_cdata_agg$label) |>
    select(label, figure_names, reference, damage, significance)

sup_table_1_s4 <- kapk_cdata_agg |>
    select(short_label, figure_names = label) |>
    inner_join(tax_data_s4, by = "figure_names") |>
    inner_join(dmg_local_s4, by = c("label", "figure_names", "reference")) |>
    select(-label) |>
    rename(label_orig = figure_names)

# Re-extraction (S5, S6)
sup_table_1_s5 <- read_tsv("./manuscript/tables/kapk_reextractions-cdata.tsv")
sup_table_1_s6 <- read_tsv("./manuscript/tables/kapk_reextractions-taxonomy.tsv")

# Biomarkers (S7)
sup_table_1_s7 <- read_tsv("./data/biomarkers/kapk-20230925-biomarkers-cleaned.tsv") |>
    select(short_label, biomarker, abundance, env)

taxon_columns <- c(
    "abundance", "damage", "significance", "domain", "lineage", "kingdom",
    "phylum", "class", "order", "family", "genus", "species"
)
sup_table_1_s2 <- sup_table_1_s2 |> select(label_orig, all_of(mapping_columns), all_of(taxon_columns))
sup_table_1_s4 <- sup_table_1_s4 |> select(short_label, label_orig, all_of(mapping_columns), all_of(taxon_columns))
sup_table_1_s6 <- sup_table_1_s6 |> select(short_label, all_of(mapping_columns), all_of(taxon_columns))
sup_table_1 <- createWorkbook()
addWorksheet(sup_table_1, "S1 - Sample information")
addWorksheet(sup_table_1, "S2 - Control samples")
addWorksheet(sup_table_1, "S3 - Uplift model data")
addWorksheet(sup_table_1, "S4 - Taxonomy and damage")
addWorksheet(sup_table_1, "S5 - Re-extraction metadata")
addWorksheet(sup_table_1, "S6 - Re-extraction taxonomy")
addWorksheet(sup_table_1, "S7 - Lipid biomarkers")

writeData(sup_table_1, "S1 - Sample information",    sup_table_1_s1 |> clean_names(case = "sentence"))
writeData(sup_table_1, "S2 - Control samples",        sup_table_1_s2 |> clean_names(case = "sentence"))
writeData(sup_table_1, "S3 - Uplift model data",      sup_table_1_s3 |> clean_names(case = "sentence"))
writeData(sup_table_1, "S4 - Taxonomy and damage",    sup_table_1_s4 |> clean_names(case = "sentence"))
writeData(sup_table_1, "S5 - Re-extraction metadata", sup_table_1_s5 |> clean_names(case = "sentence"))
writeData(sup_table_1, "S6 - Re-extraction taxonomy", sup_table_1_s6 |> clean_names(case = "sentence"))
writeData(sup_table_1, "S7 - Lipid biomarkers",       sup_table_1_s7 |> clean_names(case = "sentence"))

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
saveWorkbook(sup_table_1, file = "results/tables/sup_table_1.xlsx", overwrite = TRUE)

# ── Supplementary Table 2 ─────────────────────────────────────────────────────
# S8: Source samples
# S9: Source contributions

source_cdata <- read_tsv("./data/sourcetracker/cdata/kapk-biomes-download.txt")

st_labels <- read_tsv("./results/sourcetracker/st-biome-gm.map") |>
    clean_names() |>
    filter(source_sink == "source") |>
    pull(number_sample_id)

sup_table_2_s1 <- source_cdata |>
    filter(run_accession %in% st_labels) |>
    mutate(across(where(is.character), ~ if_else(
        run_accession == "ERR2281798",
        str_replace(.x, fixed("0.2\uFFFDm filters"), "0.2µm filters"), .x
    )))

st_results <- read_tsv("./results/sourcetracker/mixing_proportions.txt") |>
    rename(figure_names = "#SampleID")

st_results_long <- st_results |>
    pivot_longer(cols = -figure_names, names_to = "biome", values_to = "proportion")

sup_table_2_s3 <- kapk_cdata |>
    select(label = figure_names) |>
    inner_join(kapk_cdata_agg) |>
    select(short_label, figure_names = label) |>
    inner_join(st_results_long) |>
    rename(label_orig = figure_names)

sup_table_2 <- createWorkbook()
addWorksheet(sup_table_2, "S8 - Source samples")
addWorksheet(sup_table_2, "S9 - Source contributions")

writeData(sup_table_2, "S8 - Source samples",      sup_table_2_s1 |> clean_names(case = "sentence"))
writeData(sup_table_2, "S9 - Source contributions", sup_table_2_s3 |> clean_names(case = "sentence"))

saveWorkbook(sup_table_2, file = "results/tables/sup_table_2.xlsx", overwrite = TRUE)

# ── Supplementary Table 3 ─────────────────────────────────────────────────────
# S10: GEM + tg2g MAG mapping
# S11: Woodcroft mapping

# S10 and S11 list mappings at the published D-max cutoff. The read and
# sample filters used in script 06 define a separate analytical subset.
table_damage <- 0.11
mg_mapping <- read_tsv("./data/mag-distribution/GEM-20220926__tg2g-20220926-tp-mapping-filtered.summary.tsv.gz") |>
    filter(breadth >= 0.01) |>
    inner_join(
        read_csv("./data/mag-distribution/GEM-20220926__tg2g-20220926-tp-mdmg.weight-1.csv.gz") |>
            filter(label %in% kapk_cdata$label) |>
            rename(reference = tax_id) |>
            filter(significance > dmg_thresholds$signf, damage > table_damage) |>
            select(label, reference, damage, significance),
        by = c("label", "reference")
    )

mg_mapping <- kapk_cdata |>
    select(label, figure_names) |>
    inner_join(mg_mapping) |>
    select(-label) |>
    rename(label_orig = figure_names)

sup_table_3_s1 <- kapk_cdata_agg |>
    select(short_label, label) |>
    distinct() |>
    inner_join(mg_mapping, by = c("label" = "label_orig")) |>
    rename(label_orig = label) |>
    select(short_label, label_orig, all_of(mapping_columns), damage, significance)

woodcroft_mapping <- read_tsv("./data/mag-distribution/woodcroft2018-tp-mapping-filtered.summary.tsv.gz") |>
    filter(breadth >= 0.01) |>
    inner_join(
        read_csv("./data/mag-distribution/woodcroft2018-tp-mdmg.weight-1.csv.gz") |>
            filter(label %in% kapk_cdata$label) |>
            rename(reference = tax_id) |>
            filter(significance > dmg_thresholds$signf, damage > table_damage) |>
            select(label, reference, damage, significance),
        by = c("label", "reference")
    )

woodcroft_mapping <- kapk_cdata |>
    select(label, figure_names) |>
    inner_join(woodcroft_mapping) |>
    select(-label) |>
    rename(label_orig = figure_names)

sup_table_3_s2 <- kapk_cdata_agg |>
    select(short_label, label) |>
    distinct() |>
    inner_join(woodcroft_mapping, by = c("label" = "label_orig")) |>
    rename(label_orig = label)

sup_table_3 <- createWorkbook()
addWorksheet(sup_table_3, "S10 - GEM mapping")
addWorksheet(sup_table_3, "S11 - Woodcroft mapping")

writeData(sup_table_3, "S10 - GEM mapping",      sup_table_3_s1 |> clean_names(case = "sentence"))
writeData(sup_table_3, "S11 - Woodcroft mapping", sup_table_3_s2 |>
              select(names(sup_table_3_s1)) |> clean_names(case = "sentence"))

saveWorkbook(sup_table_3, file = "results/tables/sup_table_3.xlsx", overwrite = TRUE)

# ── Supplementary Table 8 (Simulations) ──────────────────────────────────────

sim_cdata <- kapk_cdata_agg |>
    select(short_label, label) |>
    inner_join(
        kapk_cdata |>
            inner_join(label_to_file) |>
            select(label, figure_names, file) |>
            select(-label, label = figure_names, Sample = file)
    ) |>
    select(Label = short_label, label_orig = label, Sample)

sup_table_8_s1 <- sim_cdata |>
    inner_join(read_tsv("./manuscript/tables/bowtie2-benchmarks.tsv")) |>
    select(-Sample)

sup_table_8_s2 <- sim_cdata |>
    inner_join(read_tsv("./manuscript/tables/saturation.tsv") |> rename(Sample = Label)) |>
    select(-Sample)

# Table S22 from the per-run detection results behind Extended Data Fig. 7 (scripts/extra/benchmark-tables.R)
sup_table_8_s3 <- read_tsv("./source-data/synthetic-detection.tsv") |>
    mutate(F1 = 2 * precision * recall / (precision + recall),
           F05 = 1.25 * precision * recall / (0.25 * precision + recall)) |>
    pivot_longer(c(precision, recall, F1, F05), names_to = "metric") |>
    group_by(k = paste0("k", k), id = ani, breadth_filter = breadth_min, metric) |>
    summarise(mean = mean(value), sd = sd(value), n = n(), median = median(value), .groups = "drop")
sup_table_8_s4 <- read_tsv("./manuscript/tables/simulations-abundance-mdae.tsv")
sup_table_8_s5 <- read_tsv("./manuscript/tables/simulations-damage-mdae.tsv")

sup_table_8_s4 <- sup_table_8_s4 |> mutate(metric = "Median absolute error", .after = breadth_filter)
sup_table_8_s5 <- sup_table_8_s5 |> mutate(metric = "Mean absolute error", .after = breadth_filter)
sup_table_8 <- createWorkbook()
addWorksheet(sup_table_8, "S20 - Bowtie2 benchmarks")
addWorksheet(sup_table_8, "S21 - Saturation")
addWorksheet(sup_table_8, "S22 - Simulations composition")
addWorksheet(sup_table_8, "S23 - Simulations abundance")
addWorksheet(sup_table_8, "S24 - Simulations damage")

writeData(sup_table_8, "S20 - Bowtie2 benchmarks",     sup_table_8_s1 |> clean_names(case = "sentence"))
writeData(sup_table_8, "S21 - Saturation",              sup_table_8_s2 |> clean_names(case = "sentence"))
writeData(sup_table_8, "S22 - Simulations composition", sup_table_8_s3 |> clean_names(case = "sentence"))
writeData(sup_table_8, "S23 - Simulations abundance",   sup_table_8_s4 |> clean_names(case = "sentence"))
writeData(sup_table_8, "S24 - Simulations damage",      sup_table_8_s5 |> clean_names(case = "sentence"))

saveWorkbook(sup_table_8, file = "results/tables/sup_table_8.xlsx", overwrite = TRUE)
