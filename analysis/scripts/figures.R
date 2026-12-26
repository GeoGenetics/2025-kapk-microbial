# Draw the figures of the paper from the published data.
# Usage, from analysis/: Rscript scripts/figures.R [fig2 fig3 fig4b fig5 fig6 ed3 ... ed9]
# Without arguments it draws all of them. Output: figures/
suppressPackageStartupMessages({library(tidyverse); library(patchwork)})
out <- "figures"
dir.create(out, showWarnings = FALSE)

# Run an analysis script in its own environment and return what it leaves behind.
run <- function(script) {
    env <- new.env(parent = globalenv())
    sys.source(file.path("scripts", script), envir = env)
    env
}
save <- function(plot, name, width, height) {
    ggsave(file.path(out, paste0(name, ".pdf")), plot, width = width, height = height, units = "mm")
    ggsave(file.path(out, paste0(name, ".png")), plot, width = width, height = height, units = "mm", dpi = 300, bg = "white")
    message("Saved ", name)
}
# Put panels together and label them A, B, C.
panels <- function(..., design = NULL, ncol = NULL) {
    plots <- lapply(list(...), function(p) p + theme(plot.tag = element_text(face = "bold")))
    wrap_plots(plots, design = design, ncol = ncol) + plot_annotation(tag_levels = "A")
}
# For scripts that write their own files: keep only the figure of the paper.
keep <- function(main, file, name, ...) {
    tmp <- tempfile("figure")
    main(output_dir = tmp, ...)
    for (x in c(".pdf", ".png")) file.copy(file.path(tmp, paste0(file, x)), file.path(out, paste0(name, x)), overwrite = TRUE)
    message("Saved ", name)
}

k_colors <- c(k50 = "#1f77b4", k100 = "#ff7f0e", k250 = "#2ca02c", k500 = "#d62728", k750 = "#8c564b", k1000 = "#9467bd")
read_benchmark <- function(name) {
    read_tsv(file.path("source-data", name), show_col_types = FALSE) |>
        mutate(k = factor(paste0("k", k), names(k_colors)), ani = factor(ani))
}
violins <- function(data, ylab) {
    ggplot(data, aes(ani, value, fill = k)) +
        geom_violin(position = position_dodge(0.8), alpha = 0.5, linewidth = 0.1) +
        geom_boxplot(position = position_dodge(0.8), outlier.size = 0.5, width = 0.2, linewidth = 0.1) +
        theme_bw(14) +
        theme(legend.position = "top", legend.title = element_blank()) +
        labs(x = "%ANI filtering", y = ylab) +
        scale_fill_manual(values = k_colors)
}

figures <- list(
    fig2 = function() {
        p <- run("04--taxonomic-profiling.R")$results$plots
        save(panels(wrap_elements(p$combined), wrap_elements(p$hdr_combined), ncol = 1), "Figure-2", 250, 300)
    },
    fig3 = function() {
        a <- run("05--sourcetracker.R")$results$plots$biome_classification
        p <- run("06--taxonomic-mag-distribution.R")$results$plots
        save(panels(wrap_elements(a), wrap_elements(p$habitat_metrics), wrap_elements(p$woodcroft),
                    design = "AA\nBC\nBC\nBC"), "Figure-3", 250, 300)
    },
    fig4b = function() save(run("09--biomarkers.R")$results$figures$biomarker_proportions, "Figure-4B", 250, 180),
    fig5 = function() keep(run("08--virome-figures.R")$main, "fig_virome_combined", "Figure-5"),
    fig6 = function() keep(run("07--agp-functional.R")$main, "fig_functional_heatmap", "Figure-6", heatmap_only = TRUE),
    ed3 = function() save(run("01--control-analysis.R")$results, "Extended-Data-Fig-3", 200, 150),
    ed4 = function() {
        r <- run("03--dmg-threshold-selection.R")$results
        b <- r$data$tax_proportions |>
            group_by(label, member_unit, is_dmg) |>
            summarise(abundance = sum(abundance), .groups = "drop") |>
            ggplot(aes(label, abundance, fill = is_dmg)) +
            geom_col(color = "black", linewidth = 0.3, width = 1) +
            geom_hline(yintercept = 0.5, linetype = 2) +
            facet_grid(~member_unit, space = "free", scales = "free_x") +
            scale_fill_manual(values = c("Damaged" = "#CB181D", "Non-damaged" = "#4575B4"), name = NULL) +
            scale_y_continuous(labels = scales::percent) +
            labs(x = NULL, y = "Proportion") +
            theme_bw(12) +
            theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), legend.position = "top")
        save(panels(r$plots$damage, b, ncol = 1), "Extended-Data-Fig-4", 220, 260)
    },
    ed5 = function() save(run("11--reextractions.R")$results$figures$kapk_reextraction, "Extended-Data-Fig-5", 200, 150),
    ed6 = function() {
        p <- read_benchmark("alignment-saturation.tsv") |>
            group_by(k, ani) |>
            summarise(value = median(prop), .groups = "drop") |>
            ggplot(aes(ani, value, color = k, group = k)) +
            geom_line() +
            geom_point(shape = 21, color = "black", fill = "grey", size = 2) +
            scale_y_continuous(labels = scales::percent) +
            scale_color_manual(values = k_colors, name = NULL) +
            labs(x = "Read ANI filter", y = "Proportion of reads saturated") +
            theme_bw(12) +
            theme(legend.position = "bottom")
        save(p, "Extended-Data-Fig-6", 300, 150)
    },
    ed7 = function() {
        d <- read_benchmark("synthetic-detection.tsv") |>
            mutate(F1 = 2 * precision * recall / (precision + recall),
                   F05 = 1.25 * precision * recall / (0.25 * precision + recall)) |>
            pivot_longer(c(precision, recall, F1, F05), names_to = "metric") |>
            mutate(metric = factor(metric, c("precision", "recall", "F1", "F05")))
        save(violins(d, "Value") + geom_hline(yintercept = 0.8, linetype = "dashed") + facet_grid(breadth_min ~ metric),
             "Extended-Data-Fig-7", 300, 150)
    },
    ed8 = function() save(violins(rename(read_benchmark("synthetic-abundance.tsv"), value = error_raw), "Median absolute error") +
        facet_grid(breadth_min ~ .), "Extended-Data-Fig-8", 300, 150),
    ed9 = function() save(violins(rename(read_benchmark("synthetic-damage.tsv"), value = mean_error), "Mean absolute error") +
        facet_grid(breadth_min ~ .), "Extended-Data-Fig-9", 300, 150)
)

wanted <- commandArgs(TRUE)
if (!length(wanted)) wanted <- names(figures)
stopifnot("Unknown figure" = all(wanted %in% names(figures)))
for (f in wanted) figures[[f]]()
