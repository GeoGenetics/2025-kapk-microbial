#!/usr/bin/env Rscript
# Source table and workbook for both complete AMBER partitions.
suppressPackageStartupMessages(library(openxlsx))
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 2) args[[2]] else "results"
source_file <- if (length(args)) args[[1]] else "../wf/binning/catalogue.tsv"
x <- read.delim(source_file, check.names = FALSE, colClasses = "character",
                na.strings = c("", "NA"), quote = "", comment.char = "")
stopifnot(nrow(x) == 185, !anyDuplicated(x$Name),
          all(x$Name == paste(x$collection, x$bin, sep = "__")),
          sum(x$collection == "119_50") == 53, sum(x$collection == "long_unmerged") == 132,
          x$sha256[x$Name == "119_50__bin_32"] == "48138051d5a42b9c562197f9d84bb4ee13f9f376f0ba822247a86a4149820b9b",
          x$sha256[x$Name == "long_unmerged__bin_93"] == "21b5576daf4209510f93a87ea85e599fba6ff0c3b8cf0403b77a0b034af8b45c")
cols <- c("bp","contigs","completeness","contamination","general","specific",
          "n50","longest","coding_density","cds","gc_fraction","mean_coverage",
          "AMBER_amplitude_5p","AMBER_amplitude_3p","AMBER_ct_1p","AMBER_ga_1p",
          "gunc_css","gunc_contamination_portion","gunc_reference_rep_score")
x[cols] <- lapply(x[cols], as.numeric)
stopifnot(all(is.finite(x$completeness)), all(is.finite(x$contamination)))
x$tier <- ifelse(x$meets_90_5 == 1, "≥90 / <5",
                 ifelse(x$meets_50_10 == 1, "≥50 / <10", "Below"))
x$figure <- ifelse(x$Name %in% c("119_50__bin_32", "long_unmerged__bin_93"), "Fig. 7", "")
labels <- c(collection = "Assembly", bin = "Bin", figure = "Figure", tier = "Thresholds (%)",
            completeness = "Completeness (%)", contamination = "Contamination (%)",
            model = "Selected CheckM2 model", bp = "Length (bp)", contigs = "Contigs",
            n50 = "N50 (bp)", longest = "Largest contig (bp)", gc_fraction = "GC fraction",
            mean_coverage = "Mean coverage", cds = "Coding sequences", coding_density = "Coding density",
            AMBER_ct_1p = "5′ C→T frequency", AMBER_ga_1p = "3′ G→A frequency",
            AMBER_amplitude_5p = "5′ amplitude", AMBER_amplitude_3p = "3′ amplitude",
            AMBER_damage_class = "AMBER damage class", general = "General (%)", specific = "Specific (%)")
annotated <- any(!is.na(x$taxonomy))
if (annotated) {
  stopifnot(all(!is.na(x$taxonomy) == (x$meets_50_10 == 1)),
            all(!is.na(x$gunc_pass) == (x$meets_50_10 == 1)))
  labels <- c(labels, taxonomy = "GTDB-Tk classification", gunc_pass = "GUNC pass",
              gunc_level = "GUNC rank", gunc_css = "Clade separation score",
              gunc_contamination_portion = "Contamination portion",
              gunc_reference_rep_score = "Reference representation",
              gtdb_filter = "GTDB-Tk alignment exclusion")
}
labels <- c(labels, AMBER = "AMBER release", sha256 = "Raw FASTA SHA-256")
# The catalogue keeps the commits that made the bins: 22bd6ea (as bd342d7) for
# 119_50 and b95f539 (as ff49354) for long_unmerged. Both are in the v1.1.0
# history. A v1.1.0 rerun reproduced bin_93 and 377 of 381 bin_32 contigs.
stopifnot(all(x$AMBER %in% c("bd342d7", "ff49354")))
x$AMBER <- "v1.1.0"
d <- x[names(labels)]
names(d) <- unname(labels)
wb <- createWorkbook(creator = "Antonio Fernandez Guerra")
s <- "S19 - MAG quality"
addWorksheet(wb, s, gridLines = FALSE)
notes <- c("Supplementary Table 19 | Genome bins recovered from the original 119_50 library and the pooled long-extraction libraries",
           "Each row represents one unpolished bin. The 119_50 and long_unmerged assemblies share sample material. Bin numbers apply within an assembly.",
           "Thresholds give CheckM2 completeness and contamination. The higher tier is shown separately. AMBER frequencies and amplitudes are proportions from binning, independent of the polished-genome analysis. AMBER v1.1.0 is archived at https://doi.org/10.5281/zenodo.25560254.")
if (annotated) notes[2] <- paste(notes[2], "GTDB-Tk and GUNC were run only for bins meeting the lower thresholds.")
notes <- c(notes[1], paste(notes[2:3], collapse = " "))
for (i in seq_along(notes)) {
  writeData(wb, s, notes[i], startRow = i)
  mergeCells(wb, s, cols = 1:14, rows = i)
  addStyle(wb, s, createStyle(fontSize = if (i == 1) 12 else 10,
           textDecoration = if (i == 1) "bold" else NULL, valign = "center",
           wrapText = TRUE), rows = i, cols = 1)
}
setRowHeights(wb, s, 1:3, c(26,60,34))
header <- createStyle(fgFill = "#D9E1F2", textDecoration = "bold",
                      border = "Bottom", valign = "center", wrapText = TRUE)
writeData(wb, s, d, startRow = 3, withFilter = TRUE, headerStyle = header)
width <- rep(17, ncol(d))
width[names(labels) %in% c("collection","tier","AMBER_damage_class")] <- 22
width[names(labels) == "model"] <- 37
width[names(labels) == "taxonomy"] <- 80
width[names(labels) == "sha256"] <- 74
width[names(labels) == "gtdb_filter"] <- 62
setColWidths(wb, s, seq_along(width), width)
addStyle(wb, s, createStyle(numFmt = "0.00"), rows = 4:(3+nrow(d)), cols = c(5,6,21,22), gridExpand = TRUE)
addStyle(wb, s, createStyle(numFmt = "0.0000"), rows = 4:(3+nrow(d)), cols = 16:19, gridExpand = TRUE)
addStyle(wb, s, createStyle(textDecoration = "bold", fgFill = "#E5F1EC"),
         rows = which(x$figure != "")+3, cols = seq_along(d), stack = TRUE, gridExpand = TRUE)
freezePane(wb, s, firstActiveRow = 4, firstActiveCol = 3)
dir.create(file.path(root, "mag_quality"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(root, "tables"), recursive = TRUE, showWarnings = FALSE)
file.copy(source_file, file.path(root, "mag_quality", "mag_quality_table.tsv"), overwrite = TRUE) |> stopifnot()
saveWorkbook(wb, file.path(root, "tables", "sup_table_7.xlsx"), overwrite = TRUE)
print(table(x$collection, x$tier))
# Make the worksheet readable by Excel and streaming XLSX readers alike.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
finish <- file.path(dirname(normalizePath(script)), "finish_mag_table.py")
last <- paste0(int2col(ncol(d)), 3 + nrow(d))
stopifnot(system2("python3", c(shQuote(finish),
   shQuote(file.path(root, "tables", "sup_table_7.xlsx")), last)) == 0L)
