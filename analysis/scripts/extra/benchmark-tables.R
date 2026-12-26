# Summarise the runs on synthetic metagenomes into the tables behind Extended Data Figs. 6-9.
# The runs (data/sims, 170 GB) are not published; the tables are in source-data/.
# Usage: Rscript scripts/extra/benchmark-tables.R SIMS_DIR SATURATION_TSV DAMAGE_CSV
suppressPackageStartupMessages({library(data.table); library(parallel)})
a <- commandArgs(TRUE); sims <- a[1]; out <- "source-data"; cores <- 8
dir.create(out, showWarnings = FALSE)
breadths <- c(0, 0.01, 0.02, 0.05, 0.1)
runs <- CJ(wf = c("raw", "standard"), k = c(50, 100, 250, 500, 1000), ani = 90:95)
path <- function(d, r) file.path(sims, d, r$wf, paste0("k", r$k), r$ani)
each <- function(f) rbindlist(mclapply(seq_len(nrow(runs)), function(i) f(runs[i]), mc.cores = cores))
round_half_up <- function(x) floor(x + 0.5)

tax <- fread(file.path(sims, "cdata/hires-organelles-viruses.tax.tsv"), header = FALSE, sep = "\t")
tax <- unique(tax[, .(reference = V1, species = sub(".*;", "", V2))])
truth <- rbindlist(lapply(list.files(file.path(sims, "baseline-v4"), "tsv$", full.names = TRUE), fread))
truth <- truth[, .(label = Community, reference = sub(".*----", "", Taxon), abundance = Perc_rel_abund / 100)]
truth <- merge(truth, tax, by = "reference")
truth_sp <- truth[, .(truth = sum(abundance)), by = .(label, species)]

mapped <- each(function(r) {
  x <- fread(file.path(path("taxonomic-profiling-summary", r), "tp-mapping-filtered.summary.tsv.gz"),
             select = c("reference", "label", "breadth", "tax_abund_read", "tax_abund_tad"))
  cbind(r, merge(x, tax, by = "reference"))
})
stopifnot(nrow(unique(mapped[, .(wf, k, ani)])) == nrow(runs))

# Species detection. `recall` counts a species as missed only if no run found it at that breadth,
# as in the published figure; `recall_per_run` counts the species missed by each run.
key <- c("wf", "k", "ani", "breadth_min", "label")
detection <- rbindlist(lapply(breadths, function(b) {
  s <- unique(mapped[breadth >= b, .(wf, k, ani, label, species)])[, breadth_min := b]
  s <- merge(s, truth_sp[, .(label, species, present = TRUE)], by = c("label", "species"), all.x = TRUE)
  any_run <- unique(s[present == TRUE, .(label, species)])[, .(found = .N), by = label]
  n <- s[, .(tp = sum(!is.na(present)), fp = sum(is.na(present))), by = key]
  n <- merge(n, truth_sp[, .(species = .N), by = label], by = "label")
  merge(n, any_run, by = "label")
}))
detection[, `:=`(precision = tp / (tp + fp), recall = tp / (tp + species - found), recall_per_run = tp / species)]
fwrite(detection[wf == "standard", !c("wf")], file.path(out, "synthetic-detection.tsv"), sep = "\t")

mapped[, reads := as.numeric(fifelse(tax_abund_tad == 0, tax_abund_read, tax_abund_tad))]
# Species abundance: standard workflow against the raw workflow and against the truth.
abundance <- rbindlist(lapply(breadths, function(b) {
  x <- mapped[breadth >= b, .(n = mean(reads)), by = .(wf, k, ani, label, species)][, n := round_half_up(n)]
  x[, `:=`(p = n / sum(n), breadth_min = b), by = .(wf, k, ani, label)]
}))
ab <- merge(abundance[wf == "standard"], abundance[wf == "raw", .(k, ani, label, species, breadth_min, raw = p)],
            by = c("k", "ani", "label", "species", "breadth_min"))
ab <- merge(ab, truth_sp, by = c("label", "species"), all.x = TRUE)
ab <- ab[, .(error_raw = median(abs(p - raw) * 100), error_truth = median(abs(p - truth) * 100, na.rm = TRUE)),
         by = .(k, ani, breadth_min, label)]
fwrite(ab, file.path(out, "synthetic-abundance.tsv"), sep = "\t")

# Damage: standard workflow against the estimates the metagenomes were made from.
meta <- fread("data/cdata/KapK-cdata-manuscript-20221211.tsv")[, .(sample = substr(label, 1, 10), label = figure_names)]
base <- fread(a[3], select = c("sample", "reference", "damage"))
base <- merge(merge(base, meta, by = "sample")[, .(label, reference, truth = damage)],
              unique(truth[, .(label, reference)]), by = c("label", "reference"))
damage <- each(function(r) {
  f <- list.files(path("taxonomic-profiling-dmg", r), "tp-mdmg.*weight-1.csv.gz$", full.names = TRUE, recursive = TRUE)
  f <- f[grepl("local", f)]
  if (r$wf != "standard") return(NULL)
  x <- rbindlist(lapply(f, fread, select = c("sample", "tax_id", "damage", "significance")))
  cbind(r, x[significance >= 2, .(label = sample, reference = tax_id, damage)])
})
damage <- merge(damage, mapped[, .(wf, k, ani, label, reference, breadth)], by = c("wf", "k", "ani", "label", "reference"))
damage <- merge(damage, base, by = c("label", "reference"))
dm <- rbindlist(lapply(breadths, function(b) damage[breadth >= b,
  .(breadth_min = b, mean_error = mean(abs(damage - truth)), median_error = median(abs(damage - truth))), by = .(k, ani, label)]))
fwrite(dm, file.path(out, "synthetic-damage.tsv"), sep = "\t")

fwrite(fread(a[2]), file.path(out, "alignment-saturation.tsv"), sep = "\t")
