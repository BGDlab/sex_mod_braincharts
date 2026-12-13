library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(png)
library(grid)

# usage: Rscript compile_comparison_plots.R <fig_path> [pheno_lists_dir] [out_filename]
#   fig_path        dir containing the *_zdiffs.rds files (and where the pdf is saved)
#   pheno_lists_dir dir of phenotype-category .rds lists (default "./pheno_lists")
#   out_filename    pdf filename, saved inside fig_path (default "zdiffs_histogram.pdf")

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 1)
fig_path        <- as.character(args[1])
pheno_lists_dir <- if (length(args) >= 2) as.character(args[2]) else "./pheno_lists"
out_filename    <- if (length(args) >= 3) as.character(args[3]) else "sharing_mod_comparison.pdf"

#gather z-diff rds files
zdiff_files <- list.files(fig_path, pattern = "_zdiffs\\.rds$", full.names = TRUE)
if (length(zdiff_files) == 0) {
  stop("No *_zdiffs.rds files found in ", fig_path)
}
z_df <- map_dfr(zdiff_files, readRDS)

#build phenotype -> category lookup from pheno_lists dir
list_files <- list.files(pheno_lists_dir, pattern = "\\.rds$", full.names = TRUE)
if (length(list_files) == 0) {
  stop("No phenotype-category .rds lists found in ", pheno_lists_dir)
}
pheno_lists <- setNames(lapply(list_files, readRDS),
                         tools::file_path_sans_ext(basename(list_files)))

pretty_labels <- c(
  global_vols         = "Global Vol",
  cortical_vols        = "Regional Vol",
  subcortical_vols     = "Subcortical Vol",
  cortical_surf        = "Regional SA",
  cortical_thickness   = "Regional CT"
)

get_pheno_cat <- function(pheno) {
  hits <- names(pheno_lists)[map_lgl(pheno_lists, ~ pheno %in% .x)]
  if (length(hits) == 0) NA_character_ else hits[1]
}

z_df <- z_df %>%
  mutate(pheno_cat = map_chr(phenotype, get_pheno_cat),
         pheno_cat = recode(pheno_cat, !!!pretty_labels))

#plot
plt_df <- z_df %>%
  pivot_longer(c(z_max, z_mean), names_to = "stat", values_to = "diff") %>%
  mutate(stat = recode(stat, z_max = "max_z", z_mean = "mean_z"))

#exact zeros (cleaned model reproduces the original's scores) & NAs can't go on a log axis - count them separately
z_sum <- plt_df %>%
  group_by(total, stat) %>%
  summarise(n = n(),
            n_na = sum(is.na(diff)),
            n_zero = sum(diff == 0, na.rm = TRUE),
            max_diff = if (all(is.na(diff))) NA_real_ else max(diff, na.rm = TRUE),
            .groups = "drop")
print(as.data.frame(z_sum))
if (any(z_sum$n_na > 0)) {
  print(z_df %>% filter(is.na(z_max) | is.na(z_mean)) %>% select(phenotype, split, total))
  warning("NA z-score differences for the models printed above")
}

pos_df <- plt_df %>% filter(!is.na(diff) & diff > 0)
caption <- paste0("Not shown: ", sum(z_sum$n_zero), " exact zeros, ", sum(z_sum$n_na), " NA (of ", sum(z_sum$n), ")")
if (nrow(pos_df) > 0) {
  plt <- ggplot(pos_df) +
    geom_histogram(aes(x = diff, fill = pheno_cat), position = "identity", alpha = .5, bins = 30) +
    facet_grid(total ~ stat) +
    scale_x_log10() +
    labs(x = "|difference| (log scale)", caption = caption) +
    theme_bw()
} else {
  #nothing to bin: every difference is 0 (or NA)
  plt <- ggplot() +
    annotate("text", x = 0, y = 0, size = 5,
             label = paste0("No nonzero z-score differences between original and cleaned models\n", caption)) +
    theme_void()
}

#gather already-saved centile fan pngs
centfan_files <- sort(list.files(fig_path, pattern = "_centfan\\.png$", full.names = TRUE))

#write histogram + centile fans as pages of one pdf
pdf_path <- file.path(fig_path, out_filename)
pdf(pdf_path, width = 7, height = 7)
print(plt)
for (f in centfan_files) {
  img <- readPNG(f)
  grid.newpage()
  grid.raster(img)
}
dev.off()

message("saved histogram + ", length(centfan_files), " centile fan(s) to ", pdf_path)
