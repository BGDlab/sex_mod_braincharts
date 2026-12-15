# Compile the supplemental PDFs, one PDF per run (arg 1):
#   fans_log_FALSE     centile fans, log age, uncorrected models (points shown)
#   fans_log_TRUE      centile fans, log age, total-size-corrected models (no points)
#   fans_linear_FALSE  centile fans, linear age, uncorrected models (points shown)
#   fans_linear_TRUE   centile fans, linear age, total-size-corrected models (no points)
#   sexdiff            sex differences in median & variability trajectories (total-corrected test models)
# Fan pages tile the PNGs written by replot_centiles.R: one landscape page per pheno,
#   row 1 = train A | test B, row 2 = train B | test A (test models are refit from the other split's training model)
# Optional env var SUPP_PDF_N limits the run to the first N phenos (for checking layouts)
set.seed(99999)

library(grid)
library(png)
library(data.table)
library(ggplot2)
library(dplyr)
library(gamlssTools) # format_x_axis()
library(cowplot)

base_dir <- "/mnt/isilon/bgdlab_processing/Margaret/sex_mod_pvc"

#GET ARGS
args <- commandArgs(trailingOnly = TRUE)
which_pdf <- as.character(args[1])
valid <- c("fans_log_FALSE", "fans_log_TRUE", "fans_linear_FALSE", "fans_linear_TRUE", "sexdiff")
if (is.na(which_pdf) || !(which_pdf %in% valid)) {
  stop("arg 1 must be one of: ", paste(valid, collapse = ", "))
}

# get pheno list
sa_list     <- readRDS(file.path(base_dir, "pheno_lists/cortical_surf.rds"))
ct_list     <- readRDS(file.path(base_dir, "pheno_lists/cortical_thickness.rds"))
vol_list    <- readRDS(file.path(base_dir, "pheno_lists/cortical_vols.rds"))
global_list <- readRDS(file.path(base_dir, "pheno_lists/global_vols.rds"))
sub_list    <- readRDS(file.path(base_dir, "pheno_lists/subcortical_vols.rds"))
pheno_list  <- c(global_list, sub_list, vol_list, sa_list, ct_list)

n_lim <- suppressWarnings(as.integer(Sys.getenv("SUPP_PDF_N", "")))
if (!is.na(n_lim)) {
  message(sprintf("SUPP_PDF_N=%d: only plotting the first %d phenos", n_lim, n_lim))
  pheno_list <- head(pheno_list, n_lim)
}

out_dir <- file.path(base_dir, "figs/supp_pdfs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## ---------------------------------------------------------------------------
## Centile fan PDFs
## ---------------------------------------------------------------------------

# Find the replot PNG for a split, role (train/test), total flag, and axis (log/linear).
# Matches the exact file name so phenos sharing a prefix can't be picked up.
find_png <- function(split, role, total, axis, pheno) {
  pattern <- file.path(
    base_dir,
    sprintf("cv_sample_%s_%s", split, role),
    sprintf("*_total%s*logAgeTRUE_pbmods", total),
    "replot",
    sprintf("%s_%s_%s_plot.png", pheno, toupper(role), axis)
  )
  hits <- Sys.glob(pattern)
  hits <- hits[!grepl("weighted|age2plus", hits)] # just main analyses
  if (length(hits) > 1) {
    warning(sprintf("%d PNGs match %s; using %s", length(hits), pattern, hits[1]))
  }
  if (length(hits) == 0) NA_character_ else hits[1]
}

read_panel <- function(path) {
  if (is.na(path)) return(list(img = NULL, status = "MISSING"))
  img <- tryCatch(readPNG(path, native = FALSE), error = function(e) NULL)
  list(img = img, status = if (is.null(img)) "READ ERROR" else "ok")
}

make_fan_pdf <- function(axis, total) {
  axis_lab  <- if (axis == "log") "logAge" else "linearAge"
  total_lab <- if (total == "TRUE") "_totalCorrected" else ""
  output_pdf <- file.path(out_dir, sprintf("centile_fans_%s%s.pdf", axis_lab, total_lab))

  # panels: row 1 = train A | test B, row 2 = train B | test A
  panels <- list(
    list(split = "A", role = "train", row = 2, col = 1),
    list(split = "B", role = "test",  row = 2, col = 2),
    list(split = "B", role = "train", row = 3, col = 1),
    list(split = "A", role = "test",  row = 3, col = 2)
  )

  # landscape page: header band over a 2x2 grid of 8x5in fans
  pdf(output_pdf, width = 16, height = 11, bg = "white")
  layout_vp <- viewport(layout = grid.layout(3, 2,
                                             heights = unit(c(0.6, 1, 1), c("inches", "null", "null"))))

  written <- 0L
  missing_panels <- character(0)

  for (i in seq_along(pheno_list)) {
    pheno <- pheno_list[i]
    if (i == 1L || i %% 25L == 0L) {
      message(sprintf("Page %d/%d (%s)", i, length(pheno_list), pheno))
    }

    imgs <- lapply(panels, function(p) read_panel(find_png(p$split, p$role, total, axis, pheno)))
    for (j in seq_along(panels)) {
      if (imgs[[j]]$status != "ok") {
        missing_panels <- c(missing_panels, sprintf("%s | %s %s | %s",
                                                    pheno, panels[[j]]$role, panels[[j]]$split, imgs[[j]]$status))
      }
    }
    # skip the page only when no panel is available
    if (all(vapply(imgs, function(x) is.null(x$img), logical(1)))) next

    grid.newpage()
    pushViewport(layout_vp)

    grid.text(pheno, y = unit(0.62, "npc"),
              vp = viewport(layout.pos.row = 1, layout.pos.col = 1:2),
              gp = gpar(fontsize = 18, fontface = "bold"))

    for (j in seq_along(panels)) {
      vp <- viewport(layout.pos.row = panels[[j]]$row, layout.pos.col = panels[[j]]$col)
      if (!is.null(imgs[[j]]$img)) {
        grid.raster(imgs[[j]]$img, vp = vp)
      } else {
        grid.text(sprintf("(%s plot %s for cv_sample_%s_%s)",
                          panels[[j]]$role, imgs[[j]]$status, panels[[j]]$split, panels[[j]]$role),
                  vp = vp, gp = gpar(fontsize = 12, fontface = "italic", col = "grey40"))
      }
    }

    written <- written + 1L
    rm(imgs)
    gc(verbose = FALSE)
  }

  dev.off()

  message(sprintf("Wrote %d of %d pages to %s", written, length(pheno_list), output_pdf))
  if (length(missing_panels) > 0) {
    message(sprintf("%d panels missing or unreadable:", length(missing_panels)))
    for (m in missing_panels) message("  ", m)
  }
}

## ---------------------------------------------------------------------------
## Sex-difference trajectory PDF
## ---------------------------------------------------------------------------

# y-limits spanning at least [-0.1, 0.1], widened to fit the data if needed.
min_ylim <- function(x) c(min(x, -0.1, na.rm = TRUE), max(x, 0.1, na.rm = TRUE))

# Bottom legend of a plot. ggplot2 >= 3.5 has one guide box per side, and cowplot < 1.1.3's
# get_legend() returns the first ("guide-box-right"), which is empty for a bottom legend;
# so take the box by name ("guide-box" in older ggplot2).
# ggplotGrob() opens a page on the current device, so build it on a throwaway device, not the PDF.
bottom_legend <- function(p) {
  old <- grDevices::dev.cur()
  grDevices::pdf(NULL)
  on.exit({ grDevices::dev.off(); if (old > 1) grDevices::dev.set(old) })
  g <- ggplotGrob(p)
  i <- which(g$layout$name %in% c("guide-box-bottom", "guide-box"))
  if (length(i) == 0) stop("plot has no bottom legend")
  g$grobs[[i[1]]]
}

make_sexdiff_pdf <- function() {
  output_pdf <- file.path(out_dir, "sex_diff_trajectories.pdf")
  png_dir <- file.path(base_dir, "figs/trajectory_plts")
  dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)

  csv_path <- file.path(base_dir, "cv_sample_?_test/*totalTRUE*")

  pdf(output_pdf, width = 8, height = 10, bg = "white")
  written <- 0L

  for (pheno in pheno_list) {
    f_list <- Sys.glob(file.path(csv_path, "cent_csvs", sprintf("%s_uniform_sexdiffs.csv", pheno)))
    f_list <- f_list[!grepl("weighted|age2plus|runnerup", f_list)] # just main analyses
    if (length(f_list) == 0) {
      warning(sprintf("no sex-diff csvs found for %s - skipping", pheno))
      next
    } else if (length(f_list) == 1) {
      warning(sprintf("only 1 sex-diff csv found for %s: %s", pheno, f_list))
    }
    # get split
    names(f_list) <- sub(".*cv_sample_(.).*", "\\1", f_list)
    df <- rbindlist(lapply(f_list, fread), idcol = "split", use.names = TRUE)

    med_diff_plt <- ggplot(df) +
      geom_hline(yintercept = 0, color = "gray20", linetype = "dashed") +
      geom_line(aes(x = logAge_days, y = centile_M_minus_F_agez, color = split)) +
      format_x_axis("log_lifespan_fetal", df$logAge_days) +
      labs(color = "Split-Half",
           y = "Sex Difference in Median Trajectory",
           x = "Age at Scan (years)") +
      theme_minimal() +
      theme(legend.position = "none") +
      coord_cartesian(ylim = min_ylim(df$centile_M_minus_F_agez))

    var_diff_plt <- ggplot(df) +
      geom_hline(yintercept = 0, color = "gray20", linetype = "dashed") +
      geom_line(aes(x = logAge_days, y = logcv_M_div_F, color = split)) +
      format_x_axis("log_lifespan_fetal", df$logAge_days) +
      labs(color = "Split-Half",
           y = "Sex Difference in Variability Trajectory",
           x = "Age at Scan (years)") +
      theme_minimal() +
      theme(legend.position = "bottom") +
      coord_cartesian(ylim = min_ylim(df$logcv_M_div_F))

    shared_legend <- bottom_legend(var_diff_plt)
    var_diff_plt <- var_diff_plt + theme(legend.position = "none")

    p <- plot_grid(
      med_diff_plt,
      var_diff_plt,
      shared_legend,
      ncol = 1,
      nrow = 3,
      rel_heights = c(1, 1, .05)
    )

    # add a title so each pdf page is identifiable by pheno
    p <- plot_grid(
      ggdraw() + draw_label(pheno, fontface = "bold"),
      p,
      ncol = 1,
      rel_heights = c(0.05, 1)
    )

    ggsave(file.path(png_dir, sprintf("%s.png", pheno)), p, width = 8, height = 10, dpi = 300, bg = "white")

    print(p)
    written <- written + 1L
  }

  dev.off()
  message(sprintf("Wrote %d of %d pages to %s", written, length(pheno_list), output_pdf))
}

## ---------------------------------------------------------------------------
## Run
## ---------------------------------------------------------------------------

if (which_pdf == "sexdiff") {
  make_sexdiff_pdf()
} else {
  parts <- strsplit(which_pdf, "_", fixed = TRUE)[[1]] # fans, <log|linear>, <TRUE|FALSE>
  make_fan_pdf(axis = parts[2], total = parts[3])
}
