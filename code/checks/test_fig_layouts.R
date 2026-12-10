### Render every format_figures.Rmd layout from dummy data ###
# Builds stand-ins for each saved plot object with the same code paths (plot_cv_brain(),
# gamlssTools::make_centile_fan(), the same ggplot recipes), then runs them through the shared
# layouts in code/fig_specs.R. Use it to tune layouts locally; the real figures come from
# format_figures.Rmd on the cluster.
#
# Run from the repo root:  Rscript code/checks/test_fig_layouts.R
# Output: figs/test_layouts/fig{1,2,3,5}.pdf (+ .png previews at 300 dpi)

suppressPackageStartupMessages({
  library(tidyverse)
  library(cowplot)
  library(gamlss)
  library(gamlssTools)
  library(ggseg)
  library(ggsegTissue)
})
set.seed(1)

source("code/plot_cv_brain.R")
source("code/fig_specs.R")
source("code/fig_panels.R")   # panels format_figures.Rmd styles itself

# real palettes need ggthemes; fall back to look-alikes so the layout test still runs without it
has_ggthemes <- requireNamespace("ggthemes", quietly = TRUE)
pal_orange_blue <- if (has_ggthemes) "ggthemes::Orange-Blue Diverging" else "grDevices::Blue-Red 3"
pal_gold_purple <- if (has_ggthemes) "ggthemes::Gold-Purple Diverging" else "grDevices::Purple-Brown"

out_dir <- "figs/test_layouts"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- dummy brain data in plot_cv_brain()'s input format ----

ctx_labels <- unique(na.omit(as.data.frame(dk_fill$data)$label))
sub_labels <- c("Left-Thalamus-Proper", "Right-Thalamus-Proper", "Left-Caudate", "Right-Caudate",
                "Left-Putamen", "Right-Putamen", "Left-Pallidum", "Right-Pallidum",
                "Left-Hippocampus", "Right-Hippocampus", "Left-Amygdala", "Right-Amygdala",
                "Left-VentralDC", "Right-VentralDC")
glob_labels <- c("cGM", "sGM", "WM", "Cerebellum")

cat_levels <- c("Global Vol", "Regional Vol", "Regional SA", "Regional CT", "Subcortical Vol")
brain_rows <- bind_rows(
  tibble(pheno_cat = "Global Vol", label = glob_labels),
  expand_grid(pheno_cat = c("Regional Vol", "Regional SA", "Regional CT"), label = ctx_labels),
  tibble(pheno_cat = "Subcortical Vol", label = sub_labels)
) %>%
  mutate(pheno_cat = factor(pheno_cat, levels = cat_levels))

dummy_brain_df <- function(fill_fun, facet_var = "cv_sample", facet_levels = "B") {
  expand_grid(brain_rows, !!facet_var := factor(facet_levels)) %>%
    mutate(value = fill_fun(n()),
           sig_fdr = runif(n()) < 0.6)
}

# ---- Fig 1 stand-ins ----

# centile fan from a small gamlss fit, same make_centile_fan() call as format_figures.Rmd
n <- 1500
fan_df <- tibble(
  sexMale = rbinom(n, 1, .5),
  logAge_days = log10(runif(n, 280, 100 * 365.25 + 280))
) %>%
  mutate(sexMale_x_logAge = sexMale * logAge_days,
         sGMV = 4e4 + 2e4 * sin((logAge_days - 2.4) * 1.6) + 3e3 * (sexMale == 1) +
           rnorm(n, 0, 4500))
fan_mod <- gamlss(sGMV ~ pb(logAge_days) + sexMale + sexMale_x_logAge,
                  sigma.formula = ~ pb(logAge_days) + sexMale,
                  data = fan_df, family = NO, trace = FALSE)
sim_df <- sim_data(fan_df, "logAge_days", factor_var = "sexMale",
                   special_term = "sexMale_x_logAge = sexMale * logAge_days")

make_fan <- function(show_points) {
  make_centile_fan(gamlssModel = fan_mod, df = fan_df, x_var = "logAge_days",
                   color_var = "sexMale", get_peaks = TRUE,
                   desiredCentiles = c(0.05, 0.25, 0.5, 0.75, 0.95),
                   sim_data_list = sim_df, label_centiles = "legend",
                   show_points = show_points,
                   x_axis = "log_lifespan_fetal",
                   point_color_manual = c('0' = "#F4A15BFF", '1' = "#8CB3D1FF"),
                   color_manual = c('0' = "#c05f0d", '1' = "#38688D"),
                   color_name = "Sex", color_labels = c("Female", "Male"))
}
fan_raw <- make_fan(TRUE)

agebysex_brain <- plot_cv_brain(df = dummy_brain_df(\(k) rbeta(k, 1, 25)), fill_var = value,
                                fill_name = "S", fill_color = "grDevices::Greens 2",
                                fill_limits = c(0, 0.1), return_plt = FALSE,
                                height_list = c(1.03, 4.5, .93), direction = -1)

# ---- Fig 2 stand-ins ----

fan_tbv_raw <- make_fan(FALSE)
traject <- tibble(logAge_days = seq(log10(280), log10(100 * 365.25 + 280), length.out = 300)) %>%
  mutate(centile_M_minus_F = 2500 * sin(logAge_days * 2) + 500,
         logcv_M_div_F = 0.05 * cos(logAge_days * 1.5))

sex_brain <- plot_cv_brain(df = dummy_brain_df(\(k) rbeta(k, 1.2, 15)), fill_var = value,
                           fill_name = "S", fill_color = "grDevices::Greens 2",
                           fill_limits = c(0, 0.2), return_plt = FALSE, direction = -1,
                           legend_position = "bottom")
dom_brain <- plot_cv_brain(df = dummy_brain_df(\(k) rnorm(k, 0, 5000)), fill_var = value,
                           fill_name = "Sex Difference (Std.)",
                           fill_color = pal_orange_blue,
                           fill_limits = c(-12000, 12000), return_plt = FALSE,
                           legend_position = "bottom")
sig_brain <- plot_cv_brain(df = dummy_brain_df(\(k) rnorm(k, 0, 1500)), fill_var = value,
                           fill_name = "Sex Difference (Std.)",
                           fill_color = pal_orange_blue,
                           fill_limits = c(-3500, 3500), return_plt = FALSE,
                           legend_position = "bottom")

# ---- Fig 3 stand-ins (recipes from review_trajectories.Rmd) ----

group_values <- c("F_diverging" = "#9E3D22FF", "F_converging" = "#C06636FF", "F_to_M" = "#E8B960FF",
                  "M_to_F" = "#528AA9", "M_converging" = "#426f89", "M_diverging" = "#154063",
                  "Complex" = "gray40", "NS" = "gray75")
group_labels <- c("Female Diverging", "Female Converging", "Female to Male Bias",
                  "Male to Female Bias", "Male Converging", "Male Diverging", "Complex", "Stable")
group_fill_scale <- scale_fill_manual(values = group_values, breaks = names(group_values),
                                      labels = group_labels, name = "Group", na.value = "gray90")
group_color_scale <- scale_colour_manual(values = group_values, breaks = names(group_values),
                                         labels = group_labels, name = "Group", na.value = "gray90")
parent_of <- function(g) factor(case_when(
  g == "NS" ~ "Stable",
  g %in% c("F_diverging", "M_diverging") ~ "Diverging",
  g %in% c("F_converging", "M_converging") ~ "Converging",
  g %in% c("M_to_F", "F_to_M") ~ "Switch",
  TRUE ~ "Complex"), levels = c("Diverging", "Converging", "Switch", "Stable", "Complex"))

group_df <- dummy_brain_df(\(k) factor(sample(names(group_values), k, replace = TRUE,
                                               prob = c(3, 2, 1, 1, 2, 3, 1, 6)),
                                        levels = names(group_values)))
group_brain <- plot_cv_brain(group_df, value, "Group", fill_limits = names(group_values),
                             height_list = c(1.03, 4.5, .93), return_plt = FALSE,
                             fill_values = group_values)
for (i in 1:3) group_brain[[i]] <- group_brain[[i]] + group_fill_scale

cent_barplot <- group_df %>%
  filter(pheno_cat != "Ventricular Vol") %>%
  mutate(parent_group = parent_of(value)) %>%
  count(pheno_cat, parent_group, cent_group = value) %>%
  group_by(pheno_cat) %>% mutate(pct = n / sum(n)) %>% ungroup() %>%
  ggplot() +
  geom_bar(aes(x = parent_group, y = pct, fill = cent_group), stat = "identity") +
  facet_wrap(~pheno_cat, nrow = 1) +
  scale_y_continuous(labels = scales::percent) +
  group_fill_scale +
  guides(x = guide_axis(angle = 45)) +
  labs(y = "Percentage") +
  theme_linedraw() +
  theme(axis.title.x = element_blank(), legend.position = "bottom")

ages <- seq(280, 100 * 365.25 + 280, length.out = 120)
traj_df <- group_df %>%
  filter(value != "Complex") %>%
  slice_sample(n = 120) %>%
  mutate(pheno = row_number(), parent_group = parent_of(value), amp = rnorm(n(), 1, .3)) %>%
  expand_grid(age_days = ages) %>%
  mutate(shape = case_when(parent_group == "Diverging" ~ age_days / max(ages),
                           parent_group == "Converging" ~ 1 - age_days / max(ages),
                           parent_group == "Switch" ~ 1 - 2 * age_days / max(ages),
                           TRUE ~ 0),
         sign = ifelse(str_starts(value, "M"), 1, -1),
         centile_M_minus_F_agez = sign * amp * shape * 2 + rnorm(n(), 0, .1))
cent_traj_group <- traj_df %>%
  ggplot(aes(x = age_days, y = centile_M_minus_F_agez, color = value)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey20") +
  geom_line(aes(group = pheno), alpha = .2) +
  facet_wrap(~parent_group, nrow = 1) +
  geom_smooth(method = "gam", se = FALSE, formula = y ~ s(x, bs = "cs")) +
  group_color_scale +
  reformat_x(traj_df$age_days) +
  theme_linedraw() +
  theme(legend.position = "none") +
  labs(y = "Std. Median Sex Difference")

elbow <- tibble(k = 2:10, sil = c(.52, .41, .37, .33, .31, .3, .28, .27, .26)) %>%
  ggplot(aes(k, sil)) + geom_line() + geom_point() +
  theme_linedraw() + labs(title = "Elbow", y = "Average\nSilhouette Width", x = "Number of Clusters")

medoid_df <- expand_grid(cluster = 1:2, age_days = ages) %>%
  mutate(pheno = cluster, centile_M_minus_F_z = ifelse(cluster == 1, 1, -1) * age_days / max(ages) * 2,
         cluster_label = paste("Cluster", cluster, "Medoid Trajectory"))

# ---- Fig 5 stand-ins (recipes from review_centile_test.Rmd) ----

dx_levels <- paste("Dx", LETTERS[1:6])
dx_brain <- plot_cv_brain(df = dummy_brain_df(\(k) rnorm(k, 0, .2), "dx_tested", dx_levels) %>%
                            filter(pheno_cat != "Global Vol"),
                          fill_var = value, fill_name = "S",
                          fill_color = pal_gold_purple, fill_limits = c(-.5, .5),
                          facet_var = "dx_tested", height_list = c(5, 1.1), return_plt = FALSE,
                          include_global = FALSE, keep_levels = TRUE, direction = -1,
                          rel_widths = c(6, .5))

glob_phenos <- c("total.SA", "mean.CT", "CBV", "CSF", "GMV", "sGMV", "WMV", "TBV")
dx_bxplt <- expand_grid(dx_tested = dx_levels, pheno = glob_phenos, control = c("CN", "PT"), i = 1:40) %>%
  mutate(std_score_full = rnorm(n(), ifelse(control == "PT", -.3, 0))) %>%
  ggplot(aes(x = pheno, y = std_score_full, color = control)) +
  geom_hline(yintercept = 0, color = "darkgray", linetype = "dashed") +
  geom_boxplot(outlier.size = .5) +
  facet_wrap(~dx_tested, nrow = 2) +
  scale_x_discrete(labels = c("total.SA" = "Total SA", "mean.CT" = "Mean CT", "CBV" = "Cerebellum",
                              "CSF" = "CSF", "GMV" = "Cortical GM", "sGMV" = "Subcortical GM",
                              "WMV" = "WM", "TBV" = "TBV")) +
  scale_color_manual(values = c('PT' = "#D9B523FF", 'CN' = "#6C568CFF"),
                     labels = c("CN" = "Control", "PT" = "Patient"), name = NULL) +
  theme_linedraw() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
        axis.title.x = element_blank(), legend.position = "bottom") +
  labs(y = "Centile Z-score")

cent_disagree_plt <- expand_grid(dx_tested = dx_levels, pheno_cat = cat_levels) %>%
  mutate(n = rpois(n(), 4)) %>% uncount(n) %>%
  mutate(sig_mod = factor(sample(c("full", "null"), n(), TRUE), levels = c("full", "null"))) %>%
  ggplot() +
  geom_bar(aes(x = pheno_cat, fill = sig_mod)) +
  scale_fill_manual(labels = c("full" = "Sex-Moderated", "null" = "Sex-Intercept Only"),
                    values = c("full" = "#216936FF", "null" = "#A8BFAAFF")) +
  facet_wrap(~dx_tested, nrow = 1) +
  theme_linedraw() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1), legend.position = "bottom") +
  labs(y = "Incongruous IDPs", x = "", fill = "Brain Chart \nModel")

# ---- round-trip the saved-object stand-ins through RDS, like format_figures.Rmd ----
# (fresh environments for the brain plots' outline_key() lookup are covered by fig_specs.R)
rt <- function(x) { f <- tempfile(fileext = ".rds"); saveRDS(x, f); readRDS(f) }
agebysex_brain <- rt(agebysex_brain); sex_brain <- rt(sex_brain); dom_brain <- rt(dom_brain)
sig_brain <- rt(sig_brain); group_brain <- rt(group_brain); dx_brain <- rt(dx_brain)
cent_barplot <- rt(cent_barplot); cent_traj_group <- rt(cent_traj_group); elbow <- rt(elbow)
dx_bxplt <- rt(dx_bxplt); cent_disagree_plt <- rt(cent_disagree_plt)

# ---- the panels format_figures.Rmd styles itself ----

panels1 <- fig1_panels(fan_raw)
panels2 <- fig2_panels(fan_tbv_raw, traject)
panels3 <- fig3_panels(elbow, medoid_df)

# ---- layouts + save ----

# text sizes and line weights actually drawn, read from the grob tree (pt)
spec_report <- function(name, fig) {
  fs <- c(); lw <- c()
  walk <- function(g, fontsize = 12, cex = 1) {
    gp <- g$gp
    if (!is.null(gp$fontsize)) fontsize <- gp$fontsize
    if (!is.null(gp$cex)) cex <- cex * gp$cex
    if (inherits(g, "text") && length(g$label) && any(nzchar(as.character(g$label))))
      fs <<- c(fs, fontsize * cex)
    if (!is.null(gp$lwd) && !inherits(g, c("text", "titleGrob")) &&
        (is.null(gp$col) || any(!is.na(gp$col) & gp$col != "transparent")))
      lw <<- c(lw, setNames(gp$lwd[gp$lwd > 0] * 0.75,          # lwd 1 = 1/96 in = 0.75 pt
                            rep(paste(class(g)[1], g$name), sum(gp$lwd > 0))))
    kids <- c(if (inherits(g, "gtable")) g$grobs, g$children)
    for (k in kids) walk(k, fontsize, cex)
  }
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  walk(cowplot::as_grob(fig$plot))
  message(sprintf("%s: text %.1f-%.1f pt (spec 6-9); thinnest line %.2f pt (spec >= 0.28)",
                  name, min(fs), max(fs), min(lw)))
  thin <- lw[lw < 0.28 - 1e-6]
  if (length(thin)) message("  lines under 0.28 pt: ",
                            paste(unique(sub("\\.\\d+$", "", names(thin))), collapse = ", "))
}

render <- function(name, fig) {
  spec_report(name, fig)
  pdf <- save_fig(name, fig$plot, height = fig$height, dir = out_dir, tiff = FALSE)
  ggsave(file.path(out_dir, paste0(name, ".png")), fig$plot, width = FIG_W2, height = fig$height,
         units = "in", dpi = 300, device = ragg::agg_png, bg = "white")
  message(name, ": ", FIG_W2, " x ", fig$height, " in -> ", pdf)
}

render("fig1", layout_fig1(panels1$fan, agebysex_brain))
render("fig2", layout_fig2(panels2$fan, panels2$sexdiff, panels2$var, sex_brain, dom_brain, sig_brain))
render("fig3", layout_fig3(group_brain, cent_barplot, cent_traj_group, panels3$elbow, panels3$medoid))
render("fig5", layout_fig5(dx_brain, dx_bxplt, cent_disagree_plt))

# one 1200 dpi TIFF, to check the export works and see the file size
f1 <- layout_fig1(panels1$fan, agebysex_brain)
tiff_path <- file.path(out_dir, "fig1.tiff")
ggsave(tiff_path, f1$plot, width = FIG_W2, height = f1$height, units = "in", dpi = 1200,
       device = ragg::agg_tiff, compression = "lzw", bg = "white")
message("fig1.tiff: ", round(file.size(tiff_path) / 1e6, 1), " MB")
