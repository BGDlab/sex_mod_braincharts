### Journal figure specs + shared layouts ###
# Sourced by format_figures.Rmd (real data) and code/checks/test_fig_layouts.R (dummy data),
# so both build figures through the exact same code.
#
# Spec: 2-col width 7.25 in (else <= 5.67 in); depth <= 7.8 in recommended (9 in hard max);
# panel letters 9 pt bold sans; other text 8 pt (6 pt minimum); symbols 6-8 pt;
# lines >= 0.28 pt; line art >= 1200 dpi; no figure titles.
#
# Every figure is built AT its printed size, so the point sizes below are the printed sizes.

library(ggplot2)
library(cowplot)

FIG_W2   <- 7.25   # full 2-column width (in)
FIG_W1   <- 5.67   # max width when not full 2-column
FIG_HMAX <- 7.8    # recommended max depth (legend must still fit in 9 in)

# Myriad if installed where you render, else the closest common sans serif
FIG_FONT <- local({
  wanted <- c("Myriad Pro", "Myriad", "Arial", "Helvetica", "Liberation Sans")
  found <- wanted[wanted %in% systemfonts::system_fonts()$family]
  if (length(found)) found[1] else "sans"
})
message("figure font: ", FIG_FONT)

# cowplot measures text on a "null device" while laying out grids; its default (pdf) gets
# Arial's widths wrong, so axis titles run into tick labels. Measure with agg instead.
cowplot::set_null_device("agg")

TXT_PT   <- 8      # axis labels and other text
LABEL_PT <- 9      # panel letters
MIN_PT   <- 6      # smallest allowed text
# ggplot linewidth 1 = .pt * 0.75 = ~2.13 pt, so the 0.28 pt minimum is linewidth ~0.13
LINE_MIN <- 0.28 / (.pt * 0.75)

# ---- themes ----

# Base ggplot themes. Change them after sourcing this file, e.g. BRAIN_THEME <- theme_linedraw
#   FIG_THEME:   plots built in format_figures.Rmd (theme_fig()) and the saved non-brain plots
#   BRAIN_THEME: the saved plot_cv_brain() panels (theme_linedraw gives them borders and black
#                strips; theme_minimal drops both)
FIG_THEME   <- theme_minimal
BRAIN_THEME <- theme_minimal

# room above each panel for its letter
label_space <- theme(plot.margin = margin(10, 4, 4, 4))

# theme_linedraw's gridlines are 0.04-0.08 pt hairlines; bring them to the 0.28 pt minimum
# in light gray so they stay in the background
fig_grid <- theme(panel.grid.major = element_line(linewidth = LINE_MIN, colour = "gray80"),
                  panel.grid.minor = element_line(linewidth = LINE_MIN, colour = "gray93"))

# for plots built in format_figures.Rmd
theme_fig <- function(base = FIG_THEME) {
  base(base_size = TXT_PT, base_family = FIG_FONT) +
    theme(plot.title = element_blank(),
          legend.key.size = unit(0.15, "in"),
          legend.box.spacing = unit(2, "pt")) +
    fig_grid + label_space
}

# for saved plots (built at base_size 12): reset the base text to 8 pt and leave the rest of
# their styling alone. Text set with rel() scales off this (axis/strip/legend text -> 6.4 pt).
fig_text <- theme(text = element_text(size = TXT_PT, family = FIG_FONT),
                  legend.title = element_text(size = TXT_PT),
                  legend.box.spacing = unit(2, "pt"),
                  legend.margin = margin(0, 0, 0, 0),
                  plot.title = element_blank())

# The theme elements a saved plot set itself: those that differ from the complete theme it was
# built on (`from`, at the plot's own base size). If it was built on some other theme, more
# elements differ and all of them are kept, so that plot keeps its look.
own_theme <- function(th, from = theme_linedraw) {
  # compare element properties: identical() on whole elements fails after an RDS round trip
  flat <- function(e) if (S7::S7_inherits(e)) c(list(class(e)), lapply(S7::props(e), flat)) else e
  ref <- from(base_size = th$text$size %||% 11)
  keep <- Filter(\(k) !identical(flat(th[[k]]), flat(ref[[k]])), names(th))
  do.call(theme, setNames(lapply(keep, \(k) th[[k]]), keep))
}

# Rebuild a saved plot on another base theme, keeping the changes the plot made itself
# (hidden axes, legend position, angled labels, ...)
swap_base <- function(p, base, from = theme_linedraw) {
  own <- if (isTRUE(attr(p$theme, "complete"))) own_theme(p$theme, from) else p$theme
  p + base(base_size = TXT_PT, base_family = FIG_FONT) + own
}

# add fig_text to ggplots only (legend grobs can't take a theme); space = room for a panel letter
#   base: base theme to put the plot on (FIG_THEME; brain panels use BRAIN_THEME)
#   from: the base theme the saved plot was built on
restyle <- function(p, space = TRUE, base = FIG_THEME, from = theme_linedraw) {
  if (!inherits(p, "ggplot")) return(p)
  if (!identical(base, from)) p <- swap_base(p, base, from)
  p <- p + fig_text
  # restyle only gridlines the plot shows (brain panels turn them off)
  shown <- function(el) {
    e <- calc_element(el, complete_theme(p$theme))
    !is.null(e) && !inherits(e, c("element_blank", "ggplot2::element_blank"))
  }
  if (shown("panel.grid.major")) p <- p + theme(panel.grid.major = fig_grid$panel.grid.major)
  if (shown("panel.grid.minor")) p <- p + theme(panel.grid.minor = fig_grid$panel.grid.minor)
  if (space) p + label_space else p
}

# x axis for plots on a days scale, keeping the "Birth" label
# (padded so "100" and the next facet's "Birth" don't run together)
reformat_x <- function(x_values = NULL, simplified = FALSE) {
  years <- if (simplified) c(0, 25, 50, 75, 100) else seq(0, 100, by = 10)
  list(scale_x_continuous(breaks = years * 365.25 + 280, labels = c("Birth", years[-1]),
                          expand = expansion(mult = 0.07)),
       theme(panel.spacing.x = unit(6, "pt")),
       labs(x = "Age at Scan (years)"))
}

# ---- panel letters ----

# plot_grid with 9 pt bold sans panel letters in the top-left corner of each cell
pg <- function(..., label_x = 0, label_y = 1, hjust = 0, vjust = 1) {
  plot_grid(..., label_size = LABEL_PT, label_fontface = "bold", label_fontfamily = FIG_FONT,
            label_x = label_x, label_y = label_y, hjust = hjust, vjust = vjust)
}

# ---- saving ----

save_fig <- function(name, plot, height, width = FIG_W2, dir = "figs", tiff = TRUE, png_dpi = 300) {
  stopifnot(width <= FIG_W2, height <= FIG_HMAX)
  if (width > FIG_W1 && width < FIG_W2) warning("partial-width figures should be <= ", FIG_W1, " in")
  png_path <- file.path(dir, paste0(name, ".png"))
  ggsave(png_path, plot, width = width, height = height, units = "in",
         dpi = png_dpi, device = ragg::agg_png, bg = "white")    # preview / drafts
  if (tiff) {
    ggsave(file.path(dir, paste0(name, ".tiff")), plot, width = width, height = height,
           units = "in", dpi = 1200, device = ragg::agg_tiff,
           compression = "lzw", bg = "white")                    # 1200 dpi line art
  }
  invisible(png_path)
}

# ---- brain plots (output of plot_cv_brain(return_plt = FALSE)) ----

# needed to draw saved brain plots: their outline layers call outline_key() in aes().
# Same definition as code/plot_cv_brain.R; keep in sync.
outline_key <- function(sig_fdr, sig, key) {
  ifelse(as.logical(sig_fdr) == sig, key, NA)
}

# Rebuild a brain plot's fill legend from one of its panels so it gets the figure text sizes
# (the saved legend grobs were made at ggplot's default 11 pt and can't be restyled).
#   end_labels: e.g. c("Female", "Male"): colorbar gets 3 ticks (low, middle, high) and the
#               labels go in italics left and right of the bar (horizontal bars only)
brain_legend <- function(panel, position = c("bottom", "right"), bar_length = 1.3,
                         end_labels = NULL, nrow = NULL, title_position = "top") {
  position <- match.arg(position)
  horiz <- position == "bottom"
  sc <- panel$scales$get_scales("fill")
  continuous <- inherits(sc, "ScaleContinuous")

  if (continuous && !is.null(end_labels)) {
    sc <- sc$clone()
    sc$breaks <- function(lim) {
      b <- pretty(lim, 4)
      b <- b[b >= lim[1] & b <= lim[2]]
      unique(b[c(1, ceiling(length(b) / 2), length(b))])
    }
    sc$labels <- scales::label_comma()
    panel <- suppressMessages(panel + sc)
  }

  guide <- if (continuous) {
    guide_colourbar(
      title.position = title_position,
      theme = theme(
        legend.key.width  = unit(if (horiz) bar_length else 0.12, "in"),
        legend.key.height = unit(if (horiz) 0.1 else bar_length, "in")
      ))
  } else {
    guide_legend(title.position = title_position, nrow = nrow)
  }

  p <- panel + fig_text +
    guides(fill = guide) +
    theme(legend.position = position,
          legend.direction = if (horiz) "horizontal" else "vertical",
          legend.justification = "center",
          legend.title = element_text(size = TXT_PT, hjust = if (horiz) 0.5 else 0),
          legend.text = element_text(size = TXT_PT - 1.5, lineheight = 0.9),
          legend.key.size = unit(0.13, "in"),
          legend.key.spacing.x = unit(4, "pt"),
          legend.margin = margin(0, 0, 0, 0))
  leg <- cowplot::get_legend(p)
  if (continuous && horiz && !is.null(end_labels)) leg <- add_bar_end_labels(leg, end_labels)
  leg
}

# Put text left and right of a horizontal colorbar, level with the bar.
#   leg: legend gtable from cowplot::get_legend()
add_bar_end_labels <- function(leg, labels, pad = unit(3, "pt")) {
  i <- which(leg$layout$name == "guides")
  g <- leg$grobs[[i]]
  bar <- g$layout[g$layout$name == "bar", ]
  # the pad goes between the text and the bar
  txt <- function(lab, hjust) {
    x <- if (hjust == 1) unit(1, "npc") - pad else pad
    grid::textGrob(lab, x = x, hjust = hjust,
                   gp = grid::gpar(fontsize = TXT_PT - 1.5, fontfamily = FIG_FONT, fontface = "italic"))
  }
  lo <- txt(labels[1], 1)
  hi <- txt(labels[2], 0)
  # right side first so the bar's column index still holds when adding the left one
  g <- gtable::gtable_add_cols(g, pad + grid::grobWidth(hi), pos = bar$r)
  g <- gtable::gtable_add_grob(g, hi, t = bar$t, l = bar$r + 1, clip = "off", name = "end-hi")
  g <- gtable::gtable_add_cols(g, grid::grobWidth(lo) + pad, pos = bar$l - 1)
  g <- gtable::gtable_add_grob(g, lo, t = bar$t, l = bar$l, clip = "off", name = "end-lo")
  leg$grobs[[i]] <- g
  leg$widths[leg$layout$l[i]] <- gtable::gtable_width(g)
  leg
}

# Change facet row labels of a saved facet_grid plot, e.g. to wrap a strip that doesn't fit.
# Labels not in `map` are left as they are.
relabel_facets <- function(p, map = c("Subcortical Vol" = "Subcortical\nVol")) {
  if (!inherits(p, "ggplot") || !inherits(p$facet, "FacetGrid")) return(p)
  lab <- function(labels) lapply(labels, function(x) {
    x <- as.character(x)
    ifelse(x %in% names(map), map[x], x)
  })
  # rebuild the same facet_grid with the new labeller (ggplot2 4 plots can't have $facet edited)
  prm <- p$facet$params
  free <- function(f) c("fixed", "free_x", "free_y", "free")[1 + f$x + 2 * f$y]
  suppressMessages(
    p + facet_grid(rows = prm$rows, cols = prm$cols, labeller = lab, drop = prm$drop,
                   scales = free(prm$free), space = free(prm$space_free),
                   switch = prm$switch, margins = prm$margins))
}

# Stack the panels of one brain plot (global / cortex / subcortex) into a column.
#   brain:  list from plot_cv_brain(return_plt = FALSE): panels..., legend grob last
#   legend: NULL to leave it off (e.g. a shared legend), or a brain_legend() result
brain_stack <- function(brain, legend = NULL, legend_height = NULL) {
  panels <- lapply(brain[-length(brain)], \(p) relabel_facets(restyle(p, space = FALSE, base = BRAIN_THEME)))
  # facet column labels ("Split B") are redundant inside a figure
  panels[[1]] <- panels[[1]] + theme(strip.text.x = element_blank(),
                                     strip.background.x = element_blank())
  stack_panels(panels, legend, legend_height)
}

# Stack fixed-aspect (ggseg / coord_sf) plots into one column whose panels share a width.
# plot_grid() would give each plot its own cell, and a fixed-aspect panel then shrinks to
# whatever that cell's height allows, so the rows end up different widths. Binding the
# gtables instead gives every row the same panel and strip columns (the widest strip wins),
# and respect = TRUE keeps each panel's aspect ratio: the panel edges line up exactly.
# The stack is centred in its cell; stack_height() gives the height that fills a width.
#   legend_height: inches for the legend row under the panels; NULL = the legend's own height
stack_panels <- function(plots, legend = NULL, legend_height = NULL) {
  g <- do.call(rbind, c(lapply(plots, ggplotGrob), size = "max"))
  # one-line strips would sit centred in the column sized for the widest (two-line) strip:
  # stretch every row strip to the full column so the strips line up too
  for (i in grep("^strip-r", g$layout$name)) g$grobs[[i]]$widths <- unit(1, "null")
  if (!is.null(legend)) {
    leg <- if (inherits(legend, "ggplot")) ggplotGrob(legend) else legend
    if (is.null(legend_height)) legend_height <- fixed_height(leg)
    g <- gtable::gtable_add_rows(g, unit(4, "pt"))   # gap between the last panel and the legend
    g <- gtable::gtable_add_rows(g, unit(legend_height, "in"))
    g <- gtable::gtable_add_grob(g, leg, t = nrow(g), l = 1, r = ncol(g),
                                 clip = "off", name = "stack-legend")
  }
  g$respect <- TRUE
  g
}

# Height (in) a stack_panels() column needs at a given width (in), so a layout can size
# its row to the stack instead of leaving empty space above and below it.
# Total height (in) of the non-null rows of a gtable, e.g. a legend
fixed_height <- function(g) {
  ragg::agg_png(tempfile(fileext = ".png"))
  on.exit(grDevices::dev.off())
  h <- g$heights[grid::unitType(g$heights) != "null"]
  sum(grid::convertHeight(h, "in", valueOnly = TRUE))
}

stack_height <- function(g, width) {
  ragg::agg_png(tempfile(fileext = ".png"))
  on.exit(grDevices::dev.off())
  is_null <- \(u) grid::unitType(u) == "null"
  fixed <- \(u, conv) sum(conv(u[!is_null(u)], "in", valueOnly = TRUE))
  w_null <- (width - fixed(g$widths, grid::convertWidth)) / sum(as.numeric(g$widths[is_null(g$widths)]))
  fixed(g$heights, grid::convertHeight) + w_null * sum(as.numeric(g$heights[is_null(g$heights)]))
}

# ---- figure layouts (all 7.25 in wide) ----
# Each returns list(plot = , height = ) so save_fig() gets the height the layout was tuned for.

# Fig 1: A = centile fan | B = age-by-sex brain plot + vertical legend
layout_fig1 <- function(fan, brain) {
  leg <- brain_legend(brain[[2]], "right", bar_length = 1.2)
  right <- plot_grid(brain_stack(brain), leg, nrow = 1, rel_widths = c(1, .3))
  list(plot = pg(fan, right, nrow = 1, rel_widths = c(1.45, 1), labels = c("A", "B")),
       height = 4.6)
}

# Fig 2: top row = A fan | B/C sex-difference trajectories;
#        bottom row = D sex effect, E median dominance, F sigma dominance brain plots
layout_fig2 <- function(fan, sexdiff, var, sex_brain, dom_brain, sig_brain) {
  traj <- pg(sexdiff, var, ncol = 1, align = "v", axis = "lr", rel_heights = c(1, 1.1),
             labels = c("B", "C"))
  top <- pg(fan, traj, nrow = 1, rel_widths = c(1.2, 1), labels = c("A", ""))

  mf <- c("Female", "Male")
  bottom <- pg(
    brain_stack(sex_brain, legend = brain_legend(sex_brain[[2]], "bottom")),
    brain_stack(dom_brain, legend = brain_legend(dom_brain[[2]], "bottom", end_labels = mf)),
    brain_stack(sig_brain, legend = brain_legend(sig_brain[[2]], "bottom", end_labels = mf)),
    nrow = 1, labels = c("D", "E", "F"))
  list(plot = plot_grid(top, bottom, ncol = 1, rel_heights = c(2.6, 4.8)),
       height = 7.4)
}

# Fig 3: top = A group brain plot | B group barplot over C group trajectories, shared legend;
#        bottom = D silhouette elbow | E cluster medoid trajectories
layout_fig3 <- function(group_brain, barplot, traj, elbow, medoid) {
  leg <- brain_legend(barplot, "bottom", nrow = 2, title_position = "left")
  traj <- suppressMessages(restyle(traj) + reformat_x(simplified = TRUE))
  right <- pg(restyle(barplot) + theme(legend.position = "none"), traj,
              ncol = 1, rel_heights = c(1, 1.2), align = "v", axis = "l", labels = c("B", "C"))
  top <- pg(brain_stack(group_brain), right, nrow = 1, rel_widths = c(1, 2.1), labels = c("A", ""))
  bottom <- pg(restyle(elbow), restyle(medoid), nrow = 1, rel_widths = c(1, 2.1),
               labels = c("D", "E"))
  list(plot = plot_grid(top, leg, bottom, ncol = 1, rel_heights = c(4.1, .4, 1.9)),
       height = 6.4)
}

# Fig 5: A = case-control brain plot (one column per diagnosis) + legend;
#        B = global-phenotype boxplots; C = model-disagreement bars (full width each)
layout_fig5 <- function(dx_brain, boxplot, disagree) {
  leg <- brain_legend(dx_brain[[1]], "right", bar_length = 1.2)
  # six columns make the subcortex row too short for "Subcortical" on one line
  brain <- stack_panels(list(restyle(dx_brain[[1]], space = FALSE, base = BRAIN_THEME),
                            relabel_facets(restyle(dx_brain[[2]], space = FALSE, base = BRAIN_THEME),
                                           c("Subcortical Vol" = "Subcort.\nVol"))))
  brain <- gtable::gtable_add_rows(brain, unit(10, "pt"), pos = 0)  # room for "A"
  top <- plot_grid(brain, leg, nrow = 1, rel_widths = c(1, .1))
  disagree <- restyle(disagree) + theme(legend.position = "right")
  list(plot = pg(top, restyle(boxplot), disagree, ncol = 1,
                 rel_heights = c(3, 2.45, 1.95), labels = c("A", "B", "C")),
       height = 7.4)
}
