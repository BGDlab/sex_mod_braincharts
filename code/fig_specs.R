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
  pdf_path <- file.path(dir, paste0(name, ".pdf"))
  ggsave(pdf_path, plot, width = width, height = height, units = "in",
         device = cairo_pdf, bg = "white")                       # vector, fonts embedded
  png_path <- file.path(dir, paste0(name, ".png"))
  ggsave(png_path, plot, width = width, height = height, units = "in",
         dpi = 600, device = ragg::agg_png, bg = "white") 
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
#   end_labels:  e.g. c("Female", "Male"): colorbar gets 3 ticks (low, middle, high) and the
#                labels go in italics at the low and high ends of the bar (left and right of
#                a horizontal bar, below and above a vertical one)
#   title_width: wrap the legend title to lines of about this many characters, e.g. to keep
#                a title above a vertical bar from widening the legend
brain_legend <- function(panel, position = c("bottom", "right"), bar_length = 1.3,
                         end_labels = NULL, nrow = NULL, title_position = "top",
                         title_width = NULL) {
  position <- match.arg(position)
  if (!is.null(title_width)) {
    # the title is the fill scale's name if it has one (plot_cv_brain() sets it there),
    # otherwise the plot's fill label
    fill_sc <- panel$scales$get_scales("fill")
    title <- if (!is.null(fill_sc) && is.character(fill_sc$name)) fill_sc$name else ggplot2::get_labs(panel)$fill
    if (is.character(title)) {
      wrapped <- paste(strwrap(title, title_width), collapse = "\n")
      if (!is.null(fill_sc) && is.character(fill_sc$name)) {
        fill_sc <- fill_sc$clone()
        fill_sc$name <- wrapped
        panel <- suppressMessages(panel + fill_sc)
      } else {
        panel <- panel + labs(fill = wrapped)
      }
    }
  }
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
          # a title left/right of the bar runs up the side, to keep the legend narrow
          legend.title = if (title_position %in% c("left", "right")) {
            element_text(size = TXT_PT, angle = 90, hjust = 0.5, vjust = 0.5)
          } else {
            element_text(size = TXT_PT, hjust = if (horiz) 0.5 else 0)
          },
          legend.text = element_text(size = TXT_PT - 1.5, lineheight = 0.9),
          legend.key.size = unit(0.13, "in"),
          legend.key.spacing.x = unit(4, "pt"),
          legend.margin = margin(0, 0, 0, 0))
  leg <- cowplot::get_legend(p)
  if (continuous && !is.null(end_labels)) {
    leg <- if (horiz) add_bar_end_labels(leg, end_labels) else add_bar_end_labels_v(leg, end_labels)
  }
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

# Put text below (labels[1], low end) and above (labels[2], high end) a vertical colorbar,
# centred on the bar.
#   leg: legend gtable from cowplot::get_legend()
add_bar_end_labels_v <- function(leg, labels, pad = unit(3, "pt")) {
  i <- which(leg$layout$name == "guides")
  g <- leg$grobs[[i]]
  bar <- g$layout[g$layout$name == "bar", ]
  txt <- function(lab, vjust) {
    y <- if (vjust == 1) unit(1, "npc") - pad else pad
    grid::textGrob(lab, y = y, vjust = vjust,
                   gp = grid::gpar(fontsize = TXT_PT - 1.5, fontfamily = FIG_FONT, fontface = "italic"))
  }
  lo <- txt(labels[1], 1)
  hi <- txt(labels[2], 0)
  # the pad goes between the text and the bar (tick labels at the bar ends need it too);
  # bottom first so the bar's row index still holds when adding the top one
  g <- gtable::gtable_add_rows(g, 2 * pad + grid::grobHeight(lo), pos = bar$b)
  g <- gtable::gtable_add_grob(g, lo, t = bar$b + 1, l = bar$l, clip = "off", name = "end-lo")
  g <- gtable::gtable_add_rows(g, grid::grobHeight(hi) + 2 * pad, pos = bar$t - 1)
  g <- gtable::gtable_add_grob(g, hi, t = bar$t, l = bar$l, clip = "off", name = "end-hi")
  leg$grobs[[i]] <- g
  leg$heights[leg$layout$t[i]] <- gtable::gtable_height(g)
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

# ---- brain panel outlines and spacing ----
# Change these after sourcing this file, like FIG_THEME.
#   BRAIN_OUTLINE: scale for the region outline / hatching line widths of the saved brain plots
#                  (1 = as saved: ~1 pt black outline on a ~1.4 pt white halo); never drawn
#                  thinner than the 0.28 pt minimum
#   BRAIN_GAP:     pt between rows of brain panels (facet rows and stacked plots)
#                  (NULL = keep each saved plot's own margins and panel spacing)
#   BRAIN_GAP_X:   pt between facet columns (e.g. Fig 5's diagnoses); keep it well above the
#                  space between the two brains inside a panel, or the columns run together
#                  (NULL = same as BRAIN_GAP)
#   BRAIN_EXPAND:  FALSE drops the padding coord_sf adds around the brains inside each panel
BRAIN_OUTLINE <- 0.6   # black outline ~0.6 pt on a ~0.9 pt halo; hatching at the 0.28 pt floor
BRAIN_GAP     <- 10
BRAIN_GAP_X   <- 14
BRAIN_EXPAND  <- FALSE

# Scale the line widths of a saved brain plot's outline layers. Works on copies of the
# layers, so the plot it was given is left as it was.
thin_outlines <- function(p, scale = BRAIN_OUTLINE) {
  if (scale == 1) return(p)
  p$layers <- lapply(p$layers, function(l) {
    s <- l$aes_params$size
    if (!inherits(l$geom, "GeomBrain") || is.null(s) || !is.numeric(s) || all(s == 0)) return(l)
    # ggproto() looks its parent up by name later, so the copy needs a name of its own
    thin <- ggplot2::ggproto(NULL, l)
    thin$aes_params$size <- pmax(s * scale, LINE_MIN)
    thin
  })
  p
}

# A saved plot_cv_brain() panel, restyled for a figure: base theme, text sizes, outline
# widths and spacing (BRAIN_THEME, BRAIN_OUTLINE, BRAIN_GAP, BRAIN_GAP_X, BRAIN_EXPAND)
brain_panel <- function(p, gap = BRAIN_GAP, gap_x = BRAIN_GAP_X, outline = BRAIN_OUTLINE,
                        expand = BRAIN_EXPAND) {
  if (!inherits(p, "ggplot")) return(p)
  p <- thin_outlines(restyle(p, space = FALSE, base = BRAIN_THEME), outline)
  if (!is.null(gap)) {
    # half the gap above and below each plot, so stacked rows end up `gap` apart too
    p <- p + theme(panel.spacing.y = unit(gap, "pt"),
                   panel.spacing.x = unit(gap_x %||% gap, "pt"),
                   plot.margin = margin(gap / 2, 0, gap / 2, 0))
  } else if (!is.null(gap_x)) {
    p <- p + theme(panel.spacing.x = unit(gap_x, "pt"))
  }
  if (!expand) {
    # clip off: outlines on the panel edge would otherwise lose half their width
    coord <- p$coordinates   # bind the parent first (see thin_outlines())
    p$coordinates <- ggplot2::ggproto(NULL, coord, expand = FALSE, clip = "off")
  }
  p
}

# Stack the panels of one brain plot (global / cortex / subcortex) into a column.
#   brain:  list from plot_cv_brain(return_plt = FALSE): panels..., legend grob last
#   legend: NULL to leave it off (e.g. a shared legend), or a brain_legend() result
#   relabel: row strip labels to rewrite (see relabel_facets()), e.g. shorter ones for a short stack
brain_stack <- function(brain, legend = NULL, legend_height = NULL, legend_side = "bottom",
                        relabel = c("Subcortical Vol" = "Subcortical\nVol")) {
  panels <- lapply(brain[-length(brain)], \(p) relabel_facets(brain_panel(p), relabel))
  # facet column labels ("Split B") are redundant inside a figure
  panels[[1]] <- panels[[1]] + theme(strip.text.x = element_blank(),
                                     strip.background.x = element_blank())
  stack_panels(panels, legend, legend_height, legend_side)
}

# Stack fixed-aspect (ggseg / coord_sf) plots into one column whose panels share a width.
# plot_grid() would give each plot its own cell, and a fixed-aspect panel then shrinks to
# whatever that cell's height allows, so the rows end up different widths. Binding the
# gtables instead gives every row the same panel and strip columns (the widest strip wins),
# and respect = TRUE keeps each panel's aspect ratio: the panel edges line up exactly.
# The stack is centred in its cell; stack_height() gives the height that fills a width.
#   legend_height: inches for the legend row under the panels; NULL = the legend's own height
#   legend_side:   "bottom", or "right" for a (vertical) legend in a column beside the panels
stack_panels <- function(plots, legend = NULL, legend_height = NULL,
                         legend_side = c("bottom", "right")) {
  legend_side <- match.arg(legend_side)
  g <- do.call(rbind, c(lapply(plots, ggplotGrob), size = "max"))
  # one-line strips would sit centred in the column sized for the widest (two-line) strip:
  # stretch every row strip to the full column so the strips line up too
  for (i in grep("^strip-r", g$layout$name)) g$grobs[[i]]$widths <- unit(1, "null")
  if (!is.null(legend)) {
    leg <- if (inherits(legend, "ggplot")) ggplotGrob(legend) else legend
    if (legend_side == "right") {
      # beside the panel rows, centred on them
      panel_rows <- range(g$layout$t[grepl("^panel", g$layout$name)])
      g <- gtable::gtable_add_cols(g, unit(4, "pt"))   # gap between the strips and the legend
      g <- gtable::gtable_add_cols(g, unit(fixed_width(leg), "in"))
      g <- gtable::gtable_add_grob(g, leg, t = panel_rows[1], b = panel_rows[2], l = ncol(g),
                                   clip = "off", name = "stack-legend")
    } else {
      if (is.null(legend_height)) legend_height <- fixed_height(leg)
      g <- gtable::gtable_add_rows(g, unit(4, "pt"))   # gap between the last panel and the legend
      g <- gtable::gtable_add_rows(g, unit(legend_height, "in"))
      g <- gtable::gtable_add_grob(g, leg, t = nrow(g), l = 1, r = ncol(g),
                                   clip = "off", name = "stack-legend")
    }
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

# Total width (in) of the non-null columns of a gtable
fixed_width <- function(g) {
  ragg::agg_png(tempfile(fileext = ".png"))
  on.exit(grDevices::dev.off())
  w <- g$widths[grid::unitType(g$widths) != "null"]
  sum(grid::convertWidth(w, "in", valueOnly = TRUE))
}

stack_height <- function(g, width) {
  ragg::agg_png(tempfile(fileext = ".png"))
  on.exit(grDevices::dev.off())
  is_null <- \(u) grid::unitType(u) == "null"
  fixed <- \(u, conv) sum(conv(u[!is_null(u)], "in", valueOnly = TRUE))
  w_null <- (width - fixed(g$widths, grid::convertWidth)) / sum(as.numeric(g$widths[is_null(g$widths)]))
  fixed(g$heights, grid::convertHeight) + w_null * sum(as.numeric(g$heights[is_null(g$heights)]))
}

# Width (in) a stack_panels() column takes up at a given height (in): the converse of
# stack_height(). A legend wider than the panels counts, since it spills out to both sides.
stack_width <- function(g, height) {
  ragg::agg_png(tempfile(fileext = ".png"))
  on.exit(grDevices::dev.off())
  is_null <- \(u) grid::unitType(u) == "null"
  fixed <- \(u, conv) sum(conv(u[!is_null(u)], "in", valueOnly = TRUE))
  h_null <- (height - fixed(g$heights, grid::convertHeight)) / sum(as.numeric(g$heights[is_null(g$heights)]))
  w <- fixed(g$widths, grid::convertWidth) + h_null * sum(as.numeric(g$widths[is_null(g$widths)]))
  leg <- g$grobs[g$layout$name == "stack-legend"]
  if (length(leg)) w <- max(w, grid::convertWidth(gtable::gtable_width(leg[[1]]), "in", valueOnly = TRUE))
  w
}

# Put stack_panels() columns side by side in a row `height` in tall, each at its own width
# and `gap` in apart. (pg() would give each an equal cell, and a stack too tall to fill its
# cell's width leaves the spare width between the panels.) Each panel letter gets a
# `label_w` in column left of its stack. Falls back to equal cells when the stacks don't fit.
#   align: where the row's spare width goes
#     "edges":  into the gaps, so the first stack starts at the left edge and the last ends
#               at the right edge, in line with full-width rows above or below
#     "center": to the outer edges, so the stacks sit `gap` apart in the middle of the row
#   pack_height() gives the row height at which there is no spare width at all.
pack_stacks <- function(stacks, height, labels = NULL, width = FIG_W2, gap = 0.1, label_w = 0.12,
                        align = c("edges", "center")) {
  align <- match.arg(align)
  w <- vapply(stacks, stack_width, numeric(1), height = height)
  n <- length(stacks)
  spare <- width - sum(w + label_w) - gap * (n - 1)
  # pack_height() solves to ~0.001 in, so allow a hair of overlap before giving up
  if (spare < -0.01) return(pg(plotlist = stacks, nrow = 1, labels = labels))
  spare <- max(spare, 0)
  outer <- if (align == "center" || n == 1) spare / 2 else 0
  gap   <- gap + if (align == "edges" && n > 1) spare / (n - 1) else 0
  cells <- lapply(seq_len(n), \(i) plot_grid(NULL, stacks[[i]], nrow = 1, rel_widths = c(label_w, w[i])))
  gaps  <- rep(list(NULL), n - 1)
  row   <- c(list(NULL), head(c(rbind(cells, c(gaps, list(NULL)))), -1), list(NULL))
  rel   <- c(outer, head(c(rbind(w + label_w, c(rep(gap, n - 1), 0))), -1), outer)
  lab   <- if (is.null(labels)) NULL else c("", head(c(rbind(labels, rep("", n))), -1), "")
  pg(plotlist = row, nrow = 1, rel_widths = rel, labels = lab)
}

# Row height (in) at which pack_stacks() fills `width` exactly with `gap` between stacks:
# give the row this height and the stacks span the full width with no spare space.
pack_height <- function(stacks, width = FIG_W2, gap = 0.1, label_w = 0.12, range = c(0.5, FIG_HMAX)) {
  n <- length(stacks)
  f <- \(h) sum(vapply(stacks, stack_width, numeric(1), height = h)) + n * label_w +
    gap * (n - 1) - width
  uniroot(f, range, tol = 1e-3)$root
}

#re-set n rows/cols in faceted plots
rewrap <- function(p, ncol) {
  if (!inherits(p$facet, "FacetWrap")) return(p)
  prm <- p$facet$params
  free <- c("fixed", "free_x", "free_y", "free")[1 + prm$free$x + 2 * prm$free$y]
  p + facet_wrap(prm$facets, ncol = ncol, scales = free, labeller = prm$labeller)
}

# geom_text()/geom_label() size is in mm, not pt (the saved Fig 5B uses size = 4, ~11 pt):
# set it to `pt`. Edits the layers in place, so only use on a plot just loaded from RDS.
set_text_size <- function(p, pt = TXT_PT) {
  for (l in p$layers) {
    if (inherits(l$geom, c("GeomText", "GeomLabel"))) l$aes_params$size <- pt / .pt
  }
  p
}
