### generalized spin tests ###
# Spatial permutation ("spin") tests for comparing parcellated cortical maps.
# Built on rotate.parcellation() from github.com/frantisekvasa/rotate_parcellation
# (sourced in code/review_setup.R). Any metric of the form f(x, y) -> single number
# can be tested: correlations, Dice overlap of labelled regions, agreement, kappa, or
# a function you write yourself.
#
# As in perm.sphere.p(), the null is built by rotating x (holding y fixed) and,
# separately, rotating y (holding x fixed), and the two p-values are averaged.
# Differences from perm.sphere.p():
#   - correlations are tested two-sided by default (perm.sphere.p() tests one side,
#     picked from the sign of the observed correlation; use alternative = "auto" to
#     reproduce that). Overlap metrics (Dice, agreement, kappa) are one-sided "greater".
#   - null values tied with the observed value count as "at least as extreme" (>=, not
#     >). That matters for discrete metrics like Dice, which tie often.
#
# Typical use (see spin_tests.Rmd):
#   coords  <- get_parc_centroids(fs_path)
#   maps    <- add_dk_region_cols(region_level_df)        # adds hemi + region cols
#   metrics <- list(spearman = spin_metric_cor(), dice_male = spin_metric_dice("Male"))
#   comps   <- tibble::tribble(~x, ~y, ~metric, "map_a", "map_b", "spearman")
#   spin_compare(maps, comps, metrics, coords, group_vars = c("cv_sample", "pheno_cat"))

#### regions & coordinates ####

# split DK pheno names (e.g. "lh.CT.bankssts") into hemi ("lh") and region ("bankssts")
add_dk_region_cols <- function(df, pheno_col = "pheno") {
  df %>%
    dplyr::mutate(hemi = stringr::str_extract(.data[[pheno_col]], "^(lh|rh)"),
                  region = stringr::str_extract(.data[[pheno_col]], "(?<=\\.)[^.]+$"))
}

# centroid of each parcel on the FreeSurfer sphere, one matrix per hemisphere
# returns list(lh = [n_lh x 3], rh = [n_rh x 3]) with region names as rownames
get_parc_centroids <- function(fs_path, annot = "aparc", surf = "sphere",
                               drop_labels = c("unknown", "corpuscallosum")) {
  lapply(c(lh = "lh", rh = "rh"), function(h) {
    sphere <- freesurferformats::read.fs.surface(file.path(fs_path, "surf", paste0(h, ".", surf)))
    annot_h <- freesurfer:::read_annotation(file.path(fs_path, "label", paste0(h, ".", annot, ".annot")))
    keep <- which(!(annot_h$colortable$label %in% drop_labels))
    coords <- t(sapply(keep, function(i)
      colMeans(sphere$vertices[annot_h$label == annot_h$colortable$code[i], , drop = FALSE])))
    rownames(coords) <- annot_h$colortable$label[keep]
    if (anyNA(coords)) {
      stop("no vertices found for: ", paste(rownames(coords)[rowSums(is.na(coords)) > 0], collapse = ", "))
    }
    coords
  })
}

#### permutations ####

.spin_perm_cache <- new.env(parent = emptyenv())

.md5_string <- function(s) {
  f <- tempfile()
  on.exit(unlink(f))
  writeLines(s, f)
  unname(tools::md5sum(f))
}

# spin permutations for a set of regions, cached in memory and on disk.
# Rows of the result follow the order of rownames(coords$lh) then rownames(coords$rh),
# restricted to the regions requested. The full set is saved as
# <prefix><n>_n<nrot>.rds (e.g. spin_perms_DK68_n10000.rds, the file the old code used);
# a subset gets a short hash of its region list appended to the name.
get_spin_perms <- function(coords, lh_regions = rownames(coords$lh), rh_regions = rownames(coords$rh),
                           nrot = 10000, method = "hungarian", cache_dir = ".",
                           prefix = "spin_perms_DK", seed = 1234) {
  bad <- c(setdiff(lh_regions, rownames(coords$lh)), setdiff(rh_regions, rownames(coords$rh)))
  if (length(bad) > 0) stop("regions not in coords: ", paste(bad, collapse = ", "))
  if (length(lh_regions) == 0 || length(rh_regions) == 0) {
    stop("rotate.parcellation() needs regions in both hemispheres")
  }

  #keep coordinate-matrix order
  lh_regions <- rownames(coords$lh)[rownames(coords$lh) %in% lh_regions]
  rh_regions <- rownames(coords$rh)[rownames(coords$rh) %in% rh_regions]
  regions <- c(paste0("lh.", lh_regions), paste0("rh.", rh_regions))
  n_full <- nrow(coords$lh) + nrow(coords$rh)
  n <- length(regions)

  tag <- if (n == n_full) "" else paste0("_", substr(.md5_string(paste(regions, collapse = ",")), 1, 8))
  key <- paste0(prefix, n, "_n", nrot, tag)
  if (!is.null(.spin_perm_cache[[key]])) return(.spin_perm_cache[[key]])

  file <- file.path(cache_dir, paste0(key, ".rds"))
  perm.id <- NULL
  if (file.exists(file)) {
    perm.id <- readRDS(file)
    saved <- attr(perm.id, "regions")
    if (nrow(perm.id) != n || ncol(perm.id) != nrot || (!is.null(saved) && !identical(saved, regions))) {
      message(file, " does not match the requested regions; regenerating")
      perm.id <- NULL
    }
  }
  if (is.null(perm.id)) {
    message("Generating ", nrot, " spin permutations for ", n, " regions (", key, ")...")
    if (!is.null(seed)) set.seed(seed)
    perm.id <- rotate.parcellation(coords$lh[lh_regions, , drop = FALSE],
                                   coords$rh[rh_regions, , drop = FALSE],
                                   nrot = nrot, method = method)
    attr(perm.id, "regions") <- regions
    dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
    saveRDS(perm.id, file)
  }
  .spin_perm_cache[[key]] <- perm.id
  perm.id
}

#### metrics ####
# A metric is any function(x, y) returning one number. Its "alternative" attribute
# sets the default direction of the test:
#   "two.sided" - either direction (default for correlations)
#   "greater"   - larger = more similar (default for Dice, agreement, kappa)
#   "less"      - smaller = more similar (distances, errors)
#   "auto"      - one side, picked from the sign of the observed value, as in
#                 perm.sphere.p(); not recommended, since the side is chosen after
#                 seeing the data
# Every constructor below takes `alternative` to change its default, and a comparison
# can override it with an `alternative` column (see spin_compare()).
# Wrap your own function with spin_metric() to set it; unset means "greater".

spin_metric <- function(fun, alternative = c("greater", "less", "auto", "two.sided")) {
  attr(fun, "alternative") <- match.arg(alternative)
  fun
}

spin_metric_cor <- function(method = "spearman", alternative = "two.sided") {
  spin_metric(function(x, y) stats::cor(x, y, method = method), alternative)
}

# TRUE/FALSE per region: a set of labels, or a function such as function(v) v > 0
.binarize <- function(v, level) {
  if (is.function(level)) as.logical(level(v)) else v %in% level
}

# Dice overlap 2|A & B| / (|A| + |B|) of the regions in a level (or levels) in each map.
# y_level defaults to x_level; set it to compare different labels, e.g. "Male" vs "M"
spin_metric_dice <- function(x_level = TRUE, y_level = x_level, alternative = "greater") {
  spin_metric(function(x, y) {
    a <- .binarize(x, x_level)
    b <- .binarize(y, y_level)
    denom <- sum(a, na.rm = TRUE) + sum(b, na.rm = TRUE)
    if (denom == 0) NA_real_ else 2 * sum(a & b, na.rm = TRUE) / denom
  }, alternative)
}

# mean Dice across levels: all labels found in either map, or those given
spin_metric_dice_mean <- function(levels = NULL, alternative = "greater") {
  spin_metric(function(x, y) {
    lv <- if (is.null(levels)) union(unique(x), unique(y)) else levels
    mean(vapply(lv, function(l) {
      a <- x == l
      b <- y == l
      denom <- sum(a) + sum(b)
      if (denom == 0) NA_real_ else 2 * sum(a & b) / denom
    }, numeric(1)), na.rm = TRUE)
  }, alternative)
}

# Cohen's kappa. Rotation keeps each map's label counts, so chance agreement is the
# same in every permutation and kappa's p-value equals agreement's; kappa is the
# easier effect size to read.
spin_metric_kappa <- function(alternative = "greater") {
  spin_metric(function(x, y) {
    lv <- union(unique(x), unique(y))
    tab <- table(factor(x, lv), factor(y, lv))
    n <- sum(tab)
    po <- sum(diag(tab)) / n
    pe <- sum(rowSums(tab) * colSums(tab)) / n^2
    if (pe == 1) NA_real_ else (po - pe) / (1 - pe)
  }, alternative)
}

#### test ####

# spin test of metric(x, y). x and y are region values in the row order of perm.id.
# alternative: NULL uses the metric's default (see "metrics" above)
# two-sided p = 2 x the smaller one-sided p, capped at 1
# both_directions: rotate x and y separately and average the p-values (as perm.sphere.p)
# plus_one: use (count + 1) / (nrot + 1), so p is never 0
spin_test <- function(x, y, perm.id, metric = spin_metric_cor(), alternative = NULL,
                      both_directions = TRUE, plus_one = FALSE, keep_null = FALSE) {
  stopifnot(length(x) == length(y), nrow(perm.id) == length(x))
  if (is.null(alternative) || is.na(alternative)) {
    alternative <- attr(metric, "alternative")
    if (is.null(alternative)) alternative <- "greater"
  }
  alternative <- match.arg(alternative, c("greater", "less", "auto", "two.sided"))

  obs <- metric(x, y)
  nrot <- ncol(perm.id)
  null_x <- vapply(seq_len(nrot), function(r) metric(x[perm.id[, r]], y), numeric(1))
  null_y <- if (both_directions) {
    vapply(seq_len(nrot), function(r) metric(x, y[perm.id[, r]]), numeric(1))
  } else NULL

  if (alternative == "auto") alternative <- if (isTRUE(obs > 0)) "greater" else "less"

  p_one <- function(null) {
    null <- null[!is.na(null)]
    k <- as.numeric(plus_one)
    ge <- (sum(null >= obs) + k) / (length(null) + k)
    le <- (sum(null <= obs) + k) / (length(null) + k)
    switch(alternative,
           greater = ge,
           less = le,
           two.sided = min(1, 2 * min(ge, le)))
  }
  p_spin <- if (is.na(obs)) NA_real_ else mean(c(p_one(null_x), if (both_directions) p_one(null_y)))

  null_all <- c(null_x, null_y)
  out <- tibble::tibble(obs = obs,
                        p_spin = p_spin,
                        null_mean = mean(null_all, na.rm = TRUE),
                        null_sd = stats::sd(null_all, na.rm = TRUE),
                        n_rot = nrot,
                        alternative = alternative)
  if (keep_null) out$null <- list(null_all)
  out
}

#### many maps, many metrics ####

# Run every comparison in `comparisons` within each group of `df`.
#   df          one row per region (per group): hemi ("lh"/"rh"), region (DK name), and
#               one column per map. Maps can be numeric or labels.
#   comparisons data frame with columns x, y (map column names) and metric (a name in
#               `metrics`); optional `alternative` overrides the metric's default.
#               Any other columns (e.g. a label) are carried into the result.
#   metrics     named list of metric functions
#   group_vars  columns to run the tests within, e.g. c("cv_sample", "pheno_cat")
# Regions with NA in x or y are dropped for that comparison, and spin permutations for
# that region set are made (once, then cached in perm_dir).
# p_adj adjusts p_spin across every test in the result (p.adjust method p_adjust).
spin_compare <- function(df, comparisons, metrics = list(spearman = spin_metric_cor()),
                         coords, group_vars = NULL, region_col = "region", hemi_col = "hemi",
                         nrot = 10000, perm_dir = ".", perm_method = "hungarian", seed = 1234,
                         p_adjust = "fdr", keep_null = FALSE, ...) {
  comparisons <- tibble::as_tibble(comparisons)
  if (!all(c("x", "y", "metric") %in% names(comparisons))) {
    stop("comparisons needs columns x, y, metric")
  }
  if (!"alternative" %in% names(comparisons)) comparisons$alternative <- NA_character_
  if (is.null(names(metrics)) || any(names(metrics) == "")) stop("metrics must be a named list")
  miss <- setdiff(comparisons$metric, names(metrics))
  if (length(miss) > 0) stop("metrics not defined: ", paste(miss, collapse = ", "))
  miss <- setdiff(c(comparisons$x, comparisons$y, group_vars, region_col, hemi_col), names(df))
  if (length(miss) > 0) stop("columns not in df: ", paste(miss, collapse = ", "))

  df <- dplyr::ungroup(df)
  bad_hemi <- setdiff(unique(df[[hemi_col]]), c("lh", "rh"))
  if (length(bad_hemi) > 0) stop("hemi must be 'lh' or 'rh'; found: ", paste(bad_hemi, collapse = ", "))
  bad <- unique(c(setdiff(df[[region_col]][df[[hemi_col]] == "lh"], rownames(coords$lh)),
                  setdiff(df[[region_col]][df[[hemi_col]] == "rh"], rownames(coords$rh))))
  if (length(bad) > 0) stop("regions not in coords: ", paste(bad, collapse = ", "))
  dups <- dplyr::count(df, dplyr::across(dplyr::all_of(c(group_vars, hemi_col, region_col)))) %>%
    dplyr::filter(n > 1)
  if (nrow(dups) > 0) {
    print(dups)
    stop("more than one row per region within a group; add the missing column(s) to group_vars")
  }

  run_group <- function(d, key) {
    purrr::map_dfr(seq_len(nrow(comparisons)), function(i) {
      cmp <- comparisons[i, ]
      dd <- d[!is.na(d[[cmp$x]]) & !is.na(d[[cmp$y]]), ]
      lh <- dd[dd[[hemi_col]] == "lh", ]
      rh <- dd[dd[[hemi_col]] == "rh", ]
      lh <- lh[order(match(lh[[region_col]], rownames(coords$lh))), ]
      rh <- rh[order(match(rh[[region_col]], rownames(coords$rh))), ]
      n_regions <- nrow(lh) + nrow(rh)
      group_label <- paste(c(vapply(key, as.character, character(1)), cmp$x, "vs", cmp$y), collapse = " ")
      if (n_regions < nrow(coords$lh) + nrow(coords$rh)) {
        message(group_label, ": ", n_regions, " regions with data in both maps")
      }
      #too few regions to rotate: return an untested (NA) row instead of stopping
      if (nrow(lh) < 2 || nrow(rh) < 2) {
        message(group_label, ": fewer than 2 regions in a hemisphere; not tested")
        res <- tibble::tibble(obs = NA_real_, p_spin = NA_real_, null_mean = NA_real_,
                              null_sd = NA_real_, n_rot = NA_integer_, alternative = NA_character_)
        if (keep_null) res$null <- list(numeric(0))
        return(dplyr::bind_cols(dplyr::select(cmp, -alternative), n_regions = n_regions, res))
      }
      perm.id <- get_spin_perms(coords, lh[[region_col]], rh[[region_col]], nrot = nrot,
                                method = perm_method, cache_dir = perm_dir, seed = seed)
      res <- spin_test(c(lh[[cmp$x]], rh[[cmp$x]]), c(lh[[cmp$y]], rh[[cmp$y]]), perm.id,
                       metric = metrics[[cmp$metric]], alternative = cmp$alternative,
                       keep_null = keep_null, ...)
      dplyr::bind_cols(dplyr::select(cmp, -alternative), n_regions = n_regions, res)
    })
  }

  out <- if (is.null(group_vars)) {
    run_group(df, list())
  } else {
    df %>%
      dplyr::group_by(dplyr::across(dplyr::all_of(group_vars))) %>%
      dplyr::group_modify(run_group) %>%
      dplyr::ungroup()
  }
  out %>% 
    dplyr::mutate(p_adj = stats::p.adjust(p_spin, method = p_adjust)) %>%
    dplyr::mutate(sig_fdr = ifelse(p_adj < 0.05, TRUE, FALSE))
}

# histogram of each test's null distribution with the observed value (needs keep_null = TRUE)
plot_spin_null <- function(res, facet_cols = NULL) {
  if (!"null" %in% names(res)) stop("run spin_compare() with keep_null = TRUE")
  n_col <- if (length(facet_cols) == 0) NULL else nrow(dplyr::distinct(res[facet_cols]))
  res %>%
    dplyr::mutate(test = paste0(x, " ~ ", y, "\n", metric)) %>%
    tidyr::unnest_longer(null) %>%
    ggplot2::ggplot(ggplot2::aes(x = null)) +
    ggplot2::geom_histogram(bins = 50, fill = "grey70") +
    ggplot2::geom_vline(ggplot2::aes(xintercept = obs), color = "red") +
    ggplot2::facet_wrap(ggplot2::vars(test, !!!rlang::syms(facet_cols)), scales = "free",
                        ncol = n_col) +
    ggplot2::labs(x = "metric under spin null", y = "count")
}
