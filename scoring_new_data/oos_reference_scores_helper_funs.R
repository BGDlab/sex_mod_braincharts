#helper functions for getting out-of-sample reference scores

#argument defaults
DEFAULTS <- list(
  pheno_list = "https://raw.githubusercontent.com/BGDlab/sex_mod_braincharts/refs/heads/main/scoring_new_data/all_phenos.txt", 
  total = "FALSE", #TRUE = total-corrected models, FALSE = uncorrected
  df = NULL,
  batch = "study_site",
  ref_data = NULL,
  min_ref = 100,
  out_file = NULL,
  model_dir = NULL, #NULL=stream from github, otherwise local path to models
  model_ref = "main" # BGDlab/sex_mod_braincharts branch, tag, or commit SHA corresponding to models for reproducibiltiy
                     # only used when model_dir is NULL
)

# printed by --help
USAGE <- c(
  "Score new data against the Gardner et al. brain charts (standardized/z-scores and centiles).",
  "",
  "  Rscript scoring_new_data/oos_reference_scores.R \\",
  "    --df my_datadict.csv \\",
  "    --out_file my_ref_scores.csv \\",
  "    [--total FALSE] [--ref_data \"dx == 'CN'\"] [--min_ref 100] [--batch study_site] \\",
  "    [--pheno_list phenos.txt] [--model_dir models_to_share] [--model_ref main]",
  "",
  "required: --df, --out_file",
  "--total TRUE scores against total-corrected models (default FALSE: uncorrected)",
  "--ref_data is either a condition on columns of --df (e.g. \"dx == 'CN'\")",
  "  or a path to a CSV of reference rows",
  "--model_dir reads models from a local copy of models_to_share/;",
  "  leave unset to stream them from GitHub at --model_ref"
)

#parse args
parse_args <- function(argv) {
  #get help
  if (length(argv) == 0 || any(argv %in% c("-h", "--help"))) {
    cat(USAGE, sep = "\n")
    cat("\noptions:\n  --",
        paste(names(DEFAULTS), collapse = "\n  --"), "\n", sep = "")
    # don't take an interactive session down with us
    if (interactive()) stop("no arguments given; see the usage above", call. = FALSE)
    quit(status = if (length(argv) == 0) 1 else 0)
  }
  
  #parse named args
  opts <- DEFAULTS
  seen <- character(0)
  i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (!startsWith(a, "--")) stop("unexpected argument: ", a, call. = FALSE)
    has_eq <- grepl("=", a, fixed = TRUE)
    flag <- sub("^--", "", if (has_eq) sub("=.*$", "", a) else a)
    key <- gsub("-", "_", flag)   # --min-ref and --min_ref both work
    if (!key %in% names(DEFAULTS)) stop("unknown option: --", flag, call. = FALSE)
    if (key %in% seen) stop("--", flag, " given more than once", call. = FALSE)
    seen <- c(seen, key)
    if (has_eq) {
      val <- sub("^[^=]*=", "", a)
    } else {
      #the next token is the value, unless it is the next flag
      if (i == length(argv) || startsWith(argv[i + 1], "--"))
        stop("missing value for --", flag, call. = FALSE)
      val <- argv[i + 1]; i <- i + 1
    }
    if (!nzchar(val)) stop("empty value for --", flag, call. = FALSE)
    opts[[key]] <- val
    i <- i + 1
  }
  
  #validate parsed args & convert to correct types
  missing <- c("df", "out_file")[vapply(opts[c("df", "out_file")], is.null, logical(1))]
  if (length(missing) > 0)
    stop("missing required option(s): ", paste0("--", missing, collapse = ", "), call. = FALSE)
  
  #total only goes into model filenames, so keep it as the "TRUE"/"FALSE" string
  total <- toupper(opts$total)
  if (!total %in% c("TRUE", "FALSE", "T", "F"))
    stop("--total must be TRUE or FALSE, not '", opts$total, "'", call. = FALSE)
  opts$total <- if (total %in% c("TRUE", "T")) "TRUE" else "FALSE"
  
  #min_ref must be numeric
  min_ref <- suppressWarnings(as.numeric(opts$min_ref))
  if (length(min_ref) != 1 || is.na(min_ref) || min_ref < 0)
    stop("--min_ref must be a non-negative number, not '", opts$min_ref, "'", call. = FALSE)
  opts$min_ref <- min_ref
  
  #files must exist locally or on github
  if (!is_url(opts$df) && !file.exists(opts$df))
    stop("--df file not found: ", opts$df, call. = FALSE)
  if (!is_url(opts$pheno_list) && !file.exists(opts$pheno_list))
    stop("--pheno_list file not found: ", opts$pheno_list, call. = FALSE)
  out_parent <- dirname(opts$out_file)
  if (!dir.exists(out_parent))
    stop("directory for --out_file does not exist: ", out_parent, call. = FALSE)
  
  #ref_data: a CSV of reference rows, or else a condition string for score_centiles()
  if (!is.null(opts$ref_data) && file.exists(opts$ref_data))
    opts$ref_data <- as.data.frame(data.table::fread(opts$ref_data, na.strings = c("NA", "", '""')))
  
  opts
}

#TBV has no total-corrected model (it would be corrected for itself), so drop it with --total TRUE.
#`total` may be the raw --total value (submit_oos_reference_scores.sh), e.g. "true" or "T"
drop_tbv_if_total <- function(phenos, total) {
  if (!toupper(total) %in% c("TRUE", "T") || !"TBV" %in% phenos) return(phenos)
  message("skipping TBV: no total-corrected model")
  setdiff(phenos, "TBV")
}

#construct filename
model_filename <- function(pheno, split, total) {
  sprintf("%s_split%s_total%s_sharing_model.rds", pheno, split, as.character(total))
}

#locate one model: a file under model_dir if that is set, otherwise a URL into
#the repo at model_ref
model_path <- function(pheno, split, total, model_dir, model_ref) {
  f <- model_filename(pheno, split, total)
  if (!is.null(model_dir)) {
    file.path(model_dir, f)
  } else {
    sprintf("https://raw.githubusercontent.com/%s/%s/%s/%s",
            "BGDlab/sex_mod_braincharts", model_ref, "models_to_share", f)
  }
}

is_url <- function(p) grepl("^(https?|ftp)://", p)

read_model <- function(p) {
  if (!is_url(p)) return(readRDS(p))
  con <- gzcon(url(p, open = "rb"))
  on.exit(close(con), add = TRUE)
  readRDS(con)
}

#read a list of phenotypes, one per line: trims whitespace, drops blank lines and duplicates
read_pheno_list <- function(path) {
  phenos <- trimws(readLines(path, warn = FALSE))
  unique(phenos[nzchar(phenos)])
}

#keep the phenotypes that are columns of df (don't fetch models that can't be scored).
#`quiet`: the default list (all phenotypes) is expected to have columns df lacks, so just say
#how many are scored; a user-supplied list warns with the names it is skipping
keep_phenos_in_df <- function(phenos, df, quiet = FALSE) {
  absent <- setdiff(phenos, names(df))
  if (length(absent) == length(phenos))
    stop("none of the ", length(phenos), " phenotype(s) in --pheno_list are columns of --df",
         call. = FALSE)
  if (length(absent) > 0) {
    msg <- paste0("skipping ", length(absent), " of ", length(phenos),
                  ": not columns in --df")
    if (quiet) {
      message(msg)
    } else {
      warning(msg, ": ", paste(utils::head(absent, 10), collapse = ", "),
              if (length(absent) > 10) ", ...", call. = FALSE, immediate. = TRUE)
    }
  }
  intersect(phenos, names(df))
}

#warn, with counts, about rows that can't be used because a required column is missing.
#`what` names the data ("--df" or "--ref_data CSV") and `fate` what happens to those rows
warn_missing_covariates <- function(df, cols, what = "--df", fate = "will not be scored") {
  df   <- as.data.frame(df)[, cols, drop = FALSE]
  n_na <- vapply(df, function(x) sum(is.na(x)), integer(1))
  if (!any(n_na > 0)) return(invisible(0L))
  n_rows <- sum(!stats::complete.cases(df))
  if (n_rows == nrow(df))
    stop("every row of ", what, " is missing at least one of ", paste(cols, collapse = ", "),
         " (", paste0(names(n_na)[n_na > 0], ": ", n_na[n_na > 0], " NA", collapse = ", "), ")",
         call. = FALSE)
  warning(n_rows, " of ", nrow(df), " row(s) of ", what, " ", fate, " because of missing values (",
          paste0(names(n_na)[n_na > 0], ": ", n_na[n_na > 0], " NA", collapse = ", "), ")",
          call. = FALSE, immediate. = TRUE)
  invisible(n_rows)
}

#check df has the columns used in all phenotype models, and any columns named in a
#--ref_data condition. a --ref_data CSV of reference rows gets the same checks as df
#(also run once by submit_oos_reference_scores.sh before jobs are submitted)
check_df <- function(df, ref_data = NULL, what = "--df", fate = "will not be scored") {
  required <- c("study_site", "sexMale", "logAge_days")
  missing_required <- setdiff(required, names(df))
  
  fs_version_present <- any(c("fs_version_SA", "fs_version_CT", "fs_version_GM") %in% names(df))
  
  msgs <- c(
    if (length(missing_required) > 0)
      paste("Missing required column(s):", paste(missing_required, collapse = ", ")),
    if (!fs_version_present)
      "None of fs_version_SA, fs_version_CT, or fs_version_GM found in df"
  )
  
  if (is.character(ref_data) && !file.exists(ref_data)) {
    expr <- tryCatch(str2lang(ref_data), error = function(e)
      stop("could not parse --ref_data condition \"", ref_data, "\": ",
           conditionMessage(e), call. = FALSE))
    #names in the condition that aren't columns, ignoring base R constants like TRUE/T
    missing_ref <- setdiff(all.vars(expr), names(df))
    missing_ref <- missing_ref[!vapply(missing_ref, exists, logical(1), envir = baseenv())]
    if (length(missing_ref) > 0)
      msgs <- c(msgs, paste0("--ref_data condition \"", ref_data, "\" uses column(s) not in df: ",
                             paste(missing_ref, collapse = ", ")))
  }
  
  if (length(msgs) > 0) stop(paste(msgs, collapse = "\n"), call. = FALSE)
  
  #sexMale: 0/1, or NA for rows that can't be scored (an all-NA column is read as logical)
  sex <- df$sexMale
  if (!all(is.na(sex))) {
    if (!is.numeric(sex))
      stop("sexMale must be numeric (0 = female, 1 = male), not ", class(sex)[1], call. = FALSE)
    bad <- setdiff(unique(sex[!is.na(sex)]), c(0, 1))
    if (length(bad) > 0)
      stop("sexMale must be 0 (female), 1 (male) or NA; found ",
           paste(utils::head(bad, 5), collapse = ", "), call. = FALSE)
  }

  #rows missing sex, age or batch can't be scored (or used as reference rows): say how many
  warn_missing_covariates(df, required, what = what, fate = fate)

  #a CSV of reference rows (a path, or already read in by parse_args) gets the same checks
  ref_df <- if (is.data.frame(ref_data)) ref_data else if (is.character(ref_data) && file.exists(ref_data))
    data.table::fread(ref_data, na.strings = c("NA", "", '""'))
  if (!is.null(ref_df))
    tryCatch(check_df(ref_df, what = "--ref_data CSV", fate = "will not be used as reference rows"),
             error = function(e) stop("in --ref_data CSV: ", conditionMessage(e), call. = FALSE))

  invisible(TRUE)
}

#with a local model directory, say up if models are missing
check_model_dir <- function(model_dir, pheno_list, total, splits = c("A", "B")) {
  if (is.null(model_dir)) return(invisible(NULL))
  if (!dir.exists(model_dir))
    stop("model_dir does not exist: ", model_dir)

  want <- unlist(lapply(pheno_list, function(p)
    vapply(splits, function(s) model_path(p, s, total, model_dir, NULL), character(1))))
  gone <- want[!file.exists(want)]

  if (length(gone) == length(want))
    stop("no models for total=", as.character(total), " found in ", model_dir,
         "\n  expected files like ", basename(want[1]))
  if (length(gone) > 0)
    warning(length(gone), "/", length(want), " model file(s) not in ", model_dir,
            ":\n  ",
            paste(basename(utils::head(gone, 10)), collapse = "\n  "),
            if (length(gone) > 10) paste0("\n  ... and ", length(gone) - 10, " more"))

  invisible(gone)
}

#when streaming from github, fail now if models aren't reachable at model_ref
#rather than failing one phenotype at a time. probes a few model urls and
#stops at the first one that responds
check_model_remote <- function(model_dir, pheno_list, total, model_ref,
                               splits = c("A", "B"), n_probe = 3) {
  if (!is.null(model_dir)) return(invisible(NULL))

  probe <- unlist(lapply(utils::head(pheno_list, n_probe), function(p)
    vapply(splits, function(s) model_path(p, s, total, NULL, model_ref), character(1))))

  status <- vapply(probe, function(u) {
    h <- tryCatch(curlGetHeaders(u), error = function(e) NULL)
    if (is.null(h)) NA_integer_ else as.integer(attr(h, "status"))
  }, integer(1))

  if (any(status %in% 200L)) return(invisible(NULL))

  if (all(is.na(status)))
    stop("could not reach GitHub to check for models. Check your internet ",
         "connection, or pass local models with --model_dir", call. = FALSE)
  stop("no models found on GitHub for total=", as.character(total),
       " at model_ref '", model_ref, "' (HTTP ", paste(unique(status), collapse = "/"),
       ")\n  tried e.g. ", probe[1],
       ";\n pass local models with --model_dir",
       call. = FALSE)
}

#sex coding used by the models: pvc(logAge_days, by = sexEffect) with sexEffect = -1 female / +1 male
#(matches SEX_SPECIAL_TERM in code/gamlss_fit_funs.R)
add_sex_effect <- function(d) {
  if (is.null(d) || !"sexMale" %in% names(d)) return(d)
  d$sexEffect <- 2 * d$sexMale - 1
  d
}

#rows that define the reference group for batch offsets, from --ref_data:
#  list(mask = logical, one per row of df, or NULL; ext = data.frame of external reference rows, or NULL)
#a condition is evaluated once on the full df. Rows where it is NA (e.g. a missing diagnosis)
#are left out of the reference group, with a warning, but are still scored
resolve_ref <- function(ref_data, df) {
  #no refdata
  if (is.null(ref_data)) return(list(mask = NULL, ext = NULL))
  #refdata is a separate dataframe
  if (is.data.frame(ref_data)) return(list(mask = NULL, ext = ref_data))
  #logical on condition defined by ref_data
  expr <- str2lang(ref_data)
  mask <- eval(expr, df, globalenv())
  if (!is.logical(mask) || length(mask) != nrow(df))
    stop("--ref_data condition \"", ref_data, "\" must give TRUE/FALSE for every row of --df",
         call. = FALSE)
  n_na <- sum(is.na(mask))
  if (n_na > 0) {
    cols <- intersect(all.vars(expr), names(df))
    warning(n_na, " of ", nrow(df), " row(s) of --df left out of the reference group because ",
            "--ref_data condition \"", ref_data, "\" is NA for them (missing values in ",
            paste(cols, collapse = ", "), "). These rows are still scored",
            call. = FALSE, immediate. = TRUE)
    mask[is.na(mask)] <- FALSE
  }
  list(mask = mask, ext = NULL)
}

#numeric training ranges of the model's pb() and pvc() smooths, read from the basis settings
#that sanitize_gamlss() stores on each smoother ($spec: x, xl, xr = fitted range padded by 1%)
training_ranges <- function(m) {
  rngs <- list()
  for (par in m$parameters) {
    for (sm in m[[paste0(par, ".coefSmo")]]) {
      spec <- sm$spec
      if (!is.list(spec) || is.null(spec$x) || !is.numeric(spec$xl) || !is.numeric(spec$xr)) next
      r <- c(spec$xl, spec$xr)
      v <- spec$x
      rngs[[v]] <- if (is.null(rngs[[v]])) r else c(max(rngs[[v]][1], r[1]), min(rngs[[v]][2], r[2]))
    }
  }
  rngs
}

#find scorable rows for a given pheno. `what` names the data in messages
scorable_rows <- function(m, df, pheno, batch, what = NULL) {
  lab    <- if (is.null(what)) pheno else paste0(pheno, " (", what, ")")
  preds  <- unlist(list_predictors(m))
  needed <- c(pheno, preds)
  
  #check all cols available
  missing_cols <- setdiff(needed, names(df))
  if (length(missing_cols) > 0) {
    warning(lab, ": missing column(s) ", paste(missing_cols, collapse = ", "))
    return(integer(0))
  }
  
  #no NAs
  ok <- stats::complete.cases(as.data.frame(df)[, needed, drop = FALSE])
  
  #ignore batch variable
  check_preds <- setdiff(preds, batch)
  
  #check factor range - drop rows with unseen levels
  for (p in check_preds) {
    xlev <- unique(unlist(lapply(m$parameters, function(par) m[[paste0(par, ".xlevels")]][[p]])))
    if (length(xlev) == 0) next   #not a factor in the model
    unseen <- ok & !(as.character(df[[p]]) %in% xlev)
    if (any(unseen)) {
      warning(lab, ": dropping ", sum(unseen), " row(s) with ", p,
              " level(s) not seen when the model was fit")
    }
    ok <- ok & !unseen
  }
  
  #check numeric range & warn if extrapolating
  rngs <- training_ranges(m)
  for (p in intersect(check_preds, names(rngs))) {
    v   <- suppressWarnings(as.numeric(df[[p]]))
    oob <- ok & !is.na(v) & (v < rngs[[p]][1] | v > rngs[[p]][2])
    if (any(oob)) {
      warning(lab, ": ", sum(oob), " row(s) with ", p, " outside the fitted range [",
              signif(rngs[[p]][1], 6), ", ", signif(rngs[[p]][2], 6),
              "] - centiles are extrapolated")
    }
  }
  
  which(ok)
}

#signal a scoring failure as a warning so the run continues, tagged "score_error"
#so the run log can report it as an error
score_error <- function(...) {
  warning(structure(class = c("score_error", "warning", "condition"),
                    list(message = paste0(...), call = NULL)))
}

#is `lab` (a term label) random(<batch>)?
is_random_batch <- function(lab, batch) {
  e <- tryCatch(str2lang(lab), error = function(err) NULL)
  if (is.null(e) || !is.call(e) || !identical(e[[1]], as.name("random"))) return(FALSE)
  mc <- tryCatch(match.call(gamlss::random, e), error = function(err) NULL)
  !is.null(mc) && identical(mc$x, as.name(batch))
}

#the moments whose batch effect is removed and re-estimated for a new batch: every moment
#whose formula has `batch` (mu & sigma: random(study_site); nu: study_site as a fixed factor
#in some models). The adjustment fits one intercept shift per moment, which absorbs a dropped
#random effect or fixed main effect, but not a batch interaction, so those are refused
batch_moments <- function(m, batch) {
  out <- character(0)
  for (p in m$parameters) {
    fo <- m[[paste0(p, ".formula")]]
    if (is.null(fo) || !batch %in% all.vars(fo)) next #no batch term in moment, skip
    labs <- attr(stats::terms(fo), "term.labels")
    labs <- labs[vapply(labs, function(l) batch %in% all.vars(str2lang(l)), logical(1))]
    bad  <- labs[!(labs == batch | vapply(labs, is_random_batch, logical(1), batch = batch))]
    if (length(bad))
      stop(p, " has ", batch, " in term(s) ", paste(bad, collapse = ", "),
           ": only random(", batch, ") or a ", batch, " main effect can be re-estimated ",
           "for a new batch", call. = FALSE)
    out <- c(out, p)
  }
  if (length(out) == 0) stop("no moment of the model contains ", batch, call. = FALSE)
  out
}

#predict_score.list() reads link-scale parameters with gamlss2's links for the family:
#make sure they are the links the model was fit with
check_links <- function(m) {
  fam <- getFromNamespace("complete_family", "gamlss2")(m$family[1])
  for (p in m$parameters) {
    if (!identical(m[[paste0(p, ".link")]], fam$links[[p]]))
      stop(p, " link '", m[[paste0(p, ".link")]], "' differs from gamlss2's '",
           fam$links[[p]], "' for ", m$family[1], call. = FALSE)
  }
  invisible(TRUE)
}

#levels of `batch` seen in the fit: random() effect levels and fixed-factor levels
known_batches <- function(m, batch) {
  known <- character(0)
  for (p in m$parameters) {
    known <- union(known, m[[paste0(p, ".xlevels")]][[batch]])
    sm <- colnames(m[[paste0(p, ".s")]])
    for (i in which(vapply(sm, is_random_batch, logical(1), batch = batch)))
      known <- union(known, names(gamlss::getSmo(m, p, which = i)$coef))
  }
  known
}

#centiles of y under response-scale parameters `par` (data frame of mu, sigma, ...)
family_centiles <- function(fam, y, par) {
  pfun <- get(paste0("p", fam), envir = asNamespace("gamlss.dist"))
  do.call(pfun, c(list(q = y), as.list(par)))
}

#report how one batch was scored, for the end-of-run SITES summary. This signals a plain
#condition: score_pheno_logged() records it, and with no handler (e.g. score_rows() called
#directly) it does nothing. status: "in-sample", "re-estimated", "too few reference rows",
#"adjustment failed"; n: rows of the batch being scored
site_status <- function(site, status, n, split) {
  signalCondition(structure(class = c("site_status", "condition"),
                            list(message = status, call = NULL, site = site, status = status,
                                 n = n, split = split)))
  invisible(NULL)
}

#score the rows of `d` (all scorable) with model m. Rows from batches seen in the fit are scored
#in-sample, with their fitted batch effect. Each new batch has its batch effect removed with
#gamlssTools::predict_params(drop.term = batch) and re-estimated by
#gamlss2charts::predict_score() (list method) from its reference rows:
#  ref_mask: logical per row of d (reference rows), or NULL (all rows of the batch)
#  ref_ext:  external reference rows (already checked as scorable), or NULL
#returns centiles, NA where a batch had too few reference rows or its adjustment failed
score_rows <- function(m, d, pheno, batch, ref_mask = NULL, ref_ext = NULL, min_ref, split = "") {
  fam  <- m$family[1]
  site <- as.character(d[[batch]])
  y    <- d[[pheno]]
  cent <- rep(NA_real_, nrow(d))

  #scorable_rows() has already range-checked, once per pheno
  old <- options(gamlssTools.range_check = FALSE)
  on.exit(options(old), add = TRUE)

  known  <- known_batches(m, batch)
  in_idx <- which(site %in% known)
  #score centiles from in-sample batches
  if (length(in_idx) > 0) {
    par <- gamlssTools::predict_params(m, d[in_idx, , drop = FALSE], type = "response")
    cent[in_idx] <- family_centiles(fam, y[in_idx], par)
    for (b in unique(site[in_idx])) site_status(b, "in-sample", sum(site == b), split)
  }

  #ID new batches
  new_batches <- setdiff(unique(site), known)
  if (length(new_batches) > 0) {
    adj <- batch_moments(m, batch) #which moments to re-estimate
    check_links(m)
  }
  #loop over
  for (b in new_batches) {
    b_idx <- which(site == b)
    ref_rows <- if (!is.null(ref_ext)) {
      ref_ext[as.character(ref_ext[[batch]]) == b, , drop = FALSE]
    } else if (!is.null(ref_mask)) {
      d[b_idx[ref_mask[b_idx]], , drop = FALSE]
    }
    n_ref <- if (is.null(ref_rows)) length(b_idx) else nrow(ref_rows)
    if (n_ref == 0 || n_ref < min_ref) {
      warning(pheno, " split ", split, ": only ", n_ref, " reference row(s) in ", batch, " '", b,
              "' (min_ref = ", min_ref, "); returning NA")
      site_status(b, "too few reference rows", length(b_idx), split)
      next
    }

    adjusted <- TRUE
    cent[b_idx] <- tryCatch({
      new_rows <- d[b_idx, , drop = FALSE]
      params <- list(new = gamlssTools::predict_params(m, new_rows, drop.term = batch))
      if (!is.null(ref_rows)){
        params$ref <- gamlssTools::predict_params(m, ref_rows, drop.term = batch)
      }
      cb <- gamlss2charts::predict_score(params, newdata = new_rows, refdata = ref_rows,
                                         feat = pheno, family = fam, type = "cent",
                                         adjust = TRUE, which.params = adj, scale = "link")
      stopifnot("predict_score() returned the wrong number of centiles" =
                  length(cb) == length(b_idx))
      cb
    }, error = function(e) {
      adjusted <<- FALSE
      score_error(pheno, " split ", split, ": ", batch, " '", b,
                  "' could not be adjusted, returning NA (", conditionMessage(e), ")")
      rep(NA_real_, length(b_idx))
    })
    site_status(b, if (adjusted) "re-estimated" else "adjustment failed", length(b_idx), split)
  }

  #don't let centile = 1 or 0 (undef z scores)
  cent[!is.na(cent) & cent == 1] <- 0.99999999999999994 #largest number w/o rounding to 1
  cent[!is.na(cent) & cent == 0] <- 0.0000000000000000000000001
  cent
}

#stream one split's model, z-score the rows it can handle, then discard
score_split <- function(pheno, split, model_dir, model_ref, total, df, batch, ref, min_ref) {
  m <- tryCatch(
    read_model(model_path(pheno, split, total, model_dir, model_ref)), #local or github url
    error = function(e) {
      score_error(pheno, " split ", split, ": could not read model (", conditionMessage(e), ")")
      NULL
    }
  )
  if (is.null(m)) return(NULL)
  on.exit({ rm(m); gc(verbose = FALSE) }, add = TRUE)
  
  idx <- scorable_rows(m, df, pheno, batch)
  if (length(idx) == 0) {
    warning(pheno, " split ", split, ": no scorable rows")
    return(NULL)
  }

  #reference rows: the --ref_data condition on the scored rows, or a scorable external CSV
  ref_mask <- if (!is.null(ref$mask)) ref$mask[idx]
  ref_ext  <- if (!is.null(ref$ext))
    ref$ext[scorable_rows(m, ref$ext, pheno, batch, what = "--ref_data CSV"), , drop = FALSE]

  #if scoring fails, return NA for this split
  #(NAs in a --ref_data condition were already set to FALSE by resolve_ref())
  cent <- tryCatch(
    score_rows(m, as.data.frame(df)[idx, , drop = FALSE], pheno, batch,
               ref_mask = ref_mask, ref_ext = ref_ext, min_ref = min_ref, split = split),
    error = function(e) {
      score_error(pheno, " split ", split, ": scoring failed, returning NA (",
                  conditionMessage(e), ")")
      NULL
    }
  )
  z <- if (is.null(cent)) rep(NA_real_, length(idx)) else qnorm(cent)

  out <- data.frame(.row_id = df$.row_id[idx], z = z)
  names(out)[2] <- paste0("z_", split)
  out
}

#score a pheno against every split model and average the z-scores
score_pheno <- function(pheno, df, total, batch, splits = c("A", "B"), ref, min_ref,
                        model_dir, model_ref) {
  per_split <- Filter(Negate(is.null), lapply(splits, score_split,
                                              pheno = pheno,
                                              model_dir = model_dir,
                                              model_ref = model_ref,
                                              total = total, 
                                              df = df,
                                              batch = batch, 
                                              ref = ref, 
                                              min_ref = min_ref))
  if (length(per_split) == 0) {
    warning(pheno, ": no scores")
    return(NULL)
  }
  
  z_tbl  <- Reduce(function(a, b) dplyr::full_join(a, b, by = ".row_id"), per_split)
  z_cols <- setdiff(names(z_tbl), ".row_id")
  z_mat  <- as.matrix(z_tbl[, z_cols, drop = FALSE]) #pull zscores into matrix
  
  #average over whichever split models could score each subject
  n_splits <- rowSums(!is.na(z_mat))
  keep     <- n_splits > 0
  if (!any(keep)) {
    warning(pheno, ": no scorable subjects")
    return(NULL)
  }
  
  n_partial <- sum(n_splits[keep] < length(splits))
  if (n_partial > 0) {
    warning(pheno, ": ", n_partial, " subject(s) scored on fewer than ",
            length(splits), " split models")
  }
  
  z_mean <- rowMeans(z_mat[keep, , drop = FALSE], na.rm = TRUE)

  #reformat and convert mean back to centile space
  out <- data.frame(.row_id = z_tbl$.row_id[keep], z_mean, pnorm(z_mean))
  names(out) <- c(".row_id", paste0(pheno, c("_z", "_centile")))
  out
}

#score one pheno, collecting its warnings and errors instead of printing them.
#an error returns NULL scores (pheno left out of the output) instead of stopping the run.
#returns list(scores = score_pheno() output or NULL, log = data.frame(pheno, type, message) or NULL,
#             sites = data.frame(pheno, split, site, status, n) or NULL, see site_status())
score_pheno_logged <- function(pheno, ...) {
  log <- list()
  sites <- list()
  add_log <- function(type, msg) {
    log[[length(log) + 1]] <<- data.frame(pheno = pheno, type = type, message = msg)
  }

  scores <- withCallingHandlers(
    tryCatch(
      score_pheno(pheno, ...),
      error = function(e) {
        add_log("error", paste0(pheno, ": scoring failed, skipping (", conditionMessage(e), ")"))
        NULL
      }
    ),
    warning = function(w) {
      add_log(if (inherits(w, "score_error")) "error" else "warning", conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    site_status = function(s) {
      sites[[length(sites) + 1]] <<- data.frame(pheno = pheno, split = s$split,
                                                site = as.character(s$site),
                                                status = s$status, n = s$n)
    }
  )

  list(scores = scores, log = do.call(rbind, log), sites = do.call(rbind, sites))
}

#headings for the SITES summary, in the order they are printed
SITE_STATUS_TEXT <- c(
  "re-estimated" =
    "Out-of-sample sites: batch offsets re-estimated from your reference rows",
  "too few reference rows" =
    "Out-of-sample sites NOT scored: fewer reference rows than --min_ref",
  "adjustment failed" =
    "Out-of-sample sites NOT scored: re-estimating the batch offsets failed (see ERRORS)",
  "in-sample" = paste0(
    "In-sample sites: the batch label matches a site in the models' training data, so these rows\n",
    "were scored with that training site's fitted offsets.\n",
    "If this is new data that should not share the training site's offsets, give it a new label")
)

#print how each site (batch) was scored: one line per site and status, counting phenotypes.
#`sites`: rows from score_pheno_logged()$sites (or the per-phenotype files written by array
#tasks); `n_phenos`: number of phenotypes the run tried to score
report_sites <- function(sites, n_phenos) {
  if (is.null(sites) || nrow(sites) == 0) return(invisible(NULL))
  sites$site <- as.character(sites$site)
  cat("\n==== SITES (", length(unique(sites$site)), " site(s)) ====\n", sep = "")
  for (st in intersect(names(SITE_STATUS_TEXT), unique(sites$status))) {
    s <- sites[sites$status == st, , drop = FALSE]
    cat("\n", SITE_STATUS_TEXT[[st]], ":\n", sep = "")
    for (b in sort(unique(s$site))) {
      sb <- s[s$site == b, , drop = FALSE]
      ph <- unique(sb$pheno)
      cat("  ", b, ": ", max(sb$n), " row(s), ", length(ph), "/", n_phenos, " phenotype(s)",
          if (length(ph) < n_phenos)
            paste0(" (", paste(utils::head(ph, 5), collapse = ", "), if (length(ph) > 5) ", ...", ")"),
          "\n", sep = "")
    }
  }
  mixed <- names(which(tapply(sites$status, sites$site, function(x) length(unique(x)) > 1)))
  if (length(mixed) > 0)
    cat("\nNOTE: ", paste(mixed, collapse = ", "), " scored differently across phenotypes or ",
        "split models (listed under more than one heading above)\n", sep = "")
  invisible(NULL)
}

#file next to an array task's scores holding its site statuses (scores/<pheno>.sites.csv)
sites_file <- function(scores_file) paste0(sub("\\.csv$", "", scores_file), ".sites.csv")
