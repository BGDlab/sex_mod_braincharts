# Script for obtaining reference (centile/z scores) from new data 
# benchmarked on brain charts from Gardner et al.

##################################
### LOAD PACKAGES
##################################

library(dplyr)
library(data.table)
library(gamlss)
#(re)install from github unless the installed copy came from `ref`.
#`ref` can be a branch name or a commit SHA
install_github_ref <- function(repo, ref) {
  pkg <- basename(repo)
  installed_ref <- if (requireNamespace(pkg, quietly = TRUE)) {
    utils::packageDescription(pkg)$RemoteRef
  }
  if (is.null(installed_ref) || !identical(installed_ref, ref)) {
    message("installing ", repo, "@", ref, " (found: ",
            if (is.null(installed_ref)) "none" else installed_ref, ")")
    remotes::install_github(paste0(repo, "@", ref), upgrade = "never",
                            build_vignettes = FALSE, force = TRUE)
  }
}

#--skip_install: packages were already checked (e.g. once by submit_oos_reference_scores.sh)
#--install_only: check/install packages, then exit
argv <- commandArgs(trailingOnly = TRUE)
skip_install <- "--skip_install" %in% argv
install_only <- "--install_only" %in% argv
argv <- argv[!argv %in% c("--skip_install", "--install_only")]

#pinned package versions:
#- gamlssTools: predict_params() (data-free prediction of pb()/pvc()/random() models
#- gamlss2charts: predict_score.list() with `scale`/`which.params`, from the not-yet-merged PR
#  at megardn/gamlss2charts. TODO: switch to andy1764/gamlss2charts@<merge SHA> once merged
GAMLSSTOOLS_REF   <- "6a3793554a253f3cccbb86493c3f47c30c33ff82"
GAMLSS2CHARTS_REF <- "8ce31665a4fe8ffcdd7fd4686ace96c626dbbf31"

if (!skip_install) {
  install_github_ref("BGDlab/gamlssTools", GAMLSSTOOLS_REF)
  install_github_ref("megardn/gamlss2charts", GAMLSS2CHARTS_REF)
}
if (install_only) quit(save = "no", status = 0)
library(gamlssTools)
library(gamlss2charts)

#fail now on stale installs (e.g. with --skip_install), rather than once per phenotype
if (!exists("predict_params", envir = asNamespace("gamlssTools"), inherits = FALSE))
  stop("gamlssTools ", packageVersion("gamlssTools"), " has no predict_params(); install ",
       "BGDlab/gamlssTools@", GAMLSSTOOLS_REF, call. = FALSE)
local({
  ps_list <- getS3method("predict_score", "list", envir = asNamespace("gamlss2charts"),
                         optional = TRUE)
  if (is.null(ps_list) || !all(c("which.params", "scale") %in% names(formals(ps_list))))
    stop("gamlss2charts ", packageVersion("gamlss2charts"), " has out-of-date predict_score()",
         " list method; install megardn/gamlss2charts@",
         GAMLSS2CHARTS_REF, call. = FALSE)
})

##################################
### LOAD HELPER FUNCTIONS
##################################

#source the helpers next to this script, so script and helpers always match; without a
#local copy, stream them from github
helper_url <- "https://raw.githubusercontent.com/BGDlab/sex_mod_braincharts/refs/heads/main/scoring_new_data/oos_reference_scores_helper_funs.R"

script_dir <- function() {
  #Rscript
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f) > 0) return(dirname(normalizePath(gsub("~+~", " ", f[1], fixed = TRUE))))
  #source()'d interactively
  ofile <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (!is.null(ofile)) return(dirname(normalizePath(ofile)))
  getwd()
}

local_helpers <- file.path(script_dir(), "oos_reference_scores_helper_funs.R")
if (file.exists(local_helpers)) {
  source(local_helpers)
} else {
  tryCatch(
    source(helper_url),
    error = function(e)
      stop("no helper functions at ", local_helpers, " and could not source them from ",
           "GitHub (", conditionMessage(e), ")", call. = FALSE)
  )
}

##################################
### DEFINE ARGUMENTS
##################################

#--pheno <name>: score this one phenotype instead of --pheno_list 
# for use with slurm job arrays
pheno <- NULL
i <- which(argv == "--pheno" | startsWith(argv, "--pheno="))
if (length(i) > 1) stop("--pheno given more than once", call. = FALSE)
if (length(i) == 1) {
  if (startsWith(argv[i], "--pheno=")) {
    pheno <- sub("^--pheno=", "", argv[i]); drop <- i
  } else {
    if (i == length(argv) || startsWith(argv[i + 1], "--"))
      stop("missing value for --pheno", call. = FALSE)
    pheno <- argv[i + 1]; drop <- c(i, i + 1)
  }
  if (!nzchar(pheno)) stop("empty value for --pheno", call. = FALSE)
  if (any(grepl("^--pheno[_-]list", argv)))
    stop("use --pheno or --pheno_list, not both", call. = FALSE)
  argv <- argv[-drop]
}

args <- parse_args(argv)
print(args)

#data to score
df <- fread(args$df, na.strings = c("NA", "", '""'))

# phenotypes to score - defaults to all
pheno_list <- if (!is.null(pheno)) pheno else read_pheno_list(args$pheno_list)
pheno_list <- drop_tbv_if_total(pheno_list, args$total)
if (length(pheno_list) == 0)
  stop("no phenotypes to score with --total ", args$total, call. = FALSE)
#only fetch models for phenotypes that are columns of --df (the default list has all of them)
pheno_list <- keep_phenos_in_df(pheno_list, df,
                                quiet = identical(args$pheno_list, DEFAULTS$pheno_list))

##################################
### VALIDATE INPUT DATA
##################################

#check variables used in all phenotype models and in --ref_data
check_df(df, args$ref_data)

#stable row key
if (".row_id" %in% names(df)) {
  #already numbered if ran 'submit_oos_reference_scores.sh', check
  stopifnot(".row_id must be unique, non-missing whole numbers" =
              is.numeric(df$.row_id) && !anyNA(df$.row_id) &&
              all(df$.row_id == round(df$.row_id)) && !anyDuplicated(df$.row_id))
} else {
  df$.row_id <- seq_len(nrow(df))
}

df <- as.data.frame(df)

#sexEffect is derived from sexMale for the models; keep any input column of that name for the output
input_sex_effect <- df[["sexEffect"]]

#the models' sex coding (sexEffect = -1 female / +1 male), from sexMale
df <- add_sex_effect(df)
if (is.data.frame(args$ref_data)) args$ref_data <- add_sex_effect(args$ref_data)

#reference rows for estimating new batches' offsets: a condition is evaluated here, once
ref <- resolve_ref(args$ref_data, df)

#with a local model directory, fail now if it is missing or incomplete
check_model_dir(args$model_dir, pheno_list, args$total)

#when streaming, fail now if the models aren't on github at model_ref
check_model_remote(args$model_dir, pheno_list, args$total, args$model_ref)

##################################
### CALCULATE REFERENCE SCORES
##################################
print("calculating centiles...")

#score each pheno, holding its warnings and errors to print at the end of the run
results <- lapply(pheno_list, score_pheno_logged,
                  df = df,
                  total = args$total,
                  batch = args$batch,
                  ref = ref,
                  min_ref = args$min_ref,
                  model_dir = args$model_dir,
                  model_ref = args$model_ref)

df_cent  <- Filter(Negate(is.null), lapply(results, `[[`, "scores"))
log_df   <- do.call(rbind, lapply(results, `[[`, "log"))
sites_df <- do.call(rbind, lapply(results, `[[`, "sites"))

print(paste0("scored ", length(df_cent), "/", length(pheno_list), " phenotypes on ",
             nrow(df), " subjects"))

##################################
### SAVE OUTPUTS
##################################
if (!is.null(pheno)) {
  #array task (--pheno): write just the row key and this pheno's scores (scored rows only)
  fwrite(if (length(df_cent) > 0) df_cent[[1]] else data.frame(.row_id = integer(0)),
         args$out_file)
  #and how each site was scored, for combine_oos_reference_scores.R's SITES summary
  if (!is.null(sites_df)) fwrite(sites_df, sites_file(args$out_file))
} else {
  #rejoin to the full input data by row key
  df_full_cent <- df
  for (s in df_cent) {
    rows <- match(df_full_cent$.row_id, s$.row_id)
    for (col in setdiff(names(s), ".row_id")) {
      df_full_cent[[col]] <- s[[col]][rows]
    }
  }
  df_full_cent$.row_id <- NULL
  df_full_cent$sexEffect <- input_sex_effect #NULL (dropped) unless --df had this column
  fwrite(df_full_cent, args$out_file)
}

##################################
### REPORT WARNINGS & ERRORS
##################################
#identical messages (e.g. package warnings repeated for every pheno) are shown once,
#with the phenotypes they came from
if (is.null(log_df)) {
  cat("\nno warnings or errors\n")
} else {
  for (type in c("error", "warning")) {
    l <- log_df[log_df$type == type, , drop = FALSE]
    if (nrow(l) == 0) next
    cat("\n==== ", toupper(type), "S (", nrow(l), " from ", length(unique(l$pheno)),
        " phenotype(s)) ====\n", sep = "")
    for (msg in unique(l$message)) {
      phenos <- unique(l$pheno[l$message == msg])
      cat("\n", msg, "\n", sep = "")
      if (length(phenos) > 1 || !grepl(phenos, msg, fixed = TRUE))
        cat("  [", length(phenos), " phenotype(s): ", paste(utils::head(phenos, 5), collapse = ", "),
            if (length(phenos) > 5) ", ...", "]\n", sep = "")
    }
  }
}

#how each site was scored: in-sample (training site label) vs out-of-sample (re-estimated)
report_sites(sites_df, length(pheno_list))
