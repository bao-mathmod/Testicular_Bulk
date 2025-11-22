suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(stringr)
  library(ggplot2); library(jsonlite)
})

# --------- config ---------
PRJ   <- "/mnt/d12b/NSCLC/bulkrna/data"
RUNS  <- sort(Sys.glob(file.path(PRJ, "06_rmats", "out_*")))
stopifnot(length(RUNS) > 0)
OD    <- tail(RUNS, 1)  # latest rMATS output

CACHE_ROOT <- file.path(PRJ, "06_rmats")
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
CACHE <- file.path(CACHE_ROOT, paste0("cache_", STAMP))
dir.create(CACHE, showWarnings = FALSE)

alpha <- 0.05
dpsi  <- 0.10
minMeanJct <- 10  # optional coverage floor

message("[INFO] rMATS dir: ", OD)
message("[INFO] Cache dir: ", CACHE)

# --------- helpers ---------
split_nums <- function(x) {
  if (is.na(x) || x == "") return(numeric(0))
  as.numeric(strsplit(x, ",", fixed = TRUE)[[1]])
}
mean_jct_cov <- function(df) {
  has <- all(c("IJC_SAMPLE_1","SJC_SAMPLE_1","IJC_SAMPLE_2","SJC_SAMPLE_2") %in% names(df))
  if (!has) return(rep(NA_real_, nrow(df)))
  vapply(seq_len(nrow(df)), function(i) {
    ij1 <- split_nums(df$IJC_SAMPLE_1[i]); sj1 <- split_nums(df$SJC_SAMPLE_1[i])
    ij2 <- split_nums(df$IJC_SAMPLE_2[i]); sj2 <- split_nums(df$SJC_SAMPLE_2[i])
    vv  <- c(ij1 + sj1, ij2 + sj2)
    if (length(vv) == 0) return(NA_real_) else mean(vv, na.rm = TRUE)
  }, numeric(1))
}
# Parse per-replicate PSI vectors from rMATS IncLevel fields ("0.72,0.66,0.70")
inclevel_to_vec <- function(x) {
  ifelse(is.na(x) | x=="", NA_character_, x) |>
    str_replace_all("NA", "") |>
    lapply(function(s) if (is.na(s) || s=="") numeric(0) else as.numeric(strsplit(s, ",", TRUE)[[1]]))
}

# --------- detect event types and flavor (JCEC preferred) ---------
mats_files <- list.files(OD, pattern="\\.MATS\\.(JC|JCEC)\\.txt$", full.names=TRUE)
if (length(mats_files) == 0) stop("No *.MATS.JC/JCEC.txt in: ", OD)
event_types <- unique(sub("\\.MATS\\..*$","", basename(mats_files)))
flavor <- if (any(grepl("\\.MATS\\.JCEC\\.txt$", mats_files))) "JCEC" else "JC"
message("[INFO] Event types: ", paste(event_types, collapse=", "))
message("[INFO] Flavor: ", flavor)

# --------- try maser() first; fallback to direct read ---------
maser_ok <- requireNamespace("maser", quietly = TRUE)
m_obj <- NULL
if (maser_ok) {
  message("[INFO] Import via maser() …")
  m_try <- try(maser::maser(OD, c("Control","Treatment"), ftype = flavor), silent = TRUE)
  if (!inherits(m_try, "try-error")) {
    # sanity: attempt to pull one table
    sanity <- try(maser::events(m_try, type = event_types[1]), silent = TRUE)
    if (!inherits(sanity, "try-error") && !is.null(sanity)) m_obj <- m_try
  }
}
if (is.null(m_obj)) message("[WARN] maser import not used; will parse tables directly.")

# --------- loader per event type ---------
load_event <- function(tp) {
  if (!is.null(m_obj)) {
    ev <- try(maser::events(m_obj, type = tp), silent = TRUE)
    if (!inherits(ev, "try-error") && !is.null(ev)) return(as.data.frame(ev))
    ev <- try(maser::summary(m_obj, type = tp), silent = TRUE)
    if (!inherits(ev, "try-error") && !is.null(ev)) return(as.data.frame(ev))
  }
  f <- file.path(OD, paste0(tp, ".MATS.", flavor, ".txt"))
  if (!file.exists(f)) stop("Missing table: ", f)
  readr::read_tsv(f, show_col_types = FALSE, progress = FALSE)
}

# --------- build objects per type ---------
all_meta     <- list()
all_filtered <- list()
all_PSI      <- list()
all_counts   <- list()

for (tp in event_types) {
  ev <- load_event(tp)
  if (!all(c("FDR","IncLevelDifference","IncLevel1","IncLevel2") %in% names(ev))) {
    stop("Table for ", tp, " missing essential columns.")
  }
  ev$abs_dpsi <- abs(ev$IncLevelDifference)
  ev$mean_junction_coverage <- mean_jct_cov(ev)

  # parse PSI matrices
  psi1 <- inclevel_to_vec(ev$IncLevel1)
  psi2 <- inclevel_to_vec(ev$IncLevel2)
  n1 <- max(lengths(psi1))
  n2 <- max(lengths(psi2))
  # build PSI matrix: columns labeled as C1..C(n1), T1..T(n2)
  PSI <- matrix(NA_real_, nrow = nrow(ev), ncol = n1 + n2)
  colnames(PSI) <- c(paste0("C", seq_len(n1)), paste0("T", seq_len(n2)))
  for (i in seq_len(nrow(ev))) {
    if (length(psi1[[i]])>0) PSI[i, seq_along(psi1[[i]])] <- psi1[[i]]
    if (length(psi2[[i]])>0) PSI[i, n1 + seq_along(psi2[[i]])] <- psi2[[i]]
  }
  rownames(PSI) <- ev$ID

  # counts matrix (mean of IJC+SJC per replicate group, per event)
  # You can also save raw IJC/SJC strings; here we save numeric summaries for speed.
  counts_mean <- ev$mean_junction_coverage
  names(counts_mean) <- ev$ID

  # metadata (annotation)
  meta_cols <- c("ID","GeneID","geneSymbol","chr","strand",
                 grep("exon|longExon|upstream|downstream|riExon", names(ev), value = TRUE))
  meta <- ev[, intersect(meta_cols, names(ev)), drop=FALSE]
  rownames(meta) <- ev$ID

  # filtering
  keep <- which(!is.na(ev$FDR) & ev$FDR < alpha & ev$abs_dpsi >= dpsi &
                  (is.na(ev$mean_junction_coverage) | ev$mean_junction_coverage >= minMeanJct))
  filtered <- ev[keep, , drop=FALSE]

  # save per type
  saveRDS(meta,   file.path(CACHE, paste0("meta_", tp, "_", flavor, ".rds")))
  saveRDS(PSI,    file.path(CACHE, paste0("psi_",  tp, "_", flavor, ".rds")))
  saveRDS(counts_mean, file.path(CACHE, paste0("counts_mean_", tp, "_", flavor, ".rds")))
  saveRDS(filtered,    file.path(CACHE, paste0("filtered_",    tp, "_", flavor, ".rds")))

  all_meta[[tp]]     <- meta
  all_PSI[[tp]]      <- PSI
  all_counts[[tp]]   <- counts_mean
  all_filtered[[tp]] <- filtered
}

# --------- optional: save the Maser object itself ---------
if (!is.null(m_obj)) {
  saveRDS(m_obj, file.path(CACHE, paste0("maser_object_", flavor, ".rds")))
}

# --------- project-level summary ---------
sum_tbl <- do.call(rbind, lapply(names(all_filtered), function(tp) {
  data.frame(
    type = tp,
    tested = nrow(all_meta[[tp]]),
    sig_FDR = nrow(all_filtered[[tp]]),
    median_abs_dpsi_sig = if (nrow(all_filtered[[tp]])>0)
      median(abs(all_filtered[[tp]]$IncLevelDifference), na.rm=TRUE) else NA_real_
  )
}))
write_csv(sum_tbl, file.path(CACHE, paste0("summary_by_type_", flavor, ".csv")))
print(sum_tbl)

# --------- manifest ---------
manifest <- list(
  project_root = PRJ,
  rmats_dir    = OD,
  flavor       = flavor,
  cache_dir    = CACHE,
  thresholds   = list(FDR = alpha, abs_dpsi = dpsi, minMeanJct = minMeanJct),
  files = list(
    meta       = setNames(file.path(CACHE, paste0("meta_",    names(all_meta), "_", flavor, ".rds")),    names(all_meta)),
    psi        = setNames(file.path(CACHE, paste0("psi_",     names(all_PSI),  "_", flavor, ".rds")),    names(all_PSI)),
    countsmean = setNames(file.path(CACHE, paste0("counts_mean_", names(all_counts), "_", flavor, ".rds")), names(all_counts)),
    filtered   = setNames(file.path(CACHE, paste0("filtered_", names(all_filtered), "_", flavor, ".rds")), names(all_filtered)),
    maser_object = if (!is.null(m_obj)) file.path(CACHE, paste0("maser_object_", flavor, ".rds")) else NULL,
    summary_csv  = file.path(CACHE, paste0("summary_by_type_", flavor, ".csv"))
  )
)
write_json(manifest, file.path(CACHE, "manifest.json"), pretty = TRUE, auto_unbox = TRUE)

message("[OK] Cached all objects. See: ", CACHE)
