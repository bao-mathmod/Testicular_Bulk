suppressPackageStartupMessages({
  library(dplyr); library(readr); library(ggplot2)
  library(stringr); library(tidyr); library(data.table)
})

PRJ   <- "/mnt/d12b/NSCLC/bulkrna/data"
OD    <- tail(sort(Sys.glob(file.path(PRJ, "06_rmats", "out_*"))), 1)
stopifnot(length(OD) == 1)

alpha <- 0.05
dpsi  <- 0.10
minMeanJct <- 10

GTF <- file.path(PRJ, "ref", "Homo_sapiens.GRCh38.109.gtf")
BAM <- list.files(file.path(PRJ, "03_align", "pass2"),
                  pattern = "Aligned.sortedByCoord.out.bam$", full.names = TRUE, recursive = TRUE)

# ---- helpers ----
split_nums <- function(x) {
  if (is.na(x) || x == "") return(numeric(0))
  as.numeric(strsplit(x, ",", fixed = TRUE)[[1]])
}
add_mean_junction_cov <- function(df) {
  cols <- intersect(colnames(df),
                    c("IJC_SAMPLE_1","SJC_SAMPLE_1","IJC_SAMPLE_2","SJC_SAMPLE_2"))
  if (length(cols) < 4) {
    df$mean_junction_coverage <- NA_real_; return(df)
  }
  df$mean_junction_coverage <- vapply(seq_len(nrow(df)), function(i) {
    ij1 <- split_nums(df$IJC_SAMPLE_1[i]); sj1 <- split_nums(df$SJC_SAMPLE_1[i])
    ij2 <- split_nums(df$IJC_SAMPLE_2[i]); sj2 <- split_nums(df$SJC_SAMPLE_2[i])
    v   <- c(ij1 + sj1, ij2 + sj2)
    if (length(v) == 0) return(NA_real_)
    mean(v, na.rm = TRUE)
  }, numeric(1))
  df
}

# ---- detect available event types and flavor (JC/JCEC) ----
mats_files <- list.files(OD, pattern="\\.MATS\\.(JC|JCEC)\\.txt$", full.names=TRUE)
if (length(mats_files) == 0) stop("No *.MATS.JC/JCEC.txt files found in: ", OD)

event_types <- unique(sub("\\.MATS\\..*$","", basename(mats_files)))
# Prefer JCEC if present
flavor <- if (any(grepl("\\.MATS\\.JCEC\\.txt$", mats_files))) "JCEC" else "JC"

message("Using OD: ", OD)
message("Detected event types: ", paste(event_types, collapse=", "))
message("Using flavor: ", flavor)

# ---- try maser first (if available) ----
use_maser <- requireNamespace("maser", quietly = TRUE)
m_obj <- NULL
if (use_maser) {
  message("Trying maser import…")
  try({
    m_obj <- maser::maser(OD, c("Control","Treatment"), ftype = flavor)
    # sanity: ensure at least one type yields data
    tmp <- try(maser::events(m_obj, type = event_types[1]), silent = TRUE)
    if (inherits(tmp, "try-error") || is.null(tmp)) m_obj <- NULL
  }, silent = TRUE)
  if (is.null(m_obj)) message("maser import failed or returned no events; will parse tables directly.")
} else {
  message("maser not installed/loaded; will parse tables directly.")
}

# ---- function to load an event table, via maser if available, else direct readr ----
load_event <- function(tp) {
  if (!is.null(m_obj)) {
    ev <- try(maser::events(m_obj, type = tp), silent = TRUE)
    if (!inherits(ev, "try-error") && !is.null(ev)) return(as.data.frame(ev))
    # fallback: some versions provide summary()
    ev <- try(maser::summary(m_obj, type = tp), silent = TRUE)
    if (!inherits(ev, "try-error") && !is.null(ev)) return(as.data.frame(ev))
  }
  # direct read from rMATS
  f <- file.path(OD, paste0(tp, ".MATS.", flavor, ".txt"))
  if (!file.exists(f)) stop("Missing rMATS table: ", f)
  readr::read_tsv(f, show_col_types = FALSE, progress = FALSE)
}

# ---- process each event type ----
dir.create(file.path(OD, "filtered"), showWarnings = FALSE)
sum_list <- list()

pdf(file.path(OD, "plots_rmats_volcano.pdf"), width = 8, height = 6)
for (tp in event_types) {
  ev <- load_event(tp)

  # standard columns check
  needed <- c("IncLevelDifference","FDR")
  miss   <- setdiff(needed, colnames(ev))
  if (length(miss) > 0) {
    stop("Event ", tp, " table missing columns: ", paste(miss, collapse=", "))
  }

  ev$abs_dpsi <- abs(ev$IncLevelDifference)
  ev <- add_mean_junction_cov(ev)

  tested_n <- nrow(ev)
  filt <- ev %>% filter(!is.na(FDR), FDR < alpha, abs_dpsi >= dpsi)
  if (!all(is.na(ev$mean_junction_coverage))) {
    filt <- filt %>% filter(mean_junction_coverage >= minMeanJct)
  }

  sig_n <- nrow(filt)
  med_abs <- if (sig_n > 0) median(filt$abs_dpsi, na.rm = TRUE) else NA_real_

  sum_list[[tp]] <- data.frame(
    type = tp,
    tested = tested_n,
    sig_FDR = sig_n,
    median_abs_dpsi_sig = med_abs
  )

  out_csv <- file.path(OD, "filtered",
                       sprintf("rmats_%s_sig_FDR%.2f_dpsi%.2f_cov%d_%s.csv",
                               tp, alpha, dpsi, minMeanJct, flavor))
  readr::write_csv(filt, out_csv)

  # volcano plot (try maser helper if available)
  plotted <- FALSE
  if (!is.null(m_obj) && "volcano" %in% getNamespaceExports("maser")) {
    p <- try(maser::volcano(m_obj, fdr = alpha, deltaPSI = dpsi, type = tp), silent = TRUE)
    if (!inherits(p, "try-error")) { print(p); plotted <- TRUE }
  }
  if (!plotted) {
    gg <- ggplot(ev, aes(x = IncLevelDifference, y = -log10(pmax(FDR, 1e-320)))) +
      geom_point(alpha = 0.3) +
      geom_vline(xintercept = c(-dpsi, dpsi), linetype = "dashed") +
      geom_hline(yintercept = -log10(alpha), linetype = "dashed") +
      labs(title = paste0("Volcano: ", tp, " (", flavor, ")"),
           x = expression(Delta*PSI), y = expression(-log[10]~FDR)) +
      theme_minimal()
    print(gg)
  }
}
dev.off()

sum_tbl <- bind_rows(sum_list)
readr::write_csv(sum_tbl, file.path(OD, sprintf("rmats_summary_by_type_%s.csv", flavor)))
print(sum_tbl)

cat("\n===== SUMMARY =====\n")
cat("Total significant (FDR <", alpha, ", |ΔPSI| >=", dpsi,
    ", mean jct >=", minMeanJct, ", flavor=", flavor, "): ",
    sum(sum_tbl$sig_FDR), "\n", sep = "")
print(sum_tbl)
