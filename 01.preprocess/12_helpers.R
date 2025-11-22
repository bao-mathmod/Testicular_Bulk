# 12_helpers.R
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(stringr); library(data.table)
})

# Latest cache
get_latest_cache <- function(PRJ){
  caches <- sort(Sys.glob(file.path(PRJ,"06_rmats","cache_*")))
  stopifnot(length(caches)>0)
  tail(caches,1)
}

# Load one cache artifact safely
load_cache <- function(cache_dir, type, flavor="JCEC", kind=c("meta","psi","counts_mean","filtered")){
  kind <- match.arg(kind)
  fn <- switch(kind,
               meta        = file.path(cache_dir, sprintf("meta_%s_%s.rds", type, flavor)),
               psi         = file.path(cache_dir, sprintf("psi_%s_%s.rds", type, flavor)),
               counts_mean = file.path(cache_dir, sprintf("counts_mean_%s_%s.rds", type, flavor)),
               filtered    = file.path(cache_dir, sprintf("filtered_%s_%s.rds", type, flavor)))
  if(!file.exists(fn)) stop("Missing: ", fn)
  readRDS(fn)
}

# Label vectors for samples in PSI matrices created by 11_cache_splicing_objects.R
# PSI columns expected: C1..Ck, T1..Tm. Provide optional mapping to real sample names.
make_sample_labels <- function(psi_mat, controls=NULL, treatments=NULL){
  cs <- grep("^C\\d+$", colnames(psi_mat), value=TRUE)
  ts <- grep("^T\\d+$", colnames(psi_mat), value=TRUE)
  if(!is.null(controls) && length(controls)==length(cs)) colnames(psi_mat)[match(cs,colnames(psi_mat))] <- controls
  if(!is.null(treatments) && length(treatments)==length(ts)) colnames(psi_mat)[match(ts,colnames(psi_mat))] <- treatments
  psi_mat
}

# Simple top-N selector by |ΔPSI| among filtered events
top_events <- function(filtered_df, n=200){
  if(!"IncLevelDifference" %in% names(filtered_df)) return(filtered_df[integer(0),,drop=FALSE])
  filtered_df %>% mutate(abs_dpsi=abs(IncLevelDifference)) %>%
    arrange(desc(abs_dpsi), FDR) %>% head(n)
}

# Save ggplot
save_plot <- function(p, file, w=8, h=5){ dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE); ggsave(file, p, width=w, height=h, limitsize = FALSE) }
