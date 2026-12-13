#!/usr/bin/env Rscript
# Combine PWAS (FUSION TWAS.P) and PWMR (GSMR p) results for the same gene and
# eQTL panel with ACAT (Aggregated Cauchy Association Test).
#
#   T = sum(w_i * cot(pi * p_i)) / sum(w_i)
#   p_comb = 0.5 - atan(T) / pi
#
# Method: https://zaoqu-liu.github.io/SVG/reference/ACAT_combine.html
#
# Tiny PWAS p-values often underflow to 0. This script therefore accumulates in
# log space and, when available, recovers the true magnitude from TWAS.P.log10.

usage <- function() {
  cat("Usage:
  Rscript ACAT_combine.R --gene GENE --pwas PWAS_OUT --gsmr GSMR_FILE \\
    [--out FILE] [--w_pwas 1] [--w_gsmr 1]

Arguments:
  --gene  Gene symbol; labels the output and strips an optional <gene>_ prefix
          from GSMR Exposure (required)
  --pwas  PWAS output directory (reads *.out) or comma-separated .out files (required)
  --gsmr  GSMR result file, e.g. <gene>.gsmr (required)
  --out   Output table, default ACAT.<gene>.tsv
  --w_pwas, --w_gsmr  ACAT weights for the two evidence types, default 1

Example:
  Rscript ACAT_combine.R --gene CLEC4C \\
    --pwas out/CLEC4C --gsmr out/CLEC4C.onek1k.gsmr

Output columns:
  gene,panel,outcome,pwas_p,pwas_log10p,pwas_z,gsmr_bxy,gsmr_se,gsmr_p,
  gsmr_nsnp,n_pvals,acat_p,acat_log10p
")
}

# ACAT core: takes log10(p) and returns the combined p and its log10 value.
# Uses signed log-space summation: for very small p, cot(pi*p) ~ 1/(pi*p) can reach
# 1e4540, while cot is negative for p > 0.5, so a plain log would yield NaN.
acat <- function(log10p, weights = NULL) {
  if (length(log10p) == 0) stop("ACAT needs at least one p-value")
  if (is.null(weights)) weights <- rep(1, length(log10p))
  if (length(weights) != length(log10p)) stop("Length of weights does not match number of p-values")
  if (any(!is.finite(weights)) || any(weights <= 0)) stop("Weights must be positive")
  if (any(is.na(log10p)) || any(log10p > 0)) stop("p-values must be in (0, 1]")
  # If any p is exactly 0, cot is infinite and the combined p must be 0.
  if (any(log10p == -Inf)) return(list(p = 0, log10p = -Inf))

  tiny <- log10p < -8
  log10_abs <- numeric(length(log10p))
  sign_cot <- rep(1, length(log10p))
  log10_abs[tiny] <- -log10(pi) - log10p[tiny]
  if (any(!tiny)) {
    cot <- 1 / tan(pi * 10^log10p[!tiny])
    log10_abs[!tiny] <- log10(abs(cot))
    sign_cot[!tiny] <- sign(cot)
  }
  term_log10 <- log10(weights) + log10_abs

  logsumexp10 <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0) return(-Inf)
    m <- max(x)
    m + log10(sum(10^(x - m)))
  }

  log10_pos <- logsumexp10(term_log10[sign_cot > 0])
  log10_neg <- logsumexp10(term_log10[sign_cot < 0])
  if (log10_pos == log10_neg) {
    return(list(p = 0.5, log10p = log10(0.5)))
  }
  sgn <- if (log10_pos > log10_neg) 1 else -1
  log10_absT <- logsumexp10(c(log10_pos, log10_neg)) - log10(sum(weights))

  # For large |T|, 0.5 - atan(T)/pi approaches 1/(pi*|T|) and 1 - 1/(pi*|T|).
  if (log10_absT > 15) {
    if (sgn > 0) return(list(p = 0, log10p = -log10(pi) - log10_absT))
    return(list(p = 1, log10p = 0))
  }
  p <- 0.5 - atan(sgn * 10^log10_absT) / pi
  p <- min(max(p, 0), 1)
  list(p = p, log10p = log10(p))
}

read_pwas <- function(paths) {
  files <- if (length(paths) == 1 && dir.exists(paths)) {
    list.files(paths, pattern = "\\.out$", full.names = TRUE)
  } else {
    paths
  }
  if (length(files) == 0) stop("No PWAS .out files found")
  tables <- lapply(files, function(f) {
    d <- read.delim(f, stringsAsFactors = FALSE, check.names = FALSE)
    if (!all(c("PANEL", "ID", "TWAS.Z", "TWAS.P") %in% names(d))) {
      stop("PWAS file is missing PANEL/ID/TWAS.Z/TWAS.P columns: ", f)
    }
    d <- d[d$MODEL == "top1", , drop = FALSE]
    if (nrow(d) == 0) stop("PWAS file has no MODEL=top1 row: ", f)
    d
  })
  d <- do.call(rbind, tables)
  d <- d[!duplicated(d$PANEL), , drop = FALSE]

  p <- as.numeric(d$TWAS.P)
  log10p <- rep(NA_real_, length(p))
  ok <- is.finite(p) & p > 0
  log10p[ok] <- log10(p[ok])
  if ("TWAS.P.log10" %in% names(d)) {
    fallback <- suppressWarnings(as.numeric(d$TWAS.P.log10))
    log10p[is.na(log10p)] <- fallback[is.na(log10p)]
  }
  data.frame(
    panel = d$PANEL, gene_id = d$ID, pwas_z = as.numeric(d$TWAS.Z),
    pwas_p = p, pwas_log10p = log10p, stringsAsFactors = FALSE
  )
}

read_gsmr <- function(path, gene) {
  d <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c("Exposure", "Outcome", "bxy", "se", "p", "nsnp")
  if (!all(required %in% names(d))) {
    stop("GSMR file is missing columns: ", paste(setdiff(required, names(d)), collapse = ", "))
  }
  # GSMR Exposure is either <gene>_<panel> (multi-gene runs) or a bare <panel>.
  panel <- sub(paste0("^", gene, "_"), "", d$Exposure)
  data.frame(
    panel = panel, outcome = d$Outcome, gsmr_bxy = as.numeric(d$bxy),
    gsmr_se = as.numeric(d$se), gsmr_p = as.numeric(d$p),
    gsmr_nsnp = as.numeric(d$nsnp), stringsAsFactors = FALSE
  )
}

opts <- list(
  gene = NA_character_, pwas = NA_character_, gsmr = NA_character_,
  out = NA_character_, w_pwas = "1", w_gsmr = "1"
)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0 || any(args %in% c("--help", "-h"))) {
  usage()
  quit(save = "no", status = if (length(args) == 0) 1 else 0)
}
i <- 1
while (i <= length(args)) {
  key <- sub("^--", "", args[i])
  if (!key %in% names(opts)) stop("Unknown argument: ", args[i])
  if (i == length(args)) stop("Missing value for argument: ", args[i])
  opts[[key]] <- args[i + 1]
  i <- i + 2
}
if (any(is.na(c(opts$gene, opts$pwas, opts$gsmr)))) {
  usage()
  stop("--gene, --pwas and --gsmr are required")
}
if (is.na(opts$out)) opts$out <- paste0("ACAT.", opts$gene, ".tsv")

w_pwas <- as.numeric(opts$w_pwas)
w_gsmr <- as.numeric(opts$w_gsmr)
if (!is.finite(w_pwas) || !is.finite(w_gsmr) || w_pwas <= 0 || w_gsmr <= 0) {
  stop("--w_pwas and --w_gsmr must be positive numbers")
}

pwas <- read_pwas(strsplit(opts$pwas, ",")[[1]])
gsmr <- read_gsmr(opts$gsmr, opts$gene)
merged <- merge(gsmr, pwas, by = "panel", all = FALSE, sort = TRUE)
if (nrow(merged) == 0) {
  stop("No shared panel between PWAS and GSMR results; check --gene and the input files")
}

# Combine both evidence types for each panel x outcome; skip missing/invalid p-values.
combined <- lapply(seq_len(nrow(merged)), function(k) {
  log10p <- c(merged$pwas_log10p[k], log10(merged$gsmr_p[k]))
  weights <- c(w_pwas, w_gsmr)
  keep <- is.finite(log10p) & log10p <= 0
  if (!any(keep)) {
    stop("No usable p-value for panel ", merged$panel[k])
  }
  if (sum(keep) == 1) {
    warning("Panel ", merged$panel[k], " has only one evidence type; ACAT returns it unchanged")
  }
  acat(log10p[keep], weights[keep])
})
merged$n_pvals <- vapply(seq_len(nrow(merged)), function(k) {
  lp <- c(merged$pwas_log10p[k], log10(merged$gsmr_p[k]))
  sum(is.finite(lp) & lp <= 0)
}, integer(1))
merged$acat_p <- vapply(combined, function(x) x$p, numeric(1))
merged$acat_log10p <- vapply(combined, function(x) x$log10p, numeric(1))

result <- data.frame(
  gene = opts$gene, gene_id = merged$gene_id, panel = merged$panel,
  outcome = merged$outcome, pwas_p = merged$pwas_p,
  pwas_log10p = merged$pwas_log10p, pwas_z = merged$pwas_z,
  gsmr_bxy = merged$gsmr_bxy, gsmr_se = merged$gsmr_se,
  gsmr_p = merged$gsmr_p, gsmr_nsnp = merged$gsmr_nsnp,
  n_pvals = merged$n_pvals, acat_p = merged$acat_p,
  acat_log10p = merged$acat_log10p, stringsAsFactors = FALSE
)

fmt <- function(x, digits = 6) {
  ifelse(is.na(x), "NA", ifelse(is.infinite(x), as.character(x), formatC(x, format = "g", digits = digits)))
}
formatted <- result
for (col in setdiff(names(formatted), c("gene", "gene_id", "panel", "outcome"))) {
  formatted[[col]] <- fmt(formatted[[col]])
}
write.table(
  formatted, opts$out, sep = "\t", quote = FALSE, row.names = FALSE
)
message("Wrote ", nrow(result), " ACAT rows to ", opts$out)
