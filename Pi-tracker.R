#!/usr/bin/env Rscript
# Pi-tracker.R
# Integrated wrapper for PWAS (FUSION.assoc_test.edit.R) and GSMR (gcta).
# See the usage below or run with --help.

options(stringsAsFactors = FALSE)

print_usage <- function() {
  cat(
"Usage:
  Rscript Pi-tracker.R --mode both --gene CLEC4C --targetN 46663 \\
    --weight_dir ./weights --outdir /mnt/sda/tsk/TWMR/Panc/ \\
    --gtf ./gtf/Homo_sapiens.GRCh38.100.gtf.h.geneANNO \\
    --info eQTL-Catalogue_info.txt \\
    --sources 2.sources.txt --targets 3.targets.txt --ldref 1.LDref.txt \\
    --fusion_script FUSION.assoc_test.edit.R --gcta gcta-1.94.1 \\
    --gsmr_thread_num 10

Main arguments:
  --mode              both|pwas|gsmr, default both
  --gene              Gene name, required
  --geneNameType      symbol|ensembl|ensg, default symbol. Determines whether
                      --gene is matched against GTF column 5 (GeneName) or
                      column 4 (TargetID/ENSG).
  --chr               Chromosome. If omitted, taken from GTF column 1 for the
                      given gene. Overrides the GTF-derived chromosome when set.
  --targetN           Target GWAS sample size. Used as --GWASN for PWAS.
                      Required for PWAS when --info is not provided; otherwise
                      can be looked up from --info.
  --sourceN           Source/QTL sample size. Used to build the PANELN file
                      passed to FUSION. Required for PWAS when --info is not
                      provided. If --info is provided, per-panel source N is
                      read from --info column 7.
  --weight_dir        PWAS weight directory, default ./weights
  --outdir            Output directory, default .
  --gtf               GTF annotation file
                      (columns: CHROM GeneStart GeneEnd TargetID GeneName)
  --info              Table of panel/target sample sizes. Column 1 is the
                      panel or target name, column 7 is N. If the file is not
                      present, --sourceN and --targetN must be supplied.
  --sources           Sources file, default 2.sources.txt
  --targets           Targets file, default 3.targets.txt. Column 1 lists GWAS
                      summary files for PWAS; the same file is passed to GSMR.
  --ldref             LD reference file, default 1.LDref.txt
  --fusion_script     Path to FUSION.assoc_test.edit.R
  --gcta              gcta executable, default gcta-1.94.1
  --source_suffix     Suffix appended to the GSMR output prefix, default .onek1k
  --gsmr_direction    GSMR --gsmr-direction, default 0
  --gsmr_effect_plot  TRUE/FALSE, default TRUE
  --gsmr_snp_min      GSMR --gsmr-snp-min, default 2
  --gsmr_heidi_thresh GSMR --heidi-thresh, default 0.05
  --gsmr_gwas_thresh  GSMR --gwas-thresh, default 0.01
  --gsmr_clump_r2     GSMR --clump-r2, default 0.05
  --gsmr_thread_num   GSMR --thread-num, default 10
  --gsmr_diff_freq    GSMR --diff-freq, default 1
  --gsmr_maf          GSMR --maf, default 0.005

Notes:
  - mode=pwas or both runs PWAS; mode=gsmr or both runs GSMR.
  - For PWAS, GWAS summary files listed in column 1 of --targets are read one
    by one. For each GWAS file, Z is recomputed as b/se and appended as the
    last column (any pre-existing Z column is removed). The augmented file is
    written to <outdir>/tmp/<gene>/<basename> and passed to FUSION via
    --sumstats.
  - A PANELN file <outdir>/tmp/<gene>/paneln.txt with columns PANEL and N is
    generated and passed to FUSION --PANELN. The N values come from --info or
    from --sourceN.
  - PWAS outputs are written under outdir/gene/ with filenames
    <panel>.<gwas_basename>.chr<chr>.out.
  - The GSMR output prefix is outdir/gene + source_suffix.
"
  )
}

parse_logical <- function(x) {
  xu <- toupper(as.character(x))
  if (xu %in% c("TRUE", "T", "1", "YES", "Y")) return(TRUE)
  if (xu %in% c("FALSE", "F", "0", "NO", "N")) return(FALSE)
  stop("Cannot parse logical value: ", x)
}

parse_args <- function(args) {
  opts <- list(
    mode = "both",
    gene = NULL,
    geneNameType = "symbol",
    chr = NULL,
    targetN = NULL,
    sourceN = NULL,
    weight_dir = "./weights",
    outdir = ".",
    gtf = "./gtf/Homo_sapiens.GRCh38.100.gtf.h.geneANNO",
    info = "eQTL-Catalogue_info.txt",
    sources = "2.sources.txt",
    targets = "3.targets.txt",
    ldref = "1.LDref.txt",
    fusion_script = "FUSION.assoc_test.edit.R",
    gcta = "gcta-1.94.1",
    source_suffix = ".onek1k",
    gsmr_direction = 0,
    gsmr_effect_plot = TRUE,
    gsmr_snp_min = 2,
    gsmr_heidi_thresh = 0.05,
    gsmr_gwas_thresh = 0.01,
    gsmr_clump_r2 = 0.05,
    gsmr_thread_num = 10,
    gsmr_diff_freq = 1,
    gsmr_maf = 0.005
  )

  i <- 1
  while (i <= length(args)) {
    a <- args[i]
    if (a %in% c("-h", "--help")) {
      print_usage()
      quit(status = 0)
    }
    if (!grepl("^--", a)) stop("Unknown argument: ", a)

    key <- sub("^--", "", a)
    key <- gsub("-", "_", key, fixed = TRUE)

    if (i == length(args) || grepl("^--", args[i + 1])) {
      stop("Argument ", a, " requires a value")
    }
    val <- args[i + 1]
    opts[[key]] <- val
    i <- i + 2
  }

  num_keys <- c(
    "targetN", "sourceN", "gsmr_direction", "gsmr_snp_min",
    "gsmr_heidi_thresh", "gsmr_gwas_thresh", "gsmr_clump_r2",
    "gsmr_thread_num", "gsmr_diff_freq", "gsmr_maf"
  )
  for (k in num_keys) {
    if (!is.null(opts[[k]])) opts[[k]] <- as.numeric(opts[[k]])
  }

  if (!is.null(opts$gsmr_effect_plot)) {
    opts$gsmr_effect_plot <- parse_logical(opts$gsmr_effect_plot)
  }

  opts
}

read_column <- function(file, col) {
  lines <- readLines(file, warn = FALSE)
  vapply(strsplit(lines, "\t", fixed = TRUE), function(x) {
    if (length(x) >= col) x[[col]] else NA_character_
  }, character(1))
}

# Return chr (column 1) and ENSG (column 4) for a given gene.
# gene_name_type controls which column is matched against 'gene'.
get_gene_info <- function(gtf_file, gene, gene_name_type) {
  lines <- readLines(gtf_file, warn = FALSE)
  fields <- strsplit(lines, "\t", fixed = TRUE)
  match_col <- if (gene_name_type == "symbol") 5 else 4

  hit <- vapply(fields, function(x) {
    length(x) >= match_col && identical(x[[match_col]], gene)
  }, logical(1))

  if (!any(hit)) return(list(chr = NA_character_, ensg = NA_character_))

  rows <- fields[hit]
  chr_vals <- unique(vapply(rows, function(x) {
    if (length(x) >= 1) x[[1]] else NA_character_
  }, character(1)))
  ensg_vals <- unique(vapply(rows, function(x) {
    if (length(x) >= 4) x[[4]] else NA_character_
  }, character(1)))
  chr_vals <- chr_vals[!is.na(chr_vals)]
  ensg_vals <- ensg_vals[!is.na(ensg_vals)]

  if (length(chr_vals) > 1) {
    warning("Multiple chromosomes found for gene ", gene,
            " in GTF; using the first: ", paste(chr_vals, collapse = ","))
  }
  if (length(ensg_vals) > 1) {
    warning("Multiple ENSG IDs found for gene ", gene,
            " in GTF; using the first: ", paste(ensg_vals, collapse = ","))
  }

  list(
    chr = if (length(chr_vals) == 0) NA_character_ else chr_vals[[1]],
    ensg = if (length(ensg_vals) == 0) NA_character_ else ensg_vals[[1]]
  )
}

# Look up column 7 (N) in an info table by matching column 1 to 'name'.
get_info_N <- function(info_file, name) {
  lines <- readLines(info_file, warn = FALSE)
  fields <- strsplit(lines, "\t", fixed = TRUE)

  hit <- vapply(fields, function(x) {
    length(x) >= 7 && identical(x[[1]], name)
  }, logical(1))

  if (!any(hit)) return(NA_character_)

  vals <- vapply(fields[hit], function(x) x[[7]], character(1))
  vals <- unique(vals[!is.na(vals)])

  if (length(vals) > 1) {
    warning("Multiple column 7 values found for '", name,
            "' in info file; using the first")
  }
  if (length(vals) == 0) NA_character_ else vals[[1]]
}

get_ldref_prefix <- function(ldref_file) {
  first <- readLines(ldref_file, n = 1, warn = FALSE)
  sub("[0-9]*$", "", first)
}

word_match <- function(pattern, x) {
  grepl(
    paste0("(^|[^A-Za-z0-9_])", pattern, "([^A-Za-z0-9_]|$)"),
    x
  )
}

run_system <- function(command, args, label) {
  message(label, ": ", command, " ", paste(args, collapse = " "))
  status <- system2(command, args)
  if (!is.null(status) && status != 0) {
    stop(label, " failed with status=", status)
  }
  invisible(TRUE)
}

# Read a GWAS summary file, recompute Z = b / se, and write the result
# with the new Z column placed last. Any pre-existing Z column is removed
# before the new one is appended, so the output has exactly one Z column.
prepare_pwas_sumstats <- function(input_file, output_file) {
  first <- readLines(input_file, n = 1, warn = FALSE)
  if (length(first) == 0) stop("Empty GWAS file: ", input_file)

  sep <- if (grepl("\t", first)) "\t" else ""
  df <- read.table(input_file, header = TRUE, sep = sep,
                   stringsAsFactors = FALSE, check.names = FALSE,
                   quote = "")

  if (!("b" %in% colnames(df))) {
    stop("Column 'b' not found in GWAS file: ", input_file)
  }
  if (!("se" %in% colnames(df))) {
    stop("Column 'se' not found in GWAS file: ", input_file)
  }

  if ("Z" %in% colnames(df)) df$Z <- NULL
  df$Z <- ifelse(is.na(df$se) | df$se == 0, NA_real_, df$b / df$se)

  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  write.table(df, file = output_file, sep = "\t",
              row.names = FALSE, quote = FALSE, na = "NA")
  invisible(output_file)
}

main <- function() {
  opts <- parse_args(commandArgs(trailingOnly = TRUE))

  mode <- match.arg(opts$mode, c("both", "pwas", "gsmr"))

  if (is.null(opts$gene) || is.na(opts$gene) || !nzchar(opts$gene)) {
    stop("--gene is required")
  }

  gene_name_type <- match.arg(opts$geneNameType,
                              c("symbol", "ensembl", "ensg"))
  if (gene_name_type == "ensg") gene_name_type <- "ensembl"

  dir.create(opts$outdir, recursive = TRUE, showWarnings = FALSE)
  gene_dir <- file.path(opts$outdir, opts$gene)

  ## ---------------- PWAS ----------------
  if (mode %in% c("pwas", "both")) {
    req <- c(
      opts$gtf, opts$sources, opts$targets,
      opts$ldref, opts$fusion_script
    )
    miss <- req[!file.exists(req)]
    if (length(miss) > 0) {
      stop("The following files do not exist: ", paste(miss, collapse = ", "))
    }
    if (!dir.exists(opts$weight_dir)) {
      stop("weight_dir does not exist: ", opts$weight_dir)
    }

    dir.create(gene_dir, recursive = TRUE, showWarnings = FALSE)

    ## chr and ENSG
    gi <- get_gene_info(opts$gtf, opts$gene, gene_name_type)
    ensg <- gi$ensg
    if (is.na(ensg)) {
      stop("Gene ", opts$gene, " not found in GTF (geneNameType=",
           gene_name_type, ")")
    }

    if (!is.null(opts$chr) && nzchar(opts$chr)) {
      chr <- opts$chr
    } else {
      chr <- gi$chr
      if (is.na(chr)) {
        stop("Cannot determine chromosome for gene ", opts$gene,
             "; provide --chr or check GTF")
      }
    }

    ## info file handling
    use_info <- !is.null(opts$info) && nzchar(opts$info) && file.exists(opts$info)
    if (!use_info) {
      if (is.null(opts$sourceN) || is.na(opts$sourceN)) {
        stop("--sourceN is required when --info is not provided")
      }
    }

    ## Panels and per-panel source N (for PANELN file)
    panels <- read_column(opts$sources, 1)
    panels <- panels[!is.na(panels) & nzchar(panels)]
    if (length(panels) == 0) stop("No usable values in column 1 of sources file")

    panel_N <- numeric(length(panels))
    names(panel_N) <- panels
    for (p in panels) {
      if (use_info) {
        n_raw <- get_info_N(opts$info, p)
        if (is.na(n_raw)) {
          stop("No N found for panel '", p, "' in info file ", opts$info)
        }
      } else {
        n_raw <- opts$sourceN
      }
      n_num <- suppressWarnings(as.numeric(n_raw))
      if (is.na(n_num)) {
        stop("Non-numeric N for panel '", p, "': ", n_raw)
      }
      panel_N[[p]] <- n_num
    }

    ## Targets (GWAS summary files)
    targets <- read_column(opts$targets, 2)
    targets <- targets[!is.na(targets) & nzchar(targets)]
    if (length(targets) == 0) stop("No usable values in column 2 of targets file")

    LDref <- get_ldref_prefix(opts$ldref)

    ## tmp dir + PANELN file
    sumstats_dir <- file.path(opts$outdir, "tmp", opts$gene)
    dir.create(sumstats_dir, recursive = TRUE, showWarnings = FALSE)

    paneln_file <- file.path(sumstats_dir, "paneln.txt")
    paneln_df <- data.frame(
      PANEL = panels,
      N = as.numeric(panel_N[panels]),
      stringsAsFactors = FALSE
    )
    write.table(paneln_df, file = paneln_file, sep = "\t",
                row.names = FALSE, quote = FALSE)
    message("Wrote PANELN file: ", paneln_file)

    for (j in targets) {
      if (!file.exists(j)) {
        warning("GWAS file does not exist: ", j, " ; skipping")
        next
      }

      ## Resolve target N for this GWAS file
      target_N_raw <- opts$targetN
      if (is.null(target_N_raw) || is.na(target_N_raw)) {
        if (use_info) {
          target_N_raw <- get_info_N(opts$info, basename(j))
        }
        if (is.null(target_N_raw) || is.na(target_N_raw)) {
          stop("No N for target '", j,
               "'; provide --targetN or add an entry in info file")
        }
      }
      target_N <- suppressWarnings(as.integer(as.numeric(target_N_raw)))
      if (is.na(target_N)) {
        stop("Non-numeric target N for '", j, "': ", target_N_raw)
      }

      ## Prepare sumstats with Z column
      sumstats_out <- file.path(sumstats_dir, basename(j))
      prepare_pwas_sumstats(j, sumstats_out)
      message("Prepared PWAS sumstats: ", sumstats_out)

      target_tag <- tools::file_path_sans_ext(basename(j))

      for (i in panels) {
        pos_file <- file.path(opts$weight_dir, paste0(i, ".pos"))
        has_gene <- FALSE

        if (file.exists(pos_file)) {
          pos_lines <- readLines(pos_file, warn = FALSE)
          has_gene <- any(word_match(ensg, pos_lines))
        } else {
          warning("Weight position file does not exist: ", pos_file)
        }

        if (!has_gene) {
          message("There is no ", opts$gene, " (", ensg, ") in ", i, ".")
          next
        }

        out_file <- file.path(
          gene_dir,
          paste0(i, ".", target_tag, ".chr", chr, ".out")
        )

        args_fusion <- c(
          shQuote(opts$fusion_script),
          "--sumstats", shQuote(sumstats_out),
          "--weights", shQuote(pos_file),
          "--weights_dir", shQuote(file.path(opts$weight_dir, i)),
          "--ref_ld_chr", shQuote(LDref),
          "--chr", shQuote(chr),
          "--coloc_P", "0.01",
          "--out", shQuote(out_file),
          "--GWASN", shQuote(format(target_N, scientific = FALSE)),
          "--PANELN", shQuote(paneln_file)
        )

        run_system(
          "Rscript",
          args_fusion,
          paste0("PWAS[panel=", i, ", target=", target_tag, "]")
        )
      }
    }
  }

  ## ---------------- GSMR ----------------
  if (mode %in% c("gsmr", "both")) {
    req <- c(opts$sources, opts$targets, opts$ldref)
    miss <- req[!file.exists(req)]
    if (length(miss) > 0) {
      stop("The following files do not exist: ", paste(miss, collapse = ", "))
    }

    gsmr_out <- file.path(opts$outdir, paste0(opts$gene, opts$source_suffix))

    args_gsmr <- c(
      "--mbfile", shQuote(opts$ldref),
      "--gsmr-file", shQuote(opts$sources), shQuote(opts$targets),
      "--gsmr-direction", as.character(opts$gsmr_direction),
      "--out", shQuote(gsmr_out)
    )

    if (isTRUE(opts$gsmr_effect_plot)) {
      args_gsmr <- c(args_gsmr, "--effect-plot")
    }

    args_gsmr <- c(
      args_gsmr,
      "--gsmr-snp-min", as.character(opts$gsmr_snp_min),
      "--heidi-thresh", as.character(opts$gsmr_heidi_thresh),
      "--gwas-thresh", as.character(opts$gsmr_gwas_thresh),
      "--clump-r2", as.character(opts$gsmr_clump_r2),
      "--thread-num", as.character(opts$gsmr_thread_num),
      "--diff-freq", as.character(opts$gsmr_diff_freq),
      "--maf", as.character(opts$gsmr_maf)
    )

    run_system(opts$gcta, args_gsmr, "GSMR")
  }

  message("All done. Output directory: ", opts$outdir)
}

main()