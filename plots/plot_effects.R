#!/usr/bin/env Rscript

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(script_arg) > 0) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1])))
} else {
  getwd()
}

usage <- function() {
  cat("用法:
  Rscript plot_effects.R --analysis pwas|pwmr --group bulk|sc --gene GENE \\
    [--plot all|chord|pie] [--outdir DIR] [--data FILE] [--info FILE] [--diam 10]

示例:
  Rscript plot_effects.R --analysis pwas --group bulk --gene CLEC4C
  Rscript plot_effects.R --analysis pwmr --group sc --gene ABO --plot chord

参数:
  --analysis  分析类型：pwas 或 pwmr（必需）
  --group     面板组：bulk = GTEx/TwinsUK；sc = Perez_2022/OneK1K（必需）
  --gene      基因符号（必需）
  --plot      all、chord 或 pie，默认 all
  --outdir    输出目录，默认 plots/output
  --data      标准输入表，默认 plots/plot_data.tsv
  --info      eQTL Catalogue 元数据，默认 GitHub 根目录下的对应文件
  --diam      弦图宽度和高度，默认 10
")
}

opts <- list(
  analysis = NA_character_, group = NA_character_, gene = NA_character_,
  plot = "all", outdir = file.path(script_dir, "output"),
  data = file.path(script_dir, "plot_data.tsv"),
  info = file.path(dirname(script_dir), "eQTL-Catalogue_info.txt"), diam = "10"
)
args <- commandArgs(trailingOnly = TRUE)
if ("--help" %in% args || "-h" %in% args) {
  usage()
  quit(save = "no", status = 0)
}
i <- 1
while (i <= length(args)) {
  key <- sub("^--", "", args[i])
  if (!key %in% names(opts)) stop("未知参数: ", args[i])
  if (i == length(args)) stop("参数缺少值: ", args[i])
  opts[[key]] <- args[i + 1]
  i <- i + 2
}
if (any(is.na(c(opts$analysis, opts$group, opts$gene)))) {
  usage()
  stop("--analysis、--group 和 --gene 为必需参数")
}
opts$analysis <- match.arg(opts$analysis, c("pwas", "pwmr"))
opts$group <- match.arg(opts$group, c("bulk", "sc"))
opts$plot <- match.arg(opts$plot, c("all", "chord", "pie"))
opts$diam <- as.numeric(opts$diam)
if (!is.finite(opts$diam) || opts$diam <= 0) stop("--diam 必须为正数")

required_packages <- if (opts$plot == "chord") {
  c("circlize", "ComplexHeatmap")
} else if (opts$plot == "pie") {
  "ggplot2"
} else {
  c("circlize", "ComplexHeatmap", "ggplot2")
}
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop("缺少 R 包: ", paste(missing_packages, collapse = ", "))
}
if (!file.exists(opts$data)) stop("输入文件不存在: ", opts$data)
if (!file.exists(opts$info)) stop("元数据文件不存在: ", opts$info)

dat <- read.delim(
  opts$data, stringsAsFactors = FALSE, check.names = FALSE,
  na.strings = c("", "NA")
)
required_columns <- c(
  "analysis", "gene", "gene_id", "panel", "outcome", "effect", "p", "se", "nsnp"
)
if (!all(required_columns %in% names(dat))) {
  stop("输入表缺少列: ", paste(setdiff(required_columns, names(dat)), collapse = ", "))
}
dat$effect <- as.numeric(dat$effect)
dat$p <- as.numeric(dat$p)
dat <- dat[
  dat$analysis == opts$analysis & dat$gene == opts$gene &
    is.finite(dat$effect) & is.finite(dat$p),
]

info <- read.delim(opts$info, stringsAsFactors = FALSE)
info <- info[info$quant_method == "ge", c("Phenotype", "study_label")]
dat$study <- info$study_label[match(dat$panel, info$Phenotype)]

group_spec <- if (opts$group == "bulk") {
  list(studies = c("GTEx", "TwinsUK"), label = "GTEx_TwinsUK")
} else {
  list(studies = c("Perez_2022", "OneK1K"), label = "Perez2022_OneK1K")
}
dat <- dat[dat$study %in% group_spec$studies, ]
if (nrow(dat) == 0) stop("筛选后没有可绘制记录")
dat$panel_label <- sub("^QTD000", "", dat$panel)
dat$log10p <- -log10(dat$p)
dat$log10p[is.infinite(dat$log10p)] <- 308

dir.create(opts$outdir, recursive = TRUE, showWarnings = FALSE)

draw_chord <- function(x, outfile, diam) {
  effect_range <- range(x$effect)
  color_spec <- if (effect_range[1] < 0 && effect_range[2] > 0) {
    list(at = c(effect_range[1], 0, effect_range[2]),
         colors = c("DeepSkyBlue", "white", "HotPink"))
  } else if (effect_range[2] > 0) {
    list(at = c(0, effect_range[2]), colors = c("white", "HotPink"))
  } else if (effect_range[1] < 0) {
    list(at = c(effect_range[1], 0), colors = c("DeepSkyBlue", "white"))
  } else {
    list(at = c(0, 1), colors = c("white", "white"))
  }
  col_fun <- circlize::colorRamp2(color_spec$at, color_spec$colors)
  width_range <- range(x$log10p)
  lgd_col <- ComplexHeatmap::Legend(
    title = "Effect size", col_fun = col_fun,
    at = color_spec$at, labels = signif(color_spec$at, 4)
  )
  legend_lwd <- if (diff(width_range) == 0) 2 else c(1, 6)
  lgd_width <- ComplexHeatmap::Legend(
    title = "-Log10(P)", labels = signif(width_range, 4), type = "lines",
    legend_gp = grid::gpar(lwd = legend_lwd, col = "black")
  )

  grDevices::pdf(outfile, width = diam, height = diam)
  tryCatch({
    circlize::circos.clear()
    circlize::chordDiagram(
      x[, c("panel_label", "outcome", "log10p")],
      directional = 1, transparency = 0.2, col = col_fun(x$effect)
    )
    ComplexHeatmap::draw(lgd_col, x = grid::unit(0.95, "npc"), y = grid::unit(0.9, "npc"))
    ComplexHeatmap::draw(lgd_width, x = grid::unit(0.95, "npc"), y = grid::unit(0.2, "npc"))
  }, finally = {
    circlize::circos.clear()
    grDevices::dev.off()
  })
  outfile
}

draw_pies <- function(x, studies, outdir, analysis) {
  outputs <- character()
  for (study in studies) {
    study_data <- x[x$study == study, ]
    for (outcome in unique(study_data$outcome)) {
      d <- study_data[study_data$outcome == outcome, ]
      total <- sum(abs(d$effect))
      if (total == 0) {
        warning("跳过效应值全为 0 的记录: ", study, " / ", outcome)
        next
      }
      d$pct <- abs(d$effect) / total * 100
      d <- d[d$pct > 0, ]
      d$label <- ifelse(d$pct >= 5, paste0(round(d$pct, 2), "%"), "")
      legend_columns <- if (nrow(d) > 15) 2 else 1
      legend_rows <- ceiling(nrow(d) / legend_columns)
      plot_width <- if (legend_columns == 2) 6.5 else 4.5
      plot_height <- max(3.5, 1.5 + 0.22 * legend_rows)
      p <- ggplot2::ggplot(d, ggplot2::aes(x = 2, y = pct, fill = panel_label)) +
        ggplot2::geom_col(width = 1, color = "white", alpha = 0.8) +
        ggplot2::coord_polar(theta = "y") +
        ggplot2::xlim(0.5, 2.5) +
        ggplot2::geom_text(
          ggplot2::aes(label = label),
          position = ggplot2::position_stack(vjust = 0.5),
          size = 3, color = grDevices::rgb(0.3, 0.3, 0.3), show.legend = FALSE
        ) +
        ggplot2::theme_void() +
        ggplot2::labs(title = outcome, fill = "Panel") +
        ggplot2::guides(fill = ggplot2::guide_legend(ncol = legend_columns)) +
        ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5))
      safe_outcome <- gsub("[^A-Za-z0-9_.+-]", "_", outcome)
      outfile <- file.path(
        outdir, paste0(study, "_", safe_outcome, ".", analysis, ".donut.pdf")
      )
      ggplot2::ggsave(
        outfile, p, width = plot_width, height = plot_height, units = "in"
      )
      outputs <- c(outputs, outfile)
    }
  }
  outputs
}

outputs <- character()
if (opts$plot %in% c("all", "chord")) {
  outfile <- file.path(
    opts$outdir,
    paste0(opts$gene, ".", group_spec$label, ".chord.", opts$analysis, ".pdf")
  )
  outputs <- c(outputs, draw_chord(dat, outfile, opts$diam))
}
if (opts$plot %in% c("all", "pie")) {
  outputs <- c(outputs, draw_pies(dat, group_spec$studies, opts$outdir, opts$analysis))
}
message("完成：", opts$analysis, " / ", opts$group, " / ", opts$gene,
        "，共 ", nrow(dat), " 条关联记录")
cat(paste(outputs, collapse = "\n"), "\n")
