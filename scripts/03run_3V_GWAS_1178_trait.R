#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, timeout = 3600)
set.seed(12345)

args <- commandArgs(trailingOnly = TRUE)
project_dir <- if (length(args) >= 1L) {
  gsub("\\", "/", args[[1]], fixed = TRUE)
} else {
  gsub("\\", "/", getwd(), fixed = TRUE)
}
if (!dir.exists(project_dir)) stop("Project directory does not exist: ", project_dir)

source_dir <- paste0(dirname(project_dir), "/")
genotype_prefix <- file.path(source_dir, "yumi_filtered_plink_pheno1178")
phenotype_file <- file.path(project_dir, "DTA_5env_3V_genotypeID.csv")
log_dir <- file.path(project_dir, "logs")
results_dir <- file.path(project_dir, "result-QEI_detection")
log_file <- file.path(log_dir, "run_DTA_3V_GWAS_1178.log")
error_file <- file.path(log_dir, "DTA_3V_ERROR.txt")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

local_lib_candidates <- c(
  file.path(Sys.getenv("LOCALAPPDATA"), "R", "library-IIIVmrMLM-DTA"),
  file.path(source_dir, "DTA_3V_GWAS", "R_library")
)
local_lib <- local_lib_candidates[dir.exists(local_lib_candidates)][1]
if (is.na(local_lib)) stop("IIIVmrMLM R library directory was not found")
.libPaths(c(local_lib, .libPaths()))
Sys.setenv(R_LIBS_USER = local_lib)

log_connection <- file(log_file, open = "at", encoding = "UTF-8")
log_message <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " - ", paste0(..., collapse = ""))
  message(line)
  writeLines(line, log_connection)
  flush(log_connection)
}
close_log <- function() {
  if (isOpen(log_connection)) close(log_connection)
}

log_message("DTA 3V multi-environment GWAS runner started")
log_message("Project directory: ", project_dir)
log_message("R version: ", R.version.string)
log_message("R library: ", local_lib)

write_result_table <- function(xlsx_path, sheet, output_path) {
  result <- tryCatch(
    openxlsx::read.xlsx(xlsx_path, sheet = sheet, check.names = FALSE),
    error = function(e) {
      log_message("Could not read sheet ", sheet, ": ", conditionMessage(e))
      data.frame()
    }
  )
  if (is.null(result) || nrow(result) == 0L) {
    write.csv(data.frame(), output_path, row.names = FALSE, na = "")
    return(data.frame())
  }
  if ("P-value" %in% names(result)) {
    result <- result[order(result[["P-value"]], na.last = TRUE), , drop = FALSE]
  }
  write.csv(result, output_path, row.names = FALSE, na = "")
  result
}

make_manhattan <- function(data, p_column, title, output_base) {
  required <- c("Chromosome", "Position (bp)", p_column)
  if (!all(required %in% names(data))) stop("Missing columns for Manhattan plot: ", paste(required, collapse = ", "))
  ok <- !is.na(data[[p_column]]) & is.finite(as.numeric(data[[p_column]])) &
    !is.na(data[["Position (bp)"]]) & is.finite(as.numeric(data[["Position (bp)"]])) &
    !is.na(data[["Chromosome"]])
  plot_data <- data[ok, c("Chromosome", "Position (bp)", p_column), drop = FALSE]
  if (nrow(plot_data) == 0L) stop("No finite p-values for Manhattan plot: ", p_column)
  chromosome <- as.character(plot_data[["Chromosome"]])
  position <- as.numeric(plot_data[["Position (bp)"]])
  pvalue <- pmax(pmin(as.numeric(plot_data[[p_column]]), 1), .Machine$double.xmin)
  chromosome_number <- suppressWarnings(as.numeric(chromosome))
  if (anyNA(chromosome_number)) chromosome_number[is.na(chromosome_number)] <- max(chromosome_number, na.rm = TRUE) + 1L
  ord <- order(chromosome_number, position)
  chromosome <- chromosome[ord]
  position <- position[ord]
  pvalue <- pvalue[ord]
  chromosome_levels <- unique(chromosome)
  cumulative <- numeric(length(position))
  offset <- 0
  for (level in chromosome_levels) {
    indices <- which(chromosome == level)
    cumulative[indices] <- position[indices] + offset
    offset <- offset + max(position[indices]) + 1
  }
  colors <- rep(c("#2166AC", "#B2182B"), length.out = length(chromosome_levels))
  point_colors <- colors[match(chromosome, chromosome_levels)]
  threshold <- -log10(0.05 / nrow(plot_data))
  draw <- function() {
    plot(cumulative, -log10(pvalue), pch = 19, cex = 0.35, col = point_colors,
         xlab = "Chromosome", ylab = expression(-log[10](P)), main = title)
    abline(h = threshold, lty = 2, lwd = 1.1, col = "grey25")
    ticks <- vapply(chromosome_levels, function(level) mean(cumulative[chromosome == level]), numeric(1))
    axis(1, at = ticks, labels = chromosome_levels)
    grid(col = "grey90", lty = 1)
  }
  pdf(paste0(output_base, ".pdf"), width = 14, height = 5)
  draw()
  dev.off()
  png(paste0(output_base, ".png"), width = 2400, height = 900, res = 180)
  draw()
  dev.off()
}

make_qq <- function(data, p_column, title, output_base) {
  if (!p_column %in% names(data)) stop("Missing p-value column for QQ plot: ", p_column)
  pvalue <- suppressWarnings(as.numeric(data[[p_column]]))
  pvalue <- pvalue[is.finite(pvalue)]
  pvalue <- pmax(pmin(pvalue, 1), .Machine$double.xmin)
  if (length(pvalue) == 0L) stop("No finite p-values for QQ plot: ", p_column)
  observed <- -log10(sort(pvalue))
  expected <- -log10((seq_along(observed) - 0.5) / length(observed))
  draw <- function() {
    plot(expected, observed, xlab = expression(Expected~-log[10](P)),
         ylab = expression(Observed~-log[10](P)), main = title, pch = 19, cex = 0.45)
    abline(0, 1, lty = 2, lwd = 1.1, col = "grey25")
  }
  pdf(paste0(output_base, ".pdf"), width = 6, height = 6)
  draw()
  dev.off()
  png(paste0(output_base, ".png"), width = 1400, height = 1400, res = 180)
  draw()
  dev.off()
}

validate_inputs <- function() {
  required_packages <- c("IIIVmrMLM", "data.table", "openxlsx")
  missing_packages <- required_packages[!vapply(
    required_packages, requireNamespace, logical(1), quietly = TRUE
  )]
  if (length(missing_packages) > 0L) {
    stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
  }
  genotype_files <- paste0(genotype_prefix, c(".bed", ".bim", ".fam"))
  if (any(!file.exists(genotype_files))) {
    stop("Missing genotype files: ", paste(genotype_files[!file.exists(genotype_files)], collapse = ", "))
  }
  if (!file.exists(phenotype_file)) stop("Missing phenotype file: ", phenotype_file)
  fam <- data.table::fread(paste0(genotype_prefix, ".fam"), header = FALSE, showProgress = FALSE)
  bim <- data.table::fread(paste0(genotype_prefix, ".bim"), header = FALSE, showProgress = FALSE)
  phenotype <- data.table::fread(phenotype_file, encoding = "UTF-8", showProgress = FALSE)
  if (nrow(fam) != 1178L) stop("Expected 1178 FAM rows, found ", nrow(fam))
  if (nrow(bim) != 32761L) stop("Expected 32761 BIM rows, found ", nrow(bim))
  expected_columns <- c("ID", "DTA_BJ", "DTA_HN", "DTA_HeB", "DTA_JL", "DTA_LN")
  if (!identical(names(phenotype), expected_columns)) {
    stop("Unexpected DTA phenotype columns: ", paste(names(phenotype), collapse = ", "))
  }
  if (nrow(phenotype) != 1178L) stop("Expected 1178 phenotype rows, found ", nrow(phenotype))
  if (anyNA(phenotype)) stop("DTA phenotype contains missing values")
  if (any(!is.finite(as.matrix(phenotype[, -1])))) stop("DTA phenotype contains non-finite values")
  phenotype_ids <- as.character(phenotype[["ID"]])
  genotype_ids <- as.character(fam[[2]])
  if (anyDuplicated(phenotype_ids)) stop("DTA phenotype IDs are duplicated")
  if (!setequal(phenotype_ids, genotype_ids)) {
    stop("DTA phenotype IDs do not match the filtered genotype FAM IDs")
  }
  log_message("Validated samples: ", nrow(fam))
  log_message("Validated markers: ", nrow(bim))
  log_message("DTA environments: ", paste(expected_columns[-1], collapse = ", "))
  list(fam = fam, bim = bim, phenotype = phenotype)
}

main <- function() {
  started_at <- Sys.time()
  inputs <- validate_inputs()
  log_message("Starting IIIVmrMLM Multi_env for DTA with 5 environments")
  analysis_started <- Sys.time()
  suppressPackageStartupMessages(library(IIIVmrMLM))
  IIIVmrMLM(
    fileGen = genotype_prefix,
    filePhe = phenotype_file,
    fileKin = NULL,
    filePS = NULL,
    fileCov = NULL,
    method = "Multi_env",
    trait = 1,
    n.en = 5,
    SearchRadius = 20,
    svpal = 0.01,
    DrawPlot = FALSE,
    dir = paste0(project_dir, "/")
  )
  analysis_seconds <- as.numeric(difftime(Sys.time(), analysis_started, units = "secs"))
  log_message("IIIVmrMLM Multi_env completed in ", round(analysis_seconds / 60, 2), " minutes")

  intermediate_files <- list.files(results_dir, pattern = "_midresult\\.csv$", full.names = TRUE, recursive = TRUE)
  result_files <- list.files(results_dir, pattern = "_result\\.xlsx$", full.names = TRUE, recursive = TRUE)
  if (length(intermediate_files) != 1L || length(result_files) != 1L) {
    stop("Expected one DTA intermediate CSV and one DTA result workbook; found ",
         length(intermediate_files), " and ", length(result_files))
  }
  intermediate_file <- intermediate_files[[1]]
  result_file <- result_files[[1]]
  intermediate <- data.table::fread(intermediate_file, showProgress = FALSE)
  required_intermediate <- c("Marker", "Chromosome", "Position (bp)", "pvalue.Q", "pvalue.QE")
  if (!all(required_intermediate %in% names(intermediate))) {
    stop("DTA intermediate result lacks required columns")
  }
  if (nrow(intermediate) != 32761L) {
    stop("Expected 32761 intermediate marker rows, found ", nrow(intermediate))
  }
  if (any(!is.finite(as.numeric(intermediate$pvalue.Q))) ||
      any(!is.finite(as.numeric(intermediate$pvalue.QE)))) {
    stop("DTA intermediate result contains non-finite p-values")
  }
  write.csv(intermediate, file.path(project_dir, "DTA_3V_all_markers.csv"), row.names = FALSE, na = "")
  log_message("Intermediate result validated: ", nrow(intermediate), " markers")

  all_qtn <- write_result_table(result_file, "result.Q", file.path(project_dir, "DTA_3V_all_QTN.csv"))
  all_qei <- write_result_table(result_file, "result.QEI", file.path(project_dir, "DTA_3V_all_QEI.csv"))
  significant_qtn <- if (nrow(all_qtn) == 0L) all_qtn else all_qtn[as.character(all_qtn$significance) == "SIG", , drop = FALSE]
  significant_qei <- if (nrow(all_qei) == 0L) all_qei else all_qei[as.character(all_qei$significance) == "SIG", , drop = FALSE]
  write.csv(significant_qtn, file.path(project_dir, "DTA_3V_significant_QTN.csv"), row.names = FALSE, na = "")
  write.csv(significant_qei, file.path(project_dir, "DTA_3V_significant_QEI.csv"), row.names = FALSE, na = "")

  make_manhattan(intermediate, "pvalue.Q", "DTA five-environment 3VmrMLM: QTN p-values", file.path(project_dir, "DTA_3V_QTN_Manhattan"))
  make_manhattan(intermediate, "pvalue.QE", "DTA five-environment 3VmrMLM: QEI p-values", file.path(project_dir, "DTA_3V_QEI_Manhattan"))
  make_qq(intermediate, "pvalue.Q", "DTA five-environment 3VmrMLM: QTN QQ", file.path(project_dir, "DTA_3V_QTN_QQ"))
  make_qq(intermediate, "pvalue.QE", "DTA five-environment 3VmrMLM: QEI QQ", file.path(project_dir, "DTA_3V_QEI_QQ"))

  count_status <- function(x, status) sum(as.character(x$significance) == status, na.rm = TRUE)
  summary_lines <- c(
    "DTA five-environment 3VmrMLM GWAS summary",
    paste("Completed:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    paste("Started:", format(started_at, "%Y-%m-%d %H:%M:%S")),
    "Samples: 1178",
    "Markers: 32761",
    "Environments: BJ, HN, HeB, JL, LN",
    "Kinship: calculated by IIIVmrMLM from the filtered genotypes",
    sprintf("Analysis runtime: %.2f minutes", analysis_seconds / 60),
    sprintf("Bonferroni threshold: %.3e", 0.05 / nrow(intermediate)),
    sprintf("QTN SIG: %d", nrow(significant_qtn)),
    sprintf("QTN SUG: %d", if (nrow(all_qtn) == 0L) 0L else count_status(all_qtn, "SUG")),
    sprintf("QEI SIG: %d", nrow(significant_qei)),
    sprintf("QEI SUG: %d", if (nrow(all_qei) == 0L) 0L else count_status(all_qei, "SUG")),
    "Genotype note: the source panel is encoded as 0/2 PLINK genotypes; dominance terms may be returned as NA by IIIVmrMLM.",
    "Input files: yumi_filtered_plink_pheno1178.* and DTA_5env_3V_genotypeID.csv"
  )
  writeLines(summary_lines, file.path(project_dir, "DTA_3V_run_summary.txt"))
  writeLines(capture.output(sessionInfo()), file.path(log_dir, "sessionInfo.txt"))
  log_message("QTN SIG: ", nrow(significant_qtn), "; QEI SIG: ", nrow(significant_qei))
  log_message("Result files written to ", project_dir)
  invisible(list(
    all_qtn = all_qtn,
    all_qei = all_qei,
    significant_qtn = significant_qtn,
    significant_qei = significant_qei,
    elapsed_seconds = analysis_seconds
  ))
}

tryCatch(
  main(),
  error = function(e) {
    writeLines(
      c(
        paste("FAILED:", conditionMessage(e)),
        paste("Time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
        paste("R:", R.version.string)
      ),
      error_file
    )
    log_message("DTA 3V GWAS failed: ", conditionMessage(e))
    close_log()
    quit(save = "no", status = 1L, runLast = FALSE)
  }
)
close_log()
