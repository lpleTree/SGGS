# ==============================================================================
# NOTE:
# This script is intended ONLY for SNP markers (0/1/2 genotype coding).
# Binary DArT markers (presence/absence, 0/1) in wheat CANNOT be used to
# calculate heterozygosity (Ho, He) or the inbreeding coefficient (F).
# ==============================================================================

library(data.table)

#' Calculate SNP Genetic Diversity Statistics from 012-Format Genotype Data
#'
#' @note This function is strictly for codominant SNP markers (0/1/2 coding).
#'   Do NOT use it on binary DArT markers (e.g., wheat DArT presence/absence data),
#'   as heterozygosity (Ho, He) and inbreeding coefficient (F) are not valid for
#'   dominant/binary markers.
#'
#' @param file_path Path to the input genotype file (012 format).
#' @param output_file Optional path to save the full CSV table; if NULL, no file is written.
#' @param has_id_col Logical; set to TRUE if the first column contains sample/individual IDs (default: FALSE).
#' @param missing_values Vector of missing value encodings (default: c(-9, 9, ".", "NA", "")).
#' @param digits Number of decimal places to round numeric outputs (default: 5).
#' @param verbose Logical; whether to print progress and summary statistics to the console (default: TRUE).
#'
#' @return Invisibly returns a list with `snp_stats` (per-SNP data.frame) and `summary` (population-level summary list).
calc_snp_012_stats <- function(file_path,
                               output_file = NULL,
                               has_id_col = FALSE,
                               missing_values = c(-9, 9, ".", "NA", ""),
                               digits = 5,
                               verbose = TRUE) {
  # 1. Fast read and convert missing value markers to NA
  dt <- fread(
    file_path,
    header = TRUE,
    na.strings = as.character(missing_values),
    data.table = TRUE
  )

  # Drop the first column if it contains sample IDs
  if (has_id_col) {
    dt <- dt[, -1, with = FALSE]
  }

  # Convert to numeric matrix and ensure numeric missing codes are set to NA
  geno <- as.matrix(dt)
  storage.mode(geno) <- "numeric"
  num_missing <- suppressWarnings(as.numeric(missing_values))
  num_missing <- num_missing[!is.na(num_missing)]
  if (length(num_missing) > 0) {
    geno[geno %in% num_missing] <- NA
  }

  n_ind  <- nrow(geno)
  n_loci <- ncol(geno)

  if (verbose) {
    cat(sprintf("Loaded: %d samples, %d SNPs\n", n_ind, n_loci))
  }

  # 2. Vectorized calculation of SNP-level statistics
  count0  <- colSums(geno == 0, na.rm = TRUE)  # AA
  count1  <- colSums(geno == 1, na.rm = TRUE)  # Aa
  count2  <- colSums(geno == 2, na.rm = TRUE)  # aa
  countNA <- colSums(is.na(geno))

  n_called <- n_ind - countNA
  callrate <- n_called / n_ind

  ref_count     <- 2 * count0 + count1
  alt_count     <- 2 * count2 + count1
  total_alleles <- ref_count + alt_count

  p <- ifelse(total_alleles > 0, ref_count / total_alleles, NA_real_)
  q <- ifelse(total_alleles > 0, alt_count / total_alleles, NA_real_)

  MAF   <- pmin(p, q)
  Ho    <- ifelse(n_called > 0, count1 / n_called, NA_real_)
  He    <- 2 * p * q
  PIC   <- 1 - (p^2 + q^2) - 2 * p^2 * q^2
  F_inb <- ifelse(!is.na(He) & He > 0, 1 - Ho / He, NA_real_)

  # 3. Assemble per-SNP results table
  snp_stats <- data.frame(
    SNP      = colnames(geno),
    N        = n_ind,
    Missing  = countNA,
    CallRate = round(callrate, digits),
    AA       = count0,
    Aa       = count1,
    aa       = count2,
    p_ref    = round(p, digits),
    MAF      = round(MAF, digits),
    Ho       = round(Ho, digits),
    He       = round(He, digits),
    PIC      = round(PIC, digits),
    F        = round(F_inb, digits),
    stringsAsFactors = FALSE
  )

  # 4. Population-level summary statistics
  summary_stats <- list(
    n_ind           = n_ind,
    n_loci          = n_loci,
    mean_callrate   = mean(callrate, na.rm = TRUE),
    mean_MAF        = mean(MAF, na.rm = TRUE),
    mean_Ho         = mean(Ho, na.rm = TRUE),
    mean_He         = mean(He, na.rm = TRUE),
    mean_PIC        = mean(PIC, na.rm = TRUE),
    mean_F          = mean(F_inb, na.rm = TRUE),
    pct_MAF_gt_0.05 = 100 * mean(MAF > 0.05, na.rm = TRUE),
    pct_MAF_gt_0.01 = 100 * mean(MAF > 0.01, na.rm = TRUE)
  )

  # 5. Save full results table (optional)
  if (!is.null(output_file)) {
    fwrite(snp_stats, file = output_file)
    if (verbose) {
      cat(sprintf("Full results saved to: %s\n", output_file))
    }
  }

  # 6. Print population-level summary
  if (verbose) {
    cat("\n========== Population-Level Summary ==========\n")
    cat(sprintf("Total SNPs         : %d\n", summary_stats$n_loci))
    cat(sprintf("Mean Call Rate     : %.5f\n", summary_stats$mean_callrate))
    cat(sprintf("Mean MAF           : %.5f\n", summary_stats$mean_MAF))
    cat(sprintf("Mean Observed Ho   : %.5f\n", summary_stats$mean_Ho))
    cat(sprintf("Mean Expected He   : %.5f\n", summary_stats$mean_He))
    cat(sprintf("Mean PIC           : %.5f\n", summary_stats$mean_PIC))
    cat(sprintf("Mean Inbreeding F  : %.5f\n", summary_stats$mean_F))
    cat(sprintf("SNPs with MAF>0.05 : %.2f%%\n", summary_stats$pct_MAF_gt_0.05))
    cat(sprintf("SNPs with MAF>0.01 : %.2f%%\n", summary_stats$pct_MAF_gt_0.01))
  }

  invisible(list(
    snp_stats = snp_stats,
    summary   = summary_stats
  ))
}