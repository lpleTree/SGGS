# ==============================================================================
# SGGS: Systematic GWAS-Assisted Genomic Selection Framework
#
# Description:
#   Unified cross-validation pipeline evaluating eight GWAS-assisted genomic
#   selection (GS) strategies across P-value thresholds using both linear mixed
#   models (gBLUP, sBLUP, cBLUP via GAPIT) and machine-learning learners
#   (Random Forest and XGBoost).
#
# Key Methodological Features:
#   1. Predictive accuracy is evaluated strictly as the signed Pearson
#      correlation coefficient (r) between predicted and observed phenotypes
#      in the held-out test fold, preserving negative correlation signs.
#   2. Multi-algorithm GWAS discovery (GLM, MLM, CMLM, MLMM, FarmCPU, BLINK,
#      SUPER) for SNP ranking and fixed-effect prior construction is executed
#      exclusively on the training set within each cross-validation fold.
#   3. Fold-level GWAS outputs and P-value-stratified / size-matched random SNP
#      subsets are cached once per fold to ensure identical partitions across
#      all evaluated prediction models.
# ==============================================================================

options(repos = c(CRAN = "https://cran.r-project.org"))
source("./gapit_functions.txt")

suppressPackageStartupMessages({
  library(openxlsx)
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(caret)
  library(Matrix)
})

# ------------------------------------------------------------------------------
# 1. Load Input Genotype, Phenotype, and Marker Map Data
# ------------------------------------------------------------------------------
GD  <- fread(file = "geno.file.txt", header = TRUE)
myY <- read.table(file = "pheno.file.txt", header = TRUE)[, c(1, 2)] # Col 1: Taxa, Col 2: Trait
GM  <- read.table(file = "SNPinfor.txt", header = TRUE)

colnames(GD)[1]  <- "Taxa"
colnames(myY)[1] <- "Taxa"

# ------------------------------------------------------------------------------
# 2. Identify Representative Optimal GWAS Algorithm for Single-Model Priors
# ------------------------------------------------------------------------------
extract_optimal_gwas_model <- function(filter_file) {
  if (!file.exists(filter_file)) {
    stop("Filtered GWAS summary file not found: ", filter_file)
  }
  p_sig_sum <- fread(filter_file)
  if (nrow(p_sig_sum) == 0) {
    stop("No significant loci found in ", filter_file)
  }
  summary_counts <- p_sig_sum %>%
    group_by(across(7)) %>%
    summarise(count = n(), .groups = "drop") %>%
    arrange(desc(count))

  top_category <- summary_counts %>% slice(1) %>% pull(1)
  sub("\\..*$", "", as.character(top_category[[1]]))
}

gwas_algorithms <- c("GLM", "MLM", "CMLM", "MLMM", "FarmCPU", "BLINK", "SUPER")

myGAPIT <- GAPIT(
  Y                 = myY[, c(1, 2)],
  GD                = GD,
  GM                = GM,
  PCA.total         = 3,
  model             = gwas_algorithms,
  Multiple_analysis = TRUE,
  file.output       = TRUE
)

filter_files <- list.files(pattern = "^GAPIT\\.Association\\.Filter_GWAS_results\\.csv$")
if (length(filter_files) == 0) {
  stop("GAPIT.Association.Filter_GWAS_results.csv not found. Ensure significant GWAS loci exist.")
}
best_model <- extract_optimal_gwas_model(filter_files[1])
message("Selected representative GWAS model: ", best_model)

# Create isolated working directory for cross-validation outputs
dir.create("differ-stra", showWarnings = FALSE)
setwd("differ-stra")

# ------------------------------------------------------------------------------
# 3. Helper Functions for Genomic Prediction and Accuracy Evaluation
# ------------------------------------------------------------------------------

#' Compute signed Pearson correlation (r) for GAPIT predictions on test set
compute_gapit_cor <- function(pred, test_dat) {
  if (is.null(pred) || nrow(pred) == 0) return(NA_real_)
  merged <- merge(test_dat, pred[, c(1, 3, 5, 8)], by = "Taxa")
  if (nrow(merged) < 2) return(NA_real_)
  cor(merged[, 5], merged[, 2], method = "pearson", use = "complete.obs")
}

#' Fit a single GS model (GAPIT BLUP or Machine Learning) and evaluate on test fold
run_gs_model <- function(model, train_dat, test_dat, gd_bg, gm_bg, cv_fixed = NULL) {
  # Branch A: Linear mixed models implemented in GAPIT
  if (model %in% c("gBLUP", "sBLUP", "cBLUP", "GBLUP")) {
    if (is.null(cv_fixed)) {
      fit <- GAPIT(
        Y           = train_dat,
        GD          = gd_bg,
        GM          = gm_bg,
        PCA.total   = 3,
        model       = model,
        file.output = FALSE
      )
    } else {
      fit <- GAPIT(
        Y           = train_dat,
        GD          = gd_bg,
        GM          = gm_bg,
        PCA.total   = 3,
        CV          = cv_fixed,
        model       = model,
        SNP.test    = FALSE,
        memo        = "MAS+model",
        file.output = FALSE
      )
    }
    return(compute_gapit_cor(fit$Pred, test_dat))
  }

  # Branch B: Machine-learning models (Random Forest and XGBoost)
  # Combine fixed-effect prior SNPs (if present) with background SNPs without duplication
  if (is.null(cv_fixed)) {
    feat_df <- as.data.frame(gd_bg)
  } else {
    extra_cols <- setdiff(colnames(gd_bg)[-1], colnames(cv_fixed)[-1])
    feat_df <- cbind(
      as.data.frame(cv_fixed),
      as.data.frame(gd_bg)[, extra_cols, drop = FALSE]
    )
  }

  train_idx <- match(train_dat[, 1], feat_df[, 1])
  test_idx  <- match(test_dat[, 1], feat_df[, 1])

  x_train <- data.matrix(feat_df[train_idx, -1, drop = FALSE])
  y_train <- as.numeric(train_dat[, 2])
  x_test  <- data.matrix(feat_df[test_idx, -1, drop = FALSE])
  y_test  <- as.numeric(test_dat[, 2])

  # Standardize feature names to avoid formula parsing issues with special characters
  colnames(x_train) <- colnames(x_test) <- paste0("SNP_", seq_len(ncol(x_train)))

  keep_tr <- !is.na(y_train)
  keep_te <- !is.na(y_test)
  x_train <- x_train[keep_tr, , drop = FALSE]
  y_train <- y_train[keep_tr]
  x_test  <- x_test[keep_te, , drop = FALSE]
  y_test  <- y_test[keep_te]

  if (nrow(x_train) < 5 || nrow(x_test) < 2) return(NA_real_)

  if (toupper(model) == "RF") {
    if (requireNamespace("ranger", quietly = TRUE)) {
      rf_fit <- ranger::ranger(x = x_train, y = y_train, num.trees = 500, seed = 123)
      y_pred <- as.numeric(predict(rf_fit, data = x_test)$predictions)
    } else if (requireNamespace("randomForest", quietly = TRUE)) {
      rf_fit <- randomForest::randomForest(x = x_train, y = y_train, ntree = 500)
      y_pred <- as.numeric(predict(rf_fit, newdata = x_test))
    } else {
      stop("Package 'ranger' or 'randomForest' is required for RF.")
    }
    return(cor(y_pred, y_test, method = "pearson", use = "complete.obs"))
  }

  if (toupper(model) == "XGBOOST") {
    if (!requireNamespace("xgboost", quietly = TRUE)) {
      stop("Package 'xgboost' is required for XGBoost.")
    }
    dtrain <- xgboost::xgb.DMatrix(data = x_train, label = y_train)
    dtest  <- xgboost::xgb.DMatrix(data = x_test)
    xgb_fit <- xgboost::xgb.train(
      params = list(
        objective        = "reg:squarederror",
        eval_metric      = "rmse",
        eta              = 0.05,
        max_depth        = 6,
        subsample        = 0.8,
        colsample_bytree = 0.8
      ),
      data    = dtrain,
      nrounds = 200,
      verbose = 0
    )
    y_pred <- as.numeric(predict(xgb_fit, dtest))
    return(cor(y_pred, y_test, method = "pearson", use = "complete.obs"))
  }

  stop("Unsupported prediction model: ", model)
}

# ------------------------------------------------------------------------------
# 4. Main Cross-Validation Function for Eight GWAS-Assisted GS Strategies
#
# Strategy Definitions:
#   str1: Size-matched random SNP background (no GWAS fixed-effect priors)
#   str2: P-value-stratified SNP background (optimal GWAS model, no fixed effects)
#   str3: Top locus (optimal GWAS model) as fixed effect + size-matched random background
#   str4: Top locus (optimal GWAS model) as fixed effect + P-value-stratified background
#   str5: Multi-model top-locus union (7 GWAS models) as fixed effects + random background
#   str6: Multi-model top-locus union (7 GWAS models) as fixed effects + P-value-stratified background
#   str7: Multi-model top-5 union (7 GWAS models) as fixed effects + random background
#   str8: Multi-model top-5 union (7 GWAS models) as fixed effects + P-value-stratified background
# ------------------------------------------------------------------------------
GWAS_assisted_GS <- function(GD,
                             GM,
                             myY,
                             models,
                             p.levels,
                             n_repeats      = 5,
                             n_folds        = 10,
                             best_model     = NULL,
                             select_in_fold = FALSE,
                             seed           = 123) {
  max_rows <- length(models) * n_repeats * n_folds * length(p.levels) * 8L
  results  <- vector("list", max_rows)
  k        <- 0L

  store_result <- function(model, repeats, folds, pand_snp_number, strategy, r) {
    k <<- k + 1L
    results[[k]] <<- data.frame(
      models        = model,
      repeats       = repeats,
      folds         = folds,
      PandSNPnumber = pand_snp_number,
      strategy      = strategy,
      r             = r,
      stringsAsFactors = FALSE
    )
  }

  set.seed(seed)
  folds_indices <- createMultiFolds(myY[, 2], k = n_folds, times = n_repeats)
  names(folds_indices) <- gsub("Fold0+([1-9])", "Fold\\1", names(folds_indices))

  # Stage 1: Run training-set-only multi-model GWAS once per fold and cache SNP sets
  fold_cache <- vector("list", n_repeats * n_folds)
  cache_i    <- 0L

  for (repeats in seq_len(n_repeats)) {
    for (fold in seq_len(n_folds)) {
      cache_i       <- cache_i + 1L
      fold_name     <- paste0("Fold", fold, ".Rep", repeats)
      train_indices <- folds_indices[[fold_name]]
      test_indices  <- setdiff(seq_len(nrow(myY)), train_indices)

      # Clean previous fold GWAS outputs to prevent cross-fold file contamination
      stale_files <- list.files(pattern = "^GAPIT\\.Association\\..*")
      if (length(stale_files) > 0) file.remove(stale_files)

      GAPIT(
        Y                 = myY[train_indices, c(1, 2)],
        GD                = GD,
        GM                = GM,
        PCA.total         = 3,
        model             = c("MLMM", "FarmCPU", "BLINK", "GLM", "MLM", "CMLM", "SUPER"),
        Multiple_analysis = TRUE,
        Phenotype.View    = FALSE,
        Geno.View.output  = FALSE,
        PCA.View.output   = FALSE
      )

      # Optional: determine optimal GWAS model strictly within the current training fold
      fold_best_model <- best_model
      if (select_in_fold || is.null(fold_best_model)) {
        fold_filter <- list.files(pattern = "^GAPIT\\.Association\\.Filter_GWAS_results\\.csv$")
        if (length(fold_filter) > 0) {
          fold_best_model <- extract_optimal_gwas_model(fold_filter[1])
        } else if (is.null(fold_best_model)) {
          stop("No pre-specified best_model and no fold-level Filter_GWAS_results found.")
        }
      }

      all_files    <- list.files()
      best_pattern <- paste0("^GAPIT\\.Association\\.GWAS_Results\\.", fold_best_model, "\\..*")
      target_files <- grep(best_pattern, all_files, value = TRUE)
      if (length(target_files) == 0) {
        stop("GWAS output file not found for optimal model: ", fold_best_model)
      }

      best_model_GWAS <- as.data.frame(fread(file.path(getwd(), target_files[1]), header = TRUE))
      p_sub           <- best_model_GWAS[, c("SNP", "P.value")]

      # Fixed-effect prior for Strategies 3 & 4: lead locus from optimal GWAS model
      lead_snp             <- p_sub[which.min(p_sub$P.value), "SNP"]
      best_sig_matrix_GD_1 <- as.data.frame(GD %>% dplyr::select(Taxa, all_of(lead_snp)))

      # Fixed-effect priors across all 7 GWAS algorithms (Strategies 5-8)
      u_target_files <- grep("^GAPIT\\.Association\\.GWAS_Results\\..*", all_files, value = TRUE)
      u_top1_snps    <- character()
      u_top5_snps    <- character()

      for (file in u_target_files) {
        gwas_dt     <- fread(file.path(getwd(), file), header = TRUE)
        u_top1_snps <- c(u_top1_snps, as.character(gwas_dt$SNP[which.min(gwas_dt$P.value)]))
        ordered_dt  <- gwas_dt[order(gwas_dt$P.value), ]
        u_top5_snps <- c(u_top5_snps, as.character(head(ordered_dt$SNP, 5)))
      }

      U_subset_matrix_GD   <- as.data.frame(GD %>% dplyr::select(Taxa, all_of(unique(u_top1_snps))))
      U_5_subset_matrix_GD <- as.data.frame(GD %>% dplyr::select(Taxa, all_of(unique(u_top5_snps))))

      # Construct P-value-stratified SNP sets and size-matched random controls per threshold
      per_p <- vector("list", length(p.levels))
      for (pl in seq_along(p.levels)) {
        thresh <- p.levels[pl]
        selected_indices <- if (thresh >= 1) seq_len(nrow(p_sub)) else which(p_sub$P.value < thresh)
        num_selected     <- length(selected_indices)

        per_p[[pl]] <- list(
          num_selected    = num_selected,
          selected_snps_p = as.character(p_sub$SNP[selected_indices]),
          random_snps     = sample(names(GD)[-1], num_selected)
        )
      }

      fold_cache[[cache_i]] <- list(
        repeats              = repeats,
        fold                 = fold,
        train_dat            = myY[train_indices, c(1, 2)],
        test_dat             = myY[test_indices, c(1, 2)],
        best_sig_matrix_GD_1 = best_sig_matrix_GD_1,
        U_subset_matrix_GD   = U_subset_matrix_GD,
        U_5_subset_matrix_GD = U_5_subset_matrix_GD,
        per_p                = per_p
      )
    }
  }

  # Stage 2: Fit and evaluate all prediction models across cached folds and strategies
  for (model in models) {
    for (fc in fold_cache) {
      for (pl in seq_along(p.levels)) {
        pp <- fc$per_p[[pl]]

        if (pp$num_selected == 0) {
          warning("No SNPs passed P-value threshold ", p.levels[pl], "; skipping.")
          next
        }

        p.level <- p.levels[pl]

        # Informed P-value-stratified background matrix (Strategies 2, 4, 6, 8)
        subset_matrix_p_GD <- GD %>% dplyr::select(Taxa, all_of(pp$selected_snps_p))
        subset_matrix_p_GM <- GM[GM[, 1] %in% colnames(subset_matrix_p_GD), ]

        # Size-matched random background matrix (Strategies 1, 3, 5, 7)
        subset_matrix_r_GD <- GD %>% dplyr::select(Taxa, all_of(pp$random_snps))
        subset_matrix_r_GM <- GM[GM[, 1] %in% colnames(subset_matrix_r_GD), ]

        # Strategy 1: Size-matched random SNP subset (baseline control)
        r1 <- run_gs_model(model, fc$train_dat, fc$test_dat,
                           subset_matrix_r_GD, subset_matrix_r_GM, cv_fixed = NULL)
        store_result(model, fc$repeats, fc$fold, pp$num_selected, "str1", r1)

        # Strategy 2: P-value-stratified SNP background without fixed effects
        r2 <- run_gs_model(model, fc$train_dat, fc$test_dat,
                           subset_matrix_p_GD, subset_matrix_p_GM, cv_fixed = NULL)
        store_result(model, fc$repeats, fc$fold, p.level, "str2", r2)

        # Strategy 3: Optimal-model lead SNP (fixed) + size-matched random background
        r3 <- run_gs_model(model, fc$train_dat, fc$test_dat,
                           subset_matrix_r_GD, subset_matrix_r_GM, cv_fixed = fc$best_sig_matrix_GD_1)
        store_result(model, fc$repeats, fc$fold, pp$num_selected, "str3", r3)

        # Strategy 4: Optimal-model lead SNP (fixed) + P-value-stratified background
        r4 <- run_gs_model(model, fc$train_dat, fc$test_dat,
                           subset_matrix_p_GD, subset_matrix_p_GM, cv_fixed = fc$best_sig_matrix_GD_1)
        store_result(model, fc$repeats, fc$fold, p.level, "str4", r4)

        # Strategy 5: 7-model lead-SNP union (fixed) + size-matched random background
        r5 <- run_gs_model(model, fc$train_dat, fc$test_dat,
                           subset_matrix_r_GD, subset_matrix_r_GM, cv_fixed = fc$U_subset_matrix_GD)
        store_result(model, fc$repeats, fc$fold, pp$num_selected, "str5", r5)

        # Strategy 6: 7-model lead-SNP union (fixed) + P-value-stratified background
        r6 <- run_gs_model(model, fc$train_dat, fc$test_dat,
                           subset_matrix_p_GD, subset_matrix_p_GM, cv_fixed = fc$U_subset_matrix_GD)
        store_result(model, fc$repeats, fc$fold, p.level, "str6", r6)

        # Strategy 7: 7-model top-5 SNP union (fixed) + size-matched random background
        r7 <- run_gs_model(model, fc$train_dat, fc$test_dat,
                           subset_matrix_r_GD, subset_matrix_r_GM, cv_fixed = fc$U_5_subset_matrix_GD)
        store_result(model, fc$repeats, fc$fold, pp$num_selected, "str7", r7)

        # Strategy 8: 7-model top-5 SNP union (fixed) + P-value-stratified background
        r8 <- run_gs_model(model, fc$train_dat, fc$test_dat,
                           subset_matrix_p_GD, subset_matrix_p_GM, cv_fixed = fc$U_5_subset_matrix_GD)
        store_result(model, fc$repeats, fc$fold, p.level, "str8", r8)
      }
    }
  }

  if (k == 0) return(data.frame())
  do.call(rbind, results[seq_len(k)])
}

# ------------------------------------------------------------------------------
# 5. Execute Five-Times-Repeated 10-Fold Cross-Validation Benchmark
# ------------------------------------------------------------------------------
result <- GWAS_assisted_GS(
  GD             = GD,
  GM             = GM,
  myY            = myY,
  models         = c("gBLUP", "sBLUP", "cBLUP", "RF", "XGBoost"),
  p.levels       = c(0.01, 0.03, 0.05, 0.07, 0.1, 0.2, 0.3, 0.4, 0.5),
  n_repeats      = 5,
  n_folds        = 10,
  best_model     = best_model,
  select_in_fold = FALSE
)

write.csv(result, "SGGS_8strategies_CV_results.csv", row.names = FALSE)# ==============================================================================
# SGGS: Systematic GWAS-Assisted Genomic Selection Framework
#
# Description:
#   Unified cross-validation pipeline evaluating eight GWAS-assisted genomic
#   selection (GS) strategies across P-value thresholds using both linear mixed
#   models (gBLUP, sBLUP, cBLUP via GAPIT) and machine-learning learners
#   (Random Forest and XGBoost).
#
# Key Methodological Features:
#   1. Predictive accuracy is evaluated strictly as the signed Pearson
#      correlation coefficient (r) between predicted and observed phenotypes
#      in the held-out test fold, preserving negative correlation signs.
#   2. Multi-algorithm GWAS discovery (GLM, MLM, CMLM, MLMM, FarmCPU, BLINK,
#      SUPER) for SNP ranking and fixed-effect prior construction is executed
#      exclusively on the training set within each cross-validation fold.
#   3. Fold-level GWAS outputs and P-value-stratified / size-matched random SNP
#      subsets are cached once per fold to ensure identical partitions across
#      all evaluated prediction models.
# ==============================================================================

options(repos = c(CRAN = "https://cran.r-project.org"))
source("./gapit_functions.txt")

suppressPackageStartupMessages({
  library(openxlsx)
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(caret)
  library(Matrix)
})

# ------------------------------------------------------------------------------
# 1. Load Input Genotype, Phenotype, and Marker Map Data
# ------------------------------------------------------------------------------
GD  <- fread(file = "geno.file.txt", header = TRUE)
myY <- read.table(file = "pheno.file.txt", header = TRUE)[, c(1, 2)] # Col 1: Taxa, Col 2: Trait
GM  <- read.table(file = "SNPinfor.txt", header = TRUE)

colnames(GD)[1]  <- "Taxa"
colnames(myY)[1] <- "Taxa"

# ------------------------------------------------------------------------------
# 2. Identify Representative Optimal GWAS Algorithm for Single-Model Priors
# ------------------------------------------------------------------------------
extract_optimal_gwas_model <- function(filter_file) {
  if (!file.exists(filter_file)) {
    stop("Filtered GWAS summary file not found: ", filter_file)
  }
  p_sig_sum <- fread(filter_file)
  if (nrow(p_sig_sum) == 0) {
    stop("No significant loci found in ", filter_file)
  }
  summary_counts <- p_sig_sum %>%
    group_by(across(7)) %>%
    summarise(count = n(), .groups = "drop") %>%
    arrange(desc(count))

  top_category <- summary_counts %>% slice(1) %>% pull(1)
  sub("\\..*$", "", as.character(top_category[[1]]))
}

gwas_algorithms <- c("GLM", "MLM", "CMLM", "MLMM", "FarmCPU", "BLINK", "SUPER")

myGAPIT <- GAPIT(
  Y                 = myY[, c(1, 2)],
  GD                = GD,
  GM                = GM,
  PCA.total         = 3,
  model             = gwas_algorithms,
  Multiple_analysis = TRUE,
  file.output       = TRUE
)

filter_files <- list.files(pattern = "^GAPIT\\.Association\\.Filter_GWAS_results\\.csv$")
if (length(filter_files) == 0) {
  stop("GAPIT.Association.Filter_GWAS_results.csv not found. Ensure significant GWAS loci exist.")
}
best_model <- extract_optimal_gwas_model(filter_files[1])
message("Selected representative GWAS model: ", best_model)

# Create isolated working directory for cross-validation outputs
dir.create("differ-stra", showWarnings = FALSE)
setwd("differ-stra")

# ------------------------------------------------------------------------------
# 3. Helper Functions for Genomic Prediction and Accuracy Evaluation
# ------------------------------------------------------------------------------

#' Compute signed Pearson correlation (r) for GAPIT predictions on test set
compute_gapit_cor <- function(pred, test_dat) {
  if (is.null(pred) || nrow(pred) == 0) return(NA_real_)
  merged <- merge(test_dat, pred[, c(1, 3, 5, 8)], by = "Taxa")
  if (nrow(merged) < 2) return(NA_real_)
  cor(merged[, 5], merged[, 2], method = "pearson", use = "complete.obs")
}

#' Fit a single GS model (GAPIT BLUP or Machine Learning) and evaluate on test fold
run_gs_model <- function(model, train_dat, test_dat, gd_bg, gm_bg, cv_fixed = NULL) {
  # Branch A: Linear mixed models implemented in GAPIT
  if (model %in% c("gBLUP", "sBLUP", "cBLUP", "GBLUP")) {
    if (is.null(cv_fixed)) {
      fit <- GAPIT(
        Y           = train_dat,
        GD          = gd_bg,
        GM          = gm_bg,
        PCA.total   = 3,
        model       = model,
        file.output = FALSE
      )
    } else {
      fit <- GAPIT(
        Y           = train_dat,
        GD          = gd_bg,
        GM          = gm_bg,
        PCA.total   = 3,
        CV          = cv_fixed,
        model       = model,
        SNP.test    = FALSE,
        memo        = "MAS+model",
        file.output = FALSE
      )
    }
    return(compute_gapit_cor(fit$Pred, test_dat))
  }

  # Branch B: Machine-learning models (Random Forest and XGBoost)
  # Combine fixed-effect prior SNPs (if present) with background SNPs without duplication
  if (is.null(cv_fixed)) {
    feat_df <- as.data.frame(gd_bg)
  } else {
    extra_cols <- setdiff(colnames(gd_bg)[-1], colnames(cv_fixed)[-1])
    feat_df <- cbind(
      as.data.frame(cv_fixed),
      as.data.frame(gd_bg)[, extra_cols, drop = FALSE]
    )
  }

  train_idx <- match(train_dat[, 1], feat_df[, 1])
  test_idx  <- match(test_dat[, 1], feat_df[, 1])

  x_train <- data.matrix(feat_df[train_idx, -1, drop = FALSE])
  y_train <- as.numeric(train_dat[, 2])
  x_test  <- data.matrix(feat_df[test_idx, -1, drop = FALSE])
  y_test  <- as.numeric(test_dat[, 2])

  # Standardize feature names to avoid formula parsing issues with special characters
  colnames(x_train) <- colnames(x_test) <- paste0("SNP_", seq_len(ncol(x_train)))

  keep_tr <- !is.na(y_train)
  keep_te <- !is.na(y_test)
  x_train <- x_train[keep_tr, , drop = FALSE]
  y_train <- y_train[keep_tr]
  x_test  <- x_test[keep_te, , drop = FALSE]
  y_test  <- y_test[keep_te]

  if (nrow(x_train) < 5 || nrow(x_test) < 2) return(NA_real_)

  if (toupper(model) == "RF") {
    if (requireNamespace("ranger", quietly = TRUE)) {
      rf_fit <- ranger::ranger(x = x_train, y = y_train, num.trees = 500, seed = 123)
      y_pred <- as.numeric(predict(rf_fit, data = x_test)$predictions)
    } else if (requireNamespace("randomForest", quietly = TRUE)) {
      rf_fit <- randomForest::randomForest(x = x_train, y = y_train, ntree = 500)
      y_pred <- as.numeric(predict(rf_fit, newdata = x_test))
    } else {
      stop("Package 'ranger' or 'randomForest' is required for RF.")
    }
    return(cor(y_pred, y_test, method = "pearson", use = "complete.obs"))
  }

  if (toupper(model) == "XGBOOST") {
    if (!requireNamespace("xgboost", quietly = TRUE)) {
      stop("Package 'xgboost' is required for XGBoost.")
    }
    dtrain <- xgboost::xgb.DMatrix(data = x_train, label = y_train)
    dtest  <- xgboost::xgb.DMatrix(data = x_test)
    xgb_fit <- xgboost::xgb.train(
      params = list(
        objective        = "reg:squarederror",
        eval_metric      = "rmse",
        eta              = 0.05,
        max_depth        = 6,
        subsample        = 0.8,
        colsample_bytree = 0.8
      ),
      data    = dtrain,
      nrounds = 200,
      verbose = 0
    )
    y_pred <- as.numeric(predict(xgb_fit, dtest))
    return(cor(y_pred, y_test, method = "pearson", use = "complete.obs"))
  }

  stop("Unsupported prediction model: ", model)
}

# ------------------------------------------------------------------------------
# 4. Main Cross-Validation Function for Eight GWAS-Assisted GS Strategies
#
# Strategy Definitions:
#   str1: Size-matched random SNP background (no GWAS fixed-effect priors)
#   str2: P-value-stratified SNP background (optimal GWAS model, no fixed effects)
#   str3: Top locus (optimal GWAS model) as fixed effect + size-matched random background
#   str4: Top locus (optimal GWAS model) as fixed effect + P-value-stratified background
#   str5: Multi-model top-locus union (7 GWAS models) as fixed effects + random background
#   str6: Multi-model top-locus union (7 GWAS models) as fixed effects + P-value-stratified background
#   str7: Multi-model top-5 union (7 GWAS models) as fixed effects + random background
#   str8: Multi-model top-5 union (7 GWAS models) as fixed effects + P-value-stratified background
# ------------------------------------------------------------------------------
GWAS_assisted_GS <- function(GD,
                             GM,
                             myY,
                             models,
                             p.levels,
                             n_repeats      = 5,
                             n_folds        = 10,
                             best_model     = NULL,
                             select_in_fold = FALSE,
                             seed           = 123) {
  max_rows <- length(models) * n_repeats * n_folds * length(p.levels) * 8L
  results  <- vector("list", max_rows)
  k        <- 0L

  store_result <- function(model, repeats, folds, pand_snp_number, strategy, r) {
    k <<- k + 1L
    results[[k]] <<- data.frame(
      models        = model,
      repeats       = repeats,
      folds         = folds,
      PandSNPnumber = pand_snp_number,
      strategy      = strategy,
      r             = r,
      stringsAsFactors = FALSE
    )
  }

  set.seed(seed)
  folds_indices <- createMultiFolds(myY[, 2], k = n_folds, times = n_repeats)
  names(folds_indices) <- gsub("Fold0+([1-9])", "Fold\\1", names(folds_indices))

  # Stage 1: Run training-set-only multi-model GWAS once per fold and cache SNP sets
  fold_cache <- vector("list", n_repeats * n_folds)
  cache_i    <- 0L

  for (repeats in seq_len(n_repeats)) {
    for (fold in seq_len(n_folds)) {
      cache_i       <- cache_i + 1L
      fold_name     <- paste0("Fold", fold, ".Rep", repeats)
      train_indices <- folds_indices[[fold_name]]
      test_indices  <- setdiff(seq_len(nrow(myY)), train_indices)

      # Clean previous fold GWAS outputs to prevent cross-fold file contamination
      stale_files <- list.files(pattern = "^GAPIT\\.Association\\..*")
      if (length(stale_files) > 0) file.remove(stale_files)

      GAPIT(
        Y                 = myY[train_indices, c(1, 2)],
        GD                = GD,
        GM                = GM,
        PCA.total         = 3,
        model             = c("MLMM", "FarmCPU", "BLINK", "GLM", "MLM", "CMLM", "SUPER"),
        Multiple_analysis = TRUE,
        Phenotype.View    = FALSE,
        Geno.View.output  = FALSE,
        PCA.View.output   = FALSE
      )

      # Optional: determine optimal GWAS model strictly within the current training fold
      fold_best_model <- best_model
      if (select_in_fold || is.null(fold_best_model)) {
        fold_filter <- list.files(pattern = "^GAPIT\\.Association\\.Filter_GWAS_results\\.csv$")
        if (length(fold_filter) > 0) {
          fold_best_model <- extract_optimal_gwas_model(fold_filter[1])
        } else if (is.null(fold_best_model)) {
          stop("No pre-specified best_model and no fold-level Filter_GWAS_results found.")
        }
      }

      all_files    <- list.files()
      best_pattern <- paste0("^GAPIT\\.Association\\.GWAS_Results\\.", fold_best_model, "\\..*")
      target_files <- grep(best_pattern, all_files, value = TRUE)
      if (length(target_files) == 0) {
        stop("GWAS output file not found for optimal model: ", fold_best_model)
      }

      best_model_GWAS <- as.data.frame(fread(file.path(getwd(), target_files[1]), header = TRUE))
      p_sub           <- best_model_GWAS[, c("SNP", "P.value")]

      # Fixed-effect prior for Strategies 3 & 4: lead locus from optimal GWAS model
      lead_snp             <- p_sub[which.min(p_sub$P.value), "SNP"]
      best_sig_matrix_GD_1 <- as.data.frame(GD %>% dplyr::select(Taxa, all_of(lead_snp)))

      # Fixed-effect priors across all 7 GWAS algorithms (Strategies 5-8)
      u_target_files <- grep("^GAPIT\\.Association\\.GWAS_Results\\..*", all_files, value = TRUE)
      u_top1_snps    <- character()
      u_top5_snps    <- character()

      for (file in u_target_files) {
        gwas_dt     <- fread(file.path(getwd(), file), header = TRUE)
        u_top1_snps <- c(u_top1_snps, as.character(gwas_dt$SNP[which.min(gwas_dt$P.value)]))
        ordered_dt  <- gwas_dt[order(gwas_dt$P.value), ]
        u_top5_snps <- c(u_top5_snps, as.character(head(ordered_dt$SNP, 5)))
      }

      U_subset_matrix_GD   <- as.data.frame(GD %>% dplyr::select(Taxa, all_of(unique(u_top1_snps))))
      U_5_subset_matrix_GD <- as.data.frame(GD %>% dplyr::select(Taxa, all_of(unique(u_top5_snps))))

      # Construct P-value-stratified SNP sets and size-matched random controls per threshold
      per_p <- vector("list", length(p.levels))
      for (pl in seq_along(p.levels)) {
        thresh <- p.levels[pl]
        selected_indices <- if (thresh >= 1) seq_len(nrow(p_sub)) else which(p_sub$P.value < thresh)
        num_selected     <- length(selected_indices)

        per_p[[pl]] <- list(
          num_selected    = num_selected,
          selected_snps_p = as.character(p_sub$SNP[selected_indices]),
          random_snps     = sample(names(GD)[-1], num_selected)
        )
      }

      fold_cache[[cache_i]] <- list(
        repeats              = repeats,
        fold                 = fold,
        train_dat            = myY[train_indices, c(1, 2)],
        test_dat             = myY[test_indices, c(1, 2)],
        best_sig_matrix_GD_1 = best_sig_matrix_GD_1,
        U_subset_matrix_GD   = U_subset_matrix_GD,
        U_5_subset_matrix_GD = U_5_subset_matrix_GD,
        per_p                = per_p
      )
    }
  }

  # Stage 2: Fit and evaluate all prediction models across cached folds and strategies
  for (model in models) {
    for (fc in fold_cache) {
      for (pl in seq_along(p.levels)) {
        pp <- fc$per_p[[pl]]

        if (pp$num_selected == 0) {
          warning("No SNPs passed P-value threshold ", p.levels[pl], "; skipping.")
          next
        }

        p.level <- p.levels[pl]

        # Informed P-value-stratified background matrix (Strategies 2, 4, 6, 8)
        subset_matrix_p_GD <- GD %>% dplyr::select(Taxa, all_of(pp$selected_snps_p))
        subset_matrix_p_GM <- GM[GM[, 1] %in% colnames(subset_matrix_p_GD), ]

        # Size-matched random background matrix (Strategies 1, 3, 5, 7)
        subset_matrix_r_GD <- GD %>% dplyr::select(Taxa, all_of(pp$random_snps))
        subset_matrix_r_GM <- GM[GM[, 1] %in% colnames(subset_matrix_r_GD), ]

        # Strategy 1: Size-matched random SNP subset (baseline control)
        r1 <- run_gs_model(model, fc$train_dat, fc$test_dat,
                           subset_matrix_r_GD, subset_matrix_r_GM, cv_fixed = NULL)
        store_result(model, fc$repeats, fc$fold, pp$num_selected, "str1", r1)

        # Strategy 2: P-value-stratified SNP background without fixed effects
        r2 <- run_gs_model(model, fc$train_dat, fc$test_dat,
                           subset_matrix_p_GD, subset_matrix_p_GM, cv_fixed = NULL)
        store_result(model, fc$repeats, fc$fold, p.level, "str2", r2)

        # Strategy 3: Optimal-model lead SNP (fixed) + size-matched random background
        r3 <- run_gs_model(model, fc$train_dat, fc$test_dat,
                           subset_matrix_r_GD, subset_matrix_r_GM, cv_fixed = fc$best_sig_matrix_GD_1)
        store_result(model, fc$repeats, fc$fold, pp$num_selected, "str3", r3)

        # Strategy 4: Optimal-model lead SNP (fixed) + P-value-stratified background
        r4 <- run_gs_model(model, fc$train_dat, fc$test_dat,
                           subset_matrix_p_GD, subset_matrix_p_GM, cv_fixed = fc$best_sig_matrix_GD_1)
        store_result(model, fc$repeats, fc$fold, p.level, "str4", r4)

        # Strategy 5: 7-model lead-SNP union (fixed) + size-matched random background
        r5 <- run_gs_model(model, fc$train_dat, fc$test_dat,
                           subset_matrix_r_GD, subset_matrix_r_GM, cv_fixed = fc$U_subset_matrix_GD)
        store_result(model, fc$repeats, fc$fold, pp$num_selected, "str5", r5)

        # Strategy 6: 7-model lead-SNP union (fixed) + P-value-stratified background
        r6 <- run_gs_model(model, fc$train_dat, fc$test_dat,
                           subset_matrix_p_GD, subset_matrix_p_GM, cv_fixed = fc$U_subset_matrix_GD)
        store_result(model, fc$repeats, fc$fold, p.level, "str6", r6)

        # Strategy 7: 7-model top-5 SNP union (fixed) + size-matched random background
        r7 <- run_gs_model(model, fc$train_dat, fc$test_dat,
                           subset_matrix_r_GD, subset_matrix_r_GM, cv_fixed = fc$U_5_subset_matrix_GD)
        store_result(model, fc$repeats, fc$fold, pp$num_selected, "str7", r7)

        # Strategy 8: 7-model top-5 SNP union (fixed) + P-value-stratified background
        r8 <- run_gs_model(model, fc$train_dat, fc$test_dat,
                           subset_matrix_p_GD, subset_matrix_p_GM, cv_fixed = fc$U_5_subset_matrix_GD)
        store_result(model, fc$repeats, fc$fold, p.level, "str8", r8)
      }
    }
  }

  if (k == 0) return(data.frame())
  do.call(rbind, results[seq_len(k)])
}

# ------------------------------------------------------------------------------
# 5. Execute Five-Times-Repeated 10-Fold Cross-Validation Benchmark
# ------------------------------------------------------------------------------
result <- GWAS_assisted_GS(
  GD             = GD,
  GM             = GM,
  myY            = myY,
  models         = c("gBLUP", "sBLUP", "cBLUP", "RF", "XGBoost"),
  p.levels       = c(0.01, 0.03, 0.05, 0.07, 0.1, 0.2, 0.3, 0.4, 0.5),
  n_repeats      = 5,
  n_folds        = 10,
  best_model     = best_model,
  select_in_fold = FALSE
)

write.csv(result, "SGGS_8strategies_CV_results.csv", row.names = FALSE)