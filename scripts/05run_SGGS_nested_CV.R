# ==============================================================================
# SGGS Nested Cross-Validation Pipeline
#
# Purpose:
#   Unbiased evaluation of the 8 SGGS GWAS-assisted genomic selection strategies
#   using Nested Cross-Validation (Outer: 3 repeats x 5 folds = 15 outer folds;
#   Inner: 5 folds) .
#
# ==============================================================================

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(caret)
  library(Matrix)
  library(parallel)
  library(openxlsx)
})

# ------------------------------------------------------------------------------
# 0. User Configuration
# ------------------------------------------------------------------------------
BASE_DIR <- "E:/file"
if (!dir.exists(BASE_DIR)) {
  BASE_DIR <- getwd()
}

GAPIT_FILE  <- file.path(BASE_DIR, "gapit_functions.txt")
GENO_FILE   <- file.path(BASE_DIR, "geno.file.txt")
PHENO_FILE  <- file.path(BASE_DIR, "pheno.file.txt")
MAP_FILE    <- file.path(BASE_DIR, "SNPinfor.txt")
OUT_ROOT    <- file.path(BASE_DIR, "nested_CV_results")

# Fixed GWAS & GS benchmark settings
GWAS_MODELS <- c("CMLM", "FarmCPU", "BLINK")
BEST_MODEL  <- "BLINK"
GS_MODELS   <- c("gBLUP", "sBLUP", "cBLUP", "RF", "XGBoost")
STRATEGIES  <- paste0("str", 1:8)
P_LEVELS    <- c(0.01, 0.03, 0.05, 0.07, 0.1, 0.2, 0.3, 0.4, 0.5)

# Nested CV scheme: Outer 3 repeats x 5 folds (15 outer folds), Inner 5 folds
N_OUTER_REPEATS <- 3L
N_OUTER_FOLDS   <- 5L
N_INNER_FOLDS   <- 5L
BASE_SEED       <- 2026L

# Parallel workers: fixed to 15 (1 batch for all 15 outer folds per trait)
N_WORKERS <- 15L

# Set TRUE to overwrite existing per-fold checkpoints
FORCE_RERUN <- FALSE

dir.create(OUT_ROOT, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Helper Functions (Pure, Deterministic, Fast)
# ------------------------------------------------------------------------------

# Environment used by the in-memory GAPIT.SUPER.GS patch (fixes a GAPIT 4.0 row-mismatch
# bug where train-only GD has nrow(Y) rows while GT has all taxa rows)
.sblup_env <- new.env(parent = emptyenv())
.sblup_env$full_gd <- NULL

patch_gapit_super_gs <- function() {
  fn_txt <- deparse(GAPIT.SUPER.GS)
  fn_txt <- gsub(
    "GK = cbind\\(as\\.data\\.frame\\(GT\\), as\\.data\\.frame\\(GK\\)\\)",
    "GK = cbind(as.data.frame(as.character(Y[, 1])), as.data.frame(GK))",
    fn_txt
  )
  fn_txt <- gsub(
    "GD = cbind\\(as\\.data\\.frame\\(GT\\), as\\.data\\.frame\\(GD\\)\\)",
    "GD = cbind(as.data.frame(as.character(Y[, 1])), as.data.frame(GD))",
    fn_txt
  )
  fn_txt <- gsub(
    "SUPER_GD = GD\\[, SNP\\.QTN\\]",
    "SUPER_GD = if (!is.null(.sblup_env$full_gd)) .sblup_env$full_gd[match(as.character(GT), rownames(.sblup_env$full_gd)), SNP.QTN, drop = FALSE] else GD[, SNP.QTN, drop = FALSE]",
    fn_txt
  )
  fn_txt <- gsub(
    "SUPER_GD = SUPER_GD\\[, SNPVar > 0\\]",
    "SUPER_GD = SUPER_GD[, SNPVar > 0, drop = FALSE]",
    fn_txt
  )
  fn_txt <- gsub(
    "GK = GK\\[, SNPVar > 0\\]",
    "GK = GK[, SNPVar > 0, drop = FALSE]",
    fn_txt
  )
  assign("GAPIT.SUPER.GS", eval(parse(text = paste(fn_txt, collapse = "\n"))), envir = .GlobalEnv)
}

#' Safe signed Pearson correlation preserving negative signs
safe_pearson <- function(y_pred, y_obs) {
  ok <- is.finite(y_pred) & is.finite(y_obs)
  if (sum(ok) < 2L) return(NA_real_)
  yp <- y_pred[ok]
  yo <- y_obs[ok]
  if (stats::sd(yp) == 0 || stats::sd(yo) == 0) return(NA_real_)
  as.numeric(stats::cor(yp, yo, method = "pearson"))
}

#' Stratified fold generator supporting both continuous and discrete traits (e.g. trait3)
make_stratified_multifolds <- function(y, k, times, seed) {
  set.seed(seed)
  y_strat <- if (length(unique(y)) <= 10L) as.factor(y) else as.numeric(y)
  folds <- caret::createMultiFolds(y_strat, k = k, times = times)
  names(folds) <- gsub("Fold0+([1-9])", "Fold\\1", names(folds))
  folds
}

make_stratified_inner_folds <- function(y, k, seed) {
  set.seed(seed)
  y_strat <- if (length(unique(y)) <= 10L) as.factor(y) else as.numeric(y)
  # returnTrain = TRUE returns training indices for each inner fold
  folds <- caret::createFolds(y_strat, k = k, list = TRUE, returnTrain = TRUE)
  names(folds) <- paste0("InnerFold", seq_along(folds))
  folds
}

#' Compute top-n PCs directly via prcomp (matches GAPIT.PCA output format)
compute_pca_cv <- function(X_mat, taxa, n_pc = 3L) {
  p <- ncol(X_mat)
  n <- nrow(X_mat)
  if (p == 0L || n < 3L) return(NULL)

  # Remove constant columns before prcomp
  col_vars <- apply(X_mat, 2L, stats::var)
  keep <- which(is.finite(col_vars) & col_vars > 0)
  if (length(keep) == 0L) return(NULL)

  X_use <- X_mat[, keep, drop = FALSE]
  k_pc  <- min(as.integer(n_pc), ncol(X_use), n - 1L)
  if (k_pc < 1L) return(NULL)

  pca <- stats::prcomp(X_use, center = TRUE, scale. = FALSE)
  pc_df <- as.data.frame(pca$x[, seq_len(k_pc), drop = FALSE])
  colnames(pc_df) <- paste0("PC", seq_len(k_pc))
  cbind(data.frame(Taxa = taxa, stringsAsFactors = FALSE), pc_df)
}

#' Fast VanRaden kinship matrix in GAPIT format (Taxa col + n x n matrix)
compute_vanraden_ki <- function(X_mat, taxa) {
  if (ncol(X_mat) < 2L) return(NULL)
  tryCatch({
    ki <- GAPIT.kinship.VanRaden(snps = X_mat)
    ki_df <- as.data.frame(ki)
    colnames(ki_df) <- taxa
    cbind(data.frame(Taxa = taxa, stringsAsFactors = FALSE), ki_df)
  }, error = function(e) NULL)
}

#' Drop monomorphic / collinear fixed-effect SNP columns so GAPIT LMM stays full-rank
clean_fixed_snps <- function(X_fixed, train_rows) {
  if (is.null(X_fixed) || ncol(X_fixed) == 0L) return(NULL)
  X_tr <- X_fixed[train_rows, , drop = FALSE]

  # 1. Remove zero-variance columns in training set
  v <- apply(X_tr, 2L, stats::var)
  keep <- which(is.finite(v) & v > 1e-12)
  if (length(keep) == 0L) return(NULL)
  X_fixed <- X_fixed[, keep, drop = FALSE]
  X_tr    <- X_tr[, keep, drop = FALSE]

  # 2. Remove exact linearly dependent columns using QR with pivoting
  if (ncol(X_tr) > 1L) {
    # Include intercept column so collinearity with intercept is also detected
    qr_obj <- qr(cbind(1, X_tr))
    rk <- qr_obj$rank
    if (rk <= 1L) return(NULL)
    piv <- qr_obj$pivot[seq_len(rk)]
    # Exclude column 1 (the synthetic intercept) and shift indices back by 1
    kept_cols <- sort(piv[piv > 1L] - 1L)
    if (length(kept_cols) == 0L) return(NULL)
    X_fixed <- X_fixed[, kept_cols, drop = FALSE]
  }
  X_fixed
}

#' Run 3-model GWAS (CMLM, FarmCPU, BLINK) strictly on train_dat, entirely in memory
run_fold_gwas <- function(train_dat, GD_df, GM_df, CV_pca_full, KI_full,
                          gwas_models = c("CMLM", "FarmCPU", "BLINK"),
                          best_model  = "BLINK") {
  gwas_list <- vector("list", length(gwas_models))
  names(gwas_list) <- gwas_models

  for (m in gwas_models) {
    res <- NULL
    suppressWarnings(suppressMessages(utils::capture.output({
      res <- tryCatch({
        GAPIT(
          Y                 = train_dat,
          GD                = GD_df,
          GM                = GM_df,
          CV                = CV_pca_full,
          KI                = if (m == "CMLM") KI_full else NULL,
          PCA.total         = 0,
          model             = m,
          Multiple_analysis = FALSE,
          Random.model      = FALSE,
          Phenotype.View    = FALSE,
          Geno.View.output  = FALSE,
          PCA.View.output   = FALSE,
          file.output       = FALSE
        )
      }, error = function(e) NULL)
    })))

    if (is.null(res) || is.null(res$GWAS) || nrow(res$GWAS) == 0L) {
      stop("GAPIT GWAS failed for model: ", m)
    }
    gwas_dt <- as.data.frame(res$GWAS[, c("SNP", "P.value")])
    gwas_dt$SNP     <- as.character(gwas_dt$SNP)
    gwas_dt$P.value <- as.numeric(gwas_dt$P.value)
    gwas_dt$P.value[is.na(gwas_dt$P.value)] <- 1.0
    gwas_list[[m]] <- gwas_dt
  }

  best_gwas <- gwas_list[[best_model]]

  # Lead SNP from best_model (Strategies 3 & 4)
  lead_snp_best <- best_gwas$SNP[which.min(best_gwas$P.value)]

  # Multi-model Top-1 union (Strategies 5 & 6) and Top-5 union (Strategies 7 & 8)
  u_top1 <- character()
  u_top5 <- character()
  for (m in gwas_models) {
    gd_m <- gwas_list[[m]]
    ord  <- order(gd_m$P.value, gd_m$SNP)
    u_top1 <- c(u_top1, gd_m$SNP[ord[1L]])
    u_top5 <- c(u_top5, gd_m$SNP[ord[seq_len(min(5L, length(ord)))]])
  }

  list(
    best_p_table  = best_gwas,
    lead_snp_best = unique(lead_snp_best),
    u_top1_snps   = unique(u_top1),
    u_top5_snps   = unique(u_top5)
  )
}

#' Build cached background artifacts (GD_df, GM_df, PCA, VanRaden KI) for a SNP subset
build_bg_bundle <- function(snp_idx, GD_mat, GM_df, taxa) {
  if (length(snp_idx) == 0L) return(NULL)
  X_bg    <- GD_mat[, snp_idx, drop = FALSE]
  gd_bg   <- cbind(data.frame(Taxa = taxa, stringsAsFactors = FALSE), as.data.frame(X_bg, check.names = FALSE))
  gm_bg   <- GM_df[snp_idx, , drop = FALSE]
  pca_bg  <- compute_pca_cv(X_bg, taxa, n_pc = 3L)
  ki_bg   <- compute_vanraden_ki(X_bg, taxa)
  list(
    snp_idx = snp_idx,
    X_bg    = X_bg,
    gd_bg   = gd_bg,
    gm_bg   = gm_bg,
    pca_bg  = pca_bg,
    ki_bg   = ki_bg
  )
}

#' Fit one GS model (gBLUP, sBLUP, cBLUP, RF, XGBoost) and return signed Pearson r
run_gs_model_fast <- function(model,
                              train_dat,
                              test_dat,
                              train_rows,
                              test_rows,
                              bg_bundle,
                              fixed_idx = NULL,
                              GD_mat    = NULL,
                              taxa      = NULL,
                              ml_seed   = 123L) {
  if (is.null(bg_bundle) || length(bg_bundle$snp_idx) == 0L) return(NA_real_)

  # --------------------------------------------------------------------------
  # Branch A: GAPIT Linear Mixed Models (gBLUP, sBLUP, cBLUP)
  # --------------------------------------------------------------------------
  if (model %in% c("gBLUP", "sBLUP", "cBLUP")) {
    # Assemble CV = [PCA_bg (3 PCs), cleaned fixed-effect SNPs (if any)]
    cv_df <- bg_bundle$pca_bg
    if (!is.null(fixed_idx) && length(fixed_idx) > 0L) {
      X_fix <- clean_fixed_snps(GD_mat[, fixed_idx, drop = FALSE], train_rows)
      if (!is.null(X_fix)) {
        fix_df <- as.data.frame(X_fix, check.names = FALSE)
        colnames(fix_df) <- paste0("FIX_", seq_len(ncol(fix_df)))
        if (is.null(cv_df)) {
          cv_df <- cbind(data.frame(Taxa = taxa, stringsAsFactors = FALSE), fix_df)
        } else {
          cv_df <- cbind(cv_df, fix_df)
        }
      }
    }

    # For gBLUP and cBLUP, reuse precomputed VanRaden kinship; sBLUP builds its own SUPER kinship
    use_ki <- if (model %in% c("gBLUP", "cBLUP")) bg_bundle$ki_bg else NULL
    if (model == "sBLUP") {
      .sblup_env$full_gd <- bg_bundle$X_bg
      on.exit({ .sblup_env$full_gd <- NULL }, add = TRUE)
    }

    # If fewer than 2 SNPs, sBLUP/cBLUP/gBLUP may fail; catch cleanly
    pred_r <- NA_real_
    suppressWarnings(suppressMessages(utils::capture.output({
      fit <- tryCatch({
        GAPIT(
          Y                 = train_dat,
          GD                = bg_bundle$gd_bg,
          GM                = bg_bundle$gm_bg,
          KI                = use_ki,
          CV                = cv_df,
          PCA.total         = 0,
          model             = model,
          SNP.test          = FALSE,
          Multiple_analysis = FALSE,
          Random.model      = FALSE,
          Phenotype.View    = FALSE,
          Geno.View.output  = FALSE,
          PCA.View.output   = FALSE,
          file.output       = FALSE
        )
      }, error = function(e) NULL)

      if (!is.null(fit) && !is.null(fit$Pred) && nrow(fit$Pred) > 0L) {
        pred_df <- fit$Pred
        # GAPIT Pred columns: Col 1 = Taxa, Col 8 = Prediction (consistent with 02run_SGGS_pipeline.R)
        pred_col <- if ("Prediction" %in% colnames(pred_df)) "Prediction" else 8L
        m_idx <- match(test_dat[, 1], as.character(pred_df[, 1]))
        y_pred <- as.numeric(pred_df[m_idx, pred_col])
        y_obs  <- as.numeric(test_dat[, 2])
        pred_r <- safe_pearson(y_pred, y_obs)
      }
    })))
    return(pred_r)
  }

  # --------------------------------------------------------------------------
  # Branch B: Machine-Learning Models (RF via ranger / randomForest, XGBoost)
  # --------------------------------------------------------------------------
  if (!is.null(fixed_idx) && length(fixed_idx) > 0L) {
    feat_idx <- c(fixed_idx, setdiff(bg_bundle$snp_idx, fixed_idx))
  } else {
    feat_idx <- bg_bundle$snp_idx
  }

  x_train <- GD_mat[train_rows, feat_idx, drop = FALSE]
  y_train <- as.numeric(train_dat[, 2])
  x_test  <- GD_mat[test_rows,  feat_idx, drop = FALSE]
  y_test  <- as.numeric(test_dat[, 2])

  colnames(x_train) <- colnames(x_test) <- paste0("F", seq_len(ncol(x_train)))

  keep_tr <- is.finite(y_train)
  keep_te <- is.finite(y_test)
  x_train <- x_train[keep_tr, , drop = FALSE]
  y_train <- y_train[keep_tr]
  x_test  <- x_test[keep_te, , drop = FALSE]
  y_test  <- y_test[keep_te]

  if (nrow(x_train) < 5L || nrow(x_test) < 2L || stats::sd(y_train) == 0) {
    return(NA_real_)
  }

  if (toupper(model) == "RF") {
    pred_r <- tryCatch({
      if (requireNamespace("ranger", quietly = TRUE)) {
        rf_fit <- ranger::ranger(
          x           = x_train,
          y           = y_train,
          num.trees   = 500L,
          num.threads = 1L,
          seed        = ml_seed,
          verbose     = FALSE
        )
        y_pred <- as.numeric(stats::predict(rf_fit, data = x_test)$predictions)
      } else if (requireNamespace("randomForest", quietly = TRUE)) {
        set.seed(ml_seed)
        rf_fit <- randomForest::randomForest(x = x_train, y = y_train, ntree = 500L)
        y_pred <- as.numeric(stats::predict(rf_fit, newdata = x_test))
      } else {
        stop("Package 'ranger' or 'randomForest' is required for RF.")
      }
      safe_pearson(y_pred, y_test)
    }, error = function(e) NA_real_)
    return(pred_r)
  }

  if (toupper(model) == "XGBOOST") {
    pred_r <- tryCatch({
      if (!requireNamespace("xgboost", quietly = TRUE)) {
        stop("Package 'xgboost' is required for XGBoost.")
      }
      set.seed(ml_seed)
      dtrain <- xgboost::xgb.DMatrix(data = x_train, label = y_train)
      dtest  <- xgboost::xgb.DMatrix(data = x_test)
      xgb_fit <- xgboost::xgb.train(
        params = list(
          objective        = "reg:squarederror",
          eval_metric      = "rmse",
          eta              = 0.05,
          max_depth        = 6L,
          subsample        = 0.8,
          colsample_bytree = 0.8,
          nthread          = 1L
        ),
        data    = dtrain,
        nrounds = 200L,
        verbose = 0L
      )
      y_pred <- as.numeric(stats::predict(xgb_fit, dtest))
      safe_pearson(y_pred, y_test)
    }, error = function(e) NA_real_)
    return(pred_r)
  }

  stop("Unsupported GS model: ", model)
}

#' Map strategy name (str1..str8) to background type & fixed-effect SNP index set
get_strategy_spec <- function(strategy, fixed_sets) {
  switch(
    strategy,
    str1 = list(bg = "random", fixed = NULL),
    str2 = list(bg = "pval",   fixed = NULL),
    str3 = list(bg = "random", fixed = fixed_sets$lead_best),
    str4 = list(bg = "pval",   fixed = fixed_sets$lead_best),
    str5 = list(bg = "random", fixed = fixed_sets$u_top1),
    str6 = list(bg = "pval",   fixed = fixed_sets$u_top1),
    str7 = list(bg = "random", fixed = fixed_sets$u_top5),
    str8 = list(bg = "pval",   fixed = fixed_sets$u_top5),
    stop("Unknown strategy: ", strategy)
  )
}

#' Select best candidate row deterministically from an aggregated inner-CV table
pick_best_candidate <- function(df_agg, min_valid_folds = 3L) {
  cand <- df_agg[df_agg$inner_n_valid >= min_valid_folds & is.finite(df_agg$inner_mean_r), , drop = FALSE]
  if (nrow(cand) == 0L) {
    cand <- df_agg[is.finite(df_agg$inner_mean_r), , drop = FALSE]
  }
  if (nrow(cand) == 0L) return(df_agg[1L, , drop = FALSE])

  # Tie-breaking: highest inner_mean_r -> lowest inner_sd_r -> smallest p_level -> strategy order
  sd_tie <- ifelse(is.finite(cand$inner_sd_r), cand$inner_sd_r, Inf)
  ord <- order(-cand$inner_mean_r, sd_tie, cand$p_level, cand$strategy, cand$model)
  cand[ord[1L], , drop = FALSE]
}

# ------------------------------------------------------------------------------
# 2. Core Worker Function: Execute One Complete Outer Fold (Inner CV + Outer Test)
# ------------------------------------------------------------------------------
run_one_outer_fold <- function(task_item,
                               trait_name,
                               myY,
                               GD_df,
                               GD_mat,
                               GM_df,
                               CV_pca_full,
                               KI_full,
                               taxa_all,
                               snp_to_col,
                               gwas_models,
                               best_model,
                               gs_models,
                               strategies,
                               p_levels,
                               n_inner_folds,
                               ckpt_dir,
                               force_rerun = FALSE) {
  outer_rep  <- task_item$outer_rep
  outer_fold <- task_item$outer_fold
  outer_id   <- sprintf("R%d_F%d", outer_rep, outer_fold)
  ckpt_file  <- file.path(ckpt_dir, paste0("outer_", outer_id, ".rds"))

  if (!force_rerun && file.exists(ckpt_file)) {
    return(readRDS(ckpt_file))
  }

  t0 <- proc.time()[["elapsed"]]

  outer_train_idx <- task_item$train_idx
  outer_test_idx  <- task_item$test_idx
  outer_train_dat <- myY[outer_train_idx, , drop = FALSE]
  outer_test_dat  <- myY[outer_test_idx,  , drop = FALSE]
  outer_train_rows <- match(outer_train_dat$Taxa, taxa_all)
  outer_test_rows  <- match(outer_test_dat$Taxa,  taxa_all)

  n_snps_total <- ncol(GD_mat)

  # ============================================================================
  # STAGE 1: INNER 5-FOLD CV (Strictly inside outer_train_dat)
  # ============================================================================
  inner_splits <- make_stratified_inner_folds(
    y    = outer_train_dat[, 2],
    k    = n_inner_folds,
    seed = task_item$seed + 100L
  )

  max_inner_rows <- n_inner_folds * length(p_levels) * length(strategies) * length(gs_models)
  inner_rows_list <- vector("list", max_inner_rows)
  idx_in <- 0L

  for (inf in seq_len(n_inner_folds)) {
    in_tr_local <- inner_splits[[inf]]
    in_te_local <- setdiff(seq_len(nrow(outer_train_dat)), in_tr_local)

    in_tr_dat  <- outer_train_dat[in_tr_local, , drop = FALSE]
    in_te_dat  <- outer_train_dat[in_te_local, , drop = FALSE]
    in_tr_rows <- match(in_tr_dat$Taxa, taxa_all)
    in_te_rows <- match(in_te_dat$Taxa, taxa_all)

    # 1A. Training-only 3-model GWAS on inner training fold
    gwas_in <- run_fold_gwas(
      train_dat   = in_tr_dat,
      GD_df       = GD_df,
      GM_df       = GM_df,
      CV_pca_full = CV_pca_full,
      KI_full     = KI_full,
      gwas_models = gwas_models,
      best_model  = best_model
    )

    fixed_sets_in <- list(
      lead_best = unname(snp_to_col[gwas_in$lead_snp_best]),
      u_top1    = unname(snp_to_col[gwas_in$u_top1_snps]),
      u_top5    = unname(snp_to_col[gwas_in$u_top5_snps])
    )
    fixed_sets_in <- lapply(fixed_sets_in, function(v) v[!is.na(v)])

    p_tab <- gwas_in$best_p_table

    # 1B. Loop over P-value thresholds: build random & pval backgrounds ONCE per threshold
    for (pl in seq_along(p_levels)) {
      thresh <- p_levels[pl]
      sel_snps_p <- if (thresh >= 1) p_tab$SNP else p_tab$SNP[p_tab$P.value < thresh]
      sel_idx_p  <- unname(snp_to_col[sel_snps_p])
      sel_idx_p  <- sel_idx_p[!is.na(sel_idx_p)]
      num_sel    <- length(sel_idx_p)

      if (num_sel == 0L) {
        for (model in gs_models) {
          for (st in strategies) {
            idx_in <- idx_in + 1L
            inner_rows_list[[idx_in]] <- data.frame(
              trait        = trait_name,
              outer_repeat = outer_rep,
              outer_fold   = outer_fold,
              inner_fold   = inf,
              model        = model,
              strategy     = st,
              p_level      = thresh,
              n_snps       = 0L,
              r            = NA_real_,
              stringsAsFactors = FALSE
            )
          }
        }
        next
      }

      # Deterministic size-matched random control SNP set
      set.seed(task_item$seed + inf * 1000L + pl * 17L)
      sel_idx_r <- sort(sample.int(n_snps_total, size = num_sel, replace = FALSE))

      bg_pval <- build_bg_bundle(sel_idx_p, GD_mat, GM_df, taxa_all)
      bg_rand <- build_bg_bundle(sel_idx_r, GD_mat, GM_df, taxa_all)

      for (model in gs_models) {
        for (st in strategies) {
          spec <- get_strategy_spec(st, fixed_sets_in)
          bg_use <- if (spec$bg == "pval") bg_pval else bg_rand

          r_val <- run_gs_model_fast(
            model      = model,
            train_dat  = in_tr_dat,
            test_dat   = in_te_dat,
            train_rows = in_tr_rows,
            test_rows  = in_te_rows,
            bg_bundle  = bg_use,
            fixed_idx  = spec$fixed,
            GD_mat     = GD_mat,
            taxa       = taxa_all,
            ml_seed    = task_item$seed + inf * 100L + pl
          )

          idx_in <- idx_in + 1L
          inner_rows_list[[idx_in]] <- data.frame(
            trait        = trait_name,
            outer_repeat = outer_rep,
            outer_fold   = outer_fold,
            inner_fold   = inf,
            model        = model,
            strategy     = st,
            p_level      = thresh,
            n_snps       = num_sel,
            r            = r_val,
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }

  inner_df <- rbindlist(inner_rows_list[seq_len(idx_in)])
  inner_df <- as.data.frame(inner_df)

  # ============================================================================
  # STAGE 2: INNER-CV MODEL / STRATEGY / P-VALUE SELECTION (Granularities A, B, C)
  # ============================================================================
  inner_agg <- inner_df %>%
    group_by(model, strategy, p_level) %>%
    summarise(
      inner_mean_r    = if (all(is.na(r))) NA_real_ else mean(r, na.rm = TRUE),
      inner_sd_r      = if (sum(!is.na(r)) < 2L) NA_real_ else stats::sd(r, na.rm = TRUE),
      inner_n_valid   = sum(!is.na(r)),
      inner_mean_snps = mean(n_snps, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    as.data.frame()

  min_valid <- ceiling(n_inner_folds / 2)

  # Granularity A: Single Global Best across all (model x strategy x p_level)
  sel_A <- pick_best_candidate(inner_agg, min_valid_folds = min_valid)

  # Granularity B: Best (strategy x p_level) per GS model
  sel_B_list <- lapply(gs_models, function(m) {
    sub_df <- inner_agg[inner_agg$model == m, , drop = FALSE]
    pick_best_candidate(sub_df, min_valid_folds = min_valid)
  })
  sel_B <- do.call(rbind, sel_B_list)

  # Granularity C: Best p_level per (GS model x strategy)
  sel_C_list <- list()
  c_i <- 0L
  for (m in gs_models) {
    for (st in strategies) {
      c_i <- c_i + 1L
      sub_df <- inner_agg[inner_agg$model == m & inner_agg$strategy == st, , drop = FALSE]
      sel_C_list[[c_i]] <- pick_best_candidate(sub_df, min_valid_folds = min_valid)
    }
  }
  sel_C <- do.call(rbind, sel_C_list)

  # Deduplicate selected configs across A, B, C so each unique (model, strategy, p_level)
  # is fit on Outer_Train ONLY ONCE!
  unique_configs <- unique(rbind(
    sel_A[, c("model", "strategy", "p_level")],
    sel_B[, c("model", "strategy", "p_level")],
    sel_C[, c("model", "strategy", "p_level")]
  ))

  # ============================================================================
  # STAGE 3: OUTER EVALUATION (GWAS on full Outer_Train -> Evaluate on Outer_Test)
  # ============================================================================
  gwas_out <- run_fold_gwas(
    train_dat   = outer_train_dat,
    GD_df       = GD_df,
    GM_df       = GM_df,
    CV_pca_full = CV_pca_full,
    KI_full     = KI_full,
    gwas_models = gwas_models,
    best_model  = best_model
  )

  fixed_sets_out <- list(
    lead_best = unname(snp_to_col[gwas_out$lead_snp_best]),
    u_top1    = unname(snp_to_col[gwas_out$u_top1_snps]),
    u_top5    = unname(snp_to_col[gwas_out$u_top5_snps])
  )
  fixed_sets_out <- lapply(fixed_sets_out, function(v) v[!is.na(v)])

  p_tab_out <- gwas_out$best_p_table

  # Pre-build outer background bundles only for the P-levels actually selected
  needed_p <- sort(unique(unique_configs$p_level))
  outer_bg_cache <- list()

  for (thresh in needed_p) {
    key <- as.character(thresh)
    sel_snps_p <- if (thresh >= 1) p_tab_out$SNP else p_tab_out$SNP[p_tab_out$P.value < thresh]
    sel_idx_p  <- unname(snp_to_col[sel_snps_p])
    sel_idx_p  <- sel_idx_p[!is.na(sel_idx_p)]
    num_sel    <- length(sel_idx_p)

    if (num_sel == 0L) {
      outer_bg_cache[[key]] <- list(n_snps = 0L, pval = NULL, random = NULL)
    } else {
      set.seed(task_item$seed + 90000L + match(thresh, p_levels) * 31L)
      sel_idx_r <- sort(sample.int(n_snps_total, size = num_sel, replace = FALSE))
      outer_bg_cache[[key]] <- list(
        n_snps = num_sel,
        pval   = build_bg_bundle(sel_idx_p, GD_mat, GM_df, taxa_all),
        random = build_bg_bundle(sel_idx_r, GD_mat, GM_df, taxa_all)
      )
    }
  }

  # Fit each unique selected configuration on Outer_Train -> Outer_Test
  unique_configs$outer_r      <- NA_real_
  unique_configs$outer_n_snps <- NA_integer_

  for (u in seq_len(nrow(unique_configs))) {
    m   <- unique_configs$model[u]
    st  <- unique_configs$strategy[u]
    plv <- unique_configs$p_level[u]
    key <- as.character(plv)

    spec    <- get_strategy_spec(st, fixed_sets_out)
    bg_item <- outer_bg_cache[[key]]
    bg_use  <- if (spec$bg == "pval") bg_item$pval else bg_item$random

    unique_configs$outer_n_snps[u] <- bg_item$n_snps
    unique_configs$outer_r[u] <- run_gs_model_fast(
      model      = m,
      train_dat  = outer_train_dat,
      test_dat   = outer_test_dat,
      train_rows = outer_train_rows,
      test_rows  = outer_test_rows,
      bg_bundle  = bg_use,
      fixed_idx  = spec$fixed,
      GD_mat     = GD_mat,
      taxa       = taxa_all,
      ml_seed    = task_item$seed + 50000L + u
    )
  }

  # Attach outer_r and outer_n_snps back to A, B, and C
  attach_outer <- function(sel_df) {
    merged <- merge(
      sel_df,
      unique_configs,
      by = c("model", "strategy", "p_level"),
      all.x = TRUE,
      sort = FALSE
    )
    merged$trait        <- trait_name
    merged$outer_repeat <- outer_rep
    merged$outer_fold   <- outer_fold
    merged[, c("trait", "outer_repeat", "outer_fold", "model", "strategy", "p_level",
               "inner_mean_r", "inner_sd_r", "inner_n_valid", "inner_mean_snps",
               "outer_n_snps", "outer_r")]
  }

  outer_A <- attach_outer(sel_A)
  outer_B <- attach_outer(sel_B)
  outer_C <- attach_outer(sel_C)

  # ============================================================================
  # STAGE 4: WHOLE-GENOME BASELINE (All 44,474 SNPs, No GWAS, Same Outer Fold)
  # ============================================================================
  full_bg_bundle <- list(
    snp_idx = seq_len(n_snps_total),
    X_bg    = GD_mat,
    gd_bg   = GD_df,
    gm_bg   = GM_df,
    pca_bg  = CV_pca_full,
    ki_bg   = KI_full
  )

  base_rows <- vector("list", length(gs_models))
  for (bi in seq_along(gs_models)) {
    m <- gs_models[bi]
    r_base <- run_gs_model_fast(
      model      = m,
      train_dat  = outer_train_dat,
      test_dat   = outer_test_dat,
      train_rows = outer_train_rows,
      test_rows  = outer_test_rows,
      bg_bundle  = full_bg_bundle,
      fixed_idx  = NULL,
      GD_mat     = GD_mat,
      taxa       = taxa_all,
      ml_seed    = task_item$seed + 70000L + bi
    )
    base_rows[[bi]] <- data.frame(
      trait        = trait_name,
      outer_repeat = outer_rep,
      outer_fold   = outer_fold,
      model        = m,
      strategy     = "Baseline_AllSNPs",
      p_level      = 1.0,
      outer_n_snps = n_snps_total,
      outer_r      = r_base,
      stringsAsFactors = FALSE
    )
  }
  outer_baseline <- do.call(rbind, base_rows)

  elapsed <- round(proc.time()[["elapsed"]] - t0, 1)

  out_obj <- list(
    outer_id       = outer_id,
    elapsed_sec    = elapsed,
    inner_df       = inner_df,
    outer_A        = outer_A,
    outer_B        = outer_B,
    outer_C        = outer_C,
    outer_baseline = outer_baseline
  )

  saveRDS(out_obj, ckpt_file)
  gc(FALSE)
  out_obj
}

# ------------------------------------------------------------------------------
# 3. Summary & Export Utilities (Per-Trait & Combined)
# ------------------------------------------------------------------------------
safe_paired_tests <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  n_ok <- sum(ok)
  if (n_ok < 3L) {
    return(list(n_pairs = n_ok, delta_mean = NA_real_, p_ttest = NA_real_, p_wilcox = NA_real_))
  }
  diff_xy <- x[ok] - y[ok]
  p_t <- tryCatch(stats::t.test(x[ok], y[ok], paired = TRUE)$p.value, error = function(e) NA_real_)
  p_w <- tryCatch(suppressWarnings(stats::wilcox.test(x[ok], y[ok], paired = TRUE)$p.value), error = function(e) NA_real_)
  list(n_pairs = n_ok, delta_mean = mean(diff_xy), p_ttest = p_t, p_wilcox = p_w)
}

summarize_and_save_trait <- function(trait_name, fold_results, trait_out_dir) {
  dir.create(trait_out_dir, recursive = TRUE, showWarnings = FALSE)

  inner_all <- as.data.frame(rbindlist(lapply(fold_results, `[[`, "inner_df")))
  outer_A   <- as.data.frame(rbindlist(lapply(fold_results, `[[`, "outer_A")))
  outer_B   <- as.data.frame(rbindlist(lapply(fold_results, `[[`, "outer_B")))
  outer_C   <- as.data.frame(rbindlist(lapply(fold_results, `[[`, "outer_C")))
  outer_BL  <- as.data.frame(rbindlist(lapply(fold_results, `[[`, "outer_baseline")))

  # Save raw CSVs
  fwrite(inner_all, file.path(trait_out_dir, paste0(trait_name, "_inner_cv_all.csv")))
  fwrite(outer_A,   file.path(trait_out_dir, paste0(trait_name, "_outer_A_global_best.csv")))
  fwrite(outer_B,   file.path(trait_out_dir, paste0(trait_name, "_outer_B_per_model_best.csv")))
  fwrite(outer_C,   file.path(trait_out_dir, paste0(trait_name, "_outer_C_per_model_strategy_best.csv")))
  fwrite(outer_BL,  file.path(trait_out_dir, paste0(trait_name, "_outer_baseline_all_SNPs.csv")))

  # --- Summary A: Global Best SGGS ---
  best_bl_model_df <- outer_BL %>%
    group_by(model) %>%
    summarise(mean_r = mean(outer_r, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(mean_r))
  best_bl_model <- best_bl_model_df$model[1L]
  bl_best_folds <- outer_BL[outer_BL$model == best_bl_model, ]
  paired_A <- merge(
    outer_A[, c("outer_repeat", "outer_fold", "outer_r")],
    bl_best_folds[, c("outer_repeat", "outer_fold", "outer_r")],
    by = c("outer_repeat", "outer_fold"),
    suffixes = c("_sggs", "_base")
  )
  tst_A <- safe_paired_tests(paired_A$outer_r_sggs, paired_A$outer_r_base)

  sum_A <- data.frame(
    trait                  = trait_name,
    n_outer_folds          = nrow(outer_A),
    n_valid                = sum(is.finite(outer_A$outer_r)),
    outer_mean_r           = mean(outer_A$outer_r, na.rm = TRUE),
    outer_sd_r             = stats::sd(outer_A$outer_r, na.rm = TRUE),
    outer_median_r         = stats::median(outer_A$outer_r, na.rm = TRUE),
    inner_mean_r           = mean(outer_A$inner_mean_r, na.rm = TRUE),
    optimism_gap_inner_out = mean(outer_A$inner_mean_r - outer_A$outer_r, na.rm = TRUE),
    mean_outer_snps        = mean(outer_A$outer_n_snps, na.rm = TRUE),
    best_baseline_model    = best_bl_model,
    best_baseline_mean_r   = mean(bl_best_folds$outer_r, na.rm = TRUE),
    delta_vs_best_baseline = tst_A$delta_mean,
    paired_ttest_p         = tst_A$p_ttest,
    paired_wilcox_p        = tst_A$p_wilcox,
    stringsAsFactors       = FALSE
  )

  freq_A <- outer_A %>%
    group_by(model, strategy, p_level) %>%
    summarise(
      selected_count = n(),
      selected_pct   = round(100 * n() / nrow(outer_A), 1),
      mean_outer_r   = mean(outer_r, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(desc(selected_count), desc(mean_outer_r)) %>%
    as.data.frame()

  # --- Summary B: Per GS Model Best (paired vs same-model Whole-Genome Baseline) ---
  sum_B_list <- lapply(GS_MODELS, function(m) {
    sub_b  <- outer_B[outer_B$model == m, ]
    sub_bl <- outer_BL[outer_BL$model == m, ]
    pm <- merge(
      sub_b[, c("outer_repeat", "outer_fold", "outer_r")],
      sub_bl[, c("outer_repeat", "outer_fold", "outer_r")],
      by = c("outer_repeat", "outer_fold"),
      suffixes = c("_sggs", "_base")
    )
    tst <- safe_paired_tests(pm$outer_r_sggs, pm$outer_r_base)
    data.frame(
      trait                  = trait_name,
      model                  = m,
      n_valid                = sum(is.finite(sub_b$outer_r)),
      sggs_outer_mean_r      = mean(sub_b$outer_r, na.rm = TRUE),
      sggs_outer_sd_r        = stats::sd(sub_b$outer_r, na.rm = TRUE),
      sggs_outer_median_r    = stats::median(sub_b$outer_r, na.rm = TRUE),
      sggs_inner_mean_r      = mean(sub_b$inner_mean_r, na.rm = TRUE),
      baseline_outer_mean_r  = mean(sub_bl$outer_r, na.rm = TRUE),
      baseline_outer_sd_r    = stats::sd(sub_bl$outer_r, na.rm = TRUE),
      delta_r_sggs_minus_bl  = tst$delta_mean,
      paired_ttest_p         = tst$p_ttest,
      paired_wilcox_p        = tst$p_wilcox,
      mean_outer_snps        = mean(sub_b$outer_n_snps, na.rm = TRUE),
      stringsAsFactors       = FALSE
    )
  })
  sum_B <- do.call(rbind, sum_B_list)

  freq_B <- outer_B %>%
    group_by(model, strategy, p_level) %>%
    summarise(
      selected_count = n(),
      mean_outer_r   = mean(outer_r, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(model, desc(selected_count), desc(mean_outer_r)) %>%
    as.data.frame()

  # --- Summary C: Per GS Model x Strategy Best P-value ---
  sum_C <- outer_C %>%
    group_by(trait, model, strategy) %>%
    summarise(
      n_valid          = sum(is.finite(outer_r)),
      outer_mean_r     = mean(outer_r, na.rm = TRUE),
      outer_sd_r       = stats::sd(outer_r, na.rm = TRUE),
      outer_median_r   = stats::median(outer_r, na.rm = TRUE),
      inner_mean_r     = mean(inner_mean_r, na.rm = TRUE),
      mean_outer_snps  = mean(outer_n_snps, na.rm = TRUE),
      mode_p_level     = as.numeric(names(sort(table(p_level), decreasing = TRUE))[1L]),
      median_p_level   = stats::median(p_level, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    as.data.frame()

  # --- Summary Baseline ---
  sum_BL <- outer_BL %>%
    group_by(trait, model) %>%
    summarise(
      n_valid        = sum(is.finite(outer_r)),
      outer_mean_r   = mean(outer_r, na.rm = TRUE),
      outer_sd_r     = stats::sd(outer_r, na.rm = TRUE),
      outer_median_r = stats::median(outer_r, na.rm = TRUE),
      n_snps         = first(outer_n_snps),
      .groups = "drop"
    ) %>%
    as.data.frame()

  # Save summary CSVs + formatted Excel workbook
  fwrite(sum_A,  file.path(trait_out_dir, paste0(trait_name, "_summary_A_global.csv")))
  fwrite(sum_B,  file.path(trait_out_dir, paste0(trait_name, "_summary_B_per_model.csv")))
  fwrite(sum_C,  file.path(trait_out_dir, paste0(trait_name, "_summary_C_per_model_strategy.csv")))
  fwrite(sum_BL, file.path(trait_out_dir, paste0(trait_name, "_summary_baseline.csv")))

  wb <- openxlsx::createWorkbook()
  sheets <- list(
    Summary_A_Global          = sum_A,
    Summary_B_PerModel        = sum_B,
    Summary_C_ModelStrategy   = sum_C,
    Summary_Baseline          = sum_BL,
    Selection_Freq_A          = freq_A,
    Selection_Freq_B          = freq_B
  )
  for (sn in names(sheets)) {
    openxlsx::addWorksheet(wb, sn)
    openxlsx::writeData(wb, sn, sheets[[sn]])
    openxlsx::setColWidths(wb, sn, cols = seq_len(ncol(sheets[[sn]])), widths = "auto")
  }
  openxlsx::saveWorkbook(
    wb,
    file.path(trait_out_dir, paste0(trait_name, "_Nested_CV_Summary.xlsx")),
    overwrite = TRUE
  )

  list(
    sum_A  = sum_A,
    sum_B  = sum_B,
    sum_C  = sum_C,
    sum_BL = sum_BL,
    freq_A = cbind(trait = trait_name, freq_A),
    freq_B = cbind(trait = trait_name, freq_B)
  )
}

# ------------------------------------------------------------------------------
# 4. Main Execution Pipeline
# ------------------------------------------------------------------------------
main <- function() {
  t_total <- proc.time()[["elapsed"]]
  message("====================================================================")
  message("SGGS Nested Cross-Validation (Catalpa bungei / 楸树)")
  message("Outer CV: ", N_OUTER_REPEATS, " repeats x ", N_OUTER_FOLDS, " folds (",
          N_OUTER_REPEATS * N_OUTER_FOLDS, " outer folds) | Inner CV: ", N_INNER_FOLDS, " folds")
  message("GWAS models: ", paste(GWAS_MODELS, collapse = ", "), " | Best model: ", BEST_MODEL)
  message("GS models:   ", paste(GS_MODELS, collapse = ", "))
  message("Parallel workers: ", N_WORKERS)
  message("====================================================================")

  # Load GAPIT functions in main process (needed for VanRaden KI)
  if (!file.exists(GAPIT_FILE)) stop("GAPIT function file not found: ", GAPIT_FILE)
  suppressWarnings(suppressMessages(utils::capture.output(source(GAPIT_FILE))))
  patch_gapit_super_gs()

  # Load genotype, phenotype, and map ONCE
  message("[", format(Sys.time(), "%H:%M:%S"), "] Loading genotype, phenotype, and SNP map...")
  GD_dt <- fread(GENO_FILE, header = TRUE, data.table = FALSE)
  GM_df <- as.data.frame(fread(MAP_FILE, header = TRUE, data.table = FALSE))
  Y_all <- as.data.frame(fread(PHENO_FILE, header = TRUE, data.table = FALSE))

  colnames(GD_dt)[1] <- "Taxa"
  colnames(Y_all)[1] <- "Taxa"
  GD_dt$Taxa <- as.character(GD_dt$Taxa)
  Y_all$Taxa <- as.character(Y_all$Taxa)
  GM_df[, 1] <- as.character(GM_df[, 1])

  # Align GM order strictly to GD columns
  snp_names <- colnames(GD_dt)[-1]
  gm_match  <- match(snp_names, GM_df[, 1])
  if (any(is.na(gm_match))) {
    stop("Some SNPs in geno.file.txt are missing from SNPinfor.txt!")
  }
  GM_df <- GM_df[gm_match, , drop = FALSE]
  rownames(GM_df) <- NULL

  taxa_all   <- GD_dt$Taxa
  GD_mat     <- as.matrix(GD_dt[, -1, drop = FALSE])
  storage.mode(GD_mat) <- "numeric"
  rownames(GD_mat) <- taxa_all
  snp_to_col <- setNames(seq_along(snp_names), snp_names)

  # Precompute full-genotype PCA (3 PCs) and VanRaden Kinship ONCE across all traits & folds
  message("[", format(Sys.time(), "%H:%M:%S"), "] Precomputing full-genotype 3-PC PCA & VanRaden Kinship (",
          nrow(GD_mat), " taxa x ", ncol(GD_mat), " SNPs)...")
  CV_pca_full <- compute_pca_cv(GD_mat, taxa_all, n_pc = 3L)
  KI_full     <- compute_vanraden_ki(GD_mat, taxa_all)

  trait_names <- colnames(Y_all)[-1]
  message("[", format(Sys.time(), "%H:%M:%S"), "] Traits to evaluate (", length(trait_names), "): ",
          paste(trait_names, collapse = ", "))

  # Spin up PSOCK worker cluster ONCE and reuse across all 3 traits
  cl <- NULL
  if (N_WORKERS > 1L) {
    message("[", format(Sys.time(), "%H:%M:%S"), "] Starting ", N_WORKERS, " parallel R workers...")
    cl <- parallel::makeCluster(N_WORKERS, type = "PSOCK")
    on.exit({
      if (!is.null(cl)) {
        try(parallel::stopCluster(cl), silent = TRUE)
      }
    }, add = TRUE)

    # Export global config/functions and local precomputed objects to every worker
    parallel::clusterExport(
      cl,
      varlist = c(
        "GAPIT_FILE", "GWAS_MODELS", "BEST_MODEL", "GS_MODELS",
        "STRATEGIES", "P_LEVELS", "N_INNER_FOLDS", "FORCE_RERUN",
        ".sblup_env", "patch_gapit_super_gs",
        "safe_pearson", "make_stratified_inner_folds", "compute_pca_cv",
        "compute_vanraden_ki", "clean_fixed_snps", "run_fold_gwas",
        "build_bg_bundle", "run_gs_model_fast", "get_strategy_spec",
        "pick_best_candidate", "run_one_outer_fold"
      ),
      envir = .GlobalEnv
    )
    parallel::clusterExport(
      cl,
      varlist = c("GD_dt", "GD_mat", "GM_df", "CV_pca_full", "KI_full", "taxa_all", "snp_to_col"),
      envir = environment()
    )

    parallel::clusterEvalQ(cl, {
      suppressPackageStartupMessages({
        library(data.table)
        library(dplyr)
        library(caret)
        library(Matrix)
      })
      suppressWarnings(suppressMessages(utils::capture.output(source(GAPIT_FILE))))
      patch_gapit_super_gs()
      TRUE
    })
  }

  all_trait_summaries <- list()

  for (t_idx in seq_along(trait_names)) {
    tr_name <- trait_names[t_idx]
    t_tr <- proc.time()[["elapsed"]]
    message("\n--------------------------------------------------------------------")
    message("[", format(Sys.time(), "%H:%M:%S"), "] Starting Trait ", t_idx, "/",
            length(trait_names), ": ", tr_name)
    message("--------------------------------------------------------------------")

    myY <- Y_all[, c("Taxa", tr_name), drop = FALSE]
    myY <- myY[myY$Taxa %in% taxa_all & is.finite(as.numeric(myY[, 2])), , drop = FALSE]
    myY[, 2] <- as.numeric(myY[, 2])
    rownames(myY) <- NULL

    trait_seed <- BASE_SEED + t_idx * 100000L
    outer_splits <- make_stratified_multifolds(
      y     = myY[, 2],
      k     = N_OUTER_FOLDS,
      times = N_OUTER_REPEATS,
      seed  = trait_seed
    )

    # Build task list of 15 outer folds
    tasks <- vector("list", N_OUTER_REPEATS * N_OUTER_FOLDS)
    ti <- 0L
    for (rep_i in seq_len(N_OUTER_REPEATS)) {
      for (fold_i in seq_len(N_OUTER_FOLDS)) {
        ti <- ti + 1L
        fname  <- paste0("Fold", fold_i, ".Rep", rep_i)
        tr_idx <- outer_splits[[fname]]
        te_idx <- setdiff(seq_len(nrow(myY)), tr_idx)
        tasks[[ti]] <- list(
          outer_rep  = rep_i,
          outer_fold = fold_i,
          train_idx  = tr_idx,
          test_idx   = te_idx,
          seed       = trait_seed + rep_i * 10000L + fold_i * 1000L
        )
      }
    }

    ckpt_dir      <- file.path(OUT_ROOT, "checkpoints", tr_name)
    trait_out_dir <- file.path(OUT_ROOT, tr_name)
    dir.create(ckpt_dir, recursive = TRUE, showWarnings = FALSE)

    if (!is.null(cl)) {
      parallel::clusterExport(cl, varlist = c("tr_name", "myY", "ckpt_dir"), envir = environment())
      fold_results <- parallel::parLapplyLB(cl, tasks, function(tk) {
        run_one_outer_fold(
          task_item     = tk,
          trait_name    = tr_name,
          myY           = myY,
          GD_df         = GD_dt,
          GD_mat        = GD_mat,
          GM_df         = GM_df,
          CV_pca_full   = CV_pca_full,
          KI_full       = KI_full,
          taxa_all      = taxa_all,
          snp_to_col    = snp_to_col,
          gwas_models   = GWAS_MODELS,
          best_model    = BEST_MODEL,
          gs_models     = GS_MODELS,
          strategies    = STRATEGIES,
          p_levels      = P_LEVELS,
          n_inner_folds = N_INNER_FOLDS,
          ckpt_dir      = ckpt_dir,
          force_rerun   = FORCE_RERUN
        )
      })
    } else {
      fold_results <- lapply(seq_along(tasks), function(i) {
        tk <- tasks[[i]]
        res <- run_one_outer_fold(
          task_item     = tk,
          trait_name    = tr_name,
          myY           = myY,
          GD_df         = GD_dt,
          GD_mat        = GD_mat,
          GM_df         = GM_df,
          CV_pca_full   = CV_pca_full,
          KI_full       = KI_full,
          taxa_all      = taxa_all,
          snp_to_col    = snp_to_col,
          gwas_models   = GWAS_MODELS,
          best_model    = BEST_MODEL,
          gs_models     = GS_MODELS,
          strategies    = STRATEGIES,
          p_levels      = P_LEVELS,
          n_inner_folds = N_INNER_FOLDS,
          ckpt_dir      = ckpt_dir,
          force_rerun   = FORCE_RERUN
        )
        message(sprintf("[%s] [%s] Completed outer %s (%d/%d) in %.1fs",
                        format(Sys.time(), "%H:%M:%S"), tr_name, res$outer_id,
                        i, length(tasks), res$elapsed_sec))
        res
      })
    }

    tr_sum <- summarize_and_save_trait(tr_name, fold_results, trait_out_dir)
    all_trait_summaries[[tr_name]] <- tr_sum

    tr_elapsed <- round((proc.time()[["elapsed"]] - t_tr) / 60, 2)
    message("[", format(Sys.time(), "%H:%M:%S"), "] Trait ", tr_name,
            " completed in ", tr_elapsed, " min | Global SGGS outer mean r = ",
            round(tr_sum$sum_A$outer_mean_r, 4),
            " (vs best baseline ", tr_sum$sum_A$best_baseline_model, " r = ",
            round(tr_sum$sum_A$best_baseline_mean_r, 4), ")")
  }

  # ----------------------------------------------------------------------------
  # 5. Export Combined Cross-Trait Summary Workbook & CSVs
  # ----------------------------------------------------------------------------
  comb_A      <- do.call(rbind, lapply(all_trait_summaries, `[[`, "sum_A"))
  comb_B      <- do.call(rbind, lapply(all_trait_summaries, `[[`, "sum_B"))
  comb_C      <- do.call(rbind, lapply(all_trait_summaries, `[[`, "sum_C"))
  comb_BL     <- do.call(rbind, lapply(all_trait_summaries, `[[`, "sum_BL"))
  comb_freq_A <- do.call(rbind, lapply(all_trait_summaries, `[[`, "freq_A"))
  comb_freq_B <- do.call(rbind, lapply(all_trait_summaries, `[[`, "freq_B"))

  fwrite(comb_A,  file.path(OUT_ROOT, "All_Traits_Summary_A_Global.csv"))
  fwrite(comb_B,  file.path(OUT_ROOT, "All_Traits_Summary_B_PerModel.csv"))
  fwrite(comb_C,  file.path(OUT_ROOT, "All_Traits_Summary_C_ModelStrategy.csv"))
  fwrite(comb_BL, file.path(OUT_ROOT, "All_Traits_Summary_Baseline.csv"))

  wb_all <- openxlsx::createWorkbook()
  all_sheets <- list(
    Summary_A_Global        = comb_A,
    Summary_B_PerModel      = comb_B,
    Summary_C_ModelStrategy = comb_C,
    Summary_Baseline        = comb_BL,
    Selection_Freq_A        = comb_freq_A,
    Selection_Freq_B        = comb_freq_B
  )
  for (sn in names(all_sheets)) {
    openxlsx::addWorksheet(wb_all, sn)
    openxlsx::writeData(wb_all, sn, all_sheets[[sn]])
    openxlsx::setColWidths(wb_all, sn, cols = seq_len(ncol(all_sheets[[sn]])), widths = "auto")
  }
  openxlsx::saveWorkbook(
    wb_all,
    file.path(OUT_ROOT, "All_Traits_Nested_CV_Summary.xlsx"),
    overwrite = TRUE
  )

  total_min <- round((proc.time()[["elapsed"]] - t_total) / 60, 2)
  message("\n====================================================================")
  message("All 3 Catalpa traits finished in ", total_min, " minutes!")
  message("Results saved to: ", OUT_ROOT)
  message("====================================================================")
}

main()
