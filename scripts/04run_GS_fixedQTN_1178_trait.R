#!/usr/bin/env Rscript
# ============================================================================
# 固定效应GS (Fixed-effect GS)：3V 显著 QTN 作为 CV 固定效应 + gBLUP
#
# 思路：
#   - 基因型 : yumi_012.raw (1178 样本 x 32761 标记) + yumi_filtered_plink_pheno1178.bim
#   - 表型   : breeding_values.txt (Taxa, DTA, EW, PH)  —— 育种值
#   - 显著QTN: {DTA,EW,PH}_3V_significant_QTN.csv  的 Marker 列
#   - CV 设计: 把每个性状的 3V 显著 QTN 位点从基因型里取出来，组成 CV 矩阵
#              (第一列 Taxa + 各 QTN 基因型)，与 PCA.total=3 一起作为固定效应
#              协变量加入模型；GEBV = 固定效应(BLUE) + gBLUP 的 BLUP
#   - 交叉验证: 5 折 x 5 重复，输出每折 r 与汇总
#
# 关键说明（基于本项目自定义 GAPIT, gapit_functions_wjb.txt 源码）：
#   当 PCA.total>0 且传入 CV 时，GAPIT 内部执行 GAPIT.CVMergePC(CV, PC)，
#   合并后的列顺序为 [Taxa, 你的CV列(QTN)..., PC1, PC2, PC3]。
#   QTNs 并不在末尾，因此不要设置 QTN.gs（保持默认 0），否则 GAPIT 会把末尾的
#   PC 列误当作 QTN。QTN.gs=0 时所有 CV 列(PCA+QTN)都作为固定效应进入模型，
#   最终 gBreedingValue = BLUE.I(所有固定效应) + BLUP，符合固定效应GS的定义。
# ============================================================================

options(stringsAsFactors = FALSE, timeout = 7200)
set.seed(42)

# ---------------- 环境与依赖 ----------------
local_lib <- "C:/Users/Admin/AppData/Local/R/library-IIIVmrMLM-DTA"
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))
source("C:/gs_temp/gapit_functions_wjb.txt")     # 自定义 GAPIT
suppressPackageStartupMessages(library(data.table))   # fread
cat("GAPIT loaded:", exists("GAPIT"), "\n")

DATA <- "C:/gs_temp"
OUT  <- "C:/gs_temp/GS_QTNCV_FixedEffects"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

n_folds   <- 5
n_repeats <- 5

# ---------------- 读取基因型 ----------------
cat("[1] 读取基因型 ...\n")
raw      <- fread(file.path(DATA, "yumi_012.raw"), showProgress = FALSE)
raw_snps <- names(raw)[-(1:6)]                   # 去掉 FID/IID/PAT/MAT/SEX/PHENOTYPE
base_snps<- sub("_.$", "", raw_snps)             # 去掉等位基因后缀: chr1.s_238730_G -> chr1.s_238730
if (any(duplicated(base_snps))) {
  cat("    警告: 存在重复标记名, 用 make.unique 处理\n")
  base_snps <- make.unique(base_snps, sep = "__")
}
setnames(raw, raw_snps, base_snps)
cat("    样本数:", nrow(raw), " 标记数:", length(base_snps), "\n")

# GM: 标记信息 (与 GD 列对应)
bim <- fread(file.path(DATA, "yumi_filtered_plink_pheno1178.bim"),
             header = FALSE, showProgress = FALSE)
GM <- data.frame(SNP = bim$V2, Chromosome = as.character(bim$V1),
                 Position = bim$V4, stringsAsFactors = FALSE)
GM <- GM[GM$SNP %in% base_snps, , drop = FALSE]   # 只保留基因型中存在的标记
rownames(GM) <- GM$SNP
cat("    GM 标记数:", nrow(GM), "\n")

# GD: 全基因型矩阵 (含 Taxa 首列)
GD <- cbind(Taxa = raw$IID, as.data.frame(raw[, ..base_snps]))
rownames(GD) <- NULL
rm(raw)

# ---------------- 读取表型(育种值) ----------------
cat("[2] 读取育种值 ...\n")
bv <- fread(file.path(DATA, "breeding_values.txt"), showProgress = FALSE)
bv[, Taxa := paste0("CUBIC_", as.character(Taxa))]  # MG_49 -> CUBIC_MG_49, 与基因型ID一致

# ---------------- 预测精度函数 (与原脚本一致: sqrt(cor^2)) ----------------
pred_r <- function(pred, obs) {
  ok <- is.finite(pred) & is.finite(obs)
  if (sum(ok) < 3) return(NA_real_)
  sqrt(cor(pred[ok], obs[ok])^2)
}

# ---------------- 分层 K 折划分 (自实现, 不依赖 caret) ----------------
# 返回 list, 元素为每折的“训练集索引”, 命名 Fold{f}.Rep{t}; 与 createMultiFolds 语义一致。
# 按表型分位数分层随机分配, 保证各折测试集在表型分布上平衡。
make_folds <- function(y, k = 5, times = 5) {
  n  <- length(y)
  out  <- vector("list", k * times)
  nms <- character(k * times)
  for (t in seq_len(times)) {
    set.seed(1000 + t)
    fold_id <- integer(n)
    nb   <- max(2, min(10, floor(n / (k * 2))))            # 分箱数
    bins <- cut(rank(y, ties.method = "first"), breaks = nb, labels = FALSE)
    for (b in sort(unique(bins))) {
      idx <- sample(which(bins == b))
      fold_id[idx] <- rep_len(seq_len(k), length(idx))
    }
    for (f in seq_len(k)) {
      pos <- (t - 1) * k + f
      out[[pos]] <- which(fold_id != f)                  # 训练集 = 该折之外
      nms[pos]  <- paste0("Fold", f, ".Rep", t)
    }
  }
  names(out) <- nms
  out
}

# ---------------- 逐性状运行 ----------------
traits      <- c("DTA", "EW", "PH")
all_results <- list()

for (TRAIT in traits) {
  cat("\n========================================\n")
  cat("  性状:", TRAIT, "\n")
  cat("========================================\n")

  # 4.1 该性状表型
  myY <- data.frame(Taxa = bv$Taxa, trait = bv[[TRAIT]], stringsAsFactors = FALSE)
  myY <- myY[myY$Taxa %in% GD$Taxa, ]
  myY <- myY[!is.na(myY$trait), ]
  cat("  样本数:", nrow(myY), "\n")

  # 4.2 读取 3V 显著 QTN 位点名称 -> 提取对应位点 -> 组成 CV 矩阵
  sig_file <- file.path(DATA, paste0(TRAIT, "_3V_significant_QTN.csv"))
  if (!file.exists(sig_file)) stop("找不到显著QTN文件: ", sig_file)
  sig <- fread(sig_file, showProgress = FALSE)
  qtn_markers <- intersect(unique(sig$Marker), base_snps)
  cat("  3V 显著QTN: ", nrow(sig),
      " 去重: ", length(unique(sig$Marker)),
      " 在基因型中匹配: ", length(qtn_markers), "\n", sep = "")
  if (length(qtn_markers) == 0) stop("没有匹配到显著 QTN 位点, 请检查 Marker 列名与基因型是否一致")

  # CV 矩阵: 第一列必须是 Taxa (GAPIT 用它与 PCA / Y 对齐), 其余为 QTN 基因型
  CV_qtn <- GD[, c("Taxa", qtn_markers), drop = FALSE]
  cat("  CV 矩阵维度: ", nrow(CV_qtn), " x ", ncol(CV_qtn), "\n", sep = "")

  # 4.3 生成分折索引 (按表型分层, 保证可重复)
  folds_indices <- make_folds(myY$trait, k = n_folds, times = n_repeats)

  # 4.4 逐折运行固定效应 GS (带断点续跑缓存)
  fold_file <- file.path(OUT, paste0(TRAIT, "_fold_r.csv"))
  accs <- rep(NA_real_, n_folds * n_repeats)
  if (file.exists(fold_file)) {
    cached <- tryCatch(fread(fold_file), error = function(e) NULL)
    if (!is.null(cached) && all(c("Fold", "r") %in% names(cached))) {
      accs[cached$Fold] <- cached$r
      cat("  已载入缓存折结果, 完成", sum(!is.na(accs)), "/", length(accs), "折\n")
    }
  }

  for (repeats in seq_len(n_repeats)) {
    for (fold in seq_len(n_folds)) {
      idx <- (repeats - 1) * n_folds + fold
      if (!is.na(accs[idx])) next                    # 已有缓存, 跳过

      Fold.Rep     <- as.name(paste0("Fold", fold, ".Rep", repeats))
      train_indices<- folds_indices[[Fold.Rep]]
      test_indices <- setdiff(seq_len(nrow(myY)), train_indices)

      # ===== 固定效应 GS: 显著 QTN 作为 CV + PCA.total=3, gBLUP 预测 =====
      res <- tryCatch(
        suppressMessages(suppressWarnings(
          GAPIT(
            Y         = myY[train_indices, c(1, 2)],  # 仅训练群体表型
            GD        = GD,                           # 全基因型 (用于构建亲缘矩阵)
            GM        = GM,                           # 标记信息
            PCA.total = 3,                           # 3 个主成分
            CV        = CV_qtn,                      # 显著QTN位点 -> 固定效应协变量
            model     = "gBLUP",                      # 注意加引号
            SNP.test  = FALSE,                        # 只做预测, 不做 GWAS 显著性检验
            file.out  = T,                            # 缩写匹配 file.output
            memo      = paste0("QTN_CV_", TRAIT),
            Geno.View.output = FALSE,
            PCA.View.output  = FALSE,
            Phenotype.View   = FALSE
          )
        )),
        error = function(e) { cat("    运行出错:", conditionMessage(e), "\n"); NULL }
      )

      if (is.null(res) || is.null(res$Pred)) {
        cat("  Fold", fold, "Rep", repeats, ": 失败 (无 Pred)\n")
        next
      }
      Pred <- as.data.frame(res$Pred)

      # 首次运行时打印一次 Pred 结构, 便于核对
      if (idx == 1) cat("    Pred 列名:", paste(names(Pred), collapse = ", "), "\n")

      # 提取 GEBV: 优先 gBreedingValue, 其次 Prediction (两者仅差一个常数截距, r 相同)
      pred_col <- intersect(c("gBreedingValue", "Prediction"), names(Pred))
      if (length(pred_col) == 0) {
        cat("  Fold", fold, "Rep", repeats, ": Pred 中未找到 GEBV 列\n")
        next
      }
      pred_col <- pred_col[1]

      # 与测试群体表型对齐, 计算预测精度
      m <- merge(myY[test_indices, c(1, 2)],
                 Pred[, c("Taxa", pred_col), drop = FALSE],
                 by = "Taxa")
      r_val <- pred_r(m[[pred_col]], m$trait)
      accs[idx] <- r_val
      cat("  Fold", fold, "Rep", repeats, ": r =", round(r_val, 4), "\n")

      # 增量保存, 便于中断后续跑
      write.csv(data.frame(Fold = seq_along(accs), r = accs),
                fold_file, row.names = FALSE)
    }
  }

  # 4.5 汇总
  res_trait <- data.frame(
    Trait        = TRAIT,
    Model        = "gBLUP+QTN_CV",
    FixedEffect  = "PCA3 + 3V_significant_QTN",
    N_QTN        = length(qtn_markers),
    CV_Accuracy  = mean(accs, na.rm = TRUE),
    CV_SD        = sd(accs, na.rm = TRUE),
    N_Folds_OK   = sum(!is.na(accs)),
    stringsAsFactors = FALSE
  )
  write.csv(res_trait, file.path(OUT, paste0(TRAIT, "_GS_result.csv")), row.names = FALSE)
  all_results[[TRAIT]] <- res_trait
  cat("  ==> ", TRAIT, "  平均预测精度 r = ",
      round(mean(accs, na.rm = TRUE), 4), " +/- ",
      round(sd(accs, na.rm = TRUE), 4), "\n", sep = "")
}

# ---------------- 合并结果 ----------------
combined <- do.call(rbind, all_results)
write.csv(combined, file.path(OUT, "All_traits_GS_QTNCV_summary.csv"), row.names = FALSE)

cat("\n========================================\n")
cat("  全部性状固定效应GS完成\n")
cat("========================================\n")
print(combined)
cat("\n输出目录:", OUT, "\n")
