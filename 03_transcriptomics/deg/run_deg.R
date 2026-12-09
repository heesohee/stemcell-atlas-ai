# 조건별 DEG — 각 처리군 vs 그 데이터셋의 대조군.
#
# 실행: Rscript 03_transcriptomics/deg/run_deg.R [key ...]     (생략하면 _units.csv 의 전부)
# 입력: .input/processed/expr/<key>_expr.csv · _samples.csv · _units.csv, catalog/conditions.csv
# 출력: research/.output/deg/<key>__<group>_vs_control.csv   유전자별 logFC · P · FDR
#       research/.output/deg/summary.csv                     대조별 FDR<0.05 유전자 수
#
# 단위에 따라 방법을 나눈다 (.input/processed/expr/_units.csv 의 unit 열).
#   raw count → edgeR TMM 정규화 + limma-voom      (가중치로 count 의 평균-분산 관계를 반영)
#   FPKM/TPM  → log2(x+1) + limma (trend=TRUE)     (이미 정규화된 값이라 voom 을 쓸 수 없다)
# 세포주(donor)가 둘 이상이면 설계에 블록으로 넣는다 (LIV-01 은 PC2 가 donor 를 따라간다 — dataset/eda/README.md).

suppressPackageStartupMessages({library(limma); library(edgeR)})

args   <- commandArgs(trailingOnly = TRUE)
REPO   <- Sys.getenv("STEMCELL_REPO", normalizePath(file.path(getwd()), mustWork = FALSE))
INPUT  <- Sys.getenv("STEMCELL_INPUT", file.path(REPO, ".input"))
EXPR   <- file.path(INPUT, "processed", "expr")
OUT    <- file.path(REPO, ".output", "deg")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

units <- read.csv(file.path(EXPR, "_units.csv"), stringsAsFactors = FALSE)
conds <- read.csv(file.path(REPO, "02_dataset_dashboard", "catalog", "conditions.csv"), stringsAsFactors = FALSE)
keys  <- if (length(args)) args else units$key

summary_rows <- list()

for (key in keys) {
  u <- units[units$key == key, ]
  if (!nrow(u)) { message(key, ": _units.csv 에 없음"); next }

  x    <- read.csv(file.path(EXPR, paste0(key, "_expr.csv")), row.names = 1, check.names = FALSE)
  link <- read.csv(file.path(EXPR, paste0(key, "_samples.csv")), stringsAsFactors = FALSE)
  meta <- conds[match(link$sample_id[match(colnames(x), link$column)], conds$sample_id), ]
  stopifnot(!any(is.na(meta$group)))

  grp  <- factor(make.names(meta$group))
  ctrl <- make.names(unique(meta$group[meta$is_control == 1]))
  if (length(ctrl) != 1) { message(key, ": 대조군이 1개가 아니다 — 건너뜀"); next }
  grp  <- relevel(grp, ref = ctrl)
  line <- factor(meta$cell_line)
  use_block <- nlevels(line) > 1

  design <- if (use_block) model.matrix(~ 0 + grp + line) else model.matrix(~ 0 + grp)
  colnames(design) <- make.names(colnames(design))

  if (u$unit == "raw count") {
    d    <- DGEList(counts = round(as.matrix(x)))
    keep <- filterByExpr(d, design)
    d    <- calcNormFactors(d[keep, , keep.lib.sizes = FALSE], method = "TMM")
    v    <- voom(d, design)
    fit  <- lmFit(v, design); trend <- FALSE
  } else {
    # FPKM/TPM 은 샘플 간 합계가 맞지 않는다 (STO-01 생쥐는 최대/최소 2.35배).
    # 정규화 없이 돌리면 전역 이동이 그대로 DE 로 잡혀 유의 유전자가 부풀려진다 → 분위수 정규화.
    lx   <- log2(as.matrix(x) + 1)
    nmin <- min(table(grp))                       # 가장 작은 군의 크기
    keep <- rowSums(lx > 1) >= nmin & apply(lx, 1, sd) > 0   # FPKM > 1 인 샘플이 한 군 크기 이상
    lx   <- normalizeBetweenArrays(lx[keep, ], method = "quantile")
    fit  <- lmFit(lx, design); trend <- TRUE
  }
  message(sprintf("%s [%s, %s]: %d samples, %d genes, block=%s, df.residual=%d",
                  key, u$unit, u$species, ncol(x), sum(keep),
                  if (use_block) "cell_line" else "none", min(fit$df.residual)))

  others <- setdiff(levels(grp), ctrl)
  cm <- makeContrasts(contrasts = sprintf("grp%s-grp%s", others, ctrl), levels = design)
  colnames(cm) <- others
  fit2 <- eBayes(contrasts.fit(fit, cm), trend = trend)

  for (g in others) {
    tt <- topTable(fit2, coef = g, number = Inf, sort.by = "P")
    tt$gene <- rownames(tt)
    tt <- tt[, c("gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val")]
    write.csv(tt, file.path(OUT, sprintf("%s__%s_vs_control.csv", key, g)), row.names = FALSE)
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      key = key, unit = u$unit, species = u$species, contrast = g,
      n_sample = sum(meta$group %in% c(g, ctrl)), n_gene = sum(keep),
      fdr05 = sum(tt$adj.P.Val < 0.05), fdr05_up = sum(tt$adj.P.Val < 0.05 & tt$logFC > 0),
      fdr05_dn = sum(tt$adj.P.Val < 0.05 & tt$logFC < 0),
      p001 = sum(tt$P.Value < 0.001), min_fdr = signif(min(tt$adj.P.Val), 3))
  }
}

s <- do.call(rbind, summary_rows)
write.csv(s, file.path(OUT, "summary.csv"), row.names = FALSE)
print(s, row.names = FALSE)
cat("->", OUT, "\n")
