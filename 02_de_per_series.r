# =============================================================================
# 02_de_per_series.R — внутрисерийный дифференциальный анализ.
#
#   array      -> limma, парный блок по пациенту
#   counts     -> DESeq2 (таблица) + vst -> limma (t-статистика)
#   continuous -> limma, парный блок по пациенту
# =============================================================================

source("config.R")
source("lib_effectsize.R")
suppressPackageStartupMessages({
  library(limma); library(edgeR); library(DESeq2)
})

series <- readRDS(file.path(CFG$dir_out, "01_series_normalized.rds"))
de <- list(); de_log <- list()

# ── limma с парным блоком ─────────────────────────────────────────────────
fit_limma <- function(mat, meta, moderated = TRUE) {
  meta$group <- factor(meta$group, levels = c("baseline", "reperfusion"))
  paired <- any(nzchar(meta$pair_id)) &&
    length(unique(meta$pair_id)) < nrow(meta)

  if (paired) {
    pair <- factor(meta$pair_id)
    # пары, представленные обеими точками
    full <- names(which(table(pair, meta$group)[, 1] > 0 &
                        table(pair, meta$group)[, 2] > 0))
    keep <- pair %in% full
    if (!all(keep)) {
      message("    отброшено неполных пар: ", sum(!keep))
      mat <- mat[, keep, drop = FALSE]; meta <- meta[keep, ]
      pair <- droplevels(pair[keep])
    }
    design <- model.matrix(~ pair + meta$group)
    coef <- colnames(design)[ncol(design)]
    n_unit <- nlevels(pair)
    design_type <- "paired"
  } else {
    design <- model.matrix(~ meta$group)
    coef <- colnames(design)[2]
    n_unit <- c(sum(meta$group == "baseline"), sum(meta$group == "reperfusion"))
    design_type <- "twogroup"
  }

  fit <- lmFit(mat, design)
  if (moderated) {
    fit <- eBayes(fit, trend = TRUE)
    df_used <- fit$df.residual + fit$df.prior
  } else {
    fit <- eBayes(fit, proportion = 0)   # обычная t: df.prior = 0
    fit$t <- fit$coefficients / fit$stdev.unscaled / fit$sigma
    df_used <- fit$df.residual
  }
  tt <- topTable(fit, coef = coef, number = Inf, sort.by = "none")
  data.frame(gene = rownames(mat),
             logFC = tt$logFC, t = tt$t, P = tt$P.Value, adjP = tt$adj.P.Val,
             df = df_used, design = design_type,
             n1 = n_unit[1], n2 = if (length(n_unit) > 1) n_unit[2] else NA_real_,
             stringsAsFactors = FALSE)
}

# ── DESeq2 для счётчиков ──────────────────────────────────────────────────
fit_deseq <- function(dge, meta) {
  cts <- dge$counts
  cd <- data.frame(group = factor(meta$group,
                                  levels = c("baseline", "reperfusion")),
                   pair = factor(meta$pair_id))
  rownames(cd) <- colnames(cts)
  paired <- nlevels(cd$pair) > 1 && nlevels(cd$pair) < nrow(cd)
  form <- if (paired) ~ pair + group else ~ group
  dds <- DESeqDataSetFromMatrix(round(cts), colData = cd, design = form)
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, name = tail(resultsNames(dds), 1))
  list(res = as.data.frame(res),
       vst = assay(vst(dds, blind = FALSE)))
}

# ── основной цикл ─────────────────────────────────────────────────────────
for (gse in names(series)) {
  s <- series[[gse]]
  meta <- s$meta[!s$meta$outlier, ]
  mat <- s$mat[, meta$gsm, drop = FALSE]
  message("[", gse, "] ", s$type, ", образцов после QC: ", nrow(meta))

  if (s$type == "counts" && !is.null(s$dge)) {
    dd <- fit_deseq(s$dge[, meta$gsm], meta)
    vst_mat <- collapse_probes(dd$vst, s$dge$genes$sym, CFG$probe_collapse)
    main <- fit_limma(vst_mat, meta, moderated = (CFG$es_source == "moderated"))
    alt  <- fit_limma(vst_mat, meta, moderated = (CFG$es_source != "moderated"))
    dres <- dd$res
    dres$gene <- rownames(dres)
    main <- merge(main, dres[, c("gene", "log2FoldChange", "lfcSE", "padj")],
                  by = "gene", all.x = TRUE)
  } else {
    main <- fit_limma(mat, meta, moderated = (CFG$es_source == "moderated"))
    alt  <- fit_limma(mat, meta, moderated = (CFG$es_source != "moderated"))
    main$log2FoldChange <- NA_real_; main$lfcSE <- NA_real_; main$padj <- NA_real_
  }

  main$gse <- gse
  main$platform_type <- if (s$type == "array") "array" else "rnaseq"
  main$baseline_type <- meta$baseline_type[meta$group == "baseline"][1]
  main$reperfusion_context <- CFG$stratum_label
  de[[gse]] <- list(main = main, alt = alt)

  de_log[[gse]] <- data.frame(
    gse = gse, platform = main$platform_type[1], design = main$design[1],
    n1 = main$n1[1], n2 = main$n2[1], n_genes = nrow(main),
    n_sig_raw = sum(main$adjP < 0.05, na.rm = TRUE))
  message("  генов: ", nrow(main),
          "; значимых (FDR<0.05): ", de_log[[gse]]$n_sig_raw)
}

de_df <- do.call(rbind, de_log)
write.csv(de_df, file.path(CFG$dir_out, "02_de_summary.csv"), row.names = FALSE)
saveRDS(de, file.path(CFG$dir_out, "02_de_per_series.rds"))
message("\nresults/02_de_summary.csv, results/02_de_per_series.rds")