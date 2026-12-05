# =============================================================================
# 01_qc_normalize.R — шаг 1: загрузка, нормализация, QC.
# Матрицы разных серий НЕ объединяются: каждая нормализуется своим методом.
# =============================================================================

source("config.R")
source("lib_effectsize.R")
source("series_rules.R")
suppressPackageStartupMessages({
  library(limma); library(edgeR); library(GEOquery); library(data.table)
})

# ── 1. Разметка образцов ─────────────────────────────────────────────────
cur <- fread(CFG$file_curation, sep = "\t", data.table = FALSE)
cur <- cur[cur$stratum %in% CFG$stratum & cur$include == "yes", ]
if (!nrow(cur))
  stop("В разметке нет образцов для страт: ",
       paste(CFG$stratum, collapse = ", "))
message("Страта(ы) ", paste(CFG$stratum, collapse = " + "), ": ",
        nrow(cur), " образцов, ", length(unique(cur$gse)), " серий")

# ── 2. Поиск колонки с символом гена в аннотации платформы ────────────────
SYMBOL_CANDIDATES <- c("Gene symbol", "Gene Symbol", "GENE_SYMBOL", "SYMBOL",
                       "Symbol", "gene_symbol", "ILMN_Gene", "GeneSymbol",
                       "Gene.symbol", "gene_assignment")
find_symbols <- function(fdata) {
  hit <- intersect(SYMBOL_CANDIDATES, colnames(fdata))
  if (!length(hit))
    stop("В аннотации платформы не найдена колонка с символом гена. ",
         "Доступны: ", paste(colnames(fdata), collapse = ", "))
  s <- as.character(fdata[[hit[1]]])
  s <- sub("\\s*///.*$", "", s); s <- trimws(s)
  s[s %in% c("", "NA", "---")] <- NA_character_
  s
}

# ── 3. Загрузка микрочиповой серии ────────────────────────────────────────
load_array <- function(gse, dir) {
  f <- list.files(file.path(dir, gse), pattern = "_series_matrix\\.txt(\\.gz)?$",
                  full.names = TRUE)
  if (!length(f)) stop(gse, ": не найден series matrix")

  # Дедупликация: .txt и .txt.gz — один файл
  base_names <- sub("\\.gz$", "", basename(f))
  if (any(duplicated(base_names))) {
    f <- f[!duplicated(base_names)]
  }

  es <- getGEO(filename = f[1], getGPL = TRUE, AnnotGPL = TRUE)
  mat <- exprs(es)

  # ── Определяем, нужна ли log2 ─────────────────────────────────────────
  # Логика:
  #   - max > 100             → сырые интенсивности (GSE12720)
  #   - max > 20 & median < 5 → сырые FPKM (GSE14951)
  #   - иначе                 → уже log2 (GSE23649)
  mx <- max(mat, na.rm = TRUE)
  md <- median(mat, na.rm = TRUE)

  if (mx > 100) {
    message("  ", gse, ": log2(x+1), max = ", round(mx, 1),
            ", median = ", round(md, 2), " (сырые интенсивности)")
    mat <- log2(pmax(mat, 0) + 1)
  } else if (mx > 20 && md < 5) {
    message("  ", gse, ": log2(x+1), max = ", round(mx, 1),
            ", median = ", round(md, 2), " (сырые FPKM)")
    mat <- log2(pmax(mat, 0) + 1)
  } else {
    message("  ", gse, ": уже log2, max = ", round(mx, 1),
            ", median = ", round(md, 2))
  }

  mat <- normalizeBetweenArrays(mat, method = "quantile")
  sym <- find_symbols(fData(es))
  list(mat = collapse_probes(mat, sym, CFG$probe_collapse),
       type = "array")
}
# ── 4. Загрузка RNA-seq серии ─────────────────────────────────────────────
load_counts <- function(gse, dir) {
  all_f <- list.files(file.path(dir, gse), full.names = TRUE)
  all_f <- all_f[!grepl("series_matrix|filelist", all_f)]
  comb <- all_f[grepl("count|tpm|fpkm|rpkm|expr", basename(all_f), ignore.case = TRUE)]
  comb <- comb[!grepl("^GSM[0-9]+_", basename(comb))]
  if (length(comb)) {
    pref <- comb[grepl("count", basename(comb), ignore.case = TRUE)]
    return(read_quant_table(if (length(pref)) pref[1] else comb[1], gse))
  }
  per <- all_f[grepl("^GSM[0-9]+_.*\\.(tsv|txt|csv)(\\.gz)?$",
                     basename(all_f), ignore.case = TRUE)]
  if (length(per) >= 2) return(read_per_sample(per, gse))
  stop(gse, ": не найдена таблица квантификации.\n",
       "  В data/", gse, " лежит: ",
       paste(basename(list.files(file.path(dir, gse))), collapse = ", "))
}

# ── 5. Разбор сводной таблицы квантификации ───────────────────────────────
parse_quant <- function(tab, gse = "") {
  cn <- colnames(tab)
  junk <- grepl(paste0("^(chr|start|end|strand|length|size|id|",
                     "gene.*|symbol|description|biotype|go_|ko|kegg|",
                     "pathway|nr|swissprot|pfam|entrez|",
                     "fc|log2fc|pvalue|padjust|significant|regulate|",
                     "ir|sham)$"),
              cn, ignore.case = TRUE) |
        grepl("gene.?size|exonic|gene.?length|^fc\\(|^log2fc\\(",
              cn, ignore.case = TRUE)
  num <- vapply(tab, is.numeric, logical(1))
  cand <- setdiff(cn[num & !junk], cn[1])
  fam_cnt <- grepl("_(count|counts|reads)$", cand, ignore.case = TRUE)
  fam_val <- grepl("_(fpkm|tpm|rpkm|cpm)$", cand, ignore.case = TRUE)
  strip <- function(x) sub("_(count|counts|reads|fpkm|tpm|rpkm|cpm)$", "", x,
                           ignore.case = TRUE)
  if (any(fam_cnt) && any(fam_val)) {
    message("    беру счётчики (", sum(fam_cnt), " образцов)")
    cand <- cand[fam_cnt]
  } else if (any(fam_val) && !any(fam_cnt)) {
    cand <- cand[fam_val]
  }
  if (!length(cand))
    stop(gse, ": не удалось определить колонки образцов. Колонки: ",
         paste(cn, collapse = ", "))
  ids <- as.character(tab[[1]])
  symcol <- grep("^(gene_?name|symbol|gene_?symbol)$", cn,
               ignore.case = TRUE, value = TRUE)
  symcol <- setdiff(symcol, cn[1])
  if (length(symcol)) {
  # gene_name уже символы — не надо маппить
    sym <- as.character(tab[[symcol[1]]])
    sym <- trimws(sym)
    sym[sym %in% c("", "NA", "---", "nan")] <- NA_character_
  } else {
    # символов нет — пытаемся вытащить из ID
    sym <- to_symbols(ids)
}
  mat <- as.matrix(tab[, cand, drop = FALSE])
  colnames(mat) <- strip(cand); rownames(mat) <- ids
  message("    образцов: ", ncol(mat), "; генов: ", nrow(mat))
  is_count <- all(abs(mat - round(mat)) < 1e-6, na.rm = TRUE)
  list(mat = mat, sym = sym, type = if (is_count) "counts" else "continuous")
}

read_quant_table <- function(path, gse = "") {
  if (grepl("\\.xlsx?$", path, ignore.case = TRUE)) {
    if (!requireNamespace("readxl", quietly = TRUE))
      stop(gse, ": Excel-таблица, нужен readxl")
    tab <- as.data.frame(readxl::read_excel(path, guess_max = 100000))
  } else {
    tab <- fread(path, data.table = FALSE)
  }
  parse_quant(tab, gse)
}

read_per_sample <- function(paths, gse = "") {
  message("  квантификация по образцам: ", length(paths), " файлов")
  gsm <- sub("^(GSM[0-9]+)_.*$", "\\1", basename(paths))
  first <- fread(paths[1], data.table = FALSE)
  num <- vapply(first, is.numeric, logical(1))
  vcol <- grep("count|expected|tpm|fpkm|value", colnames(first),
               ignore.case = TRUE, value = TRUE)
  vcol <- if (length(vcol)) vcol[1] else colnames(first)[which(num)[sum(num)]]
  ids <- as.character(first[[1]])
  mat <- matrix(NA_real_, nrow = length(ids), ncol = length(paths),
                dimnames = list(ids, gsm))
  for (i in seq_along(paths)) {
    d <- fread(paths[i], data.table = FALSE)
    mat[, i] <- d[[vcol]][match(ids, as.character(d[[1]]))]
  }
  keep <- rowSums(!is.na(mat)) == ncol(mat)
  mat <- mat[keep, , drop = FALSE]
  is_count <- all(abs(mat - round(mat)) < 1e-6, na.rm = TRUE)
  list(mat = mat, sym = to_symbols(rownames(mat)),
       type = if (is_count) "counts" else "continuous")
}

# ── 6. Поиск выбросов по PC1/PC2 ──────────────────────────────────────────
flag_outliers <- function(mat, meta, k = CFG$outlier_iqr_k) {
  v <- matrixStats_rowVars(mat)
  top <- head(order(v, decreasing = TRUE), min(2000, sum(!is.na(v))))
  pc <- prcomp(t(mat[top, , drop = FALSE]), scale. = FALSE)
  sc <- pc$x[, 1:2, drop = FALSE]
  flag <- rep(FALSE, nrow(sc))
  for (g in unique(meta$group)) {
    i <- which(meta$group == g)
    if (length(i) < 4) next
    for (p in 1:2) {
      q <- quantile(sc[i, p], c(.25, .75)); iqr <- diff(q)
      flag[i] <- flag[i] | sc[i, p] < q[1] - k * iqr | sc[i, p] > q[2] + k * iqr
    }
  }
  list(scores = sc, outlier = flag,
       var_explained = (pc$sdev^2 / sum(pc$sdev^2))[1:2])
}

# ── 7. Основной цикл ──────────────────────────────────────────────────────
series <- list(); qc_log <- list()

for (gse in sort(unique(cur$gse))) {
  meta <- cur[cur$gse == gse, ]
  message("\n[", gse, "] ", nrow(meta), " образцов")
  files <- list.files(file.path(CFG$dir_data, gse))
  aux <- grepl("series_matrix|filelist", files)
  has_counts <- any(grepl("count|tpm|fpkm|rpkm|expr", files[!aux],
                          ignore.case = TRUE)) ||
                sum(grepl("^GSM[0-9]+_.*\\.(tsv|txt|csv)(\\.gz)?$", files,
                          ignore.case = TRUE)) >= 2

  if (!has_counts) {
    mx <- list.files(file.path(CFG$dir_data, gse),
                     pattern = "_series_matrix\\.txt(\\.gz)?$", full.names = TRUE)
    if (!length(mx))
      stop(gse, ": нет ни series matrix, ни таблиц счётчиков.")
    if (!any(vapply(mx, series_matrix_has_data, logical(1))))
      stop(gse, ": series matrix без значений. Доберите counts/FPKM.")
  }

  obj <- if (has_counts) {
    raw <- load_counts(gse, CFG$dir_data)
    mat <- match_columns(raw$mat, meta, gse)
    if (raw$type == "counts") {
      dge <- DGEList(counts = mat, genes = data.frame(sym = raw$sym))
      keep <- filterByExpr(dge, group = meta$group)
      dge <- dge[keep, , keep.lib.sizes = FALSE]
      dge <- calcNormFactors(dge, method = "TMM")
      logcpm <- cpm(dge, log = TRUE, prior.count = 3)
      list(mat = collapse_probes(logcpm, dge$genes$sym, CFG$probe_collapse),
           dge = dge, type = "counts")
    } else {
      lm2 <- log2(pmax(mat, 0) + 1)
      nmin <- min(table(meta$group))
      keep <- rowSums(lm2 > CFG$continuous_min_log2) >= nmin
      lm2 <- lm2[keep, , drop = FALSE]
      list(mat = collapse_probes(lm2, raw$sym[keep], CFG$probe_collapse),
           dge = NULL, type = "continuous")
    }
  } else {
    a <- load_array(gse, CFG$dir_data)
    list(mat = match_columns(a$mat, meta, gse), dge = NULL, type = "array")
  }

  check_pairing(obj$mat, meta, gse)
  qc <- flag_outliers(obj$mat, meta)
  meta$outlier <- qc$outlier
  if (any(qc$outlier))
    message("  выбросы: ", paste(meta$gsm[qc$outlier], collapse = ", "))

  series[[gse]] <- list(gse = gse, type = obj$type, mat = obj$mat,
                        dge = obj$dge, meta = meta)
  qc_log[[gse]] <- data.frame(
    gse = gse, type = obj$type, n_samples = nrow(meta),
    n_genes = nrow(obj$mat), n_outliers = sum(qc$outlier),
    pc1_var = round(100 * qc$var_explained[1], 1),
    pc2_var = round(100 * qc$var_explained[2], 1),
    outliers = paste(meta$gsm[qc$outlier], collapse = ";"))
  message("  генов после свёртки: ", nrow(obj$mat))
}

# ── 8. Проверка пересечения пространств ID ────────────────────────────────
check_id_overlap <- function(series) {
  gs <- lapply(series, function(s) rownames(s$mat))
  n <- length(gs); nm <- names(gs)
  ov <- matrix(NA_real_, n, n, dimnames = list(nm, nm))
  for (i in seq_len(n)) for (j in seq_len(n))
    ov[i, j] <- length(intersect(gs[[i]], gs[[j]])) / length(gs[[i]])
  message("\nПересечение пространств ID (доля генов серии-строки в серии-столбце):")
  print(round(ov, 2))
  all_g <- table(unlist(lapply(gs, unique)))
  message("Генов во всех ", n, " сериях: ", sum(all_g == n))
  worst <- apply(ov, 1, function(r) max(r[r < 1]))
  bad <- nm[worst < 0.3]
  if (length(bad))
    stop("Серии ", paste(bad, collapse = ", "), " почти не пересекаются.")
  invisible(ov)
}
id_overlap <- check_id_overlap(series)
write.csv(round(id_overlap, 3),
          file.path(CFG$dir_out, "01_id_overlap.csv"))

qc_df <- do.call(rbind, qc_log)
write.csv(qc_df, file.path(CFG$dir_out, "01_qc_summary.csv"), row.names = FALSE)
saveRDS(series, file.path(CFG$dir_out, "01_series_normalized.rds"))

message("\nГотово. Серий: ", length(series),
        ", выбросов: ", sum(qc_df$n_outliers))