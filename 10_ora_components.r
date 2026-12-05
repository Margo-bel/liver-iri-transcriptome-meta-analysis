# =============================================================================
# 10_ora_components.R — ORA стабильного ядра (генов с низкой гетерогенностью)
# на Hallmark, Reactome и GO:BP. 
#
# Определение: stable_core = гены сигнатуры с I² < 10% до калибровки.
# Универсум: все гены консенсусной сигнатуры.
# =============================================================================

source("config.R")
source("lib_enrich.R")
suppressPackageStartupMessages({
  library(data.table)
  library(msigdbr)
})

# ── 1. Загрузка ──────────────────────────────────────────────────────────
sig <- fread(file.path(CFG$dir_out, "04_consensus_signature.csv"),
             data.table = FALSE)
amp <- fread(file.path(CFG$dir_out, "08_amplitude_consensus_all.csv"),
             data.table = FALSE)

universe <- unique(sig$gene)
message("Универсум (вся сигнатура): ", length(universe), " генов")

# ── 2. Группа стабильного ядра ───────────────────────────────────────────
# Оставляем только гены с I2 < 10% до калибровки
stable_genes <- amp$gene[!is.na(amp$i2_before) & amp$i2_before < 10]
stable_genes <- intersect(stable_genes, universe)

message("Stable core (I2 < 10 до калибровки): ", length(stable_genes), " генов")

# ── 3. Загрузка gene sets ────────────────────────────────────────────────
cache <- file.path(CFG$dir_out, "06_genesets.rds")

if (file.exists(cache)) {
  collections <- readRDS(cache)
  message("Наборы из кэша: ", paste(names(collections), collapse = ", "))
} else {
  stop("Кэш 06_genesets.rds не найден. Сначала запустите 06_enrichment.r")
}

# ── 4. ORA ───────────────────────────────────────────────────────────────
report <- list()

for (cn in names(collections)) {
  sets_u <- filter_sets(collections[[cn]], universe,
                        CFG$gsea_min_size, CFG$gsea_max_size)
  if (!length(sets_u)) next

  if (length(stable_genes) < 10) {
    message("Генов в стабильном ядре < 10, пропуск.")
    next
  }

  r <- ora(stable_genes, sets_u, universe, CFG$fdr_method)
  if (nrow(r) > 0) {
    r$collection <- cn
    r$group      <- "stable_core"
    report[[paste0("stable_core_", cn)]] <- r
  }
}

# ── 5. Консольный вывод ──────────────────────────────────────────────────
print_top <- function(d, coll, n = 10) {
  if (is.null(d) || !nrow(d)) { cat("\n-- нет результатов --\n"); return(invisible()) }
  d <- d[order(d$fdr), ]
  d <- head(d, n)
  cat(sprintf("\n=== STABLE CORE | %s (top %d by FDR) ===\n", coll, nrow(d)))
  cat(sprintf("%-55s %4s %4s %6s %10s\n",
              "Set", "size", "hit", "fold", "FDR"))
  cat(strrep("-", 85), "\n")
  for (i in seq_len(nrow(d))) {
    cat(sprintf("%-55s %4d %4d %6.2f %10.2e\n",
                substr(d$set[i], 1, 55),
                d$size[i], d$overlap[i], d$fold[i], d$fdr[i]))
  }
}

cat("\n", strrep("=", 85), "\n", sep = "")
cat("GROUP: STABLE CORE (I2 < 10%)  (n = ", length(stable_genes), ")\n", sep = "")
cat(strrep("=", 85), "\n", sep = "")

for (cn in names(collections)) {
  print_top(report[[paste0("stable_core_", cn)]], cn, n = 10)
}

# ── 6. Сводка: сколько наборов значимо ───────────────────────────────────
summ <- do.call(rbind, lapply(names(report), function(k) {
  d <- report[[k]]
  data.frame(
    analysis   = k,
    group      = "stable_core",
    collection = d$collection[1],
    n_tested   = nrow(d),
    n_fdr05    = sum(d$fdr < CFG$gsea_fdr, na.rm = TRUE),
    min_fdr    = signif(min(d$fdr, na.rm = TRUE), 3),
    top_set    = d$set[which.min(d$fdr)],
    stringsAsFactors = FALSE
  )
}))

cat("\n", strrep("=", 85), "\n", sep = "")
cat("SUMMARY: number of significant sets (FDR < 0.05)\n")
cat(strrep("=", 85), "\n", sep = "")
print(summ, row.names = FALSE)

# ── 7. Сохранение ────────────────────────────────────────────────────────
flat <- do.call(rbind, lapply(report, function(d) {
  d[, c("group", "collection", "set", "size", "overlap",
        "fold", "pval", "fdr", "genes")]
}))
rownames(flat) <- NULL

# ИСПРАВЛЕНО: Привели названия файлов в соответствие с номером скрипта (10)
write.csv(flat, file.path(CFG$dir_out, "10_ora_components_all.csv"),
          row.names = FALSE)
write.csv(summ, file.path(CFG$dir_out, "10_ora_components_summary.csv"),
          row.names = FALSE)

message("\nСохранено:")
message("  results/10_ora_components_all.csv")
message("  results/10_ora_components_summary.csv")