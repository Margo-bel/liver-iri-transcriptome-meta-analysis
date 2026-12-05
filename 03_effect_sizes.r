# =============================================================================
# 03_effect_sizes.R — пересчёт t-статистик в стандартизованные размеры эффекта.
# =============================================================================

source("config.R")
source("lib_effectsize.R")

de <- readRDS(file.path(CFG$dir_out, "02_de_per_series.rds"))

# ── функция для одной таблицы (main или alt) ──────────────────────────────
to_es <- function(tab, r = CFG$paired_r) {
  n <- nrow(tab)
  if (tab$design[1] == "paired") {
    e <- smd_paired(tab$t, n = tab$n1[1], r = r, df = tab$df)
  } else {
    e <- smd_twogroup(tab$t, n1 = tab$n1[1], n2 = tab$n2[1], df = tab$df)
  }
  data.frame(gene = tab$gene, gse = tab$gse, g = e$g, var = e$var, se = e$se,
             t = tab$t, df = tab$df, design = tab$design,
             platform_type = tab$platform_type,
             baseline_type = tab$baseline_type,
             reperfusion_context = tab$reperfusion_context,
             stringsAsFactors = FALSE)
}

# ── основной набор (r = 0.5, модерированная t) ────────────────────────────
es_main <- do.call(rbind, lapply(de, function(x) to_es(x$main)))

# ── вариант с обычной t (для sensitivity) ────────────────────────────────
es_alt <- do.call(rbind, lapply(names(de), function(g) {
  a <- de[[g]]$alt
  a$gse <- g
  a$platform_type <- de[[g]]$main$platform_type[1]
  a$baseline_type <- de[[g]]$main$baseline_type[1]
  a$reperfusion_context <- de[[g]]$main$reperfusion_context[1]
  to_es(a)
}))

# ── варианты по r (0.3, 0.5, 0.8) ────────────────────────────────────────
es_r <- lapply(CFG$paired_r_sens, function(r)
  do.call(rbind, lapply(de, function(x) to_es(x$main, r = r))))
names(es_r) <- paste0("r", CFG$paired_r_sens)

# ── сводка по сериям ──────────────────────────────────────────────────────
per_series <- do.call(rbind, lapply(split(es_main, es_main$gse), function(d)
  data.frame(gse = d$gse[1], n_genes = nrow(d),
             median_abs_g = round(median(abs(d$g), na.rm = TRUE), 3),
             q95_abs_g = round(quantile(abs(d$g), .95, na.rm = TRUE), 3),
             median_se = round(median(d$se, na.rm = TRUE), 3),
             design = d$design[1], platform = d$platform_type[1])))

print(per_series, row.names = FALSE)

# ── сколько генов в скольких сериях ──────────────────────────────────────
genes_per_k <- table(table(es_main$gene))
message("\nРаспределение генов по числу серий:")
print(genes_per_k)
message("Генов в >= ", CFG$min_series, " сериях: ",
        sum(table(es_main$gene) >= CFG$min_series))

# ── сохранение ────────────────────────────────────────────────────────────
write.csv(per_series, file.path(CFG$dir_out, "03_es_summary.csv"),
          row.names = FALSE)
saveRDS(list(main = es_main, alt = es_alt, by_r = es_r),
        file.path(CFG$dir_out, "03_effect_sizes.rds"))
message("results/03_es_summary.csv, results/03_effect_sizes.rds")