# =============================================================================
# 04_meta_analysis.R — синтез: модель со случайными эффектами.
# =============================================================================

source("config.R")
source("lib_effectsize.R")
source("lib_meta.R")
suppressPackageStartupMessages(library(metafor))

es_all <- readRDS(file.path(CFG$dir_out, "03_effect_sizes.rds"))

# ── основной синтез ───────────────────────────────────────────────────────
message("=== Основной синтез (", CFG$meta_method, " + ", CFG$meta_test, ") ===")
meta_main <- run_meta(es_all$main)

# ── защита: не упёрлись ли p-значения в потолок ─────────────────────────
k_med <- median(meta_main$k, na.rm = TRUE)
if (CFG$meta_test == "knha" && min(meta_main$pval, na.rm = TRUE) > 1e-4) {
  warning("Минимальное p = ", signif(min(meta_main$pval, na.rm = TRUE), 3),
          " при медианном k = ", k_med, ". Knapp–Hartung ограничивает p снизу.")
}
message("Медианное число серий на ген: ", k_med,
        " (всего серий: ", length(unique(es_all$main$gse)), ")")

# ── консенсусная сигнатура ────────────────────────────────────────────────
n_cons <- sum(meta_main$consensus, na.rm = TRUE)
message("\nГенов в консенсусной сигнатуре: ", n_cons)
message("  устойчивых (I2 < 50%):     ",
        sum(meta_main$consensus & meta_main$i2_class == "stable", na.rm = TRUE))
message("  умеренно гетерогенных:     ",
        sum(meta_main$consensus & meta_main$i2_class == "moderate", na.rm = TRUE))
message("  выраженно гетерогенных:    ",
        sum(meta_main$consensus & meta_main$i2_class == "high", na.rm = TRUE))
message("  повышенных / сниженных:    ",
        sum(meta_main$consensus & meta_main$g > 0, na.rm = TRUE), " / ",
        sum(meta_main$consensus & meta_main$g < 0, na.rm = TRUE))

# ── распределение гетерогенности ─────────────────────────────────────────
sig <- meta_main[!is.na(meta_main$fdr) & meta_main$fdr < CFG$consensus$fdr, ]
het <- data.frame(
  metric = c("медиана I2 по значимым генам",
             "доля значимых с I2 > 75%",
             "доля значимых, у которых PI включает ноль",
             "медиана tau2 по значимым генам"),
  value = c(round(median(sig$I2, na.rm = TRUE), 1),
            round(mean(sig$I2 > 75, na.rm = TRUE), 3),
            round(mean(sig$pi_lb < 0 & sig$pi_ub > 0, na.rm = TRUE), 3),
            round(median(sig$tau2, na.rm = TRUE), 4)))
print(het, row.names = FALSE)

# ── сохранение ────────────────────────────────────────────────────────────
write.csv(meta_main, file.path(CFG$dir_out, "04_meta_all_genes.csv"),
          row.names = FALSE)
write.csv(meta_main[meta_main$consensus %in% TRUE, ],
          file.path(CFG$dir_out, "04_consensus_signature.csv"), row.names = FALSE)
write.csv(het, file.path(CFG$dir_out, "04_heterogeneity.csv"), row.names = FALSE)
saveRDS(meta_main, file.path(CFG$dir_out, "04_meta_main.rds"))

message("\nresults/04_meta_all_genes.csv (все гены)")
message("results/04_consensus_signature.csv (сигнатура)")
message("results/04_heterogeneity.csv (сводка гетерогенности)")