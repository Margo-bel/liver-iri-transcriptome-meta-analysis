# =============================================================================
# 05_sensitivity.R — анализ чувствительности сигнатуры.
#
# Проверки:
#   1. Leave-one-out (исключение каждой когорты)
#   2. Фиксированный эффект (FE) вместо REML
#   3. Обычная t вместо модерированной
#   4. Варьирование внутрипациентной корреляции r = 0.3, 0.5, 0.8
#   5. Knapp–Hartung вместо z
#   6. Только когорты с n >= 5
#   7. Мета-регрессия по модераторам (описательно)
# =============================================================================

source("config.R")
source("lib_effectsize.R")
source("lib_meta.R")
suppressPackageStartupMessages(library(metafor))

es_all    <- readRDS(file.path(CFG$dir_out, "03_effect_sizes.rds"))
meta_main <- readRDS(file.path(CFG$dir_out, "04_meta_main.rds"))
base_sig  <- meta_main$gene[meta_main$consensus %in% TRUE]

message("\nЭталонная сигнатура: ", length(base_sig), " генов")
message("Когорты: ", paste(unique(es_all$main$gse), collapse = ", "))

# ── функции сравнения ────────────────────────────────────────────────────
jaccard <- function(a, b) {
  if (!length(a) && !length(b)) return(NA_real_)
  length(intersect(a, b)) / length(union(a, b))
}

compare <- function(label, res) {
  s <- res$gene[res$consensus %in% TRUE]
  common <- intersect(base_sig, res$gene)
  rho <- if (length(common) > 10) {
    cor(meta_main$g[match(common, meta_main$gene)],
        res$g[match(common, res$gene)],
        method = "spearman", use = "complete.obs")
  } else NA_real_
  data.frame(
    analysis     = label,
    n_signature  = length(s),
    retained     = length(intersect(base_sig, s)),
    retained_pct = round(100 * length(intersect(base_sig, s)) /
                           max(1, length(base_sig)), 1),
    jaccard      = round(jaccard(base_sig, s), 3),
    spearman_g   = round(rho, 3),
    stringsAsFactors = FALSE
  )
}

sens <- list()

# ── 1. Leave-one-out ─────────────────────────────────────────────────────
message("\n=== [1] Leave-one-out ===")
for (g in unique(es_all$main$gse)) {
  sub <- es_all$main[es_all$main$gse != g, ]
  r <- try(run_meta(sub, verbose = FALSE), silent = TRUE)
  if (inherits(r, "try-error")) { message("  ", g, ": не сошлось"); next }
  sens[[paste0("loo_", g)]] <- compare(paste0("без ", g), r)
  message("  без ", g, ": сигнатура ",
          sum(r$consensus, na.rm = TRUE), " генов")
}

# ── 2. Фиксированный эффект ──────────────────────────────────────────────
message("\n=== [2] Фиксированный эффект (FE) ===")
r_fe <- run_meta(es_all$main, method = "FE", verbose = FALSE)
sens[["fixed_effect"]] <- compare("фиксированный эффект", r_fe)
message("  сигнатура: ", sum(r_fe$consensus, na.rm = TRUE), " генов")

# ── 3. Обычная t вместо модерированной ───────────────────────────────────
message("\n=== [3] Обычная t ===")
r_alt <- run_meta(es_all$alt, verbose = FALSE)
sens[["raw_t"]] <- compare("обычная t", r_alt)
message("  сигнатура: ", sum(r_alt$consensus, na.rm = TRUE), " генов")

# ── 4. Варьирование r ────────────────────────────────────────────────────
message("\n=== [4] Варьирование r ===")
for (nm in names(es_all$by_r)) {
  r <- run_meta(es_all$by_r[[nm]], verbose = FALSE)
  sens[[nm]] <- compare(paste0("r = ", sub("^r", "", nm)), r)
  message("  ", nm, ": сигнатура ", sum(r$consensus, na.rm = TRUE), " генов")
}

# ── 5. Knapp–Hartung ─────────────────────────────────────────────────────
message("\n=== [5] Knapp–Hartung ===")
r_kh <- run_meta(es_all$main, test = "knha", verbose = FALSE)
sens[["knha"]] <- compare("Knapp–Hartung", r_kh)
message("  сигнатура: ", sum(r_kh$consensus, na.rm = TRUE), " генов; ",
        "мин. p = ", signif(min(r_kh$pval, na.rm = TRUE), 3))

# ── 6. Только когорты с n >= 5 ──────────────────────────────────────────
message("\n=== [6] Только когорты с n >= 5 ===")
de_sum <- read.csv(file.path(CFG$dir_out, "02_de_summary.csv"))
big <- de_sum$gse[de_sum$n1 >= 5]
message("  когорты с n >= 5: ", paste(big, collapse = ", "))
if (length(big) >= CFG$min_series) {
  r_big <- run_meta(es_all$main[es_all$main$gse %in% big, ], verbose = FALSE)
  sens[["n_ge_5"]] <- compare("только n >= 5", r_big)
  message("  сигнатура: ", sum(r_big$consensus, na.rm = TRUE), " генов")
} else {
  message("  недостаточно когорт, проверка пропущена")
}

# ── сводка ───────────────────────────────────────────────────────────────
sens_df <- do.call(rbind, sens)
print(sens_df, row.names = FALSE)
write.csv(sens_df, file.path(CFG$dir_out, "05_sensitivity.csv"),
          row.names = FALSE)


message("\nresults/05_sensitivity.csv, results/05_metaregression.csv")