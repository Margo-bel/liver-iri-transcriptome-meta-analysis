# ============================================================
# 11_metaqc_iqc.r 
# IQC-LIKE: СОГЛАСОВАННОСТЬ ГЕН-СПЕЦИФИЧЕСКИХ ПРОФИЛЕЙ
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ------------------------------------------------------------
# 1. Загрузка размеров эффекта
# ------------------------------------------------------------

eff <- readRDS(file.path(CFG$dir_out, "03_effect_sizes.rds"))
eff_main <- eff$main

cohorts <- sort(unique(eff_main$gse))

cat("\nЧисло исходных наблюдений:", nrow(eff_main), "\n")
cat("Число когорт:", length(cohorts), "\n")

# ------------------------------------------------------------
# 2. Подготовка таблицы ген-специфических эффектов
# ------------------------------------------------------------

iqc_long <- eff_main %>%
  filter(
    gse %in% cohorts,
    !is.na(gene),
    !is.na(g),
    is.finite(g)
  ) %>%
  select(gene, gse, g) %>%
  group_by(gene, gse) %>%
  summarise(
    g = mean(g),
    .groups = "drop"
  )

# ------------------------------------------------------------
# 3. Формирование общей матрицы
# ------------------------------------------------------------

iqc_wide <- iqc_long %>%
  pivot_wider(
    names_from = gse,
    values_from = g
  )

# Оставляем только гены, представленные во всех когортах

iqc_wide <- iqc_wide %>%
  select(gene, all_of(cohorts)) %>%
  filter(if_all(all_of(cohorts), ~ is.finite(.x)))

iqc_matrix <- as.matrix(
  iqc_wide %>% select(all_of(cohorts))
)

rownames(iqc_matrix) <- iqc_wide$gene

cat("\nГенов в общей матрице:", nrow(iqc_matrix), "\n")
cat("Размер матрицы:",
    nrow(iqc_matrix), "x", ncol(iqc_matrix), "\n")

# ------------------------------------------------------------
# 4. Попарные корреляции профилей
# ------------------------------------------------------------

iqc_cor <- cor(
  iqc_matrix,
  method = "spearman",
  use = "pairwise.complete.obs"
)

cat("\nМАТРИЦА КОРРЕЛЯЦИЙ IQC-LIKE:\n")
print(round(iqc_cor, 3))

# ------------------------------------------------------------
# 5. Средняя и медианная корреляция для каждой когорты
# ------------------------------------------------------------

iqc_summary <- data.frame(
  cohort = cohorts,
  mean_cor = NA_real_,
  median_cor = NA_real_,
  min_cor = NA_real_,
  max_cor = NA_real_
)

for (i in seq_along(cohorts)) {

  vals <- iqc_cor[i, -i]

  iqc_summary$mean_cor[i] <- mean(vals, na.rm = TRUE)
  iqc_summary$median_cor[i] <- median(vals, na.rm = TRUE)
  iqc_summary$min_cor[i] <- min(vals, na.rm = TRUE)
  iqc_summary$max_cor[i] <- max(vals, na.rm = TRUE)
}

cat("\nСОГЛАСОВАННОСТЬ КАЖДОЙ КОГОРТЫ:\n")
print(iqc_summary)

# ------------------------------------------------------------
# 6. Общая межкогортная согласованность
# ------------------------------------------------------------

upper_values <- iqc_cor[upper.tri(iqc_cor)]

overall_iqc <- data.frame(
  n_cohorts = length(cohorts),
  n_genes = nrow(iqc_matrix),
  n_pairs = length(upper_values),
  mean_correlation = mean(upper_values, na.rm = TRUE),
  median_correlation = median(upper_values, na.rm = TRUE),
  min_correlation = min(upper_values, na.rm = TRUE),
  max_correlation = max(upper_values, na.rm = TRUE)
)

cat("\nОБЩАЯ ОЦЕНКА IQC-LIKE:\n")
print(overall_iqc)

# ------------------------------------------------------------
# 7. Согласованность направления эффекта
# ------------------------------------------------------------

iqc_direction <- matrix(
  NA_real_,
  nrow = length(cohorts),
  ncol = length(cohorts),
  dimnames = list(cohorts, cohorts)
)

for (i in seq_along(cohorts)) {
  for (j in seq_along(cohorts)) {

    if (i == j) {
      iqc_direction[i, j] <- 1
    } else {

      x <- iqc_matrix[, i]
      y <- iqc_matrix[, j]

      valid <- is.finite(x) & is.finite(y)

      iqc_direction[i, j] <- mean(
        sign(x[valid]) == sign(y[valid])
      )
    }
  }
}

cat("\nСОГЛАСОВАННОСТЬ НАПРАВЛЕНИЯ ЭФФЕКТА:\n")
print(round(iqc_direction, 3))

# ------------------------------------------------------------
# 8. Средняя согласованность направления по когортам
# ------------------------------------------------------------

direction_summary <- data.frame(
  cohort = cohorts,
  mean_direction_agreement = NA_real_,
  median_direction_agreement = NA_real_
)

for (i in seq_along(cohorts)) {

  vals <- iqc_direction[i, -i]

  direction_summary$mean_direction_agreement[i] <-
    mean(vals, na.rm = TRUE)

  direction_summary$median_direction_agreement[i] <-
    median(vals, na.rm = TRUE)
}

cat("\nСОГЛАСОВАННОСТЬ НАПРАВЛЕНИЯ ПО КОГОРТАМ:\n")
print(direction_summary)

# ------------------------------------------------------------
# 9. Тепловая карта корреляций
# ------------------------------------------------------------

iqc_plot_data <- as.data.frame(as.table(iqc_cor)) %>%
  rename(
    cohort1 = Var1,
    cohort2 = Var2,
    correlation = Freq
  )

p_iqc <- ggplot(
  iqc_plot_data,
  aes(x = cohort1, y = cohort2, fill = correlation)
) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(
    aes(label = sprintf("%.2f", correlation)),
    size = 3.5
  ) +
  scale_fill_gradient2(
    low = "#B2182B",
    mid = "white",
    high = "#2166AC",
    midpoint = 0,
    limits = c(-1, 1)
  ) +
  coord_fixed() +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    axis.title = element_blank(),
    panel.grid = element_blank()
  ) +
  labs(
    title = "IQC-like: inter-cohort consistency",
    fill = "Spearman ρ"
  )

print(p_iqc)

# ------------------------------------------------------------
# 10. Сохранение результатов
# ------------------------------------------------------------

out_dir <- CFG$dir_out

write.csv(
  iqc_wide,
  file.path(out_dir, "13_iqc_gene_effects_matrix.csv"),
  row.names = FALSE
)

write.csv(
  iqc_cor,
  file.path(out_dir, "13_iqc_correlation_matrix.csv")
)

write.csv(
  iqc_summary,
  file.path(out_dir, "13_iqc_cohort_summary.csv"),
  row.names = FALSE
)

write.csv(
  iqc_direction,
  file.path(out_dir, "13_iqc_direction_agreement_matrix.csv")
)

write.csv(
  direction_summary,
  file.path(out_dir, "13_iqc_direction_summary.csv"),
  row.names = FALSE
)

write.csv(
  overall_iqc,
  file.path(out_dir, "13_iqc_overall_summary.csv"),
  row.names = FALSE
)

ggsave(
  file.path(out_dir, "13_iqc_correlation_heatmap.png"),
  p_iqc,
  width = 8,
  height = 7,
  dpi = 300
)

saveRDS(
  list(
    gene_effects = iqc_wide,
    correlation = iqc_cor,
    cohort_summary = iqc_summary,
    direction_agreement = iqc_direction,
    direction_summary = direction_summary,
    overall = overall_iqc
  ),
  file.path(out_dir, "13_iqc_results.rds")
)

cat("\nIQC-LIKE: АНАЛИЗ ЗАВЕРШЁН.\n")