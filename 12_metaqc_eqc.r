# ============================================================
# 12_metaqc_eqc.R
# EQC-like: functional consistency across transcriptomic cohorts
#
# Цель:
# Оценить сходство функциональных профилей ответа на
# ишемию-реперфузию между 7 когортами H1_transplant.
#
# Метод:
# 1. Используем парные DE-результаты (main) каждой когорты.
# 2. Ранжируем гены по signed t-statistic.
# 3. Выполняем GSEA по Hallmark отдельно для каждой когорты.
# 4. Сравниваем NES-векторы между когортами (Spearman).
#
# Важно:
# Это EQC-like оценка, а не точная реализация оригинального MetaQC.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(fgsea)
  library(pheatmap)
})

source("config.R")

# ------------------------------------------------------------
# 1. Загрузка данных
# ------------------------------------------------------------

de_file <- file.path(CFG$dir_out, "02_de_per_series.rds")
gs_file <- file.path(CFG$dir_out, "06_genesets.rds")

if (!file.exists(de_file)) {
  stop("Не найден файл: ", de_file)
}

if (!file.exists(gs_file)) {
  stop("Не найден файл: ", gs_file)
}

de <- readRDS(de_file)
gene_sets <- readRDS(gs_file)

if (!"H" %in% names(gene_sets)) {
  stop("В 06_genesets.rds не найден компонент H.")
}

hallmark <- gene_sets$H

if (!is.list(hallmark) || is.null(names(hallmark))) {
  stop("gene_sets$H должен быть именованным списком генов.")
}

# Используем только когорты, имеющиеся в DE-файле
cohorts <- names(de)

cat("\nКогорты:\n")
print(cohorts)

if (length(cohorts) < 3) {
  stop("Недостаточно когорт для оценки межкогортной согласованности.")
}

# ------------------------------------------------------------
# 2. Подготовка DE-результатов
# ------------------------------------------------------------

prepare_rank <- function(x, cohort_name) {

  if (!is.data.frame(x)) {
    stop("DE-результат не является data.frame: ", cohort_name)
  }

  required <- c("gene", "t")

  if (!all(required %in% names(x))) {
    stop(
      "В DE-результате ", cohort_name,
      " отсутствуют столбцы gene и/или t."
    )
  }

  dat <- x %>%
    transmute(
      gene = as.character(gene),
      t = as.numeric(t)
    ) %>%
    filter(
      !is.na(gene),
      gene != "",
      is.finite(t)
    )

  # Если один символ гена встречается несколько раз,
  # оставляем запись с максимальным абсолютным t.
  dat <- dat %>%
    group_by(gene) %>%
    slice_max(
      order_by = abs(t),
      n = 1,
      with_ties = FALSE
    ) %>%
    ungroup()

  if (anyDuplicated(dat$gene)) {
    stop("После удаления дубликатов остались повторяющиеся гены: ",
         cohort_name)
  }

  stats <- dat$t
  names(stats) <- dat$gene

  sort(stats, decreasing = TRUE)
}

ranks_all <- lapply(cohorts, function(cohort) {

  if (is.null(de[[cohort]]$main)) {
    stop("Нет компонента main для ", cohort)
  }

  prepare_rank(de[[cohort]]$main, cohort)
})

names(ranks_all) <- cohorts

cat("\nЧисло генов в ранжировании:\n")
print(sapply(ranks_all, length))

# ------------------------------------------------------------
# 3. Общий набор генов
# ------------------------------------------------------------

common_genes <- Reduce(
  intersect,
  lapply(ranks_all, names)
)

cat("\nОбщее число генов во всех когортах:",
    length(common_genes), "\n")

if (length(common_genes) < 1000) {
  warning("Общий набор генов неожиданно мал.")
}

# Одинаковая вселенная генов для всех когорт
ranks <- lapply(ranks_all, function(x) {
  x[common_genes]
})

# ------------------------------------------------------------
# 4. Подготовка Hallmark-наборов
# ------------------------------------------------------------

hallmark_common <- lapply(hallmark, function(x) {
  intersect(unique(as.character(x)), common_genes)
})

# Оставляем пути с не менее чем 15 генами
min_size <- 15

hallmark_common <- hallmark_common[
  lengths(hallmark_common) >= min_size
]

cat("\nЧисло Hallmark-путей после фильтрации:",
    length(hallmark_common), "\n")

if (length(hallmark_common) == 0) {
  stop("Нет Hallmark-путей с достаточным числом общих генов.")
}

cat("\nРазмеры Hallmark-наборов:\n")
print(summary(lengths(hallmark_common)))

# ------------------------------------------------------------
# 5. GSEA отдельно для каждой когорты
# ------------------------------------------------------------

run_gsea_cohort <- function(stats, pathways, cohort_name) {

  # Проверяем, что все ранжированные значения конечны
  stats <- stats[is.finite(stats)]

  # Удаляем возможные дубликаты имен
  stats <- stats[!duplicated(names(stats))]

  stats <- sort(stats, decreasing = TRUE)

  set.seed(123)

  res <- fgsea::fgseaMultilevel(
    pathways = pathways,
    stats = stats,
    minSize = min_size,
    maxSize = Inf,
    eps = 0,
    scoreType = "std"
  )

  res <- as.data.frame(res)

  res$cohort <- cohort_name

  res %>%
    select(
      cohort,
      pathway,
      size,
      ES,
      NES,
      pval,
      padj,
      leadingEdge
    ) %>%
    arrange(padj)
}

gsea_results <- lapply(cohorts, function(cohort) {

  cat("\nGSEA:", cohort, "\n")

  run_gsea_cohort(
    stats = ranks[[cohort]],
    pathways = hallmark_common,
    cohort_name = cohort
  )
})

names(gsea_results) <- cohorts

gsea_long <- bind_rows(gsea_results)

# ------------------------------------------------------------
# 6. Матрица NES
# ------------------------------------------------------------

nes_wide <- gsea_long %>%
  select(pathway, cohort, NES) %>%
  pivot_wider(
    names_from = cohort,
    values_from = NES
  )

nes_matrix <- as.matrix(
  nes_wide %>%
    select(all_of(cohorts))
)

rownames(nes_matrix) <- nes_wide$pathway

# Оставляем только пути, для которых NES рассчитан во всех когортах
complete_pathways <- rownames(nes_matrix)[
  apply(nes_matrix, 1, function(x) all(is.finite(x)))
]

nes_matrix <- nes_matrix[
  complete_pathways,
  ,
  drop = FALSE
]

cat("\nРазмер матрицы NES:\n")
print(dim(nes_matrix))

if (nrow(nes_matrix) < 10) {
  stop("Слишком мало общих путей с рассчитанными NES.")
}

# ------------------------------------------------------------
# 7. Попарная корреляция функциональных профилей
# ------------------------------------------------------------

eqc_cor <- cor(
  nes_matrix,
  method = "spearman",
  use = "pairwise.complete.obs"
)

cat("\nМатрица корреляций EQC-like:\n")
print(round(eqc_cor, 3))

# Средняя корреляция каждой когорты с остальными
# Диагональ исключаем, чтобы не учитывать собственную корреляцию = 1
diag(eqc_cor) <- NA_real_

eqc_summary <- data.frame(
  cohort = rownames(eqc_cor),
  mean_cor_with_other = rowMeans(
    eqc_cor,
    na.rm = TRUE
  ),
  median_cor_with_other = apply(
    eqc_cor,
    1,
    median,
    na.rm = TRUE
  )
)

cat("\nСводка EQC-like:\n")
print(eqc_summary)

# Общая средняя попарная корреляция
upper_cor <- eqc_cor[upper.tri(eqc_cor)]

overall_eqc_mean <- mean(upper_cor, na.rm = TRUE)
overall_eqc_median <- median(upper_cor, na.rm = TRUE)

cat("\nОбщая средняя попарная корреляция:",
    round(overall_eqc_mean, 3), "\n")

cat("Общая медианная попарная корреляция:",
    round(overall_eqc_median, 3), "\n")

# ------------------------------------------------------------
# 8. Дополнительная оценка: согласованность направления NES
# ------------------------------------------------------------

direction_matrix <- sign(nes_matrix)

direction_agreement <- matrix(
  NA_real_,
  nrow = length(cohorts),
  ncol = length(cohorts),
  dimnames = list(cohorts, cohorts)
)

for (i in seq_along(cohorts)) {
  for (j in seq_along(cohorts)) {

    valid <- is.finite(direction_matrix[, i]) &
      is.finite(direction_matrix[, j]) &
      direction_matrix[, i] != 0 &
      direction_matrix[, j] != 0

    direction_agreement[i, j] <- if (sum(valid) > 0) {
      mean(
        direction_matrix[valid, i] ==
          direction_matrix[valid, j]
      )
    } else {
      NA_real_
    }
  }
}

cat("\nСогласованность направления NES:\n")
print(round(direction_agreement, 3))

# ------------------------------------------------------------
# 9. График матрицы корреляций
# ------------------------------------------------------------

cor_plot <- as.data.frame(as.table(eqc_cor)) %>%
  rename(
    cohort1 = Var1,
    cohort2 = Var2,
    rho = Freq
  )

p_cor <- ggplot(
  cor_plot,
  aes(x = cohort1, y = cohort2, fill = rho)
) +
  geom_tile(color = "white") +
  geom_text(
    aes(label = ifelse(is.na(rho), "", sprintf("%.2f", rho))),
    size = 3.5
  ) +
  scale_fill_gradient2(
    low = "#B2182B",
    mid = "white",
    high = "#2166AC",
    midpoint = 0,
    limits = c(-1, 1),
    name = "Spearman rho"
  ) +
  coord_equal() +
  labs(
    title = "Functional profile consistency across cohorts",
    subtitle = "Spearman correlations of Hallmark NES vectors",
    x = NULL,
    y = NULL
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    panel.grid = element_blank()
  )

print(p_cor)


# ============================================================
# 10. Сохранение результатов
# ============================================================

out_dir <- file.path(CFG$dir_out, "metaqc_eqc")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Преобразуем список leadingEdge в обычный текстовый столбец
gsea_long_export <- gsea_long %>%
  mutate(
    leadingEdge = vapply(
      leadingEdge,
      function(x) paste(x, collapse = "/"),
      character(1)
    )
  )

# GSEA по когортам
write.csv(
  gsea_long_export,
  file.path(out_dir, "eqc_gsea_by_cohort.csv"),
  row.names = FALSE
)

# Матрица NES
write.csv(
  nes_matrix,
  file.path(out_dir, "eqc_nes_matrix.csv")
)

# Матрица корреляций
write.csv(
  eqc_cor,
  file.path(out_dir, "eqc_correlation_matrix.csv")
)

# Сводка по когортам
write.csv(
  eqc_summary,
  file.path(out_dir, "eqc_cohort_summary.csv"),
  row.names = FALSE
)

# Согласованность направления NES
write.csv(
  direction_agreement,
  file.path(out_dir, "eqc_direction_agreement.csv")
)

# График корреляций
ggsave(
  file.path(out_dir, "eqc_correlation_heatmap.png"),
  p_cor,
  width = 8,
  height = 7,
  dpi = 300
)

# Полный объект результатов
saveRDS(
  list(
    gsea_results = gsea_results,
    gsea_long = gsea_long,
    nes_matrix = nes_matrix,
    correlation = eqc_cor,
    summary = eqc_summary,
    direction_agreement = direction_agreement,
    common_genes = common_genes,
    hallmark = hallmark_common,
    overall_mean_correlation = overall_eqc_mean,
    overall_median_correlation = overall_eqc_median
  ),
  file.path(out_dir, "eqc_results.rds")
)

cat("\nРезультаты успешно сохранены в:", out_dir, "\n")

# ============================================================
# 11. Построение тепловой карты
# ============================================================

heatmap_data <- gsea_long %>%
  mutate(
    pathway = sub("^HALLMARK_", "", pathway),
    pathway = gsub("_", " ", pathway)
  ) %>%
  select(pathway, cohort, NES, padj) %>%
  mutate(
    significance = ifelse(padj < 0.05, "*", "")
  )

heatmap_data$cohort <- factor(
  heatmap_data$cohort,
  levels = cohorts
)

# Сортировка путей по среднему NES
pathway_order <- heatmap_data %>%
  group_by(pathway) %>%
  summarise(mean_abs_NES = mean(abs(NES), na.rm = TRUE)) %>%
  arrange(mean_abs_NES) %>%
  pull(pathway)

heatmap_data$pathway <- factor(
  heatmap_data$pathway,
  levels = pathway_order
)

p_hallmark <- ggplot(
  heatmap_data,
  aes(x = cohort, y = pathway, fill = NES)
) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(
    aes(label = significance),
    size = 3,
    color = "black"
  ) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    name = "NES"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    axis.text.y = element_text(size = 10),
    panel.grid = element_blank()
  ) +
  labs(
    title = "Hallmark Functional Profiles",
    subtitle = "GSEA by individual cohorts"
  )

print(p_hallmark)

ggsave(
  file.path(out_dir, "13_eqc_hallmark_heatmap.png"),
  p_hallmark,
  width = 6.5,
  height = 15,
  dpi = 300
)
