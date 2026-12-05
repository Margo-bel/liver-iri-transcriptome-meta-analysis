
# =============================================================================
# 09_amplitude_genes.R
#
# Анализ изменения межкогортной гетерогенности после амплитудной
# калибровки ТОЛЬКО для генов консенсусной сигнатуры.
#
# I2 до и после рассчитывается одним методом — REML.
#
# Вход:
#   results/03_effect_sizes.rds
#   results/04_meta_main.rds
#   results/08_amplitude.rds
#
# Выход:
#   results/08_amplitude_consensus_all.csv
#   results/08_amplitude_consensus_summary.csv
#   results/heterogeneity_consensus_before_after.png
#   results/heterogeneity_consensus_before_after.pdf
# =============================================================================

source("config.R")
source("lib_effectsize.R")
source("lib_meta.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(grid)
})

# -----------------------------------------------------------------------------
# 1. Загрузка данных
# -----------------------------------------------------------------------------

es_file   <- file.path(CFG$dir_out, "03_effect_sizes.rds")
meta_file <- file.path(CFG$dir_out, "04_meta_main.rds")
amp_file  <- file.path(CFG$dir_out, "08_amplitude.rds")

for (f in c(es_file, meta_file, amp_file)) {
  if (!file.exists(f)) stop("Не найден файл: ", f)
}

es_all  <- readRDS(es_file)
meta_main <- readRDS(meta_file)
amp     <- readRDS(amp_file)

if (is.null(es_all$main))
  stop("В 03_effect_sizes.rds отсутствует компонент main")

if (is.null(amp$coefs))
  stop("В 08_amplitude.rds отсутствует компонент coefs")

es_all$main <- as.data.frame(es_all$main)
meta_main  <- as.data.frame(meta_main)
coefs      <- as.data.frame(amp$coefs)

# Проверка структуры
required_es <- c("gene", "gse", "g", "var")
required_meta <- c("gene", "consensus")
required_coefs <- c("gse", "c_hat")

if (!all(required_es %in% names(es_all$main)))
  stop("В es_all$main отсутствуют необходимые столбцы")

if (!all(required_meta %in% names(meta_main)))
  stop("В meta_main отсутствуют gene или consensus")

if (!all(required_coefs %in% names(coefs)))
  stop("В amp$coefs отсутствуют gse или c_hat")

if (anyDuplicated(coefs$gse))
  stop("В amp$coefs обнаружены повторяющиеся gse")

# -----------------------------------------------------------------------------
# 2. Выделение консенсусной сигнатуры
# -----------------------------------------------------------------------------

consensus_genes <- unique(
  meta_main$gene[!is.na(meta_main$consensus) &
                   meta_main$consensus == TRUE]
)

if (length(consensus_genes) == 0)
  stop("В meta_main не обнаружены гены консенсусной сигнатуры")

message("Генов в консенсусной сигнатуре: ",
        length(consensus_genes))

# -----------------------------------------------------------------------------
# 3. Подготовка данных только для консенсусных генов
# -----------------------------------------------------------------------------

es <- es_all$main %>%
  filter(gene %in% consensus_genes) %>%
  select(gene, gse, g, var) %>%
  mutate(
    g = as.numeric(g),
    var = as.numeric(var)
  ) %>%
  filter(
    !is.na(gene),
    !is.na(gse),
    is.finite(g),
    is.finite(var),
    var > 0
  )

es_cal <- es %>%
  inner_join(
    coefs %>% select(gse, c_hat),
    by = "gse"
  ) %>%
  mutate(c_hat = as.numeric(c_hat)) %>%
  filter(
    is.finite(c_hat),
    c_hat > 0
  ) %>%
  mutate(
    g_cal = g / c_hat,
    var_cal = var / (c_hat^2)
  )

if (nrow(es_cal) == 0)
  stop("После объединения с коэффициентами нет наблюдений")

if (anyDuplicated(es_cal[, c("gene", "gse")]))
  stop("Обнаружены повторяющиеся комбинации gene-gse")

message("Наблюдений после объединения: ", nrow(es_cal))
message("Когорт: ", length(unique(es_cal$gse)))
message("Генов с доступными данными: ",
        length(unique(es_cal$gene)))

# -----------------------------------------------------------------------------
# 4. Функция метаанализа REML
# -----------------------------------------------------------------------------

run_meta_reml <- function(dt, min_k = CFG$min_series) {

  dt <- as.data.frame(dt)

  result <- run_meta(
    es = dt,
    method = "REML",
    test = "z",
    min_k = min_k,
    verbose = FALSE
  )

  # Сохраняем прежнее имя столбца для совместимости
  # с последующими разделами скрипта
  result$i2 <- result$I2

  result
}

# -----------------------------------------------------------------------------
# 5. Метаанализ до и после калибровки
# -----------------------------------------------------------------------------

message("\nРасчет I2 до калибровки...")

meta_before <- run_meta_reml(
  data.frame(
    gene = es_cal$gene,
    g = es_cal$g,
    var = es_cal$var
  )
)

message("Генов до калибровки: ", nrow(meta_before))

message("\nРасчет I2 после калибровки...")

meta_after <- run_meta_reml(
  data.frame(
    gene = es_cal$gene,
    g = es_cal$g_cal,
    var = es_cal$var_cal
  )
)

message("Генов после калибровки: ", nrow(meta_after))

# -----------------------------------------------------------------------------
# 6. Сравнение I2
# -----------------------------------------------------------------------------

gene_heterogeneity <- inner_join(
  meta_before %>%
    select(
      gene,
      i2_before = i2,
      g_before = g,
      tau2_before = tau2,
      k_before = k
    ),
  meta_after %>%
    select(
      gene,
      i2_after = i2,
      g_after = g,
      tau2_after = tau2,
      k_after = k
    ),
  by = "gene"
) %>%
  mutate(
    delta_i2 = i2_before - i2_after,
    abs_g_before = abs(g_before)
  ) %>%
  filter(
    is.finite(i2_before),
    is.finite(i2_after),
    is.finite(delta_i2)
  )

if (nrow(gene_heterogeneity) == 0)
  stop("Нет генов для сравнения I2")

n_genes <- nrow(gene_heterogeneity)

message("\nГенов консенсусной сигнатуры в сравнении: ",
        n_genes)

# -----------------------------------------------------------------------------
# 7. Основные показатели изменения гетерогенности
# -----------------------------------------------------------------------------

n_decrease_10 <- sum(gene_heterogeneity$delta_i2 > 10)
n_increase_10 <- sum(gene_heterogeneity$delta_i2 < -10)
n_stable_10 <- sum(abs(gene_heterogeneity$delta_i2) <= 10)

n_decrease_20 <- sum(gene_heterogeneity$delta_i2 > 20)
n_increase_20 <- sum(gene_heterogeneity$delta_i2 < -20)

high_i2 <- gene_heterogeneity %>%
  filter(i2_before >= 50)

n_high_before <- nrow(high_i2)
n_high_became_low <- sum(high_i2$i2_after < 50)

# -----------------------------------------------------------------------------
# 8. Корреляции Spearman
# -----------------------------------------------------------------------------

safe_spearman <- function(x, y) {

  ok <- is.finite(x) & is.finite(y)

  if (sum(ok) < 3)
    return(c(rho = NA_real_, p = NA_real_))

  test <- suppressWarnings(
    cor.test(
      x[ok],
      y[ok],
      method = "spearman",
      exact = FALSE
    )
  )

  c(
    rho = unname(test$estimate),
    p = test$p.value
  )
}

cor_i2 <- safe_spearman(
  gene_heterogeneity$i2_before,
  gene_heterogeneity$delta_i2
)

cor_effect <- safe_spearman(
  gene_heterogeneity$abs_g_before,
  gene_heterogeneity$delta_i2
)

# -----------------------------------------------------------------------------
# 9. Суммарная tau2
# -----------------------------------------------------------------------------

sum_tau2_before <- sum(
  gene_heterogeneity$tau2_before,
  na.rm = TRUE
)

sum_tau2_after <- sum(
  gene_heterogeneity$tau2_after,
  na.rm = TRUE
)

reduction_tau2 <- if (sum_tau2_before > 0) {
  100 * (sum_tau2_before - sum_tau2_after) /
    sum_tau2_before
} else {
  NA_real_
}

# -----------------------------------------------------------------------------
# 10. Вывод результатов
# -----------------------------------------------------------------------------

cat("\n====================================================\n")
cat("КОНСЕНСУСНАЯ СИГНАТУРА: ИЗМЕНЕНИЕ ГЕТЕРОГЕННОСТИ\n")
cat("====================================================\n")

cat("\nВсего генов:", n_genes, "\n")

cat("\nПорог 10 процентных пунктов:\n")
cat(
  "Снижение I2:", n_decrease_10,
  sprintf("(%.1f%%)\n", 100 * n_decrease_10 / n_genes)
)
cat(
  "Повышение I2:", n_increase_10,
  sprintf("(%.1f%%)\n", 100 * n_increase_10 / n_genes)
)
cat(
  "Изменение в пределах ±10 п.п.:", n_stable_10,
  sprintf("(%.1f%%)\n", 100 * n_stable_10 / n_genes)
)

cat("\nПорог 20 процентных пунктов:\n")
cat(
  "Снижение I2:", n_decrease_20,
  sprintf("(%.1f%%)\n", 100 * n_decrease_20 / n_genes)
)
cat(
  "Повышение I2:", n_increase_20,
  sprintf("(%.1f%%)\n", 100 * n_increase_20 / n_genes)
)

cat("\nИсходное I2 >= 50%:\n")
cat("Генов:", n_high_before, "\n")
cat(
  "После калибровки I2 < 50%:",
  n_high_became_low,
  if (n_high_before > 0) {
    sprintf("(%.1f%%)\n",
            100 * n_high_became_low / n_high_before)
  } else {
    "\n"
  }
)

cat("\nКорреляция исходного I2 и delta_I2:\n")
cat(
  "Spearman rho =", round(cor_i2["rho"], 3),
  "; p =", format.pval(cor_i2["p"], digits = 3), "\n"
)

cat("\nКорреляция |g| и delta_I2:\n")
cat(
  "Spearman rho =", round(cor_effect["rho"], 3),
  "; p =", format.pval(cor_effect["p"], digits = 3), "\n"
)

cat("\nСуммарная tau2:\n")
cat("До:", round(sum_tau2_before, 3), "\n")
cat("После:", round(sum_tau2_after, 3), "\n")
cat("Снижение:", round(reduction_tau2, 1), "%\n")

# -----------------------------------------------------------------------------
# 11. Сохранение таблицы по генам
# -----------------------------------------------------------------------------

write.csv(
  gene_heterogeneity,
  file.path(
    CFG$dir_out,
    "08_amplitude_consensus_all.csv"
  ),
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# 12. Сводная таблица
# -----------------------------------------------------------------------------

summary_table <- data.frame(
  metric = c(
    "n_genes",
    "decrease_gt_10_n",
    "decrease_gt_10_percent",
    "increase_gt_10_n",
    "increase_gt_10_percent",
    "within_10_n",
    "within_10_percent",
    "decrease_gt_20_n",
    "decrease_gt_20_percent",
    "increase_gt_20_n",
    "increase_gt_20_percent",
    "initial_i2_ge_50_n",
    "initial_i2_ge_50_to_below_50_n",
    "initial_i2_ge_50_to_below_50_percent",
    "spearman_initial_i2_delta_i2",
    "spearman_initial_i2_delta_i2_p",
    "spearman_abs_g_delta_i2",
    "spearman_abs_g_delta_i2_p",
    "sum_tau2_before",
    "sum_tau2_after",
    "sum_tau2_reduction_percent"
  ),
  value = c(
    n_genes,
    n_decrease_10,
    100 * n_decrease_10 / n_genes,
    n_increase_10,
    100 * n_increase_10 / n_genes,
    n_stable_10,
    100 * n_stable_10 / n_genes,
    n_decrease_20,
    100 * n_decrease_20 / n_genes,
    n_increase_20,
    100 * n_increase_20 / n_genes,
    n_high_before,
    n_high_became_low,
    if (n_high_before > 0) {
      100 * n_high_became_low / n_high_before
    } else {
      NA_real_
    },
    cor_i2["rho"],
    cor_i2["p"],
    cor_effect["rho"],
    cor_effect["p"],
    sum_tau2_before,
    sum_tau2_after,
    reduction_tau2
  )
)

write.csv(
  summary_table,
  file.path(
    CFG$dir_out,
    "08_amplitude_consensus_summary.csv"
  ),
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# 13. Подготовка данных для рисунка
# -----------------------------------------------------------------------------

threshold <- 10

plot_data <- gene_heterogeneity %>%
  mutate(
    plot_class = case_when(
      delta_i2 > threshold  ~ "Decrease in heterogeneity",
      delta_i2 < -threshold ~ "Increase in heterogeneity",
      TRUE                  ~ "No significant changes"
    ),
    plot_class = factor(
      plot_class,
      levels = c(
        "Decrease in heterogeneity",
        "No significant changes",
        "Increase in heterogeneity"
      )
    )
  )

legend_data <- plot_data %>%
  count(plot_class, .drop = FALSE) %>%
  mutate(
    percent = 100 * n / sum(n),
    legend_label = sprintf(
      "%s (n = %d; %.1f%%)",
      plot_class, n, percent
    )
  )

legend_labels <- setNames(
  legend_data$legend_label,
  as.character(legend_data$plot_class)
)

# -----------------------------------------------------------------------------
# 14. График
# -----------------------------------------------------------------------------

p <- ggplot(
  plot_data,
  aes(
    x = i2_before,
    y = i2_after,
    color = plot_class
  )
) +

  geom_abline(
    intercept = 0,
    slope = 1,
    color = "grey25",
    linewidth = 0.7
  ) +

  geom_abline(
    intercept = 10,
    slope = 1,
    color = "grey50",
    linetype = "dashed",
    linewidth = 0.5
  ) +

  geom_abline(
    intercept = -10,
    slope = 1,
    color = "grey50",
    linetype = "dashed",
    linewidth = 0.5
  ) +

  geom_point(
    alpha = 0.5,
    size = 1.3
  ) +

  scale_color_manual(
    values = c(
      "Decrease in heterogeneity" = "#2878B5",
      "No significant changes" = "#A6A6A6",
      "Increase in heterogeneity" = "#D65F5F"
    ),
    labels = legend_labels,
    drop = FALSE
  ) +

  scale_x_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, 20),
    expand = c(0, 0)
  ) +

  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, 20),
    expand = c(0, 0)
  ) +

  coord_equal() +

  labs(
    x = expression(I^2 ~ "Before correction, %"),
    y = expression(I^2 ~ "After correction, %"),
    color = NULL
  ) +

  theme_classic(base_size = 13) +

  theme(
    axis.title = element_text(size = 13, color = "black"),
    axis.text = element_text(size = 11, color = "black"),
    legend.position = "bottom",
    legend.text = element_text(size = 10),
    legend.key.width = unit(0.8, "cm"),
    axis.line = element_line(linewidth = 0.5),
    axis.ticks = element_line(linewidth = 0.5),
    plot.margin = margin(10, 10, 10, 10)
  ) +

  guides(
    color = guide_legend(
      override.aes = list(
        alpha = 1,
        size = 3
      ),
      nrow = 2,
      byrow = TRUE
    )
  )

print(p)

# -----------------------------------------------------------------------------
# 15. Сохранение графика
# -----------------------------------------------------------------------------

ggsave(
  file.path(
    CFG$dir_out,
    "heterogeneity_consensus_before_after.png"
  ),
  plot = p,
  width = 8,
  height = 7,
  dpi = 600,
  bg = "white"
)

ggsave(
  file.path(
    CFG$dir_out,
    "heterogeneity_consensus_before_after.pdf"
  ),
  plot = p,
  width = 8,
  height = 7,
  device = cairo_pdf
)

message("\nАнализ консенсусной сигнатуры завершен.")
message("Сохранены:")
message("  08_amplitude_genes.csv")
message("  08_amplitude_genes_summary.csv")
message("  heterogeneity_consensus_before_after.png")
message("  heterogeneity_consensus_before_after.pdf")
