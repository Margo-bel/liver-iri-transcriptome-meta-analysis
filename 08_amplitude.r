# =============================================================================
# 08_ampitude.R — амплитудная гипотеза (главная новизна статьи).
#
# Идея: направление эффекта одинаково во всех когортах, но интенсивность
# (амплитуда) различается. Оцениваем один коэффициент c_s на когорту,
# калибруем эффекты и проверяем, снижается ли гетерогенность.
#
# =============================================================================

source("config.R")
source("lib_effectsize.R")
source("lib_meta.R")
suppressPackageStartupMessages({
  library(metafor); library(ggplot2)
})

# ── 1. Загрузка ──────────────────────────────────────────────────────────
es_all    <- readRDS(file.path(CFG$dir_out, "03_effect_sizes.rds"))
meta_main <- readRDS(file.path(CFG$dir_out, "04_meta_main.rds"))

# Приводим к чистому data.frame (на случай, если был data.table)
es_all$main <- as.data.frame(es_all$main)
es_all$alt  <- as.data.frame(es_all$alt)

sig_genes <- meta_main$gene[meta_main$consensus %in% TRUE]
es_sig    <- es_all$main[es_all$main$gene %in% sig_genes, ]
cohorts   <- sort(unique(es_sig$gse))

message("Сигнатура: ", length(sig_genes), " генов")
message("Когорты:   ", paste(cohorts, collapse = ", "))

# ── 2. Функция мета-анализа (base R, без коллизии var) ───────────────────
# ИСПОЛЬЗУЕМ DL (DerSimonian-Laird) вместо REML.
# Причина: DL — неитеративный метод моментов, который работает в десятки раз 
# быстрее REML. Для перестановочного теста (5040 перестановок) и 
# кросс-валидации это критически важно для скорости выполнения. 
# Основной метаанализ (04_meta_analysis.r) выполняется с REML
# ── 2. Функции мета-анализа ──────────────────────────────────────────────

# Основной расчет: REML
run_meta_reml <- function(dt) {
  run_meta(
    es = dt,
    method = "REML",
    test = "z",
    min_k = CFG$min_series,
    verbose = FALSE
  )
}

# Быстрый расчет: DL
# Используется в split-half, matched null и permutation test.
run_meta_dl <- function(dt, min_k = CFG$min_series) {

  dt <- as.data.frame(dt)

  keep <- is.finite(dt$g) &
    is.finite(dt$var) &
    dt$var > 0 &
    !is.na(dt$gene)

  dt <- dt[keep, ]

  by_gene <- split(seq_len(nrow(dt)), dt$gene)
  by_gene <- by_gene[lengths(by_gene) >= min_k]

  if (!length(by_gene)) {
    return(data.frame(
      gene = character(0),
      g = numeric(0),
      tau2 = numeric(0),
      i2 = numeric(0),
      k = integer(0)
    ))
  }

  res <- lapply(names(by_gene), function(gname) {

    idx <- by_gene[[gname]]
    yi  <- dt$g[idx]
    vi  <- dt$var[idx]

    fit <- try(
      suppressWarnings(
        rma.uni(yi = yi, vi = vi, method = "DL")
      ),
      silent = TRUE
    )

    if (inherits(fit, "try-error")) {
      return(data.frame(
        gene = gname,
        g = NA_real_,
        tau2 = NA_real_,
        i2 = NA_real_,
        k = length(idx)
      ))
    }

    data.frame(
      gene = gname,
      g = as.numeric(fit$b),
      tau2 = fit$tau2,
      i2 = fit$I2,
      k = fit$k
    )
  })

  do.call(rbind, res)
}
# ── 3. Leave-one-out pooled эффекты ──────────────────────────────────────
message("\n[1] Leave-one-out pooled эффекты...")
t0 <- Sys.time()
loo_pooled <- list()
for (s in cohorts) {
  fit <- run_meta_reml(es_sig[es_sig$gse != s, ])
  loo_pooled[[s]] <- fit[, c("gene", "g")]
  names(loo_pooled[[s]])[2] <- "g_loo"
  message("  без ", s, ": ", sum(!is.na(fit$g)), " генов")
}
message("  Время: ", round(difftime(Sys.time(), t0, units = "mins"), 1), " мин")

# ── 4. Оценка амплитудных коэффициентов c_s ──────────────────────────────
message("\n[2] Амплитудные коэффициенты c_s...")
coefs <- data.frame(gse = cohorts, c_hat = NA_real_, n = NA_integer_,
                    stringsAsFactors = FALSE)

for (s in cohorts) {
  d1 <- es_sig[es_sig$gse == s, c("gene", "g")]
  d2 <- loo_pooled[[s]]
  m  <- merge(d1, d2, by = "gene")
  m  <- m[is.finite(m$g) & is.finite(m$g_loo), ]
  if (nrow(m) < 10) {
    message("  ", s, ": мало генов (", nrow(m), "), пропуск")
    next
  }
  c_hat <- sum(m$g * m$g_loo) / sum(m$g_loo^2)
  coefs$c_hat[coefs$gse == s] <- c_hat
  coefs$n[coefs$gse == s]     <- nrow(m)
  message(sprintf("  %-12s c_hat = %.3f  (n = %d)", s, c_hat, nrow(m)))
}
print(coefs, row.names = FALSE)

# ── 5. Калибровка и сравнение tau² (base R) ──────────────────────────────
message("\n[3] Калибровка и сравнение tau²...")
meta_before <- run_meta_reml(es_sig)
tau2_before <- sum(meta_before$tau2, na.rm = TRUE)

es_cal <- merge(es_sig, coefs[, c("gse", "c_hat")], by = "gse")
es_cal$g_cal   <- es_cal$g   / es_cal$c_hat
es_cal$var_cal <- es_cal$var / (es_cal$c_hat^2)

es_cal_dt <- data.frame(gene = es_cal$gene,
                        g    = es_cal$g_cal,
                        var  = es_cal$var_cal)

meta_after <- run_meta_reml(es_cal_dt)
tau2_after <- sum(meta_after$tau2, na.rm = TRUE)

reduction <- 100 * (tau2_before - tau2_after) / tau2_before
message(sprintf("  Στ² до:    %.3f", tau2_before))
message(sprintf("  Στ² после: %.3f", tau2_after))
message(sprintf("  Удалено:   %.1f%%", reduction))

# ── 6. Градиент I² от |g| до/после ───────────────────────────────────────
message("\n[4] Градиент I² от |g|...")
compute_rho <- function(m) {
  d <- m[is.finite(m$g) & is.finite(m$I2), ]
  if (nrow(d) < 100) return(NA_real_)
  cor(abs(d$g), d$I2, method = "spearman")
}
rho_before <- compute_rho(meta_before)
rho_after  <- compute_rho(meta_after)
message(sprintf("  ρ(|g|, I²) до:    %.3f", rho_before))
message(sprintf("  ρ(|g|, I²) после: %.3f", rho_after))

# ── 7. Split-half cross-validation ───────────────────────────────────────
n_iter <- 50
message("\n[5] Split-half cross-validation (", n_iter, " итераций)...")
t0 <- Sys.time()
set.seed(CFG$seed)
reductions_cv <- numeric(n_iter)
all_genes <- unique(es_sig$gene)

for (i in seq_len(n_iter)) {
  genes_half <- sample(all_genes, floor(length(all_genes) / 2))
  genes_held <- setdiff(all_genes, genes_half)

  # Оценка коэффициентов на первой половине генов
  es_train <- es_sig[es_sig$gene %in% genes_half, ]
  coefs_tr <- data.frame(gse = cohorts, c_hat = NA_real_,
                         stringsAsFactors = FALSE)
  for (s in cohorts) {
    d1 <- es_train[es_train$gse == s, c("gene", "g")]
    d2 <- run_meta_dl(es_train[es_train$gse != s, ])[, c("gene", "g")]
    names(d2)[2] <- "g_loo"
    m <- merge(d1, d2, by = "gene")
    m <- m[is.finite(m$g) & is.finite(m$g_loo), ]
    if (nrow(m) > 50) {
      coefs_tr$c_hat[coefs_tr$gse == s] <-
        sum(m$g * m$g_loo) / sum(m$g_loo^2)
    }
  }

  # Применение на второй половине
  es_held <- es_sig[es_sig$gene %in% genes_held, ]
  es_held <- merge(es_held, coefs_tr[, c("gse", "c_hat")], by = "gse")
  es_held_cal <- data.frame(
    gene = es_held$gene,
    g    = es_held$g   / es_held$c_hat,
    var  = es_held$var / (es_held$c_hat^2)
  )

  tau2_b <- sum(run_meta_dl(es_held)$tau2, na.rm = TRUE)
  tau2_a <- sum(run_meta_dl(es_held_cal)$tau2, na.rm = TRUE)
  reductions_cv[i] <- 100 * (tau2_b - tau2_a) / tau2_b

  if (i %% 10 == 0) message("  итерация ", i, "/", n_iter)
}
message("  Время: ", round(difftime(Sys.time(), t0, units = "mins"), 1), " мин")
message(sprintf("  Медиана удаления τ²: %.1f%%",
                median(reductions_cv, na.rm = TRUE)))
message(sprintf("  95%% ДИ: [%.1f%%, %.1f%%]",
                quantile(reductions_cv, 0.025, na.rm = TRUE),
                quantile(reductions_cv, 0.975, na.rm = TRUE)))

# ── 8. Matched null ───────────────────────────────────────────────────────
message("\n[6] Matched null (", n_iter, " итераций)...")
t0 <- Sys.time()
set.seed(CFG$seed + 1)
reductions_null <- numeric(n_iter)
n_genes_null <- 500

for (i in seq_len(n_iter)) {
  g_true <- rnorm(n_genes_null, 0, 1)
  null_dt <- do.call(rbind, lapply(cohorts, function(s) {
    se_s <- runif(n_genes_null, 0.1, 0.4)
    data.frame(gene = paste0("g", seq_len(n_genes_null)),
               gse = s,
               g = g_true + rnorm(n_genes_null, 0, se_s),
               var = se_s^2,
               stringsAsFactors = FALSE)
  }))

  coefs_null <- data.frame(gse = cohorts, c_hat = NA_real_,
                           stringsAsFactors = FALSE)
  for (s in cohorts) {
    d1 <- null_dt[null_dt$gse == s, c("gene", "g")]
    d2 <- run_meta_dl(null_dt[null_dt$gse != s, ])[, c("gene", "g")]
    names(d2)[2] <- "g_loo"
    m <- merge(d1, d2, by = "gene")
    m <- m[is.finite(m$g) & is.finite(m$g_loo), ]
    if (nrow(m) > 50) {
      coefs_null$c_hat[coefs_null$gse == s] <-
        sum(m$g * m$g_loo) / sum(m$g_loo^2)
    }
  }

  null_cal <- merge(null_dt, coefs_null[, c("gse", "c_hat")], by = "gse")
  null_cal$g   <- null_cal$g   / null_cal$c_hat
  null_cal$var <- null_cal$var / (null_cal$c_hat^2)
  null_cal_dt  <- null_cal[, c("gene", "gse", "g", "var")]

  tau2_b <- sum(run_meta_dl(null_dt)$tau2, na.rm = TRUE)
  tau2_a <- sum(run_meta_dl(null_cal_dt)$tau2, na.rm = TRUE)
  reductions_null[i] <- 100 * (tau2_b - tau2_a) / tau2_b

  if (i %% 10 == 0) message("  итерация ", i, "/", n_iter)
}
message("  Время: ", round(difftime(Sys.time(), t0, units = "mins"), 1), " мин")
message(sprintf("  Медиана на null: %.2f%%",
                median(reductions_null, na.rm = TRUE)))
message(sprintf("  97.5-й процентиль: %.2f%%",
                quantile(reductions_null, 0.975, na.rm = TRUE)))

# ── 9. Сводка и сохранение ────────────────────────────────────────────────
summ <- data.frame(
  metric = c("Στ² до", "Στ² после", "Удаление τ² (%)",
             "ρ(|g|, I²) до", "ρ(|g|, I²) после",
             "CV медиана (%)", "CV 2.5%", "CV 97.5%",
             "Null медиана (%)", "Null 97.5%"),
  value = c(tau2_before, tau2_after, reduction,
            rho_before, rho_after,
            median(reductions_cv, na.rm = TRUE),
            quantile(reductions_cv, 0.025, na.rm = TRUE),
            quantile(reductions_cv, 0.975, na.rm = TRUE),
            median(reductions_null, na.rm = TRUE),
            quantile(reductions_null, 0.975, na.rm = TRUE)))

message("\n=== ИТОГ ===")
print(summ, row.names = FALSE)

out <- list(coefs = coefs,
            tau2_before = tau2_before, tau2_after = tau2_after,
            reduction_pct = reduction,
            rho_before = rho_before, rho_after = rho_after,
            cv_median = median(reductions_cv, na.rm = TRUE),
            cv_ci = quantile(reductions_cv, c(0.025, 0.975), na.rm = TRUE),
            null_median = median(reductions_null, na.rm = TRUE),
            null_p975 = quantile(reductions_null, 0.975, na.rm = TRUE),
            reductions_cv = reductions_cv,
            reductions_null = reductions_null,
            n_iter = n_iter, n_null = n_iter)

saveRDS(out, file.path(CFG$dir_out, "08_amplitude.rds"))
write.csv(coefs, file.path(CFG$dir_out, "08_amplitude_coefs.csv"),
          row.names = FALSE)
write.csv(summ, file.path(CFG$dir_out, "08_amplitude_summary.csv"),
          row.names = FALSE)

# ── 10. Графики ──────────────────────────────────────────────────────────
coefs_plot <- coefs[!is.na(coefs$c_hat), ]
if (nrow(coefs_plot) > 0) {
  p1 <- ggplot(coefs_plot, aes(x = reorder(gse, c_hat), y = c_hat)) +
    geom_col(fill = "steelblue") +
    geom_hline(yintercept = 1, linetype = "dashed") +
    coord_flip() +
    labs(x = "", y = expression(hat(c)[s]),
         title = "Амплитудные коэффициенты по когортам") +
    theme_minimal()
  ggsave(file.path(CFG$dir_out, "08_amplitude_coefs.png"), p1,
         width = 7, height = 4, dpi = 150)
}

cv_df <- data.frame(reduction = c(reductions_cv, reductions_null),
                    type = rep(c("split-half", "null"),
                               c(length(reductions_cv),
                                 length(reductions_null))))
p2 <- ggplot(cv_df, aes(x = reduction, fill = type)) +
  geom_density(alpha = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(x = "Удаление τ² (%)", y = "Плотность",
       title = "Калибровка: split-half vs matched null") +
  theme_minimal()
ggsave(file.path(CFG$dir_out, "08_amplitude_cv.png"), p2,
       width = 7, height = 4, dpi = 150)



# ── 5a. Permutation test: случайное назначение коэффициентов когортам ──
#
# Проверяем, лучше ли фактическое соответствие c_hat -> cohort,
# чем случайное распределение тех же коэффициентов между когортами.
#
# Для 7 когорт: полный перебор 7! = 5040 перестановок.

message("\n[3a] Permutation test для амплитудных коэффициентов...")

# 1. Проверяем коэффициенты и порядок когорт
coefs_perm <- coefs[match(cohorts, coefs$gse), ]

if (anyNA(coefs_perm$c_hat) ||
    any(!is.finite(coefs_perm$c_hat)) ||
    any(coefs_perm$c_hat <= 0)) {
  stop("Permutation test остановлен: все c_hat должны быть конечными и положительными. Проверьте coefs.")
}

coef_values <- coefs_perm$c_hat
k_cohorts   <- length(cohorts)

message("  Число когорт: ", k_cohorts)
message("  Диапазон c_hat: ",
        paste(round(range(coef_values), 3), collapse = " - "))


# 2. Быстрый расчет суммы tau² по формуле DerSimonian-Laird
#    tau² = max(0, (Q - (k-1)) / C)
#    C = sum(w) - sum(w²) / sum(w)

sum_tau2_dl_fast <- function(dt, min_k = CFG$min_series) {

  dt <- as.data.frame(dt)

  keep <- is.finite(dt$g) &
    is.finite(dt$var) &
    dt$var > 0 &
    !is.na(dt$gene)

  dt <- dt[keep, ]

  if (nrow(dt) == 0) return(0)

  by_gene <- split(seq_len(nrow(dt)), dt$gene)
  by_gene <- by_gene[lengths(by_gene) >= min_k]

  if (length(by_gene) == 0) return(0)

  tau2_values <- vapply(by_gene, function(idx) {

    yi <- dt$g[idx]
    vi <- dt$var[idx]
    wi <- 1 / vi

    if (any(!is.finite(wi))) return(NA_real_)

    sw <- sum(wi)
    if (!is.finite(sw) || sw <= 0) return(NA_real_)

    mu_fixed <- sum(wi * yi) / sw

    Q <- sum(wi * (yi - mu_fixed)^2)
    C <- sw - sum(wi^2) / sw

    if (!is.finite(Q) || !is.finite(C) || C <= 0) {
      return(NA_real_)
    }

    max(0, (Q - (length(idx) - 1)) / C)

  }, numeric(1))

  sum(tau2_values, na.rm = TRUE)
}


# 3. Проверяем, что быстрая формула воспроизводит metafor

tau2_before_fast <- sum_tau2_dl_fast(es_sig)

tau2_before_check <- sum(
  run_meta_dl(es_sig)$tau2,
  na.rm = TRUE
)

if (!isTRUE(all.equal(
  tau2_before_fast,
  tau2_before_check,
  tolerance = 1e-6
))) {
  stop("Быстрый расчет DL не совпал с metafor для исходных данных.")
}


# 4. Функция применения заданных коэффициентов к когортам

apply_amp_coefs <- function(dt, coef_map) {

  dt <- as.data.frame(dt)

  idx <- match(
    as.character(dt$gse),
    as.character(coef_map$gse)
  )

  if (anyNA(idx)) {
    stop("Не удалось сопоставить все когорты с коэффициентами.")
  }

  cc <- coef_map$c_hat[idx]

  if (any(!is.finite(cc)) || any(cc <= 0)) {
    stop("Обнаружены некорректные коэффициенты.")
  }

  data.frame(
    gene = dt$gene,
    g = dt$g / cc,
    var = dt$var / (cc^2)
  )
}


# 5. Наблюдаемое снижение гетерогенности
#    (при фактическом соответствии коэффициентов когортам)

observed_map <- data.frame(
  gse = cohorts,
  c_hat = coef_values
)

observed_cal <- apply_amp_coefs(es_sig, observed_map)

tau2_after_fast <- sum_tau2_dl_fast(observed_cal)

tau2_after_check <- sum(
  run_meta_dl(observed_cal)$tau2,
  na.rm = TRUE
)

if (!isTRUE(all.equal(
  tau2_after_fast,
  tau2_after_check,
  tolerance = 1e-6
))) {
  stop("Быстрый расчет DL не совпал с metafor после калибровки.")
}

reduction_observed <- 100 *
  (tau2_before_fast - tau2_after_fast) / tau2_before_fast

message(sprintf(
  "  Наблюдаемое снижение Σtau²: %.2f%%",
  reduction_observed
))


# 6. Функция генерации перестановок индексов

make_permutations <- function(x) {

  if (length(x) == 1L) {
    return(matrix(x, nrow = 1L))
  }

  out <- lapply(seq_along(x), function(i) {
    rest <- make_permutations(x[-i])
    cbind(x[i], rest)
  })

  do.call(rbind, out)
}


# 7. Полный перебор или Monte Carlo

set.seed(CFG$seed + 2)

n_all_permutations <- factorial(k_cohorts)
max_exact <- 50000

if (n_all_permutations <= max_exact) {

  message("  Используем полный перебор: ",
          n_all_permutations, " перестановок")

  perm_indices <- make_permutations(seq_len(k_cohorts))
  exact_test <- TRUE

} else {

  n_perm_mc <- 9999

  message("  Полный перебор слишком велик.")
  message("  Используем Monte Carlo: ", n_perm_mc,
          " случайных перестановок")

  perm_indices <- t(replicate(
    n_perm_mc,
    sample.int(k_cohorts)
  ))

  exact_test <- FALSE
}


# 8. Применяем случайно переставленные коэффициенты

reductions_perm <- numeric(nrow(perm_indices))

t0_perm <- Sys.time()

for (b in seq_len(nrow(perm_indices))) {

  # Сохраняем сами значения коэффициентов,
  # меняем только их назначение когортам
  map_b <- data.frame(
    gse = cohorts,
    c_hat = coef_values[perm_indices[b, ]]
  )

  cal_b <- apply_amp_coefs(es_sig, map_b)

  tau2_b <- sum_tau2_dl_fast(cal_b)

  reductions_perm[b] <- 100 *
    (tau2_before_fast - tau2_b) / tau2_before_fast

  if (b %% 250 == 0) {
    message("  Перестановка ", b, "/",
            nrow(perm_indices))
  }
}

message("  Время: ",
        round(difftime(Sys.time(), t0_perm,
                       units = "mins"), 1), " мин")


# 9. Перестановочное p-value
#
# Односторонняя гипотеза:
# фактические коэффициенты дают большее снижение tau²,
# чем случайное назначение этих же коэффициентов.

if (exact_test) {

  p_perm_value <- mean(
    reductions_perm >= reduction_observed - 1e-10,
    na.rm = TRUE
  )

} else {

  p_perm_value <- (
    1 + sum(
      reductions_perm >= reduction_observed - 1e-10,
      na.rm = TRUE
    )
  ) / (length(reductions_perm) + 1)
}


# 10. Сводка результатов

perm_summary <- data.frame(
  metric = c(
    "Observed reduction (%)",
    "Random median (%)",
    "Random 2.5% (%)",
    "Random 97.5% (%)",
    "Random 99% (%)",
    "Permutation p-value",
    "Number of permutations"
  ),

  value = c(
    reduction_observed,
    median(reductions_perm, na.rm = TRUE),
    quantile(reductions_perm, 0.025, na.rm = TRUE),
    quantile(reductions_perm, 0.975, na.rm = TRUE),
    quantile(reductions_perm, 0.99, na.rm = TRUE),
    p_perm_value,
    length(reductions_perm)
  )
)

message("\n=== PERMUTATION TEST ===")
print(perm_summary, row.names = FALSE)

message(sprintf(
  "\nНаблюдаемое снижение: %.2f%%",
  reduction_observed
))

message(sprintf(
  "Медиана случайного снижения: %.2f%%",
  median(reductions_perm, na.rm = TRUE)
))

message(sprintf(
  "97.5-й процентиль случайного снижения: %.2f%%",
  quantile(reductions_perm, 0.975, na.rm = TRUE)
))

message(sprintf(
  "Permutation p-value: %.5f",
  p_perm_value
))


# 11. Сохраняем результаты

perm_result <- list(
  observed_reduction = reduction_observed,
  random_reductions = reductions_perm,
  p_value = p_perm_value,
  exact_test = exact_test,
  n_permutations = length(reductions_perm),
  coefficients = observed_map,
  summary = perm_summary
)

saveRDS(
  perm_result,
  file.path(CFG$dir_out, "08_amplitude_permutation.rds")
)

write.csv(
  perm_summary,
  file.path(CFG$dir_out, "08_amplitude_permutation_summary.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(reduction = reductions_perm),
  file.path(CFG$dir_out, "08_amplitude_permutation_distribution.csv"),
  row.names = FALSE
)


# 12. График нулевого распределения

perm_plot_df <- data.frame(
  reduction = reductions_perm
)

p_perm_plot <- ggplot(
  perm_plot_df,
  aes(x = reduction)
) +
  geom_histogram(
    bins = 45,
    fill = "grey75",
    color = "white"
  ) +
  geom_vline(
    xintercept = reduction_observed,
    color = "red",
    linewidth = 1.1,
    linetype = "dashed"
  ) +
  labs(
    x = "Снижение суммарной tau² (%)",
    y = "Число перестановок",
    title = "Фактические и случайные коэффициенты",
    subtitle = paste0(
      "Observed = ", round(reduction_observed, 2),
      "%; permutation p = ",
      signif(p_perm_value, 3)
    )
  ) +
  theme_minimal()

ggsave(
  file.path(CFG$dir_out, "08_amplitude_permutation.png"),
  p_perm_plot,
  width = 7,
  height = 5,
  dpi = 150
)

message("\nГотово. Файлы в results/:")
message("  08_amplitude.rds")
message("  08_amplitude_coefs.csv / .png")
message("  08_amplitude_summary.csv")
message("  08_amplitude_cv.png")
message("\nPermutation test завершен.")