# =============================================================================
# lib_effectsize.R — чистые функции: размеры эффекта, свёртка зондов,
# критерии консенсуса. Зависимостей нет — только base R.
# =============================================================================

# ── Поправка Хеджеса на малую выборку ─────────────────────────────────────
hedges_J <- function(df) {
  stopifnot(all(df > 1))
  1 - 3 / (4 * df - 1)
}

# ── SMD для ПАРНОГО дизайна ───────────────────────────────────────────────
# t — t-статистика парного теста, n — число пар.
# d_w = t / sqrt(n) — стандартизованное среднее изменение.
# g = J * d_w * sqrt(2(1-r)) — приведение к шкале межгрупповой SMD.
smd_paired <- function(t, n, r = 0.5, df = NULL) {
  stopifnot(length(n) == 1L, n >= 2)
  if (is.null(df)) df <- n - 1
  J <- hedges_J(df)
  d_within <- t / sqrt(n)
  scale <- sqrt(2 * (1 - r))
  g <- J * d_within * scale
  v_within <- 1 / n + (d_within^2) / (2 * n)
  v <- (J^2) * v_within * (scale^2)
  list(g = g, var = v, se = sqrt(v), J = J, n = n, design = "paired")
}

# ── SMD для НЕПАРНОГО дизайна ─────────────────────────────────────────────
smd_twogroup <- function(t, n1, n2, df = NULL) {
  stopifnot(length(n1) == 1L, length(n2) == 1L, n1 >= 2, n2 >= 2)
  if (is.null(df)) df <- n1 + n2 - 2
  J <- hedges_J(df)
  d <- t * sqrt(1 / n1 + 1 / n2)
  g <- J * d
  v <- (n1 + n2) / (n1 * n2) + (g^2) / (2 * (n1 + n2))
  list(g = g, var = v, se = sqrt(v), J = J, n = n1 + n2, design = "twogroup")
}

# ── Свёртка зондов к символам генов ──────────────────────────────────────
# При нескольких зондах на ген берётся зонд с максимальной средней
# экспрессией (протокол, раздел H.2.1.4).
collapse_probes <- function(mat, symbols, method = c("maxvar", "maxmean")) {
  method <- match.arg(method)
  stopifnot(is.matrix(mat), nrow(mat) == length(symbols))
  keep <- !is.na(symbols) & nzchar(symbols)
  mat <- mat[keep, , drop = FALSE]
  symbols <- symbols[keep]
  score <- switch(method,
                  maxvar  = matrixStats_rowVars(mat),
                  maxmean = rowMeans(mat, na.rm = TRUE))
  ord <- order(symbols, -score, na.last = TRUE)
  first <- ord[!duplicated(symbols[ord])]
  out <- mat[first, , drop = FALSE]
  rownames(out) <- symbols[first]
  out[order(rownames(out)), , drop = FALSE]
}

# построчная дисперсия без matrixStats
matrixStats_rowVars <- function(x) {
  n <- rowSums(!is.na(x))
  m <- rowMeans(x, na.rm = TRUE)
  s <- rowSums((x - m)^2, na.rm = TRUE)
  ifelse(n > 1, s / (n - 1), NA_real_)
}

# ── Категория устойчивости по I² ─────────────────────────────────────────
i2_category <- function(i2, bounds = c(stable = 50, moderate = 75)) {
  ifelse(is.na(i2), NA_character_,
         ifelse(i2 < bounds[["stable"]],   "stable",
         ifelse(i2 < bounds[["moderate"]], "moderate", "high")))
}

# ── Доля серий с направлением, совпадающим с суммарным ────────────────────
direction_concordance <- function(g_per_series, g_summary) {
  ok <- !is.na(g_per_series)
  if (!any(ok)) return(NA_real_)
  sum(sign(g_per_series[ok]) == sign(g_summary)) / sum(ok)
}

# ── Критерии консенсусной сигнатуры ───────────────────────────────────────
apply_consensus <- function(df, cons) {
  stopifnot(all(c("g", "fdr", "direction_pct", "k") %in% names(df)))
  df$consensus <- with(df,
    !is.na(fdr) & fdr < cons$fdr &
    !is.na(g) & abs(g) >= cons$abs_g &
    !is.na(direction_pct) & direction_pct >= cons$direction_pct)
  df
}

# ── Интервал предсказания ────────────────────────────────────────────────
prediction_interval <- function(mu, se, tau2, k, level = 0.95) {
  if (is.na(k) || k < 3) return(c(NA_real_, NA_real_))
  tcrit <- stats::qt(1 - (1 - level) / 2, df = k - 2)
  half <- tcrit * sqrt(tau2 + se^2)
  c(mu - half, mu + half)
}