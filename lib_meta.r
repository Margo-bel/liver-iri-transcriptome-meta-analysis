# =============================================================================
# lib_meta.R — синтез со случайными эффектами.
# Общая функция для шагов 4 и 5.
# =============================================================================

suppressPackageStartupMessages(library(metafor))

#' Синтез по одному набору размеров эффекта
#' @param es data.frame с колонками gene, gse, g, var
#' @param method "REML" (случайные эффекты) или "FE" (фиксированный)
#' @param test "z" (нормальный) или "knha" (Knapp–Hartung)
#' @param min_k минимальное число серий для гена
run_meta <- function(es, method = CFG$meta_method, test = CFG$meta_test,
                     min_k = CFG$min_series, verbose = TRUE) {
  es <- es[is.finite(es$g) & is.finite(es$var) & es$var > 0, ]
  by_gene <- split(seq_len(nrow(es)), es$gene)
  by_gene <- by_gene[lengths(by_gene) >= min_k]
  if (!length(by_gene))
    stop("Нет генов, представленных в >= ", min_k, " сериях")
  if (verbose) message("Генов к синтезу: ", length(by_gene))

  n <- length(by_gene)
  out <- data.frame(
    gene = names(by_gene), k = lengths(by_gene),
    g = NA_real_, se = NA_real_, ci_lb = NA_real_, ci_ub = NA_real_,
    pval = NA_real_, tau2 = NA_real_, I2 = NA_real_, QEp = NA_real_,
    pi_lb = NA_real_, pi_ub = NA_real_, direction_pct = NA_real_,
    stringsAsFactors = FALSE)

  tick <- max(1L, floor(n / 20))
  for (i in seq_len(n)) {
    idx <- by_gene[[i]]
    yi <- es$g[idx]; vi <- es$var[idx]
    fit <- try(suppressWarnings(
      if (method == "FE") rma.uni(yi = yi, vi = vi, method = "FE")
      else rma.uni(yi = yi, vi = vi, method = method, test = test)
    ), silent = TRUE)
    if (inherits(fit, "try-error")) next
    out$g[i] <- fit$beta[1]; out$se[i] <- fit$se
    out$ci_lb[i] <- fit$ci.lb; out$ci_ub[i] <- fit$ci.ub
    out$pval[i] <- fit$pval
    out$tau2[i] <- if (is.null(fit$tau2)) 0 else fit$tau2
    out$I2[i] <- if (is.null(fit$I2)) NA_real_ else fit$I2
    out$QEp[i] <- fit$QEp
    pi <- prediction_interval(fit$beta[1], fit$se, out$tau2[i], length(idx))
    out$pi_lb[i] <- pi[1]; out$pi_ub[i] <- pi[2]
    out$direction_pct[i] <- direction_concordance(yi, fit$beta[1])
    if (verbose && i %% tick == 0)
      message("  ", round(100 * i / n), " %")
  }

  out$fdr <- p.adjust(out$pval, method = CFG$fdr_method)
  out$i2_class <- i2_category(out$I2, CFG$i2_bounds)
  out <- apply_consensus(out, CFG$consensus)
  out[order(out$fdr, -abs(out$g)), ]
}