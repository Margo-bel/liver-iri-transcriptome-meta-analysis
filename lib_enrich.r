# =============================================================================
# lib_enrich.R — вспомогательные функции для обогащения.
# =============================================================================

# Чтение GMT-файла (на случай fallback)
read_gmt <- function(path) {
  lines <- readLines(path, warn = FALSE)
  sets <- list()
  for (line in lines) {
    parts <- strsplit(line, "\t", fixed = TRUE)[[1]]
    if (length(parts) < 3) next
    sets[[parts[1]]] <- unique(parts[-(1:2)])
  }
  sets
}

# Фильтрация наборов по размеру и пересечению с universe
filter_sets <- function(sets, universe, min_size, max_size) {
  universe <- unique(universe)
  sets <- lapply(sets, function(s) intersect(s, universe))
  sizes <- lengths(sets)
  sets[sizes >= min_size & sizes <= max_size]
}

# Ранжирующая метрика
rank_metric <- function(meta, metric) {
  v <- switch(metric,
    "z"           = meta$g / meta$se,
    "g"           = meta$g,
    "signed_logp" = sign(meta$g) * (-log10(pmax(meta$pval, .Machine$double.xmin))),
    "i2"          = meta$I2,
    stop("Unknown metric: ", metric)
  )
  names(v) <- meta$gene
  v <- v[is.finite(v)]
  sort(v, decreasing = TRUE)
}

# ORA (гипергеометрический тест)
ora <- function(hits, sets, universe, fdr_method = "BH") {
  universe <- unique(universe)
  hits <- intersect(hits, universe)
  n_universe <- length(universe)
  n_hits <- length(hits)
  
  res <- data.frame(
    set = character(0), size = integer(0), overlap = integer(0),
    fold = numeric(0), pval = numeric(0), genes = character(0),
    stringsAsFactors = FALSE
  )
  
  for (set_name in names(sets)) {
    set_genes <- intersect(sets[[set_name]], universe)
    set_size <- length(set_genes)
    if (set_size < 1) next
    overlap <- length(intersect(hits, set_genes))
    if (overlap == 0) next
    pval <- phyper(overlap - 1, set_size, n_universe - set_size, n_hits,
                   lower.tail = FALSE)
    expected <- n_hits * set_size / n_universe
    fold <- overlap / expected
    res <- rbind(res, data.frame(
      set = set_name, size = set_size, overlap = overlap,
      fold = fold, pval = pval,
      genes = paste(intersect(hits, set_genes), collapse = "/"),
      stringsAsFactors = FALSE
    ))
  }
  
  if (nrow(res) == 0) return(res)
  res$fdr <- p.adjust(res$pval, method = fdr_method)
  res[order(res$pval), ]
}

# GSEA на перестановках (fallback, если нет fgsea)
gsea_perm <- function(stats, sets, nperm = 1000, min_size = 15,
                      max_size = 500, seed = 42) {
  set.seed(seed)
  N <- length(stats)
  
  compute_es <- function(set_genes) {
    in_set <- names(stats) %in% set_genes
    if (sum(in_set) < min_size) return(NA_real_)
    weights <- abs(stats) * in_set
    if (sum(weights) == 0) return(NA_real_)
    running <- cumsum(weights / sum(weights) - in_set / N)
    es_max <- max(running); es_min <- min(running)
    if (abs(es_max) > abs(es_min)) es_max else es_min
  }
  
  observed <- sapply(sets, compute_es)
  observed <- observed[!is.na(observed)]
  
  null_es <- matrix(NA_real_, nrow = length(observed), ncol = nperm)
  for (i in seq_len(nperm)) {
    shuffled <- stats[sample.int(N, N)]
    names(shuffled) <- names(stats)
    null_es[, i] <- sapply(names(observed), function(s)
      compute_es(sets[[s]]))
  }
  
  res <- data.frame(
    set = names(observed),
    size = sapply(names(observed), function(s)
      sum(names(stats) %in% sets[[s]])),
    es = as.numeric(observed), nes = NA_real_, pval = NA_real_,
    stringsAsFactors = FALSE
  )
  
  for (i in seq_len(nrow(res))) {
    null_i <- null_es[i, ]; null_i <- null_i[!is.na(null_i)]
    if (length(null_i) < 10) next
    if (res$es[i] >= 0) {
      null_use <- null_i[null_i >= 0]
      if (length(null_use) < 5) next
      res$pval[i] <- (sum(null_use >= res$es[i]) + 1) / (length(null_use) + 1)
      res$nes[i] <- res$es[i] / mean(null_use)
    } else {
      null_use <- null_i[null_i < 0]
      if (length(null_use) < 5) next
      res$pval[i] <- (sum(null_use <= res$es[i]) + 1) / (length(null_use) + 1)
      res$nes[i] <- res$es[i] / abs(mean(null_use))
    }
  }
  
  res$fdr <- p.adjust(res$pval, method = "BH")
  res$leading_edge <- NA_character_
  res$leading_edge_n <- NA_integer_
  res[order(res$pval), ]
}

# Оценка «пола» p-значений при перестановках
perm_p_floor <- function(nperm, n_tests) {
  p_floor <- 1 / (nperm + 1)
  min_fdr <- min(p_floor * n_tests, 1)
  list(p_floor = p_floor, min_fdr = min_fdr, adequate = min_fdr < 0.05)
}

# Отсев избыточных терминов по Jaccard ведущего края
prune_redundant <- function(terms, pvals, max_jaccard = 0.5) {
  ord <- order(pvals)
  keep <- integer(0)
  for (i in ord) {
    if (length(keep) == 0) { keep <- c(keep, i); next }
    red <- FALSE
    for (j in keep) {
      a <- terms[[i]]; b <- terms[[j]]
      if (length(a) == 0 || length(b) == 0) next
      jac <- length(intersect(a, b)) / length(union(a, b))
      if (jac >= max_jaccard) { red <- TRUE; break }
    }
    if (!red) keep <- c(keep, i)
  }
  names(terms)[keep]
}

# ORA с поправкой на |g| и k (логистическая регрессия)
ora_adjusted <- function(hits, sets, universe, covariates, fdr_method = "BH") {
  universe <- unique(universe)
  hits <- intersect(hits, universe)
  
  keep <- !is.na(covariates$abs_g) & !is.na(covariates$k)
  cov <- covariates[keep, ]
  universe_clean <- intersect(universe, cov$gene)
  
  res <- data.frame(set = character(0), or = numeric(0),
                    pval = numeric(0), fdr = numeric(0),
                    stringsAsFactors = FALSE)
  
  for (set_name in names(sets)) {
    set_genes <- intersect(sets[[set_name]], universe_clean)
    if (length(set_genes) < 5) next
    
    in_set <- universe_clean %in% set_genes
    is_hit <- universe_clean %in% hits
    if (sum(is_hit) < 3 || sum(in_set) < 3) next
    
    df <- data.frame(
      is_hit = as.integer(is_hit),
      in_set = as.integer(in_set),
      abs_g  = cov$abs_g[match(universe_clean, cov$gene)],
      k      = cov$k[match(universe_clean, cov$gene)]
    )
    
    fit <- try(suppressWarnings(
      glm(is_hit ~ in_set + poly(abs_g, 2) + poly(k, 2),
          family = binomial, data = df)), silent = TRUE)
    if (inherits(fit, "try-error")) next
    
    co <- summary(fit)$coefficients
    if (!"in_set" %in% rownames(co)) next
    
    res <- rbind(res, data.frame(
      set = set_name,
      or = exp(co["in_set", "Estimate"]),
      pval = co["in_set", "Pr(>|z|)"],
      stringsAsFactors = FALSE
    ))
  }
  
  if (nrow(res) == 0) return(res)
  res$fdr <- p.adjust(res$pval, method = fdr_method)
  res[order(res$pval), ]
}

# msigdbr совместимость (старый/новый API)
msigdbr_compat <- function(species, coll, subcoll = NULL) {
  args_new <- list(species = species, collection = coll)
  if (!is.null(subcoll)) args_new$subcollection <- subcoll
  out <- try(do.call(msigdbr::msigdbr, args_new), silent = TRUE)
  if (!inherits(out, "try-error")) return(out)
  
  args_old <- list(species = species, category = coll)
  if (!is.null(subcoll)) args_old$subcategory <- subcoll
  do.call(msigdbr::msigdbr, args_old)
}