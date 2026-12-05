# =============================================================================
# 06_enrichment.R — функциональное обогащение консенсусной сигнатуры.
#
#   6.1  GSEA по pooled effect (ранжирование по z = g/se)
#   6.2  ORA консенсусной сигнатуры (up и down отдельно)
#   6.3  GSEA по I² (нестабильные процессы)
#   6.4  Воспроизводимые vs лабильные гены
# =============================================================================

source("config.R")
source("lib_enrich.R")

suppressPackageStartupMessages({
  library(data.table)
})

meta_file <- file.path(CFG$dir_out, "04_meta_main.rds")
if (!file.exists(meta_file)) stop("Нет ", meta_file, ". Сначала выполните шаг 4.")

meta <- readRDS(meta_file)
meta <- meta[is.finite(meta$g) & is.finite(meta$se), ]
message("Генов в синтезе: ", nrow(meta),
        "; в сигнатуре: ", sum(meta$consensus %in% TRUE))

universe <- unique(meta$gene)

# ── 1. Загрузка gene sets ────────────────────────────────────────────────
cache <- file.path(CFG$dir_out, "06_genesets.rds")

if (file.exists(cache)) {
  collections <- readRDS(cache)
  message("Наборы генов из кэша: ", paste(names(collections), collapse = ", "))
} else {
  collections <- list()
  
 if (requireNamespace("msigdbr", quietly = TRUE)) {
  message("Загрузка msigdbr для Homo sapiens...")
  message("  версия msigdbr: ", as.character(packageVersion("msigdbr")))
  
  # Отдельная функция для загрузки одной коллекции
  load_collection <- function(spec) {
    parts <- strsplit(spec, ":", fixed = TRUE)[[1]]
    coll  <- parts[1]
    
    if (length(parts) == 1) {
      # Коллекция без подколлекции (H, C1, C6, ...)
      tryit <- try(msigdbr::msigdbr(species = "Homo sapiens", collection = coll),
                   silent = TRUE)
      if (!inherits(tryit, "try-error") && nrow(tryit) > 0) return(tryit)
    } else {
      sub <- paste(parts[-1], collapse = ":")
      # Пробуем разные варианты подколлекции
      candidates <- unique(c(
        sub,
        sub("^CP:", "", sub),   # "CP:REACTOME" → "REACTOME"
        sub("^GO:", "", sub)    # "GO:BP" → "BP"
      ))
      for (cand in candidates) {
        tryit <- try(msigdbr::msigdbr(species = "Homo sapiens",
                                      collection = coll,
                                      subcollection = cand),
                     silent = TRUE)
        if (!inherits(tryit, "try-error") && nrow(tryit) > 0) return(tryit)
      }
      # Fallback: вся коллекция целиком
      tryit <- try(msigdbr::msigdbr(species = "Homo sapiens", collection = coll),
                   silent = TRUE)
      if (!inherits(tryit, "try-error") && nrow(tryit) > 0) return(tryit)
    }
    
    # Fallback для старого msigdbr (< 10): category/subcategory
    tryit <- try(msigdbr::msigdbr(species = "Homo sapiens", category = spec),
                 silent = TRUE)
    if (!inherits(tryit, "try-error") && nrow(tryit) > 0) return(tryit)
    
    NULL
  }
  
  for (spec in CFG$gsea_collections) {
    df <- load_collection(spec)
    if (is.null(df)) {
      warning("Коллекция '", spec, "' не загрузилась")
      next
    }
    sets <- split(df$gene_symbol, df$gs_name)
    collections[[spec]] <- lapply(sets, unique)
    message("  ", spec, ": ", length(sets), " наборов")
  }
}
  
  if (length(collections) == 0)
    stop("Ни одна коллекция не загрузилась. Установите msigdbr или положите GMT в genesets/")
  
  saveRDS(collections, cache)
}

# ── 2. Ранжирования ──────────────────────────────────────────────────────
rankings <- list(
  effect = rank_metric(meta, CFG$gsea_rank),
  i2     = rank_metric(meta, "i2")
)

# ── 3. GSEA wrapper ──────────────────────────────────────────────────────
run_gsea <- function(stats, sets, label) {
  sets_f <- filter_sets(sets, names(stats),
                        CFG$gsea_min_size, CFG$gsea_max_size)
  if (length(sets_f) == 0) { message("  ", label, ": наборов не осталось"); return(NULL) }
  
  if (requireNamespace("fgsea", quietly = TRUE)) {
    set.seed(CFG$seed)
    r <- fgsea::fgseaMultilevel(
  pathways = sets_f,
  stats = stats,
  minSize = CFG$gsea_min_size,
  maxSize = CFG$gsea_max_size,
  eps = 0,
  nPermSimple = CFG$gsea_nperm,
  BPPARAM = BiocParallel::SerialParam()
)
    r <- as.data.frame(r)
    out <- data.frame(
      set = r$pathway, size = r$size, es = r$ES, nes = r$NES, pval = r$pval,
      leading_edge_n = lengths(r$leadingEdge),
      leading_edge = vapply(r$leadingEdge,
                            function(x) paste(x, collapse = "/"), character(1)),
      stringsAsFactors = FALSE
    )
  } else {
    message("  fgsea не установлен, используется permutation-GSEA")
    out <- gsea_perm(stats, sets_f, nperm = 1000,
                     min_size = CFG$gsea_min_size,
                     max_size = CFG$gsea_max_size,
                     seed = CFG$seed)
  }
  out$fdr <- p.adjust(out$pval, CFG$fdr_method)
  out[order(out$pval, -abs(out$nes)), ]
}

mark_redundant <- function(tab, thr = CFG$gsea_max_jaccard) {
  if (is.null(tab) || nrow(tab) == 0) return(tab)
  if (!"leading_edge" %in% names(tab)) { tab$representative <- NA; return(tab) }
  sig <- tab[!is.na(tab$fdr) & tab$fdr < CFG$gsea_fdr &
             !is.na(tab$leading_edge), ]
  if (!nrow(sig)) { tab$representative <- FALSE; return(tab) }
  mem <- strsplit(sig$leading_edge, "/", fixed = TRUE)
  names(mem) <- sig$set
  keep <- prune_redundant(mem, sig$fdr, max_jaccard = thr)
  tab$representative <- tab$set %in% keep
  tab
}

report <- list()

# ── 6.1 GSEA по pooled effect ────────────────────────────────────────────
message("\n[6.1] GSEA на pooled effect (метрика: ", CFG$gsea_rank, ")")
for (cn in names(collections)) {
  message("  Коллекция ", cn)
  r <- mark_redundant(run_gsea(rankings$effect, collections[[cn]], cn))
  if (!is.null(r)) { r$collection <- cn; r$analysis <- "gsea_effect" }
  report[[paste0("gsea_", cn)]] <- r
}

# ── 6.2 ORA консенсусной сигнатуры ──────────────────────────────────────
message("\n[6.2] ORA консенсусной сигнатуры")
sig <- meta[meta$consensus %in% TRUE, ]
up  <- sig$gene[sig$g > 0]
dn  <- sig$gene[sig$g < 0]
message("  Up: ", length(up), "; Down: ", length(dn))

for (cn in names(collections)) {
  sets_u <- filter_sets(collections[[cn]], universe,
                        CFG$gsea_min_size, CFG$gsea_max_size)
  if (length(sets_u) == 0) next
  for (dir in c("up", "down")) {
    hits <- if (dir == "up") up else dn
    r <- ora(hits, sets_u, universe, CFG$fdr_method)
    if (nrow(r) == 0) next
    r$collection <- cn
    r$analysis <- paste0("ora_", dir)
    # отсев избыточных терминов по overlap-генам
    mem <- strsplit(r$genes, "/", fixed = TRUE); names(mem) <- r$set
    sig_rows <- !is.na(r$fdr) & r$fdr < CFG$gsea_fdr
    keep <- if (sum(sig_rows) > 0)
      prune_redundant(mem[sig_rows], r$fdr[sig_rows], CFG$gsea_max_jaccard)
    else character(0)
    r$representative <- r$set %in% keep
    report[[paste0("ora_", dir, "_", cn)]] <- r
  }
}

# ── 6.3 GSEA по I² ───────────────────────────────────────────────────────
message("\n[6.3] GSEA на I² (post hoc)")
for (cn in names(collections)) {
  r <- mark_redundant(run_gsea(rankings$i2, collections[[cn]], cn))
  if (!is.null(r)) { r$collection <- cn; r$analysis <- "gsea_i2" }
  report[[paste0("gsea_i2_", cn)]] <- r
}

# ── 6.4 Воспроизводимые vs лабильные ────────────────────────────────────
message("\n[6.4] Воспроизводимые vs лабильные гены (post hoc)")
if (!all(c("pi_lb", "pi_ub") %in% names(sig))) {
  message("  нет интервалов предсказания — пропуск")
} else {
  sig$reproducible <- !(sig$pi_lb < 0 & sig$pi_ub > 0)
  message("  Воспроизводимых: ", sum(sig$reproducible), " из ", nrow(sig))
  
  cov <- data.frame(gene = sig$gene, abs_g = abs(sig$g), k = sig$k)
  
  for (cn in names(collections)) {
    sets_s <- filter_sets(collections[[cn]], sig$gene,
                          CFG$ora_min_size_in_signature, CFG$gsea_max_size)
    if (length(sets_s) < 5) {
      message("  ", cn, ": наборов < 5, пропуск")
      next
    }
    raw <- ora(sig$gene[sig$reproducible], sets_s, sig$gene, CFG$fdr_method)
    adj <- try(ora_adjusted(sig$gene[sig$reproducible], sets_s, sig$gene,
                            covariates = cov, fdr_method = CFG$fdr_method),
               silent = TRUE)
    if (inherits(adj, "try-error") || is.null(adj) || nrow(adj) == 0) {
      message("  ", cn, ": регрессия не сошлась")
      next
    }
    m <- merge(adj, raw[, c("set", "fold", "pval", "fdr")], by = "set",
               suffixes = c("", "_raw"))
    m$collection <- cn
    m$analysis <- "reproducible_vs_labile"
    report[[paste0("repro_", cn)]] <- m
    message("  ", cn, ": после |g|,k значимых — ", sum(m$fdr < CFG$gsea_fdr),
            " (без поправки ", sum(m$fdr_raw < CFG$gsea_fdr), ")")
  }
}

# ── 5. Сохранение ────────────────────────────────────────────────────────
report <- Filter(function(x) !is.null(x) && nrow(x) > 0, report)
saveRDS(report, file.path(CFG$dir_out, "06_enrichment.rds"))

common_cols <- c("analysis", "collection", "set", "size",
                 "nes", "fold", "or", "overlap", "pval", "fdr",
                 "pval_raw", "fdr_raw", "representative",
                 "leading_edge_n", "leading_edge", "genes")
flat <- do.call(rbind, lapply(report, function(d) {
  for (cc in setdiff(common_cols, names(d))) d[[cc]] <- NA
  d[, common_cols, drop = FALSE]
}))
rownames(flat) <- NULL
write.csv(flat, file.path(CFG$dir_out, "06_enrichment_all.csv"), row.names = FALSE)

sig_tab <- flat[!is.na(flat$fdr) & flat$fdr < CFG$gsea_fdr &
                (is.na(flat$representative) | flat$representative), ]
write.csv(sig_tab, file.path(CFG$dir_out, "06_enrichment_significant.csv"),
          row.names = FALSE)

# Сводка по анализам
summ <- do.call(rbind, lapply(names(report), function(nm) {
  d <- report[[nm]]
  data.frame(
    table = nm, analysis = d$analysis[1], collection = d$collection[1],
    n_sets = nrow(d),
    n_fdr05 = sum(d$fdr < CFG$gsea_fdr, na.rm = TRUE),
    min_fdr = signif(min(d$fdr, na.rm = TRUE), 3),
    stringsAsFactors = FALSE
  )
}))
write.csv(summ, file.path(CFG$dir_out, "06_enrichment_summary.csv"), row.names = FALSE)

message("\n=== Сводка по анализам ===")
print(summ, row.names = FALSE)

message("\nСохранено:")
message("  06_enrichment_all.csv")
message("  06_enrichment_significant.csv")
message("  06_enrichment_summary.csv")
message("  06_enrichment.rds")