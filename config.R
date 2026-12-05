# =============================================================================
# config.R — все параметры анализа в одном месте.
# =============================================================================

CFG <- list(

  # ── пути ───────────────────────────────────────────────────────────────
  dir_data      = "data",                  # data/<GSE>/...
  dir_out       = "results",
  file_curation = "curated_samples.tsv",

  # ── вид ────────────────────────────────────────────────────────────────
  species       = "human",                 # human | mouse | rat

  # ── страта (может быть вектором для add-one-in анализа) ────────────────
  stratum       = c("H1_transplant"),      # основной прогон
  stratum_label = "H1_transplant",         # метка для аннотации

  # ── предобработка ──────────────────────────────────────────────────────
  probe_collapse      = "maxmean",         # протокол: зонд с макс. средней экспрессией
  outlier_iqr_k       = 3,                 # правило 3×IQR по PC1/PC2
  rnaseq_filter       = "filterByExpr",
  continuous_min_log2 = 1,                 # порог для FPKM/TPM

  # ── размер эффекта ─────────────────────────────────────────────────────
  es_source     = "moderated",             # t-статистика limma
  paired_r      = 0.5,                     # допущение о внутрипациентной корреляции
  paired_r_sens = c(0.3, 0.5, 0.8),        # для анализа чувствительности

  # ── синтез ─────────────────────────────────────────────────────────────
  meta_method    = "REML",                 # случайные эффекты
  meta_test      = "z",                    # основной критерий
  meta_test_sens = "knha",                 # Knapp–Hartung — только для sensitivity
  min_series     = 4,                      # ген должен быть в >= 4 сериях
  fdr_method     = "BH",

  # ── критерии консенсусной сигнатуры ────────────────────────────────────
  consensus = list(
    fdr           = 0.05,
    abs_g         = 0.5,
    direction_pct = 0.75
  ),

  # ── категории I² ───────────────────────────────────────────────────────
  i2_bounds = c(stable = 50, moderate = 75),

  # ── модераторы для мета-регрессии ──────────────────────────────────────
  moderators = c("platform_type", "baseline_type", "reperfusion_context",
                 "donor_type", "species"),

  # ── обогащение ─────────────────────────────────────────────────────────
  gsea_collections = c("H", "C2:CP:REACTOME", "C5:GO:BP"),
  gsea_fdr          = 0.05,
  gsea_rank         = "z",
  gsea_min_size     = 15,
  gsea_max_size     = 500,
  gsea_nperm        = 10000,
  ora_min_size_in_signature = 10,
  gsea_max_jaccard  = 0.5,

  # ── pathfindR ──────────────────────────────────────────────────────────
  pfr_gene_sets            = NULL,
  pfr_pin                  = NULL,
  pfr_min_gset_size        = 10,
  pfr_max_gset_size        = 300,
  pfr_p_threshold          = 0.05,
  pfr_enrichment_threshold = 0.05,
  pfr_search_method        = "GR",
  pfr_iterations           = 10,
  pfr_n_processes          = 1,
  pfr_cluster_method       = "hierarchical",
  pfr_top_terms            = 15,
  pfr_min_input            = 50,

  # ── воспроизводимость ──────────────────────────────────────────────────
  seed      = 20260901,
  n_threads = 4
)

dir.create(CFG$dir_out, showWarnings = FALSE, recursive = TRUE)
set.seed(CFG$seed)

# =============================================================================
# Переключатель прогона: H1 (по умолчанию) или H2 (pre-ischemia baseline).
# Запуск H2: Sys.setenv(RUN_LABEL = "H2_before_cold") перед source().
# =============================================================================
RUN_LABEL <- Sys.getenv("RUN_LABEL", "H1_transplant")

if (RUN_LABEL == "H2_before_cold") {
  CFG$stratum       <- c("H2_before_cold")
  CFG$stratum_label <- "H2_before_cold"
  CFG$min_series    <- 3          # в H2 только 3 когорты
  CFG$dir_out       <- "results_H2"
  dir.create(CFG$dir_out, showWarnings = FALSE, recursive = TRUE)
  message("=== H2 run: stratum = H2_before_cold, min_series = 3, dir_out = results_H2 ===")
} else {
  message("=== H1 run: stratum = H1_transplant, min_series = 4, dir_out = results ===")
}