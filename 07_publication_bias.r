# =============================================================================
# 07_publication_bias.R — Библиометрический анализ (Publication Bias).
# Оценивает связь числа упоминаний в PubMed с величиной эффекта и I².
# =============================================================================

source("config.R")
suppressPackageStartupMessages({
  library(rentrez)
  library(ggplot2)
  library(data.table)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

sig_file <- file.path(CFG$dir_out, "04_consensus_signature.csv")
if (!file.exists(sig_file)) stop("Нет ", sig_file, ". Выполните шаг 4.")
sig <- read.csv(sig_file)

# Берем топ-200 по |g| (чтобы не делать 3185 запросов)
sig_top <- head(sig[order(-abs(sig$g)), ], 200)

# ── 1. Попытка скачать gene2pubmed (быстрый путь) ────────────────────────
message("Попытка скачать gene2pubmed из NCBI...")
url <- "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2pubmed.gz"
tmp <- tempfile(fileext = ".gz")

success <- FALSE
tryCatch({
  download.file(url, tmp, quiet = TRUE)
  if (file.exists(tmp) && file.size(tmp) > 0) {
    g2p <- fread(tmp, header = TRUE, sep = "\t", data.table = FALSE)
    
    # ИСПРАВЛЕНО: Безопасное переименование колонки #tax_id
    colnames(g2p)[1] <- "tax_id" 
    g2p_h <- g2p[g2p$tax_id == 9606, ]
    
    # Таблица частот (сколько статей на каждый GeneID)
    counts <- table(g2p_h$GeneID)
    
    # Маппинг SYMBOL -> ENTREZID
    sym2id <- AnnotationDbi::select(org.Hs.eg.db,
                                    keys = sig_top$gene,
                                    keytype = "SYMBOL",
                                    columns = "ENTREZID")
    sig_top$entrez <- sym2id$ENTREZID[match(sig_top$gene, sym2id$SYMBOL)]
    
    # Подстановка счетчиков
    sig_top$pubmed_count <- as.integer(counts[as.character(sig_top$entrez)])
    sig_top$pubmed_count[is.na(sig_top$pubmed_count)] <- 0
    
    success <- TRUE
    message("Успешно использован локальный дамп gene2pubmed.")
  }
}, error = function(e) {
  message("Не удалось скачать/прочитать gene2pubmed: ", e$message)
})

# ── 2. Fallback: запросы через rentrez (медленный путь) ──────────────────
if (!success) {
  message("Fallback: запрос к PubMed API для 200 генов (займет ~1-2 мин)...")
  
  count_pubmed <- function(gene) {
    q <- sprintf("(%s[Title/Abstract]) AND (human[Organism])", gene)
    res <- try(entrez_search(db = "pubmed", term = q, retmax = 0), silent = TRUE)
    if (inherits(res, "try-error")) return(NA_integer_)
    as.integer(res$count)
  }
  
  sig_top$pubmed_count <- NA_integer_
  # ИСПРАВЛЕНО: Sys.sleep внутри цикла для соблюдения rate limit
  for (i in seq_len(nrow(sig_top))) {
    sig_top$pubmed_count[i] <- count_pubmed(sig_top$gene[i])
    Sys.sleep(0.4) 
    if (i %% 50 == 0) message("  обработано ", i, " из 200 генов")
  }
  sig_top$pubmed_count[is.na(sig_top$pubmed_count)] <- 0
}

# ── 3. Расчет корреляций ─────────────────────────────────────────────────
sig_top$pi_excludes_zero <- !(sig_top$pi_lb < 0 & sig_top$pi_ub > 0)

rho_g  <- cor(sig_top$pubmed_count, abs(sig_top$g), method = "spearman")
rho_i2 <- cor(sig_top$pubmed_count, sig_top$I2,     method = "spearman")

message("\n=== Publication bias (bibliometric) ===")
message("Spearman rho (citations vs |g|):  ", round(rho_g, 3))
message("Spearman rho (citations vs I²):   ", round(rho_i2, 3))
message("Генов с PI без нуля: ", sum(sig_top$pi_excludes_zero), " / 200")

# ── 4. Сохранение CSV ────────────────────────────────────────────────────
out_file <- file.path(CFG$dir_out, "15_publication_bias.csv")
write.csv(sig_top[, c("gene", "g", "I2", "pi_lb", "pi_ub", "pubmed_count")],
          out_file, row.names = FALSE)

# ── 5. Построение графика (Scatter plot) ─────────────────────────────────
p <- ggplot(sig_top, aes(x = abs(g), y = log10(pubmed_count + 1))) +
  geom_point(aes(color = pi_excludes_zero), alpha = 0.7, size = 2) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed", se = FALSE) +
  scale_color_manual(values = c("TRUE" = "#D7263D", "FALSE" = "steelblue"),
                     labels = c("TRUE" = "Yes", "FALSE" = "No"),
                     name = "PI excludes zero") +
  labs(x = "Absolute pooled effect (|g|)", 
       y = "log10(PubMed citations + 1)",
       title = "Bibliometric analysis of the consensus signature",
       subtitle = paste0("Spearman rho (citations vs |g|) = ", round(rho_g, 3))) +
  theme_classic(base_size = 11) +
  theme(legend.position = "bottom")

ggsave(file.path(CFG$dir_out, "15_publication_bias.png"), p, 
       width = 6, height = 5, dpi = 150)

message("Сохранено: 07_publication_bias.csv и 07_publication_bias.png")