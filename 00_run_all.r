# =============================================================================
# 00_run_all.R — Главный скрипт для воспроизведения всего пайплайна.
# 
# Инструкция:
# 1. Убедитесь, что в папке 'data/' лежат скачанные из GEO данные для каждой когорты.
# 2. Убедитесь, что в корне лежит файл разметки 'curated_samples.tsv'.
# 3. Выполните: source("00_run_all.R")
# =============================================================================

# Проверка наличия базовых файлов
if (!file.exists("config.R")) stop("Файл config.R не найден. Запустите скрипт из корневой папки проекта.")
if (!file.exists("curated_samples.tsv")) stop("Файл curated_samples.tsv не найден.")
if (!dir.exists("data")) stop("Папка 'data' не найдена. Скачайте данные из GEO в папку data/<GSE>/")

message("\n=======================================================")
message("ЗАПУСК ПАЙПЛАЙНА МЕТААНАЛИЗА (H1: Cold storage vs Reperfusion)")
message("=======================================================\n")

# Очистка папки results (опционально, чтобы не смешивать старые результаты)
if (dir.exists("results")) {
  message("Очистка папки 'results' перед новым запуском...")
  unlink("results", recursive = TRUE)
}

# Список шагов в строгом порядке
steps <- c(
  "01_qc_normalize.r",       # Загрузка, нормализация, QC
  "02_de_per_series.r",      # Внутрикогортный дифференциальный анализ
  "03_effect_sizes.r",       # Пересчет в Hedges' g
  "04_meta_analysis.r",      # Метаанализ (REML), консенсусная сигнатура
  "05_sensitivity.r",        # Анализ чувствительности (LOO, FE, r)
  "06_enrichment.r",         # GSEA и ORA
  "07_publication_bias.r",   # Библиометрический анализ
  "08_amplitude.r",          # Гипотеза амплитуды (коэффициенты, калибровка)
  "08_amplitude_genes.r",    # Распределение генов в зависимости от эффекта амплитудного коэффициента
  "10_ora_components.r",     # ORA стабильного ядра (I2 < 10%)
  "11_metaqc_iqc.r",         # IQC (согласованность ген-специфических эффектов)
  "12_metaqc_eqc.r"          # EQC (функциональная согласованность)
)

# Функция безопасного запуска (чтобы пайплайн не падал молча)
run_step <- function(script_name) {
  message(sprintf("\n>>> [%s] Запуск: %s", Sys.time(), script_name))
  if (!file.exists(script_name)) {
    warning("Файл ", script_name, " не найден! Шаг пропущен.")
    return(invisible(FALSE))
  }
  tryCatch({
    source(script_name, local = new.env()) # local=TRUE изолирует переменные между скриптами
    message(sprintf("<<< Успешно завершено: %s", script_name))
    return(invisible(TRUE))
  }, error = function(e) {
    stop("\n!!! ОШИБКА в скрипте ", script_name, ":\n", e$message, call. = FALSE)
  })
}

# Запуск всех шагов по очереди
for (step in steps) {
  run_step(step)
}

message("\n=======================================================")
message("ПАЙПЛАЙН УСПЕШНО ЗАВЕРШЁН.")
message("Все результаты сохранены в папке 'results/'.")
message("=======================================================\n")

# Опционально: запуск схемы PRISMA (не требует результатов, просто рисует)
if (file.exists("09_prisma_diagramm.r")) {
  message("Генерация схемы PRISMA (Fig 1)...")
  source("09_prisma_diagramm.r")
}

