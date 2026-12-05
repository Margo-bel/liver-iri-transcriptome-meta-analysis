# =============================================================================
# series_rules.R — вспомогательные функции для загрузки серий.
# =============================================================================

suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

# ── Приведение идентификаторов к символам генов ───────────────────────────
to_symbols <- function(ids, species = "human") {
  ids <- as.character(ids)
  ids <- trimws(ids)
  ids[ids %in% c("", "NA", "---", "nan")] <- NA_character_

  # Ensembl ID начинается с ENSG/ENST/ENSP + цифры (не просто "ENS")
  is_ens <- grepl("^ENS[A-Z]*[0-9]", ids)
  n_ens <- sum(is_ens, na.rm = TRUE)
  n_total <- sum(!is.na(ids))

  # Если меньше 50% — Ensembl, значит это уже символы или что-то другое
  if (n_total == 0 || n_ens / n_total < 0.5) {
    return(ids)
  }

  # Иначе — маппим Ensembl → символы
  orgdb <- switch(species,
                  human = org.Hs.eg.db,
                  stop("to_symbols: неизвестный вид ", species))

  ids_clean <- sub("\\..*$", "", ids)  # убрать версионный суффикс

  map <- try(suppressMessages(
    AnnotationDbi::mapIds(
      orgdb,
      keys = unique(ids_clean[!is.na(ids_clean)]),
      keytype = "ENSEMBL",
      column = "SYMBOL",
      multiVals = "first")), silent = TRUE)

  if (inherits(map, "try-error")) {
    warning("to_symbols: mapIds не смог замапить Ensembl IDs, ",
            "возвращаю исходные.")
    return(ids)
  }

  out <- unname(map[ids_clean])
  out[is.na(out)] <- ids[is.na(out)]
  out
}
# ── Выравнивание колонок матрицы по meta$gsm ──────────────────────────────
match_columns <- function(mat, meta, gse) {
  cnames <- colnames(mat)

  # 1. Прямое совпадение GSM
  if (all(meta$gsm %in% cnames)) {
    return(mat[, meta$gsm, drop = FALSE])
  }

  # 2. По title (например, GSE113024: "CLT_D11")
  if ("title" %in% names(meta) && all(meta$title %in% cnames)) {
    out <- mat[, meta$title, drop = FALSE]
    colnames(out) <- meta$gsm
    return(out)
  }

  # 3. По matrix_column (например, GSE283907: "Sham1", "IR11")
  if ("matrix_column" %in% names(meta) &&
      any(!is.na(meta$matrix_column))) {
    mc <- meta$matrix_column
    if (all(mc[!is.na(mc)] %in% cnames)) {
      out <- mat[, mc, drop = FALSE]
      colnames(out) <- meta$gsm
      return(out)
    }
  }

  # 4. По title с нечётким совпадением (убираем пробелы, регистр, префиксы)
  if ("title" %in% names(meta)) {
    norm <- function(x) {
      x <- gsub("^Sample_", "", x, ignore.case = TRUE)
      x <- gsub("\\.bam$", "", x, ignore.case = TRUE)
      x <- gsub("[[:space:]_-]", "", x)
      tolower(x)
    }
    idx <- match(norm(meta$title), norm(cnames))
    if (all(!is.na(idx))) {
      out <- mat[, idx, drop = FALSE]
      colnames(out) <- meta$gsm
      return(out)
    }
  }

  # 5. Fallback: искать по подстроке (title содержится в имени колонки)
  if ("title" %in% names(meta)) {
    norm2 <- function(x) tolower(gsub("[[:space:]_-]", "", x))
    idx <- vapply(norm2(meta$title), function(t) {
      hit <- which(grepl(t, norm2(cnames), fixed = TRUE))
      if (length(hit)) hit[1] else NA_integer_
    }, integer(1))
    if (all(!is.na(idx))) {
      out <- mat[, idx, drop = FALSE]
      colnames(out) <- meta$gsm
      return(out)
    }
  }

  stop(gse, ": не могу найти колонки для GSM.\n",
       "  Нужны: ", paste(head(meta$gsm, 5), collapse = ", "), "...\n",
       "  Есть:  ", paste(head(cnames, 10), collapse = ", "))
}
# ── Проверка парности ─────────────────────────────────────────────────────
check_pairing <- function(mat, meta, gse) {
  if (!"pair_id" %in% names(meta)) return(invisible(TRUE))
  tab <- table(meta$pair_id, meta$group)
  bad <- rownames(tab)[!(tab[, "baseline"] >= 1 & tab[, "reperfusion"] >= 1)]
  if (length(bad))
    stop(gse, ": пары без baseline или reperfusion: ",
         paste(bad, collapse = ", "))
  invisible(TRUE)
}

# ── Проверка, что series matrix содержит реальные значения ────────────────
series_matrix_has_data <- function(file) {
  con <- gzfile(file, "r")
  on.exit(close(con))
  lines <- readLines(con, n = 200, warn = FALSE)
  # ищем строку после "!series_matrix_table_begin"
  i <- grep("^!series_matrix_table_begin", lines)
  if (!length(i)) return(FALSE)
  # следующая строка после неё должна содержать числовые значения
  j <- i[1] + 2
  if (j > length(lines)) return(FALSE)
  vals <- strsplit(lines[j], "\t")[[1]][-1]
  any(suppressWarnings(!is.na(as.numeric(vals))))
}