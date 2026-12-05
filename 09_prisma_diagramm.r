# ВНИМАНИЕ: Числа (n = 43, n = 28 и т.д.) жестко заданы в тексте 
# и соответствуют финальной версии систематического поиска (сентябрь 2026).
# При обновлении данных измените их вручную в списке 'boxes'.
library(ggplot2)
library(grid)

FONT <- "sans"
PT <- 2.845
LW <- 2.845

save_fig <- function(plot, name, width, height) {
  ggsave(paste0(name, ".pdf"), plot = plot, width = width, height = height, units = "cm", bg = "white")
  ggsave(paste0(name, ".png"), plot = plot, width = width, height = height, units = "cm", dpi = 300, bg = "white")
}

# ------------------------------------------------------------------
# 1. Блоки: (x, y, ширина, высота, текст, кол-во жирных строк)
# Выровнены строго попарно по Y и высоте (H)
# ------------------------------------------------------------------
boxes <- list(
  # --- РЯД 1 ---
  list(10, 110, 70, 18, c("Records identified from databases:", 
                          "NCBI GEO (n = 43)", 
                          "ArrayExpress (n = 8)"), nb = 1),
  list(100, 110, 80, 18, c("Records removed before screening:", 
                           "Duplicates (n = 23)"), nb = 1),
  
  # --- РЯД 2 ---
  list(10, 60, 70, 40, c("Records screened for title", 
                         "and abstract (n = 28)"), nb = 2),
  list(100, 60, 80, 40, c("Records excluded by title and abstract (n = 21):", 
                          "- transplantation with machine perfusion (n = 6)", 
                          "- not an orthotopic liver transplantation", 
                          "  study (n = 3)", 
                          "- single-cell RNA-seq (n = 3)", 
                          "- not a liver tissue (n = 5)", 
                          "- not a paired design (n = 2)", 
                          "- another baseline (n = 2)"), nb = 1),
                          
  # --- РЯД 3 ---
  list(10, 20, 70, 24, c("Records selected for data", 
                         "availability and format", 
                         "assessment (n = 7)"), nb = 3),
  list(100, 20, 80, 24, c("Records excluded due to data", 
                          "availability (n = 0)"), nb = 2),
                          
  # --- РЯД 4 ---
  list(10, -4, 70, 14, c("Studies included in the meta-analysis:", 
                         "(n = 7)"), nb = 1, final = TRUE)
)

# Сборка прямоугольников и текста
rects <- do.call(rbind, lapply(boxes, function(b)
  data.frame(x = b[[1]], y = b[[2]], w = b[[3]], h = b[[4]], final = isTRUE(b$final))))

texts <- do.call(rbind, lapply(boxes, function(b) {
  k <- length(b[[5]]); nb <- if (is.null(b$nb)) 1 else b$nb
  data.frame(x = b[[1]] + 2.5, 
             y = b[[2]] + b[[4]] - 4.5 - 4.5 * (seq_len(k) - 1), 
             label = b[[5]],
             face = ifelse(seq_len(k) <= nb, "bold", "plain"), 
             size = ifelse(seq_len(k) <= nb, 9.1, 7.8))
}))

# ------------------------------------------------------------------
# 2. Фоновые полосы этапов
# ------------------------------------------------------------------
phases <- data.frame(
  y0 = c(110, 20, -4), 
  y1 = c(130, 100, 10), 
  label = c("Identification", "Screening", "Included")
)

# ------------------------------------------------------------------
# 3. Стрелки (идеально ровные)
# ------------------------------------------------------------------
arrows <- data.frame(
  # Вертикальные стрелки (x по центру левых блоков: 10 + 70/2 = 45)
  x = c(45, 45, 45),
  y = c(110, 60, 20),
  xend = c(45, 45, 45),
  yend = c(100, 44, 10),
  
  # Горизонтальные стрелки (y строго равен центру блоков)
  xh = c(80, 80, 80),
  yh = c(119, 78, 32),
  xhend = c(100, 100, 100),
  yhend = c(119, 78, 32)
)

# ------------------------------------------------------------------
# 4. Отрисовка
# ------------------------------------------------------------------
fig1 <- ggplot() +
  # Полосы этапов
  geom_rect(data = phases, aes(xmin = 2, xmax = 8, ymin = y0, ymax = y1), fill = "#E8EEF6") +
  geom_text(data = phases, aes(x = 5, y = (y0 + y1) / 2, label = label), angle = 90,
            family = FONT, fontface = "bold", size = 9 / PT, colour = "#1F3F6E") +
            
  # Прямоугольники
  geom_rect(data = rects, aes(xmin = x, xmax = x + w, ymin = y, ymax = y + h),
            fill = ifelse(rects$final, "#F4F7FB", "white"), colour = "#333333",
            linewidth = ifelse(rects$final, 1.1, 0.8) / LW) +
            
  # Текст
  geom_text(data = texts, aes(x, y, label = label), hjust = 0, vjust = 0.5, family = FONT,
            fontface = texts$face, size = texts$size / PT, colour = "#111111") +
            
  # Вертикальные стрелки
  geom_segment(data = arrows, aes(x = x, y = y, xend = xend, yend = yend), 
               colour = "#333333", linewidth = 0.8 / LW, 
               arrow = arrow(length = unit(2.2, "mm"), type = "closed")) +
               
  # Горизонтальные стрелки
  geom_segment(data = arrows, aes(x = xh, y = yh, xend = xhend, yend = yhend), 
               colour = "#333333", linewidth = 0.8 / LW, 
               arrow = arrow(length = unit(2.2, "mm"), type = "closed")) +
               
  scale_x_continuous(limits = c(0, 190), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-10, 135), expand = c(0, 0)) +
  coord_fixed() + 
  theme_void(base_family = FONT)

# Сохранение
save_fig(fig1, "Fig1_PRISMA", 20, 16)
print(fig1)