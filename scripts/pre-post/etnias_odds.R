# =============================================================================
# RAZONES DE ODDS POR PERTENENCIA ÉTNICA (pre-post/etnias_odds.R)
#   Coeficientes de etnia (delta) del modelo pre/pos como razones de odds e^delta (media e IC 95 %),
#   ordenados de mayor a menor, con la etnia "otro" como referencia (e^delta = 1). Mismo estilo que
#   la gráfica de departamentos (departamentos_ordenados.R).
#   Usa salida/modelo_pre_post.rds (de modelo_pre_post.R) y ../datos_modelo.rds (número de casos).
#
# Salida: salida/etnias_odds.pdf y ../../figures/etnias_odds.png (una columna)
# =============================================================================
carpeta_script <- function() {
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(arg) == 1) return(dirname(normalizePath(sub("^--file=", "", arg))))
  for (d in c("pre-post", file.path("scripts", "pre-post")))
    if (file.exists(file.path(d, "etnias_odds.R"))) return(normalizePath(d))
  getwd()
}
setwd(carpeta_script())
FUENTE <- "Latin Modern Roman"
fuente <- if (nzchar(Sys.which("fc-list")) && length(system2("fc-list", shQuote(FUENTE), stdout = TRUE)) > 0) FUENTE else "serif"

nombres <- c(otro = "Otro (ref.)", negro_afrocolombiano = "Afrocolombiano", indigena = "Indígena",
             raizal = "Raizal", rom = "Rom")

# ---- Coeficientes y casos ----------------------------------------------------------
beta <- readRDS("salida/modelo_pre_post.rds")$beta
cols <- grep("^etnia: ", colnames(beta), value = TRUE)
tab <- data.frame(clave = sub("etnia: ", "", cols), media = colMeans(beta[, cols]),
                  inf = apply(beta[, cols], 2, quantile, 0.025), sup = apply(beta[, cols], 2, quantile, 0.975),
                  row.names = NULL)
tab <- rbind(tab, data.frame(clave = "otro", media = 0, inf = 0, sup = 0))       # referencia
tab$etnia <- nombres[tab$clave]; stopifnot(!anyNA(tab$etnia))
tab[c("or", "or_inf", "or_sup")] <- exp(tab[c("media", "inf", "sup")])
casos <- table(readRDS("../datos_modelo.rds")$etnia)
tab$casos <- as.numeric(casos[tab$clave]); stopifnot(!anyNA(tab$casos))
tab <- tab[order(tab$media, decreasing = TRUE), ]
print(tab[, c("etnia", "casos", "or", "or_inf", "or_sup")], row.names = FALSE, digits = 3)

# ---- Gráfica ------------------------------------------------------------------------
grafica <- function() {
  n <- nrow(tab); y <- rev(seq_len(n))
  ref <- tab$clave == "otro"
  col <- ifelse(ref, "black", ifelse(tab$or_inf > 1, "#4C72B0", ifelse(tab$or_sup < 1, "#C44E52", "grey55")))
  par(mar = c(3.2, 6.6, 1.4, 2.5), las = 1, mgp = c(2, 0.5, 0), tcl = -0.3)
  marcas <- c(0.3, 0.5, 1, 2, 4)
  plot(NA, xlim = range(tab$or_inf, tab$or_sup), ylim = c(0.5, n + 0.5), log = "x", yaxs = "i", yaxt = "n",
       xaxt = "n", xlab = expression("Razón de odds " * e^delta * " (escala log)"), ylab = "",
       cex.lab = 0.85)
  axis(1, at = marcas, labels = marcas, cex.axis = 0.8)
  abline(v = marcas, col = "grey92"); abline(h = y, col = "grey96")
  abline(v = 1, lty = 2, col = "grey30")
  segments(tab$or_inf, y, tab$or_sup, y, lwd = 2, col = col)
  points(tab$or, y, pch = ifelse(ref, 23, 19), cex = 1, col = col, bg = "white")
  for (i in seq_len(n)) {
    axis(2, at = y[i], labels = tab$etnia[i], tick = FALSE, cex.axis = 0.9, line = -0.2, font = if (ref[i]) 3 else 1,
         padj = -0.35)
    axis(2, at = y[i], labels = sprintf("n = %s", formatC(tab$casos[i], big.mark = " ", format = "d")),
         tick = FALSE, cex.axis = 0.7, line = -0.2, padj = 0.9, col.axis = "grey35")
  }
  mtext(sprintf("%.2f", tab$or), side = 4, at = y, line = 0.3, cex = 0.75, adj = 0)
  mtext(expression(e^delta), side = 3, at = 10^par("usr")[2], line = 0.1, cex = 0.75, adj = -0.3)
}
cairo_pdf("salida/etnias_odds.pdf", width = 3.5, height = 3.0, pointsize = 10, family = fuente)
grafica(); dev.off()
png("../../figures/etnias_odds.png", width = 3.5, height = 3.0, units = "in", res = 300, pointsize = 10,
    type = "cairo", family = fuente)
grafica(); dev.off()
message("Figura guardada en ../../figures/etnias_odds.png")
