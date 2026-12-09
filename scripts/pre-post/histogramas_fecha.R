# =============================================================================
# HISTOGRAMAS DE CASOS Y MUERTES POR FECHA (pre-post/histogramas_fecha.R)
#   Casos (barras azules) y muertes por COVID-19 (y = 1, barras rojas) de ../datos_modelo.rds por
#   semana de notificación (lunes a domingo), con una línea vertical en el inicio del periodo
#   pos-vacunación (17-feb-2021, apertura de la etapa 1), la misma fecha de corte de modelo_pre_post.R.
#
# Salida (página 1: casos, página 2: muertes, página 3: casos divididos en muertes y no muertes):
#   salida/histogramas_fecha.pdf                       páginas grandes
#   salida/hist_fecha_pre_post_columna.pdf             una columna del artículo, PDF vectorial
#   ../../figures/hist_<grupo>_fecha_pre_post.png      una columna del artículo, PNG (uno por grupo)
#   salida/hist_casos_muertes_fecha_columna.pdf        solo la figura conjunta, una columna, PDF vectorial
#   ../../figures/hist_casos_muertes_fecha_pre_post.png  la figura conjunta, PNG
# =============================================================================

carpeta_script <- function() {
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(arg) == 1) return(dirname(normalizePath(sub("^--file=", "", arg))))
  for (i in rev(seq_len(sys.nframe()))) { f <- sys.frame(i)$ofile; if (!is.null(f)) return(dirname(normalizePath(f))) }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(p) && grepl("histogramas_fecha", p)) return(dirname(normalizePath(p)))
  }
  for (d in c("pre-post", file.path("scripts", "pre-post")))
    if (file.exists(file.path(d, "histogramas_fecha.R"))) return(normalizePath(d))
  getwd()
}
setwd(carpeta_script())

DATOS_MODELO <- c("../datos_modelo.rds", "../salida/datos_modelo.rds")
FECHA_CORTE  <- as.Date("2021-02-17")    # inicio del periodo pos-vacunación
FONDO_PERIODOS <- FALSE                 # TRUE: sombrea en gris el periodo pre y en verde el pos
FUENTE       <- "Latin Modern Roman"
ANCHO_PNG <- 3.5; ALTO_PNG <- 2.6; DPI_PNG <- 300; PUNTOS_PNG <- 10

MESES_ES <- c("enero", "febrero", "marzo", "abril", "mayo", "junio", "julio", "agosto",
              "septiembre", "octubre", "noviembre", "diciembre")
MESES_CORTOS <- c("ene", "feb", "mar", "abr", "may", "jun", "jul", "ago", "sep", "oct", "nov", "dic")
miles <- function(x) formatC(x, big.mark = " ", format = "d")

dm <- readRDS(DATOS_MODELO[file.exists(DATOS_MODELO)][1])
f_todos <- as.Date(dm$fecha_de_notificacion)
grupos <- list(
  casos   = list(fechas = f_todos,           color = "#4C72B0", nombre = "casos",   titulo = "Casos de COVID-19"),
  muertes = list(fechas = f_todos[dm$y == 1], color = "#D62728", nombre = "muertes", titulo = "Muertes por COVID-19"))
rm(dm, f_todos); invisible(gc())

# Semanas de lunes a domingo (mismos cortes para los dos grupos)
lunes <- function(d) d - (as.integer(format(d, "%u")) - 1L)
cortes <- seq(lunes(min(grupos$casos$fechas)), lunes(max(grupos$casos$fechas)) + 7, by = "week")
# En las figuras de una columna, ~200 barras semanales en 3.5 pulgadas se funden en un bloque sólido:
# ahí se usan barras mensuales (~46), que se distinguen
primero_mes <- function(d) as.Date(format(d, "%Y-%m-01"))
cortes_mes <- seq(primero_mes(min(grupos$casos$fechas)), seq(primero_mes(max(grupos$casos$fechas)), by = "month",
                  length.out = 2)[2], by = "month")

fuente <- if (nzchar(Sys.which("fc-list")) && length(system2("fc-list", shQuote(FUENTE), stdout = TRUE)) > 0) FUENTE else "serif"

grafico <- function(g, columna = FALSE, doble = FALSE) {
  # doble = TRUE: figura de dos columnas (figure*), con espacio para barras semanales
  cc <- if (columna && !doble) cortes_mes else cortes; per <- if (columna && !doble) "mes" else "semana"
  n <- as.vector(table(cut(g$fechas, cc, right = FALSE)))
  n_pre <- sum(g$fechas < FECHA_CORTE); n_pos <- sum(g$fechas >= FECHA_CORTE); total <- length(g$fechas)
  # en la figura de una columna, ejes en miles si los conteos son grandes (para que quepan)
  escala <- if (columna && max(n) >= 10000) 1000 else 1
  n <- n / escala
  izq <- as.numeric(head(cc, -1)); der <- as.numeric(cc[-1])
  ylim <- c(0, max(n) * if (doble) 1.2 else if (columna) 1.32 else 1.15)
  if (doble) par(mar = c(3.4, 3.6, 0.5, 0.5), mgp = c(2.5, 0.5, 0), tcl = -0.25, las = 1, cex.axis = 0.85)
  else if (columna) par(mar = c(3.6, 3.4, 0.6, 0.6), mgp = c(2.4, 0.5, 0), tcl = -0.25, las = 1, cex.axis = 0.8)
  else         par(mar = c(7, 6.5, 4, 1.5), mgp = c(4.5, 0.8, 0), las = 1)
  plot(NULL, xlim = range(as.numeric(cc)), ylim = ylim, xaxs = "i", yaxs = "i", xaxt = "n", yaxt = "n",
       xlab = "", ylab = if (columna) sprintf("%s por %s%s", tools::toTitleCase(g$nombre), per, if (escala > 1) " (miles)" else "")
                         else sprintf("Número de %s por %s", g$nombre, per),
       main = if (columna) "" else sprintf("%s por %s de notificación", g$titulo, per))
  # periodos sombreados
  if (FONDO_PERIODOS) rect(par("usr")[1], 0, as.numeric(FECHA_CORTE), ylim[2], col = adjustcolor("grey60", 0.12), border = NA)
  if (FONDO_PERIODOS) rect(as.numeric(FECHA_CORTE), 0, par("usr")[2], ylim[2], col = adjustcolor("#55A868", 0.10), border = NA)
  rect(izq, 0, der, n, col = g$color, border = "white", lwd = if (doble) 0.35 else if (columna) 0.5 else 0.3)
  yt <- pretty(c(0, max(n)))
  axis(2, at = yt, labels = miles(yt))
  meses <- seq(as.Date(format(min(cc), "%Y-%m-01")), max(cc), by = "month")
  axis(1, at = as.numeric(meses), labels = FALSE, tcl = -0.2)
  marcas <- meses[format(meses, "%m") %in% if (columna && !doble) c("01", "07") else c("01", "04", "07", "10")]
  axis(1, at = as.numeric(marcas), labels = FALSE)
  etiq <- if (columna) paste(MESES_CORTOS[as.integer(format(marcas, "%m"))], format(marcas, "%Y"))
          else paste(MESES_ES[as.integer(format(marcas, "%m"))], format(marcas, "%Y"))
  text(as.numeric(marcas), par("usr")[3] - (if (columna) 0.05 else 0.035) * diff(par("usr")[3:4]), etiq,
       srt = 40, adj = c(1, 1), xpd = NA, cex = if (doble) 0.8 else if (columna) 0.75 else 1)
  if (!columna) title(xlab = "Fecha de notificación", line = 5.8)
  # línea del inicio de la pos-vacunación
  abline(v = as.numeric(FECHA_CORTE), lwd = if (columna) 2 else 3, col = "grey15")
  text(as.numeric(FECHA_CORTE), ylim[2] * if (columna && !doble) 0.89 else 0.93, if (columna && !doble) "inicio pos-vacunación\n(17-02-2021)"
       else "Inicio de la pos-vacunación (17-02-2021)", pos = 4, offset = 0.4, cex = if (doble) 0.8 else if (columna) 0.7 else 1, font = 2)
  text(as.numeric(FECHA_CORTE) - 15, ylim[2] * 0.93, "pre", pos = 2, col = "grey35", cex = if (columna) 0.75 else 1.05, font = 3)
  box()
  if (!columna) mtext(sprintf("%s %s | pre-vacunación: %s (%.1f %%) | pos-vacunación: %s (%.1f %%)",
                              miles(total), g$nombre, miles(n_pre), 100 * n_pre / total,
                              miles(n_pos), 100 * n_pos / total), side = 3, line = 0.3, cex = 0.95)
  if (!columna) cat(sprintf("%s: %s (pre: %s, pos: %s), pico de %s en la semana del %s\n", g$nombre, miles(total),
                            miles(n_pre), miles(n_pos), miles(max(n)), format(cc[which.max(n)], "%d-%m-%Y")))
}

# Casos y muertes en la misma figura: barra = todos los casos de la semana, dividida en la parte de
# muertes (rojo, abajo) y la parte de casos que no murieron (azul, arriba)
grafico_apilado <- function(columna = FALSE) {
  cc <- if (columna) cortes_mes else cortes; per <- if (columna) "mes" else "semana"
  nc <- as.vector(table(cut(grupos$casos$fechas, cc, right = FALSE)))
  nm <- as.vector(table(cut(grupos$muertes$fechas, cc, right = FALSE)))
  escala <- if (columna) 1000 else 1
  nc <- nc / escala; nm <- nm / escala
  izq <- as.numeric(head(cc, -1)); der <- as.numeric(cc[-1])
  ylim <- c(0, max(nc) * if (columna) 1.32 else 1.15)
  if (columna) par(mar = c(3.6, 3.4, 0.6, 0.6), mgp = c(2.4, 0.5, 0), tcl = -0.25, las = 1, cex.axis = 0.8)
  else         par(mar = c(7, 6.5, 4, 1.5), mgp = c(4.5, 0.8, 0), las = 1)
  plot(NULL, xlim = range(as.numeric(cc)), ylim = ylim, xaxs = "i", yaxs = "i", xaxt = "n", yaxt = "n",
       xlab = "", ylab = if (columna) sprintf("Casos por %s (miles)", per) else sprintf("Número de casos por %s", per),
       main = if (columna) "" else sprintf("Casos de COVID-19 por %s de notificación: muertes y no muertes", per))
  if (FONDO_PERIODOS) rect(par("usr")[1], 0, as.numeric(FECHA_CORTE), ylim[2], col = adjustcolor("grey60", 0.12), border = NA)
  if (FONDO_PERIODOS) rect(as.numeric(FECHA_CORTE), 0, par("usr")[2], ylim[2], col = adjustcolor("#55A868", 0.10), border = NA)
  borde <- "white"
  rect(izq, nm, der, nc, col = grupos$casos$color, border = borde, lwd = if (columna) 0.5 else 0.3)
  rect(izq, 0, der, nm, col = grupos$muertes$color, border = borde, lwd = if (columna) 0.5 else 0.3)
  yt <- pretty(c(0, max(nc)))
  axis(2, at = yt, labels = miles(yt))
  meses <- seq(as.Date(format(min(cc), "%Y-%m-01")), max(cc), by = "month")
  axis(1, at = as.numeric(meses), labels = FALSE, tcl = -0.2)
  marcas <- meses[format(meses, "%m") %in% if (columna) c("01", "07") else c("01", "04", "07", "10")]
  axis(1, at = as.numeric(marcas), labels = FALSE)
  etiq <- if (columna) paste(MESES_CORTOS[as.integer(format(marcas, "%m"))], format(marcas, "%Y"))
          else paste(MESES_ES[as.integer(format(marcas, "%m"))], format(marcas, "%Y"))
  text(as.numeric(marcas), par("usr")[3] - (if (columna) 0.05 else 0.035) * diff(par("usr")[3:4]), etiq,
       srt = 40, adj = c(1, 1), xpd = NA, cex = if (columna) 0.75 else 1)
  if (!columna) title(xlab = "Fecha de notificación", line = 5.8)
  abline(v = as.numeric(FECHA_CORTE), lwd = if (columna) 2 else 3, col = "grey15")
  text(as.numeric(FECHA_CORTE), ylim[2] * if (columna) 0.89 else 0.95, if (columna) "inicio pos-vacunación\n(17-02-2021)"
       else "Inicio de la pos-vacunación (17-02-2021)", pos = 4, offset = 0.4, cex = if (columna) 0.7 else 1, font = 2)
  text(as.numeric(FECHA_CORTE) - 15, ylim[2] * 0.95, "pre", pos = 2, col = "grey35", cex = if (columna) 0.75 else 1.05, font = 3)
  legend(if (columna) "right" else "right", inset = 0.02, bty = "n", cex = if (columna) 0.7 else 1,
         fill = c(grupos$casos$color, grupos$muertes$color), border = NA,
         legend = c("No murieron", "Murieron"))
  box()
  if (!columna) mtext(sprintf("%s casos | %s muertes (%.2f %%) | en cada barra, la parte roja son las muertes de esa semana",
                              miles(length(grupos$casos$fechas)), miles(length(grupos$muertes$fechas)),
                              100 * length(grupos$muertes$fechas) / length(grupos$casos$fechas)),
                      side = 3, line = 0.3, cex = 0.95)
}

dir.create("salida", showWarnings = FALSE)
# Un solo PDF grande y un solo PDF de una columna, cada uno con una página por grupo (1: casos, 2: muertes)
cairo_pdf("salida/histogramas_fecha.pdf", width = 11, height = 7, family = fuente, onefile = TRUE)
for (g in grupos) grafico(g)
grafico_apilado()
dev.off()
cairo_pdf("salida/hist_fecha_pre_post_columna.pdf", width = ANCHO_PNG, height = ALTO_PNG, pointsize = PUNTOS_PNG,
          family = fuente, onefile = TRUE)
for (g in grupos) grafico(g, columna = TRUE)
grafico_apilado(columna = TRUE)
dev.off()
cairo_pdf("salida/hist_casos_muertes_fecha_columna.pdf", width = ANCHO_PNG, height = ALTO_PNG, pointsize = PUNTOS_PNG,
          family = fuente)
grafico_apilado(columna = TRUE)
dev.off()
png("../../figures/hist_casos_muertes_fecha_pre_post.png", width = ANCHO_PNG, height = ALTO_PNG, units = "in",
    res = DPI_PNG, pointsize = PUNTOS_PNG, type = "cairo", family = fuente)
grafico_apilado(columna = TRUE)
dev.off()
for (g in grupos) {
  png(sprintf("../../figures/hist_%s_fecha_pre_post.png", g$nombre), width = ANCHO_PNG, height = ALTO_PNG, units = "in",
      res = DPI_PNG, pointsize = PUNTOS_PNG, type = "cairo", family = fuente)
  grafico(g, columna = TRUE); dev.off()
}
# Muertes a dos columnas (figure*), barras semanales
ANCHO_DOBLE <- 7.16; ALTO_DOBLE <- 2.7
cairo_pdf("salida/hist_muertes_fecha_pre_post_2col.pdf", width = ANCHO_DOBLE, height = ALTO_DOBLE, pointsize = PUNTOS_PNG,
          family = fuente)
grafico(grupos$muertes, columna = TRUE, doble = TRUE); dev.off()
png("../../figures/hist_muertes_fecha_pre_post_2col.png", width = ANCHO_DOBLE, height = ALTO_DOBLE, units = "in",
    res = DPI_PNG, pointsize = PUNTOS_PNG, type = "cairo", family = fuente)
grafico(grupos$muertes, columna = TRUE, doble = TRUE); dev.off()
message("Figuras guardadas en salida/ y ../../figures/")
