# =============================================================================
# HISTOGRAMAS DE EDAD (histogramas_edad.R)
#   Distribución de la edad de los casos (barras azules) y de las muertes por COVID (y = 1, barras
#   rojas) de datos_modelo.rds, cada una con tres anchos de intervalo:
#   1 año, 5 años y 10 años. Intervalos cerrados a la izquierda: [a, a + ancho).
#   Además, casos y muertes por semana de notificación (páginas finales del PDF).
#   Ej.: el bin de 1 año [30, 31) tiene todas las edades desde 30 hasta antes de 31; los menores
#   de un año (edades fraccionarias, p. ej. 0.003) caen en [0, 1).
#
# Salida: salida/histogramas_edad.pdf
# =============================================================================

# ---- 0. Configuración --------------------------------------------------------
carpeta_script <- function() {   # las rutas son relativas a la carpeta de este script (scripts/)
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)          # Rscript
  if (length(arg) == 1) return(dirname(normalizePath(sub("^--file=", "", arg))))
  for (i in rev(seq_len(sys.nframe()))) {                                            # source()
    f <- sys.frame(i)$ofile
    if (!is.null(f)) return(dirname(normalizePath(f)))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) { # RStudio
    p <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(p) && grepl("histogramas_edad", p)) return(dirname(normalizePath(p)))
  }
  if (file.exists(file.path("scripts", "histogramas_edad.R"))) return(normalizePath("scripts"))
  getwd()
}
setwd(carpeta_script())

DATOS_MODELO <- c("datos_modelo.rds", "salida/datos_modelo.rds")  # se usa el primero que exista
REPORTE_PDF  <- "salida/histogramas_edad.pdf"
ANCHOS       <- c(1, 5, 10)   # anchos de los intervalos, en años
FUENTE       <- "Latin Modern Roman"   # serif de LaTeX (Computer Modern); "serif" si no está instalada
# Figuras PNG para un artículo a doble columna: cada una ocupa el ancho de una columna.
# Con \includegraphics[width=\columnwidth]{...} el texto queda a PUNTOS_PNG pt reales (como el cuerpo).
CARPETA_PNG  <- "../figures"   # carpeta de figuras del artículo
ANCHO_PNG    <- 3.5            # pulgadas (ancho de columna típico: IEEE 3.5, revtex 3.375, Elsevier 3.5)
ALTO_PNG     <- 2.6            # pulgadas
DPI_PNG      <- 300
PUNTOS_PNG   <- 10             # tamaño base del texto, en pt
# Histogramas por fecha de notificación (solo en el PDF)
INTERVALO_FECHA <- "week"      # ancho de las barras: "week" (semanas, lunes a domingo) o "month"
MARCAR_ETAPAS   <- TRUE        # líneas discontinuas en el inicio de cada etapa de vacunación
FECHAS_ETAPAS   <- c("etapa 1" = "2021-02-17", "etapa 2" = "2021-03-06", "etapa 3" = "2021-05-21",
                     "etapa 4" = "2021-06-18", "etapa 5" = "2021-07-14")

dir.create(dirname(REPORTE_PDF), showWarnings = FALSE, recursive = TRUE)
miles <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)

# ---- 1. Datos ----------------------------------------------------------------
ruta_datos <- DATOS_MODELO[file.exists(DATOS_MODELO)][1]
if (is.na(ruta_datos)) stop("No se encontró ", paste(DATOS_MODELO, collapse = " ni "), ". Corre eda.R o corrige la ruta.")
message("Leyendo ", ruta_datos, " ...")
dm <- readRDS(ruta_datos)[c("edad_anios", "y", "fecha_de_notificacion")]
fechas <- list(casos   = dm$fecha_de_notificacion[!is.na(dm$fecha_de_notificacion)],
               muertes = dm$fecha_de_notificacion[!is.na(dm$fecha_de_notificacion) & dm$y == 1L])
dm <- dm[!is.na(dm$edad_anios), ]
# Grupos a graficar: todos los casos (barras azules) y solo las muertes por COVID, y = 1 (barras rojas)
grupos <- list(
  casos   = list(edad = dm$edad_anios,              color = "#4C72B0", nombre = "casos",
                 titulo = "Distribución de la edad de los casos"),
  muertes = list(edad = dm$edad_anios[dm$y == 1L],  color = "#D62728", nombre = "muertes",
                 titulo = "Distribución de la edad de las muertes por COVID"))
rm(dm); invisible(gc())
for (g in grupos)
  cat(sprintf("%-8s %s | edad mínima: %.3f | máxima: %g | media: %.1f | mediana: %g\n", g$nombre,
              miles(length(g$edad)), min(g$edad), max(g$edad), mean(g$edad), median(g$edad)))

# ---- 2. Histogramas ----------------------------------------------------------
# Mismos cortes para casos y muertes (según la edad máxima de todos los casos), para poder comparar
edad_max <- max(grupos$casos$edad)
cortes_de <- function(ancho) seq(0, ancho * (floor(edad_max / ancho) + 1), by = ancho)
for (k in names(grupos)) {
  grupos[[k]]$hist <- lapply(setNames(ANCHOS, ANCHOS), function(ancho)
    hist(grupos[[k]]$edad, breaks = cortes_de(ancho), right = FALSE, plot = FALSE))
  stopifnot(all(vapply(grupos[[k]]$hist, function(h) sum(h$counts), numeric(1)) == length(grupos[[k]]$edad)))
}

grafico_hist <- function(g, ancho) {
  h <- g$hist[[as.character(ancho)]]
  op <- par(mar = c(5, 6, 4, 1), mgp = c(4.2, 0.8, 0)); on.exit(par(op))
  plot(h, col = g$color, border = if (ancho == 1) "white" else "grey95", freq = TRUE,
       xlab = "Edad (años)", ylab = paste("Número de", g$nombre), yaxt = "n", xaxt = "n",
       ylim = c(0, max(h$counts) * 1.08),
       main = sprintf("%s, intervalos de %d año%s", g$titulo, ancho, if (ancho > 1) "s" else ""))
  axis(2, at = pretty(c(0, max(h$counts))), labels = miles(pretty(c(0, max(h$counts)))), las = 1)
  axis(1, at = seq(0, max(h$breaks), by = if (ancho == 1) 5 else ancho))
  if (ancho >= 5) {   # con pocos intervalos se puede rotular cada barra
    text(h$mids, h$counts, miles(h$counts), pos = 3, cex = if (ancho == 5) 0.6 else 0.8, offset = 0.3)
  }
  mtext(sprintf("%s %s | intervalos [a, a + %d)", miles(length(g$edad)), g$nombre, ancho),
        side = 3, line = 0.3, cex = 0.85)
}

# Versión para una columna del artículo: sin título (lo reemplaza el \caption), texto grande,
# eje Y en miles cuando los números son grandes y rótulos de las barras solo con intervalos de 10 años
grafico_hist_columna <- function(g, ancho) {
  h <- g$hist[[as.character(ancho)]]
  en_miles <- max(h$counts) >= 10000
  esc <- if (en_miles) 1000 else 1
  op <- par(mar = c(2.7, 3.3, 0.5, 0.9), mgp = c(1.6, 0.4, 0), tcl = -0.25, las = 1, xaxs = "i", yaxs = "i")
  on.exit(par(op))
  tope <- max(h$counts) * if (ancho >= 10) 1.14 else 1.05
  plot(h, col = g$color, border = if (ancho == 1) NA else "white", lwd = 0.5, freq = TRUE,
       main = "", xlab = "Edad (años)", ylab = "", yaxt = "n", xaxt = "n",
       xlim = c(0, max(h$breaks)), ylim = c(0, tope))
  marcas_y <- pretty(c(0, max(h$counts)) / esc, n = 4)
  marcas_y <- marcas_y[marcas_y * esc <= tope]
  axis(2, at = marcas_y * esc, labels = miles(marcas_y))
  title(ylab = sprintf("%s%s", tools::toTitleCase(g$nombre), if (en_miles) " (miles)" else ""), line = 2.3)
  axis(1, at = seq(0, max(h$breaks), by = 10), labels = FALSE, tcl = -0.15)
  axis(1, at = seq(0, max(h$breaks), by = 20))
  if (ancho >= 10) {
    etiqueta <- if (en_miles && max(h$counts) < 1e5) formatC(h$counts / esc, format = "f", digits = 1)
                else miles(round(h$counts / esc))
    # barras demasiado pequeñas para la escala: "<1" (o "<0.1") en vez de un engañoso "0"
    minimo <- if (en_miles && max(h$counts) < 1e5) 0.1 else 1
    etiqueta[h$counts > 0 & h$counts / esc < minimo] <- paste0("<", minimo)
    etiqueta[h$counts == 0] <- ""
    text(h$mids, h$counts, etiqueta, pos = 3, offset = 0.2, cex = 0.62, xpd = NA)
  }
  box(bty = "l")
}

tabla_de <- function(g, ancho) {
  h <- g$hist[[as.character(ancho)]]
  tab <- data.frame(intervalo = sprintf("[%d, %d)", head(h$breaks, -1), h$breaks[-1]), n = h$counts,
                    pct = round(100 * h$counts / sum(h$counts), 2))
  names(tab)[2] <- g$nombre
  tab
}
for (a in ANCHOS[ANCHOS > 1]) {
  tab <- merge(tabla_de(grupos$casos, a), tabla_de(grupos$muertes, a), by = "intervalo",
               suffixes = c("_casos", "_muertes"), sort = FALSE)
  tab$letalidad_pct <- round(100 * tab$muertes / pmax(tab$casos, 1), 2)   # % de los casos que murieron
  cat(sprintf("\nCasos y muertes por intervalo de %d años:\n", a)); print(tab, row.names = FALSE)
}

# ---- 2b. Histogramas por fecha de notificación -------------------------------
# Barras de INTERVALO_FECHA ("week": lunes a domingo; "month": mes calendario). Mismos cortes
# para casos y muertes.
inicio_fecha <- if (INTERVALO_FECHA == "week") {
  f0 <- min(fechas$casos); f0 - (as.integer(format(f0, "%u")) - 1L)            # lunes de la 1.a semana
} else as.Date(format(min(fechas$casos), "%Y-%m-01"))
cortes_fecha <- seq(inicio_fecha, by = INTERVALO_FECHA, length.out = 1000)
cortes_fecha <- cortes_fecha[seq_len(which(cortes_fecha > max(fechas$casos))[1])]
conteo_fecha <- lapply(fechas, function(f) tabulate(findInterval(as.numeric(f), as.numeric(cortes_fecha)),
                                                    length(cortes_fecha) - 1L))
stopifnot(sum(conteo_fecha$casos) == length(fechas$casos), sum(conteo_fecha$muertes) == length(fechas$muertes))
nombre_intervalo <- c(week = "semana", month = "mes")[[INTERVALO_FECHA]]
MESES_ES <- c("enero", "febrero", "marzo", "abril", "mayo", "junio", "julio", "agosto",
              "septiembre", "octubre", "noviembre", "diciembre")

grafico_fecha <- function(k) {
  g <- grupos[[k]]; n <- conteo_fecha[[k]]
  op <- par(mar = c(7, 6, 4, 1), mgp = c(4.2, 0.8, 0)); on.exit(par(op))
  izq <- head(cortes_fecha, -1); der <- cortes_fecha[-1]
  plot(NULL, xlim = range(as.numeric(cortes_fecha)), ylim = c(0, max(n) * if (MARCAR_ETAPAS) 1.22 else 1.08), xaxs = "i", yaxs = "i",
       xaxt = "n", yaxt = "n", xlab = "", ylab = sprintf("Número de %s por %s", g$nombre, nombre_intervalo),
       main = sprintf("%s por %s de notificación", tools::toTitleCase(g$nombre), nombre_intervalo))
  rect(as.numeric(izq), 0, as.numeric(der), n, col = g$color, border = "white", lwd = 0.3)
  axis(2, at = pretty(c(0, max(n))), labels = miles(pretty(c(0, max(n)))), las = 1)
  meses <- seq(as.Date(format(min(cortes_fecha), "%Y-%m-01")), max(cortes_fecha), by = "month")
  axis(1, at = as.numeric(meses), labels = FALSE, tcl = -0.25)
  trimestres <- meses[format(meses, "%m") %in% c("01", "04", "07", "10")]
  axis(1, at = as.numeric(trimestres), labels = FALSE)
  # "enero 2021", ... inclinadas para que quepan; nombres en español sin depender del locale del sistema
  text(as.numeric(trimestres), par("usr")[3] - 0.035 * diff(par("usr")[3:4]),
       paste(MESES_ES[as.integer(format(trimestres, "%m"))], format(trimestres, "%Y")),
       srt = 40, adj = c(1, 1), xpd = NA)
  title(xlab = "Fecha de notificación", line = 5.6)
  if (MARCAR_ETAPAS) {
    fe <- as.Date(FECHAS_ETAPAS)
    abline(v = as.numeric(fe), lty = 2, lwd = 2.2, col = "grey25")
    # número de la etapa dentro de un círculo sobre cada línea; alturas escalonadas para que no se enciman
    altura <- max(n) * c(1.16, 1.09, 1.02)[(seq_along(fe) - 1) %% 3 + 1]
    points(as.numeric(fe), altura, pch = 21, cex = 3.2, lwd = 1.5, col = "grey25", bg = "white")
    text(as.numeric(fe), altura, seq_along(fe), cex = 0.95, font = 2, col = "grey15")
  }
  pico <- which.max(n)
  mtext(sprintf("%s %s | %s a %s | pico: %s %s en la %s del %s", miles(sum(n)), g$nombre,
                min(fechas[[k]]), max(fechas[[k]]), miles(n[pico]), g$nombre, nombre_intervalo,
                format(cortes_fecha[pico], "%d-%m-%Y")), side = 3, line = 0.3, cex = 0.85)
  if (MARCAR_ETAPAS) legend("topright", bty = "n", cex = 0.85, title = "Inicio de la etapa de vacunación",
                            lty = c(2, rep(NA, length(FECHAS_ETAPAS))), lwd = 2.2, col = "grey25",
                            legend = c("(línea discontinua)",
                                       sprintf("(%d)  %s", seq_along(FECHAS_ETAPAS),
                                               format(as.Date(FECHAS_ETAPAS), "%d-%m-%Y"))))
}

# ---- 3. PDF ------------------------------------------------------------------
# cairo_pdf incrusta la fuente en el PDF y maneja bien las tildes
fuente_ok <- capabilities("cairo") && (!nzchar(Sys.which("fc-list")) ||
  length(system2("fc-list", shQuote(FUENTE), stdout = TRUE)) > 0)
if (!fuente_ok) warning("No se encontró la fuente '", FUENTE, "'; se usa la serif por defecto")
cairo_pdf(REPORTE_PDF, width = 11, height = 8.5, onefile = TRUE,
          family = if (fuente_ok) FUENTE else "serif")
tryCatch({
  for (g in grupos) for (a in ANCHOS) grafico_hist(g, a)
  for (k in names(grupos)) grafico_fecha(k)
}, finally = dev.off())
cat(sprintf("\nInforme PDF guardado en %s\n", normalizePath(REPORTE_PDF)))

# ---- 4. PNG para el artículo (una figura por columna) ----------------------
dir.create(CARPETA_PNG, showWarnings = FALSE, recursive = TRUE)
archivos_png <- character(0)
for (g in grupos) for (a in ANCHOS) {
  archivo <- file.path(CARPETA_PNG, sprintf("hist_edad_%s_%danios.png", g$nombre, a))
  png(archivo, width = ANCHO_PNG, height = ALTO_PNG, units = "in", res = DPI_PNG,
      pointsize = PUNTOS_PNG, type = "cairo", family = if (fuente_ok) FUENTE else "serif")
  tryCatch(grafico_hist_columna(g, a), finally = dev.off())
  archivos_png <- c(archivos_png, archivo)
}
cat(sprintf("\n%d figuras PNG (%.2f x %.2f in, %d dpi) guardadas en %s:\n", length(archivos_png),
            ANCHO_PNG, ALTO_PNG, DPI_PNG, normalizePath(CARPETA_PNG)))
cat(paste0("  ", basename(archivos_png)), sep = "\n")
