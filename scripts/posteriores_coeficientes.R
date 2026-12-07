# =============================================================================
# DISTRIBUCIONES POSTERIORES DE LOS COEFICIENTES (posteriores_coeficientes.R)
#   Usa los draws guardados por modelo_regresion_hamiltonian.R (salida/modelo_regresion_hamiltonian.rds)
#   y dibuja la distribución posterior de cada coeficiente del modelo:
#     log(pi / (1 - pi)) = b0 + b1*edad_10 + b2*sexom + b3*meses
#                          + gamma_dep + delta_etn + phi_etapa
#   Cada panel es un histograma de los draws con su densidad, la media del posterior y el
#   intervalo de credibilidad del 95 %, junto con exp(coeficiente) (razón de odds).
#   b0 es el intercepto SIN centrar: los log-odds de una mujer de edad 0, notificada el primer día,
#   en el departamento, etnia y etapa de referencia.
#   Al final hay un resumen (forest plot) de las razones de odds.
#
# Salida: salida/posteriores_coeficientes.pdf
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
    if (nzchar(p) && grepl("posteriores_coeficientes", p)) return(dirname(normalizePath(p)))
  }
  if (file.exists(file.path("scripts", "posteriores_coeficientes.R"))) return(normalizePath("scripts"))
  getwd()
}
setwd(carpeta_script())

MODELO_RDS  <- "salida/modelo_regresion_hamiltonian.rds"
REPORTE_PDF <- "salida/posteriores_coeficientes.pdf"
FUENTE      <- "Latin Modern Roman"   # serif de LaTeX; "serif" si no está instalada
PANELES     <- c(3, 3)                # filas, columnas de paneles por página
NIVEL_IC    <- 0.95

# ---- 1. Draws ------------------------------------------------------------------
if (!file.exists(MODELO_RDS)) stop("No se encontró ", MODELO_RDS, ". Corre modelo_regresion_hamiltonian.R.")
modelo <- readRDS(MODELO_RDS)
beta <- modelo$beta
d <- ncol(beta)

# Símbolo de cada coeficiente (plotmath) y descripción
simbolo <- vector("list", d); descripcion <- character(d); grupo <- character(d)
simbolo[[1]] <- quote(b[0]); descripcion[1] <- "intercepto"; grupo[1] <- "numérico"
etiq_num <- c(edad_10 = "edad (por década)", sexom = "sexo masculino", meses = "fecha (por mes)")
for (j in seq_along(modelo$idx_num)) {
  p <- modelo$idx_num[j]
  simbolo[[p]] <- bquote(b[.(j)]); descripcion[p] <- etiq_num[[colnames(beta)[p]]]; grupo[p] <- "numérico"
}
letra <- c(departamento = "gamma", etnia = "delta", etapa_vacunacion = "phi")
titulo_grupo <- c(departamento = "Departamento (ref.: %s)", etnia = "Pertenencia étnica (ref.: %s)",
                  etapa_vacunacion = "Etapa de vacunación (ref.: %s)")
for (v in names(modelo$idx_cat)) {
  idx <- modelo$idx_cat[[v]]
  niv <- modelo$niveles[[v]][-1]
  for (j in seq_along(idx)) {
    simbolo[[idx[j]]] <- substitute(L[n], list(L = as.name(letra[[v]]), n = niv[j]))
    descripcion[idx[j]] <- gsub("_", " ", niv[j])
    grupo[idx[j]] <- v
  }
}

alfa <- (1 - NIVEL_IC) / 2
resumen <- data.frame(
  parametro = colnames(beta), descripcion = descripcion, grupo = grupo,
  media = colMeans(beta), sd = apply(beta, 2, sd),
  inf = apply(beta, 2, quantile, alfa), sup = apply(beta, 2, quantile, 1 - alfa),
  prob_positivo = colMeans(beta > 0), row.names = NULL)
resumen$OR <- exp(resumen$media); resumen$OR_inf <- exp(resumen$inf); resumen$OR_sup <- exp(resumen$sup)
print(format(resumen[, c("parametro", "media", "sd", "inf", "sup", "OR", "OR_inf", "OR_sup", "prob_positivo")],
             digits = 4), row.names = FALSE)

# ---- 2. PDF ------------------------------------------------------------------
fuente <- if (nzchar(Sys.which("fc-list")) && length(system2("fc-list", shQuote(FUENTE), stdout = TRUE)) > 0) FUENTE else "serif"
dir.create(dirname(REPORTE_PDF), showWarnings = FALSE, recursive = TRUE)
cairo_pdf(REPORTE_PDF, width = 8.5, height = 11, family = fuente, onefile = TRUE)

col_hist <- "#9DB4D9"; col_dens <- "#1F4E9A"; col_ic <- "#D62728"
fmt <- function(x) formatC(x, digits = 3, format = "fg", flag = "#")
panel <- function(p) {
  x <- beta[, p]; r <- resumen[p, ]
  h <- hist(x, breaks = 40, plot = FALSE)
  dens <- density(x, adjust = 1.2)
  ylim <- c(0, max(h$density, dens$y) * 1.25)
  plot(h, freq = FALSE, col = col_hist, border = "white", ylim = ylim, main = "", xlab = "", ylab = "",
       yaxt = "n", las = 1)
  lines(dens, col = col_dens, lwd = 2)
  segments(r$inf, 0, r$sup, 0, col = col_ic, lwd = 5, lend = 1)
  abline(v = r$media, col = col_ic, lwd = 1.8)
  abline(v = c(r$inf, r$sup), col = col_ic, lty = 2, lwd = 1.2)
  title(main = as.expression(simbolo[[p]]), cex.main = 1.6, line = 2.5)
  mtext(r$descripcion, side = 3, line = 0.6, cex = 0.85)
  mtext(sprintf("media %s, IC %g%% [%s, %s]", fmt(r$media), 100 * NIVEL_IC, fmt(r$inf), fmt(r$sup)),
        side = 1, line = 2.4, cex = 0.7)
  if (p != 1) mtext(sprintf("razón de odds %s [%s, %s]", fmt(r$OR), fmt(r$OR_inf), fmt(r$OR_sup)),
                    side = 1, line = 3.4, cex = 0.7)
}

# Portada
par(mar = c(0, 0, 0, 0)); plot.new()
lineas <- c(
  "Distribuciones posteriores de los coeficientes",
  "",
  "Modelo con fases de vacunación, ajustado con Stan (HMC / NUTS)",
  sprintf("%s draws del posterior; entrenamiento con %s casos", format(nrow(beta), big.mark = " "),
          format(modelo$N, big.mark = " ")),
  "",
  "logit(pi) = b0 + b1·edad_10 + b2·sexom + b3·meses + gamma_dep + delta_etn + phi_etapa",
  "",
  "Cada panel: histograma de los draws, densidad (línea azul),",
  sprintf("media del posterior (línea roja) e intervalo de credibilidad del %g %% (barra y líneas rojas).", 100 * NIVEL_IC),
  "exp(coeficiente) es la razón de odds: cuántas veces cambian los odds de morir",
  "por una unidad del predictor o respecto al nivel de referencia, con lo demás igual.",
  "",
  "b0 es el intercepto sin centrar: log-odds de una mujer de edad 0 notificada el",
  sprintf("primer día (%s), en las categorías de referencia: %s.", format(modelo$FECHA_0),
          paste(vapply(modelo$niveles, `[`, "", 1), collapse = ", ")))
text(0.06, 0.9 - (seq_along(lineas) - 1) * 0.03, lineas, adj = c(0, 1),
     cex = c(1.8, rep(1.05, length(lineas) - 1)), font = c(2, rep(1, length(lineas) - 1)))

# Paneles, una sección por grupo de coeficientes
secciones <- list("Intercepto y predictores numéricos" = which(grupo == "numérico"))
for (v in names(modelo$idx_cat))
  secciones[[sprintf(titulo_grupo[[v]], gsub("_", " ", modelo$niveles[[v]][1]))]] <- modelo$idx_cat[[v]]
por_pagina <- prod(PANELES)
for (s in names(secciones)) {
  ids <- secciones[[s]]
  for (pag in split(ids, ceiling(seq_along(ids) / por_pagina))) {
    disp <- if (length(ids) <= 4) c(2, 2) else PANELES     # pocos paneles: más grandes
    par(mfrow = disp, mar = c(4.6, 1.5, 4.2, 1.5), oma = c(0, 0, 3, 0), cex.axis = 0.9)
    for (p in pag) panel(p)
    mtext(s, outer = TRUE, side = 3, line = 1, cex = 1.3, font = 2)
  }
}

# Forest plot de las razones de odds (sin el intercepto)
forest <- function(ids, titulo) {
  r <- resumen[ids, ]
  n <- nrow(r); y <- rev(seq_len(n))
  xlim <- range(r$OR_inf, r$OR_sup, 1)
  numerico <- all(r$grupo == "numérico")
  par(mfrow = c(1, 1), mar = c(5, if (numerico) 13 else 9, 4, 9), oma = c(0, 0, 0, 0))
  plot(r$OR, y, log = "x", xlim = xlim, ylim = c(0.5, n + 0.5), yaxt = "n", pch = 19, col = col_dens,
       xlab = "Razón de odds (escala logarítmica)", ylab = "", main = titulo, cex.main = 1.15)
  abline(h = y, col = "grey93")
  abline(v = 1, lty = 2, col = "grey40")
  segments(r$OR_inf, y, r$OR_sup, y, col = col_dens, lwd = 2.5)
  points(r$OR, y, pch = 19, col = col_dens)
  if (numerico) {      # símbolo + descripción
    axis(2, at = y, labels = sapply(ids, function(p) as.expression(simbolo[[p]])), las = 1, tick = FALSE,
         line = -0.6, cex.axis = 1.1)
    mtext(r$descripcion, side = 2, at = y, line = 3, las = 1, adj = 1, cex = 0.9, col = "grey30")
  } else {             # nombre del nivel (el símbolo con subíndice lo repetiría)
    mtext(r$descripcion, side = 2, at = y, line = 0.8, las = 1, adj = 1, cex = 0.85)
  }
  # razón de odds e IC 95 %, en una columna a la derecha
  mtext(sprintf("%.2f [%.2f, %.2f]", r$OR, r$OR_inf, r$OR_sup), side = 4, at = y, line = 0.6, las = 1,
        adj = 0, cex = 0.75, family = "mono")
  mtext(sprintf("OR [IC %g %%]", 100 * NIVEL_IC), side = 4, at = n + 0.5, line = 0.6, las = 1, adj = 0,
        padj = -0.6, cex = 0.8, font = 2)
}
forest(modelo$idx_num, "Razones de odds: predictores numéricos")
for (v in names(modelo$idx_cat))
  forest(modelo$idx_cat[[v]], sprintf(paste("Razones de odds:", tolower(titulo_grupo[[v]])),
                                      gsub("_", " ", modelo$niveles[[v]][1])))

# Tabla
par(mfrow = c(1, 1), mar = c(0, 0, 0, 0)); plot.new()
tab <- with(resumen, sprintf("%-32s %9.4f %8.4f %9.4f %9.4f %9.4f", substr(parametro, 1, 32), media, sd, inf, sup, OR))
cab <- sprintf("%-32s %9s %8s %9s %9s %9s", "parámetro", "media", "sd", "IC inf", "IC sup", "exp(media)")
lineas <- c(cab, strrep("-", nchar(cab)), tab)
text(0.03, 0.97 - (seq_along(lineas) - 1) * 0.0195, lineas, adj = c(0, 1), family = "mono", cex = 0.72)
dev.off()
message("PDF guardado en ", REPORTE_PDF)
