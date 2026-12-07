# =============================================================================
# PCA DE LAS VARIABLES NUMÉRICAS (pca_variables_numericas.R)
#   Análisis de componentes principales sobre las variables numéricas de datos_modelo.rds
#   (generado por eda.R), en R base. Resultado: un informe PDF.
#
# Variables numéricas del dataset y cuáles entran:
#   edad_anios             SÍ  edad en años
#   fecha_de_notificacion  SÍ  como número: días desde la primera notificación
#   edad_10                NO  es edad_anios / 10: la misma información (colinealidad perfecta)
#   id_de_caso             NO  es un identificador; sigue el orden de notificación, no mide nada
#   y                      NO  es el desenlace del modelo; se usa para colorear los gráficos
#   Las categóricas (sexo, etnia, departamento, etapa) no entran; la etapa también colorea.
#
# El PCA se hace sobre las variables ESTANDARIZADAS (media 0, sd 1), porque edad y fecha están
# en unidades muy distintas: sin estandarizar, la fecha (cientos de días) dominaría.
#
# Salida: salida/pca_variables_numericas.pdf
# =============================================================================

# ---- 0. Configuración (cambia esto) -----------------------------------------
carpeta_script <- function() {   # las rutas son relativas a la carpeta de este script (scripts/)
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)          # Rscript
  if (length(arg) == 1) return(dirname(normalizePath(sub("^--file=", "", arg))))
  for (i in rev(seq_len(sys.nframe()))) {                                            # source()
    f <- sys.frame(i)$ofile
    if (!is.null(f)) return(dirname(normalizePath(f)))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) { # RStudio
    p <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(p) && grepl("pca_variables_numericas", p)) return(dirname(normalizePath(p)))
  }
  if (file.exists(file.path("scripts", "pca_variables_numericas.R"))) return(normalizePath("scripts"))
  getwd()
}
setwd(carpeta_script())

DATOS_MODELO <- c("datos_modelo.rds", "salida/datos_modelo.rds")  # se usa el primero que exista
REPORTE_PDF  <- "salida/pca_variables_numericas.pdf"
# Variables del PCA. Puedes agregar "edad_10", "id_de_caso" o "y" para ver qué pasa: el script
# avisa si hay variables perfectamente colineales.
VARIABLES    <- c("edad_anios", "fecha_de_notificacion")
ESTANDARIZAR <- TRUE      # TRUE = PCA sobre la matriz de correlaciones (recomendado)
N_PUNTOS     <- 20000     # casos al azar que se dibujan en los diagramas de dispersión
SEED         <- 84735

set.seed(SEED)
dir.create(dirname(REPORTE_PDF), showWarnings = FALSE, recursive = TRUE)
miles <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)

# ---- 1. Datos ---------------------------------------------------------------
ruta_datos <- DATOS_MODELO[file.exists(DATOS_MODELO)][1]
if (is.na(ruta_datos)) stop("No se encontró ", paste(DATOS_MODELO, collapse = " ni "), ". Corre eda.R o corrige la ruta.")
message("Leyendo ", ruta_datos, " ...")
dm <- readRDS(ruta_datos)

faltan <- setdiff(VARIABLES, names(dm))
if (length(faltan) > 0) stop("Variables que no están en los datos: ", paste(faltan, collapse = ", "))
fecha_0 <- min(dm$fecha_de_notificacion)
como_numero <- function(v) {
  x <- dm[[v]]
  if (inherits(x, "Date")) as.numeric(x - fecha_0) else as.numeric(x)
}
X <- sapply(VARIABLES, como_numero)
colnames(X)[colnames(X) == "fecha_de_notificacion"] <- "dias_desde_inicio"
completos <- stats::complete.cases(X)
X <- X[completos, , drop = FALSE]
desenlace <- dm$y[completos]
etapa     <- droplevels(dm$etapa[completos])
rm(dm); invisible(gc())
if (ncol(X) < 2) stop("El PCA necesita al menos 2 variables")
cat(sprintf("Casos: %s | variables: %s | fecha 0 = %s\n", miles(nrow(X)),
            paste(colnames(X), collapse = ", "), fecha_0))

# ---- 2. Descriptivos y correlaciones ----------------------------------------
descriptivos <- t(apply(X, 2, function(v) c(media = mean(v), sd = sd(v), min = min(v),
                                            mediana = median(v), max = max(v))))
correlaciones <- cor(X)
cat("\nDescriptivos:\n"); print(round(descriptivos, 3))
cat("\nMatriz de correlaciones:\n"); print(round(correlaciones, 3))
colineales <- which(abs(correlaciones) > 0.999 & upper.tri(correlaciones), arr.ind = TRUE)
aviso_colineal <- if (nrow(colineales) > 0) {
  paste0("AVISO: variables (casi) perfectamente colineales: ",
         paste(sprintf("%s ~ %s", rownames(correlaciones)[colineales[, 1]],
                       colnames(correlaciones)[colineales[, 2]]), collapse = "; "),
         ". Aportan la misma información; un componente tendrá varianza ~0.")
} else character(0)
if (length(aviso_colineal)) warning(aviso_colineal)

# ---- 3. PCA -----------------------------------------------------------------
pca <- prcomp(X, center = TRUE, scale. = ESTANDARIZAR)
var_comp <- pca$sdev^2
tabla_var <- data.frame(componente = colnames(pca$rotation),
                        autovalor = var_comp,
                        pct_varianza = 100 * var_comp / sum(var_comp),
                        pct_acumulado = 100 * cumsum(var_comp) / sum(var_comp))
cargas <- pca$rotation                                   # coeficientes de cada variable en cada CP
# correlación de cada variable con cada componente (cargas escaladas por la sd del componente)
cor_var_cp <- sweep(cargas, 2, pca$sdev, `*`)
if (!ESTANDARIZAR) cor_var_cp <- cor_var_cp / apply(X, 2, sd)
cos2 <- cor_var_cp^2                                     # calidad de representación de cada variable
contribucion <- 100 * sweep(cargas^2, 2, colSums(cargas^2), `/`)  # % de cada variable en cada CP

cat("\nVarianza explicada:\n"); print(tabla_var, row.names = FALSE, digits = 4)
cat("\nCargas (vectores propios):\n"); print(round(cargas, 4))
cat("\nCorrelación variable-componente:\n"); print(round(cor_var_cp, 4))

# Puntajes de una submuestra para los gráficos (calculados sobre todos los casos no hace falta)
idx <- sample.int(nrow(X), min(N_PUNTOS, nrow(X)))
idx <- idx[order(desenlace[idx])]   # los fallecidos al final: se dibujan encima y no quedan tapados
puntajes <- pca$x[idx, , drop = FALSE]
y_m <- desenlace[idx]; etapa_m <- etapa[idx]
X_m <- X[idx, , drop = FALSE]

# ---- 4. Gráficos ------------------------------------------------------------
# Sobrevivientes: azul claro y pequeño (fondo). Fallecidos: rojo intenso, más grandes y con borde oscuro.
col_y     <- c("0" = adjustcolor("#8FA8D0", 0.18), "1" = adjustcolor("#E3001B", 0.85))
cex_y     <- c("0" = 0.35, "1" = 0.75)
pch_y     <- c("0" = 16, "1" = 21)                 # 21 = círculo con borde
borde_y   <- c("0" = NA, "1" = adjustcolor("#5A0000", 0.9))
pal_etapa <- c("#4C72B0", "#DD8452", "#55A868", "#C44E52", "#8172B3", "#937860", "#DA8BC3", "#8C8C8C")
col_etapa <- setNames(pal_etapa[(seq_along(levels(etapa)) - 1) %% length(pal_etapa) + 1], levels(etapa))

grafico_datos <- function() {   # las variables originales antes del PCA
  op <- par(mar = c(5, 4, 4, 1)); on.exit(par(op))
  if (ncol(X_m) == 2) {
    plot(X_m[, 1], X_m[, 2], pch = pch_y[as.character(y_m)], cex = cex_y[as.character(y_m)],
         col = ifelse(y_m == 1, borde_y["1"], col_y["0"]), bg = col_y[as.character(y_m)], lwd = 0.4,
         xlab = colnames(X_m)[1], ylab = colnames(X_m)[2],
         main = sprintf("Variables originales (%s casos al azar)", miles(nrow(X_m))))
    legend("topright", pch = pch_y, col = c(col_y["0"], borde_y["1"]), pt.bg = col_y, pt.cex = c(1, 1.3),
           legend = c("sobrevivió", "murió"), bg = "white")
  } else {
    pairs(X_m, pch = 16, cex = 0.3, col = col_y[as.character(y_m)],
          main = sprintf("Variables originales (%s casos al azar)", miles(nrow(X_m))))
  }
}
grafico_correlaciones <- function() {
  op <- par(mar = c(8, 8, 4, 2)); on.exit(par(op))
  p <- ncol(correlaciones)
  image(1:p, 1:p, correlaciones[, p:1], zlim = c(-1, 1), axes = FALSE, xlab = "", ylab = "",
        col = hcl.colors(41, "Blue-Red 3"), main = "Matriz de correlaciones")
  axis(1, 1:p, colnames(correlaciones), las = 2); axis(2, 1:p, rev(colnames(correlaciones)), las = 1)
  text(rep(1:p, p), rep(p:1, each = p), sprintf("%.3f", correlaciones), cex = 1.2)
}
grafico_scree <- function() {
  op <- par(mar = c(5, 4, 4, 4)); on.exit(par(op))
  b <- barplot(tabla_var$pct_varianza, names.arg = tabla_var$componente, col = "#C9D6EA",
               border = "white", ylim = c(0, 105), ylab = "% de la varianza total",
               main = "Varianza explicada por cada componente")
  lines(b, tabla_var$pct_acumulado, type = "b", pch = 19, col = "#C44E52", lwd = 2)
  text(b, tabla_var$pct_varianza, sprintf("%.1f%%", tabla_var$pct_varianza), pos = 3)
  if (ESTANDARIZAR) abline(h = 100 / ncol(X), lty = 2, col = "grey50")   # criterio de Kaiser
  legend("topright", bty = "n", lwd = c(2, 1), lty = c(1, 2), col = c("#C44E52", "grey50"),
         legend = c("% acumulado", if (ESTANDARIZAR) "Kaiser: autovalor = 1" else ""))
}
grafico_circulo <- function() {   # círculo de correlaciones (variables sobre CP1-CP2)
  op <- par(mar = c(5, 5, 4, 1), pty = "s"); on.exit(par(op))
  plot(NULL, xlim = c(-1.1, 1.1), ylim = c(-1.1, 1.1), asp = 1,
       xlab = sprintf("CP1 (%.1f%%)", tabla_var$pct_varianza[1]),
       ylab = sprintf("CP2 (%.1f%%)", tabla_var$pct_varianza[2]),
       main = "Círculo de correlaciones")
  symbols(0, 0, circles = 1, inches = FALSE, add = TRUE, fg = "grey60")
  abline(h = 0, v = 0, lty = 3, col = "grey60")
  arrows(0, 0, cor_var_cp[, 1], cor_var_cp[, 2], length = 0.1, col = "#4C72B0", lwd = 2)
  text(cor_var_cp[, 1] * 1.08, cor_var_cp[, 2] * 1.08, rownames(cor_var_cp), col = "#4C72B0", font = 2)
}
grafico_puntajes <- function(colores, etiquetas, titulo, cex = 0.4, pch = 16, fondo = NA) {
  op <- par(mar = c(5, 4, 4, 1)); on.exit(par(op))
  plot(puntajes[, 1], puntajes[, 2], pch = pch, cex = cex, col = colores, bg = fondo, lwd = 0.4,
       xlab = sprintf("CP1 (%.1f%%)", tabla_var$pct_varianza[1]),
       ylab = sprintf("CP2 (%.1f%%)", tabla_var$pct_varianza[2]), main = titulo)
  abline(h = 0, v = 0, lty = 3, col = "grey50")
  # biplot: flechas de las variables, escaladas para verse sobre la nube de puntos
  esc <- 0.8 * min(diff(range(puntajes[, 1])), diff(range(puntajes[, 2]))) / 2
  arrows(0, 0, esc * cargas[, 1], esc * cargas[, 2], length = 0.1, lwd = 2)
  text(esc * cargas[, 1] * 1.12, esc * cargas[, 2] * 1.12, rownames(cargas), font = 2)
  legend("topright", pch = if (is.null(etiquetas$pch)) 16 else etiquetas$pch,
         col = adjustcolor(etiquetas$col, 1), pt.bg = if (is.null(etiquetas$bg)) NA else etiquetas$bg, legend = etiquetas$txt,
         bg = "white", cex = 0.8)
}
grafico_biplot_y <- function() grafico_puntajes(
  ifelse(y_m == 1, borde_y["1"], col_y["0"]),
  list(col = c(col_y["0"], borde_y["1"]), bg = col_y, pch = pch_y, txt = c("sobrevivió", "murió")),
  "Biplot CP1-CP2, coloreado por el desenlace",
  cex = cex_y[as.character(y_m)], pch = pch_y[as.character(y_m)], fondo = col_y[as.character(y_m)])
grafico_biplot_etapa <- function() grafico_puntajes(adjustcolor(col_etapa[as.character(etapa_m)], 0.35),
  list(col = col_etapa, txt = names(col_etapa)), "Biplot CP1-CP2, coloreado por la etapa de vacunación")
grafico_cp_por_y <- function() {   # ¿separan los componentes a quienes murieron?
  op <- par(mfrow = c(1, min(3, ncol(puntajes))), mar = c(4, 4, 3, 1)); on.exit(par(op))
  for (j in seq_len(min(3, ncol(puntajes)))) {
    boxplot(puntajes[, j] ~ factor(y_m, 0:1, c("sobrevivió", "murió")), col = c("#C9D6EA", "#E8B4B4"),
            outline = FALSE, xlab = "", ylab = "puntaje", main = colnames(puntajes)[j])
  }
}
grafico_contribucion <- function() {
  op <- par(mar = c(5, 4, 4, 1)); on.exit(par(op))
  k <- min(3, ncol(contribucion))
  barplot(t(contribucion[, 1:k, drop = FALSE]), beside = TRUE, col = pal_etapa[1:k], border = "white",
          ylim = c(0, 110), ylab = "% de contribución", legend.text = colnames(contribucion)[1:k],
          args.legend = list(x = "topright", bty = "n"),
          main = "Contribución de cada variable a cada componente")
  abline(h = 100 / nrow(contribucion), lty = 2, col = "grey50")   # contribución esperada si fuera uniforme
}

# ---- 5. Informe PDF ---------------------------------------------------------
pagina_texto <- function(titulo, lineas, cex = 0.85, por_pagina = 44) {
  bloques <- split(lineas, ceiling(seq_along(lineas) / por_pagina))
  for (k in seq_along(bloques)) {
    op <- par(mar = c(1, 1, 2, 1)); plot.new()
    title(if (k == 1) titulo else paste(titulo, "(cont.)"), adj = 0, cex.main = 1.3)
    l <- bloques[[k]]
    text(0, 1 - (seq_along(l) - 1) / por_pagina, l, adj = c(0, 1), family = "mono", cex = cex)
    par(op)
  }
}
salida_texto <- function(x, ...) paste0("  ", capture.output(print(x, ...)))

pc1_dom <- rownames(cargas)[which.max(abs(cargas[, 1]))]
interpretacion <- c(
  sprintf("CP1 explica %.1f%% de la varianza; la variable con más peso es %s.", tabla_var$pct_varianza[1], pc1_dom),
  if (ncol(X) == 2 && ESTANDARIZAR) c(
    "Con 2 variables estandarizadas, las cargas son siempre ±(1/sqrt(2), 1/sqrt(2)) = ±0.707: el PCA solo",
    "rota los ejes 45°. Lo único informativo es el reparto de la varianza, que depende de la correlación r:",
    sprintf("  CP1 = (1 + |r|) / 2 = %.1f%%  y  CP2 = (1 - |r|) / 2 = %.1f%%, con r = %.3f.",
            50 * (1 + abs(correlaciones[1, 2])), 50 * (1 - abs(correlaciones[1, 2])), correlaciones[1, 2]),
    if (abs(correlaciones[1, 2]) < 0.3) c(
      "Como r es cercana a 0, las variables son casi independientes y cada componente explica ~50%:",
      "no hay reducción de dimensión posible. Hay que conservar ambas variables (como hace el modelo).")
  ),
  aviso_colineal)

pdf(REPORTE_PDF, width = 11, height = 8.5)
tryCatch({
  pagina_texto("PCA de las variables numéricas de datos_modelo", c(
    sprintf("Generado: %s | datos: %s", format(Sys.time(), "%Y-%m-%d %H:%M"), ruta_datos), "",
    sprintf("Casos: %s (completos en las variables del PCA)", miles(nrow(X))),
    sprintf("Variables: %s", paste(colnames(X), collapse = ", ")),
    sprintf("  dias_desde_inicio = días desde la primera notificación (%s)", fecha_0),
    sprintf("Estandarizadas: %s (PCA sobre la matriz de %s)", if (ESTANDARIZAR) "sí" else "no",
            if (ESTANDARIZAR) "correlaciones" else "covarianzas"),
    "Excluidas: edad_10 (= edad_anios / 10), id_de_caso (identificador), y (desenlace, solo colorea).",
    sprintf("Gráficos de dispersión: %s casos al azar (semilla %d).", miles(nrow(X_m)), SEED), "",
    "Descriptivos:", salida_texto(round(descriptivos, 3)), "",
    "Varianza explicada:", salida_texto(tabla_var, row.names = FALSE, digits = 4), "",
    "Cargas (coeficientes de cada variable en cada componente):", salida_texto(round(cargas, 4)), "",
    "Correlación de cada variable con cada componente:", salida_texto(round(cor_var_cp, 4)), "",
    "Calidad de representación (cos2):", salida_texto(round(cos2, 4)), "",
    "Interpretación:", paste0("  ", interpretacion)))
  grafico_datos()
  grafico_correlaciones()
  grafico_scree()
  grafico_contribucion()
  grafico_circulo()
  grafico_biplot_y()
  grafico_biplot_etapa()
  grafico_cp_por_y()
}, finally = dev.off())
cat("\n"); cat(interpretacion, sep = "\n")
cat(sprintf("\nInforme PDF guardado en %s\n", normalizePath(REPORTE_PDF)))
