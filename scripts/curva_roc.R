# =============================================================================
# CURVA ROC DEL MODELO CON FASES DE VACUNACIÓN, AJUSTADO CON HMC (curva_roc.R)
#   Usa los draws del posterior guardados por modelo_regresion_hamiltonian.R y evalúa el modelo en
#   la MISMA muestra de prueba que ese script: la misma semilla y el mismo sample.int, así que son
#   casos que el modelo no vio al entrenar.
#
#   Puntaje de cada caso: media del posterior de pi (probabilidad de morir), promediando los draws.
#   Curva ROC: para cada corte c, TPR = P(pi >= c | murió) y FPR = P(pi >= c | no murió).
#   AUC: área bajo la curva (regla del trapecio). Es la probabilidad de que un fallecido elegido al
#   azar tenga un puntaje mayor que un sobreviviente elegido al azar; los empates cuentan 1/2.
#   Incertidumbre del posterior: se calcula el AUC con cada draw (pi del draw, no la media) y se da
#   su intervalo de credibilidad del 95 %.
#
#   Los casos con los mismos predictores tienen el mismo puntaje, así que se agrupan
#   (n = casos, k = muertes) y la curva se calcula con conteos ponderados: el resultado es el mismo
#   que caso por caso.
#
# Salida: salida/curva_roc.pdf, salida/matrices_confusion.pdf, ../figures/curva_roc.png y
#         ../figures/matriz_confusion_{prueba,entrenamiento}.png (una columna del artículo)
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
    if (nzchar(p) && grepl("curva_roc", p)) return(dirname(normalizePath(p)))
  }
  if (file.exists(file.path("scripts", "curva_roc.R"))) return(normalizePath("scripts"))
  getwd()
}
setwd(carpeta_script())

DATOS_MODELO  <- c("datos_modelo.rds", "salida/datos_modelo.rds")  # se usa el primero que exista
MODELO_RDS    <- "salida/modelo_regresion_hamiltonian.rds"
REPORTE_PDF   <- "salida/curva_roc.pdf"
MATRICES_PDF  <- "salida/matrices_confusion.pdf"
# Deben coincidir con modelo_regresion_hamiltonian.R (definen la muestra de prueba y la fecha)
SEED          <- 84735     # se usa la guardada en el modelo si existe
FECHAS_ETAPAS <- c("etapa 1" = "2021-02-17", "etapa 2" = "2021-03-06", "etapa 3" = "2021-05-21",
                   "etapa 4" = "2021-06-18", "etapa 5" = "2021-07-14")
NIVEL_PREVIO  <- "pre-vacunacion"
FECHA_SEMANAL <- TRUE
INCLUIR_ENTRENAMIENTO <- TRUE   # dibujar también la curva en los datos de entrenamiento
DRAWS_MEDIA   <- 1000      # draws para la media del posterior de pi (Inf = todos)
DRAWS_AUC     <- 400       # draws con los que se calcula la distribución del AUC
CORTES        <- c(0.5, 0.05)   # cortes que se marcan en la curva (0.05 = CUTOFF del modelo)
FUENTE        <- "Latin Modern Roman"   # serif de LaTeX; "serif" si no está instalada
# Figura para un artículo a doble columna: con \includegraphics[width=\columnwidth]{curva_roc.png}
# el texto queda a PUNTOS_PNG pt reales, como los histogramas de edad.
ROC_PNG       <- "../figures/curva_roc.png"
CORTE_PNG     <- 0.05      # corte de las matrices de confusión PNG del artículo (theta*)
MC_PNG        <- "../figures/matriz_confusion_%s.png"   # %s = prueba / entrenamiento
ANCHO_PNG     <- 3.5       # pulgadas
ALTO_PNG      <- 3.2       # pulgadas (casi cuadrada: los dos ejes van de 0 a 1)
DPI_PNG       <- 300
PUNTOS_PNG    <- 10
BLOQUE        <- 50000     # grupos por bloque al calcular pi (memoria)

miles <- function(x) format(x, big.mark = " ", scientific = FALSE, trim = TRUE)

# ---- 1. Modelo y datos -------------------------------------------------------
if (!file.exists(MODELO_RDS)) stop("No se encontró ", MODELO_RDS, ". Corre modelo_regresion_hamiltonian.R.")
modelo <- readRDS(MODELO_RDS)
if (!is.null(modelo$seed)) SEED <- modelo$seed
ruta_datos <- DATOS_MODELO[file.exists(DATOS_MODELO)][1]
if (is.na(ruta_datos)) stop("No se encontró ", paste(DATOS_MODELO, collapse = " ni "), ".")
message("Leyendo ", ruta_datos, " ...")
dm <- readRDS(ruta_datos)
datos <- list(murio        = as.integer(dm$y),
              edad         = as.numeric(dm$edad_anios),
              sexom        = as.integer(dm$sexo == "m"),
              fecha        = as.integer(dm$fecha_de_notificacion),
              departamento = as.character(dm$departamento),
              etnia        = as.character(dm$etnia))
rm(dm); invisible(gc())
n_total <- length(datos$murio)

# Códigos de las categóricas según los niveles del modelo (el 1 es la referencia)
cortes_etapa <- as.integer(as.Date(FECHAS_ETAPAS))
datos$etapa_vacunacion <- c(NIVEL_PREVIO, names(FECHAS_ETAPAS))[findInterval(datos$fecha, cortes_etapa) + 1L]
VARS_CAT <- names(modelo$idx_cat)
for (v in VARS_CAT) {
  cdg <- match(datos[[v]], modelo$niveles[[v]])
  if (anyNA(cdg)) { warning(sum(is.na(cdg)), " casos con un nivel de '", v, "' que el modelo no tiene: se usa la referencia")
                    cdg[is.na(cdg)] <- 1L }
  datos[[v]] <- cdg
}
datos$dia <- datos$fecha - as.integer(modelo$FECHA_0)
datos$fecha <- NULL
if (FECHA_SEMANAL) datos$dia <- (datos$dia %/% 7L) * 7L + 3L      # igual que al entrenar

# Misma partición que modelo_regresion_hamiltonian.R: set.seed(SEED) y luego sample.int(n_total)
# es la primera llamada aleatoria, los primeros n_test son la prueba y los siguientes N el entrenamiento.
set.seed(SEED)
orden  <- sample.int(n_total)
n_test <- n_total - modelo$N
if (n_test <= 0) stop("El modelo se entrenó con todos los casos: no hay muestra de prueba.")
idx_test  <- orden[seq_len(n_test)]
idx_train <- orden[n_test + seq_len(modelo$N)]
rm(orden)

agrupar <- function(i) {
  clave <- paste(datos$edad[i], datos$sexom[i], datos$dia[i],
                 datos$departamento[i], datos$etnia[i], datos$etapa_vacunacion[i])
  u <- unique(clave); g <- match(clave, u); primera <- i[match(u, clave)]
  gr <- data.frame(edad_anios = datos$edad[primera], sexom = datos$sexom[primera], dia = datos$dia[primera])
  for (v in VARS_CAT) gr[[v]] <- datos[[v]][primera]
  gr$n <- tabulate(g, length(u))
  gr$k <- tabulate(g[datos$murio[i] == 1L], length(u))
  gr
}
message("Agrupando ...")
test  <- agrupar(idx_test)
train <- if (INCLUIR_ENTRENAMIENTO) agrupar(idx_train) else NULL
rm(datos, idx_test, idx_train); invisible(gc())
cat(sprintf("Prueba: %s casos (muertes: %s) en %s grupos\n",
            miles(sum(test$n)), miles(sum(test$k)), miles(nrow(test))))

# ---- 2. Probabilidades -------------------------------------------------------
beta <- modelo$beta
set.seed(SEED + 1)
B_media <- beta[sample(nrow(beta), min(DRAWS_MEDIA, nrow(beta))), , drop = FALSE]
B_auc   <- beta[sample(nrow(beta), min(DRAWS_AUC,   nrow(beta))), , drop = FALSE]

# log-odds de los grupos `i` (filas) para cada draw de B (columnas)
eta_grupos <- function(gr, i, B) {
  E <- cbind(1, gr$edad_anios[i] / 10, gr$sexom[i], gr$dia[i] / 30.4375) %*%
       t(B[, c(1, modelo$idx_num), drop = FALSE])
  for (v in VARS_CAT) E <- E + rbind(0, t(B[, modelo$idx_cat[[v]], drop = FALSE]))[gr[[v]][i], , drop = FALSE]
  E
}
bloques <- function(gr) split(seq_len(nrow(gr)), ceiling(seq_len(nrow(gr)) / BLOQUE))
pi_media <- function(gr) {
  out <- numeric(nrow(gr))
  for (i in bloques(gr)) out[i] <- rowMeans(plogis(eta_grupos(gr, i, B_media)))
  out
}

# Curva ROC con conteos ponderados. Los puntajes empatados forman un solo punto (segmento diagonal).
roc <- function(score, k, n) {
  pos <- rowsum(as.numeric(k), score, reorder = TRUE)[, 1]         # por puntaje distinto, creciente
  neg <- rowsum(as.numeric(n - k), score, reorder = TRUE)[, 1]
  s <- as.numeric(names(pos))
  o <- rev(seq_along(s))                                           # de mayor a menor puntaje
  tpr <- unname(c(0, cumsum(pos[o]) / sum(pos))); fpr <- unname(c(0, cumsum(neg[o]) / sum(neg)))
  list(fpr = fpr, tpr = tpr, corte = c(Inf, s[o]),
       auc = sum(diff(fpr) * (head(tpr, -1) + tail(tpr, -1)) / 2))
}
auc_rapido <- function(score, k, n) {   # el mismo AUC sin guardar la curva
  o <- order(score, decreasing = TRUE)
  # los empates exactos entre grupos son rarísimos con pi continuo; se tratan como en roc() si existen
  if (anyDuplicated(score)) return(roc(score, k, n)$auc)
  tp <- cumsum(as.numeric(k[o])); fp <- cumsum(as.numeric((n - k)[o]))
  P <- tp[length(tp)]; N <- fp[length(fp)]
  sum(diff(c(0, fp)) * (c(0, head(tp, -1)) + tp) / 2) / (P * N)
}
punto_corte <- function(curva, c_) {    # (FPR, TPR) al clasificar como muerte si pi >= c_
  j <- max(which(curva$corte >= c_))
  c(fpr = curva$fpr[j], tpr = curva$tpr[j])
}

message("Probabilidades de la prueba (", nrow(B_media), " draws) ...")
p_test   <- pi_media(test)
roc_test <- roc(p_test, test$k, test$n)
if (!is.null(train)) {
  message("Probabilidades del entrenamiento ...")
  p_train   <- pi_media(train)
  roc_train <- roc(p_train, train$k, train$n)
}

message("AUC con cada uno de ", nrow(B_auc), " draws ...")
auc_draws <- numeric(nrow(B_auc))
for (j0 in seq(1, nrow(B_auc), by = 20)) {            # 20 draws a la vez
  jj <- j0:min(j0 + 19, nrow(B_auc))
  S <- matrix(0, nrow(test), length(jj))
  for (i in bloques(test)) S[i, ] <- eta_grupos(test, i, B_auc[jj, , drop = FALSE])  # logit: mismo orden que pi
  for (m in seq_along(jj)) auc_draws[jj[m]] <- auc_rapido(S[, m], test$k, test$n)
}
rm(S); invisible(gc())
ic_auc <- quantile(auc_draws, c(0.025, 0.975))

# Error de muestreo del AUC (Hanley y McNeil, 1982): cuánto variaría con otra muestra de prueba
P <- sum(as.numeric(test$k)); Nn <- sum(as.numeric(test$n - test$k)); A <- roc_test$auc
q1 <- A / (2 - A); q2 <- 2 * A^2 / (1 + A)
ee_auc <- sqrt((A * (1 - A) + (P - 1) * (q1 - A^2) + (Nn - 1) * (q2 - A^2)) / (P * Nn))

# Corte de Youden: maximiza sensibilidad + especificidad - 1
j_y <- which.max(roc_test$tpr - roc_test$fpr)
youden <- c(fpr = roc_test$fpr[j_y], tpr = roc_test$tpr[j_y], corte = roc_test$corte[j_y])

tabla <- rbind(
  t(sapply(CORTES, function(c_) { pc <- punto_corte(roc_test, c_)
    c(corte = c_, sensibilidad = pc[["tpr"]], especificidad = 1 - pc[["fpr"]]) })),
  c(corte = youden[["corte"]], sensibilidad = youden[["tpr"]], especificidad = 1 - youden[["fpr"]]))
rownames(tabla) <- c(paste("corte", CORTES), "Youden")
cat(sprintf("\nAUC (prueba, media del posterior de pi): %.4f\n", roc_test$auc))
cat(sprintf("  intervalo de credibilidad del 95%% (draws del posterior): (%.4f, %.4f)\n", ic_auc[1], ic_auc[2]))
cat(sprintf("  error estándar de muestreo (Hanley-McNeil): %.4f\n", ee_auc))
if (!is.null(train)) cat(sprintf("AUC (entrenamiento): %.4f\n", roc_train$auc))
cat("\n"); print(round(tabla, 4))

# ---- 3. PDF ------------------------------------------------------------------
fuente <- if (nzchar(Sys.which("fc-list")) && length(system2("fc-list", shQuote(FUENTE), stdout = TRUE)) > 0) FUENTE else "serif"
dir.create(dirname(REPORTE_PDF), showWarnings = FALSE, recursive = TRUE)
cairo_pdf(REPORTE_PDF, width = 7, height = 7, family = fuente, onefile = TRUE)

col_test <- "#1F4E9A"; col_train <- "#E08A1E"
dibujar_curva <- function(curva, ...) {
  # una curva con millones de puntos: se adelgaza a ~5000 sin cambiar la forma visible
  m <- length(curva$fpr)
  j <- if (m > 5000) unique(c(1, round(seq(1, m, length.out = 5000)), m)) else seq_len(m)
  lines(curva$fpr[j], curva$tpr[j], ...)
}

# Página 1: curva ROC. columna = TRUE es la versión PNG para una columna del artículo:
# sin título (va en el caption), texto al tamaño del cuerpo y leyenda corta.
grafico_roc <- function(columna = FALSE) {
  if (columna) par(mar = c(3.1, 3.3, 0.6, 0.7), mgp = c(2, 0.55, 0), tcl = -0.3, las = 1, cex.lab = 1, cex.axis = 0.85)
  else         par(mar = c(5, 5, 4, 1.5), cex.lab = 1.3, cex.axis = 1.1, las = 1)
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i", asp = if (columna) NA else 1,
       xlab = if (columna) "Tasa de falsos positivos" else "Tasa de falsos positivos (1 − especificidad)",
       ylab = if (columna) "Sensibilidad" else "Tasa de verdaderos positivos (sensibilidad)",
       main = if (columna) "" else "Curva ROC: modelo con fases de vacunación (HMC)")
  abline(h = seq(0, 1, 0.2), v = seq(0, 1, 0.2), col = "grey90")
  abline(0, 1, lty = 2, col = "grey50")
  if (!is.null(train)) dibujar_curva(roc_train, col = col_train, lwd = 2, lty = 3)
  dibujar_curva(roc_test, col = col_test, lwd = if (columna) 2 else 2.5)
  points(marcas, pch = c(rep(21, length(CORTES)), 23), bg = c("#D62728", "#2CA02C", "#FFD92F")[seq_len(nrow(marcas))],
         cex = if (columna) 1.2 else 1.6)
  text(marcas, labels = c(sprintf("corte %g", CORTES), sprintf("Youden (%.3f)", youden[["corte"]])),
       pos = 4, offset = if (columna) 0.5 else 0.8, cex = if (columna) 0.8 else 0.95)
  box()
  leyenda <- if (columna) c(sprintf("Prueba: AUC = %.3f", roc_test$auc),
                            if (!is.null(train)) sprintf("Entrenamiento: AUC = %.3f", roc_train$auc), "Azar")
             else c(sprintf("Prueba (%s casos): AUC = %.4f", miles(sum(test$n)), roc_test$auc),
                    if (!is.null(train)) sprintf("Entrenamiento (%s casos): AUC = %.4f", miles(sum(train$n)), roc_train$auc),
                    "Clasificador al azar")
  legend("bottomright", legend = leyenda, col = c(col_test, if (!is.null(train)) col_train, "grey50"),
         lty = c(1, if (!is.null(train)) 3, 2), lwd = c(2.5, if (!is.null(train)) 2, 1), bg = "white",
         cex = if (columna) 0.8 else 0.95, inset = if (columna) 0.02 else 0)
  if (!columna) mtext(sprintf("IC 95 %% del AUC (posterior): %.4f – %.4f", ic_auc[1], ic_auc[2]),
                      side = 3, line = 0.3, cex = 0.95)
}
marcas <- rbind(t(sapply(CORTES, function(c_) punto_corte(roc_test, c_))), youden[c("fpr", "tpr")])
grafico_roc()

# Página 2: detalle de la zona de pocos falsos positivos (la que importa con 2 % de muertes)
x_max <- 0.3
plot(NA, xlim = c(0, x_max), ylim = c(0, 1), xaxs = "i", yaxs = "i",
     xlab = "Tasa de falsos positivos (1 − especificidad)",
     ylab = "Tasa de verdaderos positivos (sensibilidad)",
     main = sprintf("Curva ROC en la prueba, FPR entre 0 y %g", x_max))
abline(h = seq(0, 1, 0.1), v = seq(0, x_max, 0.05), col = "grey90")
abline(0, 1, lty = 2, col = "grey50")
dibujar_curva(roc_test, col = col_test, lwd = 2.5)
points(marcas, pch = c(rep(21, length(CORTES)), 23), bg = c("#D62728", "#2CA02C", "#FFD92F")[seq_len(nrow(marcas))],
       cex = 1.6)
text(marcas, labels = c(sprintf("corte %g", CORTES), sprintf("Youden (%.3f)", youden[["corte"]])),
     pos = 4, offset = 0.8, cex = 0.95)
box()

# Página 3: distribución posterior del AUC
par(mar = c(5, 5, 4, 1.5))
hist(auc_draws, breaks = 30, col = "#9DB4D9", border = "white", main = "Distribución posterior del AUC (prueba)",
     xlab = "AUC calculado con cada draw del posterior", ylab = "Frecuencia")
abline(v = roc_test$auc, col = col_test, lwd = 2.5)
abline(v = ic_auc, lty = 2, lwd = 2, col = "grey30")
legend("topright", bg = "white", cex = 0.95, lty = c(1, 2), lwd = c(2.5, 2), col = c(col_test, "grey30"),
       legend = c(sprintf("AUC con la media de pi: %.4f", roc_test$auc),
                  sprintf("IC 95 %%: %.4f – %.4f", ic_auc[1], ic_auc[2])))

# Página 4: resumen
par(mar = c(0, 0, 0, 0)); plot.new()
lineas <- c(
  "Curva ROC: resumen",
  "",
  sprintf("Modelo: %s (%s draws del posterior)", MODELO_RDS, miles(nrow(beta))),
  sprintf("Prueba: %s casos no usados al entrenar, %s muertes (%.2f %%)",
          miles(sum(test$n)), miles(P), 100 * P / sum(test$n)),
  sprintf("Puntaje: media del posterior de pi con %s draws", miles(nrow(B_media))),
  "",
  sprintf("AUC (prueba): %.4f", roc_test$auc),
  sprintf("  IC 95 %% del posterior (%d draws): %.4f – %.4f", nrow(B_auc), ic_auc[1], ic_auc[2]),
  sprintf("  error estándar de muestreo (Hanley–McNeil): %.4f", ee_auc),
  if (!is.null(train)) sprintf("AUC (entrenamiento, %s casos): %.4f", miles(sum(train$n)), roc_train$auc),
  "",
  sprintf("%-14s %8s %14s %14s", "", "corte", "sensibilidad", "especificidad"),
  sprintf("%-14s %8.4f %14.4f %14.4f", rownames(tabla), tabla[, 1], tabla[, 2], tabla[, 3]),
  "",
  "El AUC es la probabilidad de que un fallecido elegido al azar reciba una probabilidad",
  "estimada mayor que la de un sobreviviente elegido al azar (0.5 = azar, 1 = perfecto).",
  "Youden: corte que maximiza sensibilidad + especificidad − 1.")
text(0.05, 0.95 - (seq_along(lineas) - 1) * 0.045, lineas, adj = c(0, 1), family = "mono",
     cex = c(1.5, rep(0.72, length(lineas) - 1)), font = c(2, rep(1, length(lineas) - 1)))
dev.off()
message("PDF guardado en ", REPORTE_PDF)

# ---- 4. PNG para el artículo (ancho de una columna) ---------------------------
dir.create(dirname(ROC_PNG), showWarnings = FALSE, recursive = TRUE)
png(ROC_PNG, width = ANCHO_PNG, height = ALTO_PNG, units = "in", res = DPI_PNG, pointsize = PUNTOS_PNG,
    type = "cairo", family = fuente)
grafico_roc(columna = TRUE)
dev.off()
message("PNG guardado en ", normalizePath(ROC_PNG))

# ---- 5. Matrices de confusión (cortes 0.05, 0.5 y Youden) -------------------
# Se clasifica como "murió" si pi >= corte, con la misma pi (media del posterior) que la curva ROC.
cortes_mc <- c("Corte 0.05" = 0.05, "Corte 0.5" = 0.5, "Corte de Youden" = youden[["corte"]])
vivos_t <- as.numeric(test$n - test$k); muertos_t <- as.numeric(test$k)
matriz_conf <- function(c_) {
  uno <- p_test >= c_
  matrix(c(sum(muertos_t[uno]), sum(muertos_t[!uno]), sum(vivos_t[uno]), sum(vivos_t[!uno])), 2, byrow = TRUE,
         dimnames = list(observado = c("Murió", "No murió"), predicho = c("Murió", "No murió")))
}
mcs <- lapply(cortes_mc, matriz_conf)
metricas <- t(sapply(mcs, function(m) {
  VP <- m[1, 1]; FN <- m[1, 2]; FP <- m[2, 1]; VN <- m[2, 2]
  c(VP = VP, FN = FN, FP = FP, VN = VN,
    sensibilidad = VP / (VP + FN), especificidad = VN / (VN + FP),
    VPP = VP / (VP + FP), VPN = VN / (VN + FN),
    exactitud = (VP + VN) / sum(m), F1 = 2 * VP / (2 * VP + FP + FN))
}))
metricas <- cbind(corte = cortes_mc, metricas)
cat("\nMatrices de confusión (prueba):\n"); for (nm in names(mcs)) { cat(nm, "\n"); print(mcs[[nm]]) }
print(round(metricas, 4))

cairo_pdf(MATRICES_PDF, width = 11, height = 8.5, family = fuente, onefile = TRUE)
fmt_n   <- function(x) formatC(x, big.mark = " ", format = "d")
fmt_pct <- function(x) sprintf("%.1f %%", 100 * x)
dibujar_matriz <- function(m, titulo, c_) {
  par(mar = c(1, 1, 1, 1)); plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1))
  x0 <- 0.24; x1 <- 0.98; y0 <- 0.10; y1 <- 0.72         # zona de las 4 celdas
  xm <- (x0 + x1) / 2; ym <- (y0 + y1) / 2
  celdas <- list(c(x0, xm, ym, y1), c(xm, x1, ym, y1), c(x0, xm, y0, ym), c(xm, x1, y0, ym))
  correcta <- c(TRUE, FALSE, FALSE, TRUE)
  nombre <- c("VP", "FN", "FP", "VN")
  valores <- c(m[1, 1], m[1, 2], m[2, 1], m[2, 2])
  total_fila <- c(sum(m[1, ]), sum(m[1, ]), sum(m[2, ]), sum(m[2, ]))
  for (i in 1:4) {
    cc <- celdas[[i]]
    frac <- valores[i] / total_fila[i]
    base <- if (correcta[i]) c(44, 160, 44) else c(214, 39, 40)
    col <- rgb(base[1], base[2], base[3], alpha = 40 + 160 * frac, maxColorValue = 255)
    rect(cc[1], cc[3], cc[2], cc[4], col = col, border = "white", lwd = 3)
    xc <- (cc[1] + cc[2]) / 2; yc <- (cc[3] + cc[4]) / 2
    text(xc, yc + 0.075, nombre[i], cex = 1.1, col = "grey25", font = 3)
    text(xc, yc + 0.01, fmt_n(valores[i]), cex = 1.55, font = 2)
    text(xc, yc - 0.07, sprintf("%s de la fila", fmt_pct(frac)), cex = 0.95, col = "grey20")
  }
  text(c((x0 + xm) / 2, (xm + x1) / 2), y1 + 0.035, c("Murió", "No murió"), cex = 1.1, font = 2)
  text(xm, y1 + 0.10, "Predicho", cex = 1.15, col = "grey30")
  text(x0 - 0.02, c((ym + y1) / 2, (y0 + ym) / 2), c("Murió", "No murió"), adj = 1, cex = 1.1, font = 2)
  text(0.03, ym, "Observado", srt = 90, cex = 1.15, col = "grey30")
  text(0.5, 0.95, titulo, cex = 1.45, font = 2)
  text(0.5, 0.885, sprintf("muere si π ≥ %.3f", c_), cex = 1.05, col = "grey30")
  r <- metricas[match(c_, metricas[, "corte"]), ]
  text(0.59, 0.045, sprintf("Sensibilidad %s · Especificidad %s", fmt_pct(r[["sensibilidad"]]),
                            fmt_pct(r[["especificidad"]])), cex = 0.85, xpd = NA)
}
# Página 1: las tres matrices
layout(matrix(1:3, 1)); par(oma = c(4, 0, 4, 0), cex = 0.9)   # layout() achica el texto: se restablece
for (nm in names(cortes_mc)) dibujar_matriz(mcs[[nm]], nm, cortes_mc[[nm]])
mtext(sprintf("Matrices de confusión en la muestra de prueba (%s casos, %s muertes)", fmt_n(sum(test$n)),
              fmt_n(sum(test$k))), outer = TRUE, side = 3, line = 1.5, cex = 1.35, font = 2)
mtext(c("VP: muertes detectadas · FN: muertes no detectadas · FP: falsas alarmas · VN: sobrevivientes bien clasificados.",
        "Porcentajes respecto al total de la fila (lo observado). Color más intenso = mayor porcentaje."),
      outer = TRUE, side = 1, line = c(0.8, 2.2), cex = 0.95, col = "grey30")

# Página 2: tabla resumen
layout(1); par(oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0)); plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1))
filas <- list(
  c("Corte (π ≥)",                       sprintf("%.3f", metricas[, "corte"])),
  c("Verdaderos positivos (VP)",         fmt_n(metricas[, "VP"])),
  c("Falsos negativos (FN)",             fmt_n(metricas[, "FN"])),
  c("Falsos positivos (FP)",             fmt_n(metricas[, "FP"])),
  c("Verdaderos negativos (VN)",         fmt_n(metricas[, "VN"])),
  c("Sensibilidad  VP / (VP + FN)",      fmt_pct(metricas[, "sensibilidad"])),
  c("Especificidad  VN / (VN + FP)",     fmt_pct(metricas[, "especificidad"])),
  c("Valor predictivo positivo  VP / (VP + FP)", fmt_pct(metricas[, "VPP"])),
  c("Valor predictivo negativo  VN / (VN + FN)", fmt_pct(metricas[, "VPN"])),
  c("Exactitud  (VP + VN) / total",      fmt_pct(metricas[, "exactitud"])),
  c("F1  2 VP / (2 VP + FP + FN)",       sprintf("%.3f", metricas[, "F1"])))
xs <- c(0.06, 0.60, 0.76, 0.92)
ys <- 0.80 - (seq_along(filas) - 1) * 0.058
text(0.5, 0.93, "Resumen de la clasificación por corte (muestra de prueba)", cex = 1.6, font = 2)
text(xs[-1], 0.86, c("Corte 0.05", "Corte 0.5", "Youden"), cex = 1.2, font = 2, adj = c(1, 0.5))
segments(0.05, 0.835, 0.93, 0.835, lwd = 1.5)
for (i in seq_along(filas)) {
  if (i %% 2 == 0) rect(0.05, ys[i] - 0.029, 0.93, ys[i] + 0.029, col = "grey95", border = NA)
  text(xs[1], ys[i], filas[[i]][1], adj = c(0, 0.5), cex = 1.1)
  text(xs[-1], ys[i], filas[[i]][-1], adj = c(1, 0.5), cex = 1.1)
}
segments(0.05, ys[length(ys)] - 0.03, 0.93, ys[length(ys)] - 0.03, lwd = 1.5)
text(0.06, 0.08, paste0("Puntaje: media del posterior de π. Muertes en la prueba: ", sprintf("%.2f %%", 100 * sum(test$k) / sum(test$n)),
                        ". Youden: el corte que maximiza sensibilidad + especificidad − 1."),
     adj = c(0, 0.5), cex = 0.95, col = "grey30")
dev.off()
message("PDF guardado en ", MATRICES_PDF)

# ---- 6. Matrices de confusión PNG para el artículo (corte CORTE_PNG) ---------
matriz_png <- function(gr, prob, archivo) {
  uno <- prob >= CORTE_PNG
  viv <- as.numeric(gr$n - gr$k); mue <- as.numeric(gr$k)
  v <- c(VP = sum(mue[uno]), FN = sum(mue[!uno]), FP = sum(viv[uno]), VN = sum(viv[!uno]))
  fila <- c(v[["VP"]] + v[["FN"]], v[["VP"]] + v[["FN"]], v[["FP"]] + v[["VN"]], v[["FP"]] + v[["VN"]])
  png(archivo, width = ANCHO_PNG, height = 2.6, units = "in", res = DPI_PNG, pointsize = PUNTOS_PNG,
      type = "cairo", family = fuente)
  par(mar = c(0, 0, 0, 0)); plot.new(); plot.window(c(0, 1), c(0, 1))
  x0 <- 0.25; x1 <- 0.98; y0 <- 0.03; y1 <- 0.80; xm <- (x0 + x1) / 2; ym <- (y0 + y1) / 2
  celdas <- list(c(x0, xm, ym, y1), c(xm, x1, ym, y1), c(x0, xm, y0, ym), c(xm, x1, y0, ym))
  correcta <- c(TRUE, FALSE, FALSE, TRUE)
  for (i in 1:4) {
    cc <- celdas[[i]]; frac <- v[i] / fila[i]
    base <- if (correcta[i]) c(44, 160, 44) else c(214, 39, 40)
    rect(cc[1], cc[3], cc[2], cc[4], border = "white", lwd = 3,
         col = rgb(base[1], base[2], base[3], alpha = 40 + 160 * frac, maxColorValue = 255))
    xc <- (cc[1] + cc[2]) / 2; yc <- (cc[3] + cc[4]) / 2
    text(xc, yc + 0.11, names(v)[i], font = 3, cex = 0.8, col = "grey25")
    text(xc, yc, formatC(v[i], big.mark = " ", format = "d"), font = 2, cex = 1.15)
    text(xc, yc - 0.11, sprintf("%.1f %%", 100 * frac), cex = 0.85)
  }
  text(c((x0 + xm) / 2, (xm + x1) / 2), y1 + 0.05, c("Murió", "No murió"), font = 2)
  text(xm, y1 + 0.14, "Predicho", col = "grey30")
  text(x0 - 0.02, c((ym + y1) / 2, (y0 + ym) / 2), c("Murió", "No murió"), adj = 1, font = 2)
  text(0.035, ym, "Observado", srt = 90, col = "grey30")
  dev.off()
  v
}
mc_png <- list(prueba = matriz_png(test, p_test, sprintf(MC_PNG, "prueba")))
if (!is.null(train)) mc_png$entrenamiento <- matriz_png(train, p_train, sprintf(MC_PNG, "entrenamiento"))
for (nm in names(mc_png)) { v <- mc_png[[nm]]
  cat(sprintf("\n%s (corte %g): VP %s FN %s FP %s VN %s | sens %.4f esp %.4f FNR %.4f FPR %.4f exactitud %.4f\n", nm, CORTE_PNG,
      v[["VP"]], v[["FN"]], v[["FP"]], v[["VN"]], v[["VP"]] / (v[["VP"]] + v[["FN"]]), v[["VN"]] / (v[["VN"]] + v[["FP"]]),
      v[["FN"]] / (v[["VP"]] + v[["FN"]]), v[["FP"]] / (v[["VN"]] + v[["FP"]]), (v[["VP"]] + v[["VN"]]) / sum(v))) }
