# =============================================================================
# EFECTO DE LA ETAPA DE VACUNACIÓN (efecto_etapa.R)
#   Interpreta los coeficientes phi_etapa del modelo con fases de vacunación ajustado con HMC
#   (salida/modelo_regresion_hamiltonian.rds):
#     logit(pi) = b0 + b1*edad_10 + b2*sexom + b3*meses + gamma_dep + delta_etn + phi_etapa
#
#   phi_k NO es "el efecto de la vacuna": es cuánto se aparta el log-odds de morir durante la etapa k
#   de la recta b3*meses, comparado con el periodo pre-vacunación, con la misma edad, sexo,
#   departamento y etnia. Por eso el reporte muestra, además de phi:
#     - el salto en la fecha de apertura de cada etapa (phi_k - phi_{k-1}),
#     - el efecto TOTAL del tiempo, b3*meses + phi_etapa(fecha), que es lo que el modelo dice de
#       verdad sobre cómo cambió la letalidad,
#     - la letalidad estandarizada por etapa (misma población, solo cambia la fecha),
#     - la letalidad observada y la del modelo por semana,
#     - la correlación posterior entre b3 y phi (por qué phi solo no se puede leer aislado).
#
# Salida: salida/efecto_etapa.pdf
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
    if (nzchar(p) && grepl("efecto_etapa", p)) return(dirname(normalizePath(p)))
  }
  if (file.exists(file.path("scripts", "efecto_etapa.R"))) return(normalizePath("scripts"))
  getwd()
}
setwd(carpeta_script())

DATOS_MODELO  <- c("datos_modelo.rds", "salida/datos_modelo.rds")
MODELO_RDS    <- "salida/modelo_regresion_hamiltonian.rds"
REPORTE_PDF   <- "salida/efecto_etapa.pdf"
FECHAS_ETAPAS <- c("etapa 1" = "2021-02-17", "etapa 2" = "2021-03-06", "etapa 3" = "2021-05-21",
                   "etapa 4" = "2021-06-18", "etapa 5" = "2021-07-14")
DESC_ETAPAS   <- c("pre-vacunacion" = "antes de la vacunación",
                   "etapa 1" = "80+ años y personal de salud de primera línea",
                   "etapa 2" = "60–79 años y resto del personal de salud",
                   "etapa 3" = "16–59 con comorbilidades, docentes, FF. MM.",
                   "etapa 4" = "cuidadores y ocupaciones de riesgo",
                   "etapa 5" = "resto de la población de 12 años y más")
NIVEL_PREVIO  <- "pre-vacunacion"
FECHA_SEMANAL <- TRUE
NIVEL_IC      <- 0.95
DRAWS         <- 500       # draws para los cálculos sobre la población
N_ESTANDAR    <- 50000     # casos al azar para la letalidad estandarizada
SEED          <- 2025
FUENTE        <- "Latin Modern Roman"

# ---- 1. Modelo y datos -------------------------------------------------------
modelo <- readRDS(MODELO_RDS)
beta_todo <- modelo$beta
idx_phi <- modelo$idx_cat$etapa_vacunacion
etapas  <- modelo$niveles$etapa_vacunacion          # la primera es la referencia
phi_todo <- cbind(0, beta_todo[, idx_phi, drop = FALSE]); colnames(phi_todo) <- etapas
b3_todo  <- beta_todo[, "meses"]
alfa <- (1 - NIVEL_IC) / 2
ic <- function(x) c(media = mean(x), inf = unname(quantile(x, alfa)), sup = unname(quantile(x, 1 - alfa)))
VARS_CAT <- names(modelo$idx_cat)
FECHA_0 <- modelo$FECHA_0

ruta_datos <- DATOS_MODELO[file.exists(DATOS_MODELO)][1]
message("Leyendo ", ruta_datos, " ...")
dm <- readRDS(ruta_datos)
datos <- data.frame(y = as.integer(dm$y), edad = as.numeric(dm$edad_anios), sexom = as.integer(dm$sexo == "m"),
                    fecha = as.integer(dm$fecha_de_notificacion),
                    departamento = as.character(dm$departamento), etnia = as.character(dm$etnia))
rm(dm); invisible(gc())
cortes <- as.integer(as.Date(FECHAS_ETAPAS))
etapa_de <- function(f) c(NIVEL_PREVIO, names(FECHAS_ETAPAS))[findInterval(f, cortes) + 1L]
datos$etapa_vacunacion <- etapa_de(datos$fecha)
fecha_max <- max(datos$fecha)
for (v in VARS_CAT) { cdg <- match(datos[[v]], modelo$niveles[[v]]); cdg[is.na(cdg)] <- 1L; datos[[v]] <- cdg }
dia_modelo <- function(f) { d <- f - as.integer(FECHA_0); if (FECHA_SEMANAL) (d %/% 7L) * 7L + 3L else d }
datos$dia <- dia_modelo(datos$fecha)

# Periodo de cada etapa en los datos
inicio_et <- c(as.integer(FECHA_0), cortes)[seq_along(etapas)]
fin_et    <- c(cortes - 1L, fecha_max)[seq_along(etapas)]
resumen_et <- data.frame(etapa = etapas, inicio = as.Date(inicio_et, origin = "1970-01-01"),
                         fin = as.Date(fin_et, origin = "1970-01-01"),
                         casos = as.vector(table(factor(etapas[datos$etapa_vacunacion], levels = etapas))),
                         muertes = as.vector(tapply(datos$y, factor(etapas[datos$etapa_vacunacion], levels = etapas), sum)),
                         edad_media = as.vector(tapply(datos$edad, factor(etapas[datos$etapa_vacunacion], levels = etapas), mean)))
resumen_et$letalidad <- 100 * resumen_et$muertes / resumen_et$casos

# ---- 2. Coeficientes y saltos ------------------------------------------------
tab_phi <- t(sapply(etapas[-1], function(e) { x <- phi_todo[, e]
  c(phi = ic(x), OR = ic(exp(x)), p_pos = mean(x > 0)) }))
saltos <- t(sapply(2:length(etapas), function(k) { x <- phi_todo[, k] - phi_todo[, k - 1]
  c(ic(x), OR = ic(exp(x)), p_pos = mean(x > 0)) }))
rownames(saltos) <- paste(etapas[-length(etapas)], "→", etapas[-1])
cat("phi por etapa:\n"); print(round(tab_phi, 4))
cat("\nSalto en la apertura de cada etapa:\n"); print(round(saltos, 4))

# ---- 3. Efecto total del tiempo ---------------------------------------------
# g(t) = b3 * meses(t) + phi[etapa(t)], log-odds respecto al primer día (con lo demás igual)
fechas_g <- seq(as.integer(FECHA_0), fecha_max, by = 3)
meses_g  <- dia_modelo(fechas_g) / 30.4375
et_g     <- match(etapa_de(fechas_g), etapas)
G <- outer(b3_todo, meses_g) + phi_todo[, et_g]                     # draws x fechas
g_ic <- apply(G, 2, ic)
recta_ic <- apply(outer(b3_todo, meses_g), 2, ic)

# Efecto total promedio de cada etapa vs. pre-vacunación (promedio sobre los días de cada etapa,
# ponderado por casos): OR del periodo completo, con la recta incluida
dias_casos <- table(datos$fecha)
f_casos <- as.integer(names(dias_casos)); w_casos <- as.numeric(dias_casos)
Gc <- outer(b3_todo, dia_modelo(f_casos) / 30.4375) + phi_todo[, match(etapa_de(f_casos), etapas)]
et_c <- match(etapa_de(f_casos), etapas)
g_media_et <- sapply(seq_along(etapas), function(k) { i <- et_c == k; drop(Gc[, i, drop = FALSE] %*% w_casos[i]) / sum(w_casos[i]) })
total_et <- t(sapply(2:length(etapas), function(k) { x <- g_media_et[, k] - g_media_et[, 1]; c(ic(x), OR = ic(exp(x))) }))
rownames(total_et) <- etapas[-1]
rm(Gc); invisible(gc())

# ---- 4. Letalidad estandarizada por etapa ------------------------------------
# Misma población (casos al azar con su edad, sexo, departamento y etnia); a todos se les pone una
# fecha de notificación en el centro de cada etapa. Así solo cambia el periodo.
set.seed(SEED)
B <- beta_todo[sample(nrow(beta_todo), min(DRAWS, nrow(beta_todo))), , drop = FALSE]
cs <- datos[sample(nrow(datos), N_ESTANDAR), ]
E_fijo <- cbind(1, cs$edad / 10, cs$sexom) %*% t(B[, c("(Intercept)", "edad_10", "sexom")])
for (v in setdiff(VARS_CAT, "etapa_vacunacion"))
  E_fijo <- E_fijo + rbind(0, t(B[, modelo$idx_cat[[v]], drop = FALSE]))[cs[[v]], , drop = FALSE]
centro_et <- (inicio_et + fin_et) %/% 2
phi_B <- cbind(0, B[, idx_phi, drop = FALSE])
pi_est <- sapply(seq_along(etapas), function(k) {
  g <- B[, "meses"] * dia_modelo(centro_et[k]) / 30.4375 + phi_B[, k]
  colMeans(plogis(sweep(E_fijo, 2, g, "+")))
})
# Contrafactual: misma fecha, pero sin el término de la etapa (solo la recta)
pi_sin_phi <- sapply(seq_along(etapas), function(k) {
  g <- B[, "meses"] * dia_modelo(centro_et[k]) / 30.4375
  colMeans(plogis(sweep(E_fijo, 2, g, "+")))
})
est_tab <- t(sapply(seq_along(etapas), function(k)
  c(pi = 100 * ic(pi_est[, k]), rr = ic(pi_est[, k] / pi_est[, 1]), sin_phi = 100 * ic(pi_sin_phi[, k]))))
rownames(est_tab) <- etapas
rm(E_fijo); invisible(gc())

# ---- 5. Letalidad semanal observada y del modelo -----------------------------
message("Letalidad semanal ...")
bm <- colMeans(beta_todo)
eta_m <- bm[1] + bm["edad_10"] * datos$edad / 10 + bm["sexom"] * datos$sexom + bm["meses"] * datos$dia / 30.4375
for (v in VARS_CAT) eta_m <- eta_m + c(0, bm[modelo$idx_cat[[v]]])[datos[[v]]]
phi_m <- c(0, bm[idx_phi])[datos$etapa_vacunacion]
semana <- (datos$fecha - as.integer(FECHA_0)) %/% 7L
sem <- data.frame(semana = sort(unique(semana)))
sem$fecha <- as.Date(as.integer(FECHA_0) + sem$semana * 7L + 3L, origin = "1970-01-01")
sem$casos <- as.vector(tabulate(semana + 1L, max(semana) + 1L))[sem$semana + 1L]
suma_sem <- function(x) as.vector(rowsum(x, semana, reorder = TRUE))
sem$obs    <- suma_sem(datos$y) / sem$casos
sem$modelo <- suma_sem(plogis(eta_m)) / sem$casos
sem$sin_phi <- suma_sem(plogis(eta_m - phi_m)) / sem$casos
sem$edad   <- suma_sem(datos$edad) / sem$casos
rm(eta_m, phi_m, semana); invisible(gc())

# Correlación posterior
cor_post <- cor(cbind(b3 = b3_todo, beta_todo[, idx_phi]))
dimnames(cor_post) <- list(c("b3", etapas[-1]), c("b3", etapas[-1]))

# ---- 6. PDF ------------------------------------------------------------------
fuente <- if (nzchar(Sys.which("fc-list")) && length(system2("fc-list", shQuote(FUENTE), stdout = TRUE)) > 0) FUENTE else "serif"
cairo_pdf(REPORTE_PDF, width = 11, height = 8.5, family = fuente, onefile = TRUE)
f_ <- function(x, d = 3) formatC(x, format = "f", digits = d)
fic <- function(v, d = 3, suf = "") sprintf("%s%s [%s, %s]", f_(v[1], d), suf, f_(v[2], d), f_(v[3], d))
fmt_n <- function(x) formatC(x, big.mark = " ", format = "d")
fmt_fecha <- function(d) format(d, "%d-%m-%Y")
col_et <- c("#7F7F7F", "#4C72B0", "#55A868", "#C44E52", "#8172B2", "#CCB974")[seq_along(etapas)]
MESES_ES <- c("ene", "feb", "mar", "abr", "may", "jun", "jul", "ago", "sep", "oct", "nov", "dic")
eje_fechas <- function() {
  t <- seq(as.Date("2020-04-01"), as.Date(fecha_max, origin = "1970-01-01"), by = "6 months")
  axis(1, at = t, labels = paste(MESES_ES[as.integer(format(t, "%m"))], format(t, "%Y")))
}
sombrear_etapas <- function(ylim) {
  for (k in seq_along(etapas)) rect(inicio_et[k], ylim[1], fin_et[k] + 1, ylim[2],
                                    col = adjustcolor(col_et[k], 0.10), border = NA)
  abline(v = cortes, lty = 2, col = "grey40")
}
tabla_pagina <- function(titulo, cab, filas, xs, y0 = 0.78, dy = 0.06, notas = NULL, subtitulo = NULL, cex = 1) {
  par(mfrow = c(1, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0)); plot.new(); plot.window(c(0, 1), c(0, 1))
  text(0.5, 0.94, titulo, cex = 1.5, font = 2)
  if (!is.null(subtitulo)) text(0.5, 0.895, subtitulo, cex = 1, col = "grey30")
  text(xs, y0 + 0.055, cab, adj = c(0, 0.5), font = 2, cex = cex)
  segments(0.04, y0 + 0.028, 0.96, y0 + 0.028, lwd = 1.5)
  ys <- y0 - (seq_along(filas) - 1) * dy
  for (i in seq_along(filas)) {
    if (i %% 2 == 0) rect(0.04, ys[i] - dy / 2, 0.96, ys[i] + dy / 2, col = "grey95", border = NA)
    text(xs, ys[i], filas[[i]], adj = c(0, 0.5), cex = cex)
  }
  segments(0.04, ys[length(ys)] - dy / 2, 0.96, ys[length(ys)] - dy / 2, lwd = 1.5)
  if (!is.null(notas)) text(0.05, ys[length(ys)] - dy / 2 - 0.04 - (seq_along(notas) - 1) * 0.033, notas,
                            adj = c(0, 1), cex = 0.92, col = "grey20")
}
pagina_texto <- function(titulo, lineas, cex = 1.02, dy = 0.036) {
  par(mfrow = c(1, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0)); plot.new()
  text(0.5, 0.95, titulo, cex = 1.5, font = 2)
  text(0.05, 0.88 - (seq_along(lineas) - 1) * dy, lineas, adj = c(0, 1), cex = cex)
}

# Página 1: qué es phi
pagina_texto("Efecto de la etapa de vacunación: qué mide φ", c(
  "Modelo:  logit(π) = b0 + b1·edad/10 + b2·sexo + b3·meses + γ(departamento) + δ(etnia) + φ(etapa)",
  "",
  "La etapa se asigna por la FECHA DE NOTIFICACIÓN del caso: es la etapa del Plan Nacional de Vacunación que estaba abierta ese día.",
  "El dataset no dice quién estaba vacunado. φ es, por tanto, un efecto del PERIODO, no de la vacuna en cada persona.",
  "",
  "El tiempo entra dos veces en el modelo:",
  sprintf("   •  b3·meses: una recta que baja durante toda la pandemia (b3 = %s por mes).", fic(ic(b3_todo), 4)),
  "   •  φ(etapa): un escalón por periodo, con el periodo pre-vacunación como referencia (φ = 0).",
  "",
  "Así, exp(φ_k) es cuántas veces son mayores los odds de morir en la etapa k que lo que predice la RECTA extrapolada,",
  "comparado con el periodo pre-vacunación, con la misma edad, sexo, departamento y etnia.",
  "φ_k > 0 no quiere decir que la letalidad subiera: quiere decir que bajó MENOS de lo que dice la recta.",
  "",
  "Por eso el reporte muestra también:",
  "   •  el salto en la apertura de cada etapa: φ_k − φ_(k−1), el cambio de un día para otro;",
  "   •  el efecto TOTAL del tiempo, b3·meses + φ(etapa), que es lo que el modelo dice sobre cómo cambió la letalidad;",
  "   •  la letalidad estandarizada por etapa: la misma población, cambiando solo la fecha de notificación;",
  "   •  la letalidad observada frente a la del modelo, semana a semana;",
  "   •  la correlación posterior entre b3 y φ.",
  "",
  sprintf("Periodo de los datos: %s a %s. Draws del posterior: %s.", fmt_fecha(FECHA_0),
          fmt_fecha(as.Date(fecha_max, origin = "1970-01-01")), fmt_n(nrow(beta_todo)))))

# Página 2: tabla de phi
filas <- lapply(etapas[-1], function(e) { r <- tab_phi[e, ]; k <- match(e, etapas)
  c(e, sprintf("%s a %s", fmt_fecha(resumen_et$inicio[k]), fmt_fecha(resumen_et$fin[k])),
    fic(r[1:3], 3), fic(r[4:6], 2), f_(r[7], 3)) })
tabla_pagina("Coeficientes de la etapa (φ) y razones de odds",
  c("Etapa", "Periodo (notificación)", "φ  [IC 95 %]", "exp(φ)  [IC 95 %]", "P(φ > 0)"),
  filas, xs = c(0.05, 0.15, 0.38, 0.60, 0.82), y0 = 0.74, dy = 0.065,
  subtitulo = "Referencia: pre-vacunación (φ = 0). Desviación respecto a la recta b3·meses.",
  notas = c(sprintf("Media del posterior e intervalo de credibilidad del %g %%.", 100 * NIVEL_IC),
            "P(φ > 0) es la probabilidad posterior de que los odds en esa etapa estén por ENCIMA de la recta extrapolada.",
            sprintf("Recta: b3 = %s por mes, es decir, los odds bajan un %s %% al mes en toda la pandemia.",
                    fic(ic(b3_todo), 4), f_(100 * (1 - exp(mean(b3_todo))), 1)),
            "",
            "Descripción de cada etapa (población que se abría a vacunación):",
            sprintf("   %s: %s", etapas[-1], DESC_ETAPAS[etapas[-1]])))

# Página 3: forest plot de phi y saltos
par(mfrow = c(1, 2), mar = c(5, 10, 4, 1.5), oma = c(0, 0, 2.5, 0), las = 1)
forest <- function(m, etiq, titulo, xlab) {
  n <- nrow(m); y <- rev(seq_len(n))
  xl <- range(m[, c("OR.inf", "OR.sup")], 1)
  plot(m[, "OR.media"], y, log = "x", xlim = xl, ylim = c(0.5, n + 0.5), yaxt = "n", pch = 19,
       xlab = xlab, ylab = "", main = titulo, col = "#1F4E9A")
  abline(v = 1, lty = 2, col = "grey40"); abline(h = y, col = "grey93")
  segments(m[, "OR.inf"], y, m[, "OR.sup"], y, lwd = 3, col = "#1F4E9A")
  points(m[, "OR.media"], y, pch = 19, col = "#1F4E9A")
  axis(2, at = y, labels = etiq, tick = FALSE)
  text(m[, "OR.media"], y + 0.28, f_(m[, "OR.media"], 2), cex = 0.85)
}
forest(tab_phi[, c("OR.media", "OR.inf", "OR.sup")], etapas[-1], "exp(φ): etapa vs. pre-vacunación\n(respecto a la recta)",
       "Razón de odds (escala log)")
forest(saltos[, c("OR.media", "OR.inf", "OR.sup")], sub("pre-vacunacion", "pre", rownames(saltos)),
       "Salto en la apertura de cada etapa\nexp(φ(k) − φ(k−1))", "Razón de odds (escala log)")
mtext("Razones de odds de la etapa (media e IC 95 %)", outer = TRUE, line = 0.8, cex = 1.3, font = 2)

# Página 4: efecto total del tiempo
par(mfrow = c(1, 1), mar = c(5, 5.5, 5, 2), oma = c(0, 0, 0, 0), las = 1)
ylim <- exp(range(g_ic, recta_ic))
plot(NA, xlim = range(fechas_g), ylim = ylim, log = "y", xaxt = "n", xlab = "Fecha de notificación",
     ylab = "Razón de odds respecto al 2-mar-2020 (escala log)",
     main = "Efecto total del tiempo en el modelo: exp(b3·meses + φ(etapa))")
sombrear_etapas(ylim); eje_fechas()
polygon(c(fechas_g, rev(fechas_g)), exp(c(g_ic["inf", ], rev(g_ic["sup", ]))), col = adjustcolor("#1F4E9A", 0.3), border = NA)
lines(fechas_g, exp(recta_ic["media", ]), lty = 3, lwd = 2, col = "grey30")
lines(fechas_g, exp(g_ic["media", ]), lwd = 2.5, col = "#1F4E9A")
text((inicio_et + fin_et) / 2, ylim[2] * 0.85, c("pre", 1:5)[seq_along(etapas)], col = col_et, font = 2, cex = 1.1)
legend("bottomleft", bg = "white", lty = c(1, 3), lwd = c(2.5, 2), col = c("#1F4E9A", "grey30"),
       legend = c("b3·meses + φ(etapa)  (modelo completo, banda IC 95 %)", "b3·meses  (solo la recta)"))
mtext("Con la misma edad, sexo, departamento y etnia. La distancia vertical entre las dos curvas es exp(φ).",
      side = 3, line = 0.4, cex = 0.95, col = "grey30")

# Página 5: letalidad semanal
par(mar = c(5, 5.5, 5, 2), las = 1)
ylim <- c(0, max(c(sem$obs, sem$modelo)[sem$casos >= 200], na.rm = TRUE) * 100 * 1.05)
ok <- sem$casos >= 200
plot(NA, xlim = range(sem$fecha), ylim = ylim, xaxt = "n", xlab = "Semana de notificación", ylab = "Letalidad (%)",
     main = "Letalidad semanal: observada y del modelo")
sombrear_etapas(ylim); eje_fechas()
lines(sem$fecha[ok], 100 * sem$obs[ok], col = "black", lwd = 1.5)
lines(sem$fecha[ok], 100 * sem$modelo[ok], col = "#D62728", lwd = 2)
lines(sem$fecha[ok], 100 * sem$sin_phi[ok], col = "#1F4E9A", lwd = 2, lty = 2)
text((inicio_et + fin_et) / 2, ylim[2] * 0.97, c("pre", 1:5)[seq_along(etapas)], col = col_et, font = 2, cex = 1.1)
legend(as.integer(as.Date("2021-09-01")), ylim[2] * 0.93, bg = "white", lwd = c(1.5, 2, 2), lty = c(1, 1, 2), col = c("black", "#D62728", "#1F4E9A"),
       legend = c("observada", "modelo (media del posterior)", "mismo modelo con φ = 0"))
mtext("Promedio de π sobre los casos de cada semana (con su edad, sexo, departamento y etnia). Semanas con ≥ 200 casos.",
      side = 3, line = 0.4, cex = 0.95, col = "grey30")

# Página 6: letalidad estandarizada
filas <- lapply(seq_along(etapas), function(k) { r <- est_tab[k, ]
  c(etapas[k], fmt_fecha(as.Date(centro_et[k], origin = "1970-01-01")), fic(r[1:3], 2, " %"),
    if (k == 1) "1 (referencia)" else fic(r[4:6], 2), fic(r[7:9], 2, " %"),
    sprintf("%s %% (%s años)", f_(resumen_et$letalidad[k], 2), f_(resumen_et$edad_media[k], 1))) })
tabla_pagina("Letalidad estandarizada por etapa",
  c("Etapa", "Fecha usada", "π estandarizada", "Cociente vs. pre", "π con φ = 0", "Observada (edad media)"),
  filas, xs = c(0.05, 0.17, 0.28, 0.47, 0.65, 0.81), y0 = 0.74, dy = 0.06, cex = 0.92,
  subtitulo = sprintf("Los mismos %s casos (su edad, sexo, departamento y etnia), notificados en el centro de cada etapa",
                      fmt_n(N_ESTANDAR)),
  notas = c("π estandarizada: probabilidad media de morir del modelo completo (b3·meses + φ). Cociente: respecto al periodo pre-vacunación.",
            "π con φ = 0: la misma fecha, pero solo con la recta: la diferencia con la columna anterior es la contribución de φ.",
            "Observada: muertes / casos en la etapa. Cambia también por la edad de quienes se notificaban (ver edad media).",
            sprintf("Media del posterior e intervalo de credibilidad del %g %% entre corchetes.", 100 * NIVEL_IC),
            "",
            "Cuidado con la etapa 5: dura 30 meses y su centro (octubre de 2022) queda lejos de donde están la mayoría de sus casos.",
            "En esa fecha la recta b3·meses ya extrapola muy abajo y el modelo subestima la letalidad observada (ver página 5).",
            "Su π estandarizada describe el modelo, no la letalidad real de finales de 2022."))

# Página 7: efecto total por etapa y correlación posterior
par(mfrow = c(1, 2), mar = c(5, 7, 4, 2), oma = c(0, 0, 2, 0), las = 1)
forest(total_et[, c("OR.media", "OR.inf", "OR.sup")], etapas[-1],
       "Efecto total promedio de cada etapa\nvs. pre-vacunación (recta + φ)", "Razón de odds (escala log)")
par(mar = c(5, 7, 4, 4))
k <- ncol(cor_post)
image(1:k, 1:k, t(cor_post[k:1, ]), zlim = c(-1, 1), col = hcl.colors(41, "Blue-Red 3", rev = TRUE),
      xaxt = "n", yaxt = "n", xlab = "", ylab = "", main = "Correlación posterior\nentre b3 y φ")
axis(1, at = 1:k, labels = colnames(cor_post), las = 2, cex.axis = 0.85)
axis(2, at = 1:k, labels = rev(rownames(cor_post)), cex.axis = 0.85)
text(rep(1:k, each = k), rep(k:1, k), f_(cor_post, 2), cex = 0.85)
mtext("¿Cuánto cambió la letalidad entre periodos, según el modelo?", outer = TRUE, line = 0.3, cex = 1.3, font = 2)

# Página 8: interpretación
k5 <- length(etapas)
pagina_texto("Interpretación", c(
  sprintf("1. Todos los φ son positivos, con P(φ > 0) ≈ 1: exp(φ) va de %s (etapa 1) a %s (etapa 3). Durante la vacunación,",
          f_(tab_phi[1, "OR.media"], 2), f_(max(tab_phi[, "OR.media"]), 2)),
  "    los odds de morir fueron MAYORES que los que predice la recta que baja desde 2020. No quiere decir que la letalidad",
  "    subiera: la recta obliga a una caída constante y φ corrige esa forma (página 4).",
  "",
  sprintf("2. Efecto total (recta + φ) frente a pre-vacunación: etapas 1 a 4 con razones de odds de %s a %s (letalidad parecida",
          f_(min(total_et[1:4, "OR.media"]), 2), f_(max(total_et[1:4, "OR.media"]), 2)),
  sprintf("    a la de 2020, con un repunte en las etapas 2 y 3); etapa 5 con %s [%s, %s], es decir, odds un %s %% menores.",
          f_(total_et[k5 - 1, "OR.media"], 2), f_(total_et[k5 - 1, "OR.inf"], 2), f_(total_et[k5 - 1, "OR.sup"], 2),
          f_(100 * (1 - total_et[k5 - 1, "OR.media"]), 0)),
  "",
  "3. Saltos en las aperturas (página 3): suben en las etapas 1 y 2 (marzo–mayo de 2021, tercer pico en Colombia, variantes",
  "    Mu y Gamma, UCI saturadas) y bajan en las etapas 4 y 5 (desde junio–julio de 2021), cuando la vacunación de los mayores",
  "    de 60 ya estaba avanzada. Es el patrón esperable si la vacunación de los más vulnerables redujo la letalidad.",
  "",
  sprintf("4. b3 y φ están muy correlacionados en el posterior (hasta %s con la etapa 5): la pendiente y los escalones se",
          f_(min(cor_post[1, -1]), 2)),
  "    reparten el mismo efecto del tiempo. Cada φ no se interpreta aislado; lo robusto es la suma b3·meses + φ.",
  "",
  "5. Limitación del modelo (página 5): ajusta bien hasta finales de 2021, pero la etapa 5 abarca 30 meses (Delta, Ómicron y la",
  "    fase endémica) con un solo escalón y una recta. Desde 2022 la letalidad observada queda por encima del modelo. Para el",
  "    tiempo convendría un spline o un efecto por mes / ola en lugar de la recta.",
  "",
  "6. Qué NO se puede concluir: el efecto de la vacuna en las personas (el dataset no dice quién estaba vacunado), ni que",
  "    el cambio se deba solo a la vacunación: a la vez cambiaron las variantes, la ocupación de UCI, los tratamientos, la",
  "    inmunidad por infecciones previas y quién se hacía pruebas. Además, las fechas son de APERTURA de cada etapa.",
  "",
  "Frase para el artículo: tras ajustar por edad, sexo, departamento y etnia, la letalidad se mantuvo cerca de la del periodo",
  "pre-vacunación durante las etapas 1 a 4, por encima de lo que predecía la tendencia lineal, y cayó con fuerza en la etapa 5",
  sprintf("(razón de odds %s, IC 95 %%: %s–%s). Es una asociación con el periodo, compatible con un efecto de la vacunación",
          f_(total_et[k5 - 1, "OR.media"], 2), f_(total_et[k5 - 1, "OR.inf"], 2), f_(total_et[k5 - 1, "OR.sup"], 2)),
  "pero no separable de otros cambios simultáneos."), cex = 0.98, dy = 0.032)
dev.off()
message("PDF guardado en ", REPORTE_PDF)

cat("\nEfecto total promedio por etapa (vs. pre):\n"); print(round(total_et, 3))
cat("\nLetalidad estandarizada:\n"); print(round(est_tab, 3))
print(resumen_et)
