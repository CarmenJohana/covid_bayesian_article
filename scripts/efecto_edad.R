# =============================================================================
# EFECTO DE LA EDAD (efecto_edad.R)
#   Interpreta el coeficiente de la edad, b1, del modelo con fases de vacunación ajustado con HMC
#   (salida/modelo_regresion_hamiltonian.rds). En el modelo la edad entra como edad_10 = edad / 10,
#   así que b1 es el cambio en log-odds por DÉCADA. Para un incremento de D años:
#       cambio en log-odds = b1 * D / 10        razón de odds = exp(b1 * D / 10)
#
#   1) Escala de probabilidad. El cambio en pi depende del punto de partida (la curva logística no es
#      lineal), así que se calcula promediando sobre casos reales:
#        - efecto promedio: media sobre una muestra de casos de pi(edad + D) - pi(edad), en puntos
#          porcentuales, y el cociente de las medias pi(edad + D) / pi(edad) (riesgo relativo);
#        - por edad de partida: para cada edad a, se pone a todos los casos de la muestra la edad a y
#          a + D (estandarización: mismo sexo, fecha, departamento, etnia y etapa que la población).
#   2) Escala de odds: exp(b1 * D / 10), que es la misma para cualquier edad y perfil.
#
#   Todo se calcula con cada draw del posterior, así que los intervalos son intervalos de
#   CREDIBILIDAD del 95 %: dado el modelo y los datos, hay 95 % de probabilidad de que el efecto esté
#   en ese rango.
#
# Salida: salida/efecto_edad.pdf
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
    if (nzchar(p) && grepl("efecto_edad", p)) return(dirname(normalizePath(p)))
  }
  if (file.exists(file.path("scripts", "efecto_edad.R"))) return(normalizePath("scripts"))
  getwd()
}
setwd(carpeta_script())

DATOS_MODELO  <- c("datos_modelo.rds", "salida/datos_modelo.rds")
MODELO_RDS    <- "salida/modelo_regresion_hamiltonian.rds"
REPORTE_PDF   <- "salida/efecto_edad.pdf"
INCREMENTOS   <- c(1, 5, 10)          # años
NIVEL_IC      <- 0.95
DRAWS         <- 500                  # draws del posterior (Inf = todos)
N_PROMEDIO    <- 50000                # casos al azar para el efecto promedio
N_CURVA       <- 5000                 # casos al azar para las curvas por edad de partida
EDADES_CURVA  <- seq(0, 100, by = 2)  # edades de partida de las curvas
GRUPOS_EDAD   <- c(0, 20, 40, 60, 80, Inf)   # grupos para el efecto promedio por edad
FECHAS_ETAPAS <- c("etapa 1" = "2021-02-17", "etapa 2" = "2021-03-06", "etapa 3" = "2021-05-21",
                   "etapa 4" = "2021-06-18", "etapa 5" = "2021-07-14")
NIVEL_PREVIO  <- "pre-vacunacion"
FECHA_SEMANAL <- TRUE
SEED          <- 2024
FUENTE        <- "Latin Modern Roman"

# ---- 1. Modelo y casos -------------------------------------------------------
modelo <- readRDS(MODELO_RDS)
set.seed(SEED)
B <- modelo$beta[sample(nrow(modelo$beta), min(DRAWS, nrow(modelo$beta))), , drop = FALSE]
b1 <- B[, "edad_10"]
VARS_CAT <- names(modelo$idx_cat)
alfa <- (1 - NIVEL_IC) / 2
ic <- function(x) c(media = mean(x), inf = unname(quantile(x, alfa)), sup = unname(quantile(x, 1 - alfa)))

ruta_datos <- DATOS_MODELO[file.exists(DATOS_MODELO)][1]
message("Leyendo ", ruta_datos, " ...")
dm <- readRDS(ruta_datos)
sel <- sample(nrow(dm), N_PROMEDIO)
casos <- data.frame(edad = as.numeric(dm$edad_anios[sel]), sexom = as.integer(dm$sexo[sel] == "m"),
                    fecha = as.integer(dm$fecha_de_notificacion[sel]),
                    departamento = as.character(dm$departamento[sel]), etnia = as.character(dm$etnia[sel]))
rm(dm); invisible(gc())
casos$etapa_vacunacion <- c(NIVEL_PREVIO, names(FECHAS_ETAPAS))[findInterval(casos$fecha, as.integer(as.Date(FECHAS_ETAPAS))) + 1L]
for (v in VARS_CAT) { cdg <- match(casos[[v]], modelo$niveles[[v]]); cdg[is.na(cdg)] <- 1L; casos[[v]] <- cdg }
casos$dia <- casos$fecha - as.integer(modelo$FECHA_0)
if (FECHA_SEMANAL) casos$dia <- (casos$dia %/% 7L) * 7L + 3L

# Parte del log-odds que NO depende de la edad (casos x draws); la edad se suma después
eta_sin_edad <- function(cs) {
  E <- cbind(1, cs$sexom, cs$dia / 30.4375) %*% t(B[, c("(Intercept)", "sexom", "meses")])
  for (v in VARS_CAT) E <- E + rbind(0, t(B[, modelo$idx_cat[[v]], drop = FALSE]))[cs[[v]], , drop = FALSE]
  E
}
# log-odds con la edad dada (vector por caso o un solo número), casos x draws
con_edad <- function(E0, edad) E0 + outer(edad / 10, b1)

# ---- 2. Escala de probabilidad -------------------------------------------------
message("Efecto promedio en probabilidad ...")
E0 <- eta_sin_edad(casos)
p0 <- plogis(con_edad(E0, casos$edad))
media_p0 <- colMeans(p0)                         # pi media de la población, por draw
grupo <- cut(casos$edad, GRUPOS_EDAD, right = FALSE,
             labels = paste0(head(GRUPOS_EDAD, -1), ifelse(is.finite(GRUPOS_EDAD[-1]),
                             paste0("–", GRUPOS_EDAD[-1] - 1), "+"), " años"))
prob_res <- list(); prob_grupo <- list()
for (D in INCREMENTOS) {
  p1 <- plogis(con_edad(E0, casos$edad + D))
  dif <- colMeans(p1 - p0)                       # aumento absoluto promedio (por draw)
  rr  <- colMeans(p1) / media_p0                 # riesgo relativo promedio (por draw)
  prob_res[[as.character(D)]] <- rbind(pp = 100 * ic(dif), rr = ic(rr))
  prob_grupo[[as.character(D)]] <- t(sapply(levels(grupo), function(g) {
    i <- grupo == g
    c(pp = 100 * ic(colMeans(p1[i, , drop = FALSE] - p0[i, , drop = FALSE])),
      rr = ic(colMeans(p1[i, , drop = FALSE]) / colMeans(p0[i, , drop = FALSE])))
  }))
  rm(p1)
}
pi_base <- 100 * ic(media_p0)
pi_base_grupo <- t(sapply(levels(grupo), function(g) 100 * ic(colMeans(p0[grupo == g, , drop = FALSE]))))
n_grupo <- table(grupo)
rm(p0); invisible(gc())

message("Curvas por edad de partida ...")
cs <- casos[seq_len(N_CURVA), ]
E0c <- eta_sin_edad(cs)
curva_p <- t(sapply(EDADES_CURVA, function(a) 100 * ic(colMeans(plogis(E0c + a / 10 * rep(b1, each = nrow(cs)))))))
curvas <- lapply(setNames(nm = INCREMENTOS), function(D) t(sapply(EDADES_CURVA, function(a) {
  pa <- colMeans(plogis(E0c + a / 10 * rep(b1, each = nrow(cs))))
  pb <- colMeans(plogis(E0c + (a + D) / 10 * rep(b1, each = nrow(cs))))
  c(pp = 100 * ic(pb - pa), rr = ic(pb / pa))
})))
rm(E0, E0c); invisible(gc())

# ---- 3. Escala de odds -------------------------------------------------------
odds_res <- t(sapply(INCREMENTOS, function(D) {
  lo <- b1 * D / 10; or <- exp(lo)
  c(logodds = ic(lo), OR = ic(or), pct = 100 * ic(or - 1))
}))
rownames(odds_res) <- paste(INCREMENTOS, ifelse(INCREMENTOS == 1, "año", "años"))

cat("\nb1 (log-odds por década):\n"); print(round(ic(b1), 5))
cat("\nEscala de odds:\n"); print(round(odds_res, 4))
cat("\nEscala de probabilidad (efecto promedio):\n"); print(lapply(prob_res, round, 4))

# ---- 4. PDF ------------------------------------------------------------------
fuente <- if (nzchar(Sys.which("fc-list")) && length(system2("fc-list", shQuote(FUENTE), stdout = TRUE)) > 0) FUENTE else "serif"
cairo_pdf(REPORTE_PDF, width = 11, height = 8.5, family = fuente, onefile = TRUE)
f3 <- function(x, d = 3) formatC(x, format = "f", digits = d)
fic <- function(v, d = 3, suf = "") sprintf("%s%s  [%s, %s]", f3(v[1], d), suf, f3(v[2], d), f3(v[3], d))
etq_D <- function(D) paste(D, ifelse(D == 1, "año", "años"))
cols_D <- c("#1F4E9A", "#E08A1E", "#D62728")

# Tabla genérica: encabezados + filas de texto
tabla_pagina <- function(titulo, cab, filas, xs, y0 = 0.80, dy = 0.06, notas = NULL, subtitulo = NULL) {
  par(mfrow = c(1, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0)); plot.new(); plot.window(c(0, 1), c(0, 1))
  text(0.5, 0.94, titulo, cex = 1.55, font = 2)
  if (!is.null(subtitulo)) text(0.5, 0.895, subtitulo, cex = 1.05, col = "grey30")
  text(xs, y0 + 0.055, cab, adj = c(0, 0.5), font = 2, cex = 1.05)
  segments(0.05, y0 + 0.028, 0.95, y0 + 0.028, lwd = 1.5)
  ys <- y0 - (seq_along(filas) - 1) * dy
  for (i in seq_along(filas)) {
    if (i %% 2 == 0) rect(0.05, ys[i] - dy / 2, 0.95, ys[i] + dy / 2, col = "grey95", border = NA)
    text(xs, ys[i], filas[[i]], adj = c(0, 0.5), cex = 1.05)
  }
  segments(0.05, ys[length(ys)] - dy / 2, 0.95, ys[length(ys)] - dy / 2, lwd = 1.5)
  if (!is.null(notas)) text(0.06, ys[length(ys)] - dy / 2 - 0.05 - (seq_along(notas) - 1) * 0.035, notas,
                            adj = c(0, 1), cex = 0.95, col = "grey25")
}

# Página 1: el coeficiente
par(mfrow = c(1, 2), mar = c(5, 5, 5, 2), oma = c(0, 0, 2.5, 0))
h <- hist(b1, breaks = 40, plot = FALSE)
plot(h, freq = FALSE, col = "#9DB4D9", border = "white", main = expression("Posterior de " * b[1]),
     xlab = expression(b[1] * "  (log-odds por década de edad)"), ylab = "Densidad", las = 1, cex.main = 1.4)
lines(density(b1, adjust = 1.2), col = "#1F4E9A", lwd = 2)
abline(v = ic(b1), col = "#D62728", lty = c(1, 2, 2), lwd = c(2, 1.5, 1.5))
par(mar = c(0, 1, 5, 1)); plot.new()
txt <- c(
  "Modelo:",
  "  logit(π) = b0 + b1·edad/10 + b2·sexo + b3·meses",
  "                + γ(depto.) + δ(etnia) + φ(etapa)",
  "",
  sprintf("b1 = %s", fic(ic(b1), 4)),
  sprintf("(media del posterior e intervalo de credibilidad del %g %%)", 100 * NIVEL_IC),
  "",
  "Un incremento de D años en la edad, con lo demás igual,",
  "suma b1 · D / 10 a los log-odds de morir. Por tanto:",
  "",
  "  •  En odds: los multiplica por exp(b1 · D / 10),",
  "     el mismo factor a cualquier edad.",
  "  •  En probabilidad: el aumento depende de la",
  "     probabilidad de partida (la curva logística no es",
  "     lineal), así que se reporta promediado sobre",
  sprintf("     %s casos reales y por edad de partida.", format(N_PROMEDIO, big.mark = " ")),
  "",
  sprintf("Intervalos calculados con %s draws del posterior.", format(length(b1), big.mark = " ")),
  "Son intervalos de credibilidad: dado el modelo y los datos,",
  sprintf("el efecto está en el intervalo con probabilidad %g %%.", 100 * NIVEL_IC))
text(0, 0.98 - (seq_along(txt) - 1) * 0.05, txt, adj = c(0, 1), cex = 1.05)
mtext("Efecto de la edad sobre la probabilidad de morir por COVID-19", outer = TRUE, line = 0.5, cex = 1.5, font = 2)

# Página 2: probabilidad, efecto promedio
filas <- lapply(INCREMENTOS, function(D) { r <- prob_res[[as.character(D)]]
  c(etq_D(D), fic(r["pp", ], 3, " pp"), fic(r["rr", ], 3)) })
tabla_pagina("Escala de probabilidad: efecto promedio en la población",
  c("Incremento de edad", "Aumento absoluto de π (pp)", "Riesgo relativo π(edad + D) / π(edad)"),
  filas, xs = c(0.06, 0.27, 0.60), y0 = 0.72, dy = 0.075,
  subtitulo = sprintf("Probabilidad media de morir en la muestra: %s %%", fic(pi_base, 3)),
  notas = c(sprintf("Media sobre %s casos elegidos al azar: a cada uno se le suma D años y se compara su π con la que tiene;",
                    format(N_PROMEDIO, big.mark = " ")),
            "luego se promedia. pp = puntos porcentuales (p. ej., 0.5 pp = pasar de 2.0 % a 2.5 %).",
            sprintf("Media del posterior e intervalo de credibilidad del %g %% entre corchetes.", 100 * NIVEL_IC),
            "El riesgo relativo es el cociente de las probabilidades medias: cuántas veces aumenta la probabilidad de morir."))

# Página 3: probabilidad, por grupo de edad
filas <- list()
for (g in levels(grupo)) for (D in INCREMENTOS) {
  r <- prob_grupo[[as.character(D)]][g, ]
  filas[[length(filas) + 1]] <- c(if (D == INCREMENTOS[1]) sprintf("%s (π = %s %%)", g, f3(pi_base_grupo[g, 1], 2)) else "",
                                  etq_D(D), fic(r[1:3], 3, " pp"), fic(r[4:6], 2))
}
tabla_pagina("Escala de probabilidad: efecto promedio por grupo de edad",
  c("Grupo de edad (π media)", "Incremento", "Aumento absoluto de π", "Riesgo relativo"),
  filas, xs = c(0.06, 0.33, 0.45, 0.73), y0 = 0.80, dy = 0.04,
  notas = c("El mismo cálculo, promediando solo sobre los casos de cada grupo de edad.",
            "El aumento absoluto crece con la edad porque se parte de probabilidades más altas. El riesgo relativo, en cambio, baja:",
            "cuando π es pequeña (jóvenes) es casi igual a la razón de odds; cuando π es grande (mayores), π ya no puede",
            "multiplicarse tanto sin acercarse a 1, y el riesgo relativo queda por debajo de la razón de odds."))

# Página 4: curvas por edad de partida
par(mfrow = c(1, 2), mar = c(5, 5.5, 4, 1.5), oma = c(0, 0, 3, 0), las = 1)
banda <- function(x, inf, sup, col) polygon(c(x, rev(x)), c(inf, rev(sup)), col = adjustcolor(col, 0.25), border = NA)
ylim <- c(0, max(sapply(curvas, function(m) max(m[, "pp.sup"]))))
plot(NA, xlim = range(EDADES_CURVA), ylim = ylim, xlab = "Edad de partida (años)",
     ylab = "Aumento de π (puntos porcentuales)", main = "Aumento absoluto de la probabilidad de morir")
grid(col = "grey90", lty = 1)
for (j in seq_along(INCREMENTOS)) { m <- curvas[[j]]
  banda(EDADES_CURVA, m[, "pp.inf"], m[, "pp.sup"], cols_D[j]); lines(EDADES_CURVA, m[, "pp.media"], col = cols_D[j], lwd = 2) }
legend("topleft", legend = paste("+", sapply(INCREMENTOS, etq_D)), col = cols_D, lwd = 2, bg = "white")
plot(NA, xlim = range(EDADES_CURVA), ylim = c(1, max(sapply(curvas, function(m) max(m[, "rr.sup"])))), log = "y",
     xlab = "Edad de partida (años)", ylab = "Riesgo relativo (escala log)", main = "Riesgo relativo π(a + D) / π(a)")
grid(col = "grey90", lty = 1)
for (j in seq_along(INCREMENTOS)) { m <- curvas[[j]]
  banda(EDADES_CURVA, m[, "rr.inf"], m[, "rr.sup"], cols_D[j]); lines(EDADES_CURVA, m[, "rr.media"], col = cols_D[j], lwd = 2)
  abline(h = odds_res[j, "OR.media"], col = cols_D[j], lty = 3) }
legend("bottomleft", inset = c(0.02, 0.16), legend = c(paste("+", sapply(INCREMENTOS, etq_D)), "razón de odds (constante)"),
       col = c(cols_D, "grey40"), lwd = c(2, 2, 2, 1), lty = c(1, 1, 1, 3), bg = "white")
mtext("Escala de probabilidad según la edad de partida", outer = TRUE, line = 1, cex = 1.3, font = 2)
mtext(sprintf("Estandarizado sobre %s casos reales (mismo sexo, fecha, departamento, etnia y etapa); bandas: IC %g %%",
              format(N_CURVA, big.mark = " "), 100 * NIVEL_IC), outer = TRUE, line = -0.4, cex = 0.9, col = "grey30")

# Página 5: odds
filas <- lapply(seq_along(INCREMENTOS), function(j) c(etq_D(INCREMENTOS[j]),
  fic(odds_res[j, 1:3], 4), fic(odds_res[j, 4:6], 3), fic(odds_res[j, 7:9], 1, " %")))
tabla_pagina("Escala de odds: razón de odds por incremento de edad",
  c("Incremento", "Log-odds: b1·D/10", "Razón de odds: exp(b1·D/10)", "Aumento de los odds"),
  filas, xs = c(0.06, 0.19, 0.44, 0.71), y0 = 0.72, dy = 0.075,
  subtitulo = "odds = π / (1 − π): cuántas muertes se esperan por cada sobreviviente",
  notas = c("La razón de odds es la misma a cualquier edad y para cualquier perfil (sexo, fecha, departamento, etnia, etapa).",
            sprintf("Ejemplo: con 10 años más, los odds de morir se multiplican por %s; si una persona tiene odds 1:99 (π = 1 %%),",
                    f3(odds_res[3, "OR.media"], 2)),
            sprintf("otra 10 años mayor, con lo demás igual, tiene odds %s:99, es decir π = %s %%.",
                    f3(odds_res[3, "OR.media"], 2),
                    f3(100 * odds_res[3, "OR.media"] / (99 + odds_res[3, "OR.media"]), 2)),
            "Los efectos se componen multiplicativamente: OR(10 años) = OR(5 años)^2 = OR(1 año)^10.",
            sprintf("Media del posterior e intervalo de credibilidad del %g %% entre corchetes.", 100 * NIVEL_IC)))

# Página 6: posteriores de las razones de odds
par(mfrow = c(1, 3), mar = c(5, 4, 4, 1.5), oma = c(0, 0, 2.5, 0), las = 1)
for (j in seq_along(INCREMENTOS)) {
  or <- exp(b1 * INCREMENTOS[j] / 10)
  h <- hist(or, breaks = 35, plot = FALSE)
  plot(h, freq = FALSE, col = adjustcolor(cols_D[j], 0.35), border = "white", yaxt = "n", ylab = "",
       main = paste("+", etq_D(INCREMENTOS[j])), xlab = "Razón de odds", cex.main = 1.4)
  lines(density(or, adjust = 1.2), col = cols_D[j], lwd = 2)
  abline(v = odds_res[j, c("OR.media", "OR.inf", "OR.sup")], lty = c(1, 2, 2), lwd = c(2, 1.5, 1.5))
  mtext(fic(odds_res[j, 4:6], 4), side = 3, line = 0.2, cex = 0.85)
}
mtext("Distribución posterior de la razón de odds de morir por incremento de edad", outer = TRUE, line = 0.5,
      cex = 1.3, font = 2)
# Página 7: solo la razón de odds con 10 años más, en grande
j10 <- match(10, INCREMENTOS)
if (!is.na(j10)) {
  par(mfrow = c(1, 1), mar = c(5.5, 5.5, 6, 2), oma = c(0, 0, 0, 0), las = 1)
  or <- exp(b1)
  h <- hist(or, breaks = 40, plot = FALSE)
  d10 <- density(or, adjust = 1.2)
  plot(h, freq = FALSE, col = adjustcolor(cols_D[j10], 0.35), border = "white", ylim = c(0, max(h$density, d10$y) * 1.08),
       main = "", xlab = expression("Razón de odds  " * e^{b[1]}), ylab = "Densidad posterior", cex.lab = 1.3, cex.axis = 1.1)
  lines(d10, col = cols_D[j10], lwd = 2.5)
  abline(v = odds_res[j10, c("OR.media", "OR.inf", "OR.sup")], lty = c(1, 2, 2), lwd = c(2.5, 1.8, 1.8))
  title("Razón de odds de morir por COVID-19 con 10 años más de edad", line = 3.6, cex.main = 1.5)
  mtext(sprintf("Media del posterior %s; intervalo de credibilidad del %g %%: [%s, %s]",
                f3(odds_res[j10, "OR.media"], 4), 100 * NIVEL_IC, f3(odds_res[j10, "OR.inf"], 4),
                f3(odds_res[j10, "OR.sup"], 4)), side = 3, line = 1.9, cex = 1.1)
  mtext(sprintf("Con lo demás igual, 10 años más multiplican los odds de morir por %s (+%s %%)",
                f3(odds_res[j10, "OR.media"], 2), f3(odds_res[j10, "pct.media"], 1)),
        side = 3, line = 0.6, cex = 1, col = "grey30")
  legend("topleft", bg = "white", lty = c(1, 2), lwd = c(2.5, 1.8), cex = 1.05,
         legend = c("media del posterior", sprintf("IC %g %%", 100 * NIVEL_IC)))
}
dev.off()
message("PDF guardado en ", REPORTE_PDF)
