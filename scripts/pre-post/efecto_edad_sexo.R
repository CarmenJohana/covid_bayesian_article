# =============================================================================
# EFECTO DE LA EDAD Y DEL SEXO EN EL MODELO PRE / POS (pre-post/efecto_edad_sexo.R)
#   Usa los draws de salida/modelo_pre_post.rds (de modelo_pre_post.R).
#   logit(pi) = b0 + b1*edad/10 + b2*sexo + gamma_dep + delta_etn + phi*post
#
#   1) Edad: posterior de b1 (cambio en log-odds por década), razón de odds por año y por década,
#      P(b1 > 0) y probabilidad de morir según la edad (hombre y mujer).
#   2) Sexo: posterior de b2 y de exp(b2), P(b2 > 0).
#   3) Sexo por rango de edad (10 años): para cada rango se toman TODOS sus casos (edad, departamento,
#      etnia y periodo reales) y se calcula su probabilidad media de morir como si todos fueran mujeres
#      y como si todos fueran hombres. Con cada draw se obtiene la diferencia hombre - mujer (pp) y el
#      riesgo relativo: histogramas del posterior por rango, comparados con la letalidad cruda.
#
# Salida: salida/efecto_edad_sexo.pdf
# =============================================================================

carpeta_script <- function() {
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(arg) == 1) return(dirname(normalizePath(sub("^--file=", "", arg))))
  for (i in rev(seq_len(sys.nframe()))) { f <- sys.frame(i)$ofile; if (!is.null(f)) return(dirname(normalizePath(f))) }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(p) && grepl("efecto_edad_sexo", p)) return(dirname(normalizePath(p)))
  }
  for (d in c("pre-post", file.path("scripts", "pre-post")))
    if (file.exists(file.path(d, "efecto_edad_sexo.R"))) return(normalizePath(d))
  getwd()
}
setwd(carpeta_script())

DATOS_MODELO <- c("../datos_modelo.rds", "../salida/datos_modelo.rds")
MODELO_RDS   <- "salida/modelo_pre_post.rds"
REPORTE_PDF  <- "salida/efecto_edad_sexo.pdf"
CORTES_EDAD  <- c(seq(0, 90, by = 10), Inf)     # [0,10), [10,20), ..., [80,90), 90+
DRAWS        <- 1000
SEED         <- 2026
FUENTE       <- "Latin Modern Roman"
COL_M <- "#C44E52"; COL_H <- "#4C72B0"; COL_POST <- "#9DB4D9"; COL_LINEA <- "#1F4E9A"

ic <- function(x) c(media = mean(x), inf = unname(quantile(x, 0.025)), sup = unname(quantile(x, 0.975)))
f_ <- function(x, d = 3) formatC(x, format = "f", digits = d)
fic <- function(v, d = 3) sprintf("%s [%s, %s]", f_(v[1], d), f_(v[2], d), f_(v[3], d))

# ---- 1. Modelo y datos -------------------------------------------------------
if (!file.exists(MODELO_RDS)) stop("No se encontró ", MODELO_RDS, ". Corre modelo_pre_post.R.")
modelo <- readRDS(MODELO_RDS)
beta <- modelo$beta
set.seed(SEED)
B <- beta[sample(nrow(beta), min(DRAWS, nrow(beta))), , drop = FALSE]

dm <- readRDS(DATOS_MODELO[file.exists(DATOS_MODELO)][1])
datos <- data.frame(y = as.integer(dm$y), edad = as.numeric(dm$edad_anios), sexom = as.integer(dm$sexo == "m"),
                    post = as.integer(dm$fecha_de_notificacion >= modelo$FECHA_CORTE),
                    departamento = match(as.character(dm$departamento), modelo$niveles$departamento),
                    etnia = match(as.character(dm$etnia), modelo$niveles$etnia))
rm(dm); invisible(gc())
L_dep <- length(modelo$niveles$departamento); L_etn <- length(modelo$niveles$etnia)
etiq <- paste0(head(CORTES_EDAD, -1), ifelse(is.finite(CORTES_EDAD[-1]), paste0("–", CORTES_EDAD[-1] - 1), "+"))
datos$rango <- cut(datos$edad, CORTES_EDAD, right = FALSE, labels = etiq)

# ---- 2. Coeficientes de edad y sexo --------------------------------------------
b1 <- beta[, "edad_10"]; b2 <- beta[, "sexom"]
res_edad <- rbind(b1 = ic(b1), OR_decada = ic(exp(b1)), OR_anio = ic(exp(b1 / 10)),
                  cambio_odds_anio_pct = ic(100 * (exp(b1 / 10) - 1)))
res_sexo <- rbind(b2 = ic(b2), OR_hombre = ic(exp(b2)))
cat("Edad:\n"); print(round(res_edad, 4)); cat(sprintf("P(b1 > 0) = %.4f\n\n", mean(b1 > 0)))
cat("Sexo:\n"); print(round(res_sexo, 4)); cat(sprintf("P(b2 > 0) = %.4f\n\n", mean(b2 > 0)))

# ---- 3. Probabilidad estandarizada por sexo en cada rango ------------------------
# Los casos de cada rango se agrupan por (edad, departamento, etnia, periodo): mismo resultado, menos filas.
# El sexo real no se usa: a todos se les pone mujer (sexo = 0) y luego hombre (sexo = 1).
por_rango <- lapply(levels(datos$rango), function(r) {
  d <- datos[datos$rango == r, ]
  clave <- paste(d$edad, d$departamento, d$etnia, d$post)
  u <- unique(clave); g <- match(clave, u); pr <- match(u, clave)
  n <- tabulate(g, length(u))
  X <- cbind(1, d$edad[pr] / 10, 0, outer(d$departamento[pr], 2:L_dep, `==`) * 1,
             outer(d$etnia[pr], 2:L_etn, `==`) * 1, d$post[pr])
  E <- X %*% t(B)                                           # grupos x draws, todos mujeres
  p_m <- colSums(plogis(E) * n) / sum(n)
  p_h <- colSums(plogis(sweep(E, 2, B[, "sexom"], "+")) * n) / sum(n)
  list(p_m = 100 * p_m, p_h = 100 * p_h, dif = 100 * (p_h - p_m), rr = p_h / p_m,
       n_m = sum(d$sexom == 0), n_h = sum(d$sexom == 1),
       cruda_m = 100 * mean(d$y[d$sexom == 0]), cruda_h = 100 * mean(d$y[d$sexom == 1]))
})
names(por_rango) <- levels(datos$rango)
tab <- do.call(rbind, lapply(names(por_rango), function(r) { x <- por_rango[[r]]
  data.frame(rango = r, casos_mujer = x$n_m, casos_hombre = x$n_h,
             mujer = mean(x$p_m), hombre = mean(x$p_h),
             dif_pp = mean(x$dif), dif_inf = quantile(x$dif, 0.025), dif_sup = quantile(x$dif, 0.975),
             rr = mean(x$rr), rr_inf = quantile(x$rr, 0.025), rr_sup = quantile(x$rr, 0.975),
             cruda_mujer = x$cruda_m, cruda_hombre = x$cruda_h, row.names = NULL) }))
print(format(tab, digits = 4), row.names = FALSE)

# ---- 4. PDF ------------------------------------------------------------------
fuente <- if (nzchar(Sys.which("fc-list")) && length(system2("fc-list", shQuote(FUENTE), stdout = TRUE)) > 0) FUENTE else "serif"
cairo_pdf(REPORTE_PDF, width = 11, height = 8.5, family = fuente, onefile = TRUE)
hist_post <- function(x, main, xlab, col = COL_POST, linea = COL_LINEA, ref = NULL, cex.main = 1.3) {
  h <- hist(x, breaks = 40, plot = FALSE); dd <- density(x, adjust = 1.2)
  xl <- range(h$breaks, ref)
  plot(h, freq = FALSE, col = col, border = "white", xlim = xl, ylim = c(0, max(h$density, dd$y) * 1.12),
       main = main, xlab = xlab, ylab = "Densidad", cex.main = cex.main, yaxt = "n")
  lines(dd, col = linea, lwd = 2)
  abline(v = ic(x), col = "#D62728", lty = c(1, 2, 2), lwd = 1.8)
  if (!is.null(ref)) abline(v = ref, col = "black", lty = 3, lwd = 2)
}

# Página 1: coeficiente de la edad
par(mfrow = c(1, 2), mar = c(5, 3, 5, 2), oma = c(0, 0, 3, 0), las = 1)
hist_post(b1, expression("Posterior de " * beta[1] * " (log-odds por década)"), expression(beta[1]))
mtext(fic(res_edad["b1", ], 4), side = 3, line = 0.3)
hist_post(exp(b1 / 10), "Razón de odds por cada año de edad", expression(e^{beta[1] / 10}))
mtext(fic(res_edad["OR_anio", ], 4), side = 3, line = 0.3)
mtext(sprintf("Efecto de la edad: cada década multiplica los odds de morir por %s;  P(β₁ > 0) = %s",
              fic(res_edad["OR_decada", ], 3), f_(mean(b1 > 0), 4)), outer = TRUE, line = 1, cex = 1.15, font = 2)
mtext("Línea roja: media e IC 95 % del posterior.", side = 1, outer = TRUE, line = -1, cex = 0.85, col = "grey30")

# Página 2: probabilidad de morir según la edad, por sexo (perfil de referencia en ambos periodos)
# Arriba la curva con su IC 95 % (banda + límites punteados). El IC es tan angosto (≤ 1 pp) que casi no se
# distingue de la curva, así que abajo se muestra el IC centrado en la media: (límite − media) en pp.
layout(rbind(c(1, 3), c(1, 3), c(2, 4)))
par(oma = c(0, 0, 3, 0), las = 1)
edades <- 0:100
curva <- function(sexo, post) {
  E <- cbind(1, edades / 10, sexo) %*% t(B[, c("(Intercept)", "edad_10", "sexom")]) + outer(rep(1, length(edades)), B[, "post"] * post)
  t(apply(100 * plogis(E), 1, ic))
}
banda <- function(x, lo, hi, med, col, lwd = 1.4) {      # banda sombreada + límites punteados + media
  polygon(c(x, rev(x)), c(lo, rev(hi)), col = adjustcolor(col, 0.3), border = NA)
  lines(x, lo, col = col, lty = 3, lwd = 0.9); lines(x, hi, col = col, lty = 3, lwd = 0.9)
  lines(x, med, col = col, lwd = lwd)
}
for (post in 0:1) {
  cm <- curva(0, post); ch <- curva(1, post)
  par(mar = c(4, 4.5, 3, 1.5))
  plot(NA, xlim = range(edades), ylim = c(0, max(ch[, "sup"], cm[, "sup"])), xlab = "Edad (años)",
       ylab = "Probabilidad de morir (%)", main = if (post == 0) "Pre-vacunación" else "Pos-vacunación")
  grid(col = "grey92", lty = 1)
  banda(edades, cm[, "inf"], cm[, "sup"], cm[, "media"], COL_M); banda(edades, ch[, "inf"], ch[, "sup"], ch[, "media"], COL_H)
  legend("topleft", bg = "white", col = c(COL_H, COL_M, "grey40"), lwd = c(1.4, 1.4, 0.9), lty = c(1, 1, 3),
         legend = c("Hombre (media)", "Mujer (media)", "IC 95 %"), cex = 0.85)
  par(mar = c(4, 4.5, 2, 1.5))
  lim <- range(cm[, c("inf", "sup")] - cm[, "media"], ch[, c("inf", "sup")] - ch[, "media"])
  plot(NA, xlim = range(edades), ylim = lim, xlab = "Edad (años)", ylab = "Límite − media (pp)",
       main = "IC 95 % alrededor de la media", cex.main = 0.95, font.main = 1)
  grid(col = "grey92", lty = 1); abline(h = 0, col = "grey40")
  banda(edades, ch[, "inf"] - ch[, "media"], ch[, "sup"] - ch[, "media"], 0 * edades, COL_H, lwd = 0)
  banda(edades, cm[, "inf"] - cm[, "media"], cm[, "sup"] - cm[, "media"], 0 * edades, COL_M, lwd = 0)
  for (e in c(60, 80, 100)) {                             # ancho del IC en algunas edades
    k <- edades == e
    text(e, ch[k, "sup"] - ch[k, "media"], sprintf("±%.2f", (ch[k, "sup"] - ch[k, "inf"]) / 2), pos = 3,
         cex = 0.7, col = COL_H, offset = 0.2)
    text(e, cm[k, "inf"] - cm[k, "media"], sprintf("±%.2f", (cm[k, "sup"] - cm[k, "inf"]) / 2), pos = 1,
         cex = 0.7, col = COL_M, offset = 0.2)
  }
}
mtext("Probabilidad de morir según la edad y el sexo (media e IC 95 %)", outer = TRUE, line = 1.2, cex = 1.3, font = 2)
mtext("Perfil de referencia: Bogotá, etnia «otro». Abajo: IC 95 % centrado en la media, en puntos porcentuales.",
      outer = TRUE, line = 0, cex = 0.9, col = "grey30")
layout(1)

# Página 2a: las cuatro curvas (sexo × periodo) en una sola gráfica, mismo perfil de referencia
par(mfrow = c(1, 1), mar = c(5, 5, 6, 5), oma = c(0, 0, 0, 0), las = 1)
cur4 <- list(list(nom = "Hombre, pre-vacunación", c = curva(1, 0), col = COL_H, lty = 1),
             list(nom = "Hombre, pos-vacunación", c = curva(1, 1), col = COL_H, lty = 2),
             list(nom = "Mujer, pre-vacunación",  c = curva(0, 0), col = COL_M, lty = 1),
             list(nom = "Mujer, pos-vacunación",  c = curva(0, 1), col = COL_M, lty = 2))
plot(NA, xlim = range(edades), ylim = c(0, max(sapply(cur4, function(s) max(s$c[, "sup"])))), xaxs = "i",
     xlab = "Edad (años)", ylab = "Probabilidad de morir (%)")
grid(col = "grey92", lty = 1)
for (s in cur4) {
  polygon(c(edades, rev(edades)), c(s$c[, "inf"], rev(s$c[, "sup"])), col = adjustcolor(s$col, 0.3), border = NA)
  lines(edades, s$c[, "media"], col = s$col, lty = s$lty, lwd = 2)
  text(100, s$c[101, "media"], sprintf("%.1f %%", s$c[101, "media"]), pos = 4, col = s$col, xpd = NA, cex = 0.9)
}
legend("topleft", legend = sapply(cur4, `[[`, "nom"), col = sapply(cur4, `[[`, "col"),
       lty = sapply(cur4, `[[`, "lty"), lwd = 2, bg = "white", seg.len = 2.5)
phi <- B[, "post"]
mtext("Probabilidad de morir según la edad, el sexo y el periodo (media e IC 95 %)", side = 3, line = 3.6,
      cex = 1.3, font = 2)
mtext(sprintf("Perfil de referencia: Bogotá, etnia «otro». Razón de odds pos/pre = %s; la curva pos es la pre desplazada %s años.",
              fic(ic(exp(phi)), 3), fic(ic(-10 * phi / B[, "edad_10"]), 1)), side = 3, line = 2, cex = 0.9, col = "grey30")
mtext("Continua: pre-vacunación; punteada: pos-vacunación. A la derecha, la probabilidad a los 100 años. La banda del IC 95 % es más angosta que la línea.",
      side = 3, line = 0.8, cex = 0.8, col = "grey30")

# Página 2a-bis: lo mismo, pero SIN distinguir periodo. Para cada draw se promedian las probabilidades
# pre y pos con el peso real de cada periodo (proporción de casos notificados en cada uno).
w_pos <- mean(datos$post)
curva_sin_periodo <- function(sexo) {
  eta <- cbind(1, edades / 10, sexo) %*% t(B[, c("(Intercept)", "edad_10", "sexom")])   # edades x draws
  P <- 100 * ((1 - w_pos) * plogis(eta) + w_pos * plogis(eta + outer(rep(1, length(edades)), B[, "post"])))
  t(apply(P, 1, ic))
}
cur2 <- list(list(nom = "Hombre", c = curva_sin_periodo(1), col = COL_H),
             list(nom = "Mujer",  c = curva_sin_periodo(0), col = COL_M))
par(mfrow = c(1, 1), mar = c(5, 5, 6, 5), oma = c(0, 0, 0, 0), las = 1)
plot(NA, xlim = range(edades), ylim = c(0, max(cur2[[1]]$c[, "sup"])), xaxs = "i",
     xlab = "Edad (años)", ylab = "Probabilidad de morir (%)")
grid(col = "grey92", lty = 1)
for (s in cur2) {
  polygon(c(edades, rev(edades)), c(s$c[, "inf"], rev(s$c[, "sup"])), col = adjustcolor(s$col, 0.3), border = NA)
  lines(edades, s$c[, "media"], col = s$col, lwd = 2)
  text(100, s$c[101, "media"], sprintf("%.1f %%", s$c[101, "media"]), pos = 4, col = s$col, xpd = NA, cex = 0.9)
}
for (e in c(60, 80)) {                                    # valores en algunas edades
  k <- edades == e
  for (s in cur2) text(e, s$c[k, "media"], sprintf("%.1f %%", s$c[k, "media"]), pos = if (s$nom == "Hombre") 2 else 4,
                       col = s$col, cex = 0.85)
  points(rep(e, 2), sapply(cur2, function(s) s$c[k, "media"]), pch = 19, col = sapply(cur2, `[[`, "col"), cex = 0.8)
}
legend("topleft", legend = sapply(cur2, `[[`, "nom"), col = sapply(cur2, `[[`, "col"), lwd = 2, bg = "white", seg.len = 2.5)
mtext("Probabilidad de morir según la edad y el sexo, sin distinguir periodo (media e IC 95 %)", side = 3, line = 3.6,
      cex = 1.3, font = 2)
mtext(sprintf("Perfil de referencia: Bogotá, etnia «otro». Promedio de los periodos pre y pos ponderado por sus casos (%s %% pre, %s %% pos).",
              f_(100 * (1 - w_pos), 1), f_(100 * w_pos, 1)), side = 3, line = 2, cex = 0.9, col = "grey30")
mtext(sprintf("Razón de odds hombre/mujer = %s. A la derecha, la probabilidad a los 100 años. La banda del IC 95 %% es más angosta que la línea.",
              fic(ic(exp(B[, "sexom"])), 2)), side = 3, line = 0.8, cex = 0.8, col = "grey30")

# Página 2b: igual, pero SIN perfil de referencia: para cada edad, sexo y periodo se promedia la
# probabilidad sobre la composición real de departamento × etnia de todos los casos (estandarización)
comb <- aggregate(n ~ departamento + etnia, data = transform(datos, n = 1L), FUN = sum)   # 165 combinaciones
w_comb <- comb$n / sum(comb$n)
efecto_de <- t(cbind(outer(comb$departamento, 2:L_dep, `==`) * 1, outer(comb$etnia, 2:L_etn, `==`) * 1) %*%
               t(B[, c(grep("^departamento", colnames(B)), grep("^etnia", colnames(B)))]))   # draws x combinaciones
curva_est <- function(sexo, post) {
  t(sapply(edades, function(a) {
    lin <- B[, "(Intercept)"] + B[, "edad_10"] * a / 10 + B[, "sexom"] * sexo + B[, "post"] * post
    ic(100 * drop(plogis(efecto_de + lin) %*% w_comb))     # promedio ponderado por draw
  }))
}
layout(rbind(c(1, 3), c(1, 3), c(2, 4)))
par(oma = c(0, 0, 3, 0), las = 1)
for (post in 0:1) {
  cm <- curva_est(0, post); ch <- curva_est(1, post)
  par(mar = c(4, 4.5, 3, 1.5))
  plot(NA, xlim = range(edades), ylim = c(0, max(ch[, "sup"], cm[, "sup"])), xlab = "Edad (años)",
       ylab = "Probabilidad de morir (%)", main = if (post == 0) "Pre-vacunación" else "Pos-vacunación")
  grid(col = "grey92", lty = 1)
  banda(edades, cm[, "inf"], cm[, "sup"], cm[, "media"], COL_M); banda(edades, ch[, "inf"], ch[, "sup"], ch[, "media"], COL_H)
  legend("topleft", bg = "white", col = c(COL_H, COL_M, "grey40"), lwd = c(1.4, 1.4, 0.9), lty = c(1, 1, 3),
         legend = c("Hombre (media)", "Mujer (media)", "IC 95 %"), cex = 0.85)
  par(mar = c(4, 4.5, 2, 1.5))
  lim <- range(cm[, c("inf", "sup")] - cm[, "media"], ch[, c("inf", "sup")] - ch[, "media"])
  plot(NA, xlim = range(edades), ylim = lim, xlab = "Edad (años)", ylab = "Límite − media (pp)",
       main = "IC 95 % alrededor de la media", cex.main = 0.95, font.main = 1)
  grid(col = "grey92", lty = 1); abline(h = 0, col = "grey40")
  banda(edades, ch[, "inf"] - ch[, "media"], ch[, "sup"] - ch[, "media"], 0 * edades, COL_H, lwd = 0)
  banda(edades, cm[, "inf"] - cm[, "media"], cm[, "sup"] - cm[, "media"], 0 * edades, COL_M, lwd = 0)
  cat(sprintf("Estandarizada %s, 80 años: mujer %s %%, hombre %s %%\n", if (post) "pos" else "pre",
              fic(cm[edades == 80, ], 2), fic(ch[edades == 80, ], 2)))
}
mtext("Probabilidad de morir según la edad y el sexo, todos los departamentos y etnias (media e IC 95 %)",
      outer = TRUE, line = 1.2, cex = 1.2, font = 2)
mtext("Sin perfil de referencia: se promedia sobre la composición real de departamento × etnia de los casos. Abajo: IC 95 % centrado en la media.",
      outer = TRUE, line = 0, cex = 0.8, col = "grey30")
layout(1)

# Página 3: coeficiente del sexo
par(mfrow = c(1, 2), mar = c(5, 3, 5, 2), oma = c(0, 0, 3, 0), las = 1)
hist_post(b2, expression("Posterior de " * beta[2] * " (hombre vs. mujer, log-odds)"), expression(beta[2]))
mtext(fic(res_sexo["b2", ], 4), side = 3, line = 0.3)
hist_post(exp(b2), "Razón de odds hombre / mujer", expression(e^{beta[2]}), col = adjustcolor(COL_H, 0.45), linea = COL_H)
mtext(fic(res_sexo["OR_hombre", ], 3), side = 3, line = 0.3)
mtext(sprintf("Efecto del sexo: un hombre tiene %s veces los odds de morir de una mujer;  P(β₂ > 0) = %s",
              f_(mean(exp(b2)), 2), f_(mean(b2 > 0), 4)), outer = TRUE, line = 1, cex = 1.15, font = 2)
mtext("Misma edad, departamento, etnia y periodo. Línea roja: media e IC 95 % del posterior.",
      side = 1, outer = TRUE, line = -1, cex = 0.85, col = "grey30")

# Página 4: histogramas de la diferencia hombre − mujer por rango de edad
par(mfrow = c(2, 5), mar = c(4.2, 1.2, 2.2, 0.8), oma = c(2, 1, 4.5, 0), las = 1, mgp = c(2, 0.6, 0))
for (r in names(por_rango)) {
  x <- por_rango[[r]]
  d_ <- if (mean(x$dif) < 0.1) 3 else 2
  hist_post(x$dif, paste(r, "años"), "", col = adjustcolor(COL_H, 0.45), linea = COL_H, cex.main = 1.2)
  mtext(c(sprintf("modelo %s pp", fic(ic(x$dif), d_)), sprintf("cruda %s pp", f_(x$cruda_h - x$cruda_m, d_))),
        side = 1, line = c(2.2, 3.1), cex = 0.62)
}
mtext("Posterior de la diferencia en probabilidad de morir, hombre − mujer, por rango de edad",
      outer = TRUE, line = 2.4, cex = 1.3, font = 2)
mtext("Mismos casos del rango (edad, departamento, etnia y periodo reales); solo cambia el sexo. Rojo: media e IC 95 %. Cruda: diferencia observada.",
      outer = TRUE, line = 1, cex = 0.8, col = "grey30")
mtext("Hombre − mujer (puntos porcentuales)", side = 1, outer = TRUE, line = 0.6, cex = 0.9)

# Página 5: histogramas del riesgo relativo hombre / mujer por rango
par(mfrow = c(2, 5), mar = c(4.2, 1.2, 2.2, 0.8), oma = c(2, 1, 4.5, 0), las = 1, mgp = c(2, 0.6, 0))
for (r in names(por_rango)) {
  x <- por_rango[[r]]
  hist_post(x$rr, paste(r, "años"), "", col = adjustcolor(COL_H, 0.45), linea = COL_H, cex.main = 1.2)
  mtext(c(sprintf("modelo %s", fic(ic(x$rr), 2)), sprintf("cruda %s", f_(x$cruda_h / x$cruda_m, 2))),
        side = 1, line = c(2.2, 3.1), cex = 0.62)
}
mtext("Posterior del riesgo relativo de morir, hombre / mujer, por rango de edad", outer = TRUE, line = 2.4, cex = 1.3, font = 2)
mtext(sprintf("La razón de odds es la misma en todas las edades (e^β₂ = %s); el riesgo relativo se acerca a 1 cuando la letalidad es alta. Cruda: cociente observado.",
              f_(mean(exp(b2)), 2)), outer = TRUE, line = 1, cex = 0.8, col = "grey30")
mtext("Riesgo relativo hombre / mujer", side = 1, outer = TRUE, line = 0.6, cex = 0.9)

# Página 6: letalidad por sexo y rango, modelo vs. cruda
par(mfrow = c(1, 1), mar = c(5, 5.5, 5, 2), oma = c(0, 0, 0, 0), las = 1)
m <- rbind(tab$mujer, tab$hombre)
bp <- barplot(m, beside = TRUE, names.arg = paste(tab$rango, "años"), col = c(COL_M, COL_H), border = NA,
              ylim = c(0, max(m, tab$cruda_hombre, tab$cruda_mujer) * 1.1), ylab = "Probabilidad de morir (%)",
              main = "Letalidad por sexo y rango de edad", cex.names = 0.85)
points(bp[1, ], tab$cruda_mujer, pch = 4, cex = 1.2, lwd = 2); points(bp[2, ], tab$cruda_hombre, pch = 4, cex = 1.2, lwd = 2)
legend("topleft", bg = "white", fill = c(COL_M, COL_H, NA), border = NA, pch = c(NA, NA, 4), lwd = c(NA, NA, 2), lty = NA,
       legend = c("Mujer (modelo)", "Hombre (modelo)", "Letalidad cruda observada"))
mtext("Modelo: mismos casos del rango, todos como mujer o todos como hombre (media del posterior).",
      side = 3, line = 0.4, cex = 0.85, col = "grey30")
dev.off()
message("PDF guardado en ", REPORTE_PDF)
