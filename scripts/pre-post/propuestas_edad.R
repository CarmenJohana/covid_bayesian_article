# =============================================================================
# PROPUESTAS DE GRÁFICAS PARA INTERPRETAR EL COEFICIENTE DE LA EDAD (pre-post/propuestas_edad.R)
#   Modelo pre/pos: logit(pi) = b0 + b1*edad/10 + b2*sexo + gamma_dep + delta_etn + phi*post
#   b1 es el cambio en log-odds por década. Se proponen seis formas de mostrarlo; cada página tiene la
#   gráfica, cómo se lee y para qué sirve. Todo se calcula con draws del posterior (IC 95 %).
#   Donde hace falta una probabilidad, se estandariza sobre la composición real de los casos
#   (sexo, departamento, etnia y periodo), así que no hay un perfil de referencia.
#
# Salida: salida/propuestas_edad.pdf
# =============================================================================
carpeta_script <- function() {
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(arg) == 1) return(dirname(normalizePath(sub("^--file=", "", arg))))
  for (d in c("pre-post", file.path("scripts", "pre-post")))
    if (file.exists(file.path(d, "propuestas_edad.R"))) return(normalizePath(d))
  getwd()
}
setwd(carpeta_script())
FUENTE <- "Latin Modern Roman"
fuente <- if (nzchar(Sys.which("fc-list")) && length(system2("fc-list", shQuote(FUENTE), stdout = TRUE)) > 0) FUENTE else "serif"
AZUL <- "#1F4E9A"; AZUL_C <- "#9DB4D9"; ROJO <- "#D62728"; GRIS <- "grey40"

ic <- function(x) c(media = mean(x), inf = unname(quantile(x, 0.025)), sup = unname(quantile(x, 0.975)))
f_ <- function(x, d = 2) formatC(x, format = "f", digits = d)
fic <- function(v, d = 2) sprintf("%s [%s, %s]", f_(v[1], d), f_(v[2], d), f_(v[3], d))
menos <- function(x) gsub("-", "−", x)

# ---- Modelo y datos ------------------------------------------------------------------
modelo <- readRDS("salida/modelo_pre_post.rds")
set.seed(2026)
B <- modelo$beta[sample(nrow(modelo$beta), 1000), ]
b1 <- modelo$beta[, "edad_10"]                         # todos los draws para los resúmenes de b1

dm <- readRDS("../datos_modelo.rds")
datos <- data.frame(y = as.integer(dm$y), edad = as.numeric(dm$edad_anios), sexom = as.integer(dm$sexo == "m"),
                    post = as.integer(dm$fecha_de_notificacion >= modelo$FECHA_CORTE),
                    departamento = match(as.character(dm$departamento), modelo$niveles$departamento),
                    etnia = match(as.character(dm$etnia), modelo$niveles$etnia))
rm(dm); invisible(gc())
L_dep <- length(modelo$niveles$departamento); L_etn <- length(modelo$niveles$etnia)

# Composición real de los casos sin la edad: combinaciones de (sexo, departamento, etnia, periodo) y su peso
comb <- aggregate(n ~ sexom + departamento + etnia + post, data = transform(datos, n = 1L), FUN = sum)
w <- comb$n / sum(comb$n)
X_comb <- cbind(comb$sexom, outer(comb$departamento, 2:L_dep, `==`) * 1, outer(comb$etnia, 2:L_etn, `==`) * 1, comb$post)
eta_comb <- t(X_comb %*% t(B[, -(1:2)]))                 # draws x combinaciones (todo menos intercepto y edad)
# Probabilidad estandarizada a la edad a, para cada draw
p_est <- function(a) drop(plogis(eta_comb + B[, "(Intercept)"] + B[, "edad_10"] * a / 10) %*% w)

cairo_pdf("salida/propuestas_edad.pdf", width = 11, height = 8.5, family = fuente, onefile = TRUE)

# ---- Portada ----------------------------------------------------------------------
r_dec <- ic(exp(b1)); r_anio <- ic(exp(b1 / 10)); dobla <- ic(10 * log(2) / b1)
par(mar = c(0, 0, 0, 0)); plot.new()
text(0.5, 0.9, "Propuestas de gráficas para interpretar el coeficiente de la edad", cex = 1.7, font = 2)
text(0.5, 0.84, "Modelo pre / pos-vacunación (media e IC 95 % del posterior)", cex = 1.1, col = "grey30")
res <- c(sprintf("β₁ = %s log-odds por década", fic(ic(b1), 3)),
         sprintf("Cada década multiplica los odds de morir por %s", fic(r_dec)),
         sprintf("Cada año los multiplica por %s  (+%s %% por año)", fic(r_anio, 3), f_(100 * (r_anio[1] - 1), 1)),
         sprintf("Los odds se duplican cada %s años de edad", fic(dobla, 1)),
         sprintf("Una persona de 80 años tiene %s veces los odds de una de 40 (mismo sexo, departamento, etnia y periodo)",
                 f_(mean(exp(4 * b1)), 1)))
text(0.08, 0.72 - (seq_along(res) - 1) * 0.055, res, adj = 0, cex = 1.05)
prop <- c("1. Posterior de la razón de odds por década y por año",
          "2. Razón de odds respecto a una edad de referencia (25 años)",
          "3. Razón de odds según el número de años de diferencia",
          "4. Probabilidad de morir según la edad, en escala logit (recta) y de probabilidad",
          "5. Cambio en la probabilidad por 10 años más, según la edad de partida",
          "6. Comprobación: log-odds observados vs. predichos por edad (¿es lineal?)")
text(0.08, 0.38, "Propuestas:", adj = 0, cex = 1.1, font = 2)
text(0.1, 0.33 - (seq_along(prop) - 1) * 0.045, prop, adj = 0, cex = 1)

# ---- 1. Posterior de e^b1 -------------------------------------------------------------
layout(matrix(c(1, 2, 3, 3), 2, byrow = TRUE), heights = c(4.2, 1.6))
par(mar = c(4.5, 4, 4.5, 1.5), las = 1)
for (k in 1:2) {
  x <- if (k == 1) exp(b1) else exp(b1 / 10)
  h <- hist(x, breaks = 40, plot = FALSE); dd <- density(x, adjust = 1.2)
  plot(h, freq = FALSE, col = AZUL_C, border = "white", main = "", yaxt = "n", ylab = "",
       xlab = if (k == 1) expression("Razón de odds por década, " * e^beta[1]) else expression("Razón de odds por año, " * e^{beta[1] / 10}),
       ylim = c(0, max(h$density, dd$y) * 1.15))
  lines(dd, col = AZUL, lwd = 2); abline(v = ic(x), col = ROJO, lty = c(1, 2, 2), lwd = 1.8)
  mtext(if (k == 1) fic(ic(x)) else fic(ic(x), 4), side = 3, line = 0.3)
  if (k == 1) {
    mtext("1. Posterior de la razón de odds de la edad", side = 3, line = 2.6, cex = 1.25, font = 2, adj = 0,
          at = par("usr")[1])
    mtext("Histograma y densidad de los draws; rojo: media e IC 95 %.", side = 3, line = 1.4, cex = 0.85,
          col = "grey30", adj = 0, at = par("usr")[1])
  }
}
par(mar = c(0.5, 4, 0.5, 1.5)); plot.new()
lin <- c("Cómo se lee: con 95 % de probabilidad, cada década adicional multiplica los odds de morir por un valor entre 2.41 y 2.43.",
         "A favor: muestra directamente el parámetro y su incertidumbre; es la gráfica bayesiana más \"pura\".",
         "En contra: con 5 millones de casos el posterior es muy angosto y la gráfica dice poco más que el número de la tabla;",
         "no muestra qué significa el efecto en términos de riesgo.")
text(0, 0.95 - (seq_along(lin) - 1) * 0.2, lin, adj = c(0, 1), cex = 0.88)
layout(1)

# ---- 2. Razón de odds respecto a 25 años ------------------------------------------------
edades <- 0:100; REF <- 25; MARCADAS <- c(0, 45, 65, 85, 100)
or_ref <- t(sapply(edades, function(a) ic(exp(b1 * (a - REF) / 10))))
etq_or <- function(v) sprintf("%s\u00d7", if (v < 1) f_(v, 2) else if (v < 10) f_(v, 1) else f_(v, 0))
grafica_ref <- function(cex_etq = 0.9, ylab = sprintf("Razón de odds respecto a %d años (escala log)", REF)) {            # la gráfica sola (se usa en el PDF y en la figura del artículo)
  plot(NA, xlim = range(edades), ylim = range(or_ref), log = "y", yaxt = "n", xlab = "Edad (años)",
       ylab = ylab)
  marcas <- c(0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100, 300, 1000)
  axis(2, at = marcas, labels = marcas); abline(h = marcas, v = seq(0, 100, 10), col = "grey92")
  abline(h = 1, lty = 2, col = GRIS); abline(v = REF, lty = 3, col = GRIS)
  polygon(c(edades, rev(edades)), c(or_ref[, "inf"], rev(or_ref[, "sup"])), col = adjustcolor(AZUL, 0.25), border = NA)
  lines(edades, or_ref[, "media"], col = AZUL, lwd = 2.2)
  points(REF, 1, pch = 23, col = "black", bg = "white")
  for (a in MARCADAS) {
    v <- or_ref[edades == a, "media"]
    points(a, v, pch = 19, col = AZUL)
    text(a, v, etq_or(v), pos = if (a < REF) 4 else 2, cex = cex_etq, offset = 0.5)
  }
}
layout(matrix(1:2, 2), heights = c(4.2, 1.6)); par(mar = c(4.5, 5, 4.5, 2), las = 1)
grafica_ref()
mtext(sprintf("2. Razón de odds respecto a una persona de %d años", REF), side = 3, line = 2.6, cex = 1.25, font = 2,
      adj = 0, at = par("usr")[1])
mtext("Mismo sexo, departamento, etnia y periodo. Banda: IC 95 %. En escala log la relación es una recta.",
      side = 3, line = 1.2, cex = 0.85, col = "grey30", adj = 0, at = par("usr")[1])
par(mar = c(0.5, 5, 0.5, 2)); plot.new()
lin <- c(sprintf("Cómo se lee: frente a una persona de %d años, una de 45 tiene %s veces los odds de morir; una de 65, %s; una de 85, %s.",
                 REF, f_(or_ref[edades == 45, 1], 1), f_(or_ref[edades == 65, 1], 0), f_(or_ref[edades == 85, 1], 0)),
         "A favor: traduce β₁ a comparaciones concretas entre edades, sin depender de un perfil (la razón de odds es la misma para",
         "cualquier sexo, departamento, etnia y periodo). La recta en escala log muestra el supuesto del modelo: efecto constante por década.",
         sprintf("En contra: habla de odds, no de probabilidad; la edad de referencia (%d) es una elección.", REF))
text(0, 0.95 - (seq_along(lin) - 1) * 0.2, lin, adj = c(0, 1), cex = 0.88)
layout(1)

# ---- 3. Razón de odds según los años de diferencia ---------------------------------------
D <- c(1, 5, 10, 20, 30, 40, 50)
or_D <- t(sapply(D, function(d) ic(exp(b1 * d / 10))))
layout(matrix(1:2, 2), heights = c(4.2, 1.6)); par(mar = c(4.5, 9, 4.5, 6), las = 1)
y <- rev(seq_along(D))
plot(NA, xlim = range(1, or_D), ylim = c(0.5, length(D) + 0.5), log = "x", yaxt = "n", xaxt = "n",
     xlab = "Razón de odds (escala log)", ylab = "")
mx <- c(1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000)
axis(1, at = mx, labels = formatC(mx, big.mark = " ", format = "d")); abline(v = mx, col = "grey92")
abline(v = 1, lty = 2, col = GRIS)
segments(or_D[, "inf"], y, or_D[, "sup"], y, lwd = 3, col = AZUL); points(or_D[, "media"], y, pch = 19, col = AZUL, cex = 1.2)
axis(2, at = y, labels = sprintf("%d año%s más", D, ifelse(D == 1, "", "s")), tick = FALSE)
mtext(sprintf("×%s", ifelse(or_D[, "media"] < 10, f_(or_D[, "media"], 2), f_(or_D[, "media"], 0))), side = 4, at = y,
      line = 0.5, adj = 0, cex = 0.9)
mtext("3. Cuánto se multiplican los odds de morir según la diferencia de edad", side = 3, line = 2.6, cex = 1.25, font = 2,
      adj = 0, at = 10^par("usr")[1])
mtext("e^(β₁·D/10) para una diferencia de D años, con IC 95 %. Mismo sexo, departamento, etnia y periodo.",
      side = 3, line = 1.2, cex = 0.85, col = "grey30", adj = 0, at = 10^par("usr")[1])
par(mar = c(0.5, 5, 0.5, 2)); plot.new()
lin <- c(sprintf("Cómo se lee: 1 año más multiplica los odds por %s; 10 años, por %s; 50 años, por unas %s.",
                 f_(or_D[1, 1], 3), f_(or_D[3, 1], 2), f_(or_D[7, 1], 0)),
         "A favor: muy fácil de leer; responde directamente \"¿cuánto aumenta el riesgo con la edad?\" para varias escalas.",
         "En contra: los intervalos son tan angostos que casi no se ven; es básicamente una tabla en forma de gráfica.")
text(0, 0.95 - (seq_along(lin) - 1) * 0.2, lin, adj = c(0, 1), cex = 0.88)
layout(1)

# ---- 4. Probabilidad estandarizada, escala logit y escala de probabilidad -----------------
P <- t(sapply(edades, function(a) ic(100 * p_est(a))))
layout(matrix(c(1, 2, 3, 3), 2, byrow = TRUE), heights = c(4.2, 1.6)); par(mar = c(4.5, 5, 4.5, 1.5), las = 1)
# a) escala logit: recta
pm <- c(0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 60)
plot(NA, xlim = range(edades), ylim = qlogis(range(P[, c("inf", "sup")]) / 100), yaxt = "n", xlab = "Edad (años)",
     ylab = "Probabilidad de morir (%, escala logit)")
axis(2, at = qlogis(pm / 100), labels = pm); abline(h = qlogis(pm / 100), v = seq(0, 100, 10), col = "grey92")
polygon(c(edades, rev(edades)), qlogis(c(P[, "inf"], rev(P[, "sup"])) / 100), col = adjustcolor(AZUL, 0.25), border = NA)
lines(edades, qlogis(P[, "media"] / 100), col = AZUL, lwd = 2.2)
mtext("4. Probabilidad de morir según la edad (estandarizada)", side = 3, line = 2.6, cex = 1.25, font = 2, adj = 0,
      at = par("usr")[1])
mtext("Promedio sobre la composición real de sexo, departamento, etnia y periodo. Izq.: escala logit; der.: escala de probabilidad.",
      side = 3, line = 1.2, cex = 0.85, col = "grey30", adj = 0, at = par("usr")[1])
# b) escala de probabilidad: curva
plot(NA, xlim = range(edades), ylim = c(0, max(P[, "sup"])), xlab = "Edad (años)", ylab = "Probabilidad de morir (%)")
abline(h = pretty(c(0, max(P))), v = seq(0, 100, 10), col = "grey92")
polygon(c(edades, rev(edades)), c(P[, "inf"], rev(P[, "sup"])), col = adjustcolor(AZUL, 0.25), border = NA)
lines(edades, P[, "media"], col = AZUL, lwd = 2.2)
for (a in c(40, 60, 80, 90)) { v <- P[edades == a, "media"]; points(a, v, pch = 19, col = AZUL)
  text(a, v, sprintf("%s %%", f_(v, if (v < 1) 2 else 1)), pos = 2, cex = 0.85) }
par(mar = c(0.5, 5, 0.5, 1.5)); plot.new()
lin <- c(sprintf("Cómo se lee: en escala logit la curva es una recta de pendiente β₁ (los odds se duplican cada %s años); en escala de probabilidad,",
                 f_(dobla[1], 1)),
         sprintf("el riesgo pasa de %s %% a los 40 años a %s %% a los 60 y %s %% a los 80.", f_(P[edades == 40, 1], 2),
                 f_(P[edades == 60, 1], 1), f_(P[edades == 80, 1], 1)),
         "A favor: la de la derecha es la más intuitiva para un lector general; la de la izquierda muestra que el modelo es lineal en log-odds.",
         "En contra: la probabilidad depende de la composición usada para estandarizar; en escala de probabilidad el IC casi no se ve.")
text(0, 0.95 - (seq_along(lin) - 1) * 0.2, lin, adj = c(0, 1), cex = 0.88)
layout(1)

# ---- 5. Efecto marginal: cambio en pp por 10 años más ------------------------------------
a0 <- seq(0, 90, by = 1)
ME <- t(sapply(a0, function(a) ic(100 * (p_est(a + 10) - p_est(a)))))
RR <- t(sapply(a0, function(a) ic(p_est(a + 10) / p_est(a))))
layout(matrix(c(1, 2, 3, 3), 2, byrow = TRUE), heights = c(4.2, 1.6)); par(mar = c(4.5, 5, 4.5, 1.5), las = 1)
plot(NA, xlim = range(a0), ylim = c(0, max(ME[, "sup"])), xlab = "Edad de partida (años)",
     ylab = "Aumento en la probabilidad (puntos porcentuales)")
abline(h = pretty(c(0, max(ME))), v = seq(0, 90, 10), col = "grey92")
polygon(c(a0, rev(a0)), c(ME[, "inf"], rev(ME[, "sup"])), col = adjustcolor(AZUL, 0.25), border = NA)
lines(a0, ME[, "media"], col = AZUL, lwd = 2.2)
for (a in c(30, 50, 70, 80)) { v <- ME[a0 == a, "media"]; points(a, v, pch = 19, col = AZUL)
  text(a, v, sprintf("+%s pp", f_(v, if (v < 1) 2 else 1)), pos = 2, cex = 0.85) }
mtext("5. Cuánto aumenta la probabilidad de morir con 10 años más, según la edad de partida", side = 3, line = 2.6,
      cex = 1.25, font = 2, adj = 0, at = par("usr")[1])
mtext("Estandarizado sobre la composición real de los casos. Izq.: diferencia en pp; der.: riesgo relativo. Banda: IC 95 %.",
      side = 3, line = 1.2, cex = 0.85, col = "grey30", adj = 0, at = par("usr")[1])
plot(NA, xlim = range(a0), ylim = c(1, max(RR[, "sup"])), xlab = "Edad de partida (años)",
     ylab = "Riesgo relativo p(edad + 10) / p(edad)")
abline(h = 1:3, v = seq(0, 90, 10), col = "grey92")
abline(h = r_dec[1], lty = 3, col = ROJO, lwd = 1.5)
text(20, r_dec[1], sprintf("razón de odds = %s", f_(r_dec[1], 2)), pos = 1, col = ROJO, cex = 0.85)
polygon(c(a0, rev(a0)), c(RR[, "inf"], rev(RR[, "sup"])), col = adjustcolor(AZUL, 0.25), border = NA)
lines(a0, RR[, "media"], col = AZUL, lwd = 2.2)
par(mar = c(0.5, 5, 0.5, 1.5)); plot.new()
lin <- c(sprintf("Cómo se lee: pasar de 30 a 40 años sube la probabilidad de morir %s pp; de 70 a 80, %s pp. El riesgo relativo es ≈ %s",
                 f_(ME[a0 == 30, 1], 2), f_(ME[a0 == 70, 1], 1), f_(r_dec[1], 2)),
         "(la razón de odds) en jóvenes y baja en los mayores, porque la probabilidad se acerca a su techo.",
         "A favor: muestra el efecto en la escala que importa para salud pública (puntos porcentuales) y deja ver que el mismo β₁",
         "implica efectos absolutos muy distintos según la edad. En contra: es más elaborada y depende de la estandarización.")
text(0, 0.95 - (seq_along(lin) - 1) * 0.2, lin, adj = c(0, 1), cex = 0.88)
layout(1)

# ---- 6. Comprobación: observado vs. predicho por edad ------------------------------------
datos$e <- pmin(floor(datos$edad), 100)
clave <- paste(datos$edad, datos$sexom, datos$departamento, datos$etnia, datos$post)
u <- unique(clave); g <- match(clave, u); pr <- match(u, clave)
G <- data.frame(edad = datos$edad[pr], e = datos$e[pr], sexom = datos$sexom[pr], departamento = datos$departamento[pr],
                etnia = datos$etnia[pr], post = datos$post[pr], n = tabulate(g, length(u)))
Xg <- cbind(1, G$edad / 10, G$sexom, outer(G$departamento, 2:L_dep, `==`) * 1, outer(G$etnia, 2:L_etn, `==`) * 1, G$post)
G$p <- rowMeans(plogis(Xg %*% t(B[1:200, ])))
obs <- aggregate(cbind(y, n = 1) ~ e, data = datos, FUN = sum)
pred <- aggregate(cbind(esp = p * n, n) ~ e, data = G, FUN = sum)
cal <- merge(obs, pred, by = "e"); cal <- cal[cal$y > 0 & cal$n.x >= 100, ]
lo <- function(k, n) qlogis(k / n)
layout(matrix(1:2, 2), heights = c(4.2, 1.6)); par(mar = c(4.5, 5, 4.5, 2), las = 1)
plot(cal$e, lo(cal$y, cal$n.x), pch = 19, cex = 0.6, col = "grey35", yaxt = "n", xlab = "Edad (años)",
     ylab = "Letalidad (%, escala logit)", ylim = range(lo(cal$y, cal$n.x), lo(cal$esp, cal$n.y)))
axis(2, at = qlogis(pm / 100), labels = pm); abline(h = qlogis(pm / 100), v = seq(0, 100, 10), col = "grey92")
lines(cal$e, lo(cal$esp, cal$n.y), col = ROJO, lwd = 2.2)
legend("topleft", bg = "white", pch = c(19, NA), lty = c(NA, 1), lwd = c(NA, 2.2), col = c("grey35", ROJO),
       legend = c("observada (cada año de edad)", "predicha por el modelo (mismos casos)"))
mtext("6. Comprobación: ¿el efecto de la edad es lineal en log-odds?", side = 3, line = 2.6, cex = 1.25, font = 2, adj = 0,
      at = par("usr")[1])
mtext("Letalidad observada vs. predicha por el modelo para los casos de cada año de edad (edades con ≥ 100 casos y al menos una muerte).",
      side = 3, line = 1.2, cex = 0.85, col = "grey30", adj = 0, at = par("usr")[1])
par(mar = c(0.5, 5, 0.5, 2)); plot.new()
lin <- c("Cómo se lee: si los puntos siguen la línea roja, el supuesto de un efecto constante por década es adecuado; donde se separan,",
         "el modelo sobre o subestima el riesgo a esa edad.",
         "A favor: valida la interpretación de β₁ y es la única propuesta que confronta el modelo con los datos.",
         "En contra: no es una interpretación del coeficiente sino un diagnóstico; iría mejor en un apéndice.")
text(0, 0.95 - (seq_along(lin) - 1) * 0.2, lin, adj = c(0, 1), cex = 0.88)
layout(1)
dev.off()
message("PDF guardado en salida/propuestas_edad.pdf")

# ---- Figuras para el artículo: propuesta 2 (una columna, sin título) -----------------------
# Dos versiones: referencia en 25 años y en 40 años; se marcan edades cada 20 años desde la referencia.
versiones_ref <- list(list(ref = 25, marcadas = c(0, 45, 65, 85, 100)),
                      list(ref = 40, marcadas = c(0, 20, 60, 80, 100)))
for (v in versiones_ref) {
  REF <- v$ref; MARCADAS <- v$marcadas
  or_ref <- t(sapply(edades, function(a) ic(exp(b1 * (a - REF) / 10))))
  for (f in c("pdf", "png")) {
    archivo <- sprintf(if (f == "pdf") "salida/edad_odds_ref%d.pdf" else "../../figures/edad_odds_ref%d.png", REF)
    if (f == "pdf") cairo_pdf(archivo, width = 3.5, height = 2.9, pointsize = 10, family = fuente)
    else png(archivo, width = 3.5, height = 2.9, units = "in", res = 300, pointsize = 10, type = "cairo", family = fuente)
    par(mar = c(3.2, 3.6, 0.6, 0.6), las = 1, mgp = c(2.1, 0.5, 0), tcl = -0.3, cex.axis = 0.85, cex.lab = 0.9)
    grafica_ref(cex_etq = 0.8, ylab = sprintf("Razón de odds (ref.: %d años)", REF))
    dev.off()
  }
  message("Figura guardada en ../../figures/edad_odds_ref", REF, ".png")
  print(round(or_ref[edades %in% MARCADAS, ], 3))
}
