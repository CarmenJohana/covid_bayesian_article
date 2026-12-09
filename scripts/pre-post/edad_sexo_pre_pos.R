# =============================================================================================
#  Probabilidad de morir según la edad, el sexo y el periodo (pre / pos-vacunación) en UNA gráfica.
#  Perfil de referencia: Bogotá, etnia "otro". Media del posterior e IC 95 %.
#  Salida: ../../figures/edad_sexo_pre_pos.png (una columna) y salida/edad_sexo_pre_pos.pdf
# =============================================================================================
FUENTE <- "Latin Modern Roman"
fuente <- if (nzchar(Sys.which("fc-list")) && length(system2("fc-list", shQuote(FUENTE), stdout = TRUE)) > 0) FUENTE else "serif"

B <- readRDS("salida/modelo_pre_post.rds")$beta
edades <- 0:100

# Matriz draws x edades de probabilidades (%) para un sexo y periodo
curva <- function(m, post) {
  eta <- outer(B[, "(Intercept)"] + B[, "sexom"] * m + B[, "post"] * post, rep(1, length(edades))) +
         outer(B[, "edad_10"], edades / 10)
  P <- 100 * plogis(eta)
  rbind(media = colMeans(P), inf = apply(P, 2, quantile, 0.025), sup = apply(P, 2, quantile, 0.975))
}
series <- list(
  list(nom = "Hombre, pre",  m = 1, post = 0, col = "#2B5C9E", lty = 1),
  list(nom = "Hombre, pos",  m = 1, post = 1, col = "#2B5C9E", lty = 2),
  list(nom = "Mujer, pre",   m = 0, post = 0, col = "#C0392B", lty = 1),
  list(nom = "Mujer, pos",   m = 0, post = 1, col = "#C0392B", lty = 2))
for (i in seq_along(series)) series[[i]]$c <- curva(series[[i]]$m, series[[i]]$post)

grafica <- function() {
  par(mar = c(3.2, 3.4, 0.6, 2.2), las = 1, mgp = c(2.1, 0.5, 0), tcl = -0.3, cex.axis = 0.85, cex.lab = 0.9)
  plot(NA, xlim = c(0, 100), ylim = c(0, 65), xaxs = "i", yaxs = "i", xlab = "Edad (años)",
       ylab = "Probabilidad de morir (%)", axes = FALSE)
  abline(h = seq(0, 60, 10), v = seq(0, 100, 10), col = "grey92")
  axis(1, at = seq(0, 100, 20)); axis(2, at = seq(0, 60, 10))
  for (s in series) {
    polygon(c(edades, rev(edades)), c(s$c["inf", ], rev(s$c["sup", ])), col = adjustcolor(s$col, 0.25), border = NA)
    lines(edades, s$c["media", ], col = s$col, lty = s$lty, lwd = 1.8)
  }
  # Valores a los 100 años, en el margen derecho
  for (s in series) text(100, s$c["media", 101], sprintf("%.1f", s$c["media", 101]), pos = 4, offset = 0.25,
                         cex = 0.7, col = s$col, xpd = NA)
  legend("topleft", legend = sapply(series, `[[`, "nom"), col = sapply(series, `[[`, "col"),
         lty = sapply(series, `[[`, "lty"), lwd = 1.8, bty = "n", cex = 0.78, seg.len = 2.2,
         inset = c(0.01, 0.01))
  box()
}

cairo_pdf("salida/edad_sexo_pre_pos.pdf", width = 3.5, height = 3.0, pointsize = 10, family = fuente); grafica(); dev.off()
png("../../figures/edad_sexo_pre_pos.png", width = 3.5, height = 3.0, units = "in", res = 300, pointsize = 10,
    type = "cairo", family = fuente); grafica(); dev.off()
message("Figura guardada en ../../figures/edad_sexo_pre_pos.png")

# =============================================================================================
#  Versión SIN distinguir periodo: en cada draw se promedian las probabilidades pre y pos con el
#  peso real de cada periodo (proporción de casos notificados en cada uno).
#  Salida: ../../figures/edad_sexo.png (una columna) y salida/edad_sexo.pdf
# =============================================================================================
mod <- readRDS("salida/modelo_pre_post.rds")
fechas <- readRDS("../datos_modelo.rds")$fecha_de_notificacion
w_pos <- mean(fechas >= mod$FECHA_CORTE); rm(fechas); invisible(gc())
curva_sp <- function(m) {
  eta <- outer(B[, "(Intercept)"] + B[, "sexom"] * m, rep(1, length(edades))) + outer(B[, "edad_10"], edades / 10)
  P <- 100 * ((1 - w_pos) * plogis(eta) + w_pos * plogis(eta + B[, "post"]))
  rbind(media = colMeans(P), inf = apply(P, 2, quantile, 0.025), sup = apply(P, 2, quantile, 0.975))
}
series2 <- list(list(nom = "Hombre", c = curva_sp(1), col = "#2B5C9E"),
                list(nom = "Mujer",  c = curva_sp(0), col = "#C0392B"))
grafica_sp <- function() {
  par(mar = c(3.2, 3.4, 0.6, 2.2), las = 1, mgp = c(2.1, 0.5, 0), tcl = -0.3, cex.axis = 0.85, cex.lab = 0.9)
  plot(NA, xlim = c(0, 100), ylim = c(0, 60), xaxs = "i", yaxs = "i", xlab = "Edad (años)",
       ylab = "Probabilidad de morir (%)", axes = FALSE)
  abline(h = seq(0, 60, 10), v = seq(0, 100, 10), col = "grey92")
  axis(1, at = seq(0, 100, 20)); axis(2, at = seq(0, 60, 10))
  for (s in series2) {
    polygon(c(edades, rev(edades)), c(s$c["inf", ], rev(s$c["sup", ])), col = adjustcolor(s$col, 0.25), border = NA)
    lines(edades, s$c["media", ], col = s$col, lwd = 1.8)
    text(100, s$c["media", 101], sprintf("%.1f", s$c["media", 101]), pos = 4, offset = 0.25, cex = 0.7, col = s$col, xpd = NA)
    for (e in c(60, 80)) {
      y <- s$c["media", edades == e]; points(e, y, pch = 19, cex = 0.6, col = s$col)
      text(e, y, sprintf("%.1f", y), pos = if (s$nom == "Hombre") 2 else 4, offset = 0.35, cex = 0.7, col = s$col)
    }
  }
  legend("topleft", legend = sapply(series2, `[[`, "nom"), col = sapply(series2, `[[`, "col"),
         lwd = 1.8, bty = "n", cex = 0.8, seg.len = 2.2, inset = c(0.01, 0.01))
  box()
}
cairo_pdf("salida/edad_sexo.pdf", width = 3.5, height = 3.0, pointsize = 10, family = fuente); grafica_sp(); dev.off()
png("../../figures/edad_sexo.png", width = 3.5, height = 3.0, units = "in", res = 300, pointsize = 10,
    type = "cairo", family = fuente); grafica_sp(); dev.off()
message(sprintf("Figura guardada en ../../figures/edad_sexo.png (peso pos = %.3f)", w_pos))

# =============================================================================================
#  Misma comparación en ODDS de morir, p / (1 - p), en escala log (sin distinguir periodo).
#  Salida: ../../figures/edad_sexo_odds.png (una columna) y salida/edad_sexo_odds.pdf
# =============================================================================================
odds_sp <- function(m) {
  eta <- outer(B[, "(Intercept)"] + B[, "sexom"] * m, rep(1, length(edades))) + outer(B[, "edad_10"], edades / 10)
  P <- (1 - w_pos) * plogis(eta) + w_pos * plogis(eta + B[, "post"])
  O <- P / (1 - P)
  rbind(media = colMeans(O), inf = apply(O, 2, quantile, 0.025), sup = apply(O, 2, quantile, 0.975))
}
series3 <- list(list(nom = "Hombre", c = odds_sp(1), col = "#2B5C9E"),
                list(nom = "Mujer",  c = odds_sp(0), col = "#C0392B"))
or_hm <- series3[[1]]$c["media", ] / series3[[2]]$c["media", ]
grafica_odds <- function() {
  par(mar = c(3.6, 3.6, 0.6, 2.2), las = 1, mgp = c(2.4, 0.5, 0), tcl = -0.3, cex.axis = 0.85, cex.lab = 0.9)
  plot(NA, xlim = c(0, 100), ylim = c(1e-4, 2), log = "y", xaxs = "i", xlab = "Edad (años)",
       ylab = "Odds de morir (escala log)", axes = FALSE)
  marcas <- 10^(-4:0)
  abline(h = marcas, v = seq(0, 100, 10), col = "grey92")
  axis(1, at = seq(0, 100, 20))
  axis(2, at = marcas, labels = c("0.0001", "0.001", "0.01", "0.1", "1"))
  for (s in series3) {
    polygon(c(edades, rev(edades)), c(s$c["inf", ], rev(s$c["sup", ])), col = adjustcolor(s$col, 0.25), border = NA)
    lines(edades, s$c["media", ], col = s$col, lwd = 1.8)
    text(100, s$c["media", 101], sprintf("%.2f", s$c["media", 101]), pos = 4, offset = 0.25, cex = 0.7, col = s$col, xpd = NA)
  }
  # Flecha de la razón de odds hombre / mujer a los 50 años
  e <- 50; k <- edades == e
  arrows(e, series3[[2]]$c["media", k], e, series3[[1]]$c["media", k], length = 0.04, code = 3, lwd = 1, col = "grey20")
  text(e, sqrt(series3[[1]]$c["media", k] * series3[[2]]$c["media", k]),
       sprintf("×%.2f", or_hm[k]), pos = 4, offset = 0.3, cex = 0.75, col = "grey20")
  legend("topleft", legend = sapply(series3, `[[`, "nom"), col = sapply(series3, `[[`, "col"),
         lwd = 1.8, bty = "n", cex = 0.8, seg.len = 2.2, inset = c(0.01, 0.01))
  box()
}
cairo_pdf("salida/edad_sexo_odds.pdf", width = 3.5, height = 3.0, pointsize = 10, family = fuente); grafica_odds(); dev.off()
png("../../figures/edad_sexo_odds.png", width = 3.5, height = 3.0, units = "in", res = 300, pointsize = 10,
    type = "cairo", family = fuente); grafica_odds(); dev.off()
message("Figura guardada en ../../figures/edad_sexo_odds.png")
print(round(rbind(hombre = series3[[1]]$c["media", edades %in% c(20, 40, 60, 80, 100)],
                  mujer  = series3[[2]]$c["media", edades %in% c(20, 40, 60, 80, 100)],
                  OR_h_m = or_hm[edades %in% c(20, 40, 60, 80, 100)]), 4))
