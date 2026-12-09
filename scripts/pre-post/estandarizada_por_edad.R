# =============================================================================
# LETALIDAD ESTANDARIZADA PRE / POS-VACUNACIÓN POR RANGO DE EDAD (pre-post/estandarizada_por_edad.R)
#   Usa los draws del modelo pre/pos (salida/modelo_pre_post.rds, de modelo_pre_post.R).
#   Para cada rango de edad se toman TODOS los casos de ese rango (con su edad, sexo, departamento
#   y etnia reales) y se calcula su probabilidad media de morir con el modelo:
#     - como si todos se hubieran notificado en el periodo pre-vacunación (post = 0)
#     - como si todos se hubieran notificado en el periodo pos-vacunación (post = 1)
#   Así, dentro de cada rango solo cambia el periodo. Se reporta cada letalidad, la diferencia
#   (puntos porcentuales) y el riesgo relativo, con intervalos de credibilidad del 95 %.
#   Junto a cada barra va la letalidad cruda observada en ese rango y periodo.
#
#   Nota: el modelo no tiene interacción edad x periodo, así que la razón de odds exp(phi) es la
#   MISMA para todas las edades; lo que cambia con la edad es la diferencia en probabilidad y el
#   riesgo relativo (por la forma de la curva logística).
#
# Salida: salida/estandarizada_por_edad.pdf
# =============================================================================

carpeta_script <- function() {
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(arg) == 1) return(dirname(normalizePath(sub("^--file=", "", arg))))
  for (i in rev(seq_len(sys.nframe()))) { f <- sys.frame(i)$ofile; if (!is.null(f)) return(dirname(normalizePath(f))) }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(p) && grepl("estandarizada_por_edad", p)) return(dirname(normalizePath(p)))
  }
  for (d in c("pre-post", file.path("scripts", "pre-post")))
    if (file.exists(file.path(d, "estandarizada_por_edad.R"))) return(normalizePath(d))
  getwd()
}
setwd(carpeta_script())

DATOS_MODELO <- c("../datos_modelo.rds", "../salida/datos_modelo.rds")
MODELO_RDS   <- "salida/modelo_pre_post.rds"
REPORTE_PDF  <- "salida/estandarizada_por_edad.pdf"
CORTES_EDAD  <- c(seq(0, 90, by = 10), Inf)     # [0,10), [10,20), ..., [80,90), 90+
DRAWS        <- 1000
NIVEL_IC     <- 0.95
SEED         <- 2026
FUENTE       <- "Latin Modern Roman"

alfa <- (1 - NIVEL_IC) / 2
ic <- function(x) c(media = mean(x), inf = unname(quantile(x, alfa)), sup = unname(quantile(x, 1 - alfa)))
f_ <- function(x, d = 2) formatC(x, format = "f", digits = d)
miles <- function(x) formatC(x, big.mark = " ", format = "d")

# ---- 1. Modelo y datos -------------------------------------------------------
if (!file.exists(MODELO_RDS)) stop("No se encontró ", MODELO_RDS, ". Corre modelo_pre_post.R.")
modelo <- readRDS(MODELO_RDS)
set.seed(SEED)
B <- modelo$beta[sample(nrow(modelo$beta), min(DRAWS, nrow(modelo$beta))), , drop = FALSE]

dm <- readRDS(DATOS_MODELO[file.exists(DATOS_MODELO)][1])
datos <- data.frame(y = as.integer(dm$y), edad = as.numeric(dm$edad_anios), sexom = as.integer(dm$sexo == "m"),
                    post = as.integer(dm$fecha_de_notificacion >= modelo$FECHA_CORTE),
                    departamento = match(as.character(dm$departamento), modelo$niveles$departamento),
                    etnia = match(as.character(dm$etnia), modelo$niveles$etnia))
rm(dm); invisible(gc())
datos$departamento[is.na(datos$departamento)] <- 1L; datos$etnia[is.na(datos$etnia)] <- 1L
etiq <- paste0(head(CORTES_EDAD, -1), ifelse(is.finite(CORTES_EDAD[-1]), paste0("–", CORTES_EDAD[-1] - 1), "+"))
datos$rango <- cut(datos$edad, CORTES_EDAD, right = FALSE, labels = etiq)
L_dep <- length(modelo$niveles$departamento); L_etn <- length(modelo$niveles$etnia)

# ---- 2. Letalidad estandarizada por rango --------------------------------------
# Los casos de cada rango se agrupan por (edad, sexo, departamento, etnia): el resultado es el mismo
# que caso por caso, con muchas menos filas.
res <- lapply(levels(datos$rango), function(r) {
  d <- datos[datos$rango == r, ]
  clave <- paste(d$edad, d$sexom, d$departamento, d$etnia)
  u <- unique(clave); g <- match(clave, u); pr <- match(u, clave)
  n <- tabulate(g, length(u))
  X <- cbind(1, d$edad[pr] / 10, d$sexom[pr],
             outer(d$departamento[pr], 2:L_dep, `==`) * 1, outer(d$etnia[pr], 2:L_etn, `==`) * 1, 0)
  E0 <- X %*% t(B)                                           # grupos x draws, todos en pre
  p_pre <- colSums(plogis(E0) * n) / sum(n)
  p_pos <- colSums(plogis(sweep(E0, 2, B[, "post"], "+")) * n) / sum(n)
  list(pre = 100 * ic(p_pre), pos = 100 * ic(p_pos), dif = 100 * ic(p_pos - p_pre), rr = ic(p_pos / p_pre),
       n_pre = sum(d$post == 0), n_pos = sum(d$post == 1),
       cruda_pre = 100 * mean(d$y[d$post == 0]), cruda_pos = 100 * mean(d$y[d$post == 1]))
})
names(res) <- levels(datos$rango)
tab <- do.call(rbind, lapply(names(res), function(r) { x <- res[[r]]
  data.frame(rango = r, casos_pre = x$n_pre, casos_pos = x$n_pos,
             pre = x$pre[1], pre_inf = x$pre[2], pre_sup = x$pre[3],
             pos = x$pos[1], pos_inf = x$pos[2], pos_sup = x$pos[3],
             dif_pp = x$dif[1], dif_inf = x$dif[2], dif_sup = x$dif[3],
             rr = x$rr[1], rr_inf = x$rr[2], rr_sup = x$rr[3],
             cruda_pre = x$cruda_pre, cruda_pos = x$cruda_pos) }))
or_phi <- ic(exp(B[, "post"]))
print(format(tab, digits = 4), row.names = FALSE)
cat(sprintf("\nexp(phi) = %.3f [%.3f, %.3f], igual para todas las edades\n", or_phi[1], or_phi[2], or_phi[3]))

# ---- 3. PDF ------------------------------------------------------------------
fuente <- if (nzchar(Sys.which("fc-list")) && length(system2("fc-list", shQuote(FUENTE), stdout = TRUE)) > 0) FUENTE else "serif"
cairo_pdf(REPORTE_PDF, width = 11, height = 8.5, family = fuente, onefile = TRUE)
col_pre <- "#7F7F7F"; col_pos <- "#55A868"
fmt_pct <- function(x) ifelse(x < 0.1, f_(x, 3), f_(x, 2))

# Página 1: un panel por rango (escala propia en cada uno)
par(mfrow = c(2, 5), mar = c(2.5, 3.8, 3.2, 0.8), oma = c(2.5, 1.5, 4, 0), las = 1, mgp = c(2.6, 0.6, 0))
for (i in seq_len(nrow(tab))) {
  r <- tab[i, ]
  top <- max(r$pre_sup, r$pos_sup, r$cruda_pre, r$cruda_pos) * 1.22
  bp <- barplot(c(r$pre, r$pos), names.arg = c("Pre", "Pos"), col = c(col_pre, col_pos), border = NA,
                ylim = c(0, top), main = paste(r$rango, "años"), cex.main = 1.25, cex.names = 1.05, cex.axis = 0.85)
  arrows(bp, c(r$pre_inf, r$pos_inf), bp, c(r$pre_sup, r$pos_sup), angle = 90, code = 3, length = 0.05, lwd = 1.5)
  points(bp, c(r$cruda_pre, r$cruda_pos), pch = 4, cex = 1.3, lwd = 2)
  text(bp, c(r$pre, r$pos) / 2, paste(fmt_pct(c(r$pre, r$pos)), "%"), col = "white", font = 2, cex = 0.95)
  mtext(sprintf("RR %s", f_(r$rr, 2)), side = 3, line = 0.1, cex = 0.75, col = "grey25")
}
mtext("Letalidad estandarizada pre y pos-vacunación por rango de edad (%)", outer = TRUE, line = 2, cex = 1.4, font = 2)
mtext("Barras: modelo (mismos casos del rango, solo cambia el periodo), con IC 95 %.  ×: letalidad cruda observada.  RR: riesgo relativo pos / pre.",
      outer = TRUE, line = 0.5, cex = 0.85, col = "grey30")
mtext("Probabilidad de morir (%)", side = 2, outer = TRUE, las = 0, line = 0, cex = 0.9)

# Página 2: reducción en la probabilidad de morir por rango de edad (pre − pos, barras hacia arriba)
par(mfrow = c(1, 1), mar = c(5, 5.5, 5, 2), oma = c(0, 0, 0, 0), las = 1, mgp = c(3.5, 0.7, 0))
red <- -tab$dif_pp; red_inf <- -tab$dif_sup; red_sup <- -tab$dif_inf      # pre − pos
ylim <- c(0, max(red_sup) * 1.12)
bp <- barplot(red, names.arg = paste(tab$rango, "años"), col = "#55A868", border = NA, ylim = ylim,
              ylab = "Pre − pos (puntos porcentuales)", xlab = "Rango de edad",
              main = "Reducción en la probabilidad de morir del periodo pre al pos-vacunación", cex.names = 0.9)
abline(h = seq(0, ylim[2], by = 1), col = "grey92")
barplot(red, col = "#55A868", border = NA, add = TRUE, axes = FALSE)
abline(h = 0, lwd = 1.5)
arrows(bp, red_inf, bp, red_sup, angle = 90, code = 3, length = 0.05, lwd = 1.8)
etq_red <- sprintf("%s pp", mapply(f_, red, ifelse(red < 0.1, 3, 2)))
text(bp, red_sup, etq_red, pos = 3, offset = 0.4, font = 2, cex = 0.9)
mtext("Mismos casos de cada rango (edad, sexo, departamento y etnia reales); solo cambia el periodo. Barras: media del posterior e IC 95 %.",
      side = 3, line = 0.4, cex = 0.85, col = "grey30")

# Página 3: diferencia y riesgo relativo
par(mfrow = c(1, 2), mar = c(5, 5.5, 4, 1.5), oma = c(0, 0, 2.5, 0), las = 1, mgp = c(3, 0.7, 0))
x <- seq_len(nrow(tab))
plot(x, tab$dif_pp, ylim = range(tab$dif_inf, tab$dif_sup, 0), xaxt = "n", pch = 19, col = "#1F4E9A",
     xlab = "Rango de edad (años)", ylab = "Pos − pre (puntos porcentuales)", main = "Diferencia absoluta")
abline(h = 0, lty = 2, col = "grey40"); grid(nx = NA, ny = NULL, col = "grey92", lty = 1)
arrows(x, tab$dif_inf, x, tab$dif_sup, angle = 90, code = 3, length = 0.04, lwd = 2, col = "#1F4E9A")
axis(1, at = x, labels = tab$rango, cex.axis = 0.8, gap.axis = 0)
rr_cruda <- tab$cruda_pos / tab$cruda_pre
plot(x, tab$rr, ylim = range(tab$rr_inf, tab$rr_sup, or_phi[2:3], 1, rr_cruda), xaxt = "n", pch = 19, col = "#1F4E9A",
     xlab = "Rango de edad (años)", ylab = "Riesgo relativo pos / pre", main = "Riesgo relativo")
abline(h = 1, lty = 2, col = "grey40"); grid(nx = NA, ny = NULL, col = "grey92", lty = 1)
rect(0, or_phi[2], nrow(tab) + 1, or_phi[3], col = adjustcolor("#D62728", 0.15), border = NA)
abline(h = or_phi[1], col = "#D62728", lty = 3, lwd = 2)
arrows(x, tab$rr_inf, x, tab$rr_sup, angle = 90, code = 3, length = 0.04, lwd = 2, col = "#1F4E9A")
points(x, tab$rr, pch = 19, col = "#1F4E9A")
points(x, rr_cruda, pch = 4, cex = 1.3, lwd = 2)
axis(1, at = x, labels = tab$rango, cex.axis = 0.8, gap.axis = 0)
legend("topleft", bg = "white", lty = c(NA, NA, 3), pch = c(19, 4, NA), lwd = c(NA, 2, 2),
       col = c("#1F4E9A", "black", "#D62728"),
       legend = c("modelo: riesgo relativo (IC 95 %)", "cruda: letalidad pos / pre observada",
                  sprintf("razón de odds exp(φ) = %s", f_(or_phi[1], 3))))
mtext("Efecto del periodo pos-vacunación según la edad", outer = TRUE, line = 0.5, cex = 1.4, font = 2)

# Página 4: tabla
par(mfrow = c(1, 1), mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0)); plot.new()
text(0.5, 0.95, "Letalidad estandarizada por rango de edad (media e IC 95 %)", cex = 1.4, font = 2)
cab <- sprintf("%-7s %10s %10s  %-22s %-22s %-24s %-20s %8s %8s", "Edad", "casos pre", "casos pos",
               "pre (%)", "pos (%)", "pos − pre (pp)", "riesgo relativo", "cruda pre", "cruda pos")
fil <- with(tab, sprintf("%-7s %10s %10s  %-22s %-22s %-24s %-20s %8s %8s", rango, miles(casos_pre), miles(casos_pos),
  sprintf("%s [%s, %s]", fmt_pct(pre), fmt_pct(pre_inf), fmt_pct(pre_sup)),
  sprintf("%s [%s, %s]", fmt_pct(pos), fmt_pct(pos_inf), fmt_pct(pos_sup)),
  sprintf("%s [%s, %s]", f_(dif_pp, 3), f_(dif_inf, 3), f_(dif_sup, 3)),
  sprintf("%s [%s, %s]", f_(rr, 3), f_(rr_inf, 3), f_(rr_sup, 3)), fmt_pct(cruda_pre), fmt_pct(cruda_pos)))
lin <- c(cab, strrep("-", nchar(cab)), fil, "",
  sprintf("La razón de odds pos / pre es la misma en todas las edades: exp(φ) = %s [%s, %s] (el modelo no tiene interacción",
          f_(or_phi[1], 3), f_(or_phi[2], 3), f_(or_phi[3], 3)),
  "edad × periodo). El riesgo relativo es casi igual a ella cuando la letalidad es baja y se acerca a 1 cuando es alta;",
  "la diferencia absoluta crece con la edad porque se parte de probabilidades más altas.",
  "Las letalidades crudas mezclan otros cambios en la composición de los casos (sexo, departamento, etnia).",
  "Ojo: el cociente crudo pos / pre cambia mucho más con la edad que el del modelo (≈ 0.62 en 70–79 años, ≈ 1 en 20–39):",
  "la reducción real parece concentrarse en los mayores. El modelo no puede mostrarlo sin una interacción edad × periodo.")
text(0.02, 0.88 - (seq_along(lin) - 1) * 0.04, lin, adj = c(0, 1), family = "mono", cex = 0.68)
dev.off()
message("PDF guardado en ", REPORTE_PDF)

# ---- 4. PNG a dos columnas para el artículo (figure*) ---------------------------
# Cambio en la probabilidad de morir (pos − pre, negativo = reducción), sin título (va en el caption).
PNG_2COL <- "../../figures/reduccion_letalidad_edad_2col.png"
png(PNG_2COL, width = 7.16, height = 3.0, units = "in", res = 300, pointsize = 10, type = "cairo", family = fuente)
par(mar = c(0.6, 3.6, 3.7, 0.4), las = 1, mgp = c(2.4, 0.5, 0), tcl = -0.3)
dif <- tab$dif_pp
ylim <- c(min(tab$dif_inf) * 1.12, 0)
bp <- barplot(dif, col = "#55A868", border = NA, ylim = ylim, axes = FALSE, names.arg = FALSE)
abline(h = seq(-8, 0, by = 1), col = "grey92")
barplot(dif, col = "#55A868", border = NA, add = TRUE, axes = FALSE, names.arg = FALSE)
axis(2, at = seq(-8, 0, by = 2), labels = sub("^-", "\u2212", seq(-8, 0, by = 2)), cex.axis = 0.85)
axis(3, at = bp, labels = tab$rango, tick = FALSE, cex.axis = 0.9, line = 0.2, gap.axis = 0)
# Número de casos de cada rango: se usan TODOS (pre + pos), no una muestra
mtext(sprintf("n = %s", formatC(tab$casos_pre + tab$casos_pos, big.mark = "\u2009", format = "d")),
      side = 3, at = bp, line = 0.15, cex = 0.62, col = "grey30")
mtext("Rango de edad (años)", side = 3, line = 2.3, cex = 0.9)
abline(h = 0, lwd = 1.2)
arrows(bp, tab$dif_inf, bp, tab$dif_sup, angle = 90, code = 3, length = 0.035, lwd = 1.3)
etq_dif <- sub("^-", "\u2212", sprintf("%s pp", mapply(f_, dif, ifelse(abs(dif) < 0.1, 3, 2))))
text(bp, tab$dif_inf, etq_dif, pos = 1, offset = 0.3, font = 2, cex = 0.8)
mtext("Pos − pre (puntos porcentuales)", side = 2, line = 2.5, las = 0, cex = 0.9)
dev.off()
message("PNG guardado en ", PNG_2COL)

# ---- 5. Misma figura como gráfico de dispersión (punto + IC 95 %) ------------------
PNG_DISP <- "../../figures/reduccion_letalidad_edad_2col_dispersion.png"
disp <- function() {
  par(mar = c(0.6, 3.6, 3.7, 0.4), las = 1, mgp = c(2.4, 0.5, 0), tcl = -0.3)
  x <- seq_len(nrow(tab)); dif <- tab$dif_pp
  plot(NA, xlim = c(0.5, nrow(tab) + 0.5), ylim = c(min(tab$dif_inf) * 1.12, 0.2), xaxs = "i", axes = FALSE,
       xlab = "", ylab = "")
  abline(h = seq(-8, 0, by = 1), col = "grey92"); abline(v = x, col = "grey95")
  abline(h = 0, lwd = 1.2)
  axis(2, at = seq(-8, 0, by = 2), labels = sub("^-", "−", seq(-8, 0, by = 2)), cex.axis = 0.85)
  axis(3, at = x, labels = tab$rango, tick = FALSE, cex.axis = 0.9, line = 0.2, gap.axis = 0)
  mtext(sprintf("n = %s", formatC(tab$casos_pre + tab$casos_pos, big.mark = " ", format = "d")),
        side = 3, at = x, line = 0.15, cex = 0.62, col = "grey30")
  mtext("Rango de edad (años)", side = 3, line = 2.3, cex = 0.9)
  lines(x, dif, col = adjustcolor("#2E7D4F", 0.5), lwd = 1.2, lty = 2)
  arrows(x, tab$dif_inf, x, tab$dif_sup, angle = 90, code = 3, length = 0.035, lwd = 1.3, col = "#2E7D4F")
  points(x, dif, pch = 19, col = "#2E7D4F", cex = 1.1)
  etq <- sub("^-", "−", sprintf("%s pp", mapply(f_, dif, ifelse(abs(dif) < 0.1, 3, 2))))
  text(x, dif, etq, pos = ifelse(x <= 5, 1, ifelse(x == max(x), 2, 4)), offset = 0.5, font = 2, cex = 0.78)
  mtext("Pos − pre (puntos porcentuales)", side = 2, line = 2.5, las = 0, cex = 0.9)
  box(bty = "l")
}
png(PNG_DISP, width = 7.16, height = 3.0, units = "in", res = 300, pointsize = 10, type = "cairo", family = fuente)
disp(); dev.off()
message("PNG guardado en ", PNG_DISP)
