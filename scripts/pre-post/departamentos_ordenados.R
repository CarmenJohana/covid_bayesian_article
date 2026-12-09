# =============================================================================
# DEPARTAMENTOS ORDENADOS (pre-post/departamentos_ordenados.R)
#   Coeficientes de departamento (gamma) del modelo pre/pos, ordenados de mayor a menor:
#     - tabla (misma que la del artículo, con la misma fuente de datos) en LaTeX
#     - gráfica de razones de odds (media e IC 95 %) con todos los departamentos (Bogotá = referencia)
#   Usa salida/modelo_pre_post.rds (de modelo_pre_post.R).
#
# Salida: salida/departamentos_ordenados.pdf     tabla + gráfica (compilado con pdflatex)
#         salida/departamentos_odds.pdf          gráfica sola
#         ../../figures/departamentos_odds.png   gráfica para el artículo (una columna)
#         salida/ y ../../figures/departamentos_odds_ponderado.*: igual, con la línea del promedio ponderado
# =============================================================================
carpeta_script <- function() {
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(arg) == 1) return(dirname(normalizePath(sub("^--file=", "", arg))))
  for (d in c("pre-post", file.path("scripts", "pre-post")))
    if (file.exists(file.path(d, "departamentos_ordenados.R"))) return(normalizePath(d))
  getwd()
}
setwd(carpeta_script())
FUENTE <- "Latin Modern Roman"
fuente <- if (nzchar(Sys.which("fc-list")) && length(system2("fc-list", shQuote(FUENTE), stdout = TRUE)) > 0) FUENTE else "serif"

nombres <- c(bogota = "Bogotá", antioquia = "Antioquia", valle = "Valle", atlantico = "Atlántico",
             cundinamarca = "Cundinamarca", santander = "Santander", bolivar = "Bolívar", boyaca = "Boyacá",
             tolima = "Tolima", "norte santander" = "Norte de Santander", cordoba = "Córdoba", caldas = "Caldas",
             magdalena = "Magdalena", risaralda = "Risaralda", cesar = "Cesar", narino = "Nariño", meta = "Meta",
             huila = "Huila", cauca = "Cauca", quindio = "Quindío", sucre = "Sucre", guajira = "La Guajira",
             casanare = "Casanare", caqueta = "Caquetá", putumayo = "Putumayo", choco = "Chocó", arauca = "Arauca",
             "san andres" = "San Andrés", amazonas = "Amazonas", guaviare = "Guaviare", vichada = "Vichada",
             guainia = "Guainía", vaupes = "Vaupés")

# ---- Coeficientes, ordenados de mayor a menor ------------------------------------
beta <- readRDS("salida/modelo_pre_post.rds")$beta
cols <- grep("^departamento: ", colnames(beta), value = TRUE)
tab <- data.frame(departamento = nombres[sub("departamento: ", "", cols)],
                  media = colMeans(beta[, cols]),
                  inf = apply(beta[, cols], 2, quantile, 0.025),
                  sup = apply(beta[, cols], 2, quantile, 0.975), row.names = NULL)
stopifnot(!anyNA(tab$departamento))
tab <- tab[order(tab$media, decreasing = TRUE), ]

# ---- Tabla LaTeX (mismo formato que la del artículo) ------------------------------
f_ <- function(x, d = 3) formatC(x, format = "f", digits = d)
filas <- sprintf("%d & %s & $%s$ & $[%s,\\ %s]$ & %s $[%s,\\ %s]$ \\\\", seq_len(nrow(tab)), tab$departamento,
                 f_(tab$media), f_(tab$inf), f_(tab$sup),
                 f_(exp(tab$media), 2), f_(exp(tab$inf), 2), f_(exp(tab$sup), 2))
writeLines(filas, "salida/departamentos_filas.tex")     # para pegar en el artículo si se quiere

# ---- Promedio de las razones de odds de los departamentos --------------------------
# Se promedia en cada draw del posterior, así que se obtiene media e IC 95 % del promedio.
# Aritmético: media de los e^gamma. Geométrico: e^(media de los gamma). Bogotá entra con gamma = 0.
# Sin ponderar, cada departamento pesa lo mismo; ponderado, cada uno pesa según su número de casos
# (todos los casos del dataset del modelo), así que describe el caso típico y no el departamento típico.
G <- beta[, cols]
casos <- table(readRDS("../datos_modelo.rds")$departamento)
w <- as.numeric(casos[sub("departamento: ", "", cols)]); w_bog <- as.numeric(casos["bogota"])
stopifnot(!anyNA(w), !is.na(w_bog))
resumen <- function(x) c(mean(x), quantile(x, c(0.025, 0.975)))
prom_arit <- function(G, w) drop(exp(G) %*% w) / sum(w)          # un valor por draw
prom_geom <- function(G, w) exp(drop(G %*% w) / sum(w))
G33 <- cbind(0, G); w33 <- c(w_bog, w); u <- rep(1, ncol(G))
promedios <- rbind(
  "Aritmético, sin Bogotá (32)" = resumen(prom_arit(G, u)),
  "Aritmético, con Bogotá (33)" = resumen(prom_arit(G33, c(1, u))),
  "Geométrico, sin Bogotá (32)" = resumen(prom_geom(G, u)),
  "Geométrico, con Bogotá (33)" = resumen(prom_geom(G33, c(1, u))),
  "Aritmético ponderado, sin Bogotá (32)" = resumen(prom_arit(G, w)),
  "Aritmético ponderado, con Bogotá (33)" = resumen(prom_arit(G33, w33)),
  "Geométrico ponderado, sin Bogotá (32)" = resumen(prom_geom(G, w)),
  "Geométrico ponderado, con Bogotá (33)" = resumen(prom_geom(G33, w33)))
print(round(promedios, 3))
filas_prom <- sprintf("%s & %s & $[%s,\\ %s]$ \\\\", rownames(promedios), f_(promedios[, 1]), f_(promedios[, 2]),
                      f_(promedios[, 3]))

# ---- Gráfica de razones de odds (media e IC 95 %) --------------------------------
# Bogotá se añade como referencia (razón de odds = 1) para que estén los 33 departamentos
graf <- rbind(tab, data.frame(departamento = "Bogotá (ref.)", media = 0, inf = 0, sup = 0))
graf <- graf[order(graf$media, decreasing = TRUE), ]
graf[c("or", "or_inf", "or_sup")] <- exp(graf[c("media", "inf", "sup")])
clave <- names(nombres)[match(sub(" (ref.)", "", graf$departamento, fixed = TRUE), nombres)]
graf$casos <- as.numeric(casos[clave]); stopifnot(!anyNA(graf$casos))
grafica_odds <- function(promedio, con_casos = FALSE) {   # promedio: posición de la línea punteada azul
  n <- nrow(graf); y <- rev(seq_len(n))                  # el mayor arriba
  ref <- graf$departamento == "Bogotá (ref.)"
  col <- ifelse(ref, "black", ifelse(graf$or_inf > 1, "#4C72B0", ifelse(graf$or_sup < 1, "#C44E52", "grey55")))
  par(mar = c(3.2, if (con_casos) 10.3 else 8.2, 1.2, 2.4), las = 1, mgp = c(2, 0.5, 0), tcl = -0.3)
  marcas <- c(0.5, 0.75, 1, 1.5, 2, 2.5)
  plot(NA, xlim = range(graf$or_inf, graf$or_sup), ylim = c(0.5, n + 0.5), log = "x", yaxs = "i", yaxt = "n",
       xaxt = "n", xlab = expression("Razón de odds " * e^gamma * " (escala log)"), ylab = "",
       cex.lab = 0.85)
  axis(1, at = marcas, labels = marcas, cex.axis = 0.8, gap.axis = 0.25)
  abline(v = marcas, col = "grey92"); abline(h = y, col = "grey96")
  abline(v = 1, lty = 2, col = "grey30")
  abline(v = promedio, lty = 3, col = "#4C72B0", lwd = 1.2)
  segments(graf$or_inf, y, graf$or_sup, y, lwd = 1.6, col = col)
  points(graf$or, y, pch = ifelse(ref, 23, 19), cex = 0.75, col = col, bg = "white")
  for (i in seq_len(n)) axis(2, at = y[i], labels = graf$departamento[i], tick = FALSE, cex.axis = 0.72,
                             line = -0.6, font = if (ref[i]) 3 else 1)
  mtext(sprintf("%.2f", graf$or), side = 4, at = y, line = 0.3, cex = 0.6, adj = 0)
  if (con_casos) {                                        # número de casos a la izquierda del nombre
    mtext(formatC(graf$casos, big.mark = "\u2009", format = "d"), side = 2, at = y, line = 7.0, cex = 0.6,
          adj = 1, col = "grey25")
    mtext("Casos", side = 2, at = n + 1.05, line = 7.0, cex = 0.68, adj = 1, col = "grey25")
  }
  mtext(expression(e^gamma), side = 3, at = 10^par("usr")[2], line = 0.1, cex = 0.75, adj = -0.3)
}
# Dos versiones: línea en el promedio aritmético sin ponderar y en el ponderado por casos (sin Bogotá)
versiones <- c(departamentos_odds = promedios["Aritmético, sin Bogotá (32)", 1],
               departamentos_odds_ponderado = promedios["Aritmético ponderado, sin Bogotá (32)", 1])
for (v in names(versiones)) {
  cairo_pdf(sprintf("salida/%s.pdf", v), width = 3.5, height = 6.2, pointsize = 10, family = fuente)
  grafica_odds(versiones[[v]], con_casos = grepl("ponderado", v)); dev.off()
  png(sprintf("../../figures/%s.png", v), width = 3.5, height = 6.2, units = "in", res = 300, pointsize = 10,
      type = "cairo", family = fuente)
  grafica_odds(versiones[[v]], con_casos = grepl("ponderado", v)); dev.off()
}

# ---- Versión a dos columnas: la lista partida en dos paneles lado a lado ---------------
# Misma escala x en ambos paneles; Bogotá (referencia) queda en el panel que le toca por orden.
grafica_odds_2col <- function(promedio) {
  mitades <- split(seq_len(nrow(graf)), rep(1:2, c(ceiling(nrow(graf) / 2), floor(nrow(graf) / 2))))
  xl <- range(graf$or_inf, graf$or_sup); marcas <- c(0.5, 0.75, 1, 1.5, 2, 2.5)
  par(mfrow = c(1, 2), oma = c(1.6, 0, 0, 0), las = 1, mgp = c(2, 0.45, 0), tcl = -0.3)
  for (h in mitades) {
    d <- graf[h, ]; n <- nrow(d); y <- max(lengths(mitades)) + 1 - seq_len(n)   # alineado desde arriba
    ref <- d$departamento == "Bogotá (ref.)"
    col <- ifelse(ref, "black", ifelse(d$or_inf > 1, "#4C72B0", ifelse(d$or_sup < 1, "#C44E52", "grey55")))
    par(mar = c(1.8, 7.6, 1.2, 2.6))
    plot(NA, xlim = xl, ylim = c(0.5, max(lengths(mitades)) + 0.5), log = "x", yaxs = "i", yaxt = "n", xaxt = "n",
         xlab = "", ylab = "")
    axis(1, at = marcas, labels = marcas, cex.axis = 0.8, gap.axis = 0.25)
    abline(v = marcas, col = "grey92"); abline(h = y, col = "grey96")
    abline(v = 1, lty = 2, col = "grey30")
    abline(v = promedio, lty = 3, col = "#4C72B0", lwd = 1.2)
    segments(d$or_inf, y, d$or_sup, y, lwd = 1.6, col = col)
    points(d$or, y, pch = ifelse(ref, 23, 19), cex = 0.85, col = col, bg = "white")
    for (i in seq_len(n)) axis(2, at = y[i], labels = d$departamento[i], tick = FALSE, cex.axis = 0.8,
                               line = -0.6, font = if (ref[i]) 3 else 1)
    mtext(sprintf("%.2f", d$or), side = 4, at = y, line = 0.3, cex = 0.68, adj = 0)
    mtext(expression(e^gamma), side = 3, at = 10^par("usr")[2], line = 0.1, cex = 0.75, adj = -0.3)
  }
  mtext(expression("Razón de odds " * e^gamma * " respecto a Bogotá (escala log)"), side = 1, outer = TRUE,
        line = 0.4, cex = 0.85)
}
cairo_pdf("salida/departamentos_odds_2col.pdf", width = 7.16, height = 4.4, pointsize = 10, family = fuente)
grafica_odds_2col(versiones[[1]]); dev.off()
png("../../figures/departamentos_odds_2col.png", width = 7.16, height = 4.4, units = "in", res = 300, pointsize = 10,
    type = "cairo", family = fuente)
grafica_odds_2col(versiones[[1]]); dev.off()

# ---- Dispersión: número de casos vs. razón de odds --------------------------------
# Correlación de Spearman entre casos y e^gamma (32 departamentos, sin Bogotá), calculada en cada draw
rho <- apply(G, 1, function(g) cor(w, g, method = "spearman"))
rho_ic <- resumen(rho)
print(round(rho_ic, 3))
dispersion <- function() {
  ref <- graf$departamento == "Bogotá (ref.)"
  col <- ifelse(ref, "black", ifelse(graf$or_inf > 1, "#4C72B0", ifelse(graf$or_sup < 1, "#C44E52", "grey55")))
  par(mar = c(3.4, 3.6, 0.6, 0.8), las = 1, mgp = c(2.2, 0.5, 0), tcl = -0.3)
  plot(NA, xlim = range(graf$casos) * c(0.8, 1.6), ylim = range(graf$or_inf, graf$or_sup), log = "xy",
       xaxt = "n", yaxt = "n", xlab = "Casos confirmados (escala log)",
       ylab = expression("Razón de odds " * e^gamma * " (escala log)"), cex.lab = 0.85)
  mx <- c(2e3, 5e3, 1e4, 2e4, 5e4, 1e5, 2e5, 5e5, 1e6, 2e6); my <- c(0.5, 0.75, 1, 1.5, 2, 2.5)
  axis(1, at = mx, labels = formatC(mx, big.mark = "\u2009", format = "d"), cex.axis = 0.75, gap.axis = 0.2)
  axis(2, at = my, labels = my, cex.axis = 0.75)
  abline(v = mx, h = my, col = "grey93")
  abline(h = 1, lty = 2, col = "grey30")
  abline(h = versiones, lty = 3, col = "#4C72B0", lwd = 1.2)
  segments(graf$casos, graf$or_inf, graf$casos, graf$or_sup, col = adjustcolor(col, 0.6), lwd = 1.2)
  points(graf$casos, graf$or, pch = ifelse(ref, 23, 19), col = col, bg = "white", cex = 0.85)
  # Posición de cada etiqueta (1 abajo, 2 izquierda, 3 arriba, 4 derecha) para que no se encimen
  pos <- c("Arauca" = 2, "Putumayo" = 1, "Meta" = 2, "Nariño" = 3, "Cesar" = 2, "Sucre" = 2, "Quindío" = 3,
           "Cauca" = 1, "Boyacá" = 3, "Santander" = 3, "Huila" = 2, "Bogotá (ref.)" = 3)
  p_ <- ifelse(graf$departamento %in% names(pos), pos[graf$departamento], 4)
  text(graf$casos, graf$or, sub(" (ref.)", "", graf$departamento, fixed = TRUE), pos = p_, offset = 0.3,
       cex = 0.58, col = "grey20", font = ifelse(ref, 3, 1))
  text(10^par("usr")[2], versiones, c("promedio", "ponderado"), adj = c(1.05, -0.4), cex = 0.6, col = "#4C72B0")
  legend("bottomleft", bty = "n", cex = 0.65,
         legend = gsub("-", "\u2212", sprintf("Spearman \u03c1 = %s [%s, %s]", f_(rho_ic[1], 2), f_(rho_ic[2], 2),
                                            f_(rho_ic[3], 2))))
}
cairo_pdf("salida/departamentos_dispersion.pdf", width = 7.16, height = 4.2, pointsize = 10, family = fuente)
dispersion(); dev.off()
png("../../figures/departamentos_dispersion.png", width = 7.16, height = 4.2, units = "in", res = 300, pointsize = 10,
    type = "cairo", family = fuente)
dispersion(); dev.off()

# ---- PDF con tabla y gráfica ----------------------------------------------------
doc <- c("\\documentclass[11pt]{article}", "\\usepackage[utf8]{inputenc}", "\\usepackage[T1]{fontenc}",
  "\\usepackage{lmodern}", "\\renewcommand{\\tablename}{Tabla}", "\\renewcommand{\\figurename}{Figura}", "\\usepackage{booktabs}", "\\usepackage{graphicx}",
  "\\usepackage[margin=2cm]{geometry}", "\\pagestyle{empty}", "\\begin{document}",
  "\\begin{table}[!htb]", "\\centering",
  "\\caption{Coeficientes de departamento ($\\gamma$) ordenados de mayor a menor; referencia: Bogotá.}",
  "\\small", "\\begin{tabular}{@{}r l r c l@{}}", "\\toprule",
  "\\textbf{\\#} & \\textbf{Departamento} & \\textbf{Media} & \\textbf{IC 95\\,\\%} & \\textbf{$e^{\\gamma}$ [IC 95\\,\\%]} \\\\",
  "\\midrule", filas, "\\bottomrule", "\\end{tabular}", "\\end{table}",
  "\\begin{table}[!htb]", "\\centering",
  "\\caption{Promedio de las razones de odds $e^{\\gamma}$ de los departamentos (media e IC 95\\,\\% del posterior).",
  "Aritmético: media de los $e^{\\gamma}$; geométrico: $e^{\\bar{\\gamma}}$. Bogotá entra con $e^{\\gamma} = 1$.",
  "Sin ponderar, cada departamento pesa lo mismo (departamento típico); ponderado, cada uno pesa según su",
  sprintf("número de casos confirmados (caso típico; Bogotá aporta el %s\\,\\%% de los casos).}", f_(100 * w_bog / sum(w33), 1)),
  "\\small", "\\begin{tabular}{@{}l r c@{}}", "\\toprule",
  "\\textbf{Promedio} & \\textbf{Media} & \\textbf{IC 95\\,\\%} \\\\", "\\midrule", filas_prom[1:4], "\\midrule", filas_prom[5:8],
  "\\bottomrule", "\\end{tabular}", "\\end{table}", "\\clearpage",
  "\\begin{figure}[!htb]", "\\centering", "\\includegraphics[height=0.85\\textheight]{departamentos_odds.pdf}",
  "\\caption{Razón de odds de morir de cada departamento respecto a Bogotá ($e^{\\gamma}$; punto: media,",
  "línea: IC 95\\,\\% del posterior), de mayor a menor. Azul: IC 95\\,\\% por encima de 1 (más riesgo que Bogotá);",
  "rojo: por debajo de 1; gris: el IC incluye el 1. Línea punteada azul: promedio aritmético de los 32",
  sprintf("departamentos (%s). A la derecha, la media de $e^{\\gamma}$.}", f_(versiones[[1]], 2)), "\\end{figure}",
  "\\clearpage", "\\begin{figure}[!htb]", "\\centering",
  "\\includegraphics[height=0.85\\textheight]{departamentos_odds_ponderado.pdf}",
  "\\caption{Igual que la figura anterior, pero la línea punteada azul es el promedio aritmético de los 32",
  sprintf("departamentos ponderado por su número de casos confirmados (%s; sin ponderar: %s). A la izquierda, el número de casos confirmados de cada departamento.}", f_(versiones[[2]], 2),
          f_(versiones[[1]], 2)), "\\end{figure}",
  "\\clearpage", "\\begin{figure}[!htb]", "\\centering",
  "\\includegraphics[width=\\textwidth]{departamentos_dispersion.pdf}",
  "\\caption{Número de casos confirmados frente a la razón de odds de morir respecto a Bogotá ($e^{\\gamma}$; punto:",
  "media, línea: IC 95\\,\\% del posterior), ambos en escala logarítmica. Colores como en la Figura 1. Líneas punteadas azules:",
  sprintf("promedio sin ponderar (%s) y ponderado por casos (%s). $\\rho$: correlación de Spearman entre casos y $e^{\\gamma}$",
          f_(versiones[[1]], 2), f_(versiones[[2]], 2)),
  "en los 32 departamentos (sin Bogotá), con IC 95\\,\\% del posterior.}", "\\end{figure}", "\\end{document}")
writeLines(doc, "salida/departamentos_ordenados.tex")
old <- setwd("salida")
system2("pdflatex", c("-interaction=nonstopmode", "departamentos_ordenados.tex"), stdout = FALSE)
setwd(old)
unlink(file.path("salida", paste0("departamentos_ordenados.", c("aux", "log"))))
message("PDF guardado en salida/departamentos_ordenados.pdf")
