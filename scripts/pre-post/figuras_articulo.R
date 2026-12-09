# =============================================================================
# FIGURAS Y CIFRAS DEL ARTÍCULO PARA EL MODELO PRE / POS (pre-post/figuras_articulo.R)
#   Usa los draws de salida/modelo_pre_post.rds (de modelo_pre_post.R) y la misma muestra de
#   prueba (misma semilla) para producir, con el mismo estilo que los del modelo con fases:
#     ../../figures/curva_roc_pre_post.png
#     ../../figures/matriz_confusion_prueba_pre_post.png
#     ../../figures/matriz_confusion_entrenamiento_pre_post.png
#   y las cifras del artículo: AUC (con IC del posterior), corte de Youden, tasas de clasificación,
#   razones de odds de la edad y filas LaTeX de las tablas de coeficientes (salida/cifras_articulo.txt).
# =============================================================================

carpeta_script <- function() {
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(arg) == 1) return(dirname(normalizePath(sub("^--file=", "", arg))))
  for (i in rev(seq_len(sys.nframe()))) { f <- sys.frame(i)$ofile; if (!is.null(f)) return(dirname(normalizePath(f))) }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(p) && grepl("figuras_articulo", p)) return(dirname(normalizePath(p)))
  }
  for (d in c("pre-post", file.path("scripts", "pre-post")))
    if (file.exists(file.path(d, "figuras_articulo.R"))) return(normalizePath(d))
  getwd()
}
setwd(carpeta_script())

DATOS_MODELO <- c("../datos_modelo.rds", "../salida/datos_modelo.rds")
MODELO_RDS   <- "salida/modelo_pre_post.rds"
CARPETA_PNG  <- "../../figures"
CIFRAS_TXT   <- "salida/cifras_articulo.txt"
N_TEST       <- 1000000
CUTOFF       <- 0.05
CORTES_MARCA <- c(0.5, 0.05)
DRAWS_MEDIA  <- 1000
DRAWS_AUC    <- 400
ANCHO_PNG    <- 3.5; DPI_PNG <- 300; PUNTOS_PNG <- 10
FUENTE       <- "Latin Modern Roman"

modelo <- readRDS(MODELO_RDS)
beta <- modelo$beta
fuente <- if (nzchar(Sys.which("fc-list")) && length(system2("fc-list", shQuote(FUENTE), stdout = TRUE)) > 0) FUENTE else "serif"

# ---- Datos, misma partición que modelo_pre_post.R -----------------------------
dm <- readRDS(DATOS_MODELO[file.exists(DATOS_MODELO)][1])
datos <- list(murio = as.integer(dm$y), edad = as.numeric(dm$edad_anios), sexom = as.integer(dm$sexo == "m"),
              post = as.integer(dm$fecha_de_notificacion >= modelo$FECHA_CORTE),
              departamento = match(as.character(dm$departamento), modelo$niveles$departamento),
              etnia = match(as.character(dm$etnia), modelo$niveles$etnia))
rm(dm); invisible(gc())
n_total <- length(datos$murio)
set.seed(modelo$seed)
orden <- sample.int(n_total)
idx_test <- orden[seq_len(N_TEST)]; idx_train <- orden[-seq_len(N_TEST)]
L_dep <- length(modelo$niveles$departamento); L_etn <- length(modelo$niveles$etnia)
agrupar <- function(i) {
  clave <- paste(datos$edad[i], datos$sexom[i], datos$post[i], datos$departamento[i], datos$etnia[i])
  u <- unique(clave); g <- match(clave, u); pr <- i[match(u, clave)]
  data.frame(edad = datos$edad[pr], sexom = datos$sexom[pr], post = datos$post[pr],
             departamento = datos$departamento[pr], etnia = datos$etnia[pr],
             n = tabulate(g, length(u)), k = tabulate(g[datos$murio[i] == 1L], length(u)))
}
test <- agrupar(idx_test); train <- agrupar(idx_train)
stopifnot(sum(train$n) == modelo$N)

diseno <- function(gr) cbind(1, gr$edad / 10, gr$sexom, outer(gr$departamento, 2:L_dep, `==`) * 1,
                             outer(gr$etnia, 2:L_etn, `==`) * 1, gr$post)
set.seed(modelo$seed + 1)
Bm <- beta[sample(nrow(beta), min(DRAWS_MEDIA, nrow(beta))), , drop = FALSE]
Ba <- beta[sample(nrow(beta), min(DRAWS_AUC, nrow(beta))), , drop = FALSE]
p_test  <- rowMeans(plogis(diseno(test) %*% t(Bm)))
p_train <- rowMeans(plogis(diseno(train) %*% t(Bm)))

roc <- function(score, k, n) {
  pos <- rowsum(as.numeric(k), score, reorder = TRUE)[, 1]; neg <- rowsum(as.numeric(n - k), score, reorder = TRUE)[, 1]
  s <- as.numeric(names(pos)); o <- rev(seq_along(s))
  tpr <- unname(c(0, cumsum(pos[o]) / sum(pos))); fpr <- unname(c(0, cumsum(neg[o]) / sum(neg)))
  list(fpr = fpr, tpr = tpr, corte = c(Inf, s[o]), auc = sum(diff(fpr) * (head(tpr, -1) + tail(tpr, -1)) / 2))
}
roc_test <- roc(p_test, test$k, test$n); roc_train <- roc(p_train, train$k, train$n)
Et <- diseno(test) %*% t(Ba)
auc_draws <- apply(Et, 2, function(s) roc(s, test$k, test$n)$auc)
ic_auc <- quantile(auc_draws, c(0.025, 0.975))
P <- sum(as.numeric(test$k)); Nn <- sum(as.numeric(test$n - test$k)); A <- roc_test$auc
ee_auc <- sqrt((A * (1 - A) + (P - 1) * (A / (2 - A) - A^2) + (Nn - 1) * (2 * A^2 / (1 + A) - A^2)) / (P * Nn))
j_y <- which.max(roc_test$tpr - roc_test$fpr)
youden <- c(fpr = roc_test$fpr[j_y], tpr = roc_test$tpr[j_y], corte = roc_test$corte[j_y])
punto <- function(c_) { j <- max(which(roc_test$corte >= c_)); c(fpr = roc_test$fpr[j], tpr = roc_test$tpr[j]) }

# ---- Curva ROC (PNG de una columna, mismo estilo que figures/curva_roc.png) ----
png(file.path(CARPETA_PNG, "curva_roc_pre_post.png"), width = ANCHO_PNG, height = 3.2, units = "in", res = DPI_PNG,
    pointsize = PUNTOS_PNG, type = "cairo", family = fuente)
par(mar = c(3.1, 3.3, 0.6, 0.7), mgp = c(2, 0.55, 0), tcl = -0.3, las = 1, cex.axis = 0.85)
plot(NA, xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i", xlab = "Tasa de falsos positivos", ylab = "Sensibilidad")
abline(h = seq(0, 1, 0.2), v = seq(0, 1, 0.2), col = "grey90"); abline(0, 1, lty = 2, col = "grey50")
adelgazar <- function(cv) { m <- length(cv$fpr); j <- if (m > 5000) unique(c(1, round(seq(1, m, length.out = 5000)), m)) else seq_len(m); j }
j <- adelgazar(roc_train); lines(roc_train$fpr[j], roc_train$tpr[j], col = "#E08A1E", lwd = 2, lty = 3)
j <- adelgazar(roc_test);  lines(roc_test$fpr[j], roc_test$tpr[j], col = "#1F4E9A", lwd = 2)
marcas <- rbind(t(sapply(CORTES_MARCA, punto)), youden[c("fpr", "tpr")])
points(marcas, pch = c(21, 21, 23), bg = c("#D62728", "#2CA02C", "#FFD92F"), cex = 1.2)
text(marcas, labels = c(sprintf("corte %g", CORTES_MARCA), sprintf("Youden (%.3f)", youden[["corte"]])), pos = 4, offset = 0.5, cex = 0.8)
box()
legend("bottomright", inset = 0.02, bg = "white", cex = 0.8, col = c("#1F4E9A", "#E08A1E", "grey50"), lty = c(1, 3, 2),
       lwd = c(2.5, 2, 1), legend = c(sprintf("Prueba: AUC = %.3f", roc_test$auc),
                                      sprintf("Entrenamiento: AUC = %.3f", roc_train$auc), "Azar"))
dev.off()

# ---- Matrices de confusión (PNG) -------------------------------------------------
matriz_png <- function(gr, prob, archivo) {
  uno <- prob >= CUTOFF; viv <- as.numeric(gr$n - gr$k); mue <- as.numeric(gr$k)
  v <- c(VP = sum(mue[uno]), FN = sum(mue[!uno]), FP = sum(viv[uno]), VN = sum(viv[!uno]))
  fila <- c(v[["VP"]] + v[["FN"]], v[["VP"]] + v[["FN"]], v[["FP"]] + v[["VN"]], v[["FP"]] + v[["VN"]])
  png(archivo, width = ANCHO_PNG, height = 2.6, units = "in", res = DPI_PNG, pointsize = PUNTOS_PNG, type = "cairo", family = fuente)
  par(mar = c(0, 0, 0, 0)); plot.new(); plot.window(c(0, 1), c(0, 1))
  x0 <- 0.25; x1 <- 0.98; y0 <- 0.03; y1 <- 0.80; xm <- (x0 + x1) / 2; ym <- (y0 + y1) / 2
  celdas <- list(c(x0, xm, ym, y1), c(xm, x1, ym, y1), c(x0, xm, y0, ym), c(xm, x1, y0, ym))
  for (i in 1:4) {
    cc <- celdas[[i]]; frac <- v[i] / fila[i]
    base <- if (i %in% c(1, 4)) c(44, 160, 44) else c(214, 39, 40)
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
mc <- list(prueba = matriz_png(test, p_test, file.path(CARPETA_PNG, "matriz_confusion_prueba_pre_post.png")),
           entrenamiento = matriz_png(train, p_train, file.path(CARPETA_PNG, "matriz_confusion_entrenamiento_pre_post.png")))

# ---- Cifras para el texto ------------------------------------------------------
f_ <- function(x, d = 3) formatC(x, format = "f", digits = d)
q <- function(x) c(mean(x), quantile(x, c(0.025, 0.975)))
lin <- c(sprintf("AUC prueba %.4f, IC95 posterior [%.4f, %.4f], EE muestreo %.4f; AUC entrenamiento %.4f",
                 roc_test$auc, ic_auc[1], ic_auc[2], ee_auc, roc_train$auc),
         sprintf("Youden: corte %.4f, sens %.4f, esp %.4f", youden[["corte"]], youden[["tpr"]], 1 - youden[["fpr"]]))
for (nm in names(mc)) { v <- mc[[nm]]
  lin <- c(lin, sprintf("%s: VP %d FN %d FP %d VN %d | sens %.4f esp %.4f FNR %.4f FPR %.4f exactitud %.4f", nm,
    v[["VP"]], v[["FN"]], v[["FP"]], v[["VN"]], v[["VP"]] / (v[["VP"]] + v[["FN"]]), v[["VN"]] / (v[["VN"]] + v[["FP"]]),
    v[["FN"]] / (v[["VP"]] + v[["FN"]]), v[["FP"]] / (v[["VN"]] + v[["FP"]]), (v[["VP"]] + v[["VN"]]) / sum(v))) }
b1 <- beta[, "edad_10"]
lin <- c(lin, sprintf("edad: OR por año %.4f [%.4f, %.4f]; por década %.4f [%.4f, %.4f]; %% por año %.2f",
                      q(exp(b1 / 10))[1], q(exp(b1 / 10))[2], q(exp(b1 / 10))[3], q(exp(b1))[1], q(exp(b1))[2], q(exp(b1))[3],
                      100 * (mean(exp(b1 / 10)) - 1)))
fila_tex <- function(sim, nom, x, or = TRUE) { r <- q(x)
  sprintf("%s & %s & $%s$ & $[%s,\\ %s]$ & %s \\\\", sim, nom, f_(r[1]), f_(r[2]), f_(r[3]),
          if (or) sprintf("%s $[%s,\\ %s]$", f_(exp(r[1]), 2), f_(exp(r[2]), 2), f_(exp(r[3]), 2)) else "---") }
lin <- c(lin, "", fila_tex("$\\beta_0$", "Intercepto", beta[, 1], FALSE),
         fila_tex("$\\beta_1$", "Edad (por década)", b1), fila_tex("$\\beta_2$", "Sexo masculino", beta[, "sexom"]))
for (v in c("etnia", "departamento")) {
  cols <- grep(paste0("^", v), colnames(beta), value = TRUE)
  for (j in seq_along(cols)) lin <- c(lin, fila_tex(sprintf("$%s_{%d}$", if (v == "etnia") "\\delta" else "\\gamma", j),
                                                    sub(paste0(v, ": "), "", cols[j]), beta[, cols[j]]))
}
lin <- c(lin, fila_tex("$\\phi$", "Pos-vacunación", beta[, "post"]))
writeLines(lin, CIFRAS_TXT); cat(lin, sep = "\n")
