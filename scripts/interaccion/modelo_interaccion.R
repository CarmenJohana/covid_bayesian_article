# =============================================================================
# MODELO PRE / POS-VACUNACIÓN CON INTERACCIÓN EDAD × PERIODO (interaccion/modelo_interaccion.R)
#   El modelo de pre-post/modelo_pre_post.R más un término edad × periodo, para que el efecto del
#   periodo pos-vacunación pueda cambiar con la edad:
#
#   Y_i | pi_i ~ Bern(pi_i)
#   logit(pi_i) = b0 + b1*edad_c + b2*sexom + gamma_dep + delta_etn + phi*post + b3*edad_c*post
#     edad_c = (edad - 60) / 10     (edad centrada en 60 años, en décadas)
#     post   = 1 si se notificó desde el 17-feb-2021 (apertura de la etapa 1)
#
#   Lectura:
#     exp(phi)            OR pos vs. pre a los 60 años
#     exp(phi + b3*edad_c) OR pos vs. pre a cualquier edad
#     exp(b1)             OR por década de edad en el periodo pre
#     exp(b1 + b3)        OR por década de edad en el periodo pos
#   b3 < 0: la reducción de los odds en el periodo pos es mayor a mayor edad.
#
#   Priors: b0c ~ N(logit 0.025, 1^2); b1, b2, b3 ~ N(0, (2.5/sd(x))^2); gamma, delta, phi ~ N(0, 1.5^2).
#   Misma partición entrenamiento / prueba que los demás modelos (misma semilla). Se compara con el
#   modelo sin interacción (../pre-post/salida/modelo_pre_post.rds) en la misma muestra de prueba.
#
# Salida (en interaccion/salida/):
#   reporte_interaccion.pdf   diagnósticos, coeficientes, OR del periodo por edad, letalidad
#                             estandarizada por rango de edad, comparación con el modelo sin interacción
#   modelo_interaccion.rds    draws del posterior y resúmenes
# =============================================================================

# ---- 0. Configuración --------------------------------------------------------
carpeta_script <- function() {
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(arg) == 1) return(dirname(normalizePath(sub("^--file=", "", arg))))
  for (i in rev(seq_len(sys.nframe()))) { f <- sys.frame(i)$ofile; if (!is.null(f)) return(dirname(normalizePath(f))) }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(p) && grepl("modelo_interaccion", p)) return(dirname(normalizePath(p)))
  }
  for (d in c("interaccion", file.path("scripts", "interaccion")))
    if (file.exists(file.path(d, "modelo_interaccion.R"))) return(normalizePath(d))
  getwd()
}
setwd(carpeta_script())
message("Carpeta de trabajo: ", getwd())

DATOS_MODELO <- c("../datos_modelo.rds", "../salida/datos_modelo.rds")
STAN_MODELO  <- "modelo_interaccion.stan"
REPORTE_PDF  <- "salida/reporte_interaccion.pdf"
MODELO_RDS   <- "salida/modelo_interaccion.rds"
MODELO_PP_RDS <- "../pre-post/salida/modelo_pre_post.rds"   # modelo sin interacción, para comparar
FECHA_CORTE  <- as.Date("2021-02-17")
EDAD_CENTRO  <- 60
N_TEST       <- 1000000
SEED         <- 84735
CHAINS       <- 4
WARMUP       <- 500
SAMPLING     <- 1000
ADAPT_DELTA  <- 0.8
PRIOR_CFR    <- 0.025
PRIOR_SD_INTERCEPT  <- 1
PRIOR_SCALE         <- 2.5
PRIOR_SD_CATEGORIAS <- 1.5
CUTOFF       <- 0.05
DRAWS_PRED   <- 1000
CORTES_EDAD  <- c(seq(0, 90, 10), Inf)
NIVEL_IC     <- 0.95
FUENTE       <- "Latin Modern Roman"

suppressPackageStartupMessages({ library(cmdstanr); library(posterior) })
miles <- function(x) formatC(x, big.mark = " ", format = "d")
alfa <- (1 - NIVEL_IC) / 2
ic <- function(x) c(media = mean(x), inf = unname(quantile(x, alfa)), sup = unname(quantile(x, 1 - alfa)))

# ---- 1. Datos (igual que modelo_pre_post.R) ------------------------------------
ruta <- DATOS_MODELO[file.exists(DATOS_MODELO)][1]
if (is.na(ruta)) stop("No se encontró ", paste(DATOS_MODELO, collapse = " ni "))
message("Leyendo ", ruta, " ...")
dm <- readRDS(ruta)
datos <- list(murio = as.integer(dm$y), edad = as.numeric(dm$edad_anios), sexom = as.integer(dm$sexo == "m"),
              post = as.integer(dm$fecha_de_notificacion >= FECHA_CORTE),
              departamento = as.character(dm$departamento), etnia = as.character(dm$etnia))
n_total <- length(datos$murio)
rm(dm); invisible(gc())
codificar <- function(x, referencia = NULL) {
  niv <- names(sort(table(x), decreasing = TRUE))
  if (!is.null(referencia)) niv <- c(referencia, setdiff(niv, referencia))
  list(codigo = match(x, niv), niveles = niv)
}
niveles <- list()
for (v in c("departamento", "etnia")) {
  enc <- codificar(datos[[v]], if (v == "etnia") "otro" else NULL)
  datos[[v]] <- enc$codigo; niveles[[v]] <- enc$niveles
}

# ---- 2. Prueba / entrenamiento y agrupación ------------------------------------
set.seed(SEED)
orden <- sample.int(n_total)
idx_test <- orden[seq_len(N_TEST)]; idx_train <- orden[-seq_len(N_TEST)]
rm(orden)
edades <- sort(unique(datos$edad)); cod_edad <- match(datos$edad, edades) - 1L
L_dep <- length(niveles$departamento); L_etn <- length(niveles$etnia)
agrupar <- function(i) {
  clave <- (((cod_edad[i] * 2 + datos$sexom[i]) * 2 + datos$post[i]) * L_dep + datos$departamento[i] - 1) * L_etn +
           datos$etnia[i] - 1
  u <- unique(clave); g <- match(clave, u); primera <- i[match(u, clave)]
  data.frame(edad = datos$edad[primera], sexom = datos$sexom[primera], post = datos$post[primera],
             departamento = datos$departamento[primera], etnia = datos$etnia[primera],
             n = tabulate(g, length(u)), k = tabulate(g[datos$murio[i] == 1L], length(u)))
}
train <- agrupar(idx_train); test <- agrupar(idx_test)
cat(sprintf("Entrenamiento: %s casos (%s muertes) en %s grupos; prueba: %s casos (%s muertes)\n",
            miles(sum(train$n)), miles(sum(train$k)), miles(nrow(train)), miles(sum(test$n)), miles(sum(test$k))))

# ---- 3. Diseño y priors --------------------------------------------------------
nombres <- c("edad_c", "sexom", "edad_c:post", paste0("departamento: ", niveles$departamento[-1]),
             paste0("etnia: ", niveles$etnia[-1]), "post")
diseno <- function(gr) {
  ec <- (gr$edad - EDAD_CENTRO) / 10
  X <- cbind(ec, gr$sexom, ec * gr$post,
             outer(gr$departamento, 2:L_dep, `==`) * 1, outer(gr$etnia, 2:L_etn, `==`) * 1, gr$post)
  colnames(X) <- nombres; X
}
X <- diseno(train); w <- train$n
medias <- colSums(X * w) / sum(w)
sds <- sqrt(colSums(w * sweep(X, 2, medias)^2) / (sum(w) - 1))
P <- ncol(X)
prior_sd <- c(PRIOR_SCALE / sds[1:3], rep(PRIOR_SD_CATEGORIAS, P - 3))
stan_datos <- list(G = nrow(train), P = P, n = train$n, k = train$k, Xc = unname(sweep(X, 2, medias)),
                   prior_media_b0c = qlogis(PRIOR_CFR), prior_sd_b0c = PRIOR_SD_INTERCEPT, prior_sd = unname(prior_sd))

# ---- 4. Posterior con Stan -----------------------------------------------------
modelo_stan <- cmdstan_model(STAN_MODELO)
t0 <- Sys.time()
fit <- modelo_stan$sample(data = stan_datos, seed = SEED, chains = CHAINS,
                          parallel_chains = min(CHAINS, parallel::detectCores()),
                          iter_warmup = WARMUP, iter_sampling = SAMPLING, adapt_delta = ADAPT_DELTA,
                          refresh = 250, show_exceptions = FALSE)
seg <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
dr <- fit$draws(c("b0c", "b"), format = "draws_matrix")
resumen_diag <- summarise_draws(dr, rhat, ess_bulk, ess_tail)
sd_hmc <- fit$sampler_diagnostics(format = "draws_df")
diag_hmc <- c(divergencias = sum(sd_hmc$divergent__), tope_profundidad = sum(sd_hmc$treedepth__ >= 10),
              rhat_max = max(resumen_diag$rhat), ess_bulk_min = min(resumen_diag$ess_bulk),
              ess_tail_min = min(resumen_diag$ess_tail), segundos = seg)
cat("\nDiagnósticos:\n"); print(round(diag_hmc, 4))

B <- unclass(dr)[, -1, drop = FALSE]; colnames(B) <- nombres
b0 <- unclass(dr)[, "b0c"] - drop(B %*% medias)
beta <- cbind("(Intercept)" = b0, B)
tab_coef <- t(apply(beta, 2, function(x) c(ic(x), OR = ic(exp(x)), P_pos = mean(x > 0))))
cat("\nCoeficientes (sin departamentos):\n"); print(round(tab_coef[!grepl("^departamento", rownames(tab_coef)), ], 4))

phi <- beta[, "post"]; b1 <- beta[, "edad_c"]; b3 <- beta[, "edad_c:post"]
or_decada <- rbind(pre = ic(exp(b1)), pos = ic(exp(b1 + b3)), cociente = ic(exp(b3)))
cat("\nOR por década de edad:\n"); print(round(or_decada, 4))
edad_grid <- 0:100
or_periodo <- t(sapply(edad_grid, function(a) ic(exp(phi + b3 * (a - EDAD_CENTRO) / 10))))
rownames(or_periodo) <- edad_grid
cat("\nOR pos vs. pre por edad:\n"); print(round(or_periodo[as.character(seq(0, 100, 10)), ], 4))
edad_or1 <- EDAD_CENTRO - 10 * phi / b3          # edad a la que el OR del periodo vale 1
cat(sprintf("Edad a la que OR(periodo) = 1: %.1f [%.1f, %.1f]\n", mean(edad_or1), quantile(edad_or1, alfa), quantile(edad_or1, 1 - alfa)))

# ---- 5. Letalidad estandarizada por rango de edad (todos los casos de entrenamiento) ---
Bd <- beta[sample(nrow(beta), min(DRAWS_PRED, nrow(beta))), , drop = FALSE]
etiq <- c(sprintf("%d-%d", head(CORTES_EDAD, -2), CORTES_EDAD[-c(1, length(CORTES_EDAD))] - 1), "90+")
rango_tr <- cut(train$edad, CORTES_EDAD, right = FALSE, labels = etiq)
X0 <- diseno(transform(train, post = 0L)); X1 <- diseno(transform(train, post = 1L))
estandar_rango <- NULL
for (r in etiq) {
  s <- rango_tr == r
  p0 <- colSums(plogis(cbind(1, X0[s, , drop = FALSE]) %*% t(Bd)) * train$n[s]) / sum(train$n[s])
  p1 <- colSums(plogis(cbind(1, X1[s, , drop = FALSE]) %*% t(Bd)) * train$n[s]) / sum(train$n[s])
  cr0 <- sum(train$k[s & train$post == 0]) / sum(train$n[s & train$post == 0])
  cr1 <- sum(train$k[s & train$post == 1]) / sum(train$n[s & train$post == 1])
  estandar_rango <- rbind(estandar_rango, data.frame(rango = r, pre = 100 * mean(p0), pos = 100 * mean(p1),
    dif = 100 * mean(p0 - p1), dif_inf = 100 * quantile(p0 - p1, alfa), dif_sup = 100 * quantile(p0 - p1, 1 - alfa),
    RR = mean(p1 / p0), RR_inf = quantile(p1 / p0, alfa), RR_sup = quantile(p1 / p0, 1 - alfa),
    RR_crudo = cr1 / cr0, row.names = NULL))
}
cat("\nLetalidad estandarizada por rango de edad (pre - pos en pp; RR pos/pre):\n"); print(estandar_rango, digits = 3)

# ---- 6. Evaluación y comparación con el modelo sin interacción ------------------
pi_media <- function(Xg, Bm) rowMeans(plogis(cbind(1, Xg) %*% t(Bm)))
roc_auc <- function(score, k, n) {
  pos <- rowsum(as.numeric(k), score, reorder = TRUE)[, 1]; neg <- rowsum(as.numeric(n - k), score, reorder = TRUE)[, 1]
  o <- rev(seq_along(pos)); tpr <- c(0, cumsum(pos[o]) / sum(pos)); fpr <- c(0, cumsum(neg[o]) / sum(neg))
  list(fpr = fpr, tpr = tpr, auc = sum(diff(fpr) * (head(tpr, -1) + tail(tpr, -1)) / 2))
}
clasif <- function(gr, p, c_ = CUTOFF) {
  uno <- p >= c_; viv <- as.numeric(gr$n - gr$k); mue <- as.numeric(gr$k)
  v <- c(VP = sum(mue[uno]), FN = sum(mue[!uno]), FP = sum(viv[uno]), VN = sum(viv[!uno]))
  c(v, sensibilidad = v[["VP"]] / (v[["VP"]] + v[["FN"]]), especificidad = v[["VN"]] / (v[["VN"]] + v[["FP"]]),
    exactitud = (v[["VP"]] + v[["VN"]]) / sum(v[1:4]))
}
lpd_g <- function(gr, p) gr$k * log(p) + (gr$n - gr$k) * log1p(-p)   # por grupo

p_test <- pi_media(diseno(test), Bd)
roc_i <- roc_auc(p_test, test$k, test$n)
eval_i <- c(clasif(test, p_test), AUC = roc_i$auc, lpd = sum(lpd_g(test, p_test)))
comp <- NULL
if (file.exists(MODELO_PP_RDS)) {
  mp <- readRDS(MODELO_PP_RDS)
  stopifnot(identical(mp$niveles$departamento, niveles$departamento), identical(mp$niveles$etnia, niveles$etnia))
  Xp <- cbind(test$edad / 10, test$sexom, outer(test$departamento, 2:L_dep, `==`) * 1,
              outer(test$etnia, 2:L_etn, `==`) * 1, test$post)
  Bp <- mp$beta[sample(nrow(mp$beta), min(DRAWS_PRED, nrow(mp$beta))), , drop = FALSE]
  p_pp <- pi_media(Xp, Bp)
  roc_p <- roc_auc(p_pp, test$k, test$n)
  eval_p <- c(clasif(test, p_pp), AUC = roc_p$auc, lpd = sum(lpd_g(test, p_pp)))
  d <- lpd_g(test, p_test) - lpd_g(test, p_pp)
  # error estándar de la diferencia, a nivel de caso: cada grupo aporta n casos con la misma diferencia por desenlace
  d1 <- log(p_test) - log(p_pp); d0 <- log1p(-p_test) - log1p(-p_pp)
  N <- sum(test$n); m <- sum(d) / N
  ee <- sqrt(N * (sum(test$k * (d1 - m)^2) + sum((test$n - test$k) * (d0 - m)^2)) / (N - 1))
  comp <- rbind(interaccion = eval_i, sin_interaccion = eval_p)
  dif_lpd <- c(dif = sum(d), ee = ee)
  cat("\nComparación en la prueba:\n"); print(round(comp, 4))
  cat(sprintf("lpd(interacción) - lpd(sin interacción) = %.1f (EE %.1f)\n", dif_lpd[1], dif_lpd[2]))
}

# ---- 7. Guardar ----------------------------------------------------------------
dir.create("salida", showWarnings = FALSE)
saveRDS(list(beta = beta, niveles = niveles, nombres = nombres, medias = medias, EDAD_CENTRO = EDAD_CENTRO,
             FECHA_CORTE = FECHA_CORTE, N = sum(train$n), seed = SEED, diagnosticos = resumen_diag,
             diagnosticos_hmc = diag_hmc, coeficientes = tab_coef, or_decada = or_decada, or_periodo = or_periodo,
             estandar_rango = estandar_rango, evaluacion = eval_i, comparacion = comp,
             dif_lpd = if (!is.null(comp)) dif_lpd), MODELO_RDS)

# ---- 8. PDF --------------------------------------------------------------------
fuente <- if (nzchar(Sys.which("fc-list")) && length(system2("fc-list", shQuote(FUENTE), stdout = TRUE)) > 0) FUENTE else "serif"
f_ <- function(x, d = 3) formatC(x, format = "f", digits = d)
fic <- function(v, d = 3) sprintf("%s [%s, %s]", f_(v[1], d), f_(v[2], d), f_(v[3], d))
pagina_texto <- function(titulo, lineas, cex = 1, dy = 0.036, mono = FALSE) {
  par(mfrow = c(1, 1), mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0)); plot.new()
  text(0.5, 0.95, titulo, cex = 1.5, font = 2)
  text(0.04, 0.88 - (seq_along(lineas) - 1) * dy, lineas, adj = c(0, 1), cex = cex, family = if (mono) "mono" else fuente)
}
cairo_pdf(REPORTE_PDF, width = 11, height = 8.5, family = fuente, onefile = TRUE)

# Página 1: modelo, diagnósticos y resultados principales
pagina_texto("Modelo con interacción edad × periodo", c(
  "logit(π) = b0 + b1·edad_c + b2·sexo + γ(departamento) + δ(etnia) + φ·post + b3·edad_c·post",
  sprintf("edad_c = (edad − %d)/10;  post = 1 si se notificó desde el %s.", EDAD_CENTRO, format(FECHA_CORTE, "%d-%m-%Y")),
  "Priors: b0c ~ N(logit 0.025, 1²); b1, b2, b3 ~ N(0, (2.5/sd)²); γ, δ, φ ~ N(0, 1.5²).",
  sprintf("Entrenamiento: %s casos en %s grupos; prueba: %s casos (misma partición que los demás modelos).",
          miles(sum(train$n)), miles(nrow(train)), miles(sum(test$n))),
  sprintf("Stan (NUTS): %d cadenas × (%d + %d), %s draws, %.0f s. R-hat máx. %s; ESS bulk mín. %s; ESS tail mín. %s; divergencias %d.",
          CHAINS, WARMUP, SAMPLING, miles(nrow(beta)), seg, f_(diag_hmc[["rhat_max"]], 4),
          miles(round(diag_hmc[["ess_bulk_min"]])), miles(round(diag_hmc[["ess_tail_min"]])), diag_hmc[["divergencias"]]),
  "",
  "Resultados principales (media del posterior e IC 95 %):",
  sprintf("  b3 (interacción) = %s;  exp(b3) = %s;  P(b3 < 0) = %s", fic(tab_coef["edad_c:post", 1:3]),
          fic(tab_coef["edad_c:post", 4:6]), f_(1 - tab_coef["edad_c:post", "P_pos"], 4)),
  sprintf("  OR pos vs. pre a los %d años: exp(φ) = %s", EDAD_CENTRO, fic(tab_coef["post", 4:6])),
  sprintf("  OR por década de edad, pre: %s;  pos: %s", fic(or_decada["pre", ]), fic(or_decada["pos", ])),
  sprintf("  Edad a la que el OR del periodo vale 1: %s años", fic(ic(edad_or1), 1)),
  "",
  if (!is.null(comp)) c("Comparación con el modelo sin interacción (misma muestra de prueba):",
    sprintf("  lpd(interacción) − lpd(sin interacción) = %s (EE %s)  (> 0 favorece a la interacción)",
            formatC(dif_lpd[1], format = "f", digits = 1, big.mark = " "), f_(dif_lpd[2], 1)),
    sprintf("  AUC: %s vs. %s;  sensibilidad (corte %g): %s %% vs. %s %%;  especificidad: %s %% vs. %s %%",
            f_(comp[1, "AUC"], 4), f_(comp[2, "AUC"], 4), CUTOFF, f_(100 * comp[1, "sensibilidad"], 1),
            f_(100 * comp[2, "sensibilidad"], 1), f_(100 * comp[1, "especificidad"], 1), f_(100 * comp[2, "especificidad"], 1))),
  "",
  "Lectura: con la interacción, el OR del periodo depende de la edad: exp(φ + b3·(edad − 60)/10).",
  "Como antes, es un efecto del periodo (vacunación, variantes, pruebas, atención), no de la vacuna en cada persona."),
  cex = 0.92)

# Página 2: OR del periodo por edad
par(mfrow = c(1, 1), mar = c(5, 5.5, 5, 2), las = 1)
yl <- range(or_periodo[, c("inf", "sup")], 1, tab_coef["post", 4:6])
plot(NULL, xlim = c(0, 100), ylim = yl, log = "y", xlab = "Edad (años)", ylab = "OR pos vs. pre (escala log)",
     main = "Efecto del periodo pos-vacunación según la edad")
abline(h = 1, lty = 2, col = "grey40"); abline(v = seq(0, 100, 10), col = "grey93")
polygon(c(edad_grid, rev(edad_grid)), c(or_periodo[, "inf"], rev(or_periodo[, "sup"])), col = adjustcolor("#1F4E9A", 0.25), border = NA)
lines(edad_grid, or_periodo[, "media"], col = "#1F4E9A", lwd = 3)
if (file.exists(MODELO_PP_RDS)) {
  rect(0, mp$coeficientes["post", "OR.inf"], 100, mp$coeficientes["post", "OR.sup"], col = adjustcolor("#D62728", 0.2), border = NA)
  abline(h = mp$coeficientes["post", "OR.media"], col = "#D62728", lwd = 2, lty = 3)
}
mid <- (head(CORTES_EDAD, -1) + c(CORTES_EDAD[-c(1, length(CORTES_EDAD))], 100)) / 2
points(mid, estandar_rango$RR_crudo, pch = 4, cex = 1.5, lwd = 2.5)
legend("topright", bg = "white", lwd = c(3, 2, NA), lty = c(1, 3, NA), pch = c(NA, NA, 4),
       col = c("#1F4E9A", "#D62728", "black"),
       legend = c("con interacción: exp(φ + b3·(edad − 60)/10), IC 95 %", "sin interacción: exp(φ) constante",
                  "RR crudo pos/pre por rango de edad (referencia)"))
mtext(sprintf("b3 = %s; el OR vale 1 a los %s años", fic(tab_coef["edad_c:post", 1:3]), fic(ic(edad_or1), 1)),
      side = 3, line = 0.3)

# Página 3: letalidad estandarizada por rango (pre − pos) y RR
par(mfrow = c(1, 2), mar = c(6, 5, 4, 1.5), oma = c(0, 0, 2.5, 0), las = 1)
er <- estandar_rango
yl <- range(0, er$dif_sup, er$dif_inf) * c(1, 1.15)
bp <- barplot(er$dif, names.arg = er$rango, col = "#55A868", border = NA, ylim = yl, las = 2,
              ylab = "Reducción de la letalidad (pp)", main = "Pre − pos por rango de edad")
suppressWarnings(arrows(bp, er$dif_inf, bp, er$dif_sup, angle = 90, code = 3, length = 0.04, lwd = 1.5))
text(bp, pmax(er$dif_sup, 0), sprintf("%.2f", er$dif), pos = 3, cex = 0.75)
title(xlab = "Edad (años)", line = 4.5)
yl <- range(er$RR_inf, er$RR_sup, er$RR_crudo, 1)
plot(seq_along(er$rango), er$RR, ylim = yl, xaxt = "n", pch = 19, col = "#1F4E9A", cex = 1.3, xlab = "",
     ylab = "Riesgo relativo pos / pre", main = "Riesgo relativo por rango de edad")
axis(1, at = seq_along(er$rango), labels = er$rango, las = 2); title(xlab = "Edad (años)", line = 4.5)
abline(h = 1, lty = 2, col = "grey40")
segments(seq_along(er$rango), er$RR_inf, seq_along(er$rango), er$RR_sup, lwd = 2.5, col = "#1F4E9A")
points(seq_along(er$rango), er$RR_crudo, pch = 4, cex = 1.4, lwd = 2.5)
legend("topright", bg = "white", pch = c(19, 4), col = c("#1F4E9A", "black"), legend = c("modelo (IC 95 %)", "crudo"))
mtext("Letalidad estandarizada: mismos casos de entrenamiento de cada rango, todos en pre y todos en pos",
      outer = TRUE, line = 0.5, cex = 1.2, font = 2)

# Página 4: tabla de coeficientes y tabla por rango
sel <- rownames(tab_coef)[!grepl("^departamento", rownames(tab_coef))]
pagina_texto("Coeficientes y tabla por rango de edad", c(
  sprintf("%-30s %-28s %-26s", "parámetro", "coeficiente", "exp(coeficiente)"), strrep("-", 86),
  sprintf("%-30s %-28s %-26s", sel, sapply(sel, function(s) fic(tab_coef[s, 1:3])),
          sapply(sel, function(s) if (s == "(Intercept)") "---" else fic(tab_coef[s, 4:6]))),
  "", "(los coeficientes de departamento están en el .rds)", "",
  sprintf("%-6s %8s %8s %-28s %-24s %8s", "rango", "pre %", "pos %", "pre - pos (pp)", "RR modelo", "RR crudo"),
  strrep("-", 86),
  sprintf("%-6s %8s %8s %-28s %-24s %8s", er$rango, f_(er$pre, 3), f_(er$pos, 3),
          sprintf("%s [%s, %s]", f_(er$dif, 3), f_(er$dif_inf, 3), f_(er$dif_sup, 3)),
          sprintf("%s [%s, %s]", f_(er$RR, 3), f_(er$RR_inf, 3), f_(er$RR_sup, 3)), f_(er$RR_crudo, 3))),
  cex = 0.8, dy = 0.03, mono = TRUE)
dev.off()
message("PDF guardado en ", REPORTE_PDF)
