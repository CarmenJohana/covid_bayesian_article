# =============================================================================
# MODELO PRE / POS-VACUNACIÓN (pre-post/modelo_pre_post.R)
#   Regresión logística bayesiana, ajustada con Stan (HMC / NUTS), en la que las cinco etapas del
#   Plan Nacional de Vacunación se colapsan en un solo periodo:
#     pre-vacunación : notificado antes del 17-feb-2021 (apertura de la etapa 1)   -> post = 0
#     pos-vacunación : notificado desde el 17-feb-2021 (etapas 1 a 5 juntas)        -> post = 1
#   y que NO incluye la fecha de notificación como predictor.
#
#   Y_i | pi_i ~ Bern(pi_i)
#   logit(pi_i) = b0 + b1*edad_10 + b2*sexom + gamma_dep + delta_etn + phi*post
#
#   exp(phi) es cuántas veces cambian los odds de morir en el periodo pos-vacunación respecto al
#   pre-vacunación, con la misma edad, sexo, departamento y etnia. Como el modelo no tiene una
#   tendencia en el tiempo, phi recoge TODO lo que cambió entre los dos periodos (vacunación,
#   variantes, tratamientos, ocupación de UCI, quién se hacía pruebas, ...): es un efecto del
#   periodo, no de la vacuna en cada persona (el dataset no dice quién estaba vacunado).
#
#   Priors (los mismos que los demás modelos):
#     intercepto centrado b0c ~ N(logit(PRIOR_CFR), 1^2)
#     b1, b2 ~ N(0, (2.5 / sd(x))^2)
#     gamma, delta, phi ~ N(0, 1.5^2)
#
#   Datos: ../datos_modelo.rds. Misma partición entrenamiento / prueba que
#   modelo_regresion_hamiltonian.R (misma semilla), así que los dos modelos se evalúan en los
#   mismos casos de prueba.
#
# Salida (en pre-post/salida/):
#   reporte_pre_post.pdf    diagnósticos, coeficientes, efecto del periodo, evaluación en prueba
#   modelo_pre_post.rds     draws del posterior
# =============================================================================

# ---- 0. Configuración --------------------------------------------------------
carpeta_script <- function() {   # las rutas son relativas a la carpeta de este script (pre-post/)
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)          # Rscript
  if (length(arg) == 1) return(dirname(normalizePath(sub("^--file=", "", arg))))
  for (i in rev(seq_len(sys.nframe()))) {                                            # source()
    f <- sys.frame(i)$ofile
    if (!is.null(f)) return(dirname(normalizePath(f)))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) { # RStudio
    p <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(p) && grepl("modelo_pre_post", p)) return(dirname(normalizePath(p)))
  }
  for (d in c("pre-post", file.path("scripts", "pre-post")))
    if (file.exists(file.path(d, "modelo_pre_post.R"))) return(normalizePath(d))
  getwd()
}
setwd(carpeta_script())
message("Carpeta de trabajo: ", getwd())

DATOS_MODELO <- c("../datos_modelo.rds", "../salida/datos_modelo.rds")   # se usa el primero que exista
STAN_MODELO  <- "modelo_pre_post.stan"
REPORTE_PDF  <- "salida/reporte_pre_post.pdf"
MODELO_RDS   <- "salida/modelo_pre_post.rds"
MODELO_FASES_RDS <- "../salida/modelo_regresion_hamiltonian.rds"   # para comparar en la prueba (opcional)
FECHA_CORTE  <- as.Date("2021-02-17")   # apertura de la etapa 1: desde aquí es pos-vacunación
N_TEST       <- 1000000  # casos reservados para prueba (igual que modelo_regresion_hamiltonian.R)
SEED         <- 84735    # misma semilla: misma muestra de prueba
CHAINS       <- 4
WARMUP       <- 500
SAMPLING     <- 1000     # draws por cadena después del calentamiento
ADAPT_DELTA  <- 0.8
PRIOR_CFR    <- 0.025
PRIOR_SD_INTERCEPT  <- 1
PRIOR_SCALE         <- 2.5
PRIOR_SD_CATEGORIAS <- 1.5
CUTOFF       <- 0.05     # corte de clasificación (theta*)
DRAWS_PRED   <- 1000     # draws para la media del posterior de pi en la prueba
N_ESTANDAR   <- 50000    # casos para la letalidad estandarizada pre vs. pos
NIVEL_IC     <- 0.95
FUENTE       <- "Latin Modern Roman"

suppressPackageStartupMessages({ library(cmdstanr); library(posterior) })
miles <- function(x) formatC(x, big.mark = " ", format = "d")
alfa <- (1 - NIVEL_IC) / 2
ic <- function(x) c(media = mean(x), inf = unname(quantile(x, alfa)), sup = unname(quantile(x, 1 - alfa)))

# ---- 1. Datos ----------------------------------------------------------------
ruta <- DATOS_MODELO[file.exists(DATOS_MODELO)][1]
if (is.na(ruta)) stop("No se encontró ", paste(DATOS_MODELO, collapse = " ni "), ". Corre eda.R.")
message("Leyendo ", ruta, " ...")
dm <- readRDS(ruta)
datos <- list(murio = as.integer(dm$y), edad = as.numeric(dm$edad_anios), sexom = as.integer(dm$sexo == "m"),
              post = as.integer(dm$fecha_de_notificacion >= FECHA_CORTE),
              departamento = as.character(dm$departamento), etnia = as.character(dm$etnia))
n_total <- length(datos$murio)
fecha_rango <- range(dm$fecha_de_notificacion)
rm(dm); invisible(gc())

# Categóricas: el nivel más frecuente es la referencia (Bogotá), salvo etnia (referencia "otro"),
# igual que en los demás modelos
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
cat(sprintf("Casos: %s | pre-vacunación: %s | pos-vacunación: %s\n", miles(n_total),
            miles(sum(datos$post == 0)), miles(sum(datos$post == 1))))

# ---- 2. Prueba / entrenamiento y agrupación ----------------------------------
# set.seed + sample.int como primera llamada aleatoria: la misma partición que el modelo con fases
set.seed(SEED)
orden <- sample.int(n_total)
n_test <- min(N_TEST, n_total - 1)
idx_test <- orden[seq_len(n_test)]; idx_train <- orden[-seq_len(n_test)]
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
cat(sprintf("Entrenamiento: %s casos (%s muertes) en %s grupos\n", miles(sum(train$n)), miles(sum(train$k)), miles(nrow(train))))
cat(sprintf("Prueba:        %s casos (%s muertes) en %s grupos\n", miles(sum(test$n)), miles(sum(test$k)), miles(nrow(test))))

# ---- 3. Diseño y priors --------------------------------------------------------
nombres <- c("edad_10", "sexom", paste0("departamento: ", niveles$departamento[-1]),
             paste0("etnia: ", niveles$etnia[-1]), "post")
diseno <- function(gr) {
  X <- cbind(gr$edad / 10, gr$sexom,
             outer(gr$departamento, 2:L_dep, `==`) * 1, outer(gr$etnia, 2:L_etn, `==`) * 1, gr$post)
  colnames(X) <- nombres; X
}
X <- diseno(train)
w <- train$n
medias <- colSums(X * w) / sum(w)
sds <- sqrt(colSums(w * sweep(X, 2, medias)^2) / (sum(w) - 1))
P <- ncol(X)
prior_sd <- c(PRIOR_SCALE / sds[1:2], rep(PRIOR_SD_CATEGORIAS, P - 2))
stan_datos <- list(G = nrow(train), P = P, n = train$n, k = train$k, Xc = unname(sweep(X, 2, medias)),
                   prior_media_b0c = qlogis(PRIOR_CFR), prior_sd_b0c = PRIOR_SD_INTERCEPT,
                   prior_sd = unname(prior_sd))

# ---- 4. Posterior con Stan ------------------------------------------------------
message("Compilando el modelo Stan (solo si cambió) ...")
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

# Coeficientes sin centrar: b0 = b0c - sum(medias * b)
B <- unclass(dr)[, -1, drop = FALSE]; colnames(B) <- nombres
b0 <- unclass(dr)[, "b0c"] - drop(B %*% medias)
beta <- cbind("(Intercept)" = b0, B)

tab_coef <- t(apply(beta, 2, function(x) c(ic(x), OR = ic(exp(x)), P_pos = mean(x > 0))))
cat("\nCoeficientes:\n"); print(round(tab_coef, 4))
phi <- beta[, "post"]
cat(sprintf("\nexp(phi) (pos vs. pre, misma edad, sexo, departamento y etnia): %.3f [%.3f, %.3f]\n",
            mean(exp(phi)), quantile(exp(phi), alfa), quantile(exp(phi), 1 - alfa)))

# ---- 5. Letalidad estandarizada pre vs. pos -----------------------------------
# Los mismos casos (edad, sexo, departamento, etnia reales), primero todos en pre y luego todos en pos
set.seed(SEED + 1)
cs <- agrupar(sample(n_total, N_ESTANDAR))          # agrupado: mismo resultado, menos cálculo
Xs <- diseno(cs); Xs[, "post"] <- 0
Bd <- beta[sample(nrow(beta), min(DRAWS_PRED, nrow(beta))), , drop = FALSE]
eta0 <- cbind(1, Xs) %*% t(Bd)                      # grupos x draws, todos en pre
pi_pre <- colSums(plogis(eta0) * cs$n) / sum(cs$n)
pi_pos <- colSums(plogis(sweep(eta0, 2, Bd[, "post"], "+")) * cs$n) / sum(cs$n)
estandar <- rbind(pre = 100 * ic(pi_pre), pos = 100 * ic(pi_pos), diferencia_pp = 100 * ic(pi_pos - pi_pre),
                  riesgo_relativo = ic(pi_pos / pi_pre))
cat("\nLetalidad estandarizada (%):\n"); print(round(estandar, 3))
cruda <- c(pre = 100 * sum(train$k[train$post == 0]) / sum(train$n[train$post == 0]),
           pos = 100 * sum(train$k[train$post == 1]) / sum(train$n[train$post == 1]))

# ---- 6. Evaluación en la muestra de prueba -------------------------------------
pi_media <- function(gr, Bm) {
  E <- cbind(1, diseno(gr)) %*% t(Bm)
  rowMeans(plogis(E))
}
roc <- function(score, k, n) {
  pos <- rowsum(as.numeric(k), score, reorder = TRUE)[, 1]; neg <- rowsum(as.numeric(n - k), score, reorder = TRUE)[, 1]
  o <- rev(seq_along(pos))
  tpr <- unname(c(0, cumsum(pos[o]) / sum(pos))); fpr <- unname(c(0, cumsum(neg[o]) / sum(neg)))
  list(fpr = fpr, tpr = tpr, auc = sum(diff(fpr) * (head(tpr, -1) + tail(tpr, -1)) / 2))
}
clasif <- function(gr, p, c_ = CUTOFF) {
  uno <- p >= c_; viv <- as.numeric(gr$n - gr$k); mue <- as.numeric(gr$k)
  v <- c(VP = sum(mue[uno]), FN = sum(mue[!uno]), FP = sum(viv[uno]), VN = sum(viv[!uno]))
  c(v, sensibilidad = v[["VP"]] / (v[["VP"]] + v[["FN"]]), especificidad = v[["VN"]] / (v[["VN"]] + v[["FP"]]),
    exactitud = (v[["VP"]] + v[["VN"]]) / sum(v[1:4]))
}
lpd <- function(gr, p) sum(gr$k * log(p) + (gr$n - gr$k) * log1p(-p))

p_test  <- pi_media(test, Bd)
p_train <- pi_media(train, Bd)
roc_test <- roc(p_test, test$k, test$n); roc_train <- roc(p_train, train$k, train$n)
eval_tab <- rbind(prueba = c(clasif(test, p_test), AUC = roc_test$auc, lpd_por_caso = lpd(test, p_test) / sum(test$n)),
                  entrenamiento = c(clasif(train, p_train), AUC = roc_train$auc,
                                    lpd_por_caso = lpd(train, p_train) / sum(train$n)))
cat("\nEvaluación (corte", CUTOFF, "):\n"); print(round(eval_tab, 4))

# Comparación con el modelo con fases (etapas 1-5 + fecha), en los mismos casos de prueba
comp <- NULL
if (file.exists(MODELO_FASES_RDS)) {
  mf <- readRDS(MODELO_FASES_RDS)
  message("Comparando con el modelo con fases (", MODELO_FASES_RDS, ") ...")
  # Se necesita la fecha de cada caso de prueba: se vuelve a leer solo esa columna
  dm <- readRDS(DATOS_MODELO[file.exists(DATOS_MODELO)][1])
  f_test <- as.integer(dm$fecha_de_notificacion[idx_test]); rm(dm); invisible(gc())
  cortes <- as.integer(as.Date(c("2021-02-17", "2021-03-06", "2021-05-21", "2021-06-18", "2021-07-14")))
  et <- match(c("pre-vacunacion", paste("etapa", 1:5))[findInterval(f_test, cortes) + 1L], mf$niveles$etapa_vacunacion)
  dia <- f_test - as.integer(mf$FECHA_0); dia <- (dia %/% 7L) * 7L + 3L
  dep <- match(niveles$departamento[datos$departamento[idx_test]], mf$niveles$departamento)
  etn <- match(niveles$etnia[datos$etnia[idx_test]], mf$niveles$etnia)
  # Se agrupa por los predictores del modelo con fases
  clave <- paste(datos$edad[idx_test], datos$sexom[idx_test], dia, dep, etn, et)
  u <- unique(clave); g <- match(clave, u); pr <- match(u, clave)
  gf <- data.frame(n = tabulate(g, length(u)), k = tabulate(g[datos$murio[idx_test] == 1L], length(u)))
  Bf <- mf$beta[sample(nrow(mf$beta), min(DRAWS_PRED, nrow(mf$beta))), , drop = FALSE]
  pf <- numeric(length(u))
  for (i in split(seq_along(u), ceiling(seq_along(u) / 20000))) {
    j <- pr[i]
    E <- cbind(1, datos$edad[idx_test][j] / 10, datos$sexom[idx_test][j], dia[j] / 30.4375) %*%
         t(Bf[, c(1, mf$idx_num), drop = FALSE])
    E <- E + rbind(0, t(Bf[, mf$idx_cat$departamento]))[dep[j], , drop = FALSE] +
             rbind(0, t(Bf[, mf$idx_cat$etnia]))[etn[j], , drop = FALSE] +
             rbind(0, t(Bf[, mf$idx_cat$etapa_vacunacion]))[et[j], , drop = FALSE]
    pf[i] <- rowMeans(plogis(E))
  }
  comp <- rbind(pre_post = eval_tab["prueba", ],
                fases = c(clasif(gf, pf), AUC = roc(pf, gf$k, gf$n)$auc, lpd_por_caso = lpd(gf, pf) / sum(gf$n)))
  dif_lpd <- lpd(gf, pf) - lpd(test, p_test)
  cat("\nComparación en la misma prueba:\n"); print(round(comp, 4))
  cat(sprintf("lpd(fases) - lpd(pre_post) = %.1f  (> 0 favorece al modelo con fases)\n", dif_lpd))
}

# ---- 7. Guardar ----------------------------------------------------------------
dir.create("salida", showWarnings = FALSE)
saveRDS(list(beta = beta, niveles = niveles, nombres = nombres, medias = medias, FECHA_CORTE = FECHA_CORTE,
             N = sum(train$n), seed = SEED, diagnosticos = resumen_diag, diagnosticos_hmc = diag_hmc,
             coeficientes = tab_coef, estandar = estandar, evaluacion = eval_tab, comparacion = comp), MODELO_RDS)
message("Draws guardados en ", MODELO_RDS)

# ---- 8. PDF ------------------------------------------------------------------
fuente <- if (nzchar(Sys.which("fc-list")) && length(system2("fc-list", shQuote(FUENTE), stdout = TRUE)) > 0) FUENTE else "serif"
cairo_pdf(REPORTE_PDF, width = 11, height = 8.5, family = fuente, onefile = TRUE)
f_ <- function(x, d = 3) formatC(x, format = "f", digits = d)
fic <- function(v, d = 3, suf = "") sprintf("%s%s [%s, %s]", f_(v[1], d), suf, f_(v[2], d), f_(v[3], d))
pagina_texto <- function(titulo, lineas, cex = 1, dy = 0.034, mono = FALSE) {
  par(mfrow = c(1, 1), mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0)); plot.new()
  text(0.5, 0.95, titulo, cex = 1.5, font = 2)
  text(0.05, 0.88 - (seq_along(lineas) - 1) * dy, lineas, adj = c(0, 1), cex = cex,
       family = if (mono) "mono" else fuente)
}

# Página 1: modelo, datos y diagnósticos
pagina_texto("Modelo pre / pos-vacunación (sin fecha de notificación)", c(
  "logit(π) = b0 + b1·edad/10 + b2·sexo + γ(departamento) + δ(etnia) + φ·post",
  sprintf("post = 1 si el caso se notificó desde el %s (apertura de la etapa 1): las etapas 1 a 5 forman un solo periodo.",
          format(FECHA_CORTE, "%d-%m-%Y")),
  "El modelo no incluye la fecha de notificación: φ compara los dos periodos completos.",
  "",
  sprintf("Datos: %s casos (%s a %s). Pre-vacunación: %s; pos-vacunación: %s.", miles(n_total),
          format(fecha_rango[1], "%d-%m-%Y"), format(fecha_rango[2], "%d-%m-%Y"),
          miles(sum(datos$post == 0)), miles(sum(datos$post == 1))),
  sprintf("Entrenamiento: %s casos en %s grupos. Prueba: %s casos (la misma que el modelo con fases).",
          miles(sum(train$n)), miles(nrow(train)), miles(sum(test$n))),
  "",
  "Priors: b0c ~ N(logit 0.025, 1²); b1, b2 ~ N(0, (2.5/sd)²); γ, δ, φ ~ N(0, 1.5²).",
  "",
  sprintf("Stan (NUTS): %d cadenas, %d de calentamiento + %d draws cada una (%s draws), %.0f s.", CHAINS, WARMUP,
          SAMPLING, miles(nrow(beta)), seg),
  sprintf("Diagnósticos: R-hat máximo %s; ESS bulk mínimo %s; ESS tail mínimo %s; divergencias %d; tope de profundidad %d.",
          f_(diag_hmc[["rhat_max"]], 4), miles(round(diag_hmc[["ess_bulk_min"]])), miles(round(diag_hmc[["ess_tail_min"]])),
          diag_hmc[["divergencias"]], diag_hmc[["tope_profundidad"]]),
  "",
  "Lectura de φ: exp(φ) es cuántas veces cambian los odds de morir en el periodo pos-vacunación respecto al",
  "pre-vacunación, con la misma edad, sexo, departamento y etnia. Sin tendencia en el tiempo, φ recoge todo lo que",
  "cambió entre los periodos (vacunación, variantes, tratamientos, UCI, pruebas): es un efecto del periodo,",
  "no de la vacuna en cada persona (el dataset no dice quién estaba vacunado)."), cex = 1)

# Página 2: efecto del periodo
par(mfrow = c(1, 2), mar = c(5, 5, 5, 2), oma = c(0, 0, 2.5, 0), las = 1)
orp <- exp(phi)
h <- hist(orp, breaks = 40, plot = FALSE); dd <- density(orp, adjust = 1.2)
plot(h, freq = FALSE, col = "#9DB4D9", border = "white", ylim = c(0, max(h$density, dd$y) * 1.1),
     main = "Posterior de exp(φ)", xlab = "Razón de odds pos vs. pre", ylab = "Densidad", cex.main = 1.3)
lines(dd, col = "#1F4E9A", lwd = 2.5)
abline(v = tab_coef["post", c("OR.media", "OR.inf", "OR.sup")], col = "#D62728", lty = c(1, 2, 2), lwd = 2)
mtext(fic(tab_coef["post", 4:6], 3), side = 3, line = 0.3)
vals <- rbind(estandar["pre", ], estandar["pos", ])
bp <- barplot(vals[, "media"], names.arg = c("Pre-vacunación", "Pos-vacunación"), col = c("#7F7F7F", "#55A868"),
              ylim = c(0, max(vals[, "sup"], cruda) * 1.25), ylab = "Probabilidad de morir (%)",
              main = "Letalidad estandarizada", border = NA, cex.main = 1.3)
arrows(bp, vals[, "inf"], bp, vals[, "sup"], angle = 90, code = 3, length = 0.08, lwd = 2)
points(bp, cruda, pch = 4, cex = 1.6, lwd = 2.5)
text(bp, vals[, "media"] / 2, sprintf("%s %%", f_(vals[, "media"], 2)), font = 2, col = "white", cex = 1.3)
legend("topright", bg = "white", pch = c(NA, 4), lty = c(1, NA), lwd = 2,
       legend = c("estandarizada (IC 95 %)", "cruda (entrenamiento)"))
mtext(c(sprintf("Mismos %s casos en los dos periodos.", miles(N_ESTANDAR)),
        sprintf("Diferencia: %s pp; riesgo relativo: %s", fic(estandar["diferencia_pp", ], 2),
                fic(estandar["riesgo_relativo", ], 3))), side = 1, line = c(3, 4), cex = 0.85)
mtext("Efecto del periodo pos-vacunación", outer = TRUE, line = 0.5, cex = 1.4, font = 2)

# Página 3: tabla de coeficientes (numéricos, etnia y periodo)
sel <- c("(Intercept)", "edad_10", "sexom", grep("^etnia", rownames(tab_coef), value = TRUE), "post")
pagina_texto("Coeficientes (media del posterior e IC 95 %)", c(
  sprintf("%-34s %-26s %-24s %8s", "parámetro", "coeficiente", "exp(coeficiente)", "P(> 0)"),
  strrep("-", 96),
  sprintf("%-34s %-26s %-24s %8s", sel, sapply(sel, function(s) fic(tab_coef[s, 1:3], 3)),
          sapply(sel, function(s) if (s == "(Intercept)") "---" else fic(tab_coef[s, 4:6], 3)),
          f_(tab_coef[sel, "P_pos"], 3)),
  "",
  "Los 32 coeficientes de departamento están en la página siguiente."), cex = 0.85, dy = 0.04, mono = TRUE)

# Página 4: departamentos
dep_n <- grep("^departamento", rownames(tab_coef), value = TRUE)
r <- tab_coef[dep_n, ]; n <- nrow(r); y <- rev(seq_len(n))
par(mfrow = c(1, 1), mar = c(5, 11, 4, 8), oma = c(0, 0, 0, 0), las = 1)
plot(r[, "OR.media"], y, log = "x", xlim = range(r[, c("OR.inf", "OR.sup")], 1), ylim = c(0.5, n + 0.5), yaxt = "n",
     pch = 19, col = "#1F4E9A", xlab = "Razón de odds (escala log)", ylab = "",
     main = "Departamentos: exp(γ) respecto a Bogotá")
abline(v = 1, lty = 2, col = "grey40"); abline(h = y, col = "grey93")
segments(r[, "OR.inf"], y, r[, "OR.sup"], y, lwd = 2.5, col = "#1F4E9A"); points(r[, "OR.media"], y, pch = 19, col = "#1F4E9A")
mtext(sub("departamento: ", "", dep_n), side = 2, at = y, line = 0.6, adj = 1, cex = 0.8)
mtext(sprintf("%.2f [%.2f, %.2f]", r[, "OR.media"], r[, "OR.inf"], r[, "OR.sup"]), side = 4, at = y, line = 0.5,
      adj = 0, cex = 0.7, family = "mono")

# Página 5: evaluación
par(mfrow = c(1, 2), mar = c(5, 5, 4, 2), oma = c(0, 0, 2.5, 0), las = 1)
plot(NA, xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i", xlab = "Tasa de falsos positivos",
     ylab = "Sensibilidad", main = "Curva ROC (prueba)")
abline(h = seq(0, 1, 0.2), v = seq(0, 1, 0.2), col = "grey90"); abline(0, 1, lty = 2, col = "grey50")
lines(roc_train$fpr, roc_train$tpr, col = "#E08A1E", lwd = 2, lty = 3)
lines(roc_test$fpr, roc_test$tpr, col = "#1F4E9A", lwd = 2.5)
et <- eval_tab["prueba", ]
points(1 - et[["especificidad"]], et[["sensibilidad"]], pch = 21, bg = "#2CA02C", cex = 1.6)
text(1 - et[["especificidad"]], et[["sensibilidad"]], sprintf("corte %g", CUTOFF), pos = 4)
legend("bottomright", bg = "white", col = c("#1F4E9A", "#E08A1E", "grey50"), lty = c(1, 3, 2), lwd = c(2.5, 2, 1),
       legend = c(sprintf("Prueba: AUC = %.4f", roc_test$auc), sprintf("Entrenamiento: AUC = %.4f", roc_train$auc), "Azar"))
par(mar = c(0, 0, 4, 0)); plot.new(); title("Clasificación y comparación", cex.main = 1.2)
lin <- c(sprintf("Corte %g, muestra de prueba:", CUTOFF),
         sprintf("  VP %s   FN %s", miles(et[["VP"]]), miles(et[["FN"]])),
         sprintf("  FP %s   VN %s", miles(et[["FP"]]), miles(et[["VN"]])),
         sprintf("  sensibilidad %s %%   especificidad %s %%", f_(100 * et[["sensibilidad"]], 1), f_(100 * et[["especificidad"]], 1)),
         sprintf("  exactitud %s %%   lpd por caso %s", f_(100 * et[["exactitud"]], 1), f_(et[["lpd_por_caso"]], 5)))
if (!is.null(comp)) lin <- c(lin, "", "Misma prueba, modelo con fases (fecha + etapas 1-5):",
  sprintf("  AUC %s vs. %s (pre/pos)", f_(comp["fases", "AUC"], 4), f_(comp["pre_post", "AUC"], 4)),
  sprintf("  sensibilidad %s %% vs. %s %%", f_(100 * comp["fases", "sensibilidad"], 1), f_(100 * comp["pre_post", "sensibilidad"], 1)),
  sprintf("  especificidad %s %% vs. %s %%", f_(100 * comp["fases", "especificidad"], 1), f_(100 * comp["pre_post", "especificidad"], 1)),
  sprintf("  lpd(fases) − lpd(pre/pos) = %s", formatC(dif_lpd, format = "f", digits = 1, big.mark = " ")),
  "  (> 0: el modelo con fases predice mejor)")
text(0.02, 0.95 - (seq_along(lin) - 1) * 0.055, lin, adj = c(0, 1), cex = 0.95)
mtext("Evaluación en la muestra de prueba", outer = TRUE, line = 0.5, cex = 1.4, font = 2)
dev.off()
message("PDF guardado en ", REPORTE_PDF)
