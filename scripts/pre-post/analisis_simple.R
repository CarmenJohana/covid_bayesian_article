# Regresión logística bayesiana: ¿cambió la probabilidad de morir por COVID-19 en Colombia
# después de iniciar la vacunación? Correr desde la carpeta scripts/pre-post.
library(cmdstanr)

# ---- 1. Datos ------------------------------------------------------------------
por_frecuencia <- function(x) factor(x, levels = names(sort(table(x), decreasing = TRUE)))
crudo <- readRDS("../datos_modelo.rds")
datos <- data.frame(
  murio        = crudo$y,
  edad         = crudo$edad_anios,
  sexo         = as.integer(crudo$sexo == "m"),                     # 1 = masculino
  departamento = por_frecuencia(as.character(crudo$departamento)),  # referencia: Bogotá
  etnia        = por_frecuencia(as.character(crudo$etnia)),         # referencia: otro
  post         = as.integer(crudo$fecha_de_notificacion >= as.Date("2021-02-17")))

# ---- 2. Prueba (1 000 000 casos) y entrenamiento (el resto) -----------------------
set.seed(84735); orden <- sample.int(nrow(datos))      # misma partición que el artículo
prueba        <- datos[orden[1:1e6], ]
entrenamiento <- datos[orden[-(1:1e6)], ]

# Casos con los mismos predictores se agrupan: n casos, k muertes (misma verosimilitud)
agrupar <- function(d) {
  clave <- paste(d$edad, d$sexo, d$post, d$departamento, d$etnia)
  g <- d[!duplicated(clave), c("edad", "sexo", "departamento", "etnia", "post")]
  conteo <- rowsum(cbind(n = 1L, k = d$murio), clave, reorder = FALSE)
  cbind(g, n = conteo[, "n"], k = conteo[, "k"])
}
g_ent <- agrupar(entrenamiento); g_pru <- agrupar(prueba)

# Matriz de diseño: edad en décadas, sexo, indicadoras de departamento y etnia, periodo
diseno <- function(g) model.matrix(~ I(edad / 10) + sexo + departamento + etnia + post, g)

# ---- 3. Modelo en Stan ---------------------------------------------------------
X <- diseno(g_ent)[, -1]                          # sin la columna del intercepto
medias <- colSums(X * g_ent$n) / sum(g_ent$n)     # se centran los predictores
sd_prior <- c(2.5 / sd(entrenamiento$edad / 10), 2.5 / sd(entrenamiento$sexo),  # N(0, (2.5 / sd)^2)
              rep(1.5, ncol(X) - 2))              # departamento, etnia y periodo: N(0, 1.5^2)

modelo <- cmdstan_model(write_stan_file("
data {
  int G; int P; array[G] int n; array[G] int k;
  matrix[G, P] Xc; vector[P] medias; vector[P] sd_prior;
}
parameters { real b0c; vector[P] b; }
model {
  b0c ~ normal(logit(0.025), 1);    // log-odds de un caso promedio: letalidad a priori 2.5 %
  b ~ normal(0, sd_prior);
  k ~ binomial_logit_glm(n, Xc, b0c, b);
}
generated quantities { real b0 = b0c - dot_product(medias, b); }  // intercepto sin centrar
"))

ajuste <- modelo$sample(
  data = list(G = nrow(X), P = ncol(X), n = g_ent$n, k = g_ent$k,
              Xc = sweep(X, 2, medias), medias = medias, sd_prior = sd_prior),
  seed = 84735, chains = 4, parallel_chains = 4, iter_warmup = 500, iter_sampling = 1000)

ajuste$diagnostic_summary()                                                 # divergencias
summary(ajuste$summary(c("b0c", "b"), "rhat", "ess_bulk")[, c("rhat", "ess_bulk")])  # convergencia

# ---- 4. Coeficientes: media, IC 95 % y razón de odds ----------------------------
beta <- ajuste$draws(c("b0", "b"), format = "matrix")
colnames(beta) <- colnames(diseno(g_ent))
resumen <- function(x) c(media = mean(x), quantile(x, c(0.025, 0.975)))
print(round(cbind(coef = t(apply(beta, 2, resumen)), OR = t(apply(exp(beta), 2, resumen))), 3))

# ---- 5. Evaluación con la cota 0.05 -------------------------------------------
set.seed(84736); B <- beta[sample(nrow(beta), 1000), ]   # 1000 draws del posterior
prob <- function(g) plogis(diseno(g) %*% t(B))    # grupos x draws

evaluar <- function(g, p, cota = 0.05) {
  vivos <- g$n - g$k
  VP <- sum(g$k[p >= cota]); FN <- sum(g$k[p < cota]); FP <- sum(vivos[p >= cota]); VN <- sum(vivos[p < cota])
  c(VP = VP, FN = FN, FP = FP, VN = VN, falsos_neg = FN / (VP + FN), falsos_pos = FP / (FP + VN),
    exactitud = (VP + VN) / sum(g$n))
}
roc <- function(g, p) {                           # se ordena de mayor a menor probabilidad
  o <- order(p, decreasing = TRUE)
  tpr <- c(0, cumsum(g$k[o]) / sum(g$k))
  fpr <- c(0, cumsum((g$n - g$k)[o]) / sum(g$n - g$k))
  list(auc = sum(diff(fpr) * (head(tpr, -1) + tail(tpr, -1)) / 2),
       youden = c(Inf, p[o])[which.max(tpr - fpr)])
}
p_pru <- rowMeans(prob(g_pru)); p_ent <- rowMeans(prob(g_ent))   # media posterior de pi por grupo
rbind(prueba = evaluar(g_pru, p_pru), entrenamiento = evaluar(g_ent, p_ent))
roc(g_pru, p_pru); roc(g_ent, p_ent)$auc         # AUC y cota de Youden
auc_draws <- apply(diseno(g_pru) %*% t(B[1:400, ]), 2, function(e) roc(g_pru, e)$auc)
quantile(auc_draws, c(0.025, 0.975))              # IC 95 % del AUC

# ---- 6. Reducción en la probabilidad de morir por rango de edad ---------------------
# Mismos casos de cada rango; solo cambia el periodo (todos en pre vs. todos en pos)
todos <- rbind(g_ent, g_pru)
rango <- cut(todos$edad, c(seq(0, 90, 10), Inf), right = FALSE)
cambio <- sapply(split(todos, rango), function(g) {
  dif <- colSums((prob(transform(g, post = 1)) - prob(transform(g, post = 0))) * g$n) / sum(g$n)
  100 * resumen(dif)                              # pos - pre, en puntos porcentuales
})
round(t(cambio), 3)
