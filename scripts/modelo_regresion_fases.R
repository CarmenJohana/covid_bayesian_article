# =============================================================================
# MODELO DE REGRESIÓN CON FASES DE VACUNACIÓN (modelo_regresion_fases.R)
#   Regresión logística bayesiana en R BASE (sin paquetes). Es el modelo extendido más
#   una variable categórica: la ETAPA del Plan Nacional de Vacunación vigente en la fecha
#   de notificación del caso.
#   Probabilidad de morir por COVID-19 ~ edad + sexo + fecha de notificación
#                                        + departamento + pertenencia étnica
#                                        + etapa de vacunación
#
# Etapas (fecha de apertura oficial, Ministerio de Salud; ver FECHAS_ETAPAS):
#   pre-vacunacion  antes del 17-feb-2021 (referencia)
#   etapa 1  desde 17-feb-2021  (80+ años y salud de primera línea)
#   etapa 2  desde 06-mar-2021  (Res. 303: 60-79 años y resto del personal de salud)
#   etapa 3  desde 21-may-2021  (Res. 652: 16-59 con comorbilidades, docentes, FF.MM.)
#   etapa 4  desde 18-jun-2021  (Res. 816: cuidadores y ocupaciones de riesgo)
#   etapa 5  desde 14-jul-2021  (Res. 1022: resto de la población de 12 años y más)
#   Son fechas de APERTURA: el avance real varió por departamento y las etapas se solaparon.
#
# Cómo leer su efecto: el modelo ya tiene una tendencia lineal en el tiempo (b3*meses).
# exp(efecto de la etapa) es cuánto cambian los odds en esa etapa respecto a lo que daría
# esa recta, comparado con el periodo pre-vacunación, con la misma edad, sexo, departamento
# y etnia. Es un efecto del PERIODO: no distingue la vacuna de otras cosas que cambiaron a
# la vez (variantes, tratamientos, ocupación de UCI, ...), y el dataset no dice quién estaba
# vacunado.
#
#   Y = 1 si el caso murió por COVID (estado == "fallecido"), 0 si no
#   Predictores:
#     edad_anios             -> edad_10 = edad en décadas
#     sexo                   -> sexom   = 1 si "m", 0 si "f"
#     fecha_de_notificacion  -> meses   = meses desde la primera notificación
#     nombre_departamento    -> categórica (referencia: el departamento con más casos)
#     pertenencia_etnica     -> categórica (referencia: 6 = "otro")
#
# Modelo (Bayes Rules! cap. 13):
#   Y_i | beta ~ Bern(pi_i)
#   log(pi_i / (1 - pi_i)) = b0 + b1*edad_10 + b2*sexom + b3*meses
#                            + gamma_dep[departamento_i] + delta_etn[etnia_i] + phi_etapa[etapa_i]
#   Cada variable categórica entra con una variable indicadora (0/1) por nivel, salvo el de
#   referencia (su coeficiente es 0). exp(gamma_l) = cuántas veces cambian los odds en el
#   departamento l respecto al de referencia, con la misma edad, sexo, fecha y etnia.
#
#   Priors:
#     b0c ~ N(logit(PRIOR_CFR), 1^2)             intercepto centrado (caso "promedio")
#     b1..b3 ~ N(0, (2.5 / sd(x_j))^2)            débilmente informativos (como antes)
#     gamma_l, delta_l, phi_l ~ N(0, PRIOR_SD_CATEGORIAS^2)
#       Con sd = 1.5, el 95 % del prior permite que una categoría multiplique los odds
#       entre e^-3 ≈ 0.05 y e^3 ≈ 20 respecto a la referencia: amplio, pero evita valores
#       absurdos en niveles con pocos casos (p. ej. un departamento pequeño sin muertes).
#
# tipo_de_recuperacion NO se usa: solo se llena cuando la persona se recuperó y está vacía
#   para quienes murieron, así que delata el desenlace ("fuga de información").
#
# Igual que el modelo simple, los casos con la misma combinación de predictores se agrupan:
#   prod_{i en g} pi_g^y_i (1 - pi_g)^(1 - y_i) = pi_g^k_g (1 - pi_g)^(n_g - k_g)
#   (verosimilitud Binomial, posterior idéntico, mucha menos memoria).
#
# Muestreo del posterior: Metropolis-Hastings (Bayes Rules! cap. 7). Con ~45 parámetros un
# paseo aleatorio solo se mueve muy despacio, así que cada iteración hace dos pasos de MH:
#   1) un paso "independiente": propuesta t multivariada centrada en la moda del posterior
#      (el independence sampler del cap. 7); con muchos datos el posterior es casi normal y
#      este paso acepta a menudo y da muestras casi independientes;
#   2) un paso de paseo aleatorio, que mantiene la cadena moviéndose si el paso 1 falla
#      (p. ej. con N pequeño y categorías con pocos datos).
#   Los dos pasos son Metropolis-Hastings válidos, así que su combinación también lo es.
#
# Salida:
#   - resultados en la consola
#   - informe PDF (salida/reporte_regresion_extendida.pdf)
#   - draws del posterior (salida/modelo_regresion_extendida.rds)
#   - si existe el modelo simple (salida/modelo_logistico_bayes_base.rds), una comparación
#     de ambos modelos en la misma muestra de prueba
# =============================================================================

# ---- 0. Configuración (cambia esto) -----------------------------------------
N          <- Inf        # casos para entrenar (Inf = todos los que no se reservan para prueba)
N_TEST     <- 1000000    # casos al azar reservados para PROBAR el modelo; 0 = sin prueba
DATA_CSV   <- "salida/dataset_limpio.csv"
DATA_RDS   <- "salida/dataset_limpio.rds"
DATOS_CACHE <- "salida/datos_modelo_extendido.rds"  # archivo pequeño con solo las columnas necesarias
REPORTE_PDF <- "salida/reporte_regresion_fases.pdf"
MODELO_RDS  <- "salida/modelo_regresion_fases.rds"
MODELO_EXT_RDS <- "salida/modelo_regresion_extendida.rds"  # modelo extendido, para comparar (opcional)
MODELO_SIMPLE_RDS <- "salida/modelo_logistico_bayes_base.rds"  # para comparar (opcional)
BLOQUE_CSV <- 500000     # filas por bloque al leer el CSV
FECHA_SEMANAL <- TRUE    # agrupa la fecha por semana (centro de la semana): ~2.5 veces menos grupos.
                         # El efecto de la fecha es pequeño por día, así que el cambio es despreciable.
                         # FALSE = fecha exacta por día (más lento).
SEED       <- 84735
CHAINS     <- 4
ITER       <- 1000       # iteraciones por cadena
WARMUP     <- 200        # primeras iteraciones de cada cadena que se descartan
CUTOFF     <- 0.05       # corte de clasificación
PRIOR_CFR  <- 0.025      # prior: probabilidad de morir de un caso "promedio"
PRIOR_SD_INTERCEPT  <- 1
PRIOR_SCALE         <- 2.5   # predictores numéricos: sd del prior = 2.5 / sd(x)
PRIOR_SD_CATEGORIAS <- 1.5   # niveles de las variables categóricas
GL_PROPUESTA <- 5        # grados de libertad de la t de la propuesta independiente
DRAWS_PRED <- 300        # draws del posterior para la pi media de cada grupo (clasificación)
NUCLEOS    <- NA         # núcleos para correr las cadenas en paralelo (NA = automático; 1 = sin paralelo)
MOSTRAR_EN_PANTALLA <- TRUE

# Inicio de cada etapa del Plan Nacional de Vacunación (fecha de apertura oficial)
FECHAS_ETAPAS <- c("etapa 1" = "2021-02-17", "etapa 2" = "2021-03-06", "etapa 3" = "2021-05-21",
                   "etapa 4" = "2021-06-18", "etapa 5" = "2021-07-14")
NIVEL_PREVIO  <- "pre-vacunacion"   # casos notificados antes de la etapa 1 (referencia)  # dibujar también en pantalla (los gráficos siempre van al PDF)

# Caso nuevo a predecir. Si un nombre no existe en los datos se usa el nivel de referencia.
NUEVO_CASO <- data.frame(edad_anios = 70, sexo = "m", fecha = as.Date("2021-06-01"),
                         departamento = "bogota", etnia = "otro")
# Gráfico probabilidad vs fecha
EDADES_FECHA <- c(30, 50, 70)
SEXO_FECHA   <- "m"

RNGkind("L'Ecuyer-CMRG")   # generador que da secuencias aleatorias independientes a cada cadena en paralelo
set.seed(SEED)
t_inicio_total <- Sys.time()
dir.create(dirname(REPORTE_PDF), showWarnings = FALSE, recursive = TRUE)

en_pantalla <- function(dibujo) {   # dibuja en pantalla sin detener el script si el panel es pequeño
  if (!MOSTRAR_EN_PANTALLA) return(invisible(NULL))
  tryCatch(dibujo(), error = function(e) {
    message("  (gráfico no mostrado en pantalla: ", conditionMessage(e),
            ". Agranda el panel Plots; está en el PDF de todos modos.)")
  })
  invisible(NULL)
}
miles <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
# Suma de x por código (1..L), devolviendo un vector de largo L (0 donde no hay filas)
suma_por <- function(x, codigo, L) {
  s <- rowsum(as.numeric(x), codigo)
  out <- numeric(L); out[as.integer(rownames(s))] <- s[, 1]; out
}

ETNIAS <- c("1" = "indigena", "2" = "rom", "3" = "raizal", "4" = "palenquero",
            "5" = "negro afrocolombiano", "6" = "otro")

# ---- 1. Carga de datos (poca memoria) ---------------------------------------
COLS <- c("estado", "sexo", "edad_anios", "fecha_de_notificacion",
          "nombre_departamento", "pertenencia_etnica")

compactar <- function(b) {
  edad  <- as.numeric(b$edad_anios)
  fecha <- as.integer(as.Date(as.character(b$fecha_de_notificacion)))   # días desde 1970-01-01
  # estado NA = murió por OTRA causa ("N/A" en la fuente): se excluye, igual que en el modelo simple
  ok <- !is.na(b$estado) & !is.na(edad) & !is.na(fecha) & b$sexo %in% c("f", "m") &
        edad >= 0 & edad <= 110
  dep  <- as.character(b$nombre_departamento[ok]); dep[is.na(dep)] <- "sin dato"
  etn  <- unname(ETNIAS[as.character(b$pertenencia_etnica[ok])]); etn[is.na(etn)] <- "sin dato"
  list(murio = as.integer(b$estado[ok] == "fallecido"), edad = edad[ok],
       sexom = as.integer(b$sexo[ok] == "m"), fecha = fecha[ok],
       departamento = dep, etnia = etn)
}
unir <- function(partes) lapply(setNames(nm = names(partes[[1]])),
                                function(v) unlist(lapply(partes, `[[`, v), use.names = FALSE))

leer_csv_por_bloques <- function(ruta) {
  encabezado <- names(read.csv(ruta, nrows = 1, check.names = FALSE))
  faltan <- setdiff(COLS, encabezado)
  if (length(faltan) > 0) stop("Columnas que no están en el CSV: ", paste(faltan, collapse = ", "))
  clases <- ifelse(encabezado %in% COLS, "character", "NULL")      # "NULL" = no leer esa columna
  con <- file(ruta, open = "r"); on.exit(close(con))
  invisible(readLines(con, n = 1L))
  partes <- list(); leidas <- 0
  repeat {
    lineas <- readLines(con, n = BLOQUE_CSV, encoding = "UTF-8", warn = FALSE)
    lineas <- lineas[lineas != ""]
    if (length(lineas) == 0) break
    b <- read.csv(text = lineas, header = FALSE, col.names = encabezado, colClasses = clases,
                  na.strings = c("NA", ""), check.names = FALSE, encoding = "UTF-8")
    partes[[length(partes) + 1]] <- compactar(b)
    leidas <- leidas + length(lineas)
    message("  leídas ", miles(leidas), " filas")
    rm(lineas, b); invisible(gc())
  }
  unir(partes)
}

if (file.exists(DATOS_CACHE)) {
  message("Leyendo ", DATOS_CACHE, " ...")
  datos <- readRDS(DATOS_CACHE)
} else {
  if (file.exists(DATA_CSV)) {
    message("Leyendo ", DATA_CSV, " en bloques de ", miles(BLOQUE_CSV), " filas ...")
    datos <- leer_csv_por_bloques(DATA_CSV)
  } else if (file.exists(DATA_RDS)) {
    message("Leyendo ", DATA_RDS, " ...")
    datos <- compactar(readRDS(DATA_RDS)[COLS])
  } else {
    stop("No se encontró ", DATA_CSV, " ni ", DATA_RDS, ". Corrige las rutas arriba.")
  }
  invisible(gc())
  saveRDS(datos, DATOS_CACHE)
  message("Columnas del modelo guardadas en ", DATOS_CACHE, " (las próximas corridas serán rápidas)")
}

# Variables categóricas: códigos enteros 1..L, el 1 es la referencia
VARS_CAT <- c("departamento", "etnia")
datos$tipo_recuperacion <- NULL     # por si la caché viene de una versión anterior
codificar <- function(x, referencia = NULL) {
  niveles <- names(sort(table(x), decreasing = TRUE))       # el más frecuente primero
  if (!is.null(referencia) && referencia %in% niveles) niveles <- c(referencia, setdiff(niveles, referencia))
  list(codigo = match(x, niveles), niveles = niveles)
}
niveles <- list()
for (v in VARS_CAT) {
  enc <- codificar(datos[[v]], referencia = if (v == "etnia") "otro" else NULL)
  datos[[v]] <- enc$codigo
  niveles[[v]] <- enc$niveles
}
L_cat <- vapply(niveles, length, integer(1))

n_total <- length(datos$murio)
FECHA_0 <- as.Date(min(datos$fecha))

# Etapa de vacunación según la fecha de notificación EXACTA (antes de agrupar por semana).
# Orden cronológico; solo se guardan las etapas que aparecen en los datos.
cortes_etapa <- as.integer(as.Date(FECHAS_ETAPAS))
etapa_de_fecha_int <- function(f) findInterval(f, cortes_etapa) + 1L   # 1 = pre-vacunación
todas_etapas <- c(NIVEL_PREVIO, names(FECHAS_ETAPAS))
cod_bruto <- etapa_de_fecha_int(datos$fecha)
presentes <- sort(unique(cod_bruto))
niveles$etapa_vacunacion <- todas_etapas[presentes]
datos$etapa_vacunacion <- match(cod_bruto, presentes)
rm(cod_bruto)
if (niveles$etapa_vacunacion[1] != NIVEL_PREVIO)
  warning("No hay casos antes de la etapa 1: la referencia será '", niveles$etapa_vacunacion[1], "'")
VARS_CAT <- c(VARS_CAT, "etapa_vacunacion")
L_cat <- vapply(niveles, length, integer(1))
# Etapa de una fecha (Date) cualquiera, como código del modelo (NA si esa etapa no está en los datos)
etapa_de_fecha <- function(fecha) {
  match(todas_etapas[etapa_de_fecha_int(as.integer(as.Date(fecha)))], niveles$etapa_vacunacion)
}
tab_etapa <- table(factor(niveles$etapa_vacunacion[datos$etapa_vacunacion], levels = niveles$etapa_vacunacion))
cat("Casos por etapa de vacunación (según fecha de notificación):\n"); print(tab_etapa)

datos$dia <- datos$fecha - min(datos$fecha)
datos$fecha <- NULL
if (FECHA_SEMANAL) datos$dia <- (datos$dia %/% 7L) * 7L + 3L     # centro de la semana
invisible(gc())
cat(sprintf("Filas utilizables: %s | muertes por COVID: %.2f%% | primera notificación: %s\n",
            miles(n_total), 100 * mean(datos$murio), FECHA_0))
for (v in VARS_CAT) cat(sprintf("  %s: %d niveles (referencia: '%s')\n", v, L_cat[[v]], niveles[[v]][1]))

# ---- 2. Prueba / entrenamiento y agrupación ---------------------------------
# Mismo procedimiento y semilla que el modelo simple: con los mismos datos, la muestra de
# prueba es la misma, y la comparación de la sección 10 es justa.
orden    <- sample.int(n_total)
n_test   <- min(N_TEST, n_total - 1)
idx_test <- orden[seq_len(n_test)]
resto    <- orden[(n_test + 1):n_total]
idx_train <- resto[seq_len(min(N, length(resto)))]
rm(orden, resto)

edades_unicas <- sort(unique(datos$edad))
codigo_edad   <- match(datos$edad, edades_unicas) - 1L
n_dias        <- max(datos$dia) + 1

# Agrupa las filas de `i` con la misma (edad, sexo, día, categorías): n = casos, k = muertes
agrupar <- function(i) {
  clave <- (codigo_edad[i] * 2 + datos$sexom[i]) * n_dias + datos$dia[i]
  for (v in VARS_CAT) clave <- clave * L_cat[[v]] + (datos[[v]][i] - 1)
  u <- unique(clave)
  g <- match(clave, u)
  primera <- i[match(u, clave)]
  gr <- data.frame(edad_anios = datos$edad[primera], sexom = datos$sexom[primera],
                   dia = datos$dia[primera])
  for (v in VARS_CAT) gr[[v]] <- datos[[v]][primera]
  gr$n <- tabulate(g, length(u))
  gr$k <- tabulate(g[datos$murio[i] == 1L], length(u))
  gr
}

train <- agrupar(idx_train)
test  <- if (n_test > 0) agrupar(idx_test) else NULL
rm(idx_train, idx_test, datos, codigo_edad); invisible(gc())

cat(sprintf("Entrenamiento: %s casos (muertes: %s) en %s grupos\n",
            miles(sum(train$n)), miles(sum(train$k)), miles(nrow(train))))
if (!is.null(test)) cat(sprintf("Prueba:        %s casos (muertes: %s) en %s grupos\n",
                                miles(sum(test$n)), miles(sum(test$k)), miles(nrow(test))))
if (sum(train$k) < 30) warning("Muy pocas muertes en el entrenamiento: aumenta N.")

# ---- 3. Parámetros, diseño y priors -----------------------------------------
pred_mat <- function(edad_anios, sexom, dia) cbind(edad_10 = edad_anios / 10,
                                                   sexom   = sexom,
                                                   meses   = dia / 30.4375)

# Posición de cada parámetro en el vector theta
nombres_par <- c("intercepto_c", "edad_10", "sexom", "meses")
idx_num <- 2:4
idx_cat <- list()
for (v in VARS_CAT) {
  idx_cat[[v]] <- length(nombres_par) + seq_len(L_cat[[v]] - 1)
  nombres_par  <- c(nombres_par, paste0(v, ": ", niveles[[v]][-1]))
}
d <- length(nombres_par)

Xp <- pred_mat(train$edad_anios, train$sexom, train$dia)
w  <- train$n
centros <- colSums(Xp * w) / sum(w)
sds     <- sqrt(colSums(w * sweep(Xp, 2, centros)^2) / (sum(w) - 1))
Xn_c    <- sweep(Xp, 2, centros)                                  # numéricos centrados
pbar    <- lapply(setNames(nm = VARS_CAT), function(v) suma_por(w, train[[v]], L_cat[[v]]) / sum(w))
cod     <- lapply(setNames(nm = VARS_CAT), function(v) train[[v]])
kk <- train$k
nn <- train$n

prior_media <- c(qlogis(PRIOR_CFR), rep(0, d - 1))
prior_sd    <- c(PRIOR_SD_INTERCEPT, PRIOR_SCALE / sds, rep(PRIOR_SD_CATEGORIAS, d - 4))
names(prior_media) <- names(prior_sd) <- nombres_par
cat("\nPriors de los parámetros numéricos (media, sd):\n")
print(round(rbind(media = prior_media[1:4], sd = prior_sd[1:4]), 4))
cat(sprintf("Niveles de las categóricas: N(0, %g^2)\n", PRIOR_SD_CATEGORIAS))

# Para acelerar, las variables categóricas se combinan en UN código por grupo: cada
# combinación (departamento, etnia, ...) tiene su propio índice, y su efecto total es la suma
# de los efectos de sus niveles. Así se hace una sola búsqueda por grupo en vez de una por variable.
radios <- L_cat
cod_comb <- rep(1L, nrow(train))
for (v in VARS_CAT) cod_comb <- (cod_comb - 1L) * radios[[v]] + cod[[v]]
L_comb <- prod(radios)
niv_comb <- lapply(setNames(nm = VARS_CAT), function(v) {         # nivel de cada variable en cada combinación
  despues <- prod(radios[seq_along(VARS_CAT) > match(v, VARS_CAT)])
  ((seq_len(L_comb) - 1L) %/% despues) %% radios[[v]] + 1L
})
efecto_comb <- function(th) {      # intercepto + efecto de cada combinación (centrado)
  e <- rep(th[1], L_comb)
  for (v in VARS_CAT) {
    b <- th[idx_cat[[v]]]
    e <- e + c(0, b)[niv_comb[[v]]] - sum(pbar[[v]][-1] * b)
  }
  e
}

# Log-odds de cada grupo de entrenamiento con theta CENTRADO. Las indicadoras también se
# centran (se resta su proporción media), así b0c es el log-odds de un caso "promedio".
eta_centrado <- function(th) drop(Xn_c %*% th[idx_num]) + efecto_comb(th)[cod_comb]
# log(1 + e^eta): directo cuando no hay riesgo de desbordamiento, versión estable si lo hay
log1pexp <- function(eta) if (max(eta) < 30) log1p(exp(eta)) else pmax(eta, 0) + log1p(exp(-abs(eta)))
log_posterior <- function(th) {
  eta <- eta_centrado(th)
  sum(kk * eta) - sum(nn * log1pexp(eta)) + sum(dnorm(th, prior_media, prior_sd, log = TRUE))
}
gradiente <- function(th) {
  r  <- kk - nn * plogis(eta_centrado(th))
  sr <- sum(r)
  R  <- suma_por(r, cod_comb, L_comb)                             # residuo total por combinación
  g  <- numeric(d)
  g[1] <- sr
  g[idx_num] <- drop(crossprod(Xn_c, r))
  for (v in VARS_CAT) g[idx_cat[[v]]] <- suma_por(R, niv_comb[[v]], L_cat[[v]])[-1] - pbar[[v]][-1] * sr
  g - (th - prior_media) / prior_sd^2
}

# ---- 4. Chequeo predictivo del prior ----------------------------------------
prop_prior <- replicate(100, {
  th <- rnorm(d, prior_media, prior_sd)
  sum(rbinom(length(nn), nn, plogis(eta_centrado(th)))) / sum(nn)
})
grafico_prior <- function() {
  op <- par(mar = c(5, 4, 4, 1)); on.exit(par(op))
  hist(prop_prior, breaks = 20, col = "#C9D6EA", border = "white",
       main = "Predictivo del prior: proporción de muertes en 100 datasets simulados",
       xlab = "Proporción de muertes")
}
en_pantalla(grafico_prior)

# ---- 5. Simulación del posterior --------------------------------------------
# 5.1 Moda del posterior y curvatura (Hessiano numérico a partir del gradiente)
message("Buscando la moda del posterior ...")
opt <- optim(prior_media, function(th) -log_posterior(th), function(th) -gradiente(th),
             method = "BFGS", control = list(maxit = 2000))
if (opt$convergence != 0) warning("optim() no convergió al buscar la moda del posterior")
H <- optimHess(opt$par, function(th) -log_posterior(th), function(th) -gradiente(th))
Sigma <- solve((H + t(H)) / 2)           # covarianza aproximada del posterior
L     <- t(chol(Sigma))
moda  <- opt$par
ESCALA <- 2.38 / sqrt(d)

# log densidad (sin constante) de la propuesta t multivariada centrada en la moda
log_q <- function(th) {
  z <- forwardsolve(L, th - moda)
  -(GL_PROPUESTA + d) / 2 * log1p(sum(z^2) / GL_PROPUESTA)
}

# 5.2 Una cadena: en cada iteración, un paso independiente + un paso de paseo aleatorio
mh_cadena <- function(inicio, iter, titulo, barra = TRUE) {
  muestras <- matrix(NA_real_, iter, d, dimnames = list(NULL, nombres_par))
  th <- inicio; lp <- log_posterior(th); lq <- log_q(th)
  acept_ind <- 0; acept_rw <- 0
  if (barra) pb <- txtProgressBar(min = 0, max = iter, style = 3, width = 40)
  for (t in seq_len(iter)) {
    # Paso 1: independence sampler. Razón de MH = [f(prop) q(actual)] / [f(actual) q(prop)]
    prop <- moda + drop(L %*% rnorm(d)) * sqrt(GL_PROPUESTA / rchisq(1, GL_PROPUESTA))
    lp_p <- log_posterior(prop); lq_p <- log_q(prop)
    if (log(runif(1)) < (lp_p - lp) - (lq_p - lq)) {
      th <- prop; lp <- lp_p; lq <- lq_p; acept_ind <- acept_ind + 1
    }
    # Paso 2: paseo aleatorio (propuesta simétrica). Razón de MH = f(prop) / f(actual)
    prop <- th + ESCALA * drop(L %*% rnorm(d))
    lp_p <- log_posterior(prop)
    if (log(runif(1)) < lp_p - lp) {
      th <- prop; lp <- lp_p; lq <- log_q(th); acept_rw <- acept_rw + 1
    }
    muestras[t, ] <- th
    if (barra && t %% 50 == 0) setTxtProgressBar(pb, t)
  }
  if (barra) close(pb)
  attr(muestras, "aceptacion") <- sprintf("  %s: aceptación paso independiente = %.2f | paseo aleatorio = %.2f",
                                          titulo, acept_ind / iter, acept_rw / iter)
  muestras
}

# Las cadenas son independientes, así que se corren en paralelo (Linux / Mac). En Windows
# mclapply no puede usar varios núcleos y las cadenas corren una tras otra.
n_nucleos <- if (.Platform$OS.type == "windows") 1L else
  if (is.na(NUCLEOS)) max(1L, min(CHAINS, parallel::detectCores() - 1L, na.rm = TRUE)) else NUCLEOS
inicios <- lapply(seq_len(CHAINS), function(k) moda + 3 * drop(L %*% rnorm(d)))
inicio_t <- Sys.time()
if (n_nucleos > 1) {
  message(sprintf("Corriendo %d cadenas de %d iteraciones en %d núcleos ...", CHAINS, ITER, n_nucleos))
  cadenas <- parallel::mclapply(seq_len(CHAINS), function(k)
    mh_cadena(inicios[[k]], ITER, sprintf("cadena %d", k), barra = FALSE),
    mc.cores = n_nucleos, mc.set.seed = TRUE)
  fallo <- vapply(cadenas, function(x) inherits(x, "try-error") || is.null(x), logical(1))
  if (any(fallo)) stop("Falló alguna cadena en paralelo (¿memoria?). Prueba con NUCLEOS <- 1.")
} else {
  cadenas <- lapply(seq_len(CHAINS), function(k) mh_cadena(inicios[[k]], ITER, sprintf("cadena %d", k)))
}
for (ch in cadenas) cat(attr(ch, "aceptacion"), "\n")
cat(sprintf("Posterior simulado en %.1f s\n", as.numeric(difftime(Sys.time(), inicio_t, units = "secs"))))
cadenas <- lapply(cadenas, function(m) m[-seq_len(WARMUP), , drop = FALSE])
post_c  <- do.call(rbind, cadenas)

# ---- 6. Diagnósticos MCMC ---------------------------------------------------
r_hat <- function(m) {
  n <- nrow(m); W <- mean(apply(m, 2, var)); B <- n * var(colMeans(m))
  sqrt(((n - 1) / n * W + B / n) / W)
}
ess <- function(m) {
  n <- nrow(m)
  rho <- rowMeans(apply(m, 2, function(v) acf(v, lag.max = min(500, n - 1), plot = FALSE)$acf[-1]))
  corte <- which(rho < 0)[1]
  if (!is.na(corte)) rho <- rho[seq_len(corte - 1)]
  n * ncol(m) / (1 + 2 * sum(rho))
}
diag_tab <- t(sapply(seq_len(d), function(j) {
  m <- sapply(cadenas, function(ch) ch[, j]); e <- ess(m)
  c(R_hat = r_hat(m), ESS = e, ESS_ratio = e / length(m))
}))
rownames(diag_tab) <- nombres_par
cat(sprintf("\nDiagnósticos de los %d parámetros: R-hat máximo = %.3f | ESS mínimo = %.0f\n",
            d, max(diag_tab[, "R_hat"]), min(diag_tab[, "ESS"])))
cat("(queremos R-hat < 1.05 y ESS > ~400; si no, aumenta ITER). Peores 6:\n")
print(round(diag_tab[order(diag_tab[, "ESS"])[1:min(6, d)], , drop = FALSE], 3))

colores <- c("#4C72B0", "#DD8452", "#55A868", "#C44E52", "#8172B3", "#937860")[(seq_len(CHAINS) - 1) %% 6 + 1]
# Trazas de los 4 parámetros principales y de los 4 con menor ESS
par_traza <- unique(c(1:4, order(diag_tab[, "ESS"])[1:4]))
grafico_trazas <- function(cuales) {
  op <- par(mfrow = c(2, 2), mar = c(3, 3, 2, 1), mgp = c(2, 0.7, 0)); on.exit(par(op))
  for (j in cuales) {
    m <- sapply(cadenas, function(ch) ch[, j])
    matplot(m, type = "l", lty = 1, col = adjustcolor(colores, 0.6),
            main = paste("Traza:", nombres_par[j]), xlab = "iteración", ylab = "", cex.main = 0.9)
  }
}
en_pantalla(function() grafico_trazas(par_traza[1:4]))
if (length(par_traza) > 4) en_pantalla(function() grafico_trazas(par_traza[-(1:4)]))

# ---- 7. Interpretación del posterior ----------------------------------------
# Intercepto sin centrar: b0 = b0c - sum(b_num * media) - sum(gamma_l * proporción_l)
b0 <- post_c[, 1] - drop(post_c[, idx_num, drop = FALSE] %*% centros)
for (v in VARS_CAT) b0 <- b0 - drop(post_c[, idx_cat[[v]], drop = FALSE] %*% pbar[[v]][-1])
beta <- post_c; beta[, 1] <- b0
colnames(beta)[1] <- "(Intercept)"

resumen <- function(m) t(apply(m, 2, quantile, c(0.10, 0.50, 0.90)))
cat("\nPredictores numéricos, escala log(odds) (10% / mediana / 90%):\n")
print(round(resumen(beta[, 1:4]), 4))
cat("\nMisma tabla, escala de odds (exp):\n"); print(round(exp(resumen(beta[, 1:4])), 4))

# Tabla de odds ratios de cada nivel respecto a la referencia
tabla_categoria <- function(v) {
  q <- exp(resumen(beta[, idx_cat[[v]], drop = FALSE]))
  casos   <- suma_por(train$n, train[[v]], L_cat[[v]])
  muertes <- suma_por(train$k, train[[v]], L_cat[[v]])
  tab <- data.frame(OR_10 = c(1, q[, 1]), OR_mediana = c(1, q[, 2]), OR_90 = c(1, q[, 3]),
                    casos = casos, muertes = muertes, tasa_bruta_pct = round(100 * muertes / pmax(casos, 1), 2),
                    row.names = paste0(niveles[[v]], c(" (referencia)", rep("", L_cat[[v]] - 1))))
  tab[order(-tab$OR_mediana), ]
}
tablas_cat <- lapply(setNames(nm = VARS_CAT), tabla_categoria)
for (v in VARS_CAT) {
  cat(sprintf("\nOdds ratio por %s (respecto a '%s', misma edad, sexo, fecha y demás categorías):\n",
              v, niveles[[v]][1]))
  print(round(tablas_cat[[v]], 3))
}
# Ojo: la "tasa bruta" no controla por edad; el OR sí. Si difieren mucho, la diferencia
# bruta se explica en parte por la edad (u otra variable) de cada grupo.

# Forest plot: OR (mediana e intervalo del 80 %) en escala logarítmica
grafico_forest <- function(v) {
  tab <- tablas_cat[[v]][nrow(tablas_cat[[v]]):1, ]
  op <- par(mar = c(4, 13, 3, 1)); on.exit(par(op))
  y <- seq_len(nrow(tab))
  plot(tab$OR_mediana, y, log = "x", xlim = range(c(tab$OR_10, tab$OR_90)), yaxt = "n", pch = 19,
       col = "#4C72B0", xlab = "Odds ratio (escala log)", ylab = "",
       main = sprintf("%s: odds de morir respecto a '%s' (mediana e IC 80%%)", v, niveles[[v]][1]),
       cex.main = 0.95)
  segments(tab$OR_10, y, tab$OR_90, y, col = "#4C72B0", lwd = 2)
  abline(v = 1, lty = 2, col = "grey50")
  axis(2, at = y, labels = rownames(tab), las = 1, cex.axis = if (nrow(tab) > 25) 0.6 else 0.8)
}
for (v in VARS_CAT) en_pantalla(function() grafico_forest(v))

# Probabilidad de muerte para filas de un data frame: una columna por draw
codigos_de <- function(dd) {
  lapply(setNames(nm = VARS_CAT), function(v) {
    if (v == "etapa_vacunacion") {               # la etapa se deduce de la fecha del caso
      cdg <- etapa_de_fecha(dd$fecha)
      if (anyNA(cdg)) { warning("Fecha en una etapa sin datos de entrenamiento; se usa la referencia"); cdg[is.na(cdg)] <- 1L }
      return(cdg)
    }
    x <- if (v %in% names(dd)) as.character(dd[[v]]) else rep(niveles[[v]][1], nrow(dd))
    cdg <- match(x, niveles[[v]])
    if (anyNA(cdg)) {
      warning(sprintf("'%s' no existe en %s; se usa la referencia '%s'",
                      paste(unique(x[is.na(cdg)]), collapse = ", "), v, niveles[[v]][1]))
      cdg[is.na(cdg)] <- 1L
    }
    cdg
  })
}
eta_draws <- function(edad_anios, sexom, dia, codigos, B) {
  E <- cbind(1, pred_mat(edad_anios, sexom, dia)) %*% t(B[, c(1, idx_num), drop = FALSE])
  for (v in VARS_CAT) E <- E + rbind(0, t(B[, idx_cat[[v]], drop = FALSE]))[codigos[[v]], , drop = FALSE]
  E
}
pi_draws <- function(dd, B = beta) {
  plogis(eta_draws(dd$edad_anios, as.numeric(dd$sexo == "m"), as.numeric(dd$fecha - FECHA_0),
                   codigos_de(dd), B))
}

# Chequeo predictivo del posterior (un draw a la vez para no ocupar memoria)
prop_post <- vapply(sample(nrow(beta), 100), function(s) {
  eta <- drop(eta_draws(train$edad_anios, train$sexom, train$dia, cod, beta[s, , drop = FALSE]))
  sum(rbinom(length(nn), nn, plogis(eta))) / sum(nn)
}, numeric(1))
prop_obs <- sum(kk) / sum(nn)
grafico_ppcheck <- function() {
  op <- par(mar = c(5, 4, 4, 1)); on.exit(par(op))
  hist(prop_post, breaks = 20, col = "#C9D6EA", border = "white",
       main = "Chequeo predictivo del posterior: proporción de muertes en 100 datasets simulados",
       xlab = "Proporción de muertes", xlim = range(c(prop_post, prop_obs)), cex.main = 0.95)
  abline(v = prop_obs, col = "#C44E52", lwd = 2)
  legend("topright", lwd = 2, col = "#C44E52", legend = "observado", bty = "n")
}
en_pantalla(grafico_ppcheck)

# Probabilidad vs edad, por sexo (categorías de referencia, fecha mediana de los casos)
o <- order(train$dia)
fecha_med <- FECHA_0 + train$dia[o][which(cumsum(train$n[o]) >= sum(train$n) / 2)[1]]
vars_fijas  <- setdiff(VARS_CAT, "etapa_vacunacion")
etiqueta_ref <- paste(c(sprintf("%s = %s", vars_fijas, vapply(niveles[vars_fijas], `[`, "", 1)),
                        "etapa según la fecha"), collapse = ", ")
edades <- 0:100
curvas <- lapply(c(f = "f", m = "m"), function(s)
  apply(pi_draws(data.frame(edad_anios = edades, sexo = s, fecha = fecha_med)), 1,
        quantile, c(0.10, 0.50, 0.90)))
grafico_curvas <- function() {
  op <- par(mar = c(5, 4, 5, 1)); on.exit(par(op))
  plot(NULL, xlim = range(edades), ylim = c(0, 1), xlab = "Edad (años)",
       ylab = "Probabilidad de morir por COVID",
       main = sprintf("Mediana del posterior y banda del 80%% (notificado %s)", fecha_med))
  mtext(etiqueta_ref, side = 3, line = 0.3, cex = 0.8)
  for (s in names(curvas)) {
    q <- curvas[[s]]; col <- if (s == "f") "#DD8452" else "#4C72B0"
    polygon(c(edades, rev(edades)), c(q[1, ], rev(q[3, ])), col = adjustcolor(col, 0.25), border = NA)
    lines(edades, q[2, ], col = col, lwd = 2)
  }
  legend("topleft", lwd = 2, col = c("#DD8452", "#4C72B0"), legend = c("f", "m"), bty = "n")
}
en_pantalla(grafico_curvas)

# Probabilidad vs fecha de notificación (categorías de referencia)
fechas <- FECHA_0 + seq(min(train$dia), max(train$dia), by = 7)
cols_e <- c("#55A868", "#4C72B0", "#C44E52", "#DD8452", "#8172B3")[(seq_along(EDADES_FECHA) - 1) %% 5 + 1]
bandas <- lapply(EDADES_FECHA, function(a)
  apply(pi_draws(data.frame(edad_anios = a, sexo = SEXO_FECHA, fecha = fechas)), 1,
        quantile, c(0.10, 0.50, 0.90)))
grafico_fecha <- function() {
  op <- par(mar = c(4, 4, 5, 1)); on.exit(par(op))
  plot(NULL, xlim = range(fechas), ylim = c(0, max(sapply(bandas, max))), xaxt = "n",
       xlab = "Fecha de notificación", ylab = "Probabilidad de morir por COVID",
       main = sprintf("Mediana del posterior y banda del 80%%, sexo = %s", SEXO_FECHA))
  mtext(etiqueta_ref, side = 3, line = 0.3, cex = 0.8)
  axis.Date(1, at = seq(min(fechas), max(fechas), by = "3 months"), format = "%Y-%m")
  for (k in seq_along(EDADES_FECHA)) {
    q <- bandas[[k]]
    polygon(c(fechas, rev(fechas)), c(q[1, ], rev(q[3, ])), col = adjustcolor(cols_e[k], 0.25), border = NA)
    lines(fechas, q[2, ], col = cols_e[k], lwd = 2)
  }
  legend("topright", lwd = 2, col = cols_e, legend = paste(EDADES_FECHA, "años"), bty = "n")
}
en_pantalla(grafico_fecha)

# ---- 8. Predicción para un caso nuevo ---------------------------------------
pi_nuevo <- drop(pi_draws(NUEVO_CASO))
y_nuevo  <- rbinom(length(pi_nuevo), 1, pi_nuevo)
desc_nuevo <- paste(c(sprintf("%g años", NUEVO_CASO$edad_anios), paste("sexo", NUEVO_CASO$sexo),
                      paste("notificado", NUEVO_CASO$fecha),
                      vapply(vars_fijas, function(v) paste0(v, " = ", NUEVO_CASO[[v]]), ""),
                      paste0("etapa = ", niveles$etapa_vacunacion[etapa_de_fecha(NUEVO_CASO$fecha)])), collapse = ", ")
texto_nuevo <- c(
  paste("Caso nuevo:", desc_nuevo),
  sprintf("  mediana del posterior de pi = %.4f, intervalo del 80%% = (%.4f, %.4f)",
          median(pi_nuevo), quantile(pi_nuevo, 0.1), quantile(pi_nuevo, 0.9)),
  sprintf("  proporción de predicciones del posterior con Y = 1: %.4f", mean(y_nuevo)))
cat("\n"); cat(texto_nuevo, sep = "\n")
grafico_nuevo <- function() {
  op <- par(mar = c(5, 4, 5, 1)); on.exit(par(op))
  hist(pi_nuevo, breaks = 40, col = "#E8B4B4", border = "white", xlab = "pi (probabilidad de morir)",
       main = "Posterior de la probabilidad de morir del caso nuevo")
  mtext(desc_nuevo, side = 3, line = 0.9, cex = 0.75)
  mtext(sub("^ +", "", texto_nuevo[2]), side = 3, line = 0.1, cex = 0.8)
}
en_pantalla(grafico_nuevo)

# ---- 9. Exactitud de clasificación ------------------------------------------
draws_pred <- beta[sample(nrow(beta), min(DRAWS_PRED, nrow(beta))), , drop = FALSE]
pi_media_grupos <- function(gr, B = draws_pred, bloque = 5000) {
  out <- numeric(nrow(gr))
  for (i in split(seq_len(nrow(gr)), ceiling(seq_len(nrow(gr)) / bloque))) {
    cdg <- lapply(setNames(nm = VARS_CAT), function(v) gr[[v]][i])
    out[i] <- rowMeans(plogis(eta_draws(gr$edad_anios[i], gr$sexom[i], gr$dia[i], cdg, B)))
  }
  out
}
clasificacion <- function(gr, prob, cutoff) {
  uno <- prob >= cutoff
  vivos <- as.numeric(gr$n - gr$k); muertos <- as.numeric(gr$k)
  cm <- matrix(c(sum(vivos[!uno]), sum(vivos[uno]), sum(muertos[!uno]), sum(muertos[uno])),
               2, byrow = TRUE, dimnames = list(observado = 0:1, clasificado = 0:1))
  list(matriz_confusion = cm,
       tasas = round(c(sensibilidad = cm[2, 2] / sum(cm[2, ]),
                       especificidad = cm[1, 1] / sum(cm[1, ]),
                       exactitud_global = sum(diag(cm)) / sum(cm)), 4))
}
# Log densidad predictiva: sum_i log p(y_i | datos) = sum_g k log(pi_media) + (n - k) log(1 - pi_media)
# (más alta = mejor; es la misma idea que la ELPD del cap. 10, evaluada en datos de prueba)
lpd <- function(gr, prob) sum(gr$k * log(prob) + (gr$n - gr$k) * log1p(-prob))

message("Calculando probabilidades de cada grupo para clasificar ...")
prob_train <- pi_media_grupos(train)
prob_test  <- if (!is.null(test)) pi_media_grupos(test) else NULL

texto_clasif <- character(0)
for (c_ in unique(c(0.5, CUTOFF))) {
  texto_clasif <- c(texto_clasif, sprintf("== Entrenamiento, corte = %g ==", c_),
                    capture.output(print(clasificacion(train, prob_train, c_))))
  if (!is.null(test)) texto_clasif <- c(texto_clasif,
    sprintf("== Prueba (%s casos), corte = %g ==", miles(sum(test$n)), c_),
    capture.output(print(clasificacion(test, prob_test, c_))))
}
cat("\n"); cat(texto_clasif, sep = "\n")

# ---- 10. Comparación con el modelo simple y el extendido ---------------------
# Todos se evalúan en LA MISMA muestra de prueba de este script.
texto_comp <- "No hay muestra de prueba ni modelos previos guardados: comparación omitida."
if (!is.null(test)) {
  probs <- list()
  if (file.exists(MODELO_SIMPLE_RDS)) {             # edad + sexo + fecha
    ms <- readRDS(MODELO_SIMPLE_RDS)
    Bs <- ms$beta[sample(nrow(ms$beta), min(DRAWS_PRED, nrow(ms$beta))), , drop = FALSE]
    desfase <- as.numeric(FECHA_0 - ms$FECHA_0)
    p <- numeric(nrow(test))
    for (i in split(seq_len(nrow(test)), ceiling(seq_len(nrow(test)) / 5000))) {
      Xs <- cbind(1, pred_mat(test$edad_anios[i], test$sexom[i], test$dia[i] + desfase))
      p[i] <- rowMeans(plogis(Xs %*% t(Bs)))
    }
    probs$simple <- p
  }
  if (file.exists(MODELO_EXT_RDS)) {                # + departamento + etnia
    me <- readRDS(MODELO_EXT_RDS)
    Be <- me$beta[sample(nrow(me$beta), min(DRAWS_PRED, nrow(me$beta))), , drop = FALSE]
    desfase <- as.numeric(FECHA_0 - me$FECHA_0)
    # pasar los códigos de esta muestra a los del modelo extendido (por nombre del nivel)
    cod_ext <- lapply(setNames(nm = names(me$idx_cat)), function(v) {
      cdg <- match(niveles[[v]][test[[v]]], me$niveles[[v]]); cdg[is.na(cdg)] <- 1L; cdg })
    p <- numeric(nrow(test))
    for (i in split(seq_len(nrow(test)), ceiling(seq_len(nrow(test)) / 5000))) {
      E <- cbind(1, pred_mat(test$edad_anios[i], test$sexom[i], test$dia[i] + desfase)) %*%
           t(Be[, c(1, me$idx_num), drop = FALSE])
      for (v in names(me$idx_cat)) E <- E + rbind(0, t(Be[, me$idx_cat[[v]], drop = FALSE]))[cod_ext[[v]][i], , drop = FALSE]
      p[i] <- rowMeans(plogis(E))
    }
    probs$extendido <- p
  }
  probs$fases <- prob_test
  comp <- t(sapply(probs, function(p) c(clasificacion(test, p, CUTOFF)$tasas,
                                        lpd_por_caso = lpd(test, p) / sum(test$n))))
  lpds <- sapply(probs, function(p) lpd(test, p))
  texto_comp <- c(
    sprintf("Misma muestra de prueba (%s casos), corte = %g:", miles(sum(test$n)), CUTOFF),
    capture.output(print(round(comp, 5))), "",
    "Diferencia de log densidad predictiva del modelo con fases respecto a cada uno:",
    vapply(setdiff(names(lpds), "fases"), function(m)
      sprintf("  fases - %s: %.1f  (> 0 favorece al modelo con fases)", m, lpds[["fases"]] - lpds[[m]]), ""),
    "  La ELPD del cap. 10 sigue la misma idea.",
    "  Nota: si los otros modelos se entrenaron con otros datos, N_TEST o semilla, algunos casos de",
    "  esta prueba pudieron estar en su entrenamiento, lo que los favorecería un poco.")
}
cat("\n"); cat(texto_comp, sep = "\n")

# ---- 11. Guardar ------------------------------------------------------------
saveRDS(list(beta = beta, FECHA_0 = FECHA_0, niveles = niveles, idx_num = idx_num, idx_cat = idx_cat,
             N = sum(train$n), seed = SEED, prior_media = prior_media, prior_sd = prior_sd), MODELO_RDS)
cat(sprintf("\nDraws del posterior guardados en %s\n", MODELO_RDS))

# ---- 12. Informe PDF --------------------------------------------------------
pagina_texto <- function(titulo, lineas, cex = 0.8, por_pagina = 46) {
  if (length(lineas) == 0) lineas <- ""
  bloques <- split(lineas, ceiling(seq_along(lineas) / por_pagina))
  for (k in seq_along(bloques)) {
    op <- par(mar = c(1, 1, 2, 1)); plot.new()
    title(if (k == 1) titulo else paste(titulo, "(cont.)"), adj = 0, cex.main = 1.3)
    l <- bloques[[k]]
    text(0, 1 - (seq_along(l) - 1) / por_pagina, l, adj = c(0, 1), family = "mono", cex = cex)
    par(op)
  }
}
salida_texto <- function(x) paste0("  ", capture.output(print(x)))

pdf(REPORTE_PDF, width = 11, height = 8.5)
tryCatch({
  pagina_texto("Modelo con fases de vacunación: probabilidad de morir por COVID-19", c(
    sprintf("Generado: %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
    "Modelo:",
    "  Y_i | beta ~ Bern(pi_i)",
    "  log(pi_i / (1 - pi_i)) = b0 + b1*edad_10 + b2*sexom + b3*meses",
    paste0("                          + ", paste(sprintf("efecto[%s_i]", VARS_CAT), collapse = " + ")),
    "  (ajustado sobre grupos con iguales predictores: verosimilitud Binomial, posterior idéntico)", "",
    "  tipo_de_recuperacion no se usa (se llena solo si la persona se recuperó: fuga de información).", "",
    "Datos:",
    sprintf("  Entrenamiento: %s casos, %s muertes (%.2f%%), %s grupos", miles(sum(train$n)),
            miles(sum(train$k)), 100 * prop_obs, miles(nrow(train))),
    sprintf("  Prueba: %s casos", if (is.null(test)) "ninguno" else miles(sum(test$n))),
    sprintf("  Primera fecha de notificación (meses = 0): %s | semilla: %d", FECHA_0, SEED),
    vapply(VARS_CAT, function(v) sprintf("  %s: %d niveles, referencia '%s'", v, L_cat[[v]], niveles[[v]][1]), ""), "",
    "Priors:",
    salida_texto(round(rbind(media = prior_media[1:4], sd = prior_sd[1:4]), 4)),
    sprintf("  niveles de las categóricas: N(0, %g^2)", PRIOR_SD_CATEGORIAS), "",
    "MCMC: Metropolis-Hastings (paso independiente t + paso de paseo aleatorio en cada iteración)",
    sprintf("  %d cadenas x %d iteraciones, %d de calentamiento", CHAINS, ITER, WARMUP)
  ))
  grafico_prior()
  grafico_trazas(par_traza[1:4])
  if (length(par_traza) > 4) grafico_trazas(par_traza[-(1:4)])
  pagina_texto("Diagnósticos MCMC (queremos R-hat < 1.05 y ESS > ~400)",
               salida_texto(round(diag_tab, 3)), cex = 0.7, por_pagina = 56)
  pagina_texto("Predictores numéricos", c(
    "Escala log(odds) (10% - 90% = intervalo creíble del 80%):",
    salida_texto(round(resumen(beta[, 1:4]), 4)), "",
    "Escala de odds (exp): cambio multiplicativo en los odds por +1 en el predictor,",
    "con las demás variables (incluidos departamento y etnia) fijas:",
    salida_texto(round(exp(resumen(beta[, 1:4])), 4)), "",
    "  edad_10 : por cada 10 años más",
    "  sexom   : hombres vs mujeres",
    "  meses   : por cada mes más tarde en la epidemia"))
  for (v in VARS_CAT) {
    pagina_texto(sprintf("Odds ratio por %s (referencia: '%s')", v, niveles[[v]][1]), c(
      "OR = cuántas veces cambian los odds de morir respecto a la referencia,",
      "con la misma edad, sexo, fecha y demás categorías. tasa_bruta_pct NO controla por edad.", "",
      salida_texto(round(tablas_cat[[v]], 3))), cex = 0.7, por_pagina = 56)
    grafico_forest(v)
  }
  grafico_ppcheck()
  grafico_curvas()
  grafico_fecha()
  grafico_nuevo()
  pagina_texto("Exactitud de clasificación (filas = observado, columnas = clasificado)", c(
    "sensibilidad  = muertes detectadas / todas las muertes",
    "especificidad = sobrevivientes bien predichos / todos los sobrevivientes", "",
    texto_clasif), cex = 0.75, por_pagina = 52)
  pagina_texto("Comparación con los modelos simple y extendido", texto_comp)
}, finally = dev.off())
cat(sprintf("Informe PDF guardado en %s\n", normalizePath(REPORTE_PDF)))
cat(sprintf("Tiempo total: %.1f minutos\n", as.numeric(difftime(Sys.time(), t_inicio_total, units = "mins"))))
