# =============================================================================
# SELECCIÓN DE MODELOS: todas las combinaciones de atributos (R base, sin paquetes)
#
#   Ajusta una regresión logística bayesiana para CADA subconjunto de
#     {edad, sexo, fecha de notificación, etnia, departamento, etapa de vacunación}
#   -> 2^6 = 64 modelos (63 combinaciones + el modelo con solo intercepto como línea base)
#   y los compara en la MISMA muestra de prueba.
#
#   Y = 1 si el caso murió por COVID (estado == "fallecido"), 0 si no
#   Atributos:
#     edad          -> numérico, edad / 10 (décadas)
#     sexo          -> numérico, 1 = hombre, 0 = mujer
#     fecha         -> numérico, meses desde FECHA_INICIO (6-mar-2020, primer caso confirmado);
#                      agrupada por semana (centro de la semana). Entra como una recta en log-odds.
#     etnia         -> categórica (referencia "otro")
#     departamento  -> categórica (referencia: el de más casos)
#     etapa         -> categórica, etapa de vacunación según la fecha de notificación
#                      (referencia "pre-vacunacion"). Con fecha Y etapa juntas, cada etapa se
#                      mide respecto a la recta del tiempo (ver modelo_regresion_fases.R).
#
#   Priors (iguales a los modelos anteriores):
#     intercepto centrado ~ N(logit(PRIOR_CFR), 1^2)
#     edad, sexo, fecha   ~ N(0, (2.5 / sd(x))^2)
#     niveles categóricos ~ N(0, PRIOR_SD_CATEGORIAS^2)
#
#   Cómo se comparan (Bayes Rules! cap. 10):
#     log densidad predictiva en la muestra de prueba,
#       lpd = sum_i log p(y_i | datos de entrenamiento)
#     Para casos con la misma combinación de atributos: k log(pi_media) + (n - k) log(1 - pi_media).
#     Más alta = mejor. Se reporta la diferencia con el mejor modelo y su error estándar
#     (como loo_compare / elpd_diff en el libro): una diferencia menor que ~2 errores
#     estándar no distingue claramente a los dos modelos.
#     También: sensibilidad, especificidad y exactitud con el corte CUTOFF.
#
#   Rapidez: los casos se agrupan UNA vez por los 6 atributos (verosimilitud Binomial,
#   posterior idéntico), y cada modelo reagrupa solo por los atributos que usa. Los modelos
#   CON fecha tienen muchos más grupos (uno por semana) y son los más lentos; para ir más
#   rápido, sube DIAS_POR_GRUPO_FECHA (p. ej. 30 = agrupar la fecha por mes).
#
# Salida:
#   salida/comparacion_modelos.csv        tabla de los 64 modelos
#   salida/reporte_seleccion_modelos.pdf  tabla, gráfico y coeficientes del mejor modelo
#   salida/seleccion_modelos.rds          resultados y resúmenes del posterior de cada modelo
# =============================================================================

setwd("/home/corvus/homework")
getwd()

# ---- 0. Configuración (cambia esto) -----------------------------------------
N          <- Inf        # casos para entrenar (Inf = todos los que no se reservan para prueba)
N_TEST     <- 1000000    # casos al azar reservados para PROBAR los modelos
DATA_CSV   <- "salida/dataset_limpio.csv"
DATA_RDS   <- "salida/dataset_limpio.rds"
DATOS_CACHE <- "salida/datos_modelo_extendido.rds"   # misma caché que los modelos extendido y con fases
SALIDA_CSV <- "salida/comparacion_modelos.csv"
SALIDA_PDF <- "salida/reporte_seleccion_modelos.pdf"
SALIDA_RDS <- "salida/seleccion_modelos.rds"
BLOQUE_CSV <- 500000
EDAD_ENTERA <- TRUE      # TRUE: edad en años cumplidos (los menores de 1 año cuentan como 0).
                         # Reduce mucho los grupos; el cambio en el modelo es mínimo.
SEED       <- 84735
CHAINS     <- 4
ITER       <- 800        # iteraciones por cadena (el paso independiente da muestras casi independientes)
WARMUP     <- 200
NUCLEOS    <- NA         # núcleos para las cadenas en paralelo (NA = automático; 1 = sin paralelo)
CUTOFF     <- 0.05
PRIOR_CFR  <- 0.025
PRIOR_SD_INTERCEPT  <- 1
PRIOR_SCALE         <- 2.5
PRIOR_SD_CATEGORIAS <- 1.5
GL_PROPUESTA <- 5
DRAWS_PRED <- 300        # draws del posterior para la pi media de cada grupo de prueba

FECHAS_ETAPAS <- c("etapa 1" = "2021-02-17", "etapa 2" = "2021-03-06", "etapa 3" = "2021-05-21",
                   "etapa 4" = "2021-06-18", "etapa 5" = "2021-07-14")
NIVEL_PREVIO  <- "pre-vacunacion"
ATRIBUTOS     <- c("edad", "sexo", "fecha", "etnia", "departamento", "etapa")
NUMERICOS     <- c("edad", "sexo", "fecha")
FECHA_INICIO  <- as.Date("2020-03-06")   # día 0 de la fecha (meses = 0): primer caso confirmado
DIAS_POR_GRUPO_FECHA <- 7               # la fecha se agrupa en bloques de estos días (7 = semana)

options(width = 200)          # para que la tabla de comparación no se parta en la consola
RNGkind("L'Ecuyer-CMRG")
set.seed(SEED)
t_total <- Sys.time()
dir.create(dirname(SALIDA_PDF), showWarnings = FALSE, recursive = TRUE)
miles <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
suma_por <- function(x, codigo, L) {
  s <- rowsum(as.numeric(x), codigo)
  out <- numeric(L); out[as.integer(rownames(s))] <- s[, 1]; out
}
ETNIAS <- c("1" = "indigena", "2" = "rom", "3" = "raizal", "4" = "palenquero",
            "5" = "negro afrocolombiano", "6" = "otro")

# ---- 1. Carga de datos (misma caché que los modelos anteriores) --------------
COLS <- c("estado", "sexo", "edad_anios", "fecha_de_notificacion", "nombre_departamento", "pertenencia_etnica")
compactar <- function(b) {
  edad  <- as.numeric(b$edad_anios)
  fecha <- as.integer(as.Date(as.character(b$fecha_de_notificacion)))
  ok <- !is.na(b$estado) & !is.na(edad) & !is.na(fecha) & b$sexo %in% c("f", "m") & edad >= 0 & edad <= 110
  dep <- as.character(b$nombre_departamento[ok]); dep[is.na(dep)] <- "sin dato"
  etn <- unname(ETNIAS[as.character(b$pertenencia_etnica[ok])]); etn[is.na(etn)] <- "sin dato"
  list(murio = as.integer(b$estado[ok] == "fallecido"), edad = edad[ok],
       sexom = as.integer(b$sexo[ok] == "m"), fecha = fecha[ok], departamento = dep, etnia = etn)
}
unir <- function(partes) lapply(setNames(nm = names(partes[[1]])),
                                function(v) unlist(lapply(partes, `[[`, v), use.names = FALSE))
leer_csv_por_bloques <- function(ruta) {
  encabezado <- names(read.csv(ruta, nrows = 1, check.names = FALSE))
  faltan <- setdiff(COLS, encabezado)
  if (length(faltan) > 0) stop("Columnas que no están en el CSV: ", paste(faltan, collapse = ", "))
  clases <- ifelse(encabezado %in% COLS, "character", "NULL")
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
    leidas <- leidas + length(lineas); message("  leídas ", miles(leidas), " filas")
    rm(lineas, b); invisible(gc())
  }
  unir(partes)
}
if (file.exists(DATOS_CACHE)) {
  message("Leyendo ", DATOS_CACHE, " ...")
  datos <- readRDS(DATOS_CACHE)
} else {
  if (file.exists(DATA_CSV)) {
    message("Leyendo ", DATA_CSV, " en bloques ...")
    datos <- leer_csv_por_bloques(DATA_CSV)
  } else if (file.exists(DATA_RDS)) {
    datos <- compactar(readRDS(DATA_RDS)[COLS])
  } else stop("No se encontró ", DATA_CSV, " ni ", DATA_RDS, ". Corrige las rutas arriba.")
  saveRDS(datos, DATOS_CACHE)
}
datos$tipo_recuperacion <- NULL
n_total <- length(datos$murio)

# ---- 2. Códigos de los atributos (1..L; el 1 es la referencia) ---------------
codificar <- function(x, referencia = NULL) {
  niv <- names(sort(table(x), decreasing = TRUE))
  if (!is.null(referencia) && referencia %in% niv) niv <- c(referencia, setdiff(niv, referencia))
  list(codigo = match(x, niv), niveles = niv)
}
niveles <- list(); cod <- list()
if (EDAD_ENTERA) datos$edad <- floor(datos$edad)
niveles$edad <- sort(unique(datos$edad));        cod$edad <- match(datos$edad, niveles$edad)
niveles$sexo <- c("f", "m");                     cod$sexo <- datos$sexom + 1L
enc <- codificar(datos$etnia, "otro");           cod$etnia <- enc$codigo;        niveles$etnia <- enc$niveles
enc <- codificar(datos$departamento);            cod$departamento <- enc$codigo; niveles$departamento <- enc$niveles
todas_etapas <- c(NIVEL_PREVIO, names(FECHAS_ETAPAS))
cod_bruto <- findInterval(datos$fecha, as.integer(as.Date(FECHAS_ETAPAS))) + 1L
presentes <- sort(unique(cod_bruto))
niveles$etapa <- todas_etapas[presentes];        cod$etapa <- match(cod_bruto, presentes)
# Fecha: días desde FECHA_INICIO (puede ser negativo si se notificó antes), al centro de su bloque
dia <- datos$fecha - as.integer(FECHA_INICIO)
dia <- (dia %/% DIAS_POR_GRUPO_FECHA) * DIAS_POR_GRUPO_FECHA + (DIAS_POR_GRUPO_FECHA - 1) / 2
niveles$fecha <- sort(unique(dia));              cod$fecha <- match(dia, niveles$fecha)
rm(dia)
murio <- datos$murio
rm(datos, enc, cod_bruto); invisible(gc())
L_at <- vapply(niveles, length, integer(1))[ATRIBUTOS]
cat(sprintf("Casos: %s | muertes: %.2f%%\n", miles(n_total), 100 * mean(murio)))
for (a in ATRIBUTOS) {
  if (a == "fecha") cat(sprintf("  %-13s %4d bloques de %d días, del %s al %s (meses = 0 el %s)\n", a, L_at[[a]],
                                DIAS_POR_GRUPO_FECHA, FECHA_INICIO + floor(min(niveles$fecha)),
                                FECHA_INICIO + floor(max(niveles$fecha)), FECHA_INICIO))
  else cat(sprintf("  %-13s %4d niveles (referencia: '%s')\n", a, L_at[[a]], niveles[[a]][1]))
}

# ---- 3. Prueba / entrenamiento y agrupación fina (los 6 atributos) -----------
orden     <- sample.int(n_total)
n_test    <- min(N_TEST, n_total - 1)
idx_test  <- orden[seq_len(n_test)]
resto     <- orden[(n_test + 1):n_total]
idx_train <- resto[seq_len(min(N, length(resto)))]
rm(orden, resto)

agrupar_fino <- function(i) {
  clave <- 0
  for (a in ATRIBUTOS) clave <- clave * L_at[[a]] + (cod[[a]][i] - 1)
  u <- unique(clave); g <- match(clave, u); primera <- i[match(u, clave)]
  gr <- as.data.frame(lapply(cod[ATRIBUTOS], function(x) x[primera]))
  gr$n <- tabulate(g, length(u))
  gr$k <- tabulate(g[murio[i] == 1L], length(u))
  gr
}
train_f <- agrupar_fino(idx_train)
test_f  <- agrupar_fino(idx_test)
rm(idx_train, idx_test, cod, murio); invisible(gc())
cat(sprintf("Entrenamiento: %s casos en %s grupos | Prueba: %s casos en %s grupos\n",
            miles(sum(train_f$n)), miles(nrow(train_f)), miles(sum(test_f$n)), miles(nrow(test_f))))

# Reagrupar por un subconjunto de atributos
agregar <- function(gr, attrs) {
  if (length(attrs) == 0) return(data.frame(n = sum(gr$n), k = sum(gr$k)))
  clave <- 0
  for (a in attrs) clave <- clave * L_at[[a]] + (gr[[a]] - 1)
  u <- unique(clave); g <- match(clave, u)
  out <- gr[match(u, clave), attrs, drop = FALSE]
  out$n <- rowsum(as.numeric(gr$n), g)[, 1]       # rowsum ordena por g = 1..U, el mismo orden que u
  out$k <- rowsum(as.numeric(gr$k), g)[, 1]
  rownames(out) <- NULL
  out
}
# Columnas numéricas de un conjunto de grupos
matriz_num <- function(gr, nums) {
  cols <- list()
  if ("edad" %in% nums) cols$edad_10 <- niveles$edad[gr$edad] / 10
  if ("sexo" %in% nums) cols$sexom   <- gr$sexo - 1
  if ("fecha" %in% nums) cols$meses  <- niveles$fecha[gr$fecha] / 30.4375
  if (length(cols) == 0) return(matrix(0, nrow(gr), 0))
  do.call(cbind, cols)
}

# ---- 4. Herramientas MCMC ---------------------------------------------------
r_hat <- function(m) { n <- nrow(m); W <- mean(apply(m, 2, var)); B <- n * var(colMeans(m)); sqrt(((n - 1) / n * W + B / n) / W) }
ess <- function(m) {
  n <- nrow(m)
  rho <- rowMeans(apply(m, 2, function(v) acf(v, lag.max = min(300, n - 1), plot = FALSE)$acf[-1]))
  corte <- which(rho < 0)[1]; if (!is.na(corte)) rho <- rho[seq_len(corte - 1)]
  n * ncol(m) / (1 + 2 * sum(rho))
}
n_nucleos <- if (.Platform$OS.type == "windows") 1L else
  if (is.na(NUCLEOS)) max(1L, min(CHAINS, parallel::detectCores() - 1L, na.rm = TRUE)) else NUCLEOS

# Ajusta UN modelo con los atributos `attrs`; devuelve draws, resúmenes y diagnósticos
ajustar_modelo <- function(attrs) {
  gr   <- agregar(train_f, attrs)
  nums <- intersect(NUMERICOS, attrs)
  cats <- setdiff(attrs, NUMERICOS)
  kk <- gr$k; nn <- gr$n
  Xp <- matriz_num(gr, nums)
  centros <- if (ncol(Xp)) colSums(Xp * nn) / sum(nn) else numeric(0)
  sds     <- if (ncol(Xp)) sqrt(colSums(nn * sweep(Xp, 2, centros)^2) / (sum(nn) - 1)) else numeric(0)
  Xn_c    <- if (ncol(Xp)) sweep(Xp, 2, centros) else Xp

  nombres <- c("intercepto_c", colnames(Xp))
  idx_num <- if (ncol(Xp)) 2:(1 + ncol(Xp)) else integer(0)
  idx_cat <- list(); pbar <- list()
  for (v in cats) {
    idx_cat[[v]] <- length(nombres) + seq_len(L_at[[v]] - 1)
    nombres <- c(nombres, paste0(v, ": ", niveles[[v]][-1]))
    pbar[[v]] <- suma_por(nn, gr[[v]], L_at[[v]]) / sum(nn)
  }
  d <- length(nombres)
  # Categóricas combinadas en un solo código (una búsqueda por grupo)
  cod_comb <- rep(1L, nrow(gr)); radios <- L_at[cats]
  for (v in cats) cod_comb <- (cod_comb - 1L) * radios[[v]] + gr[[v]]
  L_comb <- if (length(cats)) prod(radios) else 1L
  niv_comb <- lapply(setNames(nm = cats), function(v) {
    despues <- prod(radios[seq_along(cats) > match(v, cats)])
    ((seq_len(L_comb) - 1L) %/% despues) %% radios[[v]] + 1L
  })
  efecto_comb <- function(th) {
    e <- rep(th[1], L_comb)
    for (v in cats) { b <- th[idx_cat[[v]]]; e <- e + c(0, b)[niv_comb[[v]]] - sum(pbar[[v]][-1] * b) }
    e
  }
  eta_c <- function(th) drop(Xn_c %*% th[idx_num]) + efecto_comb(th)[cod_comb]
  log1pexp <- function(e) if (max(e) < 30) log1p(exp(e)) else pmax(e, 0) + log1p(exp(-abs(e)))
  pm <- c(qlogis(PRIOR_CFR), rep(0, d - 1))
  ps <- c(PRIOR_SD_INTERCEPT, PRIOR_SCALE / sds, rep(PRIOR_SD_CATEGORIAS, d - 1 - length(idx_num)))
  log_post <- function(th) { e <- eta_c(th); sum(kk * e) - sum(nn * log1pexp(e)) + sum(dnorm(th, pm, ps, log = TRUE)) }
  grad <- function(th) {
    r <- kk - nn * plogis(eta_c(th)); sr <- sum(r)
    g <- numeric(d); g[1] <- sr
    if (length(idx_num)) g[idx_num] <- drop(crossprod(Xn_c, r))
    if (length(cats)) {
      R <- suma_por(r, cod_comb, L_comb)
      for (v in cats) g[idx_cat[[v]]] <- suma_por(R, niv_comb[[v]], L_at[[v]])[-1] - pbar[[v]][-1] * sr
    }
    g - (th - pm) / ps^2
  }

  # Moda, curvatura y Metropolis-Hastings (paso independiente t + paseo aleatorio)
  opt  <- optim(pm, function(th) -log_post(th), function(th) -grad(th), method = "BFGS", control = list(maxit = 2000))
  H    <- optimHess(opt$par, function(th) -log_post(th), function(th) -grad(th))
  Lc   <- t(chol(solve((H + t(H)) / 2)))
  moda <- opt$par
  esc  <- 2.38 / sqrt(d)
  log_q <- function(th) { z <- forwardsolve(Lc, th - moda); -(GL_PROPUESTA + d) / 2 * log1p(sum(z^2) / GL_PROPUESTA) }
  cadena <- function(inicio) {
    out <- matrix(NA_real_, ITER, d); th <- inicio; lp <- log_post(th); lq <- log_q(th); acc <- 0
    for (t in seq_len(ITER)) {
      pr <- moda + drop(Lc %*% rnorm(d)) * sqrt(GL_PROPUESTA / rchisq(1, GL_PROPUESTA))
      lpp <- log_post(pr); lqp <- log_q(pr)
      if (log(runif(1)) < (lpp - lp) - (lqp - lq)) { th <- pr; lp <- lpp; lq <- lqp; acc <- acc + 1 }
      pr <- th + esc * drop(Lc %*% rnorm(d)); lpp <- log_post(pr)
      if (log(runif(1)) < lpp - lp) { th <- pr; lp <- lpp; lq <- log_q(th) }
      out[t, ] <- th
    }
    attr(out, "acept") <- acc / ITER
    out
  }
  inicios <- lapply(seq_len(CHAINS), function(k) moda + 3 * drop(Lc %*% rnorm(d)))
  cadenas <- if (n_nucleos > 1) parallel::mclapply(inicios, cadena, mc.cores = n_nucleos, mc.set.seed = TRUE) else lapply(inicios, cadena)
  if (any(vapply(cadenas, function(x) inherits(x, "try-error") || is.null(x), logical(1))))
    stop("Falló una cadena en paralelo (¿memoria?). Prueba con NUCLEOS <- 1.")
  acept <- mean(vapply(cadenas, function(x) attr(x, "acept"), numeric(1)))
  cadenas <- lapply(cadenas, function(m) m[-seq_len(WARMUP), , drop = FALSE])
  rh <- vapply(seq_len(d), function(j) r_hat(sapply(cadenas, function(ch) ch[, j])), numeric(1))
  es <- vapply(seq_len(d), function(j) ess(sapply(cadenas, function(ch) ch[, j])), numeric(1))
  post_c <- do.call(rbind, cadenas)

  # Intercepto sin centrar
  b0 <- post_c[, 1]
  if (length(idx_num)) b0 <- b0 - drop(post_c[, idx_num, drop = FALSE] %*% centros)
  for (v in cats) b0 <- b0 - drop(post_c[, idx_cat[[v]], drop = FALSE] %*% pbar[[v]][-1])
  beta <- post_c; beta[, 1] <- b0
  colnames(beta) <- c("(Intercept)", nombres[-1])

  list(attrs = attrs, nums = nums, cats = cats, idx_num = idx_num, idx_cat = idx_cat, d = d,
       grupos = nrow(gr), beta = beta, aceptacion = acept,
       rhat_max = max(rh), ess_min = min(es),
       resumen = t(apply(beta, 2, quantile, c(0.10, 0.50, 0.90))))
}

# Probabilidad media de cada grupo de prueba (agrupación fina) según un modelo
pi_prueba <- function(fit) {
  B <- fit$beta[sample(nrow(fit$beta), min(DRAWS_PRED, nrow(fit$beta))), , drop = FALSE]
  out <- numeric(nrow(test_f))
  for (i in split(seq_len(nrow(test_f)), ceiling(seq_len(nrow(test_f)) / 5000))) {
    g <- test_f[i, , drop = FALSE]
    E <- cbind(1, matriz_num(g, fit$nums)) %*% t(B[, c(1, fit$idx_num), drop = FALSE])
    for (v in fit$cats) E <- E + rbind(0, t(B[, fit$idx_cat[[v]], drop = FALSE]))[g[[v]], , drop = FALSE]
    out[i] <- rowMeans(plogis(E))
  }
  out
}
clasif <- function(p) {
  uno <- p >= CUTOFF; viv <- as.numeric(test_f$n - test_f$k); mue <- as.numeric(test_f$k)
  c(sensibilidad = sum(mue[uno]) / sum(mue), especificidad = sum(viv[!uno]) / sum(viv),
    exactitud = (sum(mue[uno]) + sum(viv[!uno])) / sum(test_f$n))
}
lpd <- function(p) sum(test_f$k * log(p) + (test_f$n - test_f$k) * log1p(-p))

# ---- 5. Ajustar todos los modelos ------------------------------------------
subconjuntos <- c(list(character(0)),
                  unlist(lapply(seq_along(ATRIBUTOS), function(m) combn(ATRIBUTOS, m, simplify = FALSE)), recursive = FALSE))
nombre_modelo <- function(a) if (length(a) == 0) "solo intercepto" else paste(a, collapse = " + ")
cat(sprintf("\nAjustando %d modelos (%d cadenas x %d iteraciones, %d núcleos) ...\n",
            length(subconjuntos), CHAINS, ITER, n_nucleos))

ajustes <- list(); probs <- list()
for (j in seq_along(subconjuntos)) {
  a <- subconjuntos[[j]]; t0 <- Sys.time()
  fit <- ajustar_modelo(a)
  p   <- pi_prueba(fit)
  fit$beta <- fit$beta[sample(nrow(fit$beta), min(DRAWS_PRED, nrow(fit$beta))), , drop = FALSE]  # guardar menos
  nm <- nombre_modelo(a)
  ajustes[[nm]] <- fit; probs[[nm]] <- p
  ajustes[[nm]]$segundos <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("  [%2d/%d] %-48s grupos %8s | R-hat máx %.3f | lpd/caso %.5f | %5.1f s\n",
              j, length(subconjuntos), nm, miles(fit$grupos), fit$rhat_max, lpd(p) / sum(test_f$n),
              ajustes[[nm]]$segundos))
}

# ---- 6. Comparación ---------------------------------------------------------
lpds  <- vapply(probs, lpd, numeric(1))
mejor <- names(which.max(lpds))
N_te  <- sum(test_f$n)
# Error estándar de la diferencia con el mejor modelo, caso por caso (como elpd_diff / se_diff)
se_dif <- vapply(names(probs), function(m) {
  a <- log(probs[[m]]) - log(probs[[mejor]])               # aporte de cada muerte
  b <- log1p(-probs[[m]]) - log1p(-probs[[mejor]])         # aporte de cada sobreviviente
  media <- (sum(test_f$k * a) + sum((test_f$n - test_f$k) * b)) / N_te
  m2    <- (sum(test_f$k * a^2) + sum((test_f$n - test_f$k) * b^2)) / N_te
  sqrt(N_te * max(m2 - media^2, 0))
}, numeric(1))

tabla <- data.frame(
  modelo        = names(probs),
  n_atributos   = vapply(ajustes, function(f) length(f$attrs), integer(1)),
  parametros    = vapply(ajustes, function(f) f$d, integer(1)),
  elpd_dif      = round(lpds - lpds[[mejor]], 1),
  se_dif        = round(se_dif, 1),
  lpd_por_caso  = round(lpds / N_te, 5),
  t(vapply(probs, function(p) round(clasif(p), 4), numeric(3))),
  rhat_max      = round(vapply(ajustes, `[[`, numeric(1), "rhat_max"), 3),
  ess_min       = round(vapply(ajustes, `[[`, numeric(1), "ess_min")),
  segundos      = round(vapply(ajustes, `[[`, numeric(1), "segundos"), 1),
  row.names = NULL, check.names = FALSE)
tabla <- tabla[order(-tabla$elpd_dif), ]
tabla$distinguible <- ifelse(tabla$modelo == mejor, "mejor",
                      ifelse(-tabla$elpd_dif > 2 * tabla$se_dif, "peor", "empata"))
write.csv(tabla, SALIDA_CSV, row.names = FALSE)

cat(sprintf("\nMejor modelo (mayor log densidad predictiva en %s casos de prueba): %s\n", miles(N_te), mejor))
cat("elpd_dif = diferencia con el mejor (0 = el mejor); 'empata' = a menos de 2 errores estándar\n\n")
print(tabla[, c("modelo", "parametros", "elpd_dif", "se_dif", "exactitud", "sensibilidad", "especificidad", "rhat_max", "distinguible")],
      row.names = FALSE)
if (max(tabla$rhat_max) > 1.05) warning("Algún modelo tiene R-hat > 1.05: aumenta ITER y vuelve a correr.")

# Aporte de cada atributo: mejora media de la lpd al AGREGARLO a un modelo que no lo tenía
aporte <- vapply(ATRIBUTOS, function(at) {
  sin <- Filter(function(a) !(at %in% a), subconjuntos)
  mean(vapply(sin, function(a) lpds[[nombre_modelo(c(a, at)[order(match(c(a, at), ATRIBUTOS))])]] - lpds[[nombre_modelo(a)]], numeric(1)))
}, numeric(1))
cat(sprintf("\nMejora media de la log densidad predictiva al agregar cada atributo (sobre los %d modelos que no lo tienen):\n",
            2^(length(ATRIBUTOS) - 1)))
print(round(sort(aporte, decreasing = TRUE), 1))

saveRDS(list(tabla = tabla, aporte = aporte, mejor = mejor, niveles = niveles,
             resumenes = lapply(ajustes, function(f) f$resumen), ajustes = ajustes), SALIDA_RDS)

# ---- 7. Informe PDF ---------------------------------------------------------
pagina_texto <- function(titulo, lineas, cex = 0.75, por_pagina = 52) {
  if (length(lineas) == 0) lineas <- ""
  for (k in seq_along(bl <- split(lineas, ceiling(seq_along(lineas) / por_pagina)))) {
    op <- par(mar = c(1, 1, 2, 1)); plot.new()
    title(if (k == 1) titulo else paste(titulo, "(cont.)"), adj = 0, cex.main = 1.2)
    text(0, 1 - (seq_along(bl[[k]]) - 1) / por_pagina, bl[[k]], adj = c(0, 1), family = "mono", cex = cex)
    par(op)
  }
}
salida_texto <- function(x) capture.output(print(x, row.names = FALSE))
pdf(SALIDA_PDF, width = 11, height = 8.5)
tryCatch({
  pagina_texto("Selección de modelos: todas las combinaciones de atributos", c(
    sprintf("Generado: %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
    sprintf("Entrenamiento: %s casos | Prueba: %s casos | corte = %g", miles(sum(train_f$n)), miles(N_te), CUTOFF),
    sprintf("MCMC por modelo: %d cadenas x %d iteraciones (%d de calentamiento)", CHAINS, ITER, WARMUP), "",
    sprintf("Mejor modelo: %s", mejor),
    "elpd_dif = log densidad predictiva en prueba menos la del mejor modelo (0 = el mejor).",
    "se_dif = su error estándar; 'empata' = la diferencia es menor que 2 errores estándar.", "",
    salida_texto(tabla[, c("modelo", "parametros", "elpd_dif", "se_dif", "exactitud", "sensibilidad", "especificidad", "distinguible")])))

  # Gráfico: elpd_dif +/- 2 SE por modelo (todos, y luego un acercamiento a los 12 mejores)
  grafico_comp <- function(tb, titulo) {
    op <- par(mar = c(4.5, 19, 3, 1)); on.exit(par(op))
    tb <- tb[nrow(tb):1, ]
    y  <- seq_len(nrow(tb))
    xr <- range(c(tb$elpd_dif - 2 * tb$se_dif, tb$elpd_dif + 2 * tb$se_dif, 0))
    col <- ifelse(tb$distinguible == "peor", "grey55", "#4C72B0")
    plot(tb$elpd_dif, y, xlim = xr, yaxt = "n", pch = 19, col = col, ylab = "", main = titulo,
         xlab = "elpd_dif (diferencia con el mejor modelo) ± 2 SE")
    segments(tb$elpd_dif - 2 * tb$se_dif, y, tb$elpd_dif + 2 * tb$se_dif, y, col = col, lwd = 2)
    abline(v = 0, lty = 2, col = "grey40")
    axis(2, at = y, labels = tb$modelo, las = 1, cex.axis = if (nrow(tb) > 40) 0.5 else if (nrow(tb) > 16) 0.7 else 0.85)
    legend("bottomleft", pch = 19, col = c("#4C72B0", "grey55"), bty = "n", cex = 0.85,
           legend = c("mejor o a menos de 2 SE del mejor", "claramente peor (más de 2 SE)"))
  }
  grafico_comp(tabla, sprintf("Comparación de los %d modelos en la muestra de prueba", nrow(tabla)))
  grafico_comp(head(tabla, 12), "Acercamiento: los 12 mejores modelos")

  # Aporte de cada atributo
  op <- par(mar = c(4.5, 10, 3, 3))
  ap <- sort(aporte)
  bp <- barplot(ap, horiz = TRUE, las = 1, col = "#4C72B0", border = NA, xlim = c(min(0, ap), max(ap) * 1.15),
                main = "Mejora media de la log densidad predictiva al agregar cada atributo",
                xlab = "Cambio en lpd (más alto = el atributo aporta más)")
  text(pmax(ap, 0), bp, labels = format(round(ap, 1), nsmall = 1), pos = 4, cex = 0.9)
  par(op)

  pagina_texto(paste("Coeficientes del mejor modelo:", mejor), c(
    "Escala log(odds) (10% - 90% = intervalo creíble del 80%):",
    capture.output(print(round(ajustes[[mejor]]$resumen, 4))), "",
    "Escala de odds (exp):",
    capture.output(print(round(exp(ajustes[[mejor]]$resumen), 4)))), cex = 0.65, por_pagina = 60)
}, finally = dev.off())

cat(sprintf("\nTabla: %s | Informe: %s | Resultados: %s\n", SALIDA_CSV, SALIDA_PDF, SALIDA_RDS))
cat(sprintf("Tiempo total: %.1f minutos\n", as.numeric(difftime(Sys.time(), t_total, units = "mins"))))
