# =============================================================================
# descriptivo.R — Análisis descriptivo de los casos del modelo
#
#   Parte 1. Descripción de la población (univariado)
#     1. Tabla 1: características en el total, en quienes murieron y en quienes
#        se recuperaron, lado a lado
#     2. Edad: histograma y distribución por grupos (0-9, 10-19, ..., 80+)
#     3. Curva epidémica por semana de notificación, con la apertura de cada etapa
#
#   Entrada: salida/datos_modelo.rds (creado por eda.R)
#   Salida:  carpeta salida/descriptivo/ (tablas .csv y .md, figuras .png y un .txt
#            con todo lo que se imprime)
# =============================================================================

setwd("/home/corvus/hom1")
getwd()


# ---- 0. Configuración --------------------------------------------------------
RUTA_RDS   <- "salida/datos_modelo.rds"
DIR_SALIDA <- "salida/descriptivo"
SALIDA_TXT <- file.path(DIR_SALIDA, "descriptivo_univariado.txt")

# Apertura de las etapas 1 a 5 del Plan Nacional de Vacunación (las mismas de eda.R)
APERTURAS <- as.Date(c("2021-02-17", "2021-03-06", "2021-05-21", "2021-06-18", "2021-07-14"))

# Grupos de edad: [0,10), [10,20), ..., [70,80), [80, más)
CORTES_EDAD    <- c(seq(0, 80, by = 10), Inf)
ETIQUETAS_EDAD <- c(paste0(seq(0, 70, 10), "-", seq(9, 79, 10)), "80+")

# Nombres para tablas y gráficos (los niveles de los factores no cambian)
NOMBRES_SEXO  <- c(f = "Mujer", m = "Hombre")
NOMBRES_ETNIA <- c(otro = "Otro", indigena = "Indígena", negro_afrocolombiano = "Negro/afrocolombiano",
                   raizal = "Raizal", rom = "Rom")
NOMBRES_ETAPA <- c(pre_vacunacion = "Pre-vacunación", etapa_1 = "Etapa 1", etapa_2 = "Etapa 2",
                   etapa_3 = "Etapa 3", etapa_4 = "Etapa 4", etapa_5 = "Etapa 5")
NOMBRES_DEP <- c(
  "bogota" = "Bogotá, D.C.", "antioquia" = "Antioquia", "valle" = "Valle del Cauca",
  "atlantico" = "Atlántico", "cundinamarca" = "Cundinamarca", "santander" = "Santander",
  "bolivar" = "Bolívar", "boyaca" = "Boyacá", "tolima" = "Tolima",
  "norte santander" = "Norte de Santander", "cordoba" = "Córdoba", "caldas" = "Caldas",
  "magdalena" = "Magdalena", "risaralda" = "Risaralda", "cesar" = "Cesar", "narino" = "Nariño",
  "meta" = "Meta", "huila" = "Huila", "cauca" = "Cauca", "quindio" = "Quindío", "sucre" = "Sucre",
  "guajira" = "La Guajira", "casanare" = "Casanare", "caqueta" = "Caquetá", "putumayo" = "Putumayo",
  "choco" = "Chocó", "arauca" = "Arauca", "san andres" = "San Andrés", "amazonas" = "Amazonas",
  "guaviare" = "Guaviare", "vichada" = "Vichada", "guainia" = "Guainía", "vaupes" = "Vaupés")

dir.create(DIR_SALIDA, showWarnings = FALSE, recursive = TRUE)

# ---- Funciones de apoyo -------------------------------------------------------
miles <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)

# Cambia los nombres de los niveles de un factor (para mostrar), sin cambiar su orden
etiquetar <- function(x, nombres) {
  niv <- levels(x)
  levels(x) <- ifelse(niv %in% names(nombres), nombres[niv], niv)
  x
}

# Guarda una figura en PNG y, si la sesión es interactiva, también la muestra en pantalla
figura <- function(nombre, dibujo, ancho = 10, alto = 6) {
  archivo <- file.path(DIR_SALIDA, paste0(nombre, ".png"))
  png(archivo, width = ancho, height = alto, units = "in", res = 150)
  tryCatch(dibujo(), finally = dev.off())
  if (interactive())
    tryCatch(dibujo(), error = function(e)
      message("No se pudo dibujar en pantalla (", conditionMessage(e),
              "). La figura está en ", archivo))
  message("Figura guardada: ", archivo)
}

# Convierte una matriz de texto en una tabla markdown (para pegar en el colab)
a_markdown <- function(m, encabezado, alineacion) {
  c(paste0("| ", paste(encabezado, collapse = " | "), " |"),
    paste0("|", paste(alineacion, collapse = "|"), "|"),
    apply(m, 1, function(f) paste0("| ", paste(f, collapse = " | "), " |")))
}
escribir_md <- function(lineas, archivo) {
  con <- file(archivo, open = "w", encoding = "UTF-8"); on.exit(close(con))
  writeLines(lineas, con)
  message("Tabla markdown guardada: ", archivo)
}

# ---- 1. Carga de datos --------------------------------------------------------
sink(SALIDA_TXT, split = TRUE)   # desde aquí, todo se imprime y se guarda en SALIDA_TXT

d <- readRDS(RUTA_RDS)
cat("Archivo:", RUTA_RDS, "\n")
cat("Casos:", miles(nrow(d)), "| muertes por COVID-19:", miles(sum(d$y)),
    sprintf("(%.3f %%)", 100 * mean(d$y)), "\n")
cat("Notificación: del", format(min(d$fecha_de_notificacion)), "al",
    format(max(d$fecha_de_notificacion)), "\n")

# Variables derivadas que se usan en este script (y en las partes siguientes)
d$grupo_edad <- cut(d$edad_anios, breaks = CORTES_EDAD, right = FALSE, labels = ETIQUETAS_EDAD)
if (anyNA(d$grupo_edad)) stop("Hay edades que no quedaron en ningún grupo; revisa CORTES_EDAD.")
d$semana <- cut(d$fecha_de_notificacion, "week")     # factor: lunes de cada semana

# ---- 2. Tabla 1 ---------------------------------------------------------------
cat("\n", strrep("=", 78), "\n 1. Tabla 1: características de los casos según desenlace\n",
    strrep("=", 78), "\n", sep = "")

grupos  <- list(Total = rep(TRUE, nrow(d)), Murieron = d$y == 1, Recuperados = d$y == 0)
n_grupo <- vapply(grupos, sum, numeric(1))
COLS_T1 <- c("Variable", "Nivel", names(grupos))

# Filas de una variable categórica: n (% dentro de cada columna)
filas_cat <- function(x, etiqueta) {
  cols <- vapply(grupos, function(g) {
    k <- as.integer(table(x[g]))
    sprintf("%s (%.1f %%)", miles(k), 100 * k / sum(g))
  }, character(nlevels(x)))
  m <- cbind(c(etiqueta, rep("", nlevels(x) - 1)), levels(x), matrix(cols, nrow = nlevels(x)))
  colnames(m) <- COLS_T1
  m
}

# Filas de una variable numérica: media (DE), mediana [RIC], mínimo - máximo
filas_num <- function(x, etiqueta) {
  cols <- vapply(grupos, function(g) {
    v <- x[g]
    q <- quantile(v, c(0.25, 0.5, 0.75))
    c(sprintf("%.1f (%.1f)", mean(v), sd(v)),
      sprintf("%.0f [%.0f-%.0f]", q[2], q[1], q[3]),
      sprintf("%.3f - %.0f", min(v), max(v)))
  }, character(3))
  m <- cbind(c(etiqueta, "", ""), c("media (DE)", "mediana [RIC]", "mínimo - máximo"), cols)
  colnames(m) <- COLS_T1
  m
}

fila_n <- matrix(c("Casos", "n", miles(n_grupo)), nrow = 1, dimnames = list(NULL, COLS_T1))

tabla1 <- rbind(
  fila_n,
  filas_num(d$edad_anios, "Edad (años)"),
  filas_cat(d$grupo_edad, "Grupo de edad"),
  filas_cat(etiquetar(d$sexo, NOMBRES_SEXO), "Sexo"),
  filas_cat(etiquetar(d$etnia, NOMBRES_ETNIA), "Pertenencia étnica"),
  filas_cat(etiquetar(d$etapa, NOMBRES_ETAPA), "Etapa de vacunación"),
  filas_cat(etiquetar(d$departamento, NOMBRES_DEP), "Departamento")
)

print(as.data.frame(tabla1), row.names = FALSE, right = FALSE)
cat("\nPorcentajes calculados dentro de cada columna. DE = desviación estándar;",
    "RIC = rango intercuartílico.\n")

write.csv(tabla1, file.path(DIR_SALIDA, "tabla1.csv"), row.names = FALSE, fileEncoding = "UTF-8")
t1_md <- tabla1
t1_md[, "Variable"] <- ifelse(t1_md[, "Variable"] == "", "", paste0("**", t1_md[, "Variable"], "**"))
escribir_md(c(a_markdown(t1_md,
                         encabezado = c("Variable", "Nivel",
                                        sprintf("Total (n = %s)", miles(n_grupo["Total"])),
                                        sprintf("Murieron (n = %s)", miles(n_grupo["Murieron"])),
                                        sprintf("Recuperados (n = %s)", miles(n_grupo["Recuperados"]))),
                         alineacion = c("---", "---", "---:", "---:", "---:")),
              "",
              "*Porcentajes calculados dentro de cada columna. DE = desviación estándar; RIC = rango intercuartílico.*"),
            file.path(DIR_SALIDA, "tabla1.md"))

# ---- 3. Edad --------------------------------------------------------------------
cat("\n", strrep("=", 78), "\n 2. Edad\n", strrep("=", 78), "\n", sep = "")

cat("\n-- 3.1 Resumen de la edad (años) --\n")
print(summary(d$edad_anios))

t_edad    <- table(d$grupo_edad)
dist_edad <- data.frame(grupo_edad = names(t_edad),
                        casos      = as.integer(t_edad),
                        pct        = round(100 * as.integer(t_edad) / nrow(d), 2))
cat("\n-- 3.2 Distribución por grupo de edad --\n")
print(dist_edad, row.names = FALSE)
write.csv(dist_edad, file.path(DIR_SALIDA, "distribucion_edad.csv"), row.names = FALSE)

# Histograma por año de edad (los menores de 1 año caen en la primera barra)
figura("edad_histograma", function() {
  op <- par(mar = c(5, 5, 4, 1)); on.exit(par(op))
  h <- hist(d$edad_anios, breaks = seq(0, ceiling(max(d$edad_anios)) + 1, by = 1),
            right = FALSE, plot = FALSE)
  h$counts <- h$counts / 1000
  plot(h, col = "grey75", border = "white", las = 1,
       main = "Distribución de la edad de los casos",
       xlab = "Edad (años)", ylab = "Casos (miles)")
  med <- median(d$edad_anios)
  abline(v = med, lty = 2, lwd = 2, col = "firebrick")
  legend("topright", bty = "n", lty = 2, lwd = 2, col = "firebrick",
         legend = sprintf("Mediana: %.0f años", med))
})

# Barras por grupo de edad, con el porcentaje encima de cada barra
figura("edad_grupos", function() {
  op <- par(mar = c(5, 5, 4, 1)); on.exit(par(op))
  alturas <- dist_edad$casos / 1000
  bp <- barplot(alturas, names.arg = dist_edad$grupo_edad, col = "steelblue", border = NA, las = 1,
                ylim = c(0, max(alturas) * 1.12),
                main = "Casos por grupo de edad", xlab = "Grupo de edad (años)", ylab = "Casos (miles)")
  text(bp, alturas, labels = sprintf("%.1f %%", dist_edad$pct), pos = 3, cex = 0.85, xpd = TRUE)
})

# ---- 4. Curva epidémica -------------------------------------------------------------
cat("\n", strrep("=", 78), "\n 3. Curva epidémica por semana de notificación\n",
    strrep("=", 78), "\n", sep = "")

fechas_sem  <- as.Date(levels(d$semana))
casos_sem   <- as.integer(table(d$semana))
muertes_sem <- as.integer(tapply(d$y, d$semana, sum))
muertes_sem[is.na(muertes_sem)] <- 0L                      # semanas sin casos
curva <- data.frame(semana = fechas_sem, casos = casos_sem, muertes = muertes_sem)
write.csv(curva, file.path(DIR_SALIDA, "curva_epidemica.csv"), row.names = FALSE)

cat("\n  Semanas:", nrow(curva), "(cada semana empieza el lunes)\n")
cat("\n-- 4.1 Las 5 semanas con más casos --\n")
print(head(curva[order(-curva$casos), ], 5), row.names = FALSE)
cat("\n-- 4.2 Las 5 semanas con más muertes --\n")
print(head(curva[order(-curva$muertes), ], 5), row.names = FALSE)

figura("curva_epidemica", function() {
  op <- par(mfrow = c(2, 1), mar = c(3, 5, 3, 1), oma = c(2, 0, 0, 0)); on.exit(par(op))
  marcas <- seq(as.Date("2020-03-01"), max(fechas_sem) + 31, by = "3 months")
  panel <- function(y, titulo, eje_y, color) {
    plot(fechas_sem, y, type = "h", lwd = 2, lend = 1, col = color, las = 1,
         xaxt = "n", xlab = "", ylab = eje_y, main = titulo, ylim = c(0, max(y) * 1.08))
    axis.Date(1, at = marcas, format = "%Y-%m", cex.axis = 0.8)
    abline(v = APERTURAS, lty = 2, col = "grey30")
    mtext(paste0("E", 1:5), side = 3, at = APERTURAS, line = 0.1, cex = 0.7)
  }
  panel(casos_sem / 1000, "Casos por semana de notificación", "Casos (miles)", "steelblue")
  panel(muertes_sem, "Muertes por COVID-19 por semana de notificación", "Muertes", "firebrick")
  mtext("Líneas punteadas (E1 a E5): apertura de las etapas del Plan Nacional de Vacunación",
        side = 1, outer = TRUE, line = 0.5, cex = 0.8)
}, ancho = 11, alto = 7)


# ---- Fin ------------------------------------------------------------------------------
sink()
message("Listo. Todo lo impreso quedó en ", SALIDA_TXT)

# =============================================================================
# descriptivo.R — Parte 2. ¿Cómo cambia la letalidad con cada variable? (bivariado con y)
#
#   5. Letalidad por grupo de edad (tabla y gráfico)
#   6. Logit empírico por edad (¿es lineal el log-odds en la edad?)
#   7. Letalidad por sexo, etnia, etapa y departamento, con IC 95 %
#   8. Letalidad semanal en el tiempo, junto a la curva epidémica
#
#   Pegar AL FINAL de descriptivo.R (después de la Parte 1). Usa los objetos que
#   crea la Parte 1: d (con grupo_edad y semana), figura(), miles(), etiquetar(),
#   a_markdown(), escribir_md(), APERTURAS, NOMBRES_* y DIR_SALIDA.
# =============================================================================

SALIDA_TXT2 <- file.path(DIR_SALIDA, "descriptivo_bivariado.txt")
sink(SALIDA_TXT2, split = TRUE)

LETALIDAD_NAL <- mean(d$y)
cat("Letalidad global:", sprintf("%.3f %%", 100 * LETALIDAD_NAL),
    "(", miles(sum(d$y)), "muertes /", miles(nrow(d)), "casos )\n")

# ---- Funciones de apoyo de la Parte 2 ---------------------------------------------

# Intervalo de confianza de Wilson para una proporción k/n. Es mejor que el
# intervalo "p ± 1.96·EE" cuando p es pequeña o n es pequeño (grupos con pocas muertes).
ic_wilson <- function(k, n, nivel = 0.95) {
  z <- qnorm(1 - (1 - nivel) / 2)
  p <- k / n
  centro <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  margen <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  cbind(inf = centro - margen, sup = centro + margen)
}

# Letalidad por nivel de un factor: casos, muertes, letalidad (%), IC 95 % y OR crudo
# respecto al PRIMER nivel (la referencia del modelo)
tabla_letalidad <- function(x, nombres = NULL) {
  if (!is.null(nombres)) x <- etiquetar(x, nombres)
  n <- as.integer(table(x))
  k <- as.integer(tapply(d$y, x, sum)); k[is.na(k)] <- 0L
  ic   <- ic_wilson(k, n)
  odds <- k / (n - k)
  data.frame(nivel = levels(x), casos = n, muertes = k,
             letalidad = 100 * k / n, ic_inf = 100 * ic[, "inf"], ic_sup = 100 * ic[, "sup"],
             or_crudo = odds / odds[1], stringsAsFactors = FALSE)
}

# Imprime la tabla y la guarda en .csv y .md
guardar_tabla <- function(tab, nombre, titulo_nivel) {
  print(transform(tab, letalidad = round(letalidad, 3), ic_inf = round(ic_inf, 3),
                  ic_sup = round(ic_sup, 3), or_crudo = round(or_crudo, 3)), row.names = FALSE)
  write.csv(tab, file.path(DIR_SALIDA, paste0(nombre, ".csv")), row.names = FALSE,
            fileEncoding = "UTF-8")
  m <- cbind(tab$nivel, miles(tab$casos), miles(tab$muertes),
             sprintf("%.2f (%.2f-%.2f)", tab$letalidad, tab$ic_inf, tab$ic_sup),
             sprintf("%.2f", tab$or_crudo))
  escribir_md(c(a_markdown(m, c(titulo_nivel, "Casos", "Muertes", "Letalidad % (IC 95 %)",
                                "OR crudo"),
                           c("---", "---:", "---:", "---:", "---:")),
                "", sprintf("*OR crudo respecto a %s. IC 95 %% de Wilson.*", tab$nivel[1])),
              file.path(DIR_SALIDA, paste0(nombre, ".md")))
}

# Gráfico de puntos horizontal: letalidad con su IC 95 % y la letalidad nacional.
# ordenar = TRUE ordena de menor (abajo) a mayor (arriba); si no, respeta el orden
# de los niveles (el primero arriba).
grafico_puntos <- function(tab, titulo, ordenar = FALSE, log_x = FALSE) {
  if (ordenar) { tab <- tab[order(tab$letalidad), ]; yy <- seq_len(nrow(tab)) }
  else yy <- rev(seq_len(nrow(tab)))
  op <- par(mar = c(5, 0.5 * max(nchar(tab$nivel)) + 1.5, 4, 2)); on.exit(par(op))
  plot(tab$letalidad, yy, type = "n", yaxt = "n", ylab = "", main = titulo,
       xlab = if (log_x) "Letalidad (%, escala logarítmica)" else "Letalidad (%)",
       xlim = range(c(tab$ic_inf, tab$ic_sup, 100 * LETALIDAD_NAL)),
       ylim = c(0.5, nrow(tab) + 0.5), log = if (log_x) "x" else "")
  abline(h = yy, col = "grey92")
  abline(v = 100 * LETALIDAD_NAL, lty = 2, col = "firebrick")
  segments(tab$ic_inf, yy, tab$ic_sup, yy, lwd = 2, col = "grey45")
  points(tab$letalidad, yy, pch = 19, col = "steelblue")
  axis(2, at = yy, labels = tab$nivel, las = 1, cex.axis = 0.85, tick = FALSE)
  legend("bottomright", bty = "n", cex = 0.8, lty = c(2, 1), lwd = c(1, 2),
         col = c("firebrick", "grey45"),
         legend = c(sprintf("Letalidad nacional: %.2f %%", 100 * LETALIDAD_NAL), "IC 95 %"))
}

# ---- 5. Letalidad por grupo de edad -------------------------------------------------
cat("\n", strrep("=", 78), "\n 5. Letalidad por grupo de edad\n", strrep("=", 78), "\n", sep = "")
tab_edad <- tabla_letalidad(d$grupo_edad)
guardar_tabla(tab_edad, "letalidad_grupo_edad", "Grupo de edad")
cat("  (OR crudo respecto al grupo 0-9)\n")

figura("letalidad_grupo_edad", function()
  grafico_puntos(tab_edad, "Letalidad por grupo de edad", log_x = TRUE), ancho = 9, alto = 6)

# ---- 6. Logit empírico por edad ----------------------------------------------------------
cat("\n", strrep("=", 78), "\n 6. Logit empírico por edad\n", strrep("=", 78), "\n", sep = "")

# Logit empírico de cada grupo: log((muertes + 0.5) / (recuperados + 0.5)).
# El 0.5 evita log(0) en grupos sin muertes. ee = error estándar aproximado del logit.
logit_empirico <- function(grupo, edad_centro) {
  n <- as.integer(table(grupo))
  k <- as.integer(tapply(d$y, grupo, sum)); k[is.na(k)] <- 0L
  data.frame(edad = edad_centro, casos = n, muertes = k,
             letalidad = 100 * k / n,
             logit = log((k + 0.5) / (n - k + 0.5)),
             ee = sqrt(1 / (k + 0.5) + 1 / (n - k + 0.5)))
}

# 6.1 Por año de edad (0, 1, ..., 99, y 100+ juntos)
edad_1  <- factor(pmin(floor(d$edad_anios), 100), levels = 0:100)
le_1    <- logit_empirico(edad_1, c(0:99, 100) + 0.5)
le_1$grupo <- c(as.character(0:99), "100+")

# 6.2 Por grupos de 5 años (0-4, ..., 95-99, 100+)
edad_5  <- cut(d$edad_anios, c(seq(0, 100, 5), Inf), right = FALSE,
               labels = c(paste0(seq(0, 95, 5), "-", seq(4, 99, 5)), "100+"))
le_5    <- logit_empirico(edad_5, seq(2.5, 102.5, 5))
le_5$grupo <- levels(edad_5)
cat("\n-- 6.2 Logit empírico por grupos de 5 años --\n")
print(transform(le_5[, c("grupo", "casos", "muertes", "letalidad", "logit", "ee")],
                letalidad = round(letalidad, 3), logit = round(logit, 3), ee = round(ee, 3)),
      row.names = FALSE)
write.csv(le_1, file.path(DIR_SALIDA, "logit_empirico_1anio.csv"), row.names = FALSE)
write.csv(le_5, file.path(DIR_SALIDA, "logit_empirico_5anios.csv"), row.names = FALSE)

# 6.3 Recta de referencia: regresión logística con SOLO la edad (sin las demás variables),
#     ajustada sobre los conteos por año de edad. Es lo que el modelo supondría si la
#     edad fuera el único predictor: un log-odds lineal en la edad.
ref <- glm(cbind(muertes, casos - muertes) ~ edad, family = binomial, data = le_1)
b   <- coef(ref)
cat("\n-- 6.3 Recta de referencia (solo edad, ajuste frecuentista sobre los conteos) --\n")
cat(sprintf("  log-odds = %.3f + %.4f · edad   ->   OR por década = exp(10 · %.4f) = %.2f\n",
            b[1], b[2], b[2], exp(10 * b[2])))

grafico_logit <- function(tab, rango_x, titulo) {
  sub <- tab[tab$edad >= rango_x[1] & tab$edad <= rango_x[2], ]
  inf <- sub$logit - 1.96 * sub$ee; sup <- sub$logit + 1.96 * sub$ee
  plot(sub$edad, sub$logit, type = "n", xlim = rango_x, ylim = range(c(inf, sup)),
       xlab = "Edad (años)", ylab = "Logit empírico: log(muertes / recuperados)",
       main = titulo, las = 1)
  segments(sub$edad, inf, sub$edad, sup, col = "grey70")
  curve(b[1] + b[2] * x, from = rango_x[1], to = rango_x[2], add = TRUE,
        col = "firebrick", lwd = 2, lty = 2)
  points(sub$edad, sub$logit, pch = 19, cex = 0.7, col = "steelblue")
  # eje derecho en la escala de letalidad, para leer el gráfico en porcentajes
  p <- c(0.01, 0.05, 0.1, 0.5, 1, 5, 10, 25, 50) / 100
  en_rango <- qlogis(p) >= par("usr")[3] & qlogis(p) <= par("usr")[4]
  axis(4, at = qlogis(p)[en_rango], labels = paste0(100 * p[en_rango], " %"),
       las = 1, cex.axis = 0.75, col.axis = "grey30")
  mtext("Letalidad equivalente", side = 4, line = 3.3, cex = 0.75, col = "grey30")
}

figura("logit_empirico_edad", function() {
  op <- par(mfrow = c(1, 2), mar = c(5, 5, 4, 4.5)); on.exit(par(op))
  grafico_logit(le_1, c(0, 101), "Todas las edades (por año de edad)")
  legend("topleft", bty = "n", cex = 0.8, pch = c(19, NA, NA), lty = c(NA, 1, 2),
         lwd = c(NA, 1, 2), col = c("steelblue", "grey70", "firebrick"),
         legend = c("Logit empírico", "IC 95 %", "Recta: log-odds lineal en la edad"))
  grafico_logit(le_1, c(0, 30), "Detalle: 0 a 30 años")
}, ancho = 13, alto = 6)

figura("logit_empirico_edad_5anios", function() {
  op <- par(mar = c(5, 5, 4, 4.5)); on.exit(par(op))
  grafico_logit(le_5, c(0, 105), "Logit empírico por grupos de 5 años")
}, ancho = 9, alto = 6)

# ---- 7. Letalidad por sexo, etnia, etapa y departamento --------------------------------
cat("\n", strrep("=", 78), "\n 7. Letalidad por sexo, etnia, etapa y departamento\n",
    strrep("=", 78), "\n", sep = "")

cat("\n-- 7.1 Sexo --\n")
tab_sexo <- tabla_letalidad(d$sexo, NOMBRES_SEXO)
guardar_tabla(tab_sexo, "letalidad_sexo", "Sexo")

cat("\n-- 7.2 Pertenencia étnica --\n")
tab_etnia <- tabla_letalidad(d$etnia, NOMBRES_ETNIA)
guardar_tabla(tab_etnia, "letalidad_etnia", "Pertenencia étnica")

cat("\n-- 7.3 Etapa de vacunación --\n")
tab_etapa <- tabla_letalidad(d$etapa, NOMBRES_ETAPA)
guardar_tabla(tab_etapa, "letalidad_etapa", "Etapa")

cat("\n-- 7.4 Departamento --\n")
tab_dep <- tabla_letalidad(d$departamento, NOMBRES_DEP)
guardar_tabla(tab_dep, "letalidad_departamento", "Departamento")

figura("letalidad_sexo_etnia_etapa", function() {
  op <- par(mfrow = c(1, 3)); on.exit(par(op))
  grafico_puntos(tab_sexo,  "Sexo")
  grafico_puntos(tab_etnia, "Pertenencia étnica")
  grafico_puntos(tab_etapa, "Etapa de vacunación")
}, ancho = 15, alto = 5)

figura("letalidad_departamento", function()
  grafico_puntos(tab_dep, "Letalidad por departamento (de menor a mayor)", ordenar = TRUE),
  ancho = 9, alto = 10)

# ---- 8. Letalidad semanal en el tiempo ------------------------------------------------------
cat("\n", strrep("=", 78), "\n 8. Letalidad semanal\n", strrep("=", 78), "\n", sep = "")

MIN_CASOS_SEM <- 500   # semanas con menos casos no se grafican: su letalidad es muy inestable

n_sem <- as.integer(table(d$semana))
k_sem <- as.integer(tapply(d$y, d$semana, sum)); k_sem[is.na(k_sem)] <- 0L
ic_s  <- ic_wilson(k_sem, pmax(n_sem, 1))
let_sem <- data.frame(semana = as.Date(levels(d$semana)), casos = n_sem, muertes = k_sem,
                      letalidad = ifelse(n_sem > 0, 100 * k_sem / n_sem, NA),
                      ic_inf = ifelse(n_sem > 0, 100 * ic_s[, "inf"], NA),
                      ic_sup = ifelse(n_sem > 0, 100 * ic_s[, "sup"], NA))
let_sem$graficada <- let_sem$casos >= MIN_CASOS_SEM
write.csv(let_sem, file.path(DIR_SALIDA, "letalidad_semanal.csv"), row.names = FALSE)

cat("  Semanas:", nrow(let_sem), "| con al menos", MIN_CASOS_SEM, "casos (graficadas):",
    sum(let_sem$graficada), "\n")
cat("\n-- 8.1 Las 5 semanas con mayor letalidad (entre las graficadas) --\n")
g <- let_sem[let_sem$graficada, ]
print(head(transform(g[order(-g$letalidad), c("semana", "casos", "muertes", "letalidad")],
                     letalidad = round(letalidad, 2)), 5), row.names = FALSE)
cat("\n-- 8.2 Las 5 semanas con menor letalidad (entre las graficadas) --\n")
print(head(transform(g[order(g$letalidad), c("semana", "casos", "muertes", "letalidad")],
                     letalidad = round(letalidad, 2)), 5), row.names = FALSE)

figura("letalidad_semanal", function() {
  op <- par(mfrow = c(2, 1), mar = c(3, 5, 3, 1), oma = c(2, 0, 0, 0)); on.exit(par(op))
  marcas <- seq(as.Date("2020-03-01"), max(let_sem$semana) + 31, by = "3 months")
  xlim <- range(let_sem$semana)
  
  plot(let_sem$semana, let_sem$casos / 1000, type = "h", lwd = 2, lend = 1, col = "steelblue",
       xlim = xlim, xaxt = "n", las = 1, xlab = "", ylab = "Casos (miles)",
       main = "Casos por semana de notificación")
  axis.Date(1, at = marcas, format = "%Y-%m", cex.axis = 0.8)
  abline(v = APERTURAS, lty = 2, col = "grey30")
  mtext(paste0("E", 1:5), side = 3, at = APERTURAS, line = 0.1, cex = 0.7)
  
  plot(g$semana, g$letalidad, type = "n", xlim = xlim, ylim = range(c(g$ic_inf, g$ic_sup)),
       xaxt = "n", las = 1, xlab = "", ylab = "Letalidad (%)",
       main = sprintf("Letalidad semanal (semanas con al menos %d casos)", MIN_CASOS_SEM))
  axis.Date(1, at = marcas, format = "%Y-%m", cex.axis = 0.8)
  abline(h = 100 * LETALIDAD_NAL, lty = 3, col = "grey50")
  abline(v = APERTURAS, lty = 2, col = "grey30")
  mtext(paste0("E", 1:5), side = 3, at = APERTURAS, line = 0.1, cex = 0.7)
  segments(g$semana, g$ic_inf, g$semana, g$ic_sup, col = "grey70")
  points(g$semana, g$letalidad, pch = 19, cex = 0.5, col = "firebrick")
  
  mtext(sprintf("Líneas punteadas (E1 a E5): apertura de las etapas. Línea gris horizontal: letalidad global (%.2f %%).",
                100 * LETALIDAD_NAL), side = 1, outer = TRUE, line = 0.5, cex = 0.75)
}, ancho = 11, alto = 7)

# ---- 9. Muertes por sexo en cada etapa ---------------------------------------------
cat("\n", strrep("=", 78), "\n 9. Muertes por COVID-19 según sexo y etapa\n",
    strrep("=", 78), "\n", sep = "")

murio <- d$y == 1
muertes_sexo_etapa <- table(sexo  = etiquetar(d$sexo,  NOMBRES_SEXO)[murio],
                            etapa = etiquetar(d$etapa, NOMBRES_ETAPA)[murio])

cat("\n-- 9.1 Muertes por sexo y etapa --\n")
print(addmargins(muertes_sexo_etapa))
cat("\n-- 9.2 Porcentaje de hombres entre las muertes de cada etapa --\n")
print(round(100 * prop.table(muertes_sexo_etapa, 2)["Hombre", ], 1))
write.csv(as.data.frame.matrix(muertes_sexo_etapa),
          file.path(DIR_SALIDA, "muertes_sexo_etapa.csv"), fileEncoding = "UTF-8")

figura("muertes_sexo_etapa", function() {
  op <- par(mar = c(5, 5, 4, 1)); on.exit(par(op))
  alturas <- muertes_sexo_etapa / 1000
  bp <- barplot(alturas, beside = TRUE, col = c("#E69F00", "#0072B2"), border = NA, las = 1,
                ylim = c(0, max(alturas) * 1.15),
                main = "Muertes por COVID-19 según sexo y etapa de vacunación",
                xlab = "Etapa", ylab = "Muertes (miles)",
                legend.text = rownames(alturas),
                args.legend = list(x = "topright", bty = "n"))
  text(bp, alturas, labels = miles(as.vector(muertes_sexo_etapa)),
       pos = 3, cex = 0.75, xpd = TRUE)
}, ancho = 10, alto = 6)

# ---- 10. Confusión: ¿cómo se distribuye la edad en cada nivel de los demás predictores? ----
cat("\n", strrep("=", 78), "\n 10. Edad de los casos según sexo, etnia, etapa y departamento\n",
    strrep("=", 78), "\n", sep = "")

# Para cada nivel: casos, % de casos con 60 años o más, edad mediana y letalidad cruda
tabla_confusion <- function(x, nombres, variable) {
  x <- etiquetar(x, nombres)
  data.frame(variable     = variable,
             nivel        = levels(x),
             casos        = as.integer(table(x)),
             pct_60mas    = as.numeric(100 * tapply(d$edad_anios >= 60, x, mean)),
             edad_mediana = as.numeric(tapply(d$edad_anios, x, median)),
             letalidad    = as.numeric(100 * tapply(d$y, x, mean)),
             stringsAsFactors = FALSE)
}

confusion <- rbind(
  data.frame(variable = "Total", nivel = "Todos los casos", casos = nrow(d),
             pct_60mas = 100 * mean(d$edad_anios >= 60), edad_mediana = median(d$edad_anios),
             letalidad = 100 * mean(d$y), stringsAsFactors = FALSE),
  tabla_confusion(d$sexo,         NOMBRES_SEXO,  "Sexo"),
  tabla_confusion(d$etnia,        NOMBRES_ETNIA, "Pertenencia étnica"),
  tabla_confusion(d$etapa,        NOMBRES_ETAPA, "Etapa de vacunación"),
  tabla_confusion(d$departamento, NOMBRES_DEP,   "Departamento")
)

cat("\n-- 10.1 % de casos con 60 años o más, edad mediana y letalidad cruda --\n")
print(transform(confusion, pct_60mas = round(pct_60mas, 1), letalidad = round(letalidad, 2)),
      row.names = FALSE)
write.csv(confusion, file.path(DIR_SALIDA, "confusion_edad.csv"), row.names = FALSE,
          fileEncoding = "UTF-8")

m <- cbind(ifelse(duplicated(confusion$variable), "", paste0("**", confusion$variable, "**")),
           confusion$nivel, miles(confusion$casos),
           sprintf("%.1f", confusion$pct_60mas), sprintf("%.0f", confusion$edad_mediana),
           sprintf("%.2f", confusion$letalidad))
escribir_md(a_markdown(m, c("Variable", "Nivel", "Casos", "% con 60+ años", "Edad mediana",
                            "Letalidad (%)"),
                       c("---", "---", "---:", "---:", "---:", "---:")),
            file.path(DIR_SALIDA, "confusion_edad.md"))

# 10.2 Entre departamentos: ¿los que tienen casos más viejos tienen mayor letalidad?
dep <- confusion[confusion$variable == "Departamento", ]
cat("\n-- 10.2 Departamentos: correlación entre el % de casos con 60+ años y la letalidad --\n")
cat(sprintf("  Pearson: %.2f | Spearman: %.2f\n",
            cor(dep$pct_60mas, dep$letalidad),
            cor(dep$pct_60mas, dep$letalidad, method = "spearman")))


# ---- Fin de la Parte 2 ------------------------------------------------------------------------
sink()
message("Listo. Todo lo impreso en la Parte 2 quedó en ", SALIDA_TXT2)
