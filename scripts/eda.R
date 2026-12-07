setwd("/home/corvus/hom1")
getwd()

# ---- 0. Configuración --------------------------------------------------------
RUTA        <- "salida/dataset_limpio.csv"          # ajusta la ruta
SALIDA      <- "salida/exploracion_dataset.txt"     # aquí queda todo lo que se imprime
MAX_MOSTRAR <- 60        # valores que se listan por columna (los más frecuentes)
MAX_TABLA   <- 100000    # con más valores distintos que esto no se tabula (p. ej. un id)
# Textos que suelen significar "sin dato" aunque la celda no esté vacía.
# Se cuentan APARTE: en estos datos "N/A" puede tener significado propio.
TEXTOS_FALTANTE <- c("n/a", "na", "nan", "null", "none", "sin dato", "sin informacion",
                     "sin información", "desconocido", "-", "?")

dir.create(dirname(SALIDA), showWarnings = FALSE, recursive = TRUE)

# ---- 1. Lectura: todo como texto ---------------------------------------------
message("Leyendo ", RUTA, " ...")
if (requireNamespace("data.table", quietly = TRUE)) {
  datos <- as.data.frame(data.table::fread(RUTA, colClasses = "character",
                                           na.strings = c("", "NA"), encoding = "UTF-8"))
} else {
  datos <- read.csv(RUTA, colClasses = "character", na.strings = c("", "NA"),
                    check.names = FALSE, encoding = "UTF-8")
}
n <- nrow(datos)
pct <- function(k) round(100 * k / n, 3)
vacio <- function(x) is.na(x) | trimws(x) == ""                         # faltante estricto
texto_faltante <- function(x) tolower(trimws(x)) %in% TEXTOS_FALTANTE    # faltante "escrito"

sink(SALIDA, split = TRUE)       # desde aquí, todo se imprime y se guarda en SALIDA
cat("Archivo:", RUTA, "\n")
cat("Registros:", format(n, big.mark = ","), "| Columnas:", ncol(datos), "\n")
cat("Columnas:", paste(names(datos), collapse = ", "), "\n")

# ---- 2. Faltantes por columna ------------------------------------------------
faltan    <- sapply(datos, function(x) sum(vacio(x)))
faltan_tx <- sapply(datos, function(x) sum(texto_faltante(x)))
distintos <- sapply(datos, function(x) length(unique(x)))
# ¿Cambia el número de valores distintos al ignorar mayúsculas y espacios? (variantes mal escritas)
distintos_norm <- sapply(datos, function(x) length(unique(tolower(trimws(x)))))

resumen <- data.frame(
  columna          = names(datos),
  faltantes        = faltan,
  pct_faltantes    = pct(faltan),
  texto_tipo_NA    = faltan_tx,
  pct_texto_NA     = pct(faltan_tx),
  valores_distintos = distintos,
  variantes_escritura = distintos - distintos_norm,
  row.names = NULL
)
resumen <- resumen[order(-resumen$pct_faltantes, -resumen$pct_texto_NA), ]

cat("\n", strrep("=", 78), "\n 1. FALTANTES POR COLUMNA\n", strrep("=", 78), "\n", sep = "")
cat("faltantes      = celda vacía o NA\n")
cat("texto_tipo_NA  = celda con un texto como 'N/A', 'sin dato', 'null' (se cuenta aparte)\n")
cat("variantes_escritura = valores que solo difieren en mayúsculas/espacios ('Bogota' vs 'bogota ')\n\n")
print(resumen, row.names = FALSE)

# ---- 3. Valores de cada columna ----------------------------------------------
cat("\n", strrep("=", 78), "\n 2. VALORES DE CADA COLUMNA\n", strrep("=", 78), "\n", sep = "")
for (v in names(datos)) {
  x <- datos[[v]]
  cat("\n", strrep("-", 78), "\n", v, "\n", sep = "")
  cat(sprintf("  distintos: %s | faltantes: %s (%.3f %%) | texto tipo NA: %s (%.3f %%)\n",
              format(distintos[v], big.mark = ","), format(faltan[v], big.mark = ","),
              pct(faltan[v]), format(faltan_tx[v], big.mark = ","), pct(faltan_tx[v])))
  
  if (distintos[v] > MAX_TABLA) {
    cat("  Demasiados valores distintos para tabular (¿identificador?). Ejemplos:\n")
    print(head(unique(x[!vacio(x)]), 10))
  } else {
    t <- sort(table(x, useNA = "ifany"), decreasing = TRUE)
    m <- min(length(t), MAX_MOSTRAR)
    tab <- data.frame(valor = names(t)[1:m], registros = as.integer(t[1:m]),
                      pct = pct(as.integer(t[1:m])))
    tab$valor[is.na(tab$valor)] <- "<NA / vacío>"
    print(tab, row.names = FALSE)
    if (length(t) > m)
      cat(sprintf("  ... y %s valores más, con %s registros en total\n",
                  format(length(t) - m, big.mark = ","), format(sum(t[-(1:m)]), big.mark = ",")))
  }
  
  # Si la columna parece numérica o de fechas, un resumen adicional
  llenos <- x[!vacio(x)]
  if (length(llenos) > 0) {
    num <- suppressWarnings(as.numeric(llenos))
    if (mean(!is.na(num)) > 0.95) {
      cat("  Leída como número:\n"); print(summary(num))
      cat("  Valores no numéricos:", sum(is.na(num)), "\n")
    }
    if (mean(grepl("^\\d{4}-\\d{2}-\\d{2}", llenos)) > 0.95) {
      f <- as.Date(substr(llenos, 1, 10))
      cat("  Leída como fecha: desde", format(min(f, na.rm = TRUE)), "hasta",
          format(max(f, na.rm = TRUE)), "| fechas inválidas:", sum(is.na(f)), "\n")
    }
  }
}

# ---- 4. estado vs ubicacion_del_caso -----------------------------------------
cat("\n", strrep("=", 78), "\n 3. estado vs ubicacion_del_caso\n", strrep("=", 78), "\n", sep = "")
if (!all(c("estado", "ubicacion_del_caso") %in% names(datos))) {
  cat("No encontré alguna de las dos columnas. Nombres parecidos:\n")
  print(grep("estado|ubicac", names(datos), value = TRUE, ignore.case = TRUE))
} else {
  comparar <- function(a, b, etiqueta) {
    cat("\n-- Faltante entendido como:", etiqueta, "--\n")
    cat("  estado:            ", format(sum(a), big.mark = ","), "\n")
    cat("  ubicacion_del_caso:", format(sum(b), big.mark = ","), "\n")
    cat("  ¿Misma cantidad?   ", sum(a) == sum(b), "\n")
    cat("  ¿Mismos registros? ", identical(a, b), "\n")
    print(table(falta_estado = a, falta_ubicacion = b))
    dif <- which(a != b)
    if (length(dif) > 0) {
      cat("  Registros donde NO coinciden:", format(length(dif), big.mark = ","),
          "(primeros 20):\n")
      print(head(datos[dif, ], 20))
    }
  }
  e <- datos$estado; u <- datos$ubicacion_del_caso
  comparar(vacio(e), vacio(u), "celda vacía o NA")
  comparar(vacio(e) | texto_faltante(e), vacio(u) | texto_faltante(u),
           "vacía, NA o texto tipo 'N/A'")
  
  cat("\n-- Tabla cruzada de valores: estado × ubicacion_del_caso --\n")
  print(table(estado = e, ubicacion_del_caso = u, useNA = "ifany"))
}


# ---- 5. estado vs presencia de fecha_de_muerte -------------------------------
cat("\n", strrep("=", 78), "\n 4. estado vs presencia de fecha_de_muerte\n",
    strrep("=", 78), "\n", sep = "")
if (!all(c("estado", "fecha_de_muerte") %in% names(datos))) {
  cat("No encontré alguna de las dos columnas. Nombres parecidos:\n")
  print(grep("estado|muerte", names(datos), value = TRUE, ignore.case = TRUE))
} else {
  e        <- datos$estado
  tiene_fm <- !vacio(datos$fecha_de_muerte)      # TRUE = el registro tiene fecha de muerte
  
  # 5.1 Cada valor de estado, ¿con o sin fecha de muerte?
  cat("\n-- Tabla cruzada: estado × ¿tiene fecha_de_muerte? --\n")
  print(table(estado = e, tiene_fecha_de_muerte = tiene_fm, useNA = "ifany"))
  
  # 5.2 La hipótesis: murió (por COVID o por otra causa) <=> tiene fecha de muerte
  #     "fallecido" = murió por COVID; estado vacío/NA = murió por otra causa
  murio_segun_estado <- (e %in% "fallecido") | vacio(e)
  cat("\n-- ¿Los muertos según estado son exactamente los que tienen fecha_de_muerte? --\n")
  cat("  Muertos según estado ('fallecido' o NA):", format(sum(murio_segun_estado), big.mark = ","), "\n")
  cat("  Registros con fecha_de_muerte:          ", format(sum(tiene_fm), big.mark = ","), "\n")
  cat("  ¿Misma cantidad?  ", sum(murio_segun_estado) == sum(tiene_fm), "\n")
  cat("  ¿Mismos registros?", identical(murio_segun_estado, tiene_fm), "\n")
  print(table(murio_segun_estado = murio_segun_estado, tiene_fecha_de_muerte = tiene_fm))
  
  dif <- which(murio_segun_estado != tiene_fm)
  if (length(dif) > 0) {
    cat("  Registros donde NO coinciden:", format(length(dif), big.mark = ","),
        "(primeros 20):\n")
    print(head(datos[dif, ], 20))
  }
}


# ---- 6. recuperado vs estado, fecha y tipo de recuperación --------------------
cat("\n", strrep("=", 78), "\n 5. recuperado vs estado y recuperación\n",
    strrep("=", 78), "\n", sep = "")
cols6 <- c("estado", "recuperado", "fecha_de_recuperacion", "tipo_de_recuperacion",
           "fecha_de_muerte", "fecha_de_notificacion")
if (!all(cols6 %in% names(datos))) {
  cat("Faltan columnas:", paste(setdiff(cols6, names(datos)), collapse = ", "), "\n")
} else {
  e  <- datos$estado
  r  <- datos$recuperado
  tiene_fr <- !vacio(datos$fecha_de_recuperacion)
  
  # 6.1 ¿A qué estado corresponde cada valor (y cada faltante) de recuperado?
  cat("\n-- 6.1 estado × recuperado --\n")
  print(table(estado = e, recuperado = r, useNA = "ifany"))
  
  # 6.2 ¿recuperado coincide con tener fecha y tipo de recuperación?
  cat("\n-- 6.2 recuperado × ¿tiene fecha_de_recuperacion? --\n")
  print(table(recuperado = r, tiene_fecha_recuperacion = tiene_fr, useNA = "ifany"))
  cat("\n-- 6.2 recuperado × tipo_de_recuperacion --\n")
  print(table(recuperado = r, tipo_de_recuperacion = datos$tipo_de_recuperacion, useNA = "ifany"))
  
  # 6.3 Muertos por otra causa (estado vacío): ¿se habían recuperado antes de morir?
  otra <- vacio(e)
  cat("\n-- 6.3 Solo estado vacío (muerte por otra causa): recuperado × ¿tiene fecha_de_recuperacion? --\n")
  print(table(recuperado = r[otra], tiene_fecha_recuperacion = tiene_fr[otra], useNA = "ifany"))
  ambas <- otra & tiene_fr
  if (any(ambas)) {
    fr <- as.Date(substr(datos$fecha_de_recuperacion[ambas], 1, 10))
    fm <- as.Date(substr(datos$fecha_de_muerte[ambas], 1, 10))
    dias <- as.numeric(fm - fr)
    cat("  Días entre recuperación y muerte (", format(sum(ambas), big.mark = ","), "casos ):\n")
    print(summary(dias))
    cat("  Murieron DESPUÉS de recuperarse (o el mismo día):", sum(dias >= 0, na.rm = TRUE), "\n")
    cat("  Murieron ANTES de la fecha de recuperación:      ", sum(dias < 0, na.rm = TRUE), "\n")
  }
  
  # 6.4 Vivos que no figuran como recuperados (¿activos?) y cuándo se notificaron
  vivo   <- !vacio(e) & !(e %in% "fallecido")
  no_rec <- vivo & !(r %in% "recuperado")      # ajusta "recuperado" si 6.1 muestra otra etiqueta
  cat("\n-- 6.4 Vivos que no figuran como recuperados:", format(sum(no_rec), big.mark = ","), "--\n")
  print(table(estado = e[no_rec], recuperado = r[no_rec], useNA = "ifany"))
  cat("\n  Por mes de notificación:\n")
  print(table(format(as.Date(substr(datos$fecha_de_notificacion[no_rec], 1, 10)), "%Y-%m")))
}

# ---- 7. Variable objetivo: grupo_desenlace e y --------------------------------
cat("\n", strrep("=", 78), "\n 6. Variable objetivo: grupo_desenlace e y\n",
    strrep("=", 78), "\n", sep = "")

e        <- datos$estado
r        <- datos$recuperado
vivo     <- e %in% c("leve", "moderado", "grave")
otra     <- vacio(e)                                  # murió por otra causa
tiene_fr <- !vacio(datos$fecha_de_recuperacion)

# 7.1 Los 5 grupos (las condiciones no se solapan: cada una usa un valor distinto de estado)
NIVELES_GRUPO <- c("murio_covid", "recuperado", "activo",
                   "otra_causa_tras_recuperacion", "otra_causa_sin_recuperacion")
grupo <- rep(NA_character_, nrow(datos))
grupo[e %in% "fallecido"]          <- "murio_covid"
grupo[vivo & r %in% "recuperado"]  <- "recuperado"
grupo[vivo & r %in% "activo"]      <- "activo"
grupo[otra & tiene_fr]             <- "otra_causa_tras_recuperacion"
grupo[otra & !tiene_fr]            <- "otra_causa_sin_recuperacion"
datos$grupo_desenlace <- factor(grupo, levels = NIVELES_GRUPO)

# 7.2 Variable objetivo del modelo principal: 1 = murió por COVID, 0 = se recuperó, NA = se excluye
datos$y <- NA_integer_
datos$y[datos$grupo_desenlace %in% "murio_covid"] <- 1L
datos$y[datos$grupo_desenlace %in% "recuperado"]  <- 0L

# 7.3 Variable objetivo del análisis de sensibilidad: igual, pero quienes se recuperaron
#     y luego murieron por otra causa cuentan como sobrevivientes (0)
datos$y_sensibilidad <- datos$y
datos$y_sensibilidad[datos$grupo_desenlace %in% "otra_causa_tras_recuperacion"] <- 0L

# 7.4 Comprobación contra los conteos del EDA
esperado <- c(143125, 6203632, 2946, 5015, 36253)
obs      <- as.integer(table(datos$grupo_desenlace))
cat("\n-- Registros por grupo (comparados con lo esperado según el EDA) --\n")
print(data.frame(grupo_desenlace = NIVELES_GRUPO,
                 registros       = obs,
                 esperado        = esperado,
                 coincide        = obs == esperado,
                 y               = c("1", "0", "NA", "NA (sensibilidad: 0)", "NA")),
      row.names = FALSE)

sin_grupo <- which(is.na(datos$grupo_desenlace))
cat("\n  Registros sin grupo asignado:", format(length(sin_grupo), big.mark = ","), "\n")
if (length(sin_grupo) > 0) print(head(datos[sin_grupo, ], 20))

cat("\n-- grupo_desenlace × y --\n")
print(table(grupo_desenlace = datos$grupo_desenlace, y = datos$y, useNA = "ifany"))

# 7.5 Tamaño de cada versión del modelo
resumen_y <- function(v, nombre) {
  n <- sum(!is.na(v)); k <- sum(v, na.rm = TRUE)
  cat(sprintf("  %-22s %s casos | %s muertes por COVID (%.3f %%)\n", nombre,
              format(n, big.mark = ","), format(k, big.mark = ","), 100 * k / n))
}
cat("\n-- Casos que entran a cada modelo --\n")
resumen_y(datos$y,              "Modelo principal:")
resumen_y(datos$y_sensibilidad, "Modelo de sensibilidad:")


# ---- 8. Edad -----------------------------------------------------------------
cat("\n", strrep("=", 78), "\n 7. Edad\n", strrep("=", 78), "\n", sep = "")

EDAD_MAX <- 110          # edades mayores se marcan como no válidas (ajustable)
TOL      <- 0.01         # tolerancia, en años, para comparar la conversión (~3.7 días)

edad   <- suppressWarnings(as.numeric(datos$edad))
unidad <- trimws(datos$unidad_de_medida_de_edad)
ea     <- suppressWarnings(as.numeric(datos$edad_anios))

# 8.1 ¿Qué unidades hay y qué rangos tiene cada una?
cat("\n-- 8.1 unidad_de_medida_de_edad --\n")
print(table(unidad = unidad, useNA = "ifany"))
cat("\n-- 8.1 Rango de edad y edad_anios por unidad --\n")
rango <- function(x) suppressWarnings(c(min(x, na.rm = TRUE), max(x, na.rm = TRUE)))
print(do.call(rbind, lapply(split(data.frame(edad, ea), unidad), function(d) {
  c(registros = nrow(d),
    edad_min = rango(d$edad)[1], edad_max = rango(d$edad)[2],
    edad_anios_min = rango(d$ea)[1], edad_anios_max = rango(d$ea)[2],
    edad_anios_distintos = length(unique(d$ea)))
})))

# 8.2 ¿edad_anios = edad / divisor según la unidad?
#     Códigos del INS: 1 = años, 2 = meses, 3 = días (ajusta si 8.1 muestra otros)
divisor  <- c("1" = 1, "2" = 12, "3" = 365)
esperada <- edad / divisor[unidad]
dif      <- abs(ea - esperada)
estado_conv <- ifelse(is.na(dif), "sin comparar", ifelse(dif <= TOL, "coincide", "NO coincide"))
cat("\n-- 8.2 Verificación de la conversión a años (tolerancia:", TOL, "años) --\n")
print(table(unidad = unidad, conversion = estado_conv, useNA = "ifany"))
cat("  Diferencia máxima entre edad_anios y la esperada:",
    suppressWarnings(max(dif, na.rm = TRUE)), "\n")
malos <- which(estado_conv != "coincide")
if (length(malos) > 0) {
  cat("  Registros que no coinciden o no se pudieron comparar (primeros 20):\n")
  print(head(data.frame(id_de_caso = datos$id_de_caso[malos], edad = edad[malos],
                        unidad = unidad[malos], edad_anios = ea[malos],
                        esperada = esperada[malos]), 20), row.names = FALSE)
}
cat("\n  Ejemplos de edades fraccionarias (menores de 1 año):\n")
print(head(sort(unique(ea[ea < 1])), 30))

# 8.3 Faltantes de edad_anios
faltan_edad <- which(is.na(ea))
cat("\n-- 8.3 Registros sin edad_anios:", length(faltan_edad), "--\n")
if (length(faltan_edad) > 0) print(datos[faltan_edad, ])

# 8.4 Edades negativas y muy altas
cat("\n-- 8.4 Edades extremas --\n")
cat("  Negativas:", sum(ea < 0, na.rm = TRUE), "\n")
for (corte in c(100, 105, EDAD_MAX))
  cat(sprintf("  Mayores de %d: %s\n", corte, format(sum(ea > corte, na.rm = TRUE), big.mark = ",")))
altos <- which(ea > EDAD_MAX)
if (length(altos) > 0) {
  cat("\n  Mayores de", EDAD_MAX, "por valor y grupo_desenlace:\n")
  print(table(edad_anios = ea[altos], grupo_desenlace = datos$grupo_desenlace[altos]))
}

# 8.5 Columnas finales (no se borra ningún registro)
datos$edad_anios  <- ea
datos$edad_10     <- ea / 10
datos$edad_valida <- !is.na(ea) & ea >= 0 & ea <= EDAD_MAX
cat("\n-- 8.5 Resultado --\n")
cat("  Edades válidas:   ", format(sum(datos$edad_valida), big.mark = ","), "\n")
cat("  Edades no válidas:", format(sum(!datos$edad_valida), big.mark = ","), "\n")
cat("  ... de ellas, con y definido (saldrían del modelo principal):",
    sum(!datos$edad_valida & !is.na(datos$y)), "\n")
cat("\n  edad_10 entre las edades válidas:\n")
print(summary(datos$edad_10[datos$edad_valida]))

# ---- 9. Sexo -----------------------------------------------------------------
cat("\n", strrep("=", 78), "\n 8. Sexo\n", strrep("=", 78), "\n", sep = "")

s <- tolower(trimws(datos$sexo))

# 9.1 Verificar que solo hay "f" y "m", sin faltantes
cat("\n-- 9.1 Valores de sexo --\n")
print(table(sexo = s, useNA = "ifany"))
otros <- which(!(s %in% c("f", "m")))
cat("  Valores distintos de 'f'/'m' o faltantes:", length(otros), "\n")
if (length(otros) > 0) print(head(datos[otros, ], 20))

# 9.2 Factor con "f" (mujer) como referencia
datos$sexo <- factor(s, levels = c("f", "m"))
cat("\n-- 9.2 Niveles del factor (el primero es la referencia) --\n")
print(levels(datos$sexo))

# 9.3 Casos y muertes por sexo entre los que entran al modelo principal
en_modelo <- !is.na(datos$y) & datos$edad_valida
cat("\n-- 9.3 Sexo en los casos del modelo principal --\n")
tab <- table(sexo = datos$sexo[en_modelo], y = datos$y[en_modelo])
print(tab)
cat("\n  Proporción de muertes por sexo (cruda, sin ajustar por otras variables):\n")
print(round(100 * prop.table(tab, 1)[, "1"], 3))


# ---- 10. Fecha de notificación -----------------------------------------------
cat("\n", strrep("=", 78), "\n 9. Fecha de notificación\n", strrep("=", 78), "\n", sep = "")

# 10.1 Conversión a Date
fn <- as.Date(substr(datos$fecha_de_notificacion, 1, 10))
cat("\n-- 10.1 Conversión --\n")
cat("  Fechas faltantes o inválidas:", sum(is.na(fn)), "\n")
cat("  Rango:", format(min(fn, na.rm = TRUE)), "a", format(max(fn, na.rm = TRUE)), "\n")
datos$fecha_de_notificacion <- fn

# 10.2 Casos y muertes por año (ventana de estudio: todo el período)
en_modelo <- !is.na(datos$y) & datos$edad_valida
anio <- format(fn, "%Y")
cat("\n-- 10.2 Casos del modelo principal por año de notificación --\n")
tab <- table(anio = anio[en_modelo], y = datos$y[en_modelo])
print(cbind(tab, total = rowSums(tab), pct_muertes = round(100 * tab[, "1"] / rowSums(tab), 3)))
cat("\n-- 10.2 Todos los registros por año y grupo_desenlace --\n")
print(table(anio = anio, grupo_desenlace = datos$grupo_desenlace))

# 10.3 Coherencia: ¿hay muertes o recuperaciones ANTES de la notificación?
revisar <- function(f, nombre) {
  d      <- as.numeric(f - fn)               # días desde la notificación (negativo = antes)
  tiene  <- !is.na(d)
  antes  <- tiene & d < 0
  cat(sprintf("\n-- 10.3 %s: %s registros con fecha | %s ANTES de la notificación (%.3f %% de ellos) --\n",
              nombre, format(sum(tiene), big.mark = ","), format(sum(antes), big.mark = ","),
              100 * sum(antes) / sum(tiene)))
  if (any(antes)) {
    cat("  ¿Cuántos días antes?\n")
    print(summary(-d[antes]))
    print(table(dias_antes = cut(-d[antes], c(0, 7, 30, 90, 365, Inf),
                                 labels = c("1-7", "8-30", "31-90", "91-365", ">365"))))
    cat("  Por grupo_desenlace:\n")
    print(table(grupo_desenlace = datos$grupo_desenlace[antes]))
    cat("  Con y definido (entrarían al modelo principal):", sum(antes & !is.na(datos$y)), "\n")
  }
  cat("  Días DESPUÉS de la notificación (registros que no son anteriores):\n")
  print(summary(d[tiene & d >= 0]))
  antes
}
fm <- as.Date(substr(datos$fecha_de_muerte, 1, 10))
fr <- as.Date(substr(datos$fecha_de_recuperacion, 1, 10))
datos$muerte_antes_notif <- revisar(fm, "fecha_de_muerte")
datos$recup_antes_notif  <- revisar(fr, "fecha_de_recuperacion")

# ---- 11. Pertenencia étnica --------------------------------------------------
cat("\n", strrep("=", 78), "\n 10. Pertenencia étnica\n", strrep("=", 78), "\n", sep = "")

pe <- trimws(datos$pertenencia_etnica)

# 11.1 Códigos presentes
cat("\n-- 11.1 Códigos de pertenencia_etnica --\n")
print(table(codigo = pe, useNA = "ifany"))

# 11.2 Recodificar a nombres y crear el factor con "otro" como referencia
CODIGOS_ETNIA <- c("1" = "indigena", "2" = "rom", "3" = "raizal", "4" = "palenquero",
                   "5" = "negro_afrocolombiano", "6" = "otro")
NIVELES_ETNIA <- c("otro", "indigena", "negro_afrocolombiano", "raizal", "palenquero", "rom")
desconocidos <- !is.na(pe) & !(pe %in% names(CODIGOS_ETNIA))
cat("\n  Códigos fuera de 1–6:", sum(desconocidos), "\n")
datos$etnia        <- factor(unname(CODIGOS_ETNIA[pe]), levels = NIVELES_ETNIA)
datos$etnia_valida <- !is.na(datos$etnia)
cat("\n-- 11.2 Código × nombre asignado (comprobación) --\n")
print(table(codigo = pe, etnia = datos$etnia, useNA = "ifany"))
cat("\n  Niveles del factor (el primero es la referencia):", levels(datos$etnia), "\n")

datos$etnia <- droplevels(datos$etnia)   # elimina "palenquero", que no tiene registros

# 11.3 ¿Quiénes son los faltantes?
falt <- !datos$etnia_valida
cat("\n-- 11.3 Registros sin etnia:", format(sum(falt), big.mark = ","), "--\n")
cat("  Por grupo_desenlace:\n")
print(table(grupo_desenlace = datos$grupo_desenlace[falt]))
cat("  Por año de notificación:\n")
print(table(anio = format(datos$fecha_de_notificacion[falt], "%Y")))
cat("  Con y definido y edad válida (saldrían del modelo principal):",
    sum(falt & !is.na(datos$y) & datos$edad_valida), "\n")

# 11.4 Casos y muertes por etnia en el modelo principal
en_modelo <- !is.na(datos$y) & datos$edad_valida & datos$etnia_valida
tab  <- table(etnia = datos$etnia[en_modelo], y = datos$y[en_modelo])
odds <- tab[, "1"] / tab[, "0"]
cat("\n-- 11.4 Etnia en los casos del modelo principal --\n")
print(data.frame(etnia       = rownames(tab),
                 recuperados = as.integer(tab[, "0"]),
                 muertes     = as.integer(tab[, "1"]),
                 total       = as.integer(rowSums(tab)),
                 pct_muertes = round(100 * tab[, "1"] / rowSums(tab), 3),
                 or_crudo_vs_otro = round(odds / odds["otro"], 3),
                 row.names = NULL), row.names = FALSE)
pocos <- rownames(tab)[tab[, "1"] < 100]
cat("\n  Niveles con menos de 100 muertes:",
    if (length(pocos) > 0) paste(pocos, collapse = ", ") else "ninguno", "\n")



# ---- 12. Departamento --------------------------------------------------------
cat("\n", strrep("=", 78), "\n 11. Departamento (distritos unidos a su departamento)\n",
    strrep("=", 78), "\n", sep = "")

cod_mun      <- as.integer(datos$codigo_divipola_municipio)
cod_dep_orig <- as.integer(datos$codigo_divipola_departamento)
cod_dep      <- cod_mun %/% 1000          # código DIVIPOLA del departamento al que pertenece el municipio
cat("\n  Códigos de municipio faltantes o no numéricos:", sum(is.na(cod_mun)), "\n")

# 12.1 ¿Qué registros cambian de departamento? (deberían ser solo los 3 distritos)
cambia <- cod_dep != cod_dep_orig
cat("\n-- 12.1 Registros cuyo departamento cambia:", format(sum(cambia), big.mark = ","), "--\n")
print(table(departamento_original = datos$nombre_departamento[cambia],
            codigo_nuevo = cod_dep[cambia]))

# 12.2 Nombre de cada código, tomado de los registros que no cambian
nombres_por_cod <- tapply(datos$nombre_departamento[!cambia], cod_dep[!cambia], unique)
cat("\n-- 12.2 ¿Cada código tiene un solo nombre? --\n")
cat("  Códigos con más de un nombre:", sum(lengths(nombres_por_cod) > 1), "\n")
nombres_por_cod <- vapply(nombres_por_cod, `[`, character(1), 1)
dep <- unname(nombres_por_cod[as.character(cod_dep)])
cat("  Registros sin nombre de departamento:", sum(is.na(dep)), "\n")

# 12.3 Factor: Bogotá como referencia, el resto por número de registros
frec <- sort(table(dep), decreasing = TRUE)
datos$departamento     <- factor(dep, levels = c("bogota", setdiff(names(frec), "bogota")))
datos$cod_departamento <- cod_dep
cat("\n  Número de niveles:", nlevels(datos$departamento),
    "| referencia:", levels(datos$departamento)[1], "\n")

# 12.4 Comprobación de la unión de los distritos
cat("\n-- 12.4 Antes y después para los departamentos con distrito --\n")
afectados <- c("barranquilla", "atlantico", "cartagena", "bolivar", "sta marta de", "magdalena")
sub <- datos$nombre_departamento %in% afectados
print(table(antes = factor(datos$nombre_departamento[sub], levels = afectados),
            despues = droplevels(datos$departamento[sub])))

# 12.5 Registros por departamento, ya unidos
cat("\n-- 12.5 Registros por departamento (todos los registros) --\n")
t_dep <- table(departamento = datos$departamento)
print(data.frame(departamento = names(t_dep), registros = as.integer(t_dep),
                 pct = round(100 * as.integer(t_dep) / nrow(datos), 3)), row.names = FALSE)

# 12.6 Casos, muertes y OR crudo frente a Bogotá en el modelo principal
en_modelo <- !is.na(datos$y) & datos$edad_valida & datos$etnia_valida
tab  <- table(departamento = datos$departamento[en_modelo], y = datos$y[en_modelo])
odds <- tab[, "1"] / tab[, "0"]
cat("\n-- 12.6 Departamento en los casos del modelo principal --\n")
print(data.frame(departamento     = rownames(tab),
                 recuperados      = as.integer(tab[, "0"]),
                 muertes          = as.integer(tab[, "1"]),
                 total            = as.integer(rowSums(tab)),
                 pct_muertes      = round(100 * tab[, "1"] / rowSums(tab), 3),
                 or_crudo_vs_bogota = round(odds / odds["bogota"], 3),
                 row.names = NULL), row.names = FALSE)
pocos <- rownames(tab)[tab[, "1"] < 100]
cat("\n  Departamentos con menos de 100 muertes:",
    if (length(pocos) > 0) paste(pocos, collapse = ", ") else "ninguno", "\n")


# ---- 13. Etapa del Plan Nacional de Vacunación -------------------------------
cat("\n", strrep("=", 78), "\n 12. Etapa de vacunación (según fecha de notificación)\n",
    strrep("=", 78), "\n", sep = "")

# Fechas de apertura oficiales (Decreto 109 y Res. 303, 652, 816 y 1022 de 2021, MinSalud)
APERTURAS <- as.Date(c("2021-02-17", "2021-03-06", "2021-05-21", "2021-06-18", "2021-07-14"))
LAG_DIAS  <- 0      # días de retraso de la protección (0 = fechas oficiales; p. ej. 14 para sensibilidad)
NIVELES_ETAPA <- c("pre_vacunacion", paste0("etapa_", 1:5))

# findInterval cuenta cuántas aperturas ya ocurrieron en la fecha de notificación:
# 0 -> pre_vacunacion, 1 -> etapa_1, ..., 5 -> etapa_5 (el día de apertura ya cuenta como la etapa nueva)
fn  <- datos$fecha_de_notificacion
idx <- findInterval(as.numeric(fn), as.numeric(APERTURAS + LAG_DIAS)) + 1
datos$etapa <- factor(NIVELES_ETAPA[idx], levels = NIVELES_ETAPA)
cat("\n  Registros sin etapa asignada:", sum(is.na(datos$etapa)), "\n")
cat("  Niveles (el primero es la referencia):", levels(datos$etapa), "\n")

# 13.1 Comprobación en los bordes: los días de apertura y el día anterior
cat("\n-- 13.1 Asignación en los días alrededor de cada apertura --\n")
bordes <- sort(c(APERTURAS + LAG_DIAS - 1, APERTURAS + LAG_DIAS))
en_borde <- fn %in% bordes
print(table(fecha = format(fn[en_borde]), etapa = droplevels(datos$etapa[en_borde])))

# 13.2 Resumen por etapa en el modelo principal
en_modelo <- !is.na(datos$y) & datos$edad_valida & datos$etnia_valida
e_mod <- datos$etapa[en_modelo]
tab   <- table(etapa = e_mod, y = datos$y[en_modelo])
odds  <- tab[, "1"] / tab[, "0"]
desde <- as.Date(tapply(as.numeric(fn[en_modelo]), e_mod, min), origin = "1970-01-01")
hasta <- as.Date(tapply(as.numeric(fn[en_modelo]), e_mod, max), origin = "1970-01-01")
cat("\n-- 13.2 Etapa en los casos del modelo principal --\n")
print(data.frame(etapa            = rownames(tab),
                 desde            = desde,
                 hasta            = hasta,
                 dias             = as.integer(hasta - desde) + 1,
                 casos            = as.integer(rowSums(tab)),
                 muertes          = as.integer(tab[, "1"]),
                 pct_muertes      = round(100 * tab[, "1"] / rowSums(tab), 3),
                 or_crudo_vs_pre  = round(odds / odds["pre_vacunacion"], 3),
                 edad_media       = round(tapply(datos$edad_anios[en_modelo], e_mod, mean), 1),
                 row.names = NULL), row.names = FALSE)

# ---- 14. Exclusión de "otra causa tras recuperación" y de y_sensibilidad -----
cat("\n", strrep("=", 78), "\n 13. Exclusión de los casos que murieron por otra causa tras recuperarse\n",
    strrep("=", 78), "\n", sep = "")

n_antes <- nrow(datos)
quitar  <- datos$grupo_desenlace %in% "otra_causa_tras_recuperacion"
cat("\n  Registros a eliminar:", format(sum(quitar), big.mark = ","), "\n")

datos <- datos[!quitar, ]
datos$y_sensibilidad  <- NULL
datos$grupo_desenlace <- droplevels(datos$grupo_desenlace)

cat("  Registros antes:  ", format(n_antes, big.mark = ","), "\n")
cat("  Registros después:", format(nrow(datos), big.mark = ","), "\n")
cat("  ¿Sigue existiendo y_sensibilidad?", "y_sensibilidad" %in% names(datos), "\n")
cat("\n-- grupo_desenlace después de la exclusión --\n")
print(table(grupo_desenlace = datos$grupo_desenlace, useNA = "ifany"))

# ---- 15. Filtro final, tabla de flujo y guardado del dataset del modelo -------
cat("\n", strrep("=", 78), "\n 14. Dataset del modelo: filtro final, tabla de flujo y guardado\n",
    strrep("=", 78), "\n", sep = "")

RUTA_RDS   <- "salida/datos_modelo.rds"
RUTA_FLUJO <- "salida/tabla_flujo.csv"
COLS_MODELO <- c("id_de_caso", "y", "edad_10", "sexo", "etnia", "departamento", "etapa",
                 "edad_anios", "fecha_de_notificacion")

# 15.1 Copia con las columnas del modelo + las que se usan solo para filtrar
modelo <- datos[, c(COLS_MODELO, "grupo_desenlace", "edad_valida", "etnia_valida")]

# 15.2 Tabla de flujo: empieza con lo ya excluido en la sección 14
flujo <- data.frame(paso = character(), excluidos = integer(), quedan = integer())
agregar <- function(paso, excluidos, quedan)
  flujo <<- rbind(flujo, data.frame(paso = paso, excluidos = excluidos, quedan = quedan))
agregar("Registros originales", NA_integer_, n_antes)
agregar("Murieron por otra causa tras recuperarse del COVID", sum(quitar), nrow(datos))

# Cada filtro conserva las filas donde 'mantener' es TRUE y anota cuántas salieron
filtrar <- function(mantener, paso) {
  mantener[is.na(mantener)] <- FALSE
  excl <- sum(!mantener)
  modelo <<- modelo[mantener, ]
  agregar(paso, excl, nrow(modelo))
}
filtrar(!(modelo$grupo_desenlace %in% "activo"),
        "Casos activos (sin desenlace al corte)")
filtrar(!(modelo$grupo_desenlace %in% "otra_causa_sin_recuperacion"),
        "Murieron por otra causa sin registro de recuperación")
filtrar(modelo$edad_valida,
        "Edad no válida (unidad desconocida o mayor de 110 años)")
filtrar(modelo$etnia_valida,
        "Pertenencia étnica faltante")

cat("\n-- 15.2 Tabla de flujo --\n")
print(transform(flujo,
                excluidos = ifelse(is.na(excluidos), "—", format(excluidos, big.mark = ",")),
                quedan    = format(quedan, big.mark = ",")), row.names = FALSE)

# 15.3 Quitar columnas de filtrado y dejar los tipos finales
modelo <- modelo[, COLS_MODELO]
modelo$id_de_caso <- as.integer(modelo$id_de_caso)
modelo$y          <- as.integer(modelo$y)
for (v in c("sexo", "etnia", "departamento", "etapa")) modelo[[v]] <- droplevels(modelo[[v]])
rownames(modelo) <- NULL

# 15.4 Comprobaciones
cat("\n-- 15.4 Comprobaciones --\n")
cat("  Casos:", format(nrow(modelo), big.mark = ","),
    "| esperado: 6,346,743 |", nrow(modelo) == 6346743, "\n")
cat("  Muertes (y = 1):", format(sum(modelo$y), big.mark = ","),
    "| esperado: 143,123 |", sum(modelo$y) == 143123, "\n")
cat("  Valores de y:", paste(sort(unique(modelo$y)), collapse = ", "), "\n")
cat("  Faltantes por columna:\n"); print(colSums(is.na(modelo)))
cat("  ¿id_de_caso único?", !anyDuplicated(modelo$id_de_caso), "\n")
cat("  Niveles (el primero es la referencia):\n")
for (v in c("sexo", "etnia", "departamento", "etapa"))
  cat(sprintf("    %-13s %2d niveles | referencia: %s\n", v, nlevels(modelo[[v]]), levels(modelo[[v]])[1]))
cat("\n  Estructura final:\n"); str(modelo)

# 15.5 Guardar
dir.create(dirname(RUTA_RDS), showWarnings = FALSE, recursive = TRUE)
saveRDS(modelo, RUTA_RDS)
write.csv(flujo, RUTA_FLUJO, row.names = FALSE)
cat(sprintf("\n  Guardado: %s (%.1f MB)\n", RUTA_RDS, file.size(RUTA_RDS) / 1024^2))
cat("  Guardado:", RUTA_FLUJO, "\n")




sink()   # deja de guardar en el archivo
message("Listo. Resultado guardado en ", SALIDA)

