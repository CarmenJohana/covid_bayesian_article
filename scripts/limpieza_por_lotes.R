# =============================================================================
# Limpieza del dataset Caso8.csv (casos COVID-19, Colombia)
# Versión por lotes (batches) de 1000 filas, con pantalla de carga en consola
# =============================================================================

# Ajusta esta ruta a tu carpeta (o comenta la línea si ya estás en ella)
setwd("/home/corvus/hom1")
getwd()

archivo_entrada <- "./dataset.csv"
carpeta_salida  <- "./salida"
TAMANO_LOTE     <- 1000

# -----------------------------------------------------------------------------
# 0. Utilidades de pantalla de carga
# -----------------------------------------------------------------------------

# Si la consola no soporta UTF-8, se usan caracteres simples
usa_utf8   <- isTRUE(l10n_info()$`UTF-8`)
car_lleno  <- if (usa_utf8) "█" else "#"
car_vacio  <- if (usa_utf8) "░" else "-"

formato_tiempo <- function(segundos) {
  if (is.na(segundos) || !is.finite(segundos)) return("--:--")
  segundos <- round(segundos)
  sprintf("%02d:%02d", segundos %/% 60, segundos %% 60)
}

# Dibuja (y redibuja en la misma línea) una barra de progreso
barra_progreso <- function(actual, total, inicio, etiqueta = "Procesando") {
  pct          <- if (total > 0) actual / total else 1
  ancho        <- 30
  llenos       <- round(ancho * pct)
  transcurrido <- as.numeric(difftime(Sys.time(), inicio, units = "secs"))
  restante     <- if (actual > 0) transcurrido / actual * (total - actual) else NA

  cat(sprintf(
    "\r  %-12s [%s%s] %3d%% | lote %d/%d | %s | faltan %s   ",
    etiqueta,
    strrep(car_lleno, llenos), strrep(car_vacio, ancho - llenos),
    round(100 * pct), actual, total,
    formato_tiempo(transcurrido), formato_tiempo(restante)
  ))
  if (actual >= total) cat("\n")
  flush.console()
}

# Encabezado de cada etapa
etapa <- function(numero, texto) {
  cat(sprintf("\n[%s] Paso %s: %s\n", format(Sys.time(), "%H:%M:%S"), numero, texto))
  flush.console()
}

pantalla_inicio <- function() {
  linea <- strrep("=", 60)
  cat("\n", linea, "\n", sep = "")
  cat("   LIMPIEZA DE DATOS - CASOS COVID-19\n")
  cat("   Archivo:     ", archivo_entrada, "\n", sep = "")
  cat("   Tamaño lote: ", TAMANO_LOTE, " filas\n", sep = "")
  cat("   Inicio:      ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n", sep = "")
  cat(linea, "\n", sep = "")
  flush.console()
}

# -----------------------------------------------------------------------------
# 0.1 Funciones de limpieza
# -----------------------------------------------------------------------------

# Quita tildes de forma portable
quitar_tildes <- function(x) {
  # El archivo es UTF-8: si R no marcó la codificación del texto, la marcamos
  x <- as.character(x)
  Encoding(x)[Encoding(x) == "unknown"] <- "UTF-8"
  # Escrito con códigos \u para que funcione aunque el .R se guarde con otra codificación
  con_tilde <- c("\u00e1", "\u00e9", "\u00ed", "\u00f3", "\u00fa", "\u00fc", "\u00f1",
                 "\u00c1", "\u00c9", "\u00cd", "\u00d3", "\u00da", "\u00dc", "\u00d1")
  sin_tilde <- c("a", "e", "i", "o", "u", "u", "n",
                 "A", "E", "I", "O", "U", "U", "N")
  for (k in seq_along(con_tilde)) {
    x <- gsub(con_tilde[k], sin_tilde[k], x, fixed = TRUE)
  }
  x
}

# Estandariza nombres de columnas (minúsculas, sin tildes, con guion bajo)
estandarizar_nombres <- function(nombres) {
  nombres <- quitar_tildes(nombres)   # primero tildes (incluye Ñ mayúscula)
  nombres <- tolower(nombres)
  nombres <- gsub("[^a-z0-9]+", "_", nombres)  # todo lo demás -> "_"
  gsub("^_|_$", "", nombres)                   # quita "_" al inicio/final
}

# En el CSV los números vienen con separador de miles ("2,883,121"):
# as.integer("2,883,121") da NA, así que primero quitamos las comas.
a_entero <- function(x) suppressWarnings(as.integer(gsub(",", "", x)))

# Las fechas vienen como "2021-05-02 00:00:00"; tomamos solo "AAAA-MM-DD"
a_fecha <- function(x) as.Date(substr(x, 1, 10), format = "%Y-%m-%d")

# Texto: minúsculas, sin tildes, sin signos raros ni espacios extra
limpiar_texto <- function(x) {
  x <- quitar_tildes(x)   # primero tildes (incluye Ñ mayúscula)
  x <- tolower(x)
  x <- gsub("[^a-z0-9 ]", "", x)
  x <- gsub("\\s+", " ", x)
  x <- trimws(x)
  x[x == ""] <- NA
  x
}

cols_enteros <- c(
  "id_de_caso",
  "codigo_divipola_departamento",
  "codigo_divipola_municipio",
  "codigo_iso_del_pais",
  "edad",
  "unidad_de_medida_de_edad",
  "pertenencia_etnica"
)

cols_fechas <- c(
  "fecha_de_notificacion",
  "fecha_reporte_web",
  "fecha_de_muerte",
  "fecha_de_diagnostico",
  "fecha_de_recuperacion",
  "fecha_de_inicio_de_sintomas"
)

valores_na <- c("", " ", "NA", "N/A", "null", "NULL")

# Limpia UN lote. Devuelve los datos limpios y cuántos valores fallaron
# al convertirse (para avisar al final, no 100 veces).
procesar_lote <- function(lote) {
  fallos <- integer(0)

  # Enteros
  for (col in cols_enteros) {
    original   <- lote[[col]]
    lote[[col]] <- a_entero(original)
    fallos[col] <- sum(is.na(lote[[col]]) & !is.na(original))
  }

  # Fechas
  for (col in cols_fechas) {
    original   <- lote[[col]]
    lote[[col]] <- a_fecha(original)
    fallos[col] <- sum(is.na(lote[[col]]) & !is.na(original))
  }

  # Edad en años: unidad 1 = años, 2 = meses, 3 = días
  if (all(c("edad", "unidad_de_medida_de_edad") %in% names(lote))) {
    lote$edad_anios <- with(lote, ifelse(
      unidad_de_medida_de_edad == 1, edad,
      ifelse(unidad_de_medida_de_edad == 2, edad / 12,
        ifelse(unidad_de_medida_de_edad == 3, edad / 365, NA)
      )
    ))
  }

  # Texto (después de convertir números y fechas, para no "limpiar" números)
  cols_texto <- names(lote)[sapply(lote, is.character)]
  lote[cols_texto] <- lapply(lote[cols_texto], limpiar_texto)

  list(datos = lote, fallos = fallos)
}

# =============================================================================
# INICIO
# =============================================================================
inicio_total <- Sys.time()
pantalla_inicio()

# -----------------------------------------------------------------------------
# 1. Contar filas (para saber cuántos lotes hay)
# -----------------------------------------------------------------------------
etapa(1, "Contando filas del archivo...")

con <- file(archivo_entrada, open = "r")
encabezado <- readLines(con, n = 1, encoding = "UTF-8", warn = FALSE)
total_filas <- 0
repeat {
  trozo <- readLines(con, n = 50000, encoding = "UTF-8", warn = FALSE)
  if (length(trozo) == 0) break
  total_filas <- total_filas + sum(trozo != "")
}
close(con)

total_lotes <- ceiling(total_filas / TAMANO_LOTE)
cat(sprintf("  %d filas -> %d lotes de %d\n", total_filas, total_lotes, TAMANO_LOTE))

# -----------------------------------------------------------------------------
# 2. Nombres de columnas
# -----------------------------------------------------------------------------
etapa(2, "Estandarizando nombres de columnas...")

nombres_originales <- unlist(read.csv(
  text = encabezado, header = FALSE, colClasses = "character",
  encoding = "UTF-8", check.names = FALSE
))
nombres_columnas <- estandarizar_nombres(nombres_originales)

faltan <- setdiff(c(cols_enteros, cols_fechas), nombres_columnas)
if (length(faltan) > 0) warning("No se encontraron: ", paste(faltan, collapse = ", "))
cols_enteros <- intersect(cols_enteros, nombres_columnas)
cols_fechas  <- intersect(cols_fechas, nombres_columnas)
cat("  ", length(nombres_columnas), " columnas listas\n", sep = "")

# -----------------------------------------------------------------------------
# 3. Leer y limpiar por lotes
# -----------------------------------------------------------------------------
etapa(3, sprintf("Leyendo y limpiando en lotes de %d filas...", TAMANO_LOTE))

lotes        <- vector("list", total_lotes)
fallos_total <- setNames(integer(length(c(cols_enteros, cols_fechas))),
                         c(cols_enteros, cols_fechas))

con <- file(archivo_entrada, open = "r")
invisible(readLines(con, n = 1, warn = FALSE))   # saltar encabezado

inicio_lotes <- Sys.time()
i <- 0
repeat {
  lineas <- readLines(con, n = TAMANO_LOTE, encoding = "UTF-8", warn = FALSE)
  lineas <- lineas[lineas != ""]
  if (length(lineas) == 0) break
  i <- i + 1

  lote <- read.csv(
    text = lineas,
    header = FALSE,
    col.names = nombres_columnas,
    colClasses = "character",
    na.strings = valores_na,
    strip.white = TRUE,
    check.names = FALSE,
    encoding = "UTF-8"
  )

  resultado    <- procesar_lote(lote)
  lotes[[i]]   <- resultado$datos
  fallos_total <- fallos_total + resultado$fallos[names(fallos_total)]

  barra_progreso(i, total_lotes, inicio_lotes, "Limpieza")
}
close(con)

# Avisos de conversión (sumados de todos los lotes)
if (any(fallos_total > 0)) {
  cat("  Valores que no se pudieron convertir:\n")
  print(fallos_total[fallos_total > 0])
} else {
  cat("  Todas las conversiones a entero y fecha fueron correctas\n")
}

# -----------------------------------------------------------------------------
# 4. Unir los lotes
# -----------------------------------------------------------------------------
etapa(4, "Uniendo lotes...")
dataset <- do.call(rbind, lotes[seq_len(i)])
rm(lotes)
rownames(dataset) <- NULL
cat(sprintf("  Dataset: %d filas x %d columnas\n", nrow(dataset), ncol(dataset)))

# -----------------------------------------------------------------------------
# 5. Eliminación de duplicados
#    (se hace con el dataset completo: un duplicado puede estar en otro lote)
# -----------------------------------------------------------------------------
etapa(5, "Eliminando duplicados...")

# 5.1 Filas 100% idénticas
cat("  Filas completamente duplicadas:", sum(duplicated(dataset)), "\n")
dataset <- dataset[!duplicated(dataset), ]

# 5.2 Duplicados por ID de caso (conservando el registro más reciente según fecha_reporte_web)
if ("id_de_caso" %in% names(dataset)) {
  cat("  Casos sin ID:", sum(is.na(dataset$id_de_caso)), "\n")
  cat("  IDs de caso repetidos:",
      sum(duplicated(dataset$id_de_caso, incomparables = NA)), "\n")

  if ("fecha_reporte_web" %in% names(dataset)) {
    dataset <- dataset[order(dataset$fecha_reporte_web, decreasing = TRUE), ]
  }
  # incomparables = NA: las filas sin ID no se tratan como duplicadas entre sí
  dataset <- dataset[!duplicated(dataset$id_de_caso, incomparables = NA), ]
  dataset <- dataset[order(dataset$id_de_caso), ]
}
rownames(dataset) <- NULL

# -----------------------------------------------------------------------------
# 6. Auditoría de calidad
# -----------------------------------------------------------------------------
etapa(6, "Auditoría de calidad")

cols_texto <- names(dataset)[sapply(dataset, is.character)]

# 6.1 Conteo de NAs por columna
cat("\n-- NAs por columna --\n")
print(colSums(is.na(dataset)))

# 6.2 Resumen de numéricas y fechas (revisar mínimos/máximos ilógicos)
cat("\n-- Resumen de enteros y fechas --\n")
print(summary(dataset[c(cols_enteros, cols_fechas)]))
if ("edad_anios" %in% names(dataset)) {
  cat("\n-- Edad en años --\n")
  print(summary(dataset$edad_anios))
}

# 6.3 Valores únicos en columnas de texto con pocas categorías
cat("\n-- Valores únicos (columnas con <= 30 categorías) --\n")
pocas_categorias <- cols_texto[sapply(dataset[cols_texto],
                                      function(x) length(unique(x)) <= 30)]
print(lapply(dataset[pocas_categorias], unique))

# 6.4 Tablas de frecuencia incluyendo NA
if ("unidad_de_medida_de_edad" %in% names(dataset)) {
  cat("\n-- Unidad de medida de edad (1 = años, 2 = meses, 3 = días) --\n")
  print(table(dataset$unidad_de_medida_de_edad, useNA = "ifany"))
}
if ("nombre_del_grupo_etnico" %in% names(dataset)) {
  cat("\n-- Grupo étnico (20 más frecuentes) --\n")
  print(head(sort(table(dataset$nombre_del_grupo_etnico, useNA = "ifany"),
                  decreasing = TRUE), 20))
}

# 6.5 Chequeos de consistencia entre columnas
cat("\n-- Consistencia --\n")
with(dataset, {
  cat("  Fallecidos sin fecha de muerte:",
      sum(estado %in% "fallecido" & is.na(fecha_de_muerte)), "\n")
  cat("  Con fecha de muerte pero estado distinto de 'fallecido':",
      sum(!is.na(fecha_de_muerte) & !(estado %in% "fallecido")), "\n")
  cat("  Recuperados sin fecha de recuperación:",
      sum(recuperado %in% "recuperado" & is.na(fecha_de_recuperacion)), "\n")
  cat("  Síntomas después del diagnóstico:",
      sum(fecha_de_inicio_de_sintomas > fecha_de_diagnostico, na.rm = TRUE), "\n")
  cat("  Muerte antes del inicio de síntomas:",
      sum(fecha_de_muerte < fecha_de_inicio_de_sintomas, na.rm = TRUE), "\n")
})

# -----------------------------------------------------------------------------
# 7. Guardar el dataset limpio
# -----------------------------------------------------------------------------
etapa(7, "Guardando archivos...")

dir.create(carpeta_salida, showWarnings = FALSE)
ruta_csv <- file.path(carpeta_salida, "dataset_limpio.csv")
ruta_rds <- file.path(carpeta_salida, "dataset_limpio.rds")

# 7.1 CSV escrito por lotes (el primero con encabezado, el resto se agrega)
if (file.exists(ruta_csv)) file.remove(ruta_csv)
lotes_salida <- ceiling(nrow(dataset) / TAMANO_LOTE)
inicio_guardado <- Sys.time()

for (j in seq_len(lotes_salida)) {
  filas <- ((j - 1) * TAMANO_LOTE + 1):min(j * TAMANO_LOTE, nrow(dataset))
  write.table(
    dataset[filas, ],
    file = ruta_csv,
    sep = ",",
    row.names = FALSE,
    col.names = (j == 1),   # encabezado solo en el primer lote
    append = (j > 1),       # los demás lotes se agregan al final
    na = "NA",
    qmethod = "double",
    fileEncoding = "UTF-8"
  )
  barra_progreso(j, lotes_salida, inicio_guardado, "Guardar CSV")
}

# 7.2 RDS (formato nativo de R: conserva fechas, enteros y NAs tal cual)
saveRDS(dataset, file = ruta_rds)
cat("  RDS guardado\n")

# 7.3 Verificación: volver a leer y comparar
prueba_rds <- readRDS(ruta_rds)
prueba_csv <- read.csv(ruta_csv, fileEncoding = "UTF-8")
cat("  RDS idéntico al dataset:", identical(prueba_rds, dataset), "\n")
cat("  CSV con mismas dimensiones:", all(dim(prueba_csv) == dim(dataset)), "\n")
rm(prueba_rds, prueba_csv)

# -----------------------------------------------------------------------------
# 8. Exploración del dataset limpio
# -----------------------------------------------------------------------------
etapa(8, "Exploración del dataset limpio")

# Para cargarlo en los próximos scripts de análisis (en una sola línea):
# dataset <- readRDS("./salida/dataset_limpio.rds")

print(head(dataset))
cat("\nDimensiones:", dim(dataset), "\n\n")
str(dataset)

cat("\n-- Tipos de variables --\n")
print(sapply(dataset, class))

# Cantidad de valores faltantes
faltantes <- data.frame(
  variable      = names(dataset),
  cantidad_na   = colSums(is.na(dataset)),
  porcentaje_na = round(colMeans(is.na(dataset)) * 100, 2),
  row.names     = NULL
)
faltantes <- faltantes[order(-faltantes$porcentaje_na), ]
cat("\n-- Valores faltantes --\n")
print(faltantes)

# Porcentaje de registros completos
# (será casi 0 %: país y grupo étnico están vacíos en ~99 % de los casos)
cat("\nRegistros completos (%):", mean(complete.cases(dataset)) * 100, "\n")

# Clasificación de variables
# Nota: los códigos (DIVIPOLA, ISO, pertenencia étnica, unidad de edad) son
# números, pero conceptualmente son categorías; no tiene sentido promediarlos.
variables_numericas   <- names(dataset)[sapply(dataset, is.numeric)]
variables_categoricas <- names(dataset)[sapply(dataset, function(x) is.character(x) || is.factor(x))]
variables_fechas      <- names(dataset)[sapply(dataset, inherits, what = "Date")]

cat("\nNuméricas:\n");   print(variables_numericas)
cat("\nCategóricas:\n"); print(variables_categoricas)
cat("\nFechas:\n");      print(variables_fechas)

numero_valores_unicos <- sapply(dataset, function(x) length(unique(x[!is.na(x)])))
cat("\n-- Valores únicos por columna --\n")
print(sort(numero_valores_unicos))

cat("\nRegistros duplicados:", sum(duplicated(dataset)), "\n")
cat("Identificadores únicos:",
    length(unique(dataset$id_de_caso[!is.na(dataset$id_de_caso)])), "\n")

# =============================================================================
# FIN
# =============================================================================
cat("\n", strrep("=", 60), "\n", sep = "")
cat("   PROCESO TERMINADO en ",
    formato_tiempo(as.numeric(difftime(Sys.time(), inicio_total, units = "secs"))),
    " (mm:ss)\n", sep = "")
cat("   Archivos en: ", normalizePath(carpeta_salida), "\n", sep = "")
cat(strrep("=", 60), "\n", sep = "")
