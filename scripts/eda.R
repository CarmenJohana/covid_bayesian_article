# =============================================================================
# EXPLORACIÓN DE dataset_limpio.csv
#   1. Faltantes (cantidad y %) por columna
#   2. Valores de cada columna y cuántos registros tiene cada uno
#   3. ¿estado y ubicacion_del_caso tienen los mismos faltantes, en los mismos registros?
# =============================================================================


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

sink()   # deja de guardar en el archivo
message("Listo. Resultado guardado en ", SALIDA)