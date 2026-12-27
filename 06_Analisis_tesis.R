# Analisis de Parkinson y cancer para la tesis (objetivo 2)
#
# Parte de las mismas bases que el articulo (Perez-Oliveira et al., 2025,
# doi:10.1093/braincomms/fcaf060) y no modifica ni las bases ni los scripts 01-05.
#
# Diferencias con los scripts del articulo:
#   - El evento es tener EP o tener cancer. En 05_Regression models.R el evento era
#     ser control o no tener cancer, por el orden de los niveles del factor.
#   - Los modelos de la tesis usan la misma formula en los tres genes, sin seleccion
#     por pasos, y se ajustan por edad en la ultima evaluacion y sexo.
#   - Los alelos se centran en la media de cada gen.
#   - Holm se aplica entre los tres genes dentro de cada pregunta.
#   - Analisis de sensibilidad por centro (apartado 6). Se anadieron despues de ver que
#     los alelos cortos de ATXN2 menores de 22 repeticiones de los controles procedian
#     todos de Fundacion ACE: son exploratorios.
#
# El centro de cada participante (centros.csv) no se publica, para proteger su identidad.
# Sin ese archivo se omiten los analisis por centro (T6, S7 y F5); el resto no cambia.

library(readxl)
library(ggplot2)

# Carpetas -----------------------------------------------------------------

ruta_script <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
if (dir.exists(file.path(ruta_script, "Datasets"))) setwd(ruta_script)
if (!dir.exists("Datasets")) {
  stop("No encuentro la carpeta 'Datasets'. Ejecuta el script con Source desde la raiz del repositorio.")
}
dir_tablas <- "resultados_tesis/tablas"
dir_figuras <- "resultados_tesis/figuras"
dir.create(dir_tablas, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_figuras, recursive = TRUE, showWarnings = FALSE)

# CSV con punto y coma y coma decimal, para abrirlo en Excel en espanol
guardar <- function(tabla, nombre) {
  con <- file(file.path(dir_tablas, paste0(nombre, ".csv")), open = "w", encoding = "UTF-8")
  on.exit(close(con))
  cat("\ufeff", file = con)
  write.table(tabla, con, sep = ";", dec = ",", row.names = FALSE, na = "", qmethod = "double")
}

# Datos --------------------------------------------------------------------

columnas <- c("SEXO", "EDAD.MUERTE", "EDAD.INICIO", "DURACION", "CANCER", "CANCER.A.D.",
              "FUMADOR", "BEBEDOR", "ALELO.1", "ALELO.2", "CODIGO.HTT", "ALELO1.SCA1",
              "ALELO2.SCA1", "CODIGO.SCA1", "ALELO1.SCA2", "ALELO2.SCA2", "CODIGO.SCA2")

leer <- function(archivo, grupo) {
  bruto <- as.data.frame(suppressMessages(
    read_excel(file.path("Datasets", archivo), col_types = "text")))
  bruto <- bruto[-1, ]   # la primera fila describe los codigos
  datos <- data.frame(lapply(bruto[columnas], function(x) {
    x[!is.na(x) & trimws(x) == ""] <- NA
    numero <- suppressWarnings(as.numeric(x))
    if (any(is.na(numero) & !is.na(x))) stop("Valores no numericos en ", archivo)
    numero
  }))
  datos$grupo <- grupo
  datos$fila_excel <- seq_len(nrow(datos)) + 2
  datos
}
ep <- leer("iPD_DB.xlsx", "EP")
controles <- leer("Control_DB.xlsx", "Control")
stopifnot(nrow(ep) == 1052, nrow(controles) == 1070)
# Las bases actuales no incluyen el centro. centros.csv lo enlaza por numero de fila de
# Excel, asi que deja de ser valido si se reordenan, anaden o eliminan filas.
hay_centros <- file.exists("centros.csv")
controles$CANCER <- NA   # sin informacion oncologica (codificado como 0)

d <- rbind(ep, controles)
d$centro <- "No disponible"
if (hay_centros) {
  centros <- read.csv2("centros.csv", fileEncoding = "UTF-8")
  stopifnot(identical(paste(d$grupo, d$fila_excel), paste(centros$base, centros$fila_excel)))
  d$centro <- centros$centro
} else {
  message("Sin centros.csv: se omiten los analisis por centro (T6, S7 y F5).")
}

# Controles sin codigo de muestra ("NO DATA" en la version de la base de 2024): solo
# tienen HTT y no se pueden identificar ni comprobar. El articulo los incluyo.
sin_codigo <- d$grupo == "Control" & d$fila_excel %in% 427:435
stopifnot(sum(sin_codigo) == 9, all(is.na(d$EDAD.MUERTE[sin_codigo])), all(is.na(d$ALELO1.SCA1[sin_codigo])))
excluidos <- data.frame(Base = d$grupo, Fila_Excel = d$fila_excel, Centro = d$centro,
                        Motivo = "Sin código de muestra (NO DATA)")[sin_codigo, ]
d <- d[!sin_codigo, ]
d$ep <- as.integer(d$grupo == "EP")
d$cancer <- ifelse(is.na(d$CANCER), NA, as.integer(d$CANCER == 1))
d$sexo <- factor(d$SEXO, levels = c(2, 1), labels = c("Mujer", "Hombre"))
d$edad <- d$EDAD.MUERTE
d$momento <- factor(d$CANCER.A.D., levels = c(4, 1, 2),
                    labels = c("Sin cáncer", "Cáncer antes de la EP", "Cáncer después de la EP"))

genes <- list(
  HTT   = list(corto = "ALELO.1",     largo = "ALELO.2",     codigo = "CODIGO.HTT",  ai = 27, exp = 36),
  ATXN1 = list(corto = "ALELO1.SCA1", largo = "ALELO2.SCA1", codigo = "CODIGO.SCA1", ai = 33, exp = 39),
  ATXN2 = list(corto = "ALELO1.SCA2", largo = "ALELO2.SCA2", codigo = "CODIGO.SCA2", ai = 27, exp = 33)
)

# Registros con el alelo corto mayor que el largo: se ordenan aqui, no en la base.
# En la fila 400 de controles el texto del genotipo (16.16) no coincide con los
# alelos (18 y 16). El genotipo confirmado es 16/18; se repite con 16/16 al final.
ordenados <- NULL
for (g in names(genes)) {
  v <- genes[[g]]
  corto <- d[[v$corto]]; largo <- d[[v$largo]]
  stopifnot(identical(is.na(corto), is.na(largo)))
  cambia <- which(corto > largo)
  if (length(cambia)) {
    ordenados <- rbind(ordenados, data.frame(Gen = g, Base = d$grupo[cambia],
      Fila_Excel = d$fila_excel[cambia], Corto_en_base = corto[cambia], Largo_en_base = largo[cambia]))
  }
  d[[paste0(g, "_c")]] <- pmin(corto, largo)
  d[[paste0(g, "_l")]] <- pmax(corto, largo)
  esperado <- cut(d[[paste0(g, "_l")]], c(-Inf, v$ai - 1, v$exp - 1, Inf), labels = FALSE) - 1
  if (any(esperado != d[[v$codigo]], na.rm = TRUE)) stop("Categoria y longitud no coinciden en ", g)
}
guardar(ordenados, "S1_registros_reordenados")
guardar(excluidos, "S8_controles_excluidos")

# Funciones de analisis ----------------------------------------------------

d_cohen <- function(x, y) {
  x <- x[!is.na(x)]; y <- y[!is.na(y)]
  s <- sqrt(((length(x) - 1) * var(x) + (length(y) - 1) * var(y)) / (length(x) + length(y) - 2))
  (mean(x) - mean(y)) / s
}
media_de <- function(x) sprintf("%.2f ± %.2f", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
n_pct <- function(x) sprintf("%d/%d (%.1f)", sum(x, na.rm = TRUE), sum(!is.na(x)), 100 * mean(x, na.rm = TRUE))

# Falso si el modelo no converge o hay separacion: sus coeficientes no se interpretan
es_interpretable <- function(modelo) {
  p <- fitted(modelo)
  modelo$converged && all(p > 1e-8 & p < 1 - 1e-8) && all(summary(modelo)$coefficients[, 2] < 10)
}
# OR con IC del 95 % por verosimilitud perfilada
tabla_or <- function(modelo, terminos = NULL) {
  s <- summary(modelo)$coefficients
  ic <- suppressWarnings(suppressMessages(confint(modelo)))
  filas <- setdiff(rownames(s), "(Intercept)")
  if (!is.null(terminos)) filas <- intersect(terminos, filas)
  data.frame(Termino = filas, OR = exp(s[filas, 1]), IC95_inf = exp(ic[filas, 1]),
             IC95_sup = exp(ic[filas, 2]), p = s[filas, 4], N = nobs(modelo),
             Eventos = sum(modelo$y), AIC = AIC(modelo),
             Interpretable = es_interpretable(modelo), row.names = NULL)
}
p_rv <- function(menor, mayor) {   # razon de verosimilitud entre modelos anidados
  stopifnot(nobs(menor) == nobs(mayor))
  gl <- df.residual(menor) - df.residual(mayor)
  pchisq(deviance(menor) - deviance(mayor), gl, lower.tail = FALSE)
}

preguntas <- list(
  "Riesgo de EP" = list(evento = "ep", si = "EP", no = "Controles"),
  "Cáncer en la EP" = list(evento = "cancer", si = "Con cáncer", no = "Sin cáncer")
)

# 1. Cohorte ---------------------------------------------------------------

grupos <- list("EP" = d$ep == 1, "EP con cáncer" = d$cancer %in% 1,
               "EP sin cáncer" = d$cancer %in% 0, "Controles" = d$ep == 0)
cohorte <- do.call(cbind, lapply(grupos, function(f) {
  x <- d[f, ]
  vacio <- function(v, fun) if (all(is.na(v))) "" else fun(v)
  c(sum(f), vacio(x$EDAD.INICIO, media_de), vacio(x$DURACION, media_de), vacio(x$edad, media_de),
    n_pct(x$sexo == "Hombre"), vacio(x$FUMADOR, function(v) n_pct(v == 1)),
    vacio(x$BEBEDOR, function(v) n_pct(v == 1)),
    sapply(names(genes), function(g) sum(!is.na(x[[paste0(g, "_l")]]))))
}))
cohorte <- data.frame(Variable = c("N", "Edad de inicio (años)", "Duración (años)",
  "Edad en la última evaluación o fallecimiento (años)", "Hombres, n/N (%)", "Tabaco, n/N (%)",
  "Alcohol, n/N (%)", paste("Con longitudes alélicas de", names(genes))), cohorte,
  check.names = FALSE, row.names = NULL)
guardar(cohorte, "T1_cohorte")

pruebas <- list()
for (q in names(preguntas)) {
  y <- d[[preguntas[[q]]$evento]]
  for (v in c("EDAD.INICIO", "DURACION", "edad")) {
    x <- d[[v]]
    if (any(!is.na(x[y %in% 0])) && any(!is.na(x[y %in% 1]))) {
      pruebas[[length(pruebas) + 1]] <- data.frame(Pregunta = q, Variable = v, Prueba = "Wilcoxon",
        Efecto = "Diferencia de medias", Estimacion = mean(x[y %in% 1], na.rm = TRUE) - mean(x[y %in% 0], na.rm = TRUE),
        IC95_inf = NA, IC95_sup = NA, p = wilcox.test(x[y %in% 1], x[y %in% 0])$p.value)
    }
  }
  # Tabaco: fumadores activos frente a no fumadores; los exfumadores (n = 3) no se incluyen
  binarias <- list(Hombre = d$SEXO == 1, Tabaco = ifelse(d$FUMADOR == 3, NA, d$FUMADOR == 1), Alcohol = d$BEBEDOR == 1)
  for (v in names(binarias)) {
    tb <- table(factor(y, 1:0), factor(binarias[[v]], c(TRUE, FALSE)))
    if (all(rowSums(tb) > 0)) {
      f <- fisher.test(tb)
      pruebas[[length(pruebas) + 1]] <- data.frame(Pregunta = q, Variable = v, Prueba = "Fisher", Efecto = "OR",
        Estimacion = unname(f$estimate), IC95_inf = f$conf.int[1], IC95_sup = f$conf.int[2], p = f$p.value)
    }
  }
}
guardar(do.call(rbind, pruebas), "T1b_cohorte_contrastes")

# Cancer anterior o posterior a la EP: solo hay fecha en una parte de los casos
con_fecha <- d[!is.na(d$momento), ]
dunn <- list(); descriptivo <- list()
for (v in c("EDAD.INICIO", "DURACION", "edad")) {
  x <- con_fecha[!is.na(con_fecha[[v]]), ]
  r <- rstatix::dunn_test(x, as.formula(paste(v, "~ momento")), p.adjust.method = "holm")
  dunn[[v]] <- data.frame(Variable = v, Kruskal_Wallis_p = kruskal.test(x[[v]], x$momento)$p.value,
                          Grupo1 = r$group1, Grupo2 = r$group2, n1 = r$n1, n2 = r$n2, Z = r$statistic,
                          p = r$p, p_Holm = r$p.adj)
}
guardar(do.call(rbind, dunn), "T1c_Dunn_momento_cancer")
for (v in c("EDAD.INICIO", "DURACION", "edad", paste0(rep(names(genes), each = 2), c("_c", "_l")))) {
  descriptivo[[v]] <- do.call(rbind, lapply(levels(d$momento), function(m) {
    x <- con_fecha[[v]][con_fecha$momento == m]
    data.frame(Variable = v, Grupo = m, n = sum(!is.na(x)), Media = mean(x, na.rm = TRUE), DE = sd(x, na.rm = TRUE))
  }))
}
guardar(do.call(rbind, descriptivo), "S2_descriptivo_momento_cancer")

# 2. Frecuencia de alelos intermedios --------------------------------------

frecuencias <- do.call(rbind, lapply(names(preguntas), function(q) {
  y <- d[[preguntas[[q]]$evento]]
  r <- do.call(rbind, lapply(names(genes), function(g) {
    k <- d[[genes[[g]]$codigo]]
    n <- function(ev, cod) sum(y == ev & k == cod, na.rm = TRUE)
    f <- fisher.test(matrix(c(n(1, 1), n(0, 1), n(1, 0), n(0, 0)), 2))
    pct <- function(ev) sprintf("%d/%d (%.1f)", n(ev, 1), sum(y == ev & !is.na(k), na.rm = TRUE),
                                100 * n(ev, 1) / sum(y == ev & !is.na(k), na.rm = TRUE))
    data.frame(Pregunta = q, Gen = g, AI_con_evento = pct(1), AI_sin_evento = pct(0),
               Expandidos_con_evento = n(1, 2), Expandidos_sin_evento = n(0, 2),
               OR = unname(f$estimate), IC95_inf = f$conf.int[1], IC95_sup = f$conf.int[2], p = f$p.value)
  }))
  r$p_Holm <- p.adjust(r$p, "holm")
  r
}))
guardar(frecuencias, "T2_alelos_intermedios")

# 3. Longitud de los alelos ------------------------------------------------
# Holm entre los tres genes, por separado para el alelo corto y el largo

longitudes <- do.call(rbind, lapply(names(preguntas), function(q) {
  y <- d[[preguntas[[q]]$evento]]
  do.call(rbind, lapply(c(Corto = "_c", Largo = "_l"), function(a) {
    r <- do.call(rbind, lapply(names(genes), function(g) {
      x <- d[[paste0(g, a)]]; si <- x[y %in% 1]; no <- x[y %in% 0]
      data.frame(Pregunta = q, Alelo = if (a == "_c") "Corto" else "Largo", Gen = g,
                 n_con_evento = sum(!is.na(si)), Con_evento = media_de(si),
                 n_sin_evento = sum(!is.na(no)), Sin_evento = media_de(no),
                 d_Cohen = d_cohen(si, no), p = wilcox.test(si, no)$p.value)
    }))
    r$p_Holm <- p.adjust(r$p, "holm")
    r
  }))
}))
guardar(longitudes, "T3_longitudes")

# ATXN2 apenas varia (casi todos los alelos tienen 22 repeticiones), asi que los
# modelos dependen de pocos participantes. Esta tabla muestra cuantos.
g2 <- cut(d$ATXN2_c, c(-Inf, 21, 22, Inf), labels = c("<22", "22", ">22"))
grupo_q <- ifelse(d$ep == 0, "Controles", ifelse(is.na(d$cancer), "EP sin información oncológica",
                  ifelse(d$cancer == 1, "EP con cáncer", "EP sin cáncer")))
guardar(as.data.frame(table(Grupo = grupo_q, Alelo_corto_ATXN2 = g2), responseName = "n"), "S6_ATXN2_alelo_corto")

# 4. Modelos del articulo con el evento reorientado ------------------------
# Mismas formulas que 05_Regression models.R y sin reordenar alelos, pero sin los nueve
# controles excluidos. La reproduccion exacta del articulo esta en salidas_R.
# Los modelos con todos los terminos de orden inferior se centran: cambian los
# coeficientes de esos terminos, pero no el ajuste ni el AIC.

modelo_articulo <- function(q, g, formula_txt, centrar) {
  v <- genes[[g]]
  x <- data.frame(y = d[[preguntas[[q]]$evento]], corto = d[[v$corto]], largo = d[[v$largo]])
  x <- x[!is.na(x$y) & !is.na(x$corto), ]
  if (centrar) { x$corto <- x$corto - mean(x$corto); x$largo <- x$largo - mean(x$largo) }
  m <- glm(as.formula(paste("y ~", formula_txt)), binomial, x)
  cbind(Pregunta = q, Gen = g, Centrado = centrar, tabla_or(m),
        p_global = p_rv(update(m, . ~ 1), m))
}
articulo <- rbind(
  modelo_articulo("Riesgo de EP", "HTT", "largo + I(largo^2)", TRUE),
  modelo_articulo("Riesgo de EP", "ATXN1", "corto + I(corto^2) + largo + corto:largo", TRUE),
  modelo_articulo("Riesgo de EP", "ATXN2", "corto + I(corto^2) + largo + corto:largo", TRUE),
  modelo_articulo("Cáncer en la EP", "ATXN1", "I(largo^2)", FALSE),
  modelo_articulo("Cáncer en la EP", "ATXN2", "corto + largo + I(largo^2)", TRUE)
)
guardar(articulo, "S3_modelos_articulo_reorientados")

# 5. Modelos de la tesis ---------------------------------------------------
# OR por cada repeticion adicional. El modelo sin ajustar y el ajustado usan los
# mismos participantes (con edad y sexo) para que sean comparables.

datos_modelo <- function(q, g, datos = d) {
  x <- data.frame(y = datos[[preguntas[[q]]$evento]], corto = datos[[paste0(g, "_c")]],
                  largo = datos[[paste0(g, "_l")]], edad = datos$edad, sexo = datos$sexo,
                  # Cabueñes (9 pacientes) se une al HUCA, el otro centro asturiano
                  centro = ifelse(datos$centro == "Cabueñes", "HUCA", datos$centro))
  x <- x[complete.cases(x), ]
  x$corto <- x$corto - mean(x$corto)
  x$largo <- x$largo - mean(x$largo)
  x$edad10 <- (x$edad - mean(x$edad)) / 10
  x
}

or_modelos <- list(); globales <- list(); por_sexo <- list()
for (q in names(preguntas)) for (g in names(genes)) {
  x <- datos_modelo(q, g)
  base    <- glm(y ~ edad10 + sexo, binomial, x)
  crudo   <- glm(y ~ corto + largo, binomial, x)
  ajust   <- glm(y ~ corto + largo + edad10 + sexo, binomial, x)
  curvo   <- update(ajust, . ~ . + I(corto^2) + I(largo^2) + corto:largo)
  interac <- update(ajust, . ~ . + corto:sexo + largo:sexo)
  id <- paste(q, g)
  or_modelos[[id]] <- rbind(
    cbind(Pregunta = q, Gen = g, Modelo = "Sin ajustar", tabla_or(crudo)),
    cbind(Pregunta = q, Gen = g, Modelo = "Ajustado por edad y sexo", tabla_or(ajust)))
  globales[[id]] <- data.frame(Pregunta = q, Gen = g, N = nobs(ajust), Eventos = sum(x$y),
    p_gen = p_rv(base, ajust), p_no_linealidad = p_rv(ajust, curvo), p_interaccion_sexo = p_rv(ajust, interac),
    No_lineal_interpretable = es_interpretable(curvo))
  # OR en cada sexo, obtenidas del modelo con interaccion
  for (s in levels(x$sexo)) {
    x$sexo_ref <- relevel(x$sexo, ref = s)
    m <- glm(y ~ (corto + largo) * sexo_ref + edad10, binomial, x)
    t <- tabla_or(m, c("corto", "largo"))
    t$N <- sum(x$sexo == s); t$Eventos <- sum(x$y[x$sexo == s]); t$AIC <- NULL
    por_sexo[[paste(id, s)]] <- cbind(Pregunta = q, Gen = g, Sexo = s, t)
  }
}
or_modelos <- do.call(rbind, or_modelos)
globales <- do.call(rbind, globales)
for (p in c("p_gen", "p_no_linealidad", "p_interaccion_sexo")) {
  globales[[paste0(p, "_Holm")]] <- ave(globales[[p]], globales$Pregunta, FUN = function(z) p.adjust(z, "holm"))
}
guardar(or_modelos, "T4_modelos_tesis_OR")
guardar(globales, "T5_modelos_tesis_contrastes_globales")
guardar(do.call(rbind, por_sexo), "S4_OR_por_sexo")

# 6. Sensibilidad ----------------------------------------------------------

ajustar <- function(q, g, datos, analisis, con_centro = FALSE) {
  x <- datos_modelo(q, g, datos)
  base <- glm(y ~ edad10 + sexo, binomial, x)
  if (con_centro) base <- update(base, . ~ . + centro)
  m <- update(base, . ~ corto + largo + .)
  cbind(Pregunta = q, Analisis = analisis, Gen = g, tabla_or(m, c("corto", "largo")), p_gen = p_rv(base, m))
}
# Holm entre los tres genes de cada analisis (hay dos filas, corto y largo, por gen)
con_holm <- function(t) {
  unico <- t$Termino == "corto"
  t$p_gen_Holm <- NA_real_
  for (k in unique(paste(t$Pregunta, t$Analisis))) {
    f <- paste(t$Pregunta, t$Analisis) == k
    aj <- p.adjust(setNames(t$p_gen[f & unico], t$Gen[f & unico]), "holm")
    t$p_gen_Holm[f] <- aj[t$Gen[f]]
  }
  t
}
if (hay_centros) {
  conjuntos_ep <- list(
    "Todos" = d,
    "Solo HUCA" = d[d$centro == "HUCA", ],
    "Sin controles de Fundación ACE" = d[d$centro != "Fundación ACE", ],
    "Solo controles de Fundación ACE" = d[d$ep == 1 | d$centro == "Fundación ACE", ])
  por_centro <- do.call(rbind, c(
    lapply(names(conjuntos_ep), function(k) do.call(rbind, lapply(names(genes), function(g)
      ajustar("Riesgo de EP", g, conjuntos_ep[[k]], k)))),
    lapply(c(FALSE, TRUE), function(cc) do.call(rbind, lapply(names(genes), function(g)
      ajustar("Cáncer en la EP", g, d, if (cc) "Ajustado también por centro" else "Todos", cc))))))
  por_centro <- con_holm(por_centro)
  guardar(por_centro, "T6_sensibilidad_centro")

  resumen_centro <- do.call(rbind, lapply(split(d, paste(d$grupo, d$centro)), function(x) data.frame(
    Grupo = x$grupo[1], Centro = x$centro[1], N = nrow(x), Con_cancer = sum(x$cancer %in% 1),
    Sin_cancer = sum(x$cancer %in% 0),
    HTT_n = sum(!is.na(x$HTT_l)), HTT_AI = sum(x$CODIGO.HTT %in% 1),
    ATXN1_n = sum(!is.na(x$ATXN1_l)), ATXN1_AI = sum(x$CODIGO.SCA1 %in% 1),
    ATXN2_n = sum(!is.na(x$ATXN2_l)), ATXN2_AI = sum(x$CODIGO.SCA2 %in% 1),
    ATXN2_corto_menor_22 = sum(x$ATXN2_c < 22, na.rm = TRUE))))
  guardar(resumen_centro, "S7_resumen_por_centro")
}

# Fila 400 de controles como 16/16
f16 <- d
f16$HTT_l[d$grupo == "Control" & d$fila_excel == 400] <- 16
guardar(ajustar("Riesgo de EP", "HTT", f16, "Fila 400 como 16/16"), "S5_sensibilidad_fila400")

# 7. Figuras ---------------------------------------------------------------

azul <- "#257de0"; naranja <- "#f47230"; violeta <- "#6a4ce2"; amarillo <- "#f2a600"
tinta <- "#191919"; tinta2 <- "#666666"
coma <- function(x, dig = 2) formatC(x, format = "f", digits = dig, decimal.mark = ",")
tema <- theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "#e6e6e6", linewidth = 0.3),
        text = element_text(colour = tinta), axis.text = element_text(colour = tinta2),
        legend.position = "top", legend.title = element_blank(),
        strip.text = element_text(hjust = 0), plot.background = element_rect(fill = "white", colour = NA))
exportar <- function(figura, nombre, ancho, alto) {
  ggsave(file.path(dir_figuras, paste0(nombre, ".png")), figura, width = ancho, height = alto, units = "cm", dpi = 300)
  ggsave(file.path(dir_figuras, paste0(nombre, ".pdf")), figura, width = ancho, height = alto, units = "cm", device = cairo_pdf)
}

# Figura 1: participantes. Cada linea es una expresion, para poner los genes en cursiva
txt <- function(x) paste0("'", x, "'")
n_gen <- function(f) sapply(names(genes), function(g)
  sprintf("italic(%s)*': %d'", g, sum(f & !is.na(d[[paste0(g, "_l")]]))))
n_ambos <- sapply(names(genes), function(g) {
  a <- !is.na(d[[paste0(g, "_l")]])
  sprintf("italic(%s)*': %d / %d'", g, sum(a & d$ep == 1), sum(a & d$ep == 0))
})
alto_linea <- 0.155
caja <- function(x, y, ancho, lineas) {
  alto <- length(lineas) * alto_linea + 0.12
  list(marco = data.frame(xmin = x - ancho / 2, xmax = x + ancho / 2, ymin = y - alto / 2, ymax = y + alto / 2),
       texto = data.frame(x = x, y = y + alto / 2 - 0.06 - (seq_along(lineas) - 0.5) * alto_linea, texto = lineas))
}
cajas <- list(
  ep   = caja(1, 3, 0.9, c(txt("EP idiopática"), txt(paste("n =", sum(d$ep == 1))))),
  ctl  = caja(3, 3, 0.9, c(txt("Controles"), txt(paste("n =", sum(d$ep == 0))))),
  onco = caja(1, 2.1, 1.5, c(txt("Con información oncológica"),
              txt(sprintf("n = %d (sin información: %d)", sum(!is.na(d$cancer)), sum(d$ep == 1 & is.na(d$cancer)))))),
  gen  = caja(3, 2.1, 1.3, c(txt("Longitudes alélicas"), txt("EP / controles"), n_ambos)),
  con  = caja(0.45, 1, 0.9, c(txt("Con cáncer"), txt(paste("n =", sum(d$cancer %in% 1))), n_gen(d$cancer %in% 1))),
  sin  = caja(1.55, 1, 0.9, c(txt("Sin cáncer"), txt(paste("n =", sum(d$cancer %in% 0))), n_gen(d$cancer %in% 0))))
flecha <- function(x, xend, desde, hasta, y = cajas[[desde]]$marco$ymin, yend = cajas[[hasta]]$marco$ymax)
  data.frame(x = x, xend = xend, y = y, yend = yend + 0.02)
flechas <- rbind(flecha(1, 1, "ep", "onco"), flecha(3, 3, "ctl", "gen"),
                 flecha(1, 0.45, "onco", "con"), flecha(1, 1.55, "onco", "sin"),
                 flecha(1.45, 2.6, "ep", "gen", y = 3))
fig1 <- ggplot() +
  geom_segment(data = flechas, aes(x, y, xend = xend, yend = yend), colour = tinta2, linewidth = 0.4,
               arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_rect(data = do.call(rbind, lapply(cajas, `[[`, "marco")),
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = "white", colour = tinta, linewidth = 0.35) +
  geom_text(data = do.call(rbind, lapply(cajas, `[[`, "texto")), aes(x, y, label = texto),
            parse = TRUE, size = 3.1, colour = tinta) +
  coord_cartesian(xlim = c(-0.05, 3.7), ylim = c(0.5, 3.25)) + theme_void() +
  theme(plot.background = element_rect(fill = "white", colour = NA))
exportar(fig1, "F1_participantes", 16, 11)

# Figura 2: distribucion de los alelos (dos por participante)
comparaciones <- list("EP y controles" = list("EP" = d$ep == 1, "Controles" = d$ep == 0),
                      "EP con y sin cáncer" = list("Con cáncer" = d$cancer %in% 1, "Sin cáncer" = d$cancer %in% 0))
dist <- do.call(rbind, lapply(names(genes), function(g) do.call(rbind, lapply(names(comparaciones), function(k) {
  todos <- range(c(d[[paste0(g, "_c")]], d[[paste0(g, "_l")]]), na.rm = TRUE)
  do.call(rbind, lapply(names(comparaciones[[k]]), function(u) {
    f <- comparaciones[[k]][[u]]
    a <- c(d[[paste0(g, "_c")]][f], d[[paste0(g, "_l")]][f]); a <- a[!is.na(a)]
    r <- todos[1]:todos[2]
    data.frame(gen = g, comparacion = k, grupo = u, rep = r, pct = 100 * as.numeric(table(factor(a, r))) / length(a))
  }))
}))))
dist$grupo <- factor(dist$grupo, c("EP", "Controles", "Con cáncer", "Sin cáncer"))
panel_de <- function(g, k) sprintf("italic(%s)*'. %s'", g, k)
dist$panel <- factor(panel_de(dist$gen, dist$comparacion),
                     panel_de(rep(names(genes), each = 2), rep(names(comparaciones), 3)))
lim <- unique(dist[c("panel", "gen")]); lim$x <- sapply(lim$gen, function(g) genes[[g]]$ai - 0.5)
fig2 <- ggplot(dist, aes(rep, pct, fill = grupo)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_vline(data = lim, aes(xintercept = x), linetype = "dashed", colour = tinta2, linewidth = 0.35) +
  facet_wrap(~ panel, ncol = 2, scales = "free", labeller = label_parsed) +
  scale_fill_manual(values = c("EP" = azul, "Controles" = naranja, "Con cáncer" = violeta, "Sin cáncer" = amarillo)) +
  scale_y_continuous(expand = expansion(c(0, 0.05))) +
  labs(x = "Repeticiones CAG", y = "Alelos (%)") + tema
exportar(fig2, "F2_distribucion_alelos", 17, 17)

# Figuras 3 a 5: OR por repeticion adicional. serie es la columna que distingue los puntos
bosque <- function(x, serie, colores, formas) {
  x <- x[x$Termino %in% c("corto", "largo"), ]
  x$serie <- factor(x[[serie]], names(colores))
  orden <- expand.grid(Termino = c("corto", "largo"), Gen = names(genes), stringsAsFactors = FALSE)
  nombres <- parse(text = sprintf("italic(%s)*', alelo %s'", orden$Gen, orden$Termino))
  k <- length(colores)
  x$y <- nrow(orden) + 1 - match(paste(x$Gen, x$Termino), paste(orden$Gen, orden$Termino)) +
    ((k + 1) / 2 - as.integer(x$serie)) * 0.6 / k
  x$etiqueta <- sprintf("%s (%s-%s)", coma(x$OR), coma(x$IC95_inf), coma(x$IC95_sup))
  tope <- max(x$IC95_sup)
  ggplot(x, aes(OR, y, colour = serie, shape = serie)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = tinta2, linewidth = 0.35) +
    geom_linerange(aes(xmin = IC95_inf, xmax = IC95_sup), linewidth = 0.6) +
    geom_point(size = 2.2) +
    geom_text(aes(x = tope * 1.06, label = etiqueta), hjust = 0, size = 2.8, colour = tinta, show.legend = FALSE) +
    scale_y_continuous(breaks = nrow(orden):1, labels = nombres) +
    scale_colour_manual(values = colores) + scale_shape_manual(values = formas) +
    scale_x_log10(labels = function(v) coma(v, 1), breaks = c(0.4, 0.6, 0.8, 1, 1.2, 1.5, 2, 3, 4),
                  expand = expansion(c(0.03, 0.42))) +
    labs(x = "OR por repetición adicional (IC del 95 %, escala logarítmica)", y = NULL) + tema +
    theme(panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = "#e6e6e6", linewidth = 0.3))
}
col_ajuste <- c("Sin ajustar" = azul, "Ajustado por edad y sexo" = naranja)
exportar(bosque(or_modelos[or_modelos$Pregunta == "Riesgo de EP", ], "Modelo", col_ajuste, c(16, 15)), "F3_OR_riesgo_EP", 16, 10)
exportar(bosque(or_modelos[or_modelos$Pregunta == "Cáncer en la EP", ], "Modelo", col_ajuste, c(16, 15)), "F4_OR_cancer", 16, 10)
if (hay_centros) {
  col_centro <- c("Todos" = azul, "Solo HUCA" = naranja, "Solo controles de Fundación ACE" = "#00b894")
  exportar(bosque(por_centro[por_centro$Pregunta == "Riesgo de EP" & por_centro$Analisis %in% names(col_centro), ],
                  "Analisis", col_centro, c(16, 15, 17)), "F5_OR_EP_por_centro", 16, 12)
}

# 8. Trazabilidad ----------------------------------------------------------

writeLines(capture.output(sessionInfo()), "resultados_tesis/sessionInfo.txt")
usados <- c("06_Analisis_tesis.R", if (hay_centros) "centros.csv", list.files("Datasets", "xlsx$", full.names = TRUE))
writeLines(capture.output(tools::md5sum(usados)), "resultados_tesis/md5.txt")
cat("\nTERMINADO SIN ERRORES. Resultados en", normalizePath("resultados_tesis"), "\n")
