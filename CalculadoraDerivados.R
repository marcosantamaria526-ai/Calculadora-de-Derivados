# CALCULADORA UNIFICADA DE DERIVADOS Y PORTAFOLIOS DE COBERTURA 
# Curso: "Matemáticas Financieras y Derivados en Tiempo Discreto"


# Este script une tres versiones anteriores:
#   (A) Calculadora multimodelo: 3 tipos de árbol + descuento configurable.
#   (B) Módulo Black-Scholes y convergencia del árbol CRR.
#   (C) Opciones exóticas (barreras, asiática, digitales, lookback) y tasa
#       extranjera / dividendo continuo 'rf'.

# CARACTERÍSTICAS:
# 1. Derivados vanilla: Call, Put, Forward, Digitales (cash / asset or nothing)
# 2. Estilos: Europea, Americana, Bermuda
# 3. Exóticas (solo europeas, dependen de la trayectoria):
#      down_and_out, down_and_in, up_and_out, up_and_in, doble_out, doble_in,
#      digital_cash, digital_asset, asiatica, lookback_fijo, lookback_flotante
#    Se valúan sobre el árbol de TRAYECTORIAS (2^i nodos en el periodo i),
#    por lo que son correctas aunque el árbol del subyacente sea recombinante.
#    Las exóticas no llevan portafolio de cobertura: solo valuación y árbol.
# 4. Tipos de árbol:
#      "multiplicativo_ud"  : se dan u y d
#      "multiplicativo_vol" : se dan sigma (y opcionalmente mu)
#      "recombinante"       : el usuario da los (N+1)(N+2)/2 precios
#      "general"            : el usuario da los 2^(N+1) - 1 precios (no recombina)
# 5. Factor de descuento por periodo B(i*dt,(i+1)*dt) configurable:
#      constante o distinto por periodo; a partir de r (continua, efectiva anual,
#      simple anual, por periodo) o directamente como 'factor_desc'.
# 6. Tasa extranjera / dividendo continuo 'rf' (rf = 0 por defecto):
#      q = ( S*exp(-rf*dt)/B - S_abajo ) / ( S_arriba - S_abajo )
# 7. Portafolio de cobertura (vanilla): alpha = (V_u - V_d)/((S_u - S_d)*e^(rf*dt)),
#      beta = V - alpha*S.
# 8. Gráfica del árbol con S, V, alpha, beta y el factor de descuento por periodo.
# 9. Black-Scholes y convergencia del árbol binomial CRR.


#' Normalizamos el nombre del estilo de ejercicio.
#' Devuelve "europea", "americana" o "bermuda". 
normalizar_estilo <- function(estilo) {
  estilo <- tolower(as.character(estilo)[1])
  
  if (estilo %in% c("europea", "europeo"))                  return("europea")
  if (estilo %in% c("americana", "americano"))              return("americana")
  if (estilo %in% c("bermuda", "bermudiana", "bermudiano")) return("bermuda")
  
  stop("Estilo no reconocido. Usa 'europea', 'americana' o 'bermuda'.")
}

#' Normalizamos el nombre de la opción exótica.
normalizar_tipo_exotica <- function(x) {
  validas <- c("down_and_out", "down_and_in", "up_and_out", "up_and_in",
               "doble_out", "doble_in",
               "digital_cash", "digital_asset", "asiatica",
               "lookback_fijo", "lookback_flotante")
  x <- tolower(as.character(x)[1])
  
  if (!(x %in% validas)) {
    stop("Exótica no reconocida. Opciones: ", paste(validas, collapse = ", "), ".")
  }
  
  x
}

#' Construimos el vector de factores de descuento B(i*dt, (i+1)*dt), i = 0..N-1.
#'
#' @param N Número de periodos.
#' @param dt Tamaño del periodo en años (T / N).
#' @param r Tasa (escalar, o vector de longitud N si cambia por periodo).
#' @param factor_desc Factor de descuento directo (escalar o vector de longitud N).
#'   Si se da, tiene prioridad sobre 'r'.
#' @param desc_constante NULL (se infiere), TRUE (un único valor) o FALSE (uno por periodo).
#' @param convencion_tasa "continua" -> exp(-r*dt); "efectiva_anual" -> (1+r)^(-dt);
#'   "simple_anual" -> 1/(1+r*dt); "por_periodo" -> 1/(1+r).
#' @return Vector numérico de longitud N con los factores de descuento por periodo.
construir_factores_descuento <- function(
    N, dt, r = NULL, factor_desc = NULL, desc_constante = NULL,
    convencion_tasa = c("continua", "efectiva_anual", "simple_anual", "por_periodo")
) {
  convencion_tasa <- match.arg(convencion_tasa)
  
  if (is.null(factor_desc) && is.null(r)) {
    stop("Debes especificar la tasa 'r' o directamente el factor de descuento 'factor_desc'.")
  }
  
  if (!is.null(factor_desc) && !is.null(r)) {
    warning("Se recibieron 'r' y 'factor_desc': se usa 'factor_desc' y se ignora 'r'.")
  }
  
  base <- if (!is.null(factor_desc)) factor_desc else r
  nombre_base <- if (!is.null(factor_desc)) "factor_desc" else "r"
  
  if (!is.numeric(base) || anyNA(base) || any(!is.finite(base))) {
    stop("'", nombre_base, "' debe ser numérico y finito.")
  }
  
  n_base <- length(base)
  
  if (!(n_base %in% c(1L, N))) {
    stop(sprintf(
      "'%s' debe tener longitud 1 (igual en todos los periodos) o N = %d (uno por periodo); recibí %d valores.",
      nombre_base, as.integer(N), n_base
    ))
  }
  
  if (isTRUE(desc_constante) && n_base != 1L) {
    stop("desc_constante = TRUE exige un único valor de '", nombre_base, "'.")
  }
  
  if (isFALSE(desc_constante) && n_base != N) {
    stop(sprintf(
      "desc_constante = FALSE exige un valor de '%s' por periodo (N = %d valores).",
      nombre_base, as.integer(N)
    ))
  }
  
  if (!is.null(factor_desc)) {
    df <- rep(factor_desc, length.out = N)
    
  } else {
    r_vec <- rep(r, length.out = N)
    
    df <- switch(
      convencion_tasa,
      continua       = exp(-r_vec * dt),       # B = e^(-r*dt)
      efectiva_anual = (1 + r_vec)^(-dt),      # B = (1+r)^(-dt)
      simple_anual   = 1 / (1 + r_vec * dt),   # B = 1/(1+r*dt)
      por_periodo    = 1 / (1 + r_vec)         # B = 1/(1+r)
    )
  }
  
  if (any(!is.finite(df)) || any(df <= 0)) {
    stop("Los factores de descuento deben ser positivos y finitos. Revisa la tasa o la convención.")
  }
  
  df
}

#' Índices (dentro del nivel siguiente) de los hijos de cada nodo de un nivel.
#' @param tipo "recombinante" o "general".
#' @param n_nodos Número de nodos del nivel actual.
indices_hijos <- function(tipo, n_nodos) {
  if (tipo == "recombinante") {
    # El nodo k (k-1 subidas) va a k (misma cantidad de subidas) o a k+1 (una más).
    list(abajo = 1:n_nodos, arriba = 2:(n_nodos + 1))
    
  } else {
    # Árbol general: el nodo k va a los nodos 2k-1 (abajo) y 2k (arriba).
    list(
      abajo  = seq(1, by = 2, length.out = n_nodos),
      arriba = seq(2, by = 2, length.out = n_nodos)
    )
  }
}

#' Partimos un vector plano en una lista de vectores, uno por periodo.
dividir_en_niveles <- function(v, tamanos) {
  fin <- cumsum(tamanos)
  ini <- fin - tamanos + 1
  
  lapply(seq_along(tamanos), function(i) v[ini[i]:fin[i]])
}

#' Validamos el vector (o lista por periodos) de precios dados por el usuario.
#' Si faltan o sobran valores, se detiene con un mensaje que dice cuántos.
validar_nodos <- function(S_nodos, N, tipo) {
  tamanos <- if (tipo == "recombinante") 1:(N + 1) else 2^(0:N)
  formula <- if (tipo == "recombinante") "(N+1)(N+2)/2" else "2^(N+1) - 1"
  esperado <- as.integer(sum(tamanos))
  
  if (is.list(S_nodos)) {
    if (length(S_nodos) != N + 1L || any(lengths(S_nodos) != tamanos)) {
      stop(sprintf(
        "Si S_nodos es una lista debe tener N+1 = %d elementos (uno por periodo) con longitudes %s.",
        as.integer(N + 1), paste(tamanos, collapse = ", ")
      ))
    }
  }
  
  nodos <- as.numeric(unlist(S_nodos, use.names = FALSE))
  
  if (length(nodos) < esperado) {
    stop(sprintf(
      "Faltan %d precios del subyacente: el árbol %s con N = %d requiere %s = %d valores y recibí %d.",
      esperado - length(nodos), tipo, as.integer(N), formula, esperado, length(nodos)
    ))
  }
  
  if (length(nodos) > esperado) {
    stop(sprintf(
      "Sobran %d precios del subyacente: el árbol %s con N = %d requiere %s = %d valores y recibí %d.",
      length(nodos) - esperado, tipo, as.integer(N), formula, esperado, length(nodos)
    ))
  }
  
  if (anyNA(nodos) || any(!is.finite(nodos)) || any(nodos <= 0)) {
    stop("Todos los precios del subyacente deben ser números finitos y positivos.")
  }
  
  nodos
}


# 1. CONSTRUCCIÓN DEL ÁRBOL DEL SUBYACENTE


#' Construcción del árbol del subyacente (los tres tipos del curso)
#'
#' @param S0 Precio spot inicial (obligatorio en multiplicativos; en recombinante
#'   libre y general se toma de S_nodos[1]).
#' @param T Tiempo total a la maduración en años.
#' @param N Número de pasos.
#' @param r Tasa libre de riesgo (escalar o vector de longitud N). Ver 'convencion_tasa'.
#' @param tipo_arbol "multiplicativo_ud", "multiplicativo_vol", "recombinante" o "general".
#' @param u,d Factores de subida y bajada (multiplicativo_ud).
#' @param sigma Volatilidad anual (multiplicativo_vol).
#' @param mu Drift del log-precio (multiplicativo_vol). Si es NULL se usa
#'   mu = r_equiv - rf - 0.5*sigma^2, con r_equiv = -log(B(0,T))/T.
#' @param S_nodos Precios nodo por nodo (recombinante: (N+1)(N+2)/2; general: 2^(N+1)-1).
#' @param factor_desc Factor de descuento B(i*dt,(i+1)*dt): escalar o vector de longitud N.
#' @param desc_constante NULL / TRUE / FALSE.
#' @param convencion_tasa "continua", "efectiva_anual", "simple_anual" o "por_periodo".
#' @param rf Tasa extranjera o dividendo continuo (anual, continua). Por defecto 0.
#'
#' @return Lista con tipo, subtipo, S0, T, N, dt, df, B0T, r_equiv, rf, u/d/mu/sigma,
#'   S_tree y q_tree (probabilidad neutral de subir en cada nodo, por periodo).
construir_arbol_subyacente <- function(
    S0 = NULL, T, N, r = NULL,
    tipo_arbol = c(
      "multiplicativo_ud",
      "multiplicativo_vol",
      "recombinante",
      "general"
    ),
    u = NULL,
    d = NULL,
    sigma = NULL,
    mu = NULL,
    S_nodos = NULL,
    factor_desc = NULL,
    desc_constante = NULL,
    convencion_tasa = c("continua", "efectiva_anual", "simple_anual", "por_periodo"),
    rf = 0
) {
  tipo_arbol <- match.arg(tipo_arbol)
  convencion_tasa <- match.arg(convencion_tasa)
  
  if (length(N) != 1L || !is.finite(N) || N < 1 || N != floor(N)) {
    stop("N debe ser un entero positivo.")
  }
  
  if (length(T) != 1L || !is.finite(T) || T <= 0) {
    stop("T debe ser positivo.")
  }
  
  if (length(rf) != 1L || !is.finite(rf)) {
    stop("rf debe ser un número finito (usa 0 si no hay dividendo / tasa extranjera).")
  }
  
  dt <- T / N
  
  # Factores de descuento por periodo (vector de longitud N)
  df <- construir_factores_descuento(
    N, dt, r, factor_desc, desc_constante, convencion_tasa
  )
  
  # B(0,T) = producto de los factores de cada periodo
  B0T <- prod(df)
  
  # Tasa continua equivalente (informativa y para el drift de multiplicativo_vol)
  r_equiv <- -log(B0T) / T
  
  tipo <- NULL      # estructura de navegación: "recombinante" o "general"
  S_tree <- NULL
  u_out <- NULL; d_out <- NULL; mu_out <- NULL; sigma_out <- NULL
  
  
  # a) MULTIPLICATIVOS: S_nodo(i, j subidas) = S0 * u^j * d^(i-j)
  
  if (tipo_arbol %in% c("multiplicativo_ud", "multiplicativo_vol")) {
    
    if (is.null(S0) || length(S0) != 1L || !is.finite(S0) || S0 <= 0) {
      stop("Debes especificar S0 > 0 para los árboles multiplicativos.")
    }
    
    if (tipo_arbol == "multiplicativo_ud") {
      if (is.null(u) || is.null(d)) {
        stop("Debe especificar los parámetros 'u' y 'd' para el árbol multiplicativo_ud.")
      }
      
    } else {
      if (is.null(sigma) || length(sigma) != 1L || !is.finite(sigma) || sigma <= 0) {
        stop("Debe especificar 'sigma' (volatilidad anual, positiva) para el árbol multiplicativo_vol.")
      }
      
      # Parametrización neutral al riesgo: mu = r - rf - 0.5*sigma^2
      if (is.null(mu)) {
        mu <- r_equiv - rf - 0.5 * sigma^2
      }
      
      u <- exp(mu * dt + sigma * sqrt(dt))
      d <- exp(mu * dt - sigma * sqrt(dt))
      
      mu_out <- mu
      sigma_out <- sigma
    }
    
    if (length(u) != 1L || length(d) != 1L ||
        !is.finite(u) || !is.finite(d) || d <= 0 || u <= d) {
      stop("Los factores deben cumplir 0 < d < u.")
    }
    
    u_out <- u
    d_out <- d
    tipo <- "recombinante"
    
    # Nivel i: nodos con j = 0..i subidas, de abajo (j = 0) a arriba (j = i)
    S_tree <- lapply(0:N, function(i) {
      j <- 0:i
      S0 * (u^j) * (d^(i - j))
    })
    
    
    # b) RECOMBINANTE LIBRE: el usuario da todos los precios, no hay u ni d
    
  } else if (tipo_arbol == "recombinante") {
    
    tipo <- "recombinante"
    nodos <- validar_nodos(S_nodos, N, tipo)
    S_tree <- dividir_en_niveles(nodos, 1:(N + 1))
    
    if (!is.null(S0) && abs(S0 - nodos[1]) > 1e-12) {
      warning("S0 no coincide con S_nodos[1]; se usa S_nodos[1] como precio inicial.")
    }
    
    S0 <- nodos[1]
    
    
    # c) GENERAL NO RECOMBINANTE: 2^i nodos en el periodo i
    
  } else if (tipo_arbol == "general") {
    
    tipo <- "general"
    
    if (is.null(S_nodos)) {
      stop(sprintf(
        paste0("El árbol general no es multiplicativo (no hay u ni d únicas): ",
               "debes dar los 2^(N+1) - 1 = %d precios en 'S_nodos'."),
        as.integer(2^(N + 1) - 1)
      ))
    }
    
    if (!is.null(u) || !is.null(d) || !is.null(sigma) || !is.null(mu)) {
      warning("En el árbol general se ignoran 'u', 'd', 'sigma' y 'mu'.")
    }
    
    nodos <- validar_nodos(S_nodos, N, tipo)
    S_tree <- dividir_en_niveles(nodos, 2^(0:N))
    
    if (!is.null(S0) && abs(S0 - nodos[1]) > 1e-12) {
      warning("S0 no coincide con S_nodos[1]; se usa S_nodos[1] como precio inicial.")
    }
    
    S0 <- nodos[1]
  }
  
  
  # PROBABILIDAD NEUTRAL AL RIESGO q EN CADA NODO (igual en los 3 tipos)
  #
  #   q = ( S_nodo * exp(-rf*dt) / B - S_abajo ) / ( S_arriba - S_abajo )
  #
  # Con rf = 0 es q = (S/B - S_abajo)/(S_arriba - S_abajo). En el multiplicativo
  # se reduce a q = (exp(-rf*dt)/B - d)/(u - d), igual en todos los nodos del periodo.
  # Ausencia de arbitraje <=> 0 < q < 1 <=> S_abajo < S*exp(-rf*dt)/B < S_arriba.
  
  q_tree <- vector("list", N)
  
  for (i in 0:(N - 1)) {
    S_i <- S_tree[[i + 1]]
    h <- indices_hijos(tipo, length(S_i))
    
    S_down <- S_tree[[i + 2]][h$abajo]
    S_up   <- S_tree[[i + 2]][h$arriba]
    
    if (any(S_up <= S_down)) {
      stop(sprintf(
        "En el periodo %d hay nodos con S_arriba <= S_abajo. Recuerda ordenar cada periodo de abajo hacia arriba.",
        i
      ))
    }
    
    q_i <- (S_i * exp(-rf * dt) / df[i + 1] - S_down) / (S_up - S_down)
    
    malos <- which(!is.finite(q_i) | q_i <= 0 | q_i >= 1)
    
    if (length(malos) > 0L) {
      stop(sprintf(
        paste0(
          "q fuera de (0, 1) en el periodo %d, nodo(s) %s (contados de abajo hacia arriba), q = %s. ",
          "Hay oportunidad de arbitraje: se requiere S_abajo < S*exp(-rf*dt)/B < S_arriba. ",
          "Revisa los precios, el factor de descuento o rf."
        ),
        i, paste(malos, collapse = ", "),
        paste(sprintf("%.4f", q_i[malos]), collapse = ", ")
      ))
    }
    
    q_tree[[i + 1]] <- q_i
  }
  
  list(
    tipo = tipo,
    subtipo = tipo_arbol,
    S0 = S0, T = T, N = N, dt = dt,
    df = df, B0T = B0T, r = r, r_equiv = r_equiv, rf = rf,
    u = u_out, d = d_out, mu = mu_out, sigma = sigma_out,
    S_tree = S_tree,
    q_tree = q_tree
  )
}



# 2. FUNCIÓN DE PAYOFF / VALOR INTRÍNSECO (vanilla y digitales)


#' Payoff de la posición larga: call (S-K)+, put (K-S)+, forward S-K y digitales.
evaluar_payoff <- function(
    S, strike, tipo_derivado, monto_digital = 1
) {
  switch(
    tipo_derivado,
    "call"               = pmax(S - strike, 0),
    "put"                = pmax(strike - S, 0),
    "forward"            = S - strike,
    "digital_cash_call"  = ifelse(S > strike, monto_digital, 0),
    "digital_cash_put"   = ifelse(S < strike, monto_digital, 0),
    "digital_asset_call" = ifelse(S > strike, S, 0),
    "digital_asset_put"  = ifelse(S < strike, S, 0),
    stop("Tipo de derivado no reconocido.")
  )
}



# 3. VALUACIÓN VANILLA E INDUCCIÓN HACIA ATRÁS


#' Valuación del derivado y portafolio de cobertura en cualquiera de los 3 árboles
#'
#' @param arbol Objeto de `construir_arbol_subyacente`.
#' @param strike Precio de ejercicio K.
#' @param tipo_derivado "call", "put", "forward", "digital_cash_call", "digital_cash_put",
#'   "digital_asset_call", "digital_asset_put".
#' @param estilo "europea", "americana" o "bermuda" (también "europeo", "americano").
#' @param pasos_bermuda Vector de periodos i (0..N-1) donde se permite ejercer (bermuda).
#' @param monto_digital Pago fijo de las opciones cash-or-nothing.
#'
#' @return Lista con V0, V_tree, delta_tree (alpha), beta_tree, ejercicio_tree, S_tree,
#'   q_tree, df y el propio 'arbol'.
valuar_derivado <- function(
    arbol,
    strike,
    tipo_derivado = c(
      "call", "put", "forward",
      "digital_cash_call", "digital_cash_put",
      "digital_asset_call", "digital_asset_put"
    ),
    estilo = c("europea", "americana", "bermuda"),
    pasos_bermuda = NULL,
    monto_digital = 1
) {
  tipo_derivado <- match.arg(tipo_derivado)
  estilo <- normalizar_estilo(estilo[1])
  
  if (tipo_derivado == "forward" && estilo != "europea") {
    stop("Para un forward utiliza estilo = 'europea'.")
  }
  
  if (estilo == "bermuda" && length(pasos_bermuda) == 0L) {
    warning("Estilo bermuda sin 'pasos_bermuda': la opción se comporta como europea.")
  }
  
  N      <- arbol$N
  df     <- arbol$df
  S_tree <- arbol$S_tree
  q_tree <- arbol$q_tree
  rf     <- if (is.null(arbol$rf)) 0 else arbol$rf
  
  # Factor de capitalización del subyacente por periodo (rendimiento rf)
  ey <- exp(rf * arbol$dt)
  
  V_tree <- vector("list", N + 1)
  delta_tree <- vector("list", N + 1)
  beta_tree <- vector("list", N + 1)
  ejercicio_tree <- vector("list", N + 1)
  
  # 1. Pago en la maduración T (periodo N)
  n_final <- length(S_tree[[N + 1]])
  
  V_tree[[N + 1]] <- evaluar_payoff(
    S_tree[[N + 1]], strike, tipo_derivado, monto_digital
  )
  delta_tree[[N + 1]] <- rep(NA_real_, n_final)
  beta_tree[[N + 1]] <- rep(NA_real_, n_final)
  ejercicio_tree[[N + 1]] <- rep(FALSE, n_final)
  
  # 2. Inducción hacia atrás, periodo por periodo (vectorizado sobre los nodos)
  for (i in (N - 1):0) {
    S_i <- S_tree[[i + 1]]
    h <- indices_hijos(arbol$tipo, length(S_i))
    
    V_down <- V_tree[[i + 2]][h$abajo]
    V_up   <- V_tree[[i + 2]][h$arriba]
    S_down <- S_tree[[i + 2]][h$abajo]
    S_up   <- S_tree[[i + 2]][h$arriba]
    q_i    <- q_tree[[i + 1]]
    
    # Valor de continuación: esperanza descontada bajo Q
    #   V_n = B(i*dt,(i+1)*dt) * [ q*V_u + (1-q)*V_d ]
    V_cont <- df[i + 1] * (q_i * V_up + (1 - q_i) * V_down)
    
    # Valor intrínseco (ejercer ya)
    V_int <- evaluar_payoff(S_i, strike, tipo_derivado, monto_digital)
    
    # ¿Se puede ejercer en el periodo i?
    permite_ejercicio <- switch(
      estilo,
      "europea"   = FALSE,
      "americana" = TRUE,
      "bermuda"   = (length(pasos_bermuda) > 0L && i %in% pasos_bermuda)
    )
    
    # Algoritmo americano: V = max{ valor de dejar vivir, valor de ejercer }
    if (permite_ejercicio) {
      ejerce <- V_int > V_cont + 1e-9
    } else {
      ejerce <- rep(FALSE, length(S_i))
    }
    
    V_i <- ifelse(ejerce, V_int, V_cont)
    
    # 3. Portafolio de cobertura (replicación) en cada nodo
    #    alpha = (V_u - V_d) / ((S_u - S_d) * e^(rf*dt))   (con rf = 0: (V_u - V_d)/(S_u - S_d))
    #    beta  = V - alpha * S                              (V0 = alpha*S0 + beta)
    alpha <- (V_up - V_down) / ((S_up - S_down) * ey)
    beta  <- V_i - alpha * S_i
    
    # Si el nodo es de ejercicio el contrato termina ahí: no hay portafolio que armar
    alpha[ejerce] <- NA_real_
    beta[ejerce]  <- NA_real_
    
    V_tree[[i + 1]] <- V_i
    delta_tree[[i + 1]] <- alpha
    beta_tree[[i + 1]] <- beta
    ejercicio_tree[[i + 1]] <- ejerce
  }
  
  # Verificación teórica para el forward (modelo-independiente):
  #   valor del contrato f_0 = S_0*e^(-rf*T) - B(0,T)*K ;  precio forward F_0 = S_0*e^(-rf*T) / B(0,T)
  forward_teorico <- NULL
  precio_forward <- NULL
  
  if (tipo_derivado == "forward") {
    forward_teorico <- arbol$S0 * exp(-rf * arbol$T) - arbol$B0T * strike
    precio_forward  <- arbol$S0 * exp(-rf * arbol$T) / arbol$B0T
  }
  
  list(
    estilo = estilo,
    tipo_derivado = tipo_derivado,
    strike = strike,
    V0 = V_tree[[1]][1],
    V_tree = V_tree,
    delta_tree = delta_tree,
    beta_tree = beta_tree,
    ejercicio_tree = ejercicio_tree,
    S_tree = S_tree,
    q_tree = q_tree,
    df = df,
    forward_teorico = forward_teorico,
    precio_forward = precio_forward,
    exotica = NULL,
    arbol = arbol
  )
}



# 3b. VALUACIÓN DE OPCIONES EXÓTICAS (dependientes de la trayectoria)


#' Valuación de exóticas sobre el árbol de TRAYECTORIAS
#'
#' Se enumeran las 2^N trayectorias (bit 1 = sube, bit 0 = baja; el primer paso es
#' el bit más significativo) y se valúa por inducción hacia atrás sobre el árbol no
#' recombinante de trayectorias, con la q del nodo del árbol original:
#'   V_n = B * [ q*V_u + (1-q)*V_d ]
#' Funciona con cualquiera de los 3 tipos de árbol y con descuento variable.
#'
#' @param arbol Objeto de `construir_arbol_subyacente`.
#' @param strike Strike K.
#' @param tipo "call" o "put".
#' @param tipo_exotica Ver normalizar_tipo_exotica().
#' @param barrera Barrera (down/up in/out).
#' @param barrera_down,barrera_up Barreras de las dobles.
#' @param rebate Pago al vencimiento si la opción se desactiva (out) o no se activa (in).
#' @param monto_digital Pago fijo de la digital cash.
#' @param incluir_S0_barrera Si TRUE, S0 cuenta al revisar si se toca la barrera.
#' @param forzar Si TRUE permite N > 18 (2^N trayectorias).
#'
#' @return Lista con la misma forma que `valuar_derivado` (V0, V_tree, ...), más 'exotica'.
#'   El árbol dibujado es el de trayectorias (tipo "general"). Sin portafolio de cobertura.
valuar_exotica <- function(
    arbol,
    strike,
    tipo = c("call", "put"),
    tipo_exotica = "down_and_out",
    barrera = 80,
    barrera_down = 70,
    barrera_up = 130,
    rebate = 0,
    monto_digital = 1,
    incluir_S0_barrera = TRUE,
    forzar = FALSE
) {
  tipo <- match.arg(tolower(tipo[1]), c("call", "put"))
  tipo_exotica <- normalizar_tipo_exotica(tipo_exotica)
  
  N  <- as.integer(arbol$N)
  df <- arbol$df
  
  if (N > 18 && !forzar) {
    stop("N = ", N, " implica 2^N = ", format(2^N, scientific = FALSE),
         " trayectorias. Usa N <= 18 o forzar = TRUE.")
  }
  
  if (tipo_exotica %in% c("doble_out", "doble_in") && barrera_down >= barrera_up) {
    stop("Debe cumplirse barrera_down < barrera_up.")
  }
  
  n_paths <- 2^N
  p <- 0:(n_paths - 1)
  
  # bits[p+1, s] = 1 si en el paso s la trayectoria p sube (paso 1 = bit más significativo)
  bits <- matrix(0L, nrow = n_paths, ncol = N)
  for (s in 1:N) {
    bits[, s] <- bitwAnd(bitwShiftR(as.integer(p), as.integer(N - s)), 1L)
  }
  
  # Precios de cada trayectoria: SP[p+1, i+1] = precio en el periodo i
  SP <- matrix(NA_real_, nrow = n_paths, ncol = N + 1)
  SP[, 1] <- arbol$S0
  
  for (i in 1:N) {
    if (arbol$tipo == "recombinante") {
      ups <- rowSums(bits[, 1:i, drop = FALSE])
      SP[, i + 1] <- arbol$S_tree[[i + 1]][ups + 1]
    } else {
      idx <- p %/% 2^(N - i) + 1          # posición del nodo en el nivel i del árbol general
      SP[, i + 1] <- arbol$S_tree[[i + 1]][idx]
    }
  }
  
  # Resúmenes de cada trayectoria
  ST <- SP[, N + 1]
  M_mon <- if (incluir_S0_barrera) SP else SP[, -1, drop = FALSE]
  min_mon <- apply(M_mon, 1, min)
  max_mon <- apply(M_mon, 1, max)
  min_all <- apply(SP, 1, min)
  max_all <- apply(SP, 1, max)
  
  base <- if (tipo == "call") pmax(ST - strike, 0) else pmax(strike - ST, 0)
  
  payoff <- switch(
    tipo_exotica,
    "down_and_out" = ifelse(min_mon <= barrera, rebate, base),
    "down_and_in"  = ifelse(min_mon <= barrera, base, rebate),
    "up_and_out"   = ifelse(max_mon >= barrera, rebate, base),
    "up_and_in"    = ifelse(max_mon >= barrera, base, rebate),
    "doble_out"    = ifelse(min_mon <= barrera_down | max_mon >= barrera_up, rebate, base),
    "doble_in"     = ifelse(min_mon <= barrera_down | max_mon >= barrera_up, base, rebate),
    "digital_cash" = if (tipo == "call") ifelse(ST > strike, monto_digital, 0)
    else ifelse(ST < strike, monto_digital, 0),
    "digital_asset" = if (tipo == "call") ifelse(ST > strike, ST, 0)
    else ifelse(ST < strike, ST, 0),
    # Asiática aritmética: promedio de S_1, ..., S_N
    "asiatica"     = {
      prom <- rowMeans(SP[, -1, drop = FALSE])
      if (tipo == "call") pmax(prom - strike, 0) else pmax(strike - prom, 0)
    },
    # Lookback de strike fijo: call (Smax - K)+, put (K - Smin)+
    "lookback_fijo" = if (tipo == "call") pmax(max_all - strike, 0)
    else pmax(strike - min_all, 0),
    # Lookback de strike flotante: call S_T - Smin, put Smax - S_T
    "lookback_flotante" = if (tipo == "call") ST - min_all else max_all - ST
  )
  
  # Advertencia si la barrera ya está tocada en t = 0
  if (tipo_exotica %in% c("down_and_out", "down_and_in") && arbol$S0 <= barrera) {
    warning("S0 <= barrera: la barrera down ya está tocada en t = 0.")
  }
  if (tipo_exotica %in% c("up_and_out", "up_and_in") && arbol$S0 >= barrera) {
    warning("S0 >= barrera: la barrera up ya está tocada en t = 0.")
  }
  
  # Árbol de trayectorias: nivel i tiene 2^i nodos; el nodo m (0-based) tiene hijos
  # 2m (abajo) y 2m+1 (arriba) en el nivel siguiente (posiciones 1-based 2m+1 y 2m+2).
  S_pt <- vector("list", N + 1)
  V_pt <- vector("list", N + 1)
  q_pt <- vector("list", N)
  V_pt[[N + 1]] <- payoff
  
  for (i in 0:N) {
    S_pt[[i + 1]] <- SP[(0:(2^i - 1)) * 2^(N - i) + 1, i + 1]
  }
  
  for (i in (N - 1):0) {
    m <- 0:(2^i - 1)
    
    if (arbol$tipo == "recombinante") {
      if (i == 0) {
        ups_i <- 0
      } else {
        ups_i <- rowSums(bits[m * 2^(N - i) + 1, 1:i, drop = FALSE])
      }
      q_i <- arbol$q_tree[[i + 1]][ups_i + 1]
    } else {
      q_i <- arbol$q_tree[[i + 1]][m + 1]
    }
    
    V_down <- V_pt[[i + 2]][2 * m + 1]
    V_up   <- V_pt[[i + 2]][2 * m + 2]
    
    V_pt[[i + 1]] <- df[i + 1] * (q_i * V_up + (1 - q_i) * V_down)
    q_pt[[i + 1]] <- q_i
  }
  
  # Árbol "de dibujo": general (trayectorias) conservando los datos del original
  arbol_pt <- arbol
  arbol_pt$arbol_original <- arbol
  arbol_pt$tipo <- "general"
  arbol_pt$S_tree <- S_pt
  arbol_pt$q_tree <- q_pt
  
  vacio <- function(lst, valor) lapply(lst, function(v) rep(valor, length(v)))
  
  list(
    estilo = "europea",
    tipo_derivado = paste(tipo_exotica, tipo),
    strike = strike,
    V0 = V_pt[[1]][1],
    V_tree = V_pt,
    delta_tree = vacio(V_pt, NA_real_),
    beta_tree = vacio(V_pt, NA_real_),
    ejercicio_tree = vacio(V_pt, FALSE),
    S_tree = S_pt,
    q_tree = q_pt,
    df = df,
    forward_teorico = NULL,
    precio_forward = NULL,
    exotica = list(
      tipo = tipo, tipo_exotica = tipo_exotica,
      barrera = barrera, barrera_down = barrera_down, barrera_up = barrera_up,
      rebate = rebate, monto_digital = monto_digital,
      incluir_S0_barrera = incluir_S0_barrera
    ),
    arbol = arbol_pt
  )
}


# 4. IMPRESIÓN FORMATEADA Y UTILIDADES DE VISUALIZACIÓN


#' Convierte una lista por periodos de un árbol RECOMBINANTE en matriz.
#' Fila i+1 = periodo i; columna j+1 = nodos con j subidas (de abajo hacia arriba).
#' Ejemplo: arbol_a_matriz(res$V_tree)   o   arbol_a_matriz(res$arbol$S_tree)
arbol_a_matriz <- function(lista_niveles) {
  N <- length(lista_niveles) - 1
  M <- matrix(NA, nrow = N + 1, ncol = N + 1)
  
  for (i in 0:N) {
    if (length(lista_niveles[[i + 1]]) != i + 1) {
      stop("arbol_a_matriz solo aplica a árboles recombinantes.")
    }
    
    M[i + 1, 1:(i + 1)] <- lista_niveles[[i + 1]]
  }
  
  rownames(M) <- paste0("t=", 0:N)
  colnames(M) <- paste0("j=", 0:N)
  M
}

#' Resumen en consola de la valuación (vanilla o exótica)
imprimir_resumen_derivado <- function(res) {
  arbol <- res$arbol
  df <- arbol$df
  fmt <- function(x) paste(sprintf("%.6f", x), collapse = ", ")
  es_exo <- !is.null(res$exotica)
  
  etiqueta_arbol <- switch(
    arbol$subtipo,
    "multiplicativo_ud"  = "Multiplicativo (u, d)",
    "multiplicativo_vol" = "Multiplicativo (sigma, mu)",
    "recombinante"       = "Recombinante libre (precios dados)",
    "general"            = "General no recombinante (precios dados)"
  )
  
  cat("\n======================================================================\n")
  cat("                RESUMEN DE VALUACIÓN DE DERIVADOS                      \n")
  cat("======================================================================\n")
  cat(sprintf("Tipo de Derivado : %s\n", toupper(res$tipo_derivado)))
  cat(sprintf("Estilo           : %s\n", toupper(res$estilo)))
  cat(sprintf("Precio Strike (K): %.4f\n", res$strike))
  
  if (es_exo) {
    ex <- res$exotica
    
    if (ex$tipo_exotica %in% c("down_and_out", "down_and_in", "up_and_out", "up_and_in")) {
      cat(sprintf("Barrera (B) = %.4f | Rebate (R) = %.4f\n", ex$barrera, ex$rebate))
    } else if (ex$tipo_exotica %in% c("doble_out", "doble_in")) {
      cat(sprintf("Barreras: down = %.4f | up = %.4f | Rebate (R) = %.4f\n",
                  ex$barrera_down, ex$barrera_up, ex$rebate))
    } else if (ex$tipo_exotica == "digital_cash") {
      cat(sprintf("Monto digital M = %.4f\n", ex$monto_digital))
    }
  }
  
  cat(sprintf("Tipo de árbol    : %s\n", etiqueta_arbol))
  cat(sprintf(
    "S0 = %.4f | T = %.4f | N = %d | dt = %.6f\n",
    arbol$S0, arbol$T, as.integer(arbol$N), arbol$dt
  ))
  
  if (!is.null(arbol$rf) && arbol$rf != 0) {
    cat(sprintf("Tasa extranjera / dividendo rf   : %.6f\n", arbol$rf))
  }
  
  # Factor de descuento
  if (all(abs(df - df[1]) < 1e-12)) {
    cat(sprintf("Factor de descuento por periodo B : %.6f (constante)\n", df[1]))
  } else {
    cat(sprintf("Factores de descuento B(i,i+1)    : %s (NO constante)\n", fmt(df)))
  }
  
  cat(sprintf("B(0,T) = producto de los B        : %.6f\n", arbol$B0T))
  
  # Probabilidad neutral q
  if (startsWith(arbol$subtipo, "multiplicativo")) {
    cat(sprintf("Factores u = %.6f | d = %.6f\n", arbol$u, arbol$d))
    q_per <- vapply(res$q_tree, function(v) v[1], numeric(1))
    
    if (all(abs(q_per - q_per[1]) < 1e-12)) {
      cat(sprintf("Probabilidad neutra q (constante) : %.6f\n", q_per[1]))
    } else {
      cat(sprintf("Probabilidad neutra q por periodo : %s\n", fmt(q_per)))
    }
    
  } else {
    q_todas <- unlist(res$q_tree)
    cat(sprintf(
      "Probabilidad neutra q: %.6f en la raíz | rango en el árbol [%.6f, %.6f]\n",
      res$q_tree[[1]][1], min(q_todas), max(q_todas)
    ))
  }
  
  cat("----------------------------------------------------------------------\n")
  cat(sprintf("PRECIO JUSTO EN t=0 (V0)  : %.6f\n", res$V0))
  
  if (!es_exo) {
    cat(sprintf(
      "Cobertura Inicial Alpha (alpha0) : %.6f unidades de subyacente\n",
      res$delta_tree[[1]][1]
    ))
    
    cat(sprintf(
      "Cobertura Inicial Beta  (beta0)  : %.6f en efectivo / bono\n",
      res$beta_tree[[1]][1]
    ))
  } else {
    cat("(Exótica: se valúa sobre el árbol de trayectorias; sin portafolio de cobertura.)\n")
  }
  
  if (!is.null(res$forward_teorico)) {
    cat("----------------------------------------------------------------------\n")
    cat(sprintf(
      "Forward - valor teórico S0*e^(-rf*T) - B(0,T)*K : %.6f (debe coincidir con V0)\n",
      res$forward_teorico
    ))
    cat(sprintf(
      "Forward - precio forward F0 = S0*e^(-rf*T)/B(0,T): %.6f\n",
      res$precio_forward
    ))
  }
  
  cat("======================================================================\n\n")
}



# 5. GRÁFICA DEL ÁRBOL (recombinante, general o de trayectorias)


#' Dibuja el árbol con S, V, alpha y beta en cada nodo (q se ve en el resumen).
#' Para exóticas se dibuja el árbol de trayectorias con S y V.
#'
#' El tamaño de la letra se calcula según el tamaño REAL del dispositivo gráfico.
#' Si el panel es pequeño agrándalo ANTES de graficar, o usa 'archivo' para guardar un PNG.
#'
#' @param res Resultado de `valuar_derivado`, `valuar_exotica` o `calculadora_derivados`.
#' @param forzar Si TRUE dibuja un árbol general aunque N > 5 (muy poco legible).
#' @param cex_nodos Tamaño de letra de los nodos (NULL = automático).
#' @param archivo Ruta de un .png donde guardar la gráfica (NULL = pantalla).
#' @param ancho,alto Tamaño en píxeles del PNG (NULL = se calcula según el árbol).
graficar_arbol <- function(res, forzar = FALSE, cex_nodos = NULL,
                           archivo = NULL, ancho = NULL, alto = NULL) {
  arbol <- res$arbol
  N <- arbol$N
  tipo <- arbol$tipo
  S_tree <- res$S_tree
  V_tree <- res$V_tree
  delta_tree <- res$delta_tree
  beta_tree <- res$beta_tree
  ejercicio_tree <- res$ejercicio_tree
  df <- arbol$df
  es_exo <- !is.null(res$exotica)
  proyeccion_exotica <- FALSE
  
  # En árboles multiplicativos/recombinantes hay i+1 precios distintos
  # en el periodo i y N+1 nodos terminales. Una exótica puede tener
  # 2^i ESTADOS de trayectoria, aunque el subyacente recombine.
  # Solo para DIBUJAR: agregamos los valores de la exótica mediante
  # promedios condicionales ponderados por probabilidades neutrales.
  # El precio V0 original NO se modifica ni se aproxima.
  if (es_exo && !is.null(arbol$arbol_original) &&
      arbol$arbol_original$tipo == "recombinante") {
    original <- arbol$arbol_original
    prob <- vector("list", N + 1L)
    prob[[1L]] <- 1
    for (i in seq_len(N)) {
      q_i <- res$q_tree[[i]]
      prob[[i + 1L]] <- as.vector(rbind(prob[[i]] * (1 - q_i),
                                        prob[[i]] * q_i))
    }
    V_compacto <- vector("list", N + 1L)
    for (i in 0:N) {
      idx <- 0:(2^i - 1)
      if (i == 0L) {
        subidas <- 0L
      } else {
        subidas <- vapply(idx, function(k) {
          sum(as.integer(intToBits(as.integer(k)))[seq_len(i)])
        }, integer(1))
      }
      # Los nodos están ordenados según los bits de la trayectoria.
      # El número de subidas identifica el nodo recombinante.
      V_compacto[[i + 1L]] <- vapply(0:i, function(j) {
        sel <- which(subidas == j)
        w <- prob[[i + 1L]][sel]
        if (sum(w) == 0) return(mean(res$V_tree[[i + 1L]][sel]))
        sum(w * res$V_tree[[i + 1L]][sel]) / sum(w)
      }, numeric(1))
    }
    arbol <- original
    tipo <- "recombinante"
    S_tree <- original$S_tree
    V_tree <- V_compacto
    delta_tree <- lapply(S_tree, function(x) rep(NA_real_, length(x)))
    beta_tree <- delta_tree
    ejercicio_tree <- lapply(S_tree, function(x) rep(FALSE, length(x)))
    proyeccion_exotica <- TRUE
  }
  
  if (tipo == "general" && N > 5 && !forzar) {
    return(invisible(NULL))
  }
  
  # --- Coordenadas verticales de los nodos (separación 1 entre nodos finales) ---
  y_tree <- vector("list", N + 1)
  
  if (tipo == "recombinante") {
    for (i in 0:N) {
      y_tree[[i + 1]] <- (0:i) - i / 2
    }
    
  } else {
    n_hojas <- 2^N
    y_tree[[N + 1]] <- seq_len(n_hojas) - (n_hojas + 1) / 2
    
    # Cada padre se coloca en el punto medio entre sus dos hijos
    for (i in (N - 1):0) {
      y_hijos <- y_tree[[i + 2]]
      n_i <- 2^i
      y_tree[[i + 1]] <- (y_hijos[seq(1, by = 2, length.out = n_i)] +
                            y_hijos[seq(2, by = 2, length.out = n_i)]) / 2
    }
  }
  
  y_max <- max(unlist(y_tree))
  y_min <- min(unlist(y_tree))
  
  # --- Textos de cada nodo ---
  txt_tree <- vector("list", N + 1)
  
  for (i in 0:N) {
    if (i < N && !es_exo) {
      txt_tree[[i + 1]] <- sprintf(
        "S:%.2f\nV:%.2f\n\u03b1:%.2f\n\u03b2:%.2f",
        S_tree[[i + 1]], V_tree[[i + 1]],
        delta_tree[[i + 1]], beta_tree[[i + 1]]
      )
    } else {
      txt_tree[[i + 1]] <- sprintf(
        "S:%.2f\nV:%.2f", S_tree[[i + 1]], V_tree[[i + 1]]
      )
    }
  }
  
  #  Dispositivo gráfico: pantalla o PNG con tamaño propio 
  if (!is.null(archivo)) {
    n_fin <- length(S_tree[[N + 1]])
    if (is.null(ancho)) ancho <- max(1800, 360 * (N + 1))
    if (is.null(alto))  alto  <- max(1100, 130 * n_fin + 400)
    png(archivo, width = ancho, height = alto, res = 150)
  }
  
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  
  if (!is.null(archivo)) {
    on.exit(dev.off(), add = TRUE)
  }
  
  par(mar = c(7, 3, 4, 2), xpd = NA)
  
  etiqueta_arbol <- switch(
    arbol$subtipo,
    "multiplicativo_ud"  = "Multiplicativo (u, d)",
    "multiplicativo_vol" = "Multiplicativo (\u03c3, \u03bc)",
    "recombinante"       = "Recombinante libre",
    "general"            = "General no recombinante"
  )
  
  if (es_exo) etiqueta_arbol <- paste(etiqueta_arbol,
                                      if (proyeccion_exotica) "- valores condicionales por nodo" else "- trayectorias")
  
  plot(
    NULL,
    xlim = c(-0.6, N + 0.6),
    ylim = c(y_min - 1, y_max + 1),
    xlab = "",
    ylab = "",
    main = sprintf(
      "\u00c1rbol %s: %s %s (V0 = %.4f)",
      etiqueta_arbol,
      toupper(res$tipo_derivado),
      toupper(res$estilo),
      res$V0
    ),
    xaxt = "n",
    yaxt = "n",
    bty = "n"
  )
  
  # Eje x: periodo y factor de descuento B del periodo t -> t+1
  etiquetas_x <- c(
    sprintf("t=%d\nB=%.4f", 0:(N - 1), df),
    sprintf("t=%d", N)
  )
  
  axis(1, at = 0:N, labels = etiquetas_x, cex.axis = 0.85)
  title(xlab = "Periodo (B = factor de descuento del periodo t -> t+1)", line = 4.2)
  
  mtext(
    if (es_exo) "S: subyacente | V: valor de la exótica"
    else "S: subyacente | V: valor del derivado | \u03b1: unidades de subyacente | \u03b2: efectivo",
    side = 1, line = 5.6, cex = 0.7
  )
  
  #  Tamaño de cajas y de letra, calculado POR NIVEL 
  esp_nivel <- vapply(y_tree, function(y) {
    if (length(y) > 1L) min(diff(sort(y))) else 2
  }, numeric(1))
  esp_nivel <- pmin(esp_nivel, 1.6)
  
  box_w <- 0.82
  box_h_nivel <- 0.86 * esp_nivel
  n_lin <- c(rep(if (es_exo) 2 else 4, N), 2)   # internos: S,V(,α,β); hojas: S,V
  
  lineh <- strheight("Mg", units = "user") * 1.55       # alto de una línea a cex = 1
  w_max <- max(strwidth(unlist(strsplit(unlist(txt_tree), "\n")), units = "user"))
  
  cex_h <- min((box_h_nivel * 0.95) / (n_lin * lineh))
  cex_w <- (box_w * 0.95) / w_max
  
  if (is.null(cex_nodos)) {
    cex_ajustado <- min(0.9, cex_h, cex_w)
    cex_txt <- max(0.25, cex_ajustado)      # ajustar sin avisos
    
    
  } else {
    cex_txt <- cex_nodos
  }
  
  etiquetar_ejercicio <- max(lengths(S_tree)) <= 8
  
  #  Ramas 
  for (i in 0:(N - 1)) {
    h <- indices_hijos(tipo, length(S_tree[[i + 1]]))
    
    segments(i, y_tree[[i + 1]], i + 1, y_tree[[i + 2]][h$abajo],  col = "gray60", lwd = 1.3)
    segments(i, y_tree[[i + 1]], i + 1, y_tree[[i + 2]][h$arriba], col = "gray60", lwd = 1.3)
  }
  
  #  Nodos 
  for (i in 0:N) {
    bh <- box_h_nivel[i + 1]
    
    for (k in seq_along(S_tree[[i + 1]])) {
      x <- i
      y <- y_tree[[i + 1]][k]
      ejerce <- isTRUE(ejercicio_tree[[i + 1]][k])
      
      col_bg     <- if (ejerce) "#FFD2D2" else "#EAF2F8"
      col_border <- if (ejerce) "#D98880" else "#5499C7"
      
      rect(
        x - box_w / 2, y - bh / 2,
        x + box_w / 2, y + bh / 2,
        col = col_bg, border = col_border
      )
      
      text(
        x, y,
        labels = txt_tree[[i + 1]][k],
        cex = cex_txt,
        font = if (ejerce) 2 else 1
      )
      
      if (ejerce && etiquetar_ejercicio) {
        text(
          x, y + bh / 2 + 0.18,
          labels = "\u00a1EJERCER!",
          col = "red3",
          cex = max(cex_txt, 0.5),
          font = 2
        )
      }
    }
  }
  
  legend(
    "topleft",
    legend = c("Nodo Est\u00e1ndar", "Ejercicio Anticipado \u00d3ptimo"),
    fill = c("#EAF2F8", "#FFD2D2"),
    border = c("#5499C7", "#D98880"),
    bty = "n",
    cex = 0.8
  )
  
  invisible(cex_txt)
}


# 6. FUNCIÓN PRINCIPAL: CONSTRUYE EL ÁRBOL, VALÚA, IMPRIME Y GRAFICA

#' Calculadora de derivados y portafolios de cobertura (todo en un paso)
#'
#' Si no se indica 'tipo_arbol' se infiere: con S_nodos por su longitud
#' ((N+1)(N+2)/2 -> recombinante, 2^(N+1)-1 -> general); con u y d -> multiplicativo_ud;
#' con sigma -> multiplicativo_vol.
#' Por compatibilidad: si no se da S0 ni S_nodos se usa S0 = 100, y si no se da ni
#' 'r' ni 'factor_desc' se usa r = 0.05 (continua).
#'
#' @inheritParams construir_arbol_subyacente
#' @param K Strike.
#' @param tipo "call", "put", "forward" o digital (ver valuar_derivado). Si es_exotica = TRUE,
#'   solo "call" o "put".
#' @param estilo "europeo", "americano" o "bermuda" (las exóticas solo europeo).
#' @param es_exotica Si TRUE valúa la exótica indicada en 'tipo_exotica'.
#' @param tipo_exotica Ver normalizar_tipo_exotica().
#' @param barrera,barrera_down,barrera_up,rebate Parámetros de las exóticas con barrera.
#' @param incluir_S0_barrera Si S0 cuenta al revisar si se toca la barrera.
#' @param graficar Si TRUE dibuja el árbol.
#' @param archivo Ruta de un .png para guardar la gráfica (NULL = en pantalla).
#'
#' @return (invisible) El resultado de `valuar_derivado` o `valuar_exotica`.
calculadora_derivados <- function(
    S0 = NULL,
    K = 100,
    T = 1,
    N = 3,
    r = NULL,
    rf = 0,
    u = NULL,
    d = NULL,
    sigma = NULL,
    mu = NULL,
    S_nodos = NULL,
    factor_desc = NULL,
    desc_constante = NULL,
    convencion_tasa = c("continua", "efectiva_anual", "simple_anual", "por_periodo"),
    tipo_arbol = NULL,
    tipo = c(
      "call", "put", "forward",
      "digital_cash_call", "digital_cash_put",
      "digital_asset_call", "digital_asset_put"
    ),
    estilo = c("europeo", "americano", "bermuda"),
    pasos_bermuda = NULL,
    monto_digital = 1,
    es_exotica = FALSE,
    tipo_exotica = "down_and_out",
    barrera = 80,
    barrera_down = 70,
    barrera_up = 130,
    rebate = 0,
    incluir_S0_barrera = TRUE,
    graficar = TRUE,
    archivo = NULL
) {
  tipo <- match.arg(tolower(tipo[1]), c(
    "call", "put", "forward",
    "digital_cash_call", "digital_cash_put",
    "digital_asset_call", "digital_asset_put"
  ))
  estilo <- normalizar_estilo(estilo[1])
  convencion_tasa <- match.arg(convencion_tasa)
  
  if (length(N) != 1L || !is.finite(N) || N < 1 || N != floor(N)) {
    stop("N debe ser un entero positivo.")
  }
  
  if (es_exotica) {
    if (estilo != "europea") {
      stop("Para opciones exóticas usa estilo = 'europeo' (dependen de la trayectoria).")
    }
    
    if (!(tipo %in% c("call", "put"))) {
      stop("Para opciones exóticas usa tipo = 'call' o 'put'.")
    }
  }
  
  # Valores por defecto de compatibilidad con la versión anterior
  if (is.null(S0) && is.null(S_nodos)) S0 <- 100
  if (is.null(r) && is.null(factor_desc)) r <- 0.05
  
  # Inferir el tipo de árbol si no se indicó
  if (is.null(tipo_arbol)) {
    if (!is.null(S_nodos)) {
      n_recib <- length(unlist(S_nodos))
      n_rec <- (N + 1) * (N + 2) / 2
      n_gen <- 2^(N + 1) - 1
      
      if (n_recib == n_rec) {
        tipo_arbol <- "recombinante"
      } else if (n_recib == n_gen) {
        tipo_arbol <- "general"
      } else {
        stop(sprintf(
          paste0(
            "Recibí %d precios del subyacente, pero con N = %d el árbol recombinante requiere %d ",
            "(diferencia: %+d) y el general requiere %d (diferencia: %+d). ",
            "Corrige el número de valores o indica 'tipo_arbol'."
          ),
          n_recib, as.integer(N),
          as.integer(n_rec), as.integer(n_recib - n_rec),
          as.integer(n_gen), as.integer(n_recib - n_gen)
        ))
      }
      
    } else if (!is.null(u) && !is.null(d)) {
      tipo_arbol <- "multiplicativo_ud"
      
    } else if (!is.null(sigma)) {
      tipo_arbol <- "multiplicativo_vol"
      
    } else {
      stop("No pude inferir el tipo de árbol: da 'u' y 'd', 'sigma', o 'S_nodos' (o indica 'tipo_arbol').")
    }
  }
  
  arbol <- construir_arbol_subyacente(
    S0 = S0, T = T, N = N, r = r,
    tipo_arbol = tipo_arbol,
    u = u, d = d, sigma = sigma, mu = mu,
    S_nodos = S_nodos,
    factor_desc = factor_desc,
    desc_constante = desc_constante,
    convencion_tasa = convencion_tasa,
    rf = rf
  )
  
  if (es_exotica) {
    res <- valuar_exotica(
      arbol,
      strike = K,
      tipo = tipo,
      tipo_exotica = tipo_exotica,
      barrera = barrera,
      barrera_down = barrera_down,
      barrera_up = barrera_up,
      rebate = rebate,
      monto_digital = monto_digital,
      incluir_S0_barrera = incluir_S0_barrera
    )
    
  } else {
    res <- valuar_derivado(
      arbol,
      strike = K,
      tipo_derivado = tipo,
      estilo = estilo,
      pasos_bermuda = pasos_bermuda,
      monto_digital = monto_digital
    )
  }
  
  imprimir_resumen_derivado(res)
  
  if (graficar) {
    graficar_arbol(res, archivo = archivo)
  }
  
  invisible(res)
}



# 7. MODELO BLACK-SCHOLES Y CONVERGENCIA DEL ÁRBOL BINOMIAL (CRR)
# Comparación para opciones europeas Call y Put, con dividendo continuo rf (0 = sin).


#' Precio teórico de una opción europea mediante Black-Scholes (con rendimiento rf)
black_scholes <- function(
    S0, K, T, r, sigma,
    tipo = c("call", "put"),
    rf = 0
) {
  tipo <- match.arg(tolower(tipo[1]), c("call", "put"))
  
  parametros <- c(S0 = S0, K = K, T = T, r = r, sigma = sigma, rf = rf)
  
  if (length(parametros) != 6L || any(!is.finite(parametros))) {
    stop("Todos los parametros deben ser escalares y finitos.")
  }
  
  if (S0 <= 0 || K <= 0 || T <= 0 || sigma <= 0) {
    stop("S0, K, T y sigma deben ser positivos.")
  }
  
  d1 <- (log(S0 / K) + (r - rf + sigma^2 / 2) * T) / (sigma * sqrt(T))
  d2 <- d1 - sigma * sqrt(T)
  
  if (tipo == "call") {
    precio <- S0 * exp(-rf * T) * pnorm(d1) - K * exp(-r * T) * pnorm(d2)
  } else {
    precio <- K * exp(-r * T) * pnorm(-d2) - S0 * exp(-rf * T) * pnorm(-d1)
  }
  
  list(
    tipo = tipo,
    d1 = d1,
    d2 = d2,
    precio = as.numeric(precio)
  )
}

#' Compara el precio binomial CRR con el precio Black-Scholes
#'
#' Árbol CRR: u = exp(sigma*sqrt(dt)), d = 1/u. Reutiliza construir_arbol_subyacente()
#' y valuar_derivado().
convergencia_black_scholes <- function(
    S0,
    K,
    T,
    r,
    sigma,
    tipo = c("call", "put"),
    valores_N = c(1, 2, 5, 10, 20, 50, 100, 200, 500, 1000),
    rf = 0,
    graficar = TRUE
) {
  tipo <- match.arg(tolower(tipo[1]), c("call", "put"))
  
  parametros <- c(S0 = S0, K = K, T = T, r = r, sigma = sigma, rf = rf)
  
  if (length(parametros) != 6L || any(!is.finite(parametros))) {
    stop("S0, K, T, r, sigma y rf deben ser escalares y finitos.")
  }
  
  if (S0 <= 0 || K <= 0 || T <= 0 || sigma <= 0) {
    stop("S0, K, T y sigma deben ser positivos.")
  }
  
  if (length(valores_N) == 0L ||
      any(!is.finite(valores_N)) ||
      any(valores_N < 1) ||
      any(valores_N != floor(valores_N))) {
    stop("valores_N debe contener enteros positivos.")
  }
  
  valores_N <- sort(unique(as.integer(valores_N)))
  
  # Precio de referencia mediante Black-Scholes
  resultado_bs <- black_scholes(
    S0 = S0, K = K, T = T, r = r,
    sigma = sigma, tipo = tipo, rf = rf
  )
  
  precio_bs <- resultado_bs$precio
  
  resultados <- data.frame(
    N = valores_N,
    Precio_Binomial = NA_real_,
    Precio_Black_Scholes = rep(precio_bs, length(valores_N)),
    Error_Absoluto = NA_real_,
    Error_Relativo_Porcentual = NA_real_
  )
  
  for (i in seq_along(valores_N)) {
    N_actual <- valores_N[i]
    dt <- T / N_actual
    
    # Parámetros Cox-Ross-Rubinstein (CRR)
    u <- exp(sigma * sqrt(dt))
    d <- exp(-sigma * sqrt(dt))
    
    arbol <- construir_arbol_subyacente(
      S0 = S0,
      T = T,
      N = N_actual,
      r = r,
      tipo_arbol = "multiplicativo_ud",
      u = u,
      d = d,
      rf = rf
    )
    
    resultado_binomial <- valuar_derivado(
      arbol = arbol,
      strike = K,
      tipo_derivado = tipo,
      estilo = "europea"
    )
    
    resultados$Precio_Binomial[i] <- resultado_binomial$V0
    resultados$Error_Absoluto[i] <- abs(resultado_binomial$V0 - precio_bs)
    
    if (abs(precio_bs) > .Machine$double.eps) {
      resultados$Error_Relativo_Porcentual[i] <-
        100 * resultados$Error_Absoluto[i] / abs(precio_bs)
    } else {
      resultados$Error_Relativo_Porcentual[i] <- NA_real_
    }
  }
  
  cat("\n=================================================================\n")
  cat("       CONVERGENCIA DEL MODELO BINOMIAL HACIA BLACK-SCHOLES\n")
  cat("=================================================================\n")
  cat(sprintf("Tipo de opcion                 : %s\n", toupper(tipo)))
  cat(sprintf("Precio Black-Scholes            : %.10f\n", precio_bs))
  cat(sprintf("d1                              : %.10f\n", resultado_bs$d1))
  cat(sprintf("d2                              : %.10f\n", resultado_bs$d2))
  cat("-----------------------------------------------------------------\n")
  print(
    transform(
      resultados,
      Precio_Binomial = round(Precio_Binomial, 8),
      Precio_Black_Scholes = round(Precio_Black_Scholes, 8),
      Error_Absoluto = round(Error_Absoluto, 8),
      Error_Relativo_Porcentual = round(Error_Relativo_Porcentual, 6)
    ),
    row.names = FALSE
  )
  cat("=================================================================\n")
  
  # Gráfica: precio binomial y línea horizontal Black-Scholes (eje X logarítmico)
  if (graficar) {
    plot(
      resultados$N,
      resultados$Precio_Binomial,
      type = "b",
      pch = 19,
      lwd = 2,
      log = "x",
      xlab = "Numero de pasos del arbol (N, escala log)",
      ylab = "Precio de la opcion",
      main = paste("Convergencia binomial hacia Black-Scholes -", toupper(tipo))
    )
    
    abline(h = precio_bs, lty = 2, lwd = 2, col = "red")
    
    legend(
      "topright",
      legend = c("Precio binomial CRR", "Precio Black-Scholes"),
      col = c("black", "red"),
      lty = c(1, 2),
      pch = c(19, NA),
      lwd = 2,
      bty = "n"
    )
  }
  
  invisible(list(
    tipo = tipo,
    precio_black_scholes = precio_bs,
    d1 = resultado_bs$d1,
    d2 = resultado_bs$d2,
    tabla_convergencia = resultados
  ))
}



# 8. MENÚS INTERACTIVOS POR CONSOLA


calculadora_interactiva <- function() {
  leer_num <- function(texto, defecto) {
    x <- suppressWarnings(as.numeric(readline(prompt = texto)))
    if (length(x) != 1L || is.na(x)) defecto else x
  }
  
  leer_opcion <- function(texto, validas, defecto) {
    x <- suppressWarnings(as.integer(readline(prompt = texto)))
    if (length(x) != 1L || is.na(x) || !(x %in% validas)) defecto else x
  }
  
  leer_vector <- function(texto) {
    crudo <- readline(prompt = texto)
    v <- suppressWarnings(as.numeric(strsplit(trimws(crudo), "[, ]+")[[1]]))
    
    if (length(v) == 0L || anyNA(v)) {
      stop("Entrada inválida: ingresa números separados por comas o espacios.")
    }
    
    v
  }
  
  cat("\n=========================================================\n")
  cat("     CALCULADORA INTERACTIVA DE DERIVADOS Y COBERTURA    \n")
  cat("=========================================================\n\n")
  
  # --- Derivado y estilo ---
  cat("¿Vanilla o exótica?\n 1: Vanilla (call, put, forward)\n 2: Exótica\n")
  opc_x <- leer_opcion("Opción (1-2) [Default: 1]: ", 1:2, 1)
  es_exotica <- (opc_x == 2)
  
  tipo_exotica <- "down_and_out"
  barrera <- 80; barrera_down <- 70; barrera_up <- 130; rebate <- 0; monto_digital <- 1
  pasos_bermuda <- NULL
  
  if (!es_exotica) {
    cat("\nSelecciona el tipo de derivado:\n 1: Call\n 2: Put\n 3: Forward\n")
    opc_t <- leer_opcion("Opción (1-3) [Default: 2 (Put)]: ", 1:3, 2)
    tipo <- c("call", "put", "forward")[opc_t]
    
    cat("\nSelecciona el estilo de ejercicio:\n 1: Europeo\n 2: Americano\n 3: Bermuda\n")
    opc_e <- leer_opcion("Opción (1-3) [Default: 2 (Americano)]: ", 1:3, 2)
    estilo <- c("europeo", "americano", "bermuda")[opc_e]
    
    if (tipo == "forward") estilo <- "europeo"
    
    if (estilo == "bermuda") {
      pasos_bermuda <- as.integer(leer_vector(
        "Pasos de tiempo permitidos para ejercer (ej. 1, 2): "
      ))
    }
    
  } else {
    estilo <- "europeo"
    
    cat("\nBase de la exótica:\n 1: Call\n 2: Put\n")
    opc_t <- leer_opcion("Opción (1-2) [Default: 1 (Call)]: ", 1:2, 1)
    tipo <- c("call", "put")[opc_t]
    
    lista_exo <- c("down_and_out", "down_and_in", "up_and_out", "up_and_in",
                   "doble_out", "doble_in", "digital_cash", "digital_asset",
                   "asiatica", "lookback_fijo", "lookback_flotante")
    
    cat("\nTipo de exótica:\n")
    cat(" 1: Down-and-Out   2: Down-and-In   3: Up-and-Out   4: Up-and-In\n")
    cat(" 5: Doble Out      6: Doble In      7: Digital Cash 8: Digital Asset\n")
    cat(" 9: Asiática      10: Lookback fijo 11: Lookback flotante\n")
    opc_te <- leer_opcion("Opción (1-11) [Default: 1]: ", 1:11, 1)
    tipo_exotica <- lista_exo[opc_te]
    
    if (opc_te %in% 1:4) {
      barrera <- leer_num("Barrera B [Default: 80]: ", 80)
      rebate  <- leer_num("Rebate R [Default: 0]: ", 0)
    } else if (opc_te %in% 5:6) {
      barrera_down <- leer_num("Barrera inferior [Default: 70]: ", 70)
      barrera_up   <- leer_num("Barrera superior [Default: 130]: ", 130)
      rebate       <- leer_num("Rebate R [Default: 0]: ", 0)
    } else if (opc_te == 7) {
      monto_digital <- leer_num("Monto M [Default: 100]: ", 100)
    }
  }
  
  #  Parámetros generales 
  cat("\n--- Parámetros del contrato y del horizonte ---\n")
  K     <- leer_num("Precio Strike (K) [Default: 100]: ", 100)
  T_val <- leer_num("Tiempo a la maduración (T en años) [Default: 1]: ", 1)
  N     <- as.integer(leer_num("Número de pasos (N) [Default: 3]: ", 3))
  rf    <- leer_num("Tasa extranjera / dividendo rf [Default: 0]: ", 0)
  
  #  Factor de descuento 
  cat("\n¿Cómo quieres especificar el descuento entre periodos?\n")
  cat(" 1: Tasa anual continua r        -> B = exp(-r*dt)\n")
  cat(" 2: Tasa anual efectiva r        -> B = (1+r)^(-dt)\n")
  cat(" 3: Tasa efectiva por periodo r  -> B = 1/(1+r)\n")
  cat(" 4: Factor de descuento B constante (igual en todos los periodos)\n")
  cat(" 5: Factores de descuento B distintos en cada periodo\n")
  opc_d <- leer_opcion("Opción (1-5) [Default: 1]: ", 1:5, 1)
  
  r <- NULL; factor_desc <- NULL; desc_constante <- NULL
  convencion_tasa <- "continua"
  
  if (opc_d %in% 1:3) {
    r <- leer_num("Tasa (r) [Default: 0.05]: ", 0.05)
    convencion_tasa <- c("continua", "efectiva_anual", "por_periodo")[opc_d]
    desc_constante <- TRUE
    
  } else if (opc_d == 4) {
    factor_desc <- leer_num("Factor de descuento por periodo B [Default: 0.98]: ", 0.98)
    desc_constante <- TRUE
    
  } else {
    factor_desc <- leer_vector(sprintf(
      "Ingresa los %d factores B(0,1dt), B(1dt,2dt), ... separados por comas: ", N
    ))
    desc_constante <- FALSE
  }
  
  #  Tipo de árbol 
  cat("\n¿Qué tipo de árbol quieres?\n")
  cat(" 1: Multiplicativo con u y d\n")
  cat(" 2: Multiplicativo con volatilidad (sigma y opcionalmente mu)\n")
  cat(" 3: Recombinante libre (das todos los precios, sin u ni d)\n")
  cat(" 4: General no recombinante (das todos los precios, sin u ni d)\n")
  opc_a <- leer_opcion("Opción (1-4) [Default: 1]: ", 1:4, 1)
  
  S0 <- NULL; u <- NULL; d <- NULL; sigma <- NULL; mu <- NULL; S_nodos <- NULL
  tipo_arbol <- c("multiplicativo_ud", "multiplicativo_vol", "recombinante", "general")[opc_a]
  
  if (opc_a == 1) {
    S0 <- leer_num("Precio Spot (S0) [Default: 100]: ", 100)
    u  <- leer_num("Factor de subida (u) [Default: 1.2]: ", 1.2)
    d  <- leer_num("Factor de bajada (d) [Default: 0.8]: ", 0.8)
    
  } else if (opc_a == 2) {
    S0    <- leer_num("Precio Spot (S0) [Default: 100]: ", 100)
    sigma <- leer_num("Volatilidad anualizada (sigma) [Default: 0.20]: ", 0.20)
    crudo_mu <- readline(prompt = "Drift mu (Enter = neutral al riesgo r - rf - sigma^2/2): ")
    if (nzchar(trimws(crudo_mu))) mu <- suppressWarnings(as.numeric(crudo_mu))
    if (!is.null(mu) && is.na(mu)) stop("mu inválido.")
    
  } else if (opc_a == 3) {
    cat(sprintf(
      "Ingresa %d precios (N+1)(N+2)/2, por periodo y de abajo hacia arriba:\n",
      (N + 1) * (N + 2) / 2
    ))
    S_nodos <- leer_vector("S1, Sd, Su, Sdd, Sdu, Suu, ... : ")
    
  } else {
    cat(sprintf(
      "Ingresa %d precios (nodo 1, luego 2, 3, 4, ...; de abajo hacia arriba por periodo):\n",
      2^(N + 1) - 1
    ))
    S_nodos <- leer_vector("S1, S2, S3, ... : ")
  }
  
  calculadora_derivados(
    S0 = S0, K = K, T = T_val, N = N, r = r, rf = rf,
    u = u, d = d, sigma = sigma, mu = mu,
    S_nodos = S_nodos,
    factor_desc = factor_desc, desc_constante = desc_constante,
    convencion_tasa = convencion_tasa,
    tipo_arbol = tipo_arbol,
    tipo = tipo, estilo = estilo,
    pasos_bermuda = pasos_bermuda,
    monto_digital = monto_digital,
    es_exotica = es_exotica, tipo_exotica = tipo_exotica,
    barrera = barrera, barrera_down = barrera_down, barrera_up = barrera_up,
    rebate = rebate,
    graficar = TRUE
  )
}

#' Menú principal: calculadora de derivados o convergencia hacia Black-Scholes


# COMPATIBILIDAD CON Texto pegado(4): el árbol general admite u/d y
# lista_ud_general, además de S_nodos explícitos de Base.txt.
.construir_arbol_avanzado <- construir_arbol_subyacente
construir_arbol_subyacente <- function(S0=NULL,T,N,r=NULL,
                                       tipo_arbol=c("multiplicativo_ud","multiplicativo_vol","recombinante","general"),
                                       u=NULL,d=NULL,sigma=NULL,mu=NULL,S_nodos=NULL,
                                       factor_desc=NULL,desc_constante=NULL,
                                       convencion_tasa=c("continua","efectiva_anual","simple_anual","por_periodo"),
                                       rf=0,lista_ud_general=NULL) {
  tipo_arbol <- match.arg(tipo_arbol)
  if(tipo_arbol=="general" && is.null(S_nodos) &&
     (!is.null(lista_ud_general) || (!is.null(u) && !is.null(d)))) {
    if(length(S0)!=1L || !is.finite(S0) || S0<=0) stop("S0 inválido.")
    if(length(N)!=1L || N<1 || N!=floor(N) || N>18)
      stop("Para construir un árbol general con factores se requiere 1 <= N <= 18.")
    niveles <- vector("list",N+1L)
    niveles[[1]] <- S0
    for(i in seq_len(N)) {
      prev <- niveles[[i]]
      factores <- if(!is.null(lista_ud_general) && length(lista_ud_general)>=i)
        lista_ud_general[[i]] else NULL
      ui <- if(!is.null(factores)) factores$u else u
      di <- if(!is.null(factores)) factores$d else d
      if(is.null(ui)||is.null(di)|| !(length(ui) %in% c(1L,length(prev))) ||
         !(length(di) %in% c(1L,length(prev))))
        stop("Factores u/d inválidos en el nivel ",i)
      ui <- rep(ui,length.out=length(prev))
      di <- rep(di,length.out=length(prev))
      if(any(!is.finite(ui))||any(!is.finite(di))||any(di<=0)||any(ui<=di))
        stop("Se requiere 0 < d < u en cada nodo.")
      siguiente <- numeric(2L*length(prev))
      siguiente[seq(1L,length(siguiente),by=2L)] <- prev*di
      siguiente[seq(2L,length(siguiente),by=2L)] <- prev*ui
      niveles[[i+1L]] <- siguiente
    }
    S_nodos <- unlist(niveles,use.names=FALSE)
  }
  .construir_arbol_avanzado(S0=S0,T=T,N=N,r=r,tipo_arbol=tipo_arbol,
                            u=u,d=d,sigma=sigma,mu=mu,S_nodos=S_nodos,
                            factor_desc=factor_desc,desc_constante=desc_constante,
                            convencion_tasa=convencion_tasa,rf=rf)
}


# 9. ESTRATEGIAS DE OPCIONES: una única implementación para siete estrategias

# Convención K1 < K2 para spreads, collar y strangle.
# Straddle: K1 es el strike único; K2 no se utiliza.
# Se valúa cada pierna mediante valuar_derivado() del código base.

configurar_estrategia <- function(estrategia, K1, K2 = NULL) {
  validas <- c("bull_call", "bull_put", "bear_call", "bear_put",
               "collar", "straddle", "strangle")
  estrategia <- match.arg(estrategia, validas)
  if (length(K1) != 1L || !is.finite(K1) || K1 < 0)
    stop("K1 debe ser un número no negativo y finito.")
  if (estrategia != "straddle") {
    if (is.null(K2) || length(K2) != 1L || !is.finite(K2) || K2 <= K1)
      stop("Para esta estrategia se requiere K1 < K2.")
  } else K2 <- K1
  
  switch(estrategia,
         bull_call = list(nombre="Bull Call Spread", tipos=c("call","call"), strikes=c(K1,K2), signos=c(1,-1)),
         bull_put  = list(nombre="Bull Put Spread", tipos=c("put","put"), strikes=c(K1,K2), signos=c(1,-1)),
         bear_call = list(nombre="Bear Call Spread", tipos=c("call","call"), strikes=c(K1,K2), signos=c(-1,1)),
         bear_put  = list(nombre="Bear Put Spread", tipos=c("put","put"), strikes=c(K1,K2), signos=c(-1,1)),
         collar    = list(nombre="Collar (sin subyacente)", tipos=c("put","call"), strikes=c(K1,K2), signos=c(1,-1)),
         straddle  = list(nombre="Long Straddle", tipos=c("call","put"), strikes=c(K1,K1), signos=c(1,1)),
         strangle  = list(nombre="Long Strangle", tipos=c("put","call"), strikes=c(K1,K2), signos=c(1,1))
  )
}

combinar_arboles <- function(arboles, signos) {
  if (length(arboles) != length(signos) || !length(arboles))
    stop("Número de árboles y signos incompatible.")
  if (is.matrix(arboles[[1]])) {
    return(Reduce(`+`, Map(`*`, arboles, as.list(signos))))
  }
  lapply(seq_along(arboles[[1]]), function(nivel) {
    Reduce(`+`, Map(function(a, s) a[[nivel]] * s, arboles, as.list(signos)))
  })
}

payoff_estrategia <- function(S, estrategia, K1, K2 = NULL) {
  cfg <- configurar_estrategia(estrategia, K1, K2)
  sumas <- Map(function(tipo, K, signo) {
    signo * evaluar_payoff(S, K, tipo)
  }, cfg$tipos, cfg$strikes, cfg$signos)
  Reduce(`+`, sumas)
}

valuar_estrategia <- function(arbol, K1, K2 = NULL,
                              estrategia = "bull_call", estilo = "europea",
                              pasos_bermuda = NULL, graficar = TRUE,
                              graficar_arbol_estrategia = FALSE) {
  estilo <- normalizar_estilo(estilo)
  cfg <- configurar_estrategia(estrategia, K1, K2)
  piernas <- lapply(seq_along(cfg$tipos), function(i) {
    valuar_derivado(arbol, strike=cfg$strikes[i],
                    tipo_derivado=cfg$tipos[i], estilo=estilo,
                    pasos_bermuda=pasos_bermuda)
  })
  V_tree <- combinar_arboles(lapply(piernas, `[[`, "V_tree"), cfg$signos)
  delta_tree <- combinar_arboles(lapply(piernas, `[[`, "delta_tree"), cfg$signos)
  beta_tree <- combinar_arboles(lapply(piernas, `[[`, "beta_tree"), cfg$signos)
  ejercicio_tree <- Map(`|`, piernas[[1]]$ejercicio_tree,
                        piernas[[2]]$ejercicio_tree)
  V0 <- V_tree[[1]][1]
  ST <- arbol$S_tree[[arbol$N+1]]
  payoff <- payoff_estrategia(ST, estrategia, K1, K2)
  # Capitalizar el costo inicial con el factor de descuento acumulado.
  # Funciona con tasas variables, convenciones alternativas y rf distinto de cero.
  costo_acumulado <- V0 / arbol$B0T
  ganancia <- payoff - costo_acumulado
  res <- list(estrategia=estrategia, nombre=cfg$nombre, estilo=estilo,
              K1=K1, K2=if(estrategia=="straddle") NULL else K2,
              V0=V0, alpha0=delta_tree[[1]][1], beta0=beta_tree[[1]][1],
              S_tree=arbol$S_tree, V_tree=V_tree,
              delta_tree=delta_tree, beta_tree=beta_tree,
              ejercicio_tree=ejercicio_tree, ST=ST,
              payoff_terminal=payoff, ganancia_terminal=ganancia,
              opciones=piernas, configuracion=cfg, arbol=arbol, exotica=NULL)
  cat("\n=======================================================\n")
  cat("ESTRATEGIA:",cfg$nombre,"| Estilo:",estilo,"\n")
  cat("Strikes:",paste(cfg$strikes,collapse=", "),"\n")
  cat(sprintf("Valor inicial neto V0: %.6f\n", V0))
  cat(sprintf("Alpha inicial: %.6f | Beta inicial: %.6f\n",res$alpha0,res$beta0))
  cat(sprintf("Payoff terminal (nodos): mínimo %.6f, máximo %.6f\n",min(payoff),max(payoff)))
  cat(sprintf("Ganancia terminal (nodos): mínimo %.6f, máximo %.6f\n",min(ganancia),max(ganancia)))
  cat("=======================================================\n")
  if (graficar) graficar_payoff_estrategia(res)
  if (graficar_arbol_estrategia) graficar_arbol(res)
  invisible(res)
}

graficar_payoff_estrategia <- function(res, puntos = 401L) {
  cfg <- res$configuracion
  S <- seq(max(0, min(c(res$ST, cfg$strikes))*0.75),
           max(c(res$ST,cfg$strikes))*1.25, length.out=puntos)
  payoff <- payoff_estrategia(S,res$estrategia,res$K1,res$K2)
  ganancia <- payoff-res$V0/res$arbol$B0T
  plot(S,payoff,type="l",lwd=2,col="#2878A8",
       xlab="Precio del subyacente al vencimiento (ST)",
       ylab="Payoff / Ganancia",main=res$nombre,
       ylim=range(c(payoff,ganancia,0)))
  lines(S,ganancia,col="#B54735",lwd=2,lty=2)
  abline(h=0,col="gray50",lty=3)
  legend("topleft",c("Payoff","Ganancia / pérdida"),
         col=c("#2878A8","#B54735"),lty=c(1,2),lwd=2,bty="n")
  invisible(res)
}

# Menú único de estrategias. Reutiliza el constructor y las funciones del Base.txt.
calculadora_estrategias_interactiva <- function() {
  leer_num <- function(p, defecto=NULL) {
    x <- trimws(readline(p))
    if (!nzchar(x) && !is.null(defecto)) return(defecto)
    y <- suppressWarnings(as.numeric(x))
    if (length(y)!=1L || !is.finite(y)) stop("Valor numérico inválido: ",p)
    y
  }
  cat("\nESTRATEGIAS DISPONIBLES\n")
  etiquetas <- c("Bull Call Spread","Bull Put Spread","Bear Call Spread",
                 "Bear Put Spread","Collar","Long Straddle","Long Strangle")
  for (i in seq_along(etiquetas)) cat(i,": ",etiquetas[i],"\n",sep="")
  opc <- as.integer(leer_num("Selecciona (1-7): "))
  if (!(opc %in% 1:7)) stop("Estrategia inválida.")
  nombres <- c("bull_call","bull_put","bear_call","bear_put",
               "collar","straddle","strangle")
  estrategia <- nombres[opc]
  K1 <- leer_num(if(opc==6) "Strike único K [100]: " else "Strike bajo K1 [90]: ",
                 if(opc==6) 100 else 90)
  K2 <- if(opc==6) NULL else leer_num("Strike alto K2 [110]: ",110)
  cat("\n1: Europea  2: Americana  3: Bermuda\n")
  e <- as.integer(leer_num("Estilo [1]: ",1))
  if (!(e %in% 1:3)) stop("Estilo inválido.")
  estilo <- c("europea","americana","bermuda")[e]
  S0 <- leer_num("Spot S0 [100]: ",100)
  T <- leer_num("Vencimiento T en años [1]: ",1)
  N <- leer_num("Pasos N [3]: ",3)
  if (N < 1 || N != floor(N)) stop("N debe ser entero positivo.")
  r <- leer_num("Tasa r [0.05]: ",0.05)
  rf <- leer_num("Dividendo o tasa extranjera rf [0]: ",0)
  pasos <- NULL
  if(estilo=="bermuda") {
    x <- trimws(readline("Pasos Bermuda (ej. 1,2): "))
    pasos <- suppressWarnings(as.numeric(strsplit(x,"[,; ]+")[[1]]))
    if(!length(pasos)||anyNA(pasos)||any(pasos!=floor(pasos))||any(pasos<0)||any(pasos>=N))
      stop("Pasos Bermuda inválidos: usa enteros de 0 a N-1.")
  }
  cat("\nÁrbol: 1: u/d  2: sigma  3: precios recombinantes  4: precios generales\n")
  m <- as.integer(leer_num("Modelo [1]: ",1))
  if (!(m %in% 1:4)) stop("Modelo inválido.")
  args <- list(S0=S0,T=T,N=N,r=r,rf=rf)
  if (m==1) {
    args$tipo_arbol <- "multiplicativo_ud"
    args$u <- leer_num("u [1.2]: ",1.2)
    args$d <- leer_num("d [0.8]: ",0.8)
  } else if (m==2) {
    args$tipo_arbol <- "multiplicativo_vol"
    args$sigma <- leer_num("sigma [0.2]: ",0.2)
  } else {
    args$tipo_arbol <- if(m==3) "recombinante" else "general"
    total <- if(m==3) (N+1)*(N+2)/2 else 2^(N+1)-1
    cat("Ingresa",total,"precios separados por comas, por niveles de abajo hacia arriba.\n")
    valores <- suppressWarnings(as.numeric(strsplit(trimws(readline("Precios: ")),"[,; ]+")[[1]]))
    if(length(valores)!=total || any(!is.finite(valores))) stop("Cantidad o valores de precios inválidos.")
    args$S_nodos <- valores
  }
  arbol <- do.call(construir_arbol_subyacente,args)
  valuar_estrategia(arbol,K1,K2,estrategia,estilo,pasos,
                    graficar=TRUE,graficar_arbol_estrategia=FALSE)
}

# Menú principal unificado
calculadora_menu_completo <- function() {
  cat("\n=======================================================\n")
  cat("   CALCULADORA UNIFICADA DE DERIVADOS FINANCIEROS\n")
  cat("=======================================================\n")
  cat("1: Derivados individuales y opciones exóticas\n")
  cat("2: Estrategias de opciones (7 estrategias)\n")
  cat("3: Convergencia binomial hacia Black-Scholes\n")
  opc <- suppressWarnings(as.integer(readline("Selecciona (1-3): ")))
  if (length(opc)!=1L || is.na(opc) || !(opc %in% 1:3)) stop("Opción inválida.")
  if(opc==1) return(calculadora_interactiva())
  if(opc==2) return(calculadora_estrategias_interactiva())
  leer <- function(p, d) {
    x <- suppressWarnings(as.numeric(readline(p)))
    if(length(x)!=1L || !is.finite(x)) d else x
  }
  S0 <- leer("Spot S0 [100]: ",100)
  K <- leer("Strike K [100]: ",100)
  T <- leer("Tiempo T [1]: ",1)
  r <- leer("Tasa r [0.05]: ",0.05)
  rf <- leer("Tasa rf [0]: ",0)
  sigma <- leer("Volatilidad sigma [0.2]: ",0.2)
  tipo <- if(leer("1: Call  2: Put [1]: ",1)==2) "put" else "call"
  convergencia_black_scholes(S0=S0,K=K,T=T,r=r,rf=rf,sigma=sigma,
                             tipo=tipo, valores_N=c(1,2,5,10,20,50,100,200),
                             graficar=TRUE)
}

calculadora_principal <- calculadora_menu_completo

# Ejecutar porfavor la función calculadora_principal()
# para iniciar la calculadora interactiva de derivados y estrategias.
