# Calculadora de Derivados Financieros en R

Calculadora unificada, escrita en **R base** (sin dependencias externas), para valuar derivados en **tiempo discreto** con modelos binomiales y construir portafolios de cobertura. Desarrollada para el curso *Matemáticas Financieras y Derivados en Tiempo Discreto* (UNAM).

## Características

- **Derivados vanilla:** Call, Put, Forward y opciones digitales (cash-or-nothing y asset-or-nothing).
- **Estilos de ejercicio:** europeo, americano y bermuda.
- **Opciones exóticas (europeas):** barreras (`down_and_out`, `down_and_in`, `up_and_out`, `up_and_in`, `doble_out`, `doble_in`), digitales, asiática y lookback (fijo y flotante). Se valúan sobre el árbol de trayectorias (2^i nodos en el periodo *i*), por lo que son correctas aunque el árbol del subyacente sea recombinante.
- **Cuatro tipos de árbol:**
  - `multiplicativo_ud`: se dan `u` y `d`.
  - `multiplicativo_vol`: se dan `sigma` (y opcionalmente `mu`).
  - `recombinante`: el usuario da los (N+1)(N+2)/2 precios.
  - `general`: el usuario da los 2^(N+1) − 1 precios (no recombinante).
- **Descuento configurable:** factor constante o distinto por periodo, a partir de `r` (continua, efectiva anual, simple anual o por periodo) o directamente con `factor_desc`.
- **Tasa extranjera / dividendo continuo** `rf` (por defecto 0).
- **Portafolio de cobertura** (Alpha y Beta) en cada nodo para derivados vanilla.
- **Siete estrategias de opciones:** Bull Call, Bull Put, Bear Call y Bear Put spreads, Collar, Long Straddle y Long Strangle, con gráfica de payoff.
- **Black-Scholes y convergencia** del árbol binomial CRR hacia el precio teórico.
- **Visualización** del árbol con precios del subyacente, valor del derivado, Alpha, Beta y factor de descuento por periodo (con opción de exportar a PNG).

## Requisitos

- R (cualquier versión reciente). No requiere instalar paquetes.

## Uso

Carga el script y ejecuta el menú interactivo:

```r
source("CalculadoraDerivados.R")
calculadora_principal()
```

El menú ofrece:

1. Derivados individuales y opciones exóticas
2. Estrategias de opciones (7 estrategias)
3. Convergencia binomial hacia Black-Scholes

### Uso programático

```r
source("CalculadoraDerivados.R")

# Call americana en un árbol de 3 periodos (modelo multiplicativo con sigma)
res <- calculadora_derivados(
  S0 = 100, K = 100, T = 1, N = 3,
  r = 0.05, sigma = 0.2,
  tipo = "call", estilo = "americano"
)

# Opción exótica: down-and-out call
calculadora_derivados(
  S0 = 100, K = 100, T = 1, N = 4, r = 0.05, sigma = 0.2,
  tipo = "call", es_exotica = TRUE,
  tipo_exotica = "down_and_out", barrera = 80
)

# Precio de Black-Scholes y convergencia del árbol CRR
black_scholes(S0 = 100, K = 100, T = 1, r = 0.05, sigma = 0.2, tipo = "call")
convergencia_black_scholes(S0 = 100, K = 100, T = 1, r = 0.05, sigma = 0.2,
                           tipo = "call", valores_N = c(1, 5, 10, 50, 100, 500))
```

## Funciones principales

| Función | Descripción |
|---|---|
| `calculadora_principal()` | Menú interactivo completo |
| `calculadora_derivados()` | Valuación de un derivado (vanilla o exótico) sobre un árbol |
| `valuar_estrategia()` | Valuación de estrategias de opciones |
| `black_scholes()` | Precio teórico de Black-Scholes (con `rf`) |
| `convergencia_black_scholes()` | Convergencia del árbol CRR hacia Black-Scholes |
| `graficar_arbol()` | Gráfica del árbol de precios y cobertura |

## Estructura del repositorio

```
.
├── CalculadoraDerivados.R
└── README.md
```

## Autor

Marco Antonio Santamaria Garcia — Licenciatura en Actuaría, Facultad de Ciencias, UNAM.
