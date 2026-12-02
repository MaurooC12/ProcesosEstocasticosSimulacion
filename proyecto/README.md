# Código de la simulación

Documentación técnica del script `simulacion_servidor.py`. La descripción general del proyecto
y el enlace al video están en el README de la raíz del repositorio.

## Requisitos

- Python 3.10 o superior (probado con 3.12 y 3.13).
- Librerías: `numpy`, `scipy` y `matplotlib` (ver `requirements.txt`).

## Ejecución

Desde esta carpeta:

```bash
python -m pip install -r requirements.txt
python simulacion_servidor.py
```

En Windows, si `pip` no se reconoce, usar `python -m pip` (como arriba) o `py -m pip`.
El script tarda unos 15 segundos, imprime los resultados en consola y regenera
`figuras/` y `resultados/`.

## Parámetros

Todos están como constantes al inicio del script.

| Constante | Valor | Significado |
|---|---|---|
| `SEMILLA` | 20261201 | Semilla fija que reproduce todos los resultados |
| `THETA` | 1/60 s⁻¹ | Velocidad de reversión a la media del ruido |
| `SIGMA` | 0,04 | Intensidad del ruido |
| `DT` | 0,1 s | Paso de Euler–Maruyama (6000 pasos en 600 s) |
| `CAPACIDAD_REPLICA` | 10 peticiones/s | Capacidad de cada réplica |
| `USO_MAXIMO` | 0,80 | Saturación por encima del 80 % de uso (umbral 8c) |
| `Z` | 1,96 | Cuantil para los intervalos del 95 % |

## Funciones principales

| Función | Qué hace |
|---|---|
| `curva_base(t)` | Curva base m(t), con pico de 25 peticiones/s en t = 180 s |
| `simular_ou(...)` | Simula el ruido X(t) con Euler–Maruyama; con `guardar_todo=False` devuelve solo X(600) |
| `ic_media(...)` | Intervalo del 95 % para una media: x̄ ± 1,96·s/√N |
| `ic_wilson(...)` | Intervalo de Wilson para una proporción |
| `parte1(...)` | Verifica la varianza estacionaria y genera la Figura 1 |
| `validacion(...)` | Valida Monte Carlo con P(X(600) > 0,2) y genera la Figura 2 |
| `metricas_saturacion(...)` | Calcula las tres métricas de saturación para un número c de réplicas |
| `saturacion(...)` | Simula las trayectorias y evalúa c = 2…7 |
| `decision(...)` | Elige el menor c cuyo extremo superior de Wilson es menor del 5 % |
| `c_determinista()` | Réplicas que pediría un análisis sin ruido (8c ≥ pico de m(t)) |

## Decisiones de implementación

- **Una semilla, varios generadores.** Con `SeedSequence(SEMILLA).spawn(5)` cada experimento usa
  su propio generador independiente, de modo que cada parte es reproducible aunque se cambie el
  orden de ejecución.
- **Vectorización.** Las trayectorias se simulan en bloque con NumPy y el único bucle es sobre el
  tiempo.
- **Memoria.** En la validación solo se guarda X(600), no toda la matriz de 10⁵ × 6001.
- **Números aleatorios comunes.** Las mismas 1000 trayectorias se usan para todos los c, así las
  diferencias entre réplicas se deben solo al umbral.
- **Integrales.** El tiempo en saturación y el exceso ∫(λ − 8c)⁺ dt se calculan con la regla del
  trapecio. La saturación se detecta en los puntos de la malla (cada 0,1 s).

## Salida esperada en consola

Si todo está bien, deben aparecer estas cifras:

- Varianza muestral en t = 300 s y t = 600 s: **0,04894** y **0,05168** (teórica: 0,048).
- Validación: p exacta **0,18066** y, con N = 10⁵, p̂ = **0,18213**. Pendiente de la
  semiamplitud: **−0,489**.
- Recomendación: **c = 6** réplicas, frente a **c = 4** del análisis determinista.
- Sensibilidad: con θ duplicado bastan **5** réplicas y con σ duplicado hacen falta **11**.

## Archivos generados

| Carpeta | Contenido |
|---|---|
| `figuras/` | `fig1_trayectorias_lambda` y `fig2_validacion_montecarlo`, en PDF y PNG |
| `resultados/` | `validacion_montecarlo.csv`, `saturacion_por_replicas.csv`, `resumen.json` y `salida_consola.txt` |
| `reporte/` | `reporte.tex` y `reporte.pdf` |

## Reproducibilidad

El código usa una semilla fija, así que cada ejecución produce los mismos números del reporte.
Para comprobarlo, borra `figuras/` y `resultados/` y vuelve a ejecutar el script: ambas carpetas
se crean de nuevo y los resultados coinciden con los de `resultados/salida_consola.txt`.
