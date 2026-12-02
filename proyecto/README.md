# Simulación de la carga de un servidor web: proceso de difusión y Monte Carlo

Proyecto final de Procesos Estocásticos. Se decide cuántas réplicas necesita el portal de
inscripciones durante los 10 minutos posteriores a la apertura de matrículas para que la
probabilidad de saturación sea menor del 5 %.

## Modelo

- λ(t) = m(t)·e^{X(t)}, con m(t) = 8 + 17·exp[−((t − 180)/120)²], 0 ≤ t ≤ 600 s.
- dX = −θX dt + σ dB, θ = 1/60 s⁻¹, σ = 0,04, X₀ ~ N(0, σ²/2θ).
- Euler–Maruyama con Δt = 0,1 s.
- Saturación con c réplicas cuando λ(t) > 8c.

## Ejecución

```bash
pip install -r requirements.txt
python simulacion_servidor.py
```

Tarda unos 15 segundos. Usa la semilla fija `20261201`, así que siempre reproduce los mismos
resultados.

## Salidas

| Archivo | Contenido |
|---|---|
| `figuras/fig1_trayectorias_lambda.pdf` | Cinco trayectorias de λ(t) sobre m(t) |
| `figuras/fig2_validacion_montecarlo.pdf` | Error y semiamplitud de Wilson vs N (log-log) |
| `resultados/validacion_montecarlo.csv` | Validación con P(X(600) > 0,2) |
| `resultados/saturacion_por_replicas.csv` | Métricas e intervalos del 95 % para c = 2…7 |
| `resultados/resumen.json` | Todos los resultados, incluida la sensibilidad a θ y σ |

## Resultado principal

| c | P(saturación) [Wilson 95 %] |
|---|---|
| 4 | 0,504 [0,473; 0,535] |
| 5 | 0,109 [0,091; 0,130] |
| **6** | **0,016 [0,010; 0,026]** |

Se recomiendan **6 réplicas**; un análisis determinista basado solo en el pico de m(t) daría 4.
