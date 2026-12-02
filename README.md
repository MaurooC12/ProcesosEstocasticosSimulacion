# Simulación de la carga de un servidor web: Proceso de difusión y MonteCarlo

Proyecto final de **Procesos Estocásticos**.
Autores: Isabela Chica Becerra y Andrés Mauricio Cepeda Villanueva.

Video: [VIDEO EJECUCIÓN](https://udistritaleduco-my.sharepoint.com/:v:/g/personal/ichicab_udistrital_edu_co/IQAXg2TEzUqxRKpVfbV6XZStAQQ2rKyRKHpEfvcebNjcVGs?e=mYlA8H&nav=eyJyZWZlcnJhbEluZm8iOnsicmVmZXJyYWxBcHAiOiJTdHJlYW1XZWJBcHAiLCJyZWZlcnJhbFZpZXciOiJTaGFyZURpYWxvZy1MaW5rIiwicmVmZXJyYWxBcHBQbGF0Zm9ybSI6IldlYiIsInJlZmVycmFsTW9kZSI6InZpZXcifX0%3D)

## Problema

Se debe decidir cuántas réplicas necesita el portal de inscripciones de la universidad durante los
10 minutos posteriores a la apertura de matrículas, de modo que la probabilidad de que el sistema
se sature en algún momento sea menor del 5 %.

## Modelo

- Tasa de peticiones: λ(t) = m(t)·e^{X(t)}, con m(t) = 8 + 17·exp[−((t − 180)/120)²], 0 ≤ t ≤ 600 s
  (pico de 25 peticiones/s a los 3 minutos).
- Ruido de Ornstein–Uhlenbeck: dX = −θX dt + σ dB, con θ = 1/60 s⁻¹, σ = 0,04 y X₀ ~ N(0, σ²/2θ).
- Simulación con Euler–Maruyama, Δt = 0,1 s (6000 pasos por trayectoria).
- Cada réplica procesa 10 peticiones/s y se satura por encima del 80 % de uso:
  con c réplicas hay saturación cuando λ(t) > 8c.
- Decisión por MonteCarlo (N = 1000 trayectorias) con intervalos del 95 %
  (Wilson para la probabilidad; x̄ ± 1,96·s/√N para las demás métricas).

## Estructura del repositorio

```
proyecto/
├── simulacion_servidor.py   # código completo (un solo script)
├── requirements.txt         # dependencias
├── figuras/                 # figuras del reporte (PDF y PNG)
├── resultados/              # CSV, JSON y salida de consola
└── reporte/                 # reporte en LaTeX y PDF
```

## Cómo ejecutarlo

Requiere Python 3.10 o superior.

```bash
git clone https://github.com/MaurooC12/ProcesosEstocasticosSimulacion.git
cd ProcesosEstocasticosSimulacion/proyecto
python -m pip install -r requirements.txt
python simulacion_servidor.py
```

Tarda unos 15 segundos. Usa la semilla fija `20261201`, por lo que reproduce siempre los mismos
resultados y los mismos valores del reporte.

## Resultado principal

| c (réplicas) | P(saturación) [Wilson 95 %] |
|---|---|
| 4 | 0,504 [0,473; 0,535] |
| 5 | 0,109 [0,091; 0,130] |
| **6** | **0,016 [0,010; 0,026]** |

Se recomiendan **6 réplicas**. Un análisis determinista que solo mire el pico de m(t) daría 4
réplicas, con las que el sistema se satura en cerca del 50 % de las aperturas.

## Salidas generadas

| Archivo | Contenido |
|---|---|
| `proyecto/figuras/fig1_trayectorias_lambda.pdf` | Cinco trayectorias de λ(t) sobre m(t) |
| `proyecto/figuras/fig2_validacion_montecarlo.pdf` | Error y semiamplitud de Wilson frente a N (log-log) |
| `proyecto/resultados/validacion_montecarlo.csv` | Validación con P(X(600) > 0,2) |
| `proyecto/resultados/saturacion_por_replicas.csv` | Métricas e intervalos para c = 2 a 7 |
| `proyecto/resultados/resumen.json` | Todos los resultados, incluida la sensibilidad a θ y σ |
| `proyecto/reporte/reporte.pdf` | Reporte final |
