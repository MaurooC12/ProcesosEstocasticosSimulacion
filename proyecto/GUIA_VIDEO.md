# Guía para el video (máximo 10 minutos)

Requisitos del enunciado: participan los dos integrantes, se muestra el código **ejecutándose**,
se explican las **decisiones de implementación** (no línea por línea), semilla fija y mismos
resultados del reporte. Recomendación del enunciado: ensayar con cronómetro y **no leer un guion**;
por eso abajo van ideas clave, no frases para leer.

Duración objetivo: **8–9 minutos** (deja margen). Integrante A = Harold, Integrante B = compañero(a).

---

## 0. Antes de grabar

- Terminal y editor con fuente grande (≥ 16 pt), tema claro u oscuro legible.
- Borrar `figuras/` y `resultados/` para que se vea que el código los genera desde cero.
- Tener abierto `reporte.pdf` en otra pestaña para mostrar que los números coinciden.
- Grabar con micrófono (audífonos con micro sirven); probar 20 s de audio antes.

---

## 1. Introducción — A — 0:00 a 0:45

- Problema: cuántas réplicas necesita el portal en los 10 minutos tras abrir matrículas para que
  P(saturación en algún momento) < 5 %.
- Idea general: el tráfico es una difusión (curva base × ruido Ornstein–Uhlenbeck) y la decisión se toma
  con Monte Carlo.
- Mostrar la estructura del repositorio: un solo script, `figuras/`, `resultados/`.

## 2. Parámetros y semilla — A — 0:45 a 1:45

Mostrar el bloque de constantes al inicio de `simulacion_servidor.py`.

- `SEMILLA = 20261201`: todo es reproducible.
- `main()`: un generador independiente por experimento con `SeedSequence(SEMILLA).spawn(5)`.
  **Decisión:** así cada parte da el mismo resultado aunque se cambie el orden o se omita otra.
- `DT = 0.1` → 6000 pasos; `T` incluye 6001 instantes.

## 3. Euler–Maruyama — A — 1:45 a 3:15

Mostrar `simular_ou`.

- Discretización: X_{k+1} = (1 − θΔt) X_k + σ√Δt Z_k. Explicar de dónde sale (deriva congelada al inicio
  del paso; el incremento browniano tiene varianza Δt, por eso √Δt).
- **Decisión:** X₀ se toma de la estacionaria N(0, σ²/2θ), como pide el enunciado, así el proceso ya
  está en equilibrio desde t = 0.
- **Decisión:** se vectoriza sobre las trayectorias (un bucle solo en el tiempo) → rápido.
- `guardar_todo=False` para la validación: con 10⁵ trayectorias solo interesa X(600), así no se guarda
  una matriz de 10⁵ × 6001.
- Mencionar `curva_base` (m(t)) y que λ = m·e^X nunca es negativa.

## 4. Verificación de la varianza y figura 1 — B — 3:15 a 4:30

Mostrar `parte1`.

- Varianza muestral entre trayectorias en t = 300 y 600 (con `ddof=1`).
- Comparar con 0,048 y con el error esperado √(2/N) ≈ 4,5 %.
- Figura 1: cinco trayectorias sobre m(t) y los umbrales 8c de 4, 5 y 6 réplicas.
- θ y σ: 1/θ = 60 s es la memoria de una ráfaga; σ su intensidad. Duplicar θ → varianza a la mitad
  (bastan 5 réplicas); duplicar σ → varianza ×4 (harían falta 11). Esto lo calcula el bloque de
  sensibilidad al final de `main()`.

## 5. Intervalos y validación — B — 4:30 a 6:00

Mostrar `ic_media`, `ic_wilson` y `validacion`.

- `ic_media`: x̄ ± 1,96 s/√N (ecuación 3).
- `ic_wilson`: ecuación 4. **Decisión:** se usa para proporciones porque no da extremos negativos ni
  ancho cero cuando p̂ ≈ 0 (se ve en la fila c = 7 del cuadro).
- Validación: p exacta = 1 − Φ(0,2/√0,048) = 0,18066 con `norm.sf`.
- Se simulan 10⁵ valores una sola vez y se usan los primeros N (anidados) para N = 10…10⁵.
- Pendientes log-log con `np.polyfit`: semiamplitud ≈ −0,49; el error es más ruidoso (−0,35) porque es
  una sola realización, pero p queda dentro del intervalo en todos los N.

## 6. Saturación y decisión — A — 6:00 a 7:45

Mostrar `metricas_saturacion`, `saturacion`, `decision`, `c_determinista`.

- Umbral 8c = 0,8 × 10 × c.
- Tres métricas: `any` (¿saturó?), tiempo saturado y exceso ∫(λ − 8c)⁺ dt con `np.trapezoid`.
- **Decisión:** números aleatorios comunes: las mismas 1000 trayectorias para c = 2…7, así las
  diferencias entre c vienen solo del umbral y la probabilidad es monótona en c.
- Regla: menor c con extremo **superior** de Wilson < 5 % → c = 6.
- Determinista: 8c ≥ 25 → c = 4, que en realidad satura el 50 % de las veces.

## 7. Ejecución en vivo y cierre — B — 7:45 a 9:00

- Ejecutar `python simulacion_servidor.py` (tarda unos 15 s).
- Señalar en la consola: varianzas 0,04894 y 0,05168; p̂ = 0,18213; tabla de c = 2…7; c = 6 frente a c = 4.
- Abrir `figuras/` y el reporte: los números coinciden.
- Cierre en una frase: el análisis determinista mira solo la media; la saturación depende del máximo de
  un proceso aleatorio, por eso hacen falta 6 réplicas y no 4.

---

## Lista de chequeo final

- [ ] Duración < 10:00 (verificar en el reproductor de YouTube).
- [ ] Los dos integrantes hablan.
- [ ] El código corre sin errores en pantalla.
- [ ] Los números de la consola coinciden con el reporte.
- [ ] Video subido a YouTube (público o no listado) y enlace pegado en el título del reporte.
- [ ] Enlace del repositorio pegado en el título del reporte y repositorio público.
