"""
Procesos Estocásticos — Proyecto final
Simulación de la carga de un servidor web: proceso de difusión y Monte Carlo.

Modelo:
    lambda(t) = m(t) * exp(X(t))
    dX_t = -theta X_t dt + sigma dB_t,   X_0 ~ N(0, sigma^2 / (2 theta))
    m(t) = 8 + 17 exp(-((t - 180) / 120)^2),   0 <= t <= 600 s

Ejecución:
    python simulacion_servidor.py

Genera:
    figuras/fig1_trayectorias_lambda.pdf / .png
    figuras/fig2_validacion_montecarlo.pdf / .png
    resultados/*.csv y resultados/resumen.json
Todos los resultados se reproducen exactamente gracias a la semilla fija.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # permite ejecutar sin pantalla
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import norm

# np.trapezoid existe desde NumPy 2.0; en versiones anteriores se llama np.trapz
trapecio = getattr(np, "trapezoid", None) or np.trapz

# Figuras pensadas para ir lado a lado en el reporte (media columna cada una)
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8,
                     "xtick.labelsize": 7, "ytick.labelsize": 7})

# ---------------------------------------------------------------------------
# Parámetros del problema
# ---------------------------------------------------------------------------
SEMILLA = 20261201          # semilla fija: reproduce todos los resultados
THETA = 1.0 / 60.0          # tasa de reversión a la media [1/s]
SIGMA = 0.04                # intensidad del ruido [1/sqrt(s)]
DT = 0.1                    # paso de Euler–Maruyama [s]
T_FINAL = 600.0             # ventana de 10 minutos [s]
N_PASOS = int(round(T_FINAL / DT))          # 6000 pasos
T = np.linspace(0.0, T_FINAL, N_PASOS + 1)  # 6001 instantes, t_k = k*DT
VAR_ESTACIONARIA = SIGMA**2 / (2.0 * THETA)  # = 0.048
CAPACIDAD_REPLICA = 10.0    # peticiones/s por réplica
USO_MAXIMO = 0.80           # saturación por encima del 80 %
Z = 1.96                    # cuantil para IC del 95 %

CARPETA = Path(__file__).resolve().parent
DIR_FIG = CARPETA / "figuras"
DIR_RES = CARPETA / "resultados"


def curva_base(t: np.ndarray) -> np.ndarray:
    """Curva base m(t) en peticiones/s (pico de 25 en t = 180 s)."""
    return 8.0 + 17.0 * np.exp(-(((t - 180.0) / 120.0) ** 2))


# ---------------------------------------------------------------------------
# Simulación del ruido de Ornstein–Uhlenbeck (Euler–Maruyama)
# ---------------------------------------------------------------------------
def simular_ou(n_tray: int, rng: np.random.Generator, theta: float = THETA,
               sigma: float = SIGMA, guardar_todo: bool = True):
    """Simula n_tray trayectorias de X(t) con Euler–Maruyama.

    X_{k+1} = X_k - theta X_k DT + sigma sqrt(DT) Z_k,  Z_k ~ N(0, 1) iid.
    X_0 se toma de la distribución estacionaria N(0, sigma^2/(2 theta)).

    Si guardar_todo=True devuelve la matriz (n_tray, N_PASOS+1);
    si es False solo devuelve X(T_FINAL) (ahorra memoria para N grande).
    """
    x = rng.normal(0.0, sigma / np.sqrt(2.0 * theta), size=n_tray)
    a = 1.0 - theta * DT          # factor de deriva por paso
    b = sigma * np.sqrt(DT)       # desviación del incremento browniano
    if guardar_todo:
        X = np.empty((n_tray, N_PASOS + 1))
        X[:, 0] = x
        for k in range(N_PASOS):
            x = a * x + b * rng.standard_normal(n_tray)
            X[:, k + 1] = x
        return X
    for _ in range(N_PASOS):
        x = a * x + b * rng.standard_normal(n_tray)
    return x


# ---------------------------------------------------------------------------
# Intervalos de confianza
# ---------------------------------------------------------------------------
def ic_media(muestra: np.ndarray, z: float = Z):
    """IC del 95 % para una media: x_barra ± z s / sqrt(N)  (ecuación 3)."""
    n = muestra.size
    media = muestra.mean()
    s = muestra.std(ddof=1)
    semi = z * s / np.sqrt(n)
    return media, media - semi, media + semi


def ic_wilson(exitos: int, n: int, z: float = Z):
    """Intervalo de Wilson para una proporción (ecuación 4)."""
    p = exitos / n
    centro = (p + z**2 / (2 * n)) / (1 + z**2 / n)
    semi = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / (1 + z**2 / n)
    return p, centro - semi, centro + semi


# ---------------------------------------------------------------------------
# Parte 1: verificación de la varianza y trayectorias de lambda(t)
# ---------------------------------------------------------------------------
def parte1(rng: np.random.Generator) -> dict:
    n = 1000
    X = simular_ou(n, rng)
    resultado = {"N": n, "var_teorica": VAR_ESTACIONARIA,
                 "error_relativo_esperado": float(np.sqrt(2.0 / n))}
    for t_obs in (300.0, 600.0):
        k = int(round(t_obs / DT))
        var_muestral = X[:, k].var(ddof=1)
        err_rel = abs(var_muestral - VAR_ESTACIONARIA) / VAR_ESTACIONARIA
        resultado[f"t{int(t_obs)}"] = {"var_muestral": float(var_muestral),
                                       "error_relativo": float(err_rel)}

    # Figura 1: cinco trayectorias de lambda(t) sobre m(t)
    m = curva_base(T)
    lam = m * np.exp(X[:5])
    fig, ax = plt.subplots(figsize=(3.5, 2.7))
    for i in range(5):
        ax.plot(T, lam[i], lw=0.8, alpha=0.85, label=f"Tray. {i + 1}")
    ax.plot(T, m, color="black", lw=2.0, label=r"Curva base $m(t)$")
    for c in (4, 5, 6):  # umbrales de saturación 8c como referencia visual
        ax.axhline(8 * c, color="gray", ls=":", lw=0.9)
        ax.text(T_FINAL - 5, 8 * c + 0.6, f"$8c$, $c={c}$", ha="right",
                va="bottom", fontsize=6, color="dimgray")
    ax.set_xlabel("Tiempo desde la apertura, $t$ (s)")
    ax.set_ylabel(r"$\lambda(t)$ (peticiones/s)")
    ax.set_xlim(0, T_FINAL)
    ax.set_ylim(0, 72)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=5.8, ncol=3, loc="upper center", handlelength=1.2,
              columnspacing=0.8, labelspacing=0.3)
    fig.tight_layout()
    fig.savefig(DIR_FIG / "fig1_trayectorias_lambda.pdf")
    fig.savefig(DIR_FIG / "fig1_trayectorias_lambda.png", dpi=200)
    plt.close(fig)
    return resultado


# ---------------------------------------------------------------------------
# Parte 2a: validación de Monte Carlo con P(X(600) > 0.2)
# ---------------------------------------------------------------------------
def validacion(rng: np.random.Generator) -> list[dict]:
    umbral = 0.2
    p_exacta = float(norm.sf(umbral / np.sqrt(VAR_ESTACIONARIA)))
    x600 = simular_ou(10**5, rng, guardar_todo=False)

    filas = []
    for n in (10, 10**2, 10**3, 10**4, 10**5):
        exitos = int(np.sum(x600[:n] > umbral))
        p_hat, li, ls = ic_wilson(exitos, n)
        filas.append({"N": n, "p_hat": p_hat, "wilson_inf": li,
                      "wilson_sup": ls, "semiamplitud": (ls - li) / 2,
                      "error_abs": abs(p_hat - p_exacta),
                      "p_exacta": p_exacta,
                      "p_en_intervalo": bool(li <= p_exacta <= ls)})

    Ns = np.array([f["N"] for f in filas], dtype=float)
    err = np.array([f["error_abs"] for f in filas])
    semi = np.array([f["semiamplitud"] for f in filas])
    # Pendientes en escala log-log por mínimos cuadrados
    pend_err = np.polyfit(np.log10(Ns), np.log10(err), 1)[0]
    pend_semi = np.polyfit(np.log10(Ns), np.log10(semi), 1)[0]
    for f in filas:
        f["pendiente_error"] = float(pend_err)
        f["pendiente_semiamplitud"] = float(pend_semi)

    # Figura 2: error absoluto y semiamplitud vs N (log-log)
    ref = np.sqrt(p_exacta * (1 - p_exacta)) / np.sqrt(Ns)  # recta ∝ 1/sqrt(N)
    fig, ax = plt.subplots(figsize=(3.5, 2.7))
    ax.loglog(Ns, err, "o-", label=r"Error absoluto $|\hat p_N - p|$")
    ax.loglog(Ns, semi, "s-", label="Semiamplitud del IC de Wilson")
    ax.loglog(Ns, ref, "k--", label=r"Referencia $\sqrt{p(1-p)}/\sqrt{N}$")
    ax.set_xlabel("Número de repeticiones $N$")
    ax.set_ylabel("Magnitud (probabilidad)")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=6, loc="lower left")
    fig.tight_layout()
    fig.savefig(DIR_FIG / "fig2_validacion_montecarlo.pdf")
    fig.savefig(DIR_FIG / "fig2_validacion_montecarlo.png", dpi=200)
    plt.close(fig)
    return filas


# ---------------------------------------------------------------------------
# Parte 2b: saturación del servidor para c = 2, ..., 7
# ---------------------------------------------------------------------------
def metricas_saturacion(lam: np.ndarray, c: int) -> dict:
    """Métricas de saturación para c réplicas sobre trayectorias lam (N x pasos)."""
    n = lam.shape[0]
    umbral = USO_MAXIMO * CAPACIDAD_REPLICA * c          # 8c peticiones/s
    exceso = np.maximum(lam - umbral, 0.0)               # (lambda - 8c)^+
    saturado = lam > umbral
    hubo = saturado.any(axis=1)                          # ¿saturación en algún momento?
    tiempo = trapecio(saturado.astype(float), T, axis=1)   # s en saturación
    peticiones = trapecio(exceso, T, axis=1)         # ∫ (lambda-8c)^+ dt

    p, pi, ps = ic_wilson(int(hubo.sum()), n)
    tm, ti, ts = ic_media(tiempo)
    em, ei, es = ic_media(peticiones)
    return {"c": c, "umbral": umbral,
            "p_sat": p, "p_inf": pi, "p_sup": ps,
            "tiempo_media": tm, "tiempo_inf": ti, "tiempo_sup": ts,
            "exceso_media": em, "exceso_inf": ei, "exceso_sup": es}


def saturacion(rng: np.random.Generator, theta=THETA, sigma=SIGMA,
               n: int = 1000, cs=range(2, 8)) -> list[dict]:
    """Se usan las MISMAS N trayectorias para todos los c (números aleatorios
    comunes): las diferencias entre c se deben solo al umbral, no al azar."""
    X = simular_ou(n, rng, theta=theta, sigma=sigma)
    lam = curva_base(T) * np.exp(X)
    return [metricas_saturacion(lam, c) for c in cs]


def decision(filas: list[dict], limite: float = 0.05):
    """Menor c cuyo extremo superior de Wilson es < 5 %."""
    for f in filas:
        if f["p_sup"] < limite:
            return f["c"]
    return None


def c_determinista() -> int:
    """Réplicas que pide un análisis sin ruido: 8c >= max m(t) = 25."""
    pico = curva_base(T).max()
    return int(np.ceil(pico / (USO_MAXIMO * CAPACIDAD_REPLICA)))


# ---------------------------------------------------------------------------
# Programa principal
# ---------------------------------------------------------------------------
def guardar_csv(nombre: str, filas: list[dict]):
    claves = list(filas[0].keys())
    with open(DIR_RES / nombre, "w", encoding="utf-8") as f:
        f.write(",".join(claves) + "\n")
        for fila in filas:
            f.write(",".join(str(fila[k]) for k in claves) + "\n")


def main():
    DIR_FIG.mkdir(exist_ok=True)
    DIR_RES.mkdir(exist_ok=True)

    # Un generador independiente por experimento, todos derivados de SEMILLA:
    # cada parte es reproducible aunque se cambie el orden o se omita otra.
    g1, g2, g3, g4, g5 = (np.random.default_rng(s)
                          for s in np.random.SeedSequence(SEMILLA).spawn(5))

    print("=" * 70)
    print("PARTE 1 — Verificación de la varianza estacionaria")
    print("=" * 70)
    r1 = parte1(g1)
    print(f"Varianza teórica sigma^2/(2 theta) = {r1['var_teorica']:.5f}")
    print(f"Error relativo esperado ~ sqrt(2/N) = {r1['error_relativo_esperado']:.4f}")
    for t in ("t300", "t600"):
        print(f"  {t}: var muestral = {r1[t]['var_muestral']:.5f}, "
              f"error relativo = {100 * r1[t]['error_relativo']:.2f} %")

    print("\n" + "=" * 70)
    print("PARTE 2a — Validación de Monte Carlo: P(X(600) > 0.2)")
    print("=" * 70)
    val = validacion(g2)
    print(f"p exacta = {val[0]['p_exacta']:.5f}")
    print(f"{'N':>7} {'p_hat':>8} {'Wilson inf':>10} {'Wilson sup':>10} "
          f"{'semiampl.':>9} {'|error|':>9} {'p en IC':>7}")
    for f in val:
        print(f"{f['N']:>7} {f['p_hat']:>8.5f} {f['wilson_inf']:>10.5f} "
              f"{f['wilson_sup']:>10.5f} {f['semiamplitud']:>9.5f} "
              f"{f['error_abs']:>9.5f} {str(f['p_en_intervalo']):>7}")
    print(f"Pendiente log-log del error: {val[0]['pendiente_error']:.3f}; "
          f"de la semiamplitud: {val[0]['pendiente_semiamplitud']:.3f}")

    print("\n" + "=" * 70)
    print("PARTE 2b — Saturación con c réplicas (N = 1000 trayectorias)")
    print("=" * 70)
    sat = saturacion(g3)
    print(f"{'c':>2} {'8c':>4}   {'P(sat) [Wilson 95%]':<21}"
          f"   {'Tiempo sat. (s) [IC 95%]':<28}   {'Peticiones exceso [IC 95%]':<30}")
    for f in sat:
        print(f"{f['c']:>2} {f['umbral']:>4.0f}"
              f"   {f['p_sat']:.3f} [{f['p_inf']:.3f}, {f['p_sup']:.3f}]"
              f"   {f['tiempo_media']:8.3f} [{f['tiempo_inf']:8.3f}, {f['tiempo_sup']:8.3f}]"
              f"   {f['exceso_media']:9.3f} [{f['exceso_inf']:9.3f}, {f['exceso_sup']:9.3f}]")
    c_rec = decision(sat)
    c_det = c_determinista()
    print(f"\nRéplicas recomendadas (extremo sup. de Wilson < 5 %): c = {c_rec}")
    print(f"Réplicas del análisis determinista (8c >= pico de m(t) = 25): c = {c_det}")

    print("\n" + "=" * 70)
    print("Sensibilidad: duplicar theta o sigma (N = 1000, c = 2..12)")
    print("=" * 70)
    sens = {}
    for etiqueta, th, sg, g in (("2theta", 2 * THETA, SIGMA, g4),
                                ("2sigma", THETA, 2 * SIGMA, g5)):
        filas = saturacion(g, theta=th, sigma=sg, cs=range(2, 13))
        sens[etiqueta] = {"var_estacionaria": sg**2 / (2 * th),
                          "p_sat": {f["c"]: f["p_sat"] for f in filas},
                          "c_recomendado": decision(filas)}
        print(f"{etiqueta}: var. estacionaria = {sg**2 / (2 * th):.4f}; "
              + ", ".join(f"c={f['c']}: {f['p_sat']:.3f}" for f in filas)
              + f"; c recomendado = {decision(filas)}")

    guardar_csv("validacion_montecarlo.csv", val)
    guardar_csv("saturacion_por_replicas.csv", sat)
    with open(DIR_RES / "resumen.json", "w", encoding="utf-8") as f:
        json.dump({"semilla": SEMILLA, "parte1": r1, "validacion": val,
                   "saturacion": sat, "c_recomendado": c_rec,
                   "c_determinista": c_det, "sensibilidad": sens},
                  f, indent=2, ensure_ascii=False)
    print("\nFiguras en ./figuras y tablas en ./resultados")


if __name__ == "__main__":
    main()
