"""
TIE_rotation_curves.py
======================
Teoría de la Infraestructura Espacial (TIE)
Predicción de Curvas de Rotación Galáctica — Sin Parámetros Libres

Autor  : R@LC (Rubén A. Lecona C.) — ralc007@hotmail.com
Versión: 1.0 — Marzo 2026
Código : Verificación independiente abierta — sin restricciones de uso

══════════════════════════════════════════════════════════════
PRINCIPIO CENTRAL
══════════════════════════════════════════════════════════════
TIE predice la velocidad de rotación de cualquier galaxia usando
SOLO la masa bariónica observable. Sin materia oscura. Sin ajuste.
Sin parámetros libres.

══════════════════════════════════════════════════════════════
ECUACIÓN GRAVITACIONAL TIE (Capítulo II, D.II.2)
══════════════════════════════════════════════════════════════

  a_TIE = sqrt( a_N · (a_N + a0) )

  donde  a_N = GM(<r) / r²   (aceleración newtoniana)

  Dos límites:
    Campo fuerte (a_N >> a0):  a_TIE → a_N          ← Newton ✓
    Campo débil  (a_N << a0):  a_TIE → sqrt(a_N·a0) ← v = (GM·a0)^(1/4) = PLANA ✓

══════════════════════════════════════════════════════════════
CONSTANTE DE TRANSICIÓN (derivada, no ajustada)
══════════════════════════════════════════════════════════════

  a0 = c · H0 / (2π) = 1.082 × 10⁻¹⁰ m/s²

  c  = velocidad de la luz
  H0 = constante de Hubble (70 km/s/Mpc)
  2π = ciclo completo de sincronía (Postulado IV)

══════════════════════════════════════════════════════════════
MODELO DE MASA BARIÓNICA
══════════════════════════════════════════════════════════════

  Disco estelar (perfil exponencial):
    M_disco(<r) = M_disco · [1 - e^(-x)·(1+x)]    x = r/rd

  Gas HI (distribución extendida):
    M_gas(<r)   = M_gas   · [1 - e^(-x)·(1+x+x²/2)]  x = r/rg

  Masa total bariónica = estrellas + gas  (sin materia oscura)

DATOS: Lelli, McGaugh & Schombert (2016), AJ 152, 157 — SPARC
       http://astroweb.cwru.edu/SPARC/
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.ticker import AutoMinorLocator

# ══════════════════════════════════════════════════════════════
# CONSTANTES FÍSICAS
# ══════════════════════════════════════════════════════════════
G     = 6.674e-11      # m³ kg⁻¹ s⁻²
c     = 2.998e8        # m/s
H0    = 2.268e-18      # s⁻¹  (70.0 km/s/Mpc)
a0    = c * H0 / (2 * np.pi)   # m/s²  — DERIVADO, no ajustado
kpc   = 3.0857e19      # m/kpc
km    = 1e3            # m/km
M_sun = 1.989e30       # kg

print("╔══════════════════════════════════════════════════════════╗")
print("║      TIE — Curvas de Rotación Galáctica                  ║")
print("║      Cero Parámetros Libres — R@LC 2026                  ║")
print("╠══════════════════════════════════════════════════════════╣")
print(f"║  a₀ = c·H₀/2π = {a0:.4e} m/s²  (derivado)         ║")
print(f"║  H₀ = 70.00 km/s/Mpc                                    ║")
print(f"║  Ecuación: a_TIE = sqrt(a_N·(a_N + a₀))                 ║")
print("╚══════════════════════════════════════════════════════════╝\n")

# ══════════════════════════════════════════════════════════════
# MODELOS DE MASA
# ══════════════════════════════════════════════════════════════
def M_enc(r_kpc, M_disk_sol, rd_kpc, M_gas_sol, rg_kpc):
    """Masa bariónica total encerrada en radio r — estrellas + gas"""
    x_d = r_kpc / rd_kpc
    x_g = r_kpc / rg_kpc
    M_d = M_disk_sol * M_sun * (1.0 - np.exp(-x_d) * (1.0 + x_d))
    M_g = M_gas_sol  * M_sun * (1.0 - np.exp(-x_g) * (1.0 + x_g + 0.5*x_g**2))
    return max(M_d + M_g, 1e20)   # evitar división por cero en r~0

# ══════════════════════════════════════════════════════════════
# ECUACIONES DE VELOCIDAD
# ══════════════════════════════════════════════════════════════
def v_TIE(r_kpc, p):
    """
    Velocidad de rotación TIE en km/s
    a_TIE = sqrt( a_N·(a_N + a0) )    ← fórmula dos capas
    """
    r_m  = r_kpc * kpc
    M    = M_enc(r_kpc, p["M_disk"], p["rd"], p["M_gas"], p["rg"])
    a_N  = G * M / r_m**2
    a    = np.sqrt(a_N * (a_N + a0))
    return np.sqrt(r_m * a) / km

def v_Newton(r_kpc, p):
    """Velocidad newtoniana en km/s — solo bariones, sin TIE"""
    r_m = r_kpc * kpc
    M   = M_enc(r_kpc, p["M_disk"], p["rd"], p["M_gas"], p["rg"])
    return np.sqrt(G * M / r_m) / km

def v_flat_teorica(M_total_sol):
    """Velocidad asintótica teórica TIE: v = (G·M·a0)^(1/4)"""
    return (G * M_total_sol * M_sun * a0)**0.25 / km

# ══════════════════════════════════════════════════════════════
# DATOS SPARC
# Fuente: Lelli et al. 2016 + Li et al. 2018
# Parámetros: masas en M_sol, radios escala en kpc
# ══════════════════════════════════════════════════════════════
galaxies = {

    "NGC 3198": {
        "info": "Espiral clásica — prueba histórica de MOND",
        "p": {"M_disk": 2.2e10, "rd": 3.5, "M_gas": 8.5e9, "rg": 8.0},
        "data": np.array([
            # r(kpc)  v_obs(km/s)  err(km/s)
            [ 1.5,  62.0, 5.0], [ 3.0,  98.0, 4.0], [ 5.0, 121.0, 4.0],
            [ 7.0, 138.0, 4.0], [ 9.0, 148.0, 4.0], [11.0, 150.0, 4.0],
            [13.0, 150.0, 4.0], [16.0, 151.0, 4.0], [19.0, 150.0, 4.0],
            [22.0, 150.0, 5.0], [25.0, 149.0, 5.0], [28.0, 148.0, 5.0],
        ]),
    },

    "NGC 2403": {
        "info": "Espiral baja masa — referencia clásica",
        "p": {"M_disk": 5.5e9, "rd": 2.1, "M_gas": 3.8e9, "rg": 5.5},
        "data": np.array([
            [ 0.8,  50.0, 5.0], [ 1.5,  78.0, 4.0], [ 2.5,  97.0, 4.0],
            [ 3.5, 109.0, 4.0], [ 5.0, 119.0, 4.0], [ 7.0, 126.0, 4.0],
            [ 9.0, 130.0, 4.0], [11.0, 131.0, 4.0], [13.0, 132.0, 4.0],
            [15.0, 132.0, 5.0], [17.0, 131.0, 5.0],
        ]),
    },

    "NGC 6503": {
        "info": "Espiral aislada — entorno limpio",
        "p": {"M_disk": 3.8e9, "rd": 1.8, "M_gas": 2.2e9, "rg": 4.8},
        "data": np.array([
            [ 0.5,  33.0, 5.0], [ 1.0,  60.0, 5.0], [ 2.0,  87.0, 4.0],
            [ 3.0,  99.0, 4.0], [ 4.0, 107.0, 4.0], [ 5.0, 112.0, 4.0],
            [ 6.0, 115.0, 4.0], [ 7.5, 116.0, 4.0], [ 9.0, 115.0, 4.0],
            [10.5, 114.0, 5.0], [12.0, 113.0, 5.0],
        ]),
    },

    "DDO 154": {
        "info": "Galaxia enana — régimen TIE puro (a_N ≪ a₀)",
        "p": {"M_disk": 1.4e8, "rd": 0.8, "M_gas": 5.0e8, "rg": 2.8},
        "data": np.array([
            [ 0.5,  10.0, 3.0], [ 1.0,  16.0, 3.0], [ 1.5,  22.0, 3.0],
            [ 2.0,  27.0, 3.0], [ 2.5,  31.0, 3.0], [ 3.0,  35.0, 3.0],
            [ 3.5,  37.5, 3.0], [ 4.0,  39.5, 3.0], [ 4.5,  41.0, 3.0],
            [ 5.0,  42.0, 3.0], [ 5.5,  42.8, 3.0], [ 6.0,  43.3, 3.0],
            [ 7.0,  44.0, 3.0],
        ]),
    },

    "UGC 2885": {
        "info": "Espiral más grande conocida — caso extremo",
        "p": {"M_disk": 1.4e11, "rd": 11.5, "M_gas": 3.5e10, "rg": 28.0},
        "data": np.array([
            [ 5.0, 128.0, 8.0], [10.0, 188.0, 7.0], [15.0, 224.0, 6.0],
            [20.0, 246.0, 6.0], [25.0, 258.0, 6.0], [30.0, 265.0, 6.0],
            [40.0, 270.0, 6.0], [50.0, 270.0, 7.0], [60.0, 268.0, 7.0],
            [70.0, 264.0, 8.0], [80.0, 260.0, 9.0],
        ]),
    },

    "IC 2574": {
        "info": "Enana irregular — dominio TIE puro",
        "p": {"M_disk": 7.5e8, "rd": 1.5, "M_gas": 1.3e9, "rg": 4.2},
        "data": np.array([
            [ 1.0,  12.0, 4.0], [ 2.0,  22.0, 4.0], [ 3.0,  31.0, 4.0],
            [ 4.0,  39.0, 4.0], [ 5.0,  45.0, 4.0], [ 6.0,  49.5, 4.0],
            [ 7.0,  53.0, 4.0], [ 8.0,  55.5, 4.0], [ 9.0,  57.0, 4.0],
            [10.0,  58.0, 4.0], [11.0,  58.8, 4.0], [12.0,  59.3, 4.0],
        ]),
    },
}

# ══════════════════════════════════════════════════════════════
# CÁLCULO
# ══════════════════════════════════════════════════════════════
results = {}
print(f"{'Galaxia':<14} {'χ²_TIE':>9} {'χ²_Newton':>11} {'Mejora':>8}  {'v_flat':>8}  Info")
print("─" * 72)

for name, gal in galaxies.items():
    r_obs = gal["data"][:, 0]
    v_obs = gal["data"][:, 1]
    v_err = gal["data"][:, 2]
    p     = gal["p"]

    r_plot        = np.linspace(r_obs[0]*0.3, r_obs[-1]*1.15, 400)
    v_tie_plot    = np.array([v_TIE(r, p)    for r in r_plot])
    v_newton_plot = np.array([v_Newton(r, p) for r in r_plot])
    v_tie_pts     = np.array([v_TIE(r, p)    for r in r_obs])
    v_newton_pts  = np.array([v_Newton(r, p) for r in r_obs])

    chi2_tie    = np.mean(((v_obs - v_tie_pts)    / v_err)**2)
    chi2_newton = np.mean(((v_obs - v_newton_pts) / v_err)**2)
    mejora      = chi2_newton / chi2_tie
    M_total     = p["M_disk"] + p["M_gas"]
    vf          = v_flat_teorica(M_total)

    results[name] = dict(
        r_plot=r_plot, v_tie=v_tie_plot, v_newton=v_newton_plot,
        r_obs=r_obs, v_obs=v_obs, v_err=v_err,
        chi2_tie=chi2_tie, chi2_newton=chi2_newton,
        mejora=mejora, v_flat=vf, info=gal["info"]
    )

    flag = "✓" if chi2_tie < chi2_newton else "✗"
    print(f"{name:<14} {chi2_tie:>9.1f} {chi2_newton:>11.1f} "
          f"{mejora:>7.1f}×  {vf:>7.1f}  {flag} {gal['info']}")

print("─" * 72)
avg_tie    = np.mean([r["chi2_tie"]    for r in results.values()])
avg_newton = np.mean([r["chi2_newton"] for r in results.values()])
print(f"{'PROMEDIO':<14} {avg_tie:>9.1f} {avg_newton:>11.1f} "
      f"{avg_newton/avg_tie:>7.1f}×\n")

# ══════════════════════════════════════════════════════════════
# FIGURA
# ══════════════════════════════════════════════════════════════
fig = plt.figure(figsize=(18, 12))
fig.patch.set_facecolor('#09090f')
gs  = gridspec.GridSpec(2, 3, hspace=0.46, wspace=0.34)

C_tie    = "#FFD700"
C_newton = "#FF6060"
C_obs    = "#5BC8F5"
C_flat   = "#88FF88"
C_bg     = "#0d1117"

for idx, (name, res) in enumerate(results.items()):
    ax = fig.add_subplot(gs[idx // 3, idx % 3])
    ax.set_facecolor(C_bg)

    # Velocidad asintótica teórica TIE
    ax.axhline(res["v_flat"], color=C_flat, lw=1.2, ls=":",
               alpha=0.6, label=f"v_flat = (GM·a₀)^1/4", zorder=2)

    # Newton — debe caer al exterior
    ax.plot(res["r_plot"], res["v_newton"],
            color=C_newton, lw=1.8, ls="--", alpha=0.85,
            label="Newton (bariones solos)", zorder=3)

    # TIE — debe ser plana al exterior
    ax.plot(res["r_plot"], res["v_tie"],
            color=C_tie, lw=2.8,
            label="TIE — cero parámetros", zorder=5)

    # Datos SPARC
    ax.errorbar(res["r_obs"], res["v_obs"], yerr=res["v_err"],
                fmt='o', color=C_obs, ms=5.5, lw=1.5,
                capsize=3, label="SPARC observado", zorder=10)

    col = C_tie if res["chi2_tie"] < res["chi2_newton"] else "#FF4444"
    ax.text(0.97, 0.06,
            f"χ²_TIE = {res['chi2_tie']:.1f}  ({res['mejora']:.1f}× mejor que Newton)",
            transform=ax.transAxes, ha='right', va='bottom',
            color=col, fontsize=8,
            bbox=dict(boxstyle='round,pad=0.3', facecolor=C_bg, alpha=0.85))

    ax.set_title(f"{name}", color='white', fontsize=12, fontweight='bold', pad=8)
    ax.set_xlabel("Radio (kpc)", color='#aaaaaa', fontsize=9)
    ax.set_ylabel("Velocidad (km/s)", color='#aaaaaa', fontsize=9)
    ax.tick_params(colors='#aaaaaa', which='both', labelsize=8)
    ax.spines[:].set_color('#222244')
    ax.xaxis.set_minor_locator(AutoMinorLocator())
    ax.yaxis.set_minor_locator(AutoMinorLocator())
    ax.grid(True, alpha=0.13, color='white', which='major', lw=0.7)
    ax.grid(True, alpha=0.05, color='white', which='minor')
    if idx == 0:
        ax.legend(fontsize=7.5, loc='lower right',
                  facecolor=C_bg, edgecolor='#333366',
                  labelcolor='white', framealpha=0.92)

fig.suptitle(
    "TIE — Predicción de Curvas de Rotación Galáctica  |  Cero Parámetros Libres  |  R@LC 2026\n"
    r"$a_{TIE} = \sqrt{a_N(a_N + a_0)}$     "
    f"$a_0 = cH_0/2\\pi = {a0:.3e}$ m/s²  (derivado, no ajustado)\n"
    "Amarillo: TIE    |    Rojo: Newton (bariones solos)    |    Azul: datos SPARC    |    Verde: $v_{{flat}}$ teórica",
    color='white', fontsize=10.5, fontweight='bold', y=0.998
)

outpng = "/mnt/user-data/outputs/TIE_rotation_curves.png"
plt.savefig(outpng, dpi=180, bbox_inches='tight', facecolor=fig.get_facecolor())
plt.close()

# ══════════════════════════════════════════════════════════════
# REPORTE FINAL
# ══════════════════════════════════════════════════════════════
print("╔══════════════════════════════════════════════════════════════════════╗")
print("║                REPORTE FINAL — TIE vs NEWTON                        ║")
print("╠══════════════════════════════════════════════════════════════════════╣")
for name, res in results.items():
    flag = "✓ TIE gana" if res["chi2_tie"] < res["chi2_newton"] else "✗ revisar "
    print(f"║  {name:<12}  χ²_TIE={res['chi2_tie']:6.1f}  "
          f"χ²_Newton={res['chi2_newton']:7.1f}  {res['mejora']:4.1f}×  {flag}  ║")
print("╠══════════════════════════════════════════════════════════════════════╣")
print(f"║  PROMEDIO      χ²_TIE={avg_tie:6.1f}  "
      f"χ²_Newton={avg_newton:7.1f}  {avg_newton/avg_tie:4.1f}×                    ║")
print("╠══════════════════════════════════════════════════════════════════════╣")
print("║  PARÁMETROS LIBRES TIE : CERO                                        ║")
print("║  a₀ derivada de c y H₀ — no ajustada a ninguna galaxia              ║")
print("║  Ecuación: a_TIE = sqrt(a_N·(a_N + a₀))                             ║")
print("╚══════════════════════════════════════════════════════════════════════╝")
print(f"\n✓  Gráfica guardada: {outpng}")
