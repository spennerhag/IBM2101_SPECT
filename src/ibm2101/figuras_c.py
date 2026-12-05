"""Figuras de la ampliación de la Parte A y de la Parte C. Guardan en results/ (mismo estilo que figuras.py)."""
from __future__ import annotations

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from . import conversiones as cv
from . import validacion_tejidos as V
from .figuras import COLORES, _guardar

# Se reutilizan los colores de la Parte B y se agregan los de esta parte; color por tipo de VOI para la desalineación.
COLORES = {**COLORES, "Chang": "#9467bd", "Fabricante": "#000000"}
GRUPOS = {"hígado": "#2ca02c", "riñón": "#1f77b4", "bazo": "#9467bd", "lesión": "#d62728"}


def fig_validacion(E=cv.E_SPECT, carpeta=None):
    """(a) error en tejidos independientes y con contraste; (b) sensibilidad a la energía efectiva."""
    t = V.tabla_validacion(E)
    s = V.sensibilidad_energia(E)
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.3))
    # Panel (a): curvas = materiales de referencia (como en la Parte A); puntos = materiales independientes.
    HU_v, mu_v = cv.familia_verdad(E)
    for c, fn in cv.CONVERSIONES.items():
        # Curva tenue de cada conversión sobre las mezclas, y encima sus puntos de prueba (o = tejido, cuadrado = yodo).
        ax[0].plot(HU_v, 100 * (fn(HU_v, E) / mu_v - 1), color=COLORES[c], lw=1, alpha=.4)
        for nombre, fila in t.iterrows():
            mk = "s" if "yodo" in nombre else "o"
            ax[0].plot(fila["HU"], fila[f"error {c} [%]"], mk, color=COLORES[c], ms=6)
        ax[0].plot([], [], color=COLORES[c], label=c)
    ax[0].plot([], [], "ko", label="tejidos ICRU-44"); ax[0].plot([], [], "ks", label="agua + yodo 5–20 mg/mL")
    ax[0].axhline(0, color="k", lw=.6); ax[0].set_xlim(-900, 1700); ax[0].set_ylim(-8, 48)
    ax[0].set_xlabel("HU (CT a 70 keV)"); ax[0].set_ylabel(f"Error relativo de µ({E} keV) [%]")
    ax[0].set_title("(a) Materiales que no se usan para calibrar"); ax[0].legend(fontsize=8)
    for c in cv.CONVERSIONES:
        # Panel (b): error en hueso cortical según la energía efectiva real de la CT, una curva por conversión.
        g = s[s["conversión"] == c]
        ax[1].plot(g["E real [keV]"], g["error hueso cortical [%]"], "-o", color=COLORES[c], label=f"{c}: hueso cortical")
    g = s[s["conversión"] == "Escalamiento"]
    ax[1].plot(g["E real [keV]"], g["máx |error| tejidos blandos [%]"], "k--", label="máx. tejidos blandos (las 3)")
    ax[1].axhline(0, color="k", lw=.6)
    ax[1].set_xlabel("Energía efectiva real de la CT [keV] (las conversiones suponen 70 keV)")
    ax[1].set_ylabel("Error relativo de µ [%]"); ax[1].set_title("(b) Sensibilidad a la energía efectiva")
    ax[1].legend(fontsize=8)
    fig.tight_layout()
    return _guardar(fig, "A_validacion_tejidos.png", carpeta)


def fig_mu_maps(d, k, carpeta=None):
    keys = ["Escalamiento", "Logarítmica", "Bilineal", "Fabricante"]
    fig, ax = plt.subplots(2, 4, figsize=(14, 7))
    # Fila superior: los 4 mapas µ; fila inferior: diferencia con el del fabricante en % de µ_agua.
    ref = d["mu_Fabricante"].astype(np.float32)
    for j, key in enumerate(keys):
        mu = d[f"mu_{key}"].astype(np.float32)
        ax[0, j].imshow(mu[:, :, k].T, cmap="gray", vmin=0, vmax=0.25); ax[0, j].set_title(f"µ {key}")
        if key != "Fabricante":
            im = ax[1, j].imshow(100 * (mu - ref)[:, :, k].T / cv.mu_nist("agua", cv.E_SPECT), cmap="RdBu_r", vmin=-20, vmax=20)
            ax[1, j].set_title(f"{key} − fabricante")
    ax[1, 3].imshow(d["HU"][:, :, k].T.astype(np.float32), cmap="gray", vmin=-300, vmax=1200); ax[1, 3].set_title("CT [HU]")
    for a in ax.ravel():
        a.axis("off")
    fig.colorbar(im, ax=ax[1, :3], shrink=.8).set_label("diferencia [% de µ del agua a 208 keV]")
    return _guardar(fig, "C_mu_maps.png", carpeta)


def fig_reconstrucciones(d, k, cx, carpeta=None, pct=99.5):
    """Corte axial (por los riñones) y coronal de 4 métodos, con UNA sola escala de intensidades."""
    keys = ["Sin corrección", "Chang", "Bilineal", "Fabricante"]
    cu = d["cuerpo"].astype(bool)
    # Recorte al contorno del cuerpo (para no mostrar la camilla ni el aire).
    xs, ys = np.where(cu.any(axis=(1, 2)))[0], np.where(cu.any(axis=(0, 2)))[0]
    x0, x1, y0, y1 = xs.min(), xs.max() + 1, ys.min(), ys.max() + 1
    # Escala común para los 4 paneles (percentil 99,5 de la referencia), como exige la pauta para comparar
    # imágenes: así se ve directamente que "sin corrección" tiene ~5 veces menos cuentas que las corregidas.
    vmax = np.percentile(d["rec_Fabricante"][cu], pct)
    fig, ax = plt.subplots(2, 4, figsize=(15, 6.2), gridspec_kw={"height_ratios": [1, .9]})
    for j, key in enumerate(keys):
        img = d[f"rec_{key}"]
        im = ax[0, j].imshow(img[x0:x1, y0:y1, k].T, cmap="magma", vmin=0, vmax=vmax)
        # Línea punteada: dónde se toma el corte coronal (fila inferior).
        ax[0, j].axhline(cx - y0, color="w", lw=.4, ls=":")
        ax[0, j].set_title(key)
        ax[1, j].imshow(img[x0:x1, cx, :].T, cmap="magma", vmin=0, vmax=vmax, origin="lower", aspect="auto")
    for a in ax.ravel():
        a.axis("off")
    fig.tight_layout()
    fig.colorbar(im, ax=ax, fraction=0.015, pad=0.01, label="cuentas / vóxel (misma escala en todos los paneles)")
    return _guardar(fig, "C_reconstrucciones.png", carpeta)


def fig_vois(tv, carpeta=None):
    grupos = ["hígado", "riñón", "bazo", "lesión"]
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.3), gridspec_kw={"width_ratios": [1, 2.2]})
    # Panel (a) aparte porque la escala de "sin corrección" (~−80 %) aplastaría a las demás barras.
    # Barras = media sobre VOIs y tiempos; barras de error = mínimo y máximo.
    g = tv.groupby("grupo")["Δ Sin corrección [%]"]
    m = np.array([g.mean()[x] for x in grupos])
    ax[0].bar(grupos, m, color=COLORES["Sin corrección"],
              yerr=[m - np.array([g.min()[x] for x in grupos]), np.array([g.max()[x] for x in grupos]) - m], capsize=4)
    ax[0].axhline(0, color="k", lw=.6); ax[0].set_ylabel("Diferencia vs µ del fabricante [%]")
    ax[0].set_title("(a) Sin corrección")
    w, x = .2, np.arange(4)
    for i, k in enumerate(["Chang", "Escalamiento", "Logarítmica", "Bilineal"]):
        g = tv.groupby("grupo")[f"Δ {k} [%]"]
        m = np.array([g.mean()[q] for q in grupos])
        lo, hi = m - np.array([g.min()[q] for q in grupos]), np.array([g.max()[q] for q in grupos]) - m
        ax[1].bar(x + (i - 1.5) * w, m, w, yerr=[lo, hi], capsize=3, color=COLORES[k], label=k)
    ax[1].set_xticks(x); ax[1].set_xticklabels(grupos); ax[1].axhline(0, color="k", lw=.6)
    ax[1].set_ylabel("Diferencia vs µ del fabricante [%]")
    ax[1].set_title("(b) Con corrección (media y rango, 2 pacientes × 4 tiempos)"); ax[1].legend(fontsize=8)
    fig.tight_layout()
    return _guardar(fig, "C_vois.png", carpeta)


def fig_desalineacion(td, carpeta=None):
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.2), sharey=True)
    for i, (col, otro, xl, tit) in enumerate([
            ("dz", "dy", "Desplazamiento cráneo-caudal de la CT [mm] (+ = craneal)", "(a) Cráneo-caudal (respiración)"),
            ("dy", "dz", "Desplazamiento antero-posterior de la CT [mm] (+ = posterior)", "(b) Antero-posterior")]):
        # Cada panel muestra los desplazamientos en un solo eje (el otro en 0). Se agrega el punto (0, 0 %)
        # para que cada curva pase por el caso alineado.
        sub = td[(td[otro] == 0) & (td.dx == 0)]
        for (p, v), g in sub.groupby(["paciente", "VOI"]):
            g = pd.concat([g, pd.DataFrame([{col: 0, "cambio [%]": 0.0}])]).sort_values(col)
            ax[i].plot(g[col], g["cambio [%]"], "-o" if str(p) == "4" else "--s", ms=3, lw=1.1,
                       color=GRUPOS[g["grupo"].dropna().iloc[0]], alpha=.85)
        ax[i].axhline(0, color="k", lw=.6); ax[i].set_xlabel(xl, fontsize=9); ax[i].set_title(tit)
    ax[0].set_ylabel("Cambio de actividad en la VOI [%]")
    h = [Line2D([], [], color=c, label=g) for g, c in GRUPOS.items()]
    h += [Line2D([], [], color="k", marker="o", ms=3, label="paciente 4"),
          Line2D([], [], color="k", ls="--", marker="s", ms=3, label="paciente 6")]
    ax[0].legend(handles=h, fontsize=8, ncol=2)
    fig.tight_layout()
    return _guardar(fig, "C_desalineacion.png", carpeta)
