"""Figuras de las Partes A y B. Cada función dibuja, guarda en results/ y devuelve la figura.

Mismo contenido que las figuras del notebook de avance. Las comparaciones de imágenes usan una única
escala de intensidades por figura (exigencia de la pauta).
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from . import conversiones as cv
from .fantoma import N, PIX, a_grilla_gruesa
from .proyector import GEO

# Carpeta donde se guardan todas las figuras (relativa a la raíz del repositorio).
RESULTS = Path('results')

# Un color fijo por método para que todas las figuras del informe sean consistentes.
COLORES = {'Sin corrección': '#999999', 'Chang': '#bbbbbb', 'Escalamiento': '#d62728',
           'Bilineal': '#1f77b4', 'Logarítmica': '#2ca02c', 'µ real': '#000000'}


def _guardar(fig, nombre, carpeta=None):
    carpeta = Path(carpeta or RESULTS)
    # Crea la carpeta si no existe y guarda la figura a 150 dpi, recortando márgenes en blanco.
    carpeta.mkdir(parents=True, exist_ok=True)
    fig.savefig(carpeta / nombre, dpi=150, bbox_inches='tight')
    return fig


def fig_conversiones(E=cv.E_SPECT, carpeta=None):
    HU_v, mu_v = cv.familia_verdad(E)
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.3))
    # Panel izquierdo: µ predicho vs HU (curvas); panel derecho: error relativo de cada conversión.
    ax[0].plot(HU_v, mu_v, 'k-', lw=3, alpha=0.35, label='Verdad (NIST, mezclas)')
    for nombre, fn in cv.CONVERSIONES.items():
        ax[0].plot(HU_v, fn(HU_v, E), '--', color=COLORES[nombre], label=nombre)
        ax[1].plot(HU_v, 100 * (fn(HU_v, E) / mu_v - 1), color=COLORES[nombre], label=nombre)
    # Marcadores en los materiales puros de la tabla NIST.
    for m, mk in [('pulmón', 'o'), ('tejido blando', 's'), ('hueso cortical', '^')]:
        ax[0].plot(cv.HU_de(cv.mu_nist(m, cv.E_CT)), cv.mu_nist(m, E), 'k' + mk, ms=7)
    ax[0].set_xlabel('HU (CT a 70 keV)'); ax[0].set_ylabel(f'µ a {E} keV [cm⁻¹]'); ax[0].set_title('Conversiones HU → µ')
    ax[0].legend()
    ax[1].axhline(0, color='k', lw=0.8); ax[1].set_xlim(-900, HU_v.max()); ax[1].set_ylim(-5, 40)
    ax[1].set_xlabel('HU (CT a 70 keV)'); ax[1].set_ylabel('Error relativo de µ [%]')
    ax[1].set_title('Error de cada conversión vs NIST'); ax[1].legend()
    fig.tight_layout()
    return _guardar(fig, 'A_conversiones_HU_mu.png', carpeta)


def fig_fantoma_mu_maps(escena, carpeta=None):
    ext, mu_real = escena['extent'], escena['mu_real']
    fig, ax = plt.subplots(1, 6, figsize=(20, 3.4))
    ax[0].imshow(a_grilla_gruesa(escena['f_fino']), origin='lower', extent=ext, cmap='magma'); ax[0].set_title('Actividad real f')
    ax[1].imshow(escena['HU_ct'], origin='lower', extent=ext, cmap='gray', vmin=-1000, vmax=1500); ax[1].set_title('CT [HU]')
    ax[2].imshow(mu_real, origin='lower', extent=ext, cmap='gray', vmax=0.25); ax[2].set_title(f"µ real {escena['E']} keV")
    for a_, k in zip(ax[3:], cv.CONVERSIONES):
        # Mapa de error relativo de µ píxel a píxel; se anula fuera del cuerpo (µ ≈ 0) para no dividir por cero.
        err = 100 * (escena['mu_maps'][k] - mu_real) / np.maximum(mu_real, 1e-3) * (mu_real > 0.02)
        im = a_.imshow(err, origin='lower', extent=ext, cmap='RdBu_r', vmin=-40, vmax=40)
        a_.set_title(f'Error µ: {k} [%]')
    fig.colorbar(im, ax=ax[3:], fraction=0.02)
    for a_ in ax:
        a_.set_xticks([]); a_.set_yticks([])
    return _guardar(fig, 'B_fantoma_y_mu_maps.png', carpeta)


def fig_sinograma(sim, carpeta=None):
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
    L = GEO['n_bins'] * GEO['bin_cm'] / 2
    ax[0].imshow(sim['datos'][0], aspect='auto', cmap='gray_r', extent=[-L, L, 360, 0])
    ax[0].set_xlabel('s [cm]'); ax[0].set_ylabel('θ [°]'); ax[0].set_title('Sinograma simulado (con ruido Poisson)')
    # Un perfil del sinograma (ángulo 0°): la brecha entre "sin" y "con" atenuación son los fotones perdidos.
    ax[1].plot(sim['g_sin_atenuacion'][0], label='sin atenuación')
    ax[1].plot(sim['g_ideal'][0], label='con atenuación'); ax[1].plot(sim['datos'][0][0], '.', ms=3, label='con ruido')
    ax[1].set_xlabel('bin del detector'); ax[1].set_ylabel('cuentas'); ax[1].set_title('Proyección a θ = 0°'); ax[1].legend()
    fig.tight_layout()
    return _guardar(fig, 'B_sinograma.png', carpeta)


def fig_reconstrucciones(B, carpeta=None):
    f_verdad, ext = B['sim']['f_verdad'], B['escena']['extent']
    # Misma escala de color en todos los paneles para que las diferencias de intensidad sean comparables.
    vmax = f_verdad.max() * 0.8          # misma escala de intensidades para todos los paneles
    fig, ax = plt.subplots(1, 7, figsize=(21, 3.3))
    ax[0].imshow(f_verdad, origin='lower', extent=ext, cmap='magma', vmin=0, vmax=vmax); ax[0].set_title('Verdad')
    for a_, k in zip(ax[1:], B['metodos']):
        im = a_.imshow(B['recs'][0][k], origin='lower', extent=ext, cmap='magma', vmin=0, vmax=vmax); a_.set_title(k)
    for a_ in ax:
        a_.set_xticks([]); a_.set_yticks([])
    fig.colorbar(im, ax=ax, fraction=0.012, label='cuentas / píxel')
    return _guardar(fig, 'B_reconstrucciones.png', carpeta)


def fig_perfiles(B, carpeta=None):
    f_verdad, recs = B['sim']['f_verdad'], B['recs']
    c = (np.arange(N) - (N - 1) / 2) * PIX
    # Fila que pasa por la lesión hepática (y = 2,5 cm) y columna que pasa por la vértebra (x = 0).
    fila_h = np.argmin(np.abs(c - 2.5)); col_v = np.argmin(np.abs(c - 0.0))
    fig, ax = plt.subplots(1, 2, figsize=(13, 3.8))
    for k, estilo in zip(['Verdad'] + B['metodos'], ['k-', ':', '-.', '--', '--', '--', '-']):
        # Se promedian las realizaciones de ruido para ver el sesgo sin el ruido de una sola realización.
        img = f_verdad if k == 'Verdad' else np.mean([r[k] for r in recs], axis=0)
        lw = 2 if k in ('Verdad', 'µ real') else 1.3
        ax[0].plot(c, img[fila_h], estilo, label=k, lw=lw)
        ax[1].plot(c, img[:, col_v], estilo, label=k, lw=lw)
    ax[0].set_title('Perfil horizontal por la lesión hepática (y = 2.5 cm)'); ax[0].set_xlabel('x [cm]')
    ax[1].set_title('Perfil vertical por la vértebra (x = 0)'); ax[1].set_xlabel('y [cm]'); ax[1].set_xlim(-11, 0)
    ax[0].legend(fontsize=8); ax[0].set_ylabel('actividad (media de realizaciones)')
    fig.tight_layout()
    return _guardar(fig, 'B_perfiles.png', carpeta)


def fig_resumen_lesiones(B, carpeta=None):
    res = B['res']
    metodos_barra = ['Sin corrección', 'Chang', 'Escalamiento', 'Bilineal', 'Logarítmica']
    fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
    for a_, v in zip(ax, ['Lesión hepática', 'Lesión ósea']):
        # Barras: media de la diferencia vs µ real; barras de error: desviación estándar entre realizaciones.
        g_ = res.groupby('metodo')[f'Δ vs µreal {v}']
        a_.bar(metodos_barra, g_.mean().reindex(metodos_barra), yerr=g_.std().reindex(metodos_barra), capsize=4,
               color=[COLORES[m] for m in metodos_barra])
        a_.axhline(0, color='k', lw=0.8); a_.set_title(v); a_.set_ylabel('Diferencia vs µ real [%]')
        a_.tick_params(axis='x', rotation=25)
    fig.tight_layout()
    return _guardar(fig, 'B_resumen_lesiones.png', carpeta)
