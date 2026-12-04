"""Fantoma 2D (corte abdominal a nivel hepático) y µ verdadero a partir de su composición.

Código trasladado sin cambios de ciencia desde el notebook de avance (celda B.2).

[SUPUESTO] Fantoma geométrico de elipses: cuerpo de tejido blando, hígado, bases pulmonares, vértebra
           (cuerpo trabecular w=0,30 con anillo cortical) y dos lesiones (hepática y ósea).
[SUPUESTO] Verdad en grilla fina 192×192 (2 mm); reconstrucción y CT en grilla gruesa 96×96 (4 mm),
           obtenida por promedio de bloques 2×2 (volumen parcial). Esto evita el "inverse crime".
"""
from __future__ import annotations

import numpy as np
from scipy.ndimage import binary_erosion

from .conversiones import CONVERSIONES, E_CT, HU_de, mu_nist

N_FINO, PIX_FINO = 192, 0.2      # grilla de la "verdad" [px, cm]
N, PIX = 96, 0.4                 # grilla de reconstrucción (y de la CT)


# Máscara booleana de una elipse de centro (cx, cy) y semiejes (ax, ay) [cm].
def elipse(X, Y, cx, cy, ax, ay):
    return ((X - cx) / ax) ** 2 + ((Y - cy) / ay) ** 2 <= 1


def fantoma(Np, pix):
    """Devuelve (actividad relativa f, fracción de hueso cortical w, dict de máscaras)."""
    # Coordenadas [cm] del centro de cada píxel, con el origen en el centro de la imagen.
    c = (np.arange(Np) - (Np - 1) / 2) * pix
    X, Y = np.meshgrid(c, c)                     # X = columnas, Y = filas (cm)
    m = {}
    # Geometría del corte abdominal (todas las medidas en cm). Cada región es una máscara booleana.
    # El cuerpo es una elipse de 32 × 22 cm; las bases pulmonares quedan en la parte posterior.
    m['cuerpo'] = elipse(X, Y, 0, 0, 16, 11)
    m['pulmón'] = (elipse(X, Y, -10, -5.5, 3.5, 2.5) | elipse(X, Y, 10, -5.5, 3.5, 2.5)) & m['cuerpo']
    m['hígado'] = elipse(X, Y, -4, 2.5, 7, 5)
    m['vértebra'] = elipse(X, Y, 0, -6.5, 1.8, 1.8)
    # Anillo cortical = vértebra menos su interior (el interior es hueso trabecular).
    m['cortical'] = m['vértebra'] & ~elipse(X, Y, 0, -6.5, 1.5, 1.5)
    m['lesión hepática'] = elipse(X, Y, -6, 2.5, 1.5, 1.5)
    m['lesión ósea'] = elipse(X, Y, 0, -6.5, 1.0, 1.0)
    # Composición: fracción de hueso cortical (w) y de pulmón; el resto del cuerpo es tejido blando
    w_hueso = np.where(m['cortical'], 1.0, np.where(m['vértebra'], 0.30, 0.0))
    # Actividad relativa (unidades arbitrarias; luego se escala a cuentas)
    # Actividad: fondo 1 en todo el cuerpo y valores mayores donde el radiofármaco se concentra
    # (hígado ×4, lesiones ×15–20), imitando la captación de un análogo de somatostatina.
    f = 1.0 * m['cuerpo']
    f[m['pulmón']] = 0.3; f[m['hígado']] = 4.0; f[m['vértebra']] = 1.0
    f[m['lesión hepática']] = 20.0; f[m['lesión ósea']] = 15.0
    return f, w_hueso, m


def mu_de(w_hueso, m, E):
    """µ verdadero a la energía E, a partir de la composición."""
    # Fuera del cuerpo µ = 0 (aire).
    mu = np.zeros_like(w_hueso)
    blando = m['cuerpo'] & ~m['pulmón']
    # Dentro del cuerpo (salvo pulmón): mezcla lineal tejido blando–hueso según la fracción w de cada píxel.
    mu[blando] = (1 - w_hueso[blando]) * mu_nist('tejido blando', E) + w_hueso[blando] * mu_nist('hueso cortical', E)
    mu[m['pulmón']] = mu_nist('pulmón', E)
    return mu


def a_grilla_gruesa(img):
    """Promedio de bloques 2×2 (simula el tamaño de píxel mayor)."""
    # reshape agrupa los píxeles finos en bloques 2×2 y mean los promedia: de 192×192 a 96×96.
    # El promedio reproduce el efecto de volumen parcial de un píxel más grande.
    return img.reshape(N, 2, N, 2).mean((1, 3))


def construir_escena(E):
    """Fantoma, CT simulada, µ-maps (real y de cada conversión) y VOIs en la grilla gruesa.

    VOI: solo píxeles completamente dentro de cada región; el hígado y el tejido blando se erosionan
    (2 y 3 iteraciones) para alejarse de los bordes.
    """
    # 1) La verdad se construye en la grilla fina (2 mm).
    f_fino, w_fino, M_fino = fantoma(N_FINO, PIX_FINO)
    mu_fino_E = mu_de(w_fino, M_fino, E)
    mu_real = a_grilla_gruesa(mu_fino_E)                             # µ verdadero en la grilla de reconstrucción
    # 2) CT simulada: µ a 70 keV en la grilla gruesa, convertido a HU (como lo vería el tomógrafo).
    HU_ct = HU_de(a_grilla_gruesa(mu_de(w_fino, M_fino, E_CT)))      # lo que "mediría" la CT
    # Fuera del cuerpo la CT marca aire.
    HU_ct[a_grilla_gruesa(M_fino['cuerpo'].astype(float)) == 0] = -1000
    # 3) Un µ-map por método: el real y el que produce cada conversión a partir de la CT simulada.
    mu_maps = {'µ real': mu_real, **{k: fn(HU_ct, E) for k, fn in CONVERSIONES.items()}}

    # 4) VOIs: fracción de cada región en cada píxel grueso; solo se usan píxeles 100 % dentro
    # (== 1) para que el volumen parcial de los bordes no contamine la métrica.
    frac = {k: a_grilla_gruesa(v.astype(float)) for k, v in M_fino.items()}
    voi = {'Lesión hepática': frac['lesión hepática'] == 1,
           'Lesión ósea': frac['lesión ósea'] == 1,
           'Hígado (fondo)': binary_erosion((frac['hígado'] == 1) & (frac['lesión hepática'] == 0), iterations=2),
           'Tejido blando': binary_erosion((frac['cuerpo'] == 1) & (frac['hígado'] == 0) & (frac['pulmón'] == 0)
                                           & (frac['vértebra'] == 0), iterations=3)}
    return dict(E=E, f_fino=f_fino, w_fino=w_fino, M_fino=M_fino, mu_fino_E=mu_fino_E, mu_real=mu_real,
                HU_ct=HU_ct, mu_maps=mu_maps, voi=voi, extent=[-N * PIX / 2, N * PIX / 2, -N * PIX / 2, N * PIX / 2])
