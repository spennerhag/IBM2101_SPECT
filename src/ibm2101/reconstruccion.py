"""Reconstrucción 2D: OSEM con matriz rala y corrección de Chang.

Código trasladado sin cambios de ciencia desde el notebook de avance (celda B.4).

[SUPUESTO] Chang con µ0 = µ del agua a la energía de emisión, uniforme dentro del contorno del cuerpo,
           y contorno tomado de la CT (HU > -500). Un Chang "sin CT" real estimaría el contorno desde la
           emisión. Se aplica sobre la reconstrucción OSEM sin corrección (Chang de orden 0, post-reconstrucción).
"""
from __future__ import annotations

import math

import numpy as np

from .proyector import GEO, matriz_sistema


def subconjuntos(n_sub):
    """Índices de filas de H de cada subconjunto: ángulos m, m+n_sub, m+2·n_sub, ..."""
    return [np.concatenate([np.arange(a * GEO['n_bins'], (a + 1) * GEO['n_bins'])
                            for a in range(m, GEO['n_ang'], n_sub)]) for m in range(n_sub)]


def osem(H, g, n_iter=15, n_sub=6, f0=None, devolver_historia=False):
    """OSEM: f ← f / (H_Sᵀ1) · H_Sᵀ (g_S / H_S f), para cada subconjunto S de ángulos.

    Con n_sub=1 es MLEM. Devuelve la imagen N×N (y, si se pide, la imagen tras cada iteración).
    """
    N = math.isqrt(H.shape[1])
    g = g.ravel().astype(float)
    filas = subconjuntos(n_sub)
    Hs = [H[idx] for idx in filas]
    sens = [Hm.T @ np.ones(Hm.shape[0]) for Hm in Hs]
    f = np.ones(H.shape[1]) if f0 is None else np.asarray(f0, float).ravel().copy()
    historia = []
    for _ in range(n_iter):
        for Hm, idx, s in zip(Hs, filas, sens):
            f = np.where(s > 0, f / np.maximum(s, 1e-12) * (Hm.T @ (g[idx] / np.maximum(Hm @ f, 1e-12))), 0)
        if devolver_historia:
            historia.append(f.reshape(N, N).copy())
    return (f.reshape(N, N), historia) if devolver_historia else f.reshape(N, N)


def factor_chang(cuerpo, mu0, pix):
    """c(x) = (1/N_θ) Σ_θ exp(-µ0 ℓ_θ(x)) = (H_µ0ᵀ1)(x) / (H_0ᵀ1)(x) dentro del cuerpo; 1 fuera."""
    N = cuerpo.shape[0]
    H0 = matriz_sistema(None, pix, N)
    Hc = matriz_sistema(cuerpo * mu0, pix, N)
    c = np.where(cuerpo.ravel(), (Hc.T @ np.ones(Hc.shape[0])) / np.maximum(H0.T @ np.ones(H0.shape[0]), 1e-12), 1)
    return c.reshape(N, N)


def chang(f_sin_corr, c_chang, cuerpo):
    """Chang post-reconstrucción: divide la imagen sin corrección por el factor de supervivencia medio."""
    return np.where(cuerpo, f_sin_corr / c_chang, 0)
