"""Modelo directo 2D: transformada de Radon atenuada discretizada (proyección directa y matriz rala H_µ).

Código trasladado sin cambios de ciencia desde el notebook de avance (celda B.1).

[SUPUESTO] 2D (un corte), colimador ideal (haces paralelos sin PSF), sin dispersión (scatter).
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.ndimage import map_coordinates

# Geometría de adquisición (igual para todos los experimentos):
# 60 ángulos en 360°, detector de 96 bins de 4 mm, rayos muestreados en [-R, R] cm.
GEO = dict(n_ang=60, n_bins=96, bin_cm=0.4, R=19.2)
ANGULOS = 2 * np.pi * np.arange(GEO['n_ang']) / GEO['n_ang']


def muestras_rayos(theta, pix, N, sub=1):
    """Puntos de muestreo (fila, columna) de todos los rayos de un ángulo; paso dt = pix/2."""
    dt = pix / 2
    s_bins = (np.arange(GEO['n_bins']) - (GEO['n_bins'] - 1) / 2) * GEO['bin_cm']
    s = (s_bins[:, None] + ((np.arange(sub) + 0.5) / sub - 0.5)[None, :] * GEO['bin_cm']).ravel()  # sub-rayos por bin
    t = np.arange(-GEO['R'] + dt / 2, GEO['R'], dt)              # posiciones a lo largo del rayo
    d = np.array([np.cos(theta), np.sin(theta)])                  # dirección de viaje hacia el detector
    n = np.array([-np.sin(theta), np.cos(theta)])                 # eje del detector
    x = s[:, None] * n[0] + t[None, :] * d[0]
    y = s[:, None] * n[1] + t[None, :] * d[1]
    return y / pix + (N - 1) / 2, x / pix + (N - 1) / 2, dt


def supervivencia(mu_muestras, dt):
    """exp(-∫ µ desde cada muestra hasta el detector): suma acumulada hacia adelante menos media celda."""
    integral = (np.cumsum(mu_muestras[:, ::-1], axis=1)[:, ::-1] - mu_muestras / 2) * dt
    return np.exp(-integral)


def proyectar(f, mu, pix, sub=1):
    """Proyección directa g = ∫ f · exp(-∫µ), sin armar matriz. Se usa para SIMULAR los datos."""
    N = f.shape[0]
    g = np.zeros((GEO['n_ang'], GEO['n_bins']))
    for a, th in enumerate(ANGULOS):
        fr, fc, dt = muestras_rayos(th, pix, N, sub)
        fm = map_coordinates(f, [fr, fc], order=1, cval=0)
        A = 1.0 if mu is None else supervivencia(map_coordinates(mu, [fr, fc], order=1, cval=0), dt)
        g[a] = (fm * A).sum(1).reshape(GEO['n_bins'], sub).mean(1) * dt
    return g


def matriz_sistema(mu, pix, N):
    """Matriz rala H_µ (filas = rayos, columnas = píxeles). mu=None → sin atenuación. Se usa para RECONSTRUIR."""
    filas, cols, vals = [], [], []
    for a, th in enumerate(ANGULOS):
        fr, fc, dt = muestras_rayos(th, pix, N)
        A = np.ones_like(fr) if mu is None else supervivencia(map_coordinates(mu, [fr, fc], order=1, cval=0), dt)
        r0, c0 = np.floor(fr).astype(int), np.floor(fc).astype(int)
        dr, dc = fr - r0, fc - c0
        fila_rayo = a * GEO['n_bins'] + np.arange(GEO['n_bins'])[:, None] + 0 * fr.astype(int)
        for oi, oj, w in [(0, 0, (1 - dr) * (1 - dc)), (1, 0, dr * (1 - dc)), (0, 1, (1 - dr) * dc), (1, 1, dr * dc)]:
            rr, cc = r0 + oi, c0 + oj
            ok = (rr >= 0) & (rr < N) & (cc >= 0) & (cc < N) & (w > 0)
            filas.append(fila_rayo[ok]); cols.append((rr * N + cc)[ok]); vals.append((w * A * dt)[ok])
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(filas), np.concatenate(cols))),
                         shape=(GEO['n_ang'] * GEO['n_bins'], N * N))
