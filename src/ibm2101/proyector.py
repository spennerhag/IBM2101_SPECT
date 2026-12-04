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
    # Cada rayo se muestrea en puntos separados dt = medio píxel (integración numérica tipo Riemann).
    dt = pix / 2
    # Posición de cada bin sobre el detector [cm], centrada en 0.
    s_bins = (np.arange(GEO['n_bins']) - (GEO['n_bins'] - 1) / 2) * GEO['bin_cm']
    s = (s_bins[:, None] + ((np.arange(sub) + 0.5) / sub - 0.5)[None, :] * GEO['bin_cm']).ravel()  # sub-rayos por bin
    t = np.arange(-GEO['R'] + dt / 2, GEO['R'], dt)              # posiciones a lo largo del rayo
    d = np.array([np.cos(theta), np.sin(theta)])                  # dirección de viaje hacia el detector
    n = np.array([-np.sin(theta), np.cos(theta)])                 # eje del detector
    # Punto (x, y) = s·n + t·d: s elige el rayo (bin) y t avanza a lo largo de él.
    # Resultado: una matriz [rayos × muestras] de coordenadas.
    x = s[:, None] * n[0] + t[None, :] * d[0]
    y = s[:, None] * n[1] + t[None, :] * d[1]
    # Se pasa de cm a índices (fila, columna) de la imagen para poder interpolar con map_coordinates.
    return y / pix + (N - 1) / 2, x / pix + (N - 1) / 2, dt


def supervivencia(mu_muestras, dt):
    """exp(-∫ µ desde cada muestra hasta el detector): suma acumulada hacia adelante menos media celda."""
    # Para cada muestra, ∫µ desde ella hasta el detector = suma de las muestras que quedan "adelante".
    # Invertir el eje ([:, ::-1]), hacer cumsum y volver a invertir da esa suma acumulada hacia adelante.
    # Se resta media celda porque el fotón nace en el centro de la muestra, no en su borde.
    integral = (np.cumsum(mu_muestras[:, ::-1], axis=1)[:, ::-1] - mu_muestras / 2) * dt
    # Probabilidad de que el fotón llegue al detector sin interactuar (ley de Beer-Lambert).
    return np.exp(-integral)


def proyectar(f, mu, pix, sub=1):
    """Proyección directa g = ∫ f · exp(-∫µ), sin armar matriz. Se usa para SIMULAR los datos."""
    N = f.shape[0]
    g = np.zeros((GEO['n_ang'], GEO['n_bins']))
    for a, th in enumerate(ANGULOS):
        fr, fc, dt = muestras_rayos(th, pix, N, sub)
        # Actividad interpolada (bilineal) en cada muestra de cada rayo.
        fm = map_coordinates(f, [fr, fc], order=1, cval=0)
        # Factor de atenuación de cada muestra (1 si no hay atenuación).
        A = 1.0 if mu is None else supervivencia(map_coordinates(mu, [fr, fc], order=1, cval=0), dt)
        # Transformada de Radon atenuada: suma a lo largo del rayo de actividad × supervivencia × dt.
        # Si hay sub-rayos por bin, se promedian (simula el ancho finito del bin).
        g[a] = (fm * A).sum(1).reshape(GEO['n_bins'], sub).mean(1) * dt
    return g


def matriz_sistema(mu, pix, N):
    """Matriz rala H_µ (filas = rayos, columnas = píxeles). mu=None → sin atenuación. Se usa para RECONSTRUIR."""
    # Se arma la matriz en formato "coordenadas" (fila, columna, valor) y al final se comprime a CSR.
    # H_µ[i, j] = contribución del píxel j a la medición del rayo i, con la atenuación ya incluida.
    filas, cols, vals = [], [], []
    for a, th in enumerate(ANGULOS):
        fr, fc, dt = muestras_rayos(th, pix, N)
        A = np.ones_like(fr) if mu is None else supervivencia(map_coordinates(mu, [fr, fc], order=1, cval=0), dt)
        # Interpolación bilineal: cada muestra reparte su peso entre los 4 píxeles vecinos,
        # con pesos según su distancia (dr, dc) a la esquina (r0, c0).
        r0, c0 = np.floor(fr).astype(int), np.floor(fc).astype(int)
        dr, dc = fr - r0, fc - c0
        # Índice de fila de H para cada rayo de este ángulo (los ángulos se apilan uno tras otro).
        fila_rayo = a * GEO['n_bins'] + np.arange(GEO['n_bins'])[:, None] + 0 * fr.astype(int)
        for oi, oj, w in [(0, 0, (1 - dr) * (1 - dc)), (1, 0, dr * (1 - dc)), (0, 1, (1 - dr) * dc), (1, 1, dr * dc)]:
            rr, cc = r0 + oi, c0 + oj
            # Se descartan los vecinos que caen fuera de la imagen o con peso cero.
            ok = (rr >= 0) & (rr < N) & (cc >= 0) & (cc < N) & (w > 0)
            filas.append(fila_rayo[ok]); cols.append((rr * N + cc)[ok]); vals.append((w * A * dt)[ok])
    # Las entradas repetidas (mismo rayo y píxel) se suman automáticamente al construir la matriz rala.
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(filas), np.concatenate(cols))),
                         shape=(GEO['n_ang'] * GEO['n_bins'], N * N))
