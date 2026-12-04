"""Métricas por VOI y tablas de resumen (Parte B).

1. Sesgo respecto de la verdad: 100 (f̄_VOI / f̄_VOI^verdad − 1).
2. Diferencia respecto de la reconstrucción con µ real: 100 (f̄_VOI / f̄_VOI^µreal − 1). Aísla el efecto del
   µ-map porque ambas reconstrucciones comparten volumen parcial, convergencia y realización de ruido.
3. NRMSE global dentro del cuerpo (contorno de la CT): ‖f − f^verdad‖₂ / ‖f^verdad‖₂.
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def media_voi(img, voi):
    # Actividad media dentro de la máscara booleana de la VOI.
    return img[voi].mean()


def tabla_metricas(recs, f_verdad, voi, cuerpo, metodos, referencia='µ real'):
    """Una fila por (realización, método) con NRMSE, sesgo y Δ vs referencia en cada VOI."""
    filas = []
    for r_i, rec in enumerate(recs):
        for k in metodos:
            fila = dict(realizacion=r_i, metodo=k,
                        # Error global: norma de la diferencia con la verdad, relativa a la norma de la verdad (solo dentro del cuerpo).
                        NRMSE_pct=100 * np.linalg.norm((rec[k] - f_verdad)[cuerpo]) / np.linalg.norm(f_verdad[cuerpo]))
            for v, mask in voi.items():
                # Sesgo absoluto: incluye el efecto del µ-map MÁS volumen parcial, convergencia y ruido.
                fila[f'sesgo {v}'] = 100 * (media_voi(rec[k], mask) / media_voi(f_verdad, mask) - 1)
                # Diferencia con la reconstrucción con µ real: como comparten todo lo demás, aísla el efecto del µ-map.
                fila[f'Δ vs µreal {v}'] = 100 * (media_voi(rec[k], mask) / media_voi(rec[referencia], mask) - 1)
            filas.append(fila)
    return pd.DataFrame(filas)


def tabla_media_de(res, cols, metodos):
    """Texto 'media ± DE' sobre las realizaciones de ruido."""
    m = res.groupby('metodo')[cols].mean().reindex(metodos)
    s = res.groupby('metodo')[cols].std().reindex(metodos)
    return m.round(1).astype(str) + ' ± ' + s.round(1).astype(str)
