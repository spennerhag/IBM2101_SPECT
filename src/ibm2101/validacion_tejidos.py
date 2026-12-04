"""Parte A (ampliación): validación de las conversiones en materiales que NO se usan para calibrarlas.

La comparación de la Tabla 2 usa mezclas tejido blando–hueso cortical, que es justo lo que supone la
bilineal; por eso ahí la bilineal es exacta "por construcción". Aquí se agregan:
  1. Tejidos ICRU-44 independientes (adiposo, mama, músculo) con las tablas NIST que trae PyTomography.
  2. Agua con contraste yodado (2–20 mg/mL de yodo), un caso clínico frecuente.
  3. Sensibilidad a la energía efectiva real de la CT: el HU "medido" se calcula a E_real ≠ 70 keV,
     pero las conversiones siguen suponiendo 70 keV.

[SUPUESTO] CT monoenergética (como en la Parte A); µ/ρ del yodo de la base de Elam et al. (paquete xraydb),
           porque PyTomography no trae la tabla NIST del yodo.
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

from . import conversiones as cv

# Tejidos ICRU-44 adicionales: nombre en la tabla NIST que trae PyTomography y su densidad [g/cm³].
_NIST_PYT = {"adiposo": ("adipose", 0.95), "mama": ("breast", 1.02), "músculo": ("muscle", 1.05)}


def _tabla_pytomography(nombre):
    import pytomography
    # PyTomography incluye las tablas NIST como archivos de texto (energía [MeV], µ/ρ, µ_en/ρ).
    # Algunas filas traen marcas de bordes de absorción, por eso se toman solo las 3 últimas columnas.
    ruta = os.path.join(os.path.dirname(pytomography.__file__), "data", "NIST_attenuation_data", f"{nombre}.csv")
    with open(ruta) as f:
        filas = [[float(v) for v in ln.split()[-3:]] for ln in f.read().splitlines()[1:] if ln.strip()]
    a = np.array(filas)
    return a[:, 0] * 1000, a[:, 1]          # keV, µ/ρ [cm²/g]


def mu_material(nombre, E_keV):
    """µ [cm⁻¹]: los 4 materiales de conversiones.py o los tejidos ICRU-44 adicionales (log-log)."""
    # Los 4 materiales originales salen de conversiones.py; los nuevos, de las tablas de PyTomography,
    # con la misma interpolación log-log.
    if nombre in cv.MU_RHO:
        return cv.mu_nist(nombre, E_keV)
    tabla, rho = _NIST_PYT[nombre]
    E_t, mr = _tabla_pytomography(tabla)
    return rho * np.exp(np.interp(np.log(E_keV), np.log(E_t), np.log(mr)))


def mu_agua_yodada(mg_ml, E_keV):
    """Agua (1 g/cm³) + yodo [mg/mL]: suma de masas por cm³ × µ/ρ."""
    import xraydb
    # Regla de mezclas: µ = Σ (masa por cm³ de cada componente) × (µ/ρ del componente).
    # 1 g/cm³ de agua + (mg/mL)/1000 g/cm³ de yodo. xraydb recibe la energía en eV.
    return cv.mu_nist("agua", E_keV) + (mg_ml / 1000) * xraydb.mu_elam("I", E_keV * 1000)


# Despachador: un material es un nombre (tejido) o una tupla ('yodo', concentración).
def _mu(m, E):
    if isinstance(m, tuple) and m[0] == "yodo":
        return mu_agua_yodada(m[1], E)
    return mu_material(m, E)


MATERIALES = {"Adiposo": "adiposo", "Mama": "mama", "Músculo": "músculo",
              "Agua + yodo 5 mg/mL": ("yodo", 5), "Agua + yodo 10 mg/mL": ("yodo", 10),
              "Agua + yodo 20 mg/mL": ("yodo", 20)}


def tabla_validacion(E=cv.E_SPECT, E_real=cv.E_CT):
    """Error relativo [%] de µ(E) predicho por cada conversión. El HU se 'mide' a E_real."""
    filas = {}
    for nombre, m in MATERIALES.items():
        # 1) Lo que mediría la CT: HU del material a la energía efectiva REAL de la CT.
        HU = 1000 * (_mu(m, E_real) / cv.mu_nist("agua", E_real) - 1)
        # 2) Lo que debería predecir la conversión: µ verdadero a la energía del SPECT.
        verdad = _mu(m, E)
        fila = {"HU": round(float(HU)), f"µ {E} keV": round(float(verdad), 4)}
        for c, fn in cv.CONVERSIONES.items():
            # 3) Error relativo de cada conversión (que SIEMPRE supone 70 keV, aunque E_real sea otra).
            fila[f"error {c} [%]"] = round(float(100 * (fn(np.array(HU), E) / verdad - 1)), 2)
        filas[nombre] = fila
    return pd.DataFrame(filas).T


def sensibilidad_energia(E=cv.E_SPECT, energias=(60, 65, 70, 75, 80)):
    """Error en hueso cortical y máximo en tejidos blandos si la CT real tiene otra energía efectiva."""
    blandos = ["tejido blando", "adiposo", "mama", "músculo"]
    filas = []
    for Er in energias:
        # HU del hueso cortical si la CT tuviera energía efectiva Er: a menor energía, más fotoeléctrico y más HU.
        HU_h = 1000 * (cv.mu_nist("hueso cortical", Er) / cv.mu_nist("agua", Er) - 1)
        for c, fn in cv.CONVERSIONES.items():
            err_h = 100 * (fn(np.array(HU_h), E) / cv.mu_nist("hueso cortical", E) - 1)
            # Peor error absoluto entre los tejidos blandos para esa misma energía efectiva.
            err_b = max(abs(100 * (fn(np.array(1000 * (mu_material(m, Er) / cv.mu_nist("agua", Er) - 1)), E)
                                   / mu_material(m, E) - 1)) for m in blandos)
            filas.append({"E real [keV]": Er, "conversión": c, "error hueso cortical [%]": round(float(err_h), 1),
                          "máx |error| tejidos blandos [%]": round(float(err_b), 1)})
    return pd.DataFrame(filas)
