"""Parte A: coeficientes de atenuación de referencia (NIST) y las tres conversiones HU → µ.

Código trasladado sin cambios de ciencia desde el notebook de avance (celdas A.1–A.3).

[SUPUESTO] CT monoenergética a E_CT = 70 keV.
[SUPUESTO] Pulmón: composición ICRU-44 de tejido pulmonar con densidad 0,26 g/cm³ (inflado);
           NIST tabula 1,05 g/cm³ (tejido sin aire).
[SUPUESTO] Hueso trabecular = mezcla 30 % hueso cortical + 70 % tejido blando (fracción de volumen).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------------------------------
# 1) Datos de referencia
# ---------------------------------------------------------------------------------------------------
# NIST tabula µ/ρ (coeficiente de atenuación MÁSICO, cm²/g) en energías discretas. Para obtener el
# coeficiente LINEAL µ [cm⁻¹], que es el que aparece en exp(−∫µ dl), se multiplica por la densidad ρ.
# Energía [keV] y µ/ρ [cm²/g], columna "µ/ρ" de las tablas NIST X-Ray Mass Attenuation Coefficients
# (Hubbell y Seltzer), materiales ICRU-44.
E_TABLA = np.array([50, 60, 80, 100, 150, 200, 300])
MU_RHO = {
    'agua':           [0.2269, 0.2059, 0.1837, 0.1707, 0.1505, 0.1370, 0.1186],
    'tejido blando':  [0.2264, 0.2048, 0.1823, 0.1693, 0.1492, 0.1358, 0.1175],
    # El hueso cae mucho más rápido con la energía que el agua (0,42 → 0,13): a baja energía domina el
    # efecto fotoeléctrico (∝ Z³), que es fuerte en el Ca y el P; a alta energía domina Compton.
    'hueso cortical': [0.4242, 0.3148, 0.2229, 0.1855, 0.1480, 0.1309, 0.1113],
    'pulmón':         [0.2270, 0.2053, 0.1826, 0.1695, 0.1493, 0.1359, 0.1177],
}
DENSIDAD = {'agua': 1.00, 'tejido blando': 1.06, 'hueso cortical': 1.92, 'pulmón': 0.26}   # g/cm³

E_CT = 70        # keV, energía efectiva de la CT (el espectro real de rayos X se resume en una sola energía)
E_SPECT = 208    # keV, fotopico de Lu-177 (Tc-99m: 140)


def mu_nist(material, E_keV, densidad=None):
    """µ [cm⁻¹] a la energía E, interpolando µ/ρ linealmente en escala log-log."""
    # Se puede pasar otra densidad (p. ej. pulmón más o menos inflado); si no, se usa la tabulada.
    rho = DENSIDAD[material] if densidad is None else densidad
    # La atenuación varía como una potencia de la energía, así que en escala log-log es casi una recta:
    # se interpola ln(µ/ρ) contra ln(E) y se vuelve con exp. Luego µ = ρ · µ/ρ.
    return rho * np.exp(np.interp(np.log(E_keV), np.log(E_TABLA), np.log(MU_RHO[material])))


def HU_de(mu70):
    """Definición de las unidades Hounsfield a la energía de la CT."""
    # HU = 1000 (µ − µ_agua)/µ_agua: agua → 0, aire → −1000, hueso cortical → ~1600 a 70 keV.
    return 1000 * (mu70 / mu_nist('agua', E_CT) - 1)


def tabla_nist():
    """Tabla de referencia: densidad, µ a 70/140/208 keV y HU de cada material."""
    # Una fila por material (el .T traspone el DataFrame para que los materiales queden como filas).
    return pd.DataFrame({m: {'ρ [g/cm³]': DENSIDAD[m],
                             'µ 70 keV': mu_nist(m, 70), 'µ 140 keV': mu_nist(m, 140), 'µ 208 keV': mu_nist(m, 208),
                             'HU (70 keV)': HU_de(mu_nist(m, 70))} for m in MU_RHO}).T


# ---------------------------------------------------------------------------------------------------
# 2) Las tres conversiones HU → µ(E)
# ---------------------------------------------------------------------------------------------------
def parametros_conversion(E):
    # Las conversiones solo necesitan dos materiales "ancla": agua y hueso cortical, a 70 keV y a E.
    p = dict(muw70=mu_nist('agua', E_CT), muwE=mu_nist('agua', E),
             mub70=mu_nist('hueso cortical', E_CT), mubE=mu_nist('hueso cortical', E))
    p['HU_hueso'] = HU_de(p['mub70'])                    # HU del hueso cortical (≈ 1594)
    # Exponentes de la ley de potencia µ ∝ E^b, despejados de los dos puntos (70 keV, E):
    #   b = ln(µ_E/µ_70) / ln(E/70). El del hueso (≈ −0,65) es más negativo que el del agua (≈ −0,33).
    p['b_agua'] = np.log(p['muwE'] / p['muw70']) / np.log(E / E_CT)
    p['b_hueso'] = np.log(p['mubE'] / p['mub70']) / np.log(E / E_CT)
    return p


def conv_escalamiento(HU, E):
    """Escalamiento simple respecto del agua: µ_E = µ_agua,E (1 + HU/1000)."""
    p = parametros_conversion(E)
    # Supone que "cuánto más denso que el agua" es igual a 70 keV y a E: solo reescala por el agua.
    # np.clip(..., 0, None) evita µ negativos (por ruido de la CT bajo −1000 HU).
    return np.clip(p['muwE'] * (1 + HU / 1000), 0, None)


def conv_bilineal(HU, E):
    """Bilineal: recta del agua para HU ≤ 0 y recta agua–hueso cortical para HU > 0.

    [SUPUESTO] Quiebre en HU = 0 y punto de hueso = hueso cortical NIST (HU ≈ 1594 a 70 keV).
    """
    p = parametros_conversion(E)
    # Tramo HU > 0: recta que pasa por el agua (HU = 0, µ = µ_agua,E) y por el hueso cortical
    # (HU = HU_hueso, µ = µ_hueso,E). Su pendiente es menor que la del escalamiento porque a E el hueso
    # atenúa, relativo al agua, mucho menos de lo que sugiere su HU medido a 70 keV.
    tramo_hueso = p['muwE'] + HU * (p['mubE'] - p['muwE']) / p['HU_hueso']
    # Tramo HU ≤ 0 (aire–agua): igual al escalamiento. np.where elige vóxel a vóxel.
    return np.clip(np.where(HU <= 0, p['muwE'] * (1 + HU / 1000), tramo_hueso), 0, None)


def conv_logaritmica(HU, E, b_unico=False):
    """Extrapolación logarítmica en energía: µ_E = µ_70 (E/70)^b, con b interpolado según el HU.

    [SUPUESTO] b se interpola linealmente entre b_agua (HU ≤ 0) y b_hueso (HU ≥ HU del hueso cortical).
    Con b_unico=True (b = b_agua para todo vóxel) es idéntica al escalamiento.
    """
    p = parametros_conversion(E)
    if b_unico:
        b = p['b_agua']
    else:
        # Fracción "de hueso" del vóxel según su HU (0 en agua, 1 en hueso cortical), y b proporcional.
        b = p['b_agua'] + (p['b_hueso'] - p['b_agua']) * np.clip(HU / p['HU_hueso'], 0, 1)
    # Paso 1: µ a 70 keV directamente de la definición de HU.
    mu70 = np.clip(p['muw70'] * (1 + HU / 1000), 0, None)
    # Paso 2: llevar µ de 70 keV a E con la ley de potencia.
    return mu70 * (E / E_CT) ** b


# Diccionario para recorrer las tres conversiones con un mismo bucle (nombre → función).
CONVERSIONES = {'Escalamiento': conv_escalamiento, 'Bilineal': conv_bilineal, 'Logarítmica': conv_logaritmica}


# ---------------------------------------------------------------------------------------------------
# 3) Materiales de prueba (µ verdadero conocido) para medir el error de cada conversión
# ---------------------------------------------------------------------------------------------------
def familia_verdad(E):
    """Materiales con µ verdadero conocido: pulmón de densidad variable y mezclas tejido blando + hueso.

    Devuelve (HU a 70 keV, µ verdadero a E), ordenados por HU.
    """
    rho = np.linspace(0.02, 1.05, 60)        # pulmón desde casi aire hasta tejido pulmonar compacto
    w = np.linspace(0.0, 1.0, 60)            # fracción de hueso cortical en la mezcla
    # µ a 70 keV (para calcular el HU que "vería" la CT) ...
    mu70 = np.concatenate([mu_nist('pulmón', E_CT, rho),
                           (1 - w) * mu_nist('tejido blando', E_CT) + w * mu_nist('hueso cortical', E_CT)])
    # ... y µ verdadero a E (lo que la conversión debería predecir). Las mezclas son lineales en µ.
    muE = np.concatenate([mu_nist('pulmón', E, rho),
                          (1 - w) * mu_nist('tejido blando', E) + w * mu_nist('hueso cortical', E)])
    HU = HU_de(mu70)
    orden = np.argsort(HU)                   # ordenar por HU para poder graficar como curva
    return HU[orden], muE[orden]


def materiales_prueba(E):
    """Tabla A: error relativo de µ [%] de cada conversión en cuatro materiales representativos."""
    mats = {'Pulmón (0.26 g/cm³)': ('pulmón', None, 0),
            'Tejido blando': ('tejido blando', None, 0),
            'Hueso trabecular (w=0.3)': (None, None, 0.3),
            'Hueso cortical': ('hueso cortical', None, 0)}
    filas = {}
    for nombre, (m, rho, w) in mats.items():
        if m is None:   # mezcla tejido blando + hueso
            mu70 = (1 - w) * mu_nist('tejido blando', E_CT) + w * mu_nist('hueso cortical', E_CT)
            muE = (1 - w) * mu_nist('tejido blando', E) + w * mu_nist('hueso cortical', E)
        else:
            mu70, muE = mu_nist(m, E_CT), mu_nist(m, E)
        HU = HU_de(mu70)                     # lo que mediría la CT
        fila = {'HU': round(float(HU)), f'µ NIST {E} keV': round(float(muE), 4)}
        for c, fn in CONVERSIONES.items():
            # Error relativo [%] = 100 (µ predicho / µ verdadero − 1): positivo = la conversión sobreestima.
            fila[f'error {c} [%]'] = round(float(100 * (fn(np.array(HU), E) / muE - 1)), 2)
        filas[nombre] = fila
    return pd.DataFrame(filas).T
