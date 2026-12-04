"""Verificaciones del código (informe §2.1.5b). Cada función devuelve una fila con el valor medido, la
tolerancia y si pasa. main.ipynb las muestra en una tabla y tests/ las ejecuta con pytest.

V1  Matriz H_µ vs proyección directa sobre la misma imagen (dos implementaciones independientes del
    mismo modelo): deben coincidir a precisión de máquina.
V2  Identidad algebraica: la logarítmica con un único b = b_agua es exactamente el escalamiento.
V3  Las conversiones son exactas en sus puntos de anclaje (agua; y agua + hueso cortical en bilineal y
    logarítmica).
V4  Chang en un disco uniforme: el factor c(r) calculado con la matriz coincide con la integral analítica
    c(r) = (1/2π) ∫ exp(-µ ℓ(r,θ)) dθ,  ℓ = -r cosθ + sqrt(R² - r² sin²θ).
V5  MLEM conserva las cuentas: tras una iteración completa, Σ (H f) = Σ g.
V6  OSEM con datos consistentes sin ruido (mismo H) recupera las medias de las regiones del objeto.
V7  Con µ real y datos sin ruido simulados en la grilla fina, la reconstrucción del fantoma recupera la
    actividad de las regiones grandes (hígado, tejido blando). Las lesiones pequeñas conservan un sesgo
    positivo por el desajuste de grillas (fina vs gruesa), que no depende del µ-map; se informa su valor.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import conversiones as cv
from .fantoma import N, PIX, a_grilla_gruesa, construir_escena
from .proyector import matriz_sistema, proyectar
from .reconstruccion import factor_chang, osem


# Formato común de cada verificación: qué se midió, cuánto dio, cuánto se tolera y si pasa.
def _fila(id_, descripcion, valor, tolerancia, pasa, unidad=''):
    return dict(id=id_, verificacion=descripcion, valor=valor, tolerancia=tolerancia, unidad=unidad, pasa=bool(pasa))


def v1_matriz_vs_proyeccion(escena=None):
    e = escena or construir_escena(cv.E_SPECT)
    f_g = a_grilla_gruesa(e['f_fino'])
    # Dos caminos independientes para el mismo modelo físico: multiplicar por la matriz H_µ
    # versus proyectar directamente. Si el código está bien, deben dar lo mismo (hasta redondeo).
    H = matriz_sistema(e['mu_real'], PIX, N)
    directa = proyectar(f_g, e['mu_real'], PIX)
    err = np.abs(H @ f_g.ravel() - directa.ravel()).max() / directa.max()
    return _fila('V1', 'Matriz H_µ vs proyección directa (máx. dif. relativa)', err, 1e-12, err < 1e-12)


def v2_log_b_unico_igual_escalamiento():
    HU = np.linspace(-1000, 3000, 401)
    # Si el exponente b es el del agua para todo vóxel, la logarítmica se reduce algebraicamente al escalamiento.
    err = np.abs(cv.conv_logaritmica(HU, cv.E_SPECT, b_unico=True) - cv.conv_escalamiento(HU, cv.E_SPECT)).max()
    return _fila('V2', 'Logarítmica con b único = escalamiento (máx. dif.)', err, 1e-12, err < 1e-12, 'cm⁻¹')


def v3_anclajes():
    E = cv.E_SPECT
    agua, hueso = cv.mu_nist('agua', E), cv.mu_nist('hueso cortical', E)
    HU_h = cv.HU_de(cv.mu_nist('hueso cortical', cv.E_CT))
    # Por construcción, cada conversión debe dar exactamente el µ del agua en HU = 0 y (bilineal y
    # logarítmica) el del hueso cortical en su HU: son sus puntos de calibración.
    errs = [abs(cv.conv_escalamiento(np.array(0.0), E) / agua - 1),
            abs(cv.conv_bilineal(np.array(0.0), E) / agua - 1), abs(cv.conv_bilineal(np.array(HU_h), E) / hueso - 1),
            abs(cv.conv_logaritmica(np.array(0.0), E) / agua - 1), abs(cv.conv_logaritmica(np.array(HU_h), E) / hueso - 1)]
    err = max(errs)
    return _fila('V3', 'Conversiones exactas en agua y hueso cortical (máx. error relativo)', err, 1e-12, err < 1e-12)


def chang_analitico(r, R, mu, n=3600):
    # Distancia ℓ(r, θ) desde un punto a radio r hasta el borde de un disco de radio R, en la dirección θ
    # (geometría de la cuerda); el factor de Chang exacto es el promedio de exp(−µ ℓ) sobre θ.
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    ell = -r * np.cos(th) + np.sqrt(R ** 2 - (r * np.sin(th)) ** 2)
    return np.exp(-mu * ell).mean()


def v4_chang_disco(R=10.0, mu0=None, radios=(0, 2, 4, 6, 8, 9), tol_pct=1.0):
    mu0 = cv.mu_nist('agua', cv.E_SPECT) if mu0 is None else mu0
    c = (np.arange(N) - (N - 1) / 2) * PIX
    X, Y = np.meshgrid(c, c)
    # Factor de Chang calculado con nuestro código sobre un disco de agua, comparado con la fórmula analítica
    # en varios radios (centro → borde).
    cf = factor_chang(X ** 2 + Y ** 2 <= R ** 2, mu0, PIX)
    i0 = np.argmin(np.abs(c))
    errs = []
    for r in radios:
        j = np.argmin(np.abs(c - r))
        errs.append(100 * (cf[i0, j] / chang_analitico(np.hypot(c[j], c[i0]), R, mu0) - 1))
    err = float(np.max(np.abs(errs)))
    return _fila('V4', f'Factor de Chang vs analítico, disco R={R:g} cm (máx. |error|)', err, tol_pct, err < tol_pct, '%')


def _disco_prueba():
    c = (np.arange(N) - (N - 1) / 2) * PIX
    X, Y = np.meshgrid(c, c)
    disco = X ** 2 + Y ** 2 <= 10 ** 2
    f = np.where(disco, 1.0, 0)
    # Objeto de prueba: disco uniforme con una zona "caliente" 4 veces más activa, dentro de un medio que atenúa.
    f[(X - 3) ** 2 + Y ** 2 < 4] = 4
    H = matriz_sistema(np.where(disco, cv.mu_nist('agua', cv.E_SPECT), 0), PIX, N)
    return X, Y, f, H


def v5_mlem_conserva_cuentas():
    _, _, f, H = _disco_prueba()
    # Datos perfectos (sin ruido) generados con la misma matriz: MLEM debe conservar el total de cuentas
    # después de cada iteración (propiedad matemática del algoritmo EM).
    g = H @ f.ravel()
    r = osem(H, g, n_iter=1, n_sub=1)
    err = abs((H @ r.ravel()).sum() / g.sum() - 1)
    return _fila('V5', 'MLEM conserva las cuentas: |Σ Hf / Σ g − 1|', err, 1e-10, err < 1e-10)


def v6_osem_recupera_disco(n_iter=50, tol_pct=1.0):
    X, Y, f, H = _disco_prueba()
    # Con datos consistentes y suficientes iteraciones, OSEM debe recuperar la actividad de cada zona.
    r = osem(H, H @ f.ravel(), n_iter=n_iter, n_sub=6)
    zonas = {'caliente': (X - 3) ** 2 + Y ** 2 < 1, 'fondo': (X + 5) ** 2 + Y ** 2 < 4}
    err = max(abs(100 * (r[z].mean() / f[z].mean() - 1)) for z in zonas.values())
    return _fila('V6', f'OSEM {n_iter}×6 sin ruido recupera medias de un disco atenuante (máx. |error|)',
                 err, tol_pct, err < tol_pct, '%')


def v7_mu_real_recupera_fantoma(escena=None, n_iter=15, tol_pct=1.0):
    from .simulacion import preparar_reconstruccion, simular_datos
    e = escena or construir_escena(cv.E_SPECT)
    # Prueba del pipeline completo de la Parte B sin ruido y con el µ verdadero: el único error que debería
    # quedar es el de discretización (grilla fina vs gruesa).
    sim = simular_datos(e, n_real=0)
    H = preparar_reconstruccion(e)['H']['µ real']
    r = osem(H, sim['g_ideal'], n_iter, 6)
    sesgo = {k: 100 * (r[v].mean() / sim['f_verdad'][v].mean() - 1) for k, v in e['voi'].items()}
    err = max(abs(sesgo['Hígado (fondo)']), abs(sesgo['Tejido blando']))
    fila = _fila('V7', 'µ real sin ruido recupera hígado y tejido blando del fantoma (máx. |sesgo|)',
                 err, tol_pct, err < tol_pct, '%')
    fila['detalle'] = ', '.join(f'{k}: {v:+.2f} %' for k, v in sesgo.items())
    return fila


def todas(escena=None):
    """Tabla con todas las verificaciones (≈ 5 s en CPU)."""
    e = escena or construir_escena(cv.E_SPECT)
    filas = [v1_matriz_vs_proyeccion(e), v2_log_b_unico_igual_escalamiento(), v3_anclajes(), v4_chang_disco(),
             v5_mlem_conserva_cuentas(), v6_osem_recupera_disco(), v7_mu_real_recupera_fantoma(e)]
    return pd.DataFrame(filas).set_index('id')
