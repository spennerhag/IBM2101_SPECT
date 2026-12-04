"""Parte B: simulación 2D completa (datos Poisson → OSEM con cada µ-map + Chang → métricas por VOI).

Orquesta los módulos fantoma, proyector, reconstruccion y metricas con los mismos parámetros y el mismo
orden de llamadas al generador aleatorio que el notebook de avance, de modo que los números coinciden.

[SUPUESTO] ~5·10⁵ cuentas por corte; 5 realizaciones de ruido; OSEM 15 iteraciones × 6 subconjuntos,
           inicializado en 1; datos simulados en la grilla fina con 2 sub-rayos por bin.
"""
from __future__ import annotations

import time

import numpy as np

from .conversiones import mu_nist
from .fantoma import PIX, PIX_FINO, N, a_grilla_gruesa, construir_escena
from .metricas import tabla_metricas
from .proyector import matriz_sistema, proyectar
from .reconstruccion import chang, factor_chang, osem

METODOS = ['Sin corrección', 'Chang', 'Escalamiento', 'Bilineal', 'Logarítmica', 'µ real']


def simular_datos(escena, cuentas=5e5, n_real=5, semilla=2026):
    """g ~ Poisson(H_µreal f) sobre la grilla fina. Devuelve sinograma ideal, realizaciones y verdad escalada."""
    # Datos simulados con el modelo MÁS fino (2 mm, 2 sub-rayos por bin) y el µ verdadero; la reconstrucción
    # usa una grilla de 4 mm: así el modelo de reconstrucción no es idéntico al que generó los datos.
    g_ideal = proyectar(escena['f_fino'], escena['mu_fino_E'], PIX_FINO, sub=2)
    # Escalar para que el sinograma tenga ~5·10⁵ cuentas en total (nivel de ruido realista para un corte).
    escala = cuentas / g_ideal.sum()
    g_ideal = g_ideal * escala
    f_verdad = a_grilla_gruesa(escena['f_fino']) * escala            # actividad verdadera en las mismas unidades
    # Ruido de conteo: cada bin es una variable Poisson con media g_ideal. La semilla fija hace los
    # resultados reproducibles; se generan varias realizaciones para medir la variabilidad.
    rng = np.random.default_rng(semilla)
    datos = [rng.poisson(g_ideal) for _ in range(n_real)]
    # Mismo objeto sin atenuación: el cociente de sumas da la fracción de fotones que sobrevive (~28 %).
    g_sin_atenuacion = proyectar(escena['f_fino'], None, PIX_FINO, sub=2) * escala
    return dict(g_ideal=g_ideal, datos=datos, f_verdad=f_verdad, escala=escala, g_sin_atenuacion=g_sin_atenuacion,
                fraccion_sobrevive=g_ideal.sum() / g_sin_atenuacion.sum())


def preparar_reconstruccion(escena):
    """Matrices del sistema de cada método y factor de Chang (contorno del cuerpo desde la CT)."""
    # Contorno del cuerpo tomado de la CT (HU > −500), usado por Chang y para las métricas.
    cuerpo_ct = escena['HU_ct'] > -500
    H0 = matriz_sistema(None, PIX, N)
    c_chang = factor_chang(cuerpo_ct, mu_nist('agua', escena['E']), PIX)
    # Una matriz del sistema por método: lo ÚNICO que cambia entre ellas es el µ-map con que se arma.
    H = {'Sin corrección': H0,
         **{k: matriz_sistema(escena['mu_maps'][k], PIX, N) for k in ['Escalamiento', 'Bilineal', 'Logarítmica', 'µ real']}}
    return dict(H=H, c_chang=c_chang, cuerpo_ct=cuerpo_ct)


def reconstruir_todo(g, prep, n_iter=15, n_sub=6):
    # Las mismas proyecciones g se reconstruyen con cada matriz; Chang se aplica sobre la sin corrección.
    rec = {k: osem(H, g, n_iter, n_sub) for k, H in prep['H'].items()}
    rec['Chang'] = chang(rec['Sin corrección'], prep['c_chang'], prep['cuerpo_ct'])
    return rec


def experimento_parte_B(E=208, cuentas=5e5, n_real=5, semilla=2026, n_iter=15, n_sub=6, verbose=True):
    """Corre la Parte B completa y devuelve un dict con escena, datos, reconstrucciones y métricas."""
    t0 = time.time()
    escena = construir_escena(E)
    sim = simular_datos(escena, cuentas, n_real, semilla)
    prep = preparar_reconstruccion(escena)
    # Se repite todo para cada realización de ruido y luego se calculan las métricas por VOI.
    recs = [reconstruir_todo(g, prep, n_iter, n_sub) for g in sim['datos']]
    res = tabla_metricas(recs, sim['f_verdad'], escena['voi'], prep['cuerpo_ct'], METODOS)
    if verbose:
        print(f'Parte B: {n_real} realizaciones × {len(METODOS)} métodos en {time.time() - t0:.0f} s')
    return dict(escena=escena, sim=sim, prep=prep, recs=recs, res=res, metodos=METODOS,
                params=dict(E=E, cuentas=cuentas, n_real=n_real, semilla=semilla, n_iter=n_iter, n_sub=n_sub))
