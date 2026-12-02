"""Regresión contra el notebook de avance (avance_IBM2101_resultados_preliminares.ipynb).

Los valores esperados están copiados de las salidas guardadas de ese notebook. Si alguno falla, el código
de las Partes A o B cambió de ciencia (o cambió una versión de numpy/scipy que altera el RNG o la
interpolación): revisar antes de regenerar las figuras del informe.
"""
import numpy as np
import pytest

from ibm2101 import conversiones as cv
from ibm2101 import simulacion as s


def test_tabla_A():
    t = cv.materiales_prueba(208)
    esperado = {  # error [%]: escalamiento, bilineal, logarítmica
        'Pulmón (0.26 g/cm³)': (0.35, 0.35, 0.35),
        'Tejido blando': (0.23, -2.19, -0.93),
        'Hueso trabecular (w=0.3)': (17.93, -1.25, 5.38),
        'Hueso cortical': (41.62, 0.00, 0.00),
    }
    for mat, vals in esperado.items():
        got = [t.loc[mat, f'error {c} [%]'] for c in ('Escalamiento', 'Bilineal', 'Logarítmica')]
        assert np.allclose(got, vals, atol=0.006), (mat, got)


def test_parametros_conversion():
    p = cv.parametros_conversion(208)
    assert round(p['b_agua'], 3) == -0.331 and round(p['b_hueso'], 3) == -0.650 and round(p['HU_hueso']) == 1594


@pytest.fixture(scope='module')
def parte_B():
    return s.experimento_parte_B(verbose=False)


def test_voi_y_supervivencia(parte_B):
    assert {k: int(v.sum()) for k, v in parte_B['escena']['voi'].items()} == \
        {'Lesión hepática': 36, 'Lesión ósea': 14, 'Hígado (fondo)': 389, 'Tejido blando': 1202}
    assert round(parte_B['sim']['fraccion_sobrevive'], 2) == 0.28


def test_tabla_B_delta_vs_mu_real(parte_B):
    m = parte_B['res'].groupby('metodo').mean(numeric_only=True)
    esperado = {  # Δ vs µ real [%] (media de 5 realizaciones), notebook de avance
        ('Escalamiento', 'Lesión hepática'): 0.44, ('Escalamiento', 'Lesión ósea'): 8.87,
        ('Bilineal', 'Lesión hepática'): -2.71, ('Bilineal', 'Lesión ósea'): -1.75,
        ('Logarítmica', 'Lesión hepática'): -1.12, ('Logarítmica', 'Lesión ósea'): 1.57,
        ('Chang', 'Hígado (fondo)'): -9.4, ('Chang', 'Tejido blando'): -20.7,
        ('Sin corrección', 'Hígado (fondo)'): -78.9,
    }
    for (met, voi), val in esperado.items():
        assert abs(m.loc[met, f'Δ vs µreal {voi}'] - val) < 0.051, (met, voi, m.loc[met, f'Δ vs µreal {voi}'])


def test_sesgo_y_nrmse(parte_B):
    m = parte_B['res'].groupby('metodo').mean(numeric_only=True)
    assert abs(m.loc['Chang', 'sesgo Hígado (fondo)'] - (-9.3)) < 0.051
    assert abs(m.loc['µ real', 'NRMSE_pct'] - 24.2) < 0.051
    assert abs(m.loc['Escalamiento', 'sesgo Lesión ósea'] - 15.2) < 0.051
