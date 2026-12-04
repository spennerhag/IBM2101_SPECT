"""Regresión de la ampliación de la Parte A (Tabla 5 del informe) y del filtro de máscaras de VOIs."""
import re

import numpy as np
import pytest

from ibm2101 import datos

val = pytest.importorskip("ibm2101.validacion_tejidos")
pytest.importorskip("pytomography")
pytest.importorskip("xraydb")


def test_tabla_5():
    t = val.tabla_validacion(208)
    esperado = {  # error [%]: escalamiento, bilineal, logarítmica
        "Adiposo": (-2.88, -2.88, -2.88),
        "Músculo": (0.22, -1.76, -0.72),
        "Agua + yodo 10 mg/mL": (22.82, 10.74, 16.07),
    }
    for mat, vals in esperado.items():
        got = [t.loc[mat, f"error {c} [%]"] for c in ("Escalamiento", "Bilineal", "Logarítmica")]
        assert np.allclose(got, vals, atol=0.02), (mat, got)


def test_sensibilidad_energia_70_es_exacta_en_hueso():
    s = val.sensibilidad_energia(208, energias=(70,))
    assert abs(float(s[s["conversión"] == "Bilineal"]["error hueso cortical [%]"].iloc[0])) < 0.05


def test_filtro_mascaras():
    p = re.compile(datos.FILTROS["mask"])
    assert p.search("/patient_4/VOI/Scan1/Masks/Organs/liver/1.2.3.dcm")
    assert not p.search("/patient_4/VOI/Scan1/RTstructs/Organs/1.2.3.dcm")
