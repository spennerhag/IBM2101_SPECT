"""Las verificaciones del informe (§2.1.5b) deben pasar. Ver src/ibm2101/verificaciones.py."""
import pytest

from ibm2101 import verificaciones as v


@pytest.mark.parametrize("fn", [v.v1_matriz_vs_proyeccion, v.v2_log_b_unico_igual_escalamiento, v.v3_anclajes,
                                v.v4_chang_disco, v.v5_mlem_conserva_cuentas, v.v6_osem_recupera_disco,
                                v.v7_mu_real_recupera_fantoma])
def test_verificacion(fn):
    fila = fn()
    assert fila['pasa'], fila
