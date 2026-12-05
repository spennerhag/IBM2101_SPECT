"""Pruebas sin red del módulo de descarga: se reemplazan las URLs por file:// sobre zips sintéticos
con la misma estructura de carpetas que los zips públicos de Deep Blue."""
import copy
import hashlib
import zipfile

import pytest

from ibm2101 import datos

CODIGOS = {"4": ["C2S1D0", "C2S2D1", "C2S3D4", "C2S4D5"], "6": ["C1S1D0", "C1S2D1", "C1S3D4", "C1S4D8"]}


def _zip_proyecciones(ruta, pac):
    with zipfile.ZipFile(ruta, "w") as z:
        for n, cod in enumerate(CODIGOS[pac], 1):
            base = f"patient_{pac}/ProjectionsMuMaps/scan{n}/{cod}"
            # Reproduce la carpeta truncada del zip real (paciente 4, scan 1).
            f3d = "-mu-map-F3D12iFIL" if (pac, n) == ("4", 1) else "-mu-map-F3D12iFILT"
            for suf in ["-SPECT-Projections-Reformatted", "-SPECT-Projections", "-SPECT-Projections-Advanced",
                        f3d, "-mu-map-xSPECT48iFILT"]:
                z.writestr(f"{base}{suf}/1.2.3.{n}{len(suf)}.dcm", f"{cod}{suf}".encode() * 10)


def _zip_ct(ruta, pac):
    with zipfile.ZipFile(ruta, "w") as z:
        for n in range(1, 5):
            for k in range(60):
                z.writestr(f"patient_{pac}/SPECT_Cts/scan{n}/ct/1.2.{n}.{k}.dcm", b"ct" * 20)
            z.writestr(f"patient_{pac}/SPECT_Cts/scan{n}/spect/1.9.{n}.dcm", b"spect")


def _fuentes_locales(tmp_path, corromper=None):
    """FUENTES con URLs file:// y sumas/tamaños de los zips sintéticos."""
    origen = tmp_path / "servidor"
    fuentes = copy.deepcopy(datos.FUENTES)
    for fuente, crear in [("proyecciones", _zip_proyecciones), ("ct", _zip_ct)]:
        for pac in ("4", "6"):
            nombre = f"patient_{pac}.zip"
            p = origen / fuente / nombre
            p.parent.mkdir(parents=True, exist_ok=True)
            crear(p, pac)
            data = p.read_bytes()
            info = fuentes[fuente]["archivos"][nombre]
            info["bytes"] = len(data)
            info["espejos"] = [(p.as_uri(), "sha1", hashlib.sha1(data).hexdigest())]
            if corromper == (fuente, nombre):     # el servidor entrega bytes distintos con el mismo tamaño
                p.write_bytes(data[:-1] + bytes([data[-1] ^ 0xFF]))
    return fuentes


def test_flujo_completo_e_indice(tmp_path, monkeypatch):
    monkeypatch.setattr(datos, "FUENTES", _fuentes_locales(tmp_path))
    archivos = datos.preparar_datos(("4", "6"), ct=True, raiz=tmp_path / "data", verbose=False)
    for pac in ("Paciente_4", "Paciente_6"):
        assert sorted(archivos[pac]) == [1, 2, 3, 4]
        for n, e in archivos[pac].items():
            assert {"proj_128", "proj_256", "mu_f3d", "ct"} <= set(e)
            assert "Advanced" not in e["proj_256"] and "xSPECT" not in e["mu_f3d"]
            assert len(e["ct"]) == 60
    # La carpeta truncada del zip real queda indexada como µ-map F3D
    assert archivos["Paciente_4"][1]["mu_f3d"].endswith(".dcm")
    assert "F3D12iFIL/" in archivos["Paciente_4"][1]["mu_f3d"]
    assert archivos["Paciente_4"][2]["codigo"] == "C2S2D1" and archivos["Paciente_4"][2]["dia"] == 1
    # Segunda llamada: usa la caché (no vuelve a descargar)
    datos.preparar_datos(("4",), ct=False, raiz=tmp_path / "data", verbose=False)


def test_archivo_corrupto_lanza_error(tmp_path, monkeypatch):
    monkeypatch.setattr(datos, "FUENTES", _fuentes_locales(tmp_path, corromper=("proyecciones", "patient_4.zip")))
    monkeypatch.setattr(datos.time, "sleep", lambda s: None)
    with pytest.raises(RuntimeError, match="suma de verificación"):
        datos.descargar("proyecciones", "patient_4.zip", tmp_path / "z", reintentos=2, verbose=False)
    assert not (tmp_path / "z" / "patient_4.zip").exists()     # no deja archivos sin verificar


def test_espejo_de_respaldo(tmp_path, monkeypatch):
    fuentes = _fuentes_locales(tmp_path)
    info = fuentes["ct"]["archivos"]["patient_4.zip"]
    info["espejos"] = [((tmp_path / "no_existe.zip").as_uri(), "sha1", "0" * 40)] + info["espejos"]
    monkeypatch.setattr(datos, "FUENTES", fuentes)
    monkeypatch.setattr(datos.time, "sleep", lambda s: None)
    p = datos.descargar("ct", "patient_4.zip", tmp_path / "z", reintentos=1, verbose=False)
    assert datos.archivo_valido(p, info)[0]


def test_http_403_pasa_al_siguiente_espejo_sin_reintentar(tmp_path, monkeypatch):
    import urllib.error
    fuentes = _fuentes_locales(tmp_path)
    info = fuentes["proyecciones"]["archivos"]["patient_4.zip"]
    bueno = info["espejos"][0]
    info["espejos"] = [("https://bloqueado.example/x", bueno[1], bueno[2]), bueno]
    monkeypatch.setattr(datos, "FUENTES", fuentes)
    monkeypatch.setattr(datos.time, "sleep", lambda s: None)
    llamadas = []
    original = datos._bajar

    def falso(url, destino, tam, **kw):
        llamadas.append(url)
        if "bloqueado" in url:
            raise urllib.error.HTTPError(url, 403, "Forbidden", {}, None)
        return original(url, destino, tam, **kw)

    monkeypatch.setattr(datos, "_bajar", falso)
    p = datos.descargar("proyecciones", "patient_4.zip", tmp_path / "z", reintentos=3, verbose=False)
    assert datos.archivo_valido(p, info)[0]
    assert llamadas.count("https://bloqueado.example/x") == 1     # un 403 no se reintenta


def test_manifiesto_publico_consistente():
    """Las sumas tienen el largo correcto; cada zip tiene al menos un espejo de Deep Blue (fuente citada)
    y uno alternativo, y todos los espejos de un mismo zip comparten tamaño."""
    for fuente, d in datos.FUENTES.items():
        assert d["doi"].startswith("10.7302/")
        for nombre, info in d["archivos"].items():
            assert info["bytes"] > 1e6
            urls = [u for u, _, _ in info["espejos"]]
            assert any(u.startswith("https://deepblue.lib.umich.edu/data/downloads/") for u in urls)
            assert len(urls) >= 2
            for url, alg, suma in info["espejos"]:
                assert url.startswith("https://") and len(suma) == {"sha1": 40, "md5": 32}[alg]
    # Todas las copias SHA1 (Deep Blue y release del repositorio) deben verificarse con la MISMA suma
    # que publica Deep Blue: el release es el zip original sin modificar.
    for d in datos.FUENTES.values():
        for info in d["archivos"].values():
            sumas = {s for _, a, s in info["espejos"] if a == "sha1"}
            assert len(sumas) == 1


def test_release_primero_para_ct_y_voi():
    """Para la CT y las VOIs el primer espejo es el release datos-v1 (rápido desde Colab), con el nombre
    <fuente>_patient_N.zip; si el asset no existe, el 404 pasa al siguiente espejo sin reintentar."""
    for fuente in ("ct", "voi"):
        for nombre, info in datos.FUENTES[fuente]["archivos"].items():
            url, alg, suma = info["espejos"][0]
            assert url == datos._GH + f"{fuente}_{nombre}" and alg == "sha1"
            sha1_db = [s for u, a, s in info["espejos"] if u.startswith(datos._DB)]
            assert sha1_db == [suma]


def test_404_del_release_pasa_a_zenodo(tmp_path, monkeypatch):
    import urllib.error
    fuentes = _fuentes_locales(tmp_path)
    info = fuentes["ct"]["archivos"]["patient_4.zip"]
    bueno = info["espejos"][0]
    info["espejos"] = [(datos._GH + "ct_patient_4.zip", bueno[1], bueno[2]), bueno]
    monkeypatch.setattr(datos, "FUENTES", fuentes)
    monkeypatch.setattr(datos.time, "sleep", lambda s: None)
    llamadas = []
    original = datos._bajar

    def falso(url, destino, tam, **kw):
        llamadas.append(url)
        if url.startswith(datos._GH):
            raise urllib.error.HTTPError(url, 404, "Not Found", {}, None)
        return original(url, destino, tam, **kw)

    monkeypatch.setattr(datos, "_bajar", falso)
    p = datos.descargar("ct", "patient_4.zip", tmp_path / "z", reintentos=3, verbose=False)
    assert datos.archivo_valido(p, info)[0]
    assert llamadas.count(datos._GH + "ct_patient_4.zip") == 1     # un 404 no se reintenta
