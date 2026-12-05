"""Descarga pública, verificación de integridad e indexación de los datos clínicos Lu-177.

Fuente: colección "Lu-177 DOTATATE Anonymized Patient Datasets" (Y. K. Dewaraja y B. J. Van,
University of Michigan, Deep Blue Data, 2021), licencia CC BY-NC 4.0. Se usan tres trabajos:

  * proyecciones  doi 10.7302/ctcw-6s13  proyecciones SPECT y µ-maps del fabricante
  * ct            doi 10.7302/0n8e-rz46  CT en HU registrada a cada SPECT
  * voi           doi 10.7302/vhrh-qg23  VOIs de lesiones y órganos (RTSTRUCT y máscaras)

Cada archivo se descarga sin credenciales desde una URL fija, se verifica su tamaño exacto en bytes y
su suma de verificación (SHA1 publicada por Deep Blue o MD5 publicada por Zenodo), y solo entonces se
extraen del zip los miembros que se usan. Si un archivo ya está en disco y pasa la verificación, no se
vuelve a descargar.

Las URLs, tamaños y sumas se verificaron el 2 de diciembre de 2026 contra las páginas de cada file set
de Deep Blue y contra la API de Zenodo (las dos copias tienen el mismo tamaño en bytes).

Agradecimiento solicitado por los autores (obligatorio al usar los datos): ver AGRADECIMIENTO.
"""
from __future__ import annotations

import hashlib
import os
import re
import shutil
import time
import urllib.error
import urllib.request
import zipfile
from pathlib import Path

AGRADECIMIENTO = (
    "We acknowledge Yuni Dewaraja at the University of Michigan for providing access to Lu-177 "
    "patient imaging data and segmentations obtained with support from R01EB022075 awarded by "
    "NIBIB and R01CA240706 awarded by NCI, NIH. Data were shared via the University of Michigan "
    "Deep Blue Data sharing repository."
)

_DB = "https://deepblue.lib.umich.edu/data/downloads/"
_ZEN = "https://zenodo.org/records/"
# Copia sin modificar de los zips de Deep Blue, publicada como assets del release "datos-v1" del
# repositorio del curso (redistribución permitida por CC BY-NC 4.0, con atribución y sin fines
# comerciales). Se verifica con la MISMA suma SHA1 que publica Deep Blue, así que cualquier
# diferencia de bytes con el original hace fallar la verificación.
_GH = "https://github.com/spennerhag/IBM2101_SPECT/releases/download/datos-v1/"

# Para cada zip: tamaño exacto en bytes y una lista de espejos (URL, algoritmo, suma esperada).
# Se prueban en orden. Deep Blue (fuente original) responde 403 a las descargas desde Google Colab
# (comprobado el 2-dic-2026; desde un navegador funciona). Por eso:
#   * proyecciones (sin copia en Zenodo): Deep Blue y luego el release del repositorio;
#   * CT y VOIs: primero el release del repositorio (ct_patient_N.zip, voi_patient_N.zip; es el más rápido
#     desde Colab), luego Zenodo (mismo DOI, mismos bytes) y por último Deep Blue.
# Si un asset del release todavía no está subido, GitHub responde 404 y descargar() pasa al siguiente
# espejo sin reintentar, así que el orden no rompe nada.
FUENTES = {
    "proyecciones": {
        "titulo": "Lu-177 SPECT Projection Data and CT-based Attenuation Coefficient Maps",
        "doi": "10.7302/ctcw-6s13",
        "pagina": "https://deepblue.lib.umich.edu/data/concern/data_sets/xp68kg44x",
        "archivos": {
            "patient_4.zip": dict(bytes=60_915_445, espejos=[
                (_DB + "rr171x49j", "sha1", "1f92235dcdf69cae9f236217898e82c2678f42a4"),
                (_GH + "proyecciones_patient_4.zip", "sha1", "1f92235dcdf69cae9f236217898e82c2678f42a4")]),
            "patient_6.zip": dict(bytes=51_615_220, espejos=[
                (_DB + "fn106z29n", "sha1", "d3cf633dec5b8b82ea250ed26d359718902acf0f"),
                (_GH + "proyecciones_patient_6.zip", "sha1", "d3cf633dec5b8b82ea250ed26d359718902acf0f")]),
        },
    },
    "ct": {
        "titulo": "Multi-Time Point Lu-177 SPECT/CT Scans",
        "doi": "10.7302/0n8e-rz46",
        "pagina": "https://deepblue.lib.umich.edu/data/concern/data_sets/dn39x173n",
        "archivos": {
            "patient_4.zip": dict(bytes=149_678_853, espejos=[
                (_GH + "ct_patient_4.zip", "sha1", "769003db497751fd6154cc1c830ba347a1deab38"),
                (_ZEN + "17271433/files/patient_4.zip?download=1", "md5", "d66f14c26ad249ff192df5a01d66fc79"),
                (_DB + "tb09j589z", "sha1", "769003db497751fd6154cc1c830ba347a1deab38")]),
            "patient_6.zip": dict(bytes=134_063_639, espejos=[
                (_GH + "ct_patient_6.zip", "sha1", "62e108e79ff675a7fad8e05d7d90508747556ab2"),
                (_ZEN + "17271433/files/patient_6.zip?download=1", "md5", "895b7a8123c03bc6189a2c749baf55b1"),
                (_DB + "5x21tf68v", "sha1", "62e108e79ff675a7fad8e05d7d90508747556ab2")]),
        },
    },
    "voi": {
        "titulo": "Lesion and Organ Volumes of Interest",
        "doi": "10.7302/vhrh-qg23",
        "pagina": "https://deepblue.lib.umich.edu/data/concern/data_sets/4t64gn408",
        "archivos": {
            "patient_4.zip": dict(bytes=11_193_743, espejos=[
                (_GH + "voi_patient_4.zip", "sha1", "f60bc5cf77d208ec624be2596f755f1fbd19e953"),
                (_ZEN + "17680432/files/patient_4.zip?download=1", "md5", "1dd4c69f42a553dd5e2096fa6603d4e9"),
                (_DB + "cr56n1249", "sha1", "f60bc5cf77d208ec624be2596f755f1fbd19e953")]),
            "patient_6.zip": dict(bytes=11_492_892, espejos=[
                (_GH + "voi_patient_6.zip", "sha1", "e9f2e381baba35b9a46f292860ee7992d2f60954"),
                (_ZEN + "17680432/files/patient_6.zip?download=1", "md5", "192414655c9dccd45200ff8757425c65"),
                (_DB + "9g54xh92t", "sha1", "e9f2e381baba35b9a46f292860ee7992d2f60954")]),
        },
    },
}

# Miembros de cada zip que se extraen (expresiones regulares sobre la ruta dentro del zip).
# Ojo: en el zip público, la carpeta del µ-map F3D del scan 1 del paciente 4 viene truncada como
# "C2S1D0-mu-map-F3D12iFIL" (sin la T final). Por eso se busca el prefijo "-mu-map-F3D".
FILTROS = {
    "proj_128": r"/ProjectionsMuMaps/scan\d+/C\d+S\d+D\d+-SPECT-Projections-Reformatted/[^/]+\.dcm$",
    "proj_256": r"/ProjectionsMuMaps/scan\d+/C\d+S\d+D\d+-SPECT-Projections/[^/]+\.dcm$",
    "mu_f3d":   r"/ProjectionsMuMaps/scan\d+/C\d+S\d+D\d+-mu-map-F3D[^/]*/[^/]+\.dcm$",
    "ct":       r"/SPECT_Cts/scan\d+/ct/[^/]+\.dcm$",
    "rtstruct": r"/VOI/Scan\d+/RTstructs/(Lesions|Organs)/[^/]+\.dcm$",
    # Parte C: máscaras binarias de las VOIs (un .dcm por corte, una carpeta por órgano o lesión).
    "mask":     r"/VOI/Scan\d+/Masks/(Lesions|Organs)/[^/]+/[^/]+\.dcm$",
}

_PATRON_CODIGO = re.compile(r"(C(\d+)S(\d+)D(\d+))-")
_PATRON_SCAN = re.compile(r"/[Ss]can(\d+)/")


def directorio_datos() -> Path:
    """Carpeta de datos: variable de entorno IBM2101_DATA o ./data (relativa al directorio actual)."""
    return Path(os.environ.get("IBM2101_DATA", "data")).resolve()


# ----------------------------------------------------------------------------------------------
# Descarga y verificación
# ----------------------------------------------------------------------------------------------
def _sumas(ruta: Path, bloque: int = 1 << 20) -> dict:
    # Calcula SHA1 y MD5 leyendo el archivo por bloques de 1 MB (no carga cientos de MB en memoria).
    # Una suma de verificación es una "huella": si cambia un solo byte, cambia la suma.
    h = {"sha1": hashlib.sha1(), "md5": hashlib.md5()}
    with open(ruta, "rb") as f:
        while chunk := f.read(bloque):
            for v in h.values():
                v.update(chunk)
    return {k: v.hexdigest() for k, v in h.items()}


def archivo_valido(ruta: Path, info: dict) -> tuple[bool, str]:
    """Verifica tamaño exacto y que la suma coincida con la de alguno de los espejos."""
    ruta = Path(ruta)
    if not ruta.exists():
        return False, "no existe"
    # Primero el tamaño (rápido); solo si coincide se calcula la suma (lento).
    tam = ruta.stat().st_size
    if tam != info["bytes"]:
        return False, f"tamaño {tam} B, se esperaban {info['bytes']} B"
    s = _sumas(ruta)
    for _, alg, esperado in info["espejos"]:
        if s[alg] == esperado:
            return True, f"{alg} {esperado}"
    return False, "tamaño correcto pero la suma de verificación no coincide (archivo corrupto)"


def _bajar(url: str, destino: Path, tam_esperado: int, timeout: float = 60.0, verbose: bool = True):
    # Se descarga a un archivo temporal .part y solo al terminar se renombra: si la descarga se corta,
    # nunca queda un zip a medias con el nombre definitivo.
    req = urllib.request.Request(url, headers={"User-Agent": "IBM2101-PUC/1.0 (python urllib)"})
    tmp = destino.with_suffix(destino.suffix + ".part")
    t0, leido, siguiente = time.time(), 0, 0.1
    with urllib.request.urlopen(req, timeout=timeout) as r, open(tmp, "wb") as f:
        while chunk := r.read(1 << 20):
            f.write(chunk)
            leido += len(chunk)
            if verbose and tam_esperado and leido / tam_esperado >= siguiente:
                print(f"    {100 * leido / tam_esperado:5.1f} %  ({leido / 1e6:.0f} MB, "
                      f"{leido / 1e6 / max(time.time() - t0, 1e-3):.1f} MB/s)", flush=True)
                siguiente += 0.25
    tmp.replace(destino)


def descargar(fuente: str, nombre: str, carpeta: Path | None = None, reintentos: int = 3,
              verbose: bool = True) -> Path:
    """Descarga FUENTES[fuente]['archivos'][nombre] con verificación de integridad.

    Prueba cada espejo hasta `reintentos` veces. Lanza RuntimeError con un mensaje claro si ninguno
    entrega un archivo válido (nunca devuelve un archivo sin verificar).
    """
    info = FUENTES[fuente]["archivos"][nombre]
    carpeta = Path(carpeta or directorio_datos() / "zips" / fuente)
    carpeta.mkdir(parents=True, exist_ok=True)
    destino = carpeta / nombre

    ok, motivo = archivo_valido(destino, info)
    if ok:
        if verbose:
            print(f"  {fuente}/{nombre}: ya estaba en disco y es válido ({motivo})")
        return destino

    errores = []
    # Se prueba cada espejo (Deep Blue, Zenodo, release de GitHub) con varios intentos;
    # se devuelve el primer archivo que pase la verificación.
    for url, _, _ in info["espejos"]:
        for intento in range(1, reintentos + 1):
            try:
                if verbose:
                    print(f"  {fuente}/{nombre}: descargando {info['bytes'] / 1e6:.1f} MB desde {url} "
                          f"(intento {intento})", flush=True)
                _bajar(url, destino, info["bytes"], verbose=verbose)
                ok, motivo = archivo_valido(destino, info)
                if ok:
                    if verbose:
                        print(f"  {fuente}/{nombre}: verificado ({motivo})")
                    return destino
                errores.append(f"{url}: {motivo}")
            except urllib.error.HTTPError as ex:
                errores.append(f"{url}: HTTP {ex.code} {ex.reason}")
                destino.with_suffix(destino.suffix + ".part").unlink(missing_ok=True)
                if 400 <= ex.code < 500 and ex.code != 429:
                    # 403/404: el servidor rechaza la petición; reintentar no sirve, se pasa al siguiente espejo.
                    if verbose:
                        print(f"    HTTP {ex.code}: se pasa al siguiente espejo", flush=True)
                    break
            except Exception as ex:   # red, timeout, conexión cortada
                errores.append(f"{url}: {ex!r}")
            destino.unlink(missing_ok=True)
            destino.with_suffix(destino.suffix + ".part").unlink(missing_ok=True)
            time.sleep(2 * intento)
    raise RuntimeError(f"No se pudo descargar un {fuente}/{nombre} válido desde ningún espejo. Errores:\n  "
                       + "\n  ".join(errores))


def extraer(zip_path: Path, destino: Path, tipos: list[str], verbose: bool = True) -> list[Path]:
    """Extrae del zip solo los miembros de los tipos pedidos (claves de FILTROS).

    zipfile verifica el CRC32 de cada miembro al leerlo, así que un miembro corrupto lanza BadZipFile.
    Los miembros ya extraídos con el tamaño correcto no se reescriben.
    """
    # Solo se extraen los archivos que hacen falta (según expresiones regulares sobre la ruta dentro del zip):
    # los zips traen muchas series que el proyecto no usa.
    patrones = [re.compile(FILTROS[t]) for t in tipos]
    salida = []
    with zipfile.ZipFile(zip_path) as z:
        for m in z.infolist():
            if m.is_dir() or not any(p.search("/" + m.filename) for p in patrones):
                continue
            ruta = destino / m.filename
            if not (ruta.exists() and ruta.stat().st_size == m.file_size):
                ruta.parent.mkdir(parents=True, exist_ok=True)
                with z.open(m) as src, open(ruta, "wb") as dst:
                    shutil.copyfileobj(src, dst)
            salida.append(ruta)
    if verbose:
        print(f"  {Path(zip_path).name}: {len(salida)} archivos extraídos ({', '.join(tipos)})")
    if not salida:
        raise RuntimeError(f"El zip {zip_path} no contiene miembros de tipo {tipos}.")
    return salida


# ----------------------------------------------------------------------------------------------
# Indexación
# ----------------------------------------------------------------------------------------------
def _tipo_de(ruta: str) -> str | None:
    # Clasifica un archivo según el primer patrón de FILTROS que calce con su ruta.
    for t, p in FILTROS.items():
        if re.search(p, "/" + ruta.replace(os.sep, "/")):
            return t
    return None


def indexar(raiz: Path, pacientes) -> dict:
    """Devuelve archivos['Paciente_4'][n_scan] = {'codigo', 'ciclo', 'dia', 'proj_128', 'mu_f3d', ...}.

    Las proyecciones y µ-maps tienen un .dcm por carpeta (multiframe): se guarda la ruta del archivo.
    La CT y los RTSTRUCT se guardan como listas ordenadas de rutas. El número de scan sale de la carpeta
    scanN (N = 1..4), que es el mismo en los tres trabajos.
    """
    archivos = {}
    for pac in pacientes:
        clave = f"Paciente_{pac}"
        base = raiz / f"patient_{pac}"
        # Recorre todos los DICOM extraídos y los ordena en un diccionario por paciente y por número de scan.
        for ruta in sorted(base.rglob("*.dcm")):
            rel = "/" + ruta.relative_to(raiz).as_posix()
            tipo = _tipo_de(rel)
            m_scan = _PATRON_SCAN.search(rel)
            if tipo is None or m_scan is None:
                continue
            n = int(m_scan.group(1))
            e = archivos.setdefault(clave, {}).setdefault(n, {})
            m = _PATRON_CODIGO.search(rel)
            if m:
                e.update(codigo=m.group(1), ciclo=int(m.group(2)), dia=int(m.group(4)))
            if tipo in ("ct", "rtstruct", "mask"):
                e.setdefault(tipo, []).append(str(ruta))
            else:
                if tipo in e:
                    raise RuntimeError(f"Más de un .dcm de tipo {tipo} en {clave} scan {n}: {e[tipo]} y {ruta}")
                e[tipo] = str(ruta)
    return archivos


def preparar_datos(pacientes=("4", "6"), ct: bool = True, voi: bool = False, proj_256: bool = True,
                   mascaras: bool = False, raiz: Path | None = None, verbose: bool = True) -> dict:
    """Descarga, verifica, extrae e indexa todo lo necesario. Es idempotente (usa caché en disco).

    proj_256 se extrae solo para leer del header la hora de adquisición (horas post-inyección),
    igual que el notebook clínico original; no se usa para reconstruir.
    mascaras=True extrae además las máscaras binarias de las VOIs (Parte C).
    """
    raiz = Path(raiz or directorio_datos())
    # Plan de trabajo: qué tipos de archivo extraer de cada uno de los tres conjuntos de datos.
    tipos_proy = ["proj_128", "mu_f3d"] + (["proj_256"] if proj_256 else [])
    tipos_voi = ["rtstruct"] + (["mask"] if mascaras else [])
    plan = [("proyecciones", tipos_proy)] + ([("ct", ["ct"])] if ct else []) + ([("voi", tipos_voi)] if voi else [])
    t0 = time.time()
    for fuente, tipos in plan:
        for pac in pacientes:
            z = descargar(fuente, f"patient_{pac}.zip", raiz / "zips" / fuente, verbose=verbose)
            extraer(z, raiz / "extraido", tipos, verbose=verbose)
    # Al final se verifica que cada paciente tenga sus 4 scans con todos los tipos pedidos.
    archivos = indexar(raiz / "extraido", pacientes)
    _validar_indice(archivos, pacientes, tipos_proy + (["ct"] if ct else []) + (tipos_voi if voi else []))
    if verbose:
        print(f"Datos listos en {raiz} ({time.time() - t0:.0f} s).")
    return archivos


def _validar_indice(archivos: dict, pacientes, tipos):
    faltan = []
    for pac in pacientes:
        scans = archivos.get(f"Paciente_{pac}", {})
        if sorted(scans) != [1, 2, 3, 4]:
            faltan.append(f"Paciente_{pac}: scans encontrados {sorted(scans)}, se esperaban 1-4")
        for n, e in scans.items():
            for t in tipos:
                if t not in e:
                    faltan.append(f"Paciente_{pac} scan {n}: falta {t}")
            if "ct" in e and len(e["ct"]) < 50:
                faltan.append(f"Paciente_{pac} scan {n}: solo {len(e['ct'])} cortes de CT")
    if faltan:
        raise RuntimeError("Índice de datos incompleto:\n  " + "\n  ".join(faltan))


def tabla_fuentes():
    """Tabla (lista de dicts) con fuente, archivo, tamaño, URL primaria y suma: para el notebook/README."""
    filas = []
    for f, d in FUENTES.items():
        for nombre, info in d["archivos"].items():
            url, alg, suma = info["espejos"][0]
            filas.append(dict(fuente=f, doi=d["doi"], archivo=nombre, MB=round(info["bytes"] / 1e6, 1),
                              url=url, suma=f"{alg}:{suma}", espejos=len(info["espejos"])))
    return filas
