"""Parte C: pacientes reales (Lu-177 DOTATATE, 2 pacientes × 4 tiempos) reconstruidos con PyTomography.

Para cada adquisición se reconstruye con OSEM (4 iteraciones × 8 subconjuntos, PSF del colimador ME)
idéntico en todo salvo el mapa µ:
  * Sin corrección
  * Chang (post-reconstrucción, µ del agua a 208 keV dentro del contorno corporal de la CT)
  * Escalamiento, Logarítmica, Bilineal: la CT del paciente (HU) convertida con las MISMAS funciones
    de la Parte A (conversiones.py), remuestreada a la grilla SPECT
  * Fabricante: µ-map F3D que generó el equipo Siemens → referencia clínica
Luego se mide la actividad en las VOIs oficiales (máscaras del trabajo "Lesion and Organ VOIs").

El experimento de desalineación desplaza la CT respecto del SPECT antes de convertirla (bilineal).

[SUPUESTO] Las proyecciones "Reformatted" (128×128, 4,795 mm) son las proyecciones 256×256 sumadas en
           bloques de 2×2 (comprobado: diferencia máxima 0 cuentas).
[SUPUESTO] El µ-map del fabricante viene sin el factor de escala en el header anonimizado (los archivos
           usan 1e-4 o 1e-5 cm⁻¹ por unidad); se elige la potencia de 10 que deja la mediana del tejido
           blando (0 < HU < 100) cerca de µ_agua(208 keV). Es una detección de unidades, no un ajuste.
"""
from __future__ import annotations

import os
import time
from pathlib import Path

import numpy as np
import numpy.linalg as npl
import pandas as pd
import pydicom
import torch
from scipy.ndimage import affine_transform, binary_fill_holes, binary_opening

import pytomography
from pytomography.io.SPECT import dicom as spect_dicom
from pytomography.io.shared import open_multifile
from pytomography.io.shared.dicom import _get_affine_multifile
from pytomography.metadata.SPECT import SPECTObjectMeta, SPECTProjMeta
from pytomography.transforms.SPECT import SPECTAttenuationTransform, SPECTPSFTransform
from pytomography.projectors.SPECT import SPECTSystemMatrix
from pytomography.likelihoods import PoissonLogLikelihood
from pytomography.algorithms import OSEM

from . import conversiones as cv

# Parámetros globales de la reconstrucción (iguales para todos los métodos, para que la única diferencia
# entre reconstrucciones sea el mapa µ).
E = cv.E_SPECT                      # 208 keV
# Orden de las ventanas de energía dentro del DICOM: fotopico (187,6–229,2 keV), baja y alta (scatter).
IDX_PICO, IDX_BAJA, IDX_ALTA = 0, 1, 2
# Nombre del colimador en la tabla de PyTomography: define el desenfoque (PSF) según la distancia.
COLIMADOR = "SY-ME"                 # Siemens medium energy (MELP)
# 120 vistas / 8 subconjuntos = 15 vistas por subconjunto; 4 iteraciones = 32 actualizaciones.
N_ITER, N_SUB = 4, 8
METODOS = ["Sin corrección", "Chang", "Escalamiento", "Logarítmica", "Bilineal", "Fabricante"]
# Desalineaciones a simular (dx, dy, dz) en mm.
DESPLAZAMIENTOS = [(0, 0, -15), (0, 0, -10), (0, 0, -5), (0, 0, 5), (0, 0, 10), (0, 0, 15),
                   (0, -10, 0), (0, 10, 0)]      # mm, coordenadas del paciente (LPS): z + = craneal, y + = posterior
VOI_ES = {"liver": "hígado", "ltkidney": "riñón izq.", "rtkidney": "riñón der.", "spleen": "bazo"}


def nombre_voi(v):
    return VOI_ES.get(v, v.replace("lesion", "lesión "))


def grupo_voi(v):
    return "lesión" if v.startswith("lesion") else ("riñón" if "kidney" in v else nombre_voi(v))


# ----------------------------------------------------------------------------------------------
# Geometría y lectura
# ----------------------------------------------------------------------------------------------
def remuestrear(vol, M_src, om, orden=1, cval=0.0, desplazamiento_mm=(0, 0, 0)):
    """Lleva un volumen (índices [x,y,z] → mm con la afín M_src) a la grilla SPECT `om`.
    `desplazamiento_mm` mueve el volumen en coordenadas del paciente (simula desalineación)."""
    # Las matrices afines (4×4) de DICOM convierten índices de vóxel en posiciones en mm del paciente.
    # Para cada vóxel de la grilla SPECT: índice SPECT → mm (om.affine_matrix) → mm desplazados (T)
    # → índice en el volumen de origen (inv(M_src)). affine_transform interpola ahí (orden 1 = lineal).
    T = np.eye(4)
    T[:3, 3] = -np.asarray(desplazamiento_mm, dtype=float)
    M = npl.inv(M_src) @ T @ om.affine_matrix
    return affine_transform(vol, M, output_shape=om.shape, order=orden, mode="constant", cval=cval)


def _recortar_z(om, pm, pico, scatter, z0, z1):
    """Recorta el eje axial al campo cubierto por la CT (colimador paralelo: cortes z independientes,
    salvo el desenfoque axial de la PSF)."""
    # Se recortan los cortes axiales fuera de la CT: ahí no hay mapa µ con qué corregir.
    # Con colimador paralelo, cada corte z del objeto proyecta en la misma fila z del detector.
    pico, scatter = pico[..., z0:z1].contiguous(), scatter[..., z0:z1].contiguous()
    M = om.affine_matrix.copy()
    # La afín del objeto recortado empieza z0 cortes más adelante.
    M[:3, 3] = M[:3, 3] + z0 * M[:3, 2]
    om2 = SPECTObjectMeta(om.dr, (om.shape[0], om.shape[1], z1 - z0))
    om2.affine_matrix = M
    pm2 = SPECTProjMeta((om2.shape[1], om2.shape[2]), (om.dx, om.dz), pm.angles.cpu().numpy(), pm.radii)
    pm2.filepath, pm2.index_peak = pm.filepath, pm.index_peak
    return om2, pm2, pico, scatter


def preparar(e):
    """Lee una adquisición del índice de datos.preparar_datos: proyecciones (128), scatter TEW, CT en HU."""
    f_nm = e["proj_128"]
    # Metadatos: om describe la grilla del objeto (tamaño de vóxel, afín), pm la adquisición (ángulos, radios).
    om, pm = spect_dicom.get_metadata(f_nm, index_peak=IDX_PICO)
    # Las 3 ventanas × 120 vistas × 128 × 128 bins (cuentas por bin).
    proy = spect_dicom.get_projections(f_nm)                                   # [3, 120, 128, 128]
    # TEW: los fotones dispersados en el paciente pierden energía; las cuentas por keV en las ventanas
    # vecinas, multiplicadas por el ancho del fotopico, estiman cuántas cuentas del fotopico son scatter.
    scatter = spect_dicom.get_energy_window_scatter_estimate_projections(f_nm, proy, IDX_PICO, IDX_BAJA, IDX_ALTA)
    pico = proy[IDX_PICO]
    # Zona axial que cubre la CT (en mm) y cortes de la grilla SPECT que caen dentro.
    ct = sorted(e["ct"])
    M_ct = _get_affine_multifile(ct)
    z_ct = [M_ct[2, 3], M_ct[2, 3] + (len(ct) - 1) * M_ct[2, 2]]
    zs = om.affine_matrix[2, 3] + np.arange(om.shape[2]) * om.affine_matrix[2, 2]
    dentro = np.where((zs >= min(z_ct)) & (zs <= max(z_ct)))[0]
    om, pm, pico, scatter = _recortar_z(om, pm, pico, scatter, int(dentro.min()), int(dentro.max()) + 1)
    # La CT (un archivo DICOM por corte) se arma como un volumen 3D en HU, con índices [x, y, z].
    HU = open_multifile(ct).cpu().numpy()
    return dict(om=om, pm=pm, pico=pico, scatter=scatter, HU=HU, M_ct=M_ct, e=e)


def mu_fabricante(f_mu, om, HU_spect):
    """µ-map F3D del fabricante en la grilla SPECT [cm⁻¹] (ver [SUPUESTO] de escala en el docstring)."""
    ds = pydicom.dcmread(f_mu)
    # pixel_array viene como [z, y, x]; se reordena a [x, y, z], la convención de PyTomography.
    arr = np.transpose(ds.pixel_array.astype(np.float32), (2, 1, 0))         # [x, y, z]
    Sx, Sy, Sz = [float(v) for v in ds.DetectorInformationSequence[0].ImagePositionPatient]
    d, dz = float(ds.PixelSpacing[0]), float(ds.SpacingBetweenSlices)
    # Afín del µ-map: posición del primer vóxel (Sx, Sy, Sz) y tamaño de vóxel, ambos en mm.
    M = np.array([[d, 0, 0, Sx], [0, d, 0, Sy], [0, 0, dz, Sz], [0, 0, 0, 1.0]])
    mu = remuestrear(arr, M, om)
    # Detección de unidades: se elige 10^k tal que la mediana del tejido blando quede cerca de µ_agua.
    blando = (HU_spect > 0) & (HU_spect < 100)
    escala = 10.0 ** np.round(np.log10(cv.mu_nist("agua", E) / np.median(mu[blando])))
    return (mu * escala).astype(np.float32)


def mapas_mu(P, desplazamiento_mm=(0, 0, 0)):
    """HU en la grilla SPECT (aire fuera de la CT) y µ con las tres conversiones de la Parte A."""
    # La CT (~1×1×3 mm) se lleva a la grilla SPECT (4,8 mm); fuera de la CT se rellena con aire (−1000 HU).
    HUs = remuestrear(P["HU"], P["M_ct"], P["om"], cval=-1000.0, desplazamiento_mm=desplazamiento_mm)
    # Se aplican EXACTAMENTE las mismas funciones de conversión de la Parte A, vóxel a vóxel.
    mapas = {k: np.asarray(fn(HUs, E), dtype=np.float32) for k, fn in cv.CONVERSIONES.items()}
    return HUs, mapas


def contorno(HU_spect, umbral=-500.0):
    # Contorno del cuerpo para Chang: todo lo que no es aire (HU > −500), sin puntos sueltos (apertura)
    # y con los huecos internos rellenos corte a corte (pulmones, intestino con gas).
    m = binary_opening(HU_spect > umbral, iterations=1)
    for k in range(m.shape[2]):
        m[:, :, k] = binary_fill_holes(m[:, :, k])
    return m


# ----------------------------------------------------------------------------------------------
# Reconstrucción
# ----------------------------------------------------------------------------------------------
def osem(P, mu=None, n_iter=N_ITER, n_sub=N_SUB):
    # Transformaciones del modelo físico, en orden: primero la atenuación (depende de µ) y luego el
    # desenfoque del colimador (PSF). Sin µ, solo PSF: es la reconstrucción "sin corrección".
    t = []
    if mu is not None:
        t.append(SPECTAttenuationTransform(attenuation_map=torch.as_tensor(mu).to(pytomography.device)))
    t.append(SPECTPSFTransform(spect_dicom.get_psfmeta_from_scanner_params(COLIMADOR, energy_keV=E)))
    # S es la matriz del sistema (como H_µ en la Parte B, pero calculada "al vuelo" sin guardarla).
    S = SPECTSystemMatrix(obj2obj_transforms=t, proj2proj_transforms=[], object_meta=P["om"], proj_meta=P["pm"])
    # Verosimilitud Poisson: datos = fotopico medido; el scatter TEW entra como término aditivo fijo (r).
    L = PoissonLogLikelihood(S, P["pico"].to(pytomography.device), additive_term=P["scatter"].to(pytomography.device))
    # OSEM maximiza esa verosimilitud; el resultado se trae a la CPU como arreglo numpy.
    return OSEM(L)(n_iters=n_iter, n_subsets=n_sub).cpu().numpy().astype(np.float32)


def chang(rec_sin, cuerpo, P):
    """Chang de primer orden: divide por el promedio sobre las vistas de exp(−∫µ) con µ uniforme del agua."""
    # Supuesto de Chang: µ del agua uniforme dentro del cuerpo.
    mu0 = torch.tensor(cuerpo * cv.mu_nist("agua", E), dtype=torch.float32).to(pytomography.device)
    att = SPECTAttenuationTransform(attenuation_map=mu0)
    att.configure(P["om"], P["pm"])
    # PyTomography calcula, para cada vóxel, el promedio sobre las 120 vistas de exp(−∫µ): el factor de Chang.
    prom = att.compute_average_prob_matrix().cpu().numpy()
    # Imagen corregida = imagen sin corrección / supervivencia media (los vóxeles sin datos quedan en 0).
    return np.where(prom > 1e-3, rec_sin / np.maximum(prom, 1e-3), 0).astype(np.float32)


def reconstruir(e, cache, clave, verbose=True):
    """Las 6 variantes de una adquisición. Guarda/lee caché en `cache/clave.npz`."""
    # Caché: si esta adquisición ya se reconstruyó, se lee del disco y no se repiten ~10 min de cálculo.
    fn = Path(cache) / f"{clave}.npz"
    if fn.exists():
        return dict(np.load(fn, allow_pickle=True))
    Path(cache).mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    P = preparar(e)
    HUs, mapas = mapas_mu(P)
    # Cinco mapas µ: las 3 conversiones de la CT, el del fabricante (referencia) y "ninguno".
    mapas["Fabricante"] = mu_fabricante(e["mu_f3d"], P["om"], HUs)
    cuerpo = contorno(HUs)
    # Mismas proyecciones, mismo algoritmo y mismos parámetros: solo cambia el mapa µ.
    out = {"Sin corrección": osem(P, None)}
    out["Chang"] = chang(out["Sin corrección"], cuerpo, P)
    for k in ("Escalamiento", "Logarítmica", "Bilineal", "Fabricante"):
        out[k] = osem(P, mapas[k])
        if verbose:
            print(f"    {clave} {k}: {time.time() - t0:.0f} s", flush=True)
    # Se guardan las reconstrucciones, los mapas µ (float16 para ahorrar disco), la CT remuestreada,
    # el contorno y la afín (necesaria después para llevar las máscaras de VOIs a esta grilla).
    guardar = {f"rec_{k}": v for k, v in out.items()}
    guardar.update({f"mu_{k}": v.astype(np.float16) for k, v in mapas.items()})
    guardar.update(HU=HUs.astype(np.float16), cuerpo=cuerpo, afin=P["om"].affine_matrix)
    np.savez_compressed(fn, **guardar)
    return guardar


def desalinear(e, cache, clave, desplazamientos=DESPLAZAMIENTOS):
    fn = Path(cache) / f"{clave}_desalineado.npz"
    if fn.exists():
        return dict(np.load(fn, allow_pickle=True))
    P = preparar(e)
    out = {}
    for s in desplazamientos:
        # Misma reconstrucción bilineal, pero con la CT corrida s mm respecto del SPECT.
        _, mapas = mapas_mu(P, desplazamiento_mm=s)
        out["dx%+d_dy%+d_dz%+d" % tuple(int(v) for v in s)] = osem(P, mapas["Bilineal"])
        print(f"    {clave} desplazamiento {s} mm", flush=True)
    np.savez_compressed(fn, **out)
    return out


# ----------------------------------------------------------------------------------------------
# VOIs y métricas
# ----------------------------------------------------------------------------------------------
def vois(e, d):
    """Máscaras oficiales (una carpeta por VOI) llevadas a la grilla de reconstrucción
    (interpolación lineal y umbral 0,5)."""
    # Se reconstruye la descripción de la grilla SPECT a partir de lo guardado en la caché.
    om = SPECTObjectMeta((0.47952,) * 3, d["rec_Sin corrección"].shape)
    om.affine_matrix = d["afin"]
    por_voi = {}
    for f in e.get("mask", []):
        # Las máscaras vienen como un DICOM por corte, en una carpeta por VOI (liver, ltkidney, lesion1, …).
        por_voi.setdefault(Path(f).parent.name, []).append(f)
    out = {}
    for nombre, archivos in sorted(por_voi.items()):
        archivos = sorted(archivos)
        cortes, z = [], []
        for f in archivos:
            ds = pydicom.dcmread(f)
            cortes.append(ds.pixel_array > 0)
            z.append(float(ds.ImagePositionPatient[2]))
        # Se apilan los cortes ordenados por posición z, se reordenan a [x, y, z] y se llevan a la grilla SPECT.
        # Umbral 0,5: el vóxel grande cuenta como VOI si al menos la mitad de su volumen está dentro.
        m = np.transpose(np.array(cortes)[np.argsort(z)], (2, 1, 0)).astype(np.float32)
        m = remuestrear(m, _get_affine_multifile(archivos), om)
        if (m > 0.5).sum():
            out[nombre] = m > 0.5
    return out


def tabla_vois(d, masks, paciente, scan, ref="Fabricante"):
    filas = []
    for v, m in masks.items():
        fila = dict(paciente=paciente, scan=scan, VOI=v, grupo=grupo_voi(v), voxeles=int(m.sum()))
        # Actividad de la VOI = suma de cuentas de sus vóxeles. Se compara cada método con el del fabricante.
        a_ref = float(d[f"rec_{ref}"][m].sum())
        for k in METODOS:
            fila[k] = float(d[f"rec_{k}"][m].sum())
            if k != ref:
                fila[f"Δ {k} [%]"] = 100 * (fila[k] / a_ref - 1)
        filas.append(fila)
    return pd.DataFrame(filas)


def tabla_mu_por_tejido(d, paciente, scan):
    HU = d["HU"].astype(np.float32)
    cuerpo = d["cuerpo"].astype(bool)
    ref = d["mu_Fabricante"].astype(np.float32)
    # Diferencia media de µ por clase de tejido entre cada conversión y el mapa del fabricante.
    clases = {"pulmón (HU<−400)": cuerpo & (HU < -400), "blando (−100<HU<100)": cuerpo & (HU > -100) & (HU < 100),
              "hueso (HU>300)": cuerpo & (HU > 300)}
    filas = []
    for c, m in clases.items():
        for k in cv.CONVERSIONES:
            mu = d[f"mu_{k}"].astype(np.float32)
            filas.append(dict(paciente=paciente, scan=scan, tejido=c, conversion=k,
                              **{"Δ µ vs fabricante [%]": 100 * (mu[m].mean() / ref[m].mean() - 1)}))
    return pd.DataFrame(filas)


def tabla_desalineacion(d, dd, masks, paciente):
    filas = []
    for clave, img in dd.items():
        dx, dy, dz = [int(t[2:]) for t in clave.split("_")]
        for v, m in masks.items():
            # Referencia: la reconstrucción bilineal SIN desplazar; el cambio mide solo el efecto de la desalineación.
            ref = float(d["rec_Bilineal"][m].sum())
            filas.append(dict(paciente=paciente, VOI=v, grupo=grupo_voi(v), dx=dx, dy=dy, dz=dz,
                              **{"cambio [%]": 100 * (float(img[m].sum()) / ref - 1)}))
    return pd.DataFrame(filas)
