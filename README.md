# Corrección de atenuación en SPECT a partir de la CT: escalamiento, extrapolación logarítmica y conversión bilineal

**IBM2101 – Imágenes Biomédicas, Pontificia Universidad Católica de Chile, 2026.**
Martín Arenas, Sofía Flores, Sebastián Pennerhag, Sebastián Vargas.

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/spennerhag/IBM2101_SPECT/blob/entrega-final/main.ipynb)

## 1. Descripción

La cuantificación en SPECT requiere corregir la atenuación con un mapa de coeficientes µ a la energía de emisión,
que se obtiene de una CT medida a ≈ 70 keV. Comparamos tres conversiones HU → µ (escalamiento simple respecto del
agua, extrapolación logarítmica en energía y bilineal) para Lu-177 (208 keV), con dos líneas base (sin corrección y
Chang). (A) Medimos el error de µ de cada conversión contra NIST; (B) en una simulación 2D (transformada de Radon
atenuada + ruido Poisson, reconstrucción OSEM propia) medimos cuánto de ese error llega a la actividad
reconstruida, con µ real como referencia; y (C, en desarrollo) aplicamos las conversiones a la CT de pacientes reales
(Lu-177 DOTATATE) con reconstrucción en PyTomography, usando como referencia el µ-map del fabricante.

## 2. Cómo ejecutar

1. Abrir `main.ipynb` con el botón **Open in Colab** (apunta a la etiqueta `entrega-final`).
2. *Entorno de ejecución → Ejecutar todas.* No hay que subir archivos, montar Drive, editar rutas ni ingresar credenciales.

| | |
|---|---|
| Entorno | Colab gratuito, **CPU** para las Partes A y B. La parte clínica (C) necesitará **GPU T4** (*Entorno de ejecución → Cambiar tipo de entorno → T4 GPU*); este README se actualizará cuando se agregue. |
| Tiempo estimado | ≈ 3 min (descarga de datos 1–2 min; verificaciones ≈ 10 s; Partes A y B ≈ 10 s). |
| Disco | ≈ 500 MB (zips + DICOM extraídos del paciente 4). |
| Modelos entrenados | No aplica: el proyecto no entrena modelos (no hay variable `ENTRENAR`). |

Pruebas (local): `pip install -r requirements.txt pytest && pytest` (≈ 10 s, sin red).

## 3. Estructura del repositorio

```
IBM2101_SPECT/
├── main.ipynb                 Notebook principal (capa delgada): configuración, datos, verificaciones, experimentos, resumen
├── README.md                  Este archivo
├── requirements.txt           Versiones fijas de las dependencias
├── pyproject.toml             Configuración de pytest (src/ en el path)
├── src/ibm2101/
│   ├── datos.py               Descarga pública con verificación SHA1/MD5, extracción selectiva e índice de los DICOM
│   ├── conversiones.py        Parte A: µ de NIST (interpolación log-log) y las tres conversiones HU→µ
│   ├── proyector.py           Modelo directo 2D: Radon atenuada (proyección directa y matriz rala H_µ)
│   ├── fantoma.py             Fantoma abdominal 2D, CT simulada, µ-maps y VOIs
│   ├── reconstruccion.py      OSEM (matriz rala) y corrección de Chang
│   ├── simulacion.py          Parte B completa: datos Poisson → reconstrucciones → métricas
│   ├── metricas.py            Sesgo, Δ vs µ real y NRMSE por VOI; tablas media ± DE
│   ├── verificaciones.py      V1–V7: verificaciones del código reportadas en el informe
│   └── figuras.py             Figuras de las Partes A y B (guardan en results/)
├── tests/
│   ├── test_datos.py          Descarga/verificación/extracción con zips sintéticos (sin red)
│   ├── test_verificaciones.py V1–V7 deben pasar
│   └── test_regresion_avance.py  Tablas A y B iguales a las del notebook de avance
└── results/                   Figuras y tablas que genera main.ipynb (se regeneran en cada ejecución)
```

## 4. Datos

**Fuente.** *Lu-177 DOTATATE Anonymized Patient Datasets* (University of Michigan, Deep Blue Data). 2 pacientes
(4 y 6) × 4 tiempos post-inyección, SPECT/CT Siemens Intevo, DICOM. Licencia **CC BY-NC 4.0**.

| Trabajo | Cita | Archivos usados | Tamaño |
|---|---|---|---|
| Proyecciones SPECT y µ-maps | Dewaraja, Y. K., Van, B. J. (2021). *Lu-177 SPECT Projection Data and CT-based Attenuation Coefficient Maps* [Data set]. https://doi.org/10.7302/ctcw-6s13 | `patient_4.zip`, `patient_6.zip` (proyecciones *Reformatted*, µ-map *F3D*) | 60,9 / 51,6 MB |
| SPECT/CT multi-tiempo | Dewaraja, Y. K., Van, B. J. (2021). *Multi-Time Point Lu-177 SPECT/CT Scans* [Data set]. https://doi.org/10.7302/0n8e-rz46 | CT en HU (130 cortes por scan) | 149,7 / 134,1 MB |
| VOIs | Dewaraja, Y. K., Van, B. J. (2021). *Lesion and Organ Volumes of Interest* [Data set]. https://doi.org/10.7302/vhrh-qg23 | RTSTRUCT de lesiones y órganos | 11,2 / 11,5 MB |

**Cómo los obtiene el notebook.** `datos.preparar_datos()` descarga cada zip desde una URL fija, verifica el
**tamaño exacto en bytes y la suma SHA1 (Deep Blue) o MD5 (Zenodo)** publicadas, y solo entonces extrae los
archivos necesarios. Las URLs y sumas están en `src/ibm2101/datos.py` (`FUENTES`).

**Nota de reproducibilidad.** Deep Blue responde HTTP 403 a las descargas hechas desde Google Colab (comprobado el
2-dic-2026; desde un navegador funciona). Por eso cada zip tiene espejos con los mismos bytes:
- CT y VOIs: Zenodo (registros 17271433 y 17680432, mismos DOI).
- Proyecciones (sin copia en Zenodo): release [`datos-v1`](https://github.com/spennerhag/IBM2101_SPECT/releases/tag/datos-v1)
  de este repositorio, con los zips originales sin modificar (redistribución permitida por CC BY-NC 4.0, con
  atribución y sin fines comerciales). Se verifican con la **misma SHA1 que publica Deep Blue**.

**Detalle de los datos públicos.** En el zip de proyecciones del paciente 4, la carpeta del µ-map F3D del scan 1
viene truncada (`C2S1D0-mu-map-F3D12iFIL`); el índice la reconoce por prefijo.

**Agradecimiento (solicitado por los autores).** *We acknowledge Yuni Dewaraja at the University of Michigan for
providing access to Lu-177 patient imaging data and segmentations obtained with support from R01EB022075 awarded by
NIBIB and R01CA240706 awarded by NCI, NIH. Data were shared via the University of Michigan Deep Blue Data sharing
repository.*

## 5. Implementación propia y paquetes usados

**Implementado por el equipo**

| Módulo / función | Qué hace |
|---|---|
| `conversiones.mu_nist`, `conv_escalamiento`, `conv_bilineal`, `conv_logaritmica`, `materiales_prueba` | µ de referencia NIST y las tres conversiones HU→µ; tabla de error por material |
| `proyector.proyectar`, `matriz_sistema`, `supervivencia` | Transformada de Radon atenuada 2D (directa y como matriz rala) |
| `fantoma.fantoma`, `construir_escena` | Fantoma, CT simulada, µ-maps y VOIs |
| `reconstruccion.osem`, `factor_chang`, `chang` | OSEM con subconjuntos de ángulos; corrección de Chang post-reconstrucción |
| `simulacion.experimento_parte_B` | Experimento completo de la Parte B |
| `metricas.tabla_metricas`, `tabla_media_de` | Métricas por VOI |
| `verificaciones.v1…v7`, `todas` | Verificaciones del código |
| `datos.descargar`, `extraer`, `indexar`, `preparar_datos` | Descarga verificada e índice de los DICOM |
| `figuras.*` | Figuras del informe |

**Paquetes públicos**

| Paquete | Uso |
|---|---|
| numpy, scipy (`ndimage.map_coordinates`, `sparse`, `binary_erosion`) | Álgebra, interpolación bilineal en el proyector, matrices ralas, VOIs |
| pandas | Tablas de resultados |
| matplotlib | Figuras |
| PyTomography 3.4.0, pydicom (parte clínica, en desarrollo) | Lectura DICOM, conversión HU→µ en 3D, OSEM con PSF y scatter |

No se adaptó código de terceros. Los coeficientes µ/ρ provienen de las tablas NIST *X-Ray Mass Attenuation
Coefficients* (Hubbell y Seltzer).

## 6. Correspondencia con el informe

Numeración provisional: ajustar al PDF final.

| Informe | Sección de `main.ipynb` | Archivo en `results/` |
|---|---|---|
| Tabla 1 | 4 · Parte A · Tabla 1 | `tabla1_nist.csv` |
| Figura 1 | 4 · Parte A · Figura 1 | `A_conversiones_HU_mu.png` |
| Tabla 2 | 4 · Parte A · Tabla 2 | `tabla2_error_mu.csv` |
| Figura 2 | 4 · Parte B · Figura 2 | `B_fantoma_y_mu_maps.png` |
| Figura 3 | 4 · Parte B · Figura 3 | `B_sinograma.png` |
| Figura 4 | 4 · Parte B · Figura 4 | `B_reconstrucciones.png` |
| Figura 5 | 4 · Parte B · Figura 5 | `B_perfiles.png` |
| Tabla 3 | 4 · Parte B · Tabla 3 | `tabla3_sesgo_vs_verdad.csv` |
| Tabla 4 | 4 · Parte B · Tabla 4 | `tabla4_delta_vs_mu_real.csv` |
| Figura 6 | 4 · Parte B · Figura 6 | `B_resumen_lesiones.png` |
| Verificaciones (§2.1.5b) | 3 · Verificaciones | `verificaciones.csv` |

## 7. Supuestos declarados

Cada supuesto está marcado `[SUPUESTO]` en el código: CT monoenergética a 70 keV; pulmón ICRU-44 con 0,26 g/cm³;
hueso trabecular = 30 % cortical; quiebre de la bilineal en HU = 0; `b` de la logarítmica interpolado linealmente en
HU; simulación 2D sin PSF ni scatter; fantoma geométrico; Chang con µ del agua y contorno tomado de la CT.
