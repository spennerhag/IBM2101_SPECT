# Números del informe (generado automáticamente desde results/)

## Parte A: error de µ(208 keV) por material [%]

|  | HU | error Escalamiento [%] | error Bilineal [%] | error Logarítmica [%] |
|---|---|---|---|---|
| Pulmón (0.26 g/cm³) | -741.0 | 0.35 | 0.35 | 0.35 |
| Tejido blando | 53.0 | 0.23 | -2.19 | -0.93 |
| Hueso trabecular (w=0.3) | 515.0 | 17.93 | -1.25 | 5.38 |
| Hueso cortical | 1594.0 | 41.62 | 0.0 | -0.0 |
| Adiposo | -79.0 | -2.88 | -2.88 | -2.88 |
| Mama | -1.0 | -1.4 | -1.4 | -1.4 |
| Músculo | 43.0 | 0.22 | -1.76 | -0.72 |
| Agua + yodo 5 mg/mL | 129.0 | 11.55 | 5.44 | 8.44 |
| Agua + yodo 10 mg/mL | 259.0 | 22.82 | 10.74 | 16.07 |
| Agua + yodo 20 mg/mL | 518.0 | 44.56 | 20.96 | 29.1 |

Sensibilidad a la energía efectiva de la CT (error en hueso cortical [%]):

|  | Bilineal | Escalamiento | Logarítmica |
|---|---|---|---|
| 60 | 9.7 | 60.3 | 13.2 |
| 65 | 4.5 | 50.3 | 6.1 |
| 70 | 0.0 | 41.6 | -0.0 |
| 75 | -4.0 | 34.0 | -2.5 |
| 80 | -7.5 | 27.2 | -4.8 |

## Parte B: simulación 2D

Diferencia respecto de la reconstrucción con µ real [%] (media ± DE, 5 realizaciones):

|  | Δ vs µreal Lesión hepática | Δ vs µreal Lesión ósea | Δ vs µreal Hígado (fondo) | Δ vs µreal Tejido blando |
|---|---|---|---|---|
| Sin corrección | -78.5 ± 0.1 | -76.3 ± 0.1 | -78.9 ± 0.1 | -73.4 ± 0.1 |
| Chang | -9.6 ± 0.5 | -15.8 ± 0.6 | -9.4 ± 0.2 | -20.7 ± 0.5 |
| Escalamiento | 0.4 ± 0.0 | 8.9 ± 0.1 | 0.4 ± 0.0 | -0.1 ± 0.0 |
| Bilineal | -2.7 ± 0.0 | -1.7 ± 0.0 | -2.6 ± 0.0 | -2.3 ± 0.0 |
| Logarítmica | -1.1 ± 0.0 | 1.6 ± 0.0 | -1.1 ± 0.0 | -1.1 ± 0.0 |
| µ real | 0.0 ± 0.0 | 0.0 ± 0.0 | 0.0 ± 0.0 | 0.0 ± 0.0 |

Sesgo respecto de la verdad [%] y NRMSE:

|  | sesgo Lesión hepática | sesgo Lesión ósea | sesgo Hígado (fondo) | sesgo Tejido blando | NRMSE_pct |
|---|---|---|---|---|---|
| Sin corrección | -78.1 ± 0.4 | -74.9 ± 0.6 | -78.8 ± 0.2 | -73.3 ± 0.2 | 77.7 ± 0.1 |
| Chang | -7.5 ± 1.5 | -10.9 ± 2.1 | -9.3 ± 0.9 | -20.6 ± 0.8 | 24.9 ± 0.6 |
| Escalamiento | 2.7 ± 1.8 | 15.2 ± 2.2 | 0.5 ± 1.1 | -0.0 ± 1.0 | 24.9 ± 0.7 |
| Bilineal | -0.5 ± 1.7 | 4.0 ± 2.0 | -2.5 ± 1.1 | -2.2 ± 1.0 | 23.7 ± 0.7 |
| Logarítmica | 1.1 ± 1.8 | 7.5 ± 2.1 | -1.0 ± 1.1 | -0.9 ± 1.0 | 24.1 ± 0.7 |
| µ real | 2.3 ± 1.8 | 5.8 ± 2.0 | 0.1 ± 1.1 | 0.1 ± 1.0 | 24.2 ± 0.7 |

Verificaciones V1–V7: 7 de 7 pasan.

## Parte C: pacientes reales

8 adquisiciones, 52 pares VOI–adquisición.

Diferencia de actividad vs µ-map del fabricante [%]: media [mín; máx] por grupo de VOI

|  | Sin corrección | Chang | Escalamiento | Logarítmica | Bilineal |
|---|---|---|---|---|---|
| hígado (n=8) | -77,5 [-81,8; -73,1] | -3,7 [-7,9; -0,6] | +1,0 [+0,0; +1,6] | -0,3 [-0,9; +0,1] | -1,5 [-1,9; -1,3] |
| riñón (n=16) | -78,9 [-83,8; -72,8] | +1,7 [-4,2; +5,5] | +0,2 [-0,5; +0,8] | -0,4 [-1,0; +0,0] | -1,0 [-1,5; -0,5] |
| bazo (n=4) | -77,2 [-77,8; -76,5] | -1,0 [-1,5; +0,0] | +0,9 [+0,7; +1,3] | -0,1 [-0,4; +0,3] | -1,0 [-1,3; -0,7] |
| lesión (n=24) | -73,5 [-83,1; -57,5] | +2,0 [-9,5; +18,3] | +0,6 [-0,3; +1,9] | -0,3 [-0,9; +0,3] | -1,2 [-1,9; -0,3] |

Cifras sueltas del texto:

- Sin corrección: de -83,8 a -57,5 %.
- Máximo |Δ| de las tres conversiones en todas las VOIs: 1.94 %.
- Escalamiento: de -0,5 a +1,9 %.
- Logarítmica: de -1,0 a +0,3 %.
- Bilineal: de -1,9 a -0,3 %.
- Chang en órganos: de -7,9 a +5,5 %.
- Chang máximo: +18,3 % en lesion2 (paciente 4, scan 2, 37 vóxeles).
- VOI más pequeña: lesion2 (paciente 4, scan 1, 27 vóxeles); Chang +14,1 %.

µ por clase de tejido vs fabricante [%] (media, mín, máx sobre 8 adquisiciones):

|  | mean | min | max |
|---|---|---|---|
| ('blando (−100<HU<100)', 'Bilineal') | 2.4 | 1.9 | 2.8 |
| ('blando (−100<HU<100)', 'Escalamiento') | 3.4 | 2.9 | 4.0 |
| ('blando (−100<HU<100)', 'Logarítmica') | 2.9 | 2.4 | 3.4 |
| ('hueso (HU>300)', 'Bilineal') | 5.1 | 2.9 | 7.7 |
| ('hueso (HU>300)', 'Escalamiento') | 24.4 | 21.7 | 27.5 |
| ('hueso (HU>300)', 'Logarítmica') | 11.6 | 9.2 | 14.4 |
| ('pulmón (HU<−400)', 'Bilineal') | -9.9 | -11.8 | -8.0 |
| ('pulmón (HU<−400)', 'Escalamiento') | -9.9 | -11.8 | -8.0 |
| ('pulmón (HU<−400)', 'Logarítmica') | -9.9 | -11.8 | -8.0 |

Desalineación (cambio de actividad vs bilineal alineada [%]):

- cráneo-caudal: máximo |cambio| 15.9 % en lesion1 (paciente 4, dz = -15 mm).
- antero-posterior: máximo |cambio| 16.4 % en lesion4 (paciente 6, dy = +10 mm).
- riñón, cráneo-caudal hasta ±15 mm: máximo |cambio| 1.7 %.
- bazo, cráneo-caudal hasta ±15 mm: máximo |cambio| 2.7 %.
- hígado, cráneo-caudal hasta ±15 mm: máximo |cambio| 9.1 %.
