"""Resumen en texto de todos los números que usa el informe, calculados desde los CSV de results/.

Lo genera la última celda de main.ipynb (results/numeros_informe.md), así que los números del informe
salen siempre de la ejecución en Colab y no hay que copiarlos a mano desde varias tablas. También se puede
correr por consola:  python -m ibm2101.resumen  (desde src/, o con src/ en PYTHONPATH).
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

METODOS_C = ["Sin corrección", "Chang", "Escalamiento", "Logarítmica", "Bilineal"]


def _f(x, dec=1):
    """Número con signo y coma decimal, como se escribe en el informe."""
    return f"{x:+.{dec}f}".replace(".", ",")


def _tabla_md(df):
    # Tabla Markdown simple (no depende del paquete opcional "tabulate").
    cols = [str(c) for c in df.columns]
    filas = ["| " + " | ".join([""] + cols) + " |", "|" + "---|" * (len(cols) + 1)]
    for idx, r in df.iterrows():
        filas.append("| " + " | ".join([str(idx)] + [str(v) for v in r.values]) + " |")
    return "\n".join(filas)


def generar(results="results", salida=None):
    R = Path(results)
    L = ["# Números del informe (generado automáticamente desde results/)", ""]

    # ---------------- Parte A
    L += ["## Parte A: error de µ(208 keV) por material [%]", ""]
    a = pd.concat([pd.read_csv(R / "tabla2_error_mu.csv", index_col=0),
                   pd.read_csv(R / "tabla5_validacion_tejidos.csv", index_col=0)])
    cols = [c for c in a.columns if c.startswith("error")]
    L += [_tabla_md(a[["HU"] + cols].round(2)), ""]
    s = pd.read_csv(R / "A_sensibilidad_energia_CT.csv")
    L += ["Sensibilidad a la energía efectiva de la CT (error en hueso cortical [%]):", "",
          _tabla_md(s.pivot(index="E real [keV]", columns="conversión", values="error hueso cortical [%]")), ""]

    # ---------------- Parte B
    L += ["## Parte B: simulación 2D", "",
          "Diferencia respecto de la reconstrucción con µ real [%] (media ± DE, 5 realizaciones):", "",
          _tabla_md(pd.read_csv(R / "tabla4_delta_vs_mu_real.csv", index_col=0)), "",
          "Sesgo respecto de la verdad [%] y NRMSE:", "",
          _tabla_md(pd.read_csv(R / "tabla3_sesgo_vs_verdad.csv", index_col=0)), ""]
    v = pd.read_csv(R / "verificaciones.csv")
    L += [f"Verificaciones V1–V7: {int(v['pasa'].sum())} de {len(v)} pasan.", ""]

    # ---------------- Parte C
    tv = pd.read_csv(R / "C_actividad_vois.csv")
    L += ["## Parte C: pacientes reales", "",
          f"{tv[['paciente', 'scan']].drop_duplicates().shape[0]} adquisiciones, {len(tv)} pares VOI–adquisición.", "",
          "Diferencia de actividad vs µ-map del fabricante [%]: media [mín; máx] por grupo de VOI", ""]
    filas = {}
    for g in ["hígado", "riñón", "bazo", "lesión"]:
        sub = tv[tv.grupo == g]
        filas[f"{g} (n={len(sub)})"] = {m: f"{_f(sub[f'Δ {m} [%]'].mean())} [{_f(sub[f'Δ {m} [%]'].min())}; "
                                           f"{_f(sub[f'Δ {m} [%]'].max())}]" for m in METODOS_C}
    L += [_tabla_md(pd.DataFrame(filas).T), ""]

    # Cifras que el texto usa sueltas (rangos y extremos), con la VOI de donde salen.
    conv = [f"Δ {m} [%]" for m in ["Escalamiento", "Logarítmica", "Bilineal"]]
    org = tv[tv.grupo != "lesión"]
    ch = tv.loc[tv["Δ Chang [%]"].idxmax()]
    chica = tv.loc[tv["voxeles"].idxmin()]
    L += ["Cifras sueltas del texto:", "",
          f"- Sin corrección: de {_f(tv['Δ Sin corrección [%]'].min())} a {_f(tv['Δ Sin corrección [%]'].max())} %.",
          f"- Máximo |Δ| de las tres conversiones en todas las VOIs: {tv[conv].abs().max().max():.2f} %.",
          *[f"- {m}: de {_f(tv[f'Δ {m} [%]'].min())} a {_f(tv[f'Δ {m} [%]'].max())} %."
            for m in ["Escalamiento", "Logarítmica", "Bilineal"]],
          f"- Chang en órganos: de {_f(org['Δ Chang [%]'].min())} a {_f(org['Δ Chang [%]'].max())} %.",
          f"- Chang máximo: {_f(ch['Δ Chang [%]'])} % en {ch.VOI} (paciente {ch.paciente}, scan {ch.scan}, "
          f"{ch.voxeles} vóxeles).",
          f"- VOI más pequeña: {chica.VOI} (paciente {chica.paciente}, scan {chica.scan}, {chica.voxeles} vóxeles); "
          f"Chang {_f(chica['Δ Chang [%]'])} %.", ""]

    mu = pd.read_csv(R / "C_mu_por_tejido.csv")
    t = mu.groupby(["tejido", "conversion"])["Δ µ vs fabricante [%]"].agg(["mean", "min", "max"]).round(1)
    L += ["µ por clase de tejido vs fabricante [%] (media, mín, máx sobre 8 adquisiciones):", "", _tabla_md(t), ""]

    td = pd.read_csv(R / "C_desalineacion.csv")
    L += ["Desalineación (cambio de actividad vs bilineal alineada [%]):", ""]
    for col, nombre in [("dz", "cráneo-caudal"), ("dy", "antero-posterior")]:
        otro = "dy" if col == "dz" else "dz"
        sub = td[(td[otro] == 0) & (td.dx == 0)]
        e = sub.loc[sub["cambio [%]"].abs().idxmax()]
        L.append(f"- {nombre}: máximo |cambio| {abs(e['cambio [%]']):.1f} % en {e.VOI} (paciente {e.paciente}, "
                 f"{col} = {e[col]:+d} mm).")
    for g in ["riñón", "bazo", "hígado"]:
        sub = td[(td.grupo == g) & (td.dy == 0) & (td.dx == 0) & (td.dz.abs() <= 15)]
        L.append(f"- {g}, cráneo-caudal hasta ±15 mm: máximo |cambio| {sub['cambio [%]'].abs().max():.1f} %.")
    L.append("")

    texto = "\n".join(L)
    if salida:
        Path(salida).write_text(texto, encoding="utf-8")
    return texto


if __name__ == "__main__":
    import sys
    print(generar(sys.argv[1] if len(sys.argv) > 1 else "results"))
