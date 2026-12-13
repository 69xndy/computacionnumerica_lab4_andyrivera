"""Lectura de datos y utilidades compartidas por los scripts."""
import csv
from pathlib import Path

RAIZ = Path(__file__).resolve().parent.parent
DATOS = RAIZ / "data"
RESULTADOS = RAIZ / "results"
RESULTADOS.mkdir(exist_ok=True)

AREA_TALCA_M2 = 232 * 1_000_000      # 232 km²
SEG_DIA = 86_400                     # s


def leer_lluvia():
    """{t [h]: P [mm]}. Omite el dato perdido (t = 48)."""
    with open(DATOS / "lluvia_talca.csv", encoding="utf-8") as f:
        return {int(r["t_h"]): float(r["P_mm"])
                for r in csv.DictReader(f) if r["P_mm"]}


def leer_caudal():
    """{t [días]: Q [m³/s]}."""
    with open(DATOS / "caudal_maule.csv", encoding="utf-8") as f:
        return {int(r["t_dias"]): float(r["Q_m3_s"]) for r in csv.DictReader(f)}


def guardar_tabla(nombre, encabezado, filas):
    """Imprime una tabla Markdown y la guarda en results/."""
    lineas = ["| " + " | ".join(str(c) for c in encabezado) + " |",
              "|" + "---|" * len(encabezado)]
    lineas += ["| " + " | ".join(str(c) for c in fila) + " |" for fila in filas]
    texto = "\n".join(lineas) + "\n"
    (RESULTADOS / nombre).write_text(texto, encoding="utf-8")
    print(texto)
