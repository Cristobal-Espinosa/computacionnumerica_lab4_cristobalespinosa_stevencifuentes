import csv
from pathlib import Path

RUTA_CAUDAL = Path(__file__).resolve().parent.parent / "data" / "caudal_maule.csv"

H_SEG = 86400.0               # h = 1 dia en segundos
CAUDAL_BASE = 268.15          # m3/s, caudal "sin temporal" (21 jun)
CAPACIDAD_COLBUN_MM3 = 1544.0  # millones de m3
T_INICIO, T_FIN = 0, 12       # 22 jun al 4 jul -> 13 nodos


def leer_caudal(ruta):
    """Devuelve {t_dias: Q}."""
    datos = {}
    with open(ruta, newline="", encoding="utf-8") as f:
        for fila in csv.DictReader(f):
            datos[int(fila["t_dias"])] = float(fila["Q_m3s"])
    return datos
