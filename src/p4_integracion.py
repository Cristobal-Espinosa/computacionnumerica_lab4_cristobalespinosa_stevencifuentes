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

def trapecio_compuesto(q, h):
    """h/2 * [q0 + 2*(q1+...+q_{n-1}) + qn] en todos los tramos."""
    n = len(q) - 1
    return h / 2 * (q[0] + 2 * sum(q[1:n]) + q[n])


def simpson_13_bloques(q, h):
    """Simpson 1/3 por bloques de 2 tramos: h/3 * [f0 + 4 f1 + f2]."""
    total = 0.0
    for i in range(0, len(q) - 1, 2):
        total += h / 3 * (q[i] + 4 * q[i + 1] + q[i + 2])
    return total

def simpson_38_bloques(q, h):
    """Simpson 3/8 por bloques de 3 tramos: 3h/8 * [f0 + 3 f1 + 3 f2 + f3]."""
    total = 0.0
    for i in range(0, len(q) - 1, 3):
        total += 3 * h / 8 * (q[i] + 3 * q[i + 1] + 3 * q[i + 2] + q[i + 3])
    return total