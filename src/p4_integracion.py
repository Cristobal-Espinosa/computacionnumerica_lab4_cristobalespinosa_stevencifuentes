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

def newton_cotes_n4_bloques(q, h):
    """Newton-Cotes cerrada n=4 (Boole) por bloques de 4 tramos:
    2h/45 * [7 f0 + 32 f1 + 12 f2 + 32 f3 + 7 f4]."""
    total = 0.0
    for i in range(0, len(q) - 1, 4):
        total += 2 * h / 45 * (7 * q[i] + 32 * q[i + 1] + 12 * q[i + 2]
                               + 32 * q[i + 3] + 7 * q[i + 4])
    return total


def a_mm3(volumen_m3):
    return volumen_m3 / 1e6


if __name__ == "__main__":
    caudal = leer_caudal(RUTA_CAUDAL)
    q = [caudal[t] for t in range(T_INICIO, T_FIN + 1)]   # 13 nodos
    print(f"Nodos: {len(q)} | h = {H_SEG:.0f} s")

    v_trap = trapecio_compuesto(q, H_SEG)
    v_s13 = simpson_13_bloques(q, H_SEG)
    v_s38 = simpson_38_bloques(q, H_SEG)
    v_nc4 = newton_cotes_n4_bloques(q, H_SEG)

    print(f"\nP4.1 Trapecio (12 tramos):          {v_trap:,.4f} m3 = {a_mm3(v_trap):.4f} Mm3")
    print(f"P4.2 Simpson 1/3 (6 bloques de 2):  {v_s13:,.4f} m3 = {a_mm3(v_s13):.4f} Mm3")
    print(f"P4.3 Simpson 3/8 (4 bloques de 3):  {v_s38:,.4f} m3 = {a_mm3(v_s38):.4f} Mm3")
    print(f"P4.4 Newton-Cotes n=4 (3 bloques):  {v_nc4:,.4f} m3 = {a_mm3(v_nc4):.4f} Mm3")
    dias = T_FIN - T_INICIO
    v_base = CAUDAL_BASE * dias * H_SEG
    exceso = v_s13 - v_base
    porcentaje = exceso / (CAPACIDAD_COLBUN_MM3 * 1e6) * 100
    print(f"\nP4.5 Volumen base = {CAUDAL_BASE} m3/s * {dias} d * {H_SEG:.0f} s = {v_base:,.4f} m3 = {a_mm3(v_base):.4f} Mm3")
    print(f"     Exceso = {a_mm3(v_s13):.4f} - {a_mm3(v_base):.4f} = {a_mm3(exceso):.4f} Mm3")
    print(f"     Equivale a {porcentaje:.4f} % de la capacidad de Colbun ({CAPACIDAD_COLBUN_MM3:.0f} Mm3)")