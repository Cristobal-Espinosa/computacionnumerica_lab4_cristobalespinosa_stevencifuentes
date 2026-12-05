import csv
from datetime import datetime, timedelta
from pathlib import Path

RAIZ = Path(__file__).resolve().parent.parent
RUTA_LLUVIA = RAIZ / "data" / "lluvia_talca.csv"
RUTA_CAUDAL = RAIZ / "data" / "caudal_maule.csv"

AREA_TALCA_M2 = 232e6          # 232 km2 en m2
FECHA_T0_LLUVIA = datetime(2023, 6, 22, 0, 0)

P_HORARIO = {77: 141.5, 79: 148.7}


def leer_serie(ruta, col_x, col_y, tipo_x=int):
    datos = {}
    with open(ruta, newline="", encoding="utf-8") as f:
        for fila in csv.DictReader(f):
            if fila[col_y].strip() == "":
                continue
            datos[tipo_x(fila[col_x])] = float(fila[col_y])
    return datos


def derivada_central(f, t, h):
    return (f[t + h] - f[t - h]) / (2 * h)


if __name__ == "__main__":
    lluvia = leer_serie(RUTA_LLUVIA, "t_h", "P_mm")
    caudal = leer_serie(RUTA_CAUDAL, "t_dias", "Q_m3s")

    print("P3.1 - Intensidad de lluvia (h = 3 h)")
    print(f"{'t [h]':>6} {'P(t+h)':>9} {'P(t-h)':>9} {'P_prima [mm/h]':>14}")
    resultados = {}
    for t in [6, 18, 30, 54, 78]:
        d = derivada_central(lluvia, t, 3)
        resultados[t] = d
        print(f"{t:>6} {lluvia[t + 3]:>9.4f} {lluvia[t - 3]:>9.4f} {d:>14.4f}")
    t_max = max(resultados, key=resultados.get)
    i_max = resultados[t_max]
    hora = FECHA_T0_LLUVIA + timedelta(hours=t_max)
    print(f"Mayor intensidad: t = {t_max} h ({hora:%d-%m-%Y %H:%M}) -> {i_max:.4f} mm/h")

    d_h1 = (P_HORARIO[79] - P_HORARIO[77]) / (2 * 1)
    print(f"\nP3.2 - P'(78) con h = 1 h: ({P_HORARIO[79]:.4f} - {P_HORARIO[77]:.4f}) / 2 = {d_h1:.4f} mm/h")
    print(f"       P'(78) con h = 3 h: {resultados[78]:.4f} mm/h")
    print(f"       Diferencia: {abs(resultados[78] - d_h1):.4f} mm/h")

    vol_h = (i_max / 1000.0) * AREA_TALCA_M2
    print(f"\nP3.3 - {i_max:.4f} mm/h = {i_max / 1000:.4f} m/h")
    print(f"       Caudal sobre Talca = {i_max / 1000:.4f} m/h * {AREA_TALCA_M2:.0f} m2 = {vol_h:.4f} m3/h")
    print(f"       (equivale a {vol_h / 2500:.4f} piscinas olimpicas por hora)")

    print("\nP3.4 - Q'(t) del rio Maule (h = 1 dia)")
    print(f"{'t [dias]':>8} {'fecha':>7} {'Q(t+1)':>10} {'Q(t-1)':>10} {'Q_prima':>12}")
    dq = {}
    for t in range(1, 8):
        dq[t] = derivada_central(caudal, t, 1)
        fecha = FECHA_T0_LLUVIA + timedelta(days=t)
        print(f"{t:>8} {fecha:%d-%m} {caudal[t + 1]:>10.4f} {caudal[t - 1]:>10.4f} {dq[t]:>12.4f}")
    t_sube = max(dq, key=dq.get)
    t_baja = min(dq, key=dq.get)
    print(f"Sube mas rapido: t = {t_sube} ({(FECHA_T0_LLUVIA + timedelta(days=t_sube)):%d-%m}) -> {dq[t_sube]:.4f} (m3/s)/dia")
    print(f"Baja mas rapido: t = {t_baja} ({(FECHA_T0_LLUVIA + timedelta(days=t_baja)):%d-%m}) -> {dq[t_baja]:.4f} (m3/s)/dia")
    for t in range(1, 7):
        if dq[t] > 0 >= dq[t + 1]:
            t_cero = t + dq[t] / (dq[t] - dq[t + 1])
            print(f"Q' cambia de signo entre t = {t} y t = {t + 1}; cero (interp. lineal) en t = {t_cero:.4f} d")