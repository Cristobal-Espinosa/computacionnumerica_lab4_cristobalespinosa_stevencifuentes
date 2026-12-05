import csv
from pathlib import Path

RUTA_DATOS = Path(__file__).resolve().parent.parent / "data" / "lluvia_talca.csv"
NODOS = [39, 42, 45, 51, 54]


def leer_lluvia(ruta):
    datos = {}
    with open(ruta, newline="", encoding="utf-8") as f:
        for fila in csv.DictReader(f):
            if fila["P_mm"].strip() == "":
                continue
            datos[int(fila["t_h"])] = float(fila["P_mm"])
    return datos


def diferencias_divididas(x, y):
    n = len(x)
    tabla = [list(y)]
    for k in range(1, n):
        previa = tabla[k - 1]
        columna = []
        for i in range(n - k):
            valor = (previa[i + 1] - previa[i]) / (x[i + k] - x[i])
            columna.append(valor)
        tabla.append(columna)
    return tabla


def imprimir_tabla(x, tabla):
    n = len(x)
    encabezado = f"{'i':>2} {'x_i':>5} " + " ".join(f"{'orden ' + str(k):>10}" for k in range(n))
    print(encabezado)
    for i in range(n):
        fila = f"{i:>2} {x[i]:>5} "
        for k in range(n):
            fila += f"{tabla[k][i]:>10.4f} " if i < n - k else " " * 11
        print(fila)


def evaluar_progresiva(tabla, x, t):
    """N(t) con la diagonal superior: f[x0], f[x0,x1], ..."""
    suma, producto = 0.0, 1.0
    for k in range(len(x)):
        suma += tabla[k][0] * producto
        producto *= (t - x[k])
    return suma


def evaluar_regresiva(tabla, x, t):
    """N(t) con la diagonal inferior: f[xn], f[x_{n-1},xn], ..."""
    n = len(x)
    suma, producto = 0.0, 1.0
    for k in range(n):
        suma += tabla[k][n - 1 - k] * producto
        producto *= (t - x[n - 1 - k])
    return suma


if __name__ == "__main__":
    datos = leer_lluvia(RUTA_DATOS)
    T_OBJ = 48
    P_REAL = 82.4  # dato recuperado del respaldo (P1.4)

    # --- P1.1: tabla de diferencias divididas (5 nodos) ---
    x = NODOS
    y = [datos[t] for t in x]
    tabla = diferencias_divididas(x, y)
    print("P1.1 - Tabla de diferencias divididas")
    imprimir_tabla(x, tabla)

    # --- P1.2: eleccion de formula y estimacion de P(48) ---
    print(f"\nP1.2 - Distancia de t={T_OBJ} a x0={x[0]}: {T_OBJ - x[0]} h; a x4={x[-1]}: {x[-1] - T_OBJ} h")
    cerca = "regresiva (x4)" if (x[-1] - T_OBJ) < (T_OBJ - x[0]) else "progresiva (x0)"
    print(f"Formula elegida: {cerca}")
    p_prog = evaluar_progresiva(tabla, x, T_OBJ)
    p_regr = evaluar_regresiva(tabla, x, T_OBJ)
    print(f"P(48) progresiva = {p_prog:.4f} mm")
    print(f"P(48) regresiva  = {p_regr:.4f} mm")

    # --- P1.3: error estimado con el nodo extra t=57 ---
    x6 = x + [57]
    y6 = [datos[t] for t in x6]
    tabla6 = diferencias_divididas(x6, y6)
    f_orden5 = tabla6[5][0]
    termino = f_orden5
    for xi in x:
        termino *= (T_OBJ - xi)
    print(f"\nP1.3 - f[x0,...,x5] = {f_orden5:.6f}")
    print(f"Error estimado = f[x0..x5]*(t-x0)...(t-x4) = {termino:.4f} mm")

    # --- P1.4: error real ---
    err_real = P_REAL - p_prog
    print(f"\nP1.4 - Error real (real - estimado) = {err_real:.4f} mm")
    print(f"Error absoluto = {abs(err_real):.4f} mm")
    print(f"Error relativo = {abs(err_real) / P_REAL * 100:.4f} %")