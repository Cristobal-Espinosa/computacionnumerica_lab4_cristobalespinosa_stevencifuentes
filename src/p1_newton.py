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


if __name__ == "__main__":
    datos = leer_lluvia(RUTA_DATOS)
    x = NODOS
    y = [datos[t] for t in x]
    tabla = diferencias_divididas(x, y)
    imprimir_tabla(x, tabla)