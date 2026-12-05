import csv
import math
from datetime import datetime, timedelta
from pathlib import Path

RUTA_DATOS = Path(__file__).resolve().parent.parent / "data" / "caudal_maule.csv"
FECHA_T0 = datetime(2023, 6, 22, 0, 0)  # 22 jun 2023, 00:00 (GMT segun la fuente)


def leer_caudal(ruta):
    datos = {}
    with open(ruta, newline="", encoding="utf-8") as f:
        for fila in csv.DictReader(f):
            datos[int(fila["t_dias"])] = float(fila["Q_m3s"])
    return datos


def resolver_gauss(A, b):
    n = len(b)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for k in range(n):
        piv = max(range(k, n), key=lambda i: abs(M[i][k]))
        M[k], M[piv] = M[piv], M[k]
        for i in range(k + 1, n):
            m = M[i][k] / M[k][k]
            for j in range(k, n + 1):
                M[i][j] -= m * M[k][j]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        s = sum(M[i][j] * x[j] for j in range(i + 1, n))
        x[i] = (M[i][n] - s) / M[i][i]
    return x


def vandermonde(nodos, valores):
    n = len(nodos)
    A = [[xi ** (n - 1 - j) for j in range(n)] for xi in nodos]
    coef = resolver_gauss(A, valores)
    return A, coef


def evaluar_poly(coef, t):
    r = 0.0
    for c in coef:
        r = r * t + c
    return r


def derivar(coef):
    n = len(coef) - 1
    return [coef[i] * (n - i) for i in range(n)]


def lagrange(nodos, valores, t):
    total = 0.0
    for k, xk in enumerate(nodos):
        lk = 1.0
        for i, xi in enumerate(nodos):
            if i != k:
                lk *= (t - xi) / (xk - xi)
        total += valores[k] * lk
    return total


def raices_cuadratica(a, b, c):
    disc = b * b - 4 * a * c
    return [(-b + math.sqrt(disc)) / (2 * a), (-b - math.sqrt(disc)) / (2 * a)]


def fecha_hora(t_dias):
    return FECHA_T0 + timedelta(days=t_dias)


if __name__ == "__main__":
    datos = leer_caudal(RUTA_DATOS)

    S3 = [0, 1, 2, 3]
    Q3 = [datos[t] for t in S3]
    A, coef3 = vandermonde(S3, Q3)
    print("P2.1 - Matriz de Vandermonde A y vector B")
    for fila, q in zip(A, Q3):
        print("  ", [f"{v:.4f}" for v in fila], "|", f"{q:.4f}")
    a3, a2, a1, a0 = coef3
    print(f"P3(t) = {a3:.4f} t^3 + {a2:.4f} t^2 + {a1:.4f} t + {a0:.4f}")

    p_v = evaluar_poly(coef3, 2.5)
    p_l = lagrange(S3, Q3, 2.5)
    print(f"\nP2.2 - P3(2.5) Vandermonde = {p_v:.4f} m3/s ; Lagrange = {p_l:.4f} m3/s")

    d = derivar(coef3)
    print(f"\nP2.3 - P3'(t) = {d[0]:.4f} t^2 + {d[1]:.4f} t + {d[2]:.4f}")
    r1, r2 = raices_cuadratica(*d)
    print(f"Raices de P3'(t)=0: t1 = {r1:.4f}, t2 = {r2:.4f}")
    t_peak = next(r for r in (r1, r2) if 0 <= r <= 3)  # raiz dentro de [0,3]
    q_peak = evaluar_poly(coef3, t_peak)
    print(f"t* = {t_peak:.4f} d -> {fecha_hora(t_peak):%d-%m-%Y %H:%M}")
    print(f"Q max = P3(t*) = {q_peak:.4f} m3/s")

    S2 = [1, 2, 3]
    Q2 = [datos[t] for t in S2]
    _, coef2 = vandermonde(S2, Q2)
    b2, b1, b0 = coef2
    t2 = -b1 / (2 * b2)
    q2 = evaluar_poly(coef2, t2)
    print(f"\nP2.4 - P2(t) = {b2:.4f} t^2 + {b1:.4f} t + {b0:.4f}")
    print(f"t* = {t2:.4f} d -> {fecha_hora(t2):%d-%m-%Y %H:%M}")
    print(f"Q max = P2(t*) = {q2:.4f} m3/s")
    print(f"Diferencia entre peaks: dt = {abs(t2 - t_peak):.4f} d, dQ = {abs(q2 - q_peak):.4f} m3/s")