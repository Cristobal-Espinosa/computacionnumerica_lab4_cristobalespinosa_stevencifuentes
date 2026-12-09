

from p1_newton import (NODOS, RUTA_DATOS, diferencias_divididas,
                       evaluar_progresiva, leer_lluvia)

AREA_TALCA_M2 = 232e6      # 232 km2
PISCINA_M3 = 2500.0        # piscina olimpica
P48_REAL = 82.4            # mm, dato recuperado del respaldo


def mm_a_m3(mm, area_m2):
    """1 mm sobre 1 m2 = 0.001 m3."""
    return mm / 1000.0 * area_m2


if __name__ == "__main__":
    lluvia = leer_lluvia(RUTA_DATOS)

    # P(48) estimado con Newton (P1)
    x = NODOS
    tabla = diferencias_divididas(x, [lluvia[t] for t in x])
    p48_est = evaluar_progresiva(tabla, x, 48)

    # ---- P5.1: volumen total en 4 dias ----
    p96 = lluvia[96]
    vol = mm_a_m3(p96, AREA_TALCA_M2)
    print(f"P5.1 - P(96) = {p96:.4f} mm = {p96 / 1000:.4f} m")
    print(f"       Volumen = {p96 / 1000:.4f} m * {AREA_TALCA_M2:.0f} m2 = {vol:,.4f} m3")
    print(f"       Piscinas olimpicas = {vol:,.4f} / {PISCINA_M3:.0f} = {vol / PISCINA_M3:,.4f}")

    # ---- P5.2: lluvia del 23 y 24 de junio ----
    print(f"\nP5.2 - P(24) = {lluvia[24]:.4f}, P(72) = {lluvia[72]:.4f}")
    resumen = {}
    for nombre, p48 in [("estimado", p48_est), ("real", P48_REAL)]:
        dia23 = p48 - lluvia[24]          # 23 jun: t=24 a t=48
        dia24 = lluvia[72] - p48          # 24 jun: t=48 a t=72
        resumen[nombre] = (dia23, dia24)
        print(f"       Con P(48) {nombre} = {p48:.4f} mm -> 23 jun: {dia23:.4f} mm ; 24 jun: {dia24:.4f} mm")
    c23 = resumen["real"][0] - resumen["estimado"][0]
    c24 = resumen["real"][1] - resumen["estimado"][1]
    print(f"       Cambio al pasar de estimado a real: 23 jun {c23:+.4f} mm ; 24 jun {c24:+.4f} mm")

    # ---- P5.3: comprobacion numerica P(96) - P(0) ----
    print(f"\nP5.3 - P(96) - P(0) = {lluvia[96]:.4f} - {lluvia[0]:.4f} = {lluvia[96] - lluvia[0]:.4f} mm")