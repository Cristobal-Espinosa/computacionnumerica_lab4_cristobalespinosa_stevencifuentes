## Pregunta 1 - Interpolación de Newton

### 1.1 Tabla de diferencias divididas

Nodos S = {39, 42, 45, 51, 54} (no equiespaciados). Se usa
f[xᵢ,…,xᵢ₊ₖ] = (f[xᵢ₊₁,…,xᵢ₊ₖ] − f[xᵢ,…,xᵢ₊ₖ₋₁]) / (xᵢ₊ₖ − xᵢ), dividiendo por la distancia real entre extremos.

| i | xᵢ [h] | f[xᵢ] [mm] | orden 1 | orden 2 | orden 3 | orden 4 |
|---|--------|-----------|---------|---------|---------|---------|
| 0 | 39 | 74,4000 | 0,9000 | −0,0778 | 0,0213 | −0,0024 |
| 1 | 42 | 77,1000 | 0,4333 | 0,1778 | −0,0145 | |
| 2 | 45 | 78,4000 | 2,0333 | 0,0037 | | |
| 3 | 51 | 90,6000 | 2,0667 | | | |
| 4 | 54 | 96,8000 | | | | |

Ejemplo: f[39,42] = (77,1 − 74,4)/(42 − 39) = 0,9000 mm/h.

### 1.2 Elección de la fórmula y estimación de P(48)

Distancia de t = 48 a x₀ = 39: 9 h. Distancia a x₄ = 54: 6 h. Como t = 48 está más cerca de x₄, conviene la **fórmula regresiva** (usa la diagonal inferior de la tabla):

N(t) = 96,8 + 2,0667(t−54) + 0,0037(t−54)(t−51) − 0,0145(t−54)(t−51)(t−45) − 0,0024(t−54)(t−51)(t−45)(t−42)

N(48) = 96,8 − 12,4000 + 0,0667 − 0,7833 − 0,7733 = **82,9100 mm**

**¿Cambia con la otra fórmula?** No. La fórmula progresiva da:
74,4 + 0,9(9) − 0,0778(9)(6) + 0,0213(9)(6)(3) − 0,0024(9)(6)(3)(−3) = **82,9100 mm**.
Los 5 nodos determinan un único polinomio de grado ≤ 4 (existencia y unicidad), así que ambas fórmulas son el mismo polinomio escrito de otra forma. Solo cambia el orden de los cálculos, y con ello el redondeo.

### 1.3 Error estimado con el nodo t = 57

Con el nodo extra (6 nodos), f[x₀,…,x₅] = 1,7147×10⁻⁴. El término del error es:

E ≈ f[x₀,…,x₅](t−x₀)(t−x₁)(t−x₂)(t−x₃)(t−x₄) = 1,7147×10⁻⁴ · (9)(6)(3)(−3)(−6) = **+0,5000 mm**

### 1.4 Error real y comparación

| Magnitud | Valor |
|---|---|
| Error real (real − estimado) | 82,4000 − 82,9100 = **−0,5100 mm** |
| Error absoluto | **0,5100 mm** |
| Error relativo | 0,5100 / 82,4000 = **0,6189 %** |
| Error estimado (inciso 3) | **+0,5000 mm** |

**Comparación:** las magnitudes son parecidas (0,50 y 0,51 mm), pero los **signos son opuestos**. El término estimado sugiere que el valor verdadero estaría por encima de 82,91 mm, y en realidad estaba por debajo. El estimador sirve para el orden de magnitud, no para el signo.

**Hipótesis que no se cumple del todo:** la fórmula del error supone que la derivada de orden 5 es continua y regular en el intervalo, y que f[x₀,…,x₅] aproxima f⁽⁵⁾(c)/5!. La lluvia acumulada viene de datos de reanálisis cada 3 horas, con ráfagas y cambios bruscos, así que no es una función suave. Además, el nodo t = 57 queda fuera del intervalo [39, 54] y una sola diferencia de orden 5 es una estimación ruidosa de esa derivada.

## Pregunta 2 - Vandermonde y Lagrange

### 2.1 Sistema de Vandermonde (S = {0, 1, 2, 3})

P₃(t) = a₃t³ + a₂t² + a₁t + a₀, con filas [t³, t², t, 1]:

| | | | | | |
|---|---|---|---|---|---|
| 0 | 0 | 0 | 1 | | 1072,9900 |
| 1 | 1 | 1 | 1 | · [a₃ a₂ a₁ a₀]ᵀ = | 3442,5000 |
| 8 | 4 | 2 | 1 | | 5481,7700 |
| 27 | 9 | 3 | 1 | | 5210,9500 |

Resuelto por eliminación gaussiana con pivoteo parcial:
**P₃(t) = −329,9750 t³ + 824,8050 t² + 1874,6800 t + 1072,9900** [m³/s]

### 2.2 Forma de Lagrange y verificación en t = 2,5

P₃(t) = Σ Qₖ·lₖ(t), con
l₀ = −(t−1)(t−2)(t−3)/6, l₁ = t(t−2)(t−3)/2, l₂ = −t(t−1)(t−3)/2, l₃ = t(t−1)(t−2)/6.

En t = 2,5: l₀ = 0,0625; l₁ = −0,3125; l₂ = 0,9375; l₃ = 0,3125 (suman 1).

P₃(2,5) = 1072,99(0,0625) + 3442,50(−0,3125) + 5481,77(0,9375) + 5210,95(0,3125) = **5758,8619 m³/s**

Con Vandermonde también da 5758,8619 m³/s: ambas formas coinciden, como corresponde al polinomio único.

### 2.3 Peak de la crecida (grado 3)

P₃′(t) = −989,9250 t² + 1649,6100 t + 1874,6800 = 0

Por la fórmula cuadrática: t₁ = −0,7755 y t₂ = 2,4419.

**Raíz elegida: t₂ = 2,4419 d**, porque:
- cae dentro del rango de datos [0, 3] (t₁ es anterior al inicio del evento);
- es un máximo, ya que P₃″(t₂) < 0 (la otra raíz es un mínimo local);
- el resultado tiene sentido hidrológico.

| Resultado | Valor |
|---|---|
| t* | 2,4419 d |
| Fecha y hora | 24 jun 2023, ≈ 10:36 (GMT) |
| Q máx = P₃(t*) | **5764,2986 m³/s** |

(0,4419 d × 24 h = 10,6 h.) La fuente da las fechas en GMT; en invierno Chile está en UTC−4, así que serían ≈ 06:36 hora local.

### 2.4 Grado 2 con S = {1, 2, 3}

P₂(t) = −1155,0450 t² + 5504,4050 t − 906,8600

Vértice: t* = −b/(2a) = −5504,4050 / (2·(−1155,0450)) = **2,3828 d** (≈ 24 jun, 09:11 GMT), con Q máx = **5650,9958 m³/s**.

| | Grado 3 | Grado 2 |
|---|---|---|
| t* [d] | 2,4419 | 2,3828 |
| Q máx [m³/s] | 5764,2986 | 5650,9958 |

Los peaks difieren en 0,0592 d (≈ 1,4 h) y 113,3027 m³/s (≈ 2 %). El grado 3 incluye t = 0 (caudal bajo, antes del temporal), lo que desplaza el peak a más tarde y más alto. El grado 2 usa solo los 3 nodos cercanos al máximo.

**Ambos cálculos son interpolación**, no extrapolación: 2,4419 ∈ [0, 3] y 2,3828 ∈ [1, 3]. Como los datos son promedios diarios, el peak instantáneo real no se observa; ambos valores son estimaciones.

## Pregunta 3 - Diferenciación numérica

### 3.1 Intensidad de la lluvia (fórmula central, h = 3 h)

P′(t) ≈ (P(t+3) − P(t−3)) / 6, error O(h²)

| t [h] | P(t+3) [mm] | P(t−3) [mm] | P′(t) [mm/h] |
|-------|-------------|-------------|--------------|
| 6 | 23,6000 | 1,4000 | 3,7000 |
| 18 | 53,0000 | 36,7000 | 2,7167 |
| 30 | 70,7000 | 55,8000 | 2,4833 |
| 54 | 102,2000 | 90,6000 | 1,9333 |
| 78 | 149,7000 | 122,7000 | **4,5000** |

La lluvia fue más intensa en **t = 78 h** (25 jun, 06:00): 4,5000 mm/h.

### 3.2 Efecto de h

Con h = 1 h: P′(78) ≈ (148,7000 − 141,5000)/2 = **3,6000 mm/h**; con h = 3 h: 4,5000 mm/h (diferencia 0,9000 mm/h).

Con h = 1 h se usan las lecturas de las 05:00 y 07:00, que rodean las 06:00. Con h = 3 h se usan las de las 03:00 y 09:00, una ventana de 6 horas que promedia lo ocurrido. Entre t = 75 y t = 77 cayeron 18,8 mm (≈ 9,4 mm/h), y esa ráfaga previa infla el valor de h = 3 h. **h = 1 h representa mejor la intensidad a las 06:00**: su error de truncamiento O(h²) es menor y, sobre todo, la lluvia no es una función suave, así que una ventana corta describe mejor el instante.

### 3.3 Volumen por hora sobre Talca

4,5000 mm/h = 0,0045 m/h

0,0045 m/h × 232.000.000 m² = **1.044.000 m³/h** (≈ 417,6 piscinas olímpicas de 2.500 m³ por hora)

### 3.4 Tasa de variación del caudal (h = 1 día)

Q′(t) ≈ (Q(t+1) − Q(t−1)) / 2

| t [días] | Fecha | Q′(t) [(m³/s)/día] |
|----------|-------|--------------------|
| 1 | 23 jun | **2204,3900** |
| 2 | 24 jun | 884,2250 |
| 3 | 25 jun | −975,4700 |
| 4 | 26 jun | **−1398,2450** |
| 5 | 27 jun | −775,1500 |
| 6 | 28 jun | −377,9350 |
| 7 | 29 jun | −261,3600 |

- El río **subió más rápido el 23 de junio** (+2204,3900 (m³/s)/día).
- **Bajó más rápido el 26 de junio** (−1398,2450 (m³/s)/día).
- **Q′ cambia de signo entre el 24 y el 25 de junio** (t = 2 y t = 3).

**Relación con P2:** el máximo de Q ocurre donde Q′ = 0, y el peak del polinomio (t* = 2,4419) cae justo en ese intervalo. Una interpolación lineal entre los dos valores de Q′ da el cero en t ≈ 2,4755, cercano a 2,4419, lo que respalda el resultado de P2.