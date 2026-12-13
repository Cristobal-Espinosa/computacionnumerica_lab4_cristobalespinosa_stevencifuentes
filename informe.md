# Laboratorio 4 - Cálculo Numérico
Sistema frontal de junio 2023 en el Maule

**Integrantes:** Cristóbal Espinosa y Steven Cifuentes

Todos los resultados se entregan con 4 decimales y con sus unidades. Los datos de lluvia (Tabla 1) son una estimación de reanálisis ERA5 y los de caudal (Tabla 2) son caudales modelados por GloFAS; las fechas están en GMT.


## Pregunta 1 - Interpolación de Newton

### 1.1 Tabla de diferencias divididas

Nodos S = {39, 42, 45, 51, 54} (no equiespaciados). Se usa
f[xᵢ,…,xᵢ₊ₖ] = (f[xᵢ₊₁,…,xᵢ₊ₖ] − f[xᵢ,…,xᵢ₊ₖ₋₁]) / (xᵢ₊ₖ − xᵢ), dividiendo por la distancia real entre extremos.

| i | xᵢ [h] | f[xᵢ] [mm] | orden 1 [mm/h] | orden 2 [mm/h²] | orden 3 [mm/h³] | orden 4 [mm/h⁴] |
|---|--------|-----------|---------|---------|---------|---------|
| 0 | 39 | 74,4000 | 0,9000 | −0,0778 | 0,0213 | −0,0024 |
| 1 | 42 | 77,1000 | 0,4333 | 0,1778 | −0,0145 | |
| 2 | 45 | 78,4000 | 2,0333 | 0,0037 | | |
| 3 | 51 | 90,6000 | 2,0667 | | | |
| 4 | 54 | 96,8000 | | | | |

Ejemplo: f[39,42] = (77,1 − 74,4)/(42 − 39) = 0,9000 mm/h.

Las diferencias divididas de primer orden muestran la intensidad media de lluvia en cada tramo (en mm/h): pasa de valores moderados como 0,4333 mm/h en el tramo [42, 45] a cerca de 2 mm/h en los tramos siguientes (2,0333 y 2,0667 mm/h), reflejando que la lluvia se intensificó después de t = 45 h.

### 1.2 Elección de la fórmula y estimación de P(48)

Distancia de t = 48 a x₀ = 39: 9 h. Distancia a x₄ = 54: 6 h. Como t = 48 está más cerca de x₄, conviene la **fórmula regresiva** (usa la diagonal inferior de la tabla):

N(t) = 96,8 + 2,0667(t−54) + 0,0037(t−54)(t−51) − 0,0145(t−54)(t−51)(t−45) − 0,0024(t−54)(t−51)(t−45)(t−42)

N(48) = 96,8 − 12,4000 + 0,0667 − 0,7833 − 0,7733 = **82,9100 mm**

**¿Cambia con la otra fórmula?** No. La fórmula progresiva da:
74,4 + 0,9(9) − 0,0778(9)(6) + 0,0213(9)(6)(3) − 0,0024(9)(6)(3)(−3) = **82,9100 mm**.
Los 5 nodos determinan un único polinomio de grado ≤ 4 (existencia y unicidad), así que ambas fórmulas son el mismo polinomio escrito de otra forma. Solo cambia el orden de los cálculos, y con ello el redondeo.

Términos calculados con coeficientes sin redondear:
- Regresiva: 96,8000 − 12,4000 + 0,0667 − 0,7833 − 0,7733 ≈ 82,9100 mm
- Progresiva: 74,4000 + 8,1000 − 4,2000 + 3,4500 + 1,1600 = 82,9100 mm

Este valor de 82,9100 mm corresponde a la lluvia acumulada estimada desde el 22 de junio hasta las 00:00 del 24 de junio (t = 48 h); frente al acumulado total de los 4 días (155,8000 mm), representa cerca del 53 % de toda la lluvia del evento, lo que indica que a la mitad del período ya había caído más de la mitad del agua.

### 1.3 Error estimado con el nodo t = 57

Con el nodo extra (6 nodos):
f[x₀,…,x₅] = (f[x₁,…,x₅] − f[x₀,…,x₄]) / (x₅ − x₀) = (0,00069959 − (−0,00238683)) / (57 − 39) = 1,7147×10⁻⁴ mm/h⁵

El término del error es:

E ≈ f[x₀,…,x₅](t−x₀)(t−x₁)(t−x₂)(t−x₃)(t−x₄) = 1,7147×10⁻⁴ · (9)(6)(3)(−3)(−6) = **+0,5000 mm**

Un error estimado de +0,5000 mm es pequeño frente a la lluvia acumulada estimada de N(48) = 82,9100 mm (equivale a cerca del 0,6 % de ese valor), aunque en este caso tiene signo opuesto al error real de −0,5100 mm.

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

De la primera fila, a₀ = 1072,99. Restándolo en las demás:

- (E1) a₃ + a₂ + a₁ = 2369,51
- (E2) 8a₃ + 4a₂ + 2a₁ = 4408,78
- (E3) 27a₃ + 9a₂ + 3a₁ = 4137,96

Eliminando a₁:

- (E4) = E2 − 2·E1: 6a₃ + 2a₂ = −330,24
- (E5) = E3 − 3·E1: 24a₃ + 6a₂ = −2970,57

E5 − 3·E4: 6a₃ = −1979,85, así que a₃ = −329,9750; luego a₂ = 824,8050 y a₁ = 1874,6800. El código lo resuelve con eliminación gaussiana con pivoteo parcial.

El polinomio P₃(t) aproxima la evolución del caudal del río Maule en el intervalo t ∈ [0, 3] días (22 al 25 de junio de 2023), donde el coeficiente independiente a₀ = 1072,9900 m³/s corresponde al caudal inicial en t = 0; es válido únicamente dentro de ese rango de interpolación y no conviene extrapolarlo fuera de él.

### 2.2 Forma de Lagrange y verificación en t = 2,5

P₃(t) = Σ Qₖ·lₖ(t), con
l₀ = −(t−1)(t−2)(t−3)/6, l₁ = t(t−2)(t−3)/2, l₂ = −t(t−1)(t−3)/2, l₃ = t(t−1)(t−2)/6.

En t = 2,5: l₀ = 0,0625; l₁ = −0,3125; l₂ = 0,9375; l₃ = 0,3125 (suman 1).

P₃(2,5) = 1072,99(0,0625) + 3442,50(−0,3125) + 5481,77(0,9375) + 5210,95(0,3125) = **5758,8619 m³/s**

Con Vandermonde también da 5758,8619 m³/s: ambas formas coinciden, como corresponde al polinomio único.

### 2.3 Peak de la crecida (grado 3)

P₃′(t) = −989,9250 t² + 1649,6100 t + 1874,6800 = 0

Por la fórmula cuadrática:

```
t = [−1649,61 ± √(1649,61² − 4·(−989,925)·1874,68)] / (2·(−989,925))
  = (−1649,61 ± 3185,0249) / (−1979,85)
```
t₁ = −0,7755 d y t₂ = 2,4419 d


**Raíz elegida: t₂ = 2,4419 d**, porque:
- cae dentro del rango de datos [0, 3] (t₁ es anterior al inicio del evento);
- es un máximo, ya que P₃″(t) = −1979,85t + 1649,61 y P₃″(2,4419) ≈ −3184,99 < 0;
- el resultado tiene sentido hidrológico.

| Resultado | Valor |
|---|---|
| t* | 2,4419 d |
| Fecha y hora | 24 jun 2023, ≈ 10:36 (GMT) |
| Q máx = P₃(t*) | **5764,2986 m³/s** |

P₃(2,4419) = −329,9750(2,4419)³ + 824,8050(2,4419)² + 1874,6800(2,4419) + 1072,9900
= −4804,6821 + 4918,2096 + 4577,7811 + 1072,9900 = 5764,2986 m³/s

(0,4419 d × 24 h = 10,6 h.) La fuente da las fechas en GMT; en invierno Chile está en UTC−4, así que serían ≈ 06:36 hora local.

### 2.4 Grado 2 con S = {1, 2, 3}

Con P₂(t) = at² + bt + c, al evaluar en t = 1, 2 y 3:

a + b + c = 3442,50

4a + 2b + c = 5481,77

9a + 3b + c = 5210,95

Restando ecuaciones consecutivas: 3a + b = 2039,27 y 5a + b = −270,82.
Entonces a = −1155,0450; b = 5504,4050; c = −906,8600.

P₂(t) = −1155,0450 t² + 5504,4050 t − 906,8600

Vértice: t* = −b/(2a) = −5504,4050 / (2·(−1155,0450)) = **2,3828 d** (≈ 24 jun, 09:11 GMT), con Q máx = **5650,9958 m³/s**.

Q máx = P₂(2,3828) = −1155,0450(2,3828)² + 5504,4050(2,3828) − 906,8600 = −6558,0404 + 13115,8962 − 906,8600 = **5650,9958 m³/s**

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

En el momento de mayor intensidad (25 de junio a las 06:00, con 4,5000 mm/h), sobre Talca caía el equivalente a 1.044.000 m³/h —unos 290 m³/s—, lo que es comparable con el caudal base del río Maule antes del temporal (268,15 m³/s).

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

Ejemplo: Q′(1) = (5481,77 − 1072,99) / 2 = 2204,3900 (m³/s)/día


## Pregunta 4 - Integración de Newton-Cotes por bloques

Volumen que pasó por el río entre t = 0 y t = 12 (13 nodos), con h = 1 día = 86.400 s. Como Q está en m³/s, el paso se expresa en segundos para que el resultado quede en m³.

Cantidad de tramos y bloques (12 tramos sirven para las cuatro reglas, porque 12 es múltiplo de 1, 2, 3 y 4):

| Regla | Tramos por bloque | Bloques |
|---|---|---|
| Trapecio | 1 | 12 |
| Simpson 1/3 | 2 | 6 |
| Simpson 3/8 | 3 | 4 |
| Newton-Cotes n = 4 | 4 | 3 |

### 4.1 Trapecio (12 tramos)

V ≈ (h/2) [Q₀ + 2(Q₁ + … + Q₁₁) + Q₁₂]

Σ(Q₁ … Q₁₁) = 29.416,7200 m³/s

V ≈ 43.200 · [1072,99 + 2(29.416,72) + 1488,36] = 43.200 · 61.394,79 = 2.652.254.928 m³ = **2652,2549 Mm³**

Este volumen de 2652,2549 Mm³ representa el agua total que pasó por el río en los 12 días según la regla del trapecio compuesto, y es el valor más bajo obtenido entre las cuatro reglas de Newton-Cotes.

### 4.2 Simpson 1/3 (6 bloques de 2 tramos)

V ≈ Σ (h/3) [Q₂ₖ + 4Q₂ₖ₊₁ + Q₂ₖ₊₂], con h/3 = 28.800 s.

- [0,2]: 28.800 (1072,99 + 4·3442,50 + 5481,77) = 585.353.088 m³
- [2,4]: 28.800 (5481,77 + 4·5210,95 + 3530,83) = 859.864.320 m³
- [4,6]: 28.800 (3530,83 + 4·2414,46 + 1980,53) = 436.872.960 m³
- [6,8]: 28.800 (1980,53 + 4·1658,59 + 1457,81) = 290.093.760 m³
- [8,10]: 28.800 (1457,81 + 4·1329,45 + 1376,21) = 234.772.416 m³
- [10,12]: 28.800 (1376,21 + 4·1533,62 + 1488,36) = 259.172.640 m³

Suma de los 6 bloques: 2.666.129.184 m³ = **2666,1292 Mm³**

Simpson 1/3 entrega 2666,1292 Mm³, lo que difiere en +13,8743 Mm³ (unos 13,9 Mm³) respecto del trapecio al aproximar cada par de tramos con una parábola.

### 4.3 Simpson 3/8 (4 bloques de 3 tramos)

V ≈ Σ (3h/8) [Q₃ₖ + 3Q₃ₖ₊₁ + 3Q₃ₖ₊₂ + Q₃ₖ₊₃], con 3h/8 = 32.400 s.
- [0,3]: 32.400 (1072,99 + 3·3442,50 + 3·5481,77 + 5210,95) = 1.071.038.700 m³
- [3,6]: 32.400 (5210,95 + 3·3530,83 + 3·2414,46 + 1980,53) = 810.886.140 m³
- [6,9]: 32.400 (1980,53 + 3·1658,59 + 3·1457,81 + 1329,45) = 410.157.432 m³
- [9,12]: 32.400 (1329,45 + 3·1376,21 + 3·1533,62 + 1488,36) = 374.132.520 m³

Suma de los 4 bloques: 2.666.214.792 m³ = **2666,2148 Mm³**

Simpson 3/8 arroja 2666,2148 Mm³ y difiere en menos de 0,1 Mm³ (0,0856 Mm³) frente a Simpson 1/3, mostrando que ambas reglas de orden superior coinciden casi exactamente en este cálculo.

### 4.4 Newton-Cotes cerrada de n = 4 (3 bloques de 4 tramos)

V ≈ Σ (2h/45) [7Q₄ₖ + 32Q₄ₖ₊₁ + 12Q₄ₖ₊₂ + 32Q₄ₖ₊₃ + 7Q₄ₖ₊₄], con 2h/45 = 3840 s.
- [0,4]: 3.840 (7·1072,99 + 32·3442,50 + 12·5481,77 + 32·5210,95 + 7·3530,83) = 1.439.686.579,2 m³
- [4,8]: 3.840 (7·3530,83 + 32·2414,46 + 12·1980,53 + 32·1658,59 + 7·1457,81) = 725.853.849,6 m³
- [8,12]: 3.840 (7·1457,81 + 32·1329,45 + 12·1376,21 + 32·1533,62 + 7·1488,36) = 494.422.848 m³

Suma de los 3 bloques: 2.659.963.276,8 m³ = **2659,9633 Mm³**

Newton-Cotes cerrada con n = 4 entrega 2659,9633 Mm³, quedando en una posición intermedia entre el trapecio (2652,2549 Mm³) y las dos reglas de Simpson (≈ 2666,1–2666,2 Mm³).

### 4.5 Exceso sobre el caudal base y comparación con Colbún

Volumen sin temporal: 268,15 m³/s × 12 d × 86.400 s/d = 278.017.920 m³ = 278,0179 Mm³.

Exceso (resultado del inciso 2): 2666,1292 − 278,0179 = **2388,1113 Mm³**.

Porcentaje de la capacidad del embalse Colbún (1544 Mm³): 2388,1113 / 1544 × 100 = **154,6704 %**.

El agua adicional que llevó el río en esos 12 días equivale a más de una vez y media la capacidad de Colbún.

### Resumen de P4

| Regla | Volumen [Mm³] |
|---|---|
| Trapecio | 2652,2549 |
| Simpson 1/3 | 2666,1292 |
| Simpson 3/8 | 2666,2148 |
| Newton-Cotes n = 4 | 2659,9633 |

La diferencia entre el menor y el mayor es ≈ 0,5 %, por lo que las cuatro reglas coinciden dentro de ±1 %.

---

## Pregunta 5 - Volúmenes llovidos y análisis crítico

### 5.1 Volumen total sobre Talca en 4 días

1 mm de lluvia equivale a 0,001 m³ por m². P(96) = 155,8000 mm = 0,1558 m. Superficie: 232 km² = 232.000.000 m².

Volumen = 0,1558 m × 232.000.000 m² = **36.145.600 m³**

Piscinas olímpicas de 2.500 m³: 36.145.600 / 2500 = **14.458,2400 piscinas**.

Los 36.145.600 m³ caídos sobre Talca en 4 días equivalen a 14.458,2400 piscinas olímpicas de 2.500 m³; en comparación con el volumen total del río calculado en P4 (≈ 2652–2666 Mm³), es una fracción menor (alrededor del 1,36 %), aunque corresponde a 4 días de lluvia sobre Talca frente a 12 días de escurrimiento del caudal del Maule.

### 5.2 Lluvia del 23 y del 24 de junio

El 23 de junio corresponde al tramo t = 24 a 48, y el 24 de junio al tramo t = 48 a 72. Con P(24) = 54,6000 mm y P(72) = 114,8000 mm:

| | P(48) [mm] | 23 jun = P(48) − P(24) [mm] | 24 jun = P(72) − P(48) [mm] |
|---|---|---|---|
| Estimado (Newton) | 82,9100 | 28,3100 | 31,8900 |
| Real (respaldo) | 82,4000 | 27,8000 | 32,4000 |
| Cambio (real − estimado) | −0,5100 | −0,5100 | +0,5100 |

Al usar el valor real, el 23 de junio baja 0,5100 mm y el 24 de junio sube 0,5100 mm. El total de los dos días no cambia, porque solo se redistribuye la lluvia entre ambos.

### 5.3 P(96) − P(0) como integral de la intensidad

Como i(t) = P′(t), el Teorema Fundamental del Cálculo da

∫₀⁹⁶ i(t) dt = P(96) − P(0) = 155,8000 − 0,0000 = 155,8000 mm.

Es decir, la integral de la intensidad es la lluvia acumulada total. En forma discreta, al sumar los incrementos de cada intervalo de 3 horas, (P₃ − P₀) + (P₆ − P₃) + …, los términos intermedios se cancelan y queda solo P(96) − P(0).

**Relación con P3 y P4:** P3 va de la lluvia acumulada P a la intensidad i derivando, y esta pregunta va de i a P integrando: son operaciones inversas. P4 hace lo mismo con el caudal: integrar Q(t) en el tiempo entrega el volumen total que pasó por el río.

### 5.4 Confiabilidad de los volúmenes de P4

Aunque los órdenes teóricos son O(h²) para el trapecio, O(h⁴) para Simpson 1/3 y 3/8, y O(h⁶) para Newton-Cotes n = 4, un orden mayor exige suavidad en la función, supuesto que falla cuando el caudal salta de 1072,99 a 3442,50 m³/s en un día. Elegimos Simpson 1/3 (2666,1292 Mm³) por sobre Simpson 3/8 (2666,2148 Mm³) porque comparten el mismo orden O(h⁴) y sus resultados casi coinciden (difieren en menos de 0,1 Mm³), pero Simpson 1/3 usa bloques más cortos de 2 tramos. Finalmente, como los datos son promedios diarios y no valores instantáneos, usar un orden más alto no agrega información que los datos no tienen y las cuatro reglas coinciden dentro de un 0,5 %.

## Prompts utilizados

Herramienta usada: Claude (Anthropic), modelo Sonnet 5.5. Las filas indican "(Steven)" cuando el prompt es suyo; las demás son de Cristóbal.

Los prompts están copiados tal cual fueron escritos.


| N° | Pregunta e inciso | Herramienta y modelo | Prompt (textual) | Qué usó de la respuesta | Cómo lo verificó |
|---|---|---|---|---|---|
| 1 | Repositorio y Git | Claude, Sonnet 5.5 | "Guíame para lograr realizar lo que esta en este archivo" | Comandos de Git (init, ramas, remoto, commits), plan de trabajo y estructura de carpetas | Ejecuté los comandos en PowerShell y comprobé en GitHub que aparecen las ramas y los commits |
| 2 | Contexto de la unidad | Claude, Sonnet 5.5 | "Te contexualice con los documentos vistos en clases" | Resumen de lo que pide el documento y de qué parte de la materia sirve para cada pregunta | Contrasté el resumen con los PDFs de clase y las transcripciones |
| 3 | P1.1 | Claude, Sonnet 5.5 | "Descifra el error en el código enviado" | Función de diferencias divididas y lectura del CSV | Corrí el script y comprobé a mano f[39, 42] = 0,9000 y f[39, 42, 45] = −0,0778 |
| 4 | P1.2 a P1.4 | Claude, Sonnet 5.5 | "Ejecuta eficientemente los códigos" | Evaluación progresiva y regresiva de Newton, error estimado y error real | Calculé N(48) a mano con ambas fórmulas (82,9100 mm) y comparé con `numpy.polyfit` |
| 5 | P2 | Claude, Sonnet 5.5 | "Segun esta captura de pantalla, verifica errores, y verifica resultados (captura de pantalla de la salida de P1, sin texto)" | Código de Vandermonde, Lagrange y peak de la crecida | Verifiqué P₃(2,5) a mano con Lagrange (5758,8619 m³/s) y comparé coeficientes y raíces con NumPy |
| 6 | P3 | Claude, Sonnet 5.5 | "Segun esta captura de pantalla, verifica errores, y verifica resultados (captura de pantalla de la salida de P2, sin texto)" | Código de las derivadas centrales y conversión a m³/h | Recalculé P′(6) = (23,6 − 1,4) / 6 = 3,7000 y 4,5 mm/h × 232.000.000 m² a mano |
| 7 | P4 y P5 (código) | Claude, Sonnet 5.5 | "Encuentra los errores en el código que mando mi compañero (Steven)" | Código de las cuatro reglas de Newton-Cotes, exceso sobre el caudal base, volumen llovido y lluvia diaria | Recalculé el Trapecio a mano (2652,2549 Mm³) y 0,1558 m × 232.000.000 m² |
| 8 | P2.3, P1.2, P4.4, P3.2 (estudio) | Claude, Sonnet 5.5 | "Explícame brevemente cuatro dudas de Cálculo Numérico: (1) cómo resolver la cuadrática de $P_3'(t)=0$ y elegir la raíz con sentido físico, (2) por qué el polinomio de Newton es único al elegir forma progresiva o regresiva, (3) de dónde salen los pesos de Newton-Cotes cerrada $n=4$, y (4) qué compromiso hay al elegir el paso $h$ en diferenciación numérica." | Cómo resolver la cuadrática y elegir la raíz, unicidad del polinomio de Newton, origen de Newton-Cotes n = 4, compromiso al elegir h | Sustituí t = 2,4419 en P₃′ (≈ 0); comprobé que los pesos de n = 4 suman 90 y que Simpson da 4 en ∫₀² x³ dx |
| 9 | P4 y P5 (estudio) | Claude, Sonnet 5.5 | "Revisa los códigos propuestos por mi compañero (Steven), si encuentras errores, avisame para cambiarlos" | Por qué 12 tramos sirven para las cuatro reglas, por qué h va en segundos, conversión de mm a m³ y Teorema Fundamental | Recalculé el Trapecio con h = 86.400 s y comprobé que la suma de incrementos da 155,8 mm |
| 10 | README | Claude, Sonnet 5.5 | "A partir de la estructura que acabo de subir, genera el borrador del README.md" | Borrador del README con los 5 elementos pedidos | Seguí las instrucciones en una carpeta nueva para comprobar que los scripts corren |
| 11 | Informe P1 a P3 | Claude, Sonnet 5.5 | "No me convence lo que tengo propuesto, a partir de esto, genera un borrador con las secciones P1 a P3" | Borrador de las secciones de P1 a P3, que luego reescribí con mis palabras | Contrasté cada cifra del informe con la salida de los scripts |
| 12 | P5.4 (ortografía corregida)| Claude, Sonnet 5.5 | "Según los datos, interpreta y genera un borrador de la respuesta" | Borrador de la interpretación sobre la confiabilidad de los volúmenes de P4, para reescribirlo con nuestras palabras | Contrasté los argumentos con los 4 volúmenes calculados en P4 y los órdenes de error de cada regla |
| 13 | Git (ramas y `main`) | Claude, Sonnet 5.5 (Steven) | Cómo traer los cambios de `main` a mi rama y subir avances en Git | Comandos de Git para actualizar ramas y enviar cambios al repositorio remoto | Ejecutó los comandos en terminal/PowerShell y revisó el estado de la rama y los commits |
| 14 | P4 (`p4_integracion.py`) | Claude, Sonnet 5.5 (Steven) | Dame las fórmulas por bloques del Trapecio, Simpson 1/3, Simpson 3/8 y Newton-Cotes n=4 con h = 86.400 s, más exceso sobre caudal base de 268,15 m³/s y porcentaje de Colbún de 1544 Mm³ | Estructura de las funciones por bloques, conversión de m³ a Mm³ y cálculo del exceso sobre el caudal base | Contrastó los valores de integración (como Trapecio = 2652,2549 Mm³ y Simpson 1/3 = 2666,1292 Mm³) y el exceso (2388,1113 Mm³) a mano y con la salida del script |
| 15 | P5 (`p5_volumenes.py`) | Claude, Sonnet 5.5 (Steven) | Ayúdame a calcular cómo pasar de lluvia en mm a volumen en m³ sobre 232 km², cuántas piscinas olímpicas de 2.500 m³ equivale y la lluvia diaria del 23 y 24 de junio comparando mi P(48) estimado contra el valor real de 82,4 mm | Función para pasar de mm a m³, cálculo de piscinas olímpicas y diferencias entre acumulados diarios | Verificó a mano 0,1558 m × 232.000.000 m² = 36.145.600 m³, 14.458,2400 piscinas y la diferencia de ±0,5100 mm entre ambos días |
| 16 | Verificación P1 y P2 | Claude, Sonnet 5.5 | "Se podria verificar con Numpy?" | Script `verificacion_numpy.py` y ajustes en las secciones de IA | Lo ejecuté y sus resultados coinciden con los de mis scripts |

### Errores y límites de la IA detectados

- En una explicación sobre P4, Claude dio la suma de pesos del Trapecio como 61.395,79 cuando el valor correcto es 61.394,79. El resultado final (2652,2549 Mm³) estaba bien, pero el número intermedio tenía un error de una unidad, detectado al recalcularlo a mano.
- El estimador del error de P1.3 dio el signo contrario al error real. Es un límite del método (y no de la IA), pero muestra que hay que revisar los resultados con criterio propio.