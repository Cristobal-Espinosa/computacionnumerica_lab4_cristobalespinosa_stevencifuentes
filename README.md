# Laboratorio 4 - Cálculo Numérico

**Estudiantes:** Cristóbal Espinosa y Steven Cifuentes
**Sección:** S2
**Curso:** Computación Numérica (INF-321), Universidad Católica del Maule

## Descripción

El laboratorio aplica interpolación (Tema 4) y diferenciación e integración numérica (Tema 5) a datos reales del sistema frontal que afectó al Maule entre el 22 y el 26 de junio de 2023.

Se trabaja con dos registros:

- **Lluvia acumulada en Talca** (`data/lluvia_talca.csv`): lecturas cada 3 horas, con un dato perdido en t = 48 h. Proviene del reanálisis ERA5 (Open-Meteo), es una estimación de modelo y no una lectura de estación.
- **Caudal medio diario del río Maule** (`data/caudal_maule.csv`): datos modelados por GloFAS cerca de Constitución, del 15 de junio al 15 de julio de 2023. Las fechas están en GMT.

Las preguntas son: recuperar el dato perdido con Newton (P1), estimar el peak de la crecida con Vandermonde y Lagrange (P2), calcular tasas de variación (P3), estimar el volumen evacuado por el río con Newton-Cotes (P4) y calcular el volumen llovido sobre Talca con un análisis crítico (P5). Las respuestas completas están en `informe.md`.

## Estructura del repositorio

```
computacionnumerica_lab4_cristobalespinosa_stevencifuentes/
├── README.md
├── informe.md
├── requirements.txt
├── .gitignore
├── data/
│   ├── lluvia_talca.csv
│   └── caudal_maule.csv
├── src/
│   ├── p1_newton.py
│   ├── p2_vandermonde_lagrange.py
│   ├── p3_derivacion.py
│   ├── p4_integracion.py
│   ├── p5_volumenes.py
│   └── verificacion_numpy.py
└── results/
    └── (salidas de cada script)
```

## Cómo ejecutar

**Versión de Python:** 3.10 o superior (desarrollado con Python 3.15.2).

**1. Clonar el repositorio:**

```powershell
git clone https://github.com/Cristobal-Espinosa/computacionnumerica_lab4_cristobalespinosa_stevencifuentes.git
cd computacionnumerica_lab4_cristobalespinosa_stevencifuentes
```

**2. Crear un entorno virtual e instalar las dependencias** (Windows PowerShell):

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

En Linux o Mac, activar el entorno con `source .venv/bin/activate`.

**3. Ejecutar cada script desde la raíz del repositorio:**

| Pregunta | Comando |
|---|---|
| P1 - Newton | `python src/p1_newton.py` |
| P2 - Vandermonde y Lagrange | `python src/p2_vandermonde_lagrange.py` |
| P3 - Diferenciación | `python src/p3_derivacion.py` |
| P4 - Integración | `python src/p4_integracion.py` |
| P5 - Volúmenes | `python src/p5_volumenes.py` |
| Verificación con NumPy (P1 y P2) | `python src/verificacion_numpy.py` |

Notas:

- Los métodos están implementados desde cero con la biblioteca estándar de Python. NumPy se usa solo para verificar resultados.
- `p5_volumenes.py` importa funciones de `p1_newton.py` (para estimar P(48)), así que ambos deben estar en `src/`.
- Todos los resultados se muestran con 4 decimales y con sus unidades.

## Herramientas de IA utilizadas

El detalle de cada prompt está en el apartado "Prompts utilizados" de `informe.md`.

- Claude (Anthropic, Sonnet 5.5), usado por Cristóbal: Consultas de estudio sobre las fórmulas (cuadrática de P2.3, unicidad del polinomio de Newton, origen de Newton-Cotes n = 4 y elección del paso h), apoyo en Git, correcciones de códigos de P1 a P5.
- Claude (Anthropic, Sonnet 5.5), usado por Steven: Consultas ocasionales de Git y apoyo en el código de integración y volúmenes (P4 y P5).