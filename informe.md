# Informe Laboratorio 4 — Cálculo Numérico

**Estudiante:** Gonzalo Jaque  
**Sección:** Sección 2  

Valores trabajados a 4 decimales y obtenidos con los scripts de `src/`.

---

## Pregunta 1 — Recuperar el dato perdido (Interpolación de Newton)

### 1.1 Tabla de diferencias divididas

Con `S = {39, 42, 45, 51, 54}` h (nodos no equiespaciados por el salto `45 → 51` de 6 h), usando:

`f[xᵢ, …, xᵢ₊ₖ] = (f[xᵢ₊₁, …, xᵢ₊ₖ] - f[xᵢ, …, xᵢ₊ₖ₋₁]) / (xᵢ₊ₖ - xᵢ)`

| i | xᵢ [h] | f[xᵢ] [mm] | 1er orden [mm/h] | 2do orden | 3er orden | 4to orden |
|---|---|---|---|---|---|---|
| 0 | 39 | 74,4000 | 0,9000 | -0,0778 | 0,0213 | -0,0024 |
| 1 | 42 | 77,1000 | 0,4333 | 0,1778 | -0,0145 | |
| 2 | 45 | 78,4000 | 2,0333 | 0,0037 | | |
| 3 | 51 | 90,6000 | 2,0667 | | | |
| 4 | 54 | 96,8000 | | | | |

Ejemplos: `f[39,42] = (77,1 - 74,4) / (42 - 39) = 0,9000 mm/h`; `f[45,51] = (90,6 - 78,4) / (51 - 45) = 2,0333 mm/h`.

La lluvia venía subiendo lento (~0,4 a 0,9 mm/h) y se acelera sobre 2 mm/h justo alrededor de `t = 48 h`.

### 1.2 Fórmula y estimación de P(48)

Como `|48 - 39| = 9 h` y `|48 - 54| = 6 h`, `t = 48` está más cerca de `x₄ = 54`, así que corresponde la fórmula regresiva:

`N(t) = f[x₄] + f[x₃,x₄](t - 54) + f[x₂,x₃,x₄](t - 54)(t - 51) + f[x₁,…,x₄](t - 54)(t - 51)(t - 45) + f[x₀,…,x₄](t - 54)(t - 51)(t - 45)(t - 42)`

Reemplazando `t = 48`:
`N(48) = 96,8 + 2,0667(-6) + 0,0037(-6)(-3) + (-0,0145)(-6)(-3)(3) + (-0,0024)(-6)(-3)(3)(6)`  
`N(48) = 96,8000 - 12,4000 + 0,0667 - 0,7833 - 0,7733 = 82,9100 mm`

**Resultado:** `P(48) ≈ 82,9100 mm`.

Si se usa la fórmula progresiva el resultado es exactamente el mismo (`82,9100 mm`), porque por 5 puntos pasa un único polinomio de grado ≤ 4; solo cambia el orden en que se suman los términos.

### 1.3 Error estimado con t = 57

Agregando `P(57) = 102,2 mm`, resulta `f[39,42,45,51,54,57] = 0,00017147 mm/h⁵`.

`E(48) ≈ f[x₀,…,x₅](48 - 39)(48 - 42)(48 - 45)(48 - 51)(48 - 54)`  
`E(48) ≈ 0,00017147 · (9)(6)(3)(-3)(-6) = 0,00017147 · 2916 = +0,5000 mm`

El término siguiente indica que el polinomio de grado 4 estaría subestimando en `0,5000 mm`.

### 1.4 Error real y comparación

Con `P(48) real = 82,4000 mm`:
- Error absoluto: `|82,4 - 82,9100| = 0,5100 mm` (estimado sobreestima en `0,5100 mm`).
- Error relativo: `0,5100 / 82,4 = 0,0062` (`0,6189 %`).

En magnitud el estimador (`0,5000 mm`) acierta casi exacto al error real (`0,5100 mm`), pero el signo sale invertido. La fórmula del error supone que `P(t)` es suave (derivada quinta continua y casi constante en el intervalo), algo que no se cumple bien en lluvias acumuladas porque caen por chubascos bruscos y además vienen redondeadas a `0,1 mm`.

---

## Pregunta 2 — Peak de la crecida (Vandermonde y Lagrange)

### 2.1 Sistema de Vandermonde

Para `P₃(t) = a₃t³ + a₂t² + a₁t + a₀` con `S = {0, 1, 2, 3}` días:

| t | t³ | t² | t | 1 | Q(t) [m³/s] |
|---|---|---|---|---|---|
| 0 | 0 | 0 | 0 | 1 | 1072,99 |
| 1 | 1 | 1 | 1 | 1 | 3442,50 |
| 2 | 8 | 4 | 2 | 1 | 5481,77 |
| 3 | 27 | 9 | 3 | 1 | 5210,95 |

Resolviendo por eliminación gaussiana:
`a₃ = -329,9750`, `a₂ = 824,8050`, `a₁ = 1874,6800`, `a₀ = 1072,9900`.

`P₃(t) = -329,9750 t³ + 824,8050 t² + 1874,6800 t + 1072,9900 [m³/s]`

`a₀` coincide con `Q(0)` y el término cúbico negativo hace que el caudal suba hasta el peak y luego baje.

### 2.2 Lagrange en t = 2,5

`P₃(t) = Σ Q(tᵢ) Lᵢ(t)`:
- `L₀(2,5) = (2,5-1)(2,5-2)(2,5-3) / [(0-1)(0-2)(0-3)] = 0,0625`
- `L₁(2,5) = (2,5)(2,5-2)(2,5-3) / [(1)(-1)(-2)] = -0,3125`
- `L₂(2,5) = (2,5)(2,5-1)(2,5-3) / [(2)(1)(-1)] = 0,9375`
- `L₃(2,5) = (2,5)(2,5-1)(2,5-2) / [(3)(2)(1)] = 0,3125`

`P₃(2,5) = 1072,99(0,0625) + 3442,50(-0,3125) + 5481,77(0,9375) + 5210,95(0,3125) = 5758,8619 m³/s`

Con Vandermonde también da `5758,8619 m³/s` (diferencia ~ `10⁻¹²`), confirmando que representan el mismo polinomio.

### 2.3 Peak con P₃

`P₃'(t) = -989,9250 t² + 1649,6100 t + 1874,6800 = 0`

`t = [-1649,61 ± √(1649,61² - 4(-989,925)(1874,68))] / (2 · (-989,925))`

Raíces: `t₁ = -0,7755 días` y `t₂ = 2,4419 días`.

Se elige `t* = 2,4419 días` porque está dentro de `[0, 3]` y es un máximo (`P₃''(2,4419) = -3185,0249 < 0`). La otra raíz cae fuera del intervalo y corresponde a un mínimo.

- **Fecha aproximada:** `24 de junio de 2023 ≈ 10:36 (GMT)` (`2 días + 0,4419 · 24 h`).
- **Caudal máximo:** `P₃(2,4419) = 5764,2986 m³/s`.

El máximo instantáneo estimado supera al mayor promedio diario (`5481,77 m³/s`), lo cual es esperable porque promediar el día suaviza el peak.

### 2.4 Comparación con grado 2 en S = {1, 2, 3}

`P₂(t) = -1155,0450 t² + 5504,4050 t - 906,8600`  
`P₂'(t) = -2310,0900 t + 5504,4050 = 0 ⇒ t* = 2,3828 días` (`24 de junio ≈ 09:11`)  
`Qmáx = P₂(2,3828) = 5650,9958 m³/s`

| Modelo | t* [días] | Fecha y hora | Qmáx [m³/s] |
|---|---|---|---|
| P₃ ({0,1,2,3}) | 2,4419 | 24 jun ≈ 10:36 | 5764,2986 |
| P₂ ({1,2,3}) | 2,3828 | 24 jun ≈ 09:11 | 5650,9958 |

Ambos modelos dan el peak en la mañana del 24 de junio (diferencia de `1,4197 h` y `113,3027 m³/s`, ~2 %) y ambos casos son **interpolación**, ya que `t*` queda dentro de `[0, 3]` y `[1, 3]`.

---

## Pregunta 3 — Tasas de variación (Diferenciación numérica)

Fórmula central de 3 puntos: `f'(t) ≈ [f(t + h) - f(t - h)] / (2h)`.

### 3.1 P'(t) con h = 3 h

| t [h] | P(t-3) [mm] | P(t+3) [mm] | Reemplazo | P'(t) [mm/h] |
|---|---|---|---|---|
| 6 | 1,4 | 23,6 | (23,6 - 1,4) / 6 | 3,7000 |
| 18 | 36,7 | 53,0 | (53,0 - 36,7) / 6 | 2,7167 |
| 30 | 55,8 | 70,7 | (70,7 - 55,8) / 6 | 2,4833 |
| 54 | 90,6 | 102,2 | (102,2 - 90,6) / 6 | 1,9333 |
| 78 | 122,7 | 149,7 | (149,7 - 122,7) / 6 | 4,5000 |

La lluvia fue más intensa en `t = 78 h` (25 de junio a las 06:00), con `4,5000 mm/h`.

### 3.2 P'(78) con h = 1 h

`P'(78) = (148,7 - 141,5) / 2 = 3,6000 mm/h` (con `h = 3 h` dio `4,5000 mm/h`).

Representa mejor la intensidad a las 06:00 el valor con `h = 1 h`, porque su error de truncamiento es `O(h²)` (9 veces menor) y evalúa una ventana local `[77, 79]`, mientras que `[75, 81]` promedia el pulso fuerte ocurrido entre las 75 y 77 h (`122,7` a `141,5 mm`), inflando el resultado.

### 3.3 Mayor intensidad en m³/h sobre Talca

Con `232 km² = 232.000.000 m²` y `1 mm = 0,001 m³/m²`:

`4,5000 mm/h × 0,001 m/mm × 232.000.000 m² = 1.044.000,0000 m³/h`

Sobre la comuna caía poco más de un millón de metros cúbicos de agua por hora en ese máximo.

### 3.4 Q'(t) con h = 1 día

| t [días] | Q(t-1) [m³/s] | Q(t+1) [m³/s] | Reemplazo | Q'(t) [(m³/s)/día] |
|---|---|---|---|---|
| 1 | 1072,99 | 5481,77 | (5481,77 - 1072,99) / 2 | 2204,3900 |
| 2 | 3442,50 | 5210,95 | (5210,95 - 3442,50) / 2 | 884,2250 |
| 3 | 5481,77 | 3530,83 | (3530,83 - 5481,77) / 2 | -975,4700 |
| 4 | 5210,95 | 2414,46 | (2414,46 - 5210,95) / 2 | -1398,2450 |
| 5 | 3530,83 | 1980,53 | (1980,53 - 3530,83) / 2 | -775,1500 |
| 6 | 2414,46 | 1658,59 | (1658,59 - 2414,46) / 2 | -377,9350 |
| 7 | 1980,53 | 1457,81 | (1457,81 - 1980,53) / 2 | -261,3600 |

- Subió más rápido en `t = 1` (23 de junio): `+2204,3900 (m³/s)/día`.
- Bajó más rápido en `t = 4` (26 de junio): `-1398,2450 (m³/s)/día`.
- `Q'` cambia de signo entre `t = 2` y `t = 3` (24 y 25 de junio); interpolando linealmente se anula en `t ≈ 2,4755 días`, coincidiendo con el peak calculado en la Pregunta 2 (`t* = 2,4419` y `2,3828`).

---

## Pregunta 4 — Volumen evacuado (Integración de Newton-Cotes por tramos)

Integral entre `t = 0` y `t = 12` con `h = 1 día = 86.400 s` (`1 Mm³ = 10⁶ m³`).

### 4.1 Trapecio (12 tramos)

Por tramo `[a, a+1]`: `V = (h / 2)[Q(a) + Q(a+1)]`. Ej. `[0,1]`: `(86400/2)(1072,99 + 3442,50) = 195,0692 Mm³`.

| Tramo | [0,1] | [1,2] | [2,3] | [3,4] | [4,5] | [5,6] | [6,7] | [7,8] | [8,9] | [9,10] | [10,11] | [11,12] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| V [Mm³] | 195,0692 | 385,5285 | 461,9255 | 377,6449 | 256,8365 | 189,8636 | 157,2100 | 134,6285 | 120,4096 | 116,8845 | 125,7047 | 130,5495 |

**Total Trapecio:** `V = 2652,2549 Mm³`.

### 4.2 Simpson 1/3 (6 bloques)

Por bloque `[a, a+2]`: `V = (h / 3)[Q(a) + 4Q(a+1) + Q(a+2)]`. Ej. `[0,2]`: `(86400/3)(1072,99 + 4·3442,50 + 5481,77) = 585,3531 Mm³`.

| Bloque | [0,2] | [2,4] | [4,6] | [6,8] | [8,10] | [10,12] |
|---|---|---|---|---|---|---|
| V [Mm³] | 585,3531 | 859,8643 | 436,8730 | 290,0938 | 234,7724 | 259,1726 |

**Total Simpson 1/3:** `V = 2666,1292 Mm³`.

### 4.3 Simpson 3/8 (4 bloques)

Por bloque `[a, a+3]`: `V = (3h / 8)[Q(a) + 3Q(a+1) + 3Q(a+2) + Q(a+3)]`. Ej. `[0,3]`: `(3·86400/8)(1072,99 + 3·3442,50 + 3·5481,77 + 5210,95) = 1071,0387 Mm³`.

| Bloque | [0,3] | [3,6] | [6,9] | [9,12] |
|---|---|---|---|---|
| V [Mm³] | 1071,0387 | 810,8861 | 410,1574 | 374,1325 |

**Total Simpson 3/8:** `V = 2666,2148 Mm³`.

### 4.4 Newton-Cotes cerrada n = 4 / Boole (3 bloques)

Por bloque `[a, a+4]`: `V = (2h / 45)[7Q(a) + 32Q(a+1) + 12Q(a+2) + 32Q(a+3) + 7Q(a+4)]`.  
Ej. `[0,4]`: `(2·86400/45)(7·1072,99 + 32·3442,50 + 12·5481,77 + 32·5210,95 + 7·3530,83) = 1439,6866 Mm³`.

| Bloque | [0,4] | [4,8] | [8,12] |
|---|---|---|---|
| V [Mm³] | 1439,6866 | 725,8538 | 494,4228 |

**Total Boole:** `V = 2659,9633 Mm³`.

Las 4 reglas entregan valores muy cercanos alrededor de `2660 Mm³` (diferencia menor al 0,6 %).

### 4.5 Exceso comparado con el embalse Colbún

- Volumen sin temporal: `V_base = 268,15 m³/s × 12 × 86.400 s = 278,0179 Mm³`.
- Exceso (usando Simpson 1/3): `2666,1292 - 278,0179 = 2388,1113 Mm³`.
- Porcentaje respecto a Colbún (`1544 Mm³`): `2388,1113 / 1544 = 1,5467` → **`154,6704 %`**.

En 12 días el temporal aportó un volumen extra equivalente a llenar más de 1,5 veces el embalse Colbún.

---

## Pregunta 5 — Volúmenes llovidos y análisis crítico

### 5.1 Volumen total sobre Talca

`V = [P(96) - P(0)] × 0,001 m/mm × 232.000.000 m² = 155,8 × 0,001 × 232.000.000 = 36.145.600,0000 m³` (`36,1456 Mm³`).

En piscinas olímpicas (`2500 m³`): `36.145.600 / 2500 = 14.458,2400 piscinas`.

Representa cerca de 14.458 piscinas olímpicas en toda la comuna durante los 4 días.

### 5.2 Lluvia del 23 y 24 de junio

Con `P(24) = 54,6 mm` y `P(72) = 114,8 mm`:

| P(48) usado | P(48) [mm] | 23 jun = P(48)-P(24) [mm] | 24 jun = P(72)-P(48) [mm] |
|---|---|---|---|
| Estimado (Newton) | 82,9100 | 28,3100 | 31,8900 |
| Real (respaldo) | 82,4000 | 27,8000 | 32,4000 |

Al usar el dato real, el 23 de junio baja `0,5100 mm` y el 24 de junio sube `0,5100 mm`, manteniendo la suma de ambos días constante (`60,2000 mm`).

### 5.3 Relación con el Teorema Fundamental del Cálculo

Como la intensidad es `i(t) = P'(t)`, `P(t)` es una primitiva de `i(t)`, y por el Teorema Fundamental del Cálculo `∫₀⁹⁶ i(t) dt = P(96) - P(0) = 155,8000 mm`. En la Pregunta 3 se derivó numéricamente `P` para estimar `i(t)` y en la Pregunta 4 se integró el caudal `Q(t)` para obtener el volumen acumulado; aquí no hace falta integrar `i(t)` porque `P` ya entrega la integral acumulada directa.

### 5.4 Volumen más confiable de la Pregunta 4

El más confiable es **Simpson 1/3 (`2666,1292 Mm³`)**: tiene error `O(h⁴)` y coincide prácticamente con Simpson 3/8 (`2666,2148 Mm³`, diferencia de `0,003 %`). El Trapecio (`O(h²)`) subestima la crecida y Boole (`O(h⁶)`), aunque es de orden mayor, ajusta polinomios de grado 4 por bloques de 4 días y tiende a oscilar cerca del peak brusco. Además, la Tabla 2 contiene promedios diarios y no caudales instantáneos, por lo que aumentar demasiado el orden polinomial no mejora la precisión real.

---

## Prompts utilizados

| N° | Pregunta e inciso | Herramienta y modelo | Prompt (textual) | Qué usó de la respuesta | Cómo lo verificó |
|---|---|---|---|---|---|
| 1 | P1–P5 (scripts y apoyo en informe) | Asistente de código con IA (modelo de lenguaje) | "Ayúdame a estructurar los scripts en Python para los métodos de Newton, Vandermonde/Lagrange, derivación de 3 puntos y Newton-Cotes usando los CSV de lluvia y caudal, y revisar las tablas del informe" | La estructura base de los scripts en `src/` y el formato de las tablas de salida en `results/` | Se ejecutaron los 5 scripts en Python y se compararon los resultados con cálculos manuales en P1 (`P(48) = 82,9100`), P2 (`P₃(2,5)`) y el bloque `[0,2]` de Simpson, además de comprobar la solución del sistema con `numpy.linalg.solve` |

**Errores o límites detectados en la IA:**
- En `p4_integracion.py` sugirió usar `np.trapz` para la verificación, función deprecada en versiones nuevas de NumPy, por lo que se dejó compatibilidad con `np.trapezoid`.
- Los datos personales (nombre, sección) y el análisis numérico específico de cada gráfico/tabla se completaron y validaron manualmente frente a los CSV originales.
