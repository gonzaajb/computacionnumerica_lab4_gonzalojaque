# Pregunta 1 — Interpolación de Newton
## 1.1 Tabla de diferencias divididas
| i | x_i [h] | f[x_i] [mm] | 1er orden | 2do orden | 3er orden | 4to orden |
|---|---|---|---|---|---|---|
| 0 | 39 | 74.4000 | 0.9000 | -0.0778 | 0.0213 | -0.0024 |
| 1 | 42 | 77.1000 | 0.4333 | 0.1778 | -0.0145 |  |
| 2 | 45 | 78.4000 | 2.0333 | 0.0037 |  |  |
| 3 | 51 | 90.6000 | 2.0667 |  |  |  |
| 4 | 54 | 96.8000 |  |  |  |  |

## 1.2 Estimación de P(48)
|48 - x0| = 9 h, |48 - x4| = 6 h -> más cerca de x4: fórmula REGRESIVA.

Términos regresivos: (96.8000) + (-12.4000) + (0.0667) + (-0.7833) + (-0.7733)

P(48) regresiva = 82.9100 mm

P(48) progresiva = 82.9100 mm

Diferencia entre ambas = 0.00e+00 mm (mismo polinomio)

## 1.3 Error estimado (nodo t = 57)
f[39,42,45,51,54,57] = 0.00017147 mm/h^5

(48-39)(48-42)(48-45)(48-51)(48-54) = 2916 h^5

E(48) ≈ 0.5000 mm  ->  P(48) corregido ≈ 83.4100 mm

## 1.4 Error real
Error real (real - estimado) = -0.5100 mm; |error| = 0.5100 mm

Error relativo = 0.006189 = 0.6189 %

Error estimado = 0.5000 mm  (cociente real/estimado = -1.0200)
