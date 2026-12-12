# Laboratorio 4 — Cálculo Numérico

- **Estudiante:** Gonzalo Jaque
- **Sección:** Sección 2

## Descripción

Aplicación de interpolación (Tema 4) y diferenciación e integración numérica (Tema 5) sobre datos del sistema frontal de junio de 2023 en el Maule:

- `data/lluvia_talca.csv`: lluvia acumulada `P(t)` en Talca [mm] cada 3 horas desde el 22 de junio a las 00:00 (falta `t = 48 h`, más `P(77)` y `P(79)`).
- `data/caudal_maule.csv`: caudal medio diario `Q(t)` del río Maule cerca de Constitución [m³/s] entre el 15 de junio y el 15 de julio.

## Estructura

```
computacionnumerica_lab4_gonzalojaque/
├── README.md
├── informe.md
├── requirements.txt
├── .gitignore
├── data/
│   ├── lluvia_talca.csv
│   └── caudal_maule.csv
├── src/
│   ├── datos.py
│   ├── p1_newton.py
│   ├── p2_vandermonde_lagrange.py
│   ├── p3_derivacion.py
│   ├── p4_integracion.py
│   └── p5_volumenes.py
└── results/
```

## Cómo ejecutar

Requiere **Python 3.9 o superior**.

```bash
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
```

Ejecutar desde la raíz del proyecto:

```bash
python src/p1_newton.py
python src/p2_vandermonde_lagrange.py
python src/p3_derivacion.py
python src/p4_integracion.py
python src/p5_volumenes.py
```

Los resultados se imprimen en consola y se guardan en `results/`.

## Herramientas de IA utilizadas

- Asistente de código con IA (modelo de lenguaje): apoyo en la implementación de scripts en Python y revisión de cálculos (detalle en `informe.md`).
