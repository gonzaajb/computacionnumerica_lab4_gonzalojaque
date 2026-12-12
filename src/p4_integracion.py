from datos import caudal, guardar, tabla_md

H=86400.0
COLBUN = 1544e6
Q_BASE = 268.15

REGLAS = [
    ("Trapecio", 1, 1/2, [1, 1]),
    ("Simpson 1/3", 2, 1/3, [1, 4, 1]),
    ("Simpson 3/8", 3, 3/8, [1, 3, 3, 1]),
    ("Boole (n = 4)", 4, 2/45, [7, 32, 12, 32, 7]),
]

def newton_cotes_bloques(y, h, m, factor, pesos):
    n = len(y)-1
    assert n % m == 0
    bloques=[]
    for k in range(0, n, m):
        s = sum(w * y[k+j] for j, w in enumerate(pesos))
        bloques.append((k, k+m, factor * h * s))
    return bloques


def volumenes():
    Q = caudal()
    y = [Q[t] for t in range(13)]
    res = {}
    for nombre, m, factor, pesos in REGLAS:
        res[nombre] = newton_cotes_bloques(y, H, m, factor, pesos)
    return y, res



def main():
    y, res = volumenes()
    out = ["# Pregunta 4 — Integración de Newton-Cotes por tramos\n",
           "h = 1 día = 86.400 s ; nodos t = 0..12\n\n"]
    resumen=[]
    for nombre, m, factor, pesos in REGLAS:
        bloques = res[nombre]
        total = sum(v for _, _, v in bloques)
        out.append(f"## {nombre}\n")
        out.append(f"Fórmula por bloque: {factor:.6f}·h·(" + " ".join(f"{w}·f{j}" for j, w in enumerate(pesos)) + ")\n\n")
        out.append(tabla_md(["Bloque [días]", "Volumen [Mm³]"],
                            [[f"[{a},{b}]", f"{v / 1e6:.4f}"] for a, b, v in bloques]))
        out.append(f"\n**V = {total / 1e6:.4f} Mm³**\n\n")
        resumen.append([nombre, len(bloques), f"{total / 1e6:.4f}"])
    out.append("## Resumen\n")
    out.append(tabla_md(["Regla", "Bloques", "V [Mm³]"], resumen))

    vs = sum(v for _, _, v in res["Simpson 1/3"])
    base = Q_BASE * 12 * H
    exceso=vs - base
    out.append("\n## 4.5 Exceso respecto al caudal base\n")
    out.append(f"V_base = 268,15 m³/s × 12 × 86.400 s = {base / 1e6:.4f} Mm³\n\n")
    out.append(f"Exceso = {vs / 1e6:.4f} - {base / 1e6:.4f} = {exceso / 1e6:.4f} Mm³\n\n")
    out.append(f"Exceso / Colbún = {exceso / 1e6:.4f} / 1544 = {100 * exceso / COLBUN:.4f} %\n")

    try:
        import numpy as np
        trap = getattr(np, "trapezoid", None) or np.trapz
        out.append(f"\nVerificación NumPy (trapecio): {trap(y, dx=H) / 1e6:.4f} Mm³\n")
    except (ImportError, AttributeError):
        pass

    texto = "".join(out)
    print(texto)
    guardar("p4_integracion.md", texto)


if __name__ == "__main__":
    main()
