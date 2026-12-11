from datos import lluvia, guardar, tabla_md, intentar_grafico, RESULTS
import os

def diferencias_divididas(x, y):
    n=len(x)
    tabla = [list(y)]
    for k in range(1, n):
        anterior = tabla[-1]
        tabla.append([(anterior[i+1] - anterior[i])/(x[i+k] - x[i]) for i in range(n-k)])
    return tabla


def newton_progresivo(x, tabla, t):
    total,prod = 0.0, 1.0
    for k in range(len(x)):
        total += tabla[k][0]*prod
        prod *= (t - x[k])
    return total

def newton_regresivo(x, tabla, t):
    n = len(x)-1
    total, prod = 0.0, 1.0
    for k in range(n+1):
        total += tabla[k][n-k] * prod
        prod *= (t-x[n-k])
    return total



def main():
    P = lluvia()
    x = [39,42,45,51,54]
    y = [P[t] for t in x]
    t=48
    out = ["# Pregunta 1 — Interpolación de Newton\n"]

    tabla = diferencias_divididas(x, y)
    filas=[]
    for i in range(len(x)):
        fila = [i, x[i]] + [f"{tabla[k][i]:.4f}" if i < len(tabla[k]) else "" for k in range(len(x))]
        filas.append(fila)
    enc = ["i", "x_i [h]", "f[x_i] [mm]", "1er orden", "2do orden", "3er orden", "4to orden"]
    out.append("## 1.1 Tabla de diferencias divididas\n")
    out.append(tabla_md(enc, filas))


    d0, dn = abs(t-x[0]), abs(t-x[-1])
    prog=newton_progresivo(x, tabla, t)
    reg = newton_regresivo(x, tabla, t)
    out.append("\n## 1.2 Estimación de P(48)\n")
    out.append(f"|48 - x0| = {d0} h, |48 - x4| = {dn} h -> más cerca de x4: fórmula REGRESIVA.\n\n")
    coef_reg = [tabla[k][len(x)-1-k] for k in range(len(x))]
    terminos = []
    prod = 1.0
    for k in range(len(x)):
        terminos.append(coef_reg[k]*prod)
        prod *= (t - x[len(x)-1-k])
    out.append("Términos regresivos: " + " + ".join(f"({v:.4f})" for v in terminos) + "\n\n")
    out.append(f"P(48) regresiva = {reg:.4f} mm\n\nP(48) progresiva = {prog:.4f} mm\n\n")
    out.append(f"Diferencia entre ambas = {abs(prog - reg):.2e} mm (mismo polinomio)\n")

    x6 = x + [57]
    y6 = y + [P[57]]
    tabla6 = diferencias_divididas(x6, y6)
    f5=tabla6[5][0]
    prod = 1.0
    for xi in x:
        prod *= (t - xi)
    err_est = f5*prod
    out.append("\n## 1.3 Error estimado (nodo t = 57)\n")
    out.append(f"f[39,42,45,51,54,57] = {f5:.8f} mm/h^5\n\n")
    out.append(f"(48-39)(48-42)(48-45)(48-51)(48-54) = {prod:.0f} h^5\n\n")
    out.append(f"E(48) ≈ {err_est:.4f} mm  ->  P(48) corregido ≈ {reg + err_est:.4f} mm\n")


    real = 82.4
    ea = real - reg
    er = abs(ea)/real
    out.append("\n## 1.4 Error real\n")
    out.append(f"Error real (real - estimado) = {ea:.4f} mm; |error| = {abs(ea):.4f} mm\n\n")
    out.append(f"Error relativo = {er:.6f} = {100*er:.4f} %\n\n")
    out.append(f"Error estimado = {err_est:.4f} mm  (cociente real/estimado = {ea / err_est:.4f})\n")

    try:
        import numpy as np
        c=np.polyfit(x, y, 4)
        out.append(f"\nVerificación NumPy polyfit grado 4: P(48) = {np.polyval(c, 48):.4f} mm\n")
    except ImportError:
        pass

    texto = "".join(out)
    print(texto)
    guardar("p1_newton.md", texto)

    plt = intentar_grafico()
    if plt:
        ts = sorted(P)
        tt = [39 + 0.1*k for k in range(151)]
        plt.figure(figsize=(7, 4))
        plt.plot(ts, [P[k] for k in ts], "o", ms=4, label="Tabla 1")
        plt.plot(tt, [newton_regresivo(x, tabla, v) for v in tt], "-", label="Newton grado 4")
        plt.plot([48], [reg], "s", label=f"P(48) estimado = {reg:.2f} mm")
        plt.plot([48], [real], "x", ms=9, label="P(48) real = 82,4 mm")
        plt.xlabel("t [h]"); plt.ylabel("P(t) [mm]"); plt.grid(alpha=.3); plt.legend()
        plt.title("Lluvia acumulada en Talca"); plt.tight_layout()
        plt.savefig(os.path.join(RESULTS, "p1_newton.png"), dpi=120)

if __name__ == "__main__":
    main()
