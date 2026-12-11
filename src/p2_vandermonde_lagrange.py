from datos import caudal, guardar, tabla_md, intentar_grafico, RESULTS
import math
import os
from datetime import datetime, timedelta


def gauss(A, b):
    n=len(b)
    M = [list(map(float, A[i])) + [float(b[i])] for i in range(n)]
    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(M[i][k]))
        M[k], M[p] = M[p], M[k]
        for i in range(k+1, n):
            m = M[i][k]/M[k][k]
            for j in range(k, n+1):
                M[i][j] -= m*M[k][j]
    x = [0.0]*n
    for i in range(n-1, -1, -1):
        x[i] = (M[i][n] - sum(M[i][j]*x[j] for j in range(i+1, n))) / M[i][i]
    return x

def vandermonde(xs):
    g = len(xs)-1
    return [[xi**(g-j) for j in range(g+1)] for xi in xs]


def evaluar(coef, t):
    r=0.0
    for c in coef:
        r = r*t + c
    return r


def lagrange(xs, ys, t):
    total = 0.0
    for i in range(len(xs)):
        L=1.0
        for j in range(len(xs)):
            if j != i:
                L *= (t - xs[j]) / (xs[i] - xs[j])
        total += ys[i] * L
    return total

def fecha(t_dias):
    return datetime(2023, 6, 22) + timedelta(days=t_dias)



def main():
    Q = caudal()
    out = ["# Pregunta 2 — Vandermonde y Lagrange\n"]

    xs = [0,1,2,3]
    ys = [Q[t] for t in xs]
    A = vandermonde(xs)
    out.append("## 2.1 Sistema AX = B\n")
    out.append(tabla_md(["t", "t³", "t²", "t", "1", "B = Q [m³/s]"],
                        [[xs[i]] + A[i] + [f"{ys[i]:.2f}"] for i in range(4)]))
    a3,a2,a1,a0 = gauss(A, ys)
    out.append(f"\na3 = {a3:.4f}, a2 = {a2:.4f}, a1 = {a1:.4f}, a0 = {a0:.4f}\n\n")
    out.append(f"P3(t) = {a3:.4f} t³ + {a2:.4f} t² + {a1:.4f} t + {a0:.4f}  [m³/s]\n")

    out.append("\n## 2.2 Lagrange en t = 2,5\n")
    t=2.5
    for i in range(4):
        L = 1.0
        for j in range(4):
            if j != i:
                L *= (t-xs[j])/(xs[i]-xs[j])
        out.append(f"L{i}(2,5) = {L:.4f}\n\n")
    vL = lagrange(xs, ys, t)
    vV = evaluar([a3, a2, a1, a0], t)
    out.append(f"Lagrange: P3(2,5) = {vL:.4f} m³/s ; Vandermonde: P3(2,5) = {vV:.4f} m³/s ; "
               f"diferencia = {abs(vL - vV):.2e}\n")


    A_, B_, C_ = 3*a3, 2*a2, a1
    disc = B_**2 - 4*A_*C_
    r1 = (-B_ + math.sqrt(disc))/(2*A_)
    r2 = (-B_ - math.sqrt(disc))/(2*A_)
    out.append("\n## 2.3 Peak con P3\n")
    out.append(f"P3'(t) = {A_:.4f} t² + {B_:.4f} t + {C_:.4f}\n\n")
    out.append(f"Discriminante = {disc:.4f}; raíces t = {r1:.4f} y t = {r2:.4f} días\n\n")
    cand = [r for r in (r1, r2) if 0 <= r <= 3 and 2*A_*r + B_ < 0]
    ts = cand[0]
    otra = r2 if ts == r1 else r1
    out.append(f"P3''(t) = {2 * A_:.4f} t + {B_:.4f}; P3''({ts:.4f}) = {2 * A_ * ts + B_:.4f} < 0 (máximo); "
               f"P3''({otra:.4f}) = {2 * A_ * otra + B_:.4f}\n\n")
    Qmax = evaluar([a3, a2, a1, a0], ts)
    out.append(f"t* = {ts:.4f} días -> {fecha(ts):%d-%m-%Y %H:%M} (GMT) ; Qmax = P3(t*) = {Qmax:.4f} m³/s\n")

    xs2 = [1, 2, 3]
    ys2 = [Q[t] for t in xs2]
    b2, b1, b0 = gauss(vandermonde(xs2), ys2)
    t2 = -b1 / (2*b2)
    Q2 = evaluar([b2, b1, b0], t2)
    out.append("\n## 2.4 Peak con P2 por {1,2,3}\n")
    out.append(f"P2(t) = {b2:.4f} t² + {b1:.4f} t + {b0:.4f}\n\n")
    out.append(f"P2'(t) = {2 * b2:.4f} t + {b1:.4f} = 0 -> t* = {t2:.4f} días -> {fecha(t2):%d-%m-%Y %H:%M} ; "
               f"Qmax = {Q2:.4f} m³/s\n\n")
    out.append(f"Diferencia de instantes = {abs(ts - t2) * 24:.4f} h ; diferencia de caudal = {Qmax - Q2:.4f} m³/s\n")

    try:
        import numpy as np
        out.append(f"\nVerificación NumPy: solve -> {np.round(np.linalg.solve(np.array(A, float), ys), 4).tolist()}\n")
    except ImportError:
        pass

    texto = "".join(out)
    print(texto)
    guardar("p2_vandermonde_lagrange.md", texto)

    plt = intentar_grafico()
    if plt:
        tt = [-0.5 + 0.01*k for k in range(401)]
        plt.figure(figsize=(7, 4))
        dias = [d for d in sorted(Q) if -2 <= d <= 6]
        plt.plot(dias, [Q[d] for d in dias], "o", label="Q diario (Tabla 2)")
        plt.plot(tt, [evaluar([a3, a2, a1, a0], v) for v in tt], label="P3 (nodos 0-3)")
        plt.plot(tt, [evaluar([b2, b1, b0], v) for v in tt], "--", label="P2 (nodos 1-3)")
        plt.plot([ts], [Qmax], "s", label=f"peak P3: t={ts:.2f}")
        plt.plot([t2], [Q2], "^", label=f"peak P2: t={t2:.2f}")
        plt.xlabel("t [días desde 22 jun]"); plt.ylabel("Q [m³/s]"); plt.ylim(0, 6500)
        plt.grid(alpha=.3); plt.legend(); plt.title("Peak de la crecida del Maule"); plt.tight_layout()
        plt.savefig(os.path.join(RESULTS, "p2_peak.png"), dpi=120)

if __name__ == "__main__":
    main()
