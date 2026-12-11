from datos import lluvia, caudal, guardar, tabla_md, intentar_grafico, RESULTS
import os

AREA_TALCA_M2=232e6

def central(f, t, h):
    return (f[t+h] - f[t-h])/(2*h)



def main():
    P = lluvia()
    Q=caudal()
    out = ["# Pregunta 3 — Diferenciación numérica\n"]

    out.append("## 3.1 P'(t) con h = 3 h\n")
    tP = [6,18,30,54,78]
    dP = {t: central(P, t, 3) for t in tP}
    filas = [[t, f"{P[t - 3]:.1f}", f"{P[t + 3]:.1f}", f"({P[t + 3]:.1f} - {P[t - 3]:.1f}) / 6",
              f"{dP[t]:.4f}"] for t in tP]
    out.append(tabla_md(["t [h]", "P(t-3) [mm]", "P(t+3) [mm]", "reemplazo", "P'(t) [mm/h]"], filas))
    tmax = max(dP, key=dP.get)
    out.append(f"\nMáxima intensidad: t = {tmax} h, P'({tmax}) = {dP[tmax]:.4f} mm/h\n")


    d1 = central(P, 78, 1)
    out.append("\n## 3.2 P'(78) con h = 1 h\n")
    out.append(f"P'(78) = ({P[79]:.1f} - {P[77]:.1f}) / 2 = {d1:.4f} mm/h  (h = 3 h: {dP[78]:.4f} mm/h; "
               f"diferencia = {d1 - dP[78]:.4f} mm/h)\n")

    vol_h = dP[tmax]*0.001*AREA_TALCA_M2
    out.append("\n## 3.3 Conversión a m³/h\n")
    out.append(f"{dP[tmax]:.4f} mm/h × 0,001 m/mm × 232.000.000 m² = {vol_h:,.4f} m³/h\n")

    out.append("\n## 3.4 Q'(t) con h = 1 día\n")
    tQ = list(range(1, 8))
    dQ = {t: central(Q, t, 1) for t in tQ}
    filas = [[t, f"{Q[t-1]:.2f}", f"{Q[t+1]:.2f}", f"{dQ[t]:.4f}"] for t in tQ]
    out.append(tabla_md(["t [días]", "Q(t-1) [m³/s]", "Q(t+1) [m³/s]", "Q'(t) [(m³/s)/día]"], filas))
    sube = max(dQ, key=dQ.get)
    baja=min(dQ, key=dQ.get)
    cambio = [(t, t + 1) for t in tQ[:-1] if dQ[t]*dQ[t + 1] < 0]
    out.append(f"\nSubida más rápida: t = {sube} ({dQ[sube]:.4f}); bajada más rápida: t = {baja} ({dQ[baja]:.4f}); "
               f"cambio de signo entre t = {cambio}\n")
    a,b = cambio[0]
    t0 = a - dQ[a]*(b-a)/(dQ[b]-dQ[a])
    out.append(f"Cero de Q' por interpolación lineal: t ≈ {t0:.4f} días\n")

    texto = "".join(out)
    print(texto)
    guardar("p3_derivacion.md", texto)

    plt = intentar_grafico()
    if plt:
        fig, ax = plt.subplots(1, 2, figsize=(10, 4))
        tt = [t for t in range(3, 94, 3) if t-3 in P and t+3 in P]
        ax[0].bar(tt, [central(P, t, 3) for t in tt], width=2.4)
        ax[0].set_xlabel("t [h]"); ax[0].set_ylabel("i(t) = P'(t) [mm/h]"); ax[0].set_title("Intensidad (h = 3 h)")
        ax[1].plot(tQ, [dQ[t] for t in tQ], "o-"); ax[1].axhline(0, color="k", lw=.8)
        ax[1].set_xlabel("t [días]"); ax[1].set_ylabel("Q'(t) [(m³/s)/día]"); ax[1].set_title("Tasa del caudal")
        for a_ in ax: a_.grid(alpha=.3)
        fig.tight_layout(); fig.savefig(os.path.join(RESULTS, "p3_derivadas.png"), dpi=120)


if __name__ == "__main__":
    main()
