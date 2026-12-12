from datos import lluvia, guardar, tabla_md
from p1_newton import diferencias_divididas, newton_regresivo

AREA_M2=232e6
PISCINA = 2500.0
P48_REAL = 82.4

def main():
    P = lluvia()
    out = ["# Pregunta 5 — Volúmenes llovidos\n"]

    lam = P[96] - P[0]
    V = lam*0.001*AREA_M2
    out.append("## 5.1 Volumen total\n")
    out.append(f"V = ({P[96]:.1f} - {P[0]:.1f}) mm × 0,001 m/mm × 232.000.000 m² = {V:,.4f} m³\n\n")
    out.append(f"Piscinas olímpicas = {V:,.4f} / 2.500 = {V / PISCINA:,.4f}\n")


    x = [39,42,45,51,54]
    P48 = newton_regresivo(x, diferencias_divididas(x, [P[t] for t in x]), 48)
    filas=[]
    for etiqueta, p48 in (("Estimado (Newton)", P48), ("Real (respaldo)", P48_REAL)):
        d23 = p48 - P[24]
        d24=P[72] - p48
        filas.append([etiqueta, f"{p48:.4f}", f"{d23:.4f}", f"{d24:.4f}"])
    out.append("\n## 5.2 Lluvia del 23 y 24 de junio\n")
    out.append("23 jun = P(48) - P(24) ; 24 jun = P(72) - P(48)\n\n")
    out.append(tabla_md(["P(48) usado", "P(48) [mm]", "23 jun [mm]", "24 jun [mm]"], filas))
    out.append(f"\nCambio: 23 jun {P48_REAL - P48:+.4f} mm ; 24 jun {P48 - P48_REAL:+.4f} mm\n")

    out.append("\n## 5.3 Teorema Fundamental\n")
    out.append(f"P(96) - P(0) = {lam:.4f} mm = ∫ i(t) dt entre 0 y 96 h\n")


    filas = []
    for d, (a, b) in enumerate([(0,24), (24,48), (48,72), (72,96)]):
        pa = P.get(a, P48_REAL)
        pb = P.get(b, P48_REAL)
        filas.append([f"{22 + d} jun", f"{pb - pa:.4f}", f"{(pb - pa) * 0.001 * AREA_M2 / 1e6:.4f}"])
    out.append("\n## Extra: lluvia por día (con P(48) real)\n")
    out.append(tabla_md(["Día", "Lluvia [mm]", "Volumen [Mm³]"], filas))

    texto = "".join(out)
    print(texto)
    guardar("p5_volumenes.md", texto)

if __name__ == "__main__":
    main()
