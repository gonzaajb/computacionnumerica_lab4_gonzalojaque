import csv
import os

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA=os.path.join(RAIZ, "data")
RESULTS = os.path.join(RAIZ,"results")
os.makedirs(RESULTS, exist_ok=True)

def lluvia():
    P={}
    with open(os.path.join(DATA, "lluvia_talca.csv"), encoding="utf-8") as f:
        for fila in csv.DictReader(f):
            if fila["P_mm"] != "":
                P[int(fila["t_h"])]=float(fila["P_mm"])
    return P


def caudal():
    Q = {}
    with open(os.path.join(DATA,"caudal_maule.csv"), encoding="utf-8") as f:
        for fila in csv.DictReader(f):
            Q[int(fila["t_dias"])] = float(fila["Q_m3s"])
    return Q



def guardar(nombre, texto):
    ruta=os.path.join(RESULTS, nombre)
    with open(ruta, "w", encoding="utf-8") as f:
        f.write(texto)
    print(f"\n[guardado] results/{nombre}")

def tabla_md(encabezado, filas):
    lineas = ["| " + " | ".join(encabezado) + " |",
              "|"+"|".join(["---"]*len(encabezado))+"|"]
    for f in filas:
        lineas.append("| " + " | ".join(str(c) for c in f) + " |")
    return "\n".join(lineas) + "\n"


def intentar_grafico():
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        return plt
    except ImportError:
        print("(matplotlib no instalado: se omite el gráfico)")
        return None
