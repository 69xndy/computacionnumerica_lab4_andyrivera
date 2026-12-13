"""P4: volumen evacuado con fórmulas de Newton-Cotes compuestas."""
from comun import leer_caudal, guardar_tabla, SEG_DIA

# n: (factor que multiplica a h, pesos)
REGLAS = {
    1: (1 / 2, [1, 1]),
    2: (1 / 3, [1, 4, 1]),
    3: (3 / 8, [1, 3, 3, 1]),
    4: (2 / 45, [7, 32, 12, 32, 7]),
}
NOMBRES = {1: "Trapecio", 2: "Simpson 1/3", 3: "Simpson 3/8", 4: "Newton-Cotes n=4"}
Q_BASE = 268.15       # m³/s
COLBUN_MM3 = 1544     # Mm³


def newton_cotes(f, h, n):
    """Aplica la regla de n tramos por bloques. Devuelve (total, bloques)."""
    factor, pesos = REGLAS[n]
    assert (len(f) - 1) % n == 0
    bloques = [factor * h * sum(w * v for w, v in zip(pesos, f[i:i + n + 1]))
               for i in range(0, len(f) - 1, n)]
    return sum(bloques), bloques


def resolver():
    Q = leer_caudal()
    f = [Q[t] for t in range(13)]
    return {n: newton_cotes(f, SEG_DIA, n) for n in REGLAS}


if __name__ == "__main__":
    r = resolver()
    filas = []
    for n, (total, bloques) in r.items():
        print(NOMBRES[n], "bloques [Mm³]:", [f"{b / 1e6:.4f}" for b in bloques])
        filas.append([NOMBRES[n], len(bloques), f"{total / 1e6:.4f}"])
    guardar_tabla("p4_volumenes.md", ["Regla", "Bloques", "V [Mm³]"], filas)

    base = Q_BASE * 12 * SEG_DIA
    exceso = r[2][0] - base
    print(f"Volumen base   = {base / 1e6:.4f} Mm³")
    print(f"Exceso         = {exceso / 1e6:.4f} Mm³")
    print(f"% de Colbún    = {exceso / 1e6 / COLBUN_MM3 * 100:.4f} %")
    totales = [v[0] for v in r.values()]
    dif = max(totales) - min(totales)
    print(f"Diferencia entre reglas = {dif / 1e6:.4f} Mm³ ({dif / min(totales) * 100:.4f} %)")
