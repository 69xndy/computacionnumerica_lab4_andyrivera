"""P1: reconstrucción de P(48) con el polinomio de Newton."""
import numpy as np
from comun import leer_lluvia, guardar_tabla

NODOS = [39, 42, 45, 51, 54]
T = 48
P_REAL = 82.4  # mm


def diferencias_divididas(x, y):
    """tabla[k][i] = f[x_i, ..., x_{i+k}]."""
    tabla = [list(y)]
    for k in range(1, len(x)):
        prev = tabla[-1]
        tabla.append([(prev[i + 1] - prev[i]) / (x[i + k] - x[i])
                      for i in range(len(x) - k)])
    return tabla


def newton_progresivo(x, tabla, t):
    total, producto = 0.0, 1.0
    for k in range(len(x)):
        total += tabla[k][0] * producto
        producto *= t - x[k]
    return total


def newton_regresivo(x, tabla, t):
    total, producto, n = 0.0, 1.0, len(x)
    for k in range(n):
        total += tabla[k][-1] * producto
        producto *= t - x[n - 1 - k]
    return total


def resolver():
    lluvia = leer_lluvia()
    y = [lluvia[x] for x in NODOS]
    tabla = diferencias_divididas(NODOS, y)
    p_prog = newton_progresivo(NODOS, tabla, T)
    p_reg = newton_regresivo(NODOS, tabla, T)

    x6 = NODOS + [57]
    tabla6 = diferencias_divididas(x6, [lluvia[x] for x in x6])
    coef = tabla6[5][0]
    omega = float(np.prod([T - x for x in NODOS]))
    return dict(tabla=tabla, tabla6=tabla6, p_prog=p_prog, p_reg=p_reg,
                coef=coef, omega=omega, err_est=coef * omega)


if __name__ == "__main__":
    r = resolver()
    x6 = NODOS + [57]
    filas = []
    for i, x in enumerate(x6):
        fila = [x]
        for k in range(6):
            col = r["tabla6"][k]
            fila.append(f"{col[i]:.8f}" if i < len(col) else "")
        filas.append(fila)
    guardar_tabla("p1_diferencias_divididas.md",
                  ["x", "f[x]", "orden 1", "orden 2", "orden 3", "orden 4", "orden 5"],
                  filas)

    p = r["p_reg"]
    err = P_REAL - p
    print(f"P(48) regresiva  = {p:.4f} mm")
    print(f"P(48) progresiva = {r['p_prog']:.4f} mm")
    print(f"f[x0..x5] = {r['coef']:.10f}   omega = {r['omega']:.0f}")
    print(f"Error estimado = {r['err_est']:.4f} mm")
    print(f"Error real (real - estimado) = {err:.4f} mm")
    print(f"Error relativo = {abs(err) / P_REAL * 100:.4f} %")

    y = [leer_lluvia()[x] for x in NODOS]
    verif = np.polyval(np.polyfit(NODOS, y, 4), T)
    print(f"Verificación NumPy: {verif:.4f} mm")
