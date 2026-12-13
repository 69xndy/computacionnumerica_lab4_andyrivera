"""P2: peak de la crecida con Vandermonde y Lagrange."""
import datetime as dt
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from comun import leer_caudal, RESULTADOS


def gauss(A, b):
    """Eliminación gaussiana con pivoteo parcial."""
    n = len(b)
    M = [list(map(float, A[i])) + [float(b[i])] for i in range(n)]
    for c in range(n):
        piv = max(range(c, n), key=lambda f: abs(M[f][c]))
        M[c], M[piv] = M[piv], M[c]
        for f in range(c + 1, n):
            m = M[f][c] / M[c][c]
            M[f] = [a - m * p for a, p in zip(M[f], M[c])]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        x[i] = (M[i][n] - sum(M[i][j] * x[j] for j in range(i + 1, n))) / M[i][i]
    return x


def vandermonde(nodos):
    g = len(nodos) - 1
    return [[t ** (g - j) for j in range(g + 1)] for t in nodos]


def evaluar(coef, t):
    """Horner; coeficientes de mayor a menor grado."""
    v = 0.0
    for a in coef:
        v = v * t + a
    return v


def lagrange(x, y, t):
    total = 0.0
    for i in range(len(x)):
        L = 1.0
        for j in range(len(x)):
            if i != j:
                L *= (t - x[j]) / (x[i] - x[j])
        total += y[i] * L
    return total


def fecha(t):
    return dt.datetime(2023, 6, 22) + dt.timedelta(days=t)


def resolver():
    Q = leer_caudal()
    x3 = [0, 1, 2, 3]
    c3 = gauss(vandermonde(x3), [Q[t] for t in x3])
    a3, a2, a1, _ = c3
    disc = (2 * a2) ** 2 - 4 * (3 * a3) * a1
    raices = sorted((-2 * a2 + s * disc ** 0.5) / (6 * a3) for s in (1, -1))
    # máximo: dentro de los nodos y con segunda derivada negativa
    t3 = next(r for r in raices
              if x3[0] <= r <= x3[-1] and 6 * a3 * r + 2 * a2 < 0)

    x2 = [1, 2, 3]
    c2 = gauss(vandermonde(x2), [Q[t] for t in x2])
    t2 = -c2[1] / (2 * c2[0])
    return dict(Q=Q, c3=c3, disc=disc, raices=raices, t3=t3,
                q3=evaluar(c3, t3), c2=c2, t2=t2, q2=evaluar(c2, t2))


if __name__ == "__main__":
    r = resolver()
    Q, c3, c2 = r["Q"], r["c3"], r["c2"]
    x = [0, 1, 2, 3]
    y = [Q[t] for t in x]
    print("a3, a2, a1, a0 =", [f"{a:.4f}" for a in c3])
    print(f"P3(2.5) Vandermonde = {evaluar(c3, 2.5):.4f} m³/s")
    print(f"P3(2.5) Lagrange    = {lagrange(x, y, 2.5):.4f} m³/s")
    print(f"Discriminante = {r['disc']:.4f}")
    print("Raíces de P3' =", [f"{t:.4f}" for t in r["raices"]])
    print(f"Peak grado 3: t*={r['t3']:.4f} d, Q={r['q3']:.4f} m³/s, {fecha(r['t3']):%d-%m %H:%M}")
    print("b2, b1, b0 =", [f"{a:.4f}" for a in c2])
    print(f"Peak grado 2: t*={r['t2']:.4f} d, Q={r['q2']:.4f} m³/s, {fecha(r['t2']):%d-%m %H:%M}")
    print("Verificación NumPy:", np.linalg.solve(np.vander(x), y).round(4))

    ts = np.linspace(0, 3, 300)
    plt.figure(figsize=(8, 4.5))
    plt.plot(ts, [evaluar(c3, t) for t in ts], label="Grado 3")
    ts2 = np.linspace(1, 3, 200)
    plt.plot(ts2, [evaluar(c2, t) for t in ts2], "--", label="Grado 2")
    plt.plot(x, y, "ko", label="Datos")
    plt.plot([r["t3"], r["t2"]], [r["q3"], r["q2"]], "r*", ms=10, label="Peaks")
    plt.xlabel("t [días desde el 22 de junio]")
    plt.ylabel("Q [m³/s]")
    plt.title("Peak de la crecida del río Maule")
    plt.legend()
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(RESULTADOS / "p2_peak.png", dpi=150)
