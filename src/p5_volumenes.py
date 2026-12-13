"""P5: volumen llovido sobre Talca y lluvia diaria."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from comun import leer_lluvia, guardar_tabla, AREA_TALCA_M2, RESULTADOS
import p1_newton

PISCINA_M3 = 2500

if __name__ == "__main__":
    P = leer_lluvia()
    V = P[96] * 0.001 * AREA_TALCA_M2
    print(f"Volumen total = {V:.4f} m³ = {V / PISCINA_M3:.4f} piscinas")

    est = p1_newton.resolver()["p_reg"]
    filas = []
    for nombre, p48 in [("Estimado (P1)", est), ("Real", p1_newton.P_REAL)]:
        filas.append([nombre, f"{p48:.4f}", f"{p48 - P[24]:.4f}", f"{P[72] - p48:.4f}"])
    guardar_tabla("p5_lluvia_diaria.md",
                  ["P(48)", "valor [mm]", "23 jun [mm]", "24 jun [mm]"], filas)
    print(f"Cambio por día = {p1_newton.P_REAL - est:.4f} mm")

    # Comprobación del Teorema Fundamental: sumar P'(t)·6 h (suma telescópica)
    P_todo = dict(P)
    P_todo[48] = p1_newton.P_REAL
    suma = sum((P_todo[t + 3] - P_todo[t - 3]) / 6 * 6 for t in range(3, 96, 6))
    print(f"Suma de i(t)·6 h = {suma:.4f} mm ; P(96)-P(0) = {P[96] - P[0]:.4f} mm")

    ts = sorted(t for t in P_todo if t % 3 == 0)
    plt.figure(figsize=(8, 4.5))
    plt.plot(ts, [P_todo[t] for t in ts], ".-")
    plt.plot(48, est, "r*", ms=10, label="P(48) estimado")
    plt.plot(48, p1_newton.P_REAL, "ko", label="P(48) real")
    plt.xlabel("t [h desde las 00:00 del 22 de junio]")
    plt.ylabel("P(t) [mm]")
    plt.title("Lluvia acumulada en Talca")
    plt.legend()
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(RESULTADOS / "p5_lluvia_acumulada.png", dpi=150)
