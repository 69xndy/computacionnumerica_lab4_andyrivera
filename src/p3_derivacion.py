"""P3: derivación numérica con la fórmula central de 3 puntos."""
from comun import leer_lluvia, leer_caudal, guardar_tabla, AREA_TALCA_M2


def central(f, t, h):
    return (f[t + h] - f[t - h]) / (2 * h)


if __name__ == "__main__":
    P, Q = leer_lluvia(), leer_caudal()

    tiempos = [6, 18, 30, 54, 78]
    dP = {t: central(P, t, 3) for t in tiempos}
    guardar_tabla("p3_intensidad.md", ["t [h]"] + tiempos,
                  [["P'(t) [mm/h]"] + [f"{dP[t]:.4f}" for t in tiempos]])
    tmax = max(dP, key=dP.get)
    print(f"Máxima intensidad: t={tmax} h, {dP[tmax]:.4f} mm/h")
    print(f"P'(78) con h=1 h: {central(P, 78, 1):.4f} mm/h")
    print(f"Volumen por hora: {dP[tmax] * 0.001 * AREA_TALCA_M2:.4f} m³/h")

    dias = range(1, 8)
    dQ = {t: central(Q, t, 1) for t in dias}
    guardar_tabla("p3_dQ.md", ["t [días]"] + list(dias),
                  [["Q'(t) [(m³/s)/día]"] + [f"{dQ[t]:.4f}" for t in dias]])
    print("Sube más rápido: t =", max(dQ, key=dQ.get))
    print("Baja más rápido: t =", min(dQ, key=dQ.get))
    print("Cambios de signo:", [(t, t + 1) for t in range(1, 7) if dQ[t] * dQ[t + 1] < 0])
    cero = 2 + dQ[2] / (dQ[2] - dQ[3])
    print(f"Cero de Q' por interpolación lineal: t = {cero:.4f} días")
