# Informe, Laboratorio 4: sistema frontal de junio 2023 en el Maule

**Estudiante:** Andy Rivera Olguín  
**Sección:** 2

Los resultados se muestran con 4 decimales (las diferencias divididas con 8, porque con 4 se perderían las de orden alto). Los cálculos usan la precisión completa.

## Pregunta 1: recuperar el dato perdido (Newton)

### 1.1 Tabla de diferencias divididas

Fórmula: f[xᵢ,…,xᵢ₊ₖ] = (f[xᵢ₊₁,…,xᵢ₊ₖ] − f[xᵢ,…,xᵢ₊ₖ₋₁]) / (xᵢ₊ₖ − xᵢ)

| x [h] | f[x] [mm] | orden 1 [mm/h] | orden 2 [mm/h²] | orden 3 [mm/h³] | orden 4 [mm/h⁴] |
|---|---|---|---|---|---|
| 39 | 74.4 | 0.90000000 | −0.07777778 | 0.02129630 | −0.00238683 |
| 42 | 77.1 | 0.43333333 | 0.17777778 | −0.01450617 | |
| 45 | 78.4 | 2.03333333 | 0.00370370 | | |
| 51 | 90.6 | 2.06666667 | | | |
| 54 | 96.8 | | | | |

Ejemplo de reemplazo: f[39,42] = (77.1 − 74.4)/(42 − 39) = 0.9 mm/h; f[39,42,45] = (0.4333 − 0.9)/(45 − 39) = −0.0778 mm/h².

Interpretación: las diferencias de orden 1 (intensidad media) pasan de 0.43 a 2.07 mm/h, así que la lluvia no fue uniforme en este tramo.

### 1.2 Estimación de P(48)

t = 48 está a 9 h de x₀ = 39 y a 6 h de x₄ = 54, por lo que se usa la **fórmula regresiva**:

N(t) = 96.8 + 2.06666667(t−54) + 0.00370370(t−54)(t−51) − 0.01450617(t−54)(t−51)(t−45) − 0.00238683(t−54)(t−51)(t−45)(t−42)

N(48) = 96.8 − 12.4000 + 0.0667 − 0.7833 − 0.7733 = **82.9100 mm**

La fórmula progresiva da el mismo valor (82.9100 mm): el polinomio de grado 4 que pasa por 5 nodos es único, y ambas formas solo lo escriben en distinto orden. La elección influye en la comodidad y en el redondeo, no en el resultado exacto.

### 1.3 Error estimado

Se agrega x₅ = 57 (P = 102.2 mm): f[x₀,…,x₅] = 0.00017147 mm/h⁵

E ≈ f[x₀,…,x₅]·(48−39)(48−42)(48−45)(48−51)(48−54) = 0.00017147 × 2916 = **+0.5000 mm**

Interpretación: el término sugiere que el valor real estaría cerca de 83.41 mm, es decir, que se habría subestimado en 0.5 mm.

### 1.4 Error real

- Error (real − estimado) = 82.4 − 82.9100 = **−0.5100 mm**
- Error absoluto = **0.5100 mm**
- Error relativo = 0.5100/82.4 × 100 = **0.6189 %**

La magnitud estimada (0.5000 mm) es casi igual a la real (0.5100 mm), pero el **signo es opuesto**: la estimación quedó por encima del dato, no por debajo. Agregar el nodo 57 habría empeorado el resultado (error cercano a 1.01 mm).

La fórmula del error supone que P(t) tiene derivadas continuas hasta orden 5 y que la quinta derivada varía poco en el intervalo (para reemplazarla por f[x₀,…,x₅]). La lluvia cae en pulsos, con cambios bruscos de intensidad, y los datos están redondeados a 0.1 mm, así que esa suavidad no se cumple del todo.

## Pregunta 2: peak de la crecida (Vandermonde y Lagrange)

### 2.1 Sistema de Vandermonde

| t³ | t² | t | 1 | | coeficiente | | Q [m³/s] |
|---|---|---|---|---|---|---|---|
| 0 | 0 | 0 | 1 | | a₃ | | 1072.99 |
| 1 | 1 | 1 | 1 | × | a₂ | = | 3442.50 |
| 8 | 4 | 2 | 1 | | a₁ | | 5481.77 |
| 27 | 9 | 3 | 1 | | a₀ | | 5210.95 |

De la primera fila, a₀ = 1072.99. Restándola a las demás:

- (A) a₃ + a₂ + a₁ = 2369.51
- (B) 8a₃ + 4a₂ + 2a₁ = 4408.78
- (C) 27a₃ + 9a₂ + 3a₁ = 4137.96

(B) − 2(A): 6a₃ + 2a₂ = −330.24. (C) − 3(A): 24a₃ + 6a₂ = −2970.57. Eliminando a₂: 6a₃ = −1979.85.

**a₃ = −329.9750, a₂ = 824.8050, a₁ = 1874.6800, a₀ = 1072.9900**

P₃(t) = −329.9750t³ + 824.8050t² + 1874.6800t + 1072.9900 [m³/s]

Interpretación: a₃ negativo indica que la curva termina bajando, coherente con una crecida que sube y luego retrocede.

### 2.2 Forma de Lagrange

P₃(t) = Σ Qᵢ·Lᵢ(t), con Lᵢ(t) = Π (t − tⱼ)/(tᵢ − tⱼ), j ≠ i

P₃(t) = 1072.99·(t−1)(t−2)(t−3)/(−6) + 3442.50·t(t−2)(t−3)/2 + 5481.77·t(t−1)(t−3)/(−2) + 5210.95·t(t−1)(t−2)/6

En t = 2.5: L = (0.0625; −0.3125; 0.9375; 0.3125)

P₃(2.5) = 67.0619 − 1075.7813 + 5139.1594 + 1628.4219 = **5758.8619 m³/s**

La forma de Vandermonde entrega el mismo valor, 5758.8619 m³/s, como corresponde a un polinomio único.

### 2.3 Peak con grado 3

P₃′(t) = −989.9250t² + 1649.6100t + 1874.6800 = 0

t = [−1649.61 ± √(1649.61² + 4 × 989.925 × 1874.68)] / (−1979.85)

Raíces: t = −0.7755 y t = 2.4419 días.

Se elige **t\* = 2.4419 días**: está dentro de [0, 3] y P₃″(t\*) < 0 (máximo). La otra raíz es anterior al 22 de junio, fuera de los nodos, y corresponde a un mínimo.

**P₃(t\*) = 5764.2986 m³/s**, el **24 de junio cerca de las 10:36** (0.4419 × 24 = 10.6 h).

Interpretación: la hora sigue la convención del enunciado (t = 0 es el 22 de junio a las 00:00, GMT). Como cada dato es un promedio diario, si se ubicara al mediodía el peak se correría 12 h; la hora debe leerse como aproximada.

### 2.4 Peak con grado 2

Sistema por t = 1, 2, 3: b₂ + b₁ + b₀ = 3442.50; 4b₂ + 2b₁ + b₀ = 5481.77; 9b₂ + 3b₁ + b₀ = 5210.95

P₂(t) = −1155.0450t² + 5504.4050t − 906.8600

P₂′(t) = −2310.0900t + 5504.4050 = 0 → **t\* = 2.3828 días**, **P₂(t\*) = 5650.9958 m³/s**, el **24 de junio cerca de las 09:11**.

Ambos cálculos son **interpolación**, porque t\* está dentro del rango de nodos de cada polinomio ([0, 3] y [1, 3]). Los peaks difieren en cerca de 1 h 25 min y 113.3028 m³/s (≈ 2 %), por lo que la conclusión (mañana del 24) no depende mucho del grado.

## Pregunta 3: tasas de variación

### 3.1 Intensidad de la lluvia (h = 3 h)

Fórmula: P′(t) ≈ [P(t+h) − P(t−h)] / (2h)

| t [h] | 6 | 18 | 30 | 54 | 78 |
|---|---|---|---|---|---|
| Reemplazo | (23.6−1.4)/6 | (53.0−36.7)/6 | (70.7−55.8)/6 | (102.2−90.6)/6 | (149.7−122.7)/6 |
| P′(t) [mm/h] | 3.7000 | 2.7167 | 2.4833 | 1.9333 | 4.5000 |

Interpretación: de los instantes evaluados, la lluvia fue más intensa en t = 78 h (**25 de junio, 06:00**), con 4.5 mm/h.

### 3.2 P′(78) con h = 1 h

P′(78) ≈ (148.7 − 141.5)/2 = **3.6000 mm/h** (con h = 3 h: 4.5000 mm/h)

Representa mejor las 06:00 el valor de **h = 1 h**: usa información más cercana al instante y el error de truncamiento es O(h²). El de h = 3 h es un promedio entre las 03:00 y las 09:00. Aun así, entre 05:00 y 06:00 cayeron 6.7 mm y entre 06:00 y 07:00 solo 0.5 mm, así que 3.6 mm/h tampoco es una intensidad instantánea precisa.

### 3.3 Volumen por hora sobre Talca

V′ = 4.5 mm/h × 0.001 m/mm × 232 000 000 m² = **1 044 000.0000 m³/h**

Interpretación: equivale a unas 418 piscinas olímpicas cada hora.

### 3.4 Variación del caudal (h = 1 día)

Fórmula: Q′(t) ≈ [Q(t+1) − Q(t−1)] / 2

| t [días] | Reemplazo | Q′(t) [(m³/s)/día] |
|---|---|---|
| 1 | (5481.77 − 1072.99)/2 | 2204.3900 |
| 2 | (5210.95 − 3442.50)/2 | 884.2250 |
| 3 | (3530.83 − 5481.77)/2 | −975.4700 |
| 4 | (2414.46 − 5210.95)/2 | −1398.2450 |
| 5 | (1980.53 − 3530.83)/2 | −775.1500 |
| 6 | (1658.59 − 2414.46)/2 | −377.9350 |
| 7 | (1457.81 − 1980.53)/2 | −261.3600 |

- Subida más rápida: t = 1 (**23 de junio**).
- Bajada más rápida: t = 4 (**26 de junio**).
- Cambio de signo: entre t = 2 y t = 3 (**24 y 25 de junio**).

Un cambio de Q′ de positivo a negativo marca un máximo. El peak de la Pregunta 2 (t\* = 2.4419) cae en ese intervalo, y la interpolación lineal de Q′ da un cero en t = 2.4755, muy cercano.

## Pregunta 4: volumen evacuado por el Maule

h = 1 día = 86 400 s; fᵢ = Q(i) en m³/s, i = 0,…,12.

### 4.1 Trapecio (12 tramos)

V = h/2 · [f₀ + 2(f₁ + … + f₁₁) + f₁₂] = 86 400 × 30 697.3950 = 2 652 254 928 m³ = **2652.2549 Mm³**

Interpretación: une los promedios diarios con rectas.

### 4.2 Simpson 1/3 (6 bloques)

V = h/3 · Σ (fᵢ + 4fᵢ₊₁ + fᵢ₊₂)

Sumas por bloque: 20 324.76; 29 856.40; 15 169.20; 10 072.70; 8 151.82; 8 999.05 (total 92 573.93)

V = 28 800 × 92 573.93 = **2666.1292 Mm³**

Interpretación: ajusta una parábola cada dos días.

### 4.3 Simpson 3/8 (4 bloques)

V = 3h/8 · Σ (fᵢ + 3fᵢ₊₁ + 3fᵢ₊₂ + fᵢ₊₃)

Sumas por bloque: 33 056.75; 25 027.35; 12 659.18; 11 547.30 (total 82 290.58)

V = 32 400 × 82 290.58 = **2666.2148 Mm³**

Interpretación: prácticamente igual a Simpson 1/3, ambas del mismo orden de error.

### 4.4 Newton-Cotes n = 4 (3 bloques)

V = 2h/45 · Σ (7fᵢ + 32fᵢ₊₁ + 12fᵢ₊₂ + 32fᵢ₊₃ + 7fᵢ₊₄)

Sumas por bloque: 374 918.38; 189 024.44; 128 755.95 (total 692 698.77)

V = 3 840 × 692 698.77 = **2659.9633 Mm³**

Interpretación: queda entre el Trapecio y las reglas de Simpson.

| Regla | Bloques | V [Mm³] |
|---|---|---|
| Trapecio | 12 | 2652.2549 |
| Simpson 1/3 | 6 | 2666.1292 |
| Simpson 3/8 | 4 | 2666.2148 |
| Newton-Cotes n = 4 | 3 | 2659.9633 |

### 4.5 Exceso por el temporal

V_base = 268.15 m³/s × 12 × 86 400 s = **278.0179 Mm³**

Exceso = 2666.1292 − 278.0179 = **2388.1113 Mm³**

Porcentaje de Colbún = 2388.1113/1544 × 100 = **154.6704 %**

Interpretación: el agua adicional en 12 días habría llenado el embalse Colbún cerca de una vez y media.

## Pregunta 5: volumen llovido y análisis crítico

### 5.1 Volumen total sobre Talca

V = P(96) × 0.001 × A = 155.8 mm × 0.001 m/mm × 232 000 000 m² = **36 145 600.0000 m³**

Piscinas = 36 145 600/2500 = **14 458.2400**

Interpretación: es el agua caída solo sobre la comuna, suponiendo que el punto de Talca representa toda su superficie.

### 5.2 Lluvia del 23 y 24 de junio

23 de junio = P(48) − P(24); 24 de junio = P(72) − P(48); con P(24) = 54.6 mm y P(72) = 114.8 mm.

| P(48) | valor [mm] | 23 jun [mm] | 24 jun [mm] |
|---|---|---|---|
| Estimado | 82.9100 | 82.91 − 54.6 = 28.3100 | 114.8 − 82.91 = 31.8900 |
| Real | 82.4000 | 82.4 − 54.6 = 27.8000 | 114.8 − 82.4 = 32.4000 |

Con el valor real, el 23 baja 0.5100 mm y el 24 sube 0.5100 mm. El total de ambos días (60.2 mm) no cambia.

### 5.3 Teorema Fundamental del Cálculo

Como i(t) = P′(t), entonces ∫₀⁹⁶ i(t) dt = P(96) − P(0) = 155.8 − 0 = **155.8000 mm**: acumular la tasa de lluvia devuelve el cambio total de lluvia acumulada.

La Pregunta 3 va de lo acumulado a la tasa (derivar) y la Pregunta 4 va de la tasa (caudal) a lo acumulado (integrar): son operaciones inversas. Como comprobación, sumar las diferencias centrales P′(t)·6 h en t = 3, 9, …, 93 da exactamente 155.8 mm, porque los términos intermedios se cancelan.

### 5.4 Volumen más confiable

Elijo el **Trapecio (2652.2549 Mm³)**. Los datos son promedios diarios, y promedio × 86 400 s ya es el volumen de cada día; el Trapecio equivale a sumarlos (con medio día en cada extremo, de mediodía a mediodía). Simpson (error O(h⁴)) y n = 4 (O(h⁶)) superan en orden al Trapecio (O(h²)) solo si Q es suave y se mide en instantes, lo que no ocurre con el salto de 1072.99 a 5481.77 m³/s. Las cuatro reglas difieren apenas 13.9599 Mm³ (0.53 %).

## Verificación y límites

- Los scripts contrastan P1 y el sistema de P2 con NumPy; ambos coinciden.
- Los datos provienen de modelos (ERA5 y GloFAS), no de estaciones, así que los 4 decimales no indican precisión física.
- Verificación numérica: en la revisión final se ejecutaron los cinco scripts y se contrastaron sus resultados principales con el informe. Newton progresivo y regresivo entregan 82.9100 mm; Vandermonde y Lagrange coinciden en 5758.8619 m³/s para t = 2.5. El cambio de signo de Q′ entre los días 2 y 3 es coherente con el peak interpolado.
- Las cuatro reglas de integración entregan volúmenes cercanos, con una diferencia máxima de 0.5263 %. Esta coincidencia no garantiza que el volumen real sea exacto.
- En P5 se comprueba que la suma de las diferencias centrales multiplicadas por 6 h recupera los 155.8000 mm acumulados. También se revisó la conversión de mm a m y de días a segundos.
- La interpolación depende de los nodos elegidos y no permite conocer con exactitud la hora real del peak, ya que los caudales son promedios diarios. Las diferencias centrales aproximan tasas de variación y dependen del paso h.
- El volumen sobre Talca supone una lluvia uniforme en toda la superficie comunal. No considera variaciones espaciales, infiltración ni escorrentía.
- Las sugerencias de IA se utilizaron como apoyo y no constituyen una validación matemática por sí solas. La revisión final comprueba los resultados principales con los datos disponibles, pero no incluye una validación con mediciones independientes ni pruebas exhaustivas para otros conjuntos de datos. 

## Prompts utilizados

Se utilizó ChatGPT como apoyo para revisar la documentación, mejorar la redacción y detectar posibles errores en Python, además de consultar alternativas de algoritmos.

| Apartado | Herramienta | Prompt | Finalidad |
|---|---|---|---|
| informe.md | ChatGPT | revisa la ortografia y redaccion de estas respuestas sin cambiar los resultados ni las formulas. | Mejorar claridad y presentación. |
| P1 y P2 | ChatGPT | como puedo implementar interpolacion de newton y resolver un sistema de vandermonde en python | Consultar algoritmos. |
| P3 y P4 | ChatGPT | puedes revisar si hay posibles errores, tamaños de paso o conversiones de unidades en estas funciones de derivacion e integracion | Orientar la detección de errores. |
| P5 y revisión general | ChatGPT | que limitaciones deberia considerar al interpretar volumenes de lluvia y caudales obtenidos a partir de estos datos | Apoyar el análisis crítico. |



