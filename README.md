# Laboratorio 4 de Cálculo Numérico: sistema frontal de junio 2023 en el Maule

**Estudiante:** Andy Rivera Olguín
**Sección:** 2

## Problema y datos

Se aplican interpolación, diferenciación e integración numérica al temporal del 22 al 26 de junio de 2023.

- `data/lluvia_talca.csv`: lluvia acumulada en Talca (mm) cada 3 h, más dos datos horarios (t = 77 y 79 h). Estimación del reanálisis ERA5 (Open-Meteo). El dato de t = 48 h está vacío.
- `data/caudal_maule.csv`: caudal medio diario del río Maule cerca de Constitución (m³/s), 15 de junio a 15 de julio de 2023. Modelo GloFAS (Open-Meteo), fechas en GMT.

## Estructura

```
├── README.md
├── informe.md
├── requirements.txt
├── .gitignore
├── data/      datos en CSV
├── src/       un script por pregunta y comun.py (lectura de datos)
└── results/   tablas y gráficos generados
```

## Cómo ejecutar

Requiere Python 3.10 o superior (probado con 3.12). Desde la raíz del repositorio:

```bash
pip install -r requirements.txt
python src/p1_newton.py
python src/p2_vandermonde_lagrange.py
python src/p3_derivacion.py
python src/p4_integracion.py
python src/p5_volumenes.py
```

## Herramientas de IA utilizadas

Se utilizó ChatGPT como herramienta de apoyo para mejorar la documentación y las instrucciones de ejecución, revisar la ortografía y redacción del informe, detectar posibles errores en los scripts de Python y consultar sugerencias de algoritmos numéricos.

