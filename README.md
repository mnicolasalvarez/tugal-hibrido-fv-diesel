# Módulo híbrido fotovoltaico-diésel para faena Tugal

Modelo de simulación horaria y evaluación económica que respalda la memoria de título
*"Evaluación de prefactibilidad de un sistema modular híbrido fotovoltaico-diésel para faena Tugal,
Compañía Minera San Gerónimo"* (Ingeniería Civil Industrial, Universidad Central de Chile, 2026).

Autor: Mario Nicolás Álvarez Ávalos.

[![Abrir en Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/mnicolasalvarez/tugal-hibrido-fv-diesel/blob/main/modelo_tugal.ipynb)

## Contenido

| Archivo | Descripción |
|---|---|
| `modelo_tugal.py` | Modelo completo: estimación de la demanda, modelo FV (pvlib), despacho horario y evaluación económica. |
| `modelo_tugal.ipynb` | Cuaderno documentado (ejecutable en Google Colab) que reproduce todas las tablas del capítulo 6. |
| `data/tmy_tugal_pvgis_2005_2023.csv` | Año meteorológico típico de PVGIS (JRC, Comisión Europea) para −29,770°; −70,920°; 1.370 m s.n.m. |
| `data/registros_combustible_generador_tugal_2026.csv` | Despachos de diésel al generador del taller Tugal, enero–noviembre 2026 (fecha y hora, litros). |
| `figuras/` | Figuras generadas por el modelo. |

## Cómo ejecutar

**Google Colab:** abrir `modelo_tugal.ipynb` desde GitHub en Colab (*Archivo → Abrir cuaderno → GitHub*) y ejecutar todas las celdas.
La primera celda instala `pvlib` y clona este repositorio.

**Local:**

```bash
pip install -r requirements.txt
jupyter notebook modelo_tugal.ipynb
```

## Modelo en breve

1. **Demanda.** Se deduce del consumo medio de combustible (51,8 L/día) con la curva del motor Perkins 1103A-33G
   (F = a + s·Pm), extrapolada bajo 25 % de carga. La incertidumbre se propaga por Monte Carlo (20.000 simulaciones):
   consumo ~ N(51,8; 3) L/día, ordenada *a* ± 15 % y eficiencia del alternador U(0,80; 0,90). Resultado: P10 = 70, P50 = 92, P90 = 114 kWh/día.
2. **Generación FV.** Transposición de Perez, temperatura de celda SAPM (vidrio-vidrio, estructura abierta),
   modelo PVWatts con γ = −0,29 %/°C y 10 % de pérdidas. Inclinación 30°, orientación norte, albedo 0,25.
3. **Despacho horario (8.760 h).** FV → carga → batería → generador. El generador parte con SOC ≤ 15 % y se detiene con SOC ≥ 35 %
   (estrategia de seguimiento de carga con histéresis); SOC mínimo 10 %; consumo F = a + b·P.
4. **Evaluación económica.** Valor Actual de Costos (VAC) en USD constantes, horizonte de 20 años, tasa de 12 %
   (sensibilidad 6–16 %), reposición del inversor (año 10) y de las baterías (vida = mín(15 años; 6.000 ciclos / ciclos anuales)), valor residual lineal.

Los precios están en `PRECIOS` (CLP netos de IVA, noviembre–diciembre 2026) y pueden modificarse para recalcular.

## Licencia

MIT. Los datos de PVGIS se distribuyen según las condiciones del JRC. Los registros de combustible se publican con autorización de la compañía.
