# Módulo híbrido fotovoltaico-diésel para faena Tugal

Modelo de simulación horaria y evaluación económica que respalda la memoria de título
*"Evaluación de prefactibilidad técnico-económica de un sistema modular híbrido fotovoltaico-diésel para instalaciones
de faena minera. Caso: faena Tugal, Compañía Minera San Gerónimo"* (Ingeniería Civil Industrial, Universidad Central de Chile, 2026).

Autor: Mario Nicolás Álvarez Ávalos.

[![Abrir en Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/mnicolasalvarez/tugal-hibrido-fv-diesel/blob/v1.3.1/modelo_tugal.ipynb)

## Contenido

| Archivo | Descripción |
|---|---|
| `modelo_tugal.py` | Modelo completo y documentado: estimación de la demanda, modelo FV (pvlib), despacho horario y evaluación económica. |
| `modelo_tugal.ipynb` | Cuaderno documentado (ejecutable en Google Colab o en Jupyter) que reproduce los resultados del capítulo 6 de la memoria. |
| `data/tmy_tugal_pvgis_2005_2023.csv` | Año meteorológico típico de PVGIS (JRC, Comisión Europea) para −29,770°; −70,920°; 1.370 m s.n.m. |
| `data/registros_combustible_generador_tugal_2026.csv` | Despachos de diésel al generador del taller Tugal, enero–noviembre 2026 (fecha y hora, litros). |
| `figuras/` | Figuras generadas por el modelo. |

## Descarga (no requiere cuenta de GitHub)

- **Archivo ZIP:** en esta página, botón verde **Code → Download ZIP**.
- **Versión fija de la memoria:** sección **Releases**, versión `v1.3.1` (memoria V7). Las versiones anteriores corresponden a las memorias V5 (`v1.0`) y V6 (`v1.1` y `v1.2`).
- **Git:** `git clone https://github.com/mnicolasalvarez/tugal-hibrido-fv-diesel.git`

## Cómo ejecutar

**Google Colab** (requiere solo una cuenta de Google cualquiera): abrir el enlace del botón *Abrir en Colab* y ejecutar
*Entorno de ejecución → Ejecutar todas*. La primera celda instala `pvlib` y descarga este repositorio; el cuaderno no usa
archivos de la cuenta del autor.

**Local** (Python 3.10 o superior), desde la carpeta descomprimida:

```bash
pip install -r requirements.txt
jupyter notebook modelo_tugal.ipynb
```

Reproducción verificada el 25-12-2026 con Python 3.13.18, pvlib 0.16.2, pandas 3.0.5 y numpy 2.5.3.

## Correspondencia con la memoria

| Sección del cuaderno | Resultado | Memoria |
|---|---|---|
| 1. Consumo de combustible | 51,7 L/día | Tabla 6.2 |
| 2. Demanda eléctrica | 91,7 kWh/día (Monte Carlo de 20.000 casos, semilla 1); escenarios 70 / 92 / 113 kWh/día | Tablas 6.8–6.10 |
| 3. Generación fotovoltaica | 2.110 kWh/kWp·año | Tabla 6.11 |
| 4. Despacho horario | 98,5 % solar; 168 L/año; 34 h de generador; horas con respaldo forzado; SOC inicial y final; indicadores complementarios (4.1); sensibilidad a la capacidad de las baterías (4.2) | Tablas 6.18, 6.19, 6.28 y B.2; secciones 6.4.2, 6.4.3 y 6.6.4 |
| 5. Selección de la configuración | desempeño anual por configuración y efecto de cada batería; VAC, VAC esperado y arrepentimiento de 12 configuraciones; 40 o 48 paneles con menor generación (5.1); umbral de diésel por batería (5.2) | Tablas 6.15 a 6.17; secciones 6.6.2 y 6.6.3 |
| 6. Generador de respaldo | VAC P2 y P3; cobro mínimo de equilibrio | Tabla 6.20 |
| 7. Ampliación modular | etapas desde el módulo inicial de 5 baterías, con costo e inversión acumulada | Tabla 6.21 |
| 8. Sensibilidad | diferencias de VAC por variable, incluida la recuperación del impuesto específico | Tabla 6.26 (completa al final de la sección 9) |
| 9. Escenario pesimista combinado | diferencia P1 − P3 de US$ 111.086; TIR incremental de 56,9 % real | Tabla 6.26, sección 6.10.4 |
| 10. Indicadores y financiamiento | VAC por tasa, LCOE, recuperación, TIR incremental, crédito y leasing | Tablas 6.25 y 6.27 |

## Modelo en breve

1. **Demanda.** Se deduce del consumo medio de combustible (51,7 L/día) con la curva del motor Perkins 1103A-33G
   (F = a + s·Pm), extrapolada bajo 25 % de carga. La incertidumbre se propaga por Monte Carlo (20.000 simulaciones):
   consumo ~ N(51,7; 3) L/día, ordenada *a* ± 15 % y eficiencia del alternador U(0,80; 0,90). Resultado: P10 = 70, P50 = 92, P90 = 113 kWh/día.
2. **Generación FV.** Transposición de Perez, temperatura de celda SAPM (vidrio-vidrio, estructura abierta),
   modelo PVWatts con γ = −0,29 %/°C y 10 % de pérdidas. Inclinación 30°, orientación norte, albedo 0,25.
3. **Despacho horario (8.760 h).** FV → carga → batería → generador. El generador parte con SOC ≤ 15 % y se detiene con SOC ≥ 35 %;
   SOC mínimo 10 %; consumo F = a + b·P. Límites de potencia según fichas técnicas: carga ≤ mín(5 kW por batería; 350 A por inversor),
   descarga ≤ mín(0,5C por batería; 350 A por inversor) y salida del inversor (FV + baterías) ≤ 20 kW.
4. **Evaluación económica.** Valor Actual de Costos (VAC) en US$ constantes, horizonte de 20 años, tasa real de 11,2 %
   (sensibilidad 6–16 %), reposición del inversor cada 10 años y de las baterías (vida = mín(15 años; 6.000 ciclos / ciclos anuales)),
   valor residual lineal de paneles, baterías e inversor; el generador propio no tiene valor residual.

Los precios están en `PRECIOS` (CLP netos de IVA, noviembre–diciembre 2026) y pueden modificarse para recalcular.
El precio del diésel ($1.198,43/L) incluye el impuesto específico, que hoy no se recupera en faena Tugal.

## Versiones

- `v1.3.1` (memoria V7, diciembre de 2026): el cuaderno muestra completas las Tablas 6.15, 6.17 y 6.26; Colab descarga esta misma versión; se agrega Jupyter a `requirements.txt`. El modelo y los resultados no cambian.
- `v1.3` (memoria V7, diciembre de 2026): sensibilidad operacional a la capacidad remanente de las baterías (80 % y 70 %) con `sensibilidad_capacidad` y el parámetro `cap_frac` de `simular` (cuaderno 4.2); condiciones inicial y final del año simulado (`soc_ini`, `soc_fin`, `gen_on_ini`, `gen_on_fin`) y semilla explícita del Monte Carlo. Los resultados del caso base no cambian.
- `v1.2` (memoria V6, diciembre de 2026): tasa de descuento de CMSG de 11,2 % real (constante `TASA`), dólar observado del 19-11-2026 ($1.002,07) y TIR incremental del escenario pesimista combinado; horas con respaldo forzado (`forced_h`) efecto de una menor generación en la elección entre 40 y 48 paneles, con degradación gradual (`vac_degradacion`, cuaderno 5.1), umbral de diésel por batería con reposición y valor residual (`umbral_bateria`, cuaderno 5.2) e indicadores complementarios de la Tabla B.2 (`separacion_filas`, cuaderno 4.1).
- `v1.1` (memoria V6, diciembre de 2026): se incorporan al despacho los límites de corriente del inversor (350 A) y de descarga
  de las baterías (0,5C) y el límite de salida del inversor para paneles y baterías; nueva tabla de etapas de ampliación;
  sensibilidad de la recuperación del impuesto específico; TIR incremental en el cuaderno.
- `v1.0` (memoria V5): versión inicial publicada.

## Licencia

MIT. Los datos de PVGIS se distribuyen según las condiciones del JRC. Los registros de combustible se publican con autorización de la compañía.
