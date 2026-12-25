"""
===============================================================================
 MODELO DE SIMULACIÓN HORARIA Y EVALUACIÓN ECONÓMICA
 Módulo híbrido fotovoltaico-diésel para faena Tugal
 (Compañía Minera San Gerónimo, Región de Coquimbo)
===============================================================================
 Memoria de título – Ingeniería Civil Industrial, Universidad Central de Chile
 Autor: Mario Nicolás Álvarez Ávalos (2026)
 Repositorio: https://github.com/mnicolasalvarez/tugal-hibrido-fv-diesel

 QUÉ HACE ESTE ARCHIVO
 ---------------------
 Reproduce los cálculos del capítulo 6 de la memoria, en este orden:

   1. Parámetros generales del sitio y de los equipos.
   2. Datos de entrada: año meteorológico típico (PVGIS) y registros de
      despacho de combustible del generador.
   3. Estimación de la demanda eléctrica a partir del consumo de combustible,
      con su incertidumbre (simulación de Monte Carlo).
   4. Modelo fotovoltaico: radiación sobre el plano de los paneles,
      temperatura de celda y potencia generada (librería pvlib).
   5. Perfil horario de la demanda.
   6. Despacho horario: cómo se reparte, hora a hora, la energía entre los
      paneles, las baterías y el generador.
   7. Evaluación económica: flujos de costos, reposiciones, valor residual
      y Valor Actual de Costos (VAC).

 CONVENCIONES
 ------------
   - Paso de tiempo: 1 hora; un año = 8.760 horas.
   - Energía en kWh, potencia en kW, combustible en litros (L).
   - En una hora, la potencia media en kW equivale numéricamente a la energía
     en kWh; por eso el código suma potencias horarias para obtener energía.
   - Precios en pesos chilenos (CLP) netos de IVA; los flujos económicos se
     convierten a dólares (USD) constantes, sin inflación.
   - Costos positivos y ahorros o ingresos (valor residual) negativos.

 GLOSARIO DE VARIABLES PRINCIPALES
 ---------------------------------
   Símbolo / variable    Significado                                   Unidad
   --------------------  --------------------------------------------  ---------
   GHI  (ghi)            Irradiancia global horizontal                 W/m²
   DNI  (dni)            Irradiancia directa normal                    W/m²
   DHI  (dhi)            Irradiancia difusa horizontal                 W/m²
   G_POA (poa, g)        Irradiancia sobre el plano inclinado          W/m²
   T_amb (temp_air)      Temperatura del aire                          °C
   T_c  (tc)             Temperatura de celda de los paneles           °C
   P_STC (kwp)           Potencia nominal del campo FV                 kWp
   P_DC (pvdc)           Potencia continua generada por los paneles    kW
   γ    (gamma)          Coeficiente de temperatura de potencia        1/°C
   L_p  (losses)         Pérdidas del sistema FV                       fracción
   L    (L, load)        Demanda eléctrica en la hora t                kW
   η_inv (INV['eta'])    Eficiencia del inversor                       fracción
   P_inv (pinv)          Potencia máxima de salida de los inversores   kW
   E    (E)              Capacidad nominal del banco de baterías       kWh
   SOC  (soc)            Estado de carga (energía almacenada)          kWh
   η_c, η_d              Eficiencias de carga y descarga               fracción
   P_gen (g)             Potencia entregada por el generador           kW
   F    (fuel)           Consumo de combustible del generador          L/h
   a, b                  Coeficientes de la curva F = a + b·P_gen      L/h, L/kWh
   r                     Tasa de descuento real anual                  fracción
   H                     Horizonte de evaluación                       años
   VAC                   Valor Actual de Costos                        USD
===============================================================================
"""
import numpy as np
import pandas as pd
import pvlib

# =============================================================================
# 1. PARÁMETROS GENERALES
# =============================================================================

# Ubicación del taller de faena Tugal (para calcular la posición del sol).
LAT, LON, ALT = -29.770, -70.920, 1370.0   # latitud [°], longitud [°], altitud [m s. n. m.]
UTC_OFFSET_H = -4            # diferencia entre la hora local estándar de Chile continental y UTC [h]
FX = 1002.07                 # tipo de cambio [CLP por USD], dólar observado del 19-11-2026
TASA = 0.112                 # tasa de descuento real anual de CMSG [fracción]

# Campo fotovoltaico
PV = dict(
    tilt=30.0,        # inclinación de los paneles respecto de la horizontal [°]
    azimuth=0.0,      # orientación: 0° = norte (en el hemisferio sur los paneles miran al norte)
    gamma=-0.0029,    # γ: pérdida de potencia por cada °C sobre 25 °C [1/°C] (ficha Trina 610 W)
    losses=0.10,      # L_p: pérdidas por polvo, cableado, desajuste y disponibilidad [fracción]
    albedo=0.25,      # fracción de la radiación que refleja el suelo hacia los paneles [-]
)

# Inversor híbrido Deye SUN-20K-SG05LP3 (uno por módulo)
INV = dict(
    p_ac=20.0,        # P_inv: potencia de salida continua por inversor [kW]
    eta=0.97,         # η_inv: eficiencia de conversión CC → CA [fracción]
    i_bat=350.0,      # corriente máxima de carga y de descarga de baterías por inversor [A] (ficha Deye)
    v_bat=51.2,       # tensión nominal del banco [V]; 350 A × 51,2 V ≈ 17,9 kW por inversor
)

# Batería de litio-ferrofosfato Deye SE-F16 (51,2 V × 314 Ah)
BAT = dict(
    e_unit=16.0768,   # capacidad nominal por batería [kWh] = 51,2 V × 314 Ah / 1000
    eta_c=0.96,       # η_c: eficiencia de carga [fracción]
    eta_d=0.96,       # η_d: eficiencia de descarga [fracción]
    soc_min=0.10,     # SOC mínimo: profundidad de descarga máxima de 90 % (ficha del fabricante)
    p_ch_unit=5.0,    # potencia de carga admisible por batería [kW] (≈ 0,3 C)
    c_dis=0.5,        # tasa de descarga recomendada por el fabricante [C] (0,5 C ≈ 8 kW por batería)
    cycles_eol=6000,  # ciclos completos hasta el fin de vida útil: ≥ 6.000 ciclos a 25 °C con 70 % de capacidad (ficha Deye)
)

# Estrategia de control del generador (histéresis de estado de carga):
# el generador PARTE cuando el SOC baja de soc_start y SE DETIENE al superar soc_stop.
# La banda entre ambos valores evita partidas y paradas repetidas.
CTRL = dict(soc_start=0.15, soc_stop=0.35)   # [fracción de la capacidad E]

# Curvas de consumo de los generadores:  F = a + b · P_gen
#   F     : consumo de combustible [L/h]
#   P_gen : potencia eléctrica entregada [kW]
#   a     : consumo en vacío, es decir, con P_gen = 0 [L/h]
#   b     : consumo adicional por cada kWh eléctrico [L/kWh]
#   p_max : potencia eléctrica máxima en régimen prime [kW]
#   p_ch  : potencia máxima que el generador destina a cargar baterías [kW]
#
# Generador actual (Perkins 1103A-33G, 30 kVA): de la ficha del motor, entre 25 % y 50 % de
# carga el consumo crece 0,2036 L por kWh mecánico, con a = 1,24 L/h. Para pasar a kWh
# eléctricos se divide por la eficiencia del alternador (0,85).
GEN_EXISTENTE = dict(name='30 kVA arrendado (Perkins 1103A-33G)', p_max=22.0,
                     a=1.24, b=0.2036 / 0.85, p_ch=12.0)
# Generador propio de 20 kVA (16 kW prime): curva genérica de grupos de esa potencia,
# con un consumo en vacío de 0,08145 L/h por kW nominal (≈ 1,30 L/h) y 0,246 L/kWh.
GEN_PROPIO = dict(name='20 kVA propio', p_max=16.0,
                  a=0.08145 * 16.0, b=0.246, p_ch=12.0)

# =============================================================================
# 2. DATOS DE ENTRADA
# =============================================================================
def leer_tmy(path):
    """Lee el año meteorológico típico (TMY) descargado de PVGIS.

    El archivo tiene 8.760 filas (una por hora) en hora UTC, construidas por PVGIS a partir
    de datos satelitales de 2005 a 2023. Se usan las columnas:
        G(h)  -> ghi        : irradiancia global horizontal [W/m²]
        Gb(n) -> dni        : irradiancia directa normal [W/m²]
        Gd(h) -> dhi        : irradiancia difusa horizontal [W/m²]
        T2m   -> temp_air   : temperatura del aire a 2 m [°C]
        WS10m -> wind_speed : velocidad del viento a 10 m [m/s]
    Devuelve un DataFrame indexado por hora (UTC).
    """
    lines = open(path, encoding='utf8').read().splitlines()
    # La tabla de datos empieza en la fila cuyo encabezado comienza con 'time(UTC)'
    hi = next(i for i, l in enumerate(lines) if l.startswith('time(UTC)'))
    df = pd.DataFrame([l.split(',') for l in lines[hi + 1:hi + 1 + 8760]], columns=lines[hi].split(','))
    for c in df.columns[1:]:
        df[c] = df[c].astype(float)
    # Se asigna un año de referencia (2023) solo para tener un índice horario continuo
    df.index = pd.date_range('2023-01-01 00:00', periods=8760, freq='h', tz='UTC')
    df = df.rename(columns={'G(h)': 'ghi', 'Gb(n)': 'dni', 'Gd(h)': 'dhi', 'T2m': 'temp_air', 'WS10m': 'wind_speed'})
    df['dni'] = df['dni'].clip(lower=0)   # se eliminan valores negativos espurios
    return df

def consumo_medio(reg, gap_visita_h=2.0, gap_tramo_d=30.0):
    """Consumo medio diario del generador a partir de los despachos de combustible.

    Entradas:
        reg          : tabla de despachos con columnas 'fecha_hora' y 'litros'.
        gap_visita_h : despachos separados por menos de estas horas se agrupan en una misma
                       visita de reabastecimiento (por ejemplo, dos bidones el mismo día) [h].
        gap_tramo_d  : si entre dos visitas pasan más de estos días, se asume que faltan
                       registros y se inicia un nuevo tramo continuo [días].

    Lógica: lo que se carga en una visita repone lo que el generador consumió desde la visita
    anterior. Por eso, en cada tramo continuo, lo cargado en la PRIMERA visita no se cuenta
    (repone un consumo anterior al tramo), y el consumo es:

        consumo [L/día] = Σ litros de las visitas posteriores a la primera
                          / días entre la primera y la última visita

    Salida (diccionario):
        L_dia   : consumo medio global, ponderado por los días de cada tramo [L/día]
        litros  : litros considerados en el cálculo [L]
        dias    : días considerados en el cálculo [días]
        tramos  : detalle por tramo continuo
        mensual : consumo por mes de la visita
        visitas : tabla de visitas de reabastecimiento
    """
    d = reg.sort_values('fecha_hora').reset_index(drop=True)
    # Número de visita: aumenta cada vez que entre dos despachos pasan más de gap_visita_h horas
    d['visita'] = (d.fecha_hora.diff().dt.total_seconds() / 3600 > gap_visita_h).cumsum()
    v = d.groupby('visita').agg(t=('fecha_hora', 'min'), litros=('litros', 'sum')).reset_index(drop=True)
    v['dias'] = v.t.diff().dt.total_seconds() / 86400          # días desde la visita anterior
    # Nuevo tramo si es la primera visita o si hay un vacío de registros mayor a gap_tramo_d
    v['tramo'] = (v.dias.isna() | (v.dias > gap_tramo_d)).cumsum()
    # La primera visita de cada tramo no aporta litros ni días (litros_rep y dias_rep = 0)
    v.loc[v.dias.isna() | (v.dias > gap_tramo_d), ['litros_rep', 'dias_rep']] = 0.0
    m = v.dias_rep.isna()
    v.loc[m, 'litros_rep'] = v.loc[m, 'litros']; v.loc[m, 'dias_rep'] = v.loc[m, 'dias']
    tr = v.groupby('tramo').agg(inicio=('t', 'min'), fin=('t', 'max'), visitas=('t', 'size'),
                                litros=('litros_rep', 'sum'), dias=('dias_rep', 'sum'))
    tr['L_dia'] = tr.litros / tr.dias
    v['mes'] = v.t.dt.month
    mes = v[v.dias_rep > 0].groupby('mes').agg(litros=('litros_rep', 'sum'), dias=('dias_rep', 'sum'))
    mes['L_dia'] = mes.litros / mes.dias
    return dict(L_dia=tr.litros.sum() / tr.dias.sum(), litros=tr.litros.sum(), dias=tr.dias.sum(), tramos=tr, mensual=mes, visitas=v)

# =============================================================================
# 3. DEMANDA ELÉCTRICA A PARTIR DEL COMBUSTIBLE
# =============================================================================
def estimar_demanda(litros_dia, n=20000, seed=1, sd_litros=3.0):
    """Demanda eléctrica media [kWh/día] a partir del consumo de combustible del generador.

    1) Curva del motor Perkins 1103A-33G a 1.500 rpm (ficha del fabricante):
       2,65 L/h al 25 % y 4,06 L/h al 50 % de su potencia de 27,7 kW mecánicos.
       Con esos dos puntos se ajusta una recta, que se extrapola bajo el 25 % de carga:

           F = a + s · Pm          F  : consumo [L/h]
                                   Pm : potencia mecánica del motor [kW]
                                   s  : pendiente [L/kWh mecánico]
                                   a  : consumo en vacío [L/h]

    2) Se despeja la potencia y se pasa a potencia eléctrica con la eficiencia del alternador:

           Pm = (F − a) / s ;   Pe = η_alt · Pm ;   E_día = 24 · Pe

    3) Incertidumbre (simulación de Monte Carlo con n casos):
       - consumo medio diario: distribución normal (media litros_dia, desviación sd_litros)
       - consumo en vacío a: uniforme ±15 % (por la extrapolación bajo 25 % de carga)
       - eficiencia del alternador a baja carga η_alt: uniforme entre 0,80 y 0,90

    Entradas: litros_dia [L/día]; n: número de casos; seed: semilla aleatoria (reproducible);
              sd_litros: desviación estándar del consumo diario [L/día].
    Salida: demanda central (valores medios) y percentiles P10, P50 y P90 [kWh/día],
            más los coeficientes a0 [L/h] y s [L/kWh] de la recta.
    """
    rng = np.random.default_rng(seed)
    s = (4.06 - 2.65) / (0.25 * 27.7)                   # pendiente: ΔF / ΔPm [L/kWh]
    a0 = 2.65 - 0.25 * 27.7 * s                         # consumo en vacío [L/h]
    F = rng.normal(litros_dia, sd_litros, n) / 24.0     # consumo horario medio de cada caso [L/h]
    a = a0 * rng.uniform(0.85, 1.15, n)                 # consumo en vacío de cada caso [L/h]
    eta = rng.uniform(0.80, 0.90, n)                    # eficiencia del alternador de cada caso [-]
    kwh = np.clip((F - a) / s, 0, None) * eta * 24.0    # demanda diaria de cada caso [kWh/día]
    central = (litros_dia / 24.0 - a0) / s * 0.85 * 24.0  # caso con valores medios [kWh/día]
    return dict(central=central, p10=np.percentile(kwh, 10), p50=np.percentile(kwh, 50),
                p90=np.percentile(kwh, 90), a0=a0, s=s)

# =============================================================================
# 4. MODELO FOTOVOLTAICO
# =============================================================================
class Sitio:
    """Prepara el recurso solar del sitio y calcula la generación de los paneles.

    Al crearse calcula, para cada una de las 8.760 horas:
        sp         : posición del sol (ángulo cenital aparente y azimut) [°]
        dni_extra  : irradiancia extraterrestre, fuera de la atmósfera [W/m²]
        am         : masa de aire relativa (camino de la luz a través de la atmósfera) [-]
        hora_local : hora del día en hora local (0 a 23), para ubicar la demanda
    """
    def __init__(self, tmy):
        self.df = tmy
        idx = tmy.index
        loc = pvlib.location.Location(LAT, LON, altitude=ALT)
        # PVGIS informa cada hora en el minuto 0, pero el valor representa el centro de la hora;
        # por eso la posición del sol se calcula 30 minutos después.
        sp = loc.get_solarposition(idx + pd.Timedelta(minutes=30))
        sp.index = idx
        self.sp = sp
        self.dni_extra = pvlib.irradiance.get_extra_radiation(idx)
        self.am = pvlib.atmosphere.get_relative_airmass(sp['apparent_zenith'])
        self.hora_local = (idx + pd.Timedelta(hours=UTC_OFFSET_H)).hour.values
        self._cache = {}   # guarda resultados ya calculados para no repetirlos

    def pv_dc(self, kwp, tilt=PV['tilt']):
        """Potencia continua horaria del campo FV [kW] y radiación sobre el plano [kW/m²].

        Paso 1 – Radiación sobre el plano de los paneles (G_POA), modelo de Perez:
            G_POA = componente directa + componente difusa (cielo) + componente reflejada (suelo)
            La difusa se calcula con el modelo de Perez, que considera que el cielo cerca del sol
            y del horizonte es más brillante que el resto.

        Paso 2 – Temperatura de celda (T_c), modelo SAPM de Sandia, para paneles vidrio-vidrio
            en estructura abierta: depende de G_POA, de la temperatura del aire y del viento.

        Paso 3 – Potencia DC (modelo PVWatts) y pérdidas del sistema:
            P_DC = P_STC · (G_POA / 1000) · [1 + γ · (T_c − 25)] · (1 − L_p)
              P_STC : potencia nominal del campo (kwp) [kWp]
              1000  : irradiancia de las condiciones estándar de ensayo [W/m²]
              γ     : coeficiente de temperatura [1/°C] (negativo: más calor, menos potencia)
              L_p   : pérdidas del sistema [fracción]

        Entradas: kwp [kWp]; tilt: inclinación [°].
        Salida: (P_DC por hora [kW], G_POA por hora [kW/m²]).
        """
        key = (round(kwp, 3), tilt)
        if key in self._cache:
            return self._cache[key]
        d = self.df
        # Paso 1: radiación sobre el plano inclinado [W/m²]
        poa = pvlib.irradiance.get_total_irradiance(tilt, PV['azimuth'], self.sp['apparent_zenith'], self.sp['azimuth'],
                                                    d['dni'], d['ghi'], d['dhi'], dni_extra=self.dni_extra,
                                                    airmass=self.am, model='perez', albedo=PV['albedo'])
        g = poa['poa_global'].fillna(0).clip(lower=0)
        # Paso 2: temperatura de celda [°C]
        tp = pvlib.temperature.TEMPERATURE_MODEL_PARAMETERS['sapm']['open_rack_glass_glass']
        tc = pvlib.temperature.sapm_cell(g, d['temp_air'], d['wind_speed'], **tp)
        # Paso 3: potencia DC [kW] (pvwatts_dc trabaja en W, por eso × 1000 y / 1000)
        p = pvlib.pvsystem.pvwatts_dc(g, tc, kwp * 1000, PV['gamma']) / 1000 * (1 - PV['losses'])
        out = (p.clip(lower=0).values, g.values / 1000)
        self._cache[key] = out
        return out

# =============================================================================
# 5. PERFIL HORARIO DE LA DEMANDA
# =============================================================================
def perfil_base():
    """Perfil horario [kW] de las cargas del inventario del estudio previo (≈ 69,5 kWh/día).

    Cada carga se agrega con su potencia [W] en las horas del día en que se usa.
    El resultado es un vector de 24 valores (hora local 0 a 23) en kW.
    """
    prof = np.zeros(24)
    def add(w, hs):
        """Suma una carga de w watts en las horas hs (se convierte a kW)."""
        for h in hs:
            prof[h % 24] += w / 1000
    noche = list(range(18, 24)) + list(range(0, 8))     # de 18:00 a 08:00
    add(800, noche); add(100, noche)                     # iluminación exterior e interior
    add(900, [8]); add(900, [13]); add(800, [13])        # hervidor y microondas
    add(300, range(24))                                  # frigobar, todo el día
    add(660 + 480 + 20, range(8, 16))                    # equipo de música, notebooks, cargadores
    add(2200, [9, 10, 14, 15]); add(500, [10]); add(1200, [15, 16, 17])   # compresor, esmeril, hidrolavadora
    add(8 + 16 + 5 + 10 + 1000, range(24))               # cámaras, DVR, disco, teléfono y otros consumos
    return prof

def serie_demanda(sitio, kwh_dia):
    """Demanda horaria del año completo [kW], 8.760 valores.

    Al perfil del inventario se suma una carga constante que representa las cargas no
    inventariadas (por ejemplo, el soplador de la planta de tratamiento), hasta completar la
    demanda diaria del escenario:

        extra [kW] = (kwh_dia − energía diaria del inventario) / 24

    Entradas: sitio (para conocer la hora local de cada hora del año); kwh_dia [kWh/día].
    """
    p = perfil_base()
    extra = max(0.0, (kwh_dia - p.sum()) / 24.0)
    return p[sitio.hora_local] + extra

# =============================================================================
# 6. DESPACHO HORARIO (BALANCE DE ENERGÍA)
# =============================================================================
def simular(sitio, kwp, n_bat, kwh_dia, gen=GEN_EXISTENTE, n_inv=1, ctrl=CTRL, detalle=False, cap_frac=1.0, soc_ini=0.6):
    """Simula las 8.760 horas del año y entrega el desempeño anual del sistema.

    Entradas:
        sitio   : objeto Sitio con el recurso solar.
        kwp     : potencia del campo FV [kWp] (por ejemplo, 48 paneles × 0,61 kWp = 29,28 kWp).
        n_bat   : número de baterías.
        kwh_dia : demanda diaria del escenario [kWh/día].
        gen     : generador de respaldo (GEN_EXISTENTE o GEN_PROPIO).
        n_inv   : número de inversores (uno por módulo).
        ctrl    : umbrales de partida y parada del generador.
        detalle : si es True, agrega el balance por mes.
        cap_frac: capacidad efectiva de las baterías como fracción de la nominal (1,0 = caso base).
                  Solo reduce la energía almacenable; los límites de potencia de carga y descarga
                  se mantienen, porque los fija el sistema de gestión de la batería (sensibilidad 6.6.4).
        soc_ini : estado de carga inicial [fracción]; el caso base usa 0,6 y el generador parte apagado.

    Orden de despacho en cada hora t:
      1) Los paneles abastecen la demanda:   E_FV→L = mín(L_t, η_inv · P_DC,t, P_inv)
      2) El excedente de los paneles carga las baterías, con dos límites: la potencia de carga
         admisible y el espacio libre en el banco. Lo que no cabe se vierte (se pierde).
      3) Si el SOC es menor o igual a SOC_start y falta energía, el generador PARTE. Mientras
         está encendido abastece la demanda remanente y usa su potencia sobrante para cargar
         las baterías (hasta p_ch). Se APAGA cuando el SOC alcanza SOC_stop.
      4) Las baterías cubren la demanda que aún falta, sin bajar de SOC_min.
      5) Si todavía falta energía, el generador opera como respaldo forzado.

    Restricciones:  SOC_min · E ≤ SOC ≤ E;  P_gen ≤ p_max;
                    P_carga    ≤ mín(n_bat · p_ch_unit, n_inv · 350 A · 51,2 V);
                    P_descarga ≤ mín(n_bat · 0,5 C · E_unit, n_inv · 350 A · 51,2 V);
                    salida de los inversores (FV + baterías) ≤ n_inv · P_inv.
    Combustible:   F_t = a + b · P_gen,t  si el generador opera en la hora t; si no, 0.

    Variables internas del ciclo horario:
        load         demanda de la hora [kW]
        pv_to_load   energía FV entregada a la carga (ya en CA) [kWh]
        rest         demanda que falta por cubrir [kWh]
        sur          excedente FV en CC disponible para cargar [kWh]
        ch           energía que entra a las baterías desde los paneles [kWh]
        gl, gc       energía del generador a la carga (gl) y a las baterías (gc) [kWh]
        g            energía total del generador en la hora [kWh]
        on           True si el generador está encendido por la histéresis
        starts       número de partidas del generador en el año

    Salida (diccionario, valores anuales):
        pv            generación FV disponible [kWh]
        load          demanda [kWh]
        gen_kwh       energía entregada por el generador [kWh]
        fuel          consumo de combustible [L]
        gen_h         horas de operación del generador [h]
        starts        partidas del generador [-]
        curt          energía FV vertida, no aprovechada [kWh]
        unmet         energía no servida [kWh] (debe ser 0)
        bat_throughput energía descargada de las baterías [kWh]
        solar_frac    fracción de la demanda que no aporta el generador [-]
        ciclos_anio   ciclos equivalentes completos de las baterías por año [-]
        forced_h      horas con respaldo forzado (SOC en el mínimo antes de la partida por histéresis) [h]
        soc_ini, soc_fin       estado de carga al inicio y al final del año [fracción] (el final no se impone)
        gen_on_ini, gen_on_fin estado del generador al inicio y al final del año (False = apagado)
    """
    pvdc, poa = sitio.pv_dc(kwp)          # generación FV horaria [kW]
    L = serie_demanda(sitio, kwh_dia)     # demanda horaria [kW]
    E = n_bat * BAT['e_unit'] * cap_frac  # capacidad efectiva del banco [kWh]
    p_dc_inv = n_inv * INV['i_bat'] * INV['v_bat'] / 1000          # límite de corriente CC del inversor [kW]
    pch = min(n_bat * BAT['p_ch_unit'], p_dc_inv)                 # potencia máxima de carga del banco [kW]
    pdis = min(n_bat * BAT['c_dis'] * BAT['e_unit'], p_dc_inv)    # potencia máxima de descarga del banco [kW]
    pinv = n_inv * INV['p_ac']            # potencia máxima de salida de los inversores [kW]
    soc = soc_ini * E                     # condición inicial: SOC de 60 % y generador apagado [kWh]
    on = False; starts = 0; forced = 0     # forced: horas con respaldo forzado del generador
    # Vectores para guardar el resultado de cada hora
    o = {k: np.zeros(8760) for k in ('gen', 'fuel', 'curt', 'unmet', 'soc', 'dis', 'pvuse', 'on')}
    for t in range(8760):
        load = L[t]
        # 1) Paneles → carga (limitado por la demanda, la generación y el inversor)
        pv_to_load = min(load, pvdc[t] * INV['eta'], pinv)
        rest = load - pv_to_load
        # 2) Excedente FV → baterías; lo que no cabe se vierte
        sur = pvdc[t] - pv_to_load / INV['eta']
        ch = min(sur, pch, (E - soc) / BAT['eta_c']) if E > 0 else 0.0
        soc += ch * BAT['eta_c']
        o['curt'][t] = sur - ch
        # 3) Partida del generador por bajo estado de carga (histéresis)
        if E > 0 and not on and soc <= ctrl['soc_start'] * E + 1e-9 and rest > 0:
            on = True; starts += 1
        g = 0.0
        if on:
            gl = min(rest, gen['p_max']); rest -= gl                                     # generador → carga
            gc = min(gen['p_max'] - gl, gen['p_ch'], max(0.0, pch - ch), (E - soc) / BAT['eta_c'])  # generador → baterías
            soc += gc * BAT['eta_c']; g = gl + gc
            if soc >= ctrl['soc_stop'] * E - 1e-9:      # parada al alcanzar SOC_stop
                on = False
        # 4) Baterías → carga, sin bajar de SOC_min (pierde en la descarga y en el inversor).
        #    La descarga queda limitada por la potencia de descarga del banco y por la capacidad
        #    del inversor que no ocupan los paneles.
        if rest > 0 and E > 0:
            avail = (soc - BAT['soc_min'] * E) * BAT['eta_d'] * INV['eta']   # energía entregable [kWh]
            d = min(rest, max(0.0, avail), pdis * BAT['eta_d'] * INV['eta'], max(0.0, pinv - pv_to_load))
            soc -= d / (BAT['eta_d'] * INV['eta']); rest -= d
            o['dis'][t] = d / (BAT['eta_d'] * INV['eta'])
        # 5) Respaldo forzado del generador si aún falta energía
        if rest > 1e-9:
            if not on and g == 0:
                starts += 1
            g2 = min(rest, gen['p_max'] - g); g += g2; rest -= g2
            forced += 1
            if E == 0:
                on = False
        # Registro de la hora
        o['unmet'][t] = rest
        o['gen'][t] = g
        o['on'][t] = 1.0 if g > 0 else 0.0
        o['fuel'][t] = gen['a'] + gen['b'] * g if g > 0 else 0.0     # F = a + b·P_gen
        o['soc'][t] = soc / E if E > 0 else 0
        o['pvuse'][t] = pv_to_load
    # Resultados anuales
    r = dict(kwp=kwp, n_bat=n_bat, kwh_dia=kwh_dia, gen=gen['name'],
             pv=float(pvdc.sum()), load=float(L.sum()), gen_kwh=float(o['gen'].sum()),
             fuel=float(o['fuel'].sum()), gen_h=float(o['on'].sum()), starts=starts,
             curt=float(o['curt'].sum()), unmet=float(o['unmet'].sum()),
             bat_throughput=float(o['dis'].sum()))
    # Fracción solar = 1 − energía del generador / demanda
    r['solar_frac'] = 1 - r['gen_kwh'] / r['load']
    r['forced_h'] = forced                # horas en que el SOC llegó al mínimo y operó el respaldo forzado
    # Condiciones inicial y final del año simulado (la final no se impone)
    r['soc_ini'] = soc_ini; r['soc_fin'] = soc / E if E > 0 else 0.0
    r['gen_on_ini'] = False; r['gen_on_fin'] = bool(on)
    # Ciclos equivalentes = energía descargada / capacidad útil del banco (E · 90 %)
    r['ciclos_anio'] = r['bat_throughput'] / (E * (1 - BAT['soc_min'])) if E > 0 else 0
    if detalle:
        idx = sitio.df.index
        m = pd.DataFrame({'pv': pvdc, 'load': L, 'gen': o['gen'], 'fuel': o['fuel'], 'on': o['on'], 'curt': o['curt']}, index=idx)
        r['mensual'] = m.groupby(m.index.month).sum().round(1)
    return r

# =============================================================================
# 7. EVALUACIÓN ECONÓMICA (USD, MONEDA CONSTANTE)
# =============================================================================
# Precios en CLP netos de IVA (la compañía recupera el IVA), noviembre-diciembre de 2026.
# Las fuentes de cada precio están en el Anexo C de la memoria.
PRECIOS = dict(
    diesel=1198.43,        # diésel puesto en faena [CLP/L]
    arriendo_h=2500.0,     # arriendo del generador actual [CLP por hora de operación]
    inversor=3186471,      # inversor híbrido Deye 20 kW [CLP/unidad]
    panel=132773,          # panel Trina 610 W comprado por unidad [CLP/unidad]
    pallet36=4778740,      # pallet de 36 paneles Trina 610 W [CLP/pallet]
    bateria=2200000,       # batería Deye SE-F16 de 16,08 kWh [CLP/unidad]
    mesa=105042,           # estructura de montaje para 6 paneles [CLP/mesa]
    cable_rollo=104958,    # cable solar 6 mm², rollo de 100 m [CLP/rollo]
    mc4=1849,              # par de conectores MC4 [CLP/par]
    protecciones=1500000,  # tablero de protecciones CC y CA [CLP]
    tierra=400000,         # puesta a tierra [CLP]
    flete=460120,          # transporte de equipos a la faena [CLP]
    hh_instal=24000,       # costo de una hora-hombre de instalación interna [CLP/HH]
    gen_propio=6859607,    # generador propio de 20 kVA (GeoPower GP-22 FD) [CLP]
    gen_instal=600000,     # instalación del generador propio [CLP]
    om_fv=1300000,         # operación y mantención del sistema FV y baterías [CLP/año]
    om_gen_propio=1742813, # mantención anual del generador propio [CLP/año]
)

def capex_modulo(n_pan=48, n_bat=6, n_rollos=4, horas=120, contingencia=0.10):
    """Inversión de un módulo híbrido [CLP], sin el generador.

        Inversión = (inversor + paneles + baterías + estructuras + cables + conectores
                     + protecciones + puesta a tierra + flete + mano de obra) · (1 + contingencia)

    Entradas:
        n_pan        : número de paneles (si son 36 o más se compra un pallet y el resto por unidad)
        n_bat        : número de baterías
        n_rollos     : rollos de cable solar de 100 m
        horas        : horas-hombre de instalación por administración directa [HH]
        contingencia : fracción para imprevistos [-]
    """
    p = PRECIOS
    pan = p['pallet36'] + (n_pan - 36) * p['panel'] if n_pan >= 36 else n_pan * p['panel']   # paneles [CLP]
    mesas = int(np.ceil(n_pan / 6))                                                          # estructuras de 6 paneles
    sub = (p['inversor'] + pan + n_bat * p['bateria'] + mesas * p['mesa'] + n_rollos * p['cable_rollo'] +
           10 * p['mc4'] + p['protecciones'] + p['tierra'] + p['flete'] + horas * p['hh_instal'])
    return sub * (1 + contingencia)

def vac(flujos, r):
    """Valor Actual de Costos [USD].

        VAC = Σ_{t=0..H}  C_t / (1 + r)^t

    flujos : lista de costos por año, desde el año 0 (inversión) hasta el año H [USD];
             el valor residual ya viene restado en el último año.
    r      : tasa de descuento real anual (por ejemplo, 0,12) [fracción].
    """
    return sum(c / (1 + r) ** t for t, c in enumerate(flujos))

def flujos_alternativa(alt, sim=None, n_pan=48, n_bat=6, H=20, diesel=None, arriendo=None,
                       capex_factor=1.0, bat_precio=None, rep_inv=10, vida_bat_max=15):
    """Flujos de costos anuales de una alternativa [USD], positivos = costo.

    Alternativas:
        'P1' : situación actual, generador arrendado operando las 24 horas.
        'P2' : módulo híbrido con el generador arrendado como respaldo (solo como referencia).
        'P3' : módulo híbrido con generador propio de 20 kVA (alternativa recomendada).

    Entradas:
        sim          : resultado de simular() (combustible y horas del generador); para P1
                       basta un diccionario con 'fuel' (litros anuales).
        n_pan, n_bat : configuración del módulo.
        H            : horizonte de evaluación [años].
        diesel       : precio del diésel [CLP/L] (para sensibilidad; por defecto PRECIOS).
        arriendo     : tarifa de arriendo [CLP/h] (para sensibilidad).
        capex_factor : multiplicador de la inversión del módulo (por ejemplo, 1,3 = +30 %).
        bat_precio   : precio de cada batería [CLP] (para sensibilidad).
        rep_inv      : año de la primera reposición del inversor (vida útil de 10 años; si
                       vuelve a cumplir su vida antes del año H, se repone otra vez).
        vida_bat_max : vida máxima de las baterías por envejecimiento calendario [años].

    Composición de los flujos:
        Año 0      : inversión del módulo (+ generador propio y su instalación en P3).
        Años 1 a H : combustible + O&M FV + (arriendo por hora en P2 | mantención del generador en P3).
        Reposiciones: inversor en el año rep_inv y luego cada 10 años; baterías cada vida_bat años, con
                      vida_bat = mín(vida_bat_max, ciclos de fin de vida / ciclos por año).
        Año H      : se resta el valor residual lineal de los equipos con vida restante:
                      valor residual = precio × (años de vida restantes / vida útil).
                      Paneles y estructura: vida de 25 años. El generador propio no tiene
                      valor residual.

    Salida: (lista de flujos por año [USD], diccionario con la vida de las baterías y los
             años de reposición).
    """
    p = PRECIOS
    dp = p['diesel'] if diesel is None else diesel              # precio del diésel [CLP/L]
    ar = p['arriendo_h'] if arriendo is None else arriendo      # tarifa de arriendo [CLP/h]
    bp = p['bateria'] if bat_precio is None else bat_precio     # precio de cada batería [CLP]
    usd = lambda x: x / FX                                      # conversión CLP → USD
    if alt == 'P1':
        # Costo anual = combustible + arriendo de las 8.760 horas del año; sin inversión
        anual = usd(sim['fuel'] * dp + 8760 * ar)
        return [0.0] + [anual] * H, {}
    # Inversión del módulo; si cambia el precio de las baterías se ajusta (con contingencia de 10 %)
    capex = capex_modulo(n_pan, n_bat) * capex_factor + n_bat * (bp - p['bateria']) * 1.1
    f = [usd(capex)] + [0.0] * H
    # Costos anuales de operación
    for t in range(1, H + 1):
        c = sim['fuel'] * dp + p['om_fv']          # combustible + O&M del sistema FV
        if alt == 'P2':
            c += sim['gen_h'] * ar                 # arriendo solo por las horas de uso
        else:
            c += p['om_gen_propio']                # mantención del generador propio
        f[t] = usd(c)
    if alt == 'P3':
        f[0] += usd(p['gen_propio'] + p['gen_instal'])   # compra e instalación del generador
    # Reposiciones
    vida_bat = min(vida_bat_max, int(BAT['cycles_eol'] / max(sim['ciclos_anio'], 1e-6)))   # vida de las baterías [años]
    t_inv = rep_inv
    reps_inv = []
    while t_inv <= H - 1:                          # reposición del inversor en rep_inv y cada 10 años
        f[t_inv] += usd(p['inversor']); reps_inv.append(t_inv); t_inv += 10
    t = vida_bat
    reps = []
    while t <= H - 1:                              # reposición de todas las baterías cada vida_bat años
        f[t] += usd(n_bat * bp); reps.append(t); t += vida_bat
    # Valor residual lineal al año H
    ult = reps[-1] if reps else 0                  # año de la última compra de baterías
    res_bat = usd(n_bat * bp) * max(0, (ult + vida_bat - H)) / vida_bat                         # baterías
    ult_inv = reps_inv[-1] if reps_inv else 0      # año de la última compra del inversor
    res_inv = usd(p['inversor']) * max(0, (ult_inv + 10 - H)) / 10                              # inversor (vida 10 años)
    pan = p['pallet36'] + (n_pan - 36) * p['panel'] if n_pan >= 36 else n_pan * p['panel']
    res_pv = usd(pan + int(np.ceil(n_pan / 6)) * p['mesa']) * (25 - H) / 25                     # paneles y estructura (vida 25 años)
    # El generador propio no conserva valor residual al final del horizonte
    f[H] -= (res_bat + res_inv + res_pv)
    return f, dict(vida_bat=vida_bat, reposiciones_bat=reps)

def sensibilidad_capacidad(sitio, kwp=29.28, n_bat=5, kwh_dia=92, capacidades=(1.0, 0.8, 0.7), gen=None):
    """Sensibilidad operacional a la capacidad remanente de las baterías (memoria, sección 6.6.4).

    Mantiene la demanda, el número de baterías y la estrategia de control, y reduce solo la energía
    almacenable (cap_frac). Entrega, para cada capacidad, el diésel [L/año], las horas de generador,
    la fracción solar, la energía no servida y el SOC final. Son escenarios sin un año asignado:
    no modifican el caso base ni la evaluación económica.
    """
    g = GEN_PROPIO if gen is None else gen
    filas = []
    for c in capacidades:
        r = simular(sitio, kwp, n_bat, kwh_dia, gen=g, cap_frac=c)
        filas.append(dict(capacidad=c, diesel_L=r['fuel'], horas_gen=r['gen_h'], fraccion_solar=r['solar_frac'],
                          no_servida_kWh=r['unmet'], respaldo_forzado_h=r['forced_h'], ciclos_anio=r['ciclos_anio'],
                          soc_fin=r['soc_fin']))
    return pd.DataFrame(filas)

def umbral_bateria(r, sim=None, H=20, vida_bat=15, p_recarga=12.0, gen=None):
    """Diésel y horas de generador al año que debe evitar una batería adicional para justificarse.

    Costo de la batería en valor presente: compra con contingencia en el año 0, reposición en el
    año vida_bat (sin contingencia) y valor residual lineal en el año H. Se anualiza con el factor
    de recuperación de capital, CAE = VP · r / (1 − (1 + r)^−H), y se divide por el precio del diésel
    [USD/L] para obtener el umbral en litros. Para expresarlo en horas se usa el consumo medio del
    generador en la simulación sim (litros / horas); sin sim, el consumo con la carga p_recarga [kW].
    """
    g = GEN_PROPIO if gen is None else gen
    p = PRECIOS
    b0 = p['bateria'] * 1.1 / FX; brep = p['bateria'] / FX
    vp = b0
    t = vida_bat
    while t <= H - 1:
        vp += brep / (1 + r) ** t; ult = t; t += vida_bat
    vp -= brep * max(0, ult + vida_bat - H) / vida_bat / (1 + r) ** H
    cae = vp * r / (1 - (1 + r) ** -H)
    litro = p['diesel'] / FX
    lph = sim['fuel'] / sim['gen_h'] if sim is not None and sim['gen_h'] > 0 else g['a'] + g['b'] * p_recarga
    return dict(vp_usd=vp, cae_usd=cae, usd_litro=litro, umbral_L=cae / litro, L_por_hora=lph,
                hora_gen_usd=lph * litro, umbral_h=cae / litro / lph)

def separacion_filas(largo=2.382, incl=30.0, lat=None, hora_solar=10.0, decl=23.44):
    """Paso entre filas de paneles para que no se sombreen a la hora_solar del solsticio de invierno [m].

    d = L·cos β + L·sin β / tan α_p, con α_p el ángulo de perfil del sol (altura solar proyectada en
    el plano perpendicular a las filas, orientadas al norte). Se mide entre bordes equivalentes.
    """
    lat = np.radians(LAT if lat is None else lat); dec = np.radians(decl); h = np.radians(15 * (hora_solar - 12))
    alt = np.arcsin(np.sin(lat) * np.sin(dec) + np.cos(lat) * np.cos(dec) * np.cos(h))
    este = -np.cos(dec) * np.sin(h); norte = np.sin(dec) * np.cos(lat) - np.cos(dec) * np.cos(h) * np.sin(lat)
    ap = np.arctan(np.tan(alt) * np.hypot(este, norte) / norte)
    b = np.radians(incl)
    return dict(angulo_perfil=np.degrees(ap), paso_m=largo * np.cos(b) + largo * np.sin(b) / np.tan(ap))

def vac_degradacion(sitio, kwp, n_bat, kwh_dia, r, deg=0.004, H=20, n_pan=48, gen=None, pasos=9):
    """VAC de P3 con degradación gradual de los paneles [USD].

    La generación del año t es (1 − deg)^t veces la inicial. El consumo de diésel de cada año se
    interpola entre simulaciones con la generación reducida, y el mayor gasto en diésel respecto
    del caso sin degradación se suma al VAC base, descontado año a año.
    """
    g = GEN_PROPIO if gen is None else gen
    base = simular(sitio, kwp, n_bat, kwh_dia, gen=g)
    v0 = vac(flujos_alternativa('P3', base, n_pan=n_pan, n_bat=n_bat)[0], r)
    fmin = (1 - deg) ** H
    xs = np.linspace(fmin, 1.0, pasos)
    ys = [simular(sitio, kwp * x, n_bat, kwh_dia, gen=g)['fuel'] for x in xs]
    extra = sum((np.interp((1 - deg) ** t, xs, ys) - base['fuel']) * PRECIOS['diesel'] / FX / (1 + r) ** t
                for t in range(1, H + 1))
    return v0 + extra
