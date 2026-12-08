"""
Modelo de simulación horaria y evaluación económica del módulo híbrido FV-diésel
para faena Tugal (Compañía Minera San Gerónimo).

Memoria de título – Ingeniería Civil Industrial, Universidad Central de Chile.
Autor: Mario Nicolás Álvarez Ávalos (2026).

Estructura:
  1. Datos de entrada (TMY PVGIS, registros de combustible).
  2. Estimación de la demanda a partir del consumo de combustible (con incertidumbre).
  3. Modelo fotovoltaico (pvlib: Perez + SAPM + PVWatts).
  4. Perfil horario de demanda.
  5. Despacho horario (balance de energía, baterías, generador con histéresis de SOC).
  6. Evaluación económica (VAC, reposiciones, valor residual).
Todas las energías en kWh, potencias en kW, paso de tiempo de 1 hora.
"""
import numpy as np
import pandas as pd
import pvlib

# ----------------------------------------------------------------------------
# 1. Parámetros generales
# ----------------------------------------------------------------------------
LAT, LON, ALT = -29.770, -70.920, 1370.0
UTC_OFFSET_H = -4            # hora local estándar de Chile continental
FX = 1013.7                  # CLP/USD (dólar observado 19-11-2026)

PV = dict(tilt=30.0, azimuth=0.0,       # 0° = norte (hemisferio sur)
          gamma=-0.0029,                # coef. de temperatura de potencia [1/°C]
          losses=0.10,                  # polvo, cableado, desajuste, disponibilidad
          albedo=0.25)
INV = dict(p_ac=20.0, eta=0.97)         # inversor Deye SUN-20K-SG05LP3
BAT = dict(e_unit=16.0768,              # kWh por batería (51,2 V × 314 Ah)
           eta_c=0.96, eta_d=0.96,      # eficiencias de carga y descarga
           soc_min=0.10,                # DoD máx. 90 % (ficha Deye SE-F16)
           p_ch_unit=5.0,               # kW de carga admisible por batería (≈ 0,3 C)
           cycles_eol=6000)             # ciclos a 70 % EOL (ficha Deye SE-F16)
CTRL = dict(soc_start=0.15, soc_stop=0.35)   # histéresis de partida/parada del generador

# Curvas de combustible F = a + b·P  [L/h], P en kW eléctricos
GEN_EXISTENTE = dict(name='30 kVA arrendado (Perkins 1103A-33G)', p_max=22.0,
                     a=1.24, b=0.2036 / 0.85, p_ch=12.0)
GEN_PROPIO = dict(name='20 kVA propio', p_max=16.0,
                  a=0.08145 * 16.0, b=0.246, p_ch=12.0)

# ----------------------------------------------------------------------------
# 2. Datos de entrada
# ----------------------------------------------------------------------------
def leer_tmy(path):
    """Lee el CSV de año meteorológico típico de PVGIS (8760 filas, hora UTC)."""
    lines = open(path, encoding='utf8').read().splitlines()
    hi = next(i for i, l in enumerate(lines) if l.startswith('time(UTC)'))
    df = pd.DataFrame([l.split(',') for l in lines[hi + 1:hi + 1 + 8760]], columns=lines[hi].split(','))
    for c in df.columns[1:]:
        df[c] = df[c].astype(float)
    df.index = pd.date_range('2023-01-01 00:00', periods=8760, freq='h', tz='UTC')
    df = df.rename(columns={'G(h)': 'ghi', 'Gb(n)': 'dni', 'Gd(h)': 'dhi', 'T2m': 'temp_air', 'WS10m': 'wind_speed'})
    df['dni'] = df['dni'].clip(lower=0)
    return df

def consumo_medio(reg, gap_visita_h=2.0, gap_tramo_d=30.0):
    """Consumo medio diario del generador a partir de los despachos de combustible.

    Los despachos se agrupan en visitas de reabastecimiento (despachos separados por menos de
    gap_visita_h horas). Los litros de cada visita reponen lo consumido desde la visita anterior,
    por lo que, en cada tramo continuo de registros (sin vacíos mayores a gap_tramo_d días):
        consumo = Σ litros de las visitas posteriores a la primera / días entre la primera y la última visita.
    Devuelve el consumo medio global (L/día), el detalle por tramo y por mes de la visita.
    """
    d = reg.sort_values('fecha_hora').reset_index(drop=True)
    d['visita'] = (d.fecha_hora.diff().dt.total_seconds() / 3600 > gap_visita_h).cumsum()
    v = d.groupby('visita').agg(t=('fecha_hora', 'min'), litros=('litros', 'sum')).reset_index(drop=True)
    v['dias'] = v.t.diff().dt.total_seconds() / 86400
    v['tramo'] = (v.dias.isna() | (v.dias > gap_tramo_d)).cumsum()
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

def estimar_demanda(litros_dia, n=20000, seed=1, sd_litros=3.0):
    """Demanda eléctrica media (kWh/día) a partir del consumo del generador.

    Curva del motor Perkins 1103A-33G a 1.500 rpm (ficha del fabricante):
    2,65 L/h al 25 % y 4,06 L/h al 50 % de 27,7 kWm. Se extrapola linealmente
    bajo 25 %:  F = a + s·Pm  ->  Pm = (F - a)/s ;  Pe = η_alt · Pm.
    Incertidumbre (Monte Carlo):
      - consumo medio diario: normal(litros_dia, sd_litros)
      - ordenada en el origen a: uniforme ±15 % (extrapolación bajo 25 % de carga)
      - eficiencia del alternador a baja carga η_alt: uniforme 0,80–0,90
    """
    rng = np.random.default_rng(seed)
    s = (4.06 - 2.65) / (0.25 * 27.7)
    a0 = 2.65 - 0.25 * 27.7 * s
    F = rng.normal(litros_dia, sd_litros, n) / 24.0
    a = a0 * rng.uniform(0.85, 1.15, n)
    eta = rng.uniform(0.80, 0.90, n)
    kwh = np.clip((F - a) / s, 0, None) * eta * 24.0
    central = (litros_dia / 24.0 - a0) / s * 0.85 * 24.0
    return dict(central=central, p10=np.percentile(kwh, 10), p50=np.percentile(kwh, 50),
                p90=np.percentile(kwh, 90), a0=a0, s=s)

# ----------------------------------------------------------------------------
# 3. Modelo fotovoltaico
# ----------------------------------------------------------------------------
class Sitio:
    def __init__(self, tmy):
        self.df = tmy
        idx = tmy.index
        loc = pvlib.location.Location(LAT, LON, altitude=ALT)
        sp = loc.get_solarposition(idx + pd.Timedelta(minutes=30))   # desfase de 0,5 h de PVGIS
        sp.index = idx
        self.sp = sp
        self.dni_extra = pvlib.irradiance.get_extra_radiation(idx)
        self.am = pvlib.atmosphere.get_relative_airmass(sp['apparent_zenith'])
        self.hora_local = (idx + pd.Timedelta(hours=UTC_OFFSET_H)).hour.values
        self._cache = {}

    def pv_dc(self, kwp, tilt=PV['tilt']):
        """Potencia DC horaria [kW]:  P = Pstc·(Gpoa/1000)·(1+γ(Tc-25))·(1-L)."""
        key = (round(kwp, 3), tilt)
        if key in self._cache:
            return self._cache[key]
        d = self.df
        poa = pvlib.irradiance.get_total_irradiance(tilt, PV['azimuth'], self.sp['apparent_zenith'], self.sp['azimuth'],
                                                    d['dni'], d['ghi'], d['dhi'], dni_extra=self.dni_extra,
                                                    airmass=self.am, model='perez', albedo=PV['albedo'])
        g = poa['poa_global'].fillna(0).clip(lower=0)
        tp = pvlib.temperature.TEMPERATURE_MODEL_PARAMETERS['sapm']['open_rack_glass_glass']
        tc = pvlib.temperature.sapm_cell(g, d['temp_air'], d['wind_speed'], **tp)
        p = pvlib.pvsystem.pvwatts_dc(g, tc, kwp * 1000, PV['gamma']) / 1000 * (1 - PV['losses'])
        out = (p.clip(lower=0).values, g.values / 1000)
        self._cache[key] = out
        return out

# ----------------------------------------------------------------------------
# 4. Perfil horario de demanda
# ----------------------------------------------------------------------------
def perfil_base():
    """Perfil horario (kW) de las cargas inventariadas del taller (69,5 kWh/día)."""
    prof = np.zeros(24)
    def add(w, hs):
        for h in hs:
            prof[h % 24] += w / 1000
    noche = list(range(18, 24)) + list(range(0, 8))
    add(800, noche); add(100, noche)                     # iluminación
    add(900, [8]); add(900, [13]); add(800, [13])        # hervidor, microondas
    add(300, range(24))                                  # frigobar
    add(660 + 480 + 20, range(8, 16))                    # música, laptops, cargadores
    add(2200, [9, 10, 14, 15]); add(500, [10]); add(1200, [15, 16, 17])   # compresor, esmeril, hidrolavadora
    add(8 + 16 + 5 + 10 + 1000, range(24))               # cámaras, DVR, disco, teléfono, extras
    return prof

def serie_demanda(sitio, kwh_dia):
    """Perfil del inventario + carga constante (cargas no inventariadas) hasta completar kWh/día."""
    p = perfil_base()
    extra = max(0.0, (kwh_dia - p.sum()) / 24.0)
    return p[sitio.hora_local] + extra

# ----------------------------------------------------------------------------
# 5. Despacho horario
# ----------------------------------------------------------------------------
def simular(sitio, kwp, n_bat, kwh_dia, gen=GEN_EXISTENTE, n_inv=1, ctrl=CTRL, detalle=False):
    """Balance horario de energía.

    Para cada hora t:
      1) La energía FV abastece la demanda:  E_FV→L = min(L, η_inv·P_dc, P_inv).
      2) El excedente DC carga la batería (límite de potencia y de capacidad); el resto se vierte.
      3) Si SOC ≤ SOC_start y hay demanda no cubierta, el generador parte; opera hasta SOC ≥ SOC_stop
         cubriendo la demanda remanente y cargando la batería (≤ p_ch).
      4) La batería cubre la demanda remanente hasta SOC_min.
      5) Si aún falta energía, el generador opera (respaldo forzado).
    Restricciones: SOC_min ≤ SOC ≤ 1; P_gen ≤ p_max; P_carga ≤ n_bat·p_ch_unit.
    Consumo del generador: F = a + b·P cuando P > 0.
    """
    pvdc, poa = sitio.pv_dc(kwp)
    L = serie_demanda(sitio, kwh_dia)
    E = n_bat * BAT['e_unit']
    pch = n_bat * BAT['p_ch_unit']
    pinv = n_inv * INV['p_ac']
    soc = 0.6 * E
    on = False; starts = 0
    o = {k: np.zeros(8760) for k in ('gen', 'fuel', 'curt', 'unmet', 'soc', 'dis', 'pvuse', 'on')}
    for t in range(8760):
        load = L[t]
        pv_to_load = min(load, pvdc[t] * INV['eta'], pinv)
        rest = load - pv_to_load
        sur = pvdc[t] - pv_to_load / INV['eta']
        ch = min(sur, pch, (E - soc) / BAT['eta_c']) if E > 0 else 0.0
        soc += ch * BAT['eta_c']
        o['curt'][t] = sur - ch
        if E > 0 and not on and soc <= ctrl['soc_start'] * E + 1e-9 and rest > 0:
            on = True; starts += 1
        g = 0.0
        if on:
            gl = min(rest, gen['p_max']); rest -= gl
            gc = min(gen['p_max'] - gl, gen['p_ch'], max(0.0, pch - ch), (E - soc) / BAT['eta_c'])
            soc += gc * BAT['eta_c']; g = gl + gc
            if soc >= ctrl['soc_stop'] * E - 1e-9:
                on = False
        if rest > 0 and E > 0:
            avail = (soc - BAT['soc_min'] * E) * BAT['eta_d'] * INV['eta']
            d = min(rest, max(0.0, avail))
            soc -= d / (BAT['eta_d'] * INV['eta']); rest -= d
            o['dis'][t] = d / (BAT['eta_d'] * INV['eta'])
        if rest > 1e-9:
            if not on and g == 0:
                starts += 1
            g2 = min(rest, gen['p_max'] - g); g += g2; rest -= g2
            if E == 0:
                on = False
        o['unmet'][t] = rest
        o['gen'][t] = g
        o['on'][t] = 1.0 if g > 0 else 0.0
        o['fuel'][t] = gen['a'] + gen['b'] * g if g > 0 else 0.0
        o['soc'][t] = soc / E if E > 0 else 0
        o['pvuse'][t] = pv_to_load
    r = dict(kwp=kwp, n_bat=n_bat, kwh_dia=kwh_dia, gen=gen['name'],
             pv=float(pvdc.sum()), load=float(L.sum()), gen_kwh=float(o['gen'].sum()),
             fuel=float(o['fuel'].sum()), gen_h=float(o['on'].sum()), starts=starts,
             curt=float(o['curt'].sum()), unmet=float(o['unmet'].sum()),
             bat_throughput=float(o['dis'].sum()))
    r['solar_frac'] = 1 - r['gen_kwh'] / r['load']
    r['ciclos_anio'] = r['bat_throughput'] / (E * (1 - BAT['soc_min'])) if E > 0 else 0
    if detalle:
        idx = sitio.df.index
        m = pd.DataFrame({'pv': pvdc, 'load': L, 'gen': o['gen'], 'fuel': o['fuel'], 'on': o['on'], 'curt': o['curt']}, index=idx)
        r['mensual'] = m.groupby(m.index.month).sum().round(1)
    return r

# ----------------------------------------------------------------------------
# 6. Evaluación económica (USD, moneda constante)
# ----------------------------------------------------------------------------
PRECIOS = dict(  # CLP netos de IVA, noviembre-diciembre 2026
    diesel=1198.43, arriendo_h=2500.0,
    inversor=3186471, panel=132773, pallet36=4778740, bateria=2200000,
    mesa=105042, cable_rollo=104958, mc4=1849, protecciones=1500000, tierra=400000,
    flete=460120, hh_instal=24000, gen_propio=6859607, gen_instal=600000,
    om_fv=1300000, om_gen_propio=1742813)

def capex_modulo(n_pan=48, n_bat=6, n_rollos=4, horas=120, contingencia=0.10):
    p = PRECIOS
    pan = p['pallet36'] + (n_pan - 36) * p['panel'] if n_pan >= 36 else n_pan * p['panel']
    mesas = int(np.ceil(n_pan / 6))
    sub = (p['inversor'] + pan + n_bat * p['bateria'] + mesas * p['mesa'] + n_rollos * p['cable_rollo'] +
           10 * p['mc4'] + p['protecciones'] + p['tierra'] + p['flete'] + horas * p['hh_instal'])
    return sub * (1 + contingencia)

def vac(flujos, r):
    return sum(c / (1 + r) ** t for t, c in enumerate(flujos))

def flujos_alternativa(alt, sim=None, n_pan=48, n_bat=6, H=20, diesel=None, arriendo=None,
                       capex_factor=1.0, bat_precio=None, rep_inv=10, vida_bat_max=15):
    """Flujos de costos anuales en USD (positivos = costo).
    alt: 'P1' actual; 'P2' híbrido + generador arrendado; 'P3' híbrido + generador propio."""
    p = PRECIOS
    dp = p['diesel'] if diesel is None else diesel
    ar = p['arriendo_h'] if arriendo is None else arriendo
    bp = p['bateria'] if bat_precio is None else bat_precio
    usd = lambda x: x / FX
    if alt == 'P1':
        anual = usd(sim['fuel'] * dp + 8760 * ar)
        return [0.0] + [anual] * H, {}
    capex = capex_modulo(n_pan, n_bat) * capex_factor + n_bat * (bp - p['bateria']) * 1.1
    f = [usd(capex)] + [0.0] * H
    for t in range(1, H + 1):
        c = sim['fuel'] * dp + p['om_fv']
        if alt == 'P2':
            c += sim['gen_h'] * ar
        else:
            c += p['om_gen_propio']
        f[t] = usd(c)
    if alt == 'P3':
        f[0] += usd(p['gen_propio'] + p['gen_instal'])
    # reposiciones
    vida_bat = min(vida_bat_max, int(BAT['cycles_eol'] / max(sim['ciclos_anio'], 1e-6)))
    f[rep_inv] += usd(p['inversor'])
    t = vida_bat
    reps = []
    while t <= H - 1:
        f[t] += usd(n_bat * bp); reps.append(t); t += vida_bat
    # valor residual lineal al año H
    ult = reps[-1] if reps else 0
    res_bat = usd(n_bat * bp) * max(0, (ult + vida_bat - H)) / vida_bat
    res_inv = usd(p['inversor']) * max(0, (rep_inv + 10 - H)) / 10 if rep_inv + 10 > H else 0
    pan = p['pallet36'] + (n_pan - 36) * p['panel'] if n_pan >= 36 else n_pan * p['panel']
    res_pv = usd(pan + int(np.ceil(n_pan / 6)) * p['mesa']) * (25 - H) / 25
    # el generador propio no conserva valor residual al final del horizonte
    f[H] -= (res_bat + res_inv + res_pv)
    return f, dict(vida_bat=vida_bat, reposiciones_bat=reps)
