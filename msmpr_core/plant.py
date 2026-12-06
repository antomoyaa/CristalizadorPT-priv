"""Cristalizador al vacío (A3110) con reciclo de licor madre y purga: modelo dinámico y estacionario.

UNA sola fuente de ecuaciones: `rhs` es el modelo dinámico y el estado estacionario se obtiene resolviendo rhs = 0
(así, en lazo abierto y en el estacionario, el modelo no se mueve; ver tests/test_core.py).

Simplificaciones (declaradas):
  * C y CP son concentraciones por m3 de pulpa; el volumen de cristales se desprecia en los caudales. OJO: en A3110 es ~13 % másico (~9 % en volumen) y en A3210 ~20 %
    (Entrega 2), no <3 %; supuesto optimista a revisar (afecta Q_out, tau y la recuperación).
  * Todo el caudal de descarga Q_out pasa por la separación: licor madre Q_ML = Q_out; purga alpha*Q_ML, reciclo (1-alpha)*Q_ML.
  * Tanque de licor madre de volumen constante, mezcla perfecta.
  * La humedad de la torta solo entra en la calidad del producto (ppm), no en los balances.
  * El calor sensible usa rho_liquid y cp de solución para todas las corrientes, salvo el agua de dilución.
  * d50 dinámico estimado como 1.224 d32 (MSMPR ideal); solo vale cerca del estacionario.

Estados: V, T, C, CP, mu0..mu3, Cm, CPm, Qd, S, Sm  (Qd = caudal real de agua de dilución, con dinámica de válvula;
S = demás sales disueltas, trazador inerte que solo se diluye y recircula; Sm = su valor en el tanque de licor madre).
Entradas manipulables: Q_out [m3/s], m_evap [kg/s], Q_dil_cmd [m3/s], alpha [-].
Perturbaciones: Q_stock [m3/s], T_feed [C], C_stock, CP_stock, S_stock [kg/m3], T_dil [C],
valve_gain [-] (opcional, 1 = nominal; <1 modela caída de presión en la línea de agua de dilución).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import math

import numpy as np
from scipy.optimize import root

from . import dpbe
from . import datos_notebook as _datos_nb

NAMES = ["V", "T", "C", "CP", "mu0", "mu1", "mu2", "mu3", "Cm", "CPm", "Qd", "S", "Sm"]
IDX = {n: i for i, n in enumerate(NAMES)}

# --- Constantes del tren integrado NPT-3 (todas PLACEHOLDER salvo que se indique; ver params.EMPIRICAL_COEFFS) ---
# Vacío: presión manométrica [bar] que da la T de cada cristalizador. Fuente: Entrega 2, DWSIM (11.59 kPa a 55 C; 5.43 kPa a 40 C,
# salmuera con elevación del punto de ebullición). K = dT/dP [K/bar] de Antoine (agua) a 55 y 40 C: 133 y 255.
VAC = {
    "P1_nom": (11.59 - 101.325) / 100.0, "P2_nom": (5.43 - 101.325) / 100.0,   # -0.897 / -0.959 bar man
    "K1": 133.0, "K2": 255.0,
    "P1_lim": (-0.920, -0.870), "P2_lim": (-0.975, -0.940),                      # (min, max) supuestos de diseño
    "Kc_scale1": 375.0 / 133.0, "Kc_scale2": 375.0 / 255.0,                      # conserva la ganancia de lazo con que se sintonizó
}
# Ganancia ultima y periodo de los lazos de temperatura (TIR -> PIRCAL), identificados SOBRE ESTA SIMULACION con accion P pura y valvula
# sin saturar (identificar_Kcu). Kc en [bar/C] antes del reescalado por etapa. Reemplazan a los de la tabla FOPDT (Kp=375, tau_p=5.5, theta=1).
KCU_SIM = {"Kcu_bar_C": 0.012407, "Pu_min": 9.70}
K_TRIM_AIT = 5.2e-5          # [1/ppm] razón extra de dilución por ppm de ClO4 sobre 3714.1 (placeholder; decisión económica)
F303_NOM, F_PRE_NOM = 27.14, 378.18
R_0_NOM = F303_NOM / F_PRE_NOM          # 0.07176: razón dilución / alimentación previa (no es feed_dilution_fraction)
F_VAPOR_A3110, F_PERDIDAS_A3110 = 10.03, 5.06   # t/h, balance de masa detallado
# Lazo de nivel (LIRCSAHL 3101 / 3201): inventario M [t] = tau * F nominal; nivel normalizado L = M / M_nom (SP = 1).
# tau de 0.7 h (A3110) y 1.4 h (A3210): protocolo experimental, Entrega 2. F_25 = F_21 (Supuesto 10) -> A3210 no acumula por reposición.
LEVEL = {"tau1_h": 0.7, "tau2_h": 1.4, "F_nom": 390.23, "tauc_min": 6.0, "tauI_factor": 4.0,   # tauc, tauI: placeholder
         "xS_level_gain": 1.0,       # placeholder: d(xS)/xS = gain * d(L)/L (mas retencion -> mas cristal); sin dato de planta
         "L_sp_lim": (0.90, 1.10),   # placeholder: rango de la consigna de nivel que puede dar el lazo de densidad
         "Kc_dens": 3.0,             # placeholder: [L / fraccion de solidos] del maestro de densidad (cascada DIC -> LIC)
         "level_sp_pct": 60.0}       # SP de nivel de A3110 y A3210 [% de la escala LIRCSAHL] (dato del usuario); L = 1 <-> 60 %

# Granulometria (vinculo vacio -> T -> sobresaturacion -> d50). Anclas = D50 medidos en planta (Reporte seguimiento cristalizadores NPT3,
# agosto 2026: promedios del under de A3110 y A3210). La SENSIBILIDAD viene del modelo MSMPR (dpbe) con cinetica placeholder.
GRANULO = {"D50_nom1_um": 541.0, "D50_nom2_um": 514.0, "perfil": "planta_sqm",
           "C_in1_nom_kg_m3": 525.228 * 405.32 / (405.32 - 10.03),   # KNO3 en la alimentacion a A3110 ya concentrada por el flash (placeholder)
           "update_every_min": 1.0, "tau_d50_min": 18.0, "d50_floor_frac": 0.49}


def tsat_water_C(P_abs_kPa):
    """Temperatura de saturacion del agua [C] a P absoluta [kPa] (Antoine, 1-100 C)."""
    return 1730.63 / (8.07131 - math.log10(P_abs_kPa / 0.133322)) - 233.426


# Elevacion del punto de ebullicion de la salmuera [C]: se ajusta para que las presiones de DWSIM den las T de operacion.
_BPE = {1: 55.0 - tsat_water_C(11.59), 2: 40.0 - tsat_water_C(5.43)}


def vac_T(P_bar_man, stage):
    """Temperatura de equilibrio del cristalizador `stage` (1: A3110, 2: A3210) para una presion de vacio [bar man]: Tsat(P) + BPE."""
    return tsat_water_C(max(101.325 + 100.0 * P_bar_man, 0.5)) + _BPE[stage]


def vac_P(T_C, stage):
    """Inversa de vac_T: presion de vacio [bar man] que da la temperatura T_C."""
    Tw = T_C - _BPE[stage]
    return (10 ** (8.07131 - 1730.63 / (Tw + 233.426)) * 0.133322 - 101.325) / 100.0


# K = dT/dP [K/bar] en el nominal, derivada numerica de vac_T (incluye la elevacion del punto de ebullicion: el agua equivalente
# esta ~6 C mas fria que la salmuera, donde la curva P-T es mas empinada). Reemplaza los valores 133/255 calculados sin BPE.
_h = 1e-4
for _n, _k in ((1, "K1"), (2, "K2")):
    _P = VAC["P%d_nom" % _n]
    VAC[_k] = (vac_T(_P + _h, _n) - vac_T(_P - _h, _n)) / (2 * _h)
    VAC["Kc_scale%d" % _n] = 375.0 / VAC[_k]

_PERFILES = {}


def _d50_mech(C_in, tau_h, T_C):
    """(d50 [um], sigma, C [kg/m3]) del MSMPR estacionario a T_C. Devuelve d50 = 0 si no hay sobresaturacion."""
    from . import params as _params
    p = _PERFILES.setdefault(GRANULO["perfil"], _params.make_params(GRANULO["perfil"]))
    r = dpbe.stationary_msmpr(C_in, tau_h * 3600.0, T_C, p)
    return float(r["d50"]) * 1e6, float(r["sigma"]), float(r["C"])


def _C_in1(F_pre, F_303):
    return GRANULO["C_in1_nom_kg_m3"] * (F_pre / (F_pre + F_303)) / (F_PRE_NOM / (F_PRE_NOM + F303_NOM))


def _cadena_d50(T1, T2, tau1_h, tau2_h, F_pre, F_303):
    d1, s1, C1 = _d50_mech(_C_in1(F_pre, F_303), tau1_h, T1)
    d2, s2, _ = _d50_mech(C1, tau2_h, T2)           # la etapa 2 recibe el licor de la etapa 1 (sin semillas: simplificacion)
    return d1, d2, s1, s2

def _cadena_d50_y_kno3(T1, T2, tau1_h, tau2_h, F_pre, F_303):
    """Devuelve d50, sobresaturación y concentración de KNO3 disuelto [kg/m3] en entrada, A3110 y A3210."""
    C_in1 = _C_in1(F_pre, F_303)
    d1, s1, C1 = _d50_mech(C_in1, tau1_h, T1)
    d2, s2, C2 = _d50_mech(C1, tau2_h, T2)
    return d1, d2, s1, s2, C_in1, C1, C2

_REF_CACHE = {}

def usar_cinetica_granulo(cinetica: dict):
    """Context manager para evaluar el lazo PID con una cinética alternativa (medido_2 / medido_4) sin alterar el caché global."""
    from contextlib import contextmanager
    from . import params as _params

    @contextmanager
    def _ctx():
        perfil = GRANULO["perfil"]
        prev_prof = _PERFILES.get(perfil)
        prev_ref = dict(_REF_CACHE)
        base = dict(prev_prof) if prev_prof is not None else _params.make_params(perfil)
        mod = dict(base)
        for k in ("kG_m_s", "kB_m3_s_inv", "g", "b", "j", "Eg_J_mol"):
            if k in cinetica:
                mod[k] = float(cinetica[k])
        _PERFILES[perfil] = mod
        _REF_CACHE.clear()
        try:
            yield mod
        finally:
            if prev_prof is None:
                _PERFILES.pop(perfil, None)
            else:
                _PERFILES[perfil] = prev_prof
            _REF_CACHE.clear()
            _REF_CACHE.update(prev_ref)

    return _ctx()



def _ref_nominal():
    if "v" not in _REF_CACHE:
        _REF_CACHE["v"] = _cadena_d50(55.0, 40.0, LEVEL["tau1_h"], LEVEL["tau2_h"], F_PRE_NOM, F303_NOM)
    return _REF_CACHE["v"]


def granulometria_estacionaria(P_vac1_bar=None, P_vac2_bar=None, F_pre=F_PRE_NOM, F_303=F303_NOM,
                               tau1_h=None, tau2_h=None):
    """Vinculo estacionario P de vacio -> T -> sobresaturacion -> D50 de A3110 y A3210.

    T2 incluye el acople con la etapa 1 (0.40 K/K) usado en el modelo dinamico. D50 = D50_nominal * (d50_mec / d50_mec_nominal).
    La magnitud de la sensibilidad depende de la cinetica placeholder (kG, kB, g, b); no es un resultado de planta
    hasta calibrar con los protocolos de nucleacion y solubilidad.
    """
    P1 = VAC["P1_nom"] if P_vac1_bar is None else P_vac1_bar
    P2 = VAC["P2_nom"] if P_vac2_bar is None else P_vac2_bar
    tau1_h = LEVEL["tau1_h"] if tau1_h is None else tau1_h
    tau2_h = LEVEL["tau2_h"] if tau2_h is None else tau2_h
    T1 = vac_T(P1, 1)
    T2 = vac_T(P2, 2) + 0.40 * (T1 - 55.0)
    d1, d2, s1, s2 = _cadena_d50(T1, T2, tau1_h, tau2_h, F_pre, F_303)
    r1, r2, _, _ = _ref_nominal()
    return {"T1_C": T1, "T2_C": T2, "sigma1": s1, "sigma2": s2,
            "d50_1_um": GRANULO["D50_nom1_um"] * d1 / r1, "d50_2_um": GRANULO["D50_nom2_um"] * d2 / r2}

TAU_VALVE_S = 8.0          # constante de tiempo de la válvula/medidor del lazo de dilución (placeholder)


@dataclass
class Plant:
    p: dict
    tau_valve: float = TAU_VALVE_S
    d_nom: dict = field(default_factory=dict)
    anchor: tuple | None = None        # (C, CP) a los que rho_liquid_kg_m3 es la densidad del licor; se fija en el primer estacionario

    def __post_init__(self):
        p = self.p
        Q = p["feed_flow_m3_s"]
        d = p["feed_dilution_fraction"]
        self.d_nom = {
            "Q_stock": (1 - d) * Q,
            "T_feed": p["feed_temperature_C"],
            "C_stock": p["feed_stock_kg_m3"]["KNO3"],
            "CP_stock": p["feed_stock_kg_m3"]["ClO4"],
            "Mg_stock": p["feed_stock_kg_m3"].get("Mg", 32.1115),
            "S_stock": p["feed_stock_kg_m3"]["OTHER"],
            "T_dil": p["dilution_water_temperature_C"],
        }
    # ------------------------------------------------------------------ ecuaciones
    def rhs(self, x, u, d):
        p = self.p
        V, T, C, CP, m0, m1, m2, m3, Cm, CPm, Qd, S, Sm = x
        sigma, G, B = dpbe.kinetics(C, T, p)
        rho_c, kv = p["rho_crystal_kg_m3"], p["kv"]
        Rc = 3.0 * rho_c * kv * G * m2                      # consumo de soluto por crecimiento [kg/m3/s]
        Qout, mev, a = u["Q_out"], u["m_evap"], u["alpha"]
        Qrec = (1.0 - a) * Qout
        dV = d["Q_stock"] + Qd + Qrec - Qout - mev / p["rho_water_kg_m3"]
        dC = (d["Q_stock"] * d["C_stock"] + Qrec * Cm - Qout * C - Rc * V - C * dV) / V
        w_s = p["Kd"] * CP / p["rho_liquid_kg_m3"]          # kg ClO4 / kg cristal
        dCP = (d["Q_stock"] * d["CP_stock"] + Qrec * CPm - Qout * CP - Rc * w_s * V - CP * dV) / V
        f = Qout / V + dV / V
        dm0 = B - m0 * f
        dm1 = G * m0 - m1 * f
        dm2 = 2.0 * G * m1 - m2 * f
        dm3 = 3.0 * G * m2 - m3 * f
        dCm = Qout * (C - Cm) / p["tank_volume_m3"]
        dCPm = Qout * (CP - CPm) / p["tank_volume_m3"]
        rcp = p["rho_liquid_kg_m3"] * p["solution_cp_J_kg_K"]
        dT = (d["Q_stock"] * rcp * (d["T_feed"] - T)
              + Qd * p["rho_water_kg_m3"] * p["cp_water_J_kg_K"] * (d["T_dil"] - T)
              + p["deltaH_crystallization_J_kg"] * Rc * V
              - mev * p["latent_heat_J_kg"]) / (V * rcp)
        dQd = (u["Q_dil_cmd"] * d.get("valve_gain", 1.0) - Qd) / self.tau_valve
        dS = (d["Q_stock"] * d["S_stock"] + Qrec * Sm - Qout * S - S * dV) / V
        dSm = Qout * (S - Sm) / p["tank_volume_m3"]
        return np.array([dV, dT, dC, dCP, dm0, dm1, dm2, dm3, dCm, dCPm, dQd, dS, dSm])

    def step(self, x, u, d, dt):
        """RK4 con entradas constantes en el paso; moments con piso positivo."""
        k1 = self.rhs(x, u, d)
        k2 = self.rhs(x + 0.5 * dt * k1, u, d)
        k3 = self.rhs(x + 0.5 * dt * k2, u, d)
        k4 = self.rhs(x + dt * k3, u, d)
        xn = x + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
        xn[4:8] = np.maximum(xn[4:8], 0.0)
        return xn

    # ------------------------------------------------------------------ estacionario
    def steady_state(self, alpha=None, T_set=None, V_set=None, d=None, guess=None, Q_dil=None):
        """Resuelve rhs=0 para [C, CP, m_evap, Q_out] con T y V en consigna. Devuelve (x, u, d).
        Q_dil [m3/s] fija el agua de dilución (por defecto d_fraction * feed_flow; con Q_stock fijo, más agua = más caudal total)."""
        p = self.p
        alpha = p["purge_fraction_alpha"] if alpha is None else alpha
        T = p["crystallizer_temperature_C"] if T_set is None else T_set
        V = p["volume_m3"] if V_set is None else V_set
        d = dict(self.d_nom if d is None else d)
        Qd = p["feed_dilution_fraction"] * p["feed_flow_m3_s"] if Q_dil is None else Q_dil
        Qtot = d["Q_stock"] + Qd

        def build(z):
            C, CP, mev, Qout = z
            _, G, B = dpbe.kinetics(C, T, p)
            mu = dpbe.moments_steady(B, G, V / Qout)
            S_ss = d["Q_stock"] * d["S_stock"] / (alpha * Qout)      # trazador inerte: se va solo por la purga
            x = np.array([V, T, C, CP, *mu, C, CP, Qd, S_ss, S_ss])
            u = {"Q_out": Qout, "m_evap": mev, "Q_dil_cmd": Qd, "alpha": alpha}
            return x, u

        scale = np.array([Qtot, Qtot * d["C_stock"] / V, Qtot * d["CP_stock"] / V, 1.0 / 3600.0])

        def resid(z):
            x, u = build(z)
            r = self.rhs(x, u, d)
            return np.array([r[0], r[2], r[3], r[1]]) / np.array([scale[0] / V, scale[1], scale[2], scale[3]])

        Cs = dpbe.cstar(T, p)
        z0 = guess if guess is not None else np.array(
            [Cs * 1.03, d["CP_stock"] * Qtot / max(alpha, 0.05) / Qtot, 2.0, Qtot * 0.98])
        sol = root(resid, z0, method="hybr", tol=1e-13)
        if not sol.success or np.max(np.abs(resid(sol.x))) > 1e-7:
            raise RuntimeError(f"Estacionario sin convergencia (alpha={alpha}): {sol.message}")
        x, u = build(sol.x)
        if self.anchor is None:
            self.anchor = (float(x[2]), float(x[11]))
        return x, u, d

    # ------------------------------------------------------------------ densidad (sensor DIRCAHL 3101)
    def liquor_density(self, C, S):
        """Densidad del licor [kg/m3]: nominal + efecto de la concentración de KNO3 y de las demás sales.

        S = demás sales disueltas (trazador inerte con su propio balance). El agua de dilución baja la densidad del licor
        directamente; una perturbación de ClO4 no la mueve (el ClO4 es traza). Solo valen las diferencias respecto del
        ancla (C0, S0); la densidad absoluta depende de supuestos."""
        p = self.p
        C0, S0 = self.anchor if self.anchor is not None else (C, S)
        return (p["rho_liquid_kg_m3"] + p["density_k_KNO3"] * (C - C0) + p["density_k_other"] * (S - S0))

    # ------------------------------------------------------------------ métricas
    def metrics(self, x, u, d):
        p = self.p
        V, T, C, CP = x[0], x[1], x[2], x[3]
        sigma, G, B = dpbe.kinetics(C, T, p)
        MT = dpbe.crystal_mass(x[7], p)
        Qout, a = u["Q_out"], u["alpha"]
        fresh = d["Q_stock"] * d["C_stock"]
        crystal_kg_s = Qout * MT
        Y_sol = crystal_kg_s / fresh
        Y_liq = 1.0 - a * Qout * C / fresh                  # licor que sale del sistema (purga)
        rho_L = self.liquor_density(C, x[11])
        w_cryst = p["Kd"] * CP / p["rho_liquid_kg_m3"]
        wm, eta = p["cake_moisture_fraction"], p["centrifuge_wash_eff"]
        w_cake = wm / (1.0 - wm) * (1.0 - eta) * CP / p["rho_liquid_kg_m3"]
        mg_ratio = d.get("Mg_stock", 0.0) / max(d["S_stock"], 1e-12)
        C_Mg_liquor = x[11] * mg_ratio
        d32 = x[7] / x[6] if x[6] > 0 else 0.0
        return {
            "sigma": sigma, "G_m_s": G, "B_m3_s": B, "M_T_kg_m3": MT,
            "crystal_t_h": 3.6 * crystal_kg_s, "Y_sol": Y_sol, "Y_liq": Y_liq,
            "Y_cierre": Y_sol - Y_liq, "recovery_pct": 100.0 * Y_sol,
            "tau_h": V / Qout / 3600.0, "d32_um": 1e6 * d32, "d50_um": 1e6 * dpbe.Q50 / 3.0 * d32,
            "N_per_kg_water": x[4] / (p["rho_liquid_kg_m3"] * p["water_mass_fraction_liquor"]),
            "liquor_density_kg_m3": rho_L,
            "slurry_density_kg_m3": rho_L + MT * (1.0 - rho_L / p["rho_crystal_kg_m3"]),
            "ppm_ClO4_crystal": 1e6 * w_cryst, "ppm_ClO4_cake": 1e6 * w_cake,
            "ppm_ClO4": 1e6 * (w_cryst + w_cake),
            "ClO4_liquor_g_L": CP, "evap_t_h": 3.6 * u["m_evap"], "purge_m3_h": 3600.0 * a * Qout,
            "recycle_m3_h": 3600.0 * (1 - a) * Qout, "Mg_liquor_g_L": C_Mg_liquor
        }


def simulate(plant: Plant, x0, t_end_s, dt_s, controller, disturbance=None, log_every=6):
    """Simula con `controller(t, x, plant) -> dict u` y `disturbance(t) -> dict d` (None = nominal)."""
    import pandas as pd
    x = np.array(x0, dtype=float)
    rows = []
    n = int(round(t_end_s / dt_s))
    for i in range(n + 1):
        t = i * dt_s
        d = plant.d_nom if disturbance is None else disturbance(t)
        u = controller(t, x, plant)
        if i % log_every == 0:
            m = plant.metrics(x, u, d)
            rows.append({"t_h": t / 3600.0, **{k: x[j] for k, j in IDX.items()},
                         **{f"u_{k}": v for k, v in u.items()}, **m})
        if i < n:
            x = plant.step(x, u, d, dt_s)
    return pd.DataFrame(rows)


#Se incorpora al final de **msmpr_core/plant.py** la función `simulate_plant_npt3_calibrated`, que extiende el modelo de **A3110** hacia las etapas acopladas de **B2510** (Área 2000), **A3210**, **B3520** (con el lazo de purga **AIC 3522**) y el Área 6000 de Refinación ($w_{\text{KNO}_3,\text{in}} = 0.95678$, especificación $< 40\text{ ppm}$):
# === ACOPLAMIENTO INTEGRADO PLANTA NPT-3 (ÁREAS 2000 - 3000 - 6000) ===
from msmpr_core.control import DiscreteFilteredSensor, CommercialPID
import pandas as pd

# Constantes conciliadas desde Balance_de_masa_segun_PFD_completo.xlsx, v6 y Base de datos.xlsx
PFD_MG_CLO4 = {
    "w_Mg_208_ppm": 10206.0,      # Corriente 208 SSK (0.010206 total; 10858 ppm líquido)
    "w_ClO4_208_ppm": 3892.0,     # Corriente 208 SSK (0.003892 total; 4140 ppm líquido)
    "w_Mg_234_ppm": 2397.0,       # Corriente 234 ML Refinación (0.002397 total; 5.77 g/L BD)
    "w_ClO4_234_ppm": 738.0,      # Corriente 234 ML Refinación (0.000738 total; 1.59 g/L BD)
    "w_Mg_303_ppm": 329.0,        # Corriente 303 Agua dilución (0.000329)
    "w_ClO4_303_ppm": 36.0,       # Corriente 303 Agua dilución (0.000036)
    "w_Mg_pre_nom_ppm": (356.85 * 10206.0 + 21.33 * 2397.0) / 378.18,   # 9765.5 ppm antes de agua 303
    "w_ClO4_pre_nom_ppm": (356.85 * 3892.0 + 21.33 * 738.0) / 378.18,   # 3714.1 ppm antes de agua 303
    "w_Mg_1_nom_ppm": 9134.0,     # Corriente 1/334 SSK-d entrada A3110
    "w_ClO4_1_nom_ppm": 3468.0,   # Corriente 1/334 SSK-d entrada A3110
    "wL_Mg_A3110_ppm": 10767.0,   # Licor salida A3110 (corriente 6)
    "wL_Mg_A3210_ppm": 11720.0,   # Licor salida A3210 / S3540 (corriente 11)
    "wL_Mg_lav_3000_ppm": 10748.0,# Licor lavado S3550 (corrientes 15-24)
    "wL_ClO4_lav_3000_ppm": 4070.0,# Licor lavado S3550 (corrientes 15-24)
    "C_Mg_SSK_lab_g_L": 32.1115,  # Base de datos.xlsx hoja SSK (AQ SSKd 2026: 28.68 g/L)
    "C_Mg_MLK_lab_g_L": 31.0317,  # Base de datos.xlsx hoja Purga-Recirculación (MLK)
    "C_ClO4_MLK_lab_g_L": 3.5862, # Base de datos.xlsx hoja Purga-Recirculación (KClO4: 5.00 g/L)
    "C_Mg_MLref_lab_g_L": 5.7698, # Base de datos.xlsx hoja ML Refi
    "w_Mg_MLK_v6_ppm": 10578.0,   # MLK purga/recirculacion v6 (0.010578)  <- faltaba: KeyError en simular_recirculacion_y_magnesio
    "w_ClO4_MLK_v6_ppm": 4012.0,  # MLK purga/recirculacion v6 (0.004012)
}




def simulate_plant_npt3_calibrated(
    use_AIT3105=True,
    use_AIC3522=True,
    tuning_mode="TL_damped",
    duration_min=300.0,
    dt_min=0.05,
    theta_AIT_min=10.0,
    density_cascade=False,
    Kc_T_override=None,
    tauI_T_override=None,
    tauD_T_override=None,
    vac_limits_override=None,
    F_303_nom=F303_NOM, F_303_min=12.0, F_303_max=42.0,
    temp_cascade=True,        # True: automatizado TIR->PIRCAL | False: operación actual (PIRCAL manual fijo)
    T1_sp_C=55.0,             # Consigna maestra A3110 [°C]
    T2_sp_C=40.0,             # Consigna maestra A3210 [°C]
    use_slave_PIRCAL=False,   # False por defecto para no alterar Kcu/tests existentes; True al simular el esclavo rápido
    vac_dist_bar=0.0,         # Perturbación externa de vacío (ej. +0.008 bar en eyectores/condensador)
    C_ClO4_sp_g_L=4.00,       # Consigna de perclorato en B3520 (AIC 3522) [g/L]
    alpha_nom=0.22,           # Fracción de purga nominal / bias (1 - R_nom)
    alpha_min=0.08,           # Límite inferior de fracción de purga
    alpha_max=0.65,           # Límite superior de fracción de purga
    feed_step_frac=0.08,      # Escalón relativo de carga SSK (0.10 para prueba +10 % de Cristalizador_SQM §9.3)
    feed_step_sustained=False,# False: pulso 25..140 min | True: escalón sostenido t >= 25 min
    clo4_step_ppm=650.0,      # Escalón de ClO4- en alimentación SSK [ppm]
    include_ou_noise=False,   # True: ruido coloreado Ornstein-Uhlenbeck (tau_c=10 min)
    noise_seed=42,            # Semilla reproducible para ruido OU
    C_ClO4_sat_g_L=4.50,      # Umbral de saturación KClO4 en B3520 a T2_ref=40 °C [g/L]
    T2_sat_slope_g_L_C=0.0,   # Sensibilidad dCsat/dT2 [g/(L·°C)] (0.14 al llamar desde ventana)
    sigma_KNO3_min=None,      # Piso de sobresaturación KNO3 para override de sobre-dilución
    *,
    use_AIC3255=None,  # alias DEPRECADO de use_AIC3522 (tag antiguo)
):
    """Simula el tren integrado Área 2000 (B2510) -> Área 3000 (A3110/A3210/B3520) -> Área 6000.

    Integra las composiciones de Mg2+ y ClO4- de Balance_de_masa_segun_PFD_completo.xlsx, v6 y Base de datos.xlsx.
    """
    if use_AIC3255 is not None:
        import warnings
        warnings.warn('use_AIC3255 está deprecado: usar use_AIC3522', DeprecationWarning, stacklevel=2)
        use_AIC3522 = bool(use_AIC3255)
    n_steps = int(duration_min / dt_min)
    w_ClO4_pre = PFD_MG_CLO4["w_ClO4_pre_nom_ppm"]
    w_Mg_pre = PFD_MG_CLO4["w_Mg_pre_nom_ppm"]
    T1, T2 = float(T1_sp_C), float(T2_sp_C)
    v_T1, v_T2 = 0.0, 0.0
    xS1, xS2 = 0.130, 0.200
    D50_1N, D50_2N = GRANULO["D50_nom1_um"], GRANULO["D50_nom2_um"]
    d50_1, d50_2 = D50_1N, D50_2N
    d50_k1 = d50_k2 = 1.0
    sigma1 = sigma2 = float("nan")
    n_upd = max(int(round(GRANULO["update_every_min"] / dt_min)), 1)
    C_ClO4_B3520 = 4.00
    C_Mg_B3520 = PFD_MG_CLO4["C_Mg_MLK_lab_g_L"]
    w_ClO4_ML_ref = PFD_MG_CLO4["w_ClO4_234_ppm"]
    w_Mg_ML_ref = PFD_MG_CLO4["w_Mg_234_ppm"]
    F_303_actual = F_303_nom

    is_osc = tuning_mode == "ZN_oscillatory"
    is_hopf = tuning_mode == "Hopf_limit_cycle"

    sens_TIR3101 = DiscreteFilteredSensor(1.20, 0.5, dt_min, T1)
    sens_TIR3201 = DiscreteFilteredSensor(1.20, 0.5, dt_min, T2)
    sens_DIR3101 = DiscreteFilteredSensor(0.80, 0.4, dt_min, xS1, resolution=0.0002)
    sens_DIR3201 = DiscreteFilteredSensor(0.80, 0.4, dt_min, xS2, resolution=0.0002)
    sens_AIT3105 = DiscreteFilteredSensor(theta_AIT_min, 2.0, dt_min, w_ClO4_pre)
    sens_AIC3522 = DiscreteFilteredSensor(10.0, 2.0, dt_min, C_ClO4_B3520)
    sens_FIRC3103 = DiscreteFilteredSensor(0.10, 0.08, dt_min, F_303_actual)

    # Sintonias de T: Hopf = Kcu (limite de estabilidad); Z-N PI = 0.45 Kcu, tauI = Pu/1.2 (decaimiento ~1/4 en la simulacion);
    # T-L amortiguada = valores historicos (Kc = 0.42 Kcu, con accion derivativa).
    if is_hopf:
        Kc_T, tauI_T, tauD_T = KCU_SIM["Kcu_bar_C"], KCU_SIM["Pu_min"] / 1.2, 0.0
        Kc_D, tauI_D = -2100.0, 8.5
    elif is_osc:
        Kc_T, tauI_T, tauD_T = 0.45 * KCU_SIM["Kcu_bar_C"], KCU_SIM["Pu_min"] / 1.2, 0.0
        Kc_D, tauI_D = -1350.0, 11.0
    else:
        Kc_T, tauI_T, tauD_T = 0.0052, 9.5, 0.60
        Kc_D, tauI_D = -650.0, 28.0

    # Sobrescritura de la sintonia de T (identificacion de Kcu, analisis de sensibilidad). Kc_T en [bar/C] antes del reescalado por etapa.
    Kc_T = Kc_T if Kc_T_override is None else Kc_T_override
    tauI_T = tauI_T if tauI_T_override is None else tauI_T_override
    tauD_T = tauD_T if tauD_T_override is None else tauD_T_override
    if vac_limits_override is None:
        lim1, lim2 = VAC["P1_lim"], VAC["P2_lim"]
    elif isinstance(vac_limits_override[0], (tuple, list)):
        lim1, lim2 = tuple(vac_limits_override[0]), tuple(vac_limits_override[1])
    else:
        lim1, lim2 = vac_limits_override, vac_limits_override
    # Cascada DIC (densidad, maestro lento) -> LIC (nivel, esclavo rapido) -> caudal de descarga (SIC 3101/3201).
    # El maestro de densidad ya no manda el caudal: ajusta la consigna de nivel (retencion) dentro de LEVEL["L_sp_lim"].
    # La severidad del modo (ZN / Hopf) se conserva escalando su ganancia respecto de la sintonia amortiguada (-650).
    k_dens = LEVEL["Kc_dens"] * (Kc_D / -650.0)
    M1_nom, M2_nom = LEVEL["tau1_h"] * LEVEL["F_nom"], LEVEL["tau2_h"] * LEVEL["F_nom"]
    M1, M2 = M1_nom, M2_nom
    L1, L2 = 1.0, 1.0
    pid_DIR1 = CommercialPID(k_dens, tauI_D, 0.0, 0.130, 1.0, *LEVEL["L_sp_lim"])
    pid_DIR2 = CommercialPID(k_dens, tauI_D, 0.0, 0.200, 1.0, *LEVEL["L_sp_lim"])
    kc_L1 = -60.0 * M1_nom / LEVEL["tauc_min"]
    kc_L2 = -60.0 * M2_nom / LEVEL["tauc_min"]
    ti_L = LEVEL["tauI_factor"] * LEVEL["tauc_min"]
    pid_LIC1 = CommercialPID(kc_L1, ti_L, 0.0, 1.0, LEVEL["F_nom"], 250.0, 520.0)
    pid_LIC2 = CommercialPID(kc_L2, ti_L, 0.0, 1.0, LEVEL["F_nom"], 250.0, 520.0)
    sens_LIC1 = DiscreteFilteredSensor(0.20, 0.20, dt_min, 1.0)
    sens_LIC2 = DiscreteFilteredSensor(0.20, 0.20, dt_min, 1.0)
    pid_AIC3522 = CommercialPID(-0.48 if is_osc else -0.28, 18.0 if is_osc else 45.0, 0.0, C_ClO4_sp_g_L, alpha_nom, alpha_min, alpha_max)
    pid_FIRC3103 = CommercialPID(Kc=1.25, tau_I=0.45, tau_D=0.0, sp=F_303_nom, u_bias=F_303_nom, u_min=F_303_min, u_max=F_303_max)

    pid_TP1 = CommercialPID(Kc_T * VAC["Kc_scale1"], tauI_T, tauD_T, T1_sp_C, VAC["P1_nom"], *lim1)
    pid_TP2 = CommercialPID(Kc_T * VAC["Kc_scale2"], tauI_T, tauD_T, T2_sp_C, VAC["P2_nom"], *lim2)

    # Lazos esclavos rápidos de presión (PIRCAL 3101 y PIRCAL 3201, existentes en planta)
    P1_sp_manual = float(np.clip(vac_P(T1_sp_C, 1), lim1[0], lim1[1]))
    P2_sp_manual = float(np.clip(vac_P(T2_sp_C, 2), lim2[0], lim2[1]))
    P_vac1, P_vac2 = P1_sp_manual, P2_sp_manual
    pid_PIR1 = CommercialPID(Kc=1.8, tau_I=0.35, tau_D=0.0, sp=P1_sp_manual, u_bias=P1_sp_manual, u_min=lim1[0], u_max=lim1[1])
    pid_PIR2 = CommercialPID(Kc=1.8, tau_I=0.35, tau_D=0.0, sp=P2_sp_manual, u_bias=P2_sp_manual, u_min=lim2[0], u_max=lim2[1])

    C_KNO3_in1 = _C_in1(F_PRE_NOM, F_303_nom)
    C_KNO3_1 = C_KNO3_2 = float("nan")
    
    if include_ou_noise:
        _rng_ou = np.random.default_rng(noise_seed)
        _phi_ou = math.exp(-dt_min / 10.0)
        _s_ou = math.sqrt(max(1.0 - _phi_ou * _phi_ou, 0.0))
        def _gen_ou(sig):
            e = _rng_ou.standard_normal(n_steps)
            x = np.zeros(n_steps); x[0] = e[0]
            for _i in range(1, n_steps): x[_i] = _phi_ou * x[_i - 1] + _s_ou * e[_i]
            return sig * x
        _nF, _nT, _nCl = _gen_ou(0.015), _gen_ou(0.40), _gen_ou(0.020)
    else:
        _nF = _nT = _nCl = np.zeros(n_steps)
    hist = []
    for k in range(n_steps):
        t = k * dt_min
        _in_feed_step = (t >= 25.0) if feed_step_sustained else (25.0 <= t < 140.0)
        F_208 = 356.85 * (1.0 + (feed_step_frac if _in_feed_step else 0.0)) * (1.0 + _nF[k])
        T_in_1 = 70.0 + (3.5 if t >= 25.0 else 0.0) + _nT[k]
        w_ClO4_208 = (PFD_MG_CLO4["w_ClO4_208_ppm"] + (clo4_step_ppm if t >= 80.0 else 0.0)) * (1.0 + _nCl[k])
        w_Mg_208 = PFD_MG_CLO4["w_Mg_208_ppm"]
        F_234 = 21.33
        F_pre = F_208 + F_234

        w_ClO4_pre_target = (F_208 * w_ClO4_208 + F_234 * w_ClO4_ML_ref) / F_pre
        w_Mg_pre_target = (F_208 * w_Mg_208 + F_234 * w_Mg_ML_ref) / F_pre
        w_ClO4_pre += (dt_min / 8.0) * (w_ClO4_pre_target - w_ClO4_pre)
        w_Mg_pre += (dt_min / 8.0) * (w_Mg_pre_target - w_Mg_pre)

        R_0 = (F_303_nom / F_PRE_NOM)
        if use_AIT3105:
            ait3105_pv = sens_AIT3105.read(w_ClO4_pre)
            R_eff = R_0 + (K_TRIM_AIT * (F_303_nom / F303_NOM)) * (ait3105_pv - PFD_MG_CLO4["w_ClO4_pre_nom_ppm"])
        else:
            R_eff = R_0

        F_303_sp = np.clip(F_pre * R_eff, F_303_min, F_303_max)
        if sigma_KNO3_min is not None and not math.isnan(sigma1) and sigma1 < sigma_KNO3_min:
            _scale_ov = max(0.0, min(1.0, sigma1 / max(sigma_KNO3_min, 1e-6)))
            F_303_sp = F_303_min + (F_303_sp - F_303_min) * _scale_ov
        pid_FIRC3103.sp = F_303_sp
        valve_cmd = pid_FIRC3103.step(sens_FIRC3103.read(F_303_actual), dt_min)
        F_303_actual += (dt_min / 0.133) * (valve_cmd - F_303_actual)

        F_1 = F_pre + F_303_actual
        w_ClO4_1 = (F_pre * w_ClO4_pre + F_303_actual * PFD_MG_CLO4["w_ClO4_303_ppm"]) / F_1
        w_Mg_1 = (F_pre * w_Mg_pre + F_303_actual * PFD_MG_CLO4["w_Mg_303_ppm"]) / F_1

        # --- Control de temperatura en cascada: TIR 3101/3201 (maestro) -> PIRCAL 3101/3201 (esclavo) ---
        if temp_cascade:
            P_vac1_sp = pid_TP1.step(sens_TIR3101.read(T1), dt_min)
            P_vac2_sp = pid_TP2.step(sens_TIR3201.read(T2), dt_min)
        else:
            # Operación actual sin automatizar: operador deja fija la consigna de vacío en PIRCAL
            P_vac1_sp = P1_sp_manual
            P_vac2_sp = P2_sp_manual

        dP_ext = vac_dist_bar if 60.0 <= t < 180.0 else 0.0   # Perturbación de vacío (ej. falla de condensador/eyector)
        if use_slave_PIRCAL:
            pid_PIR1.sp, pid_PIR2.sp = P_vac1_sp, P_vac2_sp
            P_vac1 += (dt_min / 0.25) * (pid_PIR1.step(P_vac1, dt_min) + dP_ext - P_vac1)
            P_vac2 += (dt_min / 0.25) * (pid_PIR2.step(P_vac2, dt_min) + dP_ext - P_vac2)
        else:
            P_vac1, P_vac2 = P_vac1_sp + dP_ext, P_vac2_sp + dP_ext

        if density_cascade:
            pid_LIC1.sp = pid_DIR1.step(sens_DIR3101.read(xS1), dt_min)
            pid_LIC2.sp = pid_DIR2.step(sens_DIR3201.read(xS2), dt_min)
        F_6 = pid_LIC1.step(sens_LIC1.read(L1), dt_min)
        F_11 = pid_LIC2.step(sens_LIC2.read(L2), dt_min)
        M1 += (F_1 - F_VAPOR_A3110 - F_PERDIDAS_A3110 - F_6) * dt_min / 60.0
        M2 += (F_6 - F_11) * dt_min / 60.0
        L1, L2 = M1 / M1_nom, M2 / M2_nom
        alpha_purge = pid_AIC3522.step(sens_AIC3522.read(C_ClO4_B3520), dt_min) if use_AIC3522 else alpha_nom

        T1_eq = vac_T(P_vac1, 1) + 0.45 * (T_in_1 - 70.0)
        T2_eq = vac_T(P_vac2, 2) + 0.40 * (T1 - T1_sp_C) + (1.1 if t >= 25.0 else 0.0)
        tau1_T, tau2_T = 4.5, 1.8
        v_T1 += ((T1_eq - T1 - (tau1_T + tau2_T) * v_T1) / (tau1_T * tau2_T)) * dt_min
        v_T2 += ((T2_eq - T2 - (tau1_T + tau2_T) * v_T2) / (tau1_T * tau2_T)) * dt_min
        T1 += v_T1 * dt_min
        T2 += v_T2 * dt_min

        dil_effect = -0.0004 * (F_303_actual - F_303_nom)
        xS1_eq = 0.130 - 4.5e-4 * (F_6 - 390.23) - 0.003 * (T1 - 55.0) + dil_effect + (0.009 if t >= 25.0 else 0.0)
        xS1_eq += LEVEL["xS_level_gain"] * 0.130 * (L1 - 1.0)
        xS2_eq = 0.200 + 0.75 * (xS1 - 0.130) - 4.5e-4 * (F_11 - 390.23) - 0.0035 * (T2 - 40.0) + (0.008 if t >= 25.0 else 0.0)
        xS2_eq += LEVEL["xS_level_gain"] * 0.200 * (L2 - 1.0)
        xS1 += (dt_min / 9.0) * (xS1_eq - xS1)
        xS2 += (dt_min / 9.0) * (xS2_eq - xS2)

        # --- Actualización mecanicista de d50 y concentraciones de KNO3 ---
        if k % n_upd == 0:
            try:
                r1n, r2n, _, _ = _ref_nominal()
                m1, m2, sigma1, sigma2, C_KNO3_in1, C_KNO3_1, C_KNO3_2 = _cadena_d50_y_kno3(
                    T1, T2, M1 / max(F_6, 1.0), M2 / max(F_11, 1.0), F_pre, F_303_actual
                )
                if m1 > 0.0 and m2 > 0.0:
                    d50_k1, d50_k2 = m1 / r1n, m2 / r2n
            except (ValueError, RuntimeError):
                pass
        s2 = D50_2N / 185.0
        d50_1_eq = D50_1N * d50_k1
        d50_2_eq = D50_2N * d50_k2 + s2 * (180.0 * (xS2 - 0.200) + 0.35 * (390.23 - F_11))
        d50_1 += (dt_min / GRANULO["tau_d50_min"]) * (d50_1_eq - d50_1)
        d50_2 += (dt_min / GRANULO["tau_d50_min"]) * (d50_2_eq - d50_2)
        d50_floor = GRANULO["d50_floor_frac"] * D50_2N

        C_ClO4_in_eq = 4.00 * (w_ClO4_1 / 3468.0) ** 1.45 * (0.22 / max(alpha_purge, 0.05)) ** 0.50
        C_Mg_in_eq = PFD_MG_CLO4["C_Mg_MLK_lab_g_L"] * (w_Mg_1 / 9134.0) * (0.22 / max(alpha_purge, 0.05)) ** 0.35
        C_ClO4_B3520 += (dt_min / 24.0) * (C_ClO4_in_eq - C_ClO4_B3520)
        C_Mg_B3520 += (dt_min / 24.0) * (C_Mg_in_eq - C_Mg_B3520)

        C_sat_eff_b3520 = max(C_ClO4_sat_g_L + T2_sat_slope_g_L_C * (T2 - 40.0), 1.0)
        coprecip_ppm = max(C_ClO4_B3520 - C_sat_eff_b3520, 0.0) * 82.0
        moisture_17 = 0.050 * (D50_2N / max(d50_2, d50_floor)) ** 0.65
        w_ClO4_lav_3000 = PFD_MG_CLO4["wL_ClO4_lav_3000_ppm"] * (C_ClO4_B3520 / 4.00)
        w_Mg_lav_3000 = PFD_MG_CLO4["wL_Mg_lav_3000_ppm"] * (C_Mg_B3520 / PFD_MG_CLO4["C_Mg_MLK_lab_g_L"])
        ppm_ClO4_17 = moisture_17 * w_ClO4_lav_3000 + coprecip_ppm
        ppm_Mg_17 = moisture_17 * w_Mg_lav_3000

        rem_eff_6000 = 1.0 - (1.0 - 0.899) * (D50_2N / max(d50_2, d50_floor)) ** 0.85
        w_ClO4_ML_ref_eq = PFD_MG_CLO4["w_ClO4_234_ppm"] * (ppm_ClO4_17 / 203.5)
        w_Mg_ML_ref_eq = PFD_MG_CLO4["w_Mg_234_ppm"] * (ppm_Mg_17 / 537.4)
        w_ClO4_ML_ref += (dt_min / 30.0) * (w_ClO4_ML_ref_eq - w_ClO4_ML_ref)
        w_Mg_ML_ref += (dt_min / 30.0) * (w_Mg_ML_ref_eq - w_Mg_ML_ref)
        ppm_superficial_ref = (moisture_17 * w_ClO4_lav_3000) * (1.0 - rem_eff_6000) * (w_ClO4_ML_ref / 738.0) ** 0.4
        ppm_ClO4_final_6000 = ppm_superficial_ref + 0.80 * coprecip_ppm
        ppm_Mg_final_6000 = ppm_Mg_17 * (1.0 - rem_eff_6000) * (w_Mg_ML_ref / 2397.0) ** 0.4

        hist.append({
            "t_min": t, "T1_C": T1, "T2_C": T2, "P_vac1_bar": P_vac1, "P_vac2_bar": P_vac2,
            "xS1": xS1, "xS2": xS2, "F_6_t_h": F_6, "F_11_t_h": F_11,
            "F_pre_t_h": F_pre, "w_ClO4_pre_ppm": w_ClO4_pre, "w_ClO4_1_ppm": w_ClO4_1,
            "w_Mg_pre_ppm": w_Mg_pre, "w_Mg_1_ppm": w_Mg_1, "C_Mg_B3520_g_L": C_Mg_B3520,
            "dMass_A3110_t_h": F_1 - F_VAPOR_A3110 - F_PERDIDAS_A3110 - F_6,
            "dMass_A3210_t_h": F_6 - F_11, "L1": L1, "L2": L2, "M1_t": M1, "M2_t": M2,
            "L1_sp": pid_LIC1.sp, "L2_sp": pid_LIC2.sp,
            "R_eff": R_eff, "F_303_sp_t_h": F_303_sp, "F_303_actual_t_h": F_303_actual,
            "C_ClO4_B3520_g_L": C_ClO4_B3520, "alpha_purge_pct": 100.0 * alpha_purge,
            "d50_1_um": d50_1, "d50_2_um": d50_2, "sigma1": sigma1, "sigma2": sigma2,
            "level1_pct": LEVEL["level_sp_pct"] * L1, "level2_pct": LEVEL["level_sp_pct"] * L2,
            "ppm_ClO4_crudo_17": ppm_ClO4_17, "ppm_ClO4_final_6000": ppm_ClO4_final_6000,
            "ppm_Mg_crudo_17": ppm_Mg_17, "ppm_Mg_final_6000": ppm_Mg_final_6000, "P_vac1_sp_bar": P_vac1_sp, "P_vac2_sp_bar": P_vac2_sp,
            "C_KNO3_in1_kg_m3": C_KNO3_in1, "C_KNO3_1_kg_m3": C_KNO3_1, "C_KNO3_2_kg_m3": C_KNO3_2,
        })
    return pd.DataFrame(hist)

# === FUNCIONES CENTRALIZADAS: MAGNESIO (Mg2+), RECIRCULACIÓN B3520, FLUJO ÓPTIMO Y ROBUSTEZ ===

def simular_planta_agua_dilucion_magnesio(
    strategy="AIT3105_and_Mg_trim",   # "ratio_FFIC3102", "high_water_manual", "AIT3105_only", "AIT3105_and_Mg_trim"
    recycle_mode="no_recycle_actual", # "no_recycle_actual", "fixed_recycle", "smart_AIC3522"
    include_noise=True,
    theta_AIT_min=10.0,
    duration_min=360.0,
    dt_min=0.05,
    F_303_nom=F303_NOM, F_303_min=12.0, F_303_max=50.0,
):
    """Simula el aporte del agua de dilución (F_303) y trim de Mg2+ bajo ruido coloreado de Ornstein-Uhlenbeck."""
    n_steps = int(duration_min / dt_min)
    rng = np.random.default_rng(101)
    phi = np.exp(-dt_min / 8.0)

    def gen_ou(sigma):
        if not include_noise:
            return np.zeros(n_steps)
        e = rng.standard_normal(n_steps)
        x = np.zeros(n_steps)
        x[0] = e[0]
        for i in range(1, n_steps):
            x[i] = phi * x[i - 1] + np.sqrt(1.0 - phi**2) * e[i]
        return sigma * x

    n_F, n_T, n_Cl, n_Mg, n_V = gen_ou(0.015), gen_ou(0.45), gen_ou(0.020), gen_ou(0.025), gen_ou(0.008)

    w_ClO4_pre, w_Mg_pre = 3714.1, 8200.0
    w_ClO4_1, w_Mg_1 = 3468.0, 7650.0
    C_ClO4_A3110, C_Mg_A3110 = 3.65, 8.10
    C_ClO4_A3210, C_Mg_A3210 = 3.95, 8.95
    C_ClO4_B3520, C_Mg_B3520 = 4.00, 9.10
    T1, T2 = 55.0, 40.0
    P_vac1, P_vac2 = VAC["P1_nom"], VAC["P2_nom"]
    xS1, xS2 = 0.130, 0.200
    d50_1, d50_2 = 145.0, 185.0
    w_ClO4_ML_ref = 738.0
    F_303_actual = F_303_nom
    M_KNO3_prod = 67.5 if recycle_mode == "no_recycle_actual" else 74.5

    ns = 1.0 if include_noise else 0.0
    s_TIR1 = DiscreteFilteredSensor(1.0, 0.4, dt_min, T1, noise_std=0.05 * ns, seed=11)
    s_TIR2 = DiscreteFilteredSensor(1.0, 0.4, dt_min, T2, noise_std=0.05 * ns, seed=12)
    s_DIR1 = DiscreteFilteredSensor(0.6, 0.3, dt_min, xS1, resolution=0.0002, noise_std=0.0003 * ns, seed=13)
    s_DIR2 = DiscreteFilteredSensor(0.6, 0.3, dt_min, xS2, resolution=0.0002, noise_std=0.0003 * ns, seed=14)
    s_AIT3105 = DiscreteFilteredSensor(theta_AIT_min, 2.0, dt_min, w_ClO4_pre, noise_std=18.0 * ns, seed=15)
    s_AIT_Mg = DiscreteFilteredSensor(theta_AIT_min, 2.0, dt_min, w_Mg_pre, noise_std=35.0 * ns, seed=16)
    s_AIC3522 = DiscreteFilteredSensor(10.0, 2.0, dt_min, C_ClO4_B3520, noise_std=0.025 * ns, seed=17)
    s_FIRC3103 = DiscreteFilteredSensor(0.10, 0.08, dt_min, F_303_actual, noise_std=0.15 * ns, seed=18)

    pid_TIR1 = CommercialPID(0.0055 * VAC["Kc_scale1"], 9.0, 0.4, 55.0, VAC["P1_nom"], *VAC["P1_lim"], beta=0.5)
    pid_TIR2 = CommercialPID(0.0055 * VAC["Kc_scale2"], 9.0, 0.4, 40.0, VAC["P2_nom"], *VAC["P2_lim"], beta=0.5)
    pid_PIR1 = CommercialPID(1.5, 0.3, 0.0, VAC["P1_nom"], VAC["P1_nom"], *VAC["P1_lim"])
    pid_PIR2 = CommercialPID(1.5, 0.3, 0.0, VAC["P2_nom"], VAC["P2_nom"], *VAC["P2_lim"])
    pid_DIR1 = CommercialPID(-650.0, 28.0, 0.0, 0.130, 390.23, 250.0, 520.0)
    pid_DIR2 = CommercialPID(-650.0, 28.0, 0.0, 0.200, 390.23, 250.0, 520.0)
    pid_FIRC3103 = CommercialPID(1.30, 0.40, 0.0, F_303_nom, F_303_nom, F_303_min, F_303_max)
    pid_AIC3522 = CommercialPID(-0.42, 20.0, 0.0, 3.92, 0.25, 0.12, 1.00)

    R_0 = (F_303_nom / F_PRE_NOM)
    hist = []

    for k in range(n_steps):
        t = k * dt_min
        F_208_base = 356.85 * (1.10 if 25.0 <= t < 105.0 else (0.93 if 250.0 <= t < 295.0 else 1.0))
        F_208 = F_208_base * (1.0 + n_F[k])
        T_in_1 = 70.0 + (3.5 if 25.0 <= t < 125.0 else 0.0) + n_T[k]
        w_ClO4_208 = (3892.0 + (520.0 if t >= 75.0 else 0.0)) * (1.0 + n_Cl[k])
        w_Mg_208 = (8200.0 * (1.42 if t >= 155.0 else 1.0)) * (1.0 + n_Mg[k])
        valve_gain = (0.82 if 230.0 <= t < 285.0 else 1.0) * (1.0 + n_V[k])
        F_234 = 21.33

        if recycle_mode == "no_recycle_actual":
            alpha_purge, F_rec = 1.00, 0.0
        elif recycle_mode == "fixed_recycle":
            alpha_purge, F_rec = 0.25, 80.0 * 0.75
        else:
            d_Mg_b3520 = max((C_Mg_B3520 - 9.10) / 9.10, 0.0)
            pid_AIC3522.sp = 3.92 - 0.45 * d_Mg_b3520
            alpha_purge = pid_AIC3522.step(s_AIC3522.read(C_ClO4_B3520), dt_min)
            F_rec = 80.0 * (1.0 - alpha_purge)

        F_pre = F_208 + F_234 + F_rec
        w_ClO4_pre += (dt_min / 8.0) * ((F_208 * w_ClO4_208 + F_234 * w_ClO4_ML_ref + F_rec * (C_ClO4_B3520 * 815.0)) / F_pre - w_ClO4_pre)
        w_Mg_pre += (dt_min / 8.0) * ((F_208 * w_Mg_208 + F_234 * 1200.0 + F_rec * (C_Mg_B3520 * 815.0)) / F_pre - w_Mg_pre)

        ait_cl_pv = s_AIT3105.read(w_ClO4_pre)
        ait_mg_pv = s_AIT_Mg.read(w_Mg_pre)

        if strategy == "ratio_FFIC3102":
            R_eff = R_0
        elif strategy == "high_water_manual":
            R_eff = 0.115
        elif strategy == "AIT3105_only":
            R_eff = R_0 + (K_TRIM_AIT * (F_303_nom / F303_NOM)) * max(ait_cl_pv - 3714.1, 0.0)
        else:
            d_mg_in = max((ait_mg_pv - 8200.0) / 8200.0, 0.0)
            R_eff = R_0 + (K_TRIM_AIT * (F_303_nom / F303_NOM)) * max(ait_cl_pv - 3714.1, 0.0) + (0.065 * (F_303_nom / F303_NOM)) * d_mg_in

        F_303_sp = np.clip(F_pre * R_eff, F_303_min, F_303_max)
        pid_FIRC3103.sp = F_303_sp
        v_cmd = pid_FIRC3103.step(s_FIRC3103.read(F_303_actual), dt_min)
        F_303_actual += (dt_min / 0.133) * (valve_gain * v_cmd - F_303_actual)

        F_1 = F_pre + F_303_actual
        w_ClO4_1 = (F_pre * w_ClO4_pre + F_303_actual * 36.0) / F_1
        w_Mg_1 = (F_pre * w_Mg_pre + F_303_actual * 10.0) / F_1

        pid_PIR1.sp = pid_TIR1.step(s_TIR1.read(T1), dt_min)
        pid_PIR2.sp = pid_TIR2.step(s_TIR2.read(T2), dt_min)
        P_vac1 += (dt_min / 0.25) * (pid_PIR1.step(P_vac1, dt_min) - P_vac1)
        P_vac2 += (dt_min / 0.25) * (pid_PIR2.step(P_vac2, dt_min) - P_vac2)

        T1 += (dt_min / 5.5) * (vac_T(P_vac1, 1) + 0.40 * (T_in_1 - 70.0) - 0.025 * (F_303_actual - F_303_nom) - T1)
        T2 += (dt_min / 5.5) * (vac_T(P_vac2, 2) + 0.35 * (T1 - 55.0) - T2)

        F_6 = pid_DIR1.step(s_DIR1.read(xS1), dt_min)
        F_11 = pid_DIR2.step(s_DIR2.read(xS2), dt_min)

        xS1 += (dt_min / 9.0) * (0.130 - 4.5e-4 * (F_6 - 390.23) - 0.003 * (T1 - 55.0) - 0.00040 * (F_303_actual - F_303_nom) - xS1)
        xS2 += (dt_min / 9.0) * (0.200 + 0.70 * (xS1 - 0.130) - 4.5e-4 * (F_11 - 390.23) - 0.0035 * (T2 - 40.0) - xS2)

        rec_factor = (1.0 / max(alpha_purge, 0.12)) ** 0.18
        C_Mg_A3110 += (dt_min / 11.0) * (8.10 * (w_Mg_1 / 7650.0) - C_Mg_A3110)
        C_ClO4_A3110 += (dt_min / 11.0) * (3.65 * (w_ClO4_1 / 3468.0) - C_ClO4_A3110)
        C_Mg_A3210 += (dt_min / 13.0) * (8.95 * (C_Mg_A3110 / 8.10) - C_Mg_A3210)
        C_ClO4_A3210 += (dt_min / 13.0) * (3.95 * (C_ClO4_A3110 / 3.65) ** 1.18 - C_ClO4_A3210)
        C_Mg_B3520 += (dt_min / 16.0) * (9.10 * (C_Mg_A3210 / 8.95) * rec_factor - C_Mg_B3520)
        C_ClO4_B3520 += (dt_min / 16.0) * (4.00 * (C_ClO4_A3210 / 3.95) * rec_factor - C_ClO4_B3520)

        d_Mg_proc = max((C_Mg_A3210 - 8.95) / 8.95, 0.0)
        water_added = max(F_303_actual - F_303_nom, 0.0)
        C_sat_KClO4_40C = 4.38 - 1.15 * d_Mg_proc + 0.042 * water_added

        d50_1 += (dt_min / 14.0) * (145.0 - 25.0 * max((C_Mg_A3110 - 8.10) / 8.10, 0.0) + 0.55 * water_added - d50_1)
        d50_2 += (dt_min / 16.0) * (185.0 * (d50_1 / 145.0) - 28.0 * d_Mg_proc + 0.65 * water_added - d50_2)

        keff_mult = 1.0 + 0.38 * d_Mg_proc
        coprecip_ppm = max(C_ClO4_B3520 - C_sat_KClO4_40C, 0.0) * 85.0
        moisture_17 = 0.050 * (185.0 / max(d50_2, 100.0)) ** 0.65 * (1.0 + 0.12 * d_Mg_proc)
        w_ClO4_lav_3000 = 4070.0 * (C_ClO4_B3520 / 4.00) * keff_mult
        ppm_ClO4_17 = moisture_17 * w_ClO4_lav_3000 + coprecip_ppm

        excess_water = max(F_303_actual - (F_pre * R_0), 0.0)
        M_KNO3_eq = (67.5 + 8.8 * (1.0 - alpha_purge)) * (F_208 / 356.85) - 0.36 * excess_water
        M_KNO3_prod += (dt_min / 15.0) * (M_KNO3_eq - M_KNO3_prod)

        rem_eff_6000 = 1.0 - (1.0 - 0.899) * (185.0 / max(d50_2, 100.0)) ** 0.85
        w_ClO4_ML_ref += (dt_min / 24.0) * (738.0 * (ppm_ClO4_17 / 203.5) - w_ClO4_ML_ref)
        ppm_final_6000 = (moisture_17 * w_ClO4_lav_3000) * (1.0 - rem_eff_6000) * (w_ClO4_ML_ref / 738.0) ** 0.38 + 0.82 * coprecip_ppm

        hist.append({
            "t_min": t, "F_303": F_303_actual, "w_Mg_1": w_Mg_1,
            "C_Mg_A3110": C_Mg_A3110, "C_Mg_A3210": C_Mg_A3210, "C_Mg_B3520": C_Mg_B3520,
            "C_ClO4_B3520": C_ClO4_B3520, "C_sat_KClO4_40C": C_sat_KClO4_40C, "d50_2": d50_2,
            "M_KNO3_t_h": M_KNO3_prod, "ppm_ClO4_final_6000": ppm_final_6000,
        })
    return pd.DataFrame(hist)


def simular_AIT_AIC_por_flujo_agua(
    F_303_target=36.8,
    modo_control="AIT_and_AIC",
    delta_ClO4_ssk=650.0,
    include_noise=True,
    duration_min=320.0,
    dt_min=0.05,
    F_303_nom=F303_NOM, F_303_min=12.0, F_303_max=52.0,
):
    """Evalúa los lazos AIT 3105 y AIC 3522 en función del flujo objetivo de agua F_303 (óptimo 36.8 t/h)."""
    n_steps = int(duration_min / dt_min)
    rng = np.random.default_rng(105)
    phi = np.exp(-dt_min / 8.0)

    def gen_ou(sigma):
        if not include_noise:
            return np.zeros(n_steps)
        e = rng.standard_normal(n_steps)
        x = np.zeros(n_steps)
        x[0] = e[0]
        for i in range(1, n_steps):
            x[i] = phi * x[i - 1] + np.sqrt(1.0 - phi**2) * e[i]
        return sigma * x

    n_F, n_Cl, n_Mg = gen_ou(0.012), gen_ou(0.018), gen_ou(0.020)

    w_ClO4_pre, w_Mg_pre = 3714.1, 8400.0
    C_ClO4_A3110, C_Mg_A3110 = 3.65, 8.15
    C_ClO4_A3210, C_Mg_A3210 = 3.95, 8.95
    C_ClO4_B3520, C_Mg_B3520 = 4.00, 9.10
    v_B3520 = 0.0
    d50_2 = 185.0
    w_ClO4_ML_ref = 738.0
    F_303_actual = F_303_nom
    alpha_purge = 0.25
    M_KNO3_prod = 72.8

    ns = 1.0 if include_noise else 0.0
    s_AIT3105 = DiscreteFilteredSensor(10.0, 2.0, dt_min, w_ClO4_pre, noise_std=15.0 * ns, seed=21)
    s_AIC3522 = DiscreteFilteredSensor(10.0, 2.0, dt_min, C_ClO4_B3520, noise_std=0.02 * ns, seed=22)
    s_FIRC3103 = DiscreteFilteredSensor(0.10, 0.08, dt_min, F_303_actual, noise_std=0.12 * ns, seed=23)

    pid_FIRC3103 = CommercialPID(1.30, 0.40, 0.0, F_303_nom, F_303_nom, F_303_min, F_303_max)
    pid_AIC3522 = CommercialPID(-0.35, 22.0, 0.0, 4.02, 0.25, 0.12, 0.80)

    hist = []
    for k in range(n_steps):
        t = k * dt_min
        F_208 = 356.85 * (1.0 + n_F[k])
        F_234 = 21.33
        w_ClO4_208 = (3892.0 + (delta_ClO4_ssk if t >= 45.0 else 0.0)) * (1.0 + n_Cl[k])
        w_Mg_208 = (8400.0 * (1.32 if t >= 115.0 else 1.0)) * (1.0 + n_Mg[k])

        aic_pv = s_AIC3522.read(C_ClO4_B3520)
        alpha_purge = pid_AIC3522.step(aic_pv, dt_min) if modo_control == "AIT_and_AIC" else 0.25

        F_rec = 80.0 * (1.0 - alpha_purge)
        F_pre = F_208 + F_234 + F_rec

        w_ClO4_pre += (dt_min / 8.0) * ((F_208 * w_ClO4_208 + F_234 * w_ClO4_ML_ref + F_rec * (C_ClO4_B3520 * 815.0)) / F_pre - w_ClO4_pre)
        w_Mg_pre += (dt_min / 8.0) * ((F_208 * w_Mg_208 + F_234 * 1200.0 + F_rec * (C_Mg_B3520 * 815.0)) / F_pre - w_Mg_pre)

        ait_pv = s_AIT3105.read(w_ClO4_pre)

        if t < 45.0:
            F_303_sp = F_303_nom
        else:
            factor_ait = np.clip((ait_pv - 3714.1) / max(delta_ClO4_ssk * 0.72, 1.0), 0.0, 1.15)
            F_303_sp = np.clip(F_303_nom + (F_303_target - F_303_nom) * factor_ait, F_303_min, F_303_max)

        pid_FIRC3103.sp = F_303_sp
        v_cmd = pid_FIRC3103.step(s_FIRC3103.read(F_303_actual), dt_min)
        F_303_actual += (dt_min / 0.133) * (v_cmd - F_303_actual)

        F_1 = F_pre + F_303_actual
        w_ClO4_1 = (F_pre * w_ClO4_pre + F_303_actual * 36.0) / F_1
        w_Mg_1 = (F_pre * w_Mg_pre + F_303_actual * 10.0) / F_1

        tau_scale = 405.3 / max(F_1, 300.0)
        C_Mg_A3110 += (dt_min / (10.0 * tau_scale)) * (8.15 * (w_Mg_1 / 7650.0) - C_Mg_A3110)
        C_ClO4_A3110 += (dt_min / (10.0 * tau_scale)) * (3.65 * (w_ClO4_1 / 3468.0) - C_ClO4_A3110)

        C_Mg_A3210 += (dt_min / (12.0 * tau_scale)) * (8.95 * (C_Mg_A3110 / 8.15) - C_Mg_A3210)
        C_ClO4_A3210 += (dt_min / (12.0 * tau_scale)) * (3.95 * (C_ClO4_A3110 / 3.65) ** 1.25 - C_ClO4_A3210)

        rec_factor = (0.25 / max(alpha_purge, 0.10)) ** 0.24
        C_ClO4_B3520_eq = 4.00 * (C_ClO4_A3210 / 3.95) * rec_factor
        tau1_b, tau2_b = 12.0 * tau_scale, 4.0 * tau_scale
        accel_b = (C_ClO4_B3520_eq - C_ClO4_B3520 - (tau1_b + tau2_b) * v_B3520) / (tau1_b * tau2_b)
        v_B3520 += accel_b * dt_min
        C_ClO4_B3520 += v_B3520 * dt_min
        C_Mg_B3520 += (dt_min / tau1_b) * (9.10 * (C_Mg_A3210 / 8.95) * (rec_factor ** 0.6) - C_Mg_B3520)

        d_Mg_proc = max((C_Mg_A3210 - 8.95) / 8.95, 0.0)
        water_delta = F_303_actual - F_303_nom
        C_sat_KClO4_40C = 4.02 - 1.12 * d_Mg_proc + 0.036 * water_delta

        d50_2_eq = 185.0 - 26.0 * d_Mg_proc + 0.60 * water_delta
        d50_2 += (dt_min / 15.0) * (d50_2_eq - d50_2)

        keff_mult = 1.0 + 0.38 * d_Mg_proc
        coprecip_ppm = max(C_ClO4_B3520 - C_sat_KClO4_40C, 0.0) * 125.0
        moisture_17 = 0.050 * (185.0 / max(d50_2, 105.0)) ** 0.65 * (1.0 + 0.12 * d_Mg_proc)
        w_ClO4_lav_3000 = 4070.0 * (C_ClO4_B3520 / 4.00) * keff_mult
        ppm_ClO4_17 = moisture_17 * w_ClO4_lav_3000 + coprecip_ppm

        excess_water = max(F_303_actual - F_303_nom, 0.0)
        purge_loss = 10.5 * max(alpha_purge - 0.25, 0.0)
        M_KNO3_eq = 73.5 - 0.36 * excess_water - purge_loss
        M_KNO3_prod += (dt_min / 14.0) * (M_KNO3_eq - M_KNO3_prod)

        rem_eff_6000 = 1.0 - (1.0 - 0.899) * (185.0 / max(d50_2, 105.0)) ** 0.85
        w_ClO4_ML_ref += (dt_min / 22.0) * (738.0 * (ppm_ClO4_17 / 203.5) - w_ClO4_ML_ref)
        ppm_final_6000 = (moisture_17 * w_ClO4_lav_3000) * (1.0 - rem_eff_6000) * (w_ClO4_ML_ref / 738.0) ** 0.38 + 0.85 * coprecip_ppm

        hist.append({
            "t_min": t, "F_303": F_303_actual, "w_ClO4_1": w_ClO4_1, "ait_pv": ait_pv,
            "C_ClO4_B3520": C_ClO4_B3520, "C_sat_KClO4": C_sat_KClO4_40C,
            "alpha_purge_pct": 100.0 * alpha_purge, "M_KNO3_t_h": M_KNO3_prod,
            "ppm_ClO4_final_6000": ppm_final_6000, "d50_2": d50_2,
        })
    return pd.DataFrame(hist)


def simular_robustez_parametros(
    k_g_mult=1.0,
    k_b_mult=1.0,
    Keff_mult=1.0,
    tau_3000_mult=1.0,
    control_active=True,
    duration_min=320.0,
    dt_min=0.05,
    seed=101,
    F_303_nom=F303_NOM, F_303_min=12.0, F_303_max=50.0,
):
    """Evalúa la robustez del control PID frente a incertidumbre paramétrica (L-Alanina vs KNO3 real)."""
    n_steps = int(duration_min / dt_min)
    rng = np.random.default_rng(seed)
    phi = np.exp(-dt_min / 8.0)

    def gen_ou(sigma):
        e = rng.standard_normal(n_steps)
        x = np.zeros(n_steps)
        x[0] = e[0]
        for i in range(1, n_steps):
            x[i] = phi * x[i - 1] + np.sqrt(1.0 - phi**2) * e[i]
        return sigma * x

    n_F, n_Cl, n_Mg = gen_ou(0.012), gen_ou(0.018), gen_ou(0.020)
    w_ClO4_pre, w_Mg_pre = 3714.1, 8400.0
    C_ClO4_A3110, C_Mg_A3110 = 3.65, 8.15
    C_ClO4_A3210, C_Mg_A3210 = 3.95, 8.95
    C_ClO4_B3520, C_Mg_B3520 = 4.00, 9.10
    d50_base = 185.0 * (k_g_mult ** 0.28) / (k_b_mult ** 0.14)
    d50_2 = d50_base
    w_ClO4_ML_ref, F_303_actual, alpha_purge = 738.0, F_303_nom, 0.25

    s_AIT3105 = DiscreteFilteredSensor(10.0, 2.0, dt_min, w_ClO4_pre, noise_std=14.0, seed=seed + 1)
    s_AIT_Mg = DiscreteFilteredSensor(10.0, 2.0, dt_min, w_Mg_pre, noise_std=30.0, seed=seed + 2)
    s_AIC3522 = DiscreteFilteredSensor(10.0, 2.0, dt_min, C_ClO4_B3520, noise_std=0.018, seed=seed + 3)
    s_FIRC3103 = DiscreteFilteredSensor(0.10, 0.08, dt_min, F_303_actual, noise_std=0.10, seed=seed + 4)

    pid_FIRC3103 = CommercialPID(1.30, 0.40, 0.0, F_303_nom, F_303_nom, F_303_min, F_303_max)
    pid_AIC3522 = CommercialPID(-0.48, 16.0, 0.0, 4.00, 0.25, 0.12, 0.85)
    R_0 = (F_303_nom / F_PRE_NOM)

    hist = []
    for k in range(n_steps):
        t = k * dt_min
        F_208, F_234 = 356.85 * (1.0 + n_F[k]), 21.33
        w_ClO4_208 = (3892.0 + (620.0 if t >= 45.0 else 0.0)) * (1.0 + n_Cl[k])
        w_Mg_208 = (8400.0 * (1.32 if t >= 115.0 else 1.0)) * (1.0 + n_Mg[k])

        aic_pv = s_AIC3522.read(C_ClO4_B3520)
        if control_active:
            d_Mg_b3520 = max((C_Mg_B3520 - 9.10) / 9.10, 0.0)
            pid_AIC3522.sp = 4.00 - 0.32 * d_Mg_b3520
            alpha_purge = pid_AIC3522.step(aic_pv, dt_min)
        else:
            alpha_purge = 0.25

        F_rec = 80.0 * (1.0 - alpha_purge)
        F_pre = F_208 + F_234 + F_rec
        w_ClO4_pre += (dt_min / 8.0) * ((F_208 * w_ClO4_208 + F_234 * w_ClO4_ML_ref + F_rec * (C_ClO4_B3520 * 815.0)) / F_pre - w_ClO4_pre)
        w_Mg_pre += (dt_min / 8.0) * ((F_208 * w_Mg_208 + F_234 * 1200.0 + F_rec * (C_Mg_B3520 * 815.0)) / F_pre - w_Mg_pre)

        ait_pv, ait_mg_pv = s_AIT3105.read(w_ClO4_pre), s_AIT_Mg.read(w_Mg_pre)
        if control_active:
            d_mg_in = max((ait_mg_pv - 8400.0) / 8400.0, 0.0)
            aic_trim = (0.015 * (F_303_nom / F303_NOM)) * max(aic_pv - 4.00, 0.0)
            R_eff = R_0 + (K_TRIM_AIT * (F_303_nom / F303_NOM)) * max(ait_pv - 3714.1, 0.0) + (0.055 * (F_303_nom / F303_NOM)) * d_mg_in + aic_trim
            F_303_sp = np.clip(F_pre * R_eff, F_303_min, F_303_max)
        else:
            F_303_sp = F_303_nom

        pid_FIRC3103.sp = F_303_sp
        v_cmd = pid_FIRC3103.step(s_FIRC3103.read(F_303_actual), dt_min)
        F_303_actual += (dt_min / 0.133) * (v_cmd - F_303_actual)

        F_1 = F_pre + F_303_actual
        w_ClO4_1 = (F_pre * w_ClO4_pre + F_303_actual * 36.0) / F_1
        w_Mg_1 = (F_pre * w_Mg_pre + F_303_actual * 10.0) / F_1

        tau_scale = (405.3 / max(F_1, 300.0)) * tau_3000_mult
        C_Mg_A3110 += (dt_min / (10.0 * tau_scale)) * (8.15 * (w_Mg_1 / 7650.0) - C_Mg_A3110)
        C_ClO4_A3110 += (dt_min / (10.0 * tau_scale)) * (3.65 * (w_ClO4_1 / 3468.0) - C_ClO4_A3110)
        C_Mg_A3210 += (dt_min / (12.0 * tau_scale)) * (8.95 * (C_Mg_A3110 / 8.15) - C_Mg_A3210)
        C_ClO4_A3210 += (dt_min / (12.0 * tau_scale)) * (3.95 * (C_ClO4_A3110 / 3.65) ** 1.22 - C_ClO4_A3210)

        rec_factor = (0.25 / max(alpha_purge, 0.10)) ** 0.28
        C_ClO4_B3520_eq = 4.00 * ((C_ClO4_A3210 / 3.95) ** (1.05 * (Keff_mult ** 0.3))) * rec_factor
        C_ClO4_B3520 += (dt_min / (14.0 * tau_scale)) * (C_ClO4_B3520_eq - C_ClO4_B3520)
        C_Mg_B3520 += (dt_min / (14.0 * tau_scale)) * (9.10 * (C_Mg_A3210 / 8.95) * (rec_factor ** 0.6) - C_Mg_B3520)

        d_Mg_proc = max((C_Mg_A3210 - 8.95) / 8.95, 0.0)
        water_delta = F_303_actual - F_303_nom
        C_sat_KClO4_40C = 4.18 - 1.05 * d_Mg_proc + 0.044 * water_delta
        d50_2 += (dt_min / (15.0 * tau_3000_mult)) * (d50_base - 22.0 * d_Mg_proc + 0.55 * water_delta - d50_2)

        keff_total = (1.0 + 0.32 * d_Mg_proc) * (Keff_mult ** 0.45)
        coprecip_ppm = max(C_ClO4_B3520 - C_sat_KClO4_40C, 0.0) * 115.0
        moisture_17 = 0.050 * (185.0 / max(d50_2, 110.0)) ** 0.55 * (1.0 + 0.08 * d_Mg_proc)
        w_ClO4_lav_3000 = 4070.0 * (C_ClO4_B3520 / 4.00) * keff_total
        ppm_ClO4_17 = moisture_17 * w_ClO4_lav_3000 + coprecip_ppm

        rem_eff_6000 = 1.0 - (1.0 - 0.899) * (185.0 / max(d50_2, 110.0)) ** 0.65
        w_ClO4_ML_ref += (dt_min / 22.0) * (738.0 * (ppm_ClO4_17 / 203.5) - w_ClO4_ML_ref)
        ppm_final_6000 = (moisture_17 * w_ClO4_lav_3000) * (1.0 - rem_eff_6000) * (w_ClO4_ML_ref / 738.0) ** 0.35 + 0.85 * coprecip_ppm

        hist.append({
            "t_min": t, "F_303": F_303_actual, "error_AIC": pid_AIC3522.last_error,
            "I_term_AIC": pid_AIC3522.I, "P_term_AIC": pid_AIC3522.last_P,
            "alpha_purge_pct": 100.0 * alpha_purge, "ppm_ClO4_final_6000": ppm_final_6000,
        })
    return pd.DataFrame(hist)

def simular_recirculacion_y_magnesio(
    modo_reciclo="sin_reciclo_actual",  # "sin_reciclo_actual", "reciclo_fijo", "reciclo_inteligente"
    use_AIT3105=False,
    hipotesis_mg="combinada",           # "salting_out", "cinetica_particion", "combinada"
    duration_min=360.0,
    dt_min=0.05,
    F_303_nom=F303_NOM, F_303_min=12.0, F_303_max=42.0,
    alpha0=0.25, k_trim_ait=None, k_trim_mg=0.018, k_trim_sat=0.0, margen_sat_gL=0.15,
):
    """Evalúa la recirculación B3520 -> A3110 y las 3 hipótesis de interacción Mg2+ / ClO4- con datos PFD y Base de datos.xlsx.

    alpha0 : valor inicial/bias de alpha_purge del modo inteligente (0.25 = arranque con reciclo; 1.0 = parte de la operación actual sin
        reciclo, sin transitorio de arranque).
    k_trim_ait, k_trim_mg : ganancias del trim de dilución por ClO4 (AIT 3105) y por Mg; k_trim_ait=None usa K_TRIM_AIT.
    k_trim_sat : trim ADICIONAL de la razón de dilución [1/(g/L)] por cada g/L que C_ClO4 supera (C_sat_eff - margen_sat_gL).
        0.0 reproduce el comportamiento original. Da autoridad al lazo cuando la purga está saturada (alpha=1).
    """
    n_steps = int(duration_min / dt_min)
    w_ClO4_pre = PFD_MG_CLO4["w_ClO4_pre_nom_ppm"]
    w_Mg_pre = PFD_MG_CLO4["w_Mg_pre_nom_ppm"]
    T1, T2 = 55.0, 40.0
    P_vac1, P_vac2 = VAC["P1_nom"], VAC["P2_nom"]
    d50_2 = 185.0
    C_ClO4_B3520 = 3.85
    C_Mg_B3520 = 9.20                  # Fracción porcentual en peso líquido x10 (equiv. 31.03 g/L en Base de datos.xlsx)
    k_gL_Mg = PFD_MG_CLO4["C_Mg_MLK_lab_g_L"] / 9.20
    w_ClO4_ML_ref = PFD_MG_CLO4["w_ClO4_234_ppm"]
    w_Mg_ML_ref = PFD_MG_CLO4["w_Mg_234_ppm"]
    F_303_actual = F_303_nom
    M_KNO3 = 66.5 if modo_reciclo in ("sin_reciclo_actual", "no_recycle_actual") else 74.0

    s_TIR1 = DiscreteFilteredSensor(1.0, 0.5, dt_min, T1)
    s_TIR2 = DiscreteFilteredSensor(1.0, 0.5, dt_min, T2)
    s_AIT3105 = DiscreteFilteredSensor(10.0, 2.0, dt_min, w_ClO4_pre)
    s_AIC3522 = DiscreteFilteredSensor(10.0, 2.0, dt_min, C_ClO4_B3520)
    s_FIRC3103 = DiscreteFilteredSensor(0.10, 0.08, dt_min, F_303_actual)

    pid_TIR1 = CommercialPID(0.0055 * VAC["Kc_scale1"], 9.0, 0.4, 55.0, VAC["P1_nom"], *VAC["P1_lim"])
    pid_TIR2 = CommercialPID(0.0055 * VAC["Kc_scale2"], 9.0, 0.4, 40.0, VAC["P2_nom"], *VAC["P2_lim"])
    pid_PIR1 = CommercialPID(1.5, 0.3, 0.0, VAC["P1_nom"], VAC["P1_nom"], *VAC["P1_lim"])
    pid_PIR2 = CommercialPID(1.5, 0.3, 0.0, VAC["P2_nom"], VAC["P2_nom"], *VAC["P2_lim"])
    pid_FIRC3103 = CommercialPID(1.25, 0.45, 0.0, F_303_nom, F_303_nom, F_303_min, F_303_max)
    pid_AIC3522 = CommercialPID(-0.38, 22.0, 0.0, 3.95, alpha0, 0.12, 1.00)
    k_ait = K_TRIM_AIT if k_trim_ait is None else k_trim_ait

    hist = []
    for k in range(n_steps):
        t = k * dt_min
        F_208, F_234 = 356.85, 21.33
        w_ClO4_208 = PFD_MG_CLO4["w_ClO4_208_ppm"] + (550.0 if t >= 40.0 else 0.0)
        # Escalon de Mg2+ en t=140 min (+35%, pasa de 32.1 g/L a 43.3 g/L, dentro del rango max=50.0 g/L de Base de datos.xlsx)
        w_Mg_208 = PFD_MG_CLO4["w_Mg_208_ppm"] * (1.35 if t >= 140.0 else 1.0)

        if modo_reciclo in ("sin_reciclo_actual", "no_recycle_actual"):
            alpha_purge, F_rec_B3520 = 1.00, 0.0
        elif modo_reciclo in ("reciclo_fijo", "fixed_recycle"):
            alpha_purge = 0.25
            F_rec_B3520 = 85.0 * (1.0 - alpha_purge)
        else:
            delta_Mg_sp = max((C_Mg_B3520 - 9.20) / 9.20, 0.0)
            pid_AIC3522.sp = 3.95 - 0.55 * delta_Mg_sp
            alpha_purge = pid_AIC3522.step(s_AIC3522.read(C_ClO4_B3520), dt_min)
            F_rec_B3520 = 85.0 * (1.0 - alpha_purge)

        F_pre = F_208 + F_234 + F_rec_B3520
        w_ClO4_rec = C_ClO4_B3520 * (PFD_MG_CLO4["wL_ClO4_lav_3000_ppm"] / 4.00)
        w_Mg_rec = C_Mg_B3520 * (PFD_MG_CLO4["w_Mg_MLK_v6_ppm"] / 9.20)
        w_ClO4_pre_eq = (F_208 * w_ClO4_208 + F_234 * w_ClO4_ML_ref + F_rec_B3520 * w_ClO4_rec) / F_pre
        w_Mg_pre_eq = (F_208 * w_Mg_208 + F_234 * w_Mg_ML_ref + F_rec_B3520 * w_Mg_rec) / F_pre
        w_ClO4_pre += (dt_min / 8.0) * (w_ClO4_pre_eq - w_ClO4_pre)
        w_Mg_pre += (dt_min / 8.0) * (w_Mg_pre_eq - w_Mg_pre)

        R_0 = (F_303_nom / F_PRE_NOM)
        if use_AIT3105:
            ait_pv = s_AIT3105.read(w_ClO4_pre)
            delta_Mg_trim = max((w_Mg_pre - PFD_MG_CLO4["w_Mg_pre_nom_ppm"]) / PFD_MG_CLO4["w_Mg_pre_nom_ppm"], 0.0)
            R_eff = R_0 + (k_ait * (F_303_nom / F303_NOM)) * (ait_pv - PFD_MG_CLO4["w_ClO4_pre_nom_ppm"]) + (k_trim_mg * (F_303_nom / F303_NOM)) * delta_Mg_trim
            if k_trim_sat > 0.0:
                _csat_est = 4.50 - (0.85 * max((C_Mg_B3520 - 9.20) / 9.20, 0.0) if hipotesis_mg in ("salting_out", "combinada", "combined") else 0.0)
                R_eff += k_trim_sat * max(C_ClO4_B3520 - (_csat_est - margen_sat_gL), 0.0)
        else:
            R_eff = R_0

        F_303_sp = np.clip(F_pre * R_eff, F_303_min, F_303_max)
        pid_FIRC3103.sp = F_303_sp
        v_cmd = pid_FIRC3103.step(s_FIRC3103.read(F_303_actual), dt_min)
        F_303_actual += (dt_min / 0.133) * (v_cmd - F_303_actual)

        F_1 = F_pre + F_303_actual
        w_ClO4_1 = (F_pre * w_ClO4_pre + F_303_actual * PFD_MG_CLO4["w_ClO4_303_ppm"]) / F_1
        w_Mg_1 = (F_pre * w_Mg_pre + F_303_actual * PFD_MG_CLO4["w_Mg_303_ppm"]) / F_1

        pid_PIR1.sp = pid_TIR1.step(s_TIR1.read(T1), dt_min)
        pid_PIR2.sp = pid_TIR2.step(s_TIR2.read(T2), dt_min)
        P_vac1 += (dt_min / 0.25) * (pid_PIR1.step(P_vac1, dt_min) - P_vac1)
        P_vac2 += (dt_min / 0.25) * (pid_PIR2.step(P_vac2, dt_min) - P_vac2)
        T1 += (dt_min / 5.5) * (vac_T(P_vac1, 1) - T1)
        T2 += (dt_min / 5.5) * (vac_T(P_vac2, 2) + 0.35 * (T1 - 55.0) - T2)

        rec_factor = (1.0 / max(alpha_purge, 0.12)) ** 0.28
        C_ClO4_eq = 3.85 * (w_ClO4_1 / PFD_MG_CLO4["w_ClO4_1_nom_ppm"]) ** 1.35 * rec_factor
        C_Mg_eq = 9.20 * (w_Mg_1 / PFD_MG_CLO4["w_Mg_1_nom_ppm"]) * rec_factor
        C_ClO4_B3520 += (dt_min / 22.0) * (C_ClO4_eq - C_ClO4_B3520)
        C_Mg_B3520 += (dt_min / 22.0) * (C_Mg_eq - C_Mg_B3520)

        d_Mg = max((C_Mg_B3520 - 9.20) / 9.20, 0.0)
        salting = 0.85 * d_Mg if hipotesis_mg in ("salting_out", "combinada", "combined") else 0.0
        C_sat_eff = 4.50 - salting

        keff_mult = (1.0 + 0.45 * d_Mg) if hipotesis_mg in ("cinetica_particion", "kinetic_partition", "combinada", "combined") else 1.0
        d50_eq = 185.0 - (28.0 * d_Mg if hipotesis_mg in ("cinetica_particion", "kinetic_partition", "combinada", "combined") else 0.0)
        d50_2 += (dt_min / 18.0) * (d50_eq - d50_2)

        coprecip_ppm = max(C_ClO4_B3520 - C_sat_eff, 0.0) * 85.0
        moisture_17 = 0.050 * (185.0 / max(d50_2, 90.0)) ** 0.65
        w_ClO4_lav = PFD_MG_CLO4["wL_ClO4_lav_3000_ppm"] * (C_ClO4_B3520 / 4.00) * keff_mult
        w_Mg_lav = PFD_MG_CLO4["wL_Mg_lav_3000_ppm"] * (C_Mg_B3520 / 9.20)
        ppm_17 = moisture_17 * w_ClO4_lav + coprecip_ppm
        ppm_Mg_17 = moisture_17 * w_Mg_lav

        water_loss = 0.42 * max(F_303_actual - F_303_nom, 0.0)
        M_KNO3 += (dt_min / 15.0) * (66.5 + 10.0 * (1.0 - alpha_purge) - water_loss - M_KNO3)

        rem_eff = 1.0 - (1.0 - 0.899) * (185.0 / max(d50_2, 90.0)) ** 0.85
        w_ClO4_ML_ref += (dt_min / 30.0) * (738.0 * (ppm_17 / 203.5) - w_ClO4_ML_ref)
        w_Mg_ML_ref += (dt_min / 30.0) * (2397.0 * (ppm_Mg_17 / 537.4) - w_Mg_ML_ref)
        ppm_final_6000 = (moisture_17 * w_ClO4_lav) * (1.0 - rem_eff) * (w_ClO4_ML_ref / 738.0) ** 0.4 + 0.80 * coprecip_ppm
        ppm_Mg_final_6000 = ppm_Mg_17 * (1.0 - rem_eff) * (w_Mg_ML_ref / 2397.0) ** 0.4

        hist.append({
            "t_min": t,
            "C_Mg_B3520": C_Mg_B3520, "C_Mg_B3520_g_L": C_Mg_B3520 * k_gL_Mg,
            "C_ClO4_B3520": C_ClO4_B3520, "C_ClO4_B3520_g_L": C_ClO4_B3520,
            "C_sat_eff": C_sat_eff, "C_sat_KClO4_eff": C_sat_eff,
            "F_rec_t_h": F_rec_B3520, "alpha_purge_pct": 100.0 * alpha_purge, "F_303_t_h": F_303_actual,
            "M_KNO3_t_h": M_KNO3, "ppm_ClO4_final_6000": ppm_final_6000,
            "ppm_Mg_crudo_17": ppm_Mg_17, "ppm_Mg_final_6000": ppm_Mg_final_6000, 
        })
    return pd.DataFrame(hist)


simulate_plant_npt3_mg_recycle = simular_recirculacion_y_magnesio

# ---------------------------------------------------------------------------------------------
# Identificacion de la ganancia ultima sobre la simulacion
def _hp(x, dt_min, win_min=15.0):
    k = max(int(win_min / dt_min), 1) | 1               # ventana impar
    xp = np.pad(np.asarray(x, float), k // 2, mode="edge")   # sin ceros en los bordes (evita falsos picos al inicio/final)
    return x - np.convolve(xp, np.ones(k) / k, mode="valid")


def amplitud_oscilacion(df, t0, t1, col="T2_C", win_min=15.0):
    """Desviacion estandar de la componente oscilatoria (sin tendencia lenta) de `col` entre t0 y t1 [min]."""
    dt = float(df.t_min.iloc[1] - df.t_min.iloc[0])
    m = ((df.t_min > t0) & (df.t_min < t1)).values
    return float(np.std(_hp(df[col].values, dt, win_min)[m]))


def razon_decaimiento(df, col="T2_C", t0=25.0, t1=260.0, umbral=0.02):
    """Razon de decaimiento = (2do pico)/(1er pico) de la oscilacion de `col` tras la perturbacion. nan si hay < 2 picos."""
    dt = float(df.t_min.iloc[1] - df.t_min.iloc[0])
    y = _hp(df[col].values, dt)
    t = df.t_min.values
    m = (t > t0) & (t < t1)
    yy = y[m]
    pk = [i for i in range(1, len(yy) - 1) if yy[i] > yy[i - 1] and yy[i] >= yy[i + 1] and yy[i] > umbral]
    return float(yy[pk[1]] / yy[pk[0]]) if len(pk) >= 2 else float("nan")


def _sim_P(Kc, **kw):
    return simulate_plant_npt3_calibrated(Kc_T_override=Kc, tauI_T_override=1e6, tauD_T_override=0.0,
                                          vac_limits_override=(-2.0, 0.0), duration_min=420.0, **kw)


def identificar_Kcu(lo=0.012, hi=0.013, n_iter=9):
    """Ganancia ultima Kcu [bar/C] y periodo Pu [min] del lazo de T sobre simulate_plant_npt3_calibrated.

    Accion P pura (tauI muy grande), valvula sin saturar. Kcu = menor Kc con que la oscilacion de T2 no decae
    (amplitud tardia / amplitud intermedia >= 1), por biseccion en [lo, hi] (el intervalo debe encerrar la transicion). Pu: promedio
    del periodo entre cruces por cero a Kc = 1.03 Kcu.
    """
    def crece(Kc):
        d = _sim_P(Kc)
        return amplitud_oscilacion(d, 300, 400) / max(amplitud_oscilacion(d, 110, 170), 1e-9) >= 1.0
    if crece(lo) or not crece(hi):
        # el intervalo dado no encierra la transicion: barrido geometrico para encontrarla antes de fallar
        grid = np.geomspace(1e-4, 1.0, 40)
        est = [crece(k) for k in grid]
        idx = next((n for n, e in enumerate(est) if e), None)
        if idx is None or idx == 0:
            raise ValueError("no se encontro la transicion estable -> inestable en Kc in [1e-4, 1]")
        lo, hi = float(grid[idx - 1]), float(grid[idx])
    for _ in range(n_iter):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if crece(mid) else (mid, hi)
    Kcu = 0.5 * (lo + hi)
    d = _sim_P(1.03 * Kcu)
    x = _hp(d.T2_C.values, float(d.t_min.iloc[1] - d.t_min.iloc[0]))
    m = ((d.t_min > 250) & (d.t_min < 420)).values
    xs, tt = x[m], d.t_min.values[m]
    z = np.where((xs[:-1] < 0) & (xs[1:] >= 0))[0]
    return Kcu, float(np.mean(np.diff(tt[z])))


def magnesium_perchlorate_coupling(C_Mg_g_L, G_m_s, d50_um, p, C_Mg_ref=31.7):
    """Acoplamiento Mg2+ -> ClO4-: salting-out, viscosidad/BPS y humedad residual en CF 3550."""
    dMg = max(float(C_Mg_g_L) - float(C_Mg_ref), -15.0)
    k_salt = float(p.get("k_salting_Mg_L_g", 0.012))
    salting_factor = float(np.exp(-k_salt * dMg))
    eta_ratio = max(1.0 + 0.018 * dMg, 0.75)
    Kd_eq = float(p.get("Kd", 0.002))
    Pe_cryst = min((float(G_m_s) / 2.0e-7) * eta_ratio * 0.35, 3.0)
    Kd_eff = float(Kd_eq / (Kd_eq + (1.0 - Kd_eq) * np.exp(-Pe_cryst)))
    w_moist_0 = float(p.get("cake_moisture_fraction", 0.0286))
    d50_ratio = float(np.clip(537.0 / max(float(d50_um), 150.0), 0.6, 1.8))
    w_moist_eff = float(w_moist_0 * (eta_ratio ** 0.25) * (d50_ratio ** 0.50))
    return {
        "salting_factor": salting_factor,
        "eta_ratio": eta_ratio,
        "Kd_eff": Kd_eff,
        "w_moist_eff": w_moist_eff,
    }


# === INTERFAZ MODELO DPBE·MSMPR (VENTANA DE OPERACIÓN) -> CONTROL PID ===

VENTANA_OPERACION_DEFAULT = {
    "temp_cascade": False,          # Desactivada por defecto; disponible si se decide usar más adelante
    "use_slave_PIRCAL": True,
    "use_AIT3105": True,
    "use_AIC3522": True,
    "T1_sp_C": 55.0,
    "T2_sp_C": 40.0,
    "T1_range_C": [52.0, 58.0],
    "T2_range_C": [38.0, 44.0],
    "D_nom_t_h": 12.0,
    "D_min_t_h": 5.0,
    "D_max_t_h": 27.14,
    "R_nom": 0.86,
    "alpha_nom": 0.14,
    "alpha_min": 0.08,
    "alpha_max": 0.35,
    "C_ClO4_sp_g_L": 4.00,
    "C_ClO4_sat_g_L": 4.50,
    "ClO4_max_ppm": 40.0,
    "d50_obj_um": 514.0,
    "d50_min_um": 420.0,
    "sigma_KNO3_min": 0.02,
    "B3520_V_m3": 150.0,
    "B3520_Q_tot_m3_h": 85.0,       # Caudal total reciclo+purga en B3520 (consistente con §6.7)
    "B3520_L0_pct": 65.0,
    "B3520_LSL_pct": 20.0,
    "agua_real_ref_t_h": 19.96,
}


def exportar_ventana_operacion(ventana: dict, ruta=None, origen: str = "") -> dict:
    """Valida y escribe el contrato `config/ventana_operacion.json` desde el modelo DPBE·MSMPR (evita copiarlo a mano).

    Debe llamarse desde la celda de selección de setpoint (§9.5 de Cristalizador_SQM.ipynb) con los valores calculados.
    Valida coherencia (D_min <= D_nom <= D_max, setpoints dentro de sus rangos, alpha dentro de sus límites) y
    agrega `origen` (notebook, fecha, commit) para trazabilidad. Devuelve el diccionario escrito.
    """
    import json
    from datetime import datetime
    from pathlib import Path

    v = {**VENTANA_OPERACION_DEFAULT, **ventana}
    errores = []
    if not (v["D_min_t_h"] <= v["D_nom_t_h"] <= v["D_max_t_h"]):
        errores.append("D_min_t_h <= D_nom_t_h <= D_max_t_h")
    if not (v["alpha_min"] <= v["alpha_nom"] <= v["alpha_max"]):
        errores.append("alpha_min <= alpha_nom <= alpha_max")
    if not (v["T1_range_C"][0] <= v["T1_sp_C"] <= v["T1_range_C"][1]):
        errores.append("T1_sp_C dentro de T1_range_C")
    if not (v["T2_range_C"][0] <= v["T2_sp_C"] <= v["T2_range_C"][1]):
        errores.append("T2_sp_C dentro de T2_range_C")
    if v["C_ClO4_sp_g_L"] >= v["C_ClO4_sat_g_L"]:
        errores.append("C_ClO4_sp_g_L < C_ClO4_sat_g_L")
    if errores:
        raise ValueError("Ventana de operación incoherente: " + "; ".join(errores))
    out = {**v, "origen": origen or "sin especificar", "generado": datetime.now().isoformat(timespec="seconds")}
    p = Path(ruta) if ruta is not None else Path(__file__).resolve().parents[1] / "config" / "ventana_operacion.json"
    p.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    return out


def cargar_ventana_operacion(ruta=None) -> dict:
    """Carga el contrato de ventana operacional (JSON) emitido por el modelo DPBE·MSMPR."""
    import json
    from pathlib import Path

    if isinstance(ruta, dict):
        return {**VENTANA_OPERACION_DEFAULT, **ruta}
    p = Path(ruta) if ruta is not None else Path(__file__).resolve().parents[1] / "config" / "ventana_operacion.json"
    if p.exists():
        data = json.loads(p.read_text(encoding="utf-8"))
        return {**VENTANA_OPERACION_DEFAULT, **data}
    return dict(VENTANA_OPERACION_DEFAULT)


def simular_desde_ventana_operacion(
    ventana=None,
    *,
    duration_min: float = 300.0,
    dt_min: float = 0.05,
    vac_dist_bar: float = 0.0,
    temp_cascade: bool | None = None,
    use_AIT3105: bool | None = None,
    use_AIC3522: bool | None = None,
    use_slave_PIRCAL: bool | None = None,
    tuning_mode: str = "TL_damped",
    feed_step_frac: float = 0.08,
    feed_step_sustained: bool = False,
    clo4_step_ppm: float = 650.0,
    include_ou_noise: bool = False,
    noise_seed: int = 42,
):
    """Conecta la Ventana de Operación (DPBE·MSMPR) con los lazos de control PID y verifica KPIs.

    Mantiene `temp_cascade=False` por defecto (consigna fija de vacío en PIRCAL derivada de
    `T1_sp_C` y `T2_sp_C` vía `vac_P`). La cascada `TIR -> PIRCAL` permanece disponible activando
    `temp_cascade=True`.
    """
    v = cargar_ventana_operacion(ventana)
    if isinstance(ventana, dict) and "R_nom" in ventana and "alpha_nom" not in ventana:
        alpha_nom = float(np.clip(1.0 - float(ventana["R_nom"]), 0.05, 0.95))
    else:
        alpha_nom = float(v["alpha_nom"])
    alpha_min = float(v["alpha_min"])
    alpha_max = float(v["alpha_max"])

    T1_lo, T1_hi = float(v["T1_range_C"][0]), float(v["T1_range_C"][1])
    T2_lo, T2_hi = float(v["T2_range_C"][0]), float(v["T2_range_C"][1])
    lim1 = (float(vac_P(T1_lo, 1)), float(vac_P(T1_hi, 1)))
    lim2 = (float(vac_P(T2_lo, 2)), float(vac_P(T2_hi, 2)))

    tc_flag = bool(v.get("temp_cascade", False)) if temp_cascade is None else bool(temp_cascade)
    ait_flag = bool(v.get("use_AIT3105", True)) if use_AIT3105 is None else bool(use_AIT3105)
    aic_flag = bool(v.get("use_AIC3522", True)) if use_AIC3522 is None else bool(use_AIC3522)
    pir_flag = bool(v.get("use_slave_PIRCAL", True)) if use_slave_PIRCAL is None else bool(use_slave_PIRCAL)

    df = simulate_plant_npt3_calibrated(
        use_AIT3105=ait_flag,
        use_AIC3522=aic_flag,
        tuning_mode=tuning_mode,
        duration_min=duration_min,
        dt_min=dt_min,
        vac_limits_override=(lim1, lim2),
        F_303_nom=float(v["D_nom_t_h"]),
        F_303_min=float(v["D_min_t_h"]),
        F_303_max=float(v["D_max_t_h"]),
        temp_cascade=tc_flag,
        T1_sp_C=float(v["T1_sp_C"]),
        T2_sp_C=float(v["T2_sp_C"]),
        use_slave_PIRCAL=pir_flag,
        vac_dist_bar=vac_dist_bar,
        C_ClO4_sp_g_L=float(v["C_ClO4_sp_g_L"]),
        alpha_nom=alpha_nom,
        alpha_min=alpha_min,
        alpha_max=alpha_max,
        feed_step_frac=feed_step_frac,
        feed_step_sustained=feed_step_sustained,
        clo4_step_ppm=clo4_step_ppm,
        include_ou_noise=include_ou_noise,
        noise_seed=noise_seed,
        C_ClO4_sat_g_L=float(v["C_ClO4_sat_g_L"]),
        T2_sat_slope_g_L_C=float(v.get("T2_sat_slope_g_L_C", 0.14)),
        sigma_KNO3_min=float(v["sigma_KNO3_min"]) if v.get("sigma_KNO3_min") is not None else None,
    )

    # Verificación hidráulica de inventario en B3520 (LSL = 20 %)
    V_tank = float(v["B3520_V_m3"])
    Q_tot = float(v.get("B3520_Q_tot_m3_h", 85.0))
    L_lsl = float(v["B3520_LSL_pct"]) / 100.0
    V = (float(v["B3520_L0_pct"]) / 100.0) * V_tank
    V_min = L_lsl * V_tank
    V_max = 0.90 * V_tank
    dt_h = dt_min / 60.0
    Q_in_sin_dil = 22.0 - 19.96  # equilibrio base SQM: 19,96 t/h dilución <-> 22,0 m³/h purga
    lvl_b3520 = np.empty(len(df), dtype=float)
    in_lsl = 0
    for i, (f303, a_pct) in enumerate(zip(df["F_303_actual_t_h"].values, df["alpha_purge_pct"].values)):
        q_in = Q_in_sin_dil + float(f303)
        q_cmd = Q_tot * (float(a_pct) / 100.0)
        q_safe = max(q_in + (V - V_min) / dt_h, 0.0)
        if q_cmd > q_safe + 1e-9:
            q_eff = q_safe
            in_lsl += 1
        else:
            q_eff = q_cmd
        V = float(np.clip(V + (q_in - q_eff) * dt_h, V_min, V_max))
        lvl_b3520[i] = 100.0 * V / V_tank
    df["level_B3520_pct"] = lvl_b3520

    clo4_lim = float(v["ClO4_max_ppm"])
    d50_min_req = float(v["d50_min_um"])
    agua_ref = float(v["agua_real_ref_t_h"])
    agua_media = float(df["F_303_actual_t_h"].mean())
    pct_t1_ok = 100.0 * float(((df["T1_C"] >= T1_lo) & (df["T1_C"] <= T1_hi)).mean())
    pct_t2_ok = 100.0 * float(((df["T2_C"] >= T2_lo) & (df["T2_C"] <= T2_hi)).mean())
    pct_clo4_ok = 100.0 * float((df["ppm_ClO4_final_6000"] <= clo4_lim).mean())
    d50_min_obs = float(df["d50_2_um"].min())
    lvl_min_obs = float(lvl_b3520.min())
    pct_lsl = 100.0 * in_lsl / max(len(df), 1)

    resumen = {
        "temp_cascade_activa": tc_flag,
        "P_vac1_lim_bar": (round(lim1[0], 5), round(lim1[1], 5)),
        "P_vac2_lim_bar": (round(lim2[0], 5), round(lim2[1], 5)),
        "T1_end_C": round(float(df["T1_C"].iloc[-1]), 2),
        "T2_end_C": round(float(df["T2_C"].iloc[-1]), 2),
        "pct_tiempo_T1_en_rango": round(pct_t1_ok, 1),
        "pct_tiempo_T2_en_rango": round(pct_t2_ok, 1),
        "ppm_ClO4_max_6000": round(float(df["ppm_ClO4_final_6000"].max()), 2),
        "pct_tiempo_ClO4_ok": round(pct_clo4_ok, 1),
        "d50_2_min_um": round(d50_min_obs, 1),
        "d50_2_end_um": round(float(df["d50_2_um"].iloc[-1]), 1),
        "cumple_d50_min": bool(d50_min_obs >= d50_min_req),
        "agua_media_t_h": round(agua_media, 2),
        "ahorro_agua_vs_real_pct": round(100.0 * (agua_ref - agua_media) / agua_ref, 1),
        "ahorro_agua_vs_pfd_pct": round(100.0 * (F303_NOM - agua_media) / F303_NOM, 1),
        "alpha_media_pct": round(float(df["alpha_purge_pct"].mean()), 2),
        "nivel_min_B3520_pct": round(lvl_min_obs, 1),
        "pct_tiempo_LSL_B3520": round(pct_lsl, 1),
        "cumple_ventana_global": bool(
            pct_clo4_ok == 100.0
            and d50_min_obs >= d50_min_req
            and pct_t1_ok == 100.0
            and pct_t2_ok == 100.0
            and pct_lsl == 0.0
        ),
    }
    return df, resumen


# === INTEGRACION MODELO_CRISTALIZADOR_SOLUBILIDAD (30-NOV-2026) ===

# Datos del modelo DPBE·MSMPR: se LEEN de Cristalizador_SQM.ipynb vía config/datos_sqm_notebook.json (snapshot generado por
# scripts/extraer_datos_notebook.py). Ya no se copian a mano; tests/test_consistencia_notebook.py falla si el snapshot
# no coincide con el notebook. Para cambiar un dato: edita el notebook, re-ejecútalo y regenera el snapshot.
_SQM = _datos_nb.cargar_snapshot()

# Decisiones propias de la rama PID (NO provienen del notebook; cada una está rotulada).
DECISIONES_PID = {
    "D_nom_diseno_t_h": 15.0,          # Setpoint alineado con DPBE·MSMPR §9.5 con purga AIC 3522 (f_ClO4 = 0,8; 60/42 °C).
                                       # Bajo perturbaciones en simulación el agua media es ~20,0 t/h (ahorro nulo vs 19,96 t/h reales; -26,3 % vs PFD).
    "T_disparo_histeresis_C": 40.5,    # umbral del supervisor anti-histéresis (rama PID); el notebook solo barre 36-46 C
    "T_flush_redisolucion_C": 45.0,    # temperatura de flush de redisolución del supervisor (rama PID)
}

MECANISMOS_CLO4_SQM = {
    "fuente": "Cristalizador_SQM.ipynb §8.1-8.2 vía config/datos_sqm_notebook.json",
    **_SQM["mecanismos"],
    "T_disparo_histeresis_C": DECISIONES_PID["T_disparo_histeresis_C"],
    "T_flush_redisolucion_C": DECISIONES_PID["T_flush_redisolucion_C"],
}

PERTURBACION_REAL_SSK_SQM = {
    "fuente": "Cristalizador_SQM.ipynb §9.7 (AQ SSKd.xlsx, oct-2026, OU 72 h) vía config/datos_sqm_notebook.json",
    **_SQM["perturbacion"],
}

REGIMENES_CSD_ESTRELLA = _SQM["regimenes"]   # Cristalizador_SQM.ipynb §9.6, tabla CSD*(D, T, R)

ROBUSTEZ_ESTACIONARIA_SIN_LAZO_SQM = {
    "fuente": "Cristalizador_SQM.ipynb §9.3, §9.5 y §9.7 vía config/datos_sqm_notebook.json",
    **_SQM["robustez"],
}


def desglosar_clo4_5_mecanismos(
    C_ClO4_MLK_g_L: float | None = None,   # None -> concentración de referencia del notebook (MLK_ClO4_g_L = 3,60 g/L)
    d50_um: float | None = None,           # None -> D50 de referencia del notebook (D50_ref_um)
    coprecip_ppm: float = 0.0,
    agua_lav_ratio: float = 1.0,
    eta_refinacion: float | None = None,   # None -> eta_refinacion del notebook (área 6000)
    C_Mg_MLK_g_L: float | None = None,
) -> dict:
    """Desglosa ClO4- en crudo (lavado) y refinado según los 5 mecanismos de Cristalizador_SQM.ipynb §8.2."""
    m = MECANISMOS_CLO4_SQM
    if C_ClO4_MLK_g_L is None:
        C_ClO4_MLK_g_L = m["C_ClO4_MLK_ref_g_L"]
    if d50_um is None:
        d50_um = m["D50_ref_um"]
    if eta_refinacion is None:
        eta_refinacion = m["eta_refinacion_6000"]
    c_ratio = max(float(C_ClO4_MLK_g_L), 0.0) / m["C_ClO4_MLK_ref_g_L"]
    area_ratio = m["D50_ref_um"] / max(float(d50_um), 200.0)
    surf_scale = c_ratio * area_ratio

    eta_f = 1.0 - (1.0 - m["eta_f_base"]) ** max(float(agua_lav_ratio), 0.0)
    eta_ads = m["eta_ads"]

    pelicula_antes = m["pelicula_antes_ppm_ref"] * surf_scale
    cavidades_antes = m["cavidades_antes_ppm_ref"] * surf_scale
    adsorbido_antes = m["adsorbido_antes_ppm_ref"] * surf_scale
    oclusion = m["oclusion_ppm_ref"] * c_ratio
    red = m["red_cristalina_ppm_ref"] * c_ratio
    cap_disol_ppm = 560.0 * max(float(agua_lav_ratio), 0.0)
    coprec_despues = max(float(coprecip_ppm) - cap_disol_ppm, 0.0) if coprecip_ppm > 0.0 else 0.0

    pelicula_desp = pelicula_antes * (1.0 - eta_f)
    cavidades_desp = cavidades_antes
    adsorbido_desp = adsorbido_antes * (1.0 - eta_ads)

    crudo_sin_mg = pelicula_desp + cavidades_desp + adsorbido_desp + oclusion + red + coprec_despues
    delta_mg_ppm = 0.0 if C_Mg_MLK_g_L is None else m["sens_Mg_licor_ppm_per_g_L"] * (float(C_Mg_MLK_g_L) - m["Mg_ref_A3210_g_L"])
    crudo = max(crudo_sin_mg + delta_mg_ppm, 0.0)
    refinado = crudo * (1.0 - float(eta_refinacion))
    return {
        "licor_retenido_pelicula_ppm": round(pelicula_desp, 2),
        "licor_cavidades_ppm": round(cavidades_desp, 2),
        "adsorbido_ppm": round(adsorbido_desp, 2),
        "oclusion_ppm": round(oclusion, 2),
        "red_cristalina_ppm": round(red, 2),
        "coprecipitado_ppm": round(coprec_despues, 2),
        "correccion_Mg_ppm": round(crudo - crudo_sin_mg, 2),
        "crudo_lavado_ppm": round(crudo, 2),
        "refinado_esperado_ppm": round(refinado, 2),
        "pct_cavidades_en_crudo": round(100.0 * cavidades_desp / max(crudo, 1e-9), 2),
    }


def seleccionar_regimen_ventana(
    f_ClO4_entrada: float = 1.0,
    ventana=None,
    D_obj_t_h: float | None = None,
) -> dict:
    """Setpoint scheduling multi-régimen basado en CSD*(D, T, R) de Cristalizador_SQM.ipynb §9.6 (4-dic-2026).

    - f_ClO4 <= 0.85 (purga AIC 3522 activa, -20 % ClO4): desbloquea 15.0 t/h, 60/42 C (+2.43 % prod, holgura +1.88 C).
    - 0.85 < f_ClO4 <= 1.05 (sin reducción de ClO4): solo 27.14 t/h, 56/40 C es factible en la malla con penalización Mg.
    - f_ClO4 > 1.05: malla infactible -> fuerza purga obligatoria AIC 3522 -> FV 3522.
    """
    base = cargar_ventana_operacion(ventana)
    f = float(f_ClO4_entrada)
    out = dict(base)

    if f <= 0.85:
        reg = REGIMENES_CSD_ESTRELLA["0.8"]["recomendado"]
        out.update({
            "T1_sp_C": reg["T1_sp_C"],
            "T2_sp_C": reg["T2_sp_C"],
            "T1_range_C": [57.0, 61.8],
            "T2_range_C": [40.0, 45.0],
            "D_nom_t_h": reg["D_nom_t_h"] if D_obj_t_h is None else float(D_obj_t_h),
            "R_nom": 0.80,
            "alpha_nom": 0.20,
            "regimen_activo": "f_ClO4_0.8_con_purga_15th_60_42C",
            "accion_supervisora": "desbloquear_ahorro_agua_15th_60_42C",
            "purga_forzada": False,
            "ganancia_produccion_modelo_pct": -reg["perdida_produccion_pct"],
        })
    elif f <= 1.05:
        reg = REGIMENES_CSD_ESTRELLA["1.0"]["recomendado"]
        out.update({
            "T1_sp_C": reg["T1_sp_C"],
            "T2_sp_C": reg["T2_sp_C"],
            "T1_range_C": [53.0, 58.0],
            "T2_range_C": [38.0, 43.0],
            "D_nom_t_h": reg["D_nom_t_h"] if D_obj_t_h is None else float(D_obj_t_h),
            "R_nom": 0.80,
            "alpha_nom": 0.20,
            "regimen_activo": "f_ClO4_1.0_sin_reduccion_27th_56_40C",
            "accion_supervisora": "operacion_conservadora_56_40C_o_activar_purga",
            "purga_forzada": False,
            "ganancia_produccion_modelo_pct": -reg["perdida_produccion_pct"],
        })
    else:
        out.update({
            "T1_sp_C": 60.0,
            "T2_sp_C": 44.0,
            "T1_range_C": [57.0, 61.8],
            "T2_range_C": [42.0, 46.0],
            "D_nom_t_h": 15.0 if D_obj_t_h is None else max(float(D_obj_t_h), 15.0),
            "R_nom": 0.68,
            "alpha_nom": 0.32,
            "regimen_activo": "f_ClO4_1.2_infactible_sin_purga",
            "accion_supervisora": "purga_obligatoria_AIC3522",
            "purga_forzada": True,
            "ganancia_produccion_modelo_pct": 0.0,
        })
    return out


class AntiHysteresisKClO4:
    """Supervisor anti-histéresis de KClO4 en A3210 (Cristalizador_SQM.ipynb §8.3).

    Comanda una secuencia de recuperación térmica (thermal flush) a T2_flush_C = 45.0 °C (holgura > 0)
    cuando A3210 cruza la zona metaestable, evitando que el KClO4 continúe creciendo al volver a 42 °C.
    """

    def __init__(
        self,
        T2_nom_C: float = 42.0,
        T2_trigger_C: float = 40.5,
        T2_flush_C: float = 45.0,
        sigma_ZM: float = 0.09,
        T_sat_KClO4_C: float = 44.3,
    ):
        self.T2_nom_C = float(T2_nom_C)
        self.T2_trigger_C = float(T2_trigger_C)
        self.T2_flush_C = float(T2_flush_C)
        self.sigma_ZM = float(sigma_ZM)
        self.T_sat_KClO4_C = float(T_sat_KClO4_C)
        self.nucleated = False
        self.flush_active = False
        self.flush_count = 0

    def step(self, T2_C: float, sigma_KClO4: float, kclo4_solid_ppm: float, enable_flush: bool = True) -> float:
        if (sigma_KClO4 >= self.sigma_ZM) or (T2_C <= self.T2_trigger_C and sigma_KClO4 > 0.04):
            self.nucleated = True
            if enable_flush and not self.flush_active:
                self.flush_active = True
                self.flush_count += 1
        if self.nucleated and kclo4_solid_ppm <= 1.0 and T2_C >= self.T_sat_KClO4_C:
            self.nucleated = False
            self.flush_active = False
        if enable_flush and self.flush_active:
            return self.T2_flush_C
        return self.T2_nom_C


def simular_protocolo_antihisteresis_kclo4(
    enable_flush: bool = True,
    T2_nom_C: float = 42.0,
    T2_dip_C: float = 39.5,
    T2_flush_C: float = 45.0,
    duration_min: float = 240.0,
    dt_min: float = 0.25,
    C_ClO4_MLK_g_L: float = 4.00,
    d50_um: float = 557.21,
    T_sat_C: float = 44.3,
) -> tuple:
    """Evalúa una caída transitoria en A3210 (t=30..50 min) con y sin thermal flush a 45.0 °C."""
    n_steps = int(duration_min / dt_min)
    sup = AntiHysteresisKClO4(T2_nom_C=T2_nom_C, T2_flush_C=T2_flush_C)
    T2 = float(T2_nom_C)
    kclo4_solid_ppm = 0.0
    T_sat_C = float(T_sat_C)
    hist = []
    for k in range(n_steps):
        t = k * dt_min
        sigma_kclo4 = 0.020 * (T_sat_C - T2)
        T2_cmd = sup.step(T2, sigma_kclo4, kclo4_solid_ppm, enable_flush=enable_flush)
        T2_target = T2_dip_C if (30.0 <= t < 50.0) else T2_cmd
        T2 += (dt_min / 6.0) * (T2_target - T2)

        if sup.nucleated:
            if sigma_kclo4 > 0.0:
                kclo4_eq = min(2172.0, 2172.0 * (sigma_kclo4 / 0.09))
                kclo4_solid_ppm += (dt_min / 12.0) * (kclo4_eq - kclo4_solid_ppm)
            else:
                kclo4_solid_ppm = max(0.0, kclo4_solid_ppm - 140.0 * abs(sigma_kclo4) * dt_min * 8.0)

        desg = desglosar_clo4_5_mecanismos(
            C_ClO4_MLK_g_L=float(C_ClO4_MLK_g_L),
            d50_um=float(d50_um),
            coprecip_ppm=kclo4_solid_ppm * (99.45 / 138.55),
        )
        hist.append({
            "t_min": t,
            "T2_C": T2,
            "T2_cmd_C": T2_cmd,
            "P_vac2_bar": vac_P(T2, 2),
            "sigma_KClO4": sigma_kclo4,
            "holgura_C": T2 - T_sat_C,
            "nucleated": sup.nucleated,
            "flush_active": sup.flush_active,
            "kclo4_solid_ppm": kclo4_solid_ppm,
            "ppm_ClO4_crudo": desg["crudo_lavado_ppm"],
            "ppm_ClO4_ref": desg["refinado_esperado_ppm"],
        })
    df = pd.DataFrame(hist)
    res = {
        "enable_flush": bool(enable_flush),
        "flush_activaciones": int(sup.flush_count),
        "T2_max_C": round(float(df["T2_C"].max()), 2),
        "T2_end_C": round(float(df["T2_C"].iloc[-1]), 2),
        "kclo4_solid_max_ppm": round(float(df["kclo4_solid_ppm"].max()), 1),
        "kclo4_solid_end_ppm": round(float(df["kclo4_solid_ppm"].iloc[-1]), 2),
        "ppm_ClO4_ref_max": round(float(df["ppm_ClO4_ref"].max()), 2),
        "ppm_ClO4_ref_end": round(float(df["ppm_ClO4_ref"].iloc[-1]), 2),
        "recuperado_bajo_40ppm": bool(df["ppm_ClO4_ref"].iloc[-1] < 40.0 and df["kclo4_solid_ppm"].iloc[-1] <= 1.0),
    }
    return df, res


def calcular_bandas_dinamicas_lazo(
    ventana=None,
    *,
    duration_min: float = 300.0,
    dt_min: float = 0.05,
    feed_step_frac: float = 0.10,
    seed: int = 42,
) -> dict:
    """Calcula bandas dinámicas reales del lazo PID (p05-p95) bajo ruido OU + escalón alimentación +10 %."""
    v = cargar_ventana_operacion(ventana)
    df, res = simular_desde_ventana_operacion(
        v,
        duration_min=duration_min,
        dt_min=dt_min,
        feed_step_frac=feed_step_frac,
        feed_step_sustained=True,
        include_ou_noise=True,
        noise_seed=seed,
    )
    D_nom = float(v["D_nom_t_h"])
    f303 = df["F_303_actual_t_h"].values
    t1 = df["T1_C"].values
    t2 = df["T2_C"].values
    f_clo4_eff = df["w_ClO4_1_ppm"].values / 3468.0
    lim_clo4 = float(v.get("ClO4_max_ppm", 40.0))
    c_sat = float(v["C_ClO4_sat_g_L"])

    def _ref5(C: float, d50: float) -> float:
        return desglosar_clo4_5_mecanismos(
            C_ClO4_MLK_g_L=C, d50_um=d50, coprecip_ppm=max(C - c_sat, 0.0) * 82.0)["refinado_esperado_ppm"]

    # KPI de 5 mecanismos EN TRAYECTORIA (revisado 2026-12-05): se evalúa el modelo instante a instante con el C del MLK y el
    # D50 de ESE instante (muestreo ~1 min, incluyendo el último punto). Antes se evaluaba una sola vez con el C máximo y el
    # D50 mínimo de toda la corrida, que ocurren en instantes distintos: eso es una cota conservadora, no una trayectoria.
    paso = max(int(round(1.0 / dt_min)), 1)
    idx = np.unique(np.append(np.arange(0, len(df), paso), len(df) - 1))
    c_b = df["C_ClO4_B3520_g_L"].values
    d_2 = df["d50_2_um"].values
    ref5 = np.array([_ref5(float(c_b[i]), float(d_2[i])) for i in idx])
    ref5_cota = _ref5(float(c_b.max()), float(d_2.min()))          # cota conservadora (extremos no simultáneos)
    desg_end = desglosar_clo4_5_mecanismos(
        C_ClO4_MLK_g_L=float(c_b[-1]), d50_um=float(d_2[-1]),
        coprecip_ppm=float(max(c_b[-1] - c_sat, 0.0) * 82.0),
    )
    err_firc = np.abs(df["F_303_sp_t_h"].values - f303)
    return {
        "escenario_prueba": f"Ruido OU (tau_c=10 min) + escalon alim +{int(round(100*feed_step_frac))}% sostenido + T_in +3.5 C + ClO4 +650 ppm",
        "D_nom_t_h": round(D_nom, 2),
        "D_p05_p95_t_h": [round(float(np.percentile(f303, 5)), 2), round(float(np.percentile(f303, 95)), 2)],
        "error_seguimiento_FIRC_p95_t_h": round(float(np.percentile(err_firc, 95)), 3),
        "excursion_dilucion_p95_t_h": round(float(np.percentile(np.abs(f303 - D_nom), 95)), 2),
        "T1_p05_p95_C": [round(float(np.percentile(t1, 5)), 2), round(float(np.percentile(t1, 95)), 2)],
        "T2_p05_p95_C": [round(float(np.percentile(t2, 5)), 2), round(float(np.percentile(t2, 95)), 2)],
        "f_ClO4_entrada_ef_p95": round(float(np.percentile(f_clo4_eff, 95)), 3),
        "ppm_ClO4_ref_max_6000": res["ppm_ClO4_max_6000"],
        "ppm_ClO4_ref_5mec_max": round(float(ref5.max()), 2),
        "ppm_ClO4_ref_5mec_p95": round(float(np.percentile(ref5, 95)), 2),
        "pct_tiempo_5mec_gt_limite": round(float(100.0 * np.mean(ref5 > lim_clo4)), 2),
        "margen_5mec_ppm": round(lim_clo4 - float(ref5.max()), 2),
        "ppm_ClO4_ref_5mec_cota_conservadora": round(float(ref5_cota), 2),
        "ppm_ClO4_ref_5mec_end": desg_end["refinado_esperado_ppm"],
        "pct_cavidades_crudo_end": desg_end["pct_cavidades_en_crudo"],
        "pct_tiempo_ClO4_ok": res["pct_tiempo_ClO4_ok"],
        "nivel_min_B3520_pct": res["nivel_min_B3520_pct"],
        "pct_tiempo_LSL_B3520": res["pct_tiempo_LSL_B3520"],
        "cumple_kpi_alim_10pct": bool(res["pct_tiempo_ClO4_ok"] == 100.0 and float(ref5.max()) < lim_clo4),
        "cumple_con_cota_conservadora": bool(res["pct_tiempo_ClO4_ok"] == 100.0 and float(ref5_cota) < lim_clo4),
    }
