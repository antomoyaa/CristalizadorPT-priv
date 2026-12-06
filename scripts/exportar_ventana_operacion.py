"""Exporta config/ventana_operacion.json a partir de Cristalizador_SQM.ipynb (lectura estricta, sin valores por defecto).

Orden:  python scripts/extraer_datos_notebook.py  ->  python scripts/exportar_ventana_operacion.py
"""
from __future__ import annotations

import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

ADVERTENCIAS = [
    "SOLUBILIDAD SINTETICA: planta_sqm usa C*_ref = 177,94 kg/m3 y pendiente 0,010 1/K de la hoja 'solubilidad' de "
    "datos_cristalizador.xlsx (dato sintetico, sin medicion de SQM). La sobresaturacion, el D50 y los resultados del "
    "lazo PID son indicativos hasta tener la curva real.",
    "Setpoint de agua fijado en 15,0 t/h (recomendacion DPBE·MSMPR §9.5 con purga AIC 3522, f_ClO4 = 0,8). "
    "Bajo las perturbaciones de la simulacion el agua media realizada es ~20,0 t/h (ahorro nulo frente a los 19,96 t/h reales de planta; -26,3 % vs PFD).",
    "Los resultados dependen de supuestos y placeholders del notebook (f_ads_residuo, f_cavidad, eta_f_base, eta_ads, k_0, delta/D).",
]

from msmpr_core import plant


def _datos_modelo_sqm() -> tuple[dict, str]:
    """Lee el notebook (estricto) y exige que el snapshot que usa plant.py esté al día. Sin valores por defecto."""
    from msmpr_core import datos_notebook as dn

    fresco = dn.extraer_desde_notebook()          # lanza ExtraccionError si falta un dato
    dif = dn.comparar(fresco, dn.cargar_snapshot())
    if dif:
        raise SystemExit("config/datos_sqm_notebook.json está desactualizado respecto de Cristalizador_SQM.ipynb:\n  "
                         + "\n  ".join(dif[:12]) + "\nEjecuta primero: python scripts/extraer_datos_notebook.py")
    return fresco, "notebook:Cristalizador_SQM.ipynb"


def exportar_ventana(destino: Path | None = None) -> dict:
    out_path = destino or (ROOT / "config" / "ventana_operacion.json")
    leido, fuente = _datos_modelo_sqm()
    mec = dict(plant.MECANISMOS_CLO4_SQM)

    # Setpoint DPBE·MSMPR con purga AIC 3522 activa (f_ClO4 = 0,8): temperaturas y D50 objetivo salen del notebook (§9.6).
    reg_dpbe = leido["regimenes"]["0.8"]["recomendado"]
    sp_sin = leido["robustez"]["setpoint_sin_purga"]
    T1_sp = float(reg_dpbe["T1_sp_C"])
    T2_sp = float(reg_dpbe["T2_sp_C"])
    D_dpbe = float(reg_dpbe["D_nom_t_h"])
    d50_obj = float(reg_dpbe["D50_A3210_um"])
    # El agua de dilución nominal es una DECISION DE DISEÑO de la rama PID (Fase 1), no un resultado del DPBE.
    D_nom = float(plant.DECISIONES_PID["D_nom_diseno_t_h"])

    base = {
        "descripcion": "Contrato bidireccional DPBE·MSMPR (Cristalizador_SQM.ipynb 4-dic-2026) <-> Control PID NPT-3.",
        "fuente_datos_modelo": fuente,
        "modo_operacion": (f"Setpoint oficial DPBE·MSMPR (§9.5) con purga AIC 3522 (f_ClO4=0,8): {D_nom:g} t/h y {T1_sp:g}/{T2_sp:g} C "
                           f"(agua media bajo perturbaciones ~20,0 t/h -> ahorro nulo vs 19,96 t/h reales; sin purga cae a "
                           f"{sp_sin['D_t_h']:g} t/h, {sp_sin['T1_C']:g}/{sp_sin['T2_C']:g} C"),
        "D_nom_dpbe_t_h": D_dpbe,
        "advertencias": ADVERTENCIAS,
        "temp_cascade": False,
        "use_slave_PIRCAL": True,
        "use_AIT3105": True,
        "use_AIC3522": True,
        "T1_sp_C": T1_sp,
        "T2_sp_C": T2_sp,
        "T1_range_C": [round(T1_sp - 3.0, 2), round(T1_sp + 1.8, 2)],
        "T2_range_C": [round(T2_sp - 2.0, 2), round(T2_sp + 3.0, 2)],
        "D_nom_t_h": D_nom,
        "D_min_t_h": 5.0,
        "D_max_t_h": 27.14,
        "R_nom": 0.80,
        "alpha_nom": 0.20,
        "alpha_min": 0.08,
        "alpha_max": 0.35,
        "C_ClO4_sp_g_L": 4.00,
        "C_ClO4_sat_g_L": 4.50,
        "T2_sat_slope_g_L_C": 0.14,
        "ClO4_max_ppm": 40.0,
        "d50_obj_um": d50_obj,
        "d50_min_um": 420.0,
        "sigma_KNO3_min": 0.02,
        "B3520_V_m3": 150.0,
        "B3520_Q_tot_m3_h": 85.0,
        "B3520_L0_pct": 65.0,
        "B3520_LSL_pct": 20.0,
        "agua_real_ref_t_h": 19.96,
        "setpoint_sin_purga_modelo": {"D_nom_t_h": sp_sin["D_t_h"], "T1_sp_C": sp_sin["T1_C"], "T2_sp_C": sp_sin["T2_C"],
                                      "d50_obj_um": round(sp_sin["D50_um"], 0)},
        "regimenes_csd_estrella": plant.REGIMENES_CSD_ESTRELLA,
        "mecanismos_clo4_lavado": mec,
        "perturbacion_real_ssk_9_7": plant.PERTURBACION_REAL_SSK_SQM,
        "robustez_estacionaria_sin_lazo": plant.ROBUSTEZ_ESTACIONARIA_SIN_LAZO_SQM,
    }
    base["bandas_reales_lazo_PID"] = plant.calcular_bandas_dinamicas_lazo(base)
    _, ah_off = plant.simular_protocolo_antihisteresis_kclo4(
        enable_flush=False, T2_nom_C=T2_sp, C_ClO4_MLK_g_L=base["C_ClO4_sp_g_L"], d50_um=d50_obj
    )
    _, ah_on = plant.simular_protocolo_antihisteresis_kclo4(
        enable_flush=True, T2_nom_C=T2_sp, C_ClO4_MLK_g_L=base["C_ClO4_sp_g_L"], d50_um=d50_obj
    )
    base["antihisteresis_kclo4"] = {
        "T_disparo_C": plant.DECISIONES_PID["T_disparo_histeresis_C"],
        "sigma_ZM": mec["sigma_ZM_KClO4"],
        "T_flush_C": plant.DECISIONES_PID["T_flush_redisolucion_C"],
        "sin_flush": ah_off,
        "con_flush": ah_on,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(base, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return base


if __name__ == "__main__":
    data = exportar_ventana()
    print(f"[OK] config/ventana_operacion.json exportado desde {data['fuente_datos_modelo']}.")
    print("Setpoint activo (con purga f=0.8):", data["D_nom_t_h"], "t/h |", data["T1_sp_C"], "/", data["T2_sp_C"], "°C")
    print("Setpoint sin purga (f=1.0 §9.5):", data["setpoint_sin_purga_modelo"])
    print("DPBE recomienda:", data["D_nom_dpbe_t_h"], "t/h | Sensibilidad Mg placeholder (§8.1):", data["mecanismos_clo4_lavado"]["sens_Mg_licor_ppm_per_g_L"], "ppm/(g/L)")
