"""Exporta el contrato completo config/ventana_operacion.json (DPBE·MSMPR 30-nov <-> Control PID)."""
from __future__ import annotations

import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from msmpr_core import plant


def exportar_ventana(destino: Path | None = None) -> dict:
    out_path = destino or (ROOT / "config" / "ventana_operacion.json")
    base = {
        "descripcion": "Contrato bidireccional DPBE·MSMPR (Cristalizador_SQM.ipynb 30-nov-2026) <-> Control PID NPT-3.",
        "modo_operacion": "Setpoint DPBE·MSMPR multi-regimen (15 t/h, 60/42 C; cascada TIR->PIRCAL desactivada por defecto)",
        "temp_cascade": False,
        "use_slave_PIRCAL": True,
        "use_AIT3105": True,
        "use_AIC3522": True,
        "T1_sp_C": 60.0,
        "T2_sp_C": 42.0,
        "T1_range_C": [57.0, 61.8],
        "T2_range_C": [40.0, 45.0],
        "D_nom_t_h": 15.0,
        "D_min_t_h": 5.0,
        "D_max_t_h": 27.14,
        "R_nom": 0.80,
        "alpha_nom": 0.20,
        "alpha_min": 0.08,
        "alpha_max": 0.35,
        "C_ClO4_sp_g_L": 4.00,
        "C_ClO4_sat_g_L": 4.50,
        "ClO4_max_ppm": 40.0,
        "d50_obj_um": 557.21,
        "d50_min_um": 420.0,
        "sigma_KNO3_min": 0.02,
        "B3520_V_m3": 150.0,
        "B3520_Q_tot_m3_h": 85.0,
        "B3520_L0_pct": 65.0,
        "B3520_LSL_pct": 20.0,
        "agua_real_ref_t_h": 19.96,
        "regimenes_csd_estrella": plant.REGIMENES_CSD_ESTRELLA,
        "mecanismos_clo4_lavado": plant.MECANISMOS_CLO4_SQM,
        "robustez_estacionaria_sin_lazo": plant.ROBUSTEZ_ESTACIONARIA_SIN_LAZO_SQM,
    }
    base["bandas_reales_lazo_PID"] = plant.calcular_bandas_dinamicas_lazo(base)
    _, ah_off = plant.simular_protocolo_antihisteresis_kclo4(enable_flush=False)
    _, ah_on = plant.simular_protocolo_antihisteresis_kclo4(enable_flush=True)
    base["antihisteresis_kclo4"] = {
        "T_disparo_C": 40.5,
        "sigma_ZM": 0.09,
        "T_flush_C": 45.0,
        "sin_flush": ah_off,
        "con_flush": ah_on,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(base, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return base


if __name__ == "__main__":
    data = exportar_ventana()
    print("[OK] config/ventana_operacion.json actualizado con bandas reales del lazo PID.")
    print("Bandas reales:", json.dumps(data["bandas_reales_lazo_PID"], indent=2, ensure_ascii=False))
    print("Anti-histéresis (sin vs con flush):", data["antihisteresis_kclo4"]["sin_flush"]["ppm_ClO4_ref_end"], "->", data["antihisteresis_kclo4"]["con_flush"]["ppm_ClO4_ref_end"], "ppm")
