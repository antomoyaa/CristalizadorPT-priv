"""Exporta config/ventana_operacion.json leyendo datos reales de resultados_Cristalizador_SQM/ o Cristalizador_SQM.ipynb."""
from __future__ import annotations

import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import pandas as pd
from msmpr_core import plant


def _leer_datos_modelo_sqm(root: Path) -> tuple[dict, str]:
    """Extrae setpoint y reparto de 5 mecanismos desde CSVs exportados o desde Cristalizador_SQM.ipynb."""
    extracted: dict = {}
    fuente = "defaults_plant_py"

    # 1) Prioridad: último directorio resultados_Cristalizador_SQM/*/reparto_mecanismos.csv
    res_dir = root / "resultados_Cristalizador_SQM"
    if res_dir.exists():
        subdirs = sorted([d for d in res_dir.iterdir() if d.is_dir() and (d / "reparto_mecanismos.csv").exists()])
        if subdirs:
            latest = subdirs[-1]
            df_rep = pd.read_csv(latest / "reparto_mecanismos.csv", index_col=0)
            extracted["mecanismos_override"] = {
                "pelicula_antes_ppm_ref": float(df_rep.loc["licor retenido", "antes de lavar [ppm]"]),
                "eta_f_base": float(df_rep.loc["licor retenido", "η lavado"]),
                "cavidades_antes_ppm_ref": float(df_rep.loc["licor en cavidades", "antes de lavar [ppm]"]),
                "adsorbido_antes_ppm_ref": float(df_rep.loc["adsorbido", "antes de lavar [ppm]"]),
                "eta_ads": float(df_rep.loc["adsorbido", "η lavado"]),
                "oclusion_ppm_ref": float(df_rep.loc["oclusión", "antes de lavar [ppm]"]),
                "red_cristalina_ppm_ref": float(df_rep.loc["red cristalina", "antes de lavar [ppm]"]),
            }
            fuente = f"csv:{latest.relative_to(root)}"

    # 2) Lectura directa de salidas del notebook Cristalizador_SQM.ipynb
    nb_path = root / "Cristalizador_SQM.ipynb"
    if nb_path.exists():
        nb = json.loads(nb_path.read_text(encoding="utf-8"))
        for cell in nb.get("cells", []):
            if cell.get("cell_type") != "code":
                continue
            for out in cell.get("outputs", []):
                txt = "".join(out.get("text", [])) if out.get("output_type") == "stream" else "".join(out.get("data", {}).get("text/plain", []))
                if not txt:
                    continue
                m_sp = re.search(
                    r"Set point recomendado:\s*\{[^}]*'agua de dilución \[t/h\]':\s*(?:np\.float64\()?([0-9.]+)\)?,\s*"
                    r"'T A3110 \[°C\]':\s*(?:np\.float64\()?([0-9.]+)\)?,\s*"
                    r"'T A3210 \[°C\]':\s*(?:np\.float64\()?([0-9.]+)\)?[^→]*→\s*D50\s*=\s*([0-9.]+)",
                    txt,
                )
                if m_sp:
                    extracted["D_nom_t_h"] = float(m_sp.group(1))
                    extracted["T1_sp_C"] = float(m_sp.group(2))
                    extracted["T2_sp_C"] = float(m_sp.group(3))
                    extracted["d50_obj_um"] = float(m_sp.group(4))
                    if fuente == "defaults_plant_py":
                        fuente = "notebook:Cristalizador_SQM.ipynb"
                if "mecanismos_override" not in extracted and "licor en cavidades" in txt and "antes de lavar [ppm]" in txt:
                    m_pel = re.search(r"licor retenido\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)", txt)
                    m_cav = re.search(r"licor en cavidades\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)", txt)
                    m_ads = re.search(r"adsorbido\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)", txt)
                    m_ocl = re.search(r"oclusión\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)", txt)
                    m_red = re.search(r"red cristalina\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)", txt)
                    if all((m_pel, m_cav, m_ads, m_ocl, m_red)):
                        extracted["mecanismos_override"] = {
                            "pelicula_antes_ppm_ref": float(m_pel.group(1)),
                            "eta_f_base": float(m_pel.group(2)),
                            "cavidades_antes_ppm_ref": float(m_cav.group(1)),
                            "adsorbido_antes_ppm_ref": float(m_ads.group(1)),
                            "eta_ads": float(m_ads.group(2)),
                            "oclusion_ppm_ref": float(m_ocl.group(1)),
                            "red_cristalina_ppm_ref": float(m_red.group(1)),
                        }
                        if fuente == "defaults_plant_py":
                            fuente = "notebook:Cristalizador_SQM.ipynb"
    return extracted, fuente


def exportar_ventana(destino: Path | None = None) -> dict:
    out_path = destino or (ROOT / "config" / "ventana_operacion.json")
    leido, fuente = _leer_datos_modelo_sqm(ROOT)
    mec = dict(plant.MECANISMOS_CLO4_SQM)
    if "mecanismos_override" in leido:
        mec.update(leido["mecanismos_override"])

    T1_sp = float(leido.get("T1_sp_C", 60.0))
    T2_sp = float(leido.get("T2_sp_C", 42.0))
    D_nom = float(leido.get("D_nom_t_h", 15.0))
    d50_obj = float(leido.get("d50_obj_um", 557.21))

    base = {
        "descripcion": "Contrato bidireccional DPBE·MSMPR (Cristalizador_SQM.ipynb) <-> Control PID NPT-3.",
        "fuente_datos_modelo": fuente,
        "modo_operacion": f"Setpoint DPBE·MSMPR ({D_nom:g} t/h, {T1_sp:g}/{T2_sp:g} C; cascada TIR->PIRCAL desactivada por defecto)",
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
        "regimenes_csd_estrella": plant.REGIMENES_CSD_ESTRELLA,
        "mecanismos_clo4_lavado": mec,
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
    print(f"[OK] config/ventana_operacion.json exportado desde {data['fuente_datos_modelo']}.")
