"""Exporta config/ventana_operacion.json leyendo datos reales de resultados_Cristalizador_SQM/ o Cristalizador_SQM.ipynb (4-dic-2026)."""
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
    extracted: dict = {}
    fuente = "defaults_plant_py"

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
                    extracted["sp_sin_purga"] = {
                        "D_nom_t_h": float(m_sp.group(1)),
                        "T1_sp_C": float(m_sp.group(2)),
                        "T2_sp_C": float(m_sp.group(3)),
                        "d50_obj_um": float(m_sp.group(4)),
                    }
                    if fuente == "defaults_plant_py":
                        fuente = "notebook:Cristalizador_SQM.ipynb"
                m_mg = re.search(
                    r"Mg de referencia \[g/L\]:\s*\{1:\s*(?:np\.float64\()?([0-9.]+)\)?,\s*2:\s*(?:np\.float64\()?([0-9.]+)\)?\}\s*\|\s*sensibilidad:\s*([0-9.]+)\s*ppm/\(g/L\)",
                    txt,
                )
                if m_mg:
                    extracted["mg_override"] = {
                        "Mg_ref_A3110_g_L": round(float(m_mg.group(1)), 4),
                        "Mg_ref_A3210_g_L": round(float(m_mg.group(2)), 4),
                        "sens_Mg_licor_ppm_per_g_L": float(m_mg.group(3)),
                    }
                if "ClO₄ entrada [× base]" in txt and "holgura KClO₄ A3210 [°C]" in txt:
                    m_f08 = re.search(r"\n0\s+0\.8\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)", txt)
                    m_d50_08 = re.search(r"\n0\s+([0-9.]+)\s+([0-9.]+)\s+([-0-9.]+)\s*\n1", txt)
                    if m_f08:
                        extracted["sp_con_purga_f08"] = {
                            "D_nom_t_h": float(m_f08.group(1)),
                            "T1_sp_C": float(m_f08.group(2)),
                            "T2_sp_C": float(m_f08.group(3)),
                            "d50_obj_um": float(m_d50_08.group(1)) if m_d50_08 else 557.28,
                        }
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
    return extracted, fuente


def exportar_ventana(destino: Path | None = None) -> dict:
    out_path = destino or (ROOT / "config" / "ventana_operacion.json")
    leido, fuente = _leer_datos_modelo_sqm(ROOT)
    mec = dict(plant.MECANISMOS_CLO4_SQM)
    if "mecanismos_override" in leido:
        mec.update(leido["mecanismos_override"])
    if "mg_override" in leido:
        mec.update(leido["mg_override"])

    # Con lazo de purga AIC 3522 activo (f_ClO4 = 0.8), se desbloquea el setpoint ahorrador de agua (15 t/h, 60/42 C)
    sp_activo = leido.get("sp_con_purga_f08") or leido.get("sp_sin_purga") or {"D_nom_t_h": 15.0, "T1_sp_C": 60.0, "T2_sp_C": 42.0, "d50_obj_um": 557.28}
    T1_sp = float(sp_activo["T1_sp_C"])
    T2_sp = float(sp_activo["T2_sp_C"])
    D_nom = float(sp_activo["D_nom_t_h"])
    d50_obj = float(sp_activo["d50_obj_um"])

    base = {
        "descripcion": "Contrato bidireccional DPBE·MSMPR (Cristalizador_SQM.ipynb 4-dic-2026) <-> Control PID NPT-3.",
        "fuente_datos_modelo": fuente,
        "modo_operacion": f"Setpoint DPBE·MSMPR con purga AIC 3522 (f_ClO4=0.8 -> {D_nom:g} t/h, {T1_sp:g}/{T2_sp:g} C; sin purga cae a 27.14 t/h, 56/40 C)",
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
        "setpoint_sin_purga_modelo": leido.get("sp_sin_purga", plant.ROBUSTEZ_ESTACIONARIA_SIN_LAZO_SQM["setpoint_sin_purga"]),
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
    print("Setpoint activo (con purga f=0.8):", data["D_nom_t_h"], "t/h |", data["T1_sp_C"], "/", data["T2_sp_C"], "°C")
    print("Setpoint sin purga (f=1.0 §9.5):", data["setpoint_sin_purga_modelo"])
    print("Sensibilidad Mg placeholder (§8.1):", data["mecanismos_clo4_lavado"]["sens_Mg_licor_ppm_per_g_L"], "ppm/(g/L)")
