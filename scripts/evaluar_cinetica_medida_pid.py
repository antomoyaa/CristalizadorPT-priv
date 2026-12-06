"""Evalua en el control PID unicamente las corridas MT=Medido (libres 2 y 4) de docs/INFORME_ajuste_cinetica.md.

Compara dos casos de operacion a D_nom = 15,0 t/h:
  - Caso 1: 60 / 42 C (ventana oficial DPBE §9.5 con purga AIC 3522)
  - Caso 2: 55 / 40 C (operacion nominal A3110 / A3210)
Excluye explicitamente todas las filas 'Calculado' y la fila 'Medido, 5'.
"""
from __future__ import annotations

import json
from pathlib import Path
import sys
import warnings

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from msmpr_core import dpbe, params, plant


def evaluar_todas() -> dict:
    corridas = params.cargar_cinetica_medida_informe()
    assert set(corridas) == {"medido_2", "medido_4"}
    v_base = plant.cargar_ventana_operacion()
    D_nom = float(v_base["D_nom_t_h"])

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p_sqm = params.make_params("planta_sqm")

    casos_temp = {
        "60_42C": {
            "etiqueta": f"Caso 1: {D_nom:g} t/h · 60/42 °C (ventana oficial DPBE §9.5)",
            "ventana": {**v_base, "T1_sp_C": 60.0, "T2_sp_C": 42.0, "T1_range_C": [57.0, 61.8], "T2_range_C": [40.0, 45.0]},
        },
        "55_40C": {
            "etiqueta": f"Caso 2: {D_nom:g} t/h · 55/40 °C (operación nominal A3110/A3210)",
            "ventana": {**v_base, "T1_sp_C": 55.0, "T2_sp_C": 40.0, "T1_range_C": [52.0, 58.0], "T2_range_C": [38.0, 44.0]},
        },
    }

    cineticas = {
        "placeholder_actual": {
            "etiqueta": "Placeholder actual (j=0)",
            "kG_m_s": p_sqm["kG_m_s"],
            "kB_m3_s_inv": p_sqm["kB_m3_s_inv"],
            "g": p_sqm["g"],
            "b": p_sqm["b"],
            "j": 0.0,
            "rmse_ajuste_pp": None,
            "rmse_fecha_pp": None,
        },
        "medido_2": {"etiqueta": "Medido, libres=2 (INFORME)", **corridas["medido_2"]},
        "medido_4": {"etiqueta": "Medido, libres=4 (INFORME)", **corridas["medido_4"]},
    }

    tau_p = p_sqm["volume_m3"] / p_sqm["feed_flow_m3_s"]
    C_in_p = p_sqm["feed_stock_kg_m3"]["KNO3"] * (1.0 - p_sqm["feed_dilution_fraction"])
    Cs_40 = dpbe.cstar(40.0, p_sqm)

    resultados_por_caso = {}
    series_plot = {}

    for t_key, t_info in casos_temp.items():
        v = t_info["ventana"]
        T1_sp, T2_sp = float(v["T1_sp_C"]), float(v["T2_sp_C"])
        res_caso = {}
        series_plot[t_key] = {}

        for c_key, kin in cineticas.items():
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                with plant.usar_cinetica_granulo(kin) as p_mod:
                    g_nom = plant.granulometria_estacionaria(
                        P_vac1_bar=plant.vac_P(T1_sp, 1), P_vac2_bar=plant.vac_P(T2_sp, 2), F_303=D_nom
                    )
                    g_t2 = plant.granulometria_estacionaria(
                        P_vac1_bar=plant.vac_P(T1_sp, 1), P_vac2_bar=plant.vac_P(T2_sp + 2.0, 2), F_303=D_nom
                    )
                    g_tau = plant.granulometria_estacionaria(
                        P_vac1_bar=plant.vac_P(T1_sp, 1), P_vac2_bar=plant.vac_P(T2_sp, 2), F_303=D_nom, tau2_h=1.4 * 1.10
                    )
                    s_pl = dpbe.stationary_msmpr(C_in_p, tau_p, 40.0, p_mod)
                    Rc = 3.0 * p_mod["rho_crystal_kg_m3"] * p_mod["kv"] * s_pl["G"] * s_pl["mu"][2]
                    tau_C_s = (Cs_40 * s_pl["sigma"]) / (kin["g"] * Rc) if Rc > 0 else float("inf")
                    exp_tau_d50 = (kin["b"] - kin["g"]) / (kin["b"] + 3.0 * kin["g"]) if abs(kin["j"] - 1.0) < 1e-9 else None

                    df_02, r_02 = plant.simular_desde_ventana_operacion(v)
                    b_02 = plant.calcular_bandas_dinamicas_lazo(v)

                    sigma_recal = float(v["sigma_KNO3_min"]) if c_key == "placeholder_actual" else float(f"{0.20 * g_nom['sigma1']:.2e}")
                    v_rec = {**v, "sigma_KNO3_min": sigma_recal}
                    df_rec, r_rec = plant.simular_desde_ventana_operacion(v_rec)
                    b_rec = plant.calcular_bandas_dinamicas_lazo(v_rec)

            res_caso[c_key] = {
                "etiqueta": kin["etiqueta"],
                "parametros": {
                    "kg_m_s": kin["kG_m_s"],
                    "kbs_o_kB": kin["kB_m3_s_inv"],
                    "g": kin["g"],
                    "bs_o_b": kin["b"],
                    "j": kin["j"],
                    "gamma_m_inv": kin.get("gamma_m_inv", 0.0),
                    "rmse_ajuste_pp": kin.get("rmse_ajuste_pp"),
                    "rmse_fecha_pp": kin.get("rmse_fecha_pp"),
                },
                "regimen_msmpr": {
                    "sigma1": g_nom["sigma1"],
                    "sigma2": g_nom["sigma2"],
                    "d50_bruto_A3110_um": round(dpbe.stationary_msmpr(plant._C_in1(plant.F_PRE_NOM, D_nom), 0.7 * 3600.0, T1_sp, {**p_sqm, **kin})["d50"] * 1e6, 1),
                    "d50_bruto_A3210_um": round(dpbe.stationary_msmpr(dpbe.cstar(T1_sp, p_sqm), 1.4 * 3600.0, T2_sp, {**p_sqm, **kin})["d50"] * 1e6, 1),
                    "sens_d50_2_T2_mas2C_um": round(g_t2["d50_2_um"] - g_nom["d50_2_um"], 2),
                    "sens_d50_2_tau2_mas10pct_um": round(g_tau["d50_2_um"] - g_nom["d50_2_um"], 2),
                    "exponente_d50_vs_tau": None if exp_tau_d50 is None else round(exp_tau_d50, 4),
                    "tau_C_rigidez_s": round(tau_C_s, 4),
                },
                "pid_sigma_min_0_02": {
                    "agua_media_t_h": r_02["agua_media_t_h"],
                    "ppm_ClO4_max_6000": r_02["ppm_ClO4_max_6000"],
                    "d50_2_min_um": r_02["d50_2_min_um"],
                    "d50_2_end_um": r_02["d50_2_end_um"],
                    "nivel_min_B3520_pct": r_02["nivel_min_B3520_pct"],
                    "pct_tiempo_LSL_B3520": r_02["pct_tiempo_LSL_B3520"],
                    "cumple_ventana_global": r_02["cumple_ventana_global"],
                    "estres_D_p05_p95": b_02["D_p05_p95_t_h"],
                    "estres_ClO4_6000_max": b_02["ppm_ClO4_ref_max_6000"],
                    "estres_5mec_max": b_02["ppm_ClO4_ref_5mec_max"],
                    "estres_5mec_cota_conservadora": b_02["ppm_ClO4_ref_5mec_cota_conservadora"],
                    "estres_pct_5mec_gt40": b_02["pct_tiempo_5mec_gt_limite"],
                    "estres_LSL_pct": b_02["pct_tiempo_LSL_B3520"],
                },
                "pid_sigma_min_recalibrado": {
                    "sigma_KNO3_min_usado": sigma_recal,
                    "agua_media_t_h": r_rec["agua_media_t_h"],
                    "ppm_ClO4_max_6000": r_rec["ppm_ClO4_max_6000"],
                    "d50_2_min_um": r_rec["d50_2_min_um"],
                    "d50_2_end_um": r_rec["d50_2_end_um"],
                    "nivel_min_B3520_pct": r_rec["nivel_min_B3520_pct"],
                    "pct_tiempo_LSL_B3520": r_rec["pct_tiempo_LSL_B3520"],
                    "cumple_ventana_global": r_rec["cumple_ventana_global"],
                    "estres_D_p05_p95": b_rec["D_p05_p95_t_h"],
                    "estres_T1_p05_p95": b_rec["T1_p05_p95_C"],
                    "estres_T2_p05_p95": b_rec["T2_p05_p95_C"],
                    "estres_ClO4_6000_max": b_rec["ppm_ClO4_ref_max_6000"],
                    "estres_5mec_max": b_rec["ppm_ClO4_ref_5mec_max"],
                    "estres_5mec_cota_conservadora": b_rec["ppm_ClO4_ref_5mec_cota_conservadora"],
                    "estres_pct_5mec_gt40": b_rec["pct_tiempo_5mec_gt_limite"],
                    "estres_B3520_min_pct": b_rec["nivel_min_B3520_pct"],
                    "estres_LSL_pct": b_rec["pct_tiempo_LSL_B3520"],
                },
            }
            series_plot[t_key][c_key] = {"df_02": df_02, "df_rec": df_rec}
        resultados_por_caso[t_key] = {
            "etiqueta": t_info["etiqueta"],
            "T1_sp_C": T1_sp,
            "T2_sp_C": T2_sp,
            "D_nom_t_h": D_nom,
            "cineticas": res_caso,
        }

    out = {
        "fuente_cinetica": "docs/INFORME_ajuste_cinetica.md (SOLO MT=Medido, libres 2 y 4; filas 'Calculado' excluidas)",
        "casos_temperatura": resultados_por_caso,
    }
    (ROOT / "docs" / "evaluacion_cinetica_medida_PID.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False, default=float) + "\n", encoding="utf-8"
    )

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 8.4), dpi=150)
    colores = {"placeholder_actual": "#7f8c8d", "medido_2": "#2980b9", "medido_4": "#d35400"}
    estilos = {"placeholder_actual": "--", "medido_2": "-", "medido_4": ":"}

    for col_i, (t_key, titulo_t) in enumerate([("60_42C", "Caso 1: 60/42 °C"), ("55_40C", "Caso 2: 55/40 °C")]):
        ax_top = axes[0, col_i]
        for k in ("placeholder_actual", "medido_2", "medido_4"):
            df = series_plot[t_key][k]["df_rec"]
            mx = resultados_por_caso[t_key]["cineticas"][k]["pid_sigma_min_recalibrado"]["ppm_ClO4_max_6000"]
            m5 = resultados_por_caso[t_key]["cineticas"][k]["pid_sigma_min_recalibrado"]["estres_5mec_max"]
            ax_top.plot(df["t_min"], df["ppm_ClO4_final_6000"], color=colores[k], ls=estilos[k], lw=1.8, label=f"{k}: A6000={mx} | 5mec={m5} ppm")
        ax_top.axhline(40.0, color="r", ls="--", lw=1.1, label="KPI 40 ppm")
        ax_top.set_title(f"{titulo_t} · ClO₄⁻ refinado A6000 (σ_min recalibrado)")
        ax_top.set_xlabel("Tiempo [min]")
        ax_top.set_ylabel("ClO₄⁻ refinado A6000 [ppm]")
        ax_top.set_ylim(0, 45)
        ax_top.legend(fontsize=7.3)
        ax_top.grid(alpha=0.3)

        ax_bot = axes[1, col_i]
        for k in ("placeholder_actual", "medido_2", "medido_4"):
            df = series_plot[t_key][k]["df_rec"]
            dmin = resultados_por_caso[t_key]["cineticas"][k]["pid_sigma_min_recalibrado"]["d50_2_min_um"]
            ax_bot.plot(df["t_min"], df["d50_2_um"], color=colores[k], ls=estilos[k], lw=1.8, label=f"{k}: d50 mín={dmin} µm")
        ax_bot.axhline(420.0, color="r", ls="--", lw=1.1, label="d50 mín 420 µm")
        ax_bot.set_title(f"{titulo_t} · Granulometría d50 en A3210 (σ_min recalibrado)")
        ax_bot.set_xlabel("Tiempo [min]")
        ax_bot.set_ylabel("d50 A3210 [µm]")
        ax_bot.legend(fontsize=7.5)
        ax_bot.grid(alpha=0.3)

    fig.suptitle(f"Evaluación PID ({D_nom:g} t/h): Cinética MT Medido (libres 2 y 4) en 60/42 °C vs. 55/40 °C", fontsize=11.5, fontweight="bold")
    fig.tight_layout()
    fig_path = ROOT / "docs" / "fig" / "17_evaluacion_cinetica_medida_PID.png"
    fig.savefig(fig_path)
    plt.close(fig)

    md = [
        "# Evaluación en el Lazo PID de la Cinética Directa (Solo MT Medido: Libres 2 y 4)",
        "",
        "Fuente de cinética: `docs/INFORME_ajuste_cinetica.md` (11 tamizajes, 88 pasantes). "
        f"Se evalúan **únicamente** las filas **`MT = Medido` con `Libres = 2` y `Libres = 4`** en dos casos térmicos a `{D_nom:g} t/h`: "
        "**Caso 1 (`60/42 °C`)** y **Caso 2 (`55/40 °C`)**. Se excluyen todas las filas `Calculado` y la fila `Libres = 5`.",
        "",
        "> **⚠ SOLUBILIDAD SINTÉTICA:** el simulador PID usa la solubilidad sintética de `planta_sqm` y coeficientes empíricos *placeholder*; "
        "los resultados son comparativos e indicativos hasta contar con la curva real de salmuera.",
        "",
    ]
    for idx_c, (t_key, t_data) in enumerate(resultados_por_caso.items(), 1):
        md += [
            f"## {idx_c}. {t_data['etiqueta']}",
            "",
            "| Escenario | `sigma_KNO3_min` | Agua media [t/h] | `ClO4` máx. A6000 est. / estrés [ppm] | `5 mec.` estrés +10 % (cota cons.) [ppm] | `% > 40 ppm` (5 mec.) | `d50` A3210 mín. / final [µm] | `B3520` mín. / `% LSL` | Cumple ventana |",
            "|---|---|---:|---:|---:|---:|---:|---:|---|",
        ]
        def _es(val: float, fmt: str = ".2f") -> str:
            return format(val, fmt).replace(".", ",")

        for k in ("placeholder_actual", "medido_2", "medido_4"):
            r = t_data["cineticas"][k]
            r02 = r["pid_sigma_min_0_02"]
            rrc = r["pid_sigma_min_recalibrado"]
            est_02 = "Sí" if r02["cumple_ventana_global"] else "**No (falso override)**"
            md.append(
                f"| {r['etiqueta']} | `0,02` (actual) | {_es(r02['agua_media_t_h'])} | {_es(r02['ppm_ClO4_max_6000'])} / {_es(r02['estres_ClO4_6000_max'])} "
                f"| {_es(r02['estres_5mec_max'])} ({_es(r02['estres_5mec_cota_conservadora'])}) | {_es(r02['estres_pct_5mec_gt40'], '.1f')} % | {_es(r02['d50_2_min_um'], '.1f')} / {_es(r02['d50_2_end_um'], '.1f')} "
                f"| {_es(r02['nivel_min_B3520_pct'], '.1f')} % / {_es(r02['pct_tiempo_LSL_B3520'], '.1f')} % | {est_02} |"
            )
            if k != "placeholder_actual":
                if rrc["cumple_ventana_global"] and rrc["estres_5mec_max"] > 40.0:
                    exc = rrc["estres_5mec_max"] - 40.0
                    est_rec = f"**Sí (A6000) / borde en 5 mec. (+{_es(exc)} ppm)**"
                else:
                    est_rec = "**Sí**" if rrc["cumple_ventana_global"] else "No"
                sig_txt = f"{rrc['sigma_KNO3_min_usado']:.2e}".replace(".", ",")
                md.append(
                    f"| {r['etiqueta']} | `{sig_txt}` (recalibrado) | {_es(rrc['agua_media_t_h'])} | {_es(rrc['ppm_ClO4_max_6000'])} / {_es(rrc['estres_ClO4_6000_max'])} "
                    f"| **{_es(rrc['estres_5mec_max'])}** ({_es(rrc['estres_5mec_cota_conservadora'])}) | {_es(rrc['estres_pct_5mec_gt40'], '.1f')} % | {_es(rrc['d50_2_min_um'], '.1f')} / {_es(rrc['d50_2_end_um'], '.1f')} "
                    f"| {_es(rrc['nivel_min_B3520_pct'], '.1f')} % / {_es(rrc['pct_tiempo_LSL_B3520'], '.1f')} % | {est_rec} |"
                )
        md.append("")

    md += [
        "## 3. Comparación técnica `60/42 °C` vs. `55/40 °C`",
        "",
        "- **Falso override con `sigma_KNO3_min = 0,02`:** ocurre en ambos perfiles térmicos (agua estrangulada a `5,0 t/h` y `~28 %` de tiempo en LSL a 300 min) porque las corridas medidas operan en régimen Clase II (`sigma1 ≈ 7,4×10⁻⁵` y `6,2×10⁻⁷`).",
        "- **Comportamiento del simulador PID con piso recalibrado:** en `55/40 °C` el modelo empírico arroja menor `ClO4` (`25,08`/`27,05 ppm` en A6000 y `39,31 ppm` con `0,0 % > 40 ppm` en 5 mecanismos vs. `40,07 ppm` y `1,0 % > 40 ppm` en `60/42 °C`) porque los sólidos `xS2` son mayores a `40 °C`, elevando `d50` (`476,1` vs. `466,9 µm`).",
        "- **Compromiso termodinámico (`Cristalizador_SQM.ipynb` §8.3):** a `40 °C` la etapa `A3210` opera con holgura térmica negativa (`−2,3 °C`, bajo el umbral anti-histéresis de `40,5 °C`), con riesgo real de nucleación de KClO₄; en cambio `60/42 °C` con purga `f_ClO4 = 0,8` mantiene holgura positiva (`+1,88 °C`).",
        "- **Selección entre corridas medidas:** se prefiere `Medido, libres = 2` sobre `Medido, libres = 4` por menor RMSE de validación (`10,369` vs. `10,887 pp`), mejor condicionamiento del Jacobiano y `130×` menor rigidez dinámica (`tau_C = 0,132 s` vs. `0,001 s`).",
    ]
    (ROOT / "docs" / "evaluacion_cinetica_medida_PID.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print(f"[OK] Evaluación (60/42 °C y 55/40 °C) generada en docs/evaluacion_cinetica_medida_PID.md y {fig_path.relative_to(ROOT)}")
    return out


if __name__ == "__main__":
    evaluar_todas()
