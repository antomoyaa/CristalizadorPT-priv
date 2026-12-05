"""Genera docs/fig/15_integracion_4dic_antihisteresis_y_bandas_PID.png desde msmpr_core/plant.py y config/ventana_operacion.json."""
from __future__ import annotations

from pathlib import Path
import sys
import warnings

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from msmpr_core import plant


def main() -> Path:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        v = plant.cargar_ventana_operacion()
        m_base = plant.desglosar_clo4_5_mecanismos(4.00, 537.33, 0.0, 1.0, 0.899, C_Mg_MLK_g_L=35.439)
        m_mg = plant.desglosar_clo4_5_mecanismos(4.00, 537.33, 0.0, 1.0, 0.899, C_Mg_MLK_g_L=38.439)
        df_ah0, r_ah0 = plant.simular_protocolo_antihisteresis_kclo4(
            enable_flush=False, T2_nom_C=v["T2_sp_C"], C_ClO4_MLK_g_L=v["C_ClO4_sp_g_L"], d50_um=v["d50_obj_um"]
        )
        df_ah1, r_ah1 = plant.simular_protocolo_antihisteresis_kclo4(
            enable_flush=True, T2_nom_C=v["T2_sp_C"], C_ClO4_MLK_g_L=v["C_ClO4_sp_g_L"], d50_um=v["d50_obj_um"]
        )
        df_pid, r_pid = plant.simular_desde_ventana_operacion(
            v, duration_min=300.0, feed_step_frac=0.10, feed_step_sustained=True, include_ou_noise=True, noise_seed=42
        )

    fig, axes = plt.subplots(2, 2, figsize=(13, 8.2), dpi=150)

    ax = axes[0, 0]
    labels = ["Cavidades\n(no lav.)", "Película\n(lavada)", "Oclusión\ninterna", "Adsorbido", "Red\n(BPS)"]
    vals = [
        m_base["licor_cavidades_ppm"], m_base["licor_retenido_pelicula_ppm"],
        m_base["oclusion_ppm"], m_base["adsorbido_ppm"], m_base["red_cristalina_ppm"],
    ]
    bars = ax.bar(labels, vals, color=["#c0392b", "#2980b9", "#8e44ad", "#f39c12", "#16a085"])
    for b_, val in zip(bars, vals):
        ax.text(b_.get_x() + b_.get_width() / 2, val + 4, f"{val:.1f}", ha="center", va="bottom", fontsize=8.5)
    ax.set_title(f"A. 5 mecanismos ClO4- crudo (base={m_base['crudo_lavado_ppm']} ppm; +3 g/L Mg -> +{m_mg['correccion_Mg_ppm']:.0f} ppm)")
    ax.set_ylabel("ClO4- crudo lavado [ppm]")
    ax.grid(axis="y", alpha=0.3)

    ax = axes[0, 1]
    ax.plot(df_ah0["t_min"], df_ah0["ppm_ClO4_ref"], "r--", lw=1.8, label=f"Sin flush (final={r_ah0['ppm_ClO4_ref_end']} ppm)")
    ax.plot(df_ah1["t_min"], df_ah1["ppm_ClO4_ref"], "g-", lw=2.0, label=f"Con flush 45 °C (final={r_ah1['ppm_ClO4_ref_end']} ppm)")
    ax.axhline(40.0, color="k", ls=":", lw=1.2, label="KPI 40 ppm")
    ax.axvspan(30, 50, color="orange", alpha=0.15, label="Caída T2 (39,5 °C)")
    ax.set_title("B. Protocolo anti-histéresis KClO4 en A3210 (§8.3)")
    ax.set_xlabel("Tiempo [min]")
    ax.set_ylabel("ClO4- refinado [ppm]")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[1, 0]
    ax.plot(df_pid["t_min"], df_pid["ppm_ClO4_final_6000"], color="#1f77b4", lw=1.6, label=f"ClO4- A6000 (máx={r_pid['ppm_ClO4_max_6000']} ppm)")
    ax.axhline(40.0, color="r", ls="--", lw=1.2, label="KPI 40 ppm")
    ax.set_title(f"C. Lazo PID en {v['D_nom_t_h']:g} t/h, {v['T1_sp_C']:g}/{v['T2_sp_C']:g} °C (alim +10% + ruido OU)")
    ax.set_xlabel("Tiempo [min]")
    ax.set_ylabel("ClO4- refinado A6000 [ppm]")
    ax.set_ylim(0, 48)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[1, 1]
    banda_d = v.get("bandas_reales_lazo_PID", {}).get("D_p05_p95_t_h", [])
    ax.plot(df_pid["t_min"], df_pid["F_303_actual_t_h"], color="#2980b9", lw=1.5, label=f"F_303 real (p05-p95={banda_d} t/h)")
    ax.set_xlabel("Tiempo [min]")
    ax.set_ylabel("Agua dilución F_303 [t/h]", color="#2980b9")
    ax2 = ax.twinx()
    ax2.plot(df_pid["t_min"], df_pid["level_B3520_pct"], color="#27ae60", lw=1.6, label=f"Nivel B3520 (mín={r_pid['nivel_min_B3520_pct']}%)")
    ax2.axhline(20.0, color="r", ls=":", lw=1.1, label="LSL 20 %")
    ax2.set_ylabel("Nivel B3520 [%]", color="#27ae60")
    ax2.set_ylim(0, 100)
    ax.set_title("D. Seguimiento FIRC 3103 y balance hidráulico B3520")
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, fontsize=7.5, loc="lower right")
    ax.grid(alpha=0.3)

    fig.tight_layout()
    out_png = ROOT / "docs" / "fig" / "15_integracion_4dic_antihisteresis_y_bandas_PID.png"
    fig.savefig(out_png)
    plt.close(fig)
    print(f"[OK] Figura generada: {out_png.relative_to(ROOT)} ({out_png.stat().st_size:,} bytes)")
    return out_png


if __name__ == "__main__":
    main()
