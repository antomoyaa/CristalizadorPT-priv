"""Auditoria integral de la rama PID: resultados, conexion datos->graficos, variaciones y docs."""
from __future__ import annotations

import json
from pathlib import Path
import re
import subprocess
import sys
import warnings

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from msmpr_core import plant


def check_ventana_and_results():
    print("=" * 78)
    print("1. NUEVOS RESULTADOS EN PID (config/ventana_operacion.json)")
    print("=" * 78)
    v = json.loads((ROOT / "config" / "ventana_operacion.json").read_text(encoding="utf-8"))
    print(f"  fuente_datos_modelo          : {v.get('fuente_datos_modelo')}")
    print(f"  setpoint activo (f=0.8)      : D={v['D_nom_t_h']} t/h | T={v['T1_sp_C']}/{v['T2_sp_C']} C | D50_obj={v['d50_obj_um']} um")
    print(f"  setpoint sin purga (f=1.0)   : {v.get('setpoint_sin_purga_modelo')}")
    print(f"  temp_cascade default         : {v.get('temp_cascade')}")
    mec = v.get("mecanismos_clo4_lavado", {})
    print(f"  Mg placeholder (§8.1)        : {mec.get('sens_Mg_licor_ppm_per_g_L')} ppm/(g/L) | Mg_ref A3210={mec.get('Mg_ref_A3210_g_L')} g/L")
    b = v.get("bandas_reales_lazo_PID", {})
    print(f"  bandas PID (+10% alim + OU)  : D_p05_p95={b.get('D_p05_p95_t_h')} | err_FIRC_p95={b.get('error_seguimiento_FIRC_p95_t_h')} t/h")
    print(f"                                 T1={b.get('T1_p05_p95_C')} C | T2={b.get('T2_p05_p95_C')} C | ClO4_max_6000={b.get('ppm_ClO4_ref_max_6000')} ppm | 5mec_max={b.get('ppm_ClO4_ref_5mec_max')} ppm")
    print(f"                                 B3520_min={b.get('nivel_min_B3520_pct')} % | LSL={b.get('pct_tiempo_LSL_B3520')} % | cumple={b.get('cumple_kpi_alim_10pct')}")
    ah = v.get("antihisteresis_kclo4", {})
    print(f"  anti-histeresis (45 C flush) : sin_flush={ah.get('sin_flush', {}).get('ppm_ClO4_ref_end')} ppm -> con_flush={ah.get('con_flush', {}).get('ppm_ClO4_ref_end')} ppm")
    p97 = v.get("perturbacion_real_ssk_9_7", {})
    print(f"  benchmark OU §9.7 (sin purga): >40ppm={p97.get('sin_purga_solo_lazo_dil_pct_gt40')} % | ref_medio={p97.get('sin_purga_solo_lazo_dil_ref_medio_ppm')} ppm")
    return v


def check_graph_linkage():
    print("\n" + "=" * 78)
    print("2. CONEXION DATOS -> CODIGO -> GRAFICOS (docs/fig/*.png)")
    print("=" * 78)
    fig_dir = ROOT / "docs" / "fig"
    pngs = sorted(fig_dir.glob("*.png"))
    code_sources = {
        str(p.relative_to(ROOT)): p.read_text(encoding="utf-8", errors="ignore")
        for p in list((ROOT / "scripts").glob("*.py")) + list((ROOT / "notebooks").glob("*.ipynb"))
    }
    plant_mtime = (ROOT / "msmpr_core" / "plant.py").stat().st_mtime
    orphans, stale = [], []
    for png in pngs:
        name = png.name
        gens = [src for src, txt in code_sources.items() if name in txt]
        is_stale = png.stat().st_mtime < plant_mtime - 2.0
        status = []
        if not gens:
            orphans.append(name)
            status.append("HUERFANO")
        if is_stale:
            stale.append(name)
            status.append("ANTERIOR_A_PLANT_PY")
        tag = "OK" if not status else " | ".join(status)
        print(f"  {name:52s} <- {', '.join(gens) if gens else '-':40s} [{tag}]")
    print(f"\n  Resumen graficos: {len(pngs)} PNGs | huerfanos={len(orphans)} | anteriores a plant.py={len(stale)}")
    for nb_path in sorted((ROOT / "notebooks").glob("*.ipynb")):
        nb = json.loads(nb_path.read_text(encoding="utf-8"))
        errs = [
            (idx, o.get("ename"), o.get("evalue"))
            for idx, c in enumerate(nb.get("cells", []))
            for o in c.get("outputs", [])
            if o.get("output_type") == "error"
        ]
        print(f"  Notebook {nb_path.name:40s}: errores_guardados={len(errs)}")
        for e in errs:
            print(f"    [ERROR] celda {e[0]}: {e[1]}: {e[2]}")


def check_data_driven_variation():
    print("\n" + "=" * 78)
    print("3. VERIFICACION DE SERIES DINAMICAS (SI CAMBIA UN DATO, CAMBIA LA CURVA)")
    print("=" * 78)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        df_a, _ = plant.simular_desde_ventana_operacion(duration_min=120.0)
        df_b, _ = plant.simular_desde_ventana_operacion(
            {**plant.cargar_ventana_operacion(), "D_nom_t_h": 10.0, "T2_sp_C": 39.0, "T2_range_C": [37.0, 42.0]},
            duration_min=120.0,
        )
        d_f303 = abs(float(df_a["F_303_actual_t_h"].mean() - df_b["F_303_actual_t_h"].mean()))
        d_t2 = abs(float(df_a["T2_C"].iloc[-1] - df_b["T2_C"].iloc[-1]))
        d_clo4 = abs(float(df_a["ppm_ClO4_final_6000"].max() - df_b["ppm_ClO4_final_6000"].max()))
        print(f"  simular_desde_ventana_operacion : dF303={d_f303:.2f} | dT2={d_t2:.2f} | dClO4={d_clo4:.2f} -> {'OK' if min(d_f303, d_t2, d_clo4) > 0 else 'FAIL'}")

        m0 = plant.desglosar_clo4_5_mecanismos(C_ClO4_MLK_g_L=4.0, d50_um=537.33, C_Mg_MLK_g_L=35.439)
        m1 = plant.desglosar_clo4_5_mecanismos(C_ClO4_MLK_g_L=4.8, d50_um=480.0, C_Mg_MLK_g_L=40.0, agua_lav_ratio=1.5)
        print(f"  desglosar_clo4_5_mecanismos     : base={m0['refinado_esperado_ppm']} -> pert={m1['refinado_esperado_ppm']} ppm (dMg={m1['correccion_Mg_ppm']}) -> {'OK' if m1['refinado_esperado_ppm'] != m0['refinado_esperado_ppm'] else 'FAIL'}")

        _, ah1 = plant.simular_protocolo_antihisteresis_kclo4(enable_flush=True, T2_dip_C=39.5, C_ClO4_MLK_g_L=4.0)
        _, ah2 = plant.simular_protocolo_antihisteresis_kclo4(enable_flush=True, T2_dip_C=38.0, C_ClO4_MLK_g_L=4.8)
        print(f"  antihisteresis_kclo4            : base_end={ah1['ppm_ClO4_ref_end']} -> alto_ClO4={ah2['ppm_ClO4_ref_end']} ppm -> {'OK' if ah2['ppm_ClO4_ref_end'] != ah1['ppm_ClO4_ref_end'] else 'FAIL'}")

        s08 = plant.seleccionar_regimen_ventana(0.8)
        s10 = plant.seleccionar_regimen_ventana(1.0)
        s12 = plant.seleccionar_regimen_ventana(1.2)
        ok_sched = (s08["D_nom_t_h"] != s10["D_nom_t_h"]) and (s12["purga_forzada"] is True)
        print(f"  seleccionar_regimen_ventana     : f=0.8->({s08['D_nom_t_h']},{s08['T1_sp_C']}/{s08['T2_sp_C']}) | f=1.0->({s10['D_nom_t_h']},{s10['T1_sp_C']}/{s10['T2_sp_C']}) | f=1.2->purga={s12['purga_forzada']} -> {'OK' if ok_sched else 'FAIL'}")


def check_docs_consistency():
    print("\n" + "=" * 78)
    print("4. AUDITORIA DE INCONSISTENCIAS EN DOCUMENTACION (README y docs/)")
    print("=" * 78)
    for rel in (
        "README.md",
        "docs/tabla_resultados.md",
        "docs/DECISIONES_Y_PENDIENTES.md",
        "docs/control_PID_P&ID.md",
        "docs/ROADMAP_control_por_etapas.md",
        "docs/PLAN_ENTREGA_FINAL.md",
        "docs/bloque2_resultados_y_alertas.md",
        "docs/evaluacion_economica_E3.md",
    ):
        p = ROOT / rel
        if not p.exists():
            continue
        txt = p.read_text(encoding="utf-8")
        issues = []
        old_counts = sorted({int(x) for x in re.findall(r"\b(\d+)\s+passed\b", txt) if int(x) < 134})
        if old_counts:
            issues.append(f"conteo_pytest_viejo={old_counts}")
        if "AIC 3255" in txt:
            issues.append("tag_viejo_AIC_3255")
        if any(s in txt for s in ("250.3", "250,3", "522.9", "522,9")):
            issues.append("cifras_viejas_250/523")
        if rel in ("README.md", "docs/tabla_resultados.md", "docs/DECISIONES_Y_PENDIENTES.md"):
            if not any(w in txt.lower() for w in ("antihisteresis", "anti-hist", "histeresis", "histéresis")):
                issues.append("falta_resumen_4dic")
        print(f"  {rel:38s}: {'OK' if not issues else ' | '.join(issues)}")
    f13 = sorted([p.name for p in (ROOT / "docs" / "fig").glob("13_*.png")])
    if len(f13) > 1:
        print(f"  [AVISO] Prefijo 13_ duplicado en docs/fig/: {f13}")
    if (ROOT / "docs" / "Guia_ajuste_parametros_SQM.pdf").exists():
        print("  [AVISO] docs/Guia_ajuste_parametros_SQM.pdf sigue versionado.")


def check_scripts_smoke():
    print("\n" + "=" * 78)
    print("5. EJECUCION DE SCRIPTS PRINCIPALES CON LOS DATOS DEL REPO")
    print("=" * 78)
    for sc in (
        "scripts/exportar_ventana_operacion.py",
        "scripts/auditar_sensibilidad_pid.py",
        "scripts/barrido_dilucion.py",
        "scripts/evaluacion_economica_e3.py",
    ):
        p = ROOT / sc
        if not p.exists():
            continue
        cp = subprocess.run([sys.executable, str(p)], cwd=str(ROOT), capture_output=True, text=True)
        print(f"  {sc:42s}: {'OK' if cp.returncode == 0 else f'FAIL (rc={cp.returncode})'}")
        if cp.returncode != 0:
            print("    stderr:", cp.stderr.strip()[-400:])


if __name__ == "__main__":
    check_ventana_and_results()
    check_graph_linkage()
    check_data_driven_variation()
    check_docs_consistency()
    check_scripts_smoke()
