"""Auditoria OAT de sensibilidad y coherencia de la rama PID."""
from __future__ import annotations

import json
from pathlib import Path
import sys
import warnings

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import pandas as pd
from msmpr_core import plant


def _run(overrides: dict | None = None, **kw):
    v = plant.cargar_ventana_operacion()
    if overrides:
        v.update(overrides)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return plant.simular_desde_ventana_operacion(v, duration_min=180.0, **kw)


def main():
    print("=== 1. AUDITORIA OAT (SI MUEVO UN PARAMETRO EN ventana_operacion.json, ¿VARIA?) ===")
    _, r0 = _run()
    checks = [
        ("T1_sp_C (60 -> 55 C)", {"T1_sp_C": 55.0, "T1_range_C": [52.0, 58.0]}, {}, "T1_end_C"),
        ("T2_sp_C (42 -> 38 C)", {"T2_sp_C": 38.0, "T2_range_C": [36.0, 42.0]}, {}, "T2_end_C"),
        ("T2_sp_C -> coprecip (42 -> 36 C)", {"T2_sp_C": 36.0, "T2_range_C": [34.0, 40.0]}, {}, "ppm_ClO4_max_6000"),
        ("D_nom_t_h (15 -> 10 t/h)", {"D_nom_t_h": 10.0}, {}, "agua_media_t_h"),
        ("D_max_t_h (27.14 -> 18.0 t/h)", {"D_max_t_h": 18.0}, {}, "agua_media_t_h"),
        ("alpha_nom (0.20 -> 0.12)", {"alpha_nom": 0.12}, {}, "alpha_media_pct"),
        ("alpha_max (0.35 -> 0.25)", {"alpha_max": 0.25}, {}, "ppm_ClO4_max_6000"),
        ("C_ClO4_sp_g_L (4.0 -> 3.6 g/L)", {"C_ClO4_sp_g_L": 3.60}, {}, "alpha_media_pct"),
        ("C_ClO4_sat_g_L (4.5 -> 3.8 g/L)", {"C_ClO4_sat_g_L": 3.80}, {}, "ppm_ClO4_max_6000"),
        ("sigma_KNO3_min (0.02 -> 0.115)", {"sigma_KNO3_min": 0.115}, {}, "agua_media_t_h"),
        ("B3520_V_m3 (150 -> 80 m3)", {"B3520_V_m3": 80.0}, {}, "nivel_min_B3520_pct"),
        ("B3520_L0_pct (65 -> 40 %)", {"B3520_L0_pct": 40.0}, {}, "nivel_min_B3520_pct"),
        ("agua_real_ref_t_h (19.96 -> 25.0)", {"agua_real_ref_t_h": 25.0}, {}, "ahorro_agua_vs_real_pct"),
        ("temp_cascade (False -> True)", {"temp_cascade": True}, {}, "T2_end_C"),
        ("use_AIT3105 (True -> False)", {"use_AIT3105": False}, {}, "ppm_ClO4_max_6000"),
        ("use_AIC3522 (True -> False)", {"use_AIC3522": False}, {}, "ppm_ClO4_max_6000"),
        ("clo4_step_ppm (650 -> 1200 ppm)", {}, {"clo4_step_ppm": 1200.0}, "ppm_ClO4_max_6000"),
    ]
    rows, n_dead = [], 0
    for label, ov, kw, metric in checks:
        _, r1 = _run(ov, **kw)
        v0, v1 = r0[metric], r1[metric]
        delta = round(float(v1) - float(v0), 4)
        ok = abs(delta) > 1e-6
        if not ok:
            n_dead += 1
        rows.append({"Parametro": label, "Metrica": metric, "Base": v0, "Movido": v1, "Delta": delta, "Estado": "OK" if ok else "SIN_EFECTO"})
    print(pd.DataFrame(rows).to_string(index=False))
    print(f"\nResultado OAT: {len(rows) - n_dead}/{len(rows)} parámetros producen variación real.")

    print("\n=== 2. COHERENCIA ENTRE ARCHIVOS (config/ vs docs/) ===")
    vjson = json.loads((ROOT / "config" / "ventana_operacion.json").read_text(encoding="utf-8"))
    print("  fuente_datos_modelo:", vjson.get("fuente_datos_modelo"))
    for doc_rel in ("README.md", "docs/tabla_resultados.md", "docs/DECISIONES_Y_PENDIENTES.md", "docs/control_PID_P&ID.md"):
        p = ROOT / doc_rel
        if not p.exists():
            continue
        txt = p.read_text(encoding="utf-8")
        flags = []
        if any(s in txt for s in ("250.3", "250,3", "522.9", "522,9")):
            flags.append("cifras_antiguas_250/523")
        if "AIC 3255" in txt:
            flags.append("tag_antiguo_AIC_3255")
        if any(s in txt for s in ("128 passed", "112 passed", "96 passed")):
            flags.append("conteo_pytest_viejo")
        print(f"  {doc_rel:34s}: {'OK' if not flags else ', '.join(flags)}")
    if n_dead > 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
