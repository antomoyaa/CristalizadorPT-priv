"""Regenera config/datos_sqm_notebook.json leyendo Cristalizador_SQM.ipynb (estricto: sin valores por defecto).

Uso:  python scripts/extraer_datos_notebook.py [ruta_notebook]
Ejecutar tras cada cambio del notebook y ANTES de scripts/exportar_ventana_operacion.py.
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from msmpr_core import datos_notebook as dn

if __name__ == "__main__":
    datos = dn.extraer_desde_notebook(sys.argv[1] if len(sys.argv) > 1 else None)
    ruta = dn.guardar_snapshot(datos)
    print(f"[OK] {ruta.relative_to(ROOT)} regenerado desde el notebook")
    print("  MLK ClO4 de referencia [g/L]:", datos["mecanismos"]["C_ClO4_MLK_ref_g_L"])
    print("  Regimenes:", {k: ("factible" if v["factible"] else "INFACTIBLE") for k, v in datos["regimenes"].items()})
