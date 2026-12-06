"""Extractor estricto de los datos del modelo DPBE·MSMPR (Cristalizador_SQM.ipynb) para el control PID.

Reemplaza los diccionarios copiados a mano en `plant.py`: los valores se LEEN del notebook (entradas del código
y salidas guardadas) y se guardan en `config/datos_sqm_notebook.json` (snapshot). `plant.py` carga ese snapshot;
`tests/test_consistencia_notebook.py` falla si el snapshot ya no coincide con el notebook.

Reglas (AGENTS.md): sin valores inventados y sin respaldo silencioso. Si un dato no se encuentra, se lanza
`ExtraccionError` indicando qué patrón falló; nunca se cae a un valor por defecto.

Regenerar el snapshot tras cambiar el notebook:  python scripts/extraer_datos_notebook.py
"""
from __future__ import annotations

import json
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RUTA_NOTEBOOK = ROOT / "Cristalizador_SQM.ipynb"
RUTA_SNAPSHOT = ROOT / "config" / "datos_sqm_notebook.json"

# Niveles de ClO4 de entrada (x base) que evalúa la malla CSD*(D,T,R) del notebook (§9.6).
# Un nivel de esta lista que NO aparece en la tabla de resultados del notebook se registra como infactible.
NIVELES_CLO4_ENTRADA = (0.8, 1.0, 1.2)

_NUM = r"-?[0-9]+(?:\.[0-9]+)?"


class ExtraccionError(RuntimeError):
    """Un dato esperado no está en el notebook (cambió el formato o falta la salida guardada)."""


def _f(x: str) -> float:
    return float(x) + 0.0  # normaliza -0.0


def _cargar(ruta: Path | None) -> dict:
    ruta = Path(ruta) if ruta else RUTA_NOTEBOOK
    if not ruta.exists():
        raise ExtraccionError(f"No existe {ruta}")
    return json.loads(ruta.read_text(encoding="utf-8"))


def _texto_salida(celda: dict) -> str:
    partes = []
    for o in celda.get("outputs", []):
        if o.get("output_type") == "stream":
            partes.append("".join(o.get("text", [])))
        else:
            partes.append("".join(o.get("data", {}).get("text/plain", [])))
    return "\n".join(partes)


def _celdas_codigo(nb: dict) -> list[dict]:
    return [c for c in nb.get("cells", []) if c.get("cell_type") == "code"]


def _salida_con(nb: dict, *marcas: str) -> str:
    """Texto de salida de la PRIMERA celda de código cuyas salidas contienen todas las marcas."""
    for c in _celdas_codigo(nb):
        t = _texto_salida(c)
        if all(m in t for m in marcas):
            return t
    raise ExtraccionError(f"Ninguna salida del notebook contiene las marcas {marcas}")


def _buscar(patron: str, texto: str, que: str, flags: int = 0) -> re.Match:
    m = re.search(patron, texto, flags)
    if not m:
        raise ExtraccionError(f"No se encontró {que} (patrón: {patron[:90]})")
    return m


def _fuente_codigo(nb: dict) -> str:
    return "\n".join("".join(c.get("source", [])) for c in _celdas_codigo(nb))


def _fila(texto: str, etiqueta: str, n_num: int, que: str) -> list[float]:
    """Primeros n_num números de la fila de una tabla pandas que empieza (tras el índice) con `etiqueta`."""
    pat = rf"^\s*(?:\d+\s+)?{etiqueta}\s+" + r"\s+".join([f"({_NUM}|NaN)"] * n_num)
    m = _buscar(pat, texto, f"fila '{que}'", re.M)
    return [float("nan") if g == "NaN" else _f(g) for g in m.groups()]


# --------------------------------------------------------------------------------------------------------------------
def _mecanismos(nb: dict, src: str) -> dict:
    t51 = _salida_con(nb, "antes de lavar [ppm]", "licor en cavidades", "crudo, lavado [ppm]")
    pel = _fila(t51, "licor retenido", 3, "licor retenido")
    cav = _fila(t51, "licor en cavidades", 3, "licor en cavidades")
    ads = _fila(t51, "adsorbido", 3, "adsorbido")
    ocl = _fila(t51, "oclusión", 3, "oclusión")
    red = _fila(t51, "red cristalina", 3, "red cristalina")

    t59 = _salida_con(nb, "evaporación total [t/h]", "KNO₃ producido [t/h]", "D50 A3210 [µm]")
    m_d50 = _buscar(rf"^\s*\d+\s+27\.14\s+({_NUM})\s+({_NUM})", t59, "D50 a la dilución de diseño 27,14 t/h", re.M)

    t_mg = _salida_con(nb, "Mg de referencia [g/L]")
    m_mg = _buscar(
        r"Mg de referencia \[g/L\]:\s*\{1:\s*(?:np\.float64\()?([0-9.]+)\)?,\s*2:\s*(?:np\.float64\()?([0-9.]+)\)?\}"
        r"\s*\|\s*sensibilidad:\s*([0-9.]+)\s*ppm/\(g/L\)", t_mg, "Mg de referencia y sensibilidad")
    m_sig = _buscar(r"sigma_ZM = ([0-9.]+)", _salida_con(nb, "sigma_ZM ="), "sigma_ZM")
    m_beta = _buscar(r"([0-9.]+) ppm/\(g/kg\)", _salida_con(nb, "ppm/(g/kg)"), "beta_Mg (ppm por g/kg crudo)")

    return {
        "D50_ref_um": _f(m_d50.group(2)),
        "C_ClO4_MLK_ref_g_L": _f(_buscar(r'"MLK_ClO4_g_L":\s*(' + _NUM + ")", src, "MLK_ClO4_g_L (HIST)").group(1)),
        "eta_f_base": _f(_buscar(r'"eta_f_base":\s*(' + _NUM + ")", src, "eta_f_base").group(1)),
        "eta_ads": _f(_buscar(r'"eta_ads":\s*(' + _NUM + ")", src, "eta_ads").group(1)),
        "f_cavidad": _f(_buscar(r'"f_cavidad":\s*(' + _NUM + ")", src, "f_cavidad").group(1)),
        "pelicula_antes_ppm_ref": pel[0],
        "cavidades_antes_ppm_ref": cav[0],
        "adsorbido_antes_ppm_ref": ads[0],
        "oclusion_ppm_ref": ocl[0],
        "red_cristalina_ppm_ref": red[0],
        "eta_refinacion_6000": _f(_buscar(r'"eta_refinacion":\s*(' + _NUM + ")", src, "eta_refinacion").group(1)),
        "sigma_ZM_KClO4": _f(m_sig.group(1)),
        "Mg_ref_A3110_g_L": round(_f(m_mg.group(1)), 4),
        "Mg_ref_A3210_g_L": round(_f(m_mg.group(2)), 4),
        "beta_Mg_crudo_ppm_per_g_kg": _f(m_beta.group(1)),
        "sens_Mg_licor_ppm_per_g_L": _f(m_mg.group(3)),
    }


def _perturbacion(nb: dict, src: str) -> dict:
    m = _buscar(
        r'PERT\s*=\s*\{"cv_conc":\s*(' + _NUM + r'),\s*"tc_conc_h":\s*(' + _NUM + r'),\s*"cv_ClO4":\s*(' + _NUM +
        r'),\s*"tc_ClO4_h":\s*(' + _NUM + r")\}", src, "diccionario PERT (AQ SSKd.xlsx)")
    t = _salida_con(nb, "C · con lazo, set point 9.5", "Perturbación: concentración + ClO₄ del SSK")
    t = t[t.index("Perturbación: concentración + ClO₄ del SSK"):]
    iC = _buscar(r"C · con lazo, set point 9\.5", t, "bloque C (lazo, set point 9.5)").start()
    bloque = t[iC:t.index("D · sin lazo", iC)]
    def val(etq):
        return _f(_buscar(rf"^{etq}\s+({_NUM})", bloque, f"'{etq}' en bloque C", re.M).group(1))
    return {
        "cv_conc": _f(m.group(1)), "tc_conc_h": _f(m.group(2)),
        "cv_ClO4": _f(m.group(3)), "tc_ClO4_h": _f(m.group(4)),
        "sin_purga_solo_lazo_dil_pct_gt40": val(r"tiempo con refinado > 40 ppm \[%\]"),
        "sin_purga_solo_lazo_dil_pct_coprec": val(r"tiempo con KClO₄ coprecipitado \[%\]"),
        "sin_purga_solo_lazo_dil_ref_medio_ppm": val(r"refinado medio \[ppm\]"),
    }


def _regimenes(nb: dict) -> dict:
    t = _salida_con(nb, "ClO₄ entrada [× base]", "pérdida de producción [%]", "holgura KClO₄ A3210 [°C]")
    n = _NUM
    # pandas parte la tabla ancha en 3 bloques: (f, D, T1, T2) | (D50, ClO4 incorporado, pérdida) | (ClO4 refinado, holgura)
    b1 = re.findall(rf"^\s*(\d+)\s+({n})\s+({n})\s+({n})\s+({n})\s*$", t, re.M)
    b2 = re.findall(rf"^\s*(\d+)\s+({n})\s+({n})\s+({n})\s*$", t, re.M)
    b3 = re.findall(rf"^\s*(\d+)\s+({n})\s+({n})\s*$", t, re.M)
    if not b1 or not (len(b1) == len(b2) == len(b3)):
        raise ExtraccionError(f"Tabla CSD*(D,T,R) ilegible: filas por bloque {len(b1)}, {len(b2)}, {len(b3)}")
    filas = []
    for r1, r2, r3 in zip(b1, b2, b3):
        if not (r1[0] == r2[0] == r3[0]):
            raise ExtraccionError("Los índices de los bloques de la tabla CSD* no coinciden")
        filas.append({
            "f": _f(r1[1]), "D_t_h": _f(r1[2]), "T1_C": _f(r1[3]), "T2_C": _f(r1[4]),
            "D50_um": _f(r2[1]), "ClO4_inc_ppm": _f(r2[2]), "perdida_prod_pct": _f(r2[3]),
            "ClO4_ref_ppm": _f(r3[1]), "holgura_C": _f(r3[2]),
        })
    out = {}
    for f in NIVELES_CLO4_ENTRADA:
        grupo = sorted((x for x in filas if math.isclose(x["f"], f)), key=lambda x: x["D_t_h"])
        clave = f"{f:g}" if f != 1.0 else "1.0"
        if not grupo:
            out[clave] = {
                "f_ClO4_entrada": f, "factible": False, "recomendado": None,
                "nota": "Sin puntos factibles en toda la malla (D, T1, T2) del notebook (§9.6); "
                        "exige purga obligatoria AIC 3522 -> FV 3522.",
            }
            continue
        malla = [{k: x[k] for k in ("D_t_h", "T1_C", "T2_C", "D50_um", "ClO4_inc_ppm", "ClO4_ref_ppm",
                                    "perdida_prod_pct", "holgura_C")} for x in grupo]
        g = grupo[0]  # recomendado = menor agua de dilución factible (la tabla del notebook va ordenada por [f, D])
        out[clave] = {
            "f_ClO4_entrada": f, "factible": True,
            "recomendado": {
                "D_nom_t_h": g["D_t_h"], "T1_sp_C": g["T1_C"], "T2_sp_C": g["T2_C"],
                "D50_A3210_um": g["D50_um"], "ClO4_incorporado_ppm": g["ClO4_inc_ppm"],
                "ClO4_refinado_ppm": g["ClO4_ref_ppm"], "perdida_produccion_pct": g["perdida_prod_pct"],
                "holgura_KClO4_C": g["holgura_C"],
            },
            "malla": malla,
        }
    if "0.8" not in out or "1.0" not in out:
        raise ExtraccionError("Claves de regimen inesperadas")
    return out


def _robustez(nb: dict, regimenes: dict) -> dict:
    t66 = _salida_con(nb, "Set point recomendado", "ClO₄ entrada ×1,2", "dilución −2 t/h")
    m_sp = _buscar(
        r"Set point recomendado:\s*\{[^}]*'agua de dilución \[t/h\]':\s*(?:np\.float64\()?([0-9.]+)\)?,\s*"
        r"'T A3110 \[°C\]':\s*(?:np\.float64\()?([0-9.]+)\)?,\s*'T A3210 \[°C\]':\s*(?:np\.float64\()?([0-9.]+)\)?",
        t66, "Set point recomendado (sin purga)")
    # La tabla se parte en bloques: (caso, KNO3 entrada, D50) | (KNO3 producido, ClO4 refinado) | (holgura, ...)
    i0 = _buscar(r"^\s+caso\s+KNO₃ entrada", t66, "encabezado de la tabla de robustez", re.M).start()
    m_fin = re.search(r"^\s+agua de dilución \[t/h\]\s+KNO₃ entrada", t66[i0:], re.M)  # 2.ª tabla (si existe)
    tab = t66[i0:i0 + m_fin.start()] if m_fin else t66[i0:]
    blq1 = {i: (etq.strip(), _f(d50)) for i, etq, _, d50 in
            re.findall(rf"^\s*(\d+)\s+(\S.*?\S)\s{{2,}}({_NUM})\s+({_NUM})\s*$", tab, re.M)}
    blq2 = {i: _f(ref) for i, _, ref in re.findall(rf"^\s*(\d+)\s+({_NUM})\s+({_NUM})\s*$", tab, re.M)}
    casos = {}
    for i, (etq, d50) in blq1.items():
        if i not in blq2:
            raise ExtraccionError(f"Tabla de robustez: la fila {i} ('{etq}') no tiene ClO4 refinado")
        casos[etq.replace("−", "-")] = (d50, blq2[i])

    def caso(etq: str) -> tuple[float, float]:
        k = etq.replace("−", "-")
        if k not in casos:
            raise ExtraccionError(f"Tabla de robustez: falta el caso '{etq}' (hay {sorted(casos)})")
        return casos[k]

    sp = (None, caso("set point")[0], None, caso("set point")[1])
    dm2 = (None, None, None, caso("dilución -2 t/h")[1])
    dm5 = (None, None, None, caso("dilución -5 t/h")[1])
    x08 = (None, None, None, caso("ClO₄ entrada ×0,8")[1])
    x12 = (None, None, None, caso("ClO₄ entrada ×1,2")[1])
    sp_sin = {"D_t_h": _f(m_sp.group(1)), "T1_C": _f(m_sp.group(2)), "T2_C": _f(m_sp.group(3)),
              "D50_um": sp[1], "ClO4_ref_ppm": sp[3]}

    t61 = _salida_con(nb, "alimentación +10 %", "t al 63 % [h]")
    m_al = _buscar(rf"^\s*(\d+)\s+alimentación \+10 %\s+ClO₄ crudo \[ppm\]\s+({_NUM})\s+({_NUM})", t61,
                   "escalón alimentación +10 % (ClO4 crudo)", re.M)
    idx = m_al.group(1)
    m_t63 = _buscar(rf"^\s*{idx}\s+({_NUM})\s*$", t61, "t al 63 % del escalón de alimentación", re.M)

    r08 = regimenes["0.8"]["recomendado"]
    return {
        "setpoint_sin_purga": sp_sin,
        "setpoint_con_purga_f08": {
            "D_t_h": r08["D_nom_t_h"], "T1_C": r08["T1_sp_C"], "T2_C": r08["T2_sp_C"],
            "D50_um": r08["D50_A3210_um"], "ClO4_ref_ppm": r08["ClO4_refinado_ppm"], "holgura_C": r08["holgura_KClO4_C"],
        },
        "dilucion_menos_2_t_h_ref_ppm": dm2[3],
        "dilucion_menos_5_t_h_ref_ppm": dm5[3],
        "ClO4_entrada_x1_2_ref_ppm": x12[3],
        "ClO4_entrada_x0_8_ref_ppm": x08[3],
        "escalon_alim_mas_10pct_crudo_ppm": _f(m_al.group(3)),
        "escalon_alim_mas_10pct_t63_h": _f(m_t63.group(1)),
    }


# --------------------------------------------------------------------------------------------------------------------
def extraer_desde_notebook(ruta: str | Path | None = None) -> dict:
    """Lee todos los datos que el PID toma del modelo DPBE·MSMPR. Lanza ExtraccionError si falta alguno."""
    nb = _cargar(ruta)
    src = _fuente_codigo(nb)
    regimenes = _regimenes(nb)
    return {
        "fuente": "Cristalizador_SQM.ipynb (entradas del código y salidas guardadas)",
        "mecanismos": _mecanismos(nb, src),
        "perturbacion": _perturbacion(nb, src),
        "regimenes": regimenes,
        "robustez": _robustez(nb, regimenes),
    }


def cargar_snapshot(ruta: str | Path | None = None) -> dict:
    ruta = Path(ruta) if ruta else RUTA_SNAPSHOT
    if not ruta.exists():
        raise FileNotFoundError(
            f"Falta {ruta}. Genera el snapshot con:  python scripts/extraer_datos_notebook.py")
    return json.loads(ruta.read_text(encoding="utf-8"))


def guardar_snapshot(datos: dict, ruta: str | Path | None = None) -> Path:
    ruta = Path(ruta) if ruta else RUTA_SNAPSHOT
    ruta.parent.mkdir(parents=True, exist_ok=True)
    ruta.write_text(json.dumps(datos, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return ruta


def comparar(a, b, ruta: str = "", rtol: float = 1e-9) -> list[str]:
    """Lista de diferencias entre dos estructuras anidadas (vacía si coinciden)."""
    if isinstance(a, dict) and isinstance(b, dict):
        dif = []
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                dif.append(f"{ruta}{k}: solo en {'primero' if k in a else 'segundo'}")
            else:
                dif += comparar(a[k], b[k], f"{ruta}{k}.", rtol)
        return dif
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return [f"{ruta[:-1]}: largo {len(a)} != {len(b)}"]
        return [d for i, (x, y) in enumerate(zip(a, b)) for d in comparar(x, y, f"{ruta}{i}.", rtol)]
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool) and not isinstance(b, bool):
        return [] if math.isclose(a, b, rel_tol=rtol, abs_tol=1e-12) else [f"{ruta[:-1]}: {a} != {b}"]
    return [] if a == b else [f"{ruta[:-1]}: {a!r} != {b!r}"]
