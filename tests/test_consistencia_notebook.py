"""Consistencia notebook <-> código <-> JSON <-> documentación.

Garantiza que los datos que el PID toma del modelo DPBE·MSMPR (Cristalizador_SQM.ipynb) no se copian a mano ni quedan
desactualizados: si cambias el notebook, estas pruebas fallan hasta regenerar el snapshot y la ventana de operación.

Orden de regeneración:
    python scripts/extraer_datos_notebook.py && python scripts/exportar_ventana_operacion.py
"""
import copy
import json
import re
from pathlib import Path

import pytest

from msmpr_core import datos_notebook as dn
from msmpr_core import plant

ROOT = Path(__file__).resolve().parents[1]
JSON_VENTANA = ROOT / "config" / "ventana_operacion.json"


@pytest.fixture(scope="module")
def fresco():
    return dn.extraer_desde_notebook()


def _quitar(d, claves):
    return {k: v for k, v in d.items() if k not in claves}


# --- 1. snapshot == notebook -------------------------------------------------------------------------------------
def test_snapshot_coincide_con_el_notebook(fresco):
    dif = dn.comparar(fresco, dn.cargar_snapshot())
    assert not dif, "config/datos_sqm_notebook.json desactualizado; ejecuta scripts/extraer_datos_notebook.py:\n" + "\n".join(dif)


# --- 2. plant.py usa el snapshot (sin valores copiados a mano) ---------------------------------------------------
def test_plant_deriva_sus_diccionarios_del_notebook(fresco):
    assert not dn.comparar(_quitar(plant.MECANISMOS_CLO4_SQM, {"fuente", "T_disparo_histeresis_C", "T_flush_redisolucion_C"}),
                           fresco["mecanismos"])
    assert not dn.comparar(plant.REGIMENES_CSD_ESTRELLA, fresco["regimenes"])
    assert not dn.comparar(_quitar(plant.ROBUSTEZ_ESTACIONARIA_SIN_LAZO_SQM, {"fuente"}), fresco["robustez"])
    assert not dn.comparar(_quitar(plant.PERTURBACION_REAL_SSK_SQM, {"fuente"}), fresco["perturbacion"])


def test_referencia_mlk_es_la_del_notebook_no_4_0(fresco):
    """El notebook ancla las ppm de referencia al MLK histórico (3,60 g/L); no 4,0 (consigna del PID)."""
    assert fresco["mecanismos"]["C_ClO4_MLK_ref_g_L"] == pytest.approx(3.60)
    d = plant.desglosar_clo4_5_mecanismos()           # sin argumentos = caso base del notebook
    assert d["crudo_lavado_ppm"] == pytest.approx(285.63, abs=0.05)
    d40 = plant.desglosar_clo4_5_mecanismos(C_ClO4_MLK_g_L=4.0)
    assert d40["crudo_lavado_ppm"] > d["crudo_lavado_ppm"]   # más ClO4 en el licor -> más en el crudo


def test_constantes_del_pid_estan_separadas_y_rotuladas():
    assert set(plant.DECISIONES_PID) == {"D_nom_diseno_t_h", "T_disparo_histeresis_C", "T_flush_redisolucion_C"}
    assert plant.DECISIONES_PID["D_nom_diseno_t_h"] == 15.0


# --- 3. el JSON de la ventana no está desactualizado -------------------------------------------------------------
def test_ventana_json_coincide_con_notebook_y_decisiones(fresco):
    v = json.loads(JSON_VENTANA.read_text(encoding="utf-8"))
    assert not dn.comparar(v["regimenes_csd_estrella"], fresco["regimenes"])
    assert not dn.comparar(_quitar(v["robustez_estacionaria_sin_lazo"], {"fuente"}), fresco["robustez"])
    assert not dn.comparar(_quitar(v["perturbacion_real_ssk_9_7"], {"fuente"}), fresco["perturbacion"])
    mec = {k: x for k, x in v["mecanismos_clo4_lavado"].items()
           if k not in {"fuente", "T_disparo_histeresis_C", "T_flush_redisolucion_C"}}
    assert not dn.comparar(mec, fresco["mecanismos"])
    assert v["D_nom_t_h"] == plant.DECISIONES_PID["D_nom_diseno_t_h"] == v["D_nom_dpbe_t_h"] == 15.0
    assert v["D_nom_dpbe_t_h"] == fresco["regimenes"]["0.8"]["recomendado"]["D_nom_t_h"]
    assert (v["T1_sp_C"], v["T2_sp_C"]) == (fresco["regimenes"]["0.8"]["recomendado"]["T1_sp_C"],
                                           fresco["regimenes"]["0.8"]["recomendado"]["T2_sp_C"])


def test_exportador_reproduce_el_json_commiteado(tmp_path):
    """Regenerar la ventana desde el notebook debe dar exactamente el JSON del repo (resultados al día)."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("exportar", ROOT / "scripts" / "exportar_ventana_operacion.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    nuevo = mod.exportar_ventana(tmp_path / "v.json")
    viejo = json.loads(JSON_VENTANA.read_text(encoding="utf-8"))
    dif = dn.comparar(viejo, nuevo, rtol=1e-6)
    assert not dif, "ventana_operacion.json desactualizada; ejecuta scripts/exportar_ventana_operacion.py:\n" + "\n".join(dif[:15])


# --- 4. si el dato cambia en el notebook, el resultado cambia ----------------------------------------------------
def _notebook_modificado(tmp_path, reemplazos):
    nb = json.loads(dn.RUTA_NOTEBOOK.read_text(encoding="utf-8"))
    hechos = set()
    for c in nb["cells"]:
        for o in c.get("outputs", []):
            for campo in ("text",):
                if campo in o:
                    txt = "".join(o[campo])
                    for a, b in reemplazos:
                        if a in txt:
                            txt = txt.replace(a, b); hechos.add(a)
                    o[campo] = [txt]
            if "data" in o and "text/plain" in o["data"]:
                txt = "".join(o["data"]["text/plain"])
                for a, b in reemplazos:
                    if a in txt:
                        txt = txt.replace(a, b); hechos.add(a)
                o["data"]["text/plain"] = [txt]
    assert hechos == {a for a, _ in reemplazos}, f"no se encontró en el notebook: {sorted({a for a, _ in reemplazos} - hechos)}"
    ruta = tmp_path / "nb_mod.ipynb"
    ruta.write_text(json.dumps(nb), encoding="utf-8")
    return ruta


def test_cambiar_un_dato_del_notebook_cambia_lo_extraido(tmp_path):
    ruta = _notebook_modificado(tmp_path, [("licor retenido                    169.94", "licor retenido                    180.00")])
    d = dn.extraer_desde_notebook(ruta)
    assert d["mecanismos"]["pelicula_antes_ppm_ref"] == 180.0
    assert dn.comparar(d, dn.cargar_snapshot())          # el snapshot ahora se declara desactualizado


def test_extractor_es_estricto_no_usa_valores_por_defecto(tmp_path):
    ruta = _notebook_modificado(tmp_path, [("sensibilidad: 70.4849 ppm/(g/L)", "sensibilidad: n/d")])
    with pytest.raises(dn.ExtraccionError):
        dn.extraer_desde_notebook(ruta)
    with pytest.raises(dn.ExtraccionError):
        dn.extraer_desde_notebook(tmp_path / "no_existe.ipynb")


def test_desglose_responde_a_un_dato_del_notebook(monkeypatch):
    base = plant.desglosar_clo4_5_mecanismos()["crudo_lavado_ppm"]
    mec = copy.deepcopy(plant.MECANISMOS_CLO4_SQM)
    mec["cavidades_antes_ppm_ref"] *= 1.1
    monkeypatch.setattr(plant, "MECANISMOS_CLO4_SQM", mec)
    assert plant.desglosar_clo4_5_mecanismos()["crudo_lavado_ppm"] > base


# --- 5. rotulado de la solubilidad sintética ---------------------------------------------------------------------
def test_solubilidad_sintetica_esta_rotulada():
    v = json.loads(JSON_VENTANA.read_text(encoding="utf-8"))
    assert any("SOLUBILIDAD SINTETICA" in a for a in v["advertencias"])
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    tabla = (ROOT / "docs" / "tabla_resultados.md").read_text(encoding="utf-8")
    assert "SOLUBILIDAD SINTÉTICA" in readme and "SOLUBILIDAD SINTÉTICA" in tabla


def test_figuras_dependientes_de_la_solubilidad_estan_rotuladas():
    import importlib.util
    from PIL import Image
    spec = importlib.util.spec_from_file_location("rotular", ROOT / "scripts" / "rotular_figuras.py")
    rot = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(rot)
    sin_rotulo = []
    for png in sorted((ROOT / "docs" / "fig").rglob("*.png")):
        if rot.EXCLUIDAS.match(png.name):                  # replay real, economía, Mg empírico, otro sistema
            continue
        if Image.open(png).info.get("rotulo_solubilidad") != "sintetica":
            sin_rotulo.append(png.name)
    assert not sin_rotulo, f"figuras sin rótulo (ejecuta scripts/rotular_figuras.py): {sin_rotulo}"
