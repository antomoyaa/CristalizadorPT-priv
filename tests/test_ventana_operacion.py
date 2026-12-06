"""Pruebas de la interfaz bidireccional Modelo DPBE·MSMPR (30-nov) <-> Control PID."""
import pytest
from msmpr_core import plant


def test_ventana_operacion_msmpr_default_sin_cascada_cumple_kpis():
    """El setpoint de diseño (Fase 1: 12 t/h, 60/42 °C, sin cascada) cumple los KPIs de la ventana.

    El DPBE·MSMPR (§9.5) recomienda 15 t/h; 12 t/h es una decisión de diseño del equipo (plant.DECISIONES_PID)."""
    v = plant.cargar_ventana_operacion()
    assert v["temp_cascade"] is False
    assert (v["D_nom_t_h"], v["T1_sp_C"], v["T2_sp_C"]) == (12.0, 60.0, 42.0)
    assert v["D_nom_t_h"] == plant.DECISIONES_PID["D_nom_diseno_t_h"]
    assert v["D_nom_dpbe_t_h"] == 15.0
    df, res = plant.simular_desde_ventana_operacion(v)
    assert res["temp_cascade_activa"] is False
    assert res["pct_tiempo_ClO4_ok"] == 100.0
    assert res["ppm_ClO4_max_6000"] < 40.0
    assert res["cumple_d50_min"] is True
    assert res["ahorro_agua_vs_pfd_pct"] > 20.0
    # Con 12 t/h el buffer B3520 baja a ~36,7 % (con 15 t/h eran ~50,8 %): sigue 16 puntos sobre el LSL de 20 %.
    assert res["nivel_min_B3520_pct"] > 30.0
    assert res["pct_tiempo_LSL_B3520"] == 0.0
    assert res["cumple_ventana_global"] is True
    assert "level_B3520_pct" in df.columns


def test_ventana_operacion_fase1_55_40_sigue_cumpliendo():
    """Valida el perfil Fase 1 (12 t/h, 55/40 °C) con ahorro >15 % vs media real y 0 % LSL."""
    v_f1 = {
        "T1_sp_C": 55.0, "T2_sp_C": 40.0,
        "T1_range_C": [52.0, 58.0], "T2_range_C": [38.0, 44.0],
        "D_nom_t_h": 12.0, "R_nom": 0.86, "alpha_nom": 0.14,
    }
    _, res = plant.simular_desde_ventana_operacion(v_f1)
    assert res["ahorro_agua_vs_real_pct"] > 15.0
    assert res["ahorro_agua_vs_pfd_pct"] > 35.0
    assert res["pct_tiempo_LSL_B3520"] == 0.0
    assert res["cumple_ventana_global"] is True


def test_ventana_operacion_cascada_opcional_disponible_y_reduce_offset():
    """La cascada TIR->PIRCAL sigue disponible como opción y elimina el offset térmico en 42 °C."""
    _, res_sin = plant.simular_desde_ventana_operacion(temp_cascade=False, vac_dist_bar=0.008)
    _, res_con = plant.simular_desde_ventana_operacion(temp_cascade=True, vac_dist_bar=0.008)
    assert res_sin["temp_cascade_activa"] is False
    assert res_con["temp_cascade_activa"] is True
    assert abs(res_con["T2_end_C"] - 42.0) < abs(res_sin["T2_end_C"] - 42.0)
    assert res_con["T2_end_C"] == pytest.approx(42.0, abs=0.15)


def test_ventana_operacion_traduce_R_nom_y_rango_temperaturas():
    """Acepta R_nom (= 1 - alpha) y traduce T1_range_C / T2_range_C a límites de vacío con vac_P."""
    v_custom = {
        "T1_sp_C": 55.0, "T2_sp_C": 41.0,
        "T1_range_C": [53.0, 57.0], "T2_range_C": [39.0, 43.0],
        "D_nom_t_h": 14.0, "D_min_t_h": 6.0, "D_max_t_h": 27.14, "R_nom": 0.84,
    }
    _, res = plant.simular_desde_ventana_operacion(v_custom, duration_min=120.0)
    assert res["P_vac1_lim_bar"] == (round(plant.vac_P(53.0, 1), 5), round(plant.vac_P(57.0, 1), 5))
    assert res["P_vac2_lim_bar"] == (round(plant.vac_P(39.0, 2), 5), round(plant.vac_P(43.0, 2), 5))
    assert res["temp_cascade_activa"] is False
    assert res["pct_tiempo_ClO4_ok"] == 100.0


def test_desglose_5_mecanismos_anclado_a_cristalizador_sqm():
    """Reproduce exactamente la tabla de 5 mecanismos + lavado de Cristalizador_SQM.ipynb §8.2."""
    d = plant.desglosar_clo4_5_mecanismos()
    assert d["crudo_lavado_ppm"] == pytest.approx(285.63, abs=0.05)
    assert d["refinado_esperado_ppm"] == pytest.approx(28.85, abs=0.05)
    assert d["pct_cavidades_en_crudo"] == pytest.approx(71.40, abs=0.15)
    assert d["licor_cavidades_ppm"] > d["licor_retenido_pelicula_ppm"]


def test_setpoint_scheduling_csd_estrella_3_niveles_clo4():
    """Valida CSD*(D, T, R) (4-dic-2026): f=0.8 desbloquea 15 t/h (60/42 C); f=1.0 cae a 27.14 t/h (56/40 C); f=1.2 fuerza purga."""
    r08 = plant.seleccionar_regimen_ventana(0.8)
    r10 = plant.seleccionar_regimen_ventana(1.0)
    r12 = plant.seleccionar_regimen_ventana(1.2)
    assert (r08["D_nom_t_h"], r08["T1_sp_C"], r08["T2_sp_C"], r08["purga_forzada"]) == (15.0, 60.0, 42.0, False)
    assert r08["ganancia_produccion_modelo_pct"] == pytest.approx(2.43, abs=0.05)
    assert (r10["D_nom_t_h"], r10["T1_sp_C"], r10["T2_sp_C"], r10["purga_forzada"]) == (27.14, 56.0, 40.0, False)
    assert r12["purga_forzada"] is True
    assert r12["alpha_nom"] >= 0.30
    assert r12["T2_sp_C"] >= 44.0
    d_mg = plant.desglosar_clo4_5_mecanismos(C_Mg_MLK_g_L=38.439)
    assert d_mg["correccion_Mg_ppm"] == pytest.approx(3.0 * 70.4849, abs=0.2)


def test_antihisteresis_kclo4_thermal_flush_45C_elimina_contaminacion():
    """Demuestra §8.3: sin flush a 45 °C persiste la contaminación; con flush se recupera < 40 ppm."""
    _, sin_flush = plant.simular_protocolo_antihisteresis_kclo4(enable_flush=False)
    _, con_flush = plant.simular_protocolo_antihisteresis_kclo4(enable_flush=True)
    assert sin_flush["recuperado_bajo_40ppm"] is False
    assert sin_flush["ppm_ClO4_ref_end"] > 40.0
    assert con_flush["flush_activaciones"] == 1
    assert con_flush["T2_max_C"] >= 44.8
    assert con_flush["kclo4_solid_end_ppm"] == 0.0
    assert con_flush["ppm_ClO4_ref_end"] < 40.0
    assert con_flush["recuperado_bajo_40ppm"] is True


def test_escalon_alimentacion_10pct_y_bandas_dinamicas_reales():
    """El lazo PID contiene el escalón alimentación +10 % + ruido OU bajo 40 ppm y exporta bandas reales."""
    v = plant.cargar_ventana_operacion()
    assert "regimenes_csd_estrella" in v
    assert "bandas_reales_lazo_PID" in v
    assert "antihisteresis_kclo4" in v
    b = v["bandas_reales_lazo_PID"]
    assert b["error_seguimiento_FIRC_p95_t_h"] < 0.5
    assert b["pct_tiempo_ClO4_ok"] == 100.0
    assert b["ppm_ClO4_ref_max_6000"] < 40.0
    assert b["pct_tiempo_LSL_B3520"] == 0.0
    # KPI de 5 mecanismos medido en TRAYECTORIA (C y D50 del mismo instante). La cota conservadora (C máx. con D50 mín. de toda
    # la corrida, instantes distintos) sigue reportándose aparte: con la referencia de MLK del notebook (3,60 g/L) queda sobre 40 ppm.
    assert b["ppm_ClO4_ref_5mec_max"] < 40.0
    assert b["pct_tiempo_5mec_gt_limite"] == 0.0
    assert b["margen_5mec_ppm"] == pytest.approx(40.0 - b["ppm_ClO4_ref_5mec_max"], abs=0.01)
    assert 0.0 < b["margen_5mec_ppm"] < 5.0                  # margen real pero estrecho (~1,5 ppm): no sobreinterpretar
    assert b["ppm_ClO4_ref_5mec_cota_conservadora"] >= b["ppm_ClO4_ref_5mec_max"]
    assert b["ppm_ClO4_ref_5mec_end"] <= b["ppm_ClO4_ref_5mec_max"] + 1e-9
    assert b["cumple_kpi_alim_10pct"] is True
    assert b["cumple_con_cota_conservadora"] == (b["ppm_ClO4_ref_5mec_cota_conservadora"] < 40.0)
