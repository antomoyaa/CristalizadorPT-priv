"""Pruebas de integración de las corridas MT=Medido (libres 2 y 4) de docs/INFORME_ajuste_cinetica.md en PID (60/42 C y 55/40 C)."""
import pytest
from msmpr_core import dpbe, params, plant


def test_cargador_lee_solo_medido_2_y_4_y_excluye_calculado():
    c = params.cargar_cinetica_medida_informe()
    assert set(c) == {"medido_2", "medido_4"}
    for v in c.values():
        assert v["mt_tipo"] == "Medido"
        assert v["libres"] in (2, 4)
        assert v["j"] == 1.0
        assert v["gamma_m_inv"] == 0.0
    assert c["medido_2"]["kG_m_s"] == pytest.approx(1.000e-3)
    assert c["medido_2"]["kB_m3_s_inv"] == pytest.approx(1.693e12)
    assert (c["medido_2"]["g"], c["medido_2"]["b"]) == (1.0, 2.0)
    assert c["medido_4"]["kG_m_s"] == pytest.approx(9.790e-4)
    assert c["medido_4"]["kB_m3_s_inv"] == pytest.approx(1.331e12)
    assert c["medido_4"]["g"] == pytest.approx(0.664)
    assert c["medido_4"]["b"] == pytest.approx(1.315)


def test_cierre_estacionario_msmpr_con_j_igual_1():
    c = params.cargar_cinetica_medida_informe()
    p_base = params.make_params("planta_sqm")
    for clave in ("medido_2", "medido_4"):
        p = {**p_base, **c[clave]}
        for T_C, tau_h in ((60.0, 0.7), (55.0, 0.7), (42.0, 1.4), (40.0, 1.4)):
            s = dpbe.stationary_msmpr(550.0, tau_h * 3600.0, T_C, p)
            assert 0.0 < s["sigma"] < 1e-3
            assert s["M_T"] == pytest.approx(550.0 - s["C"], rel=1e-10)
            assert dpbe.crystal_mass(s["mu"][3], p) == pytest.approx(s["M_T"], rel=1e-10)


@pytest.mark.parametrize(
    "T1,T2,T1_rng,T2_rng",
    [
        (60.0, 42.0, [57.0, 61.8], [40.0, 45.0]),
        (55.0, 40.0, [52.0, 58.0], [38.0, 44.0]),
    ],
)
def test_pid_con_medido_2_y_4_en_60_42_y_55_40(T1, T2, T1_rng, T2_rng):
    c = params.cargar_cinetica_medida_informe()
    v_base = plant.cargar_ventana_operacion()
    v = {**v_base, "T1_sp_C": T1, "T2_sp_C": T2, "T1_range_C": T1_rng, "T2_range_C": T2_rng}
    for clave, sigma_rec in (("medido_2", 1.5e-5), ("medido_4", 1.2e-7)):
        with plant.usar_cinetica_granulo(c[clave]):
            _, r_02 = plant.simular_desde_ventana_operacion(v, duration_min=300.0)
            _, r_rec = plant.simular_desde_ventana_operacion({**v, "sigma_KNO3_min": sigma_rec}, duration_min=300.0)
        assert r_02["agua_media_t_h"] < 6.0
        assert r_02["pct_tiempo_LSL_B3520"] > 0.0
        assert r_rec["pct_tiempo_LSL_B3520"] == 0.0
        assert r_rec["ppm_ClO4_max_6000"] < 40.0
        assert r_rec["cumple_ventana_global"] is True
