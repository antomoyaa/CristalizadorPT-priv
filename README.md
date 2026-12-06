# Control PID y Estrategia *Plantwide* — Cristalizadores de $\text{KNO}_3$ (Planta NPT-3, SQM)

> **Rama:** `PID` | **Alcance:** Tren Integrado **Área 2000 (`B2510`) → Área 3000 (`A3110 / A3210 / B3520`) → Área 6000 (Refinación)**  
> **Estado de validación:** `149 passed, 2 skipped (151 passed con CALIBRACION_NB y PARETO_NB)` (`pytest tests/`)

> **Resultados y estado de validación:** ver `docs/tabla_resultados.md` (tabla para presentar) y `docs/PLAN_ENTREGA_FINAL.md` (qué corregir, qué debe resolver SQM y qué no alcanza antes del 7-dic).

> **Mg y perclorato:** el Mg del cristal como trazador del licor adherido muestra que ≈ 1/3 del ClO₄⁻ del cristal sin refinar (77–85 % sobre 400 ppm) no se explica por licor adherido y que esa parte predice el refinado (AUC 0,79); ver `docs/analisis_mg_perclorato.md`.

> **Cinética medida (MT = Medido, libres 2 y 4):** evaluación comparativa en `15,0 t/h` (`60/42 °C` vs. `55/40 °C`) desde `docs/INFORME_ajuste_cinetica.md` (excluyendo filas `Calculado`); ver `docs/evaluacion_cinetica_medida_PID.md` y Figura `17` (`docs/fig/17_evaluacion_cinetica_medida_PID.png`).

---


> **Alcance y limitaciones (leer antes de citar cifras).** Las cifras de este README (ahorro de agua, ppm, recuperación, beneficio neto de KNO₃)
> provienen de simulación con parámetros *placeholder*: la solubilidad del KNO₃ es sintética (`planta_sqm.Cstar_ref`, pendiente 0,010 K⁻¹ frente a
> ~0,03 K⁻¹ de Perry), los coeficientes de coprecipitación de KClO₄ (82–125 ppm por g/L) difieren entre simuladores y el beneficio neto de KNO₃ del
> *replay* es una fórmula lineal con coeficientes sin calibrar (`replay.K_*`). El "0 % de violaciones" del *replay* es una propiedad del modelo
> (función de umbral sobre la coprecipitación), no una validación: ver `replay.replay_fit_metrics` para cuantificar el ajuste del baseline.
> El RGA/Niederlinski del A3110 aislado no es interpretable para `alpha` (con V fijo, el caudal de purga lo fija el balance de volumen); ver `control.mv_authority`.


> **⚠ SOLUBILIDAD SINTÉTICA:** el perfil `planta_sqm` usa `C*_ref = 177,94 kg/m³` y pendiente `0,010 1/K` de la hoja `solubilidad` de `datos_cristalizador.xlsx`, que es un **dato sintético (placeholder), sin medición de SQM**. Toda sobresaturación, D50 y resultado del lazo PID que dependa de él es **indicativo, no validado en planta**. Las figuras afectadas llevan un pie rotulado (`scripts/rotular_figuras.py`). El notebook `Cristalizador_SQM.ipynb` usa otra base (termodinámica de actividades): ambas son aún inconsistentes entre sí.
>
> **Setpoint de agua de dilución oficial de esta rama: 15,0 t/h** (alineado con DPBE·MSMPR §9.5 y purga `AIC 3522`, `60/42 °C`). Bajo las perturbaciones de la simulación el agua media realizada es **≈ 20,0 t/h** (**ahorro nulo** frente a los `19,96 t/h` reales de planta; `−26,3 %` frente al PFD de `27,14 t/h`), manteniendo `B3520 ≥ 50,8 %` (`56,5 %` bajo estrés +10 %) y `0 %` en LSL. La opción Fase 1 de `12,0 t/h` queda documentada como escenario exploratorio pendiente de validación experimental.
>
> **Diagnóstico del replay (nov-2026):** con la base química real (n = 6 966) el eslabón MLK → cristal crudo → refinado no tiene respaldo empírico y el KClO₄ del ML de refinación es la variable asociada al ppm final; ver `docs/diagnostico_replay.md` y `scripts/diagnostico_replay.py`.

## 1. Resumen Ejecutivo

Este repositorio contiene el modelo fenomenológico (`msmpr_core`), los controladores regulatorios/supervisores y los cuadernos de validación dinámica para los cristalizadores evaporativos al vacío **A3110** y **A3210** de la planta NPT-3 de SQM, con el objetivo de mantener el producto refinado final **$< 40\text{ ppm}$ de $\text{ClO}_4^-$** bajo una estrategia hídricamente sostenible:

* **Plan de reducción de agua de dilución (`FIRC 3103`) por fases — HIPÓTESIS DE DISEÑO, NO VALIDADA EN PLANTA:** partiendo de los $19{,}96\text{ t/h}$ medidos en planta ($27{,}14\text{ t/h}$ de diseño PFD): **Fase 1** con setpoint de **$12{,}0\text{ t/h}$** ($-40\%$ nominal), coordinada con `LIC B3520` y pulsos de `FV 3522` (hidráulicamente factible, Bloque 2); bajo las perturbaciones de la simulación el agua media realizada es **$\approx 16{,}0\text{ t/h}$** ($-20\%$ vs. planta real). **Fase 2** ($5{,}0\text{ t/h}$) no cumple la ventana en simulación (nivel mínimo de B3520 en $20\%$). El régimen de **$0{,}50\text{ t/h}$** del replay fue **descartado**: es hidráulicamente inviable (déficit de $34{,}75\text{ m}^3\text{/h}$ y $98\%$ del tiempo en LSL) y proviene de un replay sin balance de agua y con coeficientes *placeholder*. Además, el modelo DPBE·MSMPR (§9.5) fija el setpoint en $15{,}0\text{ t/h}$ y predice coprecipitación de $\text{KClO}_4$ al bajar más de $\approx 2\text{ t/h}$: toda reducción bajo ese valor requiere validación experimental. Ver `docs/revision_dilucion_optima.md`.
* **Control de purga (`AIC 3522 → FV 3522`):** En `A3110` aislado con volumen $V$ fijo, `alpha` carece de autoridad porque el caudal de purga queda fijado por el balance de volumen (`control.mv_authority`, por lo que $NI = -610{,}09$ no es interpretable). Al evaluar la RGA con cierre de volumen por dilución (`volume_closure="Q_dil"`), resulta **$\lambda(\text{ppm}, Q_{\text{purge}}) = 1{,}002$** (lazo de calidad desacoplado de $T$ y $\rho$, diseñable como SISO), complementado por los sub-bloques regulatorios $2\times 2$ en `A3110` ($NI = +0{,}803$ y $+1{,}060$) y el modelo acoplado de `B3520`. **Límite:** en ese modelo `Q_out` no tiene autoridad sobre la densidad, por lo que el bloque $T/\rho$ de la RGA no es evaluable; solo el par ppm–`Q_purge` quedó resuelto.
* **Evaluación contrafactual sobre campañas SQM (`msmpr_core/replay.py` y `docs/diagnostico_replay.md`):** En simulación con parámetros *placeholder* sobre 4 días (`10–15 nov 2026`, sensores reales cada 10 min) y 30 días, la estrategia con muestreo de laboratorio c/2 h arroja $0{,}0\%$ de excedencias simuladas ($\text{máx } 23{,}7\text{ ppm}$ en 4 d; $27{,}4\text{ ppm}$ en 30 d) y $-95{,}1\%$ de agua de dilución. **Limitación empírica verificada ($n = 6\,966$ muestras reales):** el *baseline* de 4 días alcanza $r = 0{,}26$, $\text{RMSE} = 22{,}45\text{ ppm}$ y sensibilidad $0{,}20$ ($3/15$ excedencias); el predictor empírico dominante de refinado $> 40\text{ ppm}$ es el $\text{KClO}_4$ del **ML de Refinación (Área 6000)** (Spearman $0{,}52$, AUC $= 0{,}74$, límite interno $\approx 3{,}1\text{ g/L}$), mientras que `MLK → crudo → refinado` no muestra respaldo empírico directo (Spearman $0{,}025$, AUC $= 0{,}47$). Por tanto, el "$0{,}0\%$" es una propiedad del modelo contrafactual, no una predicción validada de planta, y se recomienda extender el monitoreo/control de $\text{KClO}_4$ al Área 6000.
* **Módulos avanzados incorporados:** Compensador dinámico *Lead-Lag* (`LeadLagCompensator`), selector *Override* de sobresaturación (`supersaturation_override_limit`), cinética de disolución en subsaturación (`dpbe.dissolution_rate_m_s`) y acoplamiento $\text{Mg}^{2+}\text{–ClO}_4^-$ (`magnesium_perchlorate_coupling`).

---

<!-- BEGIN_REDLINE_TAGS -->
## 2. Tabla Maestra de Lazos e Instrumentación P&ID (*Redline* — ISA-5.1)

| Equipo / Zona | Tag P&ID Oficial | Color en *Redline* | Función / Lazo | Elemento Final / Notas de Diseño |
| :--- | :--- | :---: | :--- | :--- |
| **Pre-`A3110` (`B2510`)** | `FIRCAHL 3101` | Negro | Medición caudal alimentación `SSKd` (corriente `308`) | Envía señal de carga a `FFIC 3102`. |
| **Pre-`A3110`** | `FFIC 3102` | **Negro + Rojo** | Controlador de razón agua/alimentación | **En rojo:** bloque *Lead-Lag* + *Override* de sobresaturación ($\sigma_{\min} = 0{,}02$) en DCS. |
| **Pre-`A3110`** | `FIRC 3103` / `FV 3103` | Negro | Lazo esclavo de agua de dilución (corriente `303`) | Setpoint oficial DPBE·MSMPR (§9.5): $15{,}0\text{ t/h}$ nominal (realizado $\approx 20{,}0\text{ t/h}$ bajo estrés, ahorro nulo vs. real; $-26{,}3\%$ vs. PFD). Rango y *rangeability* de válvula declarados como **supuesto**. |
| **Pre-`A3110`** | **`AIT 3105`** | **Rojo (Nuevo)** | Analizador de $\text{ClO}_4^-$ aguas arriba de la dilución | Aplica *trim* anticipativo a `FFIC 3102` y señal *feedforward* hacia purga. |
| **`A3110`** | `LIRCSAHL 3101` → `LV 3101` | Negro | Control de nivel / inventario `A3110` | Válvula de control de nivel `LV 3101`. |
| **`A3110`** | `TIR 3101` → `PIRCAL 3101` | **Negro + Rojo** | Temperatura `A3110` → Presión de vacío | `PIRCAL 3101` actúa sobre válvula de vacío (**en rojo:** cierre de cascada `TIR → PIRCAL`). |
| **`A3110` → `A3210`** | `DIRCAHL 3101` → `FIRCAL 3101` → `SIC 3101` | Negro | Densidad de pulpa salida `A3110` ($x_{S1} = 13\%$) | Variador de velocidad bomba **`P3112`**. |
| **`A3210`** | `LIRCSAHL 3201` | Negro | Control de nivel / inventario `A3210` | Actúa sobre la válvula de descarga hacia el equipo **`S3530`**. |
| **`A3210`** | `TIR 3201` → `PIRCAL 3201` | **Negro + Rojo** | Temperatura `A3210` → Presión de vacío | `PIRCAL 3201` actúa sobre válvula de vacío (**en rojo:** cascada + *trim* térmico suave $[43{,}0\text{–}44{,}3]\text{ }^\circ\text{C}$). |
| **`A3210` → `S3540`** | `DIRCAHL 3201` → `FIRCAL 3201` → `SIC 3201` | Negro | Densidad de pulpa salida `A3210` ($x_{S2} = 20\%$) | Variador de velocidad bomba **`P3212`**. |
| **Salida `B3520` (Purga)** | **`AIC 3522` → (`FIC 3522`) → `FV 3522`** | **Rojo (Nuevo)** | Control exclusivo de purga de licor madre post-`B3520` | **PV:** Cromatografía iónica (CI) de laboratorio c/2 h ingresada a DCS (LIMS). **Actuador:** válvula nueva `FV 3522` modulante (caudal máx. $65\text{ m}^3/\text{h}$ declarado como **supuesto**). |

### Especificación Técnica de la Válvula Propuesta `FV 3522` (Salida `B3520`)

* **Tipo de cuerpo:** Válvula de control rotatoria de bola tipo *V-port* (bola segmentada) para servicio en salmueras saturadas con riesgo de incrustación salina o arrastre de finos *(alternativa solo si el licor está 100 % libre de sólidos: globo de asiento simple)*.
* **Característica de flujo (*Trim*):** Igual porcentaje (*Equal Percentage*, $R = 20\text{–}50$) para control fino a bajos caudales y linealización de ganancia instalada en línea bombeada; carrera normal de diseño en banda **$10\%\text{–}80\%$**.
* **Actuación y accesorios:** Actuador neumático de diafragma + transductor $I/P$ ($4\text{–}20\text{ mA}$) + **posicionador digital** (elimina *stiction*/histéresis por depósitos salinos).
* **Materiales e instalación:** Acero inoxidable **AISI 316L / Duplex**; ubicada en la **descarga de la bomba de `B3520`** con arreglo *Double Block & Bleed* y *bypass* manual de válvula globo.
* **Estrategia y seguridad (*Fail-Safe*):** Operación en cascada **`AIC 3522` (CI lab c/2 h en DCS) → `FIC 3522` → `FV 3522`** con rampa suave de *setpoint*; posición **`FO` (*Fail-Open* / Aire para cerrar)** con enclavamiento de bajo nivel **`LSL` en `B3520`** para proteger la bomba contra cavitación (acción directa en `FIC 3522`).
<!-- END_REDLINE_TAGS -->

---

## 3. Estructura del Repositorio

* **`msmpr_core/`**: Paquete principal de simulación y control.
  * `params.py`: Perfiles termodinámicos (`literatura`, `calibracion`, `planta_sqm`) y `SOSTENIBLE_DILUCION_OVERRIDES`.
  * `dpbe.py`: Balance poblacional discretizado, cinética de crecimiento/nucleación, rama de disolución en subsaturación ($C < C^*$) y termodinámica multicomponente calibrada de $\text{KClO}_4/\text{KNO}_3$ (`m_ClO4_sat`, `T_saturacion_KClO4`, $\ln\Gamma_{\text{KClO}_4,0} = 1{,}571$).
  * `plant.py`: Modelo dinámico `Plant`, simulador acoplado NPT-3 (`simulate_plant_npt3_calibrated`, parametrizado para régimen sostenible) y acoplamiento `magnesium_perchlorate_coupling()`.
  * `control.py`: Controladores PID comerciales con anti-windup, `autotune` SIMC/IMC, `routh_hopf_analysis`, `compute_rga`, `rga_from_plant`, `LeadLagCompensator`, `supersaturation_override_limit` y restricción dura de perclorato `dilution_kclo4_hard_constraint`.
  * `replay.py`: Carga sincronizada de campañas reales SQM y simulador contrafactual (4 días, 30 días y estrés $\text{Mg}^{2+}$).
  * `datos.py`: Conversor y validadores de bases de datos experimentales.
* **`notebooks/`**:
  1. `04_Recirculacion_purga.ipynb`: Estado estacionario, cierre de balances ($Y_{\text{liq}} = Y_{\text{sol}}$) y frente de compromiso pureza vs. recuperación.
  2. `05_Control_PID_dinamico.ipynb`: Lazo abierto, lazo cerrado ante 12 perturbaciones ($\pm$) con ruido coloreado, seguimiento 2-DOF y estabilidad Routh-Hopf ($K_{cu}$).
  3. `06_Control_por_etapas_dilucion.ipynb`: Cierre escalonado `FIRC 3103 → FFIC 3102 → AIT 3105 + AIC 3522`, reciclo/magnesio y *replay* de la campaña real SQM.
* **`docs/`**: Documentación técnica (`control_PID_P&ID.md`, `ROADMAP_control_por_etapas.md`, `diagnostico_replay.md`) y figuras exportadas (`docs/fig/`).
* **`scripts/`**: Diagnóstico empírico del *replay* sobre la base histórica real (`scripts/diagnostico_replay.py`).
* **`tests/`**: Suite de validación automatizada (`149 passed, 2 skipped (151 passed con CALIBRACION_NB y PARETO_NB)`).

---

## 4. Instalación y Validación Rápida (`pytest`)

```bash
# 1. Instalar dependencias
pip install -r requirements.txt

# 2. Ejecutar toda la suite de pruebas unitarias (149 passed, 2 skipped (151 passed con CALIBRACION_NB y PARETO_NB))
python3 -m pytest tests/ -v

# 3. Simular la ventana de operación oficial (15,0 t/h; 60/42 °C) leída del notebook DPBE·MSMPR
python3 -c "from msmpr_core import plant; df, r = plant.simular_desde_ventana_operacion(); print({k: r[k] for k in ('agua_media_t_h', 'ahorro_agua_vs_real_pct', 'ppm_ClO4_max_6000', 'pct_tiempo_LSL_B3520', 'cumple_ventana_global')})"

# 4. Verificar autoridad de MVs y RGA corregida con cierre por dilución (volume_closure='Q_dil')
python3 -c "import pandas as pd; from msmpr_core import params, plant, control as C; pl = plant.Plant(params.make_params()); x0, u0, d0 = pl.steady_state(alpha=0.25); G, lam, cvs, mvs = C.rga_from_plant(pl, x0, u0, d0, volume_closure='Q_dil'); print(pd.DataFrame(lam, index=cvs, columns=mvs).round(3)); print('Sin autoridad:', C.mv_authority(G, mvs))"

# 5. Verificar solubilidad calibrada de KClO4 y restricción dura (EDT 4.3)
python3 -c "from msmpr_core import dpbe, control as C; o = C.dilution_kclo4_hard_constraint(660.0, 600.0, 0.50/378.18, T_stage2_C=43.0, R_min=0.20/378.18, R_max=2.50/378.18); print('T_sat KClO4 (SSKd):', round(dpbe.T_saturacion_KClO4(dpbe.COMP_SSKD_DEFAULT), 2), '°C | purge_required:', o['purge_required'], '| red_ClO4:', f\"{100*o['clo4_reduction_needed_frac']:.1f}%\")"
```

---

## 5. Próxima Iteración (Integración entre Ramas)

* Completar la integración termodinámica desde `Modelo_Cristalizador_Solubilidad`: $\text{KClO}_4$ ($\ln\Gamma_{\text{KClO}_4,0} = 1{,}571$) ya está acoplado en `dpbe.py`/`control.py`; resta actualizar $\Gamma_{\text{KNO}_3}$ y $k_{\text{Mg}}$ cuando el equipo cierre los ensayos de MLK y $\text{Mg}^{2+}$.
* Aplicar los parámetros cinéticos finales ($k_G, k_B, K_d$) desde `estimacion-parametros` vía `params.apply_calibration(...)` y re-ejecutar `autotune` + `pytest`.

## Cómo actualizar un dato del modelo y propagarlo a resultados y figuras

Los datos que el PID toma del modelo DPBE·MSMPR **no se copian a mano**: se leen de `Cristalizador_SQM.ipynb` (entradas del código y salidas guardadas) con un extractor estricto (`msmpr_core/datos_notebook.py`; si falta un dato falla, no usa valores por defecto) y se guardan en `config/datos_sqm_notebook.json`, del que `plant.py` carga sus diccionarios. Las decisiones propias de la rama PID (setpoint oficial de 15,0 t/h, umbrales del supervisor anti-histéresis) están separadas y rotuladas en `plant.DECISIONES_PID`.

```bash
# 1. editar y re-ejecutar Cristalizador_SQM.ipynb (guardando las salidas)
python scripts/extraer_datos_notebook.py          # notebook -> config/datos_sqm_notebook.json
python scripts/exportar_ventana_operacion.py      # -> config/ventana_operacion.json (+ bandas del lazo y anti-histéresis)
python scripts/bloque2_balance_sensibilidad_alertas.py
python scripts/evaluacion_economica_e3.py
python scripts/barrido_dilucion.py
python scripts/generar_fig15_integracion_4dic.py
for n in 04_Recirculacion_purga 05_Control_PID_dinamico 06_Control_por_etapas_dilucion; do
  jupyter nbconvert --to notebook --execute --inplace notebooks/$n.ipynb; done
python scripts/rotular_figuras.py                 # SIEMPRE al final: rotula la solubilidad sintética
CALIBRACION_NB=calibracion_do_crystal.ipynb PARETO_NB=MSMPR_KNO3_DPBE_sensibilidad_Pareto.ipynb python -m pytest tests/ -q
```

`tests/test_consistencia_notebook.py` falla si el snapshot, la ventana de operación o los diccionarios de `plant.py` no coinciden con el notebook, o si una figura dependiente de la solubilidad sintética no está rotulada.
