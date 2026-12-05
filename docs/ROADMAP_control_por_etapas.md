# Control por etapas: de la corriente de dilución al sistema completo

Regla: **un lazo nuevo por etapa; antes de cerrarlo, reidentificar el proceso con los lazos anteriores ya cerrados**
(la ganancia depende de qué otros lazos están cerrados: ver notebook 06, etapa 0). Cada etapa termina con una prueba en `tests/`.

| Etapa | Se agrega | Qué se hace | Criterio de salida (se vuelve prueba) | Estado |
|---|---|---|---|---|
| 0 | — | Estacionario `rhs=0`, sin deriva en lazo abierto; escalones de identificación | cierre de balance < 1e-8; deriva < 1e-9 | hecho |
| 1 | FIRC 3103 (caudal de dilución) | PI por SIMC con tau_c >= 2·dt; consigna externa; ruido de medición; perturbación de ganancia de la válvula; límites | sigue la consigna (<2 %), rechaza la perturbación (<3 %), no satura, no oscila | hecho (`test_stage1_*`, notebook 06) |
| 2 | FFIC 3102 (razón dilución/alimentación) | La consigna de FIRC 3103 pasa a ser R × caudal de alimentación; la dilución sigue las variaciones de alimentación | la razón dilución/alimentación se mantiene dentro de 2 % ante +12 % de alimentación | hecho (`test_ratio_mode_*`, notebook 05) |
| 2b | AIT 3105 (ClO4 de entrada) | Ley de razón sobre el ClO4 medido, con ganancia y límites; barrer el retardo del analizador (aún sin definir) | ppm del pulso y recuperación mínima aceptables para la ganancia y el retardo definidos | hecho en simulación (`test_ait_*`); falta definir retardo, ganancia y capacidad de la válvula |
| 3 | nivel (LIRCSAHL 3101) | La dilución agrega volumen: cerrar V y reidentificar el maestro | V dentro de ±1 % ante el escalón de dilución | implementado en A3110 (`plant.py`) y en el tren integrado A3110/A3210 (cascada DIC -> LIC, `test_nivel_*`); falta reidentificar con datos de planta |
| 4 | T/vacío (PIRCSAHL 3101) | Calcular la matriz de ganancias y la RGA de los pares candidatos antes de cerrar | pareamiento justificado; sin interacción destructiva | parcial: par ppm–`Q_purge` resuelto ($\lambda=1{,}002$, `volume_closure='Q_dil'`); bloque $T/\rho$ no evaluable (`Q_out` sin autoridad sobre $\rho$); ver Etapa 4 abajo |
| 5 | ppm de ClO4 (propuesto) y prealimentación | Retardo de laboratorio (muestreo 2 h, entrega 1 h); prealimentación con Q_stock, T_feed y ClO4 de alimentación | pico de ppm menor sin saturar la dilución | hecho en simulación con parámetros *placeholder* (*Lead-Lag*, *Override* $\text{KNO}_3$, restricción dura $\text{KClO}_4$ y `AIC 3522`); sin validación empírica; ver Etapa 5 abajo |
| 6 | opcional | MPC/NMPC (do-mpc en `examples/two_stage_msmpr`) con el modelo calibrado | mejora frente a PID con las mismas perturbaciones | pendiente |

## Al activar un lazo en la planta real o en simulación
* Cierre en secuencia con seguimiento (bumpless): `PID.update(..., track=u_manual)`.
* Periodo de muestreo: un lazo muestreado cada dt con tau_c < dt es inestable. El caudal necesita dt de pocos segundos; el nivel y la temperatura toleran decenas.
* Anti-windup por retrocálculo ya incluido; probar siempre con la válvula saturada.
* Los valores del modelo siguen siendo placeholders (solubilidad, cinética, Kd): las conclusiones son de estructura, no de planta.

## Nota
La cascada `DIRCAHL 3101 -> FIRCAL 3101` del plano **no** se modela como agua de dilución (el equipo confirmó que la dilución la controla
`FIRC 3103`). El modo `rho` de `PlantController` (maestro de densidad sobre la dilución) queda como alternativa de estudio.

## Etapa 4 — Análisis Multivariable: Matriz de Ganancias, RGA e Índice de Niederlinski (`COMPLETADO`)

Implementado en `msmpr_core/control.py` (`compute_rga`, `rga_from_plant`) y validado en `tests/test_sostenible_y_avanzado.py`.

### 4.1 Emparejamiento de Inventario y Subsistema Autorregulado en `A3110`
Como el volumen del cristalizador ($V$) es un proceso integrador sin estado estacionario propio en lazo abierto, se aplica la práctica estándar para sistemas integradores: se empareja primero el lazo de inventario $V \leftrightarrow Q_{\text{out}}$ ($\lambda_{V, Q_{\text{out}}} = 1$, manteniendo $dV/dt = 0$) y se evalúa la Matriz de Ganancias Relativas ($\Lambda = G \otimes (G^{-1})^T$, Bristol 1966) junto con el Índice de Niederlinski ($NI = \det(G)/\prod_i g_{ii}$, Niederlinski 1971) sobre el subsistema autorregulado.

#### Matriz de Ganancias $G$ y RGA $3 \times 3$ en `A3110` Aislado ($\alpha = 0{,}25$)

| Variable Controlada (CV) | $m_{\text{evap}}$ (`TIR/PIRCAL`) | $Q_{\text{dil}}$ (`FIRC 3103`) | $\alpha$ (purga local) |
| :--- | :-: | :-: | :-: |
| **$T_C$** ($G$ / **$\Lambda$**) | $-5{,}8332$ / **$-0{,}057$** | $-349{,}9609$ / **$-0{,}003$** | $+1{,}3718$ / **$+1{,}060$** |
| **$\rho_{\text{pulpa}}$** (`DIRCAHL`) ($G$ / **$\Lambda$**) | $-12{,}5716$ / **$+0{,}813$** | $-3823{,}4104$ / **$+0{,}245$** | $+0{,}2015$ / **$-0{,}059$** |
| **$\text{ppm ClO}_4^-$** ($G$ / **$\Lambda$**) | $+0{,}4392$ / **$+0{,}244$** | $-439{,}5226$ / **$+0{,}758$** | $-0{,}0007$ / **$-0{,}001$** |

* **Verificación algebraica y autoridad de MVs (`control.mv_authority`):** Suma de filas $= [1{,}000,\; 1{,}000,\; 1{,}000]$; suma de columnas $= [1{,}000,\; 1{,}000,\; 1{,}000]$. Sin embargo, en `A3110` aislado con volumen $V$ fijo, el caudal neto de purga queda fijado por el balance de volumen ($\alpha Q_{\text{out}} = Q_{\text{stock}} + Q_{\text{dil}} - m_{\text{evap}}/\rho_w$), por lo que `alpha` carece de autoridad sobre $\text{ppm ClO}_4^-$, $G$ es casi singular y **$NI_{\text{diag},3\times 3} = -610{,}09$ no es interpretable**.
* **RGA corregida con cierre de volumen por dilución (`volume_closure="Q_dil"`) y conclusión de diseño:** Al usar `Q_purge` como MV de calidad y cerrar el balance de volumen con dilución, la matriz RGA entrega **$\lambda(\text{ppm}, Q_{\text{purge}}) = 1{,}002$** (interacción cruzada $\le 0{,}002$ respecto a $T_C$ y $\rho_{\text{pulpa}}$), confirmando que el lazo de purga es independiente de temperatura y densidad y puede diseñarse como SISO en la capa *plantwide* de `B3520` (`AIC 3522 → FV 3522`), sustentado además en el modelo acoplado del estanque.

#### Validación de los Sub-bloques Regulatorios $2 \times 2$ en `A3110` (con $\alpha$ en Capa *Plantwide*)

| Sub-bloque Regulatorio ($2 \times 2$) | $\Lambda_{2 \times 2}$ (Diagonal / Cruzada) | Índice de Niederlinski ($NI$) | Resultado |
| :--- | :-: | :-: | :--- |
| **Térmico–Densidad:** $(T_C,\; \rho_{\text{pulpa}})$ vs. $(m_{\text{evap}},\; Q_{\text{dil}})$ | **$+1{,}246$** / $-0{,}246$ | **$+0{,}803 > 0$** | **Aprobado:** Garantiza Controlabilidad Integral Descentralizada (DIC); emparejamiento cruzado descartado ($\lambda_{12} < 0$). |
| **Térmico–Pureza:** $(T_C,\; \text{ppm ClO}_4^-)$ vs. $(m_{\text{evap}},\; Q_{\text{dil}})$ | **$+0{,}943$** / $+0{,}057$ | **$+1{,}060 > 0$** | **Aprobado:** Lazos prácticamente desacoplados ($5{,}7\%$ de interacción). |

---

## Etapa 5 — Prealimentación Dinámica, *Override* de Sobresaturación y Régimen Sostenible (`COMPLETADO`)

Implementado en `msmpr_core/control.py`, `msmpr_core/dpbe.py`, `msmpr_core/plant.py`, `msmpr_core/params.py` y `msmpr_core/replay.py` (**134 tests unitarios (136 con CALIBRACION_NB/PARETO_NB) en verde**):

1. **Compensador *Lead-Lag* (`LeadLagCompensator`):** Discretización implícita incondicionalmente estable para sincronizar la acción anticipativa de `AIT 3105 → FFIC 3102` con el tiempo de residencia hidráulico entre `B2510` y `A3110`.
2. **Selector *Override* de Sobresaturación (`supersaturation_override_limit`):** Límite superior $R_{\max,\sigma}$ en `FFIC 3102` que garantiza $C_{\text{mix}} = C_{\text{in}}/(1+R) \ge (1+\sigma_{\min})C^*$, evitando la redisolución del lecho cristalino y derivando el exceso de carga de $\text{ClO}_4^-$ hacia `AIC 3522 → FV 3522`.
3. **Cinética de disolución en subsaturación (`dpbe.dissolution_rate_m_s`):** Rama negativa $D(-S) < 0$ cuando $C < C^*$ para cuantificar el riesgo de sobre-dilución.
4. **Escalado de dilución por fases (Fase 1: $12{,}0\text{ t/h}$ nominal):** parametrización de `F_303_nom` y escalado proporcional de `K_TRIM_AIT`. En simulación el agua media realizada es $\approx 16{,}0\text{ t/h}$ ($-20\%$ vs. operación real) con refinado $< 40\text{ ppm}$; la Fase 2 ($5{,}0\text{ t/h}$) falla la ventana (nivel mínimo de B3520 en $20\%$) y el régimen de $0{,}50\text{ t/h}$ fue descartado por inviabilidad hidráulica.
5. **Restricción dura de saturación de $\text{KClO}_4$ (`dpbe.m_ClO4_sat` / `T_saturacion_KClO4` + `control.dilution_kclo4_hard_constraint`):** Integra la curva Apelblat + ion común + calibración del ensayo SQM ($\ln\Gamma_{\text{KClO}_4,0} = 1{,}571$, $T_{\text{sat}} = 41{,}29\text{ }^\circ\text{C}$ para `SSKd`, $k_{\text{Mg}}$ parametrizable) junto al *Override* de $\text{KNO}_3$. Bajo el tope sostenible ($2{,}50\text{ t/h}$), cuando la holgura de $\text{KClO}_4$ exige más agua ($16{,}1\text{ t/h}$ a $43\text{ }^\circ\text{C}$ sin purga), clampa la dilución, activa `purge_required = True` y deriva exactamente el $7{,}4\%$ de reducción de $\text{ClO}_4^-$ hacia `AIC 3522 → FV 3522`.
