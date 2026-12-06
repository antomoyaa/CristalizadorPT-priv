# Ajuste directo de la cinética del cristalizador SQM

## Datos y mecanismo

Se utilizaron los **11 tamizajes y 88 pasantes** trazados en `datos/`, de siete turnos y cuatro fechas, más temperaturas y sólidos físicos disponibles. Los archivos `datos/fuentes_modelo.json` y `datos/fuentes_excel.json` identifican las fuentes originales; los CSV de `datos/` conservan las celdas y transformaciones. No se imputaron tamizajes. El modelo conserva los balances de masa, población y energía. Las únicas variables ajustadas son las indicadas abajo; nucleación primaria, disolución, impurezas, inventarios y demás constantes permanecen en `config.py`.

Para sobresaturación adimensional `sigma` y tamaño `L` en m, el crecimiento es `G = kg·sigma**g·(1 + gamma·L)` en m/s. La nucleación secundaria volumétrica es `Bsec = kbs·sigma**bs·MT**j`, con `MT` en kg de cristal/m³ de pulpa, `j=1` fijo y `kbs` en cristales/(kg de cristal·s). La nucleación primaria original `kbp·sigma**bp` sigue en la ecuación. El MT **calculado** sale del inventario de cristales y volumen del modelo; el **medido** se obtiene de las muestras físicas y entra como condición conocida en esa ley, sin sustituir el balance de sólidos.

El optimizador usa `log10_kg` y `log10_kbs` como coordenadas numéricas independientes. La cantidad `theta_derivada = log10(kbs/kg**bs)` se evalúa **después** del ajuste con los valores numéricos en SI; depende de `bs` y de las unidades elegidas. No reconstruye `kbs` ni interviene en el cálculo de tasas.

## Objetivo y validación

En cada modo de MT, los tres modelos comparten datos, temperaturas, objetivo y límites. Si `n_e` es el número de tamizajes del equipo `e` (`n_3110=6`, `n_3210=5`), se minimiza

`J = Σ_e Σ_m∈e Σ_i [sqrt(11/(2 n_e)) · (P_pred(m,i) − P_obs(m,i))/5 pp]²`.

Cada equipo tiene el mismo peso total y 5 pp es la escala común. También se reportan RMSE y sesgo **sin ponderar** en puntos porcentuales. La búsqueda usa semilla 2026, enjambre de 12 partículas por 8 pasos, seguido de mínimos cuadrados acotados hasta 65 evaluaciones por arranque. El resultado del modelo menor es candidato del mayor y se comprueba que el objetivo de entrenamiento no aumente. Para la validación se reserva una fecha completa, se reajusta solo con las restantes y no se usa el óptimo global ni los pasantes reservados como arranque. En MT medido, el MT de la fecha reservada sí es una condición conocida: su validación es **condicionada**.

## Parámetros y límites

| Parámetro | Original | Límite exploratorio | Unidad | Motivo |
|---|---:|---:|---|---|
| `kg` | 1×10⁻⁵ | 1×10⁻⁶–1×10⁻³ | m/s | Velocidad de crecimiento positiva, intervalo amplio alrededor del nominal |
| `kbs` | 1,143×10⁹ | 1×10⁶–1×10¹⁴ | cristales/(kg·s), `j=1` | Tasa de nucleación positiva; amplio por falta de medición directa de nacimientos |
| `g` | 1 | 0,5–2 | 1 | Sensibilidad positiva a sobresaturación |
| `bs` | 2 | 1–4 | 1 | Orden positivo de nucleación secundaria |
| `gamma` | 0 | 0–1200 | m⁻¹ | Crecimiento no decreciente con tamaño; a 3 mm, factor `1+gamma·L` ≤ 4,6 |

Estas cotas son **exploratorias**, no intervalos de confianza ni límites medidos. En particular, los datos no justifican una cota más estrecha de `kbs`. Los modelos libres son: (1) `kg,kbs`; (2) `kg,kbs,g,bs`; (3) `kg,kbs,g,bs,gamma`. Los valores originales de parámetros fijos se mantienen en cada terna. Los límites y estados por modelo están en los seis `parametros.csv`.

## Comparación de las seis corridas

| MT | Libres | `kg` m/s | `kbs` cristales/(kg·s) | `g` | `bs` | `gamma` m⁻¹ | `theta` derivada | J ajuste | RMSE ajuste pp | RMSE fecha pp |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Calculado | 2 | 9,336×10⁻⁴ | 5,542×10¹² | 1 | 2 | 0 | 18,803 | 150,477 | 6,520 | 6,942 |
| Calculado | 4 | 7,651×10⁻⁶ | 1,282×10⁶ | 1,624 | 1,470 | 0 | 13,631 | 133,295 | 6,122 | 7,010 |
| Calculado | 5 | 7,651×10⁻⁶ | 1,282×10⁶ | 1,624 | 1,470 | 0 | 13,631 | 133,295 | 6,122 | 7,011 |
| Medido | 2 | 1,000×10⁻³ | 1,693×10¹² | 1 | 2 | 0 | 18,229 | 306,723 | 9,388 | 10,369 |
| Medido | 4 | 9,790×10⁻⁴ | 1,331×10¹² | 0,664 | 1,315 | 0 | 16,081 | 306,566 | 9,386 | 10,887 |
| Medido | 5 | 9,790×10⁻⁴ | 1,331×10¹² | 0,664 | 1,315 | 0 | 16,081 | 306,566 | 9,386 | 10,887 |

Los dos escenarios de cinco parámetros conservaron exactamente la solución de cuatro con `gamma=0`. La pequeña diferencia de RMSE de validación proviene de los reajustes independientes de los folds. El menor RMSE de validación es el modelo de **dos parámetros con MT calculado**. Liberar exponentes reduce el error de entrenamiento, pero empeora la validación; `gamma` no aporta mejora con estas muestras.

## Errores sin ponderar por cristalizador

| MT y modelo | A3110 RMSE ajuste / sesgo | A3210 RMSE ajuste / sesgo | A3110 RMSE validación | A3210 RMSE validación |
|---|---:|---:|---:|---:|
| Calculado, 2 | 6,337 / +1,492 | 6,734 / −1,431 | 6,766 | 7,149 |
| Calculado, 4 y 5 | 5,790 / +0,154 | 6,497 / −0,097 | 6,418 | 7,661 |
| Medido, 2 | 9,904 / +3,335 | 8,728 / −3,178 | 10,929 | 9,655 |
| Medido, 4 y 5 | 9,903 / +3,326 | 8,724 / −3,171 | 11,431 | 10,197 |

El sesgo es predicho menos observado. Las cifras exactas, incluidos sesgos de validación, están en `metricas.csv` de cada escenario.

## Identificabilidad y cierres

Los cocientes de valores singulares del Jacobiano local fueron aproximadamente 6,1×10³ y 8,4×10³ para los modelos de dos parámetros, 2,0×10⁸ y 6,9×10⁵ para los de cuatro (MT calculado y medido, respectivamente). Son señales de sensibilidad dispar y compensación entre parámetros. En MT medido con dos parámetros, `kg` llegó a la cota superior; con MT calculado y cuatro, `kbs` quedó cerca de la cota inferior. En los modelos de cinco, `gamma=0` quedó en la cota y se retuvo el candidato anidado; por ello no hay Jacobiano local de una nueva solución de cinco parámetros. Todas las estimaciones deben considerarse exploratorias, especialmente `gamma` y los exponentes.

`verificacion.json` registra los **14 estados estacionarios** de cada uno de los seis ajustes. Se exigió cierre relativo material <1×10⁻⁶, cierre dinámico <1×10⁻⁸ mol o kg/s y residuo estacionario normalizado <1×10⁻⁵. Los seis archivos pasaron la verificación.

## Resultados y diferencias históricas

[Resumen MT calculado](resultados_kbs_mt_calculado/resumen.csv) · [Resumen MT medido](resultados_kbs_mt_medido/resumen.csv). Cada subcarpeta `dos_parametros`, `cuatro_parametros` y `cinco_parametros` contiene tablas de parámetros, métricas, validación por fecha, predicciones individuales, gráficos granulométricos y hashes.

Los resultados anteriores usaban `theta` como coordenada y reconstruían `kbs` con `kg**bs`; esta ejecución optimiza `kbs` directamente. Además, los arranques y límites cambian en la geometría numérica, por lo que un mínimo local puede diferir aunque los mecanismos sean iguales. Los experimentos previos de suma simple de cuadrados sin escala o ponderación tienen un valor de J que **no es comparable** con el J aquí presentado. Esta comparación conserva explícitamente el objetivo con igual peso por equipo y escala de 5 pp solicitado para la terna.

Véase [README.md](README.md) para reproducir todo desde cero.
