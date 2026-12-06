# Evaluación en el Lazo PID de la Cinética Directa (Solo MT Medido: Libres 2 y 4)

Fuente de cinética: `docs/INFORME_ajuste_cinetica.md` (11 tamizajes, 88 pasantes). Se evalúan **únicamente** las filas **`MT = Medido` con `Libres = 2` y `Libres = 4`** en dos casos térmicos a `15 t/h`: **Caso 1 (`60/42 °C`)** y **Caso 2 (`55/40 °C`)**. Se excluyen todas las filas `Calculado` y la fila `Libres = 5`.

> **⚠ SOLUBILIDAD SINTÉTICA:** el simulador PID usa la solubilidad sintética de `planta_sqm` y coeficientes empíricos *placeholder*; los resultados son comparativos e indicativos hasta contar con la curva real de salmuera.

## 1. Caso 1: 15 t/h · 60/42 °C (ventana oficial DPBE §9.5)

| Escenario | `sigma_KNO3_min` | Agua media [t/h] | `ClO4` máx. A6000 est. / estrés [ppm] | `5 mec.` estrés +10 % (cota cons.) [ppm] | `% > 40 ppm` (5 mec.) | `d50` A3210 mín. / final [µm] | `B3520` mín. / `% LSL` | Cumple ventana |
|---|---|---:|---:|---:|---:|---:|---:|---|
| Placeholder actual (j=0) | `0,02` (actual) | 20,02 | 24,21 / 26,00 | 38,60 (41,16) | 0,0 % | 486,0 / 533,0 | 50,8 % / 0,0 % | Sí |
| Medido, libres=2 (INFORME) | `0,02` (actual) | 5,07 | 24,33 / 26,89 | 39,88 (40,39) | 0,0 % | 497,1 / 545,1 | 20,0 % / 27,9 % | **No (falso override)** |
| Medido, libres=2 (INFORME) | `1,48e-05` (recalibrado) | 20,02 | 25,92 / 28,04 | **40,07** (42,84) | 1,0 % | 466,9 / 515,4 | 50,8 % / 0,0 % | **Sí (A6000) / borde en 5 mec. (+0,07 ppm)** |
| Medido, libres=4 (INFORME) | `0,02` (actual) | 5,01 | 24,32 / 26,88 | 39,87 (40,38) | 0,0 % | 497,2 / 545,2 | 20,0 % / 28,0 % | **No (falso override)** |
| Medido, libres=4 (INFORME) | `1,24e-07` (recalibrado) | 20,02 | 25,91 / 28,02 | **40,06** (42,82) | 1,0 % | 467,0 / 515,4 | 50,8 % / 0,0 % | **Sí (A6000) / borde en 5 mec. (+0,06 ppm)** |

## 2. Caso 2: 15 t/h · 55/40 °C (operación nominal A3110/A3210)

| Escenario | `sigma_KNO3_min` | Agua media [t/h] | `ClO4` máx. A6000 est. / estrés [ppm] | `5 mec.` estrés +10 % (cota cons.) [ppm] | `% > 40 ppm` (5 mec.) | `d50` A3210 mín. / final [µm] | `B3520` mín. / `% LSL` | Cumple ventana |
|---|---|---:|---:|---:|---:|---:|---:|---|
| Placeholder actual (j=0) | `0,02` (actual) | 20,02 | 24,87 / 26,73 | 39,16 (41,77) | 0,0 % | 478,6 / 525,2 | 50,8 % / 0,0 % | Sí |
| Medido, libres=2 (INFORME) | `0,02` (actual) | 5,07 | 23,58 / 26,01 | 39,18 (39,67) | 0,0 % | 506,1 / 554,3 | 20,0 % / 27,8 % | **No (falso override)** |
| Medido, libres=2 (INFORME) | `1,48e-05` (recalibrado) | 20,02 | 25,08 / 27,05 | **39,31** (42,02) | 0,0 % | 476,1 / 524,5 | 50,8 % / 0,0 % | **Sí** |
| Medido, libres=4 (INFORME) | `0,02` (actual) | 5,01 | 23,57 / 26,01 | 39,17 (39,67) | 0,0 % | 506,2 / 554,3 | 20,0 % / 28,0 % | **No (falso override)** |
| Medido, libres=4 (INFORME) | `1,24e-07` (recalibrado) | 20,02 | 25,08 / 27,04 | **39,30** (42,01) | 0,0 % | 476,2 / 524,5 | 50,8 % / 0,0 % | **Sí** |

## 3. Comparación técnica `60/42 °C` vs. `55/40 °C`

- **Falso override con `sigma_KNO3_min = 0,02`:** ocurre en ambos perfiles térmicos (agua estrangulada a `5,0 t/h` y `~28 %` de tiempo en LSL a 300 min) porque las corridas medidas operan en régimen Clase II (`sigma1 ≈ 7,4×10⁻⁵` y `6,2×10⁻⁷`).
- **Comportamiento del simulador PID con piso recalibrado:** en `55/40 °C` el modelo empírico arroja menor `ClO4` (`25,08`/`27,05 ppm` en A6000 y `39,31 ppm` con `0,0 % > 40 ppm` en 5 mecanismos vs. `40,07 ppm` y `1,0 % > 40 ppm` en `60/42 °C`) porque los sólidos `xS2` son mayores a `40 °C`, elevando `d50` (`476,1` vs. `466,9 µm`).
- **Compromiso termodinámico (`Cristalizador_SQM.ipynb` §8.3):** a `40 °C` la etapa `A3210` opera con holgura térmica negativa (`−2,3 °C`, bajo el umbral anti-histéresis de `40,5 °C`), con riesgo real de nucleación de KClO₄; en cambio `60/42 °C` con purga `f_ClO4 = 0,8` mantiene holgura positiva (`+1,88 °C`).
- **Selección entre corridas medidas:** se prefiere `Medido, libres = 2` sobre `Medido, libres = 4` por menor RMSE de validación (`10,369` vs. `10,887 pp`), mejor condicionamiento del Jacobiano y `130×` menor rigidez dinámica (`tau_C = 0,132 s` vs. `0,001 s`).
