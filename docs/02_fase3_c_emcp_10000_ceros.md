# Fase 3: Implementación en C + `emcp`, 10 142 ceros y validación hasta $10^{10}$

> Extensión de la investigación migrando el cómputo de Python a **C** (ejecutado en disco RAM mediante `emcp` `run_code`) y utilizando las herramientas **Math** (`prime_count`) y **ML** (`sindy`, `dmd`, `koopman`) de `emcp`.

---

## 1. Mejoras implementadas frente a la Fase 2

1. **Ceros de alta precisión hasta $T = 10\,000$ ([zeros_rs.c](../src/c/zeros_rs.c)):**
   - Para $t < 100$: fórmula compleja de **Euler–Maclaurin** para $\zeta(\tfrac12 + it)$ (precisión $< 10^{-11}$).
   - Para $t \ge 100$: fórmula asintótica de **Riemann–Siegel** con los términos $C_0(p) + C_1(p)$ y bisección de 56 iteraciones.
   - Resultado: **10 142 ceros** guardados en [zeros_10000.txt](../data/zeros_10000.txt) (estimación teórica de Riemann–von Mangoldt: $N(10\,000) \approx 10\,142.97$).
   - Error máximo frente a los 10 primeros ceros exactos: **$2.78 \times 10^{-11}$** (frente a $7.55 \times 10^{-3}$ del script previo en Python).

2. **Evaluación en C + términos de 2.º orden ([eval_explicit.c](../src/c/eval_explicit.c)):**
   - Evaluación de $R(x)$ + fórmula explícita hasta 10 142 ceros en los 2 000 puntos de [riemann_points.csv](../data/riemann_points.csv) y en potencias de 10 hasta $10^{10}$.
   - Se incluyó el término asintótico de 2.º orden de $\operatorname{li}(x^\rho)$ y el término de Möbius $n=2$ ($\sim x^{1/4}$).

3. **Conteo exacto hasta $10^{10}$ con `emcp` `prime_count`:**
   - Criba segmentada paralela Cantor–Primorial Wheel-30 ejecutada vía MCP:
     - $\pi(10^8) = 5\,761\,455$
     - $\pi(10^9) = 50\,847\,534$
     - $\pi(10^{10}) = 455\,052\,511$

4. **Ejecución sin desgaste de disco:**
   - Todo el código C se compiló y ejecutó en disco RAM (`R:\runner`) mediante `emcp` `run_code`.

---

## 2. Convergencia en $[10^4, 10^8]$ (2 000 puntos)

| $N_{\text{ceros}}$ | RMSE | Error máx | MAE |
|---:|---:|---:|---:|
| 0 ($R(x)$) | 40.2604 | 238.3240 | 22.9676 |
| 32 | 19.4830 | 158.6716 | 11.0436 |
| 64 | 17.0362 | 128.2649 | 9.4910 |
| 138 | 13.6766 | 97.7447 | 7.4866 |
| 300 | 10.8142 | 76.8823 | 5.9422 |
| 649 | 7.8222 | 52.5947 | 4.4764 |
| 1 000 | 7.0261 | 41.2392 | 3.9998 |
| 2 500 | 5.3746 | 41.7532 | 3.0376 |
| 5 000 | 4.0790 | 29.3038 | 2.3572 |
| **10 142 (1.º orden)** | **3.0790** | **22.0862** | **1.7893** |
| **10 142 (+ 2.º orden y $n=2$)** | **3.0052** | **21.1730** | — |

---

## 3. Validación en potencias de 10 ($10^3$–$10^{10}$) y fuera de muestra

| $x$ | $\pi(x)$ | Error $\operatorname{Li}$ | Error $R$ | Error $R+649$ | Error $R+10\,142$ | Error rel. ($10\,142$) |
|---:|---:|---:|---:|---:|---:|---:|
| $10^3$ | 168 | −8.564 | −0.298 | −0.238 | −0.085 | $5.08 \times 10^{-4}$ |
| $10^4$ | 1 229 | −16.092 | +2.121 | −0.012 | +0.470 | $3.82 \times 10^{-4}$ |
| $10^5$ | 9 592 | −36.764 | +4.613 | +0.286 | −0.152 | $1.58 \times 10^{-5}$ |
| $10^6$ | 78 498 | −128.504 | −29.361 | −4.439 | +0.961 | $1.22 \times 10^{-5}$ |
| $10^7$ | 664 579 | −338.360 | −88.415 | +0.868 | +1.577 | $2.37 \times 10^{-6}$ |
| $10^8$ | 5 761 455 | −753.330 | −96.840 | +4.634 | −9.500 | $1.65 \times 10^{-6}$ |
| $10^9$ | 50 847 534 | −1 699.912 | +78.595 | −61.893 | +15.807 | $3.11 \times 10^{-7}$ |
| **$10^{10}$** | **455 052 511** | **−3 102.541** | **+1 827.712** | **−36.034** | **−11.464** | **$2.52 \times 10^{-8}$** |

### Validación fuera de muestra ($2.5\times10^8$ – $7.5\times10^9$, con `prime_count`)

| $x$ | $\pi(x)$ | Error $R$ | Error $R+10\,142$ | Error rel. |
|---:|---:|---:|---:|---:|
| $2.5 \times 10^8$ | 13 679 318 | +122.556 | −12.914 | $9.44 \times 10^{-7}$ |
| $5.0 \times 10^8$ | 26 355 867 | +349.829 | +9.775 | $3.71 \times 10^{-7}$ |
| $2.5 \times 10^9$ | 121 443 371 | −586.365 | +16.923 | $1.39 \times 10^{-7}$ |
| $5.0 \times 10^9$ | 234 954 223 | −937.034 | −28.502 | $1.21 \times 10^{-7}$ |
| $7.5 \times 10^9$ | 345 826 612 | +28.509 | −106.697 | $3.09 \times 10^{-7}$ |

---

## 4. Análisis del residuo con `emcp` ML (`sindy`, `dmd`, `koopman`)

Mediante [build_ml_inputs.c](../src/c/build_ml_inputs.c) se analizaron los residuos en [residuals_10142.csv](../data/residuals_10142.csv), obteniendo $\mu = 1.03 \times 10^{-3}$ y $\sigma = 0.020645$ (frente a $\sigma \approx 0.215$ sin ceros):

- **`sindy` sobre los primeros 32 ceros:** $R^2 = 0.00328$, RMSE $= 0.02061$. Confirma que el 99.7 % de la energía de baja frecuencia fue eliminada.
- **`sindy` sobre la ley de truncación ([truncation_law.csv](../data/truncation_law.csv)):** $R^2 = 0.99796$, RMSE $= 0.248$ primos:
  $$\text{RMSE}(T, N) \approx 116.67\sqrt{\frac{\ln T}{T}} - \frac{26.74}{\sqrt{N}} - 0.24.$$
- **`dmd` sobre la matriz de Hankel del residuo:** frecuencia dominante $= 1.23 \times 10^{-15}$ rad, tasa de crecimiento $= -40.05$ (sin modos oscilatorios coherentes restantes).
- **`koopman` (`poly2`):** $K_{00} = 0.3268$ (dinámica fuertemente contractiva, sin tendencia determinista).
