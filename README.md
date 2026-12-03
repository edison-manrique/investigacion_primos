# Fórmula Explícita de los Números Primos y Análisis Espectral de sus Errores

Investigación computacional y analítica sobre la función contadora de primos $\pi(x)$, desde la regresión simbólica hasta la fórmula explícita de Riemann con **10 142 ceros no triviales de $\zeta(s)$** y validación exacta hasta **$x = 10^{10}$**.

> **Hallazgo central:** La «serie de errores» de $\pi(x) - R(x)$ **no es ruido aleatorio**; es exactamente la superposición de ondas armónicas gobernadas por los ceros no triviales de la función zeta de Riemann en la variable logarítmica $t = \ln x$.

---

## Resultados principales

### Evolución del error en $[10^4, 10^8]$ (2 000 puntos equiespaciados en $\ln x$)

| Modelo | Ceros ($\gamma_j$) | RMSE | Error máx | MAE |
|---|---:|---:|---:|---:|
| $x / \ln x$ (asintótico básico) | 0 | 82 794.45 | 332 773.98 | 41 299.77 |
| $\mathrm{Li}(x)$ | 0 | 241.55 | 865.74 | 169.63 |
| $R(x)$ (función de Riemann) | 0 | 40.26 | 238.32 | 22.97 |
| $R(x)$ + fórmula explícita (Fase 2) | 32 | 19.48 | 158.67 | 11.04 |
| $R(x)$ + fórmula explícita (Fase 2) | 649 | 7.82 | 52.59 | 4.48 |
| **$R(x)$ + fórmula explícita (Fase 3, 1.º orden)** | **10 142** | **3.08** | **22.09** | **1.79** |
| **$R(x)$ + fórmula explícita (Fase 3, + 2.º orden y $n=2$)** | **10 142** | **3.01** | **21.17** | — |

### Precisión en potencias de 10 hasta $10^{10}$

El conteo exacto $\pi(x)$ para $10^8$, $10^9$ y $10^{10}$ se verificó mediante la criba segmentada paralela Wheel-30 (`prime_count` de `emcp`).

| $x$ | $\pi(x)$ exacto | Error $\mathrm{Li}(x)$ | Error $R(x)$ | Error $R + 10\,142$ ceros | Error relativo |
|---:|---:|---:|---:|---:|---:|
| $10^3$ | 168 | −8.56 | −0.30 | **−0.09** | $5.08 \times 10^{-4}$ |
| $10^6$ | 78 498 | −128.50 | −29.36 | **+0.96** | $1.22 \times 10^{-5}$ |
| $10^8$ | 5 761 455 | −753.33 | −96.84 | **−9.50** | $1.65 \times 10^{-6}$ |
| $10^9$ | 50 847 534 | −1 699.91 | +78.60 | **+15.81** | $3.11 \times 10^{-7}$ |
| **$10^{10}$** | **455 052 511** | **−3 102.54** | **+1 827.71** | **−11.46** | **$2.52 \times 10^{-8}$** |

> En $10^{10}$ (más de **455 millones de primos**), la fórmula explícita con 10 142 ceros sin ningún parámetro ajustado se desvía en apenas **11.5 primos**.

### Fase 4 — El primo como vacío entre sus adyacentes $p-1$ y $p+1$

Se abandonó temporalmente el primo como objeto aislado para estudiar sus dos muros: $p-1$ y $p+1$. Hallazgos principales (ver [Fase 4](docs/04_fase4_adyacentes_vacio.md)):

- Para todo primo $p>3$, **ambos muros son compuestos**, $\gcd(p-1,p+1)=2$ y $24\mid p^2-1$ (100 % de los **664 577** primos hasta $10^7$).
- La firma $2$-ádica es exactamente geométrica: $\Pr(\max(v_2(p-1),v_2(p+1))=k)=2^{-(k-1)}$; el lado divisible por $3$ es $50/50$. Verificado en C y en Zig (error máximo $4.6\times10^{-4}$).
- El **score de vacío** $s(n)=\#\{q\in\{5,\dots,47\}:q\mid n-1\text{ o }q\mid n+1\}$ eleva la densidad de primos entre candidatos $n\equiv\pm1\pmod 6$ de $14.6\,\%$ ($s=0$) a $33.1\,\%$ ($s=6$). `sindy` descubre $\rho(s)\approx0.1463+0.0329s-0.000435s^2$ ($R^2=0.9985$).
- Un clasificador entrenado **solo** con los adyacentes alcanza AUC $0.584$ (azar $0.5$; control barajado $0.495$). La factorización/suavidad no añade nada: la señal está en la criba de primos pequeños.
- Los muros **no predicen el gap** entre primos consecutivos: correlación $-0.017$, SINDy $R^2<0$, autocorrelación nula y DMD sin modos oscilatorios.
- El resultado profundo: la factorización de $p-1$ o $p+1$ **certifica** la primalidad (Lucas, Pocklington, Brillhart–Lehmer–Selfridge). Los adyacentes no son decoración: son el certificado.

### Fase 5 — El techo de información de los muros

La Fase 5 cuantifica cuánto puede saber realmente la firma de los adyacentes. Usando **3 332 365** candidatos $n\equiv\pm1\pmod6$ hasta $10^7$ y cortes $Q_{\max}$ desde $5$ hasta $2903$ (ver [Fase 5](docs/05_fase5_techo_informacion.md)):

- El AUC de los muros sube de **$0.5623$** ($q=5$) a **$0.5840$** y se satura: de $Q_{\max}=47$ a $2903$ solo gana **$0.00015$**.
- La información mutua con la primalidad es **$\approx0.010$ bits** (un $1.4\,\%$ de la entropía); la evidencia KL total es **$\approx0.064$ bits**.
- El **$72\,\%$** de la ganancia viene de $q=5$; $q\le13$ aporta el **$97\,\%$** y $q\le47$ el **$99.6\,\%$**.
- Una **criba directa sobre $n$** alcanza AUC **$0.9998$**: los muros son una proyección con pérdida de la criba, no la criba completa.
- `sindy` descubre la ley de saturación $\mathrm{AUC}(Q)\approx0.5841-0.5962/Q^2-\cdots$ ($R^2=0.985$).
- La señal es estable al entrenar en una banda y probar en otra (AUC $0.5817$–$0.5848$), pero el logístico no supera al LLR analítico.

![AUC de los muros frente a una criba directa](docs/figures/fase5_auc_vs_qmax.svg)

En una frase: **los muros contienen una sombra de la criba; esa sombra basta para certificar, pero no para predecir.**

### Fase 6 — Serie de distancias $g_n = p_{n+1} - p_n$ hasta $10^9$

Análisis exacto de los **50 847 534 primos** hasta $10^9$ en C empaquetado a nivel de bits, verificación en Zig y modelado con `emcp` (`sindy`, `dmd`, `prime_count`, `prime_check`) (ver [Fase 6](docs/06_fase6_gaps_primos.md)):

- **Récords y Hardy–Littlewood:** $g_{\max}(10^9)=282$ ($436\,273\,009 \to 436\,273\,291$, mérito $14.1753$); las frecuencias de parejas $(p, p+g)$ igualan $R_{\mathrm{HL}}(g)$ con error $<0.0014$; el *jumping champion* $g=6$ ($11.98\,\%$) cede terreno lentamente mientras $g=30$ sigue subiendo hasta $4.28\,\%$.
- **Subdispersión finita:** sobre $50.77\times10^6$ saltos en $[10^6, 10^9]$, $t_n = g_n/\ln p_n$ tiene media $1.0000$ y varianza **$0.7469$** ($< 1$). `emcp` `sindy` descubre la convergencia logarítmica $\mathrm{Var}(t_n)\approx 0.9390 - 3.7862/\ln p$ ($R^2 = 0.9128$; $0.9552$ con $1/(\ln p)^2$).
- **Autocorrelación normalizada $\sim -1/k$:** al usar $t_n$ en lugar de $g_n$ bruto (que arrastra una deriva positiva desde $k\ge 9$), la autocorrelación permanece negativa en los 20 lags y `emcp` `sindy` ajusta $\mathrm{Corr}(t_n, t_{n+k})\approx -0.0328/k - 1.22\times10^{-4}$ con **$R^2 = 0.9968$**.
- **Memoria de Markov:** $H(g_n)=4.5706$ bits, $H(g_n\mid g_{n-1})=4.2551$ bits $\implies I(g_n; g_{n-1})=0.3155$ bits; `dmd` confirma ausencia de modos oscilatorios a nivel de salto individual.

![Subdispersión finita y autocorrelación normalizada en Fase 6](docs/figures/fase6_var_and_autocorr.svg)

---

## Cómo evolucionó la investigación

1. **Fase 1 — Regresión simbólica (`SINDy`):**
   Se descubrió que $\pi(x) \approx 0.9875\,\frac{x}{\ln x} + 1.3458\,\frac{x}{(\ln x)^2} - 4.0662$ ($R^2 = 0.99999935$), capturando la expansión asintótica pero dejando un error sistemático creciente.
2. **Fase 2 — Función de Riemann $R(x)$ y descubrimiento espectral (`FFT`, `DMD`, `SINDy`, `SVD`, `pinv`):**
   Al restar $R(x)$ y normalizar el error como $e_{\text{norm}}(x) = (\pi(x) - R(x))\frac{\ln x}{\sqrt{x}}$, emergió una señal oscilatoria pura cuyas frecuencias coinciden exactamente con los ceros $\gamma_j$ de $\zeta(\tfrac12 + i\gamma)$ y amplitudes teóricas $-2/\gamma_j$. Con 649 ceros ($T \le 1000$) el RMSE bajó de $40.26$ a $7.82$.
3. **Fase 3 — Escalamiento en C + `emcp` hasta $T = 10\,000$ y $x = 10^{10}$:**
   Se migró el cálculo numérico a **C** (ejecutado en disco RAM mediante `emcp` `run_code`), combinando **Euler–Maclaurin** ($t < 100$) y **Riemann–Siegel** $C_0 + C_1$ ($t \ge 100$) para generar **10 142 ceros** con precisión de $2.78 \times 10^{-11}$. Se incorporaron términos de 2.º orden, se validó hasta $10^{10}$ y fuera de muestra, y se verificó con `sindy`, `dmd` y `koopman` que el 99.7 % de la estructura de baja frecuencia quedó eliminada.
4. **Fase 4 — Los adyacentes $p-1$ y $p+1$:**
   Se cambió el foco del primo a sus dos muros. En **C** se analizaron 664 577 primos hasta $10^7$; en **Zig** se verificaron de forma independiente las leyes $2$-ádica y $3$-ádica; en **TypeScript** se entrenó un clasificador solo con features de $n-1$ y $n+1$ (AUC $0.584$). `emcp` `sindy`, `svd`, `dmd` y `koopman` confirmaron que la señal está en la criba de primos pequeños, no en la suavidad ni en la dinámica de los gaps.
5. **Fase 5 — El techo de información de los muros:**
   Se extendió la criba de los adyacentes hasta $Q_{\max}=2903$ sobre 3 332 365 candidatos. El AUC se satura en $0.584$ y la información mutua en $0.010$ bits; $q=5$ aporta el $72\,\%$ de la ganancia y $q\le47$ el $99.6\,\%$. Una criba directa sobre $n$ alcanza AUC $0.9998$, lo que demuestra que los muros son una proyección con pérdida. `emcp` `sindy` descubrió la ley de saturación y `prime_count` confirmó $\pi(10^7)=664\,579$.
6. **Fase 6 — Serie de distancias entre primos hasta $10^9$:**
   Criba bit-packed en C hasta $10^9$ ($50\,847\,534$ primos, verificados con `prime_count`), verificación independiente en Zig (Gilbreath, mod 6 y Hardy–Littlewood) y modelado con `emcp` `sindy` y `dmd` de la subdispersión $O(1/\ln p)$, la ley de autocorrelación $-0.0328/k$ ($R^2 = 0.9968$) y la entropía condicional de Markov ($0.3155$ bits).

---

## Estructura del repositorio

```text
investigacion_primos/
├── README.md                              # Este resumen ejecutivo
├── docs/
│   ├── 01_fase1_y_2_fundamentos.md        # Fases 1 y 2: regresión simbólica, R(x), FFT/DMD/SINDy y 649 ceros
│   ├── 02_fase3_c_emcp_10000_ceros.md     # Fase 3: C en disco RAM, 10 142 ceros, validación 10^10 y ML
│   ├── 03_guia_tecnica_y_roadmap.md       # Definiciones matemáticas, convenciones, trampas y roadmap
│   ├── 04_fase4_adyacentes_vacio.md       # Fase 4: leyes de p±1, score de vacío, ML y certificados
│   ├── 05_fase5_techo_informacion.md      # Fase 5: saturación del AUC, KL/MI y criba directa
│   ├── 06_fase6_gaps_primos.md            # Fase 6: serie g_n = p_{n+1} - p_n hasta 10^9
│   └── figures/
│       ├── fase5_auc_vs_qmax.svg          # Figura: muros vs criba directa
│       └── fase6_var_and_autocorr.svg     # Figura: subdispersión y autocorrelación -0.0328/k
├── src/
│   ├── c/
│   │   ├── zeros_rs.c                     # Generador de 10 142 ceros (Euler–Maclaurin + Riemann–Siegel)
│   │   ├── eval_explicit.c                # Evaluación de convergencia, 2.º orden y potencias hasta 10^10
│   │   ├── build_ml_inputs.c              # Generador de matrices CSV para SINDy, DMD y Koopman
│   │   ├── neighbors.c                    # Fase 4: firmas, score de vacío, banda ML y gaps de p±1
│   │   ├── wall_ceiling.c                 # Fase 5: AUC vs Qmax, KL por primo y criba directa
│   │   └── prime_gaps.c                   # Fase 6: criba bit-packed hasta 10^9, HL, Markov y SINDy
│   ├── zig/
│   │   ├── verify_neighbors.zig           # Verificación independiente de las leyes de p±1
│   │   └── verify_gaps.zig                # Verificación independiente de Gilbreath, mod 6 y HL
│   ├── ts/
│   │   ├── neighbor_ml.ts                 # Logística, AUC y calibración sobre features de n±1
│   │   └── wall_ceiling.ts                # Fase 5: transferencia, CV, MI y calibración
│   └── python/                            # Scripts originales de las Fases 1 y 2 (referencia histórica)
├── tests/
│   ├── test_regression.c                  # Regresión de ceros, RMSE y pi(10^10)
│   ├── test_neighbors.c                   # Regresión de invariantes de p±1 y del CSV de ejemplos
│   ├── test_ceiling.c                     # Regresión de la saturación y de la KL de la Fase 5
│   └── test_gaps.c                        # Regresión de la Fase 6 (decadas, HL, mod 6, ACF, Markov)
└── data/
    ├── riemann_points.csv                 # Dataset canónico: 2 000 puntos en [10^4, 10^8]
    ├── riemann_powers.csv                 # Tabla en potencias 10^3 - 10^8
    ├── final_table.csv                    # Comparativa de las Fases 1 y 2
    ├── zeros_rs.txt                       # Primeros 138 ceros (T <= 300)
    ├── zeros_10000.txt                    # 10 142 ceros hasta T = 10 000 (precisión 10^-11)
    ├── residuals_10142.csv                # Residuos finales con 10 142 ceros (2 000 puntos)
    ├── truncation_law.csv                 # Curva de convergencia RMSE(T, N)
    ├── model32.json                       # Modelo SINDy de 32 ceros
    ├── model138.json                      # Coeficientes de 138 ceros
    ├── neighbor_examples.csv              # Fase 4: primeros 500 primos y factorización de p±1
    ├── neighbor_signature.csv             # Firma 2-ádica/3-ádica de los muros
    ├── neighbor_smallprime.csv            # Densidad de primos por score de vacío
    ├── neighbor_gap.csv                   # Gaps frente a la factorización de los muros
    ├── neighbor_ml_results.csv            # AUC/accuracy/F1/log-loss de la Fase 4
    ├── neighbor_ml_coeffs.csv             # Coeficientes de los modelos de criba y factorización
    ├── wall_ceiling_global.csv            # Fase 5: AUC de muros y criba directa por Qmax
    ├── wall_ceiling_qgain.csv             # Fase 5: KL y tasas de acierto por primo q
    ├── wall_ceiling_band_auc.csv          # Fase 5: AUC por banda y Qmax
    ├── wall_ceiling_transfer.csv          # Fase 5: entrenar en una banda, probar en otra
    ├── wall_ceiling_cv.csv                # Fase 5: validación cruzada within-band
    ├── wall_ceiling_calibration.csv       # Fase 5: calibración por deciles
    ├── wall_ceiling_mi.csv                # Fase 5: información mutua por Qmax
    ├── wall_ceiling_single_q.csv          # Fase 5: AUC individual de cada primo
    └── wall_ceiling_sindy.csv             # Fase 5: curva AUC(Qmax) para SINDy
```

Los archivos pesados de la Fase 4 (`neighbor_band.csv`, `neighbor_sindy.csv`, `neighbor_svd.csv`, etc.) son regenerables con `neighbors.c` y están excluidos por `.gitignore`. Las bandas de la Fase 5 (`wall_ceiling_band_a.csv`, `_b.csv`, `_c.csv`) se regeneran con `wall_ceiling.c` y también están excluidas.

---

## Documentación detallada

- [Fase 1 y Fase 2: Regresión simbólica, $R(x)$ y descubrimiento espectral](docs/01_fase1_y_2_fundamentos.md)
- [Fase 3: Implementación en C + `emcp`, 10 142 ceros y validación hasta $10^{10}$](docs/02_fase3_c_emcp_10000_ceros.md)
- [Guía técnica, convenciones, trampas conocidas y hoja de ruta](docs/03_guia_tecnica_y_roadmap.md)
- [Fase 4: el primo como vacío entre sus adyacentes $p-1$ y $p+1$](docs/04_fase4_adyacentes_vacio.md)
- [Fase 5: el techo de información de los muros $p-1$ y $p+1$](docs/05_fase5_techo_informacion.md)
- [Fase 6: serie de distancias entre primos ($g_n = p_{n+1} - p_n$) hasta $10^9$](docs/06_fase6_gaps_primos.md)

---

## Reproducción rápida

Desde la raíz del repositorio puedes compilar y ejecutar los programas en C (o ejecutarlos directamente en disco RAM con `emcp` `run_code`):

```bash
# 1. Generar los 10 142 ceros de zeta hasta T = 10 000
gcc -O3 src/c/zeros_rs.c -lm -o zeros_rs && ./zeros_rs

# 2. Evaluar convergencia (0..10 142 ceros), 2.º orden y potencias hasta 10^10
gcc -O3 src/c/eval_explicit.c -lm -o eval_explicit && ./eval_explicit

# 3. Generar matrices de entrada para análisis ML (SINDy, DMD, Koopman)
gcc -O3 src/c/build_ml_inputs.c -lm -o build_ml_inputs && ./build_ml_inputs

# 4. Fase 4: adyacentes p±1 (N = 10^7)
gcc -O3 src/c/neighbors.c -lm -o neighbors && ./neighbors 10000000 data

# 5. Fase 5: techo de información de los muros (N = 10^7)
gcc -O3 src/c/wall_ceiling.c -lm -o wall_ceiling && ./wall_ceiling 10000000 data
npx tsx src/ts/wall_ceiling.ts

# 6. Fase 6: serie de distancias hasta 10^9 + tests
gcc -O3 src/c/prime_gaps.c -lm -o prime_gaps && ./prime_gaps 1000000000 data
zig run src/zig/verify_gaps.zig
```

Los scripts históricos de Python de las Fases 1 y 2 están disponibles en [src/python/](src/python/).

