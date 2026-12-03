# Fase 6: Serie de distancias entre primos ($g_n = p_{n+1} - p_n$) hasta $10^9$

> **Alcance computacional:** Análisis exacto hasta $N = 10^9$ (**50 847 534 primos**, verificado con `emcp` `prime_count`) mediante criba empaquetada a nivel de bits sobre impares en **C** ([prime_gaps.c](../src/c/prime_gaps.c), $\approx 62.5\text{ MB}$ de RAM), verificación independiente en **Zig** ([verify_gaps.zig](../src/zig/verify_gaps.zig)) y modelado ML/espectral con `emcp` (`sindy`, `dmd`, `prime_check`).

---

## 1. Definición formal y primeros términos

Sea $p_n$ el $n$-ésimo número primo. Definimos la serie de distancias (*prime gaps*) como:

$$g_n = p_{n+1} - p_n.$$

Los primeros 30 términos son:

$$1,\ 2,\ 2,\ 4,\ 2,\ 4,\ 2,\ 4,\ 6,\ 2,\ 6,\ 4,\ 2,\ 4,\ 6,\ 6,\ 2,\ 6,\ 4,\ 2,\ 6,\ 4,\ 6,\ 8,\ 4,\ 2,\ 4,\ 2,\ 4,\ 14,\ \dots$$

Salvo $g_1 = 1$, todo $g_n$ es par ($g_n \in 2\mathbb{Z}^+$).

---

## 2. Escalamiento global hasta $10^9$ y récords de mérito

### 2.1 Evolución por décadas ($10^1$ – $10^9$)

| Límite $N$ | Primos $\pi(N)$ | Media $\bar{g}$ | $\ln(N)$ | $g_{\max}$ | Par récord $(p_n \to p_{n+1})$ | $g_{\max}/(\ln N)^2$ |
|---|---:|---:|---:|---:|---|---:|
| $10^1$ | $4$ | $1.667$ | $2.3026$ | $2$ | $3 \to 5$ | $0.3772$ |
| $10^2$ | $25$ | $3.958$ | $4.6052$ | $8$ | $89 \to 97$ | $0.3772$ |
| $10^3$ | $168$ | $5.958$ | $6.9078$ | $20$ | $887 \to 907$ | $0.4191$ |
| $10^4$ | $1\,229$ | $8.120$ | $9.2103$ | $36$ | $9\,551 \to 9\,587$ | $0.4244$ |
| $10^5$ | $9\,592$ | $10.425$ | $11.5129$ | $72$ | $31\,397 \to 31\,469$ | $0.5432$ |
| $10^6$ | $78\,498$ | $12.739$ | $13.8155$ | $114$ | $492\,113 \to 492\,227$ | $0.5973$ |
| $10^7$ | $664\,579$ | $15.047$ | $16.1181$ | $154$ | $4\,652\,353 \to 4\,652\,507$ | $0.5928$ |
| $10^8$ | $5\,761\,455$ | $17.357$ | $18.4207$ | $220$ | $47\,326\,693 \to 47\,326\,913$ | $0.6484$ |
| **$10^9$** | **$50\,847\,534$** | **$19.667$** | **$20.7233$** | **$282$** | **$436\,273\,009 \to 436\,273\,291$** | **$0.6566$** |

- La media empírica sigue $\bar{g}(N) \approx \ln(N) - 1$ (en $10^9$: $19.667$ frente a $\ln 10^9 - 1 = 19.723$).
- El par récord $436\,273\,009 \to 436\,273\,291$ fue verificado individualmente con `emcp` `prime_check`, y el conteo $\pi(10^9) = 50\,847\,534$ coincide con `emcp` `prime_count(10^9)`.

### 2.2 Récords de mérito $M(p_n) = g_n / \ln(p_n)$ hasta $10^9$

Se registraron **16 récords sucesivos** de mérito en $[3, 10^9]$ (entre $5\times10^8$ y $10^9$ no aparece ningún nuevo récord de mérito por encima de $14.1753$; los datos completos se guardan en [gap_records.csv](../data/gap_records.csv)):

| $p_n$ | $p_{n+1}$ | $g_n$ | Mérito $g_n / \ln(p_n)$ | Razón de Cramér $g_n / (\ln p_n)^2$ |
|---:|---:|---:|---:|---:|
| $3$ | $5$ | $2$ | $1.8205$ | $1.6571$ |
| $7$ | $11$ | $4$ | $2.0556$ | $1.0564$ |
| $113$ | $127$ | $14$ | $2.9615$ | $0.6264$ |
| $1\,129$ | $1\,151$ | $22$ | $3.1299$ | $0.4453$ |
| $1\,327$ | $1\,361$ | $34$ | $4.7283$ | $0.6576$ |
| $19\,609$ | $19\,661$ | $52$ | $5.2612$ | $0.5323$ |
| $31\,397$ | $31\,469$ | $72$ | $6.9535$ | $0.6715$ |
| $155\,921$ | $156\,007$ | $86$ | $7.1924$ | $0.6015$ |
| $360\,653$ | $360\,749$ | $96$ | $7.5025$ | $0.5863$ |
| $370\,261$ | $370\,373$ | $112$ | $8.7350$ | $0.6813$ |
| $1\,357\,201$ | $1\,357\,333$ | $132$ | $9.3478$ | $0.6620$ |
| $2\,010\,733$ | $2\,010\,881$ | $148$ | $10.1970$ | $0.7026$ |
| $17\,051\,707$ | $17\,051\,887$ | $180$ | $10.8097$ | $0.6492$ |
| $20\,831\,323$ | $20\,831\,533$ | $210$ | $12.4615$ | $0.7395$ |
| $191\,912\,783$ | $191\,913\,031$ | $248$ | $13.0030$ | $0.6818$ |
| $436\,273\,009$ | $436\,273\,291$ | $282$ | $14.1753$ | $0.7125$ |

---

## 3. Frecuencias frente a Hardy–Littlewood y *Jumping Champions*

### 3.1 Saltos consecutivos vs. parejas $(p, p+g)$ hasta $N = 10^9$

Según la primera conjetura de Hardy–Littlewood, la razón asintótica entre las parejas $(p, p+g)$ y $(p, p+2)$ viene dada por:

$$R_{\mathrm{HL}}(g) = \prod_{\substack{q \mid g \\ q > 2}} \frac{q-1}{q-2}.$$

Medido hasta $10^9$ (base: $\text{count}(g=2) = 3\,424\,506$, ver [gap_hl_pairs.csv](../data/gap_hl_pairs.csv)):

| $g$ | Saltos consec. $g_n=g$ | Razón saltos / $g_n{=}2$ | Parejas $(p, p+g)$ primas | Razón parejas / $(p, p+2)$ | Predicción $R_{\mathrm{HL}}(g)$ |
|---:|---:|---:|---:|---:|---:|
| $2$ | $3\,424\,506$ | $1.0000$ | $3\,424\,506$ | $1.0000$ | $1.0000$ |
| $4$ | $3\,424\,679$ | $1.0001$ | $3\,424\,680$ | $1.0001$ | $1.0000$ |
| $6$ | $6\,089\,791$ | $1.7783$ | $6\,849\,047$ | $2.0000$ | $2.0000$ |
| $8$ | $2\,695\,109$ | $0.7870$ | $3\,426\,124$ | $1.0005$ | $1.0000$ |
| $10$ | $3\,484\,767$ | $1.0176$ | $4\,567\,691$ | $1.3338$ | $1.3333$ |
| $12$ | $4\,468\,957$ | $1.3050$ | $6\,847\,940$ | $1.9997$ | $2.0000$ |
| $14$ | $2\,464\,565$ | $0.7197$ | $4\,108\,774$ | $1.1998$ | $1.2000$ |
| $18$ | $3\,351\,032$ | $0.9785$ | $6\,849\,306$ | $2.0001$ | $2.0000$ |
| $24$ | $2\,367\,474$ | $0.6913$ | $6\,851\,136$ | $2.0006$ | $2.0000$ |
| $30$ | $2\,177\,991$ | $0.6360$ | $9\,136\,632$ | $2.6680$ | $2.6667$ |
| $42$ | $954\,456$ | $0.2787$ | $8\,219\,545$ | $2.4002$ | $2.4000$ |
| $60$ | $371\,839$ | $0.1086$ | $9\,133\,206$ | $2.6670$ | $2.6667$ |

Las parejas $(p, p+g)$ coinciden con $R_{\mathrm{HL}}(g)$ con error máximo $< 0.0014$ en los 12 casos.

### 3.2 Evolución de los *Jumping Champions* hasta $10^9$

| Hasta $N$ | $g=2$ | $g=4$ | $g=6$ | $g=12$ | $g=30$ |
|---|---:|---:|---:|---:|---:|
| $10^2$ | **$33.33\%$** | $29.17\%$ | $29.17\%$ | $0.00\%$ | $0.00\%$ |
| $10^3$ | $20.96\%$ | $23.95\%$ | **$26.35\%$** | $4.19\%$ | $0.00\%$ |
| $10^4$ | $16.69\%$ | $16.45\%$ | **$24.35\%$** | $8.55\%$ | $0.90\%$ |
| $10^6$ | $10.41\%$ | $10.37\%$ | **$17.26\%$** | $10.20\%$ | $2.44\%$ |
| $10^8$ | $7.64\%$ | $7.64\%$ | **$13.34\%$** | $9.34\%$ | $3.87\%$ |
| $3 \times 10^8$ | $7.18\%$ | $7.18\%$ | **$12.66\%$** | $9.08\%$ | $4.08\%$ |
| **$10^9$** | **$6.73\%$** | **$6.74\%$** | **$11.98\%$** | **$8.79\%$** | **$4.28\%$** |

- $g=6$ supera permanentemente a $g=4$ en $p=269$ y a $g=2$ en $p=389$ (verificado independientemente en Zig).
- Mientras $g=2,4,6,12$ siguen cayendo, **$g=30$ continúa creciendo monótonamente** ($0\% \to 4.2834\%$), consistente con la transición asintótica $6 \to 30$ (Odlyzko–Rubinstein–Wolf).

---

## 4. Subdispersión de $t_n = g_n / \ln(p_n)$ y ley de escala con `sindy`

Medida sobre **$50\,769\,035$ saltos** en régimen estacionario $p \in [10^6, 10^9]$:

- **Media:** $1.000031$ (teórica: $1.0000$)
- **Varianza:** **$0.746937$** (teórica asintótica: $1.0000$) $\implies$ subdispersión clara que converge lentamente hacia $1$.
- **Asimetría (*skewness*):** $1.835233$ (teórica asintótica: $2.0000$).

### Distribución por intervalos frente a $\mathrm{Exp}(1)$ ([gap_norm_hist.csv](../data/gap_norm_hist.csv))

| Intervalo de $t_n$ | Empírico (%) | $\mathrm{Exp}(1)$ (%) | Desviación |
|---|---:|---:|---:|
| $[0.0, 0.5)$ | $33.97\%$ | $39.35\%$ | $-5.37\%$ |
| $[0.5, 1.0)$ | $28.70\%$ | $23.87\%$ | $+4.84\%$ |
| $[1.0, 1.5)$ | $16.43\%$ | $14.47\%$ | $+1.95\%$ |
| $[1.5, 2.0)$ | $8.98\%$ | $8.78\%$ | $+0.20\%$ |
| $[2.0, 2.5)$ | $5.43\%$ | $5.33\%$ | $+0.10\%$ |
| $[2.5, 3.0)$ | $2.94\%$ | $3.23\%$ | $-0.29\%$ |
| $[3.0, 3.5)$ | $1.62\%$ | $1.96\%$ | $-0.34\%$ |
| $[3.5, \infty)$ | $1.93\%$ | $3.02\%$ | $-1.09\%$ |

### Ley finita $\mathrm{Var}(t_n)$ por ventanas logarítmicas

Al dividir $[10^6, 10^9]$ en 13 ventanas logarítmicas ([gap_variance_scale.csv](../data/gap_variance_scale.csv)), $\mathrm{Var}(t_n)$ crece monótonamente desde **$0.6743$** ($\ln p \approx 14.62$) hasta **$0.7556$** ($\ln p \approx 20.48$). Con `emcp` `sindy`:

$$\boxed{\mathrm{Var}(t_n) \approx 0.9390 - \frac{3.7862}{\ln p} \qquad (R^2 = 0.9128,\ \mathrm{RMSE} = 0.00721)}$$

y añadiendo el término de curvatura $1/(\ln p)^2$ se alcanza **$R^2 = 0.9552$** ($\mathrm{RMSE} = 0.00517$). Esto cuantifica la velocidad logarítmica $O(1/\ln N)$ a la que la serie se acerca al régimen asintótico de Gallagher ($\mathrm{Var} \to 1$).

![Subdispersión finita y autocorrelación normalizada en Fase 6](figures/fase6_var_and_autocorr.svg)

---

## 5. Estructura secuencial, autocorrelación normalizada y entropía de Markov

### 5.1 Transiciones $\pmod 6$ y sesgo $\pmod{10}$ hasta $10^9$

**Transiciones $g_n \bmod 6 \to g_{n+1} \bmod 6$** ([gap_mod6.csv](../data/gap_mod6.csv)):
- De $0 \to$ $0$: $42.78\%$, $2$: $28.61\%$, $4$: $28.61\%$.
- De $2 \to$ $0$: $45.90\%$, **$2$: $0.00\%$**, $4$: $54.10\%$.
- De $4 \to$ $0$: $45.90\%$, $2$: $54.10\%$, **$4$: $0.00\%$**.

**Sesgo de último dígito $p_n \bmod 10 \to p_{n+1} \bmod 10$** ([gap_mod10.csv](../data/gap_mod10.csv)):

| $p_n \bmod 10 \setminus p_{n+1} \bmod 10$ | $\to 1$ | $\to 3$ | $\to 7$ | $\to 9$ |
|---|---:|---:|---:|---:|
| **$1 \to$** | **$18.32\%$** | $29.86\%$ | $30.23\%$ | $21.59\%$ |
| **$3 \to$** | $23.97\%$ | **$17.54\%$** | $28.28\%$ | $30.21\%$ |
| **$7 \to$** | $25.52\%$ | $27.09\%$ | **$17.53\%$** | $29.87\%$ |
| **$9 \to$** | $32.20\%$ | $25.52\%$ | $23.97\%$ | **$18.32\%$** |

### 5.2 Corrección clave en la autocorrelación: $g_n$ bruto vs. $t_n$ normalizado

Si se calcula la autocorrelación sobre el salto **bruto** $g_n$ en $[10^6, 10^9]$, el crecimiento de $\bar{g}(p_n) \approx \ln p_n$ introduce una deriva positiva artificial que hace cruzar el cero en el lag $9$ (`+0.000039` en lag $9$ y `+0.002250` en lag $20$).

Al eliminar esa deriva usando la serie estacionaria normalizada **$t_n = g_n / \ln p_n$** ([gap_autocorr.csv](../data/gap_autocorr.csv)):
- Todos los lags $k = 1 \dots 20$ permanecen **estrictamente negativos**: $-0.031735$ ($k=1$), $-0.015740$ ($k=2$), $-0.010806$ ($k=3$), $-0.008241$ ($k=4$), $-0.003163$ ($k=10$), $-0.001365$ ($k=20$).
- `emcp` `sindy` descubre sobre los 20 lags una ley de decaimiento $1/k$ notablemente precisa:

$$\boxed{\mathrm{Corr}(t_n, t_{n+k}) \approx -\frac{0.0328}{k} - 1.22 \times 10^{-4} \qquad (R^2 = 0.99677,\ \mathrm{RMSE} = 0.000390)}$$

### 5.3 Entropía condicional de Markov e información mutua modular

Sobre los $50.77\times10^6$ saltos de $[10^6, 10^9]$ ([gap_markov_info.csv](../data/gap_markov_info.csv)):
- **Entropía marginal del salto:** $H(g_n) = 4.5706\text{ bits}$.
- **Entropía condicional dado $g_{n-1}$:** $H(g_n \mid g_{n-1}) = 4.2551\text{ bits}$.
- **Información mutua de primer orden:** $I(g_n; g_{n-1}) = \mathbf{0.3155\text{ bits}}$ ($6.9\,\%$ de $H(g_n)$, dominado por la restricción $\bmod 6$).
- **Información mutua en residuos primoriales $I(p_n \bmod M;\; p_{n+1} \bmod M)$:** $0.0087$ bits ($M=6$), $0.1449$ bits ($M=30$) y $2.1491$ bits ($M=210$, debido a que $\bar{g} \approx 20 \ll 210$).

### 5.4 Análisis espectral en el nivel microscópico (`emcp` `dmd`) y rachas

- **`emcp` `dmd`** sobre la matriz de Hankel $20\times4981$ de $t_n$ devuelve frecuencia dominante $\approx 1.43\times 10^{-20}$ rad y tasa de crecimiento $-0.0016$: en la escala de saltos individuales $t_n$, la secuencia no exhibe modos oscilatorios coherentes (las frecuencias de los ceros de $\zeta(s)$ emergen solo al promediar conteos $\pi(x) - R(x)$ en ventanas macroscópicas de $\ln x$, como se demostró en las Fases 2 y 3).
- **CPAP récord hasta $10^9$:** 5 saltos consecutivos de $30$ ($6$ primos equidistantes) en $121\,174\,811 + 30k$ ($k=0\dots5$).
- **Conjetura de Gilbreath:** verificada para los primeros $2\,000$ primos en [verify_gaps.zig](../src/zig/verify_gaps.zig) (primera columna siempre $1$).

---

## 6. Reproducibilidad y verificación

```bash
# 1. Análisis completo en C hasta 10^9 (o pasar 200000 para prueba rápida)
gcc -O3 -Wall -Wextra -Werror src/c/prime_gaps.c -lm -o build/prime_gaps
./build/prime_gaps 1000000000 data

# 2. Verificación independiente en Zig (o vía emcp run_code)
zig run src/zig/verify_gaps.zig

# 3. Tests de regresión de la Fase 6
gcc -O3 -Wall -Wextra -Werror tests/test_gaps.c -lm -o build/test_gaps
./build/test_gaps
```

