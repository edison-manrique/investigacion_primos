# Fórmula Explícita de los Números Primos y Análisis Espectral de sus Errores

Investigación computacional y analítica sobre la función contadora de primos $\pi(x)$, desde la regresión simbólica hasta la fórmula explícita de Riemann con **10 142 ceros no triviales de $\zeta(s)$** y validación exacta hasta **$x = 10^{10}$**.

> **Hallazgo central:** La «serie de errores» de $\pi(x) - R(x)$ **no es ruido aleatorio**; es exactamente la superposición de ondas armónicas gobernadas por los ceros no triviales de la función zeta de Riemann en la variable logarítmica $t = \ln x$.

---

## Resultados principales

### Evolución del error en $[10^4, 10^8]$ (2 000 puntos equiespaciados en $\ln x$)

| Modelo | Ceros ($\gamma_j$) | RMSE | Error máx | MAE |
|---|---:|---:|---:|---:|
| $x / \ln x$ (asintótico básico) | 0 | 82 794.45 | 332 773.98 | 41 299.77 |
| $\operatorname{Li}(x)$ | 0 | 241.55 | 865.74 | 169.63 |
| $R(x)$ (función de Riemann) | 0 | 40.26 | 238.32 | 22.97 |
| $R(x)$ + fórmula explícita (Fase 2) | 32 | 19.48 | 158.67 | 11.04 |
| $R(x)$ + fórmula explícita (Fase 2) | 649 | 7.82 | 52.59 | 4.48 |
| **$R(x)$ + fórmula explícita (Fase 3, 1.º orden)** | **10 142** | **3.08** | **22.09** | **1.79** |
| **$R(x)$ + fórmula explícita (Fase 3, + 2.º orden y $n=2$)** | **10 142** | **3.01** | **21.17** | — |

### Precisión en potencias de 10 hasta $10^{10}$

El conteo exacto $\pi(x)$ para $10^8$, $10^9$ y $10^{10}$ se verificó mediante la criba segmentada paralela Wheel-30 (`prime_count` de `emcp`).

| $x$ | $\pi(x)$ exacto | Error $\operatorname{Li}(x)$ | Error $R(x)$ | Error $R + 10\,142$ ceros | Error relativo |
|---:|---:|---:|---:|---:|---:|
| $10^3$ | 168 | −8.56 | −0.30 | **−0.09** | $5.08 \times 10^{-4}$ |
| $10^6$ | 78 498 | −128.50 | −29.36 | **+0.96** | $1.22 \times 10^{-5}$ |
| $10^8$ | 5 761 455 | −753.33 | −96.84 | **−9.50** | $1.65 \times 10^{-6}$ |
| $10^9$ | 50 847 534 | −1 699.91 | +78.60 | **+15.81** | $3.11 \times 10^{-7}$ |
| **$10^{10}$** | **455 052 511** | **−3 102.54** | **+1 827.71** | **−11.46** | **$2.52 \times 10^{-8}$** |

> En $10^{10}$ (más de **455 millones de primos**), la fórmula explícita con 10 142 ceros sin ningún parámetro ajustado se desvía en apenas **11.5 primos**.

---

## Cómo evolucionó la investigación

1. **Fase 1 — Regresión simbólica (`SINDy`):**
   Se descubrió que $\pi(x) \approx 0.9875\,\frac{x}{\ln x} + 1.3458\,\frac{x}{(\ln x)^2} - 4.0662$ ($R^2 = 0.99999935$), capturando la expansión asintótica pero dejando un error sistemático creciente.
2. **Fase 2 — Función de Riemann $R(x)$ y descubrimiento espectral (`FFT`, `DMD`, `SINDy`, `SVD`, `pinv`):**
   Al restar $R(x)$ y normalizar el error como $e_{\text{norm}}(x) = (\pi(x) - R(x))\frac{\ln x}{\sqrt{x}}$, emergió una señal oscilatoria pura cuyas frecuencias coinciden exactamente con los ceros $\gamma_j$ de $\zeta(\tfrac12 + i\gamma)$ y amplitudes teóricas $-2/\gamma_j$. Con 649 ceros ($T \le 1000$) el RMSE bajó de $40.26$ a $7.82$.
3. **Fase 3 — Escalamiento en C + `emcp` hasta $T = 10\,000$ y $x = 10^{10}$:**
   Se migró el cálculo numérico a **C** (ejecutado en disco RAM mediante `emcp` `run_code`), combinando **Euler–Maclaurin** ($t < 100$) y **Riemann–Siegel** $C_0 + C_1$ ($t \ge 100$) para generar **10 142 ceros** con precisión de $2.78 \times 10^{-11}$. Se incorporaron términos de 2.º orden, se validó hasta $10^{10}$ y fuera de muestra, y se verificó con `sindy`, `dmd` y `koopman` que el 99.7 % de la estructura de baja frecuencia quedó eliminada.

---

## Estructura del repositorio

```text
investigacion_primos/
├── README.md                              # Este resumen ejecutivo
├── docs/
│   ├── 01_fase1_y_2_fundamentos.md        # Fases 1 y 2: regresión simbólica, R(x), FFT/DMD/SINDy y 649 ceros
│   ├── 02_fase3_c_emcp_10000_ceros.md     # Fase 3: C en disco RAM, 10 142 ceros, validación 10^10 y ML
│   └── 03_guia_tecnica_y_roadmap.md       # Definiciones matemáticas, convenciones, trampas y roadmap
├── src/
│   ├── c/
│   │   ├── zeros_rs.c                     # Generador de 10 142 ceros (Euler–Maclaurin + Riemann–Siegel)
│   │   ├── eval_explicit.c                # Evaluación de convergencia, 2.º orden y potencias hasta 10^10
│   │   └── build_ml_inputs.c              # Generador de matrices CSV para SINDy, DMD y Koopman
│   └── python/                            # Scripts originales de las Fases 1 y 2 (referencia histórica)
└── data/
    ├── riemann_points.csv                 # Dataset canónico: 2 000 puntos en [10^4, 10^8]
    ├── riemann_powers.csv                 # Tabla en potencias 10^3 - 10^8
    ├── final_table.csv                    # Comparativa de las Fases 1 y 2
    ├── zeros_rs.txt                       # Primeros 138 ceros (T <= 300)
    ├── zeros_10000.txt                    # 10 142 ceros hasta T = 10 000 (precisión 10^-11)
    ├── residuals_10142.csv                # Residuos finales con 10 142 ceros (2 000 puntos)
    ├── truncation_law.csv                 # Curva de convergencia RMSE(T, N)
    ├── model32.json                       # Modelo SINDy de 32 ceros
    └── model138.json                      # Coeficientes de 138 ceros
```

---

## Documentación detallada

- [Fase 1 y Fase 2: Regresión simbólica, $R(x)$ y descubrimiento espectral](docs/01_fase1_y_2_fundamentos.md)
- [Fase 3: Implementación en C + `emcp`, 10 142 ceros y validación hasta $10^{10}$](docs/02_fase3_c_emcp_10000_ceros.md)
- [Guía técnica, convenciones, trampas conocidas y hoja de ruta](docs/03_guia_tecnica_y_roadmap.md)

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
```

Los scripts históricos de Python de las Fases 1 y 2 están disponibles en [src/python/](src/python/).
