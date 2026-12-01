# Fases 1 y 2: Regresión simbólica, $R(x)$ y descubrimiento espectral

> Documento consolidado de las Fases 1 y 2 de la investigación. Para la extensión en C con 10 142 ceros hasta $10^{10}$, ver [02_fase3_c_emcp_10000_ceros.md](02_fase3_c_emcp_10000_ceros.md).

---

## 1. Resumen ejecutivo

La investigación comenzó buscando una fórmula precisa para la función contadora de primos $\pi(x)$ y terminó demostrando que su residuo tiene estructura determinista exacta:

1. **Fase 1 — Regresión simbólica (`SINDy`):** Con 202 puntos entre $10^3$ y $10^6$, `SINDy` seleccionó 3 términos de un diccionario de 36 funciones:
   $$\pi(x) \approx 0.9875\,\frac{x}{\ln x} + 1.3458\,\frac{x}{(\ln x)^2} - 4.0662,$$
   con $R^2 = 0.99999935$ y RMSE $= 5.92$. Sin embargo, al extrapolar fuera del rango finito, los coeficientes sesgados producen un error sistemático creciente.
2. **Fase 2 — Fórmula explícita de Riemann:** Al sustituir el ajuste empírico por la función de Riemann
   $$R(x) = \sum_{n \ge 1} \frac{\mu(n)}{n} \operatorname{li}(x^{1/n}),$$
   el RMSE en $[10^4, 10^8]$ cae de **241.55** ($\operatorname{Li}$) a **40.26**. Al añadir la corrección explícita de los ceros no triviales de $\zeta(s)$:
   $$\pi(x) \approx R(x) - \frac{\sqrt{x}}{\ln x} \sum_{j=1}^{N} \frac{\cos(\gamma_j \ln x) + 2\gamma_j \sin(\gamma_j \ln x)}{\gamma_j^2 + \tfrac{1}{4}},$$
   el RMSE desciende a **19.48** con 32 ceros, **17.03** con 64, **13.67** con 138 y **7.82** con 649 ceros, sin ningún parámetro ajustado.

---

## 2. Fase 1: Datos iniciales y lección principal

- **Muestreo:** 202 puntos entre $10^3$ y $10^6$ con $\pi(x)$ y $\ln x$.
- **Contraste con el Teorema de los Números Primos:** Al ajustar $\frac{\pi(x)}{x/\ln x}$ contra $\frac{1}{\ln x}$ para $x \ge 10^5$, `SINDy` obtuvo:
  $$\frac{\pi(x)}{x/\ln x} \approx 0.9924 + \frac{1.2818}{\ln x},$$
  cuyo intercepto converge a **1**.
- **Lección:** Un modelo con $R^2 \approx 0.999999$ puede ocultar un error sistemático grande en términos absolutos; para mejorar es necesario cambiar al modelo analítico correcto.

---

## 3. Fase 2: Dataset canónico hasta $10^8$ y $R(x)$

Se generó una criba exacta hasta $10^8$ (**5 761 455 primos**) y se construyó el dataset canónico [riemann_points.csv](../data/riemann_points.csv) con 2 000 puntos equiespaciados en $t = \ln x \in [\ln 10^4, \ln 10^8]$.

| $x$ | $\pi(x)$ | $\operatorname{Li}(x)$ | Error $\operatorname{Li}$ | $R(x)$ | Error $R$ |
|---:|---:|---:|---:|---:|---:|
| $10^3$ | 168 | 176.564 | −8.564 | 168.439 | −0.439 |
| $10^4$ | 1 229 | 1 245.092 | −16.092 | 1 226.916 | +2.084 |
| $10^5$ | 9 592 | 9 628.764 | −36.764 | 9 587.438 | +4.562 |
| $10^6$ | 78 498 | 78 626.504 | −128.504 | 78 527.347 | −29.347 |
| $10^7$ | 664 579 | 664 917.360 | −338.360 | 664 667.444 | −88.444 |
| $10^8$ | 5 761 455 | 5 762 208.330 | −753.330 | 5 761 551.906 | −96.906 |

$R(x)$ absorbe la tendencia suave de $\operatorname{Li}(x)$; el residuo restante es puramente oscilatorio.

---

## 4. Descubrimiento espectral de la serie de errores

### Normalización clave

Para revelar las oscilaciones (cuya amplitud natural crece como $\sqrt{x}/\ln x$), se define el error normalizado:

$$e_{\text{norm}}(x) = \bigl(\pi(x) - R(x)\bigr)\frac{\ln x}{\sqrt{x}}.$$

### Detección de frecuencias (`FFT`, `DMD`, `SINDy`)

1. **FFT:** El periodograma de $e_{\text{norm}}(t)$ mostró picos inmediatos en $14.375$, $21.220$ y $25.327$ rad/unidad de $t$, correspondientes a $\gamma_1 = 14.1347$, $\gamma_2 = 21.0220$ y $\gamma_3 = 25.0109$.
2. **DMD (`mcp-ml`):** Aplicando filtro pasa-banda y matrices de Hankel, DMD recuperó $\gamma_1 \approx 14.3295$, $\gamma_2 \approx 21.1898$, $\gamma_3 \approx 25.2263$ y $\gamma_4 \approx 30.4481$.
3. **SINDy (`mcp-ml`):** Con una base de $\cos(\gamma_j t)$ y $\sin(\gamma_j t)$ para 20 ceros, `SINDy` seleccionó **exactamente los 20 senos y ningún coseno**, con coeficientes $\approx -2/\gamma_j$ (verificando la ley teórica de amplitud: $\text{amp}\cdot\gamma/2 = 1.0195 \pm 0.1469$).
4. **Verificación algebraica (`svd` y `pinv` de `mcp-ml`):** Para $N = 64$ ceros, la matriz de diseño tiene rango completo con número de condición $\kappa = 1.61$, y la diferencia máxima entre `pinv` y NumPy fue de $2.33 \times 10^{-13}$.

### Desglose de energía del error ($N = 138$)

| Fracción de varianza explicada | Ceros necesarios |
|---|---:|
| 50 % | 5 |
| 80 % | 25 |
| 90 % | 51 |
| 99 % | 124 |

---

## 5. Convergencia lograda en la Fase 2

| Método | RMSE | Error máx | MAE |
|---|---:|---:|---:|
| $x/\ln x$ | 82 794.45 | 332 773.98 | 41 299.77 |
| $\operatorname{Li}(x)$ | 241.55 | 865.74 | 169.63 |
| $R(x)$ | 40.26 | 238.32 | 22.97 |
| $R + 32$ ceros | 19.48 | 158.67 | 11.04 |
| $R + 64$ ceros | 17.03 | 128.29 | 9.49 |
| $R + 138$ ceros | 13.67 | 97.77 | 7.49 |
| $R + 300$ ceros | 10.81 | 76.93 | 5.94 |
| $R + 649$ ceros | 7.82 | 52.04 | 4.48 |

Los scripts originales de esta fase se conservan en [../src/python/](../src/python/) y los datos en [../data/](../data/).
