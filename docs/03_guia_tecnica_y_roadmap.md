# Guía técnica, convenciones y hoja de ruta

Documento de referencia con las definiciones matemáticas, convenciones de signos, trampas conocidas y estado de la hoja de ruta.

---

## 1. Definiciones matemáticas

- **$\pi(x)$:** Número de primos $p \le x$.
- **$\mu(n)$ — Función de Möbius:** $0$ si $p^2 \mid n$; $(-1)^{\omega(n)}$ si $n$ es producto de $\omega(n)$ primos distintos.
- **$\operatorname{li}(x)$ y $\operatorname{Li}(x)$:**
  $$\operatorname{li}(x) = \gamma_E + \ln\ln x + \sum_{k \ge 1} \frac{(\ln x)^k}{k \cdot k!}, \qquad \operatorname{Li}(x) = \operatorname{li}(x) - \operatorname{li}(2).$$
- **$R(x)$ — Función de Riemann:**
  $$R(x) = \sum_{n \ge 1} \frac{\mu(n)}{n} \operatorname{li}(x^{1/n}).$$
- **Fórmula explícita (a primer orden):**
  $$\pi(x) \approx R(x) - \frac{\sqrt{x}}{\ln x} \sum_{j=1}^{N} \frac{\cos(\gamma_j \ln x) + 2\gamma_j \sin(\gamma_j \ln x)}{\gamma_j^2 + \tfrac{1}{4}}.$$
- **Error normalizado:**
  $$e_{\text{norm}}(x) = \bigl(\pi(x) - \hat\pi(x)\bigr)\frac{\ln x}{\sqrt{x}}.$$
- **Ley de truncación:**
  $$\text{RMSE}(T) \sim \frac{\sqrt{x}}{\ln x} \sqrt{\sum_{\gamma > T} \frac{4}{\gamma^2}} \sim \sqrt{\frac{\ln T}{T}}.$$

---

## 2. Convenciones y trampas conocidas

### Convenciones críticas
- **Signo de la corrección:** La suma teórica explícita se **resta** de $R(x)$. Los coeficientes empíricos ajustados sobre $e_{\text{norm}}$ son negativos ($\approx -2/\gamma_j$).
- **Frecuencias:** Están en **radianes por unidad de $t = \ln x$**, no en Hz.
- **Amplitud teórica:** Es $\frac{2\gamma}{\gamma^2 + 1/4}$ (no $2\gamma/|\rho|^2$ sin el factor $2$).

### Trampas resueltas

| Síntoma | Causa | Solución |
|---|---|---|
| `pinv` devuelve `InvalidCharacter` | El CSV tiene cabecera | Guardar matrices para `svd`/`pinv`/`dmd` sin cabecera |
| `SINDy` falla o ignora el objetivo | $> 64$ columnas de predictores | Máximo 32 ceros (64 columnas) + objetivo en la última columna |
| Condición $\kappa \sim 6.6 \times 10^4$ | Ceros duplicados | Deduplicar con tolerancia mínima entre raíces consecutivas |
| Sesgo de $\sim 0.2$–$0.4$ en FFT | Ventana y longitud finita | Refinar con bisección/Riemann–Siegel o *variable projection* |
| Singularidad $0/0$ en $C_0(p)$ | $p = 0.25$ o $p = 0.75$ en $\cos(2\pi p)$ | Evaluar promedio simétrico $p \pm 10^{-5}$ cerca del polo |

---

## 3. Hoja de ruta

### Completado
- [x] Criba exacta hasta $10^8$ y dataset canónico de 2 000 puntos ([riemann_points.csv](../data/riemann_points.csv)).
- [x] Descubrimiento espectral (`FFT`, `DMD`, `SINDy`) y verificación `svd`/`pinv`.
- [x] **P0.1:** Extensión a $T = 10\,000$ (**10 142 ceros** en [zeros_10000.txt](../data/zeros_10000.txt)), bajando el RMSE de $7.82$ a **$3.01$**.
- [x] **P0.2:** Validación exacta en $10^9$ y $10^{10}$ con `emcp` `prime_count` (error relativo $2.52 \times 10^{-8}$ en $10^{10}$).
- [x] **P1.1:** Ceros de alta precisión ($2.78 \times 10^{-11}$) con Euler–Maclaurin + Riemann–Siegel $C_0 + C_1$.
- [x] **P1.2:** Cuantificación de la ley de truncación $\sqrt{\ln T / T}$ con `sindy` ($R^2 = 0.9980$).
- [x] **P1.3:** Evaluación de términos de 2.º orden y Möbius $n=2$ (RMSE $3.079 \rightarrow 3.005$).
- [x] **P2.3:** Validación fuera de muestra en $[2.5\times10^8, 7.5\times10^9]$ con error relativo $< 10^{-6}$.

### Próximas líneas opcionales
- [ ] **P2.1:** Estudiar la distribución estadística del residuo normalizado ($\sigma = 0.0206$) frente a un modelo de fases aleatorias.
- [ ] **P2.2:** Invertir la fórmula explícita para estimar el $n$-ésimo primo $p_n$.
- [ ] **P3.2:** Generar gráficas interactivas de convergencia y espectro.
