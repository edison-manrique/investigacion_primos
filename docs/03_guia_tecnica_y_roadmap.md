# Guía técnica, convenciones y hoja de ruta

Documento de referencia con las definiciones matemáticas, convenciones de signos, trampas conocidas y estado de la hoja de ruta.

---

## 1. Definiciones matemáticas

- **$\pi(x)$:** Número de primos $p \le x$.
- **$\mu(n)$ — Función de Möbius:** $0$ si $p^2 \mid n$; $(-1)^{\omega(n)}$ si $n$ es producto de $\omega(n)$ primos distintos.
- **$\mathrm{li}(x)$ y $\mathrm{Li}(x)$:**
  $$\mathrm{li}(x) = \gamma_E + \ln\ln x + \sum_{k \ge 1} \frac{(\ln x)^k}{k \cdot k!}, \qquad \mathrm{Li}(x) = \mathrm{li}(x) - \mathrm{li}(2).$$
- **$R(x)$ — Función de Riemann:**
  $$R(x) = \sum_{n \ge 1} \frac{\mu(n)}{n} \mathrm{li}(x^{1/n}).$$
- **Fórmula explícita (a primer orden):**
  $$\pi(x) \approx R(x) - \frac{\sqrt{x}}{\ln x} \sum_{j=1}^{N} \frac{\cos(\gamma_j \ln x) + 2\gamma_j \sin(\gamma_j \ln x)}{\gamma_j^2 + \tfrac{1}{4}}.$$
- **Error normalizado:**
  $$e_{\text{norm}}(x) = \bigl(\pi(x) - \hat\pi(x)\bigr)\frac{\ln x}{\sqrt{x}}.$$
- **Ley de truncación:**
  $$\text{RMSE}(T) \sim \frac{\sqrt{x}}{\ln x} \sqrt{\sum_{\gamma > T} \frac{4}{\gamma^2}} \sim \sqrt{\frac{\ln T}{T}}.$$

### Definiciones de la Fase 4 (adyacentes $p\pm1$)

- **Muros:** para un candidato $n$, los enteros $n-1$ y $n+1$.
- **$\Omega(m)$:** número total de factores primos de $m$ contados con multiplicidad; $\omega(m)$ los cuenta sin multiplicidad; $P_{\max}(m)$ es su mayor factor primo.
- **$v_q(m)$:** exponente de $q$ en la factorización de $m$; en particular $v_2$ y $v_3$.
- **Ley $2$-ádica:** para todo primo $p>3$,
  $$\Pr\bigl(\max(v_2(p-1),v_2(p+1))=k\bigr)=2^{-(k-1)},\qquad k\ge 2.$$
- **Ley del $24$:** $24\mid(p-1)(p+1)=p^2-1$ para todo primo $p>3$; también vale para todo $n\equiv\pm1\pmod 6$, sea primo o compuesto.
- **Score de vacío:** con $Q=\{5,7,11,13,17,19,23,29,31,37,41,43,47\}$,
  $$s(n)=\#\{q\in Q:\ q\mid n-1\ \text{o}\ q\mid n+1\}.$$
- **Log-verosimilitud de los muros (LLR):** con
  $$\ell_q(n)=
  \begin{cases}
  \log\dfrac{q}{q-1}, & q\mid n-1\ \text{o}\ q\mid n+1,\\[4pt]
  \log\dfrac{q(q-3)}{(q-1)(q-2)}, & \text{en otro caso},
  \end{cases}
  \qquad
  \mathrm{LLR}(n)=\sum_{q\in Q}\ell_q(n).$$
- **Candidatos admisibles:** solo $n\equiv\pm1\pmod 6$ pueden ser primos $>3$; todas las densidades de la Fase 4 se calculan sobre esa población, no sobre todos los enteros.

### Definiciones de la Fase 5 (techo de información)

- **$Q_{\max}$:** mayor primo incluido en la criba de los muros. La Fase 5 usa $Q_{\max}\in\{5,13,\dots,2903\}$.
- **AUC:** probabilidad de que un primo aleatorio reciba un score mayor que un compuesto aleatorio, más la mitad del peso de los empates. $0.5$ es azar; $1$ es separación perfecta.
- **Criba directa de referencia:** $D_Q(n)=1$ si ningún primo $q\le Q$ divide a $n$; $0$ en caso contrario. Para primos siempre vale $1$; para compuestos con menor factor $\le Q$ vale $0$. No es accesible desde los muros: sirve para medir la pérdida de información.
- **Separación por primo:** para $n>q$,
  $$\Pr(I_q=1\mid n\text{ primo})=\frac{2}{q-1},\qquad
  \Pr(I_q=1\mid n\text{ compuesto})\approx\frac{2}{q},$$
  luego $\Delta_q\approx2/q(q-1)\approx2/q^2$.
- **KL por primo:** ganancia esperada de evidencia del LLR,
  $$\mathrm{KL}_q=\sum_{x\in\{0,1\}}\Pr(x\mid\text{primo})\log_2\frac{\Pr(x\mid\text{primo})}{\Pr(x\mid\text{compuesto})}.$$
  Para $q$ grande se comporta como $2/q^3$, de modo que la suma converge.
- **Información mutua:** $I(\mathrm{LLR};Y)$ en bits, con $Y$ la etiqueta primo/compuesto. Mide la dependencia simétrica; es distinta de la KL, que pondera la distribución de los primos.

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

### Trampas específicas de la Fase 4

- **La ley del $24$ no es un test de primalidad.** $24\mid n^2-1$ se cumple para *todo* $n\equiv\pm1\pmod 6$, incluidos los compuestos. Es una consecuencia necesaria de la criba por $2$ y $3$, no una firma suficiente.
- **La ley $2$-ádica es sobre el máximo.** Se cumple $\max(v_2(p-1),v_2(p+1))=k$ con probabilidad $2^{-(k-1)}$; no se debe aplicar por separado a $v_2(p-1)$ y $v_2(p+1)$, porque están acoplados ($\{1,k\}$).
- **Los gemelos comparten un solo muro.** Para $p,p+2$, el punto medio $p+1$ es a la vez $(p+1)$ y $(p+2)-1$. Contar dos veces el mismo $m$ infla $\Omega$ y altera $\log P_{\max}$; hay que tratarlo explícitamente.
- **Los adyacentes no deciden la primalidad.** La AUC de un clasificador basado solo en $n-1$ y $n+1$ es $\approx0.584$. Un AUC alto en train no implica capacidad de clasificación: hay que comparar con el control de etiquetas barajadas ($\approx0.495$) y reportar la tasa base.
- **La señal está en la criba, no en la suavidad.** Añadir $\Omega$, $\omega$ o $\log P_{\max}$ a los 13 indicadores de primos pequeños no mejora el AUC; la factorización sirve para *certificar*, no para *predecir*.
- **Matrices pesadas fuera de Git.** `neighbor_band.csv`, `neighbor_sindy.csv`, `neighbor_svd.csv`, `neighbor_gap_sindy.csv`, `neighbor_omega_hankel.csv` y `neighbor_omega_koopman.csv` son regenerables con `neighbors.c` y están en `.gitignore`. No editarlas a mano ni asumir que están en el clon.
- **El validador Zig fija $N$ en el código.** `verify_neighbors.zig` usa `N = 1_000_000` y escribe por `std.debug.print`; para otro $N$ hay que editar la constante y recompilar. No depende del CSV generado por C.

### Trampas específicas de la Fase 5

- **AUC saturado no significa señal grande.** El AUC de los muros se estanca en $\approx0.584$; la información mutua real es solo $\approx0.010$ bits. No confundir un AUC moderado con capacidad de clasificación.
- **KL y MI no son lo mismo.** La KL total ($\approx0.064$ bits) mide evidencia media del LLR a favor de un primo; la MI ($\approx0.010$ bits) mide dependencia simétrica. Ambas son pequeñas, pero no se deben sumar ni comparar directamente.
- **La criba directa es una referencia, no una feature de los muros.** $D_Q(n)$ mira $q\mid n$; los muros solo miran $q\mid n\pm1$. La diferencia de AUC ($0.584$ vs $0.9998$) es la pérdida de información, no una mejora que se pueda obtener desde $p\pm1$.
- **Más allá de $q=47$ no hay ganancia medible.** El salto de $Q_{\max}=47$ a $2903$ es $0.00015$ en AUC, por debajo del error típico ($\approx0.0004$). No interpretar fluctuaciones de la cuarta cifra como señal.
- **El techo depende de la población.** Los valores de AUC cambian ligeramente entre la población completa ($0.5840$) y las bandas ($0.5842$); la conclusión de saturación es la misma. Reportar siempre $N$, la banda y la tasa base.
- **Las bandas pesadas están fuera de Git.** `wall_ceiling_band_a.csv`, `_b.csv` y `_c.csv` son regenerables con `wall_ceiling.c` y están en `.gitignore`; los agregados pequeños sí se conservan.
- **La ley SINDy es empírica.** $\mathrm{AUC}(Q)\approx0.5841-0.5962/Q^2-\cdots$ describe esta población y este $N$; no es una ley universal de los primos.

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
- [x] **P4.0 — Fase 4 (adyacentes):** análisis de $p-1$ y $p+1$ con C, Zig y TypeScript; leyes $2$-ádica y $3$-ádica verificadas hasta $10^7$; score de vacío y LLR; ML con AUC $0.584$; resultado negativo para gaps; certificados Lucas/Pocklington/BLS ([Fase 4](04_fase4_adyacentes_vacio.md)).
- [x] **P4.1 — Score adaptativo:** barrido de $Q_{\max}$ hasta $2903$, AUC marginal por primo y ley de saturación $\mathrm{AUC}(Q)\approx0.5841-0.5962/Q^2-\cdots$ ([Fase 5](05_fase5_techo_informacion.md)).
- [x] **P5.0 — Fase 5 (techo de información):** 3 332 365 candidatos hasta $10^7$; AUC saturado en $0.584$; MI $0.010$ bits; KL total $0.064$ bits; $q=5$ aporta el $72\,\%$; criba directa de referencia con AUC $0.9998$.
- [x] **P6.0 — Fase 6 (serie de gaps hasta $10^9$):** criba bit-packed de $50\,847\,534$ primos en C + Zig; subdispersión $O(1/\ln p)$ con `sindy`; autocorrelación normalizada $-0.0328/k$ ($R^2 = 0.9968$); entropía condicional de Markov $I(g_n; g_{n-1}) = 0.3155$ bits ([Fase 6](06_fase6_gaps_primos.md)).

### Próximas líneas opcionales
- [ ] **P2.1:** Estudiar la distribución estadística del residuo normalizado ($\sigma = 0.0206$) frente a un modelo de fases aleatorias.
- [ ] **P2.2:** Invertir la fórmula explícita para estimar el $n$-ésimo primo $p_n$.
- [ ] **P3.2:** Generar gráficas interactivas de convergencia y espectro.
- [ ] **P4.2:** Combinar el score local de los muros con la corrección explícita de Riemann para modelar $\pi(x)$ en ventanas cortas.
- [ ] **P4.3:** Cuantificar la desviación de independencia $2/3$ para primos reales (no enteros aleatorios) y su efecto en el LLR.
- [ ] **P4.4:** Explorar features de muros *combinados* con tuplas admisibles para intentar predecir gaps (el resultado actual es negativo).
- [ ] **P4.5:** Repetir el análisis en $\mathbb{Z}[i]$ (primos gaussianos) o en progresiones aritméticas.
- [ ] **P5.1:** Escalar el techo de información a $N=10^8$ y $10^9$.
- [ ] **P5.2:** Usar exponentes $v_q(n\pm1)$, no solo indicadores binarios, para ver si matizan el techo.
- [ ] **P5.3:** Medir el mejor compromiso coste/beneficio de $Q_{\max}$ ($q\le13$ o $q\le23$).
- [ ] **P5.4:** Combinar el LLR local con la corrección explícita de Riemann en ventanas cortas.
- [ ] **P5.5:** Repetir el análisis en otros anillos o progresiones aritméticas.

