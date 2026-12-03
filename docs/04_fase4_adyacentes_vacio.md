# Fase 4: El primo como vacío entre sus adyacentes $p-1$ y $p+1$

> **Hipótesis de trabajo:** dejar de mirar el primo $p$ como objeto aislado y estudiar sus dos vecinos inmediatos, $p-1$ y $p+1$. ¿Son un simple «vacío» alrededor del primo o contienen estructura que permita entenderlo?

La respuesta corta es que **sí contienen estructura**, en tres niveles distintos:

1. **Literal:** para todo primo $p>3$, los dos vecinos $p-1$ y $p+1$ son compuestos. El primo es un punto aislado entre dos muros compuestos.
2. **Estadístico:** la divisibilidad de esos muros por primos pequeños es una señal real —aunque débil— sobre la primalidad de $p$. La densidad de primos entre candidatos $n\equiv\pm1\pmod 6$ sube de $14.6\,\%$ a $33.1\,\%$ según cuántos primos pequeños absorben los muros.
3. **Algorítmico:** la factorización completa de $p-1$ (Lucas/Pocklington) o de $p+1$ (Brillhart–Lehmer–Selfridge) **certifica** que $p$ es primo. Los adyacentes no son decoración: son el certificado.

Pero también hay un límite claro: **los adyacentes no son un test de primalidad**. Un clasificador entrenado solo con features de $n-1$ y $n+1$ alcanza AUC $\approx 0.584$ (frente a $0.5$ del azar), insuficiente para decidir primalidad. Los muros codifican la criba local, no la dinámica global de los gaps.

---

## 1. Los muros: dos compuestos consecutivos

Sea $p>3$ primo. Entonces $p$ es impar, de modo que $p-1$ y $p+1$ son dos números pares consecutivos:

$$
p-1=2a,\qquad p+1=2(a+1)=2a+2.
$$

Ambos son mayores que $2$ y pares, luego **compuestos**. Además:

$$
\gcd(p-1,p+1)=\gcd(p-1,2)=2.
$$

Uno de los dos es congruente con $2\pmod 4$ (es decir, $v_2=1$) y el otro es divisible por $4$ ($v_2\ge 2$). Como $p>3$, $p\equiv\pm1\pmod 3$, así que exactamente uno de $p-1,p+1$ es divisible por $3$.

De ahí la ley clásica:

$$
24\mid (p-1)(p+1)=p^2-1\qquad(p>3).
$$

**Cuidado:** esta ley del $24$ **no distingue primos**. Vale para *todo* entero $n\equiv\pm1\pmod 6$, sea primo o compuesto. Es una consecuencia necesaria de la criba por $2$ y $3$, no una firma suficiente de primalidad. La estructura que sí distingue aparece con los primos $q\ge 5$.

### 1.1 Ley $2$-ádica exacta

Escribamos $v_2(m)$ para el exponente de $2$ en $m$. Para $p>3$:

$$
\{v_2(p-1),v_2(p+1)\}=\{1,k\},\qquad k\ge 2.
$$

La distribución de $k$ es geométrica:

$$
\boxed{\Pr\bigl(\max(v_2(p-1),v_2(p+1))=k\bigr)=2^{-(k-1)},\qquad k\ge 2.}
$$

*Demostración.* Sea $b$ el número par entre $a$ y $a+1$; el muro correspondiente es $2b$. Para $b$ par, $\Pr(v_2(b)=j)=2^{-j}$ ($j\ge1$), luego $\Pr(v_2(2b)=1+j)=2^{-j}$. El otro muro tiene $v_2=1$. Por simetría de las dos orientaciones se obtiene la ley. $\square$

### 1.2 Ley $3$-ádica y independencia

Para $p>3$, el lado divisible por $3$ es $p-1$ o $p+1$ con probabilidad $1/2$ cada uno. Por el teorema chino del resto, la firma $2$-ádica y la $3$-ádica son independientes. La tabla empírica lo confirma: para cada par de exponentes $v_2$, las dos filas con $3\mid p-1$ y $3\mid p+1$ tienen prácticamente el mismo conteo.

### 1.3 Verificación exacta a $N=10^7$

Con `src/c/neighbors.c`, para los **664 577** primos $p\in[5,10^7-1]$:

| Propiedad | Conteo | Frecuencia |
|---|---:|---:|
| $p-1$ y $p+1$ compuestos | 664 577 | 100 % |
| $24\mid(p-1)(p+1)$ | 664 577 | 100 % |
| Exactamente un muro divisible por $3$ | 664 577 | 100 % |
| Exactamente un muro divisible por $4$ | 664 577 | 100 % |
| $\gcd(p-1,p+1)=2$ | 664 577 | 100 % |

La ley $2$-ádica medida:

| $\max(v_2)$ | Conteo | Frecuencia observada | Teoría $2^{-(k-1)}$ |
|---:|---:|---:|---:|
| 2 | 332 364 | 50.011 % | 50.000 % |
| 3 | 166 126 | 24.997 % | 25.000 % |
| 4 | 83 094 | 12.503 % | 12.500 % |
| 5 | 41 524 | 6.248 % | 6.250 % |
| $\ge 6$ | 41 469 | 6.240 % | 6.250 % |

Y el lado del $3$:

| Muro divisible por $3$ | Conteo | Frecuencia |
|---|---:|---:|
| $p-1$ | 332 194 | 49.986 % |
| $p+1$ | 332 383 | 50.014 % |

También se contaron **58 979 pares de primos gemelos**; en todos, el punto medio $p+1$ es divisible por $6$.

### 1.4 Verificación independiente en Zig

`src/zig/verify_neighbors.zig` repite la verificación con criba y factorización por división trial, sin depender del código C. Para $N=10^6$:

```text
primes                        78 496
ok_24_divides_p2_minus_1      78 496
exactly_one_wall_div3         78 496
exactly_one_wall_div4         78 496
both_walls_composite          78 496
gcd_walls_eq_2                78 496
twins                          8 168
twins_midpoint_div6            8 168
max_abs_err_vs_geometric_law   0.000459
```

La ley geométrica se cumple con error máximo $4.6\times10^{-4}$.

---

## 2. El «vacío» como señal: la criba se refugia en los muros

Para $q$ primo, si $q\mid n$ entonces $q\nmid n-1$ y $q\nmid n+1$. Dicho de otro modo: **un compuesto que usa un primo pequeño «gasta» ese primo en $n$, no en los muros**. Un primo, en cambio, nunca es divisible por $q$, así que sus muros pueden ser $\pm1\pmod q$.

Definimos el **score de vacío** con

$$
Q=\{5,7,11,13,17,19,23,29,31,37,41,43,47\},
$$

$$
s(n)=\#\{q\in Q:\ q\mid n-1\ \text{o}\ q\mid n+1\}.
$$

Entre los candidatos $n\equiv\pm1\pmod 6$ (los únicos que pueden ser primos $>3$), la densidad empírica de primos crece de forma casi lineal con $s(n)$:

| $s(n)$ | Compuestos | Primos | Total | Densidad de primos |
|---:|---:|---:|---:|---:|
| 0 | 435 895 | 74 242 | 510 137 | 14.553 % |
| 1 | 904 687 | 197 435 | 1 102 122 | 17.914 % |
| 2 | 789 648 | 211 710 | 1 001 358 | 21.142 % |
| 3 | 387 625 | 123 876 | 511 501 | 24.218 % |
| 4 | 120 790 | 44 393 | 165 183 | 26.875 % |
| 5 | 25 974 | 10 874 | 36 848 | 29.510 % |
| 6 | 3 717 | 1 837 | 5 554 | 33.075 % |

`emcp` `sindy` descubre sobre esta curva la ley

$$
\boxed{\rho(s)\approx 0.1463+0.0329\,s-0.000435\,s^2}
$$

con $R^2=0.9985$ y RMSE $=0.00232$. Es decir: **cada primo pequeño absorbido por los muros añade unos $3.3$ puntos porcentuales de densidad de primos**, con una ligera saturación. Una versión con término cuártico sube a $R^2=0.9996$.

Además, la suavidad total de los muros es mayor para primos que para compuestos:

| Población | $\mathbb{E}[\Omega(p-1)+\Omega(p+1)]$ | Desv. típica |
|---|---:|---:|
| Primos $n\equiv\pm1\pmod 6$ | 10.1408 | 2.0287 |
| Compuestos $n\equiv\pm1\pmod 6$ | 9.8941 | 2.0104 |
| Diferencia | **+0.2468** | — |

La diferencia es pequeña (Cohen's $d\approx0.12$), pero sistemática y en la dirección predicha: los primos dejan más factores pequeños en los muros.

### 2.1 El score óptimo: verosimilitud de los muros

El score $s(n)$ cuenta aciertos, pero no pondera qué primo $q$ acierta. Bajo un modelo ingenuo con residuos independientes:

- Para $n$ primo ($n>q$): $\Pr(q\mid n-1\text{ o }q\mid n+1)=2/(q-1)$.
- Para $n$ aleatorio: $\Pr(\cdots)=2/q$.

Por tanto, el logaritmo de la razón de verosimilitud por primo es

$$
\ell_q(n)=
\begin{cases}
\log\dfrac{q}{q-1}, & \text{si }q\mid n-1\text{ o }q\mid n+1,\\[6pt]
\log\dfrac{q(q-3)}{(q-1)(q-2)}, & \text{si no}.
\end{cases}
$$

Sumando sobre $Q$:

$$
\boxed{\mathrm{LLR}(n)=\sum_{q\in Q}\ell_q(n).}
$$

Este score analítico, sin ningún parámetro ajustado, alcanza **AUC $=0.5841$** en la banda de validación, prácticamente idéntico al mejor modelo logístico entrenado con los 13 indicadores (**AUC $=0.5842$**). La teoría y los datos coinciden.

---

## 3. ML: ¿cuánto revelan realmente los adyacentes?

Se tomó la banda $n\in[5\,000\,000,5\,200\,000]$, restringida a $n\equiv\pm1\pmod 6$:

- **66 666** candidatos.
- **12 894** primos ($19.34\,\%$).
- **53 772** compuestos.
- Split estratificado $70/30$: 46 665 de entrenamiento, 20 001 de test.

Features derivadas **exclusivamente** de $n-1$ y $n+1$:

- **Criba:** 13 indicadores $I_q(n)=\mathbf{1}[q\mid n-1\text{ o }q\mid n+1]$.
- **Factorización:** $\omega$, $\Omega$, $\log P_{\max}$, $v_2$, $v_3$ y libre de cuadrados para cada muro.
- **Combinado:** ambas familias.

### 3.1 Resultados (AUC en test)

| Modelo / score | AUC |
|---|---:|
| Criba pura $q=5,\dots,47$ (13 indicadores) | **0.5842** |
| LLR analítico completo | **0.5841** |
| Score ponderado $\sum I_q/(q-2)$ | 0.5837 |
| Combinado (criba + factorización) | 0.5838 |
| Solo factorización/suavidad | 0.5692 |
| Score de conteo $s(n)$ | 0.5567 |
| $\Omega(n-1)+\Omega(n+1)$ | 0.5416 |
| $\log P_{\max}(n-1)+\log P_{\max}(n+1)$ | 0.4711 |
| **Control: etiquetas barajadas** (5 semillas) | **0.4948 ± 0.0180** |

Lectura:

- Hay **señal real**: el control barajado está en $0.495$, no en $0.584$.
- La señal está **casi toda en la criba** de primos pequeños. Añadir la factorización/suavidad **no mejora** el AUC (incluso lo empeora ligeramente por sobreajuste).
- El LLR analítico iguala al modelo entrenado: no hace falta una caja negra para capturar el patrón.
- El AUC $0.584$ es **débil**: un clasificador aleatorio tiene $0.5$; uno perfecto, $1.0$. Los adyacentes son un criba parcial, no un oráculo.

### 3.2 Calibración

El modelo combinado está bien calibrado, pero con poca discriminación:

| Decil | Probabilidad media predicha | Frecuencia observada |
|---:|---:|---:|
| 1 | 13.81 % | 14.30 % |
| 5 | 17.80 % | 17.85 % |
| 10 | 28.26 % | 29.14 % |

A umbral $0.5$, la accuracy es $80.66\,\%$, exactamente la de la clase mayoritaria ($1-0.1934=80.66\,\%$). El modelo no sirve para clasificar; sí para **ordenar** candidatos y para entender el mecanismo.

### 3.3 Coeficientes de la criba pura

Los pesos estandarizados del logístico puro reproducen el orden teórico: los primos pequeños pesan más.

| $q$ | Coeficiente estandarizado |
|---:|---:|
| 5 | +0.2365 |
| 7 | +0.1263 |
| 17 | +0.0432 |
| 11 | +0.0402 |
| 13 | +0.0357 |
| 19 | +0.0207 |
| 23 | +0.0179 |
| 29 | +0.0136 |

La razón es la esperada: $\log(q/(q-1))$ decrece con $q$; los primos pequeños son los que más información aportan sobre la ausencia de $q$ en $n$.

---

## 4. ¿Predicen los muros el gap entre primos? Resultado negativo

Sea $p<q$ dos primos consecutivos, $g=q-p$. Los muros del gap son $p+1$ y $q-1$. ¿Su factorización predice $g$?

Sobre **664 394** pares consecutivos:

- Correlación $\mathrm{corr}(g,\ \Omega(p+1)+\Omega(q-1))=-0.0174$. Prácticamente cero.
- `emcp` `sindy` sobre 20 000 pares con features $\log p$, $\Omega$ de los muros, $\log P_{\max}$ normalizado y score de criba: $R^2=-0.063$, RMSE $=12.53$. No hay ley dispersa.
- La autocorrelación de la secuencia $\Omega(p-1)+\Omega(p+1)$ a lo largo de los primos es esencialmente nula: lag $1$ $=-0.063$; $|\rho|\le0.055$ para lags $1$–$20$.
- `emcp` `dmd` sobre la matriz de Hankel $20\times4981$ de esa secuencia: frecuencia dominante $\approx-1.7\times10^{-21}$ rad, tasa de crecimiento $-4.9\times10^{-5}$. No hay modo oscilatorio coherente.
- `emcp` `koopman` (`poly2`) confirma una dinámica contractiva sin tendencia determinista.

**Conclusión:** los muros codifican la **divisibilidad local** (qué primos pequeños caen en $n-1$ o $n+1$), pero no la **dinámica global** de los gaps. Esto es coherente con la idea de que los gaps dependen de correlaciones de orden superior (constantes de Hardy–Littlewood, tuplas admisibles), no solo de la factorización de los dos muros.

### 4.1 El caso especial de los gemelos

Para gemelos $p,p+2$, los dos muros coinciden:

$$
p+1=(p+2)-1=m,
$$

así que el gap $2$ tiene un solo muro $m$, divisible por $6$. Por eso su $\Omega$ medio es $11.79$ (se cuenta dos veces el mismo $m$) y su $\log P_{\max}$ medio es menor ($16.33$ frente a $\sim18.3$ en gaps mayores): $m$ es múltiplo de $6$, y su parte libre de $2$ y $3$ tiene un factor primo máximo típicamente menor. Es una consecuencia estructural, no una ley predictiva del gap.

---

## 5. El resultado profundo: los adyacentes certifican la primalidad

La intuición de «mirar los adyacentes» tiene un respaldo algorítmico fuerte.

### 5.1 Test de Lucas (usa $n-1$)

Si existe $a$ tal que

$$
a^{n-1}\equiv1\pmod n
\quad\text{y}\quad
a^{(n-1)/q}\not\equiv1\pmod n
$$

para **todo** primo $q\mid n-1$, entonces $n$ es primo.

### 5.2 Pocklington (factorización parcial de $n-1$)

Si $n-1=F R$ con $F>\sqrt n$ y la factorización de $F$ es conocida, y para cada $q\mid F$ existe $a_q$ con

$$
a_q^{n-1}\equiv1\pmod n,
\qquad
\gcd\bigl(a_q^{(n-1)/q}-1,n\bigr)=1,
$$

entonces $n$ es primo. No hace falta factorizar todo $n-1$: basta con una parte suficientemente grande.

### 5.3 Brillhart–Lehmer–Selfridge (usa $n+1$)

Cuando $n-1$ es difícil de factorizar pero $n+1$ es suave, se usa la factorización de $n+1$ con un test tipo Lucas–Lehmer. De nuevo, el adyacente certfica.

### 5.4 Ejemplos con `emcp` `prime_check`

**$p=1\,000\,000\,007$:**

$$
p-1=2\cdot500\,000\,003,\qquad
p+1=2^3\cdot3^2\cdot7\cdot109^2\cdot167.
$$

**$p=2\,147\,483\,647=2^{31}-1$ (primo de Mersenne):**

$$
p-1=2\cdot3^2\cdot7\cdot11\cdot31\cdot151\cdot331,
\qquad
p+1=2^{31}.
$$

El primo de Mersenne está flanqueado por un número muy suave y por una potencia pura de $2$. Los muros no son un vacío: son la materia prima del certificado.

---

## 6. Interpretación: tres sentidos del «vacío»

1. **Vacío literal:** $p$ es el único entero en $(p-1,p+1)$; ambos extremos son compuestos. El primo es una isla entre dos muros.
2. **Vacío de divisibilidad:** si $q\mid n$, entonces $q$ no puede caer en $n-1$ ni en $n+1$. Los compuestos «consumen» primos pequeños en $n$; los primos los dejan caer en los muros. De ahí que más primos absorbidos por los muros $\Rightarrow$ más probabilidad de que $n$ sea primo. Es una criba local vista desde el exterior.
3. **Vacío certificable:** la factorización de $n-1$ o $n+1$ puede **probar** que $n$ es primo (Lucas, Pocklington, BLS). El vacío no es ausencia de información: es el certificado.

Lo que **no** es: un test de primalidad. El AUC $0.584$ y la calibración plana lo dicen claramente. Muchos compuestos comparten la misma firma local; la diferencia entre primos y compuestos no se decide solo en los dos muros, sino en la ausencia de *todos* los divisores hasta $\sqrt n$.

---

## 7. Conexión con la Fase 3 (fórmula explícita)

La Fase 3 explicó la parte **global** de $\pi(x)$: la fórmula explícita

$$
\pi(x)\approx R(x)-\frac{\sqrt x}{\ln x}\sum_{j}\frac{\cos(\gamma_j\ln x)+2\gamma_j\sin(\gamma_j\ln x)}{\gamma_j^2+\tfrac14}
$$

usa los ceros $\gamma_j$ de $\zeta$ para describir las oscilaciones de $\pi(x)$ alrededor de $R(x)$. La Fase 4 explica la parte **local**: por qué un $n$ concreto es primo o compuesto, a través de la criba que se refugia en $n\pm1$.

Son complementarias:

- Los muros dan una probabilidad condicional local, gobernada por primos pequeños.
- Los ceros dan la corrección global, gobernada por la analiticidad de $\zeta$.
- La densidad media $1/\ln x$ emerge de la criba; las fluctuaciones, del espectro.

---

## 8. Reproducibilidad

```bash
# 1. C: genera todos los CSV de la Fase 4 (N = 10^7)
gcc -O3 -Wall -Wextra -Werror src/c/neighbors.c -lm -o neighbors
./neighbors 10000000 data

# 2. Zig: verificación independiente (N = 10^6; editar la constante para otro N)
zig run src/zig/verify_neighbors.zig

# 3. TypeScript: regresión logística, AUC y calibración
npx tsx src/ts/neighbor_ml.ts
# o vía emcp: run_code({lang:"ts", file:"src/ts/neighbor_ml.ts"})

# 4. Tests de regresión
gcc -O3 -Wall -Wextra -Werror tests/test_neighbors.c -lm -o test_neighbors
./test_neighbors
```

Llamadas `emcp` usadas para el análisis ML:

```text
svd       data/neighbor_svd.csv
sindy     data/neighbor_density_sindy.csv   (activations: id)
sindy     data/neighbor_gap_sindy.csv
dmd       data/neighbor_omega_hankel.csv    (rank 8)
koopman   data/neighbor_omega_koopman.csv   (basis poly2)
```

### Archivos generados

| Archivo | Contenido |
|---|---|
| `data/neighbor_examples.csv` | Primeros 500 primos con $\omega,\Omega,P_{\max},v_2,v_3$ de $p-1$ y $p+1$ |
| `data/neighbor_signature.csv` | Firma $(v_2(p-1),v_2(p+1),3\mid p-1,3\mid p+1)$ |
| `data/neighbor_omega_hist.csv` | Histogramas de $\Omega(p-1)$, $\Omega(p+1)$ y su suma |
| `data/neighbor_smallprime.csv` | Densidad de primos por score $s(n)$ |
| `data/neighbor_density_band.csv` | Densidad por score en la banda ML |
| `data/neighbor_gap.csv` | Gaps frente a $\Omega$ y $\log P_{\max}$ de los muros |
| `data/neighbor_omega_acf.csv` | Autocorrelación de $\Omega(p-1)+\Omega(p+1)$ |
| `data/neighbor_ml_results.csv` | Métricas AUC/accuracy/F1/log-loss |
| `data/neighbor_ml_coeffs.csv` | Coeficientes de los modelos de criba y factorización |
| `data/neighbor_calibration.csv` | Calibración por deciles |

Los archivos pesados (`neighbor_band.csv`, `neighbor_sindy.csv`, `neighbor_svd.csv`, `neighbor_gap_sindy.csv`, `neighbor_omega_hankel.csv`, `neighbor_omega_koopman.csv`) son regenerables con `neighbors.c` y están en `.gitignore`.

---

## 9. Límites y siguientes pasos

- **P4.1 — Score adaptativo:** elegir $Q$ de forma óptima (por ejemplo, todos los $q\le Q_{\max}$ y comparar AUC frente a $Q_{\max}$). El LLR sugiere que los primos pequeños dominan; medir el rendimiento marginal.
- **P4.2 — Local + global:** combinar el score de los muros con la corrección explícita de Riemann para modelar $\pi(x)$ en ventanas cortas. ¿La parte local explica el residuo de la Fase 3?
- **P4.3 — Prueba de las leyes:** la ley $2$-ádica ya tiene prueba elemental; la independencia $2/3$ se sigue del CRT. Falta cuantificar la desviación de independencia para primos (no para enteros aleatorios) y su efecto en el LLR.
- **P4.4 — Gaps:** el resultado negativo (correlación $-0.017$, SINDy $R^2<0$) sugiere que los gaps requieren tuplas admisibles y correlaciones de orden superior. Explorar features de los muros *combinados* con la estructura de los primos vecinos.
- **P4.5 — Otras bases:** repetir el análisis en $\mathbb{Z}[i]$ (primos gaussianos) o en progresiones aritméticas; ver si la firma $2$-ádica/$3$-ádica tiene análogos.

---

## 10. Conclusión

La hipótesis de los adyacentes es **fructífera pero debe formularse con precisión**:

- Como metáfora, es correcta: el primo es un vacío entre dos muros compuestos.
- Como estructura, es rica: los muros obedecen leyes exactas ($v_2$ geométrico, lado del $3$ justo, $24\mid p^2-1$) y su criba de primos pequeños eleva la densidad de primos de $14.6\,\%$ a $33.1\,\%$.
- Como predictor, es débil: AUC $0.584$, sin mejora al añadir la factorización. No reemplaza a un test de primalidad.
- Como certificado, es contundente: Lucas/Pocklington/BLS prueban primalidad usando exactamente $p-1$ o $p+1$.

En una frase: **el primo no está en el vacío; el vacío está hecho de los divisores que el primo no usó, y esos divisores, bien factorizados, lo certifican.**

> **Continuación:** la [Fase 5](05_fase5_techo_informacion.md) cuantifica cuánta información contiene realmente esa firma de los muros: el AUC se satura en $\approx0.584$, la información mutua en $\approx0.010$ bits y casi toda la ganancia viene de $q=5$ y $q=7$.
