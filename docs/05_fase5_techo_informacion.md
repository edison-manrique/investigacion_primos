# Fase 5: el techo de información de los muros $p-1$ y $p+1$

> **Pregunta:** en la Fase 4 vimos que los adyacentes de un primo contienen una señal real pero débil. Ahora damos el siguiente paso: si añadimos **todos** los primos pequeños posibles a la criba de los muros, ¿la señal sigue creciendo o se estanca? ¿Cuánta información sobre la primalidad cabe realmente en $p-1$ y $p+1$?

La respuesta corta es:

1. **La señal se satura muy pronto.** El AUC de los muros pasa de $0.562$ con $q=5$ a $0.584$ con $q\le 47$, y ya no mejora de forma apreciable al añadir primos hasta $2903$. El techo empírico es $\approx 0.584$.
2. **La información es minúscula.** La información mutua entre la firma de los muros y la primalidad es $\approx 0.010$ bits, un $1.4\,\%$ de la incertidumbre total. La evidencia media del LLR es $\approx 0.064$ bits.
3. **Casi todo viene de $q=5$.** El primo $5$ aporta el $72\,\%$ de la ganancia KL; $q\le 13$ aporta el $97\,\%$; $q\le 47$ aporta el $99.6\,\%$.
4. **Una criba directa sobre $n$ sí llega casi a $1$.** Si en lugar de mirar los muros se mira directamente si algún primo pequeño divide a $n$, el AUC sube a $0.9998$ al llegar a $q\le 2903$. Los muros son una **proyección con pérdida** de esa criba.

En una frase: **los muros no son un oráculo de primalidad; son una criba local comprimida, y su información tiene un techo bajo.**

![AUC de los muros frente a una criba directa](figures/fase5_auc_vs_qmax.svg)

---

## 1. La idea intuitiva: mirar la criba «de lado»

En la Fase 4 usamos el **score de vacío**

$$
s(n)=\#\{q\in Q:\ q\mid n-1\ \text{o}\ q\mid n+1\},
$$

con $Q=\{5,7,11,\dots,47\}$. La idea era: si $q\mid n$, entonces $q$ no puede dividir a $n-1$ ni a $n+1$. Los compuestos «gastan» primos pequeños en $n$; los primos los dejan caer en los muros.

Eso es cierto, pero hay una asimetría fundamental:

- Saber que $q\mid n$ es una prueba **directa** de que $n$ es compuesto.
- Saber que $q\mid n-1$ o $q\mid n+1$ solo dice que $q\nmid n$. Es una prueba **indirecta** y, además, incompleta: de las $q-1$ clases no nulas módulo $q$, los muros solo cubren **dos** (las clases $+1$ y $-1$).

Por eso los muros ven una parte pequeña de la criba. Al añadir más primos, cada uno aporta menos, y el total converge a un techo.

---

## 2. Marco formal

### 2.1 Candidatos

Solo los enteros

$$
n\equiv \pm1 \pmod 6
$$

pueden ser primos mayores que $3$. Todo el análisis se restringe a esa población. En la Fase 5 se usan:

- **Población completa:** $n\in[2904,\,10^7-1]$ con $n\equiv\pm1\pmod6$: **3 332 365** candidatos, de los cuales **664 159** son primos.
- **Tres bandas independientes** de $66\,666$ candidatos cada una:
  - A: $[2\,000\,000,\,2\,200\,000]$,
  - B: $[5\,000\,000,\,5\,200\,000]$,
  - C: $[8\,000\,000,\,8\,200\,000]$.

La restricción $n>2903$ garantiza que todos los primos $q\le 2903$ usados en la criba cumplan $q<n$, de modo que las comparaciones con el modelo sean limpias. Por eso los 664 159 primos de la población no coinciden con $\pi(10^7)=664\,579$: la diferencia son los primos $2$ y $3$ y los primos $\le2903$, que quedan fuera de la restricción.

### 2.2 Indicador de muro

Para cada primo $q$,

$$
I_q(n)=
\begin{cases}
1, & q\mid n-1\ \text{o}\ q\mid n+1,\\
0, & \text{en otro caso}.
\end{cases}
$$

Para un primo $n>q$, los residuos $n\bmod q$ son uniformes entre $1,\dots,q-1$; los únicos que hacen $I_q=1$ son $+1$ y $-1$. Por tanto,

$$
\Pr(I_q=1\mid n\text{ primo})=\frac{2}{q-1}.
$$

Para un compuesto «genérico» que no es divisible por $q$, la probabilidad de caer en $\pm1$ es aproximadamente $2/q$. Así,

$$
\Delta_q
=\Pr(I_q=1\mid\text{primo})-\Pr(I_q=1\mid\text{compuesto})
\approx \frac{2}{q-1}-\frac{2}{q}
=\frac{2}{q(q-1)}
\approx \frac{2}{q^2}.
$$

La separación entre primos y compuestos **decrece como $1/q^2$**. Esa es la primera razón del techo.

### 2.3 LLR de los muros

Para combinar los indicadores se usa el logaritmo de la razón de verosimilitud. Bajo el modelo ingenuo de residuos independientes:

$$
\ell_q(n)=
\begin{cases}
\log\dfrac{q}{q-1}, & I_q(n)=1,\\[6pt]
\log\dfrac{q(q-3)}{(q-1)(q-2)}, & I_q(n)=0,
\end{cases}
\qquad
\mathrm{LLR}_Q(n)=\sum_{\substack{q\le Q\\ q\text{ primo}}}\ell_q(n).
$$

El peso de un acierto es

$$
\log\frac{q}{q-1}\approx \frac1q,
$$

y el de un fallo es $\approx -2/q^2$. Multiplicando la separación $\Delta_q\sim 2/q^2$ por el peso típico $\sim 1/q$, la ganancia esperada por primo es del orden de

$$
\mathrm{KL}_q\sim \frac{2}{q^3}.
$$

La serie $\sum_q 1/q^3$ converge. Por eso el **total** de información de los muros es finito y pequeño; añadir primos grandes ya no ayuda.

### 2.4 AUC

El AUC es la probabilidad de que un primo elegido al azar reciba un score mayor que un compuesto elegido al azar (con la mitad del peso en los empates):

$$
\mathrm{AUC}=\Pr\bigl(S(\text{primo})>S(\text{compuesto})\bigr)
+\frac12\Pr\bigl(S(\text{primo})=S(\text{compuesto})\bigr).
$$

- $\mathrm{AUC}=0.5$: el score no distingue nada.
- $\mathrm{AUC}=1$: separa perfectamente primos y compuestos.
- $\mathrm{AUC}=0.584$: hay señal, pero es débil.

El AUC no depende de la tasa base. Por eso un AUC de $0.584$ puede convivir con una accuracy del $80\,\%$: esa accuracy es simplemente la de la clase mayoritaria.

### 2.5 Criba directa de referencia

Para saber «cuánto se podría saber mirando $n$ directamente», definimos

$$
D_Q(n)=
\begin{cases}
1, & \text{ningún primo }q\le Q\text{ divide a }n,\\
0, & \text{algún }q\le Q\text{ divide a }n.
\end{cases}
$$

Para un primo, $D_Q=1$. Para un compuesto, $D_Q=0$ si su menor factor primo es $\le Q$. Cuando $Q$ llega a $\sqrt N$, **todo** compuesto tiene un factor $\le Q$, así que $D_Q$ separa perfectamente.

Esta criba directa **no está disponible desde los muros**. Se incluye como referencia para medir la pérdida de información.

---

## 3. Experimento

### 3.1 Motor en C

`src/c/wall_ceiling.c`:

- construye una criba lineal hasta $N=10^7$;
- recorre los 3 332 365 candidatos $n\equiv\pm1\pmod6$;
- para cada corte

$$
Q\in\{5,13,23,47,73,97,151,199,317,499,733,997,1499,1999,2903\},
$$

calcula el LLR de los muros y su AUC sobre toda la población;
- calcula también el AUC de la criba directa $D_Q$;
- guarda estadísticas por primo $q$: tasas de acierto en primos y compuestos, y ganancia KL;
- escribe tres bandas independientes con `n,label,spf` para la validación cruzada.

### 3.2 Validación en TypeScript

`src/ts/wall_ceiling.ts`:

- reconstruye los indicadores $I_q(n)$ desde las bandas;
- verifica el AUC del LLR en cada banda;
- entrena regresiones logísticas **solo con los indicadores de los muros** y las prueba en bandas distintas;
- hace validación cruzada de 4 bloques dentro de la banda B;
- calcula calibración, información mutua y AUC por primo individual.

### 3.3 Herramientas `emcp`

- `prime_count(10^7)` devuelve **664 579**, confirmando la criba.
- `prime_check(1 000 000 007)` confirma el ejemplo de certificado de la Fase 4.
- `sindy` descubre la ley de saturación del AUC.

---

## 4. Resultados

### 4.1 El AUC se satura en $\approx 0.584$

Población completa, $N=10^7$:

| $Q_{\max}$ | AUC muros | AUC criba directa | % compuestos con factor $\le Q_{\max}$ |
|---:|---:|---:|---:|
| 5 | 0.562309 | 0.624892 | 24.98 % |
| 13 | 0.581963 | 0.765130 | 53.03 % |
| 23 | 0.583431 | 0.817996 | 63.60 % |
| 47 | 0.583861 | 0.864636 | 72.93 % |
| 97 | 0.583970 | 0.899017 | 79.80 % |
| 199 | 0.584007 | 0.928845 | 85.77 % |
| 499 | 0.584005 | 0.958082 | 91.62 % |
| 997 | 0.584000 | 0.978670 | 95.73 % |
| 2903 | 0.584013 | **0.999836** | **99.97 %** |

Como los primos siempre tienen $D_Q=1$, el AUC de la criba directa es

$$
\mathrm{AUC}(D_Q)=0.5+0.5\cdot\Pr(\text{compuesto con factor}\le Q).
$$

No llega exactamente a $1$ en $Q=2903$ porque queda un $0.03\,\%$ de compuestos con sus dos factores por encima de $2903$ (semiprimos cerca de $10^7$).

Lectura:

- De $Q=5$ a $Q=47$ el AUC sube $0.0216$.
- De $Q=47$ a $Q=2903$ sube solo **$0.00015$**, muy por debajo del error típico del AUC ($\approx0.0004$). El techo está en $\approx0.584$.
- La criba directa, en cambio, pasa de $0.625$ a casi $1$. La diferencia entre $0.584$ y $1$ es la información que los muros **no** pueden ver.

### 4.2 Ley de saturación descubierta por `sindy`

Sobre la curva $\mathrm{AUC}(Q)$ de la población completa, `emcp` `sindy` encuentra

$$
\boxed{
\mathrm{AUC}(Q)\approx
0.584119
-\frac{0.59619}{Q^2}
-1.922\times10^{-5}\ln Q
+1.640\times10^{-8}Q
}
$$

con $R^2=0.98494$ y $\mathrm{RMSE}=6.61\times10^{-4}$.

El término dominante es $-0.596/Q^2$. Ese término explica por qué el salto grande ocurre entre $Q=5$ y $Q=13$, y por qué después la curva es casi plana. La predicción es excelente para $Q\ge23$:

| $Q$ | AUC observado | AUC SINDy | Error |
|---:|---:|---:|---:|
| 5 | 0.562309 | 0.560241 | $+0.002068$ |
| 13 | 0.581963 | 0.580542 | $+0.001421$ |
| 23 | 0.583431 | 0.582932 | $+0.000499$ |
| 47 | 0.583861 | 0.583776 | $+0.000085$ |
| 97 | 0.583970 | 0.583969 | $+0.000000$ |
| 199 | 0.584007 | 0.584006 | $+0.000001$ |
| 997 | 0.584000 | 0.584002 | $-0.000002$ |
| 2903 | 0.584013 | 0.584013 | $+0.000000$ |

### 4.3 La señal se mantiene al cambiar de banda

Entrenando un logístico con los indicadores de los muros y probándolo en una banda **distinta**:

| $Q_{\max}$ | A→B | B→C | A→C | C→B | Media ± desv. |
|---:|---:|---:|---:|---:|---:|
| 13 | 0.580353 | 0.583590 | 0.583590 | 0.580188 | $0.581930\pm0.001661$ |
| 47 | 0.582348 | 0.584170 | 0.584462 | 0.582119 | $0.583275\pm0.001050$ |
| 97 | 0.582047 | 0.584082 | 0.584837 | 0.581949 | $0.583229\pm0.001260$ |
| 199 | 0.581706 | 0.584169 | 0.584480 | 0.582072 | $0.583107\pm0.001230$ |

La señal es **estable**: todas las transferencias caen entre $0.5817$ y $0.5848$. No hay un salto al añadir más primos. El logístico no supera al LLR analítico; la pequeña diferencia a la baja se debe al ajuste finito y a la regularización.

Validación cruzada de 4 bloques dentro de la banda B:

| $Q_{\max}$ | AUC media | Desv. |
|---:|---:|---:|
| 47 | 0.581575 | 0.000718 |
| 97 | 0.581209 | 0.000551 |
| 199 | 0.581178 | 0.000815 |

Otra vez: más primos no mejoran la predicción.

### 4.4 La información está concentrada en $q=5$

Contribución por primo a la ganancia KL(primo $\|$ compuesto):

| $q$ | $P(I_q=1\mid$ primo$)$ | $P(I_q=1\mid$ compuesto$)$ | $\Delta_q$ | KL (bits) | % acumulado |
|---:|---:|---:|---:|---:|---:|
| 5 | 0.499781 | 0.375163 | 0.124618 | 0.046268 | **72.12 %** |
| 7 | 0.333193 | 0.273896 | 0.059297 | 0.012248 | **91.22 %** |
| 11 | 0.199916 | 0.177314 | 0.022602 | 0.002447 | 95.03 % |
| 13 | 0.166641 | 0.150662 | 0.015979 | 0.001400 | **97.21 %** |
| 17 | 0.125103 | 0.115791 | 0.009311 | 0.000597 | 98.14 % |
| 19 | 0.110924 | 0.103854 | 0.007070 | 0.000380 | 98.74 % |
| 23 | 0.090879 | 0.085980 | 0.004899 | 0.000217 | 99.07 % |
| 29 | 0.071477 | 0.068340 | 0.003137 | 0.000110 | 99.24 % |
| 31 | 0.066827 | 0.063941 | 0.002886 | 0.000099 | 99.40 % |
| 37 | 0.055508 | 0.053692 | 0.001816 | 0.000046 | 99.47 % |
| 41 | 0.049922 | 0.048497 | 0.001425 | 0.000031 | 99.52 % |
| 43 | 0.047642 | 0.046230 | 0.001412 | 0.000032 | 99.57 % |
| 47 | 0.043437 | 0.042333 | 0.001104 | 0.000022 | **99.60 %** |

El total es

$$
\mathrm{KL}_{\text{total}}=\sum_{q\le2903}\mathrm{KL}_q
=0.064152\ \text{bits}.
$$

El $99.6\,\%$ ya está en $q\le47$; el $0.4\,\%$ restante se reparte entre cientos de primos.

### 4.5 Información mutua: $0.010$ bits

La información mutua entre el LLR de los muros y la etiqueta (primo/compuesto) en las tres bandas es:

| $Q_{\max}$ | MI (bits) | AUC agrupada |
|---:|---:|---:|
| 5 | 0.007316 | 0.562632 |
| 13 | 0.009757 | 0.582261 |
| 23 | 0.009997 | 0.583820 |
| 47 | 0.010049 | 0.583964 |
| 97 | 0.010091 | 0.584130 |
| 199 | 0.010100 | 0.584195 |
| 499 | 0.010145 | 0.584225 |
| 997 | 0.010146 | 0.584208 |
| 2903 | 0.010140 | 0.584203 |

Para ponerlo en contexto: la entropía de la etiqueta con una tasa base del $19.58\,\%$ es

$$
H(Y)\approx0.713\ \text{bits}.
$$

La información mutua de $0.0101$ bits es solo el **$1.4\,\%$** de esa entropía. Los muros reducen muy poco la incertidumbre sobre si $n$ es primo.

> **Cuidado con mezclar KL y MI.** La KL total ($0.064$ bits) mide la evidencia media del LLR a favor de un primo frente a un compuesto; la MI ($0.010$ bits) mide la dependencia simétrica entre la firma y la etiqueta. Son cantidades distintas. Ambas son pequeñas y ambas se saturan.

### 4.6 Calibración: ordena, pero no clasifica

Con $Q_{\max}=199$, entrenando en A y probando en B:

| Decil | Probabilidad media predicha | Frecuencia observada |
|---:|---:|---:|
| 1 | 15.30 % | 14.54 % |
| 5 | 19.12 % | 17.61 % |
| 10 | 29.61 % | 28.15 % |

El modelo está razonablemente calibrado, pero su rango de probabilidades es estrecho: va del $\approx15\,\%$ al $\approx30\,\%$ cuando la tasa real va del $14\,\%$ al $28\,\%$. No sirve para decidir; sirve para **ordenar** candidatos y para entender el mecanismo.

---

## 5. ¿Por qué se satura? La explicación corta

Cada primo $q$ aporta una separación

$$
\Delta_q\approx\frac{2}{q^2}.
$$

El peso del LLR por acierto es $\approx1/q$. Por tanto, la ganancia esperada por primo es

$$
\mathrm{KL}_q\sim \Delta_q\cdot\frac1q\sim\frac{2}{q^3}.
$$

La suma $\sum_q 1/q^3$ converge. El grueso lo aportan los primos pequeños:

- $q=5$: $0.0463$ bits,
- $q=7$: $0.0122$ bits,
- $q=11$: $0.00245$ bits,
- todo lo demás: $\approx0.0032$ bits.

Además, los muros solo ven **dos** residuos de $q$ (las clases $+1$ y $-1$). La criba directa ve el residuo $0$, que es una prueba de compostura mucho más fuerte. Esa es la diferencia entre un AUC de $0.584$ y uno de $0.9998$.

---

## 6. Qué significa para la hipótesis del «vacío»

La Fase 4 concluyó que el primo es un vacío entre dos muros compuestos y que esos muros contienen estructura. La Fase 5 precisa esa conclusión:

- **Como metáfora, sigue siendo válida:** el primo está flanqueado por dos compuestos.
- **Como criba local, es real pero muy comprimida:** los muros capturan la parte más pequeña de la criba, sobre todo $q=5$ y $q=7$.
- **Como predictor, tiene un techo bajo:** AUC $\approx0.584$, MI $\approx0.010$ bits. Añadir primos más allá de $47$ no cambia nada.
- **Como certificado, sigue siendo contundente:** la factorización de $p-1$ o $p+1$ permite probar primalidad con Lucas, Pocklington o Brillhart–Lehmer–Selfridge. Eso no es predicción estadística; es una prueba exacta.

La formulación correcta es:

> **Los muros no contienen la primalidad; contienen una sombra de la criba. Esa sombra basta para certificar, pero no para predecir.**

---

## 7. Límites del experimento

- **$N$ fijo:** todo se calculó hasta $10^7$. La explicación por $1/q^3$ sugiere que el techo no crecerá rápido, pero conviene repetir en $10^8$ y $10^9$.
- **Población restringida:** solo $n\equiv\pm1\pmod6$. Es la población relevante para primos $>3$, pero excluye $2$ y $3$.
- **Modelo LLR ingenuo:** supone residuos independientes y una noción de «compuesto genérico». Las correlaciones entre primos pequeños existen; aun así, el logístico entrenado no mejora el LLR, lo que respalda que no hay una señal oculta grande.
- **KL empírica en la cola:** para $q$ grande, las tasas empíricas tienen poco señal y algo de ruido. La cola es tan pequeña que no afecta a las conclusiones.
- **La criba directa no es una alternativa desde los muros:** es una referencia. Los muros no pueden acceder a $q\mid n$ sin mirar $n$ directamente.
- **AUC y tasa base:** un AUC de $0.584$ no significa $58\,\%$ de accuracy. A umbral $0.5$, la accuracy es la de la clase mayoritaria.

---

## 8. Reproducibilidad

```bash
# 1. C: población completa y bandas de la Fase 5 (N = 10^7)
gcc -O3 -Wall -Wextra -Werror src/c/wall_ceiling.c -lm -o build/wall_ceiling
./build/wall_ceiling 10000000 data

# 2. TypeScript: AUC por banda, transferencia, calibración, MI y por-q
npx tsx src/ts/wall_ceiling.ts

# 3. Test de regresión de la Fase 5
gcc -O3 -Wall -Wextra -Werror tests/test_ceiling.c -lm -o build/test_ceiling
./build/test_ceiling
```

Llamadas `emcp` usadas:

```text
prime_count   10000000                  -> 664579
prime_check   1000000007 factorize      -> primo
sindy         data/wall_ceiling_sindy.csv
              activations=id,inv,inv_sqr,ln
```

Resultados agregados que se conservan en el repositorio:

| Archivo | Contenido |
|---|---|
| `data/wall_ceiling_global.csv` | AUC de muros y criba directa por $Q_{\max}$ |
| `data/wall_ceiling_qgain.csv` | Tasas de acierto y KL por primo $q$ |
| `data/wall_ceiling_band_auc.csv` | AUC por banda y $Q_{\max}$ |
| `data/wall_ceiling_transfer.csv` | Entrenar en una banda, probar en otra |
| `data/wall_ceiling_cv.csv` | Validación cruzada within-band |
| `data/wall_ceiling_calibration.csv` | Calibración por deciles |
| `data/wall_ceiling_mi.csv` | Información mutua por $Q_{\max}$ |
| `data/wall_ceiling_single_q.csv` | AUC individual de cada primo |
| `data/wall_ceiling_sindy.csv` | Curva AUC($Q_{\max}$) para SINDy |

Las bandas `wall_ceiling_band_a.csv`, `_b.csv` y `_c.csv` son regenerables con `wall_ceiling.c` y están en `.gitignore`.

---

## 9. Siguientes pasos

- **P5.1 — Escalar $N$:** repetir en $10^8$ y $10^9$ para comprobar si el techo de $0.584$ se mueve. La teoría de $1/q^3$ predice un crecimiento muy lento.
- **P5.2 — Usar exponentes, no solo aciertos:** probar features como $v_q(n-1)$ y $v_q(n+1)$, no solo el indicador binario. La Fase 4 no vio mejora con la factorización, pero un análisis $q$-ádico más fino podría matizar el techo.
- **P5.3 — Criba con coste:** medir el AUC por primo consumido. $q=5$ da $0.5626$; $q\le13$ da $0.5820$; $q\le47$ da $0.5839$. El mejor compromiso coste/beneficio está en $q\le13$ o $q\le23$.
- **P5.4 — Local + global:** combinar el LLR de los muros con la corrección explícita de Riemann en ventanas cortas. ¿Los $0.010$ bits locales explican alguna fluctuación de $\pi(x)$? La Fase 4 sugiere que no, pero es medible.
- **P5.5 — Otros anillos:** repetir en $\mathbb{Z}[i]$ (primos gaussianos) o en progresiones aritméticas, donde la criba de los adyacentes tiene una estructura distinta.

---

## 10. Conclusión

La Fase 5 cierra la pregunta de la Fase 4 con una respuesta cuantitativa:

- **La señal de los muros es real**, pero su información mutua con la primalidad es de solo $\approx0.010$ bits ($1.4\,\%$ de la entropía).
- **La señal se satura en $q\le47$**: añadir primos hasta $2903$ no mejora el AUC de forma medible.
- **El $72\,\%$ de la ganancia viene de $q=5$**, y el $97\,\%$ de $q\le13$.
- **Una criba directa sobre $n$ llega a AUC $0.9998$**, mostrando que los muros son una proyección con pérdida de la criba, no la criba completa.

El primo sigue siendo un vacío entre dos muros. Pero el vacío no es un oráculo: es una **sombra local** de la criba, lo bastante informativa para entender el mecanismo y para certificar la primalidad cuando se factoriza, y demasiado pobre para predecirla.
