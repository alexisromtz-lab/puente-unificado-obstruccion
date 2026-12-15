# Teoría Unificada de la Obstrucción de Frontera

Desarrollo matemático del puente. Todo lo que sigue es exacto y se calcula en
`src/puente_unificado/`; ninguna afirmación depende de aritmética flotante.

---

## 0. Notación

- `G = (V,E)`, `|V| = n`, `|E| = m`.
- `A ∈ M_{m×n}(Z)` matriz de incidencia no orientada (dos unos por fila).
- `b ∈ F_2^m`, `b = (1,…,1)`.
- `H^*(C; F_2)` cohomología del complejo simplicial de `G`.
- `ε*` valor del least core; `δ_t` residual de Bellman.

---

## 1. El complejo y por qué la obstrucción es primaria

El grafo como complejo simplicial tiene cadenas

```
0 → C_1 → C_0 → 0,      ∂_1 = A^T.
```

Como no hay 2-celdas, `C_2 = 0` y por tanto `H_2 = 0`. La cohomología dual da
`H^2 = 0` idénticamente. En consecuencia:

- `⌣ : H^1 × H^1 → H^2 = 0`;
- el producto de Massey de tres clases de grado 1 está definido solo si las copas
  se anulan, pero aterriza en `H^2 = 0`.

Esto no es una limitación del cálculo: es la **prueba** de que la obstrucción de
holonomía es una clase primaria de `H^1`, no una corrección secundaria. Una
obstrucción secundaria requeriría un `H^2` no nulo que la absorbiera.

Para validar el motor de Massey fuera de este caso degenerado se usa el nilmanifold
de Heisenberg `N`, con CDGA de dimensiones `[1,2,2,1]`, donde `a·b = d(c)` es
exacto pero

```
⟨a,a,b⟩ = [a·c] ≠ 0 en H^2,
```

sin indeterminación. El motor detecta correctamente el producto secundario no nulo.

### Lema 1.1 (holonomía = clase de cohomología)
La asignación local `x_i + x_{i+1} = 1` es consistente en cada arista. El fallo
global es la clase `[b] ∈ H^1(G; F_2)`. Es nula si y solo si existe `x ∈ F_2^n` con
`A x = b`.

*Demostración.* `H^1 = ker ∂_1^* / im ∂_0^*`; la ecuación `Ax = b` dice
exactamente `b ∈ im A^T = im ∂_1`, es decir `[b] = 0`. ∎

---

## 2. Lente entera: torsión y el invariante `Δ`

Sobre `Z`, la ecuación `A x = b` puede fallar aunque tenga solución racional. La
forma normal de Smith `D = U A V` (con `U,V` unimodulares) reduce el problema a
`D y = U b`, `x = V y`. Los divisores determinantes `Δ_k` (mcd de menores de orden
`k`) dan los factores invariantes `d_k = Δ_k/Δ_{k−1}`.

### Cálculo para `C_3`

```
A = [[1,1,0],
     [0,1,1],
     [1,0,1]],        det A = 2.
```

`Δ_1 = 1`, `Δ_2 = 1`, `Δ_3 = 2`, luego `(d_1,d_2,d_3) = (1,1,2)` y

```
coker(A) ≅ Z ⊕ Z ⊕ Z/2,        L_Z = |torsión| = 2.
```

Sobre `Q`, `rango A = 3` y `L_Q = 1`. Definimos

```
Δ = L_Z − L_Q = 1.
```

### Certificado de paridad

Si existiera `x ∈ Z^3` con `A x = b`, reduciendo mód 2 existiría `x` con
`A x ≡ b`. Pero `y = (1,1,1)` cumple

```
y A ≡ (0,0,0) (mod 2),      y · b ≡ 1 (mod 2),
```

contradicción. Además `2b ∈ im A` (pues `A(1,1,1) = (2,2,2)`), así que el múltiplo
mínimo de `b` en la imagen es exactamente `2`.

### `C_4` y el árbol

- `C_4`: `rango A = 3`, `ker A = ⟨(1,-1,1,-1)⟩`, SNF `(1,1,1,0)`, sin torsión,
  `Δ = 0`. Soluciones booleanas: `0101`, `1010`.
- Árbol `P_3`: `rango A = 2`, SNF `(1,1)`, `Δ = 0`, `H^1 = 0`.

---

## 3. Lente sobre `F_p`: Nullstellensatz booleano

El sistema booleano es

```
f_i(x) = x_i + x_{i+1} − 1 = 0,     x_j^2 − x_j = 0.
```

Para `C_3` es insatisfacible. El **Nullstellensatz débil** garantiza que `1` está
en el ideal generado por `{f_i}` y `{x_j^2 − x_j}`. El recibo construye y verifica
una identidad explícita

```
1 = Σ_i g_i(x) f_i(x) + Σ_j h_j(x)(x_j^2 − x_j)
```

sobre `F_p`, con `p = 101` y con el primo de BN254. La verificación es una
evaluación exacta de polinomios: no se invoca un solver externo.

Para `C_4` y el árbol la variedad booleana es no vacía y el certificado incluye un
testigo (`máscara`), de modo que el mismo motor distingue ambos casos.

### Relajación lineal

Sobre `Q`, `C_3` tiene solución única `x = (1/2,1/2,1/2)`: el sistema cuadrado con
`det A = 2` es invertible. El punto fraccionario es la sombra de la obstrucción
discreta; para `C_4` la solución racional tiene un grado de libertad que sí
contiene puntos enteros.

---

## 4. Lente de juegos: del ciclo al least core

Se induce un juego de capacidad con pesos `w_i` (grados de las aristas) y cuota
`q`; la función característica es

```
v(S) = min(q, Σ_{i∈S} w_i).
```

### Shapley

```
φ_i = Σ_{S ⊆ N∖{i}} |S|!(n−|S|−1)!/n! · [v(S∪{i}) − v(S)].
```

Resultados exactos:

| Instancia | `φ` |
|---|---|
| `C_3` | `(1/3,1/3,1/3)` |
| `C_4` | `(3/4,1/12,1/12,1/12)` |
| árbol | `(1/6,1/6,2/3)` |

### Banzhaf

```
β_i = (1/2^{n−1}) Σ_{S ⊆ N∖{i}} [v(S∪{i}) − v(S)].
```

Normalizado da `(1/2,1/2,1/2)` para `C_3`.

### Núcleo, least core y nucleolo

El núcleo exige `x(S) ≥ v(S)` para toda coalición y `x(N) = v(N)`. Para `C_3` es
**vacío**. El least core relaja a

```
min ε   s.a.   x(S) + ε ≥ v(S)  ∀S,    x(N) = v(N).
```

Resolviendo el LP exacto (símplex con regla de Bland, más enumeración de vértices
como contraste), se obtiene `ε* = 1/3` con `x = (1/3,1/3,1/3)`. Para `C_4` y el
árbol, `ε* = 0`.

El **nucleolo** minimiza lexicográficamente el vector de excesos ordenados
`e(S) = v(S) − x(S)`. Se calcula por una secuencia de LP exactos que fijan el
máximo exceso y lo minimizan. Los tres resultados caen dentro del least core
(`es_least_core = True`).

### KKT exacto

El certificado dual verifica

```
estacionariedad:  c + Σ μ_S a_S − λ 1 = 0,
complementariedad: μ_S (v(S) − x(S) − ε) = 0,   μ_S ≥ 0.
```

Para `C_3`: `λ = 2/3` y `μ = 1/3` en las tres coaliciones de tamaño 1 (máscaras
`3,5,6`).

### Proyección de Shapley

La distancia² de `φ` al least core mide cuánto se aleja el reparto justo del
conjunto factible:

```
C_3: 0,     C_4: 1/12,     árbol: 1/6.
```

---

## 5. Lente de Bellman: la brecha como residual telescópico

Sea `V*_t` el valor óptimo con información completa y `V_rolling` el valor de la
política rodante. Se define el residual

```
δ_t = V*_t(I_{t−1}) − r_t − V*_{t+1}(I_t) ≥ 0.
```

Sumando sobre el horizonte, los términos intermedios se cancelan y

```
Σ_t δ_t = V*_0 − V_rolling = brecha.
```

Para `C_3`: `V* = 2`, `V_rolling = 0`, `brecha = 2`, `δ = (2,0,0)`, y la ventana
`W = 1` cierra la brecha con `W+1 = 2` pasos. Para `C_4` y el árbol, `brecha = 0`.

La no negatividad de los residuales es la desigualdad de optimalidad de Bellman; la
igualdad de la suma con la brecha es la telescopización exacta.

---

## 6. El puente: por qué las seis lentes son la misma

Las seis lecturas dependen de los mismos dos objetos: la matriz `A` y el vector
`b`. Cada una detecta `b ∉ im A` en su propio lenguaje:

| Lente | Invariante de obstrucción | `C_3` | `C_4`/árbol |
|---|---|---|---|
| Cohomología | `[b] ∈ H^1` | no nula | nula |
| Stokes | `∫ b mod 2` | `1` | `0` |
| Entera | `Δ = L_Z − L_Q` | `1` | `0` |
| `F_p` | `1 ∈ I` (Nullstellensatz) | sí | no |
| Juegos | `ε*` | `1/3` | `0` |
| Bellman | `Σδ_t` | `2` | `0` |

El teorema operativo del puente es:

> **Para la familia canónica, las seis proyecciones se anulan simultáneamente y
> solo para las instancias donde `[b] = 0` en `H^1(G; F_2)`.**

Esto se comprueba instancia por instancia en el recibo: las seis banderas de
`obstruccion_por_lente` son idénticas, y las 15 afirmaciones de `consistencia`
verifican las hipótesis `H_UNI_1`–`H_UNI_4`.

### El papel de los grados de libertad

La obstrucción no es "falta de solución local" sino "el grado de libertad racional
no intersecta la red entera". `C_3` no tiene grados de libertad racionales y su
punto racional es estrictamente fraccionario. `C_4` y el árbol tienen un grado de
libertad que sí contiene puntos enteros. Esa es la dicotomía exacta que las seis
lentes miden.

---

## 7. Orden superior: correcciones secundarias (v0.2.0)

Las seis lentes de las secciones 1–6 detectan la obstrucción **primaria** de `H^1`.
`v0.2.0` conserva intacta esa familia y añade tres testigos donde la corrección es
**secundaria**: los pares son consistentes y el fallo aparece solo al acoplar tres
o más piezas.

### 7.1 El complejo `RP^2`: torsión 2 en característica 2

Modelo celular con 6 vértices, 15 aristas y 10 caras, con diferenciales

```
d1[a][e] = −1,  d1[b][e] = +1,
d2[e][f] = +1 si (u,v) = aristas[e],  −1 en caso contrario.
```

Se verifica `d1 ∘ d2 = 0`. Sobre `Q` el complejo es acíclico:

```
betti_Q = [1, 0, 0];
```

sobre `F_2`, en cambio,

```
betti_F2 = [1, 1, 1].
```

La clase `α ∈ H^1(RP^2; F_2)` es un cociclo y su cuadrado

```
α ∪ α ∈ H^2(RP^2; F_2)
```

es no nulo: el residuo mód 2 es una única cara,
`copa_residuo_mod2 = (0,…,0,1)`. El núcleo entero es trivial y el complejo no es
orientable. La obstrucción existe **solo** en característica 2; sobre `Q` desaparece.
Ese es el análogo topológico exacto de `C_3`: una clase de torsión que ninguna
relajación racional ve.

### 7.2 El par de Borromeo: producto de Massey ternario

Álgebra exterior sobre seis generadores de grado 1, `a,b,c,u,v,w`, con

```
d(u) = a∧b,   d(v) = b∧c,   d(w) = −a∧c.
```

Los tres pares `(a,b)`, `(b,c)`, `(a,c)` son exactos: cada uno se separa por su
propio `u`, `v`, `w`. Sin embargo el producto de Massey

```
⟨a, b, c⟩ = [a∧v + u∧c]  (modulo signos)
```

es una clase bien definida y **no nula** de grado 2. La cohomología tiene dimensiones

```
dim H = [1, 3, 8, 12, 8, 3, 1].
```

El signo del producto es `(−1)^{p+1}` con `p = 1`, es decir `+1`; el motor de Massey
del paquete lo respeta. Este testigo demuestra que la consistencia por pares no
implica consistencia global: es la versión cohomológica del enredo de Borromeo.

### 7.3 El hipergrafo ternario: torsión `Z/3` y `Δ = 2`

Conjunto `N = {0,1,2,3}` y cuatro aristas de tamaño 3 (todas las de un `K_4`
ternario), matriz de frontera `A = J − I`:

```
A = [[0,1,1,1],
     [1,0,1,1],
     [1,1,0,1],
     [1,1,1,0]].
```

Todos los subconjuntos propios son consistentes, pero no hay solución entera. La
forma normal de Smith es

```
(1, 1, 1, 3),      L_Z = 3,  L_Q = 1,  Δ = 2,
```

y la relajación racional es única:

```
x = (1/3, 1/3, 1/3, 1/3).
```

Mód 2 y mód 101 el sistema **sí** es consistente: la obstrucción es puramente de
torsión `3`. Este es el análogo aritmético de `RP^2`: una clase que solo existe en
una característica concreta.

### 7.4 Leyes cruzadas `H_UNI_5`–`H_UNI_7`

- **H_UNI_5 (nulidad unificada).** Para cada testigo,
  `[b] = 0 ⇔ Δ_Z = 0 ⇔ 1 ∉ I_{F_p} ⇔ ε* = 0`. Las cuatro lecturas de "sin
  obstrucción" coinciden; las refinadas `mod 2`, `mod 101` y racional coinciden
  entre sí.
- **H_UNI_6 (orden de interacción).** Se define el **juego de consistencia**
  `v(S) = 1` si el subsistema sobre `S` es consistente y `0` si no. Sus dividendos
  de Harsanyi (transformada de Möbius) son:

  | Testigo | Dividendo no nulo | Grado |
  |---|---|---|
  | `C_3` | `{∅: 1, N: −1}` | 3 |
  | `C_4` | `{∅: 1}` | 0 |
  | árbol | `{∅: 1}` | 0 |
  | ternario | `{∅: 1, N: −1}` | 4 |

  El orden de la obstrucción es el mayor grado con dividendo no nulo; los grados
  intermedios se anulan. Un testigo consistente da el juego constante (orden 0).
- **H_UNI_7 (Bondareva–KKT primal–dual).** Para el least core,
  `ε*` primal y dual coinciden, la holgura media iguala el máximo, y se cumplen
  complementariedad y estacionariedad. La holgura satisface una identidad
  pitagórica exacta, y `core = ∅ ⇔ ε* > 0`. La dualidad es la misma para `C_3`,
  `C_4`, el árbol y el testigo ternario.

La lección estructural: la obstrucción primaria es una clase de `H^1`; la
secundaria es una clase de `H^2` (copa/Massey) o una torsión aritmética (`Z/3`).
Ambas se detectan con el mismo juego de consistencia, cuyo grado de Möbius mide el
**orden de interacción** necesario para que el fallo aparezca.

---

## 8. El complejo de consistencia y la torre (v0.3.0)

Las secciones 1–7 describen la obstrucción como clase, torsión o interacción de
orden superior. La sección 8 la describe como **forma**: no añade instancias,
reinterpreta las mismas cuatro.

### 8.1 El complejo `K`

Para `S ⊆ N`, sea `v(S) = 1` si el subsistema inducido por `S` es consistente y
`0` si no. La consistencia es **hereditaria hacia abajo**: si `S` cierra y `T ⊆ S`,
toda solución de `S` restringida a `T` resuelve las restricciones contenidas en
`T`. Por tanto

```
K = { S ⊆ N : v(S) = 1 }
```

es un complejo simplicial, el **complejo de consistencia**. Su `f`-vector cuenta
caras por dimensión y su homologación sobre `Q` se calcula con los rangos exactos
de las matrices de frontera orientadas.

| Testigo | `K` | `f`-vector | Betti sobre `Q` |
|---|---|---|---|
| `C_3` | `∂Δ²` | `[3,3,0]` | `[1,1,0]` |
| `C_4` | `Δ³` | `[4,6,4,1]` | `[1,0,0,0]` |
| árbol | `Δ²` | `[3,3,1]` | `[1,0,0]` |
| ternario | `∂Δ³` | `[4,6,4,0]` | `[1,0,1,0]` |

Los casos consistentes dan el simplex completo, que es contráctil. Los casos
obstruidos dan la frontera de un simplex, que es una esfera.

### 8.2 Teorema de Möbius–Euler

> **Teorema 8.1.** Para toda coalición `S`,
> `μ(S) = (−1)^{|S|+1} χ̃(K[S]) = (−1)^{|S|}(1 − χ(K[S]))`,
> donde `K[S]` es el subcomplejo inducido y `χ̃` la Euler reducida.

*Demostración.* Por inversión de Möbius,
`μ(S) = Σ_{T⊆S} (−1)^{|S|−|T|} v(T)`. Como `v(T) = 1` exactamente en las caras
`T ∈ K[S]`, se tiene
`μ(S) = (−1)^{|S|} Σ_{T∈K[S]} (−1)^{|T|}`. La suma es la Euler ordinaria de
`K[S]` con la cara vacía incluida, es decir `1 − χ(K[S])`; equivalentemente
`(−1)^{|S|+1} χ̃(K[S])`. ∎

Corolario: `μ(S) = 0` para toda cara `S ∈ K` (la Euler reducida de un simplex es
nula), de modo que los dividendos no nulos viven **fuera** del complejo. Para los
testigos donde solo falla el total, el único dividendo no nulo fuera de `K` es el
de `N`.

### 8.3 Polinomio de obstrucción

Se define

```
P_K(t) = Σ_{S⊆N} μ(S) t^{|S|}.
```

Por inversión de Möbius, `P_K(1) = Σ_S μ(S) = v(N)`: vale `1` si el sistema global
cierra y `0` si no. Si todas las coaliciones propias cierran y solo falla `N`,
entonces `μ(∅) = 1`, `μ(N) = −1` y todos los demás dividendos se anulan, luego

```
P_K(t) = 1 − t^n.
```

El grado de `P_K` es el **orden de interacción**: `3` para `C_3` y `4` para el
ternario; `0` para `C_4` y el árbol, donde `P_K ≡ 1`. El coeficiente principal
`−1` y la ausencia de términos intermedios son la firma del fallo "solo en el
total".

### 8.4 Forma esférica

> **Teorema 8.2.** Si `v(S) = 1` para todo `S ⊊ N` y `v(N) = 0`, entonces
> `K = ∂Δ^{n−1} ≅ S^{n−2}`. Su clase fundamental en grado `n−2` es un generador
> de `H_{n−2}(K; Q) ≅ Q`.

*Demostración.* `K` contiene todas las caras propias y ninguna de dimensión
`n−1`; es exactamente la frontera del simplex. El `f`-vector es
`f_i = C(n, i+1)` para `0 ≤ i ≤ n−2` y `f_{n−1} = 0`, y la homologación de la
frontera de un simplex es `Q` en grado `n−2` y `0` en los demás. ∎

Así `C_3` realiza `S¹` y el ternario `S²`. La obstrucción no es solo un número:
tiene una clase topológica esencial.

### 8.5 Filtración por aridad

Se introduce la aridad `k` y se resuelve solo con las restricciones de tamaño
`≤ k`. Para `C_3` (aridad 2) la progresión es `1,1,0`; para el ternario (aridad 3)
es `1,1,1,0`. El **umbral** `k*` es la mayor aridad de las restricciones y el
orden vale `k* + 1`. La obstrucción aparece como una transición discreta: por
debajo de `k*` todo subconjunto cierra.

### 8.6 Conservación del grado de libertad

> **Teorema 8.3.** Para los cuatro testigos,
> `dof_algebraico + dof_topologico = 1`, con
> `dof_algebraico = n − rango_Q(A)` y `dof_topologico = b_{n−2}(K)`. Además
> `dof_topologico = 1` exactamente cuando hay obstrucción y
> `Δ = orden_torsión − 1`.

*Demostración.* Si el sistema cierra, `K = Δ^{n−1}` es contráctil, `b_{n−2} = 0`,
y `rango_Q(A) = n − 1` en los testigos consistentes, luego `dof_algebraico = 1`.
Si solo falla `N`, el Teorema 8.2 da `b_{n−2} = 1`, y `rango_Q(A) = n`, luego
`dof_algebraico = 0`. La identidad aritmética se verifica en la tabla de Smith de
cada testigo. ∎

La lectura: el grado de libertad colectivo **no se destruye** al obstruirse;
cambia de realizarse como dirección del espacio de soluciones racionales a
realizarse como clase homológica esencial del complejo de consistencia.

### 8.7 Leyes `H_UNI_8`–`H_UNI_12`

- **H_UNI_8 (Möbius–Euler).** `μ(S) = (−1)^{|S|}(1 − χ(K[S]))` para toda `S`.
- **H_UNI_9 (polinomio).** `P(1) = v(N)`; si solo falla el total, `P = 1 − t^n`.
- **H_UNI_10 (forma).** Si solo falla `N`, `K ≅ S^{n−2}` y su clase fundamental
  en grado `n−2` es la forma de la obstrucción.
- **H_UNI_11 (aridad).** El umbral es la aridad máxima y el orden vale `k* + 1`.
- **H_UNI_12 (conservación).** `dof_algebraico + dof_topologico = 1`, con
  `dof_topologico = 1 ⇔` obstrucción, y `Δ = orden_torsión − 1`.

Estas cinco leyes se comprueban en el bloque `torre_obstruccion`, que es aditivo:
no altera ninguna clave de `v0.1.0` ni de `v0.2.0`.

---

## 9. Persistencia exacta de la consistencia (`v0.4.0`)

`v0.3.0` describió `K` como forma; esta sección lo describe como **progresión**
temporal. El ingrediente es la filtración por tamaño de coalición.

> **Definición 9.1.** Para `m = 0, 1, …, n`, sea
> `K_m = { S ∈ K : |S| ≤ m }`. Como `K` es un complejo, los `K_m` son
> subcomplejos anidados y forman una filtración de `K`.

La homología persistente de `(K_m)` sobre `Q` se calcula con **reducción exacta
por columnas** de la matriz de frontera orientada: se ordenan las caras por
`(tamaño, máscara)` y se reduce cada columna contra las anteriores por su pivote
(mayor índice de fila). Una columna nula es un **nacimiento**; una columna con
pivote `i` pareja la clase nacida en la cara `i` con la cara `j` que la mata. Las
clases nacidas que nunca son pivote de otra columna son **esenciales**. Todo se
hace con `Fraction`; no interviene ningún `float`.

Cada barra es `{grado, nacimiento, muerte, tipo}` con `muerte = None` para las
esenciales. El `grado` es la dimensión homológica y `nacimiento`/`muerte` son
tamaños de coalición. En esta filtración **toda barra finita de grado `i` nace en
`i+1` y muere en `i+2`**.

> **Teorema 9.1 (esencial = Betti).** El número de barras esenciales de grado `i`
> en la filtración `(K_m)` es exactamente `b_i(K)`.

*Demostración.* Para `m = n` la filtración alcanza `K` y su homología persistente
restringida a `∞` es la homología ordinaria; cada clase de `H_i(K; Q)` que no
muere es una barra esencial, y la descomposición en intervalos es única. ∎

> **Teorema 9.2 (obstrucción persistente).** Si solo falla `N`
> (`K = ∂Δ^{n−1} ≅ S^{n−2}`), la obstrucción es una única barra esencial de grado
> `n−2`, nacida en aridad `n−1` y que nunca muere. Los testigos consistentes
> (`K = Δ^{n−1}`) no tienen ninguna barra esencial positiva.

*Demostración.* Por el Teorema 8.2, `H_{n−2}(K) ≅ Q` con clase fundamental nacida
al entrar en la filtración la última coalición propia (tamaño `n−1`); no hay
cara de dimensión `n−1`, luego nada la mata y la barra es esencial. En el simplex
completo `K` es contráctil, `H_i = 0` para `i > 0`, y solo hay una barra esencial
en grado `0`. ∎

> **Teorema 9.3 (escalera binomial).** Si solo falla `N`, las barras finitas de
> grado `i` valen `C(n−1, i+1)` para `0 ≤ i ≤ n−3`, no hay barras finitas de
> grado `n−2`, y cada una nace en `i+1` y muere en `i+2`.

*Demostración.* Los complejos `K_m = ∂Δ^{m−1}` para `m ≤ n−1` son esferas
`S^{m−2}`; cada paso `K_{m−1} → K_m` añade las caras propias de tamaño `m−1`,
creando `C(n−1, m−1)` clases de grado `m−2` que mueren al entrar las caras de
tamaño `m`. Reindexando `i = m−2` se obtiene `C(n−1, i+1)`. ∎

> **Teorema 9.4 (dof y orden).** Sea `e` el número de barras esenciales de grado
> positivo y `d_max` la mayor muerte finita. Entonces `dof_topologico = e`. Para
> los testigos obstruidos uniformes, `orden = d_max + 1 = nacimiento_obstrucción
> + 1`; para los consistentes, `orden = 0`.

*Demostración.* `e` cuenta las clases homológicas esenciales positivas, que por el
Teorema 9.1 son `Σ_{i≥1} b_i`; en los testigos uniformes el Teorema 9.2 da `e = 1`
y el nacimiento `n−1`, mientras `d_max + 1 = n = (n−1)+1`. En el simplex completo
`e = 0` y no se declara orden. ∎

### 9.1 Contraste: dos triángulos disjuntos

La hipótesis *uniforme* (solo falla `N`) es esencial. Sea
`K = ∂Δ² * ∂Δ² ≅ S³`, la unión disjunta de dos triángulos (dos ciclos `C_3`
frustrados sobre `6` vértices). Entonces:

- `b(K) = [1,0,0,1,0,0]` y la igualdad esencial = Betti **sigue valiendo**;
- pero la obstrucción es una barra esencial de grado `3` nacida en aridad `4 = n−2`,
  no en `n−1 = 5`;
- el complejo no es uniforme (fallan las coaliciones totales) y sus finitas no son
  `C(n−1, i+1)`.

Por eso `H_UNI_13` es incondicional, y `H_UNI_14`–`H_UNI_15` se enuncian bajo
`uniforme`. La dualidad de Alexander, que en `v0.4.0` era solo una hipótesis
abierta, se demuestra y se verifica en la sección 10.

### 9.2 Leyes `H_UNI_13`–`H_UNI_16`

- **H_UNI_13 (esencial = Betti).** `#{barras esenciales de grado i} = b_i(K)`.
- **H_UNI_14 (obstrucción esencial única).** Uniforme: una barra esencial positiva
  de grado `n−2`, nacida en `n−1`, `muerte = ∞`; consistente: ninguna.
- **H_UNI_15 (escalera binomial).** Uniforme: finitas de grado `i` iguales a
  `C(n−1, i+1)` (`0 ≤ i ≤ n−3`), ninguna en grado `n−2`.
- **H_UNI_16 (dof y orden).** `dof_topologico = #esenciales positivas`;
  obstruido: `orden = max_muerte_finita + 1 = nacimiento_obstrucción + 1`;
  consistente: `orden = 0`.

Estas cuatro leyes se comprueban en el bloque `persistencia_consistencia`, aditivo:
no altera ninguna clave de `v0.1.0`, `v0.2.0` ni `v0.3.0`.

---

## 10. Dualidad de Alexander, Euler y reparación (`v0.5.0`)

`v0.4.0` miró la obstrucción como una barra; `v0.5.0` la mira desde el complejo
**dual**. Sea `N = [n]` y `K` un complejo simplicial sobre `N`. Se dice que `K`
es **propio** si `∅ ∈ K` y `N ∉ K`.

> **Definición 10.1 (dual de Alexander).** Para `K` propio,
> `K* = { S ⊆ N : N \ S ∉ K }`.

> **Teorema 10.1 (dualidad homológica).** Para todo complejo propio `K` y todo
> grado `i`,
> `H̃_i(K*; Q) ≅ H̃_{n−3−i}(K; Q)`.

*Demostración.* Es la dualidad de Alexander para complejos simpliciales,
aplicada al par `(Δ^{n−1}, K)`. El complemento identifica las cadenas de `K*`
con las cadenas del complemento relativo `Δ^{n−1}/K`, y la sucesión larga del
par desplaza el grado en `n−3`. Sobre `Q` la cohomología coincide con la
homología. ∎

El convenio geométrico es esencial: `K* = {∅}` no es un punto sino el **espacio
vacío**. Por eso `β̃_{−1}({∅}) = 1`, y por eso `C_3` y el ternario, cuyos duales
son `{∅}`, conservan una clase fundamental. La implementación usa
`χ̃(K) = −1 + Σ_i (−1)^i f_i`, válida también para `K = {∅}`.

> **Teorema 10.2 (complemento y facetas).** La aplicación `S ↦ N \ S` biyecta
> las caras minimales no faciales de `K` con las facetas de `K*`.

*Demostración.* `S` es minimal no facial si `S ∉ K` y todo subconjunto propio
de `S` está en `K`. Entonces `N\S ∈ K*`, y para todo `T ⊋ N\S` se tiene
`N\T ⊊ S`, luego `N\T ∈ K` y `T ∉ K*`: `N\S` es maximal en `K*`. Recíprocamente,
toda faceta de `K*` es el complemento de un minimal no facial. ∎

> **Teorema 10.3 (Euler con signo).** Para `K` propio,
> `χ̃(K) = (−1)^{n−1} χ̃(K*)`.

*Demostración.* La característica de Euler reducida es
`χ̃(K) = Σ_i (−1)^i β̃_i(K)`. Por el Teorema 10.1,
`β̃_i(K*) = β̃_{n−3−i}(K)`. Cambiando el índice `j = n−3−i` en la suma de
`χ̃(K*)` aparece el factor `(−1)^{n−1}`; como `(−1)^{n−1}` es su propio inverso,
se obtiene `χ̃(K) = (−1)^{n−1} χ̃(K*)`. ∎

### 10.1 Reparación uniforme y su límite

> **Teorema 10.4 (reparación uniforme).** Si solo falla `N` (es decir,
> `K = ∂Δ^{n−1}`), añadir `N` mata la única barra esencial positiva —grado
> `n−2`, nacida en `n−1`— y crea una barra finita `(n−2, n−1, n)`. El grado de
> libertad topológico baja de `1` a `0`.

*Demostración.* Por el Teorema 9.2 la obstrucción es la clase fundamental de
`S^{n−2}`, esencial. Al añadir `N` el complejo pasa a ser el simplex completo
`Δ^{n−1}`, contráctil: la clase muere y la barra se vuelve finita, con muerte
`n`. El emparejamiento esencial→finita tiene coste `muerte − nacimiento = 1`.
No existe distancia de cuello de botella finita entre una barra esencial y una
finita, así que se registra el coste entero en lugar de una distancia. ∎

> **Contraejemplo 10.1 (dos triángulos).** Sea `K = ∂Δ² * ∂Δ² ≅ S³` sobre
> `n = 6` vértices. Tiene dos caras minimales no faciales, `[3]` y `{3,4,5}`.
> Reparar una sola crea una barra esencial positiva de grado `2` y **aumenta**
> `dof_topologico` de `1` a `2`; no mata la clase de grado `3`. Por eso
> `H_UNI_20` se enuncia solo bajo la hipótesis uniforme.

### 10.2 Leyes `H_UNI_17`–`H_UNI_20`

- **H_UNI_17 (dualidad homológica).** `H̃_i(K*) ≅ H̃_{n−3−i}(K)` para `K` propio;
  `{∅}` cuenta como espacio vacío.
- **H_UNI_18 (complemento y facetas).** `S ↦ N\S` biyecta minimales no faciales
  con facetas de `K*`.
- **H_UNI_19 (Euler con signo).** `χ̃(K) = (−1)^{n−1} χ̃(K*)`.
- **H_UNI_20 (reparación uniforme).** Si solo falla `N`, añadirlo mata la barra
  esencial positiva y crea una finita de coste `1`; `dof 1 → 0`.

Estas cuatro leyes se comprueban en el bloque aditivo `dualidad_alexander`, que
no altera ninguna clave de `v0.1.0`–`v0.4.0`. El contraejemplo se verifica como
parte del mismo bloque.

---

## 11. Álgebra de joins y reparación secuencial (`v0.6.0`)

`v0.5.0` estudió un complejo aislado y su dual. `v0.6.0` estudia cómo se
**componen** dos complejos y cómo cambia la homología cuando se repara un fallo
cada vez.

> **Definición 11.1 (join simplicial).** Para complejos `K_1` sobre `[n_1]` y
> `K_2` sobre `[n_2]`, con vértices disjuntos,
> `K_1 * K_2 = { A ⊔ (B + n_1) : A ∈ K_1, B ∈ K_2 }`
> sobre `[n_1+n_2]`, donde `B + n_1 = { b + n_1 : b ∈ B }`.

El join es asociativo salvo el desplazamiento canónico de vértices y contiene la
cara vacía porque ambos factores la contienen. Su dimensión es
`dim K_1 + dim K_2 + 1`.

> **Teorema 11.1 (Künneth del join, `H_UNI_21`).** Sobre `Q` y para todo grado
> `k`,
> `β̃_k(K_1 * K_2) = Σ_{i+j=k−1} β̃_i(K_1) β̃_j(K_2)`.

*Demostración.* Es la fórmula de Künneth para la homología reducida del join.
Geométricamente, `K_1 * K_2` es la suspensión iterada de `K_1` sobre cada
símplice de `K_2`; algebraicamente, el complejo de cadenas reducido del join es
el producto tensorial desplazado de los complejos de cadenas reducidos. Sobre un
cuerpo, `H̃_{k}(C_1 ⊗ C_2) ≅ ⊕_{i+j=k} H̃_i(C_1) ⊗ H̃_j(C_2)`; el desplazamiento
`k = i+j+1` proviene de la suspensión. ∎

> **Corolario 11.1 (minimales y dof).** Las caras minimales no faciales del join
> son
> `MinNoCaras(K_1 * K_2) = MinNoCaras(K_1) ∪ (MinNoCaras(K_2) + n_1)`.
> Si ambos factores son conexos y no vacíos,
> `dof(K_1 * K_2) = dof(K_1) · dof(K_2)`.

*Demostración.* Un subconjunto `A ⊔ (B+n_1)` es una cara del join exactamente
cuando `A ∈ K_1` y `B ∈ K_2`; por tanto un no-facial es minimal exactamente
cuando lo es uno de sus dos factores y el otro es vacío. Para el `dof`, los
Betti positivos se convolucionan sin cancelación (todos los productos son
enteros no negativos), de modo que la suma de Betti positivos se multiplica.
∎

La segunda parte exige factores conexos: un factor con `β̃_0 > 0` aporta
componentes que el join convierte en suspensiones, y la lectura de `dof` como
suma de Betti positivos deja de coincidir con el producto ingenuo. El bloque
registra esa hipótesis como límite.

### 11.1 Reparación secuencial

> **Teorema 11.2 (reparación secuencial, `H_UNI_22`).** Sea `M` una cara minimal
> no facial de `K`, de tamaño `m ≥ 3`, y sea `K' = K ∪ {M}`. Entonces:
> 1. si la clase `[∂M] ∈ H̃_{m−2}(K)` es nula,
>    `β̃_{m−1}(K') = β̃_{m−1}(K) + 1` y las demás Betti no cambian;
> 2. si `[∂M] ≠ 0`, `β̃_{m−2}(K') = β̃_{m−2}(K) − 1` y las demás Betti no
>    cambian.
>
> Para `m = 2` con `[∂M] ≠ 0` solo baja `β̃_0` en `1`; el `dof` no cambia.

*Demostración.* Como `M` es minimal no facial, `∂M ⊆ K`, de modo que
`K' = K ∪ M` es un complejo y `M` es un símplice pegado por su frontera. La
homología relativa del par `(K', K)` es la de `(M, ∂M)`, que por escisión es
`H̃_q(K', K) ≅ H̃_{q−1}(∂M)`. Para `m ≥ 3`, `∂M ≅ S^{m−2}` y
`H̃_{q−1}(∂M) = Z` solo en `q = m−1`. La sucesión larga exacta del par es
```
… → H̃_{m−1}(K) → H̃_{m−1}(K') → Z → H̃_{m−2}(K) → H̃_{m−2}(K') → 0.
```
Si `[∂M] = 0`, la aplicación `Z → H̃_{m−2}(K)` es nula, luego
`H̃_{m−1}(K') ≅ H̃_{m−1}(K) ⊕ Z` y `H̃_{m−2}` no cambia. Si `[∂M] ≠ 0`, esa
aplicación es inyectiva, luego `β̃_{m−2}` baja en `1` y `H̃_{m−1}` no cambia.
Para `m = 2`, `∂M = S^0` y el grado relativo es `1`; la sucesión exacta da el
enunciado, y como `dof` solo cuenta grados `i ≥ 1`, una arista que une dos
componentes no altera el `dof`. ∎

> **Advertencia 11.1 (`K ∪ {M}` no es un factor reparado).** Añadir una sola
> cara minimal no facial no es completar el join con un símplice. En
> `K = ∂Δ² * ∂Δ² ≅ S³`, el primer paso añade `{0,1,2}` pero no las caras
> `{0,1,2} × B` del join completo; el resultado es `S³ ∨ S²`, con `dof` de `1` a
> `2`, no un espacio contráctil. Completar el factor sería un join con `Δ²`, que
> sí es contráctil. Esta distinción es la razón por la que `H_UNI_22` se enuncia
> paso a paso y no como una reparación global.

> **Teorema 11.3 (identidad del `f`-vector dual, `H_UNI_23`).** Para `K` propio
> sobre `[n]` y `0 ≤ j ≤ n−2`,
> `f_j(K*) + f_{n−2−j}(K) = C(n, j+1)`.

*Demostración.* `f_j(K*)` cuenta los subconjuntos `S ⊆ [n]` de tamaño `j+1`
tales que `S ∈ K*`, es decir, `T = [n]\S ∉ K`. Hay `C(n,j+1)` subconjuntos `S`
de ese tamaño; los que no están en `K*` son exactamente aquellos con `T ∈ K`,
y `T` tiene tamaño `n−j−1`, es decir, dimensión `n−j−2`. Su número es
`f_{n−2−j}(K)`. ∎

El caso `j = n−1` se excluye: `S = [n]` no está nunca en `K*` porque `∅ ∈ K`,
mientras que el miembro derecho valdría `C(n,n) − f_{−1}(K) = 1`.

> **Teorema 11.4 (Euler multiplicativo del join, `H_UNI_24`).** Para factores no
> vacíos,
> `χ̃(K_1 * K_2) = −χ̃(K_1) χ̃(K_2)`,
> y por asociatividad `χ̃(K_1 * K_2 * K_3) = χ̃(K_1) χ̃(K_2) χ̃(K_3)`.

*Demostración.* Por el Teorema 11.1 y la definición de Euler reducida,
```
χ̃(K_1*K_2) = Σ_k (−1)^k β̃_k(K_1*K_2)
            = Σ_{i,j} (−1)^{i+j+1} β̃_i(K_1) β̃_j(K_2)
            = −(Σ_i (−1)^i β̃_i(K_1))(Σ_j (−1)^j β̃_j(K_2))
            = −χ̃(K_1) χ̃(K_2).
```
La iteración usa que el join es asociativo y que `−(−x)(−y) = −xy`. ∎

### 11.2 Testigos y trayectorias

| Join | `n` | `f`-vector | `β̃` | `χ̃` |
|---|---|---|---|---|
| `C_3 * C_3` | 6 | `[6,15,18,9,0,0]` | `[0,0,0,0,1,0,0]` | `−1` |
| `C_3 * C_4` | 7 | `[7,21,34,31,15,3,0]` | `0` | `0` |
| `C_3 * tern` | 7 | `[7,21,34,30,12,0,0]` | `[0,0,0,0,0,1,0,0]` | `1` |
| `tern * tern` | 8 | `[8,28,56,68,48,16,0,0]` | `[0,0,0,0,0,0,1,0,0]` | `−1` |
| `C_4 * C_4` | 8 | `[8,28,56,70,56,28,8,1]` | `0` | `0` |
| `C_3 * C_3 * C_3` | 9 | `[9,36,81,108,81,27,0,0,0]` | `[0,0,0,0,0,0,1,0,0,0]` | `−1` |

La trayectoria de `dof` al añadir los minimales no faciales en orden
`(tamaño, máscara)` es:

| Complejo | `dof` por paso |
|---|---|
| `C_3` | `[1,0]` |
| `tern` | `[1,0]` |
| `dos_triangulos` | `[1,2,3]` |
| `C_3*C_3` | `[1,2,3]` |
| `C_3*C_4` | `[0,1]` |
| `C_3*tern` | `[1,2,3]` |
| `tern*tern` | `[1,2,3]` |
| `C_3*C_3*C_3` | `[1,2,3,4]` |

En `C_3` y `tern` la única cara ausente es `[n]`, su frontera no es nula y la
reparación mata la clase de grado `n−2` (caso 2). En los joins con dos o más
minimales, cada `M` es una esfera `∂M` que ya es frontera, de modo que cada paso
**crea** una clase nueva de grado `m−1` (caso 1) y el `dof` sube en `1`.
`C_3*C_4` es contráctil y su único minimal crea una clase que muere al completar
el simplex; el `dof` pasa de `0` a `1`.

### 11.3 Leyes `H_UNI_21`–`H_UNI_24` y límites

- **H_UNI_21 (Künneth del join).** `β̃_k(K_1*K_2) = Σ_{i+j=k−1} β̃_i β̃_j`;
  minimales aditivos y `dof` multiplicativo para factores conexos.
- **H_UNI_22 (reparación secuencial).** Si `[∂M] = 0`, sube `β̃_{m−1}`; si no,
  baja `β̃_{m−2}`; las demás Betti no cambian.
- **H_UNI_23 (`f`-vector dual).** `f_j(K*) + f_{n−2−j}(K) = C(n,j+1)` para
  `0 ≤ j ≤ n−2` y `K` propio.
- **H_UNI_24 (Euler del join).** `χ̃(K_1*K_2) = −χ̃(K_1)χ̃(K_2)`.

Límites registrados honestamente:

1. `dof` cuenta barras esenciales positivas de la filtración por tamaño; en estos
   testigos coincide con la suma de Betti reducidos positivos, no con un único
   Betti de grado fijo.
2. Cada paso de reparación añade **una sola** cara `M`; no añade las caras
   `M × B` del join completo. Por eso `K ∪ {M}` puede no ser contráctil aunque
   completar el factor sí lo sea.
3. `H_UNI_21` se verifica sobre `Q` y en los testigos listados; no se afirma nada
   sobre torsión.
4. `H_UNI_23` exige `K` propio; los símplices completos se registran como no
   aplicables.
5. `H_UNI_24` exige factores no vacíos; el join con el complejo vacío queda fuera
   del enunciado.

Estas cuatro leyes viven en el bloque aditivo
`joins_y_reparacion_secuencial`, que no altera ninguna clave de
`v0.1.0`–`v0.5.0`.

---

## 12. Homología entera, `h`-vector y dualidad entera (`v0.7.0`)

`v0.6.0` trabajó sobre un cuerpo. `v0.7.0` baja a `Z`: calcula la torsión con la
forma normal de Smith, traduce el `f`-vector a un `h`-vector y afina la dualidad
de Alexander a coeficientes enteros. La diferencia no es cosmética: `RP²` tiene
todos los Betti reducidos nulos y, sin embargo, un `Z/2` en grado `1`.

### 12.1 Torsión de Smith

> **Teorema 12.1 (homología entera vía Smith, `H_UNI_25`).** Sea `K` un complejo
> simplicial finito y `∂_{k+1} : C_{k+1} → C_k` su frontera. Entonces
> ```
> H_k(K; Z) ≅ Z^{β_k} ⊕ (⊕_{d ∈ T_k} Z/d),
> ```
> donde `T_k` son los factores invariantes de Smith de `∂_{k+1}` mayores que
> `1`, y
> ```
> β̃_k = f_k − rango ∂_k − rango ∂_{k+1} − δ_{k,0}.
> ```
> Además `χ̃ = Σ_k (−1)^k β̃_k`.

*Demostración.* Los grupos de cadenas son libres y finitamente generados. La
forma normal de Smith `D = U ∂_{k+1} V` descompone `∂_{k+1}` en copias
`d_i : Z → Z`; el cociente `ker ∂_k / im ∂_{k+1}` es libre de rango
`dim ker ∂_k − rango ∂_{k+1}` y añade un sumando `Z/d_i` por cada `d_i > 1`.
El rango del núcleo es `f_k − rango ∂_k`, de donde sale la fórmula de `β̃`
con la corrección `δ_{k,0}` del grado `−1`. La identidad de Euler es la suma
alternada de los rangos. ∎

El testigo decisivo es `RP²` con la triangulación minimal de `n = 6` vértices
y `10` triángulos. Es autodual, `f = [6,15,10]`, `β̃_k = 0` para todo `k` y
`T_1 = [2]`; la forma de Smith de `∂_2` tiene un factor `2`. Ningún cálculo
racional puede detectarlo.

### 12.2 `h`-vector, inversión y Dehn–Sommerville

> **Definición 12.1 (`h`-vector).** Con `D = dim K + 1` y la convención
> `f_{−1} = 1`, se define
> ```
> h_i = Σ_{j=0}^{i} (−1)^{i−j} C(D−j, i−j) f_{j−1},    0 ≤ i ≤ D.
> ```

> **Teorema 12.2 (`h`-vector, `H_UNI_26`).** La transformación anterior es
> invertible:
> ```
> f_{j−1} = Σ_{i=0}^{j} C(D−i, j−i) h_i,
> ```
> y cumple
> ```
> Σ_{i=0}^{D} h_i = f_dim,
> Σ_{i=0}^{D} (−1)^i h_i = Σ_{j=0}^{D} (−1)^j 2^{D−j} f_{j−1}.
> ```
> La simetría de Dehn–Sommerville `h_i = h_{D−i}` solo se afirma para esferas
> trianguladas.

*Demostración.* La inversión es la inversión binomial estándar: al sustituir
`h_i` en el miembro derecho, el coeficiente de `f_{j−1}` es
`Σ_{i=j}^{k} (−1)^{i−j} C(D−j, i−j) C(D−i, k−i)`, que vale `δ_{j,k}`. La suma
`Σ_i h_i` es el caso `j = D` de la inversión, pues `C(D−i, D−i) = 1`. Para la
evaluación en `−1`, se intercambian las sumas y se usa
`Σ_{k=0}^{D−j} (−1)^k C(D−j,k) = 0` salvo cuando `D−j = 0`; queda
`Σ_j (−1)^j 2^{D−j} f_{j−1}`. ∎

> **Contraejemplo 12.1 (la identidad ingenua de Euler es falsa).** Para `RP²`,
> `D = 3`, `f = [6,15,10]`, `h = [1,3,6,0]` y `χ̃ = 0`. Pero
> `Σ_i (−1)^i h_i = 1 − 3 + 6 = 4 ≠ 0`. La identidad correcta es la del
> Teorema 12.2, que da `8 − 24 + 30 − 10 = 4`. La simetría también falla:
> `h ≠ reverse(h)`.

El `h`-vector revela lo que el `f`-vector esconde. Las esferas de los testigos
(`C_3`, el ternario, `C_3*C_3`, `C_3*tern`, `C_3*C_3*C_3`) dan vectores
simétricos; `RP²` y el simplex completo rompen la simetría.

### 12.3 Mayer–Vietoris de la reparación con torsión

> **Teorema 12.3 (`H_UNI_27`).** Sea `M` una cara minimal no facial de `K`, de
> tamaño `m ≥ 3`, y sea `t` el orden de la clase `[∂M]` en `H_{m−2}(K; Z)`. Al
> reparar `K' = K ∪ {M}`:
> 1. si `t = 1`, `β̃_{m−1}(K') = β̃_{m−1}(K) + 1` y `T(K') = T(K)`;
> 2. si `t = ∞`, `β̃_{m−2}(K') = β̃_{m−2}(K) − 1` y `T(K') = T(K)`;
> 3. si `1 < t < ∞`, `β̃_{m−1}(K') = β̃_{m−1}(K) + 1` y
>    `T_{m−2}(K') = T_{m−2}(K) \ {t}`.
>
> Las demás Betti y factores de torsión no cambian.

*Demostración.* Como `M` es minimal no facial, `∂M ⊆ K`, y `(K', K)` es un par
con cociente `(M, ∂M)`, que por escisión tiene la homología de `(D^m, S^{m−1})`:
`H_q(K',K) = Z` en `q = m` y `0` en otro caso. La sucesión larga exacta del par
es
```
… → H_{m−1}(K) → H_{m−1}(K') → Z → H_{m−2}(K) → H_{m−2}(K') → 0.
```
La aplicación `Z → H_{m−2}(K)` envía el generador a `[∂M]`. Si `t = 1` es
nula, y `H_{m−1}(K') ≅ H_{m−1}(K) ⊕ Z`. Si `t = ∞`, es inyectiva y
`H_{m−2}(K') ≅ H_{m−2}(K)/Z`, sin torsión nueva. Si `1 < t < ∞`, la imagen es
el subgrupo cíclico de orden `t`, de modo que `H_{m−1}` gana un `Z` y
`H_{m−2}` pierde exactamente el sumando `Z/t`. ∎

Este teorema **corrige** `H_UNI_22`: la versión racional solo veía si `[∂M]` era
nula o no, y no distinguía el caso de torsión finita, que crea una clase y
destruye un `Z/t` a la vez. La trayectoria de `RP²` lo ejemplifica: el primer
paso tiene `t = 2` y los nueve siguientes son `frontera_nula`. Para `m = 2`
(arista) vale el enunciado de `H_UNI_22`: solo cambia `β̃_0` y el `dof` no
cambia.

### 12.4 Dualidad de Alexander entera

> **Teorema 12.4 (dualidad entera, `H_UNI_28`).** Para `K` propio sobre `[n]`,
> ```
> β̃_i(K*) = β̃_{n−3−i}(K),       T_i(K*) ≅ T_{n−4−i}(K).
> ```

*Demostración.* La dualidad de Alexander da `H̃_i(K*) ≅ H̃^{n−3−i}(K)`. Los
coeficientes universales descomponen la cohomología como
`H̃^{q}(K) ≅ libre(H̃_q(K)) ⊕ torsión(H̃_{q−1}(K))`. Igualando la parte libre y
la de torsión se obtienen los dos corrimientos: `n−3−i` para la parte libre y
`n−4−i` para la torsión. ∎

El segundo corrimiento es el punto delicado. `RP²` es autodual (`K* = K`) y
tiene `T_1 = [2]`; la fórmula exige `T_1(K*) = T_{6−4−1}(K) = T_1(K)`, que se
cumple, mientras que usar el corrimiento de la parte libre daría
`T_{6−3−1} = T_2`, nulo. Ese es exactamente el error que la versión racional no
podía detectar.

### 12.5 Testigos y límites

| Testigo | `n` | `β̃` | `T` | `h` |
|---|---|---|---|---|
| `C_3` | 3 | `[0,0,1,0]` | trivial | `[1,1,1]` |
| `C_4` | 4 | `0` | trivial | `[1,0,0,0,0]` |
| `tern` | 4 | `[0,0,0,1,0]` | trivial | `[1,1,1,1]` |
| `dos_triangulos` | 6 | `[0,0,0,0,1,0,0]` | trivial | `[1,2,3,2,1]` |
| `C_3*C_3` | 6 | `[0,0,0,0,1,0,0]` | trivial | `[1,2,3,2,1]` |
| `C_3*tern` | 7 | `[0,0,0,0,0,1,0,0]` | trivial | `[1,2,3,3,2,1]` |
| `C_3*C_3*C_3` | 9 | `[0,0,0,0,0,0,1,0,0,0]` | trivial | `[1,3,6,7,6,3,1]` |
| `RP²` | 6 | `0` | `T_1 = [2]` | `[1,3,6,0]` |

Límites registrados honestamente:

1. `T_k` se lee de `∂_{k+1}`; en cohomología los coeficientes universales
   desplazan la torsión un grado. No se mezclan ambas convenciones.
2. La convención `D = dim K + 1`, `f_{−1} = 1` es obligatoria; cambiarla rompe
   la inversión y la suma.
3. Dehn–Sommerville solo se afirma para esferas; `RP²` y el simplex completo son
   contraejemplos de la simetría.
4. La dualidad usa `n−3−i` para la parte libre y `n−4−i` para la torsión; usar
   el mismo corrimiento es incorrecto.
5. Cada paso de reparación añade **una sola** cara minimal no facial. Al añadir
   las diez caras que faltan en `RP²` el resultado es el `2`-esqueleto de `Δ⁵`,
   con `β̃_2 = 10`, no un complejo contráctil.
6. Las leyes se verifican en los ocho testigos listados; no se enuncia un
   teorema universal sobre la torsión de cualquier complejo.

Estas cuatro leyes viven en el bloque aditivo `torsion_y_h_vector_dual`, que no
altera ninguna clave de `v0.1.0`–`v0.6.0`.

---

## 13. Cohomología entera, conmutatividad y `h`-polinomio (`v0.8.0`)

`v0.7.0` dejó dos cuestiones abiertas. Primera: la homología entera y la
dualidad de Alexander usaban corrimientos distintos para la parte libre y la
torsión, y no se había probado que reparar una cara conmutara con dualizar.
Segunda: la torsión se leía de la homología, pero los coeficientes universales
la desplazan un grado en cohomología. `v0.8.0` resuelve ambas y añade el álgebra
del `h`-polinomio. Todo se calcula con `int` y `Fraction`; cero `float`, cero
red, cero reloj.

### 13.1 Conmutatividad reparación–Alexander

> **Teorema 13.1 (`H_UNI_29`).** Sea `K` un complejo simplicial propio sobre
> `N = [n]`, sea `M` una cara minimal no facial de `K` y sea
> `F = N \ M`. Entonces `F` es una faceta de `K*` y
> ```
> (K ∪ {M})*  =  K* \ {F}.
> ```
> Es decir, reparar `K` y dualizar conmuta con dualizar y borrar la faceta
> complementaria. Si `K ∪ {M}` sigue siendo propio, la dualidad de Alexander
> entera
> ```
> β̃_i((K ∪ {M})*) = β̃_{n−3−i}(K ∪ {M}),
> T_i((K ∪ {M})*) ≅ T_{n−4−i}(K ∪ {M})
> ```
> se cumple con los mismos dos corrimientos.

*Demostración.* El dual de Alexander es
`K* = {N \ S : S ∉ K}`. Como `M` es minimal no facial, todos los subconjuntos
propios de `M` están en `K`, de modo que `F = N \ M` es una faceta de `K*`.
Añadir `M` a `K` equivale a declarar facial `M`, y por definición eso elimina
exactamente `N \ M = F` de `K*`; ningún otro conjunto cambia. La segunda parte
es el Teorema 7.2 aplicado al complejo reparado. ∎

El auditor recorre las caras minimales no faciales de los ocho testigos. En
`RP²` hay diez, y los diez pasos conmutan; en `C_3 * C_3 * C_3` hay tres. El
simplex completo (`ciclo_4_consistente`) no tiene dual y se registra como no
aplicable, no como fallo.

### 13.2 Cohomología entera por coeficientes universales

> **Teorema 13.2 (coeficientes universales, `H_UNI_30`).** Para todo complejo
> simplicial finito `K` y todo `k ≥ 0`,
> ```
> H^k(K; Z)  ≅  libre(H_k(K; Z)) ⊕ torsion(H_{k−1}(K; Z)).
> ```
> En particular la parte libre se copia del mismo grado y la torsión sube un
> grado; para `k = 0` el término de torsión es nulo.

*Demostración.* Es el teorema de coeficientes universales para el complejo de
cocadenas `Hom(C_•(K), Z)`. Como `C_k(K)` es libre y finitamente generado, el
término `Ext^1(H_{k−1}(K), Z)` es la torsión de `H_{k−1}(K)`, y
`Hom(H_k(K), Z)` es su parte libre. El cálculo directo de
`H^k = ker δ^k / im δ^{k−1}` con la forma de Smith de las cofronteras enteras
reproduce la descomposición. ∎

`RP²` es el testigo decisivo: `H_1 = Z/2`, `H^1 = 0` y `H^2 = Z/2`. Copiar la
torsión en el mismo grado produciría `H^1 = Z/2` y contradiría el cálculo
directo. El bloque compara grado a grado la cohomología observada con la
predicción UCT, comprueba la característica de Euler de ambas descripciones y
exige que solo `RP²` tenga torsión.

### 13.3 Álgebra del `h`-polinomio

> **Teorema 13.3 (`H_UNI_31`).** Sean `K` y `L` complejos simpliciales sobre
> conjuntos de vértices disjuntos y sea `K * L` su join. Con
> `h_K(t) = Σ_i h_i(K) t^i`,
> ```
> h_{K*L}(t)  =  h_K(t) · h_L(t).
> ```
> El complejo `{∅}` (un solo vértice, sin caras propias) es la unidad:
> `h_{K*{∅}} = h_K`. Para esferas trianguladas el polinomio es palindrómico,
> `h(t) = t^D h(1/t)`, con `D = dim K + 1`.

*Demostración.* El join multiplica los `f`-polinomios: todo simplex de `K * L`
es la unión de un simplex de `K` y otro de `L`, luego
`f_{K*L}(t) = f_K(t) f_L(t)` en la variable `t = x − 1`. La transformación
`f ↦ h` viene dada por
```
h(t) = (1−t)^D f(t/(1−t)),
```
que es multiplicativa; al ser `D` aditivo bajo el join, conmuta con el
producto. La unidad es inmediata y la palindromía es Dehn–Sommerville para
esferas. ∎

El auditor verifica la unidad, los seis joins canónicos (`C_3*C_3`,
`C_3*C_4`, `C_3*tern`, `tern*tern`, `C_4*C_4`, `C_3*C_3*C_3`), la evaluación
`h(1) = f_dim`, la inversión exacta y la evaluación en `−1`. Las esferas dan
polinomios simétricos; los complejos contráctiles y `RP²` los rompen.

### 13.4 Cierre de coherencia

> **Teorema 13.4 (`H_UNI_32`).** En los ocho testigos de `v0.7.0` y los seis
> joins canónicos, las tres leyes anteriores son mutuamente coherentes:
> 1. la cohomología calculada coincide con la predicción UCT;
> 2. la reparación conmuta con la dualidad de Alexander;
> 3. el `h`-polinomio es multiplicativo bajo el join;
> 4. en `RP²`, la torsión `T_1 = Z/2` de la homología y la clase
>    `H^2 = Z/2` de la cohomología son el mismo `Z/2`, visto con un grado de
>    desplazamiento.

*Demostración.* (1)–(3) son los Teoremas 13.2, 13.1 y 13.3. Para (4), el
cálculo directo de `H^2(RP²)` da `ker δ^2 / im δ^1 = Z/2`; la predicción UCT
da `torsion(H_1) = Z/2`. Ambos grupos tienen orden `2` y la aplicación
`Ext^1` es un isomorfismo en este caso. ∎

Los límites quedan registrados: la cohomología es no reducida y se calcula para
`k ≥ 0`; la torsión se desplaza un grado y no se copia; la dualidad solo se
contrasta cuando el complejo reparado sigue siendo propio; la multiplicatividad
se afirma para el join y no para un producto arbitrario; y las leyes se
verifican en testigos finitos, no como teorema universal.

Estas cuatro leyes viven en el bloque aditivo `cohomologia_uct_y_h_algebra`, que
no altera ninguna clave de `v0.1.0`–`v0.7.0`.

---

## 14. Ideal de Stanley–Reisner, Reisner y Morse discreto dual (`v0.9.0`)

`v0.8.0` cerró el álgebra de la cohomología. `v0.9.0` mira el mismo complejo
desde dos ángulos nuevos: como cociente de polinomios —el ideal de
Stanley–Reisner— y como complejo de Morse discreto. Las cuatro leyes cierran el
círculo entre combinatoria, Cohen–Macaulay y celdas críticas. Todo se calcula
con `int` y `Fraction`; cero `float`, cero red, cero reloj.

### 14.1 Ideal de Stanley–Reisner e identidad de Hilbert–Poincaré

> **Teorema 14.1 (`H_UNI_33`).** Sea `K` un complejo simplicial sobre
> `N = [n]` con caras minimales no faciales `M_1, …, M_r`. Entonces
> ```
> I_K = (x_{M_1}, …, x_{M_r}),        x_M = ∏_{i∈M} x_i
> ```
> es un ideal monomial squarefree, y los monomios cuyo soporte es una cara de
> `K` forman una base de `S/I_K`. Con `D = dim K + 1` y `h = (h_0,…,h_D)` el
> `h`-vector de Stanley–Reisner,
> ```
> dim (S/I_K)_j  =  Σ_i h_i · C(D + j − i − 1, j − i).
> ```

*Demostración.* Un monomio `x^a` pertenece a `I_K` si y solo si su soporte
contiene alguna `M_l`. Por tanto una base del cociente son los monomios
squarefree cuyo soporte no contiene ninguna cara minimal no facial, es decir,
cuyo soporte es una cara de `K`. La fórmula de la dimensión es la identidad de
Hilbert–Poincaré de Stanley–Reisner, con `h` obtenido de la transformación
`h(t) = (1−t)^D f(t/(1−t))`. ∎

El auditor construye `I_K` a partir de las caras minimales no faciales, comprueba
que ningún generador es facial y recalcula la dimensión de cada grado contando
monomios uno a uno. Después compara con la fórmula para todo `0 ≤ j ≤ n + 2`,
sin series truncadas ni denominadores racionales. Los ocho testigos pasan; el
simplex completo tiene `I_K = 0` y `h = (1,0,…,0)`.

| Testigo | `D` | generadores | `h` |
|---|---|---|---|
| `ciclo_3_frustrado` | 2 | 1 | `[1,1,1]` |
| `ciclo_4_consistente` | 4 | 0 | `[1,0,0,0,0]` |
| `hipergrafo_ternario` | 3 | 1 | `[1,1,1,1]` |
| `dos_triangulos` | 4 | 2 | `[1,2,3,2,1]` |
| `C_3 * C_3` | 4 | 2 | `[1,2,3,2,1]` |
| `C_3 * tern` | 5 | 2 | `[1,2,3,3,2,1]` |
| `C_3 * C_3 * C_3` | 6 | 3 | `[1,3,6,7,6,3,1]` |
| `RP²` | 3 | 10 | `[1,3,6,0]` |

### 14.2 Criterio de Reisner y clasificación flag

> **Teorema 14.2 (`H_UNI_34`).** `K` es Cohen–Macaulay sobre un cuerpo `F` si y
> solo si, para toda cara `F ∈ K`, el link
> ```
> link_K(F) = { G ∈ K : G ∩ F = ∅,  G ∪ F ∈ K }
> ```
> cumple `H̃_i(link_K(F); F) = 0` para todo `i < dim link_K(F)`. Además, `K` es
> **flag** si y solo si todas sus caras minimales no faciales tienen tamaño
> `≤ 2`.

*Demostración.* El criterio de Reisner es el teorema de caracterización
homológica de los complejos Cohen–Macaulay: la profundidad del anillo
`F[x_1,…,x_n]/I_K` coincide con su dimensión si y solo si todos los links son
acíclicos en los grados inferiores a su dimensión. La caracterización flag es la
del complejo de bandera: las únicas obstrucciones permitidas son pares de
vértices no unidos. ∎

El auditor recorre todas las caras de cada testigo y calcula la homología de su
link sobre `Q`, `F_2` y `F_3` con la forma de Smith exacta. En los ocho testigos
el resultado es Cohen–Macaulay sobre `Q` y `F_3`; `RP²` falla únicamente sobre
`F_2`, donde el link de la cara vacía tiene `H̃_1 = F_2` en grado `1`. La
clasificación flag se contrasta con la aridad máxima de los generadores: solo
`ciclo_4_consistente` es flag, por vacuidad; los demás tienen aridad `≥ 3`.

### 14.3 Morse discreto de Forman

> **Teorema 14.3 (`H_UNI_35`).** El emparejamiento canónico recorre las caras no
> vacías por `(dimensión, máscara)` creciente y empareja cada cara libre `S` de
> dimensión `k ≥ 1` con la faceta libre `T = S \ {v}` de máscara máxima. En los
> ocho testigos el emparejamiento es válido y acíclico. Su vector de celdas
> críticas `c` satisface
> ```
> c_k ≥ β_k(K; Q),        Σ_k (−1)^k c_k = Σ_k (−1)^k f_k,
> ```
> y coincide con los Betti racionales salvo en `RP²`, donde vale `(1,1,1)` y
> coincide con los Betti sobre `F_2`.

*Demostración.* La validez es inmediata: cada par `(T,S)` cumple
`T ⊂ S`, `dim S = dim T + 1` y ambas caras son libres. La aciclicidad se
comprueba con el criterio de `V`-caminos de Forman: el inferior del par
siguiente debe ser una faceta del superior del par actual. El vector crítico
hereda las desigualdades de Morse y la identidad de Euler del complejo; la
coincidencia con los Betti racionales es el teorema de Morse para homología
sobre un cuerpo, y `RP²` exhibe la dependencia del cuerpo. ∎

| Testigo | `c` | `c̃` |
|---|---|---|
| `ciclo_3_frustrado` | `[1,1,0]` | `[0,0,1,0]` |
| `ciclo_4_consistente` | `[1,0,0,0]` | `[0,0,0,0,0]` |
| `hipergrafo_ternario` | `[1,0,1,0]` | `[0,0,0,1,0]` |
| `dos_triangulos` | `[1,0,0,1,0,0]` | `[0,0,0,0,1,0,0]` |
| `C_3 * C_3` | `[1,0,0,1,0,0]` | `[0,0,0,0,1,0,0]` |
| `C_3 * tern` | `[1,0,0,0,1,0,0]` | `[0,0,0,0,0,1,0,0]` |
| `C_3 * C_3 * C_3` | `[1,0,0,0,0,1,0,0,0]` | `[0,0,0,0,0,0,1,0,0,0]` |
| `RP²` | `[1,1,1,0,0,0]` | `[0,0,1,1,0,0,0]` |

### 14.4 Dualidad Morse–Alexander y cierre

> **Teorema 14.4 (`H_UNI_36`).** Sea `K` un complejo propio sobre `N = [n]` y
> `K* = {N \ S : S ∉ K}` su dual de Alexander. Con el vector crítico reducido
> `c̃` —índice `0` para el grado `−1`, y `c̃_0 = c_0 − 1` para complejos no
> vacíos—, para todo grado `k` se cumple
> ```
> c̃_k(K)  =  c̃_{n−3−k}(K*).
> ```

*Demostración.* La dualidad de Alexander intercambia las caras de `K` de
dimensión `i` con las de `K*` de dimensión `n−2−i`, de modo que los vectores
`f` se invierten y los Betti reducidos se desplazan `n−3`. El emparejamiento de
Morse canónico es compatible con ese desplazamiento en los siete testigos
propios; el cálculo de `K` y el de `K*` se hace de forma independiente y se
comparan los vectores reducidos grado a grado. En `RP²`, que es autodual, el
desplazamiento reproduce el mismo vector. ∎

La ley de cierre reúne las cuatro: la identidad de Hilbert–Poincaré vale hasta
`n + 2`, Reisner clasifica los ocho testigos y detecta la dependencia del cuerpo
en `RP²`, el campo de Morse canónico es acíclico con el vector crítico esperado,
y la dualidad se lee en los vectores reducidos con el corrimiento `n − 3`.

Los límites quedan registrados: la serie de Hilbert se verifica truncada en
`N = n + 2`; Reisner solo se evalúa sobre `Q`, `F_2` y `F_3`; no se construye la
matriz diferencial del complejo de Morse ni se calculan `V`-caminos ponderados;
la dualidad se contrasta en los vectores críticos, no como isomorfismo de pares;
y todo se comprueba en los ocho testigos de `v0.7.0`, no como teorema universal.

Estas cuatro leyes viven en el bloque aditivo `stanley_reisner_y_morse`, que no
altera ninguna clave de `v0.1.0`–`v0.8.0`.

---

## 15. Fórmula de Hochster, complejo de Morse y longitud de copa (`v0.10.0`)

La capa `v0.10.0` cierra el paso de la homología combinatoria a la **resolución
libre minimal** y a la **categoría de Lusternik–Schnirelmann**. Trabaja sobre los
cinco testigos propios de esta capa: `C_3` (`ciclo_3_frustrado`), la esfera
`∂Δ³` (`esfera_2`), el join `C_3 * C_3`, `RP²` y el **toro minimal** `T²` de 7
vértices y 14 triángulos. Todo se calcula con `int` y `Fraction`.

### 15.1 Teorema 15.1 (fórmula de Hochster y Betti bigraduados)

Sea `S = k[x_1,…,x_n]` e `I_K` el ideal de Stanley–Reisner de `K`. Entonces

```
β_{i,j}(S / I_K)
    = Σ_{W ⊆ [n], |W| = j} dim_k H̃_{j−i−1}(K_W; k),
```

donde `K_W` es el subcomplejo inducido por `W`. La suma **incluye `W = ∅`**
(`j = 0`), que aporta `β_{0,0} = 1`; sin ese término la resolución no empieza en
`F_0 = S` y la identidad de Hilbert falla. La **profundidad proyectiva** es

```
pdim(S / I_K) = max { i : β_{i,j}(S / I_K) ≠ 0 }.
```

La implementación evalúa la tabla sobre `Q`, `F_2` y `F_3` y contrasta

```
Σ_{i,j} (−1)^i β_{i,j} t^j = (1 − t)^{n−d−1} h(t),
```

con `d = dim K` y `h` el `h`-vector de Stanley–Reisner. Las tablas exactas
`(i, j, β)` son:

```
C_3:        (0,0,1), (1,3,1)                                   pdim 1
∂Δ³:        (0,0,1), (1,4,1)                                   pdim 1
C_3 * C_3:  (0,0,1), (1,3,2), (2,6,1)                          pdim 2
RP² (Q):    (0,0,1), (1,3,10), (2,4,15), (3,5,6)               pdim 3
RP² (F_2):  las anteriores más (3,6,1), (4,6,1)                pdim 4
RP² (F_3):  igual que Q                                         pdim 3
T²:         (0,0,1), (1,3,21), (2,4,49), (3,5,42),
            (4,6,14), (4,7,1), (5,7,2)                          pdim 5
```

El toro es el único testigo con `pdim` mayor que la dimensión del complejo:
`dim T² = 2` y `pdim T² = 5`, señal de que `S / I_{T²}` no es Cohen–Macaulay.
`RP²` depende del cuerpo: sobre `F_2` aparecen dos Betti extra y `pdim` sube de
3 a 4; sobre `Q` y `F_3` la tabla es la misma. La identidad de Hilbert es
`True` en los quince pares (testigo, cuerpo).

### 15.2 Teorema 15.2 (complejo diferencial de Morse)

Con el emparejamiento canónico de `v0.9.0`, un **V-camino** alterna bajadas
`S → T` (con `T` faceta de `S`) y subidas `T → V(T)`. El diferencial de Morse
entre celdas críticas es

```
d_M(A) = Σ_{caminos A → B} (−1)^{bajadas}
         × Π_{pasos} incidencia(paso),
```

donde la incidencia de una bajada es el signo de la faceta eliminada en el orden
de vértices. Se verifica exactamente que `d_M² = 0` y que la homología del
complejo de Morse, calculada por la forma de Smith entera, coincide con
`H_*(K; Z)`. Los vectores críticos y las homologías son:

```
C_3:        vector [1,1,0]        H_* [0,0,1,0]        sin torsión
∂Δ³:        vector [1,0,1,0]      H_* [0,0,0,1,0]      sin torsión
C_3 * C_3:  vector [1,0,0,1,0,0]  H_* [0,0,0,0,1,0,0]  sin torsión
RP²:        vector [1,1,1,0,0,0]  H_* [0,0,0,0,0,0,0]  torsión Z/2 en grado 2
T²:         vector [1,2,1,0,0,0,0] H_* [0,0,2,1,0,0,0,0] sin torsión
```

En `RP²` las matrices son

```
d_1 = [[0]],      d_2 = [[2]],
```

de modo que la torsión `Z/2` es un diferencial que se anula módulo 2: `d_2` es
inyectiva sobre `Z` y nula sobre `F_2`. La característica de Euler del complejo
de Morse coincide con la de `K` en los cinco testigos.

### 15.3 Teorema 15.3 (producto copa y cota de Lusternik–Schnirelmann)

Se construye el complejo de cocadenas simplicial con el producto copa de
Alexander–Whitney

```
(a ⌣ b)(σ) = a(σ[0..p]) · b(σ[p..p+q]),
```

se calcula una base exacta de `H^p(K; k)` y se define

```
cup_p(K) = max { L : existen clases positivas
                 α_1,…,α_L con α_1 ⌣ … ⌣ α_L ≠ 0 }.
```

Entonces

```
cat(K) ≥ max_p cup_p(K),
```

donde `cat(K)` es la categoría de Lusternik–Schnirelmann. La capa **enuncia** la
cota y contrasta `0 ≤ cup_p(K) ≤ dim K`; no calcula `cat(K)`. Los valores
exactos son:

```
C_3:   cup_Q = 1,  cup_{F_2} = 1,  cup_{F_3} = 1
∂Δ³:   cup_Q = 1,  cup_{F_2} = 1,  cup_{F_3} = 1
C_3*C_3: cup_Q = 1, cup_{F_2} = 1, cup_{F_3} = 1
RP²:   cup_Q = 0,  cup_{F_2} = 2,  cup_{F_3} = 0
T²:    cup_Q = 2,  cup_{F_2} = 2,  cup_{F_3} = 2
```

`RP²` es el testigo que separa cuerpos: sobre `Q` y `F_3` la cohomología
reducida positiva es nula y la longitud de copa es 0; sobre `F_2`, `a ⌣ a ≠ 0`
para la clase de `H^1` y la longitud es 2. El toro tiene dos clases de grado 1 y
una de grado 2; el producto de las dos primeras es no nulo y da longitud 2 en
los tres cuerpos.

### 15.4 Teorema 15.4 (cierre aditivo y verificación autónoma)

El bloque `hochster_morse_complejo_y_ls` solo **añade** claves al recibo: no
reescribe ningún bloque de `v0.1.0`–`v0.9.0`, sus tres secciones (`hochster`,
`morse`, `copa`) cubren exactamente los mismos cinco testigos, no contiene
`float` ni rutas absolutas y las leyes `H_UNI_37`, `H_UNI_38` y `H_UNI_39` se
cumplen. Estas cuatro leyes son:

- `H_UNI_37`: fórmula de Hochster, Betti bigraduados y `pdim`;
- `H_UNI_38`: diferencial de Morse por V-caminos y homología entera;
- `H_UNI_39`: producto copa y cota `cat(K) ≥ max_p cup_p(K)`;
- `H_UNI_40`: cierre aditivo y verificación estructural exacta.

Límites registrados: la fórmula de Hochster se evalúa sobre `Q`, `F_2` y `F_3`,
no sobre cuerpos arbitrarios; no se construye la resolución libre minimal
completa; el diferencial se calcula por los V-caminos del emparejamiento
canónico, no sobre todos los campos de Morse; `cat(K)` no se calcula; y las
cuatro leyes se verifican en cinco testigos, con el toro minimal de 7 vértices y
14 triángulos.

---

## 16. Auslander–Buchsbaum, Terai, colapso de Whitehead y UCT (`v0.11.0`)

La capa `v0.11.0` cierra el paso de la homología combinatoria a la **profundidad**
del anillo de Stanley–Reisner, a la **colapsabilidad** de Whitehead y a la
relación entre homología entera y homología módulo `p`. Trabaja sobre los cinco
testigos de `v0.10.0` y añade la bola sólida `Δ³` (4 vértices, 15 caras no
vacías) para el colapso. Todo es `int` puro: cero `float`, cero red, cero reloj.

### 16.1 Teorema 16.1 (Auslander–Buchsbaum y dualidad de Terai)

Sea `S = k[x_1,…,x_n]`, `I_K` el ideal de Stanley–Reisner y `d = dim K`. La
fórmula de **Auslander–Buchsbaum** para el anillo de Stanley–Reisner es

```
depth(S / I_K) + pdim(S / I_K) = n,
```

donde `pdim` es la profundidad proyectiva de `v0.10.0`. Se define la
**deficiencia de Cohen–Macaulay**

```
δ_CM = (d + 1) − depth(S / I_K),
```

de modo que `K` es Cohen–Macaulay sobre `k` si y solo si `δ_CM = 0`. La
**regularidad** del anillo y del ideal son

```
reg_k(k[K]) = max { j − i : β_{i,j}(S / I_K) ≠ 0 },
reg_k(I_K)  = reg_k(k[K]) + 1.
```

La **dualidad de Terai** afirma

```
pdim(S / I_K) = reg_k(I_{K*}),
```

con `K* = { S : [n] \ S ∉ K }` el dual de Alexander. La implementación certifica
también la forma simétrica `pdim(S / I_{K*}) = reg_k(I_K)`. Las tablas exactas
por testigo y cuerpo son:

```
testigo            d  n   pdim Q/F_2/F_3   depth Q/F_2/F_3   δ_CM Q/F_2/F_3
C_3                1  3   1/1/1             2/2/2             0/0/0
∂Δ³                2  4   1/1/1             3/3/3             0/0/0
C_3 * C_3          3  6   2/2/2             4/4/4             0/0/0
RP²                2  6   3/4/3             3/2/3             0/1/0
T²                 2  7   5/5/5             2/2/2             1/1/1

testigo            reg_k(K) Q/F_2/F_3   reg_k(I_K) Q/F_2/F_3   pdim(K*) Q/F_2/F_3
C_3                2/2/2                3/3/3                  3/3/3
∂Δ³                3/3/3                4/4/4                  4/4/4
C_3 * C_3          4/4/4                5/5/5                  5/5/5
RP²                2/3/2                3/4/3                  3/4/3
T²                 3/3/3                4/4/4                  4/4/4
```

Terai y su forma simétrica se cumplen en los quince pares (testigo, cuerpo):
`pdim(K) = reg(I_{K*})` y `pdim(K*) = reg(I_K)`.

### 16.2 Teorema 16.2 (Eagon–Reiner y dependencia del cuerpo)

La forma **Eagon–Reiner** de la dualidad de Terai es la equivalencia exacta

```
δ_CM(K) = 0  ⇔  reg_k(I_{K*}) = n − d − 1.
```

El valor `n − d − 1` es el mínimo posible de la regularidad del dual y se
alcanza exactamente cuando `K` es Cohen–Macaulay. La tabla de la derecha es

```
testigo    n−d−1   reg(I_{K*}) Q/F_2/F_3   δ_CM=0 ⇔ reg=mínimo
C_3         1       1/1/1                   sí
∂Δ³         1       1/1/1                   sí
C_3 * C_3   2       2/2/2                   sí
RP²         3       3/4/3                   sí
T²          4       5/5/5                   sí
```

`RP²` separa los cuerpos: es Cohen–Macaulay sobre `Q` y `F_3` (`δ_CM = 0`,
`reg(I_{K*}) = 3`) pero no sobre `F_2` (`δ_CM = 1`, `reg(I_{K*}) = 4`). El toro
minimal no es Cohen–Macaulay sobre ningún cuerpo (`δ_CM = 1` y
`reg(I_{K*}) = 5 > 4`). La equivalencia se cumple en los tres cuerpos de los
cinco testigos.

### 16.3 Teorema 16.3 (colapso de Whitehead y compresión de Forman–Morse)

Un **colapso elemental de Whitehead** elimina un par `τ ⊂ σ` con `σ` faceta y
`τ = σ \ {v}` una cara de codimensión uno contenida en una única faceta. El
algoritmo es determinista: recorre las facetas por `(tamaño, máscara)` y los
vértices en orden creciente. El **núcleo irreducible** `K_core` es el complejo
que queda cuando no existe ningún par colapsable. Se certifica la conservación
de la característica de Euler y la cadena de compresión

```
|K| ≥ |K_core| ≥ Σ_k c_k ≥ Σ_k β_k,
```

donde `c_k` son las celdas críticas del campo de Morse canónico de Forman
(`H_UNI_35`/`H_UNI_38`) y `β_k` los Betti ordinarios. Los valores exactos son:

```
testigo    |K|   |K_core|   colapsos   Σc_k   Σβ_k   Euler
C_3         6       6          0         2      2      0
∂Δ³        14      14          0         2      2      2
C_3 * C_3  48      48          0         2      2      0
RP²        31      31          0         3      1      1
T²         42      42          0         4      4      0
Δ³         15       1          7         1      1      1
```

La bola sólida `Δ³` colapsa en 7 pasos a un único vértice: `15 → 1`. La esfera,
`RP²` y el toro no admiten ningún colapso elemental y son su propio núcleo. En
todos los casos el núcleo es irreducible, la homología se preserva y la cadena
`|K| ≥ |K_core| ≥ Σc_k ≥ Σβ_k` se cumple.

### 16.4 Teorema 16.4 (coeficientes universales y cierre aditivo)

Si `T_k` es la torsión de `H_k(K; Z)` (los factores de Smith `> 1` de
`d_{k+1}`), el teorema de coeficientes universales da, para cada primo `p`,

```
β_k(K; F_p) = β_k(K; Q)
               + #{ d ∈ T_k     : p | d }
               + #{ d ∈ T_{k−1} : p | d }.
```

Se certifica para `p = 2` y `p = 3` en los cinco testigos. Además el **salto
modular** de la profundidad proyectiva

```
Δpdim_p = pdim(F_p) − pdim(Q)
```

es siempre no negativo. En los testigos solo es `1` para `RP²` con `p = 2`,
donde `T_1 = [2]` crea un sumando de torsión que sobrevive módulo `2`:

```
testigo    β_* Q / F_2 / F_3                          Δpdim F_2 / F_3
C_3        [1,1,0] / [1,1,0] / [1,1,0]                0 / 0
∂Δ³        [1,0,1,0] / [1,0,1,0] / [1,0,1,0]          0 / 0
C_3 * C_3  [1,0,0,1,0,0] ×3                            0 / 0
RP²        [1,0,0,0,0,0] / [1,1,1,0,0,0] / [1,0,0,0,0,0]  1 / 0
T²         [1,2,1,0,0,0,0] ×3                          0 / 0
```

El bloque `auslander_terai_uct_y_colapso` solo **añade** claves al recibo: no
reescribe ningún bloque de `v0.1.0`–`v0.10.0`; `auslander_terai` y `uct` cubren
los cinco testigos propios y `colapso` cubre esos cinco más `Δ³`; no contiene
`float` ni rutas absolutas. Las cuatro leyes son:

- `H_UNI_41`: Auslander–Buchsbaum, Terai y regularidad;
- `H_UNI_42`: colapso de Whitehead y jerarquía con Forman–Morse;
- `H_UNI_43`: coeficientes universales y salto modular de `pdim`;
- `H_UNI_44`: cierre aditivo y verificación estructural exacta.

Límites registrados: la dualidad de Terai se aplica solo a complejos propios (no
al símplex completo); para `Δ³` se certifican Auslander–Buchsbaum y `δ_CM`, no el
dual. El colapso es determinista con el orden declarado y el núcleo irreducible
puede depender del orden en complejos generales, aunque en los testigos es
canónico. No se construye la resolución libre minimal completa: `pdim`, `depth`
y regularidad se calculan a partir de los Betti bigraduados de Hochster. Las
leyes se verifican en cinco testigos propios y en `Δ³` para el colapso.

---

## 17. Buchsbaum–Eisenbud–Horrocks, Dehn–Sommerville y Hodge combinatorio (`v0.12.0`)

La capa `v0.12.0` cierra el triángulo entre el **álgebra conmutativa graduada**,
la **combinatoria poliédrica** y la **geometría espectral entera**. Trabaja sobre
los cinco testigos de `v0.11.0` y añade la bola sólida `Δ³` para el Laplaciano.
Todo es `int` puro: cero `float`, cero red, cero reloj.

### 17.1 Teorema 17.1 (Betti totales y cota de Buchsbaum–Eisenbud–Horrocks)

A partir de la tabla bigraduada de Hochster (`H_UNI_37`) se definen los **Betti
totales**

```
B_i(k[K]) = Σ_j β_{i,j}(k[K]),     0 ≤ i ≤ p = pdim_k(k[K]).
```

Se certifican la **identidad alternada**

```
Σ_{i=0}^{p} (−1)^i B_i = 0        si n − dim K − 1 ≥ 1,
```

que es el valor en `t = 1` de `(1−t)^{n−d−1} h(t)`, y la **cota de
Buchsbaum–Eisenbud–Horrocks**

```
B_i(k[K]) ≥ C(p, i),       Σ_i B_i ≥ 2^p.
```

La igualdad `B_i = C(p,i)` para todo `i` caracteriza los testigos con resolución
de intersección completa; `RP²` y el toro minimal tienen exceso proyectivo. Las
tablas exactas son:

```
testigo       p (Q/F_2/F_3)   B_i Q                 B_i F_2             B_i F_3
C_3           1/1/1           [1,1]                 [1,1]               [1,1]
∂Δ³           1/1/1           [1,1]                 [1,1]               [1,1]
C_3 * C_3     2/2/2           [1,2,1]               [1,2,1]             [1,2,1]
RP²           3/4/3           [1,10,15,6]           [1,10,15,7,1]       [1,10,15,6]
T²            5/5/5           [1,21,49,42,15,2]     ídem                ídem
```

En `C_3`, `∂Δ³` y `C_3 * C_3` la cota es igualdad (`B = [1,1]` con `p = 1`,
`B = [1,2,1]` con `p = 2`); en `RP²` y `T²` es estricta. La identidad alternada
da `0` en los cinco testigos y en los tres cuerpos.

### 17.2 Teorema 17.2 (Dehn–Sommerville, vector `g` y Gorenstein)

Del `h`-vector `(h_0,…,h_{d+1})` de Stanley–Reisner se extrae el **vector `g` de
McMullen**

```
g_0 = 1,     g_i = h_i − h_{i−1},     1 ≤ i ≤ ⌊(d+1)/2⌋.
```

Se certifica la **simetría de Dehn–Sommerville** `h_i = h_{d+1−i}` para todo `i`,
que junto con `g_i ≥ 0` y `h_{d+1} = 1` da el criterio de Gorenstein sobre el
`h`-vector. Las tablas son:

```
testigo       D   h                      g          simetría   Gorenstein
C_3           2   [1,1,1]                [1,0]      sí         sí
∂Δ³           3   [1,1,1,1]              [1,0]      sí         sí
C_3 * C_3     4   [1,2,3,2,1]            [1,1,1]    sí         sí
RP²           3   [1,3,6,0]              [1,2]      no         no
T²            3   [1,4,10,−1]            [1,3]      no         no
```

Las tres esferas cumplen la simetría; `RP²` y el toro minimal la rompen. El vector
`g` es no negativo en los cinco testigos, de modo que la obstrucción a Gorenstein
se lee directamente en la asimetría del `h`-vector y en `h_D ≠ 1`.

### 17.3 Teorema 17.3 (Laplaciano de Eckmann–Hodge y McKean–Singer)

Con las matrices enteras de frontera `∂_k` se construye el **Laplaciano
combinatorio**

```
L_k = ∂_{k+1} ∂_{k+1}^T + ∂_k^T ∂_k   ∈ Z^{f_k × f_k},
```

con `∂_0 = 0` y `∂_{d+1} = 0`. Se certifica el **teorema combinatorio de Hodge**

```
dim ker(L_k) = β_k(K; Q)
```

mediante rango exacto sobre `Q` (`Fraction`), la **identidad de McKean–Singer
combinatoria**

```
Σ_{k=0}^{d} (−1)^k Tr(L_k) = 0,
```

y la compatibilidad de Euler `Σ_k (−1)^k f_k = χ(K)`. La energía espectral total
`Σ_k Tr(L_k)` es un entero no negativo. Los valores exactos son:

```
testigo      d   f              Tr(L_k)           β_k          energía   χ
C_3          1   [3,3]          [6,6]             [1,1]        12        0
∂Δ³          2   [4,6,4]        [12,24,12]        [1,0,1]      48        2
C_3 * C_3    3   [6,15,18,9]    [30,84,90,36]     [1,0,0,1]    240       0
RP²          2   [6,15,10]      [30,60,30]        [1,0,0]      120       1
T²           2   [7,21,14]      [42,84,42]        [1,2,1]      168       0
Δ³           3   [4,6,4,1]      [12,24,16,4]      [1,0,0,0]    56        1
```

`dim ker(L_k) = β_k(K;Q)` se cumple en todos los grados y en los seis testigos.
La suma alternada de trazas es `0` en todos; la bola `Δ³` añade el caso con
frontera, donde `β_0 = 1` y el resto es nulo.

### 17.4 Teorema 17.4 (cierre aditivo)

El bloque `beh_gorenstein_y_hodge_combinatorio` solo **añade** claves al recibo:
no reescribe ningún bloque de `v0.1.0`–`v0.11.0`; `beh` y `gorenstein` cubren los
cinco testigos propios y `hodge` cubre esos cinco más `Δ³`; no contiene `float`
ni rutas absolutas. Las cuatro leyes son:

- `H_UNI_45`: Betti totales, identidad alternada y cota BEH;
- `H_UNI_46`: Dehn–Sommerville, vector `g` y criterio de Gorenstein;
- `H_UNI_47`: Laplaciano de Eckmann–Hodge, Hodge combinatorio y McKean–Singer;
- `H_UNI_48`: cierre aditivo y verificación estructural exacta.

Límites registrados: los Betti totales y la cota BEH se evalúan sobre `Q`, `F_2` y
`F_3`, no para cuerpos de característica arbitraria. La simetría de
Dehn–Sommerville se audita sobre el `h`-vector de Stanley–Reisner y es condición
de Gorenstein en el caso Cohen–Macaulay auditado, no un criterio general. El rango
del Laplaciano se calcula sobre `Q`; la dependencia modular de la torsión no se
reconstruye con `L_k`. Los Betti totales se agregan de la tabla bigraduada de
Hochster: no se construye la resolución libre minimal. Las leyes se verifican en
cinco testigos propios y en `Δ³`, no sobre familias infinitas.

---

## 18. Polinomio característico, Kirchhoff–Cheeger, Fröberg y Macaulay (`v0.13.0`)

### 18.1 Teorema 18.1 (polinomio característico y pseudo-determinantes)

Sea `L_k` el Laplaciano combinatorio entero de `H_UNI_47`, con `f_k` celdas de
grado `k` y nulidad `β_k = f_k − rango(L_k)`. El polinomio característico

```
P_{L_k}(t) = det(t I − L_k) = Σ_{m=0}^{f_k} c_{k,m} t^m
```

se calcula por el algoritmo entero de Faddeev–LeVerrier: con `B_0 = I` y
`c_{k,f_k} = 1`,

```
c_{k,f_k−j} = −tr(L_k B_{j−1}) / j,      B_j = L_k B_{j−1} + c_{k,f_k−j} I,
```

donde cada división por `j` es exacta sobre `Z`. Entonces se certifica

```
c_{k,m} = 0  para todo m < β_k,      det*(L_k) = |c_{k,β_k}| > 0,
Tr(L_k^+) = −c_{k,β_k+1} / c_{k,β_k},
```

y `Tr(L_k^+)` se contrasta con la traza de la inversa de `L_k` restringida a su
imagen, calculada sobre `Q` con `Fraction`. En grado cero, la identidad
Matriz–Árbol da

```
det*(L_0) = |V| · τ(K^{(1)}),
```

con `τ(K^{(1)})` el número de árboles generadores del 1-esqueleto, y se define la
torsión combinatoria de Kirchhoff–Cheeger

```
τ_comb(K) = ∏_k det*(L_k)^{(−1)^{k+1} k}.
```

Los valores medidos son `τ_comb(C_3) = 9`, `τ_comb(∂Δ³) = 1`,
`τ_comb(C_3 * C_3) = 54`, `τ_comb(RP²) = 3/2`, `τ_comb(T²) = 1/6` y
`τ_comb(Δ³) = 4`. En los seis testigos `c_{k,m} = 0` para todo `m < β_k` y la
traza inversa coincide con el cociente de coeficientes. El grado cero de `T²` da
`det*(L_0) = 117649 = 7^6`, igual a `|V| · τ(K^{(1)}) = 7 · 16807`.

### 18.2 Teorema 18.2 (Fröberg sobre el dual de Alexander)

Sea `K` un complejo propio, `K*` su dual de Alexander y `G` el 1-esqueleto de
`K*`, con ideal de aristas `I(G)`. La cordalidad de `G` y de su complemento
`\bar G` se decide de forma determinista por búsqueda de máxima cardinalidad
(MCS): se numera de mayor a menor peso y se comprueba que los vecinos posteriores
de cada vértice forman un clique. Se certifica la equivalencia

```
I(G) tiene resolución lineal  ⇔  \bar G es cordal,
```

junto con `reg(I(G)) ≤ 2` en `Q`, `F_2` y `F_3`, donde la regularidad se obtiene
del complejo de independencia de `G` mediante la fórmula de Hochster y se usa
`reg(0) = 0` para el complejo vacío. En los cinco testigos propios `G` es cordal;
el único caso no lineal es `C_3 * C_3`, cuyo complemento es `K_{3,3}` y tiene
`reg(I(G)) = 3`. `RP²` y `T²` tienen `G = K_6` y `G = K_7`, ambos cordales, con
`reg(I(G)) = 2`.

### 18.3 Teorema 18.3 (representación binomial y cotas de Macaulay)

Para el `h`-vector de Stanley–Reisner `(h_0, …, h_D)` se usa la representación
binomial de Macaulay: si

```
h_i = Σ_j C(a_j, j),      a_j > a_{j+1} ≥ j,
```

entonces el operador `a^{<i>}` se define por

```
h_i^{<i>} = Σ_j C(a_j + 1, j + 1).
```

Se certifica

```
0 ≤ h_{i+1} ≤ h_i^{<i>},      1 ≤ i ≤ D − 1.
```

La cota se cumple en `C_3` (`h = [1,1,1]`), `∂Δ³` (`[1,1,1,1]`),
`C_3 * C_3` (`[1,2,3,2,1]`), `RP²` (`[1,3,6,0]`) y `Δ³` (`[1,0,0,0,0]`). Se
rompe en el toro no-CM, donde `h = [1,4,10,−1]`: la negatividad `h_3 = −1 < 0`
precede a cualquier violación de la cota binomial. `RP²` satisface Macaulay pese a
no ser Gorenstein.

### 18.4 Teorema 18.4 (cierre aditivo)

El bloque `kirchhoff_froberg_y_macaulay` solo **añade** claves al recibo: no
reescribe ningún bloque de `v0.1.0`–`v0.12.0`; `espectro` y `macaulay` cubren los
cinco testigos propios más `Δ³`, y `froberg` cubre los cinco propios; no contiene
`float` ni rutas absolutas. Las cuatro leyes son:

- `H_UNI_49`: polinomio característico exacto, pseudo-determinantes, traza
  inversa, Matriz–Árbol y torsión de Kirchhoff–Cheeger;
- `H_UNI_50`: Fröberg sobre el 1-esqueleto del dual de Alexander y regularidad en
  tres cuerpos;
- `H_UNI_51`: representación binomial y cotas de Macaulay del `h`-vector;
- `H_UNI_52`: cierre aditivo y verificación estructural exacta.

Límites registrados: `τ_comb` usa la fórmula productoria de pseudo-determinantes y
no se identifica con la torsión de Reidemeister–Cheeger completa ni se construye
el complejo celular de Cheeger. La regularidad de `I(G)` se obtiene del complejo de
independencia, no de una resolución libre construida. Las cotas de Macaulay se
comprueban sobre el `h`-vector de Stanley–Reisner y su ruptura en el toro muestra
que no son universales para `h`-vectores arbitrarios. Las leyes se verifican en
cinco testigos propios y en `Δ³`, no sobre familias infinitas.

---

## 19. Proyectores de Eckmann–Hodge, Forman–Ricci, Reisner y Eagon–Reiner (`v0.14.0`)

Esta sección cierra el tránsito entre la geometría diferencial discreta, la
topología algebraica y el álgebra conmutativa graduada. Se apoya en los cinco
testigos propios de `v0.11.0` y añade la bola sólida `Δ³` donde el cálculo
ortogonal y el *shelling* lo requieren.

### 19.1 Teorema 19.1 (descomposición ortogonal racional y principio de Dirichlet)

Sea `K` un complejo simplicial finito sobre `n` vértices, `C_k = Q^{f_k}` y
`L_k = d_{k+1} d_{k+1}^T + d_k^T d_k` el Laplaciano entero de `v0.12.0`. Entonces

```
C_k = ker L_k  ⊕  im d_{k+1}  ⊕  im d_k^T
```

es una descomposición ortogonal sobre `Q`. Cada sumando admite un proyector
racional `Π = B(B^T B)^{-1}B^T` construido desde una base exacta `B`, y se cumple:

1. `Π² = Π`, `Π^T = Π`;
2. `Π_harm Π_exact = Π_harm Π_coexact = Π_exact Π_coexact = 0`;
3. `Π_harm + Π_exact + Π_coexact = I`;
4. `Tr Π_harm = β_k = dim H_k(K; Q)`.

Para cualquier cocadena `ω`, sea `ω_harm = Π_harm ω`. Entonces `ω − ω_harm` es
imagen exacta de `L_k`, luego ortogonal a `ker L_k`, y

```
||ω||² = ||ω_harm||² + ||ω − ω_harm||².
```

Así `ω_harm` es el único minimizador global de la norma en su clase de
cohomología (principio de Dirichlet discreto). El certificado es exacto: no
interviene ningún autovalor real ni aproximación numérica.

Verificación (traza armónica y rangos por grado):

```
testigo      β           Tr(Π_harm)       (rango exacto, rango coexacto)
C_3          [1,1]       [1, 1]           (2,0) (0,2)
∂Δ³          [1,0,1]     [1, 0, 1]        (3,0) (3,3) (0,3)
C_3 * C_3    [1,0,0,1]   [1, 0, 0, 1]     (5,0) (10,5) (8,10) (0,8)
RP²          [1,0,0]     [1, 0, 0]        (5,0) (10,5) (0,10)
T²           [1,2,1]     [1, 2, 1]        (6,0) (13,6) (0,13)
Δ³           [1,0,0,0]   [1, 0, 0, 0]     (3,0) (3,3) (1,3) (0,1)
```

Los proyectores de `C_3` se escriben explícitamente: en grado `0`,
`Π_harm = (1/3) J` y `Π_exact = I − (1/3) J`; en grado `1` se intercambian los
papeles con la orientación cíclica. Las matrices se comparan entrada a entrada
contra la tabla exacta `_PROYECTORES_CICLO3`.

### 19.2 Teorema 19.2 (curvatura de Forman–Ricci y Bochner discreto)

Para un `k`-símplice `σ` de `K`, defínase

```
Ric_F(σ) = (k+1) + #cofac_{k+1}(σ)
           − Σ_{ρ < σ, dim ρ = k−1}
             (#cofac_k(ρ) − 1 − #cofac_{k+1}(σ)).
```

En aristas la fórmula se cierra como `Ric_F(e) = 4 + 3t(e) − deg(u) − deg(v)`,
donde `t(e)` es el número de triángulos que contienen a `e`. Entonces:

1. **Bochner–Forman:** si `min_{σ ∈ Δ_k} Ric_F(σ) ≥ 1` con `k ≥ 1`, entonces
   `β_k(K; Q) = 0`.
2. **Obstrucción:** si `β_k(K; Q) > 0`, entonces `min Ric_F ≤ 0` en grado `k`.

El grado `0` se excluye: `H_0 = Q` para todo complejo conexo y `min Ric_F > 0` en
vértices no obstruye nada. La ley se certifica, por tanto, solo para `k ≥ 1` y el
campo `aplica_bochner` de cada grado lo declara.

Verificación:

```
testigo      min Ric_F por grado   β por grado
C_3          [3, 0]                [1,1]
∂Δ³          [4, 4, 0]             [1,0,1]
C_3 * C_3    [6, 3, 3, 0]          [1,0,0,1]
RP²          [6, 0, 0]             [1,0,0]
T²           [7, −2, 0]            [1,2,1]
Δ³           [4, 4, 4, 4]          [1,0,0,0]
```

Las familias `C_n` y `Δ^{n−1}`, `3 ≤ n ≤ 8`, separan los dos regímenes:
`min Ric_F(C_n) = 0` con `β_1 = 1`, y `min Ric_F(Δ^{n−1}) = n` con `β_1 = 0`.
El toro minimal `T²` muestra que la curvatura negativa (`−2`) es compatible con
`β_1 = 2`: la obstrucción topológica obliga a que la curvatura mínima no sea
positiva.

### 19.3 Teorema 19.3 (criterio de Reisner y cascarabilidad)

Sea `Δ` un complejo simplicial puro de dimensión `d` sobre `n` vértices. El
criterio de Reisner afirma que `Δ` es Cohen–Macaulay sobre un cuerpo `K` si y solo
si, para todo enlace `lk(F)` (incluido `F = ∅`),

```
H~_i(lk(F); K) = 0    para todo   i < dim lk(F).
```

Se evalúa sobre `Q`, `F_2` y `F_3`, con la homología reducida exacta por rangos
sobre el cuerpo correspondiente. Además, para los complejos puros que admiten un
orden de *shelling*, se construye una ordenación explícita `F_1, …, F_m` y se
verifica que los tamaños de las caras de restricción `r_i` reproducen el
`h`-vector:

```
h_i = #{ j : |r_j| = i }.
```

Verificación:

```
testigo      CM (Q,F_2,F_3)     h               shellable   restricciones
C_3          sí, sí, sí         [1,1,1]         sí          [0,1,2]
∂Δ³          sí, sí, sí         [1,1,1,1]       sí          [0,1,2,3]
C_3 * C_3    sí, sí, sí         [1,2,3,2,1]     sí          [0,1,2,1,2,3,2,3,4]
RP²          sí, no, sí         [1,3,6,0]       no          []  (H~_1 mod 2)
T²           no, no, no         [1,4,10,−1]     no          []  (h negativo)
Δ³           sí, sí, sí         [1,0,0,0,0]     sí          [0]
```

La triangulación minimal de `RP²` (6 vértices, 15 aristas, 10 triángulos) es el
testigo clave: es Cohen–Macaulay sobre `Q` y `F_3`, pero falla sobre `F_2` porque
`H~_1(RP²; F_2) = F_2`. El toro no es Cohen–Macaulay sobre ningún cuerpo y su
`h`-vector tiene una entrada negativa (`h_3 = −1`), obstrucción que Reisner
detecta en el enlace vacío.

### 19.4 Teorema 19.4 (dualidad de Eagon–Reiner y cierre aditivo)

Con los Betti bigraduados de Hochster (`v0.10.0`) y el dual de Alexander
(`v0.5.0`), para un complejo `Δ` de dimensión `d` y su ideal dual `I_{Δ^dual}`:

```
Δ es Cohen–Macaulay sobre K
  ⇔  I_{Δ^dual} tiene resolución lineal sobre K
  ⇔  reg(I_{Δ^dual}) = n − d − 1.
```

Verificación sobre los cinco testigos propios (`reg`, objetivo y Cohen–Macaulay):

```
testigo      Q (CM, reg, obj)   F_2 (CM, reg, obj)   F_3 (CM, reg, obj)
C_3          sí, 1, 1           sí, 1, 1             sí, 1, 1
∂Δ³          sí, 1, 1           sí, 1, 1             sí, 1, 1
C_3 * C_3    sí, 2, 2           sí, 2, 2             sí, 2, 2
RP²          sí, 3, 3           no, 4, 3             sí, 3, 3
T²           no, 5, 4           no, 5, 4             no, 5, 4
```

`RP²` es el único testigo con ruptura dependiente del cuerpo: sobre `F_2` la
regularidad sube de `3` a `4` y la resolución deja de ser lineal, en sincronía
exacta con el fallo de Reisner. El cierre `H_UNI_57` certifica que el bloque
`hodge_forman_reisner` solo añade claves al recibo, que sus secciones cubren los
testigos declarados, que no contiene `float` ni rutas absolutas y que las cuatro
leyes anteriores se cumplen.

Límites: los proyectores son racionales y se obtienen por eliminación exacta, no
por descomposición espectral real; `Ric_F` es la curvatura combinatoria de Forman,
no la curvatura de Ricci riemanniana; el *shelling* se busca con un orden explícito
acotado; y la dualidad de Eagon–Reiner se apoya en los Betti bigraduados de
Hochster, no en una resolución libre construida.

---

## 20. Betti graduados, calor, Ollivier–Ricci y rigidez (`v0.15.0`)

Esta sección cuantifica la geometría de `v0.14.0`. Los mismos seis testigos
propios, más la bola `Δ³`, se someten a cuatro lecturas numéricas exactas: los
Betti bigraduados por cuerpo, los momentos del Laplaciano, la curvatura de
Ollivier–Ricci del 1-esqueleto y la rigidez infinitesimal de un marco de barras.

### 20.1 Teorema 20.1 (Betti bigraduados, Hilbert y Auslander–Buchsbaum)

Sea `K` un complejo simplicial sobre `n` vértices, `I_K ⊂ Q[x_1,…,x_n]` su ideal
de Stanley–Reisner y `D = dim K + 1`. Para cada cuerpo `K ∈ {Q, F_2, F_3}` la
fórmula de Hochster da

```
β_{i,j}(K; K) = dim_K T̃or_i^{K[x]}(K[x]/I_K, K)_j
              = Σ_{S ⊆ [n]} dim_K H̃_{j-i-1}(K[S]; K).
```

El módulo bigraduado satisface la identidad de Hilbert grado a grado

```
Σ_{i,j} (−1)^i β_{i,j} t^j = (1 − t)^D · H_{K}(t),
```

la cota de Auslander–Buchsbaum `prof K[x]/I_K = n − pdim ≤ D`, y la Euler
graduada `Σ_i (−1)^i β_{i,*} = 1` si `D = n` y `0` en otro caso. Además `K` es
Cohen–Macaulay sobre `K` si y solo si `prof = D`.

Verificación (`pdim` y `prof` en el orden `Q, F_2, F_3`):

```
testigo      n  dim  D  pdim        prof        CM            Σβ
C_3          3  1    2  1,1,1       2,2,2       sí,sí,sí      2
∂Δ³          4  2    3  1,1,1       3,3,3       sí,sí,sí      2
C_3 * C_3    6  3    4  2,2,2       4,4,4       sí,sí,sí      4
RP²          6  2    3  3,4,3       3,2,3       sí,no,sí      32,34,32
T²           7  2    3  5,5,5       2,2,2       no,no,no      130
Δ³           4  3    4  0,0,0       4,4,4       sí,sí,sí      1
```

`RP²` es el único testigo cuyo `pdim` depende del cuerpo: sobre `F_2` aparecen
`β_{3,6} = β_{4,6} = 1`, la profundidad cae de `3` a `2` y el complejo deja de
ser Cohen–Macaulay. El toro falla en los tres cuerpos con `prof = 2 < 3`.

### 20.2 Teorema 20.2 (calor exacto, McKean–Singer y traza de Green)

Con `L_k = L_k^- + L_k^+`, `L_k^- = d_k^T d_k` y `L_k^+ = d_{k+1} d_{k+1}^T`,
se cumple `L_k^- L_k^+ = 0` y, para `m = 1,2,3`,

```
M_m(k) = Tr(L_k^m) = Tr((L_k^-)^m) + Tr((L_k^+)^m),
M_1(k) = (k+2) f_{k+1} + [k ≥ 1] (k+1) f_k,
Σ_k (−1)^k M_m(k) = 0,                     (McKean–Singer)
Σ_k (−1)^k dim ker L_k = χ(K).             (euleridad de Hodge)
```

La traza de Green `G_k = Tr((I + L_k)^{-1})` se calcula por Faddeev–LeVerrier:

```
G_k = (−1)^{f_k−1} c_{f_k−1} / det(I + L_k),
```

donde `c_j` son los coeficientes del polinomio característico de `I + L_k`. Se
contrasta con el determinante entero de `I + L_k` y, cuando `f_k ≤ 4`, con la
inversa racional directa.

Verificación (momentos `M_1` por grado y traza de Green):

```
testigo      M_1 (total; bajo, alto)                        G_k
C_3          (6;0,6) (6;6,0)                                3/2, 3/2
∂Δ³          (12;0,12) (24;12,12) (12;12,0)                 8/5, 6/5, 8/5
C_3 * C_3    (30;0,30) (84;30,54) (90;54,36) (36;36,0)      12/7, 33/14, 45/14, 18/7
RP²          (30;0,30) (60;30,30) (30;30,0)                 12/7, 300/77, 35/11
T²           (42;0,42) (84;42,42) (42;42,0)                 7/4, 177/28, 32/7
Δ³           (12;0,12) (24;12,12) (16;12,4) (4;4,0)         8/5, 6/5, 4/5, 1/5
```

Los momentos superiores `M_2` y `M_3` se certifican del mismo modo; por ejemplo,
en `C_3 * C_3` el grado `1` da `M_2 = (486; 180, 306)` y
`M_3 = (2862; 1080, 1782)`.

### 20.3 Teorema 20.3 (Ollivier–Ricci primal–dual y Lichnerowicz)

Para una arista `(u,v)` del 1-esqueleto y `α ∈ [0,1]`, sea
`m_x = α δ_x + (1−α) · unif(N(x))`. La curvatura de Ollivier–Ricci es

```
κ_α(u,v) = 1 − W_1(m_u, m_v) / d(u,v),
```

y `W_1` se resuelve como el programa lineal de transporte

```
W_1(m_u,m_v) = max { Σ_i φ_i (m_u − m_v)_i : φ_i − φ_j ≤ d(i,j) }.
```

Se certifican dos objetos independientes: el potencial dual `φ` y un plan primal
`π` soportado en los pares tensos `d(i,j) = φ_i − φ_j`. La verificación exige
`dual = coste` **y** `caudal = masa`, no solo la igualdad de valores. La ley de
Lichnerowicz discreta se comprueba mediante el test exacto de semidefinición
positiva de `L_0 − κ D` sobre `1^⊥`, equivalente a `λ_1(L_0,D) ≥ κ_min`.

Verificación:

```
testigo      aristas  κ (α=0)  κ (α=1/2)
C_3          3        1/2      3/4
∂Δ³          6        2/3      2/3
C_3 * C_3    15       4/5      3/5
RP²          15       4/5      3/5
T²           21       5/6      7/12
Δ³           6        2/3      2/3
```

Como la curvatura solo ve el 1-esqueleto, `C_3 * C_3` y `RP²` comparten `K_6` y
por tanto la misma `κ`. Para las familias, `κ(C_3) = 1/2`, `κ(C_n) = 0` si
`n ≥ 4`, y `κ(Δ^{n−1}) = (n−2)/(n−1)`.

### 20.4 Teorema 20.4 (rigidez de Cauchy–Dehn–Gluck y cierre aditivo)

Sea `p : V → R³` la realización genérica `t ↦ (t,t²,t³)` y `R(p)` la matriz de
rigidez de tamaño `|E| × 3|V|`, cuyas filas son `p_u − p_v` en los bloques `u` y
`v`. Entonces

```
dof_flex = (3|V| − 6) − rk R,       autotensión = |E| − rk R.
```

Un marco es isostático si `|E| = 3|V| − 6` y `rk R = 3|V| − 6`. Se construye
además una base entera primitiva del núcleo de `R^T`, cuyo tamaño coincide con la
autotensión.

Verificación:

```
marco        V   E   rk R  3V−6  dof_flex  autotensión
∂Δ³          4   6   6     6     0         0
octaedro     6   12  12    12    0         0
icosaedro    12  30  30    30    0         0
T²           7   21  15    15    0         6
C_n (4≤n≤8)  n   n   n     3n−6  2n−6      0
```

Las tres esferas trianguladas son isostáticas, como predice
Cauchy–Dehn–Gluck; el toro minimal tiene `6` autotensiones; los ciclos conservan
`2n − 6` grados de libertad de flexión y ninguna autotensión.

El cierre `H_UNI_62` certifica que el bloque
`betti_graduados_calor_ollivier_y_rigidez` solo añade claves al recibo, que sus
secciones cubren los testigos declarados, que no contiene `float` ni rutas
absolutas y que las cuatro leyes anteriores se cumplen.

Límites: los Betti se certifican por la fórmula de Hochster, no construyendo la
resolución libre minimal; los momentos se limitan a `m = 1,2,3` y la traza de
Green usa `(I + L_k)`, no el seudoinverso armónico; Ollivier–Ricci solo ve el
1-esqueleto y no distingue complejos con el mismo grafo; y la rigidez se afirma
sobre la realización genérica, no sobre todas las realizaciones.

---

## 21. El núcleo fraccionario: el juego canónico de obstrucción (`v0.16.0`)

### 21.1 El juego que determina el complejo

La lente 4 histórica resolvía un juego de capacidad $v(S) = [\mathrm{peso}(S) \ge
\mathrm{cuota}]$ con pesos y cuota elegidos a mano, por ejemplo $(2,2,1;3)$ para
$C_3$. Esos pesos no son función de la matriz de incidencia ni del complejo de
consistencia $K$: dos instancias con el mismo $K$ pueden producir valores
distintos de $\varepsilon^*$. `v0.16.0` sustituye ese dato externo por el único
juego que $K$ determina:

$$
v_K(S) = \begin{cases} 1 & S \notin K,\\ 0 & S \in K, \end{cases}
\qquad v_K(\varnothing) = 0,
$$

con $v_K(N) = 1$ cuando $K$ es propio. Es el complemento del juego de
consistencia de `juegos_kkt`, donde $v(S) = 1$ significa que el subsistema
cierra. El least core canónico es

$$
\varepsilon^*(K) = \min\Big\{ \varepsilon \ge 0 : \exists x \ge 0,\ \sum_i x_i = 1,\ x(M) \ge 1 - \varepsilon\ \ \forall M \in \mathcal{M}(K) \Big\},
$$

donde $\mathcal{M}(K)$ son las caras minimales no faciales de $K$.

### 21.2 Identidad núcleo–transversal (`H_UNI_63`)

Sea

$$
\tau^*(K) = \min\Big\{ \sum_i z_i : z \ge 0,\ z(M) \ge 1\ \ \forall M \in \mathcal{M}(K) \Big\}
$$

el número transversal fraccionario del hipergrafo de inconsistencias minimales.

**Teorema.** Para todo complejo propio $K$,

$$
\varepsilon^*(K) = 1 - \frac{1}{\tau^*(K)}.
$$

*Demostración.* El máximo $t^* = \max_x \min_M x(M)$ y el recubrimiento $\tau^*$
son duales: si $x$ es factible con valor $t$, entonces $z = x/t$ recubre y
$\sum z = 1/t$, luego $\tau^* \le 1/t$; recíprocamente, si $z$ recubre con
$\sum z = \tau$, entonces $x = z/\tau$ da $x(M) \ge 1/\tau$, luego
$t^* \ge 1/\tau^*$. Ambas desigualdades dan $t^*\tau^* = 1$; como
$\varepsilon^* = 1 - t^*$, se sigue la identidad. $\square$

**Corolarios.** Para el esqueleto $k$ de $\Delta^{n-1}$ ($0 \le k \le n-2$), los
minimales son las caras de tamaño $k+2$, la cobertura uniforme da
$\tau^* = n/(k+2)$ y $\varepsilon^* = 1 - (k+2)/n$; en $n = 4$: $1/2, 1/4, 0$.
Para la obstrucción uniforme $K = \partial\Delta^{n-1}$ hay un solo minimal
$N$, luego $\tau^* = 1$ y $\varepsilon^* = 0$: el least core canónico es
**ciego** a la obstrucción uniforme. El $1/3$ de `v0.1.0` era un artefacto del
juego de capacidad, no una propiedad de $K$.

### 21.3 Certificados primal–dual (`H_UNI_64`)

Un par racional $(x, Z)$ certifica la optimalidad sin resolver ningún LP:

$$
x \ge 0,\quad \sum_i x_i = 1,\quad t = \min_{M} x(M);\qquad
Z \ge 0,\quad \sum_{M \ni i} Z_M \le 1,\quad \sum_M Z_M = \tau^*,
$$

y la igualdad de dualidad fuerte

$$
t \cdot \sum_M Z_M = 1.
$$

De ahí $t = 1/\tau^*$ y $\varepsilon^* = 1 - t$. El verificador autónomo solo
comprueba estas desigualdades y la igualdad, en tiempo lineal en el tamaño del
hipergrafo, **sin incorporar ningún solver**. Los siete testigos propios del
recibo son:

```
testigo                n  |M(K)|  tau*  eps*  veto
ciclo_3_frustrado      3    1     1     0     3 vertices
esfera_2               4    1     1     0     4 vertices
hipergrafo_ternario    4    1     1     0     4 vertices
c3_join_c3             6    2     2     1/2   -
dos_triangulos (S^3)   6    2     2     1/2   -
rp2                    6   10     2     1/2   -
toro_7                 7   21    7/3    4/7   -
```

En el caso $\tau^* = 1$ el certificado canónico es $x = e_v$ y $Z = e_{M_0}$,
con $v$ un vértice veto y $M_0$ cualquier minimal.

### 21.4 Veto y conos (`H_UNI_65`)

**Teorema.** Son equivalentes:

1. $\varepsilon^*(K) = 0$;
2. $\tau^*(K) = 1$;
3. $\bigcap_{M \in \mathcal{M}(K)} M \neq \varnothing$;
4. existe $i \in V$ con $N \setminus \{i\} \in K$;
5. $K$ es un cono sobre $i$.

*Demostración.* (1) $\Leftrightarrow$ (2) por `H_UNI_63`. (2) $\Leftrightarrow$
(3): un recubrimiento de suma $1$ con $z \ge 0$ debe concentrar toda la masa en
un vértice común a todos los minimales; recíprocamente, si la intersección no es
vacía, $z = e_v$ recubre con suma $1$. (3) $\Leftrightarrow$ (4): si todo minimal
contiene $i$, entonces $N \setminus \{i\}$ no contiene ningún minimal, luego es
cara; si $N \setminus \{i\} \in K$, cualquier no-cara debe contener $i$.
(4) $\Leftrightarrow$ (5) es la definición de cono. $\square$

### 21.5 Reparación y el espejismo del $1/3$ (`H_UNI_66`)

**Teorema (monotonía).** Si $M \in \mathcal{M}(K)$ y $K' = K \cup \{M\}$ sigue
siendo propio, entonces $\tau^*(K') \le \tau^*(K)$ y
$\varepsilon^*(K') \le \varepsilon^*(K)$.

*Demostración.* Al añadir $M$, las restricciones de cobertura pasan de
$z(M) \ge 1$ a $z(M + \{i\}) \ge 1$ para los nuevos minimales $M + \{i\}$; son
más débiles, el poliedro de transversales crece y su mínimo no aumenta. La
monotonía de $\varepsilon^*$ se sigue de `H_UNI_63`. $\square$

En $S^3 = \partial\Delta^2 * \partial\Delta^2$ los minimales son dos triángulos
disjuntos: $\tau^* = 2$, $\varepsilon^* = 1/2$. Reparar una cara elimina un
minimal pero crea los minimales $M + \{i\}$, de modo que $\varepsilon^*$ baja a
$2/5$ y sigue positivo, mientras el `dof` topológico sube de $1$ a $2$. Las dos
lentes miden cosas distintas: el núcleo mide dispersión fraccionaria, el `dof`
mide clases nuevas.

En $C_3 = \partial\Delta^2$ hay un único minimal $N$: el juego canónico da
$\tau^* = 1$, $\varepsilon^* = 0$ y los tres vértices son veto. El valor
$\varepsilon^* = 1/3$ ($\tau^* = 3/2$) corresponde al **juego de capacidad**
$(2,2,1;3)$, que no es función de $K$. El recibo guarda ambos y certifica que no
coinciden.

### 21.6 Cierre y auditoría (`H_UNI_67`)

El bloque `nucleo_fraccionario_obstruccion` es aditivo, determinista, sin `float`
ni rutas absolutas. La auditoría exhaustiva comprueba la identidad y el criterio
de veto en los **7767** complejos propios con $n \le 5$ ($4 + 18 + 166 + 7579$),
con $0$ fallos; la monotonía se comprueba en las **486** reparaciones de los
complejos con $n \le 4$, con $0$ aumentos de $\varepsilon^*$ y $0$ subidas de
$\tau^*$. Límites: el recibo certifica los siete testigos y los 27 esqueletos;
el barrido exhaustivo vive en las pruebas; la optimalidad se certifica por el par
$(x, Z)$, no por una base de simplex concreta.

---

## 22. Independencia, nervio de no caras y evasividad (`v0.17.0`)

### 22.1 Polinomio de independencia y bloqueadores (`H_UNI_68`)

Sea $\Delta$ un complejo simplicial propio sobre $V = [n]$ y $f_s$ el número de
caras de tamaño $s$, con $f_0 = 1$ para la cara vacía. El **polinomio de
independencia** es

$$
I_\Delta(t) = \sum_{k \ge 0} f_{k-1} t^k = 1 + t + f_1 t^2 + \cdots + f_n t^{n+1}
\in \mathbb{Z}[t].
$$

Sus dos evaluaciones son identidades exactas:

$$
I_\Delta(1) = \sum_{s \ge 0} f_s = |\Delta|,
\qquad
I_\Delta(-1) = 1 - \chi(\Delta) = -\tilde{\chi}(\Delta),
$$

donde $\chi(\Delta) = f_1 - f_2 + f_3 - \cdots$ excluye la cara vacía y
$\tilde{\chi} = \chi - 1$. Sea $\mathcal{M}(\Delta)$ el hipergrafo de caras
minimales no faciales. La **dualidad de bloqueadores** afirma

$$
S \in \Delta
\iff V \setminus S \text{ es transversal de } \mathcal{M}(\Delta)
\iff \forall M \in \mathcal{M}(\Delta),\ (V \setminus S) \cap M \neq \varnothing.
$$

*Demostración.* Si $S \in \Delta$ y $M \notin \Delta$ es minimal, $S$ no puede
contener $M$ (sería no facial), luego $V \setminus S$ corta $M$. Recíprocamente,
si $S \notin \Delta$, algún minimal $M \subseteq S$ por minimalidad, y entonces
$(V \setminus S) \cap M = \varnothing$. $\square$

### 22.2 Nervio de las caras minimales no faciales (`H_UNI_69`)

Para cada $M \in \mathcal{M}(\Delta)$ sea $U_M = 2^{V \setminus M}$, la cara
cerrada de $\Delta^*$ sobre $V \setminus M$. Los $U_M$ recubren el dual de
Alexander $\Delta^* = \{V \setminus S : S \notin \Delta\}$, porque
$M \in \mathcal{M}(\Delta)$ implica $V \setminus M \in \Delta^*$. La intersección
de una familia es

$$
\bigcap_{j} U_{M_j} = 2^{\,V \setminus (M_{j_1} \cup \cdots \cup M_{j_r})},
$$

que es vacía o un simplejo, luego contractible. Por el lema del nervio,

$$
N = \Big\{ \sigma \subseteq \mathcal{M}(\Delta) :
\ \bigcup_{M \in \sigma} M \neq V \Big\} \simeq \Delta^*.
$$

La dualidad de Alexander da $\tilde{\beta}_k(\Delta^*) =
\tilde{\beta}_{n-k-3}(\Delta)$, de donde, para $\Delta$ propio y
$0 \le k \le n-3$,

$$
\tilde{\beta}_k(N; K) = \tilde{\beta}_{n-k-3}(\Delta; K),
\qquad K \in \{\mathbb{Q}, \mathbb{F}_2, \mathbb{F}_3\}.
$$

Si $\Delta$ es un cono sobre $v$, ningún minimal no facial contiene $v$ (una cara
que omita $v$ no puede ser no facial si el cono es propio). Entonces
$\bigcup_{M \in \sigma} M \neq V$ para todo $\sigma$ y $N$ es el simplejo lleno
sobre $m = |\mathcal{M}(\Delta)|$ vértices, luego contráctil.

### 22.3 Número cromático fraccionario del 1-esqueleto (`H_UNI_70`)

Sea $G_\Delta$ el 1-esqueleto de $\Delta$: vértices $[n]$ y aristas las caras de
tamaño 2. Su número cromático fraccionario es

$$
\chi_f(G_\Delta) = \min \Big\{ \sum_{S} y_S : y \ge 0,\
\sum_{S \ni v} y_S \ge 1\ \ \forall v \in V \Big\},
$$

con $S$ recorriendo los conjuntos independientes maximales, y su dual es el
número de clique fraccionario

$$
\omega_f(G_\Delta) = \max \Big\{ \sum_v w_v : w \ge 0,\
\sum_{v \in S} w_v \le 1\ \ \forall S \Big\}.
$$

Por dualidad fuerte, $\chi_f = \omega_f$. El par exacto $(y, w)$ certifica la
igualdad comprobando solo desigualdades racionales, sin resolver ningún programa
lineal en la verificación. Además, el clique máximo $K$ da el dual factible
$w = \mathbf{1}_K$ y una coloración entera da el primal factible, luego

$$
\omega(G_\Delta) \le \chi_f(G_\Delta) \le \chi(G_\Delta).
$$

### 22.4 Evasividad (`H_UNI_71`)

El juego de decisión pregunta, para un conjunto desconocido $\sigma \subseteq V$,
si es cara de $\Delta$. Un estado es un par $(O, U)$ de vértices ya confirmados y
vértices aún no preguntados; la profundidad mínima satisface

$$
D(O, U) =
\begin{cases}
0 & O \cup U \in \Delta \ \text{(cara garantizada)},\\
0 & O \notin \Delta \ \text{(no cara garantizada)},\\
1 + \min_{v \in U} \max\{D(O \cup \{v\}, U \setminus \{v\}),\
D(O, U \setminus \{v\})\} & \text{en otro caso}.
\end{cases}
$$

$\Delta$ es **evasiva** si $D(\Delta) = n$. El teorema de Kahn–Saks–Sturtevant
implica

$$
\tilde{\chi}(\Delta) \neq 0 \implies \Delta \text{ es evasiva},
\qquad
\Delta \text{ no evasiva} \implies \Delta \text{ colapsable}.
$$

Los recíprocos fallan. El complejo vacío es colapsable y evasivo. $RP^2$ tiene
$\tilde{\chi} = 0$, carece de caras libres (luego no es colapsable) y sin embargo
es evasivo: separa la obstrucción euleriana de la ausencia de colapso. Los
controles `agujereado_3`, `agujereado_4` y `triangulo_con_arista` son no evasivos
y colapsables.

### 22.5 Cierre (`H_UNI_72`)

El bloque `independencia_nervio_y_evasividad` es aditivo y determinista, sin
`float` ni rutas absolutas. La auditoría exhaustiva comprueba las cuatro leyes en
los **7767** complejos propios con $n \le 5$ ($4 + 18 + 166 + 7579$), con $0$
fallos; en $n = 5$ hay **6114** complejos evasivos y **1465** no evasivos. El
recibo certifica siete testigos y tres controles; el barrido exhaustivo vive en
las pruebas. Cuando el nervio tiene $m \le 12$ vértices su homología se calcula
directamente; para `toro_7` ($m = 21$, $|N| = 27483$) se certifica
$N \simeq \Delta^*$ por el lema del nervio y se usa la dualidad de Alexander.

---

## 23. Ortogonalidad de Eckmann–Hodge, dualidad de Alexander–Hochster y curvatura de Forman (`v0.18.0`)

### 23.1 La descomposición ortogonal (`H_UNI_73`)

Sea $\Delta$ un complejo simplicial sobre $[n]$, $C_k$ el $\mathbb{Q}$-espacio
de $k$-cadenas de dimensión $f_k$, y $d_k \colon C_k \to C_{k-1}$ la frontera
entera con $d_0 = 0$. El Laplaciano de Eckmann–Hodge es

$$
L_k = d_{k+1} d_{k+1}^{\top} + d_k^{\top} d_k \in M_{f_k}(\mathbb{Z}).
$$

Como $d_k d_{k+1} = 0$, las imágenes $\operatorname{im} d_{k+1}$ e
$\operatorname{im} d_k^{\top}$ son ortogonales, y el teorema de Hodge da la suma
directa ortogonal

$$
C_k = \operatorname{im} d_{k+1} \oplus \operatorname{im} d_k^{\top}
      \oplus \ker L_k,
\qquad
f_k = r_{k+1} + r_k + \beta_k,
$$

donde $r_i = \operatorname{rango}_{\mathbb{Q}}(d_i)$ y $\beta_k = \dim \ker L_k$
es el Betti armónico. En consecuencia
$\operatorname{rango}(L_k) = f_k - \beta_k$. La traza se obtiene por doble
conteo de las entradas no nulas de las fronteras:

$$
\operatorname{tr} L_k = (k+2) f_{k+1} + (k+1) f_k \quad (k \ge 1),
\qquad
\operatorname{tr} L_0 = 2 f_1.
$$

Todas las cantidades son enteras: los rangos salen de la eliminación exacta de
fracciones y la traza de contar unos en $d_k$ y $d_{k+1}$.

### 23.2 Dualidad de Alexander–Hochster (`H_UNI_74`)

Sea $\Delta^* = \{V \setminus S : S \notin \Delta\}$ el complejo dual de
Alexander e $I_{\Delta^*}$ su ideal de Stanley–Reisner. La fórmula de Hochster
sobre $\Delta^*$, junto con la dualidad de Alexander de los enlaces
$\Delta^*[W] \cong (\operatorname{link}_{\Delta}(V \setminus W))^*$, da

$$
\beta_{i,j}(R/I_{\Delta^*})
= \sum_{|W| = j} \dim \widetilde{H}_{i-2}
  \bigl(\operatorname{link}_{\Delta}(V \setminus W); K\bigr)
\qquad (i \ge 2).
$$

La fila de generadores es puramente combinatoria:

$$
\beta_{1,j}(R/I_{\Delta^*})
= \#\{F \text{ faceta de } \Delta : n - |F| = j\},
\qquad
\beta_{0,j}(R/I_{\Delta^*}) = [j = 0].
$$

La identidad se verifica sobre $K \in \{\mathbb{Q}, \mathbb{F}_2,
\mathbb{F}_3\}$ recorriendo los $2^n$ subconjuntos $W$ y calculando la homología
reducida del enlace.

### 23.3 Curvatura de Forman–Ricci global (`H_UNI_75`, `H_UNI_76`)

Con pesos unidad, la curvatura aumentada de Forman de un $k$-símplice $\sigma$ es

$$
F(\sigma^k) = (k+1) + \#\operatorname{cofaces}(\sigma)
- \sum_{\rho \prec \sigma} \bigl(c_k(\rho) - 1
  - \#\operatorname{cofaces}(\sigma)\bigr),
$$

donde $c_k(\rho)$ cuenta los $k$-símplices que contienen a $\rho$. Sumando por
doblez conteo sobre el complejo,

$$
\sum_{\sigma^k} F(\sigma)
= 2(k+1) f_k + (k+2)^2 f_{k+1}
- \sum_{\rho^{k-1}} c_k(\rho)^2 \quad (k \ge 1),
$$

y en grado cero la cara vacía (dimension $-1$ en la implementación) da
$\sum_v F(v) = 2 f_0 + 4 f_1 - f_0^2$. Para un grafo, con $T$ triángulos,

$$
\sum_e F(e) = 4E + 9T - \sum_v d_v^2.
$$

Si $T = 0$, Cauchy–Schwarz implica
$\operatorname{media}(F) = (4E - \sum_v d_v^2)/E \le 4 - 4E/V$, con igualdad
sii el 1-esqueleto es regular. El **defecto fraccionario de regularidad**

$$
\delta = \Bigl(4 - \frac{4E}{V}\Bigr) - \operatorname{media}(F) \in
\mathbb{Q}_{\ge 0}
$$

mide exactamente la irregularidad, y un grafo $d$-regular libre de triángulos
tiene $F(e) = 4 - 2d$.

### 23.4 Síntesis torsión–característica–Morse (`H_UNI_77`)

La dualidad de Alexander se extiende a la homología entera: si $T_i$ es la
torsión de $H_i(\Delta; \mathbb{Z})$ y $T_i^*$ la de $H_i(\Delta^*;
\mathbb{Z})$, entonces

$$
T_i(\Delta) = T_{n-4-i}(\Delta^*).
$$

Los Betti sobre $\mathbb{F}_p$ se reconstruyen desde los factores de Smith por
coeficientes universales,

$$
\beta_k(\mathbb{F}_p)
= \operatorname{rango} H_k(\mathbb{Z})
+ \dim (T_k \otimes \mathbb{F}_p)
+ \dim \operatorname{Tor}(T_{k-1}, \mathbb{F}_p),
$$

de modo que un factor $d$ contribuye con uno sii $p \mid d$. El criterio de
Reisner sobre $\Delta$ equivale, cuerpo a cuerpo, a la linealidad de la
resolución minimal de $I_{\Delta^*}$: la tabla de Hochster del dual tiene una
sola diagonal $j - i$ sii $\Delta$ es Cohen–Macaulay sobre ese cuerpo
(Eagon–Reiner). Finalmente, el campo de Morse canónico produce un vector $c$
con

$$
\sum_k (-1)^k c_k = \chi(\Delta), \qquad
c_k \ge \beta_k(\Delta; \mathbb{F}_p),
$$

$$
\sum_{j \le k} (-1)^{k-j} c_j
\ge \sum_{j \le k} (-1)^{k-j} \beta_j(\Delta; \mathbb{F}_p),
$$

y en todo el corpus el vector resulta apretado sobre $\mathbb{F}_2$,
$c_k = \beta_k(\Delta; \mathbb{F}_2)$. En $rp2$ la $2$-torsión $\mathbb{Z}/2$
de $H_1$ se manifiesta simultáneamente como fallo de Reisner, fallo de
linealidad y exceso del vector de Morse solo sobre $\mathbb{F}_2$.

### 23.5 Cierre (`H_UNI_78`)

El bloque `ortogonal_dual_curvatura` es aditivo y determinista, sin `float` ni
rutas absolutas. La auditoría exhaustiva recorre los `188` complejos propios con
$n \le 4$ ($4 + 18 + 166$) con $0$ fallos. Los trece grafos de control
certifican el defecto exacto: $1/3$ en `camino_4`, $4/15$ en `camino_6`, $9/5$
en `estrella_5`, $0$ en todos los ciclos y completos, y curvatura constante $-2$
en $K_{3,3}$ y Petersen. El recibo certifica siete testigos y trece controles;
el barrido exhaustivo vive en las pruebas.

---

## 24. Proyectores de Moore–Penrose, polinomio-K y Morse reducido (`v0.19.0`)

La capa anterior descompuso cada grado del complejo en suma directa ortogonal.
Esta capa sustituye la igualdad de dimensiones por **operadores exactos** y
estudia dos invariantes que no dependen de la elección de cuerpo ni del campo
de Morse: el pseudoinverso de Moore–Penrose con su relleno de energía mínima,
el polinomio-K de Hilbert–Poincaré del dual de Alexander, y la compresión de
Morse que conserva la torsión entera de Smith.

### 24.1 Proyectores ortogonales y pseudoinverso (`H_UNI_79`)

Sea $L_k = d_{k+1} d_{k+1}^{T} + d_k^{T} d_k \in \mathbb{Q}^{f_k \times f_k}$
el Laplaciano de Eckmann–Hodge del grado $k$, simétrico y semidefinido
positivo. Escribimos $P_{exact}$, $P_{coexact}$ y $P_{harm}$ para los
proyectores ortogonales sobre $\operatorname{im} d_{k+1}$,
$\operatorname{im} d_k^{T}$ y $\ker L_k$. La ortogonalidad de las imágenes
implica

$$
P_{exact} + P_{coexact} + P_{harm} = I, \qquad
P_{\alpha}^{2} = P_{\alpha}, \qquad
P_{\alpha} P_{\beta} = 0 \quad (\alpha \ne \beta),
$$

y las trazas recuperan la descomposición dimensional:

$$
\operatorname{tr} P_{harm} = \beta_k, \qquad
\operatorname{tr} P_{exact} = r_{k+1}, \qquad
\operatorname{tr} P_{coexact} = r_k,
$$

donde $r_j = \operatorname{rango}_{\mathbb{Q}} d_j$ y
$\beta_k = f_k - r_{k+1} - r_k = \dim \ker L_k$.

Como $L_k$ se anula exactamente sobre $\ker L_k$ y es invertible sobre su
complemento ortogonal, la matriz $L_k + P_{harm}$ es invertible y definimos

$$
L_k^{+} = (L_k + P_{harm})^{-1} - P_{harm}
\;\in\; \mathbb{Q}^{f_k \times f_k}.
$$

Se comprueba entrada a entrada, con inversión exacta de fracciones, que

$$
L L^{+} L = L, \qquad L^{+} L L^{+} = L^{+}, \qquad
L L^{+} = L^{+} L = I - P_{harm},
$$

es decir, las cuatro ecuaciones de Moore–Penrose, y que $L^{+}$ y $L L^{+}$
son simétricos. Además, para todo ciclo $z \in \ker d_k$ el vector

$$
y^{*} = d_{k+1}^{T} L_k^{+} z
$$

es el relleno de norma mínima y su proyección armónica es

$$
z_{harm} = z - d_{k+1} y^{*} = P_{harm} z,
\qquad
\|z\|_2^{2} = \|z_{harm}\|_2^{2} + \|d_{k+1} y^{*}\|_2^{2}.
$$

En `rp2` y $k = 1$ se tiene $P_{harm,1} = 0$: todo $1$-ciclo racional es una
frontera sobre $\mathbb{Q}$, aunque $H_1(rp2;\mathbb{Z}) = \mathbb{Z}/2$. La
torsión es invisible para la geometría racional de Hodge y solo aparece al
pasar a $\mathbb{Z}$.

### 24.2 Polinomio-K e invariancia característica (`H_UNI_80`)

Para el ideal de Stanley–Reisner del complejo dual,
$I_{\Delta^{v}} \subset k[x_1,\dots,x_n]$, sea $\beta_{i,j}^{k}$ la tabla de
Betti bigraduada de Hochster. Definimos el **polinomio-K**

$$
K(k[\Delta^{v}]; t) = \sum_{i,j} (-1)^{i} \beta_{i,j}^{k}(I_{\Delta^{v}})\, t^{j}.
$$

El polinomio de Hilbert–Poincaré de $k[\Delta^{v}]$ no depende del cuerpo, y la
suma alternada de los Betti bigraduados lo reconstruye; por tanto

$$
K(\mathbb{Q}[\Delta^{v}]; t)
= K(\mathbb{F}_2[\Delta^{v}]; t)
= K(\mathbb{F}_3[\Delta^{v}]; t).
$$

Si $D = \dim(\Delta^{v}) + 1$ y $h_{\Delta^{v}}(t)$ es el $h$-vector, la
identidad de Stanley da

$$
K(k[\Delta^{v}]; t) = (1 - t)^{n - D} h_{\Delta^{v}}(t),
\qquad K(0) = 1, \qquad K(1) = 0
$$

para todo complejo propio. En `rp2` la tabla sobre $\mathbb{F}_2$ añade
$(3,6,1)$ y $(4,6,1)$; los signos $(-1)^{3}$ y $(-1)^{4}$ se cancelan y el
polinomio-K coincide con el de $\mathbb{Q}$ y $\mathbb{F}_3$. La característica
cambia la tabla, no su suma alternada.

### 24.3 Complejo de Morse reducido (`H_UNI_81`)

El emparejamiento canónico de Forman elige pares $(\sigma^{k}, \tau^{k+1})$ con
$\sigma \subset \tau$ y deja críticas las celdas no emparejadas. Los caminos
gradiente del diagrama de Hasse, recorridos con signo de incidencia, definen
matrices frontera enteras $d_k^{M}$ entre celdas críticas de grados $k$ y
$k+1$. El complejo reducido satisface

$$
d_{k-1}^{M} d_k^{M} = 0
$$

y su homología coincide con la del complejo original:

$$
\beta_k(K;\mathbb{Q})
= c_k - \operatorname{rango}_{\mathbb{Q}} d_{k+1}^{M}
       - \operatorname{rango}_{\mathbb{Q}} d_k^{M},
\qquad
\operatorname{Tors} H_k(K;\mathbb{Z})
= \operatorname{Tors} H_k(M_{*}(V);\mathbb{Z}),
$$

con $c_k$ el número de celdas críticas de grado $k$. La torsión se lee de los
factores de Smith de $d_{k+1}^{M}$ y se indexa con el corrimiento
$T_k = \operatorname{Tors} H_k$. En `rp2` la compresión es
$[1,6,15,10] \to [1,1,1]$ con $d_2^{M} = (2)$, que conserva
$T_1 = \mathbb{Z}/2$; en `toro_7` es $[1,7,21,14] \to [1,2,1]$ con
$d_1^{M} = d_2^{M} = 0$.

### 24.4 Síntesis Hodge–Hilbert–Morse (`H_UNI_82`)

Las tres construcciones se acoplan en la identidad por grado

$$
\operatorname{tr}(P_{harm,k})
= \beta_k(K;\mathbb{Q})
= c_k - \operatorname{rango}_{\mathbb{Q}} d_{k+1}^{M}
       - \operatorname{rango}_{\mathbb{Q}} d_k^{M},
$$

válida en los diez testigos y en los `188` complejos propios con $n \le 4$. El
vector crítico satisface las desigualdades de Morse, el polinomio-K es
invariante en los tres cuerpos y la torsión de Smith se conserva. La misma
identidad muestra por qué las tres lentes no son redundantes: Hodge mide la
geometría racional, Hilbert la tabla bigraduada y Morse la compresión entera.

### 24.5 Cierre (`H_UNI_83`)

El bloque `moore_penrose_k_polinomio` es aditivo y determinista, sin `float`,
red, reloj ni rutas absolutas. La auditoría exhaustiva recorre `188` complejos
propios con $n \le 4$ ($4 + 18 + 166$) con $0$ fallos; los diez testigos son
los siete del corpus más `agujereado_3`, `agujereado_4` y
`triangulo_con_arista`. Las cinco leyes `H_UNI_79`–`H_UNI_83` se cumplen en
corpus, controles y barrido, y el recibo las sella con el resto del puente.

---

## 25. Polinomios de Morse–Betti, pseudo-determinante y Dehn–Sommerville (`v0.20.0`)

`v0.19.0` construyó los operadores exactos del complejo; `v0.20.0` los resume en
tres **certificados escalares enteros**: una identidad polinomial que separa la
parte perfecta de cada cuerpo de la torsión, el determinante del Laplaciano
restringido a su imagen, y el `h`-vector de Stanley–Reisner con su simetría.
Ninguno necesita resolver un sistema numérico: todo sale de rangos, del
polinomio característico exacto y de la forma de Smith ya calculada.

### 25.1 Polinomio de Morse–Betti (`H_UNI_84`)

Sea `M` el complejo de Morse reducido de `v0.19.0`, con `c_k` puntos críticos en
grado `k`. Para un cuerpo `k` escribimos

```
P_M(t)     = Σ_k c_k t^k,
P_Δ^k(t)   = Σ_k β_k^k t^k,          β_k^k = dim H_k(Δ; k),
Q^k(t)     = Σ_k rango_k(d^M_{k+1}) t^k.
```

Entonces se cumple, coeficiente a coeficiente,

```
P_M(t) − P_Δ^k(t) = (1 + t) Q^k(t).
```

La identidad es exacta y tiene dos consecuencias inmediatas: `Q^k` tiene
coeficientes no negativos, y el complejo de Morse es **perfecto sobre `k`** si y
solo si `Q^k = 0`. La comparación entre cuerpos detecta la torsión: en `rp2` el
vector crítico es `[1,1,1]` y

```
Q^F2 = [0,0,0],      Q^Q = Q^F3 = [0,1,0],
```

de modo que `rp2` es perfecto sobre `F_2` (donde `β = [1,1,1]`) pero no sobre
`Q` ni `F_3` (donde `β = [1,0,0]`): la `2`-torsión de `H_1(rp2; Z)` es
exactamente el defecto de perfectibilidad. La ley se verifica en los tres cuerpos
sobre los diez testigos y sobre los `188` complejos propios, sin excepciones.

### 25.2 Pseudo-determinante entero (`H_UNI_85`)

El Laplaciano `L_k ∈ Z^{f_k × f_k}` es simétrico y semidefinido positivo, con
`β_k = dim ker L_k` valores propios nulos. Su polinomio característico se escribe,
con coeficientes enteros y `a_0 = 1`,

```
det(t I − L_k) = t^{β_k} Σ_{j=0}^{r_k} (−1)^j a_j t^{r_k−j},      r_k = rango L_k.
```

El **pseudo-determinante** es el producto de los valores propios no nulos,

```
det^*(L_k) = a_{r_k} > 0.
```

Dos controles lo enlazan con lo ya construido. Primero, la traza del
pseudoinverso de Moore–Penrose coincide con la razón de los dos últimos
coeficientes:

```
a_{r_k−1} / a_{r_k} = tr(L_k^+).
```

Segundo, la torsión de Smith de los grados vecinos divide al determinante:

```
(Π T_k²) · (Π T_{k−1}²)  |  det^*(L_k),
```

donde `T_k` son los factores invariantes mayores que `1` de la frontera `d_k`.
En `rp2`, con `T_0 = T_1 = (2)` y `T_2 = 0`, el grado `k = 1` tiene
`cuadrado_torsion = 4` y `det^*(L_1) = 40310784 = 4 · 10077696`. La tabla de
testigos es

```
testigo              c              det^*(L_k)                          tr(L_k^+)
rp2                  [1,1,1]        [7776, 40310784, 5184]              [5/6, 20/3, 35/6]
toro_7               [1,2,1]        [117649, 83047723206, 705894]       [6/7, 37/6, 223/42]
esfera_2             [1,0,1]        [64, 4096, 64]                      [3/4, 3/2, 3/4]
ciclo_3_frustrado    [1,1]          [9, 9]                              [2/3, 2/3]
```

El pseudo-determinante mide el volumen del Laplaciano sobre su imagen y es
invariante bajo la compresión de Morse, igual que la torsión.

### 25.3 `h`-vector y Dehn–Sommerville (`H_UNI_86`)

Extendemos el `f`-vector con la cara vacía, `f_{−1} = 1`, y ponemos
`D = dim Δ + 1`. El `h`-vector de Stanley–Reisner es

```
h_i = Σ_{j=0}^{i} (−1)^{i−j} C(D − j, i − j) f_{j−1},      i = 0, …, D.
```

Se certifican cuatro identidades exactas:

```
h_0 = 1,          Σ_i h_i = f_{D−1},
h_D = (−1)^D χ(Δ),          χ(Δ) = Σ_{j=−1}^{dim Δ} (−1)^j f_j = 1 + χ̃(Δ),
h(−1) = Σ_i (−1)^i h_i = Σ_{j=0}^{D} (−1)^j 2^{D−j} f_{j−1}.
```

La tercera es el **defecto de Dehn–Sommerville**: el último coeficiente está
fijado por la característica de Euler (contando la cara vacía). Para una esfera
de homología conexa y sin torsión, `β̃_k = δ_{k,dim}` implica la simetría
`h_i = h_{D−i}`; el converso se comprueba en los diez testigos, donde la simetría
caracteriza exactamente a las cinco esferas de homología

```
esfera_2              h = [1,1,1,1]        (simétrica, esfera)
ciclo_3_frustrado     h = [1,1,1]          (simétrica, esfera)
c3_join_c3            h = [1,2,3,2,1]      (simétrica, esfera)
toro_7                h = [1,4,10,−1]      (no simétrica, χ = 1)
rp2                   h = [1,3,6,0]        (no simétrica)
triangulo_con_arista  h = [1,1,−1,0]       (no simétrica)
```

`toro_7` ilustra la convención: `χ = 1 − 7 + 21 − 14 = 1`, luego
`h_3 = (−1)^3 · 1 = −1`, coherente con `χ̃ = 0`.

### 25.4 Síntesis y barrido exhaustivo (`H_UNI_87`)

Por grado, la compresión de Morse, el pseudo-determinante y el `h`-vector dicen
lo mismo:

```
c_k − rango_k(d^M_{k+1}) − rango_k(d^M_k) = β_k,
a_{r_k−1} / a_{r_k} = tr(L_k^+),
h_D = (−1)^D χ(Δ).
```

La auditoría recorre todos los complejos simpliciales propios con `n ≤ 4`
(`4 + 18 + 166 = 188`), en `Q`, `F_2` y `F_3`, y exige las tres familias de
identidades: `0` fallos.

### 25.5 Cierre (`H_UNI_88`)

El bloque `morse_betti_determinante_dehn` es aditivo y determinista: no usa
`float`, red, reloj ni rutas absolutas, y sus `7` límites y `5` leyes
`H_UNI_84`–`H_UNI_88` quedan sellados en el recibo. La compatibilidad con
`v0.1.0`–`v0.19.0` se verifica comparando sección por sección contra el commit
`v0.19.0`; las secciones previas permanecen byte a byte idénticas.

---

## 26. Rigidez, Laman y la geometría del icosaedro (`v0.21.0`)

La homología mide agujeros; la rigidez mide cuántos movimientos internos
admiten las realizaciones de un grafo. `v0.21.0` certifica esa segunda lectura
con álgebra lineal exacta sobre `Q` y con la extensión cuadrática `Q(√5)`.

### 26.1 Matriz de rigidez y grados de libertad

Sea `G = (V, E)` un grafo con `n = |V|` vértices y sea `p: V → Q^d` una
configuración. La matriz de rigidez `R_d(G, p)` tiene una fila por arista
`{i, j}` y por coordenada, con entradas

```
R[{i,j}, i·d + t] = p_i(t) − p_j(t),    R[{i,j}, j·d + t] = p_j(t) − p_i(t),
```

y ceros en las demás. Su núcleo son los **movimientos infinitesimales**: los
`u ∈ Q^{dn}` con `(p_i − p_j)·(u_i − u_j) = 0` para toda arista. Las
traslaciones (`d` parámetros) y, en `d = 2`, la rotación (un parámetro) están
siempre en el núcleo, de modo que

```
grados de libertad internos = d·n − rango R_d(G, p) − C(d, 2).
```

La configuración usada es la curva de momentos `P_n`: `p_i = (2^{i+1},
3^{i+1})` en el plano y `p_i = (2^{i+1}, 3^{i+1}, 5^{i+1})` en el espacio.

**Lema (el rango en `P_n` es el rango genérico).** El rango de `R_d(G, p)` es
el máximo de los rangos de sus menores, cada uno un polinomio de coeficientes
enteros en las coordenadas de `p`. Si todos los puntos de `Q^{dn}` dieran rango
menor que `r`, todos los menores de tamaño `r` se anularían sobre `Q^{dn}` y,
por densidad de `Q^{dn}` en `C^{dn}`, serían idénticamente nulos. Luego el rango
máximo sobre `Q` es el genérico sobre `C`; y como `P_n` es genérica para las
condiciones de Laman (lo certifica el barrido), el rango calculado en `P_n` es
el genérico.

El rango se obtiene por eliminación de Gauss con `Fraction`: pivotes exactos,
sin tolerancias ni redondeos. Todas las operaciones son `+`, `−`, `×`, `/`
sobre racionales, de modo que el resultado es reproducible bit a bit.

### 26.2 El teorema de Laman como certificado finito (`H_UNI_89`)

**Teorema (Laman, 1970).** Un grafo `G` con `n ≥ 2` vértices es mínimamente
rígido en el plano si y solo si

```
|E| = 2n − 3      y      |E'| ≤ 2n' − 3  para todo subgrafo con n' ≥ 2.
```

La condición se comprueba en el módulo recorriendo todos los subconjuntos de
vértices; el barrido exhaustivo sobre los `1098` grafos con `n ≤ 5` verifica
las equivalencias

```
independencia de filas de R₂(G, P_n)  ⇔  independencia de Laman,
rango máximo con |E| = 2n − 3          ⇔  G de Laman,
minimalidad (toda arista es esencial)  ⇔  G de Laman,
2n − 3 − rango R₂(G, P_n) ≥ 0.
```

El recuento: `128` grafos alcanzan `|E| = 2n − 3`, de ellos `108` son de Laman
y `20` no; los `20` restantes tienen un subgrafo sobrecargado y su rango cae
por debajo de `2n − 3`. El mínimo de grados de libertad internos es `0`, que es
la cota inferior correcta: la rigidez nunca produce libertad negativa.

### 26.3 Maxwell en tres dimensiones (`H_UNI_90`)

En `d = 3` la cota de Maxwell es `rango R₃(G, p) ≤ 3n − 6`, y `G` es
**isostático** si `|E| = 3n − 6` y el rango es máximo. Para los completos,

```
rango R₃(K_n, P_n) = 3n − 6 = 3, 6, 9   (n = 3, 4, 5).
```

De los sólidos platónicos son isostáticos el tetraedro (`6 = 3·4 − 6`), el
octaedro (`12 = 3·6 − 6`) y el icosaedro (`30 = 3·12 − 6`). El cubo
(`12 < 18`) y el dodecaedro (`30 < 54`) no son rígidos: admiten `6` y `24`
grados de libertad. La `16`-celda tiene `24` aristas frente a `18` restricciones
independientes, luego es rígida pero con `6` auto-esfuerzos. La `5`-celda es rígida
con `1` auto-esfuerzo. La clasificación no usa coordenadas especiales: la
cuenta de Maxwell y el rango exacto deciden.

### 26.4 El cuerpo `Q(√5)` y las coordenadas platónicas (`H_UNI_91`)

Los elementos se representan como `a + b√5` con `a, b ∈ Q`. La suma y el
producto son las fórmulas de la extensión cuadrática,

```
(a + b√5)(c + d√5) = (ac + 5bd) + (ad + bc)√5,
(a + b√5)^{-1}     = (a − b√5)/(a² − 5b²)      (a² ≠ 5b²),
```

y el orden es exacto: si `u = a + b√5` y `v = c + d√5`, la diferencia
`u − v = α + β√5` tiene el signo de `α` cuando `α, β` tienen el mismo signo;
en caso contrario el signo se decide comparando `α²` con `5β²`. No hay
aproximaciones en ninguna comparación.

Con `φ = (1 + √5)/2` y las coordenadas canónicas

```
icosaedro:   (0, ±1, ±φ)                    y permutaciones cíclicas,
dodecaedro:  (0, ±1/φ, ±φ)  y  (±1, ±1, ±1),
```

se verifican exactamente `12` y `20` vértices, `30` aristas cada uno, y

```
arista²(ico) = 4,          R²(ico) = 5/2 + (1/2)√5,
arista²(dod) = 6 − 2√5,    R²(dod) = 3.
```

Por ejemplo, la arista `(0, 1, φ)–(0, −1, φ)` del icosaedro mide `4`; la
arista `(1, 1, 1)–(0, 1/φ, φ)` del dodecaedro mide

```
1 + (1 − 1/φ)² + (1 − φ)² = 1 + 1/φ⁴ + 1/φ²
                          = 1 + (5 − 3φ) + (2 − φ)
                          = 8 − 4φ = 6 − 2√5,
```

usando `1 − 1/φ = 1/φ²`, `1/φ² = 2 − φ` y `φ² = φ + 1`. Las `20` caras del
icosaedro son triángulos equiláteros; las `12` del dodecaedro son pentágonos
planos y regulares. La dualidad intercambia `12` vértices con `20` caras y
conserva las `30` aristas. El número áureo aparece en cuatro identidades:

```
arista²(ico)/arista²(dod) = 4/(6 − 2√5) = φ²,
diagonal²/lado² en el pentágono regular = φ²  (luego diagonal/lado = φ),
R²(ico) − R²(dod) = (5/2 + √5/2) − 3 = (√5 − 1)/2 = 1/φ,
φⁿ = Fₙφ + Fₙ₋₁                             (n = 0, …, 12).
```

La primera sale de multiplicar por el conjugado: `4(6 + 2√5)/16 = (3 +
√5)/2 = φ²`. La segunda es la semejanza del triángulo áureo: en un pentágono
regular de lado `s` y diagonal `d`, la razón `d/s` satisface `d/s = 1 +
s/d`, es decir `(d/s)² = (d/s) + 1 = φ²`. La tercera es `φ − 1 = 1/φ`. La
cuarta se prueba por inducción con `φ² = φ + 1`.

### 26.5 Fronteras, `h`-vector y esferas (`H_UNI_92`)

Para un complejo simplicial de dimensión `D − 1` con `f`-vector
`f = (f₀, …, f_{D−1})`, el `h`-vector es

```
h_i = Σ_{j=0}^{i} (−1)^{i−j} C(D − j, i − j) f_{j−1},   f_{−1} = 1.
```

Si el complejo es una esfera de homología, la dualidad de Dehn–Sommerville da
`h_i = h_{D−i}`. En los testigos:

```
tetraedro   f = [4, 6, 4]           h = [1, 1, 1, 1]        χ = 2
octaedro    f = [6, 12, 8]          h = [1, 3, 3, 1]        χ = 2
icosaedro   f = [12, 30, 20]        h = [1, 9, 9, 1]        χ = 2
5-celda     f = [5, 10, 10, 5]      h = [1, 1, 1, 1, 1]     χ = 0
16-celda    f = [8, 24, 32, 16]     h = [1, 4, 6, 4, 1]     χ = 0
```

Todos los `h` son palindrómicos, y la característica de Euler satisface
`χ(S^{D−1}) = 1 + (−1)^{D−1}`: `2` para `D = 3` y `0` para `D = 4`. El
dodecaedro no es simplicial, pero su frontera cumple `V − E + F = 20 − 30 + 12
= 2`.

### 26.6 Cierre (`H_UNI_93`)

El bloque `rigidez_grados_libertad_platonica` es aditivo y determinista: no usa
`float`, red, reloj ni rutas absolutas, y sus `10` límites y `5` leyes
`H_UNI_89`–`H_UNI_93` quedan sellados en el recibo. El verificador autónomo
recalcula el barrido, la tabla, la geometría y las fronteras sin importar la
biblioteca, y la compatibilidad con `v0.1.0`–`v0.20.0` compara sección por
sección contra el commit `v0.20.0`.

---

## 27. Laplaciano de rigidez, Cauchy–Dehn y dualidad polar (`v0.22.0`)

`v0.21.0` certificó el rango de `R(p)`. `v0.22.0` estudia el operador
`K(p) = R(p)ᵀR(p)`, su núcleo descompuesto en los movimientos triviales y los
modos internos, la pérdida mínima de rango al suprimir una arista, el contraste
dimensional de `K₃,₃` y la geometría métrica de los sólidos platónicos a través
de Gram y de la dualidad polar. Todo sigue siendo álgebra lineal exacta sobre
`Q(√5)`.

### 27.1 El Laplaciano y la descomposición del núcleo (`H_UNI_94`)

Con `R = R₃(G, p) ∈ M_{3m×3n}(Q(√5))`, el Laplaciano de rigidez es

```
K = RᵀR ∈ M_{3n×3n},      K = Kᵀ,      uᵀKu = ‖Ru‖² ≥ 0.
```

De `ker K = ker(RᵀR) = ker R` y del teorema del rango,

```
rang K = rang R,      dim ker K = 3n − rang R.
```

El subespacio trivial es el álgebra de Lie del grupo euclidiano,

```
se(3) = span{ t₁, t₂, t₃, ω₁, ω₂, ω₃ },
t_a(i) = e_a,      ω_a(i) = e_a × p_i,
```

con `dim se(3) = 6` porque las coordenadas no son coplanarias. Cada generador
anula `R(p)`:

```
R t_a = 0,      R ω_a = 0      (pues (p_i − p_j)·(e_a × p_i − e_a × p_j) = 0).
```

Los **modos internos** son el complemento

```
ker R = se(3) ⊕ M_int,      dim M_int = dim ker R − 6.
```

La tabla exacta de los siete casos certifica la descomposición:

```
caso                  n    m   rang R   dim ker   dim M_int   isostático
tetraedro             4    6      6         6          0          sí
octaedro              6   12     12         6          0          sí
icosaedro            12   30     30         6          0          sí
cubo                  8   12     12        12          6          no
cubo + 6 diag. cara   8   18     18         6          0          sí
dodecaedro           20   30     30        30         24          no
dodeca + 24 diag.cara 20  54     54         6          0          sí
```

Para el cubo y el dodecaedro se registran los `6` y `24` vectores canónicos
de `M_int`: se parte de la base canónica de RREF del núcleo y se retienen, en
orden, los vectores que amplían el rango de `se(3)`; se comprueba
`R m = 0` para cada uno y

```
rang(se(3) ∪ M_int) = 6 + dim M_int,
```

de modo que los modos son explícitos y no una mera cuenta dimensional. El
cubo y el dodecaedro son los dos únicos sólidos platónicos flexibles sin
diagonales: sus modos internos se eliminan exactamente al añadir una diagonal
por cara (cubo: `6`) o dos por cara (dodecaedro: `24`).

### 27.2 Cauchy–Dehn: la pérdida mínima de rango (`H_UNI_95`)

En una realización isostática `m = 3n − 6` y `rang R = 3n − 6`. Suprimir una
arista `e` equivale a borrar su fila de `R`. Si esa fila era independiente, el
rango baja exactamente en uno:

```
rang R_{E∖{e}} = 3n − 7,      dim M_int = 1,
```

y el único modo interno es un **mecanismo** que satisface `R_{E∖{e}} m = 0`.
El cálculo exacto sobre las cinco realizaciones isostáticas (tetraedro,
octaedro, icosaedro, cubo con `18` aristas y dodecaedro con `54`) da, en todas,

```
caída de rango = 1,      grados internos = 1,      mecanismo ≠ 0.
```

Esto realiza la lectura infinitesimal de Cauchy–Dehn: al quitar una sola
restricción independiente se pierde exactamente una unidad de rango —el
mínimo posible al borrar una fila— y el sólido convexo deja de ser
infinitesimalmente rígido.

### 27.3 El contraste dimensional de `K₃,₃`

El grafo bipartito completo `K₃,₃` tiene `n = 6` y `m = 9`. En el plano,
`2n − 3 = 9`, de modo que la cuenta de Laman se satura. Tres realizaciones
separan los regímenes:

```
realización              rang 2D   rang 3D   dim M_int(3D)   autotensión
genérica                    9          9            3              0
sobre una cónica plana      8          8            4              1
dos planos paralelos        —          9            3              —
```

En `2D` genérico `rang = 9 = 2·6 − 3`: `K₃,₃` es isostático y de Laman. En
`3D` la cota de rango es `3n − 6 = 12` y la cuenta de Maxwell exige
`m ≥ 3n − 6`, pero aquí `m = 9` y el rango genérico vale solo `9`:

```
dim M_int = 3n − 6 − rang R = 12 − 9 = 3.
```

La realización sobre la cónica plana `(t, t², 0)` es singular: baja a rango
`8` tanto en `2D` como en `3D`, deja `4` grados internos y una autotensión
(`9 − 8 = 1`). En cambio, los dos planos paralelos **no** rebajan el rango
(`9`, tres grados internos y ninguna autotensión, `9 − 9 = 0`): son el control
negativo que descarta la lectura
ingenua de que cualquier coplanariedad por pares degenera la configuración.
La degeneración verdadera es la que proviene de la cónica, no de los planos.

### 27.4 Gram y dualidad polar (`H_UNI_96`)

Para las coordenadas centradas `p_i`, la matriz de Gram es

```
G = P Pᵀ,      G_{ij} = p_i · p_j ∈ Q(√5).
```

Como los cinco sólidos tienen centro en el origen y generan `R³`, `rang G = 3`.
La diagonal es constante y los cocientes `G_{ij}/G_{ii}` son cosenos exactos:

```
sólido       R²                    cosenos normalizados
tetraedro    3                     {1, −1/3}
cubo         3                     {1, 1/3, −1/3, −1}
octaedro     1                     {1, 0, −1}
icosaedro    5/2 + (1/2)√5         {1, ±(1/5)√5, −1}
dodecaedro   3                     {1, 1/3, ±(1/3)√5, −1/3, −1}
```

El polar se realiza por centroides de cara,

```
c_f = (1/|f|) Σ_{v∈f} p_v,
```

y dos caras son adyacentes en el dual cuando comparten una arista. Las
aristas del polar tienen longitud al cuadrado constante:

```
sólido        V*/E*/F*           arista² del dual
tetraedro     4/6/4              8/9
cubo → octa   6/12/8             2
octa → cubo   8/12/6             4/9
ico → dodeca  20/30/12           2/3 + (2/9)√5
dodeca → ico  12/30/20           6/5 + (2/5)√5
```

Los recuentos coinciden con la dualidad combinatorial `TET↔TET`, `CUB↔OCT`,
`ICO↔DOD`, y las longitudes confirman que el polar de un sólido regular es el
sólido dual, sin una sola aproximación numérica.

### 27.5 Cierre (`H_UNI_97`)

El bloque `laplaciano_rigidez_cauchy_dualidad` es aditivo y determinista, sin
`float`, red, reloj ni rutas absolutas. Contiene `30` modos internos
explícitos (`6` del cubo y `24` del dodecaedro), `5` mecanismos de
Cauchy–Dehn, `10` límites y `4` leyes `H_UNI_94`–`H_UNI_97`. El verificador
autónomo recalcula las cinco secciones con sus propios medios y compara el
diccionario completo: cualquier entero, fracción, coordenada o vector de modo
alterado se detecta aunque el sello se rehaga. La compatibilidad con
`v0.1.0`–`v0.21.0` se comprueba sección por sección contra el commit de
`v0.21.0`.

## 28. Maxwell–Calladine, autotensiones y prestress (`v0.23.0`)

`v0.22.0` estudió el operador `K = RᵀR` y descompuso su núcleo. `v0.23.0`
cierra el lado dual de esa historia con cuatro piezas encadenadas: la identidad
de Maxwell–Calladine, la matriz de tensiones de una autotensión, la dualidad de
Gale en codimensión dos y el certificado de prestress semidefinido con su
control negativo. Todo es álgebra lineal exacta sobre `Q(√5)`; no hay `float`
ni redondeo.

### 28.1 La identidad de Maxwell–Calladine (`H_UNI_98`)

Sea `R = R_d(G, p) ∈ M_{m×dn}(Q(√5))` la matriz de rigidez de un grafo `G` con
`n` vértices, `m` aristas y puntos `p_i ∈ Q(√5)^d` que afínmente generan
`R^d`. El subespacio de movimientos triviales infinitesimales tiene dimensión
`d(d+1)/2` (las `d` traslaciones y los `d(d−1)/2` giros). Por el teorema del
rango,

```
dim ker R = d n − rang R = d(d+1)/2 + dof_int,
s = m − rang R,
```

y restando ambas expresiones se obtiene la **identidad de Maxwell–Calladine**

```
dof_int − s = d n − d(d+1)/2 − m.
```

Los diecisiete casos la cumplen exactamente:

```
caso                       n    m    rango   internos   s
tetraedro                  4    6      6         0        0
octaedro                   6   12     12         0        0
icosaedro                 12   30     30         0        0
cubo                       8   12     12         6        0
cubo + 6 diag.             8   18     18         0        0
dodecaedro                20   30     30        24        0
dodecaedro + diag.        20   54     54         0        0
K₃,₃ en 2D                 6    9      9         0        0
K₃,₃ genérico 3D           6    9      9         3        0
K₃,₃ sobre cónica          6    9      8         4        1
K₅                         5   10      9         0        1
K₆                         6   15     12         0        3
tetraedro − arista         4    5      5         1        0
octaedro − arista          6   11     11         1        0
icosaedro − arista        12   29     29         1        0
cubo + diag. − arista      8   17     17         1        0
dodecaedro + diag. − arista
                          20   53     53         1        0
```

Los siete casos platónicos tienen `s = 0`: su flexibilidad es cinemática pura
(`6` modos internos en el cubo, `24` en el dodecaedro). Las cinco realizaciones
isostáticas de `H_UNI_95` con una arista suprimida (`m = 3|V| − 7`) tienen un
grado interno y ninguna autotensión: quitar la arista canónica de un isostático
introduce un mecanismo sin crear tensión. Las autotensiones aparecen solo en las
realizaciones singulares. El caso `K₃,₃` sobre la cónica `(t, t², 0)`, `t =
0,…,5`, es el testigo decisivo: es coplanar (`dim_aff = 2`), tiene `dof_int = 4`
y una autotensión, y muestra que la dimensión afín, no el número de vértices,
gobierna las cotas siguientes.

### 28.2 La matriz de tensiones y la cota afín (`H_UNI_99`)

Una autotensión es un `ω ∈ ker(Rᵀ)`, es decir, un peso por arista que equilibra
cada vértice:

```
Σ_{j∼i} ω_{ij} (p_i − p_j) = 0      para todo i.
```

Su matriz de tensiones es la matriz simétrica `n×n`

```
Ω(ω)_{ii} = Σ_{j∼i} ω_{ij},      Ω(ω)_{ij} = −ω_{ij}   (i ≠ j).
```

**Lema.** `Ω 1 = 0` y `Ω p_k = 0` para cada coordenada `k`.

*Demostración.* La fila `i` de `Ω 1` es `Σ_j Ω_{ij} = Σ_{j∼i} ω_{ij} −
Σ_{j∼i} ω_{ij} = 0`. La fila `i` de `Ω p_k` es

```
Σ_j Ω_{ij} p_{jk}
  = (Σ_{j∼i} ω_{ij}) p_{ik} − Σ_{j∼i} ω_{ij} p_{jk}
  = Σ_{j∼i} ω_{ij} (p_{ik} − p_{jk}),
```

que es exactamente la coordenada `k` del equilibrio en el vértice `i`; es nula
por ser `ω` autotensión. ∎

La forma bilineal de la incidencia da la identidad estructural

```
Ω(ω) = Bᵀ diag(ω) B,      B ∈ M_{m×n},      B_e = e_i − e_j,
```

donde `B` es la matriz de incidencia aristas–vértices. El certificado compara
`Bᵀ diag(ω) B` con `Ω(ω)` entrada a entrada en las cinco autotensiones. La
identidad no es `Rᵀ diag(ω) R`: esa matriz es `dn × dn`, mientras que `Ω` es
`n × n`; ambas viven en espacios distintos y no deben confundirse.

Como `1, p_1, …, p_d` son linealmente independientes cuando `dim_aff = d`, el
rango de `Ω` está acotado por

```
rang Ω ≤ n − (dim_aff + 1).
```

La cota es afín, no `n − 4`:

```
caso          n   dim_aff   cota   rango Ω
K₃,₃ cónica    6      2        3       3
K₅             5      3        1       1
K₆             6      3        2     1,2,1
```

En la cónica coplanar `n − 4 = 2` sería falsa: el rango es `3 = 6 − 3`. En `K₅`
la cota `1` es alcanzada por `Ω = g gᵀ`; en `K₆` las tres autotensiones tienen
rangos `1, 2, 1`, y la tensión uniforme alcanza la cota `2`.

### 28.3 Dualidad de Gale (`H_UNI_100`)

En `K₅`, con `n = d + 2`, la configuración tiene una única relación afín

```
g = (2, −1, −1, −1, 1),      Σ g_i = 0,      Σ g_i p_i = 0.
```

El vector de Gale produce la autotensión

```
ω_{ij} = −g_i g_j,
```

que equilibra cada vértice porque `Σ_j ω_{ij} (p_i − p_j) = −g_i Σ_j g_j
(p_i − p_j) = −g_i (p_i Σ g_j − Σ g_j p_j) = 0`. La matriz de tensiones es el
producto externo

```
Ω = g gᵀ ≥ 0,      rang Ω = 1 = n − d − 1,      inercia (1,0,4),
```

y sus entradas explícitas se comprueban una a una. Sus `31` menores principales
son no negativos, luego `Ω ⪰ 0` se certifica también sin apelar a la
factorización. Es un certificado **algebraico** de prestress: se certifican
simetría, equilibrio, rango y semidefinición por menores, no una conclusión
física sobre estabilidad.

### 28.4 Prestress en `K₆` y control negativo (`H_UNI_101`)

`K₆` es el octaedro (doce aristas) más sus tres diagonales antipodales, con
`n = 6`, `m = 15`. La tensión uniforme

```
ω = 2   en las doce aristas del octaedro,      ω = −4   en las tres diagonales
```

es una autotensión. Su matriz de tensiones, con `P` la permutación de pares
`(0,1)(2,3)(4,5)` y `J` la matriz de unos, es

```
Ω = 6I + 6P − 2J.
```

De ahí se verifica exactamente

```
Ω² = 12 Ω,      tr Ω = 24,      rango Ω = 2 = n − 4,
inercia (2,0,4),      espectro {12,12,0,0,0,0},
```

luego `Ω ≥ 0`: hay certificado de prestress. Sus `63` menores principales son
no negativos. El control negativo es la cónica. Su única autotensión tiene
inercia `(2,1,3)`: es indefinida, y como el espacio de autotensiones es
unidimensional, **ninguna** tensión de ese espacio es semidefinida. El
recuento `35` de `63` menores principales negativos corresponde al orden
canónico de vértices, que fija el representante de `ω`, y no es un
invariante: `ω` y `−ω` son la misma autotensión, y con el cambio de signo los
menores de orden impar cambian de signo, de modo que el recuento pasa de `35`
a `17`; una escala positiva, en cambio, no lo altera. El invariante —por la
ley de inercia de Sylvester— es que `Ω` es **indefinida** de rango `3` (la
inercia pasa de `(2,1,3)` a `(1,2,3)`). Como `Ω` sólo depende de `(G, ω)` y
no de las coordenadas, la indefinición es además independiente de la
realización. El contraste `K₆` semidefinido frente a cónica indefinida es el
testigo cuantitativo del bloque.

El mismo contraste se lee en el rango, enlazando con la configuración
`planos_paralelos` de `H_UNI_95`: rango `9`, `3` grados internos y `s = 0` frente
a la cónica, rango `8`, `4` grados internos y `s = 1`. La diferencia de un grado
de libertad y una autotensión separa la realización genérica de la coplanar.

### 28.5 Cierre (`H_UNI_102`)

El bloque `maxwell_calladine_prestress` es aditivo y determinista, sin `float`,
red, reloj ni rutas absolutas. Contiene `17` casos de la cuenta de Maxwell (doce
del bloque anterior y cinco isostáticos con una arista suprimida), `5`
autotensiones explícitas (una en la cónica, una en `K₅` y tres en `K₆`), un
certificado de Gale con menores principales, dos certificados de prestress
semidefinido y un control negativo, el contraste de rango con `H_UNI_95`, `7`
límites y `5` leyes `H_UNI_98`–`H_UNI_102`. El verificador autónomo recalcula las
cuatro secciones con sus propios medios —incluidas la incidencia `B` y los
menores principales— y compara el diccionario completo: cualquier entero,
fracción o entrada de matriz alterada se detecta aunque el sello se rehaga. La
compatibilidad con `v0.1.0`–`v0.22.0` se comprueba sección por sección contra el
commit de `v0.22.0`.

## 29. Rigidez en 4D, representación de tensiones, teorema sin-PSD y atlas estructural del prestress (`v0.24.0`)

`v0.23.0` cerró el lado dual de la rigidez en `d = 3`. Este capítulo sube a
`d = 4`, analiza la representación de tensiones bajo el grupo de simetría del
politopo —lo que conduce a un teorema de inexistencia de autotensiones
semidefinidas positivas— y cierra además la estructura fina de los
certificados de `v0.23.0` en las siete piezas `A1`–`A7`. Todo es álgebra lineal
exacta sobre `Q(√5)`; no se usa `float`, red, reloj ni rutas absolutas. Los
`600`-celdas y `120`-celdas quedan fuera de alcance y no se afirma nada sobre
ellos.

### 29.1 La identidad de Maxwell–Calladine en 4D (`H_UNI_103`)

Para un grafo `G` con `n` vértices, `m` aristas y puntos `p_i ∈ Q(√5)^4` que
afínmente generan `R^4`, sea `R ∈ M_{m×4n}` la matriz de rigidez. El espacio de
movimientos triviales infinitesimales tiene dimensión `4 + 6 = 10` (cuatro
traslaciones y seis giros). Por el teorema del rango,

```
dim ker R = 4n − rang R = 10 + dof_int,      s = m − rang R,
```

de donde

```
dof_int − s = 4n − 10 − m.
```

Los tres politopos se realizan con coordenadas enteras exactas:

```
caso                  n    m    rango   internos   s
16-celdas             8   24     22         0        2
teseracto            16   32     32        22        0
24-celdas            24   96     86         0       10
```

El `16`-celdas es `{±e_1,…,±e_4}` con aristas de distancia al cuadrado `2`;
el `24`-celdas es `{(±1,±1,0,0)}` bajo permutaciones, también con aristas de
norma al cuadrado `2`; el teseracto es `(±1)^4` con aristas de distancia de
Hamming uno. En los tres casos el espacio trivial tiene rango exacto `10`.

### 29.2 Matrices de tensiones y cota afín (`H_UNI_104`)

Una autotensión `ω ∈ ker(Rᵀ)` cumple el equilibrio en cada vértice:

```
Σ_{j∼i} ω_{ij} (p_i − p_j) = 0.
```

Se define la matriz simétrica

```
Ω(ω)_{ii} = Σ_{j∼i} ω_{ij},      Ω(ω)_{ij} = −ω_{ij}   (i ≠ j).
```

El equilibrio implica, para cada dirección coordenada `k`,

```
(Ω(ω) p_k)_i = Σ_{j∼i} ω_{ij} (p_i − p_j)_k = 0,
```

y sumando las coordenadas, `Ω(ω) 1 = 0`. Como `1, p_1, …, p_4` son
independientes (los puntos generan afínmente `R^4`), el núcleo contiene un
espacio de dimensión al menos `5`, luego

```
rang Ω(ω) ≤ n − 5.
```

La cota es la afín `n − (dim_aff + 1)`, no un `n − 5` nominal: en 3D el mismo
argumento da `n − (dim_aff + 1)` y `v0.23.0` ya mostró que la cónica coplanar
la alcanza. Aquí los rangos de una base exacta son

```
caso          n   cota   rangos de la base
16-celdas     8    3     2, 2
teseracto    16   11     (sin autotensiones)
24-celdas    24   19     10,10,10,8,10,14,10,10,10,16
```

Las diez matrices del `24`-celdas tienen inercia mixta —
`(5,5,14)`, `(4,4,16)`, `(7,7,10)`, `(8,8,8)`— y ninguna es semidefinida.

### 29.3 El carácter de la representación de tensiones (`H_UNI_105`)

Sea `G` un subgrupo finito del grupo de simetría del politopo, actuando por
matrices enteras ortogonales `M(g)`. (En el `16`-celdas se usa el grupo
completo `B4`; en el `24`-celdas, el subgrupo `W(D4)` de signos de producto
par, que basta para el teorema.) El espacio de aristas `E ≅ R^m` es una
representación de permutación, y el espacio de desplazamientos es
`V = R^4 ⊗ R^n`. La aplicación
de rigidez `R: V → E` es `G`-equivariante, y el espacio de autotensiones es
`S = ker(Rᵀ)`. Cuando `ker R` es exactamente el espacio de movimientos
triviales `T` (es decir, `dof_int = 0`), se tiene

```
dim S = m − (4n − dim T) = m − 4n + 10.
```

El carácter de `S` se calcula por la sucesión exacta
`0 → T → V → E → S → 0`:

```
χ_S(g) = χ_E(g) − χ_V(g) + χ_T(g).
```

Ahora bien, si `M = M(g)` y `F_v(g)` es el número de vértices fijados,

```
χ_E(g) = F_e(g),        (aristas fijadas como conjunto)
χ_V(g) = tr(M)·F_v(g),  (carácter de M ⊗ P)
χ_T(g) = tr(M) + (tr(M)² − tr(M²))/2,
```

porque `T = std ⊕ Λ²(std)`. Por tanto

```
χ_S(g) = F_e(g) − tr(M) F_v(g) + tr(M) + (tr(M)² − tr(M²))/2.
```

En la identidad, `F_e = m`, `F_v = n`, `tr M = 4`, `tr(M²) = 4`, y la fórmula
da `m − 4n + 10 = s`, como debe ser.

**El `16`-celdas.** Bajo `B4` (todas las matrices de permutación con signo,
`|B4| = 384`), el carácter toma solo tres valores:

```
χ_S:   2 (64 veces),   −1 (128),   0 (192).
```

Por ortogonalidad de caracteres,

```
⟨χ_S, 1⟩ = (64·2 + 128·(−1))/384 = 0,
⟨χ_S, χ_S⟩ = (64·4 + 128·1)/384 = 1,
```

luego `S` es irreducible de dimensión `2` y no contiene la trivial.

**El `24`-celdas.** Bajo `W(D4)` (signos de producto par, `|W(D4)| = 192`),
se comprueba la identidad de caracteres elemento a elemento:

```
χ_S = χ_{Λ²(std)} + χ_{std ⊗ det}.
```

Las multiplicidades son

```
⟨χ_S, χ_{Λ²(std)}⟩ = 1,     ⟨χ_S, χ_{std⊗det}⟩ = 1,
```

y las dimensiones suman `6 + 4 = 10 = dim S`. Como dos representaciones con el
mismo carácter son isomorfas, esto certifica la descomposición exacta
`S ≅ Λ²(std) ⊕ (std ⊗ det)`. El bloque también comprueba que cada elemento del
grupo preserva el conjunto de aristas, que su matriz es ortogonal y que el
promedio de Reynolds de la suma de la base es exactamente cero.

### 29.4 El teorema sin-PSD (`H_UNI_106`)

**Teorema.** Sea `G` un grupo finito que actúa ortogonalmente sobre un espacio
real de matrices simétricas `S`. Si `S` no contiene la representación trivial
de `G`, entonces `S` no contiene ninguna matriz semidefinida positiva no nula.

**Demostración.** Sea `Ω ∈ S` semidefinida positiva. Su promedio de Reynolds

```
R(Ω) = |G|⁻¹ Σ_{g∈G} g·Ω
```

es una combinación convexa de conjugadas ortogonales de `Ω`. Cada conjugada
`g·Ω = M(g) Ω M(g)ᵀ` es semidefinida positiva, luego `R(Ω)` también lo es.
Por construcción `R(Ω)` es `G`-invariante y pertenece a `S`. Si `S` no tiene
componente trivial, el subespacio de vectores invariantes de `S` es cero, así
que `R(Ω) = 0`. La traza es invariante bajo conjugación ortogonal:

```
tr Ω = tr(g·Ω) = tr R(Ω) = 0.
```

Una matriz semidefinida positiva de traza nula es la matriz cero, porque su
traza es la suma de sus valores propios no negativos. Por tanto `Ω = 0`. ∎

El certificado numérico es `⟨χ_S, 1⟩ = 0`. En el `16`-celdas vale `0` por la
tabla anterior; en el `24`-celdas, la identidad de caracteres y
`⟨χ_{Λ²}, 1⟩ = ⟨χ_{std⊗det}, 1⟩ = 0` dan el mismo resultado. Como control
positivo, en `v0.23.0` el `K6` tiene una autotensión uniforme invariante con
`Ω = 6I + 6P − 2J`, de inercia `(2,0,4)`: allí la representación sí contiene
la trivial y el teorema no se aplica.

### 29.5 Cierre (`H_UNI_107`)

El bloque `rigidez_4d_simetria_no_psd` es aditivo, determinista y exacto: no
usa `float` ni rutas absolutas. Las cuentas sobre los `600`-celdas y
`120`-celdas no se intentan; se declaran fuera de alcance para no afirmar nada
que no esté certificado.

### 29.6 El atlas estructural `A1`–`A7`

La tabla de `17` casos de `v0.23.0` admitía siete afirmaciones estructurales,
que este bloque convierte en teoremas exactos o en cálculos certificados. El
bloque `atlas_prestress_estructural` las numera así:

```
A1  K_{d+2} en d = 2,3,4: la única autotensión es g (suma cero) y
    Ω = g gᵀ = ‖g‖² P, proyector ortogonal de rango 1, Ω ⪰ 0.
A2  K₆ (octaedro): Ω = 4(I + P_antip) − 2 A_oct, Ω² = 12 Ω, tr Ω = 24,
    rango 2, inercia (2,0,4), Ω anula {1,x,y,z} y Ω/12 es proyector.
A3  K₃,₃ cónica: rango 3 = 6 − 2 − 1 (satura la cota afín), indefinida
    (2,1,3); el espacio de autotensiones es unidimensional y no PSD.
A4  Reetiquetar dentro de una bipartición escala Ω por una constante
    (aquí −2/3, signo incluido): el invariante es definida/indefinida.
A5  De las 10 biparticiones de los 6 puntos de la cónica, exactamente la
    alterna {0,2,4}|{1,3,5} produce prestress PSD.
A6  Escalera K₃,₃ en 3D: (s,dof) = (0,3), (1,4), (4,7) y dof − s = 3.
A7  Los cinco casos m = 3|V| − 7 tienen mecanismo interno de dimensión 1;
    su representante canónico (ker R ∩ T^⊥) mueve más de la mitad de los
    vértices. En K₄ − (0,1), anclar (2,3) deja dof_int = 0 y cualquier
    otro par deja dof_int = 1: bisagra alrededor de la arista opuesta.
```

Las leyes `H_UNI_108`–`H_UNI_112` certifican `A1`–`A7` recomputando cada
matriz desde las coordenadas; `H_UNI_113` cierra el bloque. Los recuentos
completos son `3` dimensiones de codimensión dos, `10` biparticiones, `5`
casos con una arista suprimida y `6` leyes.

### 29.7 Los tres cierres: `H1`, `H3` y `H4`

**`H1` (ley `H_UNI_108`, pieza `A1`).** Para `K_{d+2}` sobre `d+2` puntos
afínmente independientes, la dependencia afín `g` (con `Σ g_i = 0`) define la
autotensión `ω_{ij} = −g_i g_j`. Su matriz de tensiones es

```
Ω = g gᵀ = ‖g‖² P,      P = g gᵀ / ‖g‖²,      P² = P,      rango P = 1.
```

El certificado recorre `d = 2,3,4` con `‖g‖² = 4, 8, 14` y comprueba
`Ω = g gᵀ`, `Ω² = ‖g‖² Ω`, `P² = P`, `rango Ω = 1`, `Ω ⪰ 0`, equilibrio en
cada vértice y unicidad de la autotensión.

**`H3` (ley `H_UNI_109`, pieza `A7`).** En `K₄` menos la arista `(0,1)` el
mecanismo interno tiene dimensión `1`. Anclando cada uno de los seis pares de
vértices se obtiene: el par `(2,3)` —la arista opuesta a la suprimida— deja
`dof_int = 0`, y los otros cinco pares dejan `dof_int = 1`. Es una bisagra
alrededor de la arista opuesta, no un mecanismo distribuido.

**`H4` (ley `H_UNI_110`, pieza `A2`).** En el octaedro con `ω = 2` en las `12`
aristas y `ω = −4` en las `3` diagonales,

```
Ω = 4(I₆ + P_antip) − 2 A_oct,      Ω² = 12 Ω,      tr Ω = 24,
rango Ω = 2,      inercia (2,0,4),      Ω|span{1,x,y,z} = 0.
```

Sobre el complemento ortogonal de `span{1,x,y,z}` (dimensión `2`) actúa como
`12 I`, luego `Ω/12` es proyector de rango `2` y `Ω` es semidefinida positiva.

### 29.8 El mapa `B` y las hipótesis abiertas `H2`, `H5`

Todos los certificados anteriores se leen a través del mismo mapa. Sea

```
B : (R^d)^n → R^m,      u = (u_1,…,u_n) ↦ ((p_i − p_j)·(u_i − u_j))_{ij∈E}
```

la incidencia orientada ponderada por las coordenadas; su matriz es la matriz
de rigidez `R`. Entonces:

```
ker B = flexiones infinitesimales,      T ⊂ ker B (6 movimientos triviales),
Bᵀω = 0  ⇔  Ω p_k = 0  (k = 1,…,d),
```

de modo que autotensión, equilibrio y mecanismo son tres lecturas del mismo
mapa. El atlas fija el soporte canónico en `ker B ∩ T^⊥`, que es canónico
porque el producto escalar sobre velocidades y `T` no dependen de la base.

El mapa `B` deja dos preguntas que **no** se certifican en este bloque:

```
H2  ¿Es la cota de rango afín rango Ω ≤ n − (dim_aff + 1) exacta también
    para realizaciones simétricas no genéricas, y la saturación de la cota
    fuerza la existencia de un representante PSD tras promediar por el
    grupo de simetría?
H5  ¿Es el soporte canónico ker B ∩ T^⊥ un invariante completo de la clase
    de rigidez, es decir, dos realizaciones con el mismo soporte son
    equivalentes por una transformación que preserva la rigidez?
```

Ambas quedan abiertas: `H2` solo está comprobada caso a caso en la tabla de
`17` casos, y `H5` solo se calcula para los cinco casos con una arista
suprimida. No se usan como premisas de ningún teorema de este capítulo.

### 29.9 Cierre (`H_UNI_113`)

El bloque `atlas_prestress_estructural` es aditivo, determinista y exacto: no
usa `float`, red, reloj ni rutas absolutas, y su verificador autónomo
recomputa las seis leyes con sus propios medios. Cierra `H1`, `H3` y `H4` como
teoremas exactos y deja `H2` y `H5` explícitamente abiertas. La compatibilidad
con `v0.1.0`–`v0.23.0` se comprueba sección por sección contra el commit de
`v0.23.0` (`9199d46`); las claves nuevas se añaden sin modificar las previas.

## 30. Capas afín, escalar y gauge; teorema de rango 1; refutación de `H5` (`v0.25.0`)

El bloque `estratos_gauge_afin` cierra el programa de `§29`: separa lo que es
invariante afín de lo que solo es euclídeo, identifica la obstrucción escalar que
fuerza la indefinición, describe la acción del gauge de escala, demuestra el
teorema de rango uno y refuta la hipótesis `H5`. Todo se calcula con enteros,
`Fraction` y `Q(√5)`.

### 30.1 La capa afín: `R(Ap+b) = R(p) D_{Aᵀ}` (`H_UNI_114`)

Para `q_i = A p_i + b` con `A` invertible y `b` arbitrario, la matriz de rigidez
satisface

```
R(q) = R(p) · D_{Aᵀ},        D_{Aᵀ} = diag(Aᵀ, …, Aᵀ),
```

porque cada bloque de `R` transforma su arista por `Aᵀ` y la traslación solo
reordena las diferencias `p_j − p_i`. En consecuencia `ker R(q)ᵀ = ker R(p)ᵀ`:
el espacio de tensiones `S`, la matriz `Ω`, el rango, el número de autotensiones
`s` y los grados internos `dof` son **invariantes afines**. Los cinco casos del
atlas confirman la identidad y la conservación exacta:

| caso | `v` | `E` | rango | `s` |
|---|---|---|---|---|
| `K₅` | 5 | 10 | 9 | 1 |
| `K₆` | 6 | 15 | 12 | 3 |
| cónica | 6 | 9 | 8 | 1 |
| 16-celdas | 8 | 24 | 22 | 2 |
| 24-celdas | 24 | 96 | 86 | 10 |

Con `A = diag(2,1,1)` (determinante `3`) el rango y `s` no cambian en ningún
caso y `S` y `Ω` son idénticos: la geometría entra únicamente por `S(G,p)`.

Lo que **no** es afín es el soporte canónico `ker R ∩ T^⊥`. En el dodecaedro
reforzado sin arista (20 vértices, 53 aristas) el soporte canónico mueve 19
vértices y fija uno; bajo `diag(2,1,1)` mueve los 20. El rango (53) y la
dimensión interna (1) permanecen, pero el soporte cambia: es un dato euclídeo,
no afín. Es el primer aviso de que `H5` no puede formularse en términos del
soporte.

### 30.2 La obstrucción escalar: `τ(ω) = Σ ωₑ = tr Ω / 2` (`H_UNI_115`)

La traza de la matriz de tensiones es dos veces la suma de los pesos:

```
tr Ω(ω) = 2 τ(ω),        τ(ω) = Σ_{e ∈ E} ω_e.
```

Como `ω ↦ Ω` es inyectiva sobre `S`, si `τ` se anula en todo `S` entonces toda
autotensión no nula tiene traza `0` y matriz no nula: es **indefinida**, ni PSD
ni NSD, sin promediar por ningún grupo. Esto ocurre en las 16-celdas y en las
24-celdas (`τ = 0`, `Ω` indefinidas). En `K₅` (`τ = 4`, traza `8`) el prestress
es PSD con inercia `(1,0,4)`; en `K₆` uniforme (`τ = 12`, traza `24`) también,
con inercia `(2,0,4)`. La cónica tiene `τ = 3/5` y traza `6/5`, e inercia
`(2,1,3)`: es indefinida pese a `τ ≠ 0`. La anulación de `τ` es una condición
**suficiente** de indefinición, no necesaria.

### 30.3 El gauge de escala: `Ω² = (tr Ω / r) Ω` (`H_UNI_116`)

El grupo `R*` actúa por `ω ↦ cω` y `Ω ↦ cΩ`. Sobreviven el rango, el núcleo, la
inercia salvo el intercambio `p ↔ n` cuando `c < 0`, y la indefinición. La
identidad

```
Ω² = (tr Ω / r) Ω        (r = rango Ω)
```

caracteriza a las `Ω` con un solo autovalor no nulo: vale en `r = 1` y en el
`K₆` uniforme (cuyo `Ω` tiene rango 2 pero un único autovalor no nulo, `12`), y
falla en el elemento de rango 2 y en la cónica.

Sobre los **36 automorfismos** de `K₃,₃` restringidos a la cónica, el censo
exacto es:

- factores de proporcionalidad `{1: 8, −1/3: 8, −2/3: 8, 1/3: 4, 1/4: 4, 5/3: 4}`;
- `20` automorfismos dan `35` menores principales negativos e inercia `(2,1,3)`;
  `16` dan `17` e inercia `(1,2,3)`;
- los signos se reparten `1|35: 10`, `1|17: 8`, `−1|35: 10`, `−1|17: 8`.

El «número de menores negativos» **depende del representante** `ω` (del signo),
no es un invariante: lo invariante es la indefinición y el rango. El signo
tampoco determina el recuento.

### 30.4 El teorema de rango uno (`H_UNI_117`)

Hay autotensión con `rango Ω = 1` si y solo si

```
Ω = ± g gᵀ,        ω_{ij} = ∓ g_i g_j  sobre Z = supp(g),
```

donde `g` es una dependencia afín de los puntos (suma cero y `Σ g_i p_i = 0`) sin
ceros y cuyo soporte `Z` es un **clique** de `G`. Entonces la inercia es
`(1, 0, n−1)` o `(0, 1, n−1)` según el signo. En posición genérica se exige
`|Z| ≥ d + 2`.

En el octaedro el censo de rango uno **no es finito**. El escaneo de
dependencias de dimensión `1` halla `3` direcciones **aisladas**, sobre los tres
cuadrados coplanares con `|Z| = 4 = d+1`; generan `S` (dimensión `3`). Las `6`
tuplas de `5 = d+2` puntos no aportan ninguna porque su dependencia tiene un
coeficiente nulo. Pero el conjunto completo `{0..5}` tiene
`k = |Z| − dim_aff(Z) − 1 = 6 − 3 − 1 = 2` dependencias independientes, y
`g = (a, a, b, b, −a−b, −a−b)` recorre la imagen de Veronese de `P¹`: una
**familia infinita** de direcciones de rango uno, todas en `S`, de soporte
completo e inercia `(1, 0, 5)` para el testigo genérico. La cota `d+2` es
**genérica, no combinatoria**: los casos degenerados con `|Z| ≤ d+1` existen y
hay que tratarlos aparte, y con `k ≥ 2` la «dirección» deja de ser un punto y
pasa a ser una variedad positiva de dimensión `k − 1`.

### 30.5 Refutación de `H5` (`H_UNI_118`)

`H5`, en la forma «soporte canónico completo + mismos invariantes del atlas ⇒
equivalencia afín», es **falsa**. El octaedro sin arista (`octaedro_sin_arista`,
11 aristas, 6 vértices) y sus deformaciones `p₀ + (ε,0,0)` con
`ε ∈ {1/7, 1/3, 2/5}` comparten soporte completo `[0..5]`, rango `11`,
`s = 0` y `dof = 1`; ninguna es afínmente equivalente a `p₀` (el sistema
`18 × 12` es incompatible). El soporte completo es una condición **abierta no
vacía**: hay que clasificar los estratos, no la clase afín.

### 30.6 El índice progresivo y el cierre (`H_UNI_119`)

El bloque es aditivo y determinista. Publica `ESTADO_PROGRESIVO_PUENTE.json`,
que enumera las versiones `v0.1.0`–`v0.25.0` y las leyes `H_UNI_1`–`H_UNI_119`
(`4` fundacionales y `115` teoremas), con el reparto por versión, los conteos y
los invariantes clave. El índice se recomputa desde el recibo: el verificador
autónomo comprueba que cada bloque aporta exactamente sus leyes, que no hay
huecos ni duplicados y que el texto es JSON canónico; `--self-test` comprueba la
estructura y que el fichero en disco coincide byte a byte.

Cierre: `H_UNI_114`–`H_UNI_119` quedan como teoremas exactos; `H5` queda
refutada; el corpus se cierra en `1 788` pruebas, un `--self-test` ampliado y un
verificador autónomo que reconstruye todas las capas.

---

## 31. Dualidad de Gale y recuento de Veronese (`v0.26.0`)

El bloque `gale_veronese` cuenta las autotensiones por la identidad de
Gale–Veronese y la conecta con la rigidez de Maxwell–Calladine. Todo se calcula
sobre `Q` con enteros y `Fraction`: las coordenadas de `β_d`, de las 16-celdas y
de las 24-celdas son enteras, de modo que no hace falta `Q(√5)` salvo en la
conjetura diferida de las 600-celdas.

### 31.1 Fusión antipodal en `β_d` (`H_UNI_120`)

Sea `β_d` el ortoplex `{±e_1, …, ±e_d}` con `n = 2d` vértices y
`E = 2d(d−1)` aristas (todas menos los `d` pares antipodales). La dimensión afín
es `d`, luego el espacio de Gale `W` tiene dimensión

```
k = n − (d + 1) = d − 1.
```

Fijada una base de Gale, cada vector `g_i` asociado a `+e_a` coincide con el de
`−e_a`:

```
g_{2a} = g_{2a+1} = c_a,        Σ_a c_a = 0,
```

y los `d` vectores fusionados `h_a = c_a` generan `W` con la relación
`Σ_a h_a = 0` como única dependencia (`d − rango = 1`). Como cada par
`{+e_a, −e_a}` es una **no arista**, el soporte de cualquier `g ≠ 0` contiene el
par completo y nunca es un clique. Por `H_UNI_117`, `β_d` no tiene ninguna
dirección de rango uno en ninguna dimensión `d ≥ 2`. La fusión y la no-arista
son invariantes combinatorios; la base de Gale concreta es un dato de
representante.

### 31.2 La identidad de Gale–Veronese (`H_UNI_121`)

Para `n` puntos en `Q^d` con matriz de Gale `G` (`n × k`), toda matriz de
tensiones es

```
Ω = G M Gᵀ,        M ∈ Sym²(W),
```

y la condición de grafo `Ω_{ij} = 0` sobre las no aristas define una aplicación
lineal `Φ_Ē` sobre `Sym²(W)`. Por tanto

```
dim S = dim Sym²(W) − rango Φ_Ē
      = k(k+1)/2 − rango Φ_Ē
      = |E| − rango R.
```

En `β_d` el rango es `rango Φ_Ē = d` para `d ≥ 3`, `dim Sym²(W) = d(d−1)/2`, y
se obtiene la fórmula cerrada

```
s(β_d) = d(d−3)/2,        d ≥ 3.
```

Los valores exactos son:

| `d` | `n` | `E` | `k` | `dim Sym²` | `rango Φ` | `s` |
|---|---|---|---|---|---|---|
| 2 | 4 | 4 | 1 | 1 | 1 | 0 |
| 3 | 6 | 12 | 2 | 3 | 3 | 0 |
| 4 | 8 | 24 | 3 | 6 | 4 | 2 |
| 5 | 10 | 40 | 4 | 10 | 5 | 5 |
| 6 | 12 | 60 | 5 | 15 | 6 | 9 |
| 7 | 14 | 84 | 6 | 21 | 7 | 14 |
| 8 | 16 | 112 | 7 | 28 | 8 | 20 |

`d = 2` es la **excepción degenerada**: `k = 1`, `rango Φ = 1`, `s = 0`, mientras
que la fórmula genérica da `−1`. El caso se documenta y **no** se ajusta la cota,
conforme a la regla de oro.

### 31.3 El puente con la rigidez (`H_UNI_122`)

La identidad `s = dim Sym²(W) − rango Φ_Ē` coincide con el recuento de rigidez
`s = |E| − rango R` en todos los casos 4D y en `β_3`–`β_6`:

| caso | `v` | `E` | `rango R` | `s` | `dof` |
|---|---|---|---|---|---|
| `β_3` | 6 | 12 | 12 | 0 | 0 |
| `β_4` | 8 | 24 | 22 | 2 | 0 |
| `β_5` | 10 | 40 | 35 | 5 | 0 |
| `β_6` | 12 | 60 | 51 | 9 | 0 |
| 16-celdas | 8 | 24 | 22 | 2 | 0 |
| 24-celdas | 24 | 96 | 86 | 10 | 0 |

Las 16-celdas son `β_4` y reproducen su fila. En las 24-celdas, `k = 19`,
`dim Sym² = 190`, hay `180` no aristas, `rango Φ = 180` y por tanto `s = 10`,
igual a `96 − 86`. El `dof` es `0` en los seis casos: son marcos
isostáticos salvo las autotensiones contadas.

### 31.4 Invariancia de la base de Gale (`H_UNI_123`)

Si `U` es un cambio unipotente de `W` (`U = I + N`, `det U = 1`), entonces
`G ↦ GU` y `M ↦ U^{-1} M U^{-T}` dejan invariante el rango de `Φ_Ē` y, con él,
`s`. El certificado comprueba el cambio no trivial en `β_3`–`β_6` y en las
24-celdas: `rango Φ` y `s` idénticos antes y después. El recuento de Veronese es
pues intrínseco a la configuración, no a la base de Gale elegida.

### 31.5 Ausencia de direcciones de rango uno (`H_UNI_123`)

Por `H_UNI_117`, una tensión de rango uno exige una dependencia afín `g` sin
ceros cuyo soporte sea un clique. El clique máximo de `β_d` es `d` (a lo sumo un
vértice por par antipodal) y el de las 24-celdas es `3`; además todo clique de
tamaño `≤ d + 1` es afínmente independiente, de modo que no hay dependencia
afín sobre un clique. En consecuencia:

```
β_3, …, β_8 y las 24-celdas:  0 direcciones de rango uno.
```

El tamaño del clique es un invariante; el testigo concreto que lo realiza es un
dato de representante.

### 31.6 Cierre, índice y conjetura abierta (`H_UNI_124`)

El bloque es aditivo, determinista y exacto: no usa `float`, red, reloj ni rutas
absolutas. Publica el índice `ESTADO_PROGRESIVO_PUENTE.json` con las versiones
`v0.1.0`–`v0.27.0` y las leyes `H_UNI_1`–`H_UNI_134` (`4` fundacionales y `130`
teoremas), y el verificador autónomo lo reconstruye desde el recibo.

La **600-celdas** queda como conjetura abierta, no como ley. Con `n = 120`,
`E = 720`, clique máximo `4` y `dim Sym² = 6786`, la reducción módulo `11` da
`rango R ≡ 470`, luego `s ≡ 250 (mod 11)`; la evidencia modular **no** certifica
el rango sobre `Q(√5)` y por eso no se adopta.

Cierre: `H_UNI_120`–`H_UNI_124` quedan como teoremas exactos, el corpus se cierra
en `1 835` pruebas y la compuerta completa (`--self-test`, verificador autónomo,
mutación y suite) pasa con `RC 0`.

---

## 32. Capa afín, circuitos y dualidad de pares (`v0.27.0`)

El bloque `gale_afin_circuitos` profundiza la capa de Gale de `§31` en tres
frentes: la **unicidad afín** de la forma `X`, la **estructura de los circuitos**
del soporte y la **dualidad de pares** entre `Φ_Ē` (sobre `Sym²(k)`) y `R`
(sobre los desplazamientos). Todo se calcula con enteros y `Fraction`; sin
`float`.

### 32.1 Unicidad afín de la forma de Gale (`H_UNI_125`)

Sea `A` (`n × (d+1)`) de filas `a_i = (p_i, 1)`, `k = n − d − 1` y `G` (`n × k`)
una base de `ker Aᵀ`. Toda autotensión es `Ω = G X Gᵀ` con `X ∈ Sym(k)`. Como
`GᵀG` es invertible,

```
X = (GᵀG)⁻¹ Gᵀ Ω G (GᵀG)⁻¹,
```

así que `X` es única y `Ω ⪰ 0 ⇔ X ⪰ 0`, `rango Ω = rango X`,
`inercia(Ω) = inercia(X) + (n − k, 0, 0)`. El censo cierra `27` formas en el
octaedro (`R³`) y `729` en la rejilla (`R²`): en todas, censo, unicidad, PSD,
rango, inercia y anulación de coordenadas coinciden. La unicidad convierte
`Sym²(k)` en un modelo **exacto** del espacio de tensiones, no en una
parametrización con núcleo.

### 32.2 Rango uno y el recíproco falso (`H_UNI_126`)

`rango Ω = 1` implica `Ω = g gᵀ`, el soporte es un clique y
`|supp| ≥ dim_afín(supp) + 2`; el octaedro da `4` direcciones de rango uno, todas
clique y nulas fuera. Pero el recíproco falla: con seis puntos genéricos de `R³`
y `X = [[2,1],[1,1]] ≻ 0`, `Ω` es PSD de **rango 2** con los `15` pares no nulos.
La lección es aritmética: `Ω ⪰ 0` y `soporte completo` no fuerzan `rango 1`; hace
falta la descomposición explícita `X = c u uᵀ`.

No todas las `Ω` son de rango `1`: `H_UNI_99` da `rangos [3]` en la cónica,
`[1,2,1]` en `K₆` y `[1]` en `K₅`; `H_UNI_101` certifica `Ω² = 12Ω` de rango
`2` en `K₆`; `H_UNI_111` da rango `3` en la saturación de la cónica y en sus
`10` biparticiones; y el censo `G X Gᵀ` de `H_UNI_125` reparte `27` formas del
octaedro como `{0:1, 1:8, 2:18}` y `729` de la rejilla como
`{0:1, 1:26, 2:186, 3:516}`. El rango `1` es una familia certificada, no una
propiedad universal. La signatura de Sylvester `(1,0,n−1)` sólo es automática en
esa familia; los testigos de rango `2` tienen inercia `(2,0,n−2)` (por ejemplo
`K₆`: `(2,0,4)`) y los de rango `3` pueden ser indefinidos, `(2,1,n−3)` (la
cónica).

### 32.3 Circuitos y la cota del soporte (`H_UNI_127`)

La cota correcta es `|supp| = dim_afín(supp) + 2`, no `d + 2`: el soporte se mide
en su propia dimensión afín. En el octaedro los circuitos mínimos son los tres
cuadrados coplanares y el hexágono, con censo `{4: 3, 6: 1}`; no aparecen
soportes de tamaño `5`. Es la versión geométrica de la rigidez de Laman: la
dependencia afín de `dim_afín + 2` puntos es la unidad mínima.

### 32.4 Invariancia de base y caso afín (`H_UNI_128`)

El subgrupo de escalados diagonales de los vértices, `D = diag(α_i)`, actúa
como `Ω' = D Ω D`; no es una invariancia de `Ω` bajo todo el grupo proyectivo.
Una proyectividad general transporta además la base de Gale, `G' = D G M`, y la
forma `X' = M⁻¹ X M⁻ᵀ`. Sólo cuando la proyectividad es afín (`c = 0`) se tiene
`M = I` y `X' = X`: la forma `X` es invariante afín pero no proyectiva. Los
testigos fijan la distinción (`det = 8` afín, `det = 2` proyectivo).

### 32.5 El límite de Colin de Verdière (`H_UNI_129`)

La tentación de aproximar el patrón de ceros con `Ω − ε 11ᵀ` se refuta: la
perturbación destruye la PSD (inercia `(2,0,4) → (2,1,3)`) y, si el soporte no es
completo, introduce `−ε` fuera de las aristas. Deja de ser matriz de Colin de
Verdière: el soporte exacto es irreducible a una regularización escalar.

### 32.6 Cables, bisagra y el teorema de dimensión (`H_UNI_130`)

En `K₆/R³` hay `10` formas `X ≻ 0` y **ninguna** con los `15` pares negativos: no
existe tensión superestable de sólo cables. En `R²`, tres vectores con productos
dos a dos negativos ya dependen positivamente; no cabe un cuarto
(`vectores_maximos_r2 = 3`). La bisagra `K₆ − e` conserva `(rango, dof, s)` pero
separa `4` clases afines y `6` pares: la geometría cambia sin cambiar los
invariantes de rango.

### 32.7 Dualidad de pares y el diamante (`H_UNI_131`, `H_UNI_132`)

Para los `14` casos de dualidad y los `17` del banco de defecto se cumple

```
s = M − rango Φ_Ē,    dof_Φ = |Ē| − rango Φ_Ē,    s = E − rango R.
```

El `dof` de `Φ` es el del marco en su propio espacio afín: el ambiente difiere en
`C(n−r,2) − C(n−d,2)`, nulo sii `r = d`. Sobre los `22` casos del diamante
(`14 + 8` pegados) y con `0` fallos se tienen simultáneamente

```
s + rango Φ = M,      dof_Φ + rango Φ = |Ē|,
dof_R + rango R = N,  s + rango R = E,
rango R − rango Φ = E − M.
```

El **defecto** `δ = C(n−r,2) − C(n−d,2) = dof_R − dof_Φ` cierra el sistema:
`dof_Φ + rango R = N − δ` y `M + N = C(n,2) + δ`, que colapsa a
`M + N = E + |Ē| = C(n,2)` exactamente cuando `r = d`. El espejo ingenuo
«policoro dual» queda refutado (`s(16-celdas) = 2` frente a
`dof(8-celdas) = 22`; `s(24-celdas) = 10` frente a `dof(24-celdas) = 0`): la
dualidad correcta es la de **pares** `Φ`/`R`.

**Convención de atribución.** La representación de un politopo de `n` vértices
como proyección lineal de `Δ^{n−1}` se cita como la proyección estándar de
símplex (Grünbaum, *Convex Polytopes*; Weyl–Minkowski), no como el Upper Bound
Theorem de McMullen (1970), que acota el número de caras de politopos
simpliciales. El `g`-vector de McMullen de §17.2 es otra noción.

### 32.8 Invariancia proyectiva, su trampa y el pegado (`H_UNI_133`, `H_UNI_134`)

Toda proyectividad invertible conserva `(s, dof, rango Φ, rango R)`; las `4`
configuraciones con sus `3` transformadas (`12` casos) lo confirman. Con matriz
**singular** el enunciado es **falso**: `K₃,₃` colapsa sobre la recta `y = 1`
(`det = 0`), `s` pasa de `1` a `4` y `rango Φ` a `6`. La dualidad de pares exige
invertibilidad y el bloque publica el contraejemplo.

Al pegar dos marcos a lo largo de un `k`-símplex, en `9` pares (`8` por vértice
y `1` por arista),

```
s(A ∨ B) = s(A) + s(B),    dof_R(A ∨ B) = dof_R(A) + dof_R(B) + C(d−k,2).
```

El vértice es `k = 0` (`3` rotaciones relativas) y la arista `k = 1` (`1`). Es
la lectura *body-hinge*: `k = 1` es una bisagra, `k = 2` una cara rígida y
`k = 0` una rótula esférica. La suma de tensiones es inyectiva; con `dof_Φ` hay
que sumar el defecto de `H_UNI_131` cuando alguna parte es plana.

Cierre: `H_UNI_125`–`H_UNI_134` quedan como teoremas exactos y el índice sube a
`134` leyes, `27` versiones y `130` teoremas.
El corpus se cierra en `1 949` pruebas, un `--self-test` ampliado y un
verificador autónomo que reconstruye todas las capas.

---

## 33. Cierre de las 600-celdas, cota universal y cables (`v0.28.0`)

El bloque `v0.27.0` dejó la conjetura `s = 250` de las 600-celdas apoyada en un
solo primo y un censo de cables en `K₆/R³`. `v0.28.0` la cierra con tres leyes y
un banco común de configuraciones. Todo se calcula con `int`, `Fraction` y
`Q(√5)`; el bloque construido no contiene `float`, red, reloj ni rutas
absolutas.

### 33.1 Cota universal del rango (`H_UNI_135`)

Sea `X = (p₁, …, pₙ)` un marco en `R^d`, `E` su conjunto de aristas y
`R : R^{dn} → R^{E}` la matriz de rigidez
`(R v)_{ij} = (pᵢ − pⱼ) · (vᵢ − vⱼ)`. Los **movimientos triviales** son los
campos afines `vᵢ = t + A pᵢ` con `A` antisimétrica: `d` traslaciones y `C(d,2)`
giros de `so(d)`, en total `C(d+1,2)`.

**Proposición.** Si `aff(X) = R^d`, los `C(d+1,2)` campos son linealmente
independientes y viven en `ker R`; por tanto

```
rango R ≤ d n − C(d+1, 2).
```

*Demostración.* Para un campo afín, `vᵢ − vⱼ = A(pᵢ − pⱼ)` y
`(pᵢ − pⱼ) · A(pᵢ − pⱼ) = 0` porque `A` es antisimétrica; luego todo campo
afín está en `ker R`, sea cual sea el grafo. Si una combinación lineal de los
campos se anula en todos los puntos, el campo afín `p ↦ t + A p` se anula en `n`
puntos que generan `R^d` afínmente, luego es idénticamente nulo: `t = 0` y
`A = 0`. `∎`

El banco determinista reúne `10` configuraciones: las `9` racionales y las
600-celdas. La igualdad se alcanza en
`K₄/R²` (`5`), `K₅/R²` (`7`), `K₆/R³` (`12`), el octaedro `R³` (`12`), el
ortoplex `β₄` (`22`), el 24-celdas `R⁴` (`86`) y las 600-celdas (`470`). El cubo
`R⁴` con aristas por distancia `2` tiene `n = 16`, `E = 32`, `rango R = 32` y
cota `54`: la holgura de Maxwell `22` se publica como dato, sin retocar la cota.

**Casos degenerados.** Si `r = dim aff(X) < d`, el número de movimientos
independientes baja. Con `V` la dirección afín de dimensión `r`, los giros que
anulan `V` son `so(d/V)` y las traslaciones quedan determinadas por el giro en
un punto base; por tanto

```
rango(movimientos) = C(d+1, 2) − C(d−r, 2).
```

En `colineal_r3` (`r = 1`, `n = 4`, `E = 3`) resultan `5` movimientos y cota
`12 − 5 = 7`; en `coplanar_r3` (`r = 2`, `n = 5`, `E = 10`) resultan `6` y cota
`15 − 6 = 9`. La cota de Maxwell `dn − C(d+1,2)` (que usa `6` movimientos) no se
aplica cuando `r < d`; se usa el valor real `dn − rango(movimientos)` y la
diferencia con Maxwell se registra como holgura. Ningún caso degenerado produce
contraejemplo (`0`).

### 33.2 Cierre de las 600-celdas (`H_UNI_136`)

Las 600-celdas se construyen sobre `Q(√5)` con `φ = (1 + √5)/2`:

- `8` vértices `±e₁, …, ±e₄`;
- `16` vértices `(±½, ±½, ±½, ±½)`;
- `96` vértices obtenidos de `(φ/2, ½, 1/(2φ), 0)` por permutaciones pares y
  cambios de signo en las tres primeras coordenadas.

Las aristas son los pares a **distancia mínima**. Resultan `120` vértices, `720`
aristas, grafo `12`-regular, `60` pares antipodales, sin puntos fijos de
`σ(v) = −v`, con `σ` una involución que preserva el conjunto de aristas. El rango
homogéneo de los vértices es `5` (dimensión afín `4`), de donde
`dim W = 120 − 5 = 115`.

`R` es una matriz `720 × 480` sobre `Q(√5)`. Los `10` campos triviales son
independientes (rango de la matriz de movimientos `10`) y viven en `ker R`,
luego `rango R ≤ 480 − 10 = 470`. Para la cota inferior se reduce `R` módulo
cada primo `p ∈ {11, 19, 29, 31, 41, 59, 61}` eligiendo `r` con `r² ≡ 5 (mod p)`
y enviando `a + b√5 ↦ a + b r`; los denominadores son invertibles módulo `p`.
La eliminación de Gauss exacta sobre `F_p` da rango `470` en los siete primos,
y como el rango modular nunca supera al racional, `rango R = 470` sobre
`Q(√5)`.

Por el puente `H_UNI_122`, `s = |E| − rango R = 720 − 470 = 250`. El plegado
antipodal (`120` vértices → `60` representantes, rango `5`) da
`dim W₊ = 60 − 5 = 55`. La conjetura `s = 250` registrada en `H_UNI_124` queda
resuelta: ya no es evidencia modular de un primo, sino una igualdad exacta entre
cota superior y cota inferior.

### 33.3 Teorema universal de cables (`H_UNI_137`)

Una **autotensión** es `Ω ∈ R^{E}` con `Rᵀ Ω = 0`. Decimos que es de **solo
cables** si `Ω_e < 0` en todas las aristas (compresión pura, sin barras).

**Teorema.** Para todo marco `X` en `R^d` y todo grafo con al menos una arista,
no existe autotensión no nula de solo cables.

*Demostración.* Por la alternativa de Gordan, o bien existe `Ω > 0` con
`Rᵀ Ω = 0`, o bien existe `y` con `R y ≥ 0` y `R y ≠ 0`. Construimos el segundo:
sea `ℓ = (1, M, M², …, M^{d−1})` con `M` entero mayor que el doble de la cota
`max_{i,t} |pᵢ[t]|`, y sea `i` el vértice que maximiza `ℓ · pᵢ` (único, porque
el orden lexicográfico de coordenadas no tiene empates). Con `y = eᵢ ⊗ ℓ`,

```
(R y)_{ij} = (pᵢ − pⱼ) · ℓ = ℓ·pᵢ − ℓ·pⱼ > 0   si j es vecino de i,
(R y)_{ab} = 0                                  si ni a ni b es i.
```

Así `R y ≥ 0` y `R y ≠ 0`. Si existiera `Ω` con `Rᵀ Ω = 0` y `Ω_e < 0` en todas
las aristas, entonces `Ω · (R y) = (Rᵀ Ω) · y = 0`; pero cada sumando
`Ω_e (R y)_e ≤ 0` y al menos uno es estrictamente negativo, contradicción. `∎`

La cota de unicidad del máximo es exacta: como
`|a + b√5| ≤ |a| + 3|b|` para `a, b ∈ Q`, la base entera `M` se elige a partir
de esa cota y el funcional separa estrictamente al vértice extremo de todos sus
vecinos. Se certifican `11` casos —los `9` del banco racional de la cota, el
`K₃,₃` plano de `H_UNI_133` (con `s = 1` y sin rigidez) y las 600-celdas— con
máximo único, `R y` no negativo y `R y` no nulo en cada uno; en las 600-celdas
el certificado usa `s = 250`.

**Símplex regular.** En `R^d`, los `d+1` vectores `vᵢ = eᵢ − (1/(d+1))·1`
cumplen `vᵢ · vⱼ = −1/(d+1)` para `i ≠ j`, `vᵢ · vᵢ = d/(d+1)`, suma nula y Gram
de rango `d`. Son `d+1` direcciones con productos dos a dos negativos. La cota
de Danzer–Grünbaum dice que no puede haber `d+2`; el bloque certifica el caso
`d = 2, 3, 4` con `3, 6, 10` pares respectivamente. En particular, un cable
adicional no puede ser negativo contra todos los anteriores en `R^d`.

### 33.4 Cierre del bloque (`H_UNI_137`)

El bloque `sesenta_celdas_y_cables` es aditivo: no toca ninguna ley anterior,
recomputa sus tres leyes desde cero, se autoverifica con el verificador
autónomo (que no importa la biblioteca) y publica `limites` con los invariantes
del banco: `10` casos de cota, `7` igualdades, `2` degenerados, `0`
contraejemplos, `120` vértices, `720` aristas, `470` de rango, `250` de `s`,
`115` y `55` de dimensiones de `W` y `W₊`, `7` primos, `11` casos de cables y
`3` símplex. El índice progresivo sube a `v0.28.0` y `H_UNI_1`–`H_UNI_137`
(`4` fundacionales y `133` teoremas).

---

## 34. El puente matroidal: esferas canónicas, dualidad y la doble banana (`v0.29.0`)

El corpus certifica desde `v0.4.0` que, cuando todas las coaliciones propias
cierran y solo falla la total, el complejo de consistencia es la frontera
del símplex. `v0.29.0` no añade una lente computacional más: identifica ese
objeto con una estructura **matroidal** y separa dos niveles que la intuición
suele confundir. El bloque es aditivo, recomputa sus cuatro leyes desde cero y
no contiene `float`, red, reloj ni rutas absolutas.

### 34.1 Los complejos canónicos son matroidales (`H_UNI_138`)

Sea `M = U_{r,n}` el matroide uniforme de rango `r` sobre `[n]`. Su complejo de
independencia es

```
Ind(U_{r,n}) = { S ⊆ [n] : |S| ≤ r },
```

es decir, el `(r−1)`-esqueleto de `Δ^{n−1}`. El complejo de consistencia de un
testigo que solo falla en la coalición total es `∂Δ^{n−1}`: todas las caras
propias, de tamaños `1 … n−1`. Por tanto

```
Ind(U_{n−1,n}) = ∂Δ^{n−1}   y   Ind(M^*) = {∅},
```

con un único no-cara minimal: el conjunto total `[n]`. Las caras son **todos**
los subconjuntos propios, no solo los de tamaño `≤ n−2`: la identificación
correcta es `U_{n−1,n}`, no `U_{n−2,n}`.

El complejo es una esfera de dimensión `n−2`, Cohen–Macaulay sobre todo cuerpo,
con `f`-vector

```
f = (n, 2C(n,2), …, n)   (sin el vértice vacío),
```
y `h`-vector `(1, …, 1)` de longitud `n`. El bloque certifica `n = 3 … 7`:

```
n=3: f [3,3]              h [1,1,1]
n=4: f [4,6,4]            h [1,1,1,1]
n=5: f [5,10,10,5]        h [1,1,1,1,1]
n=6: f [6,15,20,15,6]     h [1,…,1]
n=7: f [7,21,35,35,21,7]  h [1,…,1]
```

**Contraste documentado.** El esqueleto `Ind(U_{n−2,n})` excluye las
`(n−1)`-caras y **no** es una esfera: para `n = 4` es el `1`-esqueleto de
`Δ³` con `h`-vector `[1,2,3]`, homología no concentrada en grado medio y
Euler distinto. Sigue siendo matroidal (todo esqueleto de símplex lo es), pero
no es el complejo canónico del corpus. Los testigos del corpus
`ciclo_3_frustrado` (`n = 3`) e `hipergrafo_ternario` (`n = 4`) coinciden
cara a cara con `Ind(U_{n−1,n})`.

### 34.2 Desplazamiento de rango en la dualidad de Alexander (`H_UNI_139`)

Para `0 ≤ r ≤ n−1`,

```
Ind(U_{r,n})^v = Ind(U_{n−r−1,n}),
```

de modo que la dualidad de Alexander **desplaza el rango** y no conmuta con el
dual matroidal: `Ind(U_{r,n})^v ≠ Ind(U_{r,n}^*)` en general. El testigo mínimo
es `U_{2,3}`: su dual de Alexander es `{∅}` mientras que
`Ind(U_{2,3}^*) = Ind(U_{1,3})` son tres vértices aislados. La invariancia
exacta no vive en el complejo sino en el polinomio de Tutte:

```
T_{M^*}(x, y) = T_M(y, x)      y      T_{M ⊕ N} = T_M · T_N.
```

Se certifican los `25` desplazamientos de `n = 3 … 7` (`3+4+5+6+7`), la
refutación `U_{2,3}` y la dualidad multiplicativa en `6` casos de suma
directa.

### 34.3 `RP²` no es matroidal (`H_UNI_140`)

Un complejo de independencia de matroide es Cohen–Macaulay sobre **todo**
cuerpo: la homología reducida de `Ind(M)` solo puede vivir en grado `r−1`, y
sobre cualquier cuerpo. La triangulación minimal de `RP²` (`6` vértices, `15`
aristas, `10` triángulos) es Cohen–Macaulay sobre `Q` y sobre `F₃`, pero falla
sobre `F₂`:

```
b̃_*(RP²; F₂) = [0, 0, 1, 1, 0, 0, 0].
```

Luego **no existe matroide `M` con `Ind(M) = RP²`**. El certificado es
exactamente la sensibilidad al cuerpo: el mismo complejo pasa la prueba en dos
primos y la rompe en el tercero, de modo que ninguna elección de cuerpo de
coeficientes puede rescatar la matroidalidad.

### 34.4 La doble banana: la esparsidad `(3,6)` no es la rigidez (`H_UNI_141`)

La **doble banana** son dos copias de `K₅` menos una arista, pegadas por los dos
vértices de la arista ausente. Datos exactos:

```
n = 8,  |E| = 18 = 3n − 6,  grados [4,4,4,4,4,4,6,6],
esparsidad (3,6): 255 subconjuntos, exceso máximo 0, 0 fallos, tight = True,
rango R = 17,  s = 1,  dof = 7.
```

Es `(3,6)`-**tight** en todos sus subconjuntos —el recuento de Laman se cumple
sin una sola violación— y sin embargo `rango R = 17 < 18`. El núcleo de `R`
contiene la flexión que gira cada mitad alrededor de la recta que une los dos
vértices compartidos; es no trivial y da `s = 1`.

La consecuencia es estructural: el matroide de esparsidad `(3,6)` **no** es el
matroide de rigidez en `R³`. La igualdad `s = |E| − rango R` de `H_UNI_122`
sigue siendo universal, pero el rango no se lee del recuento combinatorio. Este
es el contraejemplo minimal que impide llamar "matroide de rigidez" al matroide
de esparsidad, y es el análogo en `d = 3` del papel que `K₃,₃` juega en `d = 2`.

### 34.5 Cierre del bloque (`H_UNI_138`–`H_UNI_141`)

El bloque `puente_matroidal` publica `limites` con `5` casos uniformes, `25`
desplazamientos, `6` casos de Tutte, la triangulación de `RP²` (`6`, `15`,
`10`), la doble banana (`8` vértices, `18` aristas, rango `17`, `s = 1`) y `4`
leyes. El índice progresivo sube a `v0.29.0` y `H_UNI_1`–`H_UNI_141` (`4`
fundacionales y `137` teoremas).

---

## 35. La representación icosiana: 600-celdas, autotensiones y `E₈` (`v0.30.0`)

`v0.29.0` cerró el puente matroidal. `v0.30.0` cambia de registro: no añade
una lente más sobre los mismos datos, sino que identifica tres objetos del
corpus —el grafo de las 600-celdas, el espacio de autotensiones y el sistema de
raíces de `E₈`— con una única estructura algebraica. La diferencia es
metodológica: una lista de nueve números no explica nada; la **identidad de
módulos** que los produce, sí.

### 35.1 Las 600-celdas como grafo de Cayley de `2I` (`H_UNI_142`)

Los icosianos unitarios son los cuaterniones de norma `1` con coordenadas en
`Q(√5)`. El bloque los toma del modelo de `H_UNI_136`, repartidos en tres
órbitas:

```
8  vértices   ±e_a
16 vértices   (±1/2, ±1/2, ±1/2, ±1/2)
96 vértices   (φ/2, 1/2, 1/(2φ), 0) por permutaciones pares y cambios de signo,
```

en total `120` elementos. El producto de cuaterniones es cerrado sobre ellos
(`faltan = 0`): `U = 2I`, el grupo binario icosaédrico, con centro `{±1}`,
cociente `A₅` y orden `120`. Sus clases de conjugación son

```
tamaños:  [1, 1, 20, 30, 12, 12, 20, 12, 12]
órdenes:  [1, 2,  3,  4,  5,  5,  6, 10, 10]
```

Los `12` elementos con parte real `φ/2` forman exactamente la clase de orden
`10` cerrada por inverso. Sea `S` esa clase: las `720` aristas de las
600-celdas son los pares `{g, gs}` con `g ∈ 2I`, `s ∈ S`. La comprobación es
doble: el grafo de Cayley coincide arista a arista con el grafo de distancia
mínima del modelo geométrico `(1, φ)` de `H_UNI_136`, y en toda arista

```
w · conj(v) = φ/2,
```

de modo que la geometría queda determinada por el producto de cuaterniones.

La multiplicación izquierda actúa **libremente** (los estabilizadores son
triviales): hay una órbita de vértices y `6` órbitas de aristas, todas de
tamaño `120`. Por el lema de Burnside, los caracteres de la acción son

```
χ_V(g) = |Fix_V(g)|,   χ_E(g) = |Fix_E(g)|,
χ_V = χ_reg,           χ_E = 6·χ_reg,
```

que es la lectura combinatoria de que la acción es libre y de que el grado es
`12`. Como control independiente, el automorfismo exterior de `2I ≅ SL(2,5)`
—inducido por `diag(1,2)` sobre `P¹(F₅)`— se certifica biyectivo, homomorfo y
de imagen completa (`120` elementos).

### 35.2 La tabla de caracteres y el módulo de autotensiones (`H_UNI_143`)

`2I` tiene `9` clases y por tanto `9` irreps complejas. La tabla es exacta:

```
irrep   1   2a  2b  3a  3b  4odd 4par  5   6
dim     1   2   2   3   3   4    4    5   6
```

con `Σ dim² = 120` y relaciones de ortogonalidad verificadas clase a clase en
`Q(√5)`. El punto delicado es identificar los caracteres que entran en la
cuenta de Maxwell–Calladine:

* `χ_4 = 2χ_{2a}`: la representación de rotaciones infinitesimales, de
  dimensión `4` reales, es dos veces la irrep `2a` (el recubrimiento
  `2I → SO(3)`).
* `χ_{Λ²}`: la segunda exterior de `χ_4` se descompone como
  `χ_{Λ²} = 3·1 + χ_{3a}`, con lo que la parte de rotaciones infinitesimales
  del espacio de configuraciones tiene dimensión `3 + 3 = 6`.
* `χ_K = χ_4 + χ_{Λ²}`: el carácter del complejo de cadenas infinitesimal
  (vértices y aristas).

La cuenta de Maxwell–Calladine `dim S = |E| − rank R` se escribe entonces como
carácter virtual:

```
χ_S = χ_E − χ_V·χ_4 + χ_K
    = 6χ_reg − χ_reg·(2χ_{2a}) + (2χ_{2a} + 3·1 + χ_{3a})
    = 2χ_reg + χ_K.
```

Al evaluar en la identidad (`χ_E(1) = 720`, `χ_V(1) = 120`, `χ_4(1) = 4`,
`χ_K(1) = 10`):

```
dim S = χ_S(1) = 720 − 120·4 + 10 = 250,
```

y el producto interno

```
⟨χ_S, χ_S⟩ = 534
```

descompone el espacio como módulo:

```
S = 2·R[2I] + 2·V_{2a} + 3·1 + V_{3a},
```

con multiplicidades, en el orden `1, 2a, 3a, 4odd, 5, 2b, 3b, 4par, 6`,

```
(5, 6, 7, 8, 10, 4, 6, 8, 12).
```

La antípoda `−1 ∈ 2I` actúa con traza `2` sobre `S` y parte el espacio en
`250 = 126 + 124` (parte par e impar). El carácter virtual de filas
`χ_filas = 4χ_reg − χ_K` tiene grado `470`, que **coincide** con el rango de
rigidez publicado en `H_UNI_136`: la identificación no solo es compatible, es
la razón estructural de esa cuenta.

Dos advertencias de método. Primero, el orden de las irreps es una etiqueta:
las multiplicidades se indexan por **nombre**, no por posición, y reordenar la
tabla no cambia ningún resultado. Segundo, `dim S`, `⟨χ_S,χ_S⟩`, la traza de la
antípoda y el grado `470` son **invariantes**; el reparto concreto `126 + 124`
y el signo de cada carácter son **datos del representante** elegido.

### 35.3 Las `240` raíces de `E₈` (`H_UNI_144`)

El modelo `(1, φ)` da coordenadas en `Q(√5)`. Para trabajar sobre enteros se
duplican:

```
d = 2(p, r) ∈ Z⁸,   U = 2I,
V = U ∪ φU,   |V| = 240.
```

Los `240` vectores son disjuntos, todos de norma `4`, y sus productos
escalares caen en `{0, ±2, ±4}`; el recuento exacto es

```
-4: 120,  -2: 6720,  0: 15120,  2: 6720,  4: 240.
```

El Gram `G` de una base es entero, simétrico, con diagonal `4` y entradas
pares; su determinante es `256`. La forma dividida `G/2` es entera, par,
unimodular (`det = 1`) y definida positiva. Por el **teorema de clasificación
de redes pares unimodulares**, existe una única red de este tipo en rango `8`:
`E₈`. Por tanto

```
L = ⟨V⟩ = E₈,   rango 8,   índice [Z⁸ : L] = 16,   rango módulo 2 = 4,
```

y los `240` vectores de norma `4` son **todas** las raíces de `E₈` (el número
de raíces de `E₈` es `240`). El bloque cita la clasificación; no la deriva, y
lo declara. La comprobación directa de que los `240` vectores están en la red
(`todos_en_red`) y el recuento de productos escalares son el certificado
computacional que acompaña a la cita.

### 35.4 Cierre del bloque (`H_UNI_142`–`H_UNI_144`)

El bloque `representacion_icosiana` publica `limites` con `9` clases, `12`
generadores, `720` aristas, `6` órbitas de aristas, `9` irreps,
`dim S = 250`, `⟨χ_S,χ_S⟩ = 534`, `240` raíces y rango `8`. El índice
progresivo sube a `v0.30.0` y `H_UNI_1`–`H_UNI_144` (`4` fundacionales y `140`
teoremas). El testigo de concordancia `v0.28.0` enlaza `dim S = 250` con
`s = 250` y el grado `470` con el rango de rigidez, de modo que el bloque no
introduce una cuenta paralela sino la explicación de la anterior.

---

## 36. La serie theta icosiana, las 600-celdas como politopo y `W(H₄)` (`v0.31.0`)

`v0.30.0` identificó los `120` vértices con `2I` y las `240` raíces con
`2I ∪ φ·2I`. `v0.31.0` no añade otra lente: **lee esa red**. El bloque
`icosianos_e8` pasa de la lista de raíces a la aritmética del reticulado y
cierra tres cuentas que hasta ahora estaban sólo enunciadas.

### 36.1 La función theta de `L` (`H_UNI_145`)

En coordenadas dobladas `d = 2(p, r)` las `240` raíces tienen `Σ d_k² = 4`,
generan una red `L` de rango `8`, índice `16` en `Z⁸` e invariantes de Smith
`(1,1,1,1,2,2,2,2)`. Todo producto interno en `L` es múltiplo de `4`: la
forma es **par** y `L ≅ 2E₈` en la métrica doblada (`det Gram = 256`, forma
primitiva `G/2` unimodular).

Como `2Z⁸ ⊆ L`, la clase de un entero módulo `L` depende **sólo de su
paridad**: hay `16` clases, una por vector de `{0,1}⁸`. Clasificando los
enteros de `Σ d_k² ≤ 16` por clase se obtiene el hecho central:

| nivel | clase cero | cada una de las otras `7` |
|---|---|---|
| `4` | `240` | `128` |
| `8` | `2 160` | `1 024` |
| `12` | `6 720` | `3 584` |
| `16` | `17 520` | `8 192` |

La clase cero reproduce exactamente la serie theta de `E₈`,
`θ_{E₈} = (240, 2160, 6720, 17520)`, y por tanto

```
r_8(4k) = θ_{E₈}(4k) + 7·b_k ,   k = 1,2,3,4 ,
```

con `r_8 = (1136, 9328, 31808, 74864)` y `b = (128, 1024, 3584, 8192)`. La
identidad se contrasta con la fórmula exacta
`r_8(n) = 16 Σ_{d|n} (-1)^{n+d} d³`. Los `240` vectores minimales de la
clase cero son, literalmente, las raíces.

**Lo que este enunciado no dice.** En la bola de radio `4` (niveles
`4, 8, 12, 16`) aparecen `8` de las `16` clases; las otras ocho no son
vacías, simplemente no alcanzan esos niveles. El bloque publica
`clases_por_nivel = (8,8,8,8)` y `puntos_bola = 306 049` como cotas
verificadas, no como una descripción global del cociente.

### 36.2 Las 600-celdas como politopo regular (`H_UNI_146`)

Las `720` aristas ya eran `Cay(2I,S)`. `v0.31.0` cierra la incidencia: los
`1 200` triángulos son los `3`-cliques y los `600` tetraedros los
`4`-cliques, y cada tetraedro es **regular** porque sus `6` productos
internos valen `φ/2`. La incidencia es la de una `3`-esfera triangulada:

```
f = (120, 720, 1200, 600),   χ = 120 - 720 + 1200 - 600 = 0,
20 celdas por vertice,  5 por arista,  2 por triangulo.
```

No es ya "un grafo con `720` aristas": es un `4`-politopo regular cuyas
celdas son tetraedros congruentes.

### 36.3 El grupo `W(H₄)` (`H_UNI_147`)

La acción izquierda-derecha de `2I × 2I` sobre los `120` vértices tiene
imagen de orden `7 200` y núcleo de orden `2`, el centro diagonal
`{(1,1), (−1,−1)}`. La reflexión `r(x) = −conj(x)`, de matriz
`diag(−1,1,1,1)`, preserva el conjunto de vértices, **normaliza** la imagen
y no pertenece a ella porque invierte la orientación. Por tanto

```
|W(H4)| = 2 · 7200 = 14400 = (1+1)(11+1)(19+1)(29+1),
```

con exponentes `1, 11, 19, 29`, y las `120` reflexiones `s_v(x) = x − 2⟨x,v⟩v`
en las raíces pertenecen al grupo: es el grupo de Coxeter `H₄`.

### 36.4 Cierre del bloque (`H_UNI_145`–`H_UNI_147`)

`limites` publica `16` clases, índice `16`, `240` raíces, `720` aristas,
`1 200` triángulos, `600` tetraedros, `5` celdas por arista,
`|W(H4)| = 14 400` y `306 049` puntos en la bola de radio `4`. El índice
progresivo sube a `v0.31.0` y `H_UNI_1`–`H_UNI_147` (`4` fundacionales y
`143` teoremas). El testigo de concordancia `v0.30.0` enlaza las `240`
raíces con `H_UNI_144` y la serie de la clase cero con la identificación
`θ_L = θ_{E₈}`.

---

## 37. Determinismo y verificabilidad



El recibo se serializa con JSON canónico (claves ordenadas, sin espacios, ASCII),
se sella con SHA-256 sobre el cuerpo sin el campo `sha256`, y se verifica en dos
niveles:

1. **Estructura:** esquema, versión, presencia de las tres instancias y de las seis
   lentes, coherencia de banderas y de las 15 afirmaciones.
2. **Recomputo:** se reconstruye el recibo desde cero y se compara el SHA-256. Una
   mutación resellada cambia el recomputo; una mutación sin resellar rompe el
   sello.

El verificador `verificar_unificacion_autonomo.py` implementa el mismo contrato sin
importar la biblioteca, de modo que el recibo es verificable por un tercero con
solo la biblioteca estándar.

---

## 38. Resumen de magnitudes exactas

```
C_3:  det A = 2,  SNF (1,1,2),  torsión Z/2,  Δ = 1,
      racional (1/2,1/2,1/2),  booleano imposible,
      Shapley (1/3,1/3,1/3),  ε* = 1/3,  brecha 2,  Stokes 1.

C_4:  rango 3,  SNF (1,1,1,0),  Δ = 0,
      booleanos 0101/1010,
      Shapley (3/4,1/12,1/12,1/12),  ε* = 0,  brecha 0,  Stokes 0.

P_3:  rango 2,  SNF (1,1),  H^1 = 0,  Δ = 0,
      Shapley (1/6,1/6,2/3),  ε* = 0,  brecha 0,  Stokes 0.

K(C_3):   f = [3,3,0],   Betti [1,1,0],   K ≅ S¹,   P = 1 − t³,
          dof (alg, top) = (0,1),   Δ = 2 − 1 = 1.

K(C_4):   f = [4,6,4,1], Betti [1,0,0,0], contráctil, P ≡ 1,
          dof (alg, top) = (1,0),   Δ = 0.

K(P_3):   f = [3,3,1],   Betti [1,0,0],   contráctil, P ≡ 1,
          dof (alg, top) = (1,0),   Δ = 0.

K(tern):  f = [4,6,4,0], Betti [1,0,1,0], K ≅ S²,   P = 1 − t⁴,
          dof (alg, top) = (0,1),   Δ = 3 − 1 = 2.

Persistencia (barras finitas / esenciales por grado, nacimiento de la obstrucción):
C_3:   finitas [2,0,0],   esenciales [1,1,0],   obs (grado 1, aridad 2), orden 3.
C_4:   finitas [3,3,1,0], esenciales [1,0,0,0], sin obstrucción, orden 0.
P_3:   finitas [2,1,0],   esenciales [1,0,0],   sin obstrucción, orden 0.
tern:  finitas [3,3,0,0], esenciales [1,0,1,0], obs (grado 2, aridad 3), orden 4.
S³:    finitas [5,10,8,0,0,0], esenciales [1,0,0,1,0,0], obs (grado 3, aridad 4),
       no uniforme: H_UNI_14/15 no aplican.

Dualidad de Alexander (β̃ indexado desde grado -1, χ̃ reducida):
C_3:   K* = {∅},  β̃(K) [0,0,1,0],      β̃(K*) [1,0,0,0],      χ̃(K) = -1, χ̃(K*) = -1.
C_4:   no propio (simplex completo), dual no definido.
P_3:   no propio (simplex completo), dual no definido.
tern:  K* = {∅},  β̃(K) [0,0,0,1,0],    β̃(K*) [1,0,0,0,0],    χ̃(K) = 1, χ̃(K*) = -1.
S³:    β̃(K) [0,0,0,0,1,0,0], β̃(K*) [0,1,0,0,0,0,0], χ̃(K) = -1, χ̃(K*) = 1.
       Reparar una de sus dos caras minimales no faciales: dof 1 -> 2.
Reparación uniforme: C_3 y tern: esencial (n-2, n-1, ∞) -> finita (n-2, n-1, n),
       dof 1 -> 0, coste 1.

Joins (f-vector, Betti reducidos, Euler reducida):
C_3*C_3:   f [6,15,18,9,0,0],      β̃ [0,0,0,0,1,0,0],      χ̃ = -1,
           minimales [7,56],        trayectoria dof [1,2,3].
C_3*C_4:   f [7,21,34,31,15,3,0],  β̃ 0,                    χ̃ = 0,
           minimales [7],           trayectoria dof [0,1].
C_3*tern:  f [7,21,34,30,12,0,0],  β̃ [0,0,0,0,0,1,0,0],    χ̃ = 1,
           minimales [7,120],       trayectoria dof [1,2,3].
tern*tern: f [8,28,56,68,48,16,0,0], β̃ [0,0,0,0,0,0,1,0,0], χ̃ = -1,
           minimales [15,240],      trayectoria dof [1,2,3].
C_4*C_4:   f [8,28,56,70,56,28,8,1], β̃ 0,                   χ̃ = 0, minimales [].
C_3^3:     f [9,36,81,108,81,27,0,0,0], β̃ [0,0,0,0,0,0,1,0,0,0], χ̃ = -1,
           minimales [7,56,448],    trayectoria dof [1,2,3,4].
Secuencial: C_3 y tern [1,0]; dos_triangulos [1,2,3]; C_3*C_4 [0,1].

Homologia entera, h-vector y dualidad entera (v0.7.0):
C_3:   beta~ [0,0,1,0],        T trivial, h [1,1,1],        simetria si.
C_4:   beta~ 0,                T trivial, h [1,0,0,0,0],    simetria no.
tern:  beta~ [0,0,0,1,0],      T trivial, h [1,1,1,1],      simetria si.
S^3:   beta~ [0,0,0,0,1,0,0],  T trivial, h [1,2,3,2,1],    simetria si.
C_3*C_3: beta~ [0,0,0,0,1,0,0], T trivial, h [1,2,3,2,1],   simetria si.
C_3*tern: beta~ [0,0,0,0,0,1,0,0], T trivial, h [1,2,3,3,2,1], simetria si.
C_3^3: beta~ [0,0,0,0,0,0,1,0,0,0], T trivial, h [1,3,6,7,6,3,1], simetria si.
RP^2:  beta~ 0,                T_1 [2],  h [1,3,6,0],       simetria no.
       suma (-1)^i h_i = 4 != chi~ = 0; dualidad entera autodual con
       beta~_i = beta~_{n-3-i} y T_i = T_{n-4-i}.
Reparacion RP^2: primer paso t = 2 (torsion_finita, mata Z/2 y crea beta~_2 = 1);
       nueve pasos siguientes frontera_nula; final beta~_2 = 10 (2-esqueleto de
       Delta^5), no contractil.

Cohomologia entera, reparacion y h-polinomio (v0.8.0):
C_3:   H^k [1,1,0],           T trivial, h [1,1,1].
C_4:   H^k [1,0,0,0],         T trivial, h [1,0,0,0,0].
tern:  H^k [1,0,1,0],         T trivial, h [1,1,1,1].
S^3:   H^k [1,0,0,1,0,0],     T trivial, h [1,2,3,2,1].
C_3*C_3: H^k [1,0,0,1,0,0],   T trivial, h [1,2,3,2,1].
C_3*tern: H^k [1,0,0,0,1,0,0], T trivial, h [1,2,3,3,2,1].
C_3^3: H^k [1,0,0,0,0,1,0,0,0], T trivial, h [1,3,6,7,6,3,1].
RP^2:  H^1 = 0,  H^2 = Z/2,   h [1,3,6,0].
       UCT: libre H_k en el mismo grado, torsion H_{k-1} un grado arriba;
       H_1 = Z/2 -> H^2 = Z/2 (mismo desplazamiento que la dualidad).
Reparacion-Alexander: en los siete complejos propios y sus 21 caras minimales,
       (K + M)* = K* - (N \ M); dualidad entera conservada.
h-polinomio: h_{K*L} = h_K h_L en los seis joins; unidad {vacio} -> h = 1;
       palindromo en esferas, roto en C_4, C_3*C_4, C_4*C_4 y RP^2.

Hochster, Morse diferencial y copa (v0.10.0), por cuerpo Q/F_2/F_3:
C_3:       Hochster (0,0,1),(1,3,1); pdim 1/1/1;   Morse d_1 [0];     cup 1/1/1.
esfera_2:  Hochster (0,0,1),(1,4,1); pdim 1/1/1;   Morse d_1 [], d_2 []; cup 1/1/1.
c3_join_c3: Hochster (0,0,1),(1,3,2),(2,6,1); pdim 2/2/2;
           Morse d_1 [], d_2 [], d_3 []; cup 1/1/1.
RP^2:      Hochster Q/F_3 hasta (3,5,6), F_2 anade (3,6,1),(4,6,1);
           pdim 3/4/3; Morse d_1 [[0]], d_2 [[2]], torsion Z/2; cup 0/2/0.
T^2:       Hochster (0,0,1),(1,3,21),(2,4,49),(3,5,42),(4,6,14),(4,7,1),(5,7,2);
           pdim 5/5/5; Morse d_1 [[0,0]], d_2 [[0],[0]]; cup 2/2/2.
           f [7,21,14], dim 2, h [1,4,10,-1], NO-CM en Q/F_2/F_3.

Auslander-Buchsbaum, Terai, colapso y UCT (v0.11.0), por cuerpo Q/F_2/F_3:
C_3:       pdim 1/1/1; depth 2/2/2; delta_CM 0/0/0; reg(I_K*) 1/1/1;
           colapso 6->6; Morse 2, Betti 2; UCT [1,1,0] en los tres.
esfera_2:  pdim 1/1/1; depth 3/3/3; delta_CM 0/0/0; reg(I_K*) 1/1/1;
           colapso 14->14; Morse 2, Betti 2; UCT [1,0,1,0].
c3_join_c3: pdim 2/2/2; depth 4/4/4; delta_CM 0/0/0; reg(I_K*) 2/2/2;
           colapso 48->48; Morse 2, Betti 2; UCT [1,0,0,1,0,0].
RP^2:      pdim 3/4/3; depth 3/2/3; delta_CM 0/1/0; reg(I_K*) 3/4/3;
           colapso 31->31; Morse 3, Betti 1;
           UCT Q [1,0,0,0,0,0], F_2 [1,1,1,0,0,0], F_3 [1,0,0,0,0,0];
           salto pdim 1 solo en F_2 (T_1 = [2]).
T^2:       pdim 5/5/5; depth 2/2/2; delta_CM 1/1/1; reg(I_K*) 5/5/5;
           colapso 42->42; Morse 4, Betti 4; UCT [1,2,1,0,0,0,0].
Delta^3:   pdim 0/0/0; depth 4/4/4; delta_CM 0/0/0; no propio (sin dual);
           colapso 15->1 en 7 pasos; Morse 1, Betti 1; Euler 1.
           Terai y Eagon-Reiner se cumplen en los cinco testigos propios.

Independencia, nervio y evasividad (v0.17.0), I(1)=|Delta|, I(-1)=1-chi:
ciclo_3_frustrado: n 3, |Delta| 7, f [1,3,3], chi~ -1, m 1, |N| 1,
           D 3, chi_f 3, evasiva_por_euler.
esfera_2 e hipergrafo_ternario: n 4, |Delta| 15, f [1,4,6,4], chi~ 1,
           m 1, |N| 1, D 4, chi_f 4, evasiva_por_euler.
c3_join_c3 y dos_triangulos: n 6, |Delta| 49, f [1,6,15,18,9], chi~ -1,
           m 2, |N| 3, beta~_Q [1,0,0,0], D 6, chi_f 6, evasiva_por_euler.
RP^2:      n 6, |Delta| 32, f [1,6,15,10], chi~ 0, m 10, |N| 152,
           beta~_F2 [0,1,1,0] y beta~_Q [0,0,0,0], D 6, chi_f 6,
           sin caras libres, evasiva_sin_euler.
T^2 (toro_7): n 7, |Delta| 43, f [1,7,21,14], chi~ -1, m 21, |N| 27483,
           beta~_Q [0,0,1,2,0], D 7, chi_f 7, nervio por lema N ~ Delta*.
Controles no evasivos: agujereado_3 D 1, agujereado_4 D 1,
           triangulo_con_arista n 4, |Delta| 10, chi~ 0, D 3, colapsable.
Auditoria n <= 5: 7767 complejos propios, 0 fallos; n=5: 6114 evasivas,
           1465 no evasivas, 5724 con chi~ != 0.

Ortogonal, dual y curvatura (v0.18.0), beta = dim ker L_k, tr L_k:
ciclo_3_frustrado: f [1,3,3], beta [1,1], tr [6,6], sumF [9,0],
           Hochster (1,1,3) sobre Q/F2/F3.
esfera_2 e hipergrafo_ternario: f [1,4,6,4], beta [1,0,1], tr [12,24,12],
           sumF [16,24,0], Hochster (1,1,4).
c3_join_c3 y dos_triangulos: f [1,6,15,18,9], beta [1,0,0,1], tr [30,84,90,36],
           sumF [36,72,54,0], Hochster (1,2,9).
RP^2:      f [1,6,15,10], beta [1,0,0], tr [30,60,30], sumF [36,0,0],
           T_1 [2], lineal solo en Q y F_3, Morse [1,1,1].
T^2 (toro_7): f [1,7,21,14], beta [1,2,1], tr [42,84,42], sumF [49,-42,0],
           no-CM en Q/F2/F3, Morse [1,2,1].
Defecto de regularidad: camino_4 1/3, camino_6 4/15, estrella_5 9/5,
           ciclos y completos 0; K33 y Petersen F = -2 constante.
Auditoria n <= 4: 188 complejos propios, 0 fallos (4+18+166).

Moore-Penrose, polinomio-K y Morse reducido (v0.19.0), beta = tr P_harm:
ciclo_3_frustrado: f [1,3,3], beta [1,1], tr L+ [2/3,2/3],
           K [1,-3,3,-1], Morse [1,1,0].
esfera_2 e hipergrafo_ternario: f [1,4,6,4], beta [1,0,1],
           tr L+ [3/4,3/2,3/4], K [1,-4,6,-4,1], Morse [1,0,1,0].
c3_join_c3 y dos_triangulos: f [1,6,15,18,9], beta [1,0,0,1],
           tr L+ [5/6,17/6,4,2], K [1,0,-9,18,-15,6,-1],
           Morse [1,0,0,1,0,0].
RP^2:      f [1,6,15,10], beta [1,0,0], tr L+ [5/6,20/3,35/6],
           K [1,0,0,-10,15,-6] en Q/F2/F3; F2 anade (3,6,1),(4,6,1) que
           se cancelan; d_2^M = (2), T_1 [2], P_harm,1 = 0.
T^2 (toro_7): f [1,7,21,14], beta [1,2,1], tr L+ [6/7,37/6,223/42],
           K [1,0,0,0,-14,21,-7,-1], Morse [1,2,1,0,0,0,0],
           d_1^M = d_2^M = 0.
Controles: agujereado_3 K [1,-1] Morse [1,0,0];
           agujereado_4 K [1,-1] Morse [1,0,0,0];
           triangulo_con_arista K [1,-1,-1,1] Morse [1,0,0,0].
Auditoria n <= 4: 188 complejos propios, 0 fallos (4+18+166);
           30 grados Moore-Penrose y 120 ciclos con energia minima.
```

Todas las cantidades son `int` o `Fraction`; ninguna es `float`.

```
2I y las 600-celdas (v0.30.0):
  clases [1,1,20,30,12,12,20,12,12],  ordenes [1,2,3,4,5,5,6,10,10],
  Cayley 720 aristas en 6 orbitas de 120,  w conj(v) = phi/2,
  chi_V = chi_reg,  chi_E = 6 chi_reg.

Autotensiones:
  chi_S = chi_E - chi_V chi_4 + chi_K = 2 chi_reg + chi_K,   chi_4 = 2 chi_2a,
  chi_L2 = 3*1 + chi_3a,  S = 2 R[2I] + 2 V_2a + 3*1 + V_3a,
  dim 250,  <chi_S,chi_S> = 534,  antipoda 250 = 126 + 124,  filas 470.

E8:
  240 raices U + phi U (U = 2I),  normas 4,
  productos {-4:120, -2:6720, 0:15120, 2:6720, 4:240},
  det Gram 256,  indice en Z^8 16,  G/2 par unimodular => E8.
```

```
Reticulado icosiano (v0.31.0):
  d = 2(p,r), 240 raices de norma 4,  SNF (1,1,1,1,2,2,2,2),
  indice 16 en Z^8,  16 clases,  clase = paridad,  2 Z^8 contenido en L,
  clase cero theta_E8 (240,2160,6720,17520),
  otras siete         (128,1024,3584,8192),
  r_8(4k) = theta_E8(4k) + 7 b_k,  (1136,9328,31808,74864),
  bola de radio 4: 306049 puntos.

600-celdas como politopo:
  f (120,720,1200,600),  chi 0,  tetraedros regulares (6 productos = phi/2),
  20 celdas por vertice,  5 por arista,  2 por triangulo.

W(H4):
  |2I x 2I| / nucleo 2 = 7200,  r(x) = -conj(x) fuera y normaliza,
  |W(H4)| = 14400 = 2*12*20*30,  exponentes 1,11,19,29.
```
