# Puente Unificado de Obstrucciones de Frontera

**v0.3.0** — una misma obstrucción de frontera, vista por seis lentes exactas,
con sus correcciones de orden superior (copa, Massey y Möbius ternario) y su
geometría: el complejo de consistencia y la torre de la obstrucción.

Este repositorio es una *piedra de Rosetta ejecutable*: no afirma que seis teorías
"se parezcan", sino que **calcula** un único sistema acoplado canónico y demuestra,
con aritmética exacta y certificados reproducibles, que las seis lecturas son
proyecciones del mismo hecho algebraico.

- Solo biblioteca estándar de Python 3.9 (`fractions`, `hashlib`, `json`, `unittest`).
- Cero `float`, cero red, cero reloj, cero dependencias externas.
- Un recibo determinista `RECIBO_UNIFICADO_CORPUS.json` con sello SHA-256
  autorreferente y verificador autónomo independiente.
- 251 pruebas, `--self-test` con 115 comprobaciones, verificador autónomo con 109.

---

## 1. El sistema canónico

La familia es un ciclo `C_k` con restricciones de paridad sobre `F_2`:

```
x_i + x_{i+1} + s_i = 1        (i mod k)
```

donde `s_i` es la holonomía de la arista `i`. Se estudian tres instancias:

| Instancia | Grafo | Holonomía | Lectura |
|---|---|---|---|
| `ciclo_3_frustrado` | `C_3` impar | `1` (Z/2) | obstrucción |
| `ciclo_4_consistente` | `C_4` par | `0` | sin obstrucción |
| `arbol_abierto` | camino `P_3` | `0` | control negativo |

La matriz de paridad `A` (filas = aristas, columnas = vértices) tiene dos unos por
fila. Para `C_3`, `det A = 2`; para `C_4`, `rango A = 3` con núcleo `(1,-1,1,-1)`;
para el árbol, `rango A = 2` y `H^1 = 0`.

El punto central: **la obstrucción no está en que falte una solución local** —todas
las aristas son localmente consistentes— sino en que la clase global de holonomía
`[b]` es no nula. Es una obstrucción **primaria** (clase de `H^1`), no secundaria.

---

## 2. Las seis lentes

### Lente 1 — Cohomología y Stokes
Complejo simplicial del grafo. Para `C_3`, `H^1 = Z/2`: la clase de holonomía es no
nula, el emparejamiento de Stokes mód 2 vale `1` y la 2-celda no rellena. Para `C_4`
y el árbol, la clase es nula y el emparejamiento vale `0`.

> En un grafo `H^2 = 0`, de modo que la copa y el producto de Massey se anulan
> idénticamente. Eso **prueba** que la obstrucción es primaria: no hay corrección
> secundaria que la cancele. El motor de Massey se valida aparte en el nilmanifold
> de Heisenberg, donde `dim H = [1,2,2,1]` y `⟨α,α,β⟩ = [αγ] ≠ 0`.

### Lente 2 — Frontera entera
La obstrucción entera es el orden de torsión de `coker(A)`, comparado con el rango
racional. Para `C_3`, la forma normal de Smith es `(1,1,2)`: `L_Z = 2`, `L_Q = 1`,
`Δ = L_Z − L_Q = 1`. No existe solución entera/booleana, pero sí racional
`(1/2,1/2,1/2)`. Para `C_4` y el árbol, `Δ = 0`.

Certificado de paridad: `y = (1,1,1)` cumple `yA ≡ 0 (mod 2)` y `y·b ≡ 1 (mod 2)`,
luego `b` no está en la imagen entera. El múltiplo mínimo de `b` es `2`.

### Lente 3 — Álgebra sobre `F_p` (Nullstellensatz)
El sistema booleano `x_i ∈ {0,1}` con `x_i + x_{i+1} = 1` es insatisfacible para
`C_3`. Se construye un **certificado explícito de Nullstellensatz**: polinomios
`g_i` y coeficientes tales que

```
1 = Σ g_i · (x_i + x_{i+1} − 1) + Σ h_j · (x_j^2 − x_j)
```

La identidad se verifica exactamente en `F_101` y en `F_p` con
`p = 21888242871839275222246405745257275088548364400416034343698204186575808495617`
(curva BN254). Para `C_4` y el árbol hay testigo booleano explícito (`0101`, `1010`).

La relajación lineal de `C_3` tiene solución única `(1/2,1/2,1/2)`: el punto
fraccionario es la sombra exacta de la obstrucción discreta.

### Lente 4 — Juegos cooperativos
Juego de capacidad inducido por los pesos de las aristas:

| Instancia | `(pesos; cuota)` | Shapley | Banzhaf normalizado |
|---|---|---|---|
| `C_3` | `(2,2,1;3)` | `(1/3,1/3,1/3)` | `(1/2,1/2,1/2)` |
| `C_4` | `(3,1,1,1;4)` | `(3/4,1/12,1/12,1/12)` | `(7/8,1/8,1/8,1/8)` |
| árbol | `(1,1,2;3)` | `(1/6,1/6,2/3)` | `(1/4,1/4,3/4)` |

Para `C_3` el núcleo es vacío y el **least core** tiene `ε* = 1/3`, con asignación
`(1/3,1/3,1/3)`. Para `C_4` y el árbol, `ε* = 0`. El nucleolo se calcula
minimizando lexicográficamente el exceso máximo `e(S) = v(S) − x(S)`, y el
certificado KKT (multiplicadores `λ`, `μ`) verifica estacionariedad y
complementariedad de forma exacta.

La proyección de Shapley sobre el least core mide la distancia²: `0` para `C_3`,
`1/12` para `C_4`, `1/6` para el árbol.

### Lente 5 — Bellman / control
DP exacta sobre el ciclo con ventana de planificación `W`. Para `C_3`, el óptimo
`V* = 2`, el rodante `V_rolling = 0`, y la brecha `Σδ_t = 2` con residuales
`δ = (2,0,0)`. La brecha se cierra exactamente en `W = 2`. Para `C_4` y el árbol,
la brecha es `0`.

Convención: `δ_t = V*_t(I_{t−1}) − r_t − V*_{t+1}(I_t) ≥ 0`, y los residuales
telescopan la brecha.

### Lente 6 — Stokes discreto
El emparejamiento `∫_ciclo b mod 2` es `1` para `C_3` y `0` para `C_4`/árbol. Es la
misma clase que la lente 1, leída como integración sobre la frontera.

---

## 3. Obstrucciones de orden superior (`v0.2.0`)

`v0.1.0` demuestra que la obstrucción primaria vive en `H^1`. `v0.2.0` no cambia
la familia canónica: añade, en un bloque `orden_superior` del recibo, tres testigos
donde **los pares son consistentes pero falla la corrección secundaria**.

| Testigo | Objeto | Lo que prueba |
|---|---|---|
| `rp2` | complejo `RP^2` (6 vértices, 15 aristas, 10 caras) | acíclico sobre `Q` (`[1,0,0]`) pero `[1,1,1]` sobre `F_2`; `α ∪ α ≠ 0` |
| `borromeo` | álgebra exterior en 6 generadores de grado 1 | los tres pares se separan y aun así el producto de Massey de grado 2 es no nulo |
| `ternario` | hipergrafo `J − I` con aristas de tamaño 3 | todos los subconjuntos propios cierran, pero no hay solución entera; torsión `Z/3` |

Para `RP^2` el diferencial se verifica con `d² = 0`; el residuo mód 2 de `α ∪ α`
es una única cara, `copa_residuo_mod2 = (0,…,0,1)`, y el núcleo entero es trivial:
la clase existe solo en característica 2. Para Borromeo, `d(u)=a∧b`, `d(v)=b∧c`,
`d(w)=−a∧c`, con `dim H = [1,3,8,12,8,3,1]` y producto de Massey de grado 2 no nulo.
Para el hipergrafo ternario, la forma normal de Smith de la matriz de frontera
`J − I` es `(1,1,1,3)`: `L_Z = 3`, `L_Q = 1`, `Δ = 2`, sin solución entera pero
con relajación racional única `(1/3,1/3,1/3,1/3)`.

El **juego de consistencia** `v(S)=0` si y solo si `S = N` es consistente detecta
el orden de la obstrucción: `C_3` tiene dividendo de Harsanyi en grado 3, `C_4` y
el árbol son constantes (grado 0), y el testigo ternario tiene grado 4. Los grados
intermedios se anulan siempre. Esto es `H_UNI_6`.

---

## 4. El complejo de consistencia (`v0.3.0`)

`v0.3.0` no añade testigos: **reinterpreta** la familia canónica. Para cada
subconjunto `S ⊆ N`, el subsistema inducido por `S` es consistente o no; como la
consistencia es hereditaria hacia abajo, las coaliciones consistentes forman un
complejo simplicial `K` sobre `N`, el **complejo de consistencia**. Sin cambiar
ningún dato de `v0.1.0` ni de `v0.2.0`, el recibo gana un bloque aditivo
`torre_obstruccion`.

| Testigo | `K` | `f`-vector | Betti sobre `Q` | Forma |
|---|---|---|---|---|
| `ciclo_3_frustrado` | `∂Δ²` | `[3,3,0]` | `[1,1,0]` | esfera `S¹` |
| `ciclo_4_consistente` | `Δ³` completo | `[4,6,4,1]` | `[1,0,0,0]` | contráctil |
| `arbol_abierto` | `Δ²` completo | `[3,3,1]` | `[1,0,0]` | contráctil |
| `hipergrafo_ternario` | `∂Δ³` | `[4,6,4,0]` | `[1,0,1,0]` | esfera `S²` |

Cuando todas las coaliciones propias cierran y solo falla `N`, `K` es la frontera
del simplex, `K = ∂Δ^{n−1} ≅ S^{n−2}`. Su clase fundamental en grado `n−2` es la
**forma geométrica** de la obstrucción: `C_3` da `S¹` y el ternario da `S²`.

La transformada de Möbius / dividendos de Harsanyi tiene una lectura topológica
exacta, verificada para **todas** las coaliciones:

```
μ(S) = (−1)^{|S|} · (1 − χ(K[S]))
```

donde `K[S]` es el subcomplejo inducido. El **polinomio de obstrucción**
`P(t) = Σ_S μ(S) t^{|S|}` cumple `P(1) = v(N)`: vale `1` si el sistema global
cierra y `0` si no. Para los testigos donde solo falla el total, `P(t) = 1 − t^n`
y su grado es el orden de interacción (`3` para `C_3`, `4` para el ternario).

La **torre** acopla las tres capas y conserva el grado de libertad:

```
dof_algebraico + dof_topologico = 1
```

El grado de libertad colectivo se realiza o bien en el espacio de soluciones
racionales (`C_4`, árbol), o bien como clase topológica esencial del complejo
(`C_3`, ternario). Además `Δ = orden_torsión − 1`. La obstrucción es la sombra
topológica de un grado de libertad que no puede realizarse algebraicamente.

---

## 5. Hipótesis del puente

- **H_UNI_1 (misma familia):** las seis lentes se calculan sobre la misma matriz
  de incidencia y el mismo vector de holonomía.
- **H_UNI_2 (misma bandera):** para cada instancia, las seis lentes coinciden en
  "hay obstrucción" / "no hay obstrucción".
- **H_UNI_3 (misma magnitud):** cuando hay obstrucción, las magnitudes son
  coherentes: torsión `2`, `Δ = 1`, `ε* = 1/3`, brecha `2`, Stokes `1`.
- **H_UNI_4 (primaria, no secundaria):** en el grafo canónico, como `H^2 = 0`, la
  copa y el Massey se anulan; la obstrucción es una clase primaria de `H^1`, y el
  motor de Massey se valida en el nilmanifold de Heisenberg.
- **H_UNI_5 (nulidad unificada):** `[b] = 0 ⇔ Δ_Z = 0 ⇔ 1 ∉ I_{F_p} ⇔ ε* = 0`;
  las cuatro lecturas de "sin obstrucción" coinciden para los cuatro testigos.
- **H_UNI_6 (orden de interacción):** el orden de la obstrucción es el mayor grado
  con dividendo de Harsanyi no nulo; los grados intermedios son nulos.
- **H_UNI_7 (Bondareva–KKT primal–dual):** la identidad primal–dual, la holgura
  media igual al máximo, la complementariedad y la estacionariedad se cumplen, con
  holgura pitagórica exacta; `core = ∅ ⇔ ε* > 0`.
- **H_UNI_8 (Möbius–Euler):** `μ(S) = (−1)^{|S|}(1 − χ(K[S]))` para toda coalición;
  el orden es el mayor grado con dividendo no nulo.
- **H_UNI_9 (polinomio de obstrucción):** `P(1) = v(N)`; si solo falla el total,
  `P(t) = 1 − t^n` y su grado es el orden de interacción.
- **H_UNI_10 (forma esférica):** si solo falla `N`, `K = ∂Δ^{n−1} ≅ S^{n−2}`; su
  clase fundamental en grado `n−2` es la forma geométrica de la obstrucción.
- **H_UNI_11 (progresión de aridad):** la obstrucción nace al alcanzar la aridad
  máxima; el umbral `k*` es la mayor aridad y el orden vale `k* + 1`.
- **H_UNI_12 (conservación del grado de libertad):**
  `dof_algebraico + dof_topologico = 1`, con `dof_topologico = 1` exactamente
  cuando hay obstrucción, y `Δ = orden_torsión − 1`.

Las 15 afirmaciones de `v0.1.0` y las leyes `H_UNI_5`–`H_UNI_7` siguen intactas;
`H_UNI_8`–`H_UNI_12` se suman en `torre_obstruccion["leyes"]` y se comprueban
tanto en el verificador como en el autónomo.

---

## 6. Grados de libertad

El sistema tiene `k` variables `x_i` y `k` restricciones. Para `C_3` el sistema es
cuadrado con `det A = 2`, sin grados de libertad racionales: la solución es única
`(1/2,1/2,1/2)`. Para `C_4`, `rango A = 3` y queda **1 grado de libertad** (el
núcleo `(1,-1,1,-1)`), que se manifiesta como dos testigos booleanos. Para el
árbol, `rango A = 2` y también hay 1 grado de libertad. La obstrucción aparece
exactamente cuando el grado de libertad racional no contiene ningún punto entero.
La torre de `v0.3.0` cierra el argumento: ese grado de libertad no se pierde,
reaparece como clase topológica esencial de `K` (`dof_algebraico + dof_topologico = 1`).

---

## 7. Uso

```bash
# Pruebas
python3 -B -m unittest discover -s tests

# Autotest matemático interno
python3 -B puente.py --self-test

# Generar recibo determinista
python3 -B puente.py --generar RECIBO_UNIFICADO_CORPUS.json

# Verificar recibo (estructura + recomputo del sello)
python3 -B puente.py --verificar RECIBO_UNIFICADO_CORPUS.json

# Demostrar que una mutación es detectada (sale con RC 1)
python3 -B puente.py --mutacion

# Verificador autónomo, sin importar la biblioteca
python3 -B verificar_unificacion_autonomo.py RECIBO_UNIFICADO_CORPUS.json
```

Dos emisiones consecutivas son **byte a byte idénticas** (`cmp` RC 0).

---

## 8. Estructura

```
puente.py                          lanzador de la CLI
verificar_unificacion_autonomo.py  verificador independiente (solo stdlib)
src/puente_unificado/
  exacto.py           aritmética exacta, JSON canónico, sello, LP, Smith
  sistema.py          familia canónica, incidencia, juegos
  cohomologia_stokes.py  cohomología, Stokes, Massey
  frontera_entera.py  Smith, torsión, certificado de paridad
  algebra_fp.py       Nullstellensatz sobre F_p
  juegos_kkt.py       Shapley, Banzhaf, nucleolo, least core, KKT
  bellman_exacto.py   DP, ventana rodante, residuales
  orden_superior.py   RP^2, Borromeo, ternario y leyes H_UNI_5-7
  complejo_consistencia.py  complejo K, polinomio de Mobius, torre H_UNI_8-12
  recibo.py           construcción y esquema del recibo
  verificador.py      verificación estructural y por recomputo
  cli.py              códigos de salida
tests/                251 pruebas exactas
TEORIA_UNIFICADA.md   desarrollo matemático
```

Todas las rutas son relativas; el recibo no contiene rutas absolutas ni variables de entorno.
