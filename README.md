# Puente Unificado de Obstrucciones de Frontera

**v0.1.0** — una misma obstrucción de frontera, vista por seis lentes exactas.

Este repositorio es una *piedra de Rosetta ejecutable*: no afirma que seis teorías
"se parezcan", sino que **calcula** un único sistema acoplado canónico y demuestra,
con aritmética exacta y certificados reproducibles, que las seis lecturas son
proyecciones del mismo hecho algebraico.

- Solo biblioteca estándar de Python 3.9 (`fractions`, `hashlib`, `json`, `unittest`).
- Cero `float`, cero red, cero reloj, cero dependencias externas.
- Un recibo determinista `RECIBO_UNIFICADO_CORPUS.json` con sello SHA-256
  autorreferente y verificador autónomo independiente.
- 120 pruebas, `--self-test` con 53 comprobaciones, verificador autónomo con 35.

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

## 3. Hipótesis del puente

- **H_UNI_1 (misma familia):** las seis lentes se calculan sobre la misma matriz
  de incidencia y el mismo vector de holonomía.
- **H_UNI_2 (misma bandera):** para cada instancia, las seis lentes coinciden en
  "hay obstrucción" / "no hay obstrucción".
- **H_UNI_3 (misma magnitud):** cuando hay obstrucción, las magnitudes son
  coherentes: torsión `2`, `Δ = 1`, `ε* = 1/3`, brecha `2`, Stokes `1`.
- **H_UNI_4 (primaria, no secundaria):** como `H^2 = 0` en el grafo, la copa y el
  Massey se anulan; la obstrucción es una clase primaria de `H^1`, y el motor de
  Massey se valida en el nilmanifold de Heisenberg.

Las 15 afirmaciones del recibo comprueban estas hipótesis una por una.

---

## 4. Grados de libertad

El sistema tiene `k` variables `x_i` y `k` restricciones. Para `C_3` el sistema es
cuadrado con `det A = 2`, sin grados de libertad racionales: la solución es única
`(1/2,1/2,1/2)`. Para `C_4`, `rango A = 3` y queda **1 grado de libertad** (el
núcleo `(1,-1,1,-1)`), que se manifiesta como dos testigos booleanos. Para el
árbol, `rango A = 2` y también hay 1 grado de libertad. La obstrucción aparece
exactamente cuando el grado de libertad racional no contiene ningún punto entero.

---

## 5. Uso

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

## 6. Estructura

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
  recibo.py           construcción y esquema del recibo
  verificador.py      verificación estructural y por recomputo
  cli.py              códigos de salida
tests/                120 pruebas exactas
TEORIA_UNIFICADA.md   desarrollo matemático
```

Todas las rutas son relativas; el recibo no contiene rutas absolutas ni variables de entorno.
