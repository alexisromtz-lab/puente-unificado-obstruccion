# Visión estratégica del corpus unificado (`v0.31.0`)

Documento de trabajo. **No es un teorema**: es el mapa de lo certificado, las
conexiones que lo sostienen y los caminos de expansión que se pueden recorrer
sin romper la aritmética exacta. Todo lo que aquí se propone entra, cuando se
cierre, como bloque aditivo nuevo con sus propias leyes `H_UNI_*` y su recomputo
autónomo.

---

## 1. Qué está certificado hoy

- `31` versiones (`v0.1.0`–`v0.31.0`), `147` leyes (`4` fundacionales y `143`
  teoremas), `32` bloques aditivos.
- `2 035` pruebas exactas; `--self-test` reconstruye estructura, recomputo,
  índice y mutaciones; el verificador autónomo no importa la biblioteca.
- Invariantes transversales ya fijados: torsión `Δ`, complejo `C_3`/`C_4`,
  rigidez de Maxwell–Calladine en `d = 2,3,4`, censo de `K₃,₃`
  (`36` automorfismos, `{35: 20, 17: 16}`) y el atlas estructural `A1`–`A7`.

La separación que ordena todo el corpus es una sola:

> La **combinatoria** de `Ω` (rango, núcleo, inercia, indefinición) es
> *realization-independiente*; la **geometría** entra únicamente por `S(G,p)` y
> por el soporte canónico `ker R ∩ T^⊥`.

---

## 2. Mapa de conexiones

| lente | objeto algebraico | invariante que comparte | leyes |
|---|---|---|---|
| homología entera | `C_3`, SNF, torsión `Δ` | rango entero y torsión | `H_UNI_25`–`H_UNI_28` |
| Stanley–Reisner | ideal `I_Δ`, h-vector | dualidad y Dehn–Sommerville | `H_UNI_33`–`H_UNI_48` |
| Morse discreto | diferencial, copa | Betti y Morse reducido | `H_UNI_37`–`H_UNI_40` |
| Kirchhoff / Froberg | Laplaciano combinatorio | característico y Cheeger | `H_UNI_49`–`H_UNI_52` |
| rigidez | `R`, `Ω`, autotensiones | `s = \|E\| − rank R`, DOF | `H_UNI_98`–`H_UNI_107` |
| atlas estructural | estratos de `S(G,p)` | soporte, dimensión interna | `H_UNI_108`–`H_UNI_119` |
| Gale–Veronese | `Ω = G M Gᵀ`, `Φ_Ē` | `s` intrínseco, no base | `H_UNI_120`–`H_UNI_124` |

Las conexiones nuevas que ya están soportadas por lo certificado:

1. **Afín vs. euclídeo** (`H_UNI_114`): `R(Ap+b) = R(p) D_{Aᵀ}`. Cualquier
   resultado de rigidez es afín; cualquier resultado de *soporte* es euclídeo.
2. **Traza vs. indefinición** (`H_UNI_115`): `tr Ω = 2τ`. La anulación de `τ` es
   una vía suficiente y exacta para refutar PSD sin promediar por grupos.
3. **Gauge de escala** (`H_UNI_116`): `Ω² = (tr Ω / r) Ω` caracteriza las `Ω`
   con un solo autovalor no nulo; es el criterio rápido de "rango uno salvo
   escala".
4. **Rango uno ↔ clique** (`H_UNI_117`): `Ω = ± g gᵀ` con `supp(g)` clique.
   Conecta rigidez con teoría de matroides afines.
5. **`H5` refutada** (`H_UNI_118`): el soporte completo es una condición abierta
   no vacía; hay que clasificar **estratos**, no clases afines.
6. **Gale–Veronese** (`H_UNI_120`–`H_UNI_124`): `s` es el núcleo de `Φ_Ē` sobre
   `Sym²(W)`; la fórmula `d(d−3)/2`, el puente con `|E| − rango R` y la ausencia
   de rango uno son intrínsecos, no dependen de la base de Gale.

---

## 3. Bloque `v0.26.0` adoptado: dualidad de Gale–Veronese

La propuesta inicial para `v0.26.0` (invariancia proyectiva de la
superestabilidad, proyectores de rango uno en codimensión `k = 2` y auditor
externo) se evaluó y se **sustituyó** por un bloque con contenido demostrado de
principio a fin sobre `Q`. La invariancia proyectiva y el auditor pasan a la
agenda de `v0.27.0`. El bloque adoptado es aditivo y recomputable:

### `H_UNI_120` — Fusión antipodal en `β_d`

En el ortoplex `β_d` (`n = 2d`, `E = 2d(d−1)`, `k = d−1`) todo vector de Gale es
constante en cada par antipodal, `g_{2a} = g_{2a+1} = c_a` con `Σ c_a = 0`, y esa
es la única relación entre los `d` vectores fusionados. Como cada par antipodal
es una no arista, el soporte nunca es un clique: por `H_UNI_117`, `β_d` no tiene
direcciones de rango uno.

### `H_UNI_121` — Identidad de Gale–Veronese

Con `Ω = G M Gᵀ` y `M ∈ Sym²(W)`, la condición de grafo es lineal en `M`:

```
dim S = dim Sym²(W) − rango Φ_Ē = |E| − rango R.
```

En `β_d`, `rango Φ_Ē = d` (`d ≥ 3`) y `s = d(d−3)/2`; `d = 2` es la excepción
degenerada (`rango Φ = 1`, `s = 0`, fórmula `−1`) que se documenta sin ajustar la
cota.

### `H_UNI_122` — Puente con la rigidez

El recuento coincide con `s = |E| − rango R` en `β_3`–`β_6` (valores
`0, 2, 5, 9`), en las 16-celdas (`s = 2`, idénticas a `β_4`) y en las 24-celdas
(`n = 24`, `E = 96`, `k = 19`, `dim Sym² = 190`, `rango Φ = 180`, `rango R = 86`,
`s = 10`), todas con `dof = 0`.

### `H_UNI_123` — Invariancia de base y ausencia de rango uno

Un cambio unipotente de determinante `1` en `W` conserva `rango Φ` y `s`
(comprobado con cambio no trivial en `β_3`–`β_6` y 24-celdas). El clique máximo
de `β_d` es `d` y el de las 24-celdas es `3`; todo clique de tamaño `≤ d + 1` es
afínmente independiente, luego no hay direcciones de rango uno.

### `H_UNI_124` — Índice, cierre y conjetura abierta

Actualiza `ESTADO_PROGRESIVO_PUENTE.json` a `v0.26.0` y `124` leyes. Las
**600-celdas** no se adoptan: `n = 120`, `E = 720`, clique máximo `4`,
`dim Sym² = 6786` y `s ≡ 250 (mod 11)`; la evidencia modular no certifica el
rango sobre `Q(√5)`. Queda registrada como conjetura abierta.

---

## 4. Bloque `v0.27.0` adoptado: capa afín, circuitos y dualidad de pares

La agenda de `v0.27.0` (invariancia proyectiva de la superestabilidad y auditor
externo) se reordena: se adopta primero el bloque **afín**, que cierra la
dualidad de pares con contenido demostrado de principio a fin sobre `Q` y deja
el auditor y las métricas `Q(√5)` para `v0.28.0`. El bloque es aditivo y
recomputable.

### `H_UNI_125` — Unicidad afín de la forma de Gale

`X = (GᵀG)⁻¹ Gᵀ Ω G (GᵀG)⁻¹` es única, y `Ω ⪰ 0 ⇔ X ⪰ 0`, con
`rango Ω = rango X` e `inercia(Ω) = inercia(X) + (n − k, 0, 0)`. Censos `27` y
`729`.

### `H_UNI_126` — Rango uno y el recíproco falso

`rango Ω = 1 ⇒ Ω = g gᵀ` con soporte clique y `|supp| ≥ dim_afín + 2`; cuatro
direcciones en el octaedro. El recíproco es **falso**: `X = [[2,1],[1,1]] ≻ 0`
da `Ω` PSD de rango `2` con los `15` pares no nulos.

### `H_UNI_127` — Circuitos

La cota es `|supp| = dim_afín(supp) + 2`, no `d + 2`; censo del octaedro
`{4: 3, 6: 1}`, sin soportes de tamaño `5`.

### `H_UNI_128` — Invariancia de base

La congruencia `Ω' = D Ω D` es la acción del subgrupo de escalados diagonales
de los vértices, no de todo el grupo proyectivo; una proyectividad general
añade `G' = D G M` y `X' = M⁻¹ X M⁻ᵀ`. `X` es invariante sólo en el caso afín
(`c = 0`, `M = I`).

### `H_UNI_129` — Límite de Colin de Verdière

`Ω − ε 11ᵀ` pierde la PSD (`(2,0,4) → (2,1,3)`) y rompe el patrón de ceros fuera
de las aristas: no es matriz de Colin de Verdière.

### `H_UNI_130` — Cables, bisagra y dimensión

`10` formas `X ≻ 0` en `K₆/R³`, ninguna con los `15` pares negativos; en `R²` no
caben `4` vectores con productos dos a dos negativos (`vectores_maximos_r2 = 3`).
La bisagra `K₆ − e` conserva `(rango, dof, s) = (11, 1, 0)` y separa `4` clases.

### `H_UNI_131` — Dualidad de pares

`s = M − rango Φ_Ē`, `dof_Φ = |Ē| − rango Φ_Ē`, `s = E − rango R`, en `14`
casos de dualidad y `17` de defecto.

### `H_UNI_132` — El diamante

`22` casos y `0` fallos: `s + rango Φ = M`, `dof_Φ + rango Φ = |Ē|`,
`dof_R + rango R = N`, `s + rango R = E`, `rango R − rango Φ = E − M`, con
`δ = C(n−r,2) − C(n−d,2) = dof_R − dof_Φ`. El espejo dual de politopos queda
refutado.

### `H_UNI_133` — Invariancia proyectiva y su trampa

Toda proyectividad invertible conserva `(s, dof, rango Φ, rango R)` (`4 × 3 = 12`
casos); con matriz singular `K₃,₃` colapsa sobre `y = 1` y `s` pasa de `1` a `4`.

### `H_UNI_134` — Pegado por símplex

`s(A ∨ B) = s(A) + s(B)` y `dof_R(A ∨ B) = dof_R(A) + dof_R(B) + C(d−k,2)` en `9`
pares (`8` por vértice y `1` por arista); la suma de tensiones es inyectiva.

---

## 5. Bloque `v0.28.0` adoptado: 600-celdas, cota universal y cables

La conjetura abierta de `v0.26.0` (`s = 250` en las 600-celdas) se cierra sin
añadir aritmética nueva: el mismo `Q(√5)` de `H_UNI_130`, con rango modular
exacto en siete primos y una cota universal de movimientos triviales. El bloque
es aditivo y recomputable y no retoca ninguna ley anterior.

### `H_UNI_135` — Cota universal del rango

Si `n` puntos generan afínmente `R^d`, los `d` campos de traslación y los
`C(d,2)` giros de `so(d)` son `C(d+1,2)` campos independientes en `ker R`, luego
`rango R ≤ d n − C(d+1,2)`. La igualdad se alcanza en `K₄/R²` (`5`), `K₅/R²`
(`7`), `K₆/R³` (`12`), el octaedro (`12`), el ortoplex `β₄` (`22`), el 24-celdas
(`86`) y las 600-celdas (`470`). El cubo `R⁴` con aristas por distancia `2` da
`32` frente a `54`: holgura de Maxwell `22`, publicada como dato. En los dos
casos degenerados (`colineal_r3`, `coplanar_r3`) el rango de los movimientos baja
(`5 < 6` en el colineal) y la cota se usa con su valor real `dn − rango(mov)`; la
diferencia con Maxwell se registra aparte. Ningún caso produce contraejemplo.

### `H_UNI_136` — Cierre exacto de las 600-celdas

`120` vértices, `720` aristas, `12`-regular, `60` pares antipodales, rango afín
`4`, `dim W = 115`. Los `10` movimientos triviales son independientes y viven en
`ker R`, luego `rango R ≤ 470`. La reducción módulo `11, 19, 29, 31, 41, 59, 61`
con `√5 ↦ r` (`r² = 5`) da rango `470` en los siete primos; como el rango modular
nunca supera al racional, `rango R = 470` sobre `Q(√5)`. Por `H_UNI_122`,
`s = 720 − 470 = 250` y `dim W₊ = 60 − 5 = 55`. La conjetura de `H_UNI_124` pasa
a teorema.

### `H_UNI_137` — Teorema universal de cables

No existe autotensión no nula `Ω` con `Ω_e < 0` en todas las aristas, en ninguna
dimensión. El certificado es la alternativa de Gordan: con `ℓ = (1, M, M², …)` y
`M` entero mayor que el doble de la cota de las coordenadas, el vértice que
maximiza `ℓ·p` es único y `y = e_i ⊗ ℓ` cumple `R y ≥ 0`, `R y ≠ 0`; si
`Rᵀ Ω = 0`, entonces `Ω · (R y) = 0` con sumandos todos `≤ 0` y uno estrictamente
negativo. Se certifica en los `11` casos del banco: los `9` racionales de la
cota, el `K₃,₃` plano de `H_UNI_133` (con `s = 1`) y las 600-celdas. En `R^d` el máximo de
direcciones con productos dos a dos negativos es `d + 1` (Danzer–Grünbaum),
alcanzado por el símplex regular con `Gram` de rango `d`, fuera de la diagonal
`−1/(d+1)` y suma nula; se certifica en `d = 2, 3, 4`.

### Cierre del bloque

`limites` publica `10` casos de cota, `7` igualdades, `2` degenerados, `0`
contraejemplos, `120` vértices, `720` aristas, rango `470`, `s = 250`,
`dim W = 115`, `dim W₊ = 55`, `7` primos, `11` casos de cables y `3` símplex. El
índice sube a `v0.28.0` y `H_UNI_1`–`H_UNI_137`.

---

## 6. Bloque `v0.29.0` adoptado: el puente matroidal y la doble banana

La tentación era usar el matroide como una lente más. La lectura correcta es
más fuerte: el objeto canónico del corpus **ya era** matroidal, y esa
identificación ordena varias leyes dispersas en un solo enunciado. El bloque es
aditivo, recomputa sus cuatro leyes y solo usa `int`, `Fraction` y aritmética
modular exacta.

### `H_UNI_138` — Los complejos canónicos son `Ind(U_{n−1,n})`

El complejo de coaliciones consistentes de un testigo que solo falla en el total
es `∂Δ^{n−1}`, con caras **todas** las propias (`1 … n−1`). Por tanto es
`Ind(U_{n−1,n})`, no `Ind(U_{n−2,n})`: el esqueleto `(n−2)`-dimensional excluye
las `(n−1)`-caras y **no** es una esfera. `Ind(U_{n−1,n})` es una esfera de
dimensión `n−2`, Cohen–Macaulay sobre todo cuerpo, con `h = (1,…,1)` de longitud
`n` y un único no-cara minimal, `[n]`. Se certifican `n = 3 … 7` con `f`-vector
`[3,3]`, `[4,6,4]`, `[5,10,10,5]`, `[6,15,20,15,6]`, `[7,21,35,35,21,7]`; los
testigos `ciclo_3_frustrado` e `hipergrafo_ternario` coinciden cara a cara.

### `H_UNI_139` — La dualidad de Alexander desplaza el rango

`Ind(U_{r,n})^v = Ind(U_{n−r−1,n})`, luego la dualidad de Alexander **no**
conmuta con el dual matroidal. El testigo mínimo es `U_{2,3}`: su dual de
Alexander es `{∅}` y `Ind(U_{2,3}^*)` son tres vértices aislados. La invariancia
exacta vive en el polinomio de Tutte: `T_{M^*}(x,y) = T_M(y,x)` y `T_{M⊕N} =
T_M T_N`. Se certifican los `25` desplazamientos de `n = 3 … 7` y `6` casos de
suma directa.

### `H_UNI_140` — `RP²` no es matroidal

Todo complejo de independencia de matroide es Cohen–Macaulay sobre **todo**
cuerpo. La triangulación minimal de `RP²` (`6` vértices, `15` aristas, `10`
triángulos) es Cohen–Macaulay sobre `Q` y `F₃` y falla sobre `F₂`, con
`b̃_* = [0,0,1,1,0,0,0]`. Luego no existe `M` con `Ind(M) = RP²`; la
sensibilidad al cuerpo es el certificado, no un defecto del cálculo.

### `H_UNI_141` — La doble banana: `(3,6)`-tight y con `s = 1`

Dos copias de `K₅` menos una arista, pegadas por los dos vértices de la arista
ausente: `n = 8`, `|E| = 18 = 3n − 6`, grados `[4,4,4,4,4,4,6,6]`,
`(3,6)`-tight en los `255` subconjuntos (`0` fallos, exceso máximo `0`), y sin
embargo `rango R = 17`, `s = 1`, `dof = 7`. El núcleo contiene la flexión que
gira cada mitad alrededor de la recta de los dos vértices compartidos. El
matroide de esparsidad `(3,6)` **no** es el matroide de rigidez en `R³`; es el
análogo tridimensional del papel de `K₃,₃` en `d = 2`.

### Cierre del bloque

`limites` publica `5` casos uniformes, `25` desplazamientos, `6` casos de Tutte,
la triangulación de `RP²` (`6`, `15`, `10`) y la doble banana (`8`, `18`, rango
`17`, `s = 1`). El índice sube a `v0.29.0` y `H_UNI_1`–`H_UNI_141` (`4`
fundacionales y `137` teoremas).

---

## 7. Bloque `v0.30.0` adoptado: la representación icosiana

La tentación era añadir la tabla de caracteres de `2I` como un dato más. La
lectura correcta es estructural: los vértices, las aristas y el espacio de
autotensiones de las 600-celdas son **el mismo objeto** visto como grupo,
grafo y módulo, y las `240` raíces de `E₈` cierran el círculo. El bloque es
aditivo, recomputa sus tres leyes con `int`, `Fraction` y `Q(√5)` exactos y no
importa nada del bloque anterior salvo los invariantes publicados.

### `H_UNI_142` — Las 600-celdas son `Cay(2I, S)`

Los `120` icosianos unitarios forman un subgrupo cerrado de los cuaterniones de
norma `1`, el grupo binario icosaédrico `2I` (centro `{±1}`, cociente `A₅`).
Las `9` clases de conjugación tienen tamaños `[1,1,20,30,12,12,20,12,12]` y
órdenes `[1,2,3,4,5,5,6,10,10]`. Los `12` elementos de parte real `φ/2` forman
una clase de orden `10` cerrada por inverso, y las `720` aristas son los pares
`{g, gs}` con `s` en esa clase. La acción izquierda es libre: `6` órbitas de
aristas de tamaño `120`, `χ_V = χ_reg` y `χ_E = 6χ_reg`. En cada arista
`w·conj(v) = φ/2`, de modo que la geometría de las 600-celdas queda fijada por
la multiplicación de cuaterniones y no por coordenadas elegidas.

### `H_UNI_143` — La descomposición de las autotensiones

La tabla de las `9` irreps (`1`, `2a`, `2b`, `3a`, `3b`, `4odd`, `4par`, `5`,
`6`; dimensiones `1,2,2,3,3,4,4,5,6`) es ortogonal y cumple `Σ dim² = 120`.
Con `χ_4 = 2χ_{2a}`, `χ_{Λ²} = 3·1 + χ_{3a}` y `χ_K = χ_4 + χ_{Λ²}`, la cuenta
de Maxwell–Calladine se lee como carácter:

```
χ_S = χ_E − χ_V·χ_4 + χ_K = 2·χ_reg + χ_K,
```

es decir `S = 2·R[2I] + 2·V_{2a} + 3·1 + V_{3a}`, con `dim S = 250` y
`⟨χ_S,χ_S⟩ = 534`; multiplicidades `(5,6,7,8,10,4,6,8,12)`. La antípoda actúa
con traza `2` y parte el espacio como `250 = 126 + 124`, y el carácter virtual
de filas `4χ_reg − χ_K` tiene grado `470`, que **coincide** con el rango de
rigidez publicado en `H_UNI_136`. El orden de las irreps es solo una etiqueta:
las multiplicidades se indexan por nombre y no por posición.

### `H_UNI_144` — Las `240` raíces de `E₈`

En coordenadas dobladas `d = 2(p,r) ∈ Z⁸` del modelo `(1,φ)`, los `240`
vectores `U ∪ φU` (`U = 2I`) son disjuntos, de norma `4`, con productos
escalares en `{0,±2,±4}`. Generan una red de rango `8` con Gram entera de
determinante `256`, entradas pares y diagonal `4`. La forma `G/2` es entera,
par, unimodular y definida positiva; por el teorema de clasificación de redes
pares unimodulares la red es `E₈` y los `240` vectores son todas sus raíces. El
índice en `Z⁸` es `16`. El bloque **cita** la clasificación: no la deriva, y lo
dice explícitamente.

### Cierre del bloque

`limites` publica `9` clases, `12` generadores, `720` aristas, `6` órbitas de
aristas, `9` irreps, `dim S = 250`, `⟨χ_S,χ_S⟩ = 534`, `240` raíces y rango
`8`. El índice sube a `v0.30.0` y `H_UNI_1`–`H_UNI_144` (`4` fundacionales y
`140` teoremas).

---

## 8. Bloque `v0.31.0` adoptado: la serie theta icosiana

`v0.30.0` dejó las `240` raíces identificadas pero sin explotar. `v0.31.0` lee
la red: es el primer bloque que **no añade una lente** sino aritmética del
reticulado sobre lo ya certificado.

### `H_UNI_145` — La función theta y la paridad como clasificador

`L` tiene índice `16` en `Z⁸`, invariantes de Smith `(1,1,1,1,2,2,2,2)` y todos
los productos internos múltiplos de `4`. Como `2Z⁸ ⊆ L`, **la clase módulo `L`
depende sólo de la paridad del vector**: hay `16` clases, una por vector de
`{0,1}⁸`. Clasificando los enteros de `Σ d_k² ≤ 16`:

```
clase cero:    (240, 2160, 6720, 17520)   = theta_E8
otras siete:   (128, 1024, 3584, 8192)
r_8(4k) = theta_E8(4k) + 7 b_k,  r_8 = (1136, 9328, 31808, 74864)
```

y la identidad se contrasta con `r_8(n) = 16 Σ_{d|n} (−1)^{n+d} d³`. El
enunciado es deliberadamente **local**: `clases_por_nivel = (8,8,8,8)` dice
que en la bola de radio `4` sólo aparecen `8` de las `16` clases, no que las
otras ocho sean vacías. Esa honestidad es parte del certificado.

### `H_UNI_146` — Las 600-celdas son un politopo, no sólo un grafo

Los `1 200` triángulos son los `3`-cliques y los `600` tetraedros los
`4`-cliques; cada tetraedro es regular porque sus `6` productos internos valen
`φ/2`. Incidencia de `3`-esfera: `20` celdas por vértice, `5` por arista, `2`
por triángulo, `f = (120, 720, 1200, 600)`, `χ = 0`. Sube el listón de
`H_UNI_135`: no basta el grafo, la estructura de incidencia es la del `4`-
politopo regular.

### `H_UNI_147` — `W(H₄)` y el núcleo diagonal

La acción de `2I × 2I` da imagen `7 200` y núcleo `2` (`{(1,1),(−1,−1)}`); la
reflexión `r(x) = −conj(x)` de matriz `diag(−1,1,1,1)` preserva los vértices,
normaliza la imagen y queda fuera de ella. Entonces
`|W(H4)| = 2·7200 = 14400 = 2·12·20·30`, con exponentes `1, 11, 19, 29`, y las
`120` reflexiones en las raíces están en el grupo: es `H₄`.

### Cierre del bloque

`limites` publica `16` clases, índice `16`, `240` raíces, `720` aristas,
`1 200` triángulos, `600` tetraedros, `5` celdas por arista, `14 400` y
`306 049` puntos en la bola de radio `4`. El índice sube a `v0.31.0` y
`H_UNI_1`–`H_UNI_147` (`4` fundacionales y `143` teoremas).

---

## 9. Caminos de expansión de mayor alcance

| camino | qué añade | coste | riesgo |
|---|---|---|---|
| dimensión `d ≥ 5` | universalidad de `s = \|E\| − rank R` y de la cota `d+2` | medio | tensión de `Ω` crece como `n²`; usar `Fraction` disperso |
| matroide de rigidez verdadero | sustituir la esparsidad por el matroide de `R` en `d = 3` y `4` | alto | requiere eliminación exacta sobre funciones racionales |
| cuerpos `Q(√5) ⊂ Q(ζ₅)` | unifica la cónica y los 24-celdas en un solo cuerpo | alto | hay que certificar la traza y el determinante en la extensión |
| estratos no genéricos | clasificación de soportes (`H5` refutada pide esto) | alto | requiere álgebra de eliminación exacta |
| complejidad del recibo | caché determinista del recibo por `(version, sha)` | bajo | no debe alterar el sello ni el recomputo |
| terceros | formato mínimo `.marco.json` + auditor | bajo | validación estricta de entrada |
| publicación | `RECIBO` + índice como artefactos de solo lectura | bajo | sin credenciales ni rutas |

Nota de rendimiento: la construcción del recibo domina el coste (≈ 90–150 s) y
se repite en cada `setUpClass` y en cada subproceso del CLI. Una caché
determinista en disco, invalidada por versión y por hash de los módulos, es la
mejora de herramienta con mejor relación coste/beneficio y no toca ninguna ley.

---

## 10. Reglas de oro para cualquier extensión

1. Solo `int`, `Fraction`, `F_p` y `Q(√5)`; cero `float`, red, reloj y rutas
   absolutas en los artefactos.
2. Aditividad estricta: las secciones publicadas no se reescriben; los bloques
   nuevos se añaden y las leyes previas se preservan byte a byte.
3. Cada ley nueva entra con recomputo autónomo, prueba de mutación y su entrada
   en el índice progresivo.
4. Toda afirmación numérica se etiqueta como **invariante** (rango, inercia,
   indefinición, nulidad) o como **dato de representante** (signo, número de
   menores negativos, soporte euclídeo).
5. Si un caso degenerado contradice una cota genérica, se documenta el caso; no
   se ajusta la cota.

---

## 11. Hipótesis abiertas

- `H2` (mapa `B` y su compatibilidad con las lentes) sigue abierta.
- `H5` queda **refutada** en su forma fuerte; la versión estratificada
  ("mismos invariantes *y* mismo estrato") es el sustituto natural.
- La conjetura de que toda `Ω` de rango `1` proviene de un clique es un teorema
  en posición genérica (`H_UNI_117`); el caso `|Z| = d + 1` es el frente abierto.
- **Matroidal:** `RP²` queda cerrada en negativo (`H_UNI_140`); la doble banana
  refuta que la esparsidad `(3,6)` sea el matroide de rigidez. Queda abierto
  caracterizar qué complejos de independencia admiten una única esfera y cómo
  se comporta el rango de `R` frente al rango matroidal en `d = 3, 4`.
- **600-celdas:** cerrada. `H_UNI_136` certifica `rango R = 470` sobre `Q(√5)`
  con cota superior de movimientos triviales y rango modular exacto en siete
  primos; `s = 250`, `dim W = 115` y `dim W₊ = 55` son ya invariantes publicados.
- **Galois:** la involución `σ(p, r) = (p + r, −r)` del anillo icosiano no
  preserva `2I`, pero sí el reticulado: `σ(L)` es otra copia de `E₈` con
  `[L : L ∩ σ(L)] = 4` y `[Z⁸ : L ∩ σ(L)] = 64`. Es el frente abierto que
  hereda `v0.31.0` y el candidato natural para `v0.32.0`.
- Auditor externo `--auditar-marco-externo`, certificación en `Z[ζ₅]` y familia
  simétrica `t = 2` (`H3`): propuestos.
