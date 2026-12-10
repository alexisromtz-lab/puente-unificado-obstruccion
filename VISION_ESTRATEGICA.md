# Visión estratégica del corpus unificado (`v0.27.0`)

Documento de trabajo. **No es un teorema**: es el mapa de lo certificado, las
conexiones que lo sostienen y los caminos de expansión que se pueden recorrer
sin romper la aritmética exacta. Todo lo que aquí se propone entra, cuando se
cierre, como bloque aditivo nuevo con sus propias leyes `H_UNI_*` y su recomputo
autónomo.

---

## 1. Qué está certificado hoy

- `27` versiones (`v0.1.0`–`v0.27.0`), `134` leyes (`4` fundacionales y `130`
  teoremas), `28` bloques aditivos.
- `1 905` pruebas exactas; `--self-test` reconstruye estructura, recomputo,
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

`Ω' = D Ω D` y `X' = M⁻¹ X M⁻ᵀ` con `G' = D G M`; `X` es invariante sólo en el
caso afín (`c = 0`, `M = I`).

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

## 5. Caminos de expansión de mayor alcance

| camino | qué añade | coste | riesgo |
|---|---|---|---|
| dimensión `d ≥ 5` | universalidad de `s = \|E\| − rank R` y de la cota `d+2` | medio | tensión de `Ω` crece como `n²`; usar `Fraction` disperso |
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

## 6. Reglas de oro para cualquier extensión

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

## 7. Hipótesis abiertas

- `H2` (mapa `B` y su compatibilidad con las lentes) sigue abierta.
- `H5` queda **refutada** en su forma fuerte; la versión estratificada
  ("mismos invariantes *y* mismo estrato") es el sustituto natural.
- La conjetura de que toda `Ω` de rango `1` proviene de un clique es un teorema
  en posición genérica (`H_UNI_117`); el caso `|Z| = d + 1` es el frente abierto.
- **600-celdas:** `s = 250` solo está respaldado por rango `R ≡ 470 (mod 11)`
  sobre `Q(√5)`; falta el certificado racional exacto. No se adopta como ley.
- Auditor externo `--auditar-marco-externo` y certificación racional de
  las 600-celdas: propuestos para `v0.28.0`.
