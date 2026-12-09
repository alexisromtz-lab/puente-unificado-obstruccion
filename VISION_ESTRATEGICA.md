# Visión estratégica del corpus unificado (`v0.25.0`)

Documento de trabajo. **No es un teorema**: es el mapa de lo certificado, las
conexiones que lo sostienen y los caminos de expansión que se pueden recorrer
sin romper la aritmética exacta. Todo lo que aquí se propone entra, cuando se
cierre, como bloque aditivo nuevo con sus propias leyes `H_UNI_*` y su recomputo
autónomo.

---

## 1. Qué está certificado hoy

- `25` versiones (`v0.1.0`–`v0.25.0`), `119` leyes (`4` fundacionales y `115`
  teoremas), `26` bloques aditivos.
- `1 786` pruebas exactas; `--self-test` reconstruye estructura, recomputo,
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

---

## 3. Caminos de expansión propuestos (bloque `v0.26.0`)

Ninguno de los cuatro rompe la compatibilidad: son aditivos y recomputables.

### `H_UNI_120` — Invariancia proyectiva de la superestabilidad

`Ω ↦ WΩW` con `W = diag(w)` invertible preserva, por la ley de inercia de
Sylvester y por `xᵀWΩWx = (Wx)ᵀΩ(Wx)`:

- la semidefinición (`Ω ⪰ 0 ⇔ WΩW ⪰ 0`),
- el rango y por tanto la nulidad,
- la nulidad máxima `null Ω = d + 1` (superestabilidad de Connelly).

La proyectividad general (`q_i ∝ A p_i + b`, `w_i ≠ 0`) se descompone en
`A` (afín, ya cubierta) y `diag(w)` (gauge). El certificado debe verificar que
la superestabilidad es **invariante proyectivo**, con el caso `K₃,₃` alterno
sobre la cónica (`rank 3`, `null 3 = d+1`, inercia `(3,0,3)`) como testigo.

### `H_UNI_121` — Gale y proyectores de rango uno en codimensión `k = 2`

Para `n = d + 3` puntos en posición general en `Q^d` (`d ∈ {3,4}`) resulta
`s = 3`. Los `d + 3` subconjuntos de `d + 2` puntos dan circuitos afines y, por
dualidad de Gale, proyectores de rango uno `Ω_r = g_r g_rᵀ` que deberían generar
`S`. El certificado exige: `6` generadores en `K₆ ⊂ Q³` y `7` en `K₇ ⊂ Q⁴`,
todos de rango `1`, con relaciones de dependencia explícitas y rango total `3`.
Si algún generador resulta degenerado (coeficiente nulo, como en las `6` tuplas
del octaedro), se documenta el caso degenerado en vez de forzar la cota.

### `H_UNI_122` — Auditor externo `--auditar-marco-externo`

Herramienta *opt-in*: ingiere `{dimension, vertices, aristas}` en racionales y
emite un dictamen determinista con `rank R`, `dof`, `s`, `tr Ω`, inercia de
Sylvester, indefinición, direcciones de rango uno y `sha256` del dictamen.
Sin red, sin `float`, sin rutas absolutas; valida el JSON de entrada antes de
calcular y rechaza coordenadas no racionales.

### `H_UNI_123` — Índice y cierre

Actualizar `ESTADO_PROGRESIVO_PUENTE.json` a `123` leyes y `v0.26.0`, mantener
el índice por debajo de ~1 500 tokens y cerrar con la compuerta completa.

---

## 4. Caminos de expansión de mayor alcance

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

## 5. Reglas de oro para cualquier extensión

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

## 6. Hipótesis abiertas

- `H2` (mapa `B` y su compatibilidad con las lentes) sigue abierta.
- `H5` queda **refutada** en su forma fuerte; la versión estratificada
  ("mismos invariantes *y* mismo estrato") es el sustituto natural.
- La conjetura de que toda `Ω` de rango `1` proviene de un clique es un teorema
  en posición genérica (`H_UNI_117`); el caso `|Z| = d + 1` es el frente abierto.
