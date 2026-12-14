# Nota técnica: `E8 → Λ24` de Turyn y presupuesto de acarreos PQC

> **No publicar antes del lunes.** Documento local de trabajo: la difusión
> externa está congelada hasta después del lanzamiento en HN. No se ha hecho
> `git push` ni se ha enviado nada a Zenodo.

Estado: `v0.45.0` local (`H_UNI_179`–`H_UNI_181`, sin `git push`) +
auditor PQC `1.2.1` (`H_PQC_1`/`H_PQC_2`/`H_PQC_3`). Último sello:
`H_UNI_181`. Herramienta: `auditar_reticulo_pqc.py`. Verificación:
`--verificar` y `--verificar-paquete` en RC 0; suite focalizada
`tests/test_densidad_reticulo.py tests/test_particion_l2.py
tests/test_turyn_leech.py tests/test_golay_leech.py
tests/test_auditor_reticulo_pqc.py` (117 pruebas).

---

## 1. `v0.44.0` — `E8 ∩ σE8` y la construcción de Turyn (`H_UNI_177`–`H_UNI_178`)

`H_UNI_177` (subretículo `L ∩ σL`, cálculo entero exacto):

| cantidad | valor |
| --- | --- |
| `det L = det σL` | `16` |
| `det(L + σL)` | `4` |
| `det(L ∩ σL)` | `64` |
| índice `[L : L ∩ σL]` | `4` |
| generadores enteros | `8` |
| raíces | `48` |
| reparto por coset | `[48, 64, 64, 64]` |
| espectro de un coset no trivial | `{norma 4: 32, norma 8: 32}` |
| total de vectores | `192` |

`H_UNI_178` (test de la construcción de Turyn para `Λ24`, con
`x ≡ y ≡ z (mod P ⊕ P)` y `x + φ(y) + φ²(z) ∈ 2E8`):

| cantidad | valor |
| --- | --- |
| vectores de norma `2` | `0` |
| vectores de norma `4` | `0` |
| mínimo | `8`, con `144` vectores |
| vectores de norma `12` | `13 056` |
| determinante | `2^22` |
| `es_leech` | **`False`** |

Es un resultado **negativo** y por eso es el activo más sólido del bloque: la
construcción no produce el retículo de Leech (el mínimo `8` y `det = 2^22` lo
refutan con dos enteros, no con una opinión). Un verificador independiente
puede recomputar ambos números sin instalar nada.

## 2. `H_PQC_1` — el desfase es un lema, no un dato empírico

Al encadenar `k` productos sin reducción intermedia, el crecimiento en bits no
se amplifica: como `bit_length(y) = floor(log2 y) + 1`,

```
desfase(k) := bits(k·C) − bits(C) − floor(log2 k) ∈ {0, 1}
```

y vale exactamente `0` cuando `k` es potencia de dos. No hay un segundo acarreo:
el coste es multiplicativo y exacto. Por eso `k_max = floor((2^(w-1)-1)/C)` es
una frontera **exacta**, no una estimación: en `k_max` cabe y en `k_max + 1`
desborda (comprobado por envolvente en complemento a dos, no por muestreo).

## 3. `H_PQC_2` — dominio `×` residuo: la tabla que importa

Cota `C = m·b²`, con `m` términos acumulados y `b` la magnitud máxima del
coeficiente. `k_max` es con signo.

| esquema | dominio | residuo | `m` | `b` | bits | `k_max` int16 | `k_max` int32 | `k_max` int64 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ML-KEM-1024 | coeficientes | centrado | 256 | 1664 | 30 | 0 | **3** | 13 011 971 926 |
| ML-KEM-1024 | coeficientes | perezoso | 256 | 3329 | 32 | 0 | **0** | 3 251 038 938 |
| ML-KEM-1024 | ntt_basecase | centrado | 3 | 1664 | 23 | 0 | 258 | 1 110 354 937 714 |
| ML-KEM-1024 | ntt_basecase | **perezoso** | 3 | 3329 | 25 | 0 | **64** | 277 421 989 435 |
| ML-DSA-44 | coeficientes | centrado | 256 | 4190208 | 52 | 0 | 0 | 2052 |
| ML-DSA-44 | coeficientes | perezoso | 256 | 8380417 | 54 | 0 | 0 | 513 |
| ML-DSA-44 | ntt_basecase | centrado | 3 | 4190208 | 46 | 0 | 0 | 175 104 |
| ML-DSA-44 | ntt_basecase | perezoso | 3 | 8380417 | 48 | 0 | 0 | 43 776 |

Lectura exacta:

1. **El residuo perezoso cuesta exactamente `2` bits** en `q = 3329`,
   `q = 8380417` y `q = 12289` (`q = 2b+1` con `q² < 4.01·b²`), y divide
   `k_max` por `~4`. Es un dato estructural, no un artefacto de un preset.
2. **`k_max = 0` no es lentitud: es inviabilidad.** En `int32` y dominio de
   coeficientes con residuo perezoso, `256·3329² = 2 837 053 696 > 2³¹ − 1`:
   ni un solo producto cabe. El cuadrante no admite `k = 1`.
3. **El basecase de grado 2 no es una comodidad, es una condición de
   representabilidad.** Con residuo perezoso el número de términos admisible es
   `m_max = floor((2³¹ − 1)/q²) = 193 < n = 256` para ML-KEM; en ML-DSA
   `m_max = 0`, de modo que **ningún cuadrante de ML-DSA cabe en `int32`**.
4. **El cuadrante que usan las implementaciones de referencia** es
   `ntt_basecase/perezoso` (coeficientes `int16` acotados por `q`, reducción
   Montgomery/Barrett al final), y ahí el presupuesto es `k_max = 64 ≥ 3`. Los
   otros tres cuadrantes se publican como *presupuesto contrario*, no como
   defecto de ningún proveedor.

## 4. Lo que **no** se sostiene (y conviene decir antes de que lo digan)

- **El 66 % de reducciones no es una aceleración.** Reducir una vez cada `m`
  productos evita `ceil(m/k_max)` llamadas, pero el ahorro satura:
  `1 − 1/k_max` vale `2/3` con `k_max = 3` y `170/256 ≈ 66.4 %` con
  `k_max = 258`. Un `k_max` dos órdenes mayor no compra dos órdenes más de
  ahorro. Lo que sí compra es **ausencia de resta condicional**: misma ruta de
  ejecución para toda entrada bajo la cota declarada, es decir, determinismo y
  comparabilidad exacta. Ese es el argumento vendible, no el porcentaje.
- **El sello SHA-256 no prueba autenticidad.** Detecta corrupción y edición
  accidental; quien pueda reescribir el recibo puede re-sellarlo. La garantía
  fuerte es publicar el `sha256` del recibo fuera de banda (commit, tag anotado
  o CI) y comparar. Todo paquete emitido lleva este límite escrito dentro.
- **`E8 → Λ24` y el presupuesto PQC no son una sola cadena matemática.**
  Comparten método (certificado entero exacto + verificador offline +
  fail-closed), no objetos. Presentarlos como un único teorema es el flanco más
  fácil de atacar en una discusión pública; conviene mantener dos artefactos:
  la nota matemática y la herramienta de auditoría.

## 5. Reproducción

```
python3 -B auditar_reticulo_pqc.py                     # presets NIST, RC 0
python3 -B auditar_reticulo_pqc.py --verificar AUDITORIA_PQC.json
python3 -B auditar_reticulo_pqc.py --paquete-b2b /tmp/pkg
python3 -B auditar_reticulo_pqc.py --verificar-paquete /tmp/pkg
python3 -B -m pytest tests/test_auditor_reticulo_pqc.py -q
```

El paquete B2B (`AUDITORIA_PQC.json`, `INFORME_AUDITORIA_PQC.md`,
`MANIFIESTO_B2B.json`) es determinista: sin reloj, sin rutas absolutas, con
rutas relativas ordenadas y comparación byte a byte.

## 6. Pendiente antes de publicar

- `LICENSE` añadido en la raíz (MIT, 2026), en línea con lo que declara
  `.zenodo.json`.
- `docs/` y `.zenodo.json` son preparación local; no se publican hasta después
  del lunes.

## 7. `H_PQC_3` — del anillo negacíclico a la NTT incompleta

`H_UNI_177`/`H_UNI_178` viven en el retículo; el auditor vive en el anillo
`F_q[X]/(X^n+1)`. El puente exacto entre ambos es la factorización de
`Φ_{2n}(X) = X^n + 1`. Para `n = 2^k` y `q` primo,

```
X^n + 1 = producto de phi(2n)/ord irreducibles, todos de grado ord,
ord := ord_{2n}(q) = min { k >= 1 : q^k = 1 mod 2n }.
```

El auditor lo certifica sin exponentes gigantes: como `X^n ≡ -1`, se tiene
`X^(q^d) ≡ (-1)^(m//n) X^(m mod n)` con `m = q^d mod 2n`, y los dos `mcd`

```
deg mcd(X^n+1, X^q - X)      = numero de factores lineales,
deg mcd(X^n+1, X^(q^2) - X)  = grados 1 o 2 acumulados,
```

se calculan por Euclides exacto en `F_q[X]`. Resultado para los presets:

| esquema | q | n | ord_{2n}(q) | factores | grado | raíz 2n | NTT |
| --- | --- | --- | --- | --- | --- | --- | --- |
| ML-KEM-512/768/1024 | 3329 | 256 | 2 | 128 | 2 | no | incompleta |
| ML-DSA-44/65/87 | 8380417 | 256 | 1 | 256 | 1 | sí | completa |
| Falcon-512 | 12289 | 512 | 1 | 512 | 1 | sí | completa |
| Falcon-1024 | 12289 | 1024 | 1 | 1024 | 1 | sí | completa |

Lectura exacta:

1. **La NTT incompleta de ML-KEM es de grado 2, no una aproximación.**
   `q = 3329 ≡ 257 (mod 512)`, luego `ord_{512}(q) = 2`, no hay raíz
   `512`-ésima primitiva y los `256` coeficientes se parten en exactamente
   `128` bloques cuadráticos. Es el mismo entero que usa FIPS 203; aquí sale
   de `q mod 2n` sin tabla externa.
2. **ML-DSA y Falcon sí tienen NTT completa** (`q ≡ 1 mod 2n`): `256`/`512`/
   `1024` factores lineales y raíz primitiva. La diferencia entre familias es
   un único orden multiplicativo.
3. **Fail-closed.** Si `q` no es primo o `n` no es potencia de dos, el bloque
   `anillo` no opina: emite una comprobación de categoría `entrada` y el
   recibo queda `INDETERMINADO` (RC 2). No se extrapola el teorema fuera de
   sus hipótesis.
4. **Lo que no se sostiene.** Este resultado no dice nada sobre seguridad ni
   sobre la dureza de MLWE/MLWR; sólo fija la estructura algebraica de la
   representación. Presentarlo como un ataque sería el error fácil.

El diagnóstico queda dentro del sello `sha256` del recibo y del paquete B2B
(`entrada.margenes[*].anillo`), junto a `H_PQC_1`/`H_PQC_2`.

## 8. Densidad y dirección del pegado (`H_UNI_179`, sellado en `v0.45.0`)

> Esta sección entra en el recibo `v0.45.0`. La construcción positiva de
> Leech se certifica en la sección 9 (`H_UNI_181`).

La densidad no se mide con el `det` del corpus: ese `det` es el **covolumen**
`V` (determinante de una base), y `det(Gram) = V²`. Con norma mínima al
cuadrado `m` (convención: `turyn.minimo = 8`) y `n` entero positivo,

```
delta_c    = (sqrt(m)/2)^n / V = m^(n/2) / (2^n * V)      (n par)
delta_c²   = m^n / (4^n * V²)                            (cualquier n)
```

La segunda forma es la que se compara con las cotas; no requiere extraer
raíces y es exacta en `int`/`Fraction`. El error que produce `4` para `Λ` es
usar `V` en el hueco de `V²`: `m^n/(4^n V)` no es una densidad.

### 8.1 Tabla de densidades verificadas

| objeto | n | m | V | `det(Gram)` | `delta_c²` | cota `delta_c²` |
| --- | --- | --- | --- | --- | --- | --- |
| `A1` | 1 | 1 | 1 | 1 | 1/4 | 1/4 exacta |
| `A2` | 2 | 2 | √3 | 3 | 1/12 | 1/12 exacta |
| `FCC`/`D3` | 3 | 2 | 2 | 4 | 1/32 | 1/32 exacta |
| `D4` | 4 | 2 | 2 | 4 | 1/64 | 1/64 exacta |
| `E8` | 8 | 2 | 1 | 1 | 1/256 | 1/256 exacta |
| `L = √2 E8` | 8 | 4 | 16 | 256 | 1/256 | 1/256 exacta |
| `L³` | 24 | 4 | 2¹² | 2²⁴ | 2⁻²⁴ | 1 exacta |
| `Λ` (`H_UNI_178`) | 24 | 8 | 2²² | 2⁴⁴ | **2⁻²⁰** | 1 exacta |
| Leech | 24 | 4 | 1 | 1 | 1 | 1 exacta |
| imposible | 24 | 8 | 2¹¹ | 2²² | **4** | 1 exacta → RC 2 |

`Λ` es válido y disperso (`2⁻²⁰ ≤ 1`); el par `(24, 8, 2¹¹)` viola la cota y
el falsificador lo rechaza con `RC 2`. Las cotas son óptimas entre retículos
en `n = 1, 2, 4` y entre todos los empaquetados en `n = 3, 8, 24` (Gauss/Hales,
Viazovska, Cohn–Kumar–Viazovska). Para `n ∉ {1,2,3,4,8,24}` se usa la cota de
Blichfeldt sobre la densidad de empaquetamiento,

```
Delta <= (n+2)/2 * 2^(-n/2),
```

convertida a `delta_c²` con `π > 157/50`; es válida pero no óptima, por eso las
dimensiones conocidas usan siempre su cota exacta.

### 8.2 HNF 24×24 sin `dim_h`

En coordenadas de `L³`, `Λ = {c ∈ Z²⁴ : A c ≡ 0 (mod 2)}`, con `A` de rango
`10` sobre `F2`. El núcleo tiene `14` generadores; junto con `2e_i`
(`i = 1..24`) genera `Λ`. La HNF de esos `38` generadores en `Z²⁴` tiene
`det = 2¹⁰`; al multiplicar por `det(L)³ = 2¹²`, `covol(Λ) = 2²²`. La HNF
física 24×24 (vectores en `R²⁴`) confirma directamente `det = 2²²`. Esta ruta
no usa `dim_h = 6` y coincide con el recibo sellado.

### 8.3 Norma 12: `13 056 + 2 304 = 15 360`

El campo `turyn.norma12 = 13 056` del recibo sellado cuenta **solo** los
vectores de tipo `(4,4,4)` (tres raíces). La capa completa de norma `12` en
`Λ` tiene además `2 304` vectores de tipo `(8,4,0)`:

* `768` por cada par de bloques `(x,y)`, `(x,z)`, `(y,z)`;
* `768 = 384 + 384`, los dos órdenes de `(8,4)` en el par;
* total: `13 056 + 2 304 = 15 360`.

No hay vectores de tipo `(12,0,0)`: si `x ∈ 2L` y `norma(x) = 12`, entonces
`x/2 ∈ L` tendría norma `3`, y la serie theta de `L = √2 E8` no tiene norma
`3`. El campo sellado `turyn.norma12 = 13 056` **no se modifica**; el desglose
se publica como diagnóstico aditivo (`diagnostico_norma12`).

### 8.4 Reproducción de esta sección

```
python3 -B -m pytest tests/test_densidad_reticulo.py tests/test_turyn_leech.py -q
python3 -B - <<'PY'
import sys
sys.path.insert(0, "src")
from puente_unificado import turyn_leech as tl
print(tl.diagnostico_hnf())
print(tl.diagnostico_norma12())
print(tl.tabla_densidades_reticulo())
PY
```

El módulo `src/puente_unificado/densidad_reticulo.py` contiene el falsificador
puro; `turyn_leech.py` lo expone y conecta `diagnostico_hnf` y
`diagnostico_norma12`. `construir_densidad_reticulo()` publica la tabla y la
ley `H_UNI_179` dentro del recibo `v0.45.0`.

## 9. `H_UNI_180` y `H_UNI_181` — obstrucción del trío y Leech positivo

### 9.1 `H_UNI_180`: la partición `136/120` y el criterio de pegado

`L/2L` tiene `256` cosets y se parte exactamente en

| clase | cosets | peso | vectores |
| --- | --- | --- | --- |
| cero | `1` | `0` | `1` |
| marcos (norma `8`) | `135` | `8` | `2 160` |
| raíces (norma `4`) | `120` | `4` | `240` |

La forma `q` toma solo `0` y `4`, la bilineal `b` tiene rango `8` y
`q(x+y) = q(x) + q(y) + 4 b(x,y) (mod 8)`. Si `Γ = L³ + (1/2)C` es un
superretículo par de índice `2¹²`, entonces `C ⊂ (L/2L)³` es totalmente
singular (`q|C = 0`) y **todo** `c ≠ 0` debe tener peso `≥ 16`; los pesos
`4, 8, 12` son inadmisibles. Hay `1 869 165` tuplas inadmisibles y
`14 908 050` admisibles.

### 9.2 `H_UNI_181-B`: `G_24` no puede ser el cociente `C` alineado

El código de Golay binario extendido `G_24` se construye desde el código QR de
longitud `23`: es `[24, 12, 8]`, autodual, con distribución
`1 + 759 q⁸ + 2576 q¹² + 759 q¹⁶ + q²⁴`. Con el agrupamiento canónico `3 × 8`
produce **`9` palabras de peso `8`** (patrón raíz–cero–raíz) y **`464` de
peso `12`**; el levantamiento tendría norma `2`. Más aún, si los tres bloques
son un trio de octads (`3 795` trios), cada octad es una palabra soportada en
un solo bloque y su peso es `4` u `8`, nunca `≥ 16`. Por tanto `G_24` no
sirve como `C` alineado con un trio. La construcción positiva usa otro
código, descrito en 9.3.

### 9.3 `H_UNI_181-A`: construcción positiva de Leech

El giro `φ` de orden `3` sobre `L/2L` no es una isometría: manda `120` raíces
a norma `4` y `120` a norma `8`. El código diagonal

```
D = {(x, φ(x), φ²(x)) : x ∈ L/2L}
```

tiene dimensión `8`, `q|D = 0`, y pesos `16` (`180` clases) y `24` (`75`).
Una extensión explícita de dimensión `4` en `D^⊥/D`,

```
E = span{0xB7D, 0x14A8, 0x62A3, 0xA3C1},
```

tiene sus `15` clases no nulas de peso `16`. Entonces

```
C = D + E,   dim C = 12,   q|C = 0,   min w(c) = 16,
```

con reparto `2 925` clases de peso `16` y `1 170` de peso `24` (total
`4 095`). El retículo `Γ = L³ + (1/2)C` es entero, par, de covolumen `1` y
mínimo `4`; su capa mínima es

```
195 840 vectores de pegamento de norma 4
+    720 raíces de L³
= 196 560 vectores de norma 4.
```

El desglose estándar de las tres formas de Leech es
`1 104 + 97 152 + 98 304 = 196 560`. Sobre `2Γ`, `det(2Γ) = 2²⁴`; la Gram de
`Γ` es entera, de diagonal par, determinante `1` y diagonal mínima `4`. La
densidad es `δ_c² = 4²⁴/(4²⁴ · 1²) = 1` (`RC 0`, cota exacta de Leech). Por
unicidad del retículo de Leech, `Γ = Λ24`.

### 9.4 Reproducción del cierre

```
python3 -B -m pytest tests/test_densidad_reticulo.py tests/test_particion_l2.py \
  tests/test_turyn_leech.py tests/test_golay_leech.py \
  tests/test_auditor_reticulo_pqc.py -q
python3 -B puente.py --self-test
python3 -B puente.py --verificar RECIBO_UNIFICADO_CORPUS.json
python3 -B verificar_unificacion_autonomo.py RECIBO_UNIFICADO_CORPUS.json
```

El cierre es local: no se ejecuta `git push` y la difusión externa sigue
congelada hasta después del lanzamiento en HN.