# Nota técnica: `E8 → Λ24` de Turyn y presupuesto de acarreos PQC

> **No publicar antes del lunes.** Documento local de trabajo: la difusión
> externa está congelada hasta después del lanzamiento en HN. No se ha hecho
> `git push` ni se ha enviado nada a Zenodo.

Estado: `v0.44.0` (`1a674c4`) + auditor PQC `1.1.0` (`H_UNI_179`/`H_UNI_180`).
Herramienta: `auditar_reticulo_pqc.py`. Verificación: `--verificar` y
`--verificar-paquete` en RC 0; `pytest tests/test_auditor_reticulo_pqc.py`
(32 pruebas).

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

## 2. `H_UNI_179` — el desfase es un lema, no un dato empírico

Al encadenar `k` productos sin reducción intermedia, el crecimiento en bits no
se amplifica: como `bit_length(y) = floor(log2 y) + 1`,

```
desfase(k) := bits(k·C) − bits(C) − floor(log2 k) ∈ {0, 1}
```

y vale exactamente `0` cuando `k` es potencia de dos. No hay un segundo acarreo:
el coste es multiplicativo y exacto. Por eso `k_max = floor((2^(w-1)-1)/C)` es
una frontera **exacta**, no una estimación: en `k_max` cabe y en `k_max + 1`
desborda (comprobado por envolvente en complemento a dos, no por muestreo).

## 3. `H_UNI_180` — dominio `×` residuo: la tabla que importa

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

- Falta `LICENSE` en la raíz: `.zenodo.json` declara MIT, pero el archivo no
  existe todavía. Decidir y añadirlo (o cambiar la declaración).
- `docs/` y `.zenodo.json` son preparación local; no se publican hasta después
  del lunes.
