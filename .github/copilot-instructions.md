# Instrucciones de Copilot — puente-unificado-obstruccion

- Este repositorio implementa un puente matemático unificado con cálculos exactos, recibo determinista y verificador autónomo independiente.
- Preserva la separación entre teoría, implementación, pruebas, recibo generado y verificador autónomo. No conviertas una afirmación de README en un resultado sin una prueba o comando reproducible.
- Mantén la aritmética exacta y evita `float`, reloj, red, dependencias innecesarias y rutas locales en artefactos publicados.
- Antes de editar, identifica el módulo y la lente matemática afectada; revisa las pruebas cercanas y el contrato de `puente.py`.
- Validación focalizada: `python3 -B -m unittest discover -s tests`, `python3 -B puente.py --self-test`, `python3 -B puente.py --verificar RECIBO_UNIFICADO_CORPUS.json` y, cuando corresponda, `python3 -B verificar_unificacion_autonomo.py RECIBO_UNIFICADO_CORPUS.json`.
- No modifiques directamente recibos generados para hacer pasar un verificador: cambia la fuente, regenera y revisa el diff.
- Una mutación debe ser detectada por `python3 -B puente.py --mutacion`; no confundas ese fallo intencional con una regresión.

## Reglas operativas adicionales

- **Aritmética y entorno.** Ejecuta siempre `python3 -B`. En runtime, cero dependencias externas: sólo biblioteca estándar y los ayudantes del paquete. Usa `int` y `Fraction` exactos; prohibido `float`, `math.sqrt` y cualquier aproximación en verificaciones o recibos.
- **Covolumen vs. determinante de Gram.** En este corpus el `det` publicado (`tl_det_l`, `tl_turyn_det`, etc.) es el **covolumen** `V` (determinante de una base), con `V**2 == det(Gram)`. No los intercambies: para `L` (v0.44.0), `V = 16` y `det(Gram) = 256`.
- **Densidad de centro.** Con norma mínima al cuadrado `m`, `delta_c = m**(n/2) / (2**n * V)` (n par). La densidad de empaquetamiento es `V_n * delta_c`, no `delta_c`. No uses `m**n / (4**n * V)`: con `Lambda` (n=24, m=8, V=2**22) da `4`, que no es una densidad. `Lambda` tiene `delta_c = 1/1024` y es válido y disperso. `H_UNI_178` no es Leech por dirección: es un **subretículo** de `L**3` de índice `2**10`; Leech exigiría un **superretículo** de `L**3` de índice `2**12`.
- **Cotas de densidad.** Sólo se citan cotas exactas en `n=8` (`delta_c <= 1/16`, E8, Viazovska 2016) y `n=24` (`delta_c <= 1`, Leech, Cohn–Kumar 2009). Para otras dimensiones no se inventa `delta_max`: `dentro_de_cota` devuelve `None`.
- **Espacios de nombres.** `H_UNI_*` está reservado al corpus unificado (`puente.py` / `verificar_unificacion_autonomo.py`; hoy en `H_UNI_178`). `H_PQC_*` está reservado al auditor `auditar_reticulo_pqc.py` (`H_PQC_1`, `H_PQC_2`, `H_PQC_3`). No mezcles numeraciones entre ambos frentes.
- **Contratos fail-closed.** Auditor PQC: `RC 0` verificado, `RC 1` rechazado (alteración o discrepancia de sello), `RC 2` indeterminado (entrada incompleta, `q` no primo, `n` no potencia de dos o `--strict` violado). Corpus: `RC 0` verificado, `RC 1` fallo. JSON canónico, claves ordenadas, sin timestamps, sin rutas absolutas.
- **Recibos generados.** No edites a mano `RECIBO_UNIFICADO_CORPUS.json` (gitignored) ni `AUDITORIA_PQC.json`; cambia la fuente, regenera y verifica. No los commitees salvo instrucción expresa.
- **Validación.** Para cambios del auditor: `pytest tests/test_auditor_reticulo_pqc.py tests/test_densidad_reticulo.py -q` y `--verificar`/`--verificar-paquete` en `RC 0`. La suite completa del corpus tarda ~100 min: ejecútala sólo en cortes de versión mayores, no para cambios locales de documentación o del auditor.
- **Higiene Git.** Commits locales por ruta explícita (`git add <ruta> ...`), nunca `git add -A`. Prohibido `git push` y cualquier difusión externa (Zenodo, redes, correo) sin instrucción expresa; la difusión sigue congelada hasta después del lunes.
- **Licencia.** `LICENSE` es MIT (2026) y debe coincidir con `.zenodo.json`.
