#!/usr/bin/env python3
"""Verificador autonomo del recibo unificado (solo biblioteca estandar).

Uso::

    python3 -B verificar_unificacion_autonomo.py [ruta]

Comprueba, sin importar el paquete:

1. Que el JSON sea canonico y que el sello SHA-256 se recomponga.
2. El esquema, la version y las tres instancias canonicas.
3. Que cada instancia tenga las seis lentes y que sus banderas de
   obstruccion coincidan entre si y con ``frustrada``.
4. Que las afirmaciones de consistencia esten todas marcadas como ciertas.
5. Ausencia de ``float`` y de rutas locales en el texto del recibo.
6. El bloque ``orden_superior`` (v0.2.0): testigos RP^2, Borromeo y
   ternario, y las tres leyes cruzadas ``H_UNI_5``-``H_UNI_7``.
7. El bloque ``torre_obstruccion`` (v0.3.0): complejo de consistencia,
   polinomio de Mobius y las leyes ``H_UNI_8``-``H_UNI_12``.

No re-deriva las matematicas: eso lo hace ``puente.py --verificar``.  Este
script prueba integridad, forma y coherencia interna con un unico archivo.
"""

import hashlib
import json
import os
import sys

ESQUEMA = "RECIBO_UNIFICADO_CORPUS"
VERSION = "0.3.0"
INSTANCIAS = ["arbol_abierto", "ciclo_3_frustrado", "ciclo_4_consistente"]
LENTES = [
    "algebra_fp",
    "bellman",
    "cohomologia",
    "frontera_entera",
    "juegos",
    "stokes",
]


def canonico(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"),
                      ensure_ascii=True)


def sello_valido(recibo):
    if not isinstance(recibo, dict) or "sha256" not in recibo:
        return False
    cuerpo = {k: v for k, v in recibo.items() if k != "sha256"}
    return hashlib.sha256(canonico(cuerpo).encode("utf-8")).hexdigest() == \
        recibo["sha256"]


def _tiene_float(obj):
    if isinstance(obj, bool):
        return False
    if isinstance(obj, float):
        return True
    if isinstance(obj, dict):
        return any(_tiene_float(v) for v in obj.values())
    if isinstance(obj, (list, tuple)):
        return any(_tiene_float(v) for v in obj)
    return False


def _tiene_ruta(obj):
    if isinstance(obj, str):
        marcas = ("/" + "Users/", "/" + "home/", "$" + "HOME")
        return any(m in obj for m in marcas)
    if isinstance(obj, dict):
        return any(_tiene_ruta(v) for v in obj.values())
    if isinstance(obj, (list, tuple)):
        return any(_tiene_ruta(v) for v in obj)
    return False


def verificar(recibo):
    comprobaciones = []

    def check(nombre, ok, detalle=None):
        comprobaciones.append((nombre, bool(ok), detalle))

    check("esquema", recibo.get("esquema") == ESQUEMA, recibo.get("esquema"))
    check("version", recibo.get("version") == VERSION, recibo.get("version"))
    check("sello_sha256", sello_valido(recibo), recibo.get("sha256"))
    check("sin_float", not _tiene_float(recibo))
    check("sin_rutas_locales", not _tiene_ruta(recibo))

    instancias = recibo.get("instancias", {})
    check("instancias", sorted(instancias) == INSTANCIAS, sorted(instancias))

    for clave in INSTANCIAS:
        datos = instancias.get(clave, {})
        lentes = datos.get("lentes", {})
        check("%s: seis_lentes" % clave, sorted(lentes) == LENTES,
              sorted(lentes))
        banderas = datos.get("obstruccion_por_lente", {})
        check("%s: banderas" % clave, sorted(banderas) == LENTES,
              sorted(banderas))
        coherentes = len(set(banderas.values())) == 1
        check("%s: lentes_coherentes" % clave, coherentes, banderas)
        check("%s: obstruccion_igual_a_frustrada" % clave,
              banderas.get("cohomologia") == datos.get("frustrada"),
              (banderas.get("cohomologia"), datos.get("frustrada")))

    orden = recibo.get("orden_superior")
    check("orden_superior_presente", isinstance(orden, dict), type(orden).__name__)
    if not isinstance(orden, dict):
        orden = {}
    rp2 = orden.get("rp2", {})
    check("rp2_d_cuadrado_cero", rp2.get("d1_d2_cero") is True)
    check("rp2_betti_Q", rp2.get("betti_Q") == [1, 0, 0], rp2.get("betti_Q"))
    check("rp2_betti_F2", rp2.get("betti_F2") == [1, 1, 1], rp2.get("betti_F2"))
    check("rp2_copa_no_nula", rp2.get("copa_no_nula") is True)
    check("rp2_no_orientable", rp2.get("orientable") is False)
    check("rp2_nucleo_entero_trivial",
          rp2.get("nucleo_entero_trivial") is True)
    check("rp2_residuo_mod2_una_cara",
          isinstance(rp2.get("copa_residuo_mod2"), list)
          and sum(rp2["copa_residuo_mod2"]) == 1)

    borromeo = orden.get("borromeo", {})
    check("borromeo_dim_H", borromeo.get("dim_H") == [1, 3, 8, 12, 8, 3, 1],
          borromeo.get("dim_H"))
    check("borromeo_d_cuadrado_cero", borromeo.get("d_cuadrado_cero") is True)
    check("borromeo_pares_exactos", borromeo.get("pares_todos_exactos") is True)
    check("borromeo_massey_definido", borromeo.get("massey_definido") is True)
    check("borromeo_massey_no_nulo", borromeo.get("massey_no_nulo") is True)
    check("borromeo_massey_grado_2", borromeo.get("massey_grado") == 2)
    check("borromeo_massey_sin_indeterminacion",
          borromeo.get("massey_en_indeterminacion") is False)

    ternario = orden.get("ternario", {})
    check("ternario_smith", ternario.get("invariantes_smith") == [1, 1, 1, 3],
          ternario.get("invariantes_smith"))
    check("ternario_torsion_3", ternario.get("orden_torsion") == 3)
    check("ternario_delta_2", ternario.get("delta_global") == 2)
    check("ternario_sin_solucion_entera",
          ternario.get("tiene_solucion_entera") is False)
    check("ternario_propios_consistentes",
          ternario.get("todos_subconjuntos_propios_consistentes") is True)
    check("ternario_aridad_3", ternario.get("aridad_maxima") == 3)
    check("ternario_orden", ternario.get("orden_obstruccion") == "ternario")
    check("ternario_relajacion_unica",
          ternario.get("relajacion_unica_no_entera") is True)

    leyes = orden.get("leyes", {})
    check("leyes_todas", leyes.get("todas") is True)
    for nombre in ("H_UNI_5", "H_UNI_6", "H_UNI_7"):
        ley = leyes.get(nombre, {})
        check("%s: se_cumple" % nombre, ley.get("se_cumple") is True)
        check("%s: etiqueta" % nombre, ley.get("nombre") == nombre)

    torre = recibo.get("torre_obstruccion")
    check("torre_obstruccion_presente", isinstance(torre, dict),
          type(torre).__name__)
    if not isinstance(torre, dict):
        torre = {}
    testigos = torre.get("testigos", {})
    esperados = {
        "ciclo_3_frustrado", "ciclo_4_consistente", "arbol_abierto",
        "hipergrafo_ternario",
    }
    check("torre_cuatro_testigos", set(testigos) == esperados,
          sorted(testigos))
    for clave in sorted(esperados):
        t = testigos.get(clave, {})
        n = t.get("vertices")
        pol = t.get("polinomio", {})
        alg = t.get("algebraico", {})
        top = t.get("topologico", {})
        betti = top.get("betti", [])
        check("%s: torre_orden" % clave,
              isinstance(n, int) and pol.get("grado") == t.get("orden"),
              (pol.get("grado"), t.get("orden")))
        check("%s: torre_dof" % clave,
              alg.get("dof") is not None and top.get("dof") is not None
              and alg.get("dof") + top.get("dof") == 1,
              (alg.get("dof"), top.get("dof")))
        check("%s: torre_dof_topologico" % clave,
              isinstance(n, int) and len(betti) == n
              and top.get("dof") == (betti[n - 2] if n >= 2 else 0),
              betti)
        check("%s: torre_mobius_euler" % clave,
              t.get("mobius_euler", {}).get("coinciden") is True)
        check("%s: torre_polinomio_1" % clave,
              pol.get("evaluacion_1")
              == (0 if t.get("obstruccion") else 1),
              pol.get("evaluacion_1"))

    c3t = testigos.get("ciclo_3_frustrado", {})
    check("torre_C3_f_vector",
          c3t.get("topologico", {}).get("f_vector") == [3, 3, 0])
    check("torre_C3_betti",
          c3t.get("topologico", {}).get("betti") == [1, 1, 0])
    check("torre_C3_orden_3", c3t.get("orden") == 3)
    check("torre_C3_polinomio",
          c3t.get("polinomio", {}).get("coeficientes") == [1, 0, 0, -1])
    c4t = testigos.get("ciclo_4_consistente", {})
    check("torre_C4_simplex",
          c4t.get("topologico", {}).get("es_simplex_completo") is True)
    check("torre_C4_polinomio_constante",
          c4t.get("polinomio", {}).get("coeficientes") == [1, 0, 0, 0, 0])
    tt = testigos.get("hipergrafo_ternario", {})
    check("torre_ternario_f_vector",
          tt.get("topologico", {}).get("f_vector") == [4, 6, 4, 0])
    check("torre_ternario_betti",
          tt.get("topologico", {}).get("betti") == [1, 0, 1, 0])
    check("torre_ternario_orden_4", tt.get("orden") == 4)
    check("torre_ternario_umbral_3", tt.get("umbral_aridad") == 3)
    check("torre_ternario_polinomio",
          tt.get("polinomio", {}).get("coeficientes") == [1, 0, 0, 0, -1])

    leyes_torre = torre.get("leyes", {})
    check("torre_leyes_todas", leyes_torre.get("todas") is True)
    for nombre in ("H_UNI_8", "H_UNI_9", "H_UNI_10", "H_UNI_11", "H_UNI_12"):
        ley = leyes_torre.get(nombre, {})
        check("%s: se_cumple" % nombre, ley.get("se_cumple") is True)
        check("%s: etiqueta" % nombre, ley.get("nombre") == nombre)

    consistencia = recibo.get("consistencia", {})
    afirmaciones = consistencia.get("afirmaciones", [])
    check("consistencia_todas", consistencia.get("todas") is True)
    for afirmacion in afirmaciones:
        check("afirmacion: " + str(afirmacion.get("afirmacion")),
              afirmacion.get("se_cumple") is True)
    check("afirmaciones_no_vacias", len(afirmaciones) > 0, len(afirmaciones))

    return comprobaciones


def main(argv):
    ruta = argv[1] if len(argv) > 1 else os.path.join(
        os.path.dirname(os.path.abspath(__file__)),
        "RECIBO_UNIFICADO_CORPUS.json",
    )
    if not os.path.exists(ruta):
        print("no existe el recibo: %s" % (ruta,))
        return 2
    with open(ruta, "r", encoding="utf-8") as fh:
        recibo = json.load(fh)
    comprobaciones = verificar(recibo)
    fallidas = [c for c in comprobaciones if not c[1]]
    for nombre, ok, detalle in comprobaciones:
        if not ok:
            print("FALLA: %s (%r)" % (nombre, detalle))
    print("verificador autonomo: %s (%d comprobaciones, %d fallidas)"
          % ("OK" if not fallidas else "FALLO", len(comprobaciones),
             len(fallidas)))
    return 0 if not fallidas else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
