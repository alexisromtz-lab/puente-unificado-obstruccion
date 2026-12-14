"""Verificador del recibo unificado.

Dos niveles, deliberadamente separados:

* ``verificar_estructura``: no recalcula matematicas; comprueba el sello
  SHA-256, el esquema, la ausencia de ``float`` y de rutas locales, y la
  coherencia booleana entre lentes.
* ``verificar_por_recomputo``: reconstruye el recibo desde la familia
  canonica y exige igualdad byte a byte del JSON canonico.  Es la prueba
  fuerte: el recibo no puede contener un dato que el codigo no produzca.

``self_test`` demuestra las identidades matematicas de las seis lentes sin
depender del recibo.
"""

from fractions import Fraction

from .exacto import (
    contiene_float,
    contiene_ruta_absoluta,
    fstr,
    json_canonico,
    verificar_sello,
    sha256_texto,
)
from .recibo import ESQUEMA, construir_recibo
from . import __version__
from .sistema import familia, juego_capacidad


def _comprobacion(nombre, se_cumple, detalle=None):
    return {
        "comprobacion": nombre,
        "se_cumple": bool(se_cumple),
        "detalle": detalle,
    }


def _estructura_orden_superior(bloque):
    """Comprueba las claves del bloque ``orden_superior`` (v0.2.0)."""
    if not isinstance(bloque, dict):
        return [_comprobacion("orden_superior_presente", False, None)]
    comprobaciones = [_comprobacion("orden_superior_presente", True)]
    rp2 = bloque.get("rp2", {})
    comprobaciones.append(_comprobacion(
        "rp2_d_cuadrado_cero", rp2.get("d1_d2_cero") is True))
    comprobaciones.append(_comprobacion(
        "rp2_betti_Q_1_0_0", rp2.get("betti_Q") == [1, 0, 0],
        rp2.get("betti_Q")))
    comprobaciones.append(_comprobacion(
        "rp2_betti_F2_1_1_1", rp2.get("betti_F2") == [1, 1, 1],
        rp2.get("betti_F2")))
    comprobaciones.append(_comprobacion(
        "rp2_copa_no_nula", rp2.get("copa_no_nula") is True))
    comprobaciones.append(_comprobacion(
        "rp2_no_orientable", rp2.get("orientable") is False))
    comprobaciones.append(_comprobacion(
        "rp2_nucleo_entero_trivial", rp2.get("nucleo_entero_trivial") is True))

    borromeo = bloque.get("borromeo", {})
    comprobaciones.append(_comprobacion(
        "borromeo_d_cuadrado_cero", borromeo.get("d_cuadrado_cero") is True))
    comprobaciones.append(_comprobacion(
        "borromeo_dim_H", borromeo.get("dim_H") == [1, 3, 8, 12, 8, 3, 1],
        borromeo.get("dim_H")))
    comprobaciones.append(_comprobacion(
        "borromeo_pares_exactos", borromeo.get("pares_todos_exactos") is True))
    comprobaciones.append(_comprobacion(
        "borromeo_massey_definido", borromeo.get("massey_definido") is True))
    comprobaciones.append(_comprobacion(
        "borromeo_massey_no_nulo", borromeo.get("massey_no_nulo") is True))
    comprobaciones.append(_comprobacion(
        "borromeo_massey_grado_2", borromeo.get("massey_grado") == 2))

    ternario = bloque.get("ternario", {})
    comprobaciones.append(_comprobacion(
        "ternario_smith_1_1_1_3",
        ternario.get("invariantes_smith") == [1, 1, 1, 3],
        ternario.get("invariantes_smith")))
    comprobaciones.append(_comprobacion(
        "ternario_torsion_3", ternario.get("orden_torsion") == 3))
    comprobaciones.append(_comprobacion(
        "ternario_sin_solucion_entera",
        ternario.get("tiene_solucion_entera") is False))
    comprobaciones.append(_comprobacion(
        "ternario_propios_consistentes",
        ternario.get("todos_subconjuntos_propios_consistentes") is True))
    comprobaciones.append(_comprobacion(
        "ternario_aridad_3", ternario.get("aridad_maxima") == 3))
    comprobaciones.append(_comprobacion(
        "ternario_orden", ternario.get("orden_obstruccion") == "ternario"))

    leyes = bloque.get("leyes", {})
    comprobaciones.append(_comprobacion(
        "leyes_todas", leyes.get("todas") is True))
    for nombre in ("H_UNI_5", "H_UNI_6", "H_UNI_7"):
        ley = leyes.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s_se_cumple" % nombre, ley.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s_etiqueta" % nombre, ley.get("nombre") == nombre))
    return comprobaciones


def _estructura_torre(bloque):
    """Comprueba las claves del bloque ``torre_obstruccion`` (v0.3.0)."""
    if not isinstance(bloque, dict):
        return [_comprobacion("torre_obstruccion_presente", False, None)]
    comprobaciones = [_comprobacion("torre_obstruccion_presente", True)]
    testigos = bloque.get("testigos", {})
    esperados = {
        "ciclo_3_frustrado", "ciclo_4_consistente", "arbol_abierto",
        "hipergrafo_ternario",
    }
    comprobaciones.append(_comprobacion(
        "torre_cuatro_testigos", set(testigos) == esperados,
        sorted(testigos)))
    for clave in sorted(esperados):
        t = testigos.get(clave, {})
        n = t.get("vertices")
        pol = t.get("polinomio", {})
        alg = t.get("algebraico", {})
        top = t.get("topologico", {})
        betti = top.get("betti", [])
        dof_alg = alg.get("dof")
        dof_top = top.get("dof")
        comprobaciones.append(_comprobacion(
            "%s: torre_orden_polinomio" % clave,
            isinstance(n, int) and pol.get("grado") == t.get("orden"),
            (pol.get("grado"), t.get("orden"))))
        comprobaciones.append(_comprobacion(
            "%s: torre_conserva_dof" % clave,
            isinstance(dof_alg, int) and isinstance(dof_top, int)
            and dof_alg + dof_top == 1,
            (dof_alg, dof_top)))
        comprobaciones.append(_comprobacion(
            "%s: torre_dof_topologico_en_grado_n_2" % clave,
            isinstance(n, int) and len(betti) == n
            and dof_top == (betti[n - 2] if n >= 2 else 0),
            betti))
        comprobaciones.append(_comprobacion(
            "%s: torre_mobius_euler" % clave,
            t.get("mobius_euler", {}).get("coinciden") is True,
            t.get("mobius_euler")))
        comprobaciones.append(_comprobacion(
            "%s: torre_polinomio_1" % clave,
            pol.get("evaluacion_1") == (0 if t.get("obstruccion") else 1),
            pol.get("evaluacion_1")))
    leyes = bloque.get("leyes", {})
    comprobaciones.append(_comprobacion(
        "torre_leyes_todas", leyes.get("todas") is True))
    for nombre in ("H_UNI_8", "H_UNI_9", "H_UNI_10", "H_UNI_11", "H_UNI_12"):
        ley = leyes.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s_se_cumple" % nombre, ley.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s_etiqueta" % nombre, ley.get("nombre") == nombre))
    return comprobaciones


def _estructura_persistencia(bloque):
    """Comprueba las claves del bloque ``persistencia_consistencia`` (v0.4.0)."""
    if not isinstance(bloque, dict):
        return [_comprobacion("persistencia_consistencia_presente", False, None)]
    comprobaciones = [
        _comprobacion("persistencia_consistencia_presente", True)
    ]
    testigos = bloque.get("testigos", {})
    esperados = {
        "ciclo_3_frustrado", "ciclo_4_consistente", "arbol_abierto",
        "hipergrafo_ternario",
    }
    comprobaciones.append(_comprobacion(
        "persistencia_cuatro_testigos", set(testigos) == esperados,
        sorted(testigos)))
    for clave in sorted(esperados):
        d = testigos.get(clave, {})
        n = d.get("vertices")
        betti = d.get("betti", [])
        esenciales = d.get("esenciales_por_grado", [])
        finitas = d.get("finitas_por_grado", [])
        barras = d.get("barras", [])
        estructura_ok = (
            isinstance(n, int)
            and len(betti) == n
            and len(esenciales) == n
            and len(finitas) == n
            and isinstance(barras, list)
        )
        comprobaciones.append(_comprobacion(
            "%s: persistencia_estructura" % clave, estructura_ok,
            (n, len(betti), len(esenciales), len(finitas))))
        if not estructura_ok:
            continue
        comprobaciones.append(_comprobacion(
            "%s: persistencia_esencial_igual_betti" % clave,
            all(esenciales[i] == betti[i] for i in range(n)),
            (esenciales, betti)))
        comprobaciones.append(_comprobacion(
            "%s: persistencia_dof_suma_esenciales" % clave,
            d.get("dof_topologico") == sum(esenciales[1:]),
            (d.get("dof_topologico"), esenciales)))
        comprobaciones.append(_comprobacion(
            "%s: persistencia_barras_coherentes" % clave,
            all(
                isinstance(b.get("grado"), int)
                and b.get("nacimiento") == b.get("grado") + 1
                and b.get("tipo") in ("finita", "esencial")
                and (
                    (b.get("tipo") == "esencial" and b.get("muerte") is None)
                    or (
                        b.get("tipo") == "finita"
                        and isinstance(b.get("muerte"), int)
                        and b.get("muerte") > b.get("nacimiento")
                    )
                )
                for b in barras
            ),
            len(barras)))
        muertes = [
            b["muerte"] for b in barras
            if b.get("tipo") == "finita" and isinstance(b.get("muerte"), int)
        ]
        comprobaciones.append(_comprobacion(
            "%s: persistencia_max_muerte" % clave,
            d.get("max_muerte_finita") == (max(muertes) if muertes else -1),
            d.get("max_muerte_finita")))
        comprobaciones.append(_comprobacion(
            "%s: persistencia_conteo_barras" % clave,
            len(barras) == sum(finitas) + sum(esenciales),
            (len(barras), sum(finitas), sum(esenciales))))
        if d.get("obstruido"):
            if d.get("uniforme"):
                comprobaciones.append(_comprobacion(
                    "%s: persistencia_obstruccion_en_n_menos_1" % clave,
                    d.get("dof_topologico") == 1
                    and d.get("grado_obstruccion") == n - 2
                    and d.get("nacimiento_obstruccion") == n - 1
                    and d.get("orden_persistente") == n,
                    (d.get("grado_obstruccion"),
                     d.get("nacimiento_obstruccion"),
                     d.get("orden_persistente"))))
            else:
                comprobaciones.append(_comprobacion(
                    "%s: persistencia_obstruccion_no_uniforme" % clave,
                    d.get("dof_topologico") >= 1
                    and (
                        d.get("dof_topologico") != 1
                        or (
                            d.get("grado_obstruccion") is not None
                            and d.get("nacimiento_obstruccion") is not None
                        )
                    ),
                    (d.get("grado_obstruccion"),
                     d.get("nacimiento_obstruccion"))))
        else:
            comprobaciones.append(_comprobacion(
                "%s: persistencia_sin_obstruccion" % clave,
                d.get("dof_topologico") == 0
                and d.get("orden_persistente") == 0
                and d.get("grado_obstruccion") is None
                and d.get("nacimiento_obstruccion") is None,
                (d.get("dof_topologico"), d.get("orden_persistente"))))
    leyes = bloque.get("leyes", {})
    comprobaciones.append(_comprobacion(
        "persistencia_leyes_todas", leyes.get("todas") is True))
    for nombre in ("H_UNI_13", "H_UNI_14", "H_UNI_15", "H_UNI_16"):
        ley = leyes.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s_se_cumple" % nombre, ley.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s_etiqueta" % nombre, ley.get("nombre") == nombre))
    return comprobaciones


def _estructura_dualidad(bloque):
    """Comprueba las claves del bloque ``dualidad_alexander`` (v0.5.0)."""
    if not isinstance(bloque, dict):
        return [_comprobacion("dualidad_alexander_presente", False, None)]
    comprobaciones = [
        _comprobacion("dualidad_alexander_presente", True)
    ]
    testigos = bloque.get("testigos", {})
    esperados = {
        "ciclo_3_frustrado", "ciclo_4_consistente", "arbol_abierto",
        "hipergrafo_ternario", "dos_triangulos",
    }
    comprobaciones.append(_comprobacion(
        "dualidad_cinco_testigos", set(testigos) == esperados,
        sorted(testigos)))
    for clave in sorted(esperados):
        a = testigos.get(clave, {})
        n = a.get("vertices")
        propio = a.get("propio")
        uniforme = a.get("uniforme")
        comp = a.get("complejo", {})
        f_vector = comp.get("f_vector", [])
        betti = comp.get("betti_reducida", [])
        estructura_ok = (
            isinstance(n, int)
            and isinstance(propio, bool)
            and isinstance(uniforme, bool)
            and len(f_vector) == n
            and len(betti) == n + 1
        )
        comprobaciones.append(_comprobacion(
            "%s: dualidad_estructura" % clave, estructura_ok,
            (n, len(f_vector), len(betti))))
        if not estructura_ok:
            continue
        if not propio:
            comprobaciones.append(_comprobacion(
                "%s: dualidad_simplex_completo" % clave,
                a.get("dual") is None
                and a.get("euler") is None
                and a.get("reparacion", {}).get("aplica") is False))
            continue
        dual = a.get("dual", {})
        euler = a.get("euler", {})
        reparacion = a.get("reparacion", {})
        n_dual = dual.get("betti_reducida", [])
        f_dual = dual.get("f_vector", [])
        comprobaciones.append(_comprobacion(
            "%s: dualidad_bloque_dual" % clave,
            isinstance(dual, dict)
            and len(n_dual) == n + 1
            and len(f_dual) == n
            and dual.get("biyeccion_ok") is True
            and len(dual.get("minimales_no_caras", []))
            == len(dual.get("facetas", [])),
            (len(n_dual), len(f_dual), dual.get("biyeccion_ok"))))
        comprobaciones.append(_comprobacion(
            "%s: dualidad_euler" % clave,
            euler.get("se_cumple") is True
            and euler.get("diferencia") == 0
            and euler.get("producto") == euler.get("reducida_K"),
            (euler.get("reducida_K"), euler.get("producto"))))
        if uniforme:
            perdidas = reparacion.get("barras_perdidas", [])
            ganadas = reparacion.get("barras_ganadas", [])
            emp = reparacion.get("emparejamiento", {})
            comprobaciones.append(_comprobacion(
                "%s: dualidad_reparacion_uniforme" % clave,
                reparacion.get("aplica") is True
                and reparacion.get("dof_antes") == 1
                and reparacion.get("dof_despues") == 0
                and reparacion.get("distancia_cuello_botella") is None
                and len(perdidas) == 1
                and perdidas[0].get("tipo") == "esencial"
                and perdidas[0].get("grado") == n - 2
                and perdidas[0].get("nacimiento") == n - 1
                and len(ganadas) == 1
                and ganadas[0].get("tipo") == "finita"
                and ganadas[0].get("grado") == n - 2
                and ganadas[0].get("nacimiento") == n - 1
                and ganadas[0].get("muerte") == n
                and emp.get("completo") is True
                and emp.get("coste_total") == 1,
                (perdidas, ganadas, emp.get("coste_total"))))
        else:
            comprobaciones.append(_comprobacion(
                "%s: dualidad_reparacion_no_uniforme" % clave,
                reparacion.get("aplica") is False))
    leyes = bloque.get("leyes", {})
    comprobaciones.append(_comprobacion(
        "dualidad_leyes_todas", leyes.get("todas") is True))
    for nombre in ("H_UNI_17", "H_UNI_18", "H_UNI_19", "H_UNI_20"):
        ley = leyes.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s_se_cumple" % nombre, ley.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s_etiqueta" % nombre, ley.get("nombre") == nombre))
    contraejemplo = bloque.get("contraejemplo_dos_triangulos", {})
    comprobaciones.append(_comprobacion(
        "dualidad_contraejemplo_dos_triangulos",
        contraejemplo.get("se_cumple") is True
        and contraejemplo.get("dof_inicial") == 1
        and len(contraejemplo.get("minimales_no_caras", [])) == 2
        and all(
            r.get("dof_despues") == 2 and r.get("reduce_dof") is False
            for r in contraejemplo.get("reparaciones", [])
        ),
        contraejemplo.get("dof_inicial")))
    comprobaciones.append(_comprobacion(
        "dualidad_todas", bloque.get("todas") is True))
    return comprobaciones


def _estructura_joins(bloque):
    """Comprueba las claves del bloque ``joins_y_reparacion_secuencial``."""
    if not isinstance(bloque, dict):
        return [_comprobacion("joins_presente", False, None)]
    comprobaciones = [_comprobacion("joins_presente", True)]
    testigos = bloque.get("testigos", {})
    esperados = {
        "c3_join_c3", "c3_join_c4", "c3_join_ternario",
        "ternario_join_ternario", "c4_join_c4", "c3_join_c3_join_c3",
    }
    comprobaciones.append(_comprobacion(
        "joins_seis_testigos", set(testigos) == esperados, sorted(testigos)))
    betti_esperados = {
        "c3_join_c3": [0, 0, 0, 0, 1, 0, 0],
        "c3_join_c4": [0, 0, 0, 0, 0, 0, 0, 0],
        "c3_join_ternario": [0, 0, 0, 0, 0, 1, 0, 0],
        "ternario_join_ternario": [0, 0, 0, 0, 0, 0, 1, 0, 0],
        "c4_join_c4": [0, 0, 0, 0, 0, 0, 0, 0, 0],
        "c3_join_c3_join_c3": [0, 0, 0, 0, 0, 0, 1, 0, 0, 0],
    }
    for clave in sorted(esperados):
        datos = testigos.get(clave, {})
        n = datos.get("vertices")
        beta = datos.get("betti_reducida", [])
        comprobaciones.append(_comprobacion(
            "%s: join_vertices" % clave, isinstance(n, int) and n > 0, n))
        comprobaciones.append(_comprobacion(
            "%s: join_betti" % clave, beta == betti_esperados[clave], beta))
        comprobaciones.append(_comprobacion(
            "%s: join_kuneth" % clave,
            datos.get("kuneth") == beta and datos.get("kuneth_ok") is True))
        comprobaciones.append(_comprobacion(
            "%s: join_minimales" % clave,
            datos.get("minimales_ok") is True
            and datos.get("minimales_no_caras")
            == datos.get("minimales_esperados")))
        comprobaciones.append(_comprobacion(
            "%s: join_euler" % clave, datos.get("euler_ok") is True))
        comprobaciones.append(_comprobacion(
            "%s: join_dof" % clave, datos.get("dof_multiplicativo") is True))
        comprobaciones.append(_comprobacion(
            "%s: join_se_cumple" % clave, datos.get("se_cumple") is True))

    trayectorias = bloque.get("trayectorias", {})
    esperadas_tray = {
        "ciclo_3_frustrado", "hipergrafo_ternario", "dos_triangulos",
        "c3_join_c3", "c3_join_c4", "c3_join_ternario",
        "ternario_join_ternario", "c3_join_c3_join_c3",
    }
    comprobaciones.append(_comprobacion(
        "joins_ocho_trayectorias", set(trayectorias) == esperadas_tray,
        sorted(trayectorias)))
    for clave in sorted(esperadas_tray):
        datos = trayectorias.get(clave, {})
        trayecto = datos.get("trayectoria", [])
        pasos = datos.get("pasos", [])
        comprobaciones.append(_comprobacion(
            "%s: reparacion_pasos" % clave,
            datos.get("se_cumple") is True
            and len(trayecto) == len(datos.get("minimales", [])) + 1
            and len(pasos) == len(datos.get("minimales", []))
            and trayecto[0] == datos.get("dof_inicial")
            and trayecto[-1] == datos.get("dof_final")))
        comprobaciones.append(_comprobacion(
            "%s: reparacion_local" % clave,
            all(
                p.get("betti_despues") == p.get("betti_predicha")
                and p.get("dof_despues") == p.get("dof_predicho")
                and p.get("delta_dof")
                == p.get("dof_despues") - p.get("dof_antes")
                for p in pasos
            )))

    leyes = bloque.get("leyes", {})
    comprobaciones.append(_comprobacion(
        "joins_leyes_todas", leyes.get("todas") is True))
    for nombre in ("H_UNI_21", "H_UNI_22", "H_UNI_23", "H_UNI_24"):
        ley = leyes.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s_se_cumple" % nombre, ley.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s_etiqueta" % nombre, ley.get("nombre") == nombre))

    limites = bloque.get("limites", {})
    comprobaciones.append(_comprobacion(
        "joins_limites_cinco",
        set(limites) == {
            "dof_es_persistente", "reparacion_una_cara", "kunnet_sobre_Q",
            "f_vector_propio", "euler_join_no_vacio",
        },
        sorted(limites)))
    comprobaciones.append(_comprobacion(
        "joins_todas", bloque.get("todas") is True))
    return comprobaciones


def _estructura_torsion(bloque):
    """Comprueba las claves del bloque ``torsion_y_h_vector_dual``."""
    if not isinstance(bloque, dict):
        return [_comprobacion("torsion_presente", False, None)]
    comprobaciones = [_comprobacion("torsion_presente", True)]
    testigos = bloque.get("testigos", {})
    esperados = {
        "ciclo_3_frustrado", "ciclo_4_consistente", "hipergrafo_ternario",
        "dos_triangulos", "c3_join_c3", "c3_join_ternario",
        "c3_join_c3_join_c3", "rp2",
    }
    comprobaciones.append(_comprobacion(
        "torsion_ocho_testigos", set(testigos) == esperados, sorted(testigos)))
    betti_esperados = {
        "ciclo_3_frustrado": [0, 0, 1, 0],
        "ciclo_4_consistente": [0, 0, 0, 0, 0],
        "hipergrafo_ternario": [0, 0, 0, 1, 0],
        "dos_triangulos": [0, 0, 0, 0, 1, 0, 0],
        "c3_join_c3": [0, 0, 0, 0, 1, 0, 0],
        "c3_join_ternario": [0, 0, 0, 0, 0, 1, 0, 0],
        "c3_join_c3_join_c3": [0, 0, 0, 0, 0, 0, 1, 0, 0, 0],
        "rp2": [0, 0, 0, 0, 0, 0, 0],
    }
    h_esperados = {
        "ciclo_3_frustrado": [1, 1, 1],
        "ciclo_4_consistente": [1, 0, 0, 0, 0],
        "hipergrafo_ternario": [1, 1, 1, 1],
        "dos_triangulos": [1, 2, 3, 2, 1],
        "c3_join_c3": [1, 2, 3, 2, 1],
        "c3_join_ternario": [1, 2, 3, 3, 2, 1],
        "c3_join_c3_join_c3": [1, 3, 6, 7, 6, 3, 1],
        "rp2": [1, 3, 6, 0],
    }
    for clave in sorted(esperados):
        datos = testigos.get(clave, {})
        n = datos.get("vertices")
        beta = datos.get("betti_reducida", [])
        torsion = datos.get("torsion", [])
        comprobaciones.append(_comprobacion(
            "%s: torsion_estructura" % clave,
            isinstance(n, int) and n > 0
            and len(beta) == n + 1 and len(torsion) == n + 1,
            (n, len(beta), len(torsion))))
        comprobaciones.append(_comprobacion(
            "%s: torsion_betti" % clave, beta == betti_esperados[clave], beta))
        comprobaciones.append(_comprobacion(
            "%s: torsion_h_vector" % clave,
            datos.get("h_vector") == h_esperados[clave],
            datos.get("h_vector")))
        comprobaciones.append(_comprobacion(
            "%s: torsion_smith" % clave,
            datos.get("smith_ok") is True
            and datos.get("euler_ok") is True
            and datos.get("divisibilidad") is True))
        comprobaciones.append(_comprobacion(
            "%s: torsion_h_identidades" % clave,
            datos.get("h_suma_ok") is True
            and datos.get("h_inversion_ok") is True
            and datos.get("h_evaluacion_ok") is True))
        comprobaciones.append(_comprobacion(
            "%s: torsion_se_cumple" % clave, datos.get("se_cumple") is True))

    rp2 = testigos.get("rp2", {})
    comprobaciones.append(_comprobacion(
        "rp2_torsion_z2",
        rp2.get("torsion") == [[], [], [2], [], [], [], []],
        rp2.get("torsion")))
    comprobaciones.append(_comprobacion(
        "rp2_sin_simetria", rp2.get("h_simetria") is False))
    c3 = testigos.get("ciclo_3_frustrado", {})
    comprobaciones.append(_comprobacion(
        "c3_h_simetria", c3.get("h_simetria") is True))

    reparaciones = bloque.get("reparaciones", {})
    comprobaciones.append(_comprobacion(
        "torsion_ocho_reparaciones", set(reparaciones) == esperados,
        sorted(reparaciones)))
    for clave in sorted(esperados):
        datos = reparaciones.get(clave, {})
        pasos = datos.get("pasos", [])
        comprobaciones.append(_comprobacion(
            "%s: mayer_vietoris_estructura" % clave,
            datos.get("se_cumple") is True
            and len(pasos) == len(datos.get("minimales", []))
            and all(
                p.get("betti_despues") == p.get("betti_predicha")
                and p.get("torsion_despues") == p.get("torsion_predicha")
                for p in pasos
            )))
    pasos_rp2 = reparaciones.get("rp2", {}).get("pasos", [])
    comprobaciones.append(_comprobacion(
        "rp2_primer_regimen_torsion",
        bool(pasos_rp2)
        and pasos_rp2[0].get("regimen") == "torsion_finita"
        and pasos_rp2[0].get("orden_clase") == 2))

    dualidad = bloque.get("dualidad", {})
    comprobaciones.append(_comprobacion(
        "torsion_ocho_dualidades", set(dualidad) == esperados,
        sorted(dualidad)))
    for clave in sorted(esperados):
        datos = dualidad.get(clave, {})
        comprobaciones.append(_comprobacion(
            "%s: dualidad_entera" % clave,
            datos.get("se_cumple") is True
            and (not datos.get("aplica")
                 or (datos.get("betti_ok") is True
                     and datos.get("torsion_ok") is True))))
    comprobaciones.append(_comprobacion(
        "rp2_autodual", dualidad.get("rp2", {}).get("autodual") is True))

    leyes = bloque.get("leyes", {})
    comprobaciones.append(_comprobacion(
        "torsion_leyes_todas", leyes.get("todas") is True))
    for nombre in ("H_UNI_25", "H_UNI_26", "H_UNI_27", "H_UNI_28"):
        ley = leyes.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s_se_cumple" % nombre, ley.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s_etiqueta" % nombre, ley.get("nombre") == nombre))

    limites = bloque.get("limites", {})
    comprobaciones.append(_comprobacion(
        "torsion_limites_seis",
        set(limites) == {
            "torsion_de_smith", "h_vector_convencion", "dehn_sommerville",
            "dos_corrimientos", "reparacion_una_cara", "testigos_finitos",
        },
        sorted(limites)))
    comprobaciones.append(_comprobacion(
        "torsion_todas", bloque.get("todas") is True))
    return comprobaciones


def _estructura_cohomologia(bloque):
    """Comprueba las claves del bloque ``cohomologia_uct_y_h_algebra``."""
    if not isinstance(bloque, dict):
        return [_comprobacion("cohomologia_presente", False, None)]
    comprobaciones = [_comprobacion("cohomologia_presente", True)]
    testigos = {
        "ciclo_3_frustrado", "ciclo_4_consistente", "hipergrafo_ternario",
        "dos_triangulos", "c3_join_c3", "c3_join_ternario",
        "c3_join_c3_join_c3", "rp2",
    }

    cohomologias = bloque.get("cohomologias", {})
    comprobaciones.append(_comprobacion(
        "cohomologia_ocho_testigos", set(cohomologias) == testigos,
        sorted(cohomologias)))
    betti_esperados = {
        "ciclo_3_frustrado": [1, 1, 0],
        "ciclo_4_consistente": [1, 0, 0, 0],
        "hipergrafo_ternario": [1, 0, 1, 0],
        "dos_triangulos": [1, 0, 0, 1, 0, 0],
        "c3_join_c3": [1, 0, 0, 1, 0, 0],
        "c3_join_ternario": [1, 0, 0, 0, 1, 0, 0],
        "c3_join_c3_join_c3": [1, 0, 0, 0, 0, 1, 0, 0, 0],
        "rp2": [1, 0, 0, 0, 0, 0],
    }
    for clave in sorted(testigos):
        datos = cohomologias.get(clave, {})
        grupos = datos.get("cohomologia", [])
        comprobaciones.append(_comprobacion(
            "%s: cohomologia_uct" % clave,
            datos.get("se_cumple") is True
            and datos.get("cohomologia_ok") is True
            and datos.get("torsion_uct_ok") is True
            and datos.get("euler_ok") is True))
        comprobaciones.append(_comprobacion(
            "%s: betti_ordinario" % clave,
            datos.get("betti_ordinario") == betti_esperados[clave],
            datos.get("betti_ordinario")))
        comprobaciones.append(_comprobacion(
            "%s: grupos_de_cohomologia" % clave,
            len(grupos) == len(betti_esperados[clave])
            and all(
                g.get("rango_libre") == betti_esperados[clave][g.get("grado")]
                for g in grupos)))

    rp2 = cohomologias.get("rp2", {})
    rp2_H1 = next(
        (g for g in rp2.get("cohomologia", []) if g.get("grado") == 1), {})
    rp2_H2 = next(
        (g for g in rp2.get("cohomologia", []) if g.get("grado") == 2), {})
    comprobaciones.append(_comprobacion(
        "rp2_H1_sin_torsion", rp2_H1.get("torsion") == [],
        rp2_H1.get("torsion")))
    comprobaciones.append(_comprobacion(
        "rp2_H2_torsion_z2", rp2_H2.get("torsion") == [2],
        rp2_H2.get("torsion")))
    comprobaciones.append(_comprobacion(
        "rp2_torsion_homologia_T1",
        rp2.get("torsion_homologia", [])[2:3] == [[2]],
        rp2.get("torsion_homologia")))

    conmutatividad = bloque.get("conmutatividad", {})
    comprobaciones.append(_comprobacion(
        "conmutatividad_ocho_testigos", set(conmutatividad) == testigos,
        sorted(conmutatividad)))
    for clave in sorted(testigos):
        datos = conmutatividad.get(clave, {})
        comprobaciones.append(_comprobacion(
            "%s: reparacion_alexander" % clave,
            datos.get("se_cumple") is True
            and (not datos.get("aplica")
                 or (len(datos.get("pasos", []))
                     == len(datos.get("minimales", []))
                     and all(
                         p.get("conmutan") is True
                         and p.get("faceta_complementaria") is True
                         and p.get("dualidad_ok") is not False
                         for p in datos.get("pasos", []))))))

    algebra = bloque.get("h_algebra", {})
    comprobaciones.append(_comprobacion(
        "h_algebra_unidad", algebra.get("unidad", {}).get("es_uno") is True))
    comprobaciones.append(_comprobacion(
        "h_algebra_unidad_join",
        algebra.get("unidad_join", {}).get("iguales") is True))
    productos = algebra.get("productos", {})
    comprobaciones.append(_comprobacion(
        "h_algebra_seis_joins", len(productos) == 6, sorted(productos)))
    comprobaciones.append(_comprobacion(
        "h_algebra_multiplicativa",
        algebra.get("productos_ok") is True
        and all(p.get("multiplicativo") is True
                and p.get("evaluacion_1_ok") is True
                for p in productos.values())))
    comprobaciones.append(_comprobacion(
        "h_algebra_descriptores", algebra.get("descriptores_ok") is True))
    comprobaciones.append(_comprobacion(
        "h_algebra_se_cumple", algebra.get("se_cumple") is True))

    leyes = bloque.get("leyes", {})
    comprobaciones.append(_comprobacion(
        "cohomologia_leyes_todas", leyes.get("todas") is True))
    for nombre in ("H_UNI_29", "H_UNI_30", "H_UNI_31", "H_UNI_32"):
        ley = leyes.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s_se_cumple" % nombre, ley.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s_etiqueta" % nombre, ley.get("nombre") == nombre))

    limites = bloque.get("limites", {})
    comprobaciones.append(_comprobacion(
        "cohomologia_limites_cinco",
        set(limites) == {
            "cohomologia_no_reducida", "desplazamiento_uct",
            "reparacion_dual", "h_polinomio_join", "testigos_finitos",
        },
        sorted(limites)))
    comprobaciones.append(_comprobacion(
        "cohomologia_todas", bloque.get("todas") is True))
    return comprobaciones


_SR_TESTIGOS = {
    "ciclo_3_frustrado": 3,
    "ciclo_4_consistente": 4,
    "hipergrafo_ternario": 4,
    "dos_triangulos": 6,
    "c3_join_c3": 6,
    "c3_join_ternario": 7,
    "c3_join_c3_join_c3": 9,
    "rp2": 6,
}

_SR_FLAG = {
    "ciclo_3_frustrado": False,
    "ciclo_4_consistente": True,
    "hipergrafo_ternario": False,
    "dos_triangulos": False,
    "c3_join_c3": False,
    "c3_join_ternario": False,
    "c3_join_c3_join_c3": False,
    "rp2": False,
}

_SR_CRITICO = {
    "ciclo_3_frustrado": [1, 1, 0],
    "ciclo_4_consistente": [1, 0, 0, 0],
    "hipergrafo_ternario": [1, 0, 1, 0],
    "dos_triangulos": [1, 0, 0, 1, 0, 0],
    "c3_join_c3": [1, 0, 0, 1, 0, 0],
    "c3_join_ternario": [1, 0, 0, 0, 1, 0, 0],
    "c3_join_c3_join_c3": [1, 0, 0, 0, 0, 1, 0, 0, 0],
    "rp2": [1, 1, 1, 0, 0, 0],
}

_HM_TESTIGOS = {
    "ciclo_3_frustrado": 3,
    "esfera_2": 4,
    "c3_join_c3": 6,
    "rp2": 6,
    "toro_7": 7,
}

_HM_PDIM = {
    "ciclo_3_frustrado": {"Q": 1, "F_2": 1, "F_3": 1},
    "esfera_2": {"Q": 1, "F_2": 1, "F_3": 1},
    "c3_join_c3": {"Q": 2, "F_2": 2, "F_3": 2},
    "rp2": {"Q": 3, "F_2": 4, "F_3": 3},
    "toro_7": {"Q": 5, "F_2": 5, "F_3": 5},
}

_HM_COPA = {
    "ciclo_3_frustrado": {"Q": 1, "F_2": 1, "F_3": 1},
    "esfera_2": {"Q": 1, "F_2": 1, "F_3": 1},
    "c3_join_c3": {"Q": 1, "F_2": 1, "F_3": 1},
    "rp2": {"Q": 0, "F_2": 2, "F_3": 0},
    "toro_7": {"Q": 2, "F_2": 2, "F_3": 2},
}

_HM_VECTOR = {
    "ciclo_3_frustrado": [1, 1, 0],
    "esfera_2": [1, 0, 1, 0],
    "c3_join_c3": [1, 0, 0, 1, 0, 0],
    "rp2": [1, 1, 1, 0, 0, 0],
    "toro_7": [1, 2, 1, 0, 0, 0, 0],
}

_HM_BETTI = {
    "ciclo_3_frustrado": [0, 0, 1, 0],
    "esfera_2": [0, 0, 0, 1, 0],
    "c3_join_c3": [0, 0, 0, 0, 1, 0, 0],
    "rp2": [0, 0, 0, 0, 0, 0, 0],
    "toro_7": [0, 0, 2, 1, 0, 0, 0, 0],
}

_AT_TESTIGOS = dict(_HM_TESTIGOS)

_AT_PDIM = {
    "ciclo_3_frustrado": {"Q": 1, "F_2": 1, "F_3": 1},
    "esfera_2": {"Q": 1, "F_2": 1, "F_3": 1},
    "c3_join_c3": {"Q": 2, "F_2": 2, "F_3": 2},
    "rp2": {"Q": 3, "F_2": 4, "F_3": 3},
    "toro_7": {"Q": 5, "F_2": 5, "F_3": 5},
}

_AT_DCM = {
    "ciclo_3_frustrado": {"Q": 0, "F_2": 0, "F_3": 0},
    "esfera_2": {"Q": 0, "F_2": 0, "F_3": 0},
    "c3_join_c3": {"Q": 0, "F_2": 0, "F_3": 0},
    "rp2": {"Q": 0, "F_2": 1, "F_3": 0},
    "toro_7": {"Q": 1, "F_2": 1, "F_3": 1},
}

_AT_PDIM_DUAL = {
    "ciclo_3_frustrado": {"Q": 3, "F_2": 3, "F_3": 3},
    "esfera_2": {"Q": 4, "F_2": 4, "F_3": 4},
    "c3_join_c3": {"Q": 5, "F_2": 5, "F_3": 5},
    "rp2": {"Q": 3, "F_2": 4, "F_3": 3},
    "toro_7": {"Q": 4, "F_2": 4, "F_3": 4},
}

_AT_REG_DUAL = {
    "ciclo_3_frustrado": {"Q": 1, "F_2": 1, "F_3": 1},
    "esfera_2": {"Q": 1, "F_2": 1, "F_3": 1},
    "c3_join_c3": {"Q": 2, "F_2": 2, "F_3": 2},
    "rp2": {"Q": 3, "F_2": 4, "F_3": 3},
    "toro_7": {"Q": 5, "F_2": 5, "F_3": 5},
}

_AT_COLAPSO = {
    "ciclo_3_frustrado": (6, 6, 0, 2, 2),
    "esfera_2": (14, 14, 0, 2, 2),
    "c3_join_c3": (48, 48, 0, 2, 2),
    "rp2": (31, 31, 0, 3, 1),
    "toro_7": (42, 42, 0, 4, 4),
    "disco_3": (15, 1, 7, 1, 1),
}

_AT_UCT = {
    "ciclo_3_frustrado": ([1, 1, 0], [1, 1, 0], [1, 1, 0], 0, 0),
    "esfera_2": ([1, 0, 1, 0], [1, 0, 1, 0], [1, 0, 1, 0], 0, 0),
    "c3_join_c3": ([1, 0, 0, 1, 0, 0], [1, 0, 0, 1, 0, 0],
                   [1, 0, 0, 1, 0, 0], 0, 0),
    "rp2": ([1, 0, 0, 0, 0, 0], [1, 1, 1, 0, 0, 0],
            [1, 0, 0, 0, 0, 0], 1, 0),
    "toro_7": ([1, 2, 1, 0, 0, 0, 0], [1, 2, 1, 0, 0, 0, 0],
               [1, 2, 1, 0, 0, 0, 0], 0, 0),
}


def _estructura_auslander(bloque):
    """Comprueba las claves del bloque ``auslander_terai_uct_y_colapso``."""
    if not isinstance(bloque, dict):
        return [_comprobacion("auslander_presente", False, None)]
    comprobaciones = [_comprobacion("auslander_presente", True)]
    testigos = set(_AT_TESTIGOS)
    colapso_testigos = set(_AT_COLAPSO)

    auslander = bloque.get("auslander_terai", {})
    colapso = bloque.get("colapso", {})
    uct = bloque.get("uct", {})
    for nombre, seccion, esperado in (
            ("auslander", auslander, testigos),
            ("uct", uct, testigos),
            ("colapso", colapso, colapso_testigos)):
        comprobaciones.append(_comprobacion(
            "auslander_%s_testigos" % nombre,
            set(seccion) == esperado, sorted(seccion)))

    for clave in sorted(testigos):
        n = _AT_TESTIGOS[clave]
        aus = auslander.get(clave, {})
        campos = aus.get("campos", {})
        comprobaciones.append(_comprobacion(
            "%s: auslander_campos" % clave,
            set(campos) == {"Q", "F_2", "F_3"}
            and aus.get("vertices") == n
            and aus.get("aplica_dual") is True
            and aus.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s: auslander_buchsbaum" % clave,
            all(campos.get(etiqueta, {}).get("auslander_buchsbaum") is True
                and campos[etiqueta]["pdim"] + campos[etiqueta]["depth"] == n
                for etiqueta in ("Q", "F_2", "F_3"))))
        comprobaciones.append(_comprobacion(
            "%s: auslander_pdim" % clave,
            all(campos.get(etiqueta, {}).get("pdim") == esperado
                for etiqueta, esperado in _AT_PDIM[clave].items())))
        comprobaciones.append(_comprobacion(
            "%s: auslander_delta_cm" % clave,
            all(campos.get(etiqueta, {}).get("delta_cm") == esperado
                for etiqueta, esperado in _AT_DCM[clave].items())))
        comprobaciones.append(_comprobacion(
            "%s: auslander_terai" % clave,
            all(campos.get(etiqueta, {}).get("terai") is True
                and campos[etiqueta]["pdim"]
                == _AT_REG_DUAL[clave][etiqueta]
                for etiqueta in ("Q", "F_2", "F_3"))))
        comprobaciones.append(_comprobacion(
            "%s: auslander_dual_pdim" % clave,
            all(campos.get(etiqueta, {}).get("pdim_dual") == esperado
                for etiqueta, esperado in _AT_PDIM_DUAL[clave].items())))
        comprobaciones.append(_comprobacion(
            "%s: auslander_eagon_reiner" % clave,
            all(campos.get(etiqueta, {}).get("eagon_reiner") is True
                for etiqueta in ("Q", "F_2", "F_3"))))

        col = colapso.get(clave, {})
        caras, nucleo, pasos, morse, betti = _AT_COLAPSO[clave]
        comprobaciones.append(_comprobacion(
            "%s: colapso_conteos" % clave,
            col.get("vertices") == n
            and col.get("caras") == caras
            and col.get("nucleo") == nucleo
            and col.get("colapsos") == pasos
            and col.get("morse_suma") == morse
            and col.get("betti_suma") == betti
            and col.get("cadena") == [caras, nucleo, morse, betti]))
        comprobaciones.append(_comprobacion(
            "%s: colapso_jerarquia" % clave,
            col.get("nucleo_irreducible") is True
            and col.get("conservacion_euler") is True
            and col.get("homologia_preservada") is True
            and col.get("cadena_ok") is True
            and col.get("se_cumple") is True))

        u = uct.get(clave, {})
        campos_u = u.get("campos", {})
        bq, b2, b3, s2, s3 = _AT_UCT[clave]
        comprobaciones.append(_comprobacion(
            "%s: uct_betti" % clave,
            u.get("vertices") == n
            and u.get("betti_Q") == bq
            and campos_u.get("F_2", {}).get("betti_F_p") == b2
            and campos_u.get("F_3", {}).get("betti_F_p") == b3
            and u.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s: uct_salto" % clave,
            campos_u.get("F_2", {}).get("salto_pdim") == s2
            and campos_u.get("F_3", {}).get("salto_pdim") == s3
            and all(campo.get("uct_ok") is True
                    for campo in campos_u.values())))

    comprobaciones.append(_comprobacion(
        "rp2: auslander_f2_no_cm",
        auslander.get("rp2", {}).get("campos", {}).get(
            "F_2", {}).get("delta_cm") == 1
        and auslander.get("rp2", {}).get("campos", {}).get(
            "Q", {}).get("delta_cm") == 0))
    comprobaciones.append(_comprobacion(
        "disco_3: colapso_total",
        colapso.get("disco_3", {}).get("colapsos") == 7
        and colapso.get("disco_3", {}).get("nucleo") == 1))
    salto_positivo = {
        "%s:%s" % (nombre, etiqueta)
        for nombre, datos in uct.items()
        for etiqueta, campo in datos.get("campos", {}).items()
        if campo.get("salto_pdim", 0) > 0
    }
    comprobaciones.append(_comprobacion(
        "uct_salto_solo_rp2_f2", salto_positivo == {"rp2:F_2"},
        sorted(salto_positivo)))

    leyes = bloque.get("leyes", {})
    comprobaciones.append(_comprobacion(
        "auslander_leyes_todas", leyes.get("todas") is True))
    for nombre in ("H_UNI_41", "H_UNI_42", "H_UNI_43", "H_UNI_44"):
        ley = leyes.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s_se_cumple" % nombre, ley.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s_etiqueta" % nombre, ley.get("nombre") == nombre))
    comprobaciones.append(_comprobacion(
        "auslander_limites",
        isinstance(bloque.get("limites"), dict)
        and len(bloque.get("limites", {})) == 5,
        sorted(bloque.get("limites", {}))))
    comprobaciones.append(_comprobacion(
        "auslander_todas", bloque.get("todas") is True))
    return comprobaciones


_BEH_TESTIGOS = dict(_HM_TESTIGOS)
_BEH_HODGE_TESTIGOS = dict(_BEH_TESTIGOS)
_BEH_HODGE_TESTIGOS["disco_3"] = 4

_BEH_PDIM = {
    "ciclo_3_frustrado": {"Q": 1, "F_2": 1, "F_3": 1},
    "esfera_2": {"Q": 1, "F_2": 1, "F_3": 1},
    "c3_join_c3": {"Q": 2, "F_2": 2, "F_3": 2},
    "rp2": {"Q": 3, "F_2": 4, "F_3": 3},
    "toro_7": {"Q": 5, "F_2": 5, "F_3": 5},
}

_BEH_BETTI = {
    "ciclo_3_frustrado": {
        "Q": [1, 1], "F_2": [1, 1], "F_3": [1, 1]},
    "esfera_2": {
        "Q": [1, 1], "F_2": [1, 1], "F_3": [1, 1]},
    "c3_join_c3": {
        "Q": [1, 2, 1], "F_2": [1, 2, 1], "F_3": [1, 2, 1]},
    "rp2": {
        "Q": [1, 10, 15, 6], "F_2": [1, 10, 15, 7, 1],
        "F_3": [1, 10, 15, 6]},
    "toro_7": {
        "Q": [1, 21, 49, 42, 15, 2],
        "F_2": [1, 21, 49, 42, 15, 2],
        "F_3": [1, 21, 49, 42, 15, 2]},
}

_BEH_INTERSECCION = {
    "ciclo_3_frustrado": True,
    "esfera_2": True,
    "c3_join_c3": True,
    "rp2": False,
    "toro_7": False,
}

_BEH_GORENSTEIN = {
    "ciclo_3_frustrado": {
        "h": [1, 1, 1], "g": [1, 0], "simetria": True, "gorenstein": True},
    "esfera_2": {
        "h": [1, 1, 1, 1], "g": [1, 0], "simetria": True,
        "gorenstein": True},
    "c3_join_c3": {
        "h": [1, 2, 3, 2, 1], "g": [1, 1, 1], "simetria": True,
        "gorenstein": True},
    "rp2": {
        "h": [1, 3, 6, 0], "g": [1, 2], "simetria": False,
        "gorenstein": False},
    "toro_7": {
        "h": [1, 4, 10, -1], "g": [1, 3], "simetria": False,
        "gorenstein": False},
}

_BEH_HODGE = {
    "ciclo_3_frustrado": {
        "dimension": 1, "trazas": [6, 6], "nulidades": [1, 1],
        "betti": [1, 1], "energia": 12},
    "esfera_2": {
        "dimension": 2, "trazas": [12, 24, 12], "nulidades": [1, 0, 1],
        "betti": [1, 0, 1], "energia": 48},
    "c3_join_c3": {
        "dimension": 3, "trazas": [30, 84, 90, 36],
        "nulidades": [1, 0, 0, 1], "betti": [1, 0, 0, 1],
        "energia": 240},
    "rp2": {
        "dimension": 2, "trazas": [30, 60, 30], "nulidades": [1, 0, 0],
        "betti": [1, 0, 0], "energia": 120},
    "toro_7": {
        "dimension": 2, "trazas": [42, 84, 42], "nulidades": [1, 2, 1],
        "betti": [1, 2, 1], "energia": 168},
    "disco_3": {
        "dimension": 3, "trazas": [12, 24, 16, 4],
        "nulidades": [1, 0, 0, 0], "betti": [1, 0, 0, 0],
        "energia": 56},
}


def _estructura_beh(bloque):
    """Comprueba las claves de ``beh_gorenstein_y_hodge_combinatorio``."""
    if not isinstance(bloque, dict):
        return [_comprobacion("beh_presente", False, None)]
    comprobaciones = [_comprobacion("beh_presente", True)]

    beh = bloque.get("beh", {})
    gorenstein = bloque.get("gorenstein", {})
    hodge = bloque.get("hodge", {})
    comprobaciones.append(_comprobacion(
        "beh_testigos", set(beh) == set(_BEH_TESTIGOS), sorted(beh)))
    comprobaciones.append(_comprobacion(
        "beh_gorenstein_testigos",
        set(gorenstein) == set(_BEH_TESTIGOS), sorted(gorenstein)))
    comprobaciones.append(_comprobacion(
        "beh_hodge_testigos",
        set(hodge) == set(_BEH_HODGE_TESTIGOS), sorted(hodge)))

    for clave in sorted(_BEH_TESTIGOS):
        n = _BEH_TESTIGOS[clave]
        datos = beh.get(clave, {})
        campos = datos.get("campos", {})
        comprobaciones.append(_comprobacion(
            "%s: beh_campos" % clave,
            set(campos) == {"Q", "F_2", "F_3"}
            and datos.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s: beh_pdim" % clave,
            all(campos.get(etiqueta, {}).get("pdim") == esperado
                for etiqueta, esperado in _BEH_PDIM[clave].items())))
        comprobaciones.append(_comprobacion(
            "%s: beh_betti" % clave,
            all(campos.get(etiqueta, {}).get("betti_totales") == esperado
                for etiqueta, esperado in _BEH_BETTI[clave].items())))
        comprobaciones.append(_comprobacion(
            "%s: beh_cota" % clave,
            all(campos.get(etiqueta, {}).get("cota_ok") is True
                and campos[etiqueta].get("suma_ok") is True
                and campos[etiqueta].get("alternada_ok") is True
                for etiqueta in ("Q", "F_2", "F_3"))))
        comprobaciones.append(_comprobacion(
            "%s: beh_interseccion" % clave,
            all(campos.get(etiqueta, {}).get("interseccion_completa")
                is _BEH_INTERSECCION[clave]
                for etiqueta in ("Q", "F_2", "F_3"))))

        gor = gorenstein.get(clave, {})
        esperado = _BEH_GORENSTEIN[clave]
        comprobaciones.append(_comprobacion(
            "%s: gorenstein_h" % clave,
            gor.get("h") == esperado["h"]
            and gor.get("g") == esperado["g"]))
        comprobaciones.append(_comprobacion(
            "%s: gorenstein_simetria" % clave,
            gor.get("simetria_dehn_sommerville") is esperado["simetria"]
            and gor.get("gorenstein") is esperado["gorenstein"]))

    for clave in sorted(_BEH_HODGE_TESTIGOS):
        n = _BEH_HODGE_TESTIGOS[clave]
        datos = hodge.get(clave, {})
        esperado = _BEH_HODGE[clave]
        grados = datos.get("grados", [])
        comprobaciones.append(_comprobacion(
            "%s: hodge_campos" % clave,
            datos.get("vertices") == n
            and datos.get("dimension") == esperado["dimension"]
            and len(grados) == esperado["dimension"] + 1))
        comprobaciones.append(_comprobacion(
            "%s: hodge_trazas" % clave,
            [g.get("traza") for g in grados] == esperado["trazas"]))
        comprobaciones.append(_comprobacion(
            "%s: hodge_nulidad" % clave,
            [g.get("nulidad") for g in grados] == esperado["nulidades"]
            and [g.get("betti_Q") for g in grados] == esperado["betti"]))
        comprobaciones.append(_comprobacion(
            "%s: hodge_identidades" % clave,
            datos.get("energia_total") == esperado["energia"]
            and datos.get("trazas_ok") is True
            and datos.get("euler_ok") is True
            and datos.get("hodge_global") is True
            and datos.get("se_cumple") is True
            and all(g.get("hodge_ok") is True for g in grados)))

    leyes = bloque.get("leyes", {})
    comprobaciones.append(_comprobacion(
        "beh_leyes_todas", leyes.get("todas") is True))
    for nombre in ("H_UNI_45", "H_UNI_46", "H_UNI_47", "H_UNI_48"):
        ley = leyes.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s_se_cumple" % nombre, ley.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s_etiqueta" % nombre, ley.get("nombre") == nombre))
    comprobaciones.append(_comprobacion(
        "beh_limites",
        isinstance(bloque.get("limites"), dict)
        and len(bloque.get("limites", {})) == 5,
        sorted(bloque.get("limites", {}))))
    comprobaciones.append(_comprobacion(
        "beh_todas", bloque.get("todas") is True))
    return comprobaciones


_KF_ESPECTRO_TESTIGOS = dict(_BEH_HODGE_TESTIGOS)
_KF_PROPIOS = dict(_BEH_TESTIGOS)

# (filas, beta, pseudo_determinante, traza_inversa) por grado k.
_KF_ESPECTRO = {
    "ciclo_3_frustrado": [
        (3, 1, 9, "2/3"),
        (3, 1, 9, "2/3"),
    ],
    "esfera_2": [
        (4, 1, 64, "3/4"),
        (6, 0, 4096, "3/2"),
        (4, 1, 64, "3/4"),
    ],
    "c3_join_c3": [
        (6, 1, 7776, "5/6"),
        (15, 0, 117546246144, "17/6"),
        (18, 0, 1586874322944, "4/1"),
        (9, 1, 104976, "2/1"),
    ],
    "rp2": [
        (6, 1, 7776, "5/6"),
        (15, 0, 40310784, "20/3"),
        (10, 0, 5184, "35/6"),
    ],
    "toro_7": [
        (7, 1, 117649, "6/7"),
        (21, 2, 83047723206, "37/6"),
        (14, 1, 705894, "223/42"),
    ],
    "disco_3": [
        (4, 1, 64, "3/4"),
        (6, 0, 4096, "3/2"),
        (4, 0, 256, "1/1"),
        (1, 0, 4, "1/4"),
    ],
}

_KF_TAU_COMB = {
    "ciclo_3_frustrado": "9/1",
    "esfera_2": "1/1",
    "c3_join_c3": "54/1",
    "rp2": "3/2",
    "toro_7": "1/6",
    "disco_3": "4/1",
}

_KF_TAU_GRAFO = {
    "ciclo_3_frustrado": 3,
    "esfera_2": 16,
    "c3_join_c3": 1296,
    "rp2": 1296,
    "toro_7": 16807,
    "disco_3": 16,
}

_KF_DET_L0 = {
    "ciclo_3_frustrado": 9,
    "esfera_2": 64,
    "c3_join_c3": 7776,
    "rp2": 7776,
    "toro_7": 117649,
    "disco_3": 64,
}

_KF_FROBERG = {
    "ciclo_3_frustrado": {
        "dual_facetas": 1, "aristas": 0,
        "grafo_cordal": True, "complemento_cordal": True,
        "reg": 0, "lineal": True,
    },
    "esfera_2": {
        "dual_facetas": 1, "aristas": 0,
        "grafo_cordal": True, "complemento_cordal": True,
        "reg": 0, "lineal": True,
    },
    "c3_join_c3": {
        "dual_facetas": 2, "aristas": 6,
        "grafo_cordal": True, "complemento_cordal": False,
        "reg": 3, "lineal": False,
    },
    "rp2": {
        "dual_facetas": 10, "aristas": 15,
        "grafo_cordal": True, "complemento_cordal": True,
        "reg": 2, "lineal": True,
    },
    "toro_7": {
        "dual_facetas": 21, "aristas": 21,
        "grafo_cordal": True, "complemento_cordal": True,
        "reg": 2, "lineal": True,
    },
}

_KF_MACAULAY = {
    "ciclo_3_frustrado": {"h": [1, 1, 1], "D": 2, "ok": True},
    "esfera_2": {"h": [1, 1, 1, 1], "D": 3, "ok": True},
    "c3_join_c3": {"h": [1, 2, 3, 2, 1], "D": 4, "ok": True},
    "rp2": {"h": [1, 3, 6, 0], "D": 3, "ok": True},
    "toro_7": {"h": [1, 4, 10, -1], "D": 3, "ok": False},
    "disco_3": {"h": [1, 0, 0, 0, 0], "D": 4, "ok": True},
}


def _estructura_kirchhoff(bloque):
    """Comprueba las claves de ``kirchhoff_froberg_y_macaulay``."""
    if not isinstance(bloque, dict):
        return [_comprobacion("kirchhoff_presente", False, None)]
    comprobaciones = [_comprobacion("kirchhoff_presente", True)]

    espectro = bloque.get("espectro", {})
    froberg = bloque.get("froberg", {})
    macaulay = bloque.get("macaulay", {})
    comprobaciones.append(_comprobacion(
        "kirchhoff_espectro_testigos",
        set(espectro) == set(_KF_ESPECTRO_TESTIGOS), sorted(espectro)))
    comprobaciones.append(_comprobacion(
        "kirchhoff_froberg_testigos",
        set(froberg) == set(_KF_PROPIOS), sorted(froberg)))
    comprobaciones.append(_comprobacion(
        "kirchhoff_macaulay_testigos",
        set(macaulay) == set(_KF_ESPECTRO_TESTIGOS), sorted(macaulay)))

    for clave in sorted(_KF_ESPECTRO_TESTIGOS):
        n = _KF_ESPECTRO_TESTIGOS[clave]
        datos = espectro.get(clave, {})
        esperado = _KF_ESPECTRO[clave]
        grados = datos.get("grados", [])
        comprobaciones.append(_comprobacion(
            "%s: kirchhoff_espectro" % clave,
            datos.get("vertices") == n
            and len(grados) == len(esperado)
            and datos.get("tau_comb") == _KF_TAU_COMB[clave]
            and datos.get("tau_grafo") == _KF_TAU_GRAFO[clave]
            and datos.get("det_l0") == _KF_DET_L0[clave]
            and datos.get("matriz_arbol_ok") is True
            and datos.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s: kirchhoff_polinomio" % clave,
            all(
                g.get("filas") == fila
                and g.get("beta") == beta
                and g.get("pseudo_determinante") == pseudo
                and g.get("traza_inversa") == traza
                and g.get("ceros_ok") is True
                and g.get("monico_ok") is True
                and g.get("traza_ok") is True
                for g, (fila, beta, pseudo, traza)
                in zip(grados, esperado))))
        datos_mac = macaulay.get(clave, {})
        esperado_mac = _KF_MACAULAY[clave]
        comprobaciones.append(_comprobacion(
            "%s: kirchhoff_macaulay" % clave,
            datos_mac.get("h") == esperado_mac["h"]
            and datos_mac.get("D") == esperado_mac["D"]
            and datos_mac.get("macaulay_ok") is esperado_mac["ok"]
            and datos_mac.get("h_0_uno") is True))

    for clave in sorted(_KF_PROPIOS):
        datos = froberg.get(clave, {})
        esperado = _KF_FROBERG[clave]
        campos = datos.get("campos", {})
        comprobaciones.append(_comprobacion(
            "%s: kirchhoff_froberg" % clave,
            datos.get("aplica") is True
            and datos.get("dual_facetas") == esperado["dual_facetas"]
            and datos.get("aristas") == esperado["aristas"]
            and datos.get("grafo_cordal") is esperado["grafo_cordal"]
            and datos.get("complemento_cordal")
            is esperado["complemento_cordal"]
            and datos.get("resolucion_lineal") is esperado["lineal"]
            and datos.get("equivalencia_ok") is True
            and all(campos.get(etiqueta, {}).get("reg") == esperado["reg"]
                    for etiqueta in ("Q", "F_2", "F_3"))
            and datos.get("se_cumple") is True))

    leyes = bloque.get("leyes", {})
    comprobaciones.append(_comprobacion(
        "kirchhoff_leyes_todas", leyes.get("todas") is True))
    for nombre in ("H_UNI_49", "H_UNI_50", "H_UNI_51", "H_UNI_52"):
        ley = leyes.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s_se_cumple" % nombre, ley.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s_etiqueta" % nombre, ley.get("nombre") == nombre))
    comprobaciones.append(_comprobacion(
        "kirchhoff_limites",
        isinstance(bloque.get("limites"), dict)
        and len(bloque.get("limites", {})) == 5,
        sorted(bloque.get("limites", {}))))
    comprobaciones.append(_comprobacion(
        "kirchhoff_todas", bloque.get("todas") is True))
    return comprobaciones


_HFR_TESTIGOS_HODGE = dict(_BEH_HODGE_TESTIGOS)
_HFR_TESTIGOS_PROPIOS = dict(_BEH_TESTIGOS)

_HFR_DIM = {
    "ciclo_3_frustrado": 1,
    "esfera_2": 2,
    "c3_join_c3": 3,
    "rp2": 2,
    "toro_7": 2,
    "disco_3": 3,
}

_HFR_F = {
    "ciclo_3_frustrado": [3, 3],
    "esfera_2": [4, 6, 4],
    "c3_join_c3": [6, 15, 18, 9],
    "rp2": [6, 15, 10],
    "toro_7": [7, 21, 14],
    "disco_3": [4, 6, 4, 1],
}

_HFR_BETA = {
    "ciclo_3_frustrado": [1, 1],
    "esfera_2": [1, 0, 1],
    "c3_join_c3": [1, 0, 0, 1],
    "rp2": [1, 0, 0],
    "toro_7": [1, 2, 1],
    "disco_3": [1, 0, 0, 0],
}

# (traza_harmonica, rango_exacto, rango_coexacto) por grado.
_HFR_PROYECTORES = {
    "ciclo_3_frustrado": [("1/1", 2, 0), ("1/1", 0, 2)],
    "esfera_2": [("1/1", 3, 0), ("0/1", 3, 3), ("1/1", 0, 3)],
    "c3_join_c3": [("1/1", 5, 0), ("0/1", 10, 5), ("0/1", 8, 10),
                   ("1/1", 0, 8)],
    "rp2": [("1/1", 5, 0), ("0/1", 10, 5), ("0/1", 0, 10)],
    "toro_7": [("1/1", 6, 0), ("2/1", 13, 6), ("1/1", 0, 13)],
    "disco_3": [("1/1", 3, 0), ("0/1", 3, 3), ("0/1", 1, 3),
                ("0/1", 0, 1)],
}

# Minimo y maximo de Ric_F por grado y Betti ordinarios por grado.
_HFR_FORMAN = {
    "ciclo_3_frustrado": {"min": [3, 0], "max": [3, 0], "beta": [1, 1]},
    "esfera_2": {"min": [4, 4, 0], "max": [4, 4, 0], "beta": [1, 0, 1]},
    "c3_join_c3": {"min": [6, 3, 3, 0], "max": [6, 6, 3, 0],
                   "beta": [1, 0, 0, 1]},
    "rp2": {"min": [6, 0, 0], "max": [6, 0, 0], "beta": [1, 0, 0]},
    "toro_7": {"min": [7, -2, 0], "max": [7, -2, 0], "beta": [1, 2, 1]},
    "disco_3": {"min": [4, 4, 4, 4], "max": [4, 4, 4, 4],
                "beta": [1, 0, 0, 0]},
}

_HFR_REISNER = {
    "ciclo_3_frustrado": {
        "Q": True, "F_2": True, "F_3": True,
        "shellable": True, "motivo": "orden_explicito",
        "h": [1, 1, 1], "restricciones": [0, 1, 2],
    },
    "esfera_2": {
        "Q": True, "F_2": True, "F_3": True,
        "shellable": True, "motivo": "orden_explicito",
        "h": [1, 1, 1, 1], "restricciones": [0, 1, 2, 3],
    },
    "c3_join_c3": {
        "Q": True, "F_2": True, "F_3": True,
        "shellable": True, "motivo": "orden_explicito",
        "h": [1, 2, 3, 2, 1],
        "restricciones": [0, 1, 2, 1, 2, 3, 2, 3, 4],
    },
    "rp2": {
        "Q": True, "F_2": False, "F_3": True,
        "shellable": False, "motivo": "no_cohen_macaulay",
        "h": [1, 3, 6, 0], "restricciones": [],
    },
    "toro_7": {
        "Q": False, "F_2": False, "F_3": False,
        "shellable": False, "motivo": "no_cohen_macaulay",
        "h": [1, 4, 10, -1], "restricciones": [],
    },
    "disco_3": {
        "Q": True, "F_2": True, "F_3": True,
        "shellable": True, "motivo": "orden_explicito",
        "h": [1, 0, 0, 0, 0], "restricciones": [0],
    },
}

# (cm, reg_ideal_dual, objetivo, pdim_dual) por cuerpo.
_HFR_EAGON = {
    "ciclo_3_frustrado": {
        "Q": (True, 1, 1, 3), "F_2": (True, 1, 1, 3),
        "F_3": (True, 1, 1, 3),
    },
    "esfera_2": {
        "Q": (True, 1, 1, 4), "F_2": (True, 1, 1, 4),
        "F_3": (True, 1, 1, 4),
    },
    "c3_join_c3": {
        "Q": (True, 2, 2, 5), "F_2": (True, 2, 2, 5),
        "F_3": (True, 2, 2, 5),
    },
    "rp2": {
        "Q": (True, 3, 3, 3), "F_2": (False, 4, 3, 4),
        "F_3": (True, 3, 3, 3),
    },
    "toro_7": {
        "Q": (False, 5, 4, 4), "F_2": (False, 5, 4, 4),
        "F_3": (False, 5, 4, 4),
    },
}


def _estructura_hodge_forman_reisner(bloque):
    """Comprueba las claves de ``hodge_forman_reisner``."""
    if not isinstance(bloque, dict):
        return [_comprobacion("hodge_forman_presente", False, None)]
    comprobaciones = [_comprobacion("hodge_forman_presente", True)]
    esperadas = {
        "hodge", "forman", "reisner", "eagon_reiner", "leyes", "todas",
        "limites", "lectura"}
    comprobaciones.append(_comprobacion(
        "hodge_forman_claves", set(bloque) == esperadas,
        sorted(bloque)))

    hodge = bloque.get("hodge", {})
    forman = bloque.get("forman", {})
    reisner = bloque.get("reisner", {})
    eagon = bloque.get("eagon_reiner", {})
    for nombre, seccion, testigos in (
            ("hodge", hodge, _HFR_TESTIGOS_HODGE),
            ("forman", forman, _HFR_TESTIGOS_HODGE),
            ("reisner", reisner, _HFR_TESTIGOS_HODGE),
            ("eagon", eagon, _HFR_TESTIGOS_PROPIOS)):
        comprobaciones.append(_comprobacion(
            "hodge_forman_%s_testigos" % nombre,
            set(seccion) == set(testigos), sorted(seccion)))

    for clave in sorted(_HFR_TESTIGOS_HODGE):
        n = _HFR_TESTIGOS_HODGE[clave]
        datos = hodge.get(clave, {})
        grados = datos.get("grados", [])
        esperado = _HFR_PROYECTORES[clave]
        comprobaciones.append(_comprobacion(
            "%s: hodge_estructura" % clave,
            datos.get("vertices") == n
            and datos.get("dimension") == _HFR_DIM[clave]
            and datos.get("f_vector", [])[:len(_HFR_F[clave])]
            == _HFR_F[clave]
            and datos.get("beta") == _HFR_BETA[clave]
            and datos.get("se_cumple") is True
            and len(grados) == len(esperado)))
        comprobaciones.append(_comprobacion(
            "%s: hodge_proyectores" % clave,
            all(
                g.get("traza_harm") == traza
                and g.get("rango_exacto") == rango_e
                and g.get("rango_coexacto") == rango_c
                and g.get("idempotencia_ok") is True
                and g.get("simetria_ok") is True
                and g.get("ortogonalidad_ok") is True
                and g.get("particion_ok") is True
                and g.get("traza_ok") is True
                and g.get("pitagoras_ok") is True
                and g.get("minimalidad_ok") is True
                and g.get("se_cumple") is True
                for g, (traza, rango_e, rango_c)
                in zip(grados, esperado))))

        datos_f = forman.get(clave, {})
        grados_f = datos_f.get("grados", [])
        esperado_f = _HFR_FORMAN[clave]
        comprobaciones.append(_comprobacion(
            "%s: forman_ricci" % clave,
            datos_f.get("vertices") == n
            and datos_f.get("se_cumple") is True
            and [g.get("min") for g in grados_f] == esperado_f["min"]
            and [g.get("max") for g in grados_f] == esperado_f["max"]
            and [g.get("beta") for g in grados_f] == esperado_f["beta"]
            and all(
                g.get("aristas_formula_ok") is True
                and g.get("bochner_ok") is True
                and g.get("obstruccion_ok") is True
                and g.get("aplica_bochner") is (g.get("grado") >= 1)
                for g in grados_f)))

        datos_r = reisner.get(clave, {})
        esperado_r = _HFR_REISNER[clave]
        campos_r = datos_r.get("reisner", {}).get("campos", {})
        shelling = datos_r.get("shelling", {})
        comprobaciones.append(_comprobacion(
            "%s: reisner_cm" % clave,
            datos_r.get("vertices") == n
            and datos_r.get("dimension") == _HFR_DIM[clave]
            and datos_r.get("h") == esperado_r["h"]
            and datos_r.get("se_cumple") is True
            and all(campos_r.get(etiqueta, {}).get("cm")
                    is esperado_r[etiqueta]
                    for etiqueta in ("Q", "F_2", "F_3"))
            and datos_r.get("reisner", {}).get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s: reisner_shelling" % clave,
            shelling.get("shellable") is esperado_r["shellable"]
            and shelling.get("motivo") == esperado_r["motivo"]
            and shelling.get("restricciones")
            == esperado_r["restricciones"]
            and (shelling.get("coincide_h") is True
                 if esperado_r["shellable"] else True)))

    for clave in sorted(_HFR_TESTIGOS_PROPIOS):
        datos_e = eagon.get(clave, {})
        esperado_e = _HFR_EAGON[clave]
        campos_e = datos_e.get("campos", {})
        comprobaciones.append(_comprobacion(
            "%s: eagon_reiner" % clave,
            datos_e.get("vertices") == _HFR_TESTIGOS_PROPIOS[clave]
            and datos_e.get("se_cumple") is True
            and all(
                (campos_e.get(etiqueta, {}).get("cm"),
                 campos_e.get(etiqueta, {}).get("reg_ideal_dual"),
                 campos_e.get(etiqueta, {}).get("objetivo"),
                 campos_e.get(etiqueta, {}).get("pdim_dual"))
                == esperado_e[etiqueta]
                and campos_e.get(etiqueta, {}).get("lineal")
                is esperado_e[etiqueta][0]
                and campos_e.get(etiqueta, {}).get("eagon_reiner")
                is True
                for etiqueta in ("Q", "F_2", "F_3"))))

    rp2_r = reisner.get("rp2", {}).get("reisner", {})
    fallo = rp2_r.get("primer_fallo") or {}
    comprobaciones.append(_comprobacion(
        "rp2: reisner_fallo_F2",
        fallo.get("campo") == "F_2"
        and fallo.get("betti") == 1
        and fallo.get("grado") == 1))
    comprobaciones.append(_comprobacion(
        "rp2: eagon_ruptura",
        eagon.get("rp2", {}).get("ruptura_dependiente_del_cuerpo") is True
        and all(eagon.get(clave, {}).get(
            "ruptura_dependiente_del_cuerpo") is False
            for clave in _HFR_TESTIGOS_PROPIOS if clave != "rp2")))

    leyes = bloque.get("leyes", {})
    comprobaciones.append(_comprobacion(
        "hodge_forman_leyes_todas", leyes.get("todas") is True))
    for nombre in ("H_UNI_53", "H_UNI_54", "H_UNI_55", "H_UNI_56",
                   "H_UNI_57"):
        ley = leyes.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s_se_cumple" % nombre, ley.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s_etiqueta" % nombre, ley.get("nombre") == nombre))

    ley_54 = leyes.get("H_UNI_54", {})
    familias = ley_54.get("familias", {})
    comprobaciones.append(_comprobacion(
        "hodge_forman_familias",
        ley_54.get("familias_ok") is True
        and set(familias) == {"ciclos", "simplices"}
        and all(
            familias.get("ciclos", {}).get(str(n), {}).get("min_ric") == 0
            and familias.get("ciclos", {}).get(str(n), {}).get("beta1") == 1
            and familias.get("simplices", {}).get(str(n), {}).get(
                "min_ric") == n
            and familias.get("simplices", {}).get(str(n), {}).get(
                "beta1") == 0
            for n in range(3, 9))
        and all(
            datos.get("se_cumple") is True
            for familia in familias.values()
            for datos in familia.values())))

    limites = bloque.get("limites")
    comprobaciones.append(_comprobacion(
        "hodge_forman_limites",
        isinstance(limites, dict) and len(limites) == 5,
        sorted(limites) if isinstance(limites, dict) else None))
    comprobaciones.append(_comprobacion(
        "hodge_forman_todas", bloque.get("todas") is True))
    return comprobaciones


def _bco_s(valor):
    """Serializa un entero como fraccion ``p/1`` (ya serializado si es texto)."""
    if isinstance(valor, str):
        return valor
    return "%d/1" % (valor,)


_BCO_TESTIGOS = dict(_BEH_HODGE_TESTIGOS)

_BCO_DIM = {
    "ciclo_3_frustrado": 1,
    "esfera_2": 2,
    "c3_join_c3": 3,
    "rp2": 2,
    "toro_7": 2,
    "disco_3": 3,
}

_BCO_F = {
    "ciclo_3_frustrado": [3, 3],
    "esfera_2": [4, 6, 4],
    "c3_join_c3": [6, 15, 18, 9],
    "rp2": [6, 15, 10],
    "toro_7": [7, 21, 14],
    "disco_3": [4, 6, 4, 1],
}

_BCO_BETTI = {
    "c3_join_c3": {
        "Q": [(0, 0, 1), (1, 3, 2), (2, 6, 1)],
        "F_2": [(0, 0, 1), (1, 3, 2), (2, 6, 1)],
        "F_3": [(0, 0, 1), (1, 3, 2), (2, 6, 1)],
    },
    "ciclo_3_frustrado": {
        "Q": [(0, 0, 1), (1, 3, 1)],
        "F_2": [(0, 0, 1), (1, 3, 1)],
        "F_3": [(0, 0, 1), (1, 3, 1)],
    },
    "disco_3": {
        "Q": [(0, 0, 1)],
        "F_2": [(0, 0, 1)],
        "F_3": [(0, 0, 1)],
    },
    "esfera_2": {
        "Q": [(0, 0, 1), (1, 4, 1)],
        "F_2": [(0, 0, 1), (1, 4, 1)],
        "F_3": [(0, 0, 1), (1, 4, 1)],
    },
    "rp2": {
        "Q": [(0, 0, 1), (1, 3, 10), (2, 4, 15), (3, 5, 6)],
        "F_2": [(0, 0, 1), (1, 3, 10), (2, 4, 15), (3, 5, 6),
                (3, 6, 1), (4, 6, 1)],
        "F_3": [(0, 0, 1), (1, 3, 10), (2, 4, 15), (3, 5, 6)],
    },
    "toro_7": {
        "Q": [(0, 0, 1), (1, 3, 21), (2, 4, 49), (3, 5, 42),
              (4, 6, 14), (4, 7, 1), (5, 7, 2)],
        "F_2": [(0, 0, 1), (1, 3, 21), (2, 4, 49), (3, 5, 42),
                (4, 6, 14), (4, 7, 1), (5, 7, 2)],
        "F_3": [(0, 0, 1), (1, 3, 21), (2, 4, 49), (3, 5, 42),
                (4, 6, 14), (4, 7, 1), (5, 7, 2)],
    },
}

_BCO_PDIM = {
    "c3_join_c3": {"Q": 2, "F_2": 2, "F_3": 2},
    "ciclo_3_frustrado": {"Q": 1, "F_2": 1, "F_3": 1},
    "disco_3": {"Q": 0, "F_2": 0, "F_3": 0},
    "esfera_2": {"Q": 1, "F_2": 1, "F_3": 1},
    "rp2": {"Q": 3, "F_2": 4, "F_3": 3},
    "toro_7": {"Q": 5, "F_2": 5, "F_3": 5},
}

_BCO_CM = {
    "c3_join_c3": {"Q": True, "F_2": True, "F_3": True},
    "ciclo_3_frustrado": {"Q": True, "F_2": True, "F_3": True},
    "disco_3": {"Q": True, "F_2": True, "F_3": True},
    "esfera_2": {"Q": True, "F_2": True, "F_3": True},
    "rp2": {"Q": True, "F_2": False, "F_3": True},
    "toro_7": {"Q": False, "F_2": False, "F_3": False},
}

_BCO_TOTAL = {
    "c3_join_c3": {"Q": 4, "F_2": 4, "F_3": 4},
    "ciclo_3_frustrado": {"Q": 2, "F_2": 2, "F_3": 2},
    "disco_3": {"Q": 1, "F_2": 1, "F_3": 1},
    "esfera_2": {"Q": 2, "F_2": 2, "F_3": 2},
    "rp2": {"Q": 32, "F_2": 34, "F_3": 32},
    "toro_7": {"Q": 130, "F_2": 130, "F_3": 130},
}

# (grado, filas, ((M_1, bajada, subida), (M_2, ...), (M_3, ...)))
_BCO_MOMENTOS = {
    "c3_join_c3": [
        (0, 6, ((30, 0, 30), (180, 0, 180), (1080, 0, 1080))),
        (1, 15, ((84, 30, 54), (486, 180, 306), (2862, 1080, 1782))),
        (2, 18, ((90, 54, 36), (486, 306, 180), (2754, 1782, 972))),
        (3, 9, ((36, 36, 0), (180, 180, 0), (972, 972, 0))),
    ],
    "ciclo_3_frustrado": [
        (0, 3, ((6, 0, 6), (18, 0, 18), (54, 0, 54))),
        (1, 3, ((6, 6, 0), (18, 18, 0), (54, 54, 0))),
    ],
    "disco_3": [
        (0, 4, ((12, 0, 12), (48, 0, 48), (192, 0, 192))),
        (1, 6, ((24, 12, 12), (96, 48, 48), (384, 192, 192))),
        (2, 4, ((16, 12, 4), (64, 48, 16), (256, 192, 64))),
        (3, 1, ((4, 4, 0), (16, 16, 0), (64, 64, 0))),
    ],
    "esfera_2": [
        (0, 4, ((12, 0, 12), (48, 0, 48), (192, 0, 192))),
        (1, 6, ((24, 12, 12), (96, 48, 48), (384, 192, 192))),
        (2, 4, ((12, 12, 0), (48, 48, 0), (192, 192, 0))),
    ],
    "rp2": [
        (0, 6, ((30, 0, 30), (180, 0, 180), (1080, 0, 1080))),
        (1, 15, ((60, 30, 30), (300, 180, 120), (1620, 1080, 540))),
        (2, 10, ((30, 30, 0), (120, 120, 0), (540, 540, 0))),
    ],
    "toro_7": [
        (0, 7, ((42, 0, 42), (294, 0, 294), (2058, 0, 2058))),
        (1, 21, ((84, 42, 42), (462, 294, 168), (2814, 2058, 756))),
        (2, 14, ((42, 42, 0), (168, 168, 0), (756, 756, 0))),
    ],
}

_BCO_GREEN = {
    "c3_join_c3": ["12/7", "33/14", "45/14", "18/7"],
    "ciclo_3_frustrado": ["3/2", "3/2"],
    "disco_3": ["8/5", "6/5", "4/5", "1/5"],
    "esfera_2": ["8/5", "6/5", "8/5"],
    "rp2": ["12/7", "300/77", "35/11"],
    "toro_7": ["7/4", "177/28", "32/7"],
}

# (vertices, aristas, alfa_0 min, alfa_0 max, alfa_1_2 min, alfa_1_2 max)
_BCO_OLIVIER = {
    "c3_join_c3": (6, 15, "4/5", "4/5", "3/5", "3/5"),
    "ciclo_3_frustrado": (3, 3, "1/2", "1/2", "3/4", "3/4"),
    "disco_3": (4, 6, "2/3", "2/3", "2/3", "2/3"),
    "esfera_2": (4, 6, "2/3", "2/3", "2/3", "2/3"),
    "rp2": (6, 15, "4/5", "4/5", "3/5", "3/5"),
    "toro_7": (7, 21, "5/6", "5/6", "7/12", "7/12"),
}

# (vertices, aristas, rango, dof_flex, autotension)
_BCO_RIG = {
    "esfera_2": (4, 6, 6, 0, 0),
    "octaedro": (6, 12, 12, 0, 0),
    "icosaedro": (12, 30, 30, 0, 0),
    "toro_7": (7, 21, 15, 0, 6),
}


def _estructura_betti_calor(bloque):
    """Comprueba las claves de ``betti_graduados_calor_ollivier_y_rigidez``."""
    if not isinstance(bloque, dict):
        return [_comprobacion("betti_calor_presente", False, None)]
    comprobaciones = [_comprobacion("betti_calor_presente", True)]
    comprobaciones.append(_comprobacion(
        "betti_calor_claves",
        set(bloque) == {"betti", "calor", "ollivier", "rigidez", "leyes",
                        "todas", "limites", "lectura"},
        sorted(bloque)))

    betti = bloque.get("betti", {})
    calor = bloque.get("calor", {})
    ollivier = bloque.get("ollivier", {})
    rigidez = bloque.get("rigidez", {})

    testigos_betti = betti.get("testigos", {})
    comprobaciones.append(_comprobacion(
        "betti_calor_testigos_betti",
        set(testigos_betti) == set(_BCO_TESTIGOS)
        and betti.get("se_cumple") is True))
    for clave in sorted(_BCO_TESTIGOS):
        datos = testigos_betti.get(clave, {})
        comprobaciones.append(_comprobacion(
            "%s: betti_graduados" % clave,
            datos.get("vertices") == _BCO_TESTIGOS[clave]
            and datos.get("dimension") == _BCO_DIM[clave]
            and datos.get("krull") == _BCO_DIM[clave] + 1
            and datos.get("profundidad") == _BCO_PROF_ESPERADA(clave)
            and datos.get("pdim") == _BCO_PDIM[clave]
            and datos.get("cohen_macaulay") == _BCO_CM[clave]
            and datos.get("total_betti") == _BCO_TOTAL[clave]
            and datos.get("tablas_ok") is True
            and datos.get("se_cumple") is True
            and all(
                datos.get("profundidad", {}).get(etiqueta)
                == _BCO_TESTIGOS[clave] - _BCO_PDIM[clave][etiqueta]
                for etiqueta in ("Q", "F_2", "F_3"))))

    rp2 = betti.get("rp2", {})
    comprobaciones.append(_comprobacion(
        "rp2: betti_salto_mod2",
        rp2.get("salto_ok") is True
        and rp2.get("beta_3_6") == {"Q": 0, "F_2": 1, "F_3": 0}
        and rp2.get("beta_4_6") == {"Q": 0, "F_2": 1, "F_3": 0}
        and rp2.get("profundidad") == {"Q": 3, "F_2": 2, "F_3": 3}
        and rp2.get("cohen_macaulay") == {"Q": True, "F_2": False,
                                          "F_3": True}
        and rp2.get("krull") == 3))
    comprobaciones.append(_comprobacion(
        "toro_no_cohen_macaulay",
        betti.get("toro_no_cohen_macaulay_ok") is True))

    testigos_calor = calor.get("testigos", {})
    comprobaciones.append(_comprobacion(
        "betti_calor_testigos_calor",
        set(testigos_calor) == set(_BCO_TESTIGOS)
        and calor.get("se_cumple") is True))
    for clave in sorted(_BCO_TESTIGOS):
        datos = testigos_calor.get(clave, {})
        grados = datos.get("grados", [])
        esperado = _BCO_MOMENTOS[clave]
        comprobaciones.append(_comprobacion(
            "%s: calor_espectro" % clave,
            datos.get("vertices") == _BCO_TESTIGOS[clave]
            and datos.get("dimension") == _BCO_DIM[clave]
            and datos.get("f_vector", [])[:len(_BCO_F[clave])]
            == _BCO_F[clave]
            and datos.get("estructura_ok") is True
            and datos.get("momentos_ok") is True
            and datos.get("green_ok") is True
            and datos.get("se_cumple") is True
            and datos.get("mckean_singer") == ["0/1", "0/1", "0/1"]
            and datos.get("euler_hodge") == datos.get("euler_combinatoria")
            and len(grados) == len(esperado)
            and [
                (g.get("grado"), g.get("filas")) for g in grados
            ] == [(k, filas) for k, filas, _ in esperado]
            and [
                [[_bco_s(x) for x in triples] for triples in g.get(
                    "momentos", [])]
                for g in grados
            ] == [
                [[_bco_s(x) for x in triples] for triples in triples_l]
                for _, _, triples_l in esperado
            ]
            and [g.get("traza_green") for g in grados] == _BCO_GREEN[clave]
            and all(
                g.get("traza_cerrada_ok") is True
                and g.get("descomposicion_ok") is True
                and g.get("aditividad_ok") is True
                and g.get("determinante_ok") is True
                and g.get("hodge_ok") is True
                for g in grados)))

    testigos_oll = ollivier.get("testigos", {})
    comprobaciones.append(_comprobacion(
        "betti_calor_testigos_ollivier",
        set(testigos_oll) == set(_BCO_TESTIGOS)
        and ollivier.get("se_cumple") is True))
    for clave in sorted(_BCO_TESTIGOS):
        datos = testigos_oll.get(clave, {})
        vertices, aristas, min0, max0, min12, max12 = _BCO_OLIVIER[clave]
        alfa_0 = datos.get("alfa_0", {})
        alfa_12 = datos.get("alfa_1_2", {})
        comprobaciones.append(_comprobacion(
            "%s: ollivier_ricci" % clave,
            datos.get("vertices") == vertices
            and datos.get("aristas") == aristas
            and datos.get("diametro") == 1
            and alfa_0.get("min") == min0
            and alfa_0.get("max") == max0
            and alfa_12.get("min") == min12
            and alfa_12.get("max") == max12
            and alfa_0.get("lichnerowicz_ok") is True
            and alfa_12.get("lichnerowicz_ok") is True
            and datos.get("esperado_ok") is True
            and datos.get("se_cumple") is True))
        testigo = datos.get("testigo_primal_dual") or {}
        comprobaciones.append(_comprobacion(
            "%s: ollivier_dual_primal" % clave,
            testigo.get("dual") == testigo.get("coste")
            and testigo.get("caudal") == testigo.get("masa")
            and len(testigo.get("plan", [])) >= 1
            and len(testigo.get("potencial", [])) == vertices))

    familias = ollivier.get("familias", {})
    comprobaciones.append(_comprobacion(
        "ollivier_familias",
        ollivier.get("ciclos_ok") is True
        and ollivier.get("simplices_ok") is True
        and ollivier.get("familias_ok") is True
        and set(familias) == {"ciclos", "simplices"}
        and all(
            familias.get("ciclos", {}).get(str(n), {}).get("kappa_min")
            == ("1/2" if n == 3 else "0/1")
            and familias.get("ciclos", {}).get(str(n), {}).get("kappa_min")
            == familias.get("ciclos", {}).get(str(n), {}).get("kappa_max")
            for n in range(3, 9))
        and all(
            familias.get("simplices", {}).get(str(n), {}).get(
                "kappa_min") == _fraccion_texto(n - 2, n - 1)
            and familias.get("simplices", {}).get(str(n), {}).get(
                "kappa_min")
            == familias.get("simplices", {}).get(str(n), {}).get(
                "kappa_max")
            for n in range(3, 9))
        and all(
            datos.get("dualidad_ok") is True
            and datos.get("lichnerowicz_ok") is True
            for familia in familias.values()
            for datos in familia.values())))

    marcos = rigidez.get("marcos", {})
    comprobaciones.append(_comprobacion(
        "rigidez_marcos_claves",
        set(marcos) == set(_BCO_RIG) and rigidez.get("se_cumple") is True))
    for clave in sorted(_BCO_RIG):
        datos = marcos.get(clave, {})
        vertices, aristas, rango, dof, tension = _BCO_RIG[clave]
        comprobaciones.append(_comprobacion(
            "%s: rigidez_marco" % clave,
            datos.get("vertices") == vertices
            and datos.get("aristas") == aristas
            and datos.get("rango") == rango
            and datos.get("filas_rigidez") == aristas
            and datos.get("columnas_rigidez") == 3 * vertices
            and datos.get("cuerpo_libre") == 3 * vertices - 6
            and datos.get("dof_flex") == dof
            and datos.get("autotension") == tension
            and datos.get("esperado_ok") is True
            and datos.get("se_cumple") is True))
    comprobaciones.append(_comprobacion(
        "rigidez_esferas_isostaticas",
        rigidez.get("esferas_isostaticas_ok") is True
        and all(marcos.get(nombre, {}).get("isostatico") is True
                for nombre in ("esfera_2", "octaedro", "icosaedro"))))
    comprobaciones.append(_comprobacion(
        "rigidez_toro_autotension",
        rigidez.get("toro_autotension_ok") is True
        and marcos.get("toro_7", {}).get("autotension") == 6
        and marcos.get("toro_7", {}).get("isostatico") is False))
    ciclos = rigidez.get("ciclos", {})
    comprobaciones.append(_comprobacion(
        "rigidez_ciclos",
        rigidez.get("ciclos_ok") is True
        and set(ciclos) == {str(n) for n in range(4, 9)}
        and all(
            ciclos.get(str(n), {}).get("rango") == n
            and ciclos.get(str(n), {}).get("dof_flex") == 2 * n - 6
            and ciclos.get(str(n), {}).get("autotension") == 0
            and ciclos.get(str(n), {}).get("esperado_ok") is True
            for n in range(4, 9))))

    leyes = bloque.get("leyes", {})
    comprobaciones.append(_comprobacion(
        "betti_calor_leyes_todas", leyes.get("todas") is True))
    for nombre in ("H_UNI_58", "H_UNI_59", "H_UNI_60", "H_UNI_61",
                   "H_UNI_62"):
        ley = leyes.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s_se_cumple" % nombre, ley.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s_etiqueta" % nombre, ley.get("nombre") == nombre))

    limites = bloque.get("limites")
    comprobaciones.append(_comprobacion(
        "betti_calor_limites",
        isinstance(limites, dict) and len(limites) == 5,
        sorted(limites) if isinstance(limites, dict) else None))
    comprobaciones.append(_comprobacion(
        "betti_calor_todas", bloque.get("todas") is True))
    return comprobaciones


def _BCO_PROF_ESPERADA(clave):
    """Profundidad esperada ``{campo: n - pdim}`` de un testigo."""
    return {
        etiqueta: _BCO_TESTIGOS[clave] - _BCO_PDIM[clave][etiqueta]
        for etiqueta in ("Q", "F_2", "F_3")
    }


def _fraccion_texto(numerador, denominador):
    """Minima fraccion ``p/q`` en texto canonico."""
    a, b = numerador, denominador
    while b:
        a, b = b, a % b
    return "%d/%d" % (numerador // a, denominador // a)


def _estructura_stanley_reisner(bloque):
    """Comprueba las claves del bloque ``stanley_reisner_y_morse``."""
    if not isinstance(bloque, dict):
        return [_comprobacion("stanley_reisner_presente", False, None)]
    comprobaciones = [_comprobacion("stanley_reisner_presente", True)]
    testigos = set(_SR_TESTIGOS)

    ideales = bloque.get("ideales", {})
    hilbert = bloque.get("hilbert", {})
    reisner = bloque.get("reisner", {})
    morse = bloque.get("morse", {})
    dualidad = bloque.get("dualidad", {})
    flag = bloque.get("flag", {})
    for nombre, seccion in (
            ("ideales", ideales), ("hilbert", hilbert),
            ("reisner", reisner), ("morse", morse),
            ("dualidad", dualidad), ("flag", flag)):
        comprobaciones.append(_comprobacion(
            "stanley_reisner_%s_ocho" % nombre,
            set(seccion) == testigos, sorted(seccion)))

    for clave in sorted(testigos):
        n = _SR_TESTIGOS[clave]
        ideal = ideales.get(clave, {})
        comprobaciones.append(_comprobacion(
            "%s: ideal_minimal" % clave,
            ideal.get("vertices") == n
            and ideal.get("minimales_ok") is True
            and ideal.get("aridad_maxima")
            == max(ideal.get("tamanos", [0]), default=0)))
        comprobaciones.append(_comprobacion(
            "%s: ideal_flag" % clave,
            ideal.get("es_flag") == _SR_FLAG[clave]
            and flag.get(clave, {}).get("es_flag") == _SR_FLAG[clave]))

        hil = hilbert.get(clave, {})
        comprobaciones.append(_comprobacion(
            "%s: hilbert_poincare" % clave,
            hil.get("vertices") == n
            and hil.get("N") == n + 2
            and len(hil.get("grados", [])) == n + 3
            and hil.get("identidad_ok") is True
            and hil.get("h_ok") is True
            and hil.get("se_cumple") is True))

        rei = reisner.get(clave, {})
        comprobaciones.append(_comprobacion(
            "%s: reisner_cuerpos" % clave,
            rei.get("cm_Q") is True
            and rei.get("cm_F3") is True
            and rei.get("cm_F2") is (clave != "rp2")
            and rei.get("dependiente_del_cuerpo") is (clave == "rp2")
            and rei.get("se_cumple") is True))
        if clave == "rp2":
            fallo = rei.get("primer_fallo") or {}
            comprobaciones.append(_comprobacion(
                "rp2: fallo_F2",
                fallo.get("campo") == "F_2"
                and fallo.get("betti") == 1
                and fallo.get("grado") == 1))

        mor = morse.get(clave, {})
        comprobaciones.append(_comprobacion(
            "%s: morse_valido" % clave,
            mor.get("emparejamiento_valido") is True
            and mor.get("aciclico") is True
            and mor.get("morse_ok") is True
            and mor.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s: morse_vector_critico" % clave,
            mor.get("vector_critico") == _SR_CRITICO[clave],
            mor.get("vector_critico")))
        comprobaciones.append(_comprobacion(
            "%s: morse_campo" % clave,
            mor.get("coincide_Q") is (clave != "rp2")
            and mor.get("coincide_F2") is True,
            (mor.get("coincide_Q"), mor.get("coincide_F2"))))

        dua = dualidad.get(clave, {})
        comprobaciones.append(_comprobacion(
            "%s: dualidad_morse_alexander" % clave,
            dua.get("aplica") is (clave != "ciclo_4_consistente")
            and dua.get("se_cumple") is True
            and (not dua.get("aplica")
                 or len(dua.get("vector_K", [])) == n + 1)))
        if dua.get("aplica"):
            comprobaciones.append(_comprobacion(
                "%s: dualidad_grados" % clave,
                all(g.get("se_cumple") is True
                    for g in dua.get("grados", []))))

    leyes = bloque.get("leyes", {})
    comprobaciones.append(_comprobacion(
        "stanley_reisner_leyes_todas", leyes.get("todas") is True))
    for nombre in ("H_UNI_33", "H_UNI_34", "H_UNI_35", "H_UNI_36"):
        ley = leyes.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s_se_cumple" % nombre, ley.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s_etiqueta" % nombre, ley.get("nombre") == nombre))
    comprobaciones.append(_comprobacion(
        "stanley_reisner_limites",
        isinstance(bloque.get("limites"), dict)
        and len(bloque.get("limites", {})) == 5,
        sorted(bloque.get("limites", {}))))
    comprobaciones.append(_comprobacion(
        "stanley_reisner_todas", bloque.get("todas") is True))
    return comprobaciones


def _estructura_hochster(bloque):
    """Comprueba las claves del bloque ``hochster_morse_complejo_y_ls``."""
    if not isinstance(bloque, dict):
        return [_comprobacion("hochster_presente", False, None)]
    comprobaciones = [_comprobacion("hochster_presente", True)]
    testigos = set(_HM_TESTIGOS)

    hochster = bloque.get("hochster", {})
    morse = bloque.get("morse", {})
    copa = bloque.get("copa", {})
    for nombre, seccion in (
            ("hochster", hochster), ("morse", morse), ("copa", copa)):
        comprobaciones.append(_comprobacion(
            "hochster_%s_cinco" % nombre,
            set(seccion) == testigos, sorted(seccion)))

    for clave in sorted(testigos):
        n = _HM_TESTIGOS[clave]
        hoc = hochster.get(clave, {})
        campos_hoc = hoc.get("campos", {})
        comprobaciones.append(_comprobacion(
            "%s: hochster_campos" % clave,
            set(campos_hoc) == {"Q", "F_2", "F_3"}
            and hoc.get("vertices") == n
            and hoc.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s: hochster_pdim" % clave,
            all(campos_hoc.get(etiqueta, {}).get("pdim") == esperado
                for etiqueta, esperado in _HM_PDIM[clave].items())
            and hoc.get("pdim_max") == max(_HM_PDIM[clave].values())))
        comprobaciones.append(_comprobacion(
            "%s: hochster_identidad" % clave,
            all(campo.get("identidad_ok") is True
                for campo in campos_hoc.values())))

        mor = morse.get(clave, {})
        comprobaciones.append(_comprobacion(
            "%s: morse_diferencial" % clave,
            mor.get("vertices") == n
            and mor.get("d_cuadrado") is True
            and mor.get("homologia_ok") is True
            and mor.get("euler_ok") is True
            and mor.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s: morse_holgura" % clave,
            mor.get("vector_critico") == _HM_VECTOR[clave]
            and mor.get("betti_Morse") == _HM_BETTI[clave]))

        cop = copa.get(clave, {})
        campos_cop = cop.get("campos", {})
        comprobaciones.append(_comprobacion(
            "%s: copa_campos" % clave,
            set(campos_cop) == {"Q", "F_2", "F_3"}
            and cop.get("vertices") == n
            and cop.get("cota_ok") is True
            and cop.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s: copa_longitud" % clave,
            all(campos_cop.get(etiqueta, {}).get("longitud") == esperado
                for etiqueta, esperado in _HM_COPA[clave].items())))

    rp2_morse = morse.get("rp2", {}).get("matrices", [])
    matrices_rp2 = {m.get("grado"): m.get("matriz") for m in rp2_morse}
    comprobaciones.append(_comprobacion(
        "rp2: morse_torsion_z2",
        matrices_rp2.get(1) == [[0]] and matrices_rp2.get(2) == [[2]]))
    comprobaciones.append(_comprobacion(
        "rp2: hochster_dependiente_del_cuerpo",
        hochster.get("rp2", {}).get("dependiente_del_cuerpo") is True))
    comprobaciones.append(_comprobacion(
        "rp2: copa_dependiente_del_cuerpo",
        copa.get("rp2", {}).get("dependiente_del_cuerpo") is True))
    comprobaciones.append(_comprobacion(
        "toro: copa_dos_en_tres_cuerpos",
        all(campo.get("longitud") == 2
            for campo in copa.get("toro_7", {}).get("campos", {}).values())))

    leyes = bloque.get("leyes", {})
    comprobaciones.append(_comprobacion(
        "hochster_leyes_todas", leyes.get("todas") is True))
    for nombre in ("H_UNI_37", "H_UNI_38", "H_UNI_39", "H_UNI_40"):
        ley = leyes.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s_se_cumple" % nombre, ley.get("se_cumple") is True))
        comprobaciones.append(_comprobacion(
            "%s_etiqueta" % nombre, ley.get("nombre") == nombre))
    comprobaciones.append(_comprobacion(
        "hochster_limites",
        isinstance(bloque.get("limites"), dict)
        and len(bloque.get("limites", {})) == 5,
        sorted(bloque.get("limites", {}))))
    comprobaciones.append(_comprobacion(
        "hochster_todas", bloque.get("todas") is True))
    return comprobaciones


# (vertices, tau, eps, numero de jugadores veto)
_NUC_TESTIGOS = {
    "ciclo_3_frustrado": (3, "1", "0", 3),
    "esfera_2": (4, "1", "0", 4),
    "hipergrafo_ternario": (4, "1", "0", 4),
    "c3_join_c3": (6, "2", "1/2", 0),
    "dos_triangulos": (6, "2", "1/2", 0),
    "rp2": (6, "2", "1/2", 0),
    "toro_7": (7, "7/3", "4/7", 0),
}

_NUC_CASOS = {
    "ciclo_3_frustrado": 0,
    "esfera_2": 0,
    "hipergrafo_ternario": 0,
    "c3_join_c3": 2,
    "dos_triangulos": 2,
    "rp2": 10,
    "toro_7": 21,
}


def _nu_caras(n, facetas):
    caras = {0}
    for F in facetas:
        S = F
        while True:
            caras.add(S)
            if S == 0:
                break
            S = (S - 1) & F
    return caras


def _nu_minimales(n, caras):
    minimales = []
    for S in range(1, 1 << n):
        if S in caras:
            continue
        if all((S & ~(1 << v)) in caras
               for v in range(n) if (S >> v) & 1):
            minimales.append(S)
    return sorted(minimales)


def _nu_certificado(datos):
    """Comprueba el par primal-dual exacto sin resolver ningun LP."""
    try:
        n = int(datos["vertices"])
        facetas = sorted(int(F) for F in datos["facetas"])
        caras = _nu_caras(n, facetas)
        minimales = _nu_minimales(n, caras)
        x = [Fraction(str(v)) for v in datos["x"]]
        z = {int(k): Fraction(str(v)) for k, v in datos["z"].items()}
        tau = Fraction(str(datos["tau"]))
        eps = Fraction(str(datos["eps"]))
        t = min(sum(x[i] for i in range(n) if (M >> i) & 1)
                for M in minimales)
        cargas = [sum(z.get(M, Fraction(0)) for M in minimales
                      if (M >> i) & 1) for i in range(n)]
        veto = [i for i in range(n) if ((1 << n) - 1) ^ (1 << i) in caras]
        return bool(
            len(x) == n
            and all(v >= 0 for v in x)
            and sum(x, Fraction(0)) == 1
            and sorted(z) == minimales
            and all(v >= 0 for v in z.values())
            and sum(z.values(), Fraction(0)) == tau
            and all(c <= 1 for c in cargas)
            and t > 0
            and t * tau == 1
            and eps == 1 - Fraction(1, 1) / tau
            and Fraction(str(datos["eps_formula"])) == eps
            and Fraction(str(datos["min_exceso"])) == t
            and Fraction(str(datos["suma_z"])) == tau
            and Fraction(str(datos["producto"])) == 1
            and datos.get("tau") == datos.get("tau_dual")
            and datos.get("tau_ok") is True
            and datos.get("primal_ok") is True
            and datos.get("dual_ok") is True
            and datos.get("dualidad_ok") is True
            and datos.get("eps_ok") is True
            and datos.get("jugadores_veto") == veto
            and ((eps == 0) == (tau == 1))
            and ((tau == 1) == (bool(veto)))
            and datos.get("veto_ok") is True
            and datos.get("caras") == len(caras)
            and datos.get("minimales_no_caras") == minimales
            and datos.get("se_cumple") is True
        )
    except (KeyError, TypeError, ValueError, ZeroDivisionError):
        return False


def _estructura_nucleo(bloque):
    """Comprueba ``nucleo_fraccionario_obstruccion`` (v0.16.0)."""
    if not isinstance(bloque, dict):
        return [_comprobacion("nucleo_presente", False, None)]
    comprobaciones = [_comprobacion("nucleo_presente", True)]
    comprobaciones.append(_comprobacion(
        "nucleo_claves",
        set(bloque) == {"testigos", "esqueletos", "contraste_c3",
                        "reparaciones", "auditoria_exhaustiva", "leyes",
                        "todas", "limites", "lectura"},
        sorted(bloque)))

    testigos = bloque.get("testigos", {})
    comprobaciones.append(_comprobacion(
        "nucleo_testigos",
        set(testigos) == set(_NUC_TESTIGOS), sorted(testigos)))
    for nombre in sorted(_NUC_TESTIGOS):
        n, tau, eps, veto = _NUC_TESTIGOS[nombre]
        datos = testigos.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s: nucleo_testigo" % nombre,
            datos.get("vertices") == n
            and datos.get("tau") == tau
            and datos.get("eps") == eps
            and len(datos.get("jugadores_veto", [])) == veto
            and _nu_certificado(datos)))

    esqueletos = bloque.get("esqueletos", [])
    ok_esq = len(esqueletos) == 27
    vistos = set()
    for e in esqueletos:
        try:
            n, k = int(e["n"]), int(e["k"])
        except (KeyError, TypeError, ValueError):
            ok_esq = False
            continue
        vistos.add((n, k))
        tau = Fraction(n, k + 2)
        eps = Fraction(1) - Fraction(k + 2, n)
        ok_esq = ok_esq and bool(
            e.get("tau") == str(tau)
            and e.get("eps") == str(eps)
            and e.get("predicho") == str(eps)
            and e.get("se_cumple") is True
        )
    ok_esq = ok_esq and vistos == {
        (n, k) for n in range(3, 9) for k in range(0, n - 1)}
    comprobaciones.append(_comprobacion("nucleo_esqueletos", ok_esq))

    contraste = bloque.get("contraste_c3", {})
    comprobaciones.append(_comprobacion(
        "nucleo_contraste_c3",
        contraste.get("eps_juego_capacidad") == "1/3"
        and contraste.get("eps_juego_canonico") == "0"
        and contraste.get("tau_juego_canonico") == "1"
        and contraste.get("coinciden") is False
        and contraste.get("se_cumple") is True))

    reparaciones = bloque.get("reparaciones", {})
    comprobaciones.append(_comprobacion(
        "nucleo_reparaciones_claves",
        set(reparaciones) == set(_NUC_TESTIGOS)))
    ok_rep = True
    for nombre in sorted(_NUC_TESTIGOS):
        rep = reparaciones.get(nombre, {})
        casos = rep.get("casos", [])
        antes = testigos.get(nombre, {})
        ok = (len(casos) == _NUC_CASOS[nombre]
              and rep.get("se_cumple") is True)
        for caso in casos:
            despues = caso.get("despues", {})
            try:
                esperadas = sorted(set(antes.get("facetas", []))
                                   | {int(caso["anadida"])})
                ok = ok and bool(
                    caso.get("monotono") is True
                    and Fraction(str(caso["eps_despues"]))
                    <= Fraction(str(caso["eps_antes"]))
                    and Fraction(str(caso["tau_despues"]))
                    <= Fraction(str(caso["tau_antes"]))
                    and despues.get("facetas") == esperadas
                    and _nu_certificado(despues)
                )
            except (KeyError, TypeError, ValueError):
                ok = False
        comprobaciones.append(_comprobacion(
            "%s: nucleo_reparaciones" % nombre, ok))
        ok_rep = ok_rep and ok
    comprobaciones.append(_comprobacion("nucleo_reparaciones", ok_rep))

    auditoria = bloque.get("auditoria_exhaustiva", {})
    filas = auditoria.get("por_n", [])
    esperado = [(2, 5, 4, 0), (3, 19, 18, 0), (4, 167, 166, 0)]
    comprobaciones.append(_comprobacion(
        "nucleo_auditoria",
        [(f.get("n"), f.get("complejos"), f.get("propios"),
          f.get("fallos")) for f in filas] == esperado
        and auditoria.get("propios") == 188
        and auditoria.get("se_cumple") is True))

    leyes = bloque.get("leyes", {})
    nombres = ("H_UNI_63", "H_UNI_64", "H_UNI_65", "H_UNI_66",
               "H_UNI_67")
    comprobaciones.append(_comprobacion(
        "nucleo_leyes_claves",
        set(leyes) == set(nombres) | {"todas"}, sorted(leyes)))
    for nombre in nombres:
        ley = leyes.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s: nucleo_se_cumple" % nombre,
            ley.get("se_cumple") is True and ley.get("nombre") == nombre))
    cierre = leyes.get("H_UNI_67", {})
    comprobaciones.append(_comprobacion(
        "nucleo_cierre",
        cierre.get("sin_float") is True
        and cierre.get("sin_rutas_absolutas") is True
        and cierre.get("corpus_ok") is True
        and cierre.get("leyes_ok") is True))
    comprobaciones.append(_comprobacion(
        "nucleo_leyes_todas", leyes.get("todas") is True))
    comprobaciones.append(_comprobacion(
        "nucleo_limites",
        isinstance(bloque.get("limites"), dict)
        and len(bloque.get("limites", {})) == 4,
        sorted(bloque.get("limites", {}))))
    comprobaciones.append(_comprobacion(
        "nucleo_todas", bloque.get("todas") is True))
    return comprobaciones


def _ine_caras(n, facetas):
    """Cierra un antichain de facetas sobre ``n`` vertices."""
    caras = {0}
    for F in facetas:
        S = F
        while True:
            caras.add(S)
            if S == 0:
                break
            S = (S - 1) & F
    return frozenset(caras)


def _estructura_independencia(bloque):
    """Comprueba ``independencia_nervio_y_evasividad`` (v0.17.0).

    Recalcula cada testigo desde sus facetas: polinomio, bloqueadores,
    nervio, certificado primal-dual ``(y, w)`` y arbol de decision.  La
    igualdad del diccionario completo detecta cualquier campo alterado
    aunque el sello se haya rehecho.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("ine_presente", False, None)]
    comprobaciones = [_comprobacion("ine_presente", True)]
    comprobaciones.append(_comprobacion(
        "ine_claves",
        set(bloque) == {"testigos", "controles", "auditoria_exhaustiva",
                        "leyes", "todas", "limites", "lectura"},
        sorted(bloque)))

    from . import independencia_nervio_evasividad as ine

    testigos = bloque.get("testigos", {})
    controles = bloque.get("controles", {})
    esperados = {
        "testigos": ine._testigos_propios(),
        "controles": ine.controles_propios(),
    }
    comprobaciones.append(_comprobacion(
        "ine_grupos",
        set(testigos) == set(esperados["testigos"])
        and set(controles) == set(esperados["controles"]),
        (sorted(testigos), sorted(controles))))
    for grupo in ("testigos", "controles"):
        almacen = testigos if grupo == "testigos" else controles
        for nombre in sorted(esperados[grupo]):
            n = esperados[grupo][nombre][0]
            datos = almacen.get(nombre, {})
            try:
                facetas = sorted(int(F) for F in datos["facetas"])
                caras = _ine_caras(n, facetas)
                recomputado = ine.analizar(nombre, n, caras, facetas)
                ok = (recomputado == datos
                      and datos.get("se_cumple") is True)
            except (KeyError, TypeError, ValueError, ZeroDivisionError):
                ok = False
            comprobaciones.append(_comprobacion(
                "%s: ine_%s" % (nombre, grupo), ok))

    auditoria = bloque.get("auditoria_exhaustiva", {})
    filas = auditoria.get("por_n", [])
    comprobaciones.append(_comprobacion(
        "ine_auditoria",
        [(f.get("n"), f.get("complejos"), f.get("propios"),
          f.get("fallos")) for f in filas]
        == [(2, 5, 4, 0), (3, 19, 18, 0), (4, 167, 166, 0)]
        and auditoria.get("propios") == 188
        and auditoria.get("se_cumple") is True))

    leyes = bloque.get("leyes", {})
    nombres = ("H_UNI_68", "H_UNI_69", "H_UNI_70", "H_UNI_71",
               "H_UNI_72")
    comprobaciones.append(_comprobacion(
        "ine_leyes_claves",
        set(leyes) == set(nombres) | {"todas"}, sorted(leyes)))
    for nombre in nombres:
        ley = leyes.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s: ine_se_cumple" % nombre,
            ley.get("se_cumple") is True and ley.get("nombre") == nombre))
    cierre = leyes.get("H_UNI_72", {})
    comprobaciones.append(_comprobacion(
        "ine_cierre",
        cierre.get("sin_float") is True
        and cierre.get("sin_rutas_absolutas") is True
        and cierre.get("corpus_ok") is True
        and cierre.get("leyes_ok") is True))
    comprobaciones.append(_comprobacion(
        "ine_leyes_todas", leyes.get("todas") is True))
    comprobaciones.append(_comprobacion(
        "ine_limites",
        isinstance(bloque.get("limites"), dict)
        and len(bloque.get("limites", {})) == 5,
        sorted(bloque.get("limites", {}))))
    comprobaciones.append(_comprobacion(
        "ine_lectura",
        isinstance(bloque.get("lectura"), str)
        and bool(bloque.get("lectura"))))
    comprobaciones.append(_comprobacion(
        "ine_todas", bloque.get("todas") is True))
    return comprobaciones


def _estructura_ortogonal_dual(bloque):
    """Comprueba ``ortogonal_dual_curvatura`` (v0.18.0).

    Recalcula desde las facetas la descomposicion ortogonal, la dualidad de
    Alexander-Hochster y la curvatura de Forman; recalcula tambien los
    grafos de control y la auditoria exhaustiva.  La igualdad del
    diccionario completo detecta cualquier campo alterado aunque el sello
    se haya rehecho.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("odc_presente", False, None)]
    comprobaciones = [_comprobacion("odc_presente", True)]
    comprobaciones.append(_comprobacion(
        "odc_claves",
        set(bloque) == {"testigos", "controles_grafos",
                        "auditoria_exhaustiva", "leyes", "todas",
                        "limites", "lectura"},
        sorted(bloque)))

    from . import ortogonal_dual_curvatura as odc

    testigos = bloque.get("testigos", {})
    grafos = bloque.get("controles_grafos", {})
    esperados = {
        "testigos": odc.testigos(),
        "grafos": odc.grafos_control(),
    }
    comprobaciones.append(_comprobacion(
        "odc_grupos",
        set(testigos) == set(esperados["testigos"])
        and set(grafos) == set(esperados["grafos"]),
        (sorted(testigos), sorted(grafos))))

    for nombre in sorted(esperados["testigos"]):
        n = esperados["testigos"][nombre][0]
        datos = testigos.get(nombre, {})
        try:
            facetas = sorted(int(F) for F in datos["facetas"])
            caras = _ine_caras(n, facetas)
            recomputado = odc.analizar(nombre, n, caras, facetas)
            ok = (recomputado == datos
                  and datos.get("se_cumple") is True)
        except (KeyError, TypeError, ValueError, ZeroDivisionError):
            ok = False
        comprobaciones.append(_comprobacion(
            "%s: odc_testigo" % nombre, ok))

    for nombre in sorted(esperados["grafos"]):
        n, caras, facetas = esperados["grafos"][nombre]
        datos = grafos.get(nombre, {})
        try:
            recomputado = odc.analizar_grafo(nombre, n, caras, facetas)
            ok = (recomputado == datos
                  and datos.get("se_cumple") is True)
        except (KeyError, TypeError, ValueError, ZeroDivisionError):
            ok = False
        comprobaciones.append(_comprobacion(
            "%s: odc_grafo" % nombre, ok))

    # La sintesis H_UNI_77 debe exhibir la bifurcacion caracteristica de
    # ``rp2``: 2-torsion en H_1, fallo de Reisner/linealidad solo sobre F_2
    # y vector de Morse apretado sobre F_2.
    rp2 = testigos.get("rp2", {}).get("sintesis", {})
    torsion_rp2 = {int(k): list(f)
                   for k, f in rp2.get("torsion", {}).get("C", [])}
    campos_rp2 = rp2.get("campos", {})
    morse_rp2 = rp2.get("morse", {})
    comprobaciones.append(_comprobacion(
        "odc_rp2_torsion", torsion_rp2.get(1) == [2],
        torsion_rp2.get(1)))
    comprobaciones.append(_comprobacion(
        "odc_rp2_eagon",
        campos_rp2.get("Q", {}).get("cm") is True
        and campos_rp2.get("F2", {}).get("cm") is False
        and campos_rp2.get("F3", {}).get("cm") is True
        and campos_rp2.get("Q", {}).get("lineal") is True
        and campos_rp2.get("F2", {}).get("lineal") is False
        and campos_rp2.get("F3", {}).get("lineal") is True))
    comprobaciones.append(_comprobacion(
        "odc_rp2_morse",
        morse_rp2.get("vector") == [1, 1, 1, 0, 0, 0]
        and morse_rp2.get("f2_apretado") is True))
    comprobaciones.append(_comprobacion(
        "odc_esfera_morse",
        testigos.get("esfera_2", {}).get("sintesis", {})
        .get("morse", {}).get("vector") == [1, 0, 1, 0]))
    comprobaciones.append(_comprobacion(
        "odc_toro_morse",
        testigos.get("toro_7", {}).get("sintesis", {})
        .get("morse", {}).get("vector") == [1, 2, 1, 0, 0, 0, 0]))

    auditoria = bloque.get("auditoria_exhaustiva", {})
    try:
        recomputada = odc.auditoria_exhaustiva(auditoria.get("n_max", 4))
        auditoria_ok = recomputada == auditoria
    except (KeyError, TypeError, ValueError, ZeroDivisionError):
        auditoria_ok = False
    comprobaciones.append(_comprobacion(
        "odc_auditoria",
        auditoria_ok
        and auditoria.get("propios") == 188
        and auditoria.get("se_cumple") is True))

    leyes = bloque.get("leyes", {})
    nombres = ("H_UNI_73", "H_UNI_74", "H_UNI_75", "H_UNI_76",
               "H_UNI_77", "H_UNI_78")
    comprobaciones.append(_comprobacion(
        "odc_leyes_claves",
        set(leyes) == set(nombres), sorted(leyes)))
    for nombre in nombres:
        ley = leyes.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s: odc_se_cumple" % nombre,
            ley.get("se_cumple") is True and ley.get("nombre") == nombre))
    cierre = leyes.get("H_UNI_78", {})
    comprobaciones.append(_comprobacion(
        "odc_cierre",
        cierre.get("sin_float") is True
        and cierre.get("sin_rutas_absolutas") is True
        and cierre.get("corpus_ok") is True
        and cierre.get("leyes_ok") is True))
    comprobaciones.append(_comprobacion(
        "odc_limites",
        isinstance(bloque.get("limites"), dict)
        and len(bloque.get("limites", {})) == 6,
        sorted(bloque.get("limites", {}))))
    comprobaciones.append(_comprobacion(
        "odc_lectura",
        isinstance(bloque.get("lectura"), str)
        and bool(bloque.get("lectura"))))
    comprobaciones.append(_comprobacion(
        "odc_todas", bloque.get("todas") is True))
    return comprobaciones


def _estructura_moore_penrose(bloque):
    """Comprueba ``moore_penrose_k_polinomio`` (v0.19.0).

    Recalcula desde las facetas los proyectores, el pseudoinverso, el
    polinomio-K y el complejo de Morse reducido; recalcula tambien la
    auditoria exhaustiva.  La igualdad del diccionario completo detecta
    cualquier campo alterado aunque el sello se haya rehecho.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("mpk_presente", False, None)]
    comprobaciones = [_comprobacion("mpk_presente", True)]
    comprobaciones.append(_comprobacion(
        "mpk_claves",
        set(bloque) == {"testigos", "auditoria_exhaustiva", "leyes",
                        "todas", "limites", "lectura"},
        sorted(bloque)))

    from . import moore_penrose_k_polinomio as mpk

    testigos = bloque.get("testigos", {})
    esperados = mpk.testigos()
    comprobaciones.append(_comprobacion(
        "mpk_grupos", set(testigos) == set(esperados),
        (sorted(testigos), sorted(esperados))))

    for nombre in sorted(esperados):
        n = esperados[nombre][0]
        datos = testigos.get(nombre, {})
        try:
            facetas = sorted(int(F) for F in datos["facetas"])
            caras = _ine_caras(n, facetas)
            recomputado = mpk.analizar(nombre, n, caras, facetas)
            ok = (recomputado == datos
                  and datos.get("se_cumple") is True)
        except (KeyError, TypeError, ValueError, ZeroDivisionError):
            ok = False
        comprobaciones.append(_comprobacion(
            "%s: mpk_testigo" % nombre, ok))

    # ``rp2``: armonico nulo en grado 1 y ``d_2^M = (2)``: la torsion
    # Z/2 es invisible sobre Q y exacta sobre Z.
    rp2 = testigos.get("rp2", {})
    mp_rp2 = rp2.get("moore_penrose", {}).get("grados", [])
    morse_rp2 = rp2.get("morse_reducido", {})
    grados_rp2 = {int(g["grado"]): g for g in mp_rp2}
    torsion_rp2 = morse_rp2.get("torsion_Morse", [])
    comprobaciones.append(_comprobacion(
        "mpk_rp2_armonico",
        grados_rp2.get(1, {}).get("traza_harm") == "0"
        and grados_rp2.get(1, {}).get("beta") == 0
        and grados_rp2.get(1, {}).get("mp_ok") is True))
    comprobaciones.append(_comprobacion(
        "mpk_rp2_morse",
        morse_rp2.get("vector_critico") == [1, 1, 1, 0, 0, 0]
        and len(torsion_rp2) > 2 and list(torsion_rp2[2]) == [2]
        and morse_rp2.get("homologia_ok") is True))
    comprobaciones.append(_comprobacion(
        "mpk_esfera_morse",
        testigos.get("esfera_2", {}).get("morse_reducido", {})
        .get("vector_critico") == [1, 0, 1, 0]))
    comprobaciones.append(_comprobacion(
        "mpk_toro_morse",
        testigos.get("toro_7", {}).get("morse_reducido", {})
        .get("vector_critico") == [1, 2, 1, 0, 0, 0, 0]
        and testigos.get("toro_7", {}).get("moore_penrose", {})
        .get("grados", [{}])[1].get("traza_harm") == "2"))

    auditoria = bloque.get("auditoria_exhaustiva", {})
    try:
        recomputada = mpk.auditoria_exhaustiva(auditoria.get("n_max", 4))
        auditoria_ok = recomputada == auditoria
    except (KeyError, TypeError, ValueError, ZeroDivisionError):
        auditoria_ok = False
    comprobaciones.append(_comprobacion(
        "mpk_auditoria",
        auditoria_ok
        and auditoria.get("propios") == 188
        and auditoria.get("se_cumple") is True))

    leyes = bloque.get("leyes", {})
    nombres = ("H_UNI_79", "H_UNI_80", "H_UNI_81", "H_UNI_82",
               "H_UNI_83")
    comprobaciones.append(_comprobacion(
        "mpk_leyes_claves",
        set(leyes) == set(nombres), sorted(leyes)))
    for nombre in nombres:
        ley = leyes.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s: mpk_se_cumple" % nombre,
            ley.get("se_cumple") is True and ley.get("nombre") == nombre))
    cierre = leyes.get("H_UNI_83", {})
    comprobaciones.append(_comprobacion(
        "mpk_cierre",
        cierre.get("sin_float") is True
        and cierre.get("sin_rutas_absolutas") is True
        and cierre.get("corpus_ok") is True
        and cierre.get("leyes_ok") is True))
    comprobaciones.append(_comprobacion(
        "mpk_limites",
        isinstance(bloque.get("limites"), dict)
        and len(bloque.get("limites", {})) == 6,
        sorted(bloque.get("limites", {}))))
    comprobaciones.append(_comprobacion(
        "mpk_lectura",
        isinstance(bloque.get("lectura"), str)
        and bool(bloque.get("lectura"))))
    comprobaciones.append(_comprobacion(
        "mpk_todas", bloque.get("todas") is True))
    return comprobaciones


def _estructura_morse_betti_dehn(bloque):
    """Comprueba ``morse_betti_determinante_dehn`` (v0.20.0).

    Recalcula desde las facetas el polinomio de Morse-Betti en los tres
    cuerpos, el pseudo-determinante ``det^*(L_k)``, el ``h``-vector y la
    sintesis; recalcula tambien la auditoria exhaustiva.  La igualdad del
    diccionario completo detecta cualquier campo alterado aunque el sello
    se haya rehecho.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("mbd_presente", False, None)]
    comprobaciones = [_comprobacion("mbd_presente", True)]
    comprobaciones.append(_comprobacion(
        "mbd_claves",
        set(bloque) == {"testigos", "auditoria_exhaustiva", "leyes",
                        "todas", "limites", "lectura"},
        sorted(bloque)))

    from . import morse_betti_determinante_dehn as mbd

    testigos = bloque.get("testigos", {})
    esperados = mbd.testigos()
    comprobaciones.append(_comprobacion(
        "mbd_grupos", set(testigos) == set(esperados),
        (sorted(testigos), sorted(esperados))))

    for nombre in sorted(esperados):
        n = esperados[nombre][0]
        datos = testigos.get(nombre, {})
        try:
            facetas = sorted(int(F) for F in datos["facetas"])
            caras = _ine_caras(n, facetas)
            recomputado = mbd.analizar(nombre, n, caras, facetas)
            ok = (recomputado == datos
                  and datos.get("se_cumple") is True)
        except (KeyError, TypeError, ValueError, ZeroDivisionError):
            ok = False
        comprobaciones.append(_comprobacion(
            "%s: mbd_testigo" % nombre, ok))

    rp2 = testigos.get("rp2", {}).get("morse_betti", {}).get("campos", {})
    comprobaciones.append(_comprobacion(
        "mbd_rp2_bifurcacion",
        testigos.get("rp2", {}).get("morse_betti", {})
        .get("bifurcacion_perfecta_F2") is True
        and all(q == 0 for q in rp2.get("F2", {}).get("Q", [1]))
        and rp2.get("Q", {}).get("Q") == [0, 1, 0]))
    pseudo_rp2 = testigos.get("rp2", {}).get(
        "pseudo_determinante", {}).get("grados", [])
    comprobaciones.append(_comprobacion(
        "mbd_rp2_det",
        any(g.get("cuadrado_torsion") == "4"
            and int(g.get("det_estrella", "0")) % 4 == 0
            for g in pseudo_rp2)))
    dehn_esfera = testigos.get("esfera_2", {}).get(
        "dehn_sommerville", {})
    comprobaciones.append(_comprobacion(
        "mbd_esfera_simetria",
        dehn_esfera.get("esfera") is True
        and dehn_esfera.get("simetria") is True
        and dehn_esfera.get("h") == [1, 1, 1, 1]))
    pseudo_toro = testigos.get("toro_7", {}).get(
        "pseudo_determinante", {}).get("grados", [])
    comprobaciones.append(_comprobacion(
        "mbd_toro_traza",
        [g.get("traza_pseudoinverso") for g in pseudo_toro]
        == ["6/7", "37/6", "223/42"]))
    comprobaciones.append(_comprobacion(
        "mbd_toro_h",
        testigos.get("toro_7", {}).get("dehn_sommerville", {})
        .get("h") == [1, 4, 10, -1]))

    auditoria = bloque.get("auditoria_exhaustiva", {})
    try:
        recomputada = mbd.auditoria_exhaustiva(auditoria.get("n_max", 4))
        auditoria_ok = recomputada == auditoria
    except (KeyError, TypeError, ValueError, ZeroDivisionError):
        auditoria_ok = False
    comprobaciones.append(_comprobacion(
        "mbd_auditoria",
        auditoria_ok
        and auditoria.get("propios") == 188
        and auditoria.get("se_cumple") is True))

    leyes = bloque.get("leyes", {})
    nombres = ("H_UNI_84", "H_UNI_85", "H_UNI_86", "H_UNI_87",
               "H_UNI_88")
    comprobaciones.append(_comprobacion(
        "mbd_leyes_claves",
        set(leyes) == set(nombres), sorted(leyes)))
    for nombre in nombres:
        ley = leyes.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s: mbd_se_cumple" % nombre,
            ley.get("se_cumple") is True and ley.get("nombre") == nombre))
    cierre = leyes.get("H_UNI_88", {})
    comprobaciones.append(_comprobacion(
        "mbd_cierre",
        cierre.get("sin_float") is True
        and cierre.get("sin_rutas_absolutas") is True
        and cierre.get("leyes_ok") is True))
    comprobaciones.append(_comprobacion(
        "mbd_limites",
        isinstance(bloque.get("limites"), dict)
        and len(bloque.get("limites", {})) == 7,
        sorted(bloque.get("limites", {}))))
    comprobaciones.append(_comprobacion(
        "mbd_lectura",
        isinstance(bloque.get("lectura"), str)
        and bool(bloque.get("lectura"))))
    comprobaciones.append(_comprobacion(
        "mbd_todas", bloque.get("todas") is True))
    return comprobaciones


def _estructura_lrc(bloque):
    """Comprueba ``laplaciano_rigidez_cauchy_dualidad`` (v0.22.0).

    Recalcula el Laplaciano ``K = R^T R``, el nucleo de ``R``, los modos
    internos explicitos, las supresiones de Cauchy-Dehn, el contraste
    ``K33``, las matrices de Gram y la dualidad polar.  La igualdad del
    diccionario completo detecta cualquier campo alterado aunque el sello
    se haya rehecho.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("lrc_presente", False, None)]
    comprobaciones = [_comprobacion("lrc_presente", True)]
    comprobaciones.append(_comprobacion(
        "lrc_claves",
        set(bloque) == {"laplaciano", "cauchy_dehn", "k33", "gram",
                        "dualidad", "leyes", "todas", "limites",
                        "lectura"},
        sorted(bloque)))

    from . import laplaciano_rigidez_cauchy_dualidad as lrc

    try:
        laplaciano = lrc.analisis_laplaciano()
        cauchy = lrc.cauchy_dehn()
        k33 = lrc.contraste_k33()
        gram = lrc.gram_platonico()
        dualidad = lrc.dualidad_polar()
    except (KeyError, TypeError, ValueError, IndexError, ZeroDivisionError):
        laplaciano = cauchy = k33 = gram = dualidad = None
    comprobaciones.append(_comprobacion(
        "lrc_laplaciano", laplaciano is not None
        and bloque.get("laplaciano") == laplaciano))
    comprobaciones.append(_comprobacion(
        "lrc_kernel",
        isinstance(laplaciano, dict)
        and laplaciano.get("cubo", {}).get("rango_laplaciano")
        == laplaciano.get("cubo", {}).get("rango_rigidez") == 12
        and laplaciano.get("dodecaedro", {}).get("rango_laplaciano")
        == laplaciano.get("dodecaedro", {}).get("rango_rigidez") == 30
        and laplaciano.get("icosaedro", {}).get("nucleo") == 6
        and laplaciano.get("cubo", {}).get("nucleo") == 12
        and laplaciano.get("dodecaedro", {}).get("nucleo") == 30))
    comprobaciones.append(_comprobacion(
        "lrc_modos",
        isinstance(laplaciano, dict)
        and laplaciano.get("cubo", {}).get("grados_internos") == 6
        and laplaciano.get("cubo", {}).get("modos_cuenta") == 6
        and laplaciano.get("dodecaedro", {}).get("grados_internos") == 24
        and laplaciano.get("dodecaedro", {}).get("modos_cuenta") == 24
        and laplaciano.get("cubo_refuerzo", {}).get("nucleo") == 6
        and laplaciano.get("dodecaedro_refuerzo", {})
        .get("nucleo") == 6))
    comprobaciones.append(_comprobacion(
        "lrc_cauchy", cauchy is not None
        and bloque.get("cauchy_dehn") == cauchy))
    comprobaciones.append(_comprobacion(
        "lrc_cauchy_mecanismo",
        isinstance(cauchy, dict) and len(cauchy) == 5
        and all(d.get("caida") == 1 and d.get("grados_internos") == 1
                and len(d.get("mecanismo", [])) > 0
                for d in cauchy.values())))
    comprobaciones.append(_comprobacion(
        "lrc_k33", k33 is not None and bloque.get("k33") == k33
        and k33.get("generico", {}).get("grados_internos_3d") == 3
        and k33.get("conica", {}).get("rango_2d") == 8
        and k33.get("conica", {}).get("grados_internos_3d") == 4))
    comprobaciones.append(_comprobacion(
        "lrc_gram", gram is not None and bloque.get("gram") == gram
        and len(gram) == 5
        and all(d.get("rango_gram") == 3 for d in gram.values())))
    comprobaciones.append(_comprobacion(
        "lrc_dualidad", dualidad is not None
        and bloque.get("dualidad") == dualidad
        and len(dualidad) == 5
        and dualidad.get("cubo", {}).get("vertices_dual") == 6
        and dualidad.get("icosaedro", {}).get("vertices_dual") == 20))

    leyes = bloque.get("leyes", {})
    nombres = ("H_UNI_94", "H_UNI_95", "H_UNI_96", "H_UNI_97")
    comprobaciones.append(_comprobacion(
        "lrc_leyes", set(leyes) == set(nombres), sorted(leyes)))
    for nombre in nombres:
        ley = leyes.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s: lrc_se_cumple" % nombre,
            ley.get("se_cumple") is True and ley.get("nombre") == nombre))
    ley_94 = leyes.get("H_UNI_94", {})
    ley_95 = leyes.get("H_UNI_95", {})
    ley_96 = leyes.get("H_UNI_96", {})
    campos = ("vertices", "aristas", "rango_rigidez", "rango_laplaciano",
              "trivial", "nucleo", "grados_internos", "isostatico")
    resumen = {} if not isinstance(laplaciano, dict) else {
        nombre: {campo: dato.get(campo) for campo in campos}
        for nombre, dato in laplaciano.items()}
    comprobaciones.append(_comprobacion(
        "lrc_leyes_recomputo",
        ley_94.get("detalle") == resumen
        and ley_95.get("detalle") == cauchy
        and ley_95.get("k33") == k33
        and ley_96.get("gram") == gram
        and ley_96.get("dualidad") == dualidad))
    cierre = leyes.get("H_UNI_97", {})
    comprobaciones.append(_comprobacion(
        "lrc_cierre",
        cierre.get("sin_float") is True
        and cierre.get("sin_rutas_absolutas") is True
        and cierre.get("leyes_ok") is True
        and cierre.get("modos_totales") == 30
        and cierre.get("mecanismos") == 5))
    comprobaciones.append(_comprobacion(
        "lrc_limites",
        isinstance(bloque.get("limites"), dict)
        and len(bloque.get("limites", {})) == 10,
        sorted(bloque.get("limites", {}))))
    comprobaciones.append(_comprobacion(
        "lrc_lectura",
        isinstance(bloque.get("lectura"), str)
        and bool(bloque.get("lectura"))))
    comprobaciones.append(_comprobacion(
        "lrc_todas", bloque.get("todas") is True))
    return comprobaciones


def _estructura_mcp(bloque):
    """Comprueba ``maxwell_calladine_prestress`` (v0.23.0).

    Recalcula la identidad de Maxwell-Calladine en los diecisiete casos, las
    matrices de tensiones ``Omega`` con la incidencia ``B`` y los menores
    principales, la dualidad de Gale de ``K5`` y los certificados de
    prestress de ``K5`` y ``K6`` frente al control negativo de la conica.
    La igualdad del diccionario completo detecta cualquier campo alterado
    aunque el sello se haya rehecho.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("mcp_presente", False, None)]
    comprobaciones = [_comprobacion("mcp_presente", True)]
    comprobaciones.append(_comprobacion(
        "mcp_claves",
        set(bloque) == {"maxwell", "tensiones", "gale", "prestress",
                        "leyes", "todas", "limites"},
        sorted(bloque)))

    from . import maxwell_calladine_prestress as mcp
    from .laplaciano_rigidez_cauchy_dualidad import analisis_laplaciano

    try:
        laplaciano = analisis_laplaciano()
        leyes = {
            "H_UNI_98": mcp.ley_maxwell(laplaciano),
            "H_UNI_99": mcp.ley_matriz_tensiones(),
            "H_UNI_100": mcp.ley_gale(),
            "H_UNI_101": mcp.ley_prestress(),
        }
        leyes["H_UNI_102"] = mcp.ley_cierre(
            leyes, leyes["H_UNI_98"]["autotensiones_totales"])
        maxwell = leyes["H_UNI_98"]["detalle"]
        tensiones = leyes["H_UNI_99"]["detalle"]
    except (KeyError, TypeError, ValueError, IndexError, ZeroDivisionError):
        leyes = maxwell = tensiones = None
    comprobaciones.append(_comprobacion(
        "mcp_maxwell", maxwell is not None
        and bloque.get("maxwell") == maxwell))
    dimensiones = {"k33_2d": 2}
    comprobaciones.append(_comprobacion(
        "mcp_diecisiete",
        isinstance(maxwell, dict) and len(maxwell) == 17
        and all(d.get("grados_internos", 0) - d.get("autotensiones", 0)
                == (dimensiones.get(nombre, 3) * d.get("vertices", 0)
                    - dimensiones.get(nombre, 3)
                    * (dimensiones.get(nombre, 3) + 1) // 2
                    - d.get("aristas", 0))
                for nombre, d in maxwell.items())))
    comprobaciones.append(_comprobacion(
        "mcp_tensiones", tensiones is not None
        and bloque.get("tensiones") == tensiones
        and tensiones.get("k33_conica", {}).get("cota_rango") == 3
        and tensiones.get("k33_conica", {}).get("rangos") == [3]
        and tensiones.get("k5", {}).get("rangos") == [1]
        and tensiones.get("k6", {}).get("rangos") == [1, 2, 1]
        and all(base.get("incidencia_ok") is True
                and base.get("menores_total", 0) > 0
                and base.get("psd_menores") == (base.get("menores_negativos")
                                                == 0)
                for dato in tensiones.values()
                for base in dato.get("base", []))))
    comprobaciones.append(_comprobacion(
        "mcp_gale",
        leyes is not None
        and bloque.get("gale") == leyes["H_UNI_100"]
        and leyes["H_UNI_100"]["rango"] == 1
        and leyes["H_UNI_100"]["inercia"] == [1, 0, 4]
        and leyes["H_UNI_100"]["semidefinida"] is True))
    comprobaciones.append(_comprobacion(
        "mcp_prestress",
        leyes is not None
        and bloque.get("prestress") == leyes["H_UNI_101"]
        and leyes["H_UNI_101"]["k6"]["rango"] == 2
        and leyes["H_UNI_101"]["k6"]["inercia"] == [2, 0, 4]
        and leyes["H_UNI_101"]["k6"]["semidefinida"] is True
        and leyes["H_UNI_101"]["k6"]["menores_negativos"] == 0
        and leyes["H_UNI_101"]["conica"]["inercias"] == [[2, 1, 3]]
        and leyes["H_UNI_101"]["conica"]["indefinida"] is True
        and leyes["H_UNI_101"]["contraste_h95"]["ok"] is True))
    comprobaciones.append(_comprobacion(
        "mcp_leyes",
        leyes is not None
        and bloque.get("leyes") == leyes
        and set(bloque.get("leyes", {})) == {
            "H_UNI_98", "H_UNI_99", "H_UNI_100", "H_UNI_101",
            "H_UNI_102"}))
    comprobaciones.append(_comprobacion(
        "mcp_cierre",
        leyes is not None
        and leyes["H_UNI_102"]["se_cumple"] is True
        and leyes["H_UNI_102"]["sin_float"] is True
        and leyes["H_UNI_102"]["sin_rutas_absolutas"] is True
        and leyes["H_UNI_102"]["casos"] == 17
        and leyes["H_UNI_102"]["autotensiones"] == 5))
    comprobaciones.append(_comprobacion(
        "mcp_limites",
        isinstance(bloque.get("limites"), dict)
        and len(bloque.get("limites", {})) == 7,
        sorted(bloque.get("limites", {}))))
    comprobaciones.append(_comprobacion(
        "mcp_todas", bloque.get("todas") is True))
    return comprobaciones


def _estructura_r4d(bloque):
    """Comprueba ``rigidez_4d_simetria_no_psd`` (v0.24.0).

    Recalcula el bloque completo desde cero con eliminacion exacta y lo
    compara con el recibo.  La igualdad del diccionario detecta cualquier
    campo alterado aunque el sello se haya rehecho; las comprobaciones por
    seccion localizan el fallo.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("r4d_presente", False, None)]
    comprobaciones = [_comprobacion("r4d_presente", True)]
    comprobaciones.append(_comprobacion(
        "r4d_claves",
        set(bloque) == {"maxwell", "tensiones", "simetria", "no_psd",
                        "leyes", "todas", "limites"},
        sorted(bloque)))

    from . import rigidez_4d_simetria_no_psd as r4d

    try:
        actual = r4d.construir_rigidez_4d_simetria_no_psd()
    except (KeyError, TypeError, ValueError, IndexError, ZeroDivisionError):
        actual = None
    comprobaciones.append(_comprobacion(
        "r4d_maxwell",
        actual is not None
        and bloque.get("maxwell") == actual["maxwell"]
        and actual["maxwell"].get("dieciseis_celdas", {}).get("rango") == 22
        and actual["maxwell"].get("teseracto", {})
        .get("grados_internos") == 22
        and actual["maxwell"].get("veinticuatro_celdas", {})
        .get("aristas") == 96))
    comprobaciones.append(_comprobacion(
        "r4d_tensiones",
        actual is not None
        and bloque.get("tensiones") == actual["tensiones"]
        and actual["tensiones"].get("dieciseis_celdas", {})
        .get("rangos") == [2, 2]
        and actual["tensiones"].get("veinticuatro_celdas", {})
        .get("cota_rango") == 19))
    comprobaciones.append(_comprobacion(
        "r4d_simetria",
        actual is not None
        and bloque.get("simetria") == actual["simetria"]
        and actual["simetria"].get("dieciseis_celdas", {})
        .get("frecuencias") == {"-1": 128, "0": 192, "2": 64}
        and actual["simetria"].get("veinticuatro_celdas", {})
        .get("trivial") == 0))
    comprobaciones.append(_comprobacion(
        "r4d_no_psd",
        actual is not None
        and bloque.get("no_psd") == actual["no_psd"]
        and actual["no_psd"]["sin_psd"] is True
        and actual["no_psd"]["contraste"]["inercia"] == [2, 0, 4]))
    comprobaciones.append(_comprobacion(
        "r4d_leyes",
        actual is not None
        and bloque.get("leyes") == actual["leyes"]
        and set(bloque.get("leyes", {})) == {
            "H_UNI_103", "H_UNI_104", "H_UNI_105", "H_UNI_106",
            "H_UNI_107"}))
    comprobaciones.append(_comprobacion(
        "r4d_cierre",
        actual is not None
        and actual["leyes"]["H_UNI_107"]["se_cumple"] is True
        and actual["leyes"]["H_UNI_107"]["sin_float"] is True
        and actual["leyes"]["H_UNI_107"]["sin_rutas_absolutas"] is True
        and actual["leyes"]["H_UNI_107"]["fuera_de_alcance"]
        == ["600-celdas", "120-celdas"]))
    comprobaciones.append(_comprobacion(
        "r4d_limites",
        actual is not None
        and bloque.get("limites") == actual["limites"]
        and actual["limites"]["vertices_max"] == 24
        and actual["limites"]["aristas_max"] == 96))
    comprobaciones.append(_comprobacion(
        "r4d_todas", actual is not None and bloque.get("todas") is True
        and actual["todas"] is True))
    return comprobaciones


def _estructura_ape(bloque):
    """Comprueba ``atlas_prestress_estructural`` (v0.24.0).

    Recalcula desde cero los seis cierres ``H_UNI_108``-``H_UNI_113`` y
    compara el bloque completo con el recibo; la igualdad detecta campos
    alterados aunque el sello se haya rehecho.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("ape_presente", False, None)]
    comprobaciones = [_comprobacion("ape_presente", True)]
    comprobaciones.append(_comprobacion(
        "ape_claves",
        set(bloque) == {"codim2", "bisagra", "k6_espectral", "conica",
                        "escalera", "mecanismos", "leyes", "todas",
                        "limites"},
        sorted(bloque)))

    from . import atlas_prestress_estructural as ape

    try:
        actual = ape.construir_atlas_prestress_estructural()
    except (KeyError, TypeError, ValueError, IndexError, ZeroDivisionError):
        actual = None
    comprobaciones.append(_comprobacion(
        "ape_codim2",
        actual is not None
        and bloque.get("codim2") == actual["codim2"]
        and all(d["omega_igual_ggt"] and d["cuadrado_identidad"]
                and d["proyector_idempotente"] and d["rango"] == 1
                and d["autotensiones"] == 1
                for d in actual["codim2"].values())
        and actual["codim2"]["d4"]["norma_cuadrado"] == "14"))
    comprobaciones.append(_comprobacion(
        "ape_bisagra",
        actual is not None
        and bloque.get("bisagra") == actual["bisagra"]
        and actual["bisagra"]["pares"]["2,3"]["grados_internos"] == 0
        and all(d["grados_internos"] == 1
                for clave, d in actual["bisagra"]["pares"].items()
                if clave != "2,3")))
    comprobaciones.append(_comprobacion(
        "ape_k6",
        actual is not None
        and bloque.get("k6_espectral") == actual["k6_espectral"]
        and actual["k6_espectral"]["descomposicion"] is True
        and actual["k6_espectral"]["cuadrado_12"] is True
        and actual["k6_espectral"]["traza"] == "24"
        and actual["k6_espectral"]["rango"] == 2
        and actual["k6_espectral"]["inercia"] == [2, 0, 4]
        and actual["k6_espectral"]["rango_afin"] == 4))
    comprobaciones.append(_comprobacion(
        "ape_conica",
        actual is not None
        and bloque.get("conica") == actual["conica"]
        and actual["conica"]["saturacion"]["inercia"] == [2, 1, 3]
        and actual["conica"]["saturacion"]["menores_negativos"] == 35
        and actual["conica"]["biparticiones"]["alterna_es_psd"] is True
        and actual["conica"]["biparticiones"]["etiquetas_psd"]
        == ["ABABAB"]))
    comprobaciones.append(_comprobacion(
        "ape_escalera",
        actual is not None
        and bloque.get("escalera") == actual["escalera"]
        and actual["escalera"]["grados_internos"] == [3, 4, 7]
        and actual["escalera"]["autotensiones"] == [0, 1, 4]
        and actual["escalera"]["invariante_dof_menos_s"] is True))
    comprobaciones.append(_comprobacion(
        "ape_mecanismos",
        actual is not None
        and bloque.get("mecanismos") == actual["mecanismos"]
        and len(actual["mecanismos"]) == 5
        and all(d["dimension_interna"] == 1 and d["global"]
                for d in actual["mecanismos"].values())))
    comprobaciones.append(_comprobacion(
        "ape_leyes",
        actual is not None
        and bloque.get("leyes") == actual["leyes"]
        and set(bloque.get("leyes", {})) == {
            "H_UNI_108", "H_UNI_109", "H_UNI_110", "H_UNI_111",
            "H_UNI_112", "H_UNI_113"}))
    comprobaciones.append(_comprobacion(
        "ape_cierre",
        actual is not None
        and actual["leyes"]["H_UNI_113"]["se_cumple"] is True
        and actual["leyes"]["H_UNI_113"]["sin_float"] is True
        and actual["leyes"]["H_UNI_113"]["sin_rutas_absolutas"] is True
        and actual["leyes"]["H_UNI_113"]["leyes_ok"] is True))
    comprobaciones.append(_comprobacion(
        "ape_limites",
        actual is not None
        and bloque.get("limites") == actual["limites"]
        and actual["limites"]["leyes"] == 6
        and actual["limites"]["dimensiones_codim2"] == 3
        and actual["limites"]["biparticiones"] == 10
        and actual["limites"]["casos_suprimidos"] == 5))
    comprobaciones.append(_comprobacion(
        "ape_todas", actual is not None and bloque.get("todas") is True
        and actual["todas"] is True))
    return comprobaciones


def _estructura_est(bloque):
    """Comprueba ``estratos_gauge_afin`` (v0.25.0).

    Recalcula desde cero ``H_UNI_114``-``H_UNI_119`` (capa afin, obstruccion
    escalar, gauge de escala, teorema de rango uno y refutacion de ``H5``) y
    compara el bloque completo con el recibo.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("est_presente", False, None)]
    comprobaciones = [_comprobacion("est_presente", True)]
    comprobaciones.append(_comprobacion(
        "est_claves",
        set(bloque) == {"afin", "soporte", "escalar", "gauge", "rango_uno",
                        "h5", "leyes", "todas", "limites"},
        sorted(bloque)))

    from . import estratos_gauge_afin as ega

    try:
        actual = ega.construir_estratos_gauge_afin()
    except (KeyError, TypeError, ValueError, IndexError, ZeroDivisionError):
        actual = None
    comprobaciones.append(_comprobacion(
        "est_afin",
        actual is not None
        and bloque.get("afin") == actual["afin"]
        and set(actual["afin"]) == {"k5", "k6", "conica",
                                    "dieciseis_celdas",
                                    "veinticuatro_celdas"}
        and all(d["identidad_rigidez"] and d["base_identica"]
                and d["omega_identicas"] and d["determinante"] == 3
                and d["rango"] == d["rango_imagen"]
                and d["autotensiones"] == d["autotensiones_imagen"]
                for d in actual["afin"].values())))
    comprobaciones.append(_comprobacion(
        "est_soporte",
        actual is not None
        and bloque.get("soporte") == actual["soporte"]
        and actual["soporte"]["base"]["moviles"] == list(range(19))
        and actual["soporte"]["base"]["fijos"] == [19]
        and actual["soporte"]["diag_2_1_1"]["moviles"] == list(range(20))
        and all(d["rango"] == 53 for d in (
            actual["soporte"]["base"], actual["soporte"]["diag_2_1_1"],
            actual["soporte"]["diag_1_2_1"],
            actual["soporte"]["diag_1_1_2"],
            actual["soporte"]["reflexion_ortogonal"]))))
    comprobaciones.append(_comprobacion(
        "est_escalar",
        actual is not None
        and bloque.get("escalar") == actual["escalar"]
        and all(d["traza_doble_tau"] and d["proyeccion_inyectiva"]
                for d in actual["escalar"]["casos"].values())
        and actual["escalar"]["casos"]["k5"]["todas_psd"] is True
        and actual["escalar"]["casos"]["dieciseis_celdas"]["tau_nulo"]
        is True
        and actual["escalar"]["casos"]["veinticuatro_celdas"]
        ["todas_indefinidas"] is True
        and actual["escalar"]["k6_uniforme"]["inercia"] == [2, 0, 4]))
    comprobaciones.append(_comprobacion(
        "est_escala",
        actual is not None
        and bloque.get("gauge", {}).get("escala") == actual["gauge"]["escala"]
        and all(d["rango_invariante"] and d["inercia_esperada"]
                for d in actual["gauge"]["escala"].values())
        and set(actual["gauge"]["escala"]) == {"k5", "k6", "conica",
                                               "dieciseis_celdas"}))
    comprobaciones.append(_comprobacion(
        "est_proyector",
        actual is not None
        and bloque.get("gauge", {}).get("proyector")
        == actual["gauge"]["proyector"]
        and actual["gauge"]["proyector"]["k5"]["cumple"] is True
        and actual["gauge"]["proyector"]["k6_rango_uno"]["cumple"] is True
        and actual["gauge"]["proyector"]["k6_uniforme"]["cumple"] is True
        and actual["gauge"]["proyector"]["k6_rango_dos"]["cumple"] is False
        and actual["gauge"]["proyector"]["conica"]["cumple"] is False))
    comprobaciones.append(_comprobacion(
        "est_censo",
        actual is not None
        and bloque.get("gauge", {}).get("censo") == actual["gauge"]["censo"]
        and actual["gauge"]["censo"]["automorfismos"] == 36
        and actual["gauge"]["censo"]["menores"] == {"17": 16, "35": 20}
        and actual["gauge"]["censo"]["inercias"]
        == {"1,2,3": 16, "2,1,3": 20}))
    comprobaciones.append(_comprobacion(
        "est_rango_uno",
        actual is not None
        and bloque.get("rango_uno") == actual["rango_uno"]
        and actual["rango_uno"]["k6"]["aisladas"] == 3
        and actual["rango_uno"]["k6"]["soportes"]
        == [[0, 1, 2, 3], [0, 1, 4, 5], [2, 3, 4, 5]]
        and actual["rango_uno"]["k6"]["infinitas"] is True
        and len(actual["rango_uno"]["k6"]["familias"]) == 1
        and actual["rango_uno"]["k6"]["familias"][0]["dependencias"] == 2
        and actual["rango_uno"]["k6"]["generan_S"] is True
        and actual["rango_uno"]["k6"]["tuplas_con_cero"]
        == {"5": 6, "6": 1}))
    comprobaciones.append(_comprobacion(
        "est_h5",
        actual is not None
        and bloque.get("h5") == actual["h5"]
        and actual["h5"]["mismo_atlas"] is True
        and actual["h5"]["ninguna_afin"] is True
        and len(actual["h5"]["variantes"]) == 3
        and all(not d["afin_equivalente"] and d["rango"] == 11
                and d["soporte"] == [0, 1, 2, 3, 4, 5]
                for d in actual["h5"]["variantes"].values())))
    comprobaciones.append(_comprobacion(
        "est_leyes",
        actual is not None
        and bloque.get("leyes") == actual["leyes"]
        and set(bloque.get("leyes", {})) == {
            "H_UNI_114", "H_UNI_115", "H_UNI_116", "H_UNI_117",
            "H_UNI_118", "H_UNI_119"}))
    comprobaciones.append(_comprobacion(
        "est_cierre",
        actual is not None
        and actual["leyes"]["H_UNI_119"]["se_cumple"] is True
        and actual["leyes"]["H_UNI_119"]["sin_float"] is True
        and actual["leyes"]["H_UNI_119"]["sin_rutas_absolutas"] is True
        and actual["leyes"]["H_UNI_119"]["leyes_ok"] is True
        and actual["leyes"]["H_UNI_119"]["indice_progresivo"]
        == "ESTADO_PROGRESIVO_PUENTE.json"))
    comprobaciones.append(_comprobacion(
        "est_limites",
        actual is not None
        and bloque.get("limites") == actual["limites"]
        and actual["limites"] == {"casos_afines": 5, "casos_escalar": 5,
                                  "automorfismos": 36,
                                  "direcciones_aisladas": 3,
                                  "familias_rango_uno": 1,
                                  "variantes_h5": 3, "leyes": 6}))
    comprobaciones.append(_comprobacion(
        "est_todas", actual is not None and bloque.get("todas") is True
        and actual["todas"] is True))
    return comprobaciones


def _estructura_gac(bloque):
    """Comprueba ``gale_afin_circuitos`` (v0.27.0).

    Recalcula desde cero ``H_UNI_125``-``H_UNI_134`` (forma de Gale,
    rango uno, circuitos, invariancia, limite de Colin de Verdiere,
    cables, dualidad de pares, diamante, invariancia proyectiva y pegado
    en un vertice) y compara el bloque completo con el recibo.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("gac_presente", False, None)]
    comprobaciones = [_comprobacion("gac_presente", True)]
    comprobaciones.append(_comprobacion(
        "gac_claves",
        set(bloque) == {"forma_gale", "rango_uno", "circuitos", "invariancia",
                        "limite_cdv", "cables", "dualidad", "diamante",
                        "invar_proy", "pegado", "leyes", "todas", "limites"},
        sorted(bloque)))

    from . import gale_afin_circuitos as gac
    from .exacto import a_jsonable

    bloque = a_jsonable(bloque)
    try:
        actual = a_jsonable(gac.construir_gale_afin_circuitos())
    except (KeyError, TypeError, ValueError, IndexError, ZeroDivisionError):
        actual = None
    comprobaciones.append(_comprobacion(
        "gac_forma_gale",
        actual is not None
        and bloque.get("forma_gale") == actual["forma_gale"]
        and actual["forma_gale"]["censo_total"] == 756
        and actual["forma_gale"]["configuraciones"]["octaedro_r3"]["censo"]
        == 27
        and actual["forma_gale"]["configuraciones"]["rejilla_r2"]["censo"]
        == 729
        and all(c["se_cumple"] and c["censo"] == c["unicidad"] == c["psd"]
                and c["censo"] == c["rango"] == c["inercia"]
                and c["k"] == c["n"] - c["d"] - 1
                for c in actual["forma_gale"]["configuraciones"].values())))
    comprobaciones.append(_comprobacion(
        "gac_rango_uno",
        actual is not None
        and bloque.get("rango_uno") == actual["rango_uno"]
        and len(actual["rango_uno"]["direcciones"]) == 4
        and all(c["se_cumple"] and c["clique"] and c["cero_fuera"]
                and c["factoriza"] and c["tamano"] >= c["dim_afin"] + 2
                for c in actual["rango_uno"]["direcciones"])
        and actual["rango_uno"]["reciproco_falso"]["pares_no_nulos"] == 15
        and actual["rango_uno"]["reciproco_falso"]["pares_totales"] == 15
        and actual["rango_uno"]["reciproco_falso"]["rango"] == 2
        and actual["rango_uno"]["reciproco_falso"]["psd"] is True))
    comprobaciones.append(_comprobacion(
        "gac_circuitos",
        actual is not None
        and bloque.get("circuitos") == actual["circuitos"]
        and actual["circuitos"]["censo"] == {"4": 3, "6": 1}
        and actual["circuitos"]["sin_soporte_d_mas_2"] is True
        and sum(1 for c in actual["circuitos"]["detalles"] if c["minimo"])
        == 3))
    comprobaciones.append(_comprobacion(
        "gac_invariancia",
        actual is not None
        and bloque.get("invariancia") == actual["invariancia"]
        and actual["invariancia"]["casos"]["afin"]["cambio_identidad"] is True
        and actual["invariancia"]["casos"]["afin"]["psi_igual"] is True
        and actual["invariancia"]["casos"]["afin"]["determinante"] == 8
        and actual["invariancia"]["casos"]["proyectiva"][
            "cambio_identidad"] is False
        and actual["invariancia"]["casos"]["proyectiva"]["psi_igual"] is False
        and actual["invariancia"]["casos"]["proyectiva"][
            "determinante"] == 2
        and all(c["omega_igual"] and c["se_cumple"]
                for c in actual["invariancia"]["casos"].values())))
    comprobaciones.append(_comprobacion(
        "gac_limite_cdv",
        actual is not None
        and bloque.get("limite_cdv") == actual["limite_cdv"]
        and actual["limite_cdv"]["eps"] == "1/100"
        and actual["limite_cdv"]["casos"]["psi_identidad"]["patron_roto"]
        is True
        and actual["limite_cdv"]["casos"]["psi_identidad"]["pares_nulos"] == 4
        and actual["limite_cdv"]["casos"]["psi_identidad"]["inercia_antes"]
        == [2, 0, 4]
        and actual["limite_cdv"]["casos"]["psi_identidad"][
            "inercia_despues"] == [2, 1, 3]
        and actual["limite_cdv"]["casos"]["psi_2_1_1_1"]["patron_roto"]
        is False))
    comprobaciones.append(_comprobacion(
        "gac_cables",
        actual is not None
        and bloque.get("cables") == actual["cables"]
        and actual["cables"]["psi_definidas_positivas"] == 10
        and actual["cables"]["psi_todas_negativas"] == 0
        and actual["cables"]["clases_afines"] == 4
        and actual["cables"]["pares_separados"] == 6
        and len(actual["cables"]["bisagra"]) == 4
        and all(c["rango"] == 11 and c["dof"] == 1 and c["s"] == 0
                for c in actual["cables"]["bisagra"].values())
        and actual["cables"]["teorema_dimension"][
            "vectores_maximos_r2"] == 3))
    comprobaciones.append(_comprobacion(
        "gac_dualidad",
        actual is not None
        and bloque.get("dualidad") == actual["dualidad"]
        and len(actual["dualidad"]["casos"]) == 14
        and len(actual["dualidad"]["defecto_casos"]) == 17
        and all(c["se_cumple"] and c["s"] == c["M"] - c["rankPhi"]
                and c["dof"] == c["Ebar"] - c["rankPhi"]
                for c in actual["dualidad"]["casos"].values())
        and actual["dualidad"]["colineales_r3"]["defecto"] == 5
        and all(c["se_cumple"] and c["defecto"] == c["dof_R"] - c["dof_phi"]
                for c in actual["dualidad"]["defecto_casos"].values())))
    comprobaciones.append(_comprobacion(
        "gac_diamante",
        actual is not None
        and bloque.get("diamante") == actual["diamante"]
        and actual["diamante"]["total_casos"] == 22
        and actual["diamante"]["fallos"] == 0
        and len(actual["diamante"]["casos"]) == 22
        and all(c["se_cumple"]
                and c["dof_phi"] + c["rankPhi"] == c["Ebar"]
                and c["s"] + c["rankPhi"] == c["M"]
                and c["dof_R"] + c["rankR"] == c["N"]
                and c["s"] + c["rankR"] == c["E"]
                and c["rankR"] - c["rankPhi"] == c["E"] - c["M"]
                and c["dof_phi"] + c["rankR"] == c["N"] - c["defecto"]
                and c["M"] + c["N"] == c["E"] + c["Ebar"] + c["defecto"]
                for c in actual["diamante"]["casos"].values())))
    comprobaciones.append(_comprobacion(
        "gac_invar_proy",
        actual is not None
        and bloque.get("invar_proy") == actual["invar_proy"]
        and set(actual["invar_proy"]["casos"]) == {
            "cubo", "k33_plano", "k4_plano", "octaedro"}
        and sum(len(c["transformadas"])
                for c in actual["invar_proy"]["casos"].values()) == 12
        and all(t["se_cumple"] and t["determinante"] != 0
                and (t["s"], t["dof"], t["rankPhi"], t["rankR"])
                == (c["base"]["s"], c["base"]["dof"],
                    c["base"]["rankPhi"], c["base"]["rankR"])
                for c in actual["invar_proy"]["casos"].values()
                for t in c["transformadas"])
        and actual["invar_proy"]["singular_k33"]["determinante"] == 0
        and actual["invar_proy"]["singular_k33"]["cambia"] is True
        and actual["invar_proy"]["singular_k33"]["s"] == 4
        and actual["invar_proy"]["singular_k33"]["rankPhi"] == 6))
    comprobaciones.append(_comprobacion(
        "gac_pegado",
        actual is not None
        and bloque.get("pegado") == actual["pegado"]
        and len(actual["pegado"]["casos"]) == 9
        and all(c["se_cumple"] and c["s"] == c["s_esperado"]
                and c["dof_R"] == c["dof_esperado"]
                for c in actual["pegado"]["casos"].values())))
    comprobaciones.append(_comprobacion(
        "gac_leyes",
        actual is not None
        and bloque.get("leyes") == actual["leyes"]
        and set(bloque.get("leyes", {})) == {
            "H_UNI_%d" % i for i in range(125, 135)}
        and all(ley["se_cumple"] and ley["sin_float"]
                and ley["sin_rutas_absolutas"]
                for ley in actual["leyes"].values())))
    comprobaciones.append(_comprobacion(
        "gac_limites",
        actual is not None
        and bloque.get("limites") == actual["limites"]
        and actual["limites"] == {
            "censo_psi": 756, "casos_dualidad": 14, "casos_diamante": 22,
            "casos_pegado": 9, "transformadas": 12, "leyes": 10}))
    comprobaciones.append(_comprobacion(
        "gac_todas",
        actual is not None
        and actual["todas"] is True
        and bloque.get("todas") is True))
    return comprobaciones


def _estructura_scc(bloque):
    """Comprueba ``sesenta_celdas_y_cables`` (v0.28.0).

    Recalcula desde cero ``H_UNI_135``-``H_UNI_137`` (cota universal del
    rango, cierre exacto de las 600-celdas y ausencia de autotension de
    solo cables) y compara el bloque completo con el recibo.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("scc_presente", False, None)]
    comprobaciones = [_comprobacion("scc_presente", True)]
    comprobaciones.append(_comprobacion(
        "scc_claves",
        set(bloque) == {"cota_universal", "sesenta_celdas", "cables",
                        "leyes", "todas", "limites"},
        sorted(bloque)))

    from . import sesenta_celdas_y_cables as scc
    from .exacto import a_jsonable

    bloque = a_jsonable(bloque)
    try:
        actual = a_jsonable(scc.construir_sesenta_celdas_y_cables())
    except (KeyError, TypeError, ValueError, IndexError, ZeroDivisionError):
        actual = None
    if actual is None:
        return comprobaciones + [_comprobacion("scc_recomputo", False, None)]

    cota = actual["cota_universal"]
    comprobaciones.append(_comprobacion(
        "scc_cota",
        bloque.get("cota_universal") == cota
        and cota["formula"] == "rank R <= d n - C(d+1, 2)"
        and cota["movimientos_maxwell"] == "d + C(d, 2) = C(d+1, 2)"
        and len(cota["casos"]) == 10
        and all(c["se_cumple"] and c["en_nucleo"] and c["rankR"] <= c["cota"]
                and (c["degenerada"] or c["rankR"] <= c["cota_maxwell"])
                for c in cota["casos"].values())
        and cota["igualdades"] == [
            "celda24_r4", "k4_r2", "k5_r2", "k6_r3", "octaedro_r3",
            "ortoplex_r4", "sesenta_celdas"]
        and cota["degenerados"] == ["colineal_r3", "coplanar_r3"]
        and cota["contraejemplos"] == []
        and cota["casos"]["sesenta_celdas"]["igualdad"] is True
        and cota["casos"]["sesenta_celdas"]["rankR"] == 470
        and cota["casos"]["sesenta_celdas"]["cota_maxwell"] == 470
        and cota["casos"]["cubo_r4"]["holgura_maxwell"] == 22
        and cota["casos"]["coplanar_r3"]["rankR"] == 7
        and cota["casos"]["colineal_r3"]["rango_movimientos"] == 5
        and cota["casos"]["colineal_r3"]["transversal"] is False))
    seis = actual["sesenta_celdas"]
    comprobaciones.append(_comprobacion(
        "scc_sesenta",
        bloque.get("sesenta_celdas") == seis
        and seis["vertices"] == 120
        and seis["aristas"] == 720
        and seis["grado"] == [12]
        and seis["pares_antipodales"] == 60
        and seis["sin_puntos_fijos"] is True
        and seis["involucion"] is True
        and seis["aristas_antipodales"] is True
        and seis["rango_homogeneo"] == 5
        and seis["dim_afin"] == 4
        and seis["rango_representantes"] == 5
        and seis["dim_W"] == 115
        and seis["dim_W_antipodal"] == 55
        and seis["movimientos"] == 10
        and seis["movimientos_independientes"] == 10
        and seis["movimientos_en_nucleo"] is True
        and seis["cota_maxwell"] == 470
        and seis["rango_modular_maximo"] == 470
        and seis["rango_exacto"] == 470
        and seis["s"] == 250
        and sorted(seis["rangos_modulares"]) == [
            "11", "19", "29", "31", "41", "59", "61"]
        and all(r == 470 for r in seis["rangos_modulares"].values())))
    cables = actual["cables"]
    comprobaciones.append(_comprobacion(
        "scc_cables",
        bloque.get("cables") == cables
        and cables["cota_simplejo"] == "d + 1"
        and len(cables["certificados"]) == 11
        and all(c["se_cumple"] and c["unico_maximo"] and c["rty_no_negativo"]
                and c["rty_no_nulo"] for c in cables["certificados"].values())
        and cables["certificados"]["sesenta_celdas"]["s"] == 250
        and len(cables["simplejos"]) == 3
        and all(c["se_cumple"] and c["gram_negativa"] and c["diagonal"]
                and c["suma_nula"] and c["rango"] == c["d"]
                and c["n"] == c["d"] + 1
                for c in cables["simplejos"].values())))
    comprobaciones.append(_comprobacion(
        "scc_leyes",
        bloque.get("leyes") == actual["leyes"]
        and set(bloque.get("leyes", {})) == {
            "H_UNI_135", "H_UNI_136", "H_UNI_137"}
        and all(ley["se_cumple"] and ley["sin_float"]
                and ley["sin_rutas_absolutas"]
                for ley in actual["leyes"].values())))
    comprobaciones.append(_comprobacion(
        "scc_limites",
        bloque.get("limites") == actual["limites"]
        and actual["limites"] == {
            "casos_cota": 10, "igualdades_cota": 7, "degenerados_cota": 2,
            "contraejemplos_cota": 0, "vertices_600": 120,
            "aristas_600": 720, "rango_600": 470, "s_600": 250,
            "dim_W_600": 115, "dim_W_antipodal_600": 55, "primos_600": 7,
            "casos_cables": 11, "simplejos": 3, "leyes": 3}))
    comprobaciones.append(_comprobacion(
        "scc_todas",
        actual["todas"] is True and bloque.get("todas") is True))
    return comprobaciones


def _estructura_pm(bloque):
    """Comprueba ``puente_matroidal`` (v0.29.0).

    Recalcula desde cero ``H_UNI_138``-``H_UNI_141`` (complejos canonicos,
    dualidad de Alexander y Tutte, ``RP^2`` no matroidal y la doble banana)
    y compara el bloque completo con el recibo.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("pm_presente", False, None)]
    comprobaciones = [_comprobacion("pm_presente", True)]
    comprobaciones.append(_comprobacion(
        "pm_claves",
        set(bloque) == {"complejos_canonicos", "dualidad_matroidal",
                        "rp2_no_matroidal", "doble_banana", "leyes",
                        "todas", "limites"},
        sorted(bloque)))

    from . import puente_matroidal as pm
    from .exacto import a_jsonable

    bloque = a_jsonable(bloque)
    try:
        actual = a_jsonable(pm.construir_puente_matroidal())
    except (KeyError, TypeError, ValueError, IndexError, ZeroDivisionError):
        actual = None
    if actual is None:
        return comprobaciones + [_comprobacion("pm_recomputo", False, None)]

    canonicos = actual["complejos_canonicos"]
    f_esperados = {
        "3": [3, 3], "4": [4, 6, 4], "5": [5, 10, 10, 5],
        "6": [6, 15, 20, 15, 6], "7": [7, 21, 35, 35, 21, 7]}
    comprobaciones.append(_comprobacion(
        "pm_canonicos",
        bloque.get("complejos_canonicos") == canonicos
        and canonicos["identificacion"] == "Ind(U_{n-1,n}) = d Delta^{n-1}"
        and canonicos["identificacion_erronea"] == "Ind(U_{n-2,n})"
        and sorted(canonicos["casos"]) == ["3", "4", "5", "6", "7"]
        and all(c["es_esfera"] and c["es_matroid"]
                and c["caras"] == (1 << int(n)) - 1
                and c["f_vector"] == f_esperados[n]
                and c["dimension"] == int(n) - 2
                and c["h_vector"] == [1] * int(n)
                and c["no_caras_minimales"] == [(1 << int(n)) - 1]
                and all(campos["cohen_macaulay"]
                        and campos["betti_reducida"][int(n) - 1] == 1
                        for campos in c["campos"].values())
                for n, c in canonicos["casos"].items())
        and canonicos["corpus"]["ciclo_3_frustrado"][
            "solo_falla_total"] is True
        and canonicos["corpus"]["ciclo_3_frustrado"][
            "igual_a_uniforme"] is True
        and canonicos["corpus"]["hipergrafo_ternario"][
            "igual_a_uniforme"] is True
        and all(not c["es_esfera"] and not c["h_todo_unos"]
                for c in canonicos["contraste_esqueleto"].values())))

    dualidad = actual["dualidad_matroidal"]
    comprobaciones.append(_comprobacion(
        "pm_dualidad",
        bloque.get("dualidad_matroidal") == dualidad
        and all(d["todos"] for d in dualidad["dualidad"].values())
        and sum(len(d["desplazamientos"])
                for d in dualidad["dualidad"].values()) == 25
        and dualidad["refutacion"]["coinciden"] is False
        and dualidad["refutacion"]["desplazamiento"] == 1
        and dualidad["refutacion"]["testigo_en_dual_alexander"] is False
        and dualidad["refutacion"]["testigo_en_Ind_M_dual"] is True
        and len(dualidad["tutte"]) == 6
        and all(t["dual_invertido"] for t in dualidad["tutte"].values()
                if "dual_invertido" in t)
        and dualidad["tutte"]["U_{2,3} + U_{1,3}"]["multiplicativo"]
        and dualidad["tutte"]["U_{2,3} + U_{2,3}"]["multiplicativo"]))

    rp2 = actual["rp2_no_matroidal"]
    comprobaciones.append(_comprobacion(
        "pm_rp2",
        bloque.get("rp2_no_matroidal") == rp2
        and rp2["datos"]["vertices"] == 6
        and rp2["datos"]["aristas"] == 15
        and rp2["datos"]["triangulos"] == 10
        and rp2["datos"]["dimension"] == 2
        and rp2["datos"]["matroidal"] is False
        and rp2["datos"]["campos"]["Q"]["cohen_macaulay"] is True
        and rp2["datos"]["campos"]["F_3"]["cohen_macaulay"] is True
        and rp2["datos"]["campos"]["F_2"]["cohen_macaulay"] is False
        and rp2["datos"]["campos"]["F_2"]["betti_reducida"]
        == [0, 0, 1, 1, 0, 0, 0]
        and rp2["datos"]["campos"]["Q"]["betti_reducida"] == [0] * 7
        and rp2["clase_caracteristica"] == 1))

    banana = actual["doble_banana"]
    comprobaciones.append(_comprobacion(
        "pm_banana",
        bloque.get("doble_banana") == banana
        and banana["datos"]["vertices"] == 8
        and banana["datos"]["aristas"] == 18
        and banana["datos"]["grados"] == [4, 4, 4, 4, 4, 4, 6, 6]
        and banana["datos"]["maxwell"] == 18
        and banana["datos"]["sparsity"] == {
            "subconjuntos": 255, "exceso_maximo": 0, "fallos": 0,
            "tight": True}
        and banana["datos"]["rango_rigidez"] == 17
        and banana["datos"]["s"] == 1
        and banana["datos"]["dof"] == 7
        and banana["datos"]["rango_trivial"] == 6
        and banana["datos"]["triviales_independientes"] is True
        and banana["datos"]["flex_en_nucleo"] is True
        and banana["datos"]["flex_no_nulo"] is True
        and banana["datos"]["flex_no_trivial"] is True))

    comprobaciones.append(_comprobacion(
        "pm_leyes",
        bloque.get("leyes") == actual["leyes"]
        and set(bloque.get("leyes", {})) == {
            "H_UNI_138", "H_UNI_139", "H_UNI_140", "H_UNI_141"}
        and all(ley["se_cumple"] and ley["sin_float"]
                and ley["sin_rutas_absolutas"]
                for ley in actual["leyes"].values())))
    comprobaciones.append(_comprobacion(
        "pm_limites",
        bloque.get("limites") == actual["limites"]
        and actual["limites"] == {
            "casos_uniformes": 5, "desplazamientos": 25,
            "casos_tutte": 6, "rp2_vertices": 6, "rp2_aristas": 15,
            "rp2_triangulos": 10, "banana_vertices": 8,
            "banana_aristas": 18, "banana_rango": 17, "banana_s": 1,
            "leyes": 4}))
    comprobaciones.append(_comprobacion(
        "pm_todas",
        actual["todas"] is True and bloque.get("todas") is True))
    return comprobaciones


def _estructura_ri(bloque):
    """Comprueba ``representacion_icosiana`` (v0.30.0).

    Recalcula desde cero ``H_UNI_142``-``H_UNI_144`` (600-celdas como grafo
    de Cayley de ``2I``, descomposicion del espacio de autotensiones como
    modulo de ``2I`` y las 240 raices de ``E8``) y compara el bloque
    completo con el recibo.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("ri_presente", False, None)]
    comprobaciones = [_comprobacion("ri_presente", True)]
    comprobaciones.append(_comprobacion(
        "ri_claves",
        set(bloque) == {"grupo_binario_icosaedrico", "grafo_cayley",
                        "personajes", "autotensiones", "raices_e8",
                        "leyes", "todas", "limites"},
        sorted(bloque)))

    from . import representacion_icosiana as ri
    from .exacto import a_jsonable

    bloque = a_jsonable(bloque)
    try:
        actual = a_jsonable(ri.construir_representacion_icosiana())
    except (KeyError, TypeError, ValueError, IndexError,
            ZeroDivisionError, ArithmeticError):
        actual = None
    if actual is None:
        return comprobaciones + [_comprobacion("ri_recomputo", False, None)]

    grupo = actual["grupo_binario_icosaedrico"]
    comprobaciones.append(_comprobacion(
        "ri_grupo",
        bloque.get("grupo_binario_icosaedrico") == grupo
        and grupo["elementos"] == 120
        and grupo["cerrado"] is True
        and grupo["clases"] == [
            {"orden": o, "parte_real": p, "tamano": t} for o, p, t in (
                (1, "1", 1),
                (2, "-1", 1),
                (3, "-1/2", 20),
                (4, "0", 30),
                (5, "-1/4+1/4*r5", 12),
                (5, "-1/4-1/4*r5", 12),
                (6, "1/2", 20),
                (10, "1/4+1/4*r5", 12),
                (10, "1/4-1/4*r5", 12),
            )]
        and grupo["tamanos"] == [1, 1, 20, 30, 12, 12, 20, 12, 12]
        and grupo["ordenes"] == [1, 2, 3, 4, 5, 5, 6, 10, 10]
        and grupo["centro"] == 2
        and grupo["cociente"] == 60
        and grupo["automorfismo_exterior"] == {
            "imagenes_sl2_5": 120, "homomorfo": True, "biyectiva": True,
            "matriz": "diag(1, 2)"}))


    grafo = actual["grafo_cayley"]
    comprobaciones.append(_comprobacion(
        "ri_grafo",
        bloque.get("grafo_cayley") == grafo
        and grafo["generadores"] == 12
        and grafo["orden_generadores"] == [10]
        and grafo["cerrado_inversos"] is True
        and grafo["aristas"] == 720
        and grafo["grado"] == [12]
        and grafo["coincide_aristas_distancia"] is True
        and grafo["producto_arista"] == "1/4+1/4*r5"
        and grafo["orbitas_aristas"] == 6
        and grafo["tamanos_orbitas"] == [120] * 6
        and grafo["estabilizadores_triviales"] is True
        and grafo["caracter_vertices"] == "chi_reg"
        and grafo["caracter_aristas"] == "6*chi_reg"))

    personajes = actual["personajes"]
    comprobaciones.append(_comprobacion(
        "ri_personajes",
        bloque.get("personajes") == personajes
        and personajes["irreps"] == [
            "1", "2a", "2b", "3a", "3b", "4odd", "4par", "5", "6"]
        and personajes["orden"] == [
            "1", "2a", "3a", "4odd", "5", "2b", "3b", "4par", "6"]
        and personajes["dimensiones"] == {
            "1": 1, "2a": 2, "2b": 2, "3a": 3, "3b": 3,
            "4odd": 4, "4par": 4, "5": 5, "6": 6}
        and sum(d * d for d in personajes["dimensiones"].values()) == 120
        and personajes["ortogonal"] is True
        and personajes["completa"] is True
        and personajes["suma_cuadrados"] == 120
        and personajes["clases"] == [1, 2, 3, 4, 5, 5, 6, 10, 10]
        and len(personajes["tabla"]) == 9
        and all(len(fila) == 9 for fila in personajes["tabla"].values())))

    tensiones = actual["autotensiones"]
    comprobaciones.append(_comprobacion(
        "ri_autotensiones",
        bloque.get("autotensiones") == tensiones
        and tensiones["multiplicidades"] == {
            "1": 5, "2a": 6, "3a": 7, "4odd": 8, "5": 10,
            "2b": 4, "3b": 6, "4par": 8, "6": 12}
        and tensiones["grado"] == 250
        and tensiones["norma"] == 534
        and tensiones["antipoda"] == {
            "traza": "2", "par": 126, "impar": 124}
        and tensiones["descomposicion"]
        == "S = 2*R[2I] + 2*V_2a + 3*1 + V_3a"
        and all(tensiones["identidades"].values())
        and tensiones["concordancia_v028"] == {
            "s_600": 250, "rango_600": 470, "referencia": "H_UNI_136"}))

    raices = actual["raices_e8"]
    comprobaciones.append(_comprobacion(
        "ri_raices_e8",
        bloque.get("raices_e8") == raices
        and raices["elementos"] == 240
        and raices["unidades"] == 120
        and raices["phi_unidades"] == 120
        and raices["disjuntas"] is True
        and raices["normas"] == [4]
        and raices["productos"] == {"-4": 120, "-2": 6720, "0": 15120,
                                    "2": 6720, "4": 240}
        and raices["rango"] == 8
        and raices["rango_mod2"] == 4
        and raices["indice"] == 16
        and raices["det_gram"] == 256
        and raices["det_forma"] == "1"
        and raices["par"] is True
        and raices["todos_en_red"] is True
        and raices["minimales"] == 240
        and raices["identificacion"] == "E8"))

    for nombre in ("H_UNI_142", "H_UNI_143", "H_UNI_144"):
        ley = actual["leyes"][nombre]
        comprobaciones.append(_comprobacion(
            nombre,
            bloque.get("leyes", {}).get(nombre) == ley
            and ley["se_cumple"] is True
            and ley["sin_float"] is True
            and ley["sin_rutas_absolutas"] is True))
    comprobaciones.append(_comprobacion(
        "ri_limites",
        bloque.get("limites") == actual["limites"]
        and actual["limites"] == {
            "clases": 9, "generadores": 12, "aristas": 720,
            "orbitas_aristas": 6, "irreps": 9, "dim_autotensiones": 250,
            "norma_autotensiones": 534, "raices": 240, "rango_e8": 8,
            "leyes": 3}))
    comprobaciones.append(_comprobacion(
        "ri_todas",
        actual["todas"] is True and bloque.get("todas") is True))
    return comprobaciones


def _estructura_ie(bloque):
    """Comprueba ``icosianos_e8`` (v0.31.0).

    Recalcula desde cero ``H_UNI_145``-``H_UNI_147`` (serie theta del
    reticulado icosiano, complejo regular de las 600-celdas y orden del grupo
    de simetria ``W(H4)``) y compara el bloque completo con el recibo.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("ie_presente", False, None)]
    comprobaciones = [_comprobacion("ie_presente", True)]
    comprobaciones.append(_comprobacion(
        "ie_claves",
        set(bloque) == {"serie_theta", "celdas_combinatorias",
                        "grupo_simetria", "leyes", "todas", "limites"},
        sorted(bloque)))

    from . import icosianos_e8 as ie
    from .exacto import a_jsonable

    bloque = a_jsonable(bloque)
    try:
        actual = a_jsonable(ie.construir_icosianos_e8())
    except (KeyError, TypeError, ValueError, IndexError,
            ZeroDivisionError, ArithmeticError):
        actual = None
    if actual is None:
        return comprobaciones + [_comprobacion("ie_recomputo", False, None)]

    theta = actual["serie_theta"]
    comprobaciones.append(_comprobacion(
        "ie_theta",
        bloque.get("serie_theta") == theta
        and theta["raices"] == 240
        and theta["unidades"] == 120
        and theta["phi_unidades"] == 120
        and theta["disjuntas"] is True
        and theta["normas"] == [4]
        and theta["invariantes"] == [1, 1, 1, 1, 2, 2, 2, 2]
        and theta["indice"] == 16
        and theta["clases"] == 16
        and theta["clases_por_nivel"] == [8, 8, 8, 8]
        and theta["niveles"] == [4, 8, 12, 16]
        and theta["r8"] == [1136, 9328, 31808, 74864]
        and theta["minimales_cero"] == 240))

    celdas = actual["celdas_combinatorias"]
    comprobaciones.append(_comprobacion(
        "ie_celdas",
        bloque.get("celdas_combinatorias") == celdas
        and celdas["vertices"] == 120
        and celdas["aristas"] == 720
        and celdas["triangulos"] == 1200
        and celdas["tetraedros"] == 600
        and celdas["regular"] is True
        and celdas["producto_arista"] == "1/4+1/4*r5"
        and celdas["f_vector"] == [120, 720, 1200, 600]
        and celdas["euler"] == 0
        and celdas["celdas_por_vertice"] == [20]
        and celdas["celdas_por_arista"] == [5]
        and celdas["celdas_por_triangulo"] == [2]))

    simetria = actual["grupo_simetria"]
    comprobaciones.append(_comprobacion(
        "ie_simetria",
        bloque.get("grupo_simetria") == simetria
        and simetria["orden_unidades"] == 120
        and simetria["ordenes_generadores"] == [6, 10]
        and simetria["imagen"] == 7200
        and simetria["nucleo"] == 2
        and simetria["reflexion"] == "diag(-1,1,1,1) = -conj"
        and simetria["reflexion_fuera"] is True
        and simetria["normaliza"] is True
        and simetria["orden"] == 14400
        and simetria["cociente"] == 2
        and simetria["reflexiones_raiz"] == 120
        and simetria["exponentes"] == [1, 11, 19, 29]
        and simetria["orden_por_exponentes"] == 14400))

    for nombre in ("H_UNI_145", "H_UNI_146", "H_UNI_147"):
        ley = actual["leyes"][nombre]
        comprobaciones.append(_comprobacion(
            nombre,
            bloque.get("leyes", {}).get(nombre) == ley
            and ley["se_cumple"] is True
            and ley["sin_float"] is True
            and ley["sin_rutas_absolutas"] is True))
    comprobaciones.append(_comprobacion(
        "ie_limites",
        bloque.get("limites") == actual["limites"]
        and actual["limites"] == {
            "clases": 16, "indice": 16, "raices": 240, "aristas": 720,
            "triangulos": 1200, "tetraedros": 600,
            "celdas_por_arista": 5, "orden_W_H4": 14400,
            "puntos_bola": 306049, "leyes": 3}))
    comprobaciones.append(_comprobacion(
        "ie_todas",
        actual["todas"] is True and bloque.get("todas") is True))
    return comprobaciones


def _estructura_cn(bloque):
    """Comprueba ``clases_por_norma`` (v0.32.0).

    Recalcula desde cero ``H_UNI_148`` -- el acoplamiento ``F_2``-lineal
    entre la clase en ``Z^8/L`` y la paridad de la norma, y el reparto exacto
    de ``r_8`` por clases hasta ``n = 96`` -- y compara el bloque completo con
    el recibo.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("cn_presente", False, None)]
    comprobaciones = [_comprobacion("cn_presente", True)]
    comprobaciones.append(_comprobacion(
        "cn_claves",
        set(bloque) == {"acoplamiento", "reparto", "leyes", "todas",
                        "limites"},
        sorted(bloque)))

    from . import clases_por_norma as cn
    from .exacto import a_jsonable

    bloque = a_jsonable(bloque)
    try:
        actual = a_jsonable(cn.construir_clases_por_norma())
    except (KeyError, TypeError, ValueError, IndexError,
            ZeroDivisionError, ArithmeticError):
        actual = None
    if actual is None:
        return comprobaciones + [_comprobacion("cn_recomputo", False, None)]

    acoplamiento = actual["acoplamiento"]
    comprobaciones.append(_comprobacion(
        "cn_acoplamiento",
        bloque.get("acoplamiento") == acoplamiento
        and acoplamiento["clases"] == 16
        and acoplamiento["indice"] == 16
        and acoplamiento["invariantes"] == [1, 1, 1, 1, 2, 2, 2, 2]
        and acoplamiento["funcional_lineal"] is True
        and acoplamiento["acoplamiento"] is True
        and acoplamiento["paridades_probadas"] == 256
        and acoplamiento["subgrupo_orden"] == 8
        and acoplamiento["subgrupo_indice"] == 2
        and acoplamiento["subgrupo_cerrado"] is True
        and len(acoplamiento["subgrupo"]) == 8
        and len(acoplamiento["coset"]) == 8))

    reparto = actual["reparto"]
    comprobaciones.append(_comprobacion(
        "cn_reparto",
        bloque.get("reparto") == reparto
        and reparto["cota"] == 96
        and reparto["niveles_verificados"] == 96
        and reparto["soporte_por_nivel"] is True
        and reparto["conteo_constante"] is True
        and reparto["theta_clase_cero"] is True
        and reparto["identidades"] is True
        and reparto["r8_formula"] is True
        and reparto["niveles"]["20"] == {
            "clases": 8, "clase_cero": 30240, "por_clase": 16128,
            "r8": 143136, "theta": 30240}
        and reparto["nivel_20"]["theta"] == 30240
        and reparto["nivel_20"]["por_clase"] == 16128
        and reparto["nivel_20"]["total"] == 143136
        and reparto["nivel_20"]["coset"] == 0))

    nombre = "H_UNI_148"
    ley = actual["leyes"][nombre]
    comprobaciones.append(_comprobacion(
        nombre,
        bloque.get("leyes", {}).get(nombre) == ley
        and ley["se_cumple"] is True
        and ley["sin_float"] is True
        and ley["sin_rutas_absolutas"] is True))
    comprobaciones.append(_comprobacion(
        "cn_limites",
        bloque.get("limites") == actual["limites"]
        and actual["limites"] == {
            "clases": 16, "subgrupo_orden": 8, "cota": 96,
            "puntos_cota": 353210705, "nivel_20_por_clase": 16128,
            "nivel_20_total": 143136, "leyes": 1}))
    comprobaciones.append(_comprobacion(
        "cn_todas",
        actual["todas"] is True and bloque.get("todas") is True))
    return comprobaciones


def _estructura_gi(bloque):
    """Comprueba ``galois_icosiano`` (v0.33.0).

    Recalcula desde cero ``H_UNI_149``-``H_UNI_151`` -- la involucion de
    Galois ``sigma(p, r) = (p + r, -r)``, la torre ``L > L ^ sigma(L) >
    2 Z^8`` leida en ``F_2^8`` y el cruce con las clases de norma -- y
    compara el bloque completo con el recibo.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("gi_presente", False, None)]
    comprobaciones = [_comprobacion("gi_presente", True)]
    comprobaciones.append(_comprobacion(
        "gi_claves",
        set(bloque) == {"involucion", "torre", "clases_norma", "leyes",
                        "todas", "limites"},
        sorted(bloque)))

    from . import galois_icosiano as gi
    from .exacto import a_jsonable

    bloque = a_jsonable(bloque)
    try:
        actual = a_jsonable(gi.construir_galois_icosiano())
    except (KeyError, TypeError, ValueError, IndexError,
            ZeroDivisionError, ArithmeticError):
        actual = None
    if actual is None:
        return comprobaciones + [_comprobacion("gi_recomputo", False, None)]

    involucion = actual["involucion"]
    comprobaciones.append(_comprobacion(
        "gi_involucion",
        bloque.get("involucion") == involucion
        and involucion["determinante"] in (1, -1)
        and involucion["involucion"] is True
        and involucion["preserva_2z8"] is True
        and involucion["invariantes_sigma_l"] == [1, 1, 1, 1, 2, 2, 2, 2]
        and involucion["indice_sigma_l"] == 16
        and involucion["det_gram_sigma_l"] == 256
        and involucion["det_forma_sigma_l"] == 1
        and involucion["par_sigma_l"] is True
        and involucion["definida_positiva"] is True
        and involucion["norma_minima_sigma_l"] == 4
        and involucion["raices_sigma_l"] == 240))

    torre = actual["torre"]
    comprobaciones.append(_comprobacion(
        "gi_torre",
        bloque.get("torre") == torre
        and torre["dim_l"] == 4
        and torre["dim_sigma_l"] == 4
        and torre["dim_interseccion"] == 2
        and torre["dim_suma"] == 6
        and torre["indice_l"] == 16
        and torre["indice_suma"] == 4
        and torre["indice_interseccion"] == 64
        and torre["indice_l_interseccion"] == 4
        and torre["orden_pegado"] == 16
        and torre["estructura_pegado"] == "(Z/2)^4"
        and torre["interseccion_ortogonal_suma"] is True
        and torre["forma_rango"] == 4
        and torre["forma_no_degenerada"] is True))

    clases = actual["clases_norma"]
    comprobaciones.append(_comprobacion(
        "gi_clases_norma",
        bloque.get("clases_norma") == clases
        and clases["cota"] == 20
        and clases["cosets_pegado"] == [[0, 0, 0, 0], [0, 1, 0, 1],
                                        [1, 0, 1, 0], [1, 1, 1, 1]]
        and clases["cosets_en_activo"] == 4
        and clases["cosets_subconjunto_activo"] is True
        and clases["subgrupo_activo_orden"] == 8
        and clases["theta_l"][4] == 240
        and clases["theta_l"][20] == 30240
        and clases["theta_interseccion"][4] == 48
        and clases["norma_minima_interseccion"] == 4
        and clases["norma_minima_suma"] == 2))

    for nombre in ("H_UNI_149", "H_UNI_150", "H_UNI_151"):
        ley = actual["leyes"][nombre]
        comprobaciones.append(_comprobacion(
            nombre,
            bloque.get("leyes", {}).get(nombre) == ley
            and ley["se_cumple"] is True
            and ley["sin_float"] is True
            and ley["sin_rutas_absolutas"] is True))
    comprobaciones.append(_comprobacion(
        "gi_limites",
        bloque.get("limites") == actual["limites"]
        and actual["limites"] == {
            "dimension": 8, "cota": 20, "indice_l": 16,
            "indice_interseccion": 64, "indice_suma": 4,
            "orden_pegado": 16, "raices_sigma_l": 240, "leyes": 3}))
    comprobaciones.append(_comprobacion(
        "gi_todas",
        actual["todas"] is True and bloque.get("todas") is True))
    return comprobaciones


def _estructura_pg(bloque):
    """Comprueba ``polarizacion_galois`` (v0.34.0).

    Recalcula desde cero ``H_UNI_152``-``H_UNI_154`` -- autoespacios de
    ``sigma``, reparto de las ``48`` raices minimas de ``L ^ sigma(L)``, la
    forma hiperbolica sobre el pegamento ``F_2^4`` y la simetria ``2T`` --
    y compara el bloque completo con el recibo.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("pg_presente", False, None)]
    comprobaciones = [_comprobacion("pg_presente", True)]
    comprobaciones.append(_comprobacion(
        "pg_claves",
        set(bloque) == {"autoespacios", "polarizacion", "simetria", "leyes",
                        "todas", "limites"},
        sorted(bloque)))

    from . import polarizacion_galois as pg
    from .exacto import a_jsonable

    bloque = a_jsonable(bloque)
    try:
        actual = a_jsonable(pg.construir_polarizacion_galois())
    except (KeyError, TypeError, ValueError, IndexError,
            ZeroDivisionError, ArithmeticError):
        actual = None
    if actual is None:
        return comprobaciones + [_comprobacion("pg_recomputo", False, None)]

    auto = actual["autoespacios"]
    comprobaciones.append(_comprobacion(
        "pg_autoespacios",
        bloque.get("autoespacios") == auto
        and auto["dim_plus"] == 4
        and auto["dim_minus"] == 4
        and auto["l_plus_rango"] == 4
        and auto["l_plus_norma4"] == 24
        and auto["l_plus_det_gram"] == 64
        and auto["l_minus_rango"] == 4
        and auto["l_minus_norma4"] == 0
        and auto["l_minus_norma_minima"] == 20
        and auto["ortogonales"] is False
        and auto["indice_lint_plus_minus"] == 16
        and auto["minimos_interseccion"] == 48
        and auto["minimos_fijos"] == 24
        and auto["minimos_mixtos"] == 24
        and auto["minimos_anti"] == 0
        and auto["mixtas_192"] == 192
        and [f["tamano"] for f in auto["cosets"]] == [48, 64, 64, 64]
        and auto["cada_coset_balanceado"] is True))

    pol = actual["polarizacion"]
    comprobaciones.append(_comprobacion(
        "pg_polarizacion",
        bloque.get("polarizacion") == pol
        and pol["w_orden"] == 16
        and pol["q_ceros"] == 10
        and pol["q_unos"] == 6
        and pol["arf"] == 0
        and pol["bien_definida"] is True
        and pol["lbar_isotropo"] is True
        and pol["sigmalbar_isotropo"] is True
        and pol["complementarios"] is True))

    sim = actual["simetria"]
    comprobaciones.append(_comprobacion(
        "pg_simetria",
        bloque.get("simetria") == sim
        and sim["orden_2t"] == 24
        and sim["cerrado"] is True
        and sim["perfil_ordenes"] == {"1": 1, "2": 1, "3": 8, "4": 6,
                                      "6": 8}
        and sim["sigma_preserva_2i"] is False
        and sim["interseccion_2i_sigma"] == 24
        and sim["orbitas_240"] == 10
        and sim["orbitas_48"] == 2
        and sim["orbitas_192"] == 8
        and sim["tamano_orbita"] == 24
        and sim["preserva_l"] is True
        and sim["preserva_sigma_l"] is True))

    for nombre in ("H_UNI_152", "H_UNI_153", "H_UNI_154"):
        ley = actual["leyes"][nombre]
        comprobaciones.append(_comprobacion(
            nombre,
            bloque.get("leyes", {}).get(nombre) == ley
            and ley["se_cumple"] is True
            and ley["sin_float"] is True
            and ley["sin_rutas_absolutas"] is True))
    comprobaciones.append(_comprobacion(
        "pg_limites",
        bloque.get("limites") == actual["limites"]
        and actual["limites"] == {
            "dimension": 8, "cota": 20, "indice_lint": 64,
            "orden_2t": 24, "orbitas_240": 10, "leyes": 3}))
    comprobaciones.append(_comprobacion(
        "pg_todas",
        actual["todas"] is True and bloque.get("todas") is True))
    return comprobaciones


def _estructura_mtc(bloque):
    """Comprueba ``modulo_2t_cosets`` (v0.35.0).

    Recalcula desde cero ``H_UNI_155``-``H_UNI_157`` -- la isometria
    ``sqrt(2)*D4`` de ``L_+`` y de ``O_mix``, el cociente ``2T/Q8 = C3``
    sobre los cosets de ``L`` y la incidencia ``5 x 4`` -- y compara el
    bloque completo con el recibo.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("mtc_presente", False, None)]
    comprobaciones = [_comprobacion("mtc_presente", True)]
    comprobaciones.append(_comprobacion(
        "mtc_claves",
        set(bloque) == {"isometria", "modulo_2t", "incidencia", "leyes",
                        "todas", "limites"},
        sorted(bloque)))

    from . import modulo_2t_cosets as mtc
    from .exacto import a_jsonable

    bloque = a_jsonable(bloque)
    try:
        actual = a_jsonable(mtc.construir_modulo_2t_cosets())
    except (KeyError, TypeError, ValueError, IndexError,
            ZeroDivisionError, ArithmeticError):
        actual = None
    if actual is None:
        return comprobaciones + [_comprobacion("mtc_recomputo", False, None)]

    iso = actual["isometria"]
    comprobaciones.append(_comprobacion(
        "mtc_isometria",
        bloque.get("isometria") == iso
        and iso["d4"]["det"] == 64
        and iso["d4"]["raices"] == 24
        and iso["l_plus"]["rango"] == 4
        and iso["l_plus"]["det"] == 64
        and iso["l_plus"]["raices"] == 24
        and iso["l_plus"]["verificada"] is True
        and iso["l_plus"]["det_matriz"] in (1, -1)
        and iso["o_mix"]["rango"] == 4
        and iso["o_mix"]["det"] == 64
        and iso["o_mix"]["raices"] == 24
        and iso["o_mix"]["verificada"] is True
        and iso["o_mix"]["det_matriz"] in (1, -1)
        and iso["minimos"] == 48
        and iso["fijos"] == 24
        and iso["mixtos"] == 24
        and iso["anti"] == 0))

    mod = actual["modulo_2t"]
    comprobaciones.append(_comprobacion(
        "mtc_modulo",
        bloque.get("modulo_2t") == mod
        and mod["orden_2t"] == 24
        and mod["orden_q8"] == 8
        and mod["perfil_q8"] == {"1": 1, "2": 1, "4": 6}
        and mod["q8_cerrado"] is True
        and mod["q8_normal"] is True
        and mod["cosets_q8"] == 3
        and mod["cosets_l"] == [48, 64, 64, 64]
        and mod["accion"]["imagen_orden"] == 3
        and mod["accion"]["nucleo_es_q8"] is True
        and mod["accion"]["accion_c3"] is True
        and all(fila["raices"] == 64 and fila["orbitas"] == 8
                for fila in mod["orbitas_q8"])))

    inc = actual["incidencia"]
    comprobaciones.append(_comprobacion(
        "mtc_incidencia",
        bloque.get("incidencia") == inc
        and inc["bloques"] == 10
        and inc["capas"]["4"]["columnas"] == [24, 32, 32, 32]
        and inc["capas"]["8"]["columnas"] == [24, 32, 32, 32]
        and inc["alineadas"]["4"]["es_fijos"] is True
        and inc["alineadas"]["8"]["es_mixtos"] is True
        and inc["permutaciones_2i_bloques"] == 5
        and inc["estabilizador_bloque"] == 24))

    for nombre in ("H_UNI_155", "H_UNI_156", "H_UNI_157"):
        ley = actual["leyes"][nombre]
        comprobaciones.append(_comprobacion(
            nombre,
            bloque.get("leyes", {}).get(nombre) == ley
            and ley["se_cumple"] is True
            and ley["sin_float"] is True
            and ley["sin_rutas_absolutas"] is True))
    comprobaciones.append(_comprobacion(
        "mtc_limites",
        bloque.get("limites") == actual["limites"]
        and actual["limites"] == {
            "dimension": 8, "cota": 20, "rango_d4": 4, "det_d4": 64,
            "raices_d4": 24, "orden_2t": 24, "orden_q8": 8,
            "bloques": 10, "leyes": 3}))
    comprobaciones.append(_comprobacion(
        "mtc_todas",
        actual["todas"] is True and bloque.get("todas") is True))
    return comprobaciones


def _estructura_tpg(bloque):
    """Comprueba ``teorema_polarizacion_galois`` (v0.36.0).

    Recalcula desde cero ``H_UNI_158``-``H_UNI_160`` -- el teorema de
    polarización ``D4 + D4`` con isometrías 8x8 y series theta, la triality
    ``2T/Q8 = C3 < GL(2,2)`` y las cinco 24-celdas por capa bajo ``A5`` -- y
    compara el bloque completo con el recibo.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("tpg_presente", False, None)]
    comprobaciones = [_comprobacion("tpg_presente", True)]
    comprobaciones.append(_comprobacion(
        "tpg_claves",
        set(bloque) == {"polarizacion", "triality", "veinticuatro_celdas",
                        "leyes", "todas", "limites"},
        sorted(bloque)))

    from . import teorema_polarizacion_galois as tpg
    from .exacto import a_jsonable

    bloque = a_jsonable(bloque)
    try:
        actual = a_jsonable(tpg.construir_teorema_polarizacion_galois())
    except (KeyError, TypeError, ValueError, IndexError,
            ZeroDivisionError, ArithmeticError):
        actual = None
    if actual is None:
        return comprobaciones + [_comprobacion("tpg_recomputo", False, None)]

    pol = actual["polarizacion"]
    suma = pol["suma"]
    inter = pol["interseccion"]
    comprobaciones.append(_comprobacion(
        "tpg_polarizacion",
        bloque.get("polarizacion") == pol
        and suma["det"] == 16
        and suma["raices_norma2"] == 48
        and suma["verificada"] is True
        and suma["det_matriz"] in (1, -1)
        and suma["theta_ok"] is True
        and suma["tamanos_componentes"] == [24, 24]
        and inter["det"] == 4096
        and inter["raices_norma4"] == 48
        and inter["verificada"] is True
        and inter["det_matriz"] in (1, -1)
        and inter["theta_ok"] is True
        and inter["ortogonales_cruzados"] == 576
        and pol["indices"]["suma_sobre_L"] == 4
        and pol["indices"]["L_sobre_interseccion"] == 4
        and pol["indices"]["suma_sobre_interseccion"] == 16
        and pol["indices"]["interseccion_sobre_2suma"] == 16))

    tri = actual["triality"]
    comprobaciones.append(_comprobacion(
        "tpg_triality",
        bloque.get("triality") == tri
        and tri["es_F2_2"] is True
        and tri["raices_trivial"] == 48
        and tri["raices_no_trivial"] == [64, 64, 64]
        and tri["refinamiento_identico"] is True
        and tri["imagen_orden"] == 3
        and tri["nucleo_es_q8"] is True
        and tri["es_gl_2_2"] is True))

    vc = actual["veinticuatro_celdas"]
    comprobaciones.append(_comprobacion(
        "tpg_24_celdas",
        bloque.get("veinticuatro_celdas") == vc
        and vc["bloques"] == 10
        and vc["todas_24_celdas"] is True
        and vc["capas"]["4"]["bloques"] == 5
        and vc["capas"]["8"]["bloques"] == 5
        and vc["capas"]["4"]["alineado_es_fijos"] is True
        and vc["capas"]["8"]["alineado_es_mixtos"] is True
        and vc["accion_A5_transitiva"] is True))

    for nombre in ("H_UNI_158", "H_UNI_159", "H_UNI_160"):
        ley = actual["leyes"][nombre]
        comprobaciones.append(_comprobacion(
            nombre,
            bloque.get("leyes", {}).get(nombre) == ley
            and ley["se_cumple"] is True
            and ley["sin_float"] is True
            and ley["sin_rutas_absolutas"] is True))
    comprobaciones.append(_comprobacion(
        "tpg_limites",
        bloque.get("limites") == actual["limites"]
        and actual["limites"] == {
            "dimension": 8, "cota": 20, "rango_d4": 4,
            "det_d4_suma": 16, "det_d4_interseccion": 4096,
            "raices_d4": 24, "indice_L": 16, "bloques": 10, "leyes": 3}))
    comprobaciones.append(_comprobacion(
        "tpg_todas",
        actual["todas"] is True and bloque.get("todas") is True))
    return comprobaciones


def _estructura_c600(bloque):
    """Comprueba ``capas_galois_600`` (v0.37.0).

    Recalcula desde cero ``H_UNI_161``-``H_UNI_164`` -- las dos 600-celdas
    (``2I`` y ``phi*2I``), el comportamiento de ``sigma`` sobre ``2I``, la
    autodualidad ``2 a 1`` de las 24-celdas con su incidencia cruzada y la
    refutación exacta de las identidades theta -- y compara con el recibo.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("c600_presente", False, None)]
    comprobaciones = [_comprobacion("c600_presente", True)]
    comprobaciones.append(_comprobacion(
        "c600_claves",
        set(bloque) == {"capas_600", "galois_2I", "octaedros", "theta",
                        "leyes", "todas", "limites"},
        sorted(bloque)))

    from . import capas_galois_600 as c600
    from .exacto import a_jsonable

    bloque = a_jsonable(bloque)
    try:
        actual = a_jsonable(c600.construir_capas_galois_600())
    except (KeyError, TypeError, ValueError, IndexError,
            ZeroDivisionError, ArithmeticError):
        actual = None
    if actual is None:
        return comprobaciones + [_comprobacion("c600_recomputo", False, None)]

    cap = actual["capas_600"]
    comprobaciones.append(_comprobacion(
        "c600_capas",
        bloque.get("capas_600") == cap
        and cap["capa4"] == 120 and cap["capa8"] == 120
        and cap["capa4_es_2I"] is True and cap["capa8_es_phi2I"] is True
        and cap["bloques_2I"] == 5 and cap["bloques_phi2I"] == 5
        and cap["o_fix"] == 24 and cap["o_mix"] == 24
        and cap["o_fix_es_2T"] is True and cap["o_mix_es_phi2T"] is True
        and cap["todos_bloques_homogeneos"] is True))

    gal = actual["galois_2I"]
    comprobaciones.append(_comprobacion(
        "c600_galois",
        bloque.get("galois_2I") == gal
        and gal["sigma_fija_2T"] is True
        and gal["imagenes_2I_en_2I"] == 24
        and gal["imagenes_2I_en_phi2I"] == 0
        and gal["sigma_preserva_2I"] is False
        and gal["automorfismo_A5"] is False))

    octs = actual["octaedros"]
    comprobaciones.append(_comprobacion(
        "c600_octaedros",
        bloque.get("octaedros") == octs
        and octs["por_bloque"] == [12]
        and octs["vertices"] == [6]
        and octs["total"] == 120
        and octs["es_2_a_1"] is True
        and octs["cruce_fix"]["total"] == [24]
        and octs["cruce_fix"]["reparto"] == [[6, 6, 6, 6]]
        and octs["cruce_fix"]["ortogonal_alineado"] == [24]
        and octs["cruce_mix"]["reparto"] == [[6, 6, 6, 6]]
        and octs["cruce_simetrico"] is True))

    th = actual["theta"]
    comprobaciones.append(_comprobacion(
        "c600_theta",
        bloque.get("theta") == th
        and th["identidad_1"] is False and th["identidad_2"] is False
        and th["testigo_1_valor"] == 240 and th["testigo_2_valor"] == 240
        and th["testigo_1_nivel"] == 2 and th["testigo_2_nivel"] == 4))

    for nombre in ("H_UNI_161", "H_UNI_162", "H_UNI_163", "H_UNI_164"):
        ley = actual["leyes"][nombre]
        comprobaciones.append(_comprobacion(
            nombre,
            bloque.get("leyes", {}).get(nombre) == ley
            and ley["se_cumple"] is True
            and ley["sin_float"] is True
            and ley["sin_rutas_absolutas"] is True))
    comprobaciones.append(_comprobacion(
        "c600_limites",
        bloque.get("limites") == actual["limites"]
        and actual["limites"] == {
            "dimension": 8, "cota": 20, "capa4": 120, "capa8": 120,
            "bloques": 10, "leyes": 4}))
    comprobaciones.append(_comprobacion(
        "c600_todas",
        actual["todas"] is True and bloque.get("todas") is True))
    return comprobaciones


def _estructura_dg(bloque):
    """Comprueba ``descenso_galois`` (v0.38.0).

    Recalcula ``H_UNI_165``-``H_UNI_166`` -- formas ``Q``/``5Q`` sobre ``V_+``/
    ``V_-``, ``L_+ = sqrt2*D4`` (det 64), ``L_- = sqrt5*(sqrt2*D4)`` (det
    ``5^4*64``, min 20, sin raíces) y la torre de índices potencia de 2 -- y
    compara con el recibo.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("dg_presente", False, None)]
    comprobaciones = [_comprobacion("dg_presente", True)]
    comprobaciones.append(_comprobacion(
        "dg_claves",
        set(bloque) == {"involucion", "dos_cinco", "leyes", "todas",
                        "limites"},
        sorted(bloque)))

    from . import descenso_galois as dg
    from .exacto import a_jsonable

    bloque = a_jsonable(bloque)
    try:
        actual = a_jsonable(dg.construir_descenso_galois())
    except (KeyError, TypeError, ValueError, IndexError,
            ZeroDivisionError, ArithmeticError):
        actual = None
    if actual is None:
        return comprobaciones + [_comprobacion("dg_recomputo", False, None)]

    inv = actual["involucion"]
    comprobaciones.append(_comprobacion(
        "dg_involucion",
        bloque.get("involucion") == inv
        and inv["forma_plus_escalar"] == 1
        and inv["forma_minus_escalar"] == 5
        and inv["l_plus_det"] == 64 and inv["l_plus_raices"] == 24
        and inv["l_minus_det"] == 40000 and inv["l_minus_min"] == 20
        and inv["l_minus_raices"] == 0
        and inv["l_minus_rango"] == 4
        and inv["p_es_sqrt2d4"] is True
        and inv["det_ratio"] == 625 and inv["min_ratio"] == 5))

    dc = actual["dos_cinco"]
    comprobaciones.append(_comprobacion(
        "dg_dos_cinco",
        bloque.get("dos_cinco") == dc
        and dc["covol_plus_minus"] == 1024
        and dc["indices"] == {
            "L_sobre_inter": 4, "suma_sobre_L": 4, "suma_sobre_inter": 16,
            "inter_sobre_plus_minus": 16, "L_sobre_plus_minus": 64,
            "suma_sobre_plus_minus": 256}
        and dc["todos_potencia_2"] is True
        and dc["ninguno_multiplo_5"] is True
        and dc["det_ratio"] == 625 and dc["min_ratio"] == 5
        and dc["disc_Q_sqrt5"] == 5 and dc["dos_inerte"] is True))

    for nombre in ("H_UNI_165", "H_UNI_166"):
        ley = actual["leyes"][nombre]
        comprobaciones.append(_comprobacion(
            nombre,
            bloque.get("leyes", {}).get(nombre) == ley
            and ley["se_cumple"] is True
            and ley["sin_float"] is True
            and ley["sin_rutas_absolutas"] is True))
    comprobaciones.append(_comprobacion(
        "dg_limites",
        bloque.get("limites") == actual["limites"]
        and actual["limites"] == {
            "dimension": 8, "cota": 20, "dim_plus": 4, "dim_minus": 4,
            "leyes": 2}))
    comprobaciones.append(_comprobacion(
        "dg_todas",
        actual["todas"] is True and bloque.get("todas") is True))
    return comprobaciones


def _estructura_cg(bloque):
    """Comprueba ``conexion_galois`` (v0.39.0).

    Recalcula ``H_UNI_167``-``H_UNI_168`` -- factorización de Kronecker
    ``G(L_++L_-) = [[1,1],[1,5]] (x) G(sqrt2D4)`` (det ``2^20``), el sándwich
    ``2(L^sL) < L_++L_- < L^sL`` (índice 16) y el reparto exacto de las 240
    raíces (con las refutaciones de ``=16`` y ``phi^2 >= 20``).
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("cg_presente", False, None)]
    comprobaciones = [_comprobacion("cg_presente", True)]
    comprobaciones.append(_comprobacion(
        "cg_claves",
        set(bloque) == {"kronecker", "sandwich", "reparto", "refutaciones",
                        "leyes", "todas", "limites"},
        sorted(bloque)))

    from . import conexion_galois as cg
    from .exacto import a_jsonable

    bloque = a_jsonable(bloque)
    try:
        actual = a_jsonable(cg.construir_conexion_galois())
    except (KeyError, TypeError, ValueError, IndexError,
            ZeroDivisionError, ArithmeticError):
        actual = None
    if actual is None:
        return comprobaciones + [_comprobacion("cg_recomputo", False, None)]

    k = actual["kronecker"]
    comprobaciones.append(_comprobacion(
        "cg_kronecker",
        bloque.get("kronecker") == k
        and k["G8_es_K_tensor_G0"] is True
        and k["det_G0"] == 64 and k["det_K"] == 4
        and k["det_G8"] == 1048576 and k["log2_det_G8"] == 20
        and k["covol_plus_minus"] == 1024 and k["indice_L_sum"] == 64))

    s = actual["sandwich"]
    comprobaciones.append(_comprobacion(
        "cg_sandwich",
        bloque.get("sandwich") == s
        and s["2inter_en_plusminus"] is True
        and s["plusminus_en_inter"] is True
        and s["indice_inter_plusminus"] == 16
        and s["indice_inter_2inter"] == 256
        and s["dim_imagen_F2"] == 4))

    r = actual["reparto"]
    comprobaciones.append(_comprobacion(
        "cg_reparto",
        bloque.get("reparto") == r
        and r["pares"] == {"16,0": 24, "6,10": 96, "14,10": 96,
                           "4,20": 24}
        and r["suma_16"] == 120 and r["suma_24"] == 120
        and r["raices_en_int"] == 48
        and r["phi2_normas"] == [8] and r["paralelogramo"] is True))

    f = actual["refutaciones"]
    comprobaciones.append(_comprobacion(
        "cg_refutaciones",
        bloque.get("refutaciones") == f
        and f["identidad_16_para_toda_raiz"] is False
        and f["testigos_suma_24"] == 120
        and f["phi2_norma_ge_20"] is False
        and f["pi_en_Lpm_para_toda_raiz"] is False))

    for nombre in ("H_UNI_167", "H_UNI_168"):
        ley = actual["leyes"][nombre]
        comprobaciones.append(_comprobacion(
            nombre,
            bloque.get("leyes", {}).get(nombre) == ley
            and ley["se_cumple"] is True
            and ley["sin_float"] is True
            and ley["sin_rutas_absolutas"] is True))
    comprobaciones.append(_comprobacion(
        "cg_limites",
        bloque.get("limites") == actual["limites"]
        and actual["limites"] == {
            "dimension": 8, "cota": 20, "leyes": 2}))
    comprobaciones.append(_comprobacion(
        "cg_todas",
        actual["todas"] is True and bloque.get("todas") is True))
    return comprobaciones


def _estructura_cc(bloque):
    """Comprueba ``conexion_coordenada`` (v0.40.0).

    Recalcula ``H_UNI_169`` (línea de Galois ``lambda in {0,1/2,-2}`` y torre
    graduada por ``4``) y ``H_UNI_170`` (identidad coordenada
    ``z-sigma z=(-b,2b)``, tabla ``(|a|^2,|b|^2,<a,b>)`` y ``phi(a,b)=(b,a+b)``).
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("cc_presente", False, None)]
    comprobaciones = [_comprobacion("cc_presente", True)]
    comprobaciones.append(_comprobacion(
        "cc_claves",
        set(bloque) == {"linea_lambda", "torre", "coordenada",
                        "leyes", "todas", "limites"},
        sorted(bloque)))

    from . import conexion_coordenada as cc
    from .exacto import a_jsonable

    bloque = a_jsonable(bloque)
    try:
        actual = a_jsonable(cc.construir_conexion_coordenada())
    except (KeyError, TypeError, ValueError, IndexError,
            ZeroDivisionError, ArithmeticError):
        actual = None
    if actual is None:
        return comprobaciones + [_comprobacion("cc_recomputo", False, None)]

    ln = actual["linea_lambda"]
    comprobaciones.append(_comprobacion(
        "cc_linea_lambda",
        bloque.get("linea_lambda") == ln
        and ln["soluciones"] == [[-2, 1], [0, 1], [1, 2]]
        and ln["soluciones_enteras"] == [-2, 0]
        and ln["factor_menos_2"] == 5 and ln["norma_menos_sqrt5"] == -5))

    to = actual["torre"]
    comprobaciones.append(_comprobacion(
        "cc_torre",
        bloque.get("torre") == to
        and to["paso"] == {"suma_sobre_L": 4, "L_sobre_inter": 4,
                           "inter_sobre_plus_minus": 16}
        and to["acumulado"] == {"plus_minus": 1, "inter": 16,
                                "L": 64, "suma": 256}))

    co = actual["coordenada"]
    comprobaciones.append(_comprobacion(
        "cc_coordenada",
        bloque.get("coordenada") == co
        and co["sigma_ab"] is True
        and co["Q_z_menos_sigma_5b2"] is True
        and co["defecto_formula"] is True
        and co["b2_valores"] == [0, 2, 4]
        and co["phi_2T_es_phi2I_entra"] is True
        and co["phi_2I_2T_es_phi2I_sale"] is True
        and co["phi2_normas"] == [8]))

    for nombre in ("H_UNI_169", "H_UNI_170"):
        ley = actual["leyes"][nombre]
        comprobaciones.append(_comprobacion(
            nombre,
            bloque.get("leyes", {}).get(nombre) == ley
            and ley["se_cumple"] is True
            and ley["sin_float"] is True
            and ley["sin_rutas_absolutas"] is True))
    comprobaciones.append(_comprobacion(
        "cc_limites",
        bloque.get("limites") == actual["limites"]
        and actual["limites"] == {"dimension": 8, "cota": 20, "leyes": 2}))
    comprobaciones.append(_comprobacion(
        "cc_todas",
        actual["todas"] is True and bloque.get("todas") is True))
    return comprobaciones


def _estructura_md(bloque):
    """Comprueba ``marcos_d4`` (v0.41.0).

    Recalcula ``H_UNI_171`` (cinco marcos ortogonales ``D4+D4``, celdas puras,
    ``phi`` de capa 4 a su mate y ``phi^2(2I)`` de norma 8) y ``H_UNI_172``
    (``L&sL = P+P``, ``phi(L_++L_-) = 2P+P``, conjugación ``sigma phi
    sigma^-1 = I-phi`` y ``phi^3 = I (mod 2)``).
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("md_presente", False, None)]
    comprobaciones = [_comprobacion("md_presente", True)]
    comprobaciones.append(_comprobacion(
        "md_claves",
        set(bloque) == {"celdas", "marcos", "phi", "refutaciones", "redes",
                        "operadores", "leyes", "todas", "limites"},
        sorted(bloque)))

    from . import marcos_d4 as md
    from .exacto import a_jsonable

    bloque = a_jsonable(bloque)
    try:
        actual = a_jsonable(md.construir_marcos_d4())
    except (KeyError, TypeError, ValueError, IndexError,
            ZeroDivisionError, ArithmeticError):
        actual = None
    if actual is None:
        return comprobaciones + [_comprobacion("md_recomputo", False, None)]

    for clave in ("celdas", "marcos", "phi", "refutaciones", "redes",
                  "operadores"):
        comprobaciones.append(_comprobacion(
            "md_%s" % clave, bloque.get(clave) == actual[clave]))

    c = actual["celdas"]
    comprobaciones.append(_comprobacion(
        "md_171_celdas",
        c["total"] == 10 and c["por_capa"] == {"4": 5, "8": 5}
        and c["pares_unicos"] is True and c["cubren_240"] is True
        and c["puros"] is True
        and c["clases_por_capa"] == {
            "4": {"2,2,-1": 4, "4,0,0": 1},
            "8": {"0,4,0": 1, "2,2,1": 4}}))

    m = actual["marcos"]
    comprobaciones.append(_comprobacion(
        "md_171_marcos",
        m["total"] == 5 and m["raices"] == 48
        and m["censo"] == {"-4": 24, "-2": 192, "0": 720, "2": 192}
        and m["censo_identico"] is True
        and m["marco_0_es_interseccion"] is True
        and m["marco_0_clase"] == {"0,4,0": 1, "4,0,0": 1}))

    p = actual["phi"]
    f = actual["refutaciones"]
    comprobaciones.append(_comprobacion(
        "md_171_phi",
        p["phi_2I_raices"] == 120 and p["phi_2I_normas"] == [4]
        and p["phi2_2I_vectores"] == 120 and p["phi2_2I_normas"] == [8]
        and p["interseccion_phi_phi2"] == 0 and p["union_240"] is True
        and p["capa4_a_capa8"] == 5 and p["capa4_a_mate"] == 5
        and p["capa8_a_norma8"] == 5
        and f["phi2_2I_cubre_240_norma8"] is False
        and f["phi2_2I_vectores"] == 120
        and f["union_phi_phi2"] == 240
        and f["phi_permuta_las_10_celdas"] is False))

    r = actual["redes"]
    comprobaciones.append(_comprobacion(
        "md_172_redes",
        r["P_det"] == 8 and r["P_gram_det"] == 64
        and r["P_plus_P_covol"] == 64
        and r["P_plus_P_en_L_y_sigmaL"] is True
        and r["P_plus_P_reduccion_mod2_es_inter"] is True
        and r["P_plus_P_es_interseccion"] is True
        and r["L_plus_menos_covol"] == 1024
        and r["L_plus_menos_es_P_2P"] is True
        and r["phi_Lplus_menos_es_2P_P"] is True
        and r["interseccion_es_2P_2P"] is True
        and r["suma_es_P_plus_P"] is True
        and r["indice_suma_interseccion"] == 16
        and r["dos_P_dos_P_covol"] == 16384))

    o = actual["operadores"]
    comprobaciones.append(_comprobacion(
        "md_172_operadores",
        o["M_phi"] == [[0, 1], [1, 1]]
        and o["M_sigma"] == [[1, 1], [0, -1]]
        and o["matrices_en_P_plus_P"] is True
        and o["M_sigma_involucion"] is True
        and o["sigma_conjuga_phi_en_1_menos_phi"] is True
        and o["M_phi2_mas_M_phi_mas_I_mod2_cero"] is True
        and o["orden_mod2"] == 3
        and o["orbitas_F2_8"] == {"elementos": 256, "orbitas": 86,
                                  "fijas": 1, "de_tres": 85}))

    for nombre in ("H_UNI_171", "H_UNI_172"):
        ley = actual["leyes"][nombre]
        comprobaciones.append(_comprobacion(
            nombre,
            bloque.get("leyes", {}).get(nombre) == ley
            and ley["se_cumple"] is True
            and ley["sin_float"] is True
            and ley["sin_rutas_absolutas"] is True))
    comprobaciones.append(_comprobacion(
        "md_limites",
        bloque.get("limites") == actual["limites"]
        and actual["limites"] == {
            "dimension": 8, "cota": 20, "rango_d4": 4, "celdas": 10,
            "marcos": 5, "leyes": 2}))
    comprobaciones.append(_comprobacion(
        "md_todas",
        actual["todas"] is True and bloque.get("todas") is True))
    return comprobaciones


def _estructura_agc(bloque):
    """Comprueba ``accion_galois_celdas`` (v0.42.0).

    Recalcula ``H_UNI_173`` (``sigma`` fija ``2T``, manda ``2I \\\\ 2T`` fuera
    de ``L``, ``48`` raíces comunes y ``(I-phi)(2I) != sigma(phi 2I)``) y
    ``H_UNI_174`` (solo ``48`` raíces en ``P+P``, ``12`` clases de ``P/2P``,
    ``12`` órbitas ``(c,0)->(0,c)->(c,c)`` y ``120`` vectores de norma ``8``).
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("agc_presente", False, None)]
    comprobaciones = [_comprobacion("agc_presente", True)]
    comprobaciones.append(_comprobacion(
        "agc_claves",
        set(bloque) == {"sigma_celdas", "raices_comunes", "conjugacion",
                        "clases_pp", "orbitas", "cosets", "norma8",
                        "refutaciones", "leyes", "todas", "limites"},
        sorted(bloque)))

    from . import accion_galois_celdas as agc
    from .exacto import a_jsonable

    bloque = a_jsonable(bloque)
    try:
        actual = a_jsonable(agc.construir_accion_galois_celdas())
    except (KeyError, TypeError, ValueError, IndexError,
            ZeroDivisionError, ArithmeticError):
        actual = None
    if actual is None:
        return comprobaciones + [_comprobacion("agc_recomputo", False, None)]

    for clave in ("sigma_celdas", "raices_comunes", "conjugacion",
                  "clases_pp", "orbitas", "cosets", "norma8",
                  "refutaciones"):
        comprobaciones.append(_comprobacion(
            "agc_%s" % clave, bloque.get(clave) == actual[clave]))

    s = actual["sigma_celdas"]
    r = actual["raices_comunes"]
    co = actual["conjugacion"]
    comprobaciones.append(_comprobacion(
        "agc_173_celdas",
        s["total"] == 10
        and s["estables_setwise"] == [0]
        and s["fuera_de_L"] == [1, 2, 3, 4, 5, 6, 7, 8]
        and s["norma8_en_L"] == [9]
        and s["claves_en_PP"] == [0, 9]
        and [m["sig_en_L"] for m in s["por_marco"]] == [48, 0, 0, 0, 0]))
    comprobaciones.append(_comprobacion(
        "agc_173_raices",
        r["total"] == 48
        and r["clases"] == {"0,4,0": 24, "4,0,0": 24}
        and r["sigma_2I_en_L"] == 24
        and r["sigma_phi2I_en_L"] == 24
        and r["interseccion_2I_sigma2I"] == 24
        and r["raices_en_sigmaL"] == 48))
    comprobaciones.append(_comprobacion(
        "agc_173_conjugacion",
        co["I_menos_phi_2I"] == 120
        and co["I_menos_phi_normas"] == [8]
        and co["I_menos_phi_en_L"] == 120
        and co["I_menos_phi_clases"] == {"4,4,-4": 24, "6,2,-3": 96}
        and co["sigma_phi_2I_clases"] == co["I_menos_phi_clases"]
        and co["sigma_phi_2I_en_L"] == 24
        and co["interseccion"] == 24
        and co["igualdad"] is False
        and co["identidad_operador"] is True))

    c = actual["clases_pp"]
    o = actual["orbitas"]
    cs = actual["cosets"]
    n = actual["norma8"]
    comprobaciones.append(_comprobacion(
        "agc_174_clases",
        c["raices_en_PP"] == 48 and c["raices_fuera_PP"] == 192
        and c["celdas_en_PP"] == [0, 9]
        and c["orden_P_2P"] == 16 and c["raices_P"] == 24
        and c["clases_P_2P"] == 12 and c["cero_en_P_2P"] is False
        and c["pares_antipodales"] == 12
        and c["cosets"] == [48, 64, 64, 64]))
    comprobaciones.append(_comprobacion(
        "agc_174_orbitas",
        o["elementos"] == 256 and o["total"] == 86
        and o["fijas"] == 1 and o["de_tres"] == 85
        and o["clases_2T"] == 12 and o["orbitas_2T"] == 12
        and o["tamanos_orbitas_2T"] == [3]
        and o["cero_en_orbitas_2T"] is False
        and o["clases_phi2T"] == 12
        and o["clases_frame0"] == 24 and o["orbitas_frame0"] == 12
        and o["tamanos_orbitas_frame0"] == [3]
        and o["clases_phi2_2T"] == 12 and o["vectores_phi2_2T"] == 24
        and o["normas_phi2_2T"] == [8]
        and o["tercer_vertice_ok"] is True))
    comprobaciones.append(_comprobacion(
        "agc_174_cosets_norma8",
        cs["tamanos"] == [48, 64, 64, 64]
        and cs["marco0_es_trivial"] is True
        and cs["reparto_celdas_no_triviales"] == [8, 8, 8]
        and cs["todos_repartos_8_8_8"] is True
        and cs["celdas_no_triviales"] == 8
        and n["phi2_2I"] == 120 and n["phi2_phi2I"] == 120
        and n["phi2_phi2I_norma"] == [20]
        and n["norma8_total_phi2_E8"] == 120))

    for nombre in ("H_UNI_173", "H_UNI_174"):
        ley = actual["leyes"][nombre]
        comprobaciones.append(_comprobacion(
            nombre,
            bloque.get("leyes", {}).get(nombre) == ley
            and ley["se_cumple"] is True
            and ley["sin_float"] is True
            and ley["sin_rutas_absolutas"] is True))
    comprobaciones.append(_comprobacion(
        "agc_limites",
        bloque.get("limites") == actual["limites"]
        and actual["limites"] == {
            "dimension": 8, "cota": 20, "celdas": 10,
            "marcos": 5, "leyes": 2}))
    comprobaciones.append(_comprobacion(
        "agc_todas",
        actual["todas"] is True and bloque.get("todas") is True))
    return comprobaciones


def _estructura_tc(bloque):
    """Comprueba ``trialidad_cosets`` (v0.43.0).

    Recalcula ``H_UNI_175`` (``phi`` fija ``P+P`` y hace un ``3``-ciclo sobre
    los tres cosets no triviales; ``phi(C)=C^perp`` y ``8=8`` solo en capa
    ``4``) y ``H_UNI_176`` (intersecciones exactas de la filtración y ``sigma``
    llevando los tres cosets no triviales fuera de ``L``).
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("tc_presente", False, None)]
    comprobaciones = [_comprobacion("tc_presente", True)]
    comprobaciones.append(_comprobacion(
        "tc_claves",
        set(bloque) == {"cosets", "phi_celdas_capa4", "phi_celdas_capa8",
                        "conjugacion", "filtracion", "sigma_cosets",
                        "refutaciones", "leyes", "todas", "limites"},
        sorted(bloque)))

    from . import trialidad_cosets as tc
    from .exacto import a_jsonable

    bloque = a_jsonable(bloque)
    try:
        actual = a_jsonable(tc.construir_trialidad_cosets())
    except (KeyError, TypeError, ValueError, IndexError,
            ZeroDivisionError, ArithmeticError):
        actual = None
    if actual is None:
        return comprobaciones + [_comprobacion("tc_recomputo", False, None)]

    for clave in ("cosets", "phi_celdas_capa4", "phi_celdas_capa8",
                  "conjugacion", "filtracion", "sigma_cosets",
                  "refutaciones"):
        comprobaciones.append(_comprobacion(
            "tc_%s" % clave, bloque.get(clave) == actual[clave]))

    c = actual["cosets"]
    p4 = actual["phi_celdas_capa4"]
    p8 = actual["phi_celdas_capa8"]
    cj = actual["conjugacion"]
    comprobaciones.append(_comprobacion(
        "tc_175_cosets",
        c["total"] == 4 and c["tamanos"] == [48, 64, 64, 64]
        and c["trivial"] == 0 and c["trivial_es_marco0"] is True
        and c["phi_fija_trivial"] is True and c["phi_3_ciclo"] is True
        and len(c["phi_ciclo"]) == 3 and len(set(c["phi_ciclo"])) == 3))
    comprobaciones.append(_comprobacion(
        "tc_175_celdas",
        p4["celdas"] == [0, 5, 6, 7, 8]
        and p4["no_alineadas"] == [5, 6, 7, 8]
        and p4["todas_phi_mate"] is True
        and p4["identidad_8_ok"] is True
        and p8["celdas"] == [1, 2, 3, 4, 9]
        and p8["raices_en_imagen"] == 0
        and p8["todas_norma8"] is True))
    comprobaciones.append(_comprobacion(
        "tc_175_conjugacion",
        cj["coinciden"] == 24 and cj["discrepan"] == 96
        and cj["coinciden_son_2T"] is True
        and cj["coinciden_fijos_sigma"] is True
        and cj["discrepan_fijos_sigma"] == 0
        and cj["interseccion_es_imagen_2T"] is True))

    f = actual["filtracion"]
    s = actual["sigma_cosets"]
    r = actual["refutaciones"]
    comprobaciones.append(_comprobacion(
        "tc_176_filtracion",
        f["P_2P"]["raices"] == 24 and f["P_2P"]["celdas"] == [0]
        and f["P_2P"]["es_2T"] is True
        and f["2P_P"]["raices"] == 24 and f["2P_P"]["celdas"] == [9]
        and f["2P_P"]["es_phi2T"] is True
        and f["2P_2P"]["raices"] == 0 and f["2P_2P"]["celdas"] == []
        and f["P_P"]["raices"] == 48 and f["P_P"]["celdas"] == [0, 9]))
    comprobaciones.append(_comprobacion(
        "tc_176_sigma",
        s["trivial_tamano"] == 48
        and s["trivial_imagenes_en_L"] == 48
        and s["trivial_imagen"] == 0
        and len(s["no_triviales"]) == 3
        and all(x["tamano"] == 64 and x["imagenes_en_L"] == 0
                for x in s["no_triviales"])
        and s["imagenes_distintas"] is True
        and s["imagenes_fuera_de_L"] is True
        and s["induce_biyeccion"] is True
        and s["actua_sobre_cociente_L"] is False))
    comprobaciones.append(_comprobacion(
        "tc_176_refutaciones",
        r["phi_identidad_en_capa8"] is False
        and r["phi_capa8_raices_en_imagen"] == 0
        and r["sigma_permuta_3_cosets"] is False
        and r["sigma_involucion_sobre_F2_2"] is False
        and r["sigma_no_triviales_imagenes_en_L"] == 0
        and r["sigma_cosets"] == 3))

    for nombre in ("H_UNI_175", "H_UNI_176"):
        ley = actual["leyes"][nombre]
        comprobaciones.append(_comprobacion(
            nombre,
            bloque.get("leyes", {}).get(nombre) == ley
            and ley["se_cumple"] is True
            and ley["sin_float"] is True
            and ley["sin_rutas_absolutas"] is True))
    comprobaciones.append(_comprobacion(
        "tc_limites",
        bloque.get("limites") == actual["limites"]
        and actual["limites"] == {
            "dimension": 8, "cota": 20, "celdas": 10,
            "marcos": 5, "leyes": 2}))
    comprobaciones.append(_comprobacion(
        "tc_todas",
        actual["todas"] is True and bloque.get("todas") is True))
    return comprobaciones


def _estructura_tl(bloque):
    """Comprueba ``turyn_leech`` (v0.44.0).

    Recalcula ``H_UNI_177`` (``L & sigma L = P+P``, índice ``4``, ``48``
    raíces y espectro ``{4:32, 8:32}`` por coset) y ``H_UNI_178`` (retículo de
    pegado sin norma ``2`` ni ``4``, mínimo ``8`` con ``144`` vectores, det
    ``2^22``, no Leech).
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("tl_presente", False, None)]
    comprobaciones = [_comprobacion("tl_presente", True)]
    comprobaciones.append(_comprobacion(
        "tl_claves",
        set(bloque) == {"interseccion", "sigma_normas", "turyn",
                        "refutaciones", "leyes", "todas", "limites"},
        sorted(bloque)))

    from . import turyn_leech as tl
    from .exacto import a_jsonable

    bloque = a_jsonable(bloque)
    try:
        actual = a_jsonable(tl.construir_turyn_leech())
    except (KeyError, TypeError, ValueError, IndexError,
            ZeroDivisionError, ArithmeticError):
        actual = None
    if actual is None:
        return comprobaciones + [_comprobacion("tl_recomputo", False, None)]

    for clave in ("interseccion", "sigma_normas", "turyn",
                  "refutaciones", "limites"):
        comprobaciones.append(_comprobacion(
            "tl_%s" % clave, bloque.get(clave) == actual[clave]))

    i = actual["interseccion"]
    s = actual["sigma_normas"]
    comprobaciones.append(_comprobacion(
        "tl_177_interseccion",
        i["det_l"] == 16 and i["det_sigma_l"] == 16
        and i["det_suma"] == 4 and i["det_interseccion"] == 64
        and i["indice_en_l"] == 4 and i["generadores"] == 8
        and i["m_en_l"] is True and i["m_en_sigma_l"] is True
        and i["es_p_mas_p"] is True
        and i["raices"] == 48 and i["raices_extra"] == 0))
    comprobaciones.append(_comprobacion(
        "tl_177_sigma",
        s["cosets"] == 4 and s["tamanos"] == [48, 64, 64, 64]
        and len(s["no_triviales"]) == 3
        and all(x["raices"] == 64 and x["norma4"] == 32
                and x["norma8"] == 32 for x in s["no_triviales"])
        and s["total"] == 192
        and s["norma4"] == 96 and s["norma8"] == 96))
    t = actual["turyn"]
    r = actual["refutaciones"]
    comprobaciones.append(_comprobacion(
        "tl_178_turyn",
        t["cosets"] == 4 and t["tamanos"] == [48, 64, 64, 64]
        and t["norma2"] == 0 and t["norma4"] == 0
        and t["norma8"] == 144 and t["norma12"] == 13056
        and t["minimo"] == 8 and t["familias"] == [48, 48, 48]
        and t["det"] == 2 ** 22 and t["dim_h"] == 6
        and t["es_leech"] is False and t["capa_norma4"] == 0
        and r["raices_extra_interseccion"] == 0
        and r["capa_norma4"] == 0 and r["norma2"] == 0
        and r["minos_es_leech"] is False
        and r["minimo_8"] == 8))

    for nombre in ("H_UNI_177", "H_UNI_178"):
        ley = actual["leyes"][nombre]
        comprobaciones.append(_comprobacion(
            nombre,
            bloque.get("leyes", {}).get(nombre) == ley
            and ley["se_cumple"] is True
            and ley["sin_float"] is True
            and ley["sin_rutas_absolutas"] is True))
    comprobaciones.append(_comprobacion(
        "tl_limites",
        bloque.get("limites") == actual["limites"]
        and actual["limites"] == {
            "dimension": 8, "cota": 20, "cosets": 4, "leyes": 2}))
    comprobaciones.append(_comprobacion(
        "tl_todas",
        actual["todas"] is True and bloque.get("todas") is True))
    return comprobaciones


def _estructura_dr(bloque):
    """Comprueba ``densidad_reticulo`` (v0.45.0, ``H_UNI_179``)."""
    if not isinstance(bloque, dict):
        return [_comprobacion("dr_presente", False, None)]
    comprobaciones = [_comprobacion("dr_presente", True)]
    comprobaciones.append(_comprobacion(
        "dr_claves",
        set(bloque) == {"tabla", "leyes", "todas", "limites",
                        "sin_float", "sin_rutas_absolutas"},
        sorted(bloque)))

    from . import densidad_reticulo as dr
    from .exacto import a_jsonable

    bloque = a_jsonable(bloque)
    try:
        actual = a_jsonable(dr.construir_densidad_reticulo())
    except (KeyError, TypeError, ValueError, IndexError,
            ZeroDivisionError, ArithmeticError):
        actual = None
    if actual is None:
        return comprobaciones + [_comprobacion("dr_recomputo", False, None)]

    comprobaciones.append(_comprobacion(
        "dr_tabla", bloque.get("tabla") == actual["tabla"]))
    comprobaciones.append(_comprobacion(
        "dr_limites",
        bloque.get("limites") == actual["limites"]
        and actual["limites"] == {
            "casos": 10,
            "dimensiones_exactas": [1, 2, 3, 4, 8, 24],
            "leyes": 1}))
    ley = actual["leyes"]["H_UNI_179"]
    comprobaciones.append(_comprobacion(
        "H_UNI_179",
        bloque.get("leyes", {}).get("H_UNI_179") == ley
        and ley["se_cumple"] is True))
    tabla = actual["tabla"]
    comprobaciones.append(_comprobacion(
        "dr_tabla_casos",
        len(tabla) == 10
        and sum(1 for f in tabla if f["rc"] == 0) == 9
        and sum(1 for f in tabla if f["rc"] == 2) == 1
        and all(f["cumple"] is True for f in tabla if f["rc"] == 0)
        and any(f["nombre"] == "imposible_24_8_2_11"
                and Fraction(f["delta2"]) == 4
                and Fraction(f["cota"]) == 1
                and f["rc"] == 2 for f in tabla)))
    comprobaciones.append(_comprobacion(
        "dr_sin_float", bloque.get("sin_float") is True
        and bloque.get("sin_rutas_absolutas") is True))
    comprobaciones.append(_comprobacion(
        "dr_todas", actual["todas"] is True and bloque.get("todas") is True))
    return comprobaciones


def _estructura_pl(bloque):
    """Comprueba ``particion_l2`` (v0.45.0, ``H_UNI_180``)."""
    if not isinstance(bloque, dict):
        return [_comprobacion("pl_presente", False, None)]
    comprobaciones = [_comprobacion("pl_presente", True)]
    comprobaciones.append(_comprobacion(
        "pl_claves",
        set(bloque) == {"resumen", "distribucion", "leyes", "todas",
                        "limites", "sin_float", "sin_rutas_absolutas"},
        sorted(bloque)))

    from . import particion_l2 as pl
    from .exacto import a_jsonable

    bloque = a_jsonable(bloque)
    try:
        actual = a_jsonable(pl.construir_particion_l2())
    except (KeyError, TypeError, ValueError, IndexError,
            ZeroDivisionError, ArithmeticError):
        actual = None
    if actual is None:
        return comprobaciones + [_comprobacion("pl_recomputo", False, None)]

    for clave in ("resumen", "distribucion", "limites"):
        comprobaciones.append(_comprobacion(
            "pl_%s" % clave, bloque.get(clave) == actual[clave]))

    r = actual["resumen"]
    d = actual["distribucion"]
    comprobaciones.append(_comprobacion(
        "pl_136_120",
        r["cosets"] == 256 and r["q0"] == 136 and r["q4"] == 120
        and r["raices_cosets"] == 120 and r["norma8_cosets"] == 135
        and r["q0_cero_mas_norma8"] is True
        and r["q4_raices"] is True
        and r["solapamiento_raices_norma8"] == 0))
    comprobaciones.append(_comprobacion(
        "pl_pesos",
        sum(d.values()) == 2 ** 24
        and d["4"] + d["8"] + d["12"] == 1869165
        and d["0"] + d["16"] + d["20"] + d["24"] == 2 ** 24 - 1869165))
    ley = actual["leyes"]["H_UNI_180"]
    comprobaciones.append(_comprobacion(
        "H_UNI_180",
        bloque.get("leyes", {}).get("H_UNI_180") == ley
        and ley["se_cumple"] is True))
    comprobaciones.append(_comprobacion(
        "pl_sin_float", bloque.get("sin_float") is True
        and bloque.get("sin_rutas_absolutas") is True))
    comprobaciones.append(_comprobacion(
        "pl_todas", actual["todas"] is True and bloque.get("todas") is True))
    return comprobaciones


def _estructura_leech(bloque):
    """Comprueba ``leech`` (v0.45.0, ``H_UNI_181``)."""
    if not isinstance(bloque, dict):
        return [_comprobacion("leech_presente", False, None)]
    comprobaciones = [_comprobacion("leech_presente", True)]
    comprobaciones.append(_comprobacion(
        "leech_claves",
        set(bloque) == {"codigo", "gram", "capa_minima", "densidad",
                        "golay", "leyes", "todas", "limites",
                        "sin_float", "sin_rutas_absolutas"},
        sorted(bloque)))

    from . import leech as lc
    from .exacto import a_jsonable

    bloque = a_jsonable(bloque)
    try:
        actual = a_jsonable(lc.construir_leech())
    except (KeyError, TypeError, ValueError, IndexError,
            ZeroDivisionError, ArithmeticError):
        actual = None
    if actual is None:
        return comprobaciones + [_comprobacion("leech_recomputo", False, None)]

    for clave in ("codigo", "gram", "capa_minima", "densidad", "golay",
                  "limites"):
        comprobaciones.append(_comprobacion(
            "leech_%s" % clave, bloque.get(clave) == actual[clave]))

    c = actual["codigo"]
    g = actual["gram"]
    cap = actual["capa_minima"]
    den = actual["densidad"]
    gol = actual["golay"]
    comprobaciones.append(_comprobacion(
        "leech_c",
        c["dim_d"] == 8 and c["dim_e"] == 4 and c["dim_c"] == 12
        and c["clases"] == 4096 and c["q_cero"] is True
        and c["min_peso"] == 16
        and c["pesos"] == {"16": 2925, "24": 1170}))
    comprobaciones.append(_comprobacion(
        "leech_gram",
        g["det_gamma"] == 1 and g["det_2gamma"] == 2 ** 24
        and g["covol"] == 1 and g["diagonal_par"] is True
        and g["min_diagonal"] == 4 and len(g["diagonal"]) == 24))
    comprobaciones.append(_comprobacion(
        "leech_capa",
        cap["pegamento"] == 195840 and cap["raices_l3"] == 720
        and cap["total"] == 196560
        and cap["desglose_estandar"] == {
            "forma_4_4": 1104, "forma_octad": 97152,
            "forma_3_1": 98304, "total": 196560, "coincide": True}))
    comprobaciones.append(_comprobacion(
        "leech_densidad",
        den["rc"] == 0 and Fraction(den["delta2"]) == 1
        and den["cumple"] is True and den["tipo"] == "exacta"))
    comprobaciones.append(_comprobacion(
        "leech_golay", gol["se_cumple"] is True
        and gol["agrupamiento_natural"]["clases_peso8"] == 9
        and gol["agrupamiento_natural"]["clases_peso12"] == 464
        and gol["trio"]["peso_unos"] in (4, 8)
        and gol["trio"]["trios"] == 3795))
    ley = actual["leyes"]["H_UNI_181"]
    comprobaciones.append(_comprobacion(
        "H_UNI_181",
        bloque.get("leyes", {}).get("H_UNI_181") == ley
        and ley["se_cumple"] is True))
    comprobaciones.append(_comprobacion(
        "leech_sin_float", bloque.get("sin_float") is True
        and bloque.get("sin_rutas_absolutas") is True))
    comprobaciones.append(_comprobacion(
        "leech_todas", actual["todas"] is True
        and bloque.get("todas") is True))
    return comprobaciones


def _estructura_gv(bloque):
    """Comprueba ``gale_veronese`` (v0.26.0).

    Recalcula desde cero ``H_UNI_120``-``H_UNI_124`` (fusion antipodal,
    identidad de Gale-Veronese, puente con la rigidez, invariancia de base y
    ausencia de rango uno) y compara el bloque completo con el recibo.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("gv_presente", False, None)]
    comprobaciones = [_comprobacion("gv_presente", True)]
    comprobaciones.append(_comprobacion(
        "gv_claves",
        set(bloque) == {"fusion", "veronese", "puente", "invariancia",
                        "rango_uno", "leyes", "todas", "limites"},
        sorted(bloque)))

    from . import gale_veronese as gv

    try:
        actual = gv.construir_gale_veronese()
    except (KeyError, TypeError, ValueError, IndexError, ZeroDivisionError):
        actual = None
    comprobaciones.append(_comprobacion(
        "gv_fusion",
        actual is not None
        and bloque.get("fusion") == actual["fusion"]
        and set(actual["fusion"]) == {str(d) for d in range(2, 9)}
        and all(d["fusion"] and d["rango_fusionado"] == d["k"]
                and d["relacion_suma"] and d["relacion_unica"]
                and d["pares_no_arista"]
                and d["soporte_es_union_de_pares"]
                for d in actual["fusion"].values())))
    comprobaciones.append(_comprobacion(
        "gv_veronese",
        actual is not None
        and bloque.get("veronese") == actual["veronese"]
        and actual["veronese"]["beta_2"]["s_veronese"] == 0
        and actual["veronese"]["beta_2"]["excepcion_d2"] is True
        and actual["veronese"]["beta_2"]["formula"] == -1
        and all(actual["veronese"]["beta_%d" % d]["rango_phi"] == d
                and actual["veronese"]["beta_%d" % d]["s_veronese"]
                == d * (d - 3) // 2
                for d in range(3, 9))))
    comprobaciones.append(_comprobacion(
        "gv_puente",
        actual is not None
        and bloque.get("puente") == actual["puente"]
        and {nombre: dato["s_veronese"]
             for nombre, dato in actual["puente"].items()}
        == {"beta_3": 0, "beta_4": 2, "beta_5": 5, "beta_6": 9,
            "dieciseis_celdas": 2, "veinticuatro_celdas": 10}
        and actual["puente"]["veinticuatro_celdas"]["rango_rigidez"] == 86
        and all(dato["coincide"] and dato["dof"] == 0
                for dato in actual["puente"].values())))
    comprobaciones.append(_comprobacion(
        "gv_invariancia",
        actual is not None
        and bloque.get("invariancia") == actual["invariancia"]
        and all(dato["invariante"] and dato["cambio_no_trivial"]
                for dato in actual["invariancia"].values())
        and actual["invariancia"]["veinticuatro_celdas"]["rango_phi"] == 180))
    comprobaciones.append(_comprobacion(
        "gv_rango_uno",
        actual is not None
        and bloque.get("rango_uno") == actual["rango_uno"]
        and all(dato["clique_maximo"] == d
                and dato["clique_alcanza_cota"]
                and dato["direcciones_rango_uno"] == 0
                for d, dato in ((int(nombre.rsplit("_", 1)[1]), valor)
                                for nombre, valor in actual["rango_uno"].items()
                                if nombre.startswith("beta_")))
        and actual["rango_uno"]["veinticuatro_celdas"]["clique_maximo"] == 3
        and actual["rango_uno"]["veinticuatro_celdas"]
        ["dependencia_en_cliques"] is False
        and actual["rango_uno"]["veinticuatro_celdas"]
        ["direcciones_rango_uno"] == 0))
    comprobaciones.append(_comprobacion(
        "gv_leyes",
        actual is not None
        and bloque.get("leyes") == actual["leyes"]
        and set(bloque.get("leyes", {})) == {
            "H_UNI_120", "H_UNI_121", "H_UNI_122", "H_UNI_123",
            "H_UNI_124"}
        and all(ley["se_cumple"] for ley in bloque["leyes"].values())))
    comprobaciones.append(_comprobacion(
        "gv_cierre",
        actual is not None
        and actual["leyes"]["H_UNI_124"]["sin_float"] is True
        and actual["leyes"]["H_UNI_124"]["sin_rutas_absolutas"] is True
        and actual["leyes"]["H_UNI_124"]["leyes_ok"] is True
        and actual["leyes"]["H_UNI_124"]["determinista"] is True
        and actual["leyes"]["H_UNI_124"]["indice_progresivo"]
        == "ESTADO_PROGRESIVO_PUENTE.json"
        and actual["leyes"]["H_UNI_124"]["conjeturas_abiertas"]
        == [{"nombre": "600-celdas", "s_conjeturado": 250,
             "evidencia": "rango R mod 11 = 470; no certifica el rango Q",
             "adoptada": False}]))
    comprobaciones.append(_comprobacion(
        "gv_limites",
        actual is not None
        and bloque.get("limites") == actual["limites"]
        and actual["limites"] == {
            "casos_fusion": 7, "casos_veronese": 7, "casos_puente": 6,
            "casos_invariancia": 5, "casos_rango_uno": 7,
            "s_dieciseis_celdas": 2, "s_veinticuatro_celdas": 10,
            "clique_veinticuatro_celdas": 3, "leyes": 5}))
    comprobaciones.append(_comprobacion(
        "gv_todas", actual is not None and bloque.get("todas") is True
        and actual["todas"] is True))
    return comprobaciones


def _estructura_rigidez_platonica(bloque):
    """Comprueba ``rigidez_grados_libertad_platonica`` (v0.21.0).

    Recalcula desde los grafos y las coordenadas el rango exacto sobre
    ``Q`` y ``Q(sqrt 5)``, el barrido de Laman, la tabla de Maxwell, las
    fronteras y las triangulaciones.  La igualdad del diccionario completo
    detecta cualquier campo alterado aunque el sello se haya rehecho.
    """
    if not isinstance(bloque, dict):
        return [_comprobacion("rgp_presente", False, None)]
    comprobaciones = [_comprobacion("rgp_presente", True)]
    comprobaciones.append(_comprobacion(
        "rgp_claves",
        set(bloque) == {"testigos", "barrido_2d", "geometria", "fronteras",
                        "leyes", "todas", "limites", "lectura"},
        sorted(bloque)))

    from . import rigidez_grados_libertad_platonica as rgp

    testigos = bloque.get("testigos", {})
    comprobaciones.append(_comprobacion(
        "rgp_testigos", testigos == rgp.tabla_rigidez(),
        sorted(testigos)))
    comprobaciones.append(_comprobacion(
        "rgp_grupos",
        sorted(testigos) == ["16celda", "5celda", "cubo", "dodecaedro",
                             "icosaedro", "octaedro", "tetraedro"],
        sorted(testigos)))

    barrido = bloque.get("barrido_2d", {})
    try:
        barrido_ok = barrido == rgp.rigidez_dos_dimensiones(5)
    except (KeyError, TypeError, ValueError, IndexError):
        barrido_ok = False
    comprobaciones.append(_comprobacion("rgp_recomputo", barrido_ok))
    comprobaciones.append(_comprobacion(
        "rgp_barrido",
        barrido.get("grafos") == 1098
        and barrido.get("con_aristas_minimas") == 128
        and barrido.get("laman") == 108
        and barrido.get("no_laman") == 20
        and barrido.get("libertad_minima") == 0))
    realizaciones = {t.get("nombre"): t
                     for t in barrido.get("testigos_2d", [])}
    comprobaciones.append(_comprobacion(
        "rgp_especiales",
        realizaciones.get("K33", {}).get("rango") == 9
        and realizaciones.get("K33_conica", {}).get("rango") == 8
        and realizaciones.get("K33_conica", {})
        .get("grados_libertad") == 1
        and realizaciones.get("prisma", {}).get("rango") == 9
        and realizaciones.get("prisma_desargues", {})
        .get("rango") == 8))

    geometria = bloque.get("geometria", {})
    try:
        geometria_ok = geometria == rgp.geometria_platonica()
    except (KeyError, TypeError, ValueError, IndexError):
        geometria_ok = False
    comprobaciones.append(_comprobacion("rgp_geometria", geometria_ok))
    ico = geometria.get("icosaedro", {})
    dod = geometria.get("dodecaedro", {})
    comprobaciones.append(_comprobacion(
        "rgp_isostaticos",
        testigos.get("icosaedro", {}).get("isostatico_3d") is True
        and testigos.get("octaedro", {}).get("isostatico_3d") is True
        and testigos.get("tetraedro", {}).get("isostatico_3d") is True
        and testigos.get("cubo", {}).get("isostatico_3d") is False
        and testigos.get("dodecaedro", {}).get("isostatico_3d")
        is False))
    comprobaciones.append(_comprobacion(
        "rgp_icosaedro",
        ico.get("aristas") == 30
        and ico.get("caras") == 20
        and ico.get("todas_las_aristas_iguales") is True
        and ico.get("rango_3d") == 30))
    comprobaciones.append(_comprobacion(
        "rgp_dodecaedro",
        dod.get("aristas") == 30
        and dod.get("caras") == 12
        and dod.get("pentagonos_regulares") == 12
        and dod.get("rango_3d") == 30
        and dod.get("grados_libertad_3d") == 24))
    aurea = geometria.get("aurea", {})
    comprobaciones.append(_comprobacion(
        "rgp_aurea",
        aurea.get("cociente_aristas2") == "3/2+1/2*r5"
        and aurea.get("diferencia_radios") == "-1/2+1/2*r5"))
    identidades = geometria.get("identidades", {})
    comprobaciones.append(_comprobacion(
        "rgp_identidades",
        identidades.get("norma_phi") == "-1"
        and identidades.get("traza_phi") == "1"
        and identidades.get("phi_mas_conjugado") == "1"
        and identidades.get("phi_menos_conjugado") == "r5"))
    comprobaciones.append(_comprobacion(
        "rgp_fibonacci",
        len(geometria.get("fibonacci", [])) == 13
        and all(f.get("ok") for f in geometria.get("fibonacci", []))))
    comprobaciones.append(_comprobacion(
        "rgp_dualidad", geometria.get("dualidad", {}).get("ok") is True))

    try:
        fronteras_ok = bloque.get("fronteras") == rgp.fronteras()
    except (KeyError, TypeError, ValueError, IndexError):
        fronteras_ok = False
    comprobaciones.append(_comprobacion("rgp_fronteras", fronteras_ok))

    leyes = bloque.get("leyes", {})
    nombres = ("H_UNI_89", "H_UNI_90", "H_UNI_91", "H_UNI_92",
               "H_UNI_93")
    comprobaciones.append(_comprobacion(
        "rgp_leyes_claves", set(leyes) == set(nombres), sorted(leyes)))
    for nombre in nombres:
        ley = leyes.get(nombre, {})
        comprobaciones.append(_comprobacion(
            "%s: rgp_se_cumple" % nombre,
            ley.get("se_cumple") is True and ley.get("nombre") == nombre))
    try:
        refuerzos_ok = (leyes.get("H_UNI_90", {}).get("refuerzos")
                        == rgp.refuerzos_3d())
        triangulaciones_ok = (
            leyes.get("H_UNI_92", {}).get("triangulaciones")
            == rgp.triangulaciones())
    except (KeyError, TypeError, ValueError, IndexError):
        refuerzos_ok = False
        triangulaciones_ok = False
    comprobaciones.append(_comprobacion("rgp_refuerzos", refuerzos_ok))
    comprobaciones.append(_comprobacion("rgp_triangulaciones",
                                        triangulaciones_ok))
    cierre = leyes.get("H_UNI_93", {})
    comprobaciones.append(_comprobacion(
        "rgp_cierre",
        cierre.get("sin_float") is True
        and cierre.get("sin_rutas_absolutas") is True
        and cierre.get("leyes_ok") is True))
    comprobaciones.append(_comprobacion(
        "rgp_limites",
        isinstance(bloque.get("limites"), dict)
        and len(bloque.get("limites", {})) == 10,
        sorted(bloque.get("limites", {}))))
    comprobaciones.append(_comprobacion(
        "rgp_lectura",
        isinstance(bloque.get("lectura"), str)
        and bool(bloque.get("lectura"))))
    comprobaciones.append(_comprobacion(
        "rgp_todas", bloque.get("todas") is True))
    return comprobaciones


def verificar_estructura(recibo):
    comprobaciones = []
    comprobaciones.append(_comprobacion(
        "esquema", recibo.get("esquema") == ESQUEMA, recibo.get("esquema")))
    comprobaciones.append(_comprobacion(
        "version", recibo.get("version") == __version__, recibo.get("version")))
    comprobaciones.append(_comprobacion(
        "sello_sha256", verificar_sello(recibo), recibo.get("sha256")))
    comprobaciones.append(_comprobacion(
        "sin_float", not contiene_float(recibo)))
    comprobaciones.append(_comprobacion(
        "sin_rutas_locales", not contiene_ruta_absoluta(recibo)))

    instancias = recibo.get("instancias", {})
    esperadas = list(familia().keys())
    comprobaciones.append(_comprobacion(
        "instancias_exactas",
        sorted(instancias.keys()) == sorted(esperadas),
        sorted(instancias.keys()),
    ))
    lentes_requeridas = {
        "cohomologia", "frontera_entera", "algebra_fp", "juegos",
        "stokes", "bellman",
    }
    for clave in esperadas:
        datos = instancias.get(clave, {})
        presentes = set(datos.get("lentes", {}))
        comprobaciones.append(_comprobacion(
            "%s: seis_lentes" % clave,
            presentes == lentes_requeridas,
            sorted(presentes),
        ))
        banderas = datos.get("obstruccion_por_lente", {})
        comprobaciones.append(_comprobacion(
            "%s: banderas_completas" % clave,
            set(banderas) == lentes_requeridas,
            sorted(banderas),
        ))
        comprobaciones.append(_comprobacion(
            "%s: lentes_coherentes" % clave,
            len(set(banderas.values())) == 1
            and banderas.get("cohomologia") == datos.get("frustrada"),
            banderas,
        ))

    consistencia = recibo.get("consistencia", {})
    comprobaciones.append(_comprobacion(
        "consistencia_todas", consistencia.get("todas") is True))
    for afirmacion in consistencia.get("afirmaciones", []):
        comprobaciones.append(_comprobacion(
            "afirmacion: " + afirmacion.get("afirmacion", "?"),
            afirmacion.get("se_cumple") is True,
        ))

    comprobaciones.extend(_estructura_orden_superior(recibo.get("orden_superior")))
    comprobaciones.extend(_estructura_torre(recibo.get("torre_obstruccion")))
    comprobaciones.extend(
        _estructura_persistencia(recibo.get("persistencia_consistencia")))
    comprobaciones.extend(
        _estructura_dualidad(recibo.get("dualidad_alexander")))
    comprobaciones.extend(
        _estructura_joins(recibo.get("joins_y_reparacion_secuencial")))
    comprobaciones.extend(
        _estructura_torsion(recibo.get("torsion_y_h_vector_dual")))
    comprobaciones.extend(
        _estructura_cohomologia(recibo.get("cohomologia_uct_y_h_algebra")))
    comprobaciones.extend(
        _estructura_stanley_reisner(recibo.get("stanley_reisner_y_morse")))
    comprobaciones.extend(
        _estructura_hochster(recibo.get("hochster_morse_complejo_y_ls")))
    comprobaciones.extend(
        _estructura_auslander(recibo.get("auslander_terai_uct_y_colapso")))
    comprobaciones.extend(
        _estructura_beh(recibo.get("beh_gorenstein_y_hodge_combinatorio")))
    comprobaciones.extend(
        _estructura_kirchhoff(recibo.get("kirchhoff_froberg_y_macaulay")))
    comprobaciones.extend(_estructura_hodge_forman_reisner(
        recibo.get("hodge_forman_reisner")))
    comprobaciones.extend(_estructura_betti_calor(
        recibo.get("betti_graduados_calor_ollivier_y_rigidez")))
    comprobaciones.extend(_estructura_nucleo(
        recibo.get("nucleo_fraccionario_obstruccion")))
    comprobaciones.extend(_estructura_independencia(
        recibo.get("independencia_nervio_y_evasividad")))
    comprobaciones.extend(_estructura_ortogonal_dual(
        recibo.get("ortogonal_dual_curvatura")))
    comprobaciones.extend(_estructura_moore_penrose(
        recibo.get("moore_penrose_k_polinomio")))
    comprobaciones.extend(_estructura_morse_betti_dehn(
        recibo.get("morse_betti_determinante_dehn")))
    comprobaciones.extend(_estructura_rigidez_platonica(
        recibo.get("rigidez_grados_libertad_platonica")))
    comprobaciones.extend(_estructura_lrc(
        recibo.get("laplaciano_rigidez_cauchy_dualidad")))
    comprobaciones.extend(_estructura_mcp(
        recibo.get("maxwell_calladine_prestress")))
    comprobaciones.extend(_estructura_r4d(
        recibo.get("rigidez_4d_simetria_no_psd")))
    comprobaciones.extend(_estructura_ape(
        recibo.get("atlas_prestress_estructural")))
    comprobaciones.extend(_estructura_est(
        recibo.get("estratos_gauge_afin")))
    comprobaciones.extend(_estructura_gv(
        recibo.get("gale_veronese")))
    comprobaciones.extend(_estructura_gac(
        recibo.get("gale_afin_circuitos")))
    comprobaciones.extend(_estructura_scc(
        recibo.get("sesenta_celdas_y_cables")))
    comprobaciones.extend(_estructura_pm(
        recibo.get("puente_matroidal")))
    comprobaciones.extend(_estructura_ri(
        recibo.get("representacion_icosiana")))
    comprobaciones.extend(_estructura_ie(
        recibo.get("icosianos_e8")))
    comprobaciones.extend(_estructura_cn(
        recibo.get("clases_por_norma")))
    comprobaciones.extend(_estructura_gi(
        recibo.get("galois_icosiano")))
    comprobaciones.extend(_estructura_pg(
        recibo.get("polarizacion_galois")))
    comprobaciones.extend(_estructura_mtc(
        recibo.get("modulo_2t_cosets")))
    comprobaciones.extend(_estructura_tpg(
        recibo.get("teorema_polarizacion_galois")))
    comprobaciones.extend(_estructura_c600(
        recibo.get("capas_galois_600")))
    comprobaciones.extend(_estructura_dg(
        recibo.get("descenso_galois")))
    comprobaciones.extend(_estructura_cg(
        recibo.get("conexion_galois")))
    comprobaciones.extend(_estructura_cc(
        recibo.get("conexion_coordenada")))
    comprobaciones.extend(_estructura_md(
        recibo.get("marcos_d4")))
    comprobaciones.extend(_estructura_agc(
        recibo.get("accion_galois_celdas")))
    comprobaciones.extend(_estructura_tc(
        recibo.get("trialidad_cosets")))
    comprobaciones.extend(_estructura_tl(
        recibo.get("turyn_leech")))
    comprobaciones.extend(_estructura_dr(
        recibo.get("densidad_reticulo")))
    comprobaciones.extend(_estructura_pl(
        recibo.get("particion_l2")))
    comprobaciones.extend(_estructura_leech(
        recibo.get("leech")))

    return {
        "ok": all(c["se_cumple"] for c in comprobaciones),
        "comprobaciones": comprobaciones,
    }


def verificar_por_recomputo(recibo):
    """Recomputa el recibo desde cero y lo compara con el declarado.

    Nunca usa la cache: comparar una entrada de cache consigo misma no
    probaria nada.
    """
    reconstruido = construir_recibo(cache=False)
    igual = json_canonico(reconstruido) == json_canonico(recibo)
    return {
        "ok": igual,
        "sha256_declarado": recibo.get("sha256"),
        "sha256_recomputado": reconstruido.get("sha256"),
        "igualdad_canonica": igual,
    }


def verificar(recibo, recalcular=True):
    estructura = verificar_estructura(recibo)
    resultado = {
        "ok": estructura["ok"],
        "estructura": estructura,
    }
    if recalcular:
        recomputo = verificar_por_recomputo(recibo)
        resultado["recomputo"] = recomputo
        resultado["ok"] = resultado["ok"] and recomputo["ok"]
    return resultado


# ---------------------------------------------------------------------------
# Auto-prueba matematica (independiente del recibo)
# ---------------------------------------------------------------------------

def self_test():
    comprobaciones = []

    def check(nombre, valor):
        comprobaciones.append(_comprobacion(nombre, valor))

    fam = familia()
    check("familia_tres_instancias", set(fam) == {
        "ciclo_3_frustrado", "ciclo_4_consistente", "arbol_abierto"})

    # --- frontera entera -------------------------------------------------
    from . import frontera_entera

    entero = {k: frontera_entera.analizar(v) for k, v in fam.items()}
    c3, c4, arb = (entero[k] for k in (
        "ciclo_3_frustrado", "ciclo_4_consistente", "arbol_abierto"))
    check("C3_smith_1_1_2", c3["invariantes_smith"] == [1, 1, 2])
    check("C3_torsion_2", c3["orden_torsion"] == 2)
    check("C3_delta_1", c3["delta_global"] == 1)
    check("C3_sin_solucion_entera", not c3["tiene_solucion_entera"])
    check("C3_dos_b_en_imagen", c3["dos_b_en_imagen_entera"])
    check("C3_certificado_paridad", c3["certificado_paridad"] is not None
          and c3["certificado_paridad"]["verificado"])
    check("C3_local_consistente", c3["local_todo_consistente"])
    check("C4_delta_0", c4["delta_global"] == 0)
    check("C4_solucion_entera", c4["tiene_solucion_entera"])
    check("arbol_delta_0", arb["delta_global"] == 0)

    # --- cohomologia -----------------------------------------------------
    from . import cohomologia_stokes as coh

    simp = {k: coh.analizar_simplicial(v) for k, v in fam.items()}
    check("C3_betti_1_1_0", simp["ciclo_3_frustrado"]["betti"] == [1, 1, 0])
    check("C4_betti_1_1_0", simp["ciclo_4_consistente"]["betti"] == [1, 1, 0])
    check("arbol_betti_1_0_0", simp["arbol_abierto"]["betti"] == [1, 0, 0])
    check("C3_clase_no_nula",
          simp["ciclo_3_frustrado"]["clase_holonomia_no_nula"])
    check("C4_clase_nula",
          not simp["ciclo_4_consistente"]["clase_holonomia_no_nula"])
    check("C3_stokes_1",
          simp["ciclo_3_frustrado"]["emparejamiento_stokes_mod2"] == 1)
    check("C4_stokes_0",
          simp["ciclo_4_consistente"]["emparejamiento_stokes_mod2"] == 0)
    massey = coh.validar_massey()
    check("heisenberg_dim_H", massey["dim_H"] == [1, 2, 2, 1])
    check("heisenberg_massey_no_nulo", massey["massey_a_a_b"]["no_nulo"])
    check("heisenberg_massey_definido", massey["massey_a_a_b"]["definido"])
    ciclos = coh.validar_ciclos()
    check("ciclo_cdga_frustrado_H",
          ciclos["frustrado_h1"]["dim_H"] == [1, 0, 1, 2])
    check("ciclo_cdga_consistente_H",
          ciclos["consistente_h0"]["dim_H"] == [1, 1, 2, 2])
    check("ciclo_cdga_massey_nulo",
          not ciclos["frustrado_h1"]["massey_w_w_w"]["no_nulo"])

    # --- algebra sobre F_p ----------------------------------------------
    from . import algebra_fp

    fp = {k: algebra_fp.analizar(v) for k, v in fam.items()}
    cert3 = fp["ciclo_3_frustrado"]["P_PEQUENO"]["booleano"]["certificado"]
    check("C3_nullstellensatz_identidad", cert3["identidad_completa"])
    check("C3_nullstellensatz_verificado", cert3["verificado"])
    check("C3_booleano_insatisfacible",
          not fp["ciclo_3_frustrado"]["P_PEQUENO"]["booleano"]["satisfacible"])
    check("C3_relajacion_unica",
          fp["ciclo_3_frustrado"]["relajacion_unica_no_booleana"])
    check("C4_testigo_booleano",
          fp["ciclo_4_consistente"]["P_PEQUENO"]["booleano"]["satisfacible"])
    check("C3_identidad_tambien_en_bn254",
          fp["ciclo_3_frustrado"]["P_BN254"]["booleano"]["certificado"]
          ["identidad_completa"])

    # --- juegos ----------------------------------------------------------
    from . import juegos_kkt as jk

    j3 = juego_capacidad("ciclo_3_frustrado")
    j4 = juego_capacidad("ciclo_4_consistente")
    ja = juego_capacidad("arbol_abierto")
    check("C3_shapley_un_tercio",
          jk.shapley(j3) == [Fraction(1, 3), Fraction(1, 3), Fraction(1, 3)])
    check("C3_shapley_suma_1",
          sum(jk.shapley(j3)) == 1)
    check("C3_nucleo_vacio", jk.nucleo(j3)["vacio"])
    check("C3_eps_un_tercio", jk.least_core(j3)["eps"] == Fraction(1, 3))
    check("C3_kkt_certificado",
          jk.kkt_least_core(j3)["certificado_dual"])
    check("C4_nucleo_no_vacio", not jk.nucleo(j4)["vacio"])
    check("C4_nucleo_punto", jk.nucleo(j4)["punto"] == [1, 0, 0, 0])
    check("C4_shapley_suma_1", sum(jk.shapley(j4)) == 1)
    check("arbol_nucleo_no_vacio", not jk.nucleo(ja)["vacio"])
    check("C3_banzhaf_suma",
          jk.banzhaf(j3)["suma_normalizada"] == Fraction(3, 2))
    check("C3_proyeccion_shapley_dentro",
          jk.proyeccion_shapley(j3)["dentro"])

    # --- Bellman ---------------------------------------------------------
    from . import bellman_exacto as be

    b3 = be.analizar(fam["ciclo_3_frustrado"])
    b4 = be.analizar(fam["ciclo_4_consistente"])
    ba = be.analizar(fam["arbol_abierto"])
    check("C3_V_optimo_2", b3["V_optimo"] == 2)
    check("C3_V_rodante_0", b3["V_rodante"] == 0)
    check("C3_brecha_2", b3["brecha"] == 2)
    check("C3_delta_2_0_0", b3["residuales"] == [2, 0, 0])
    check("C3_brecha_cerrada_W2", b3["brecha_cerrada_con"] == 2)
    check("C3_residuales_positivos", b3["residuales_no_negativos"])
    check("C3_suma_igual_brecha", b3["suma_residuales"] == b3["brecha"])
    check("C4_brecha_0", b4["brecha"] == 0)
    check("arbol_brecha_0", ba["brecha"] == 0)
    check("arbol_W_efectivo_total", ba["W"] == ba["T"])

    # --- recibo ----------------------------------------------------------
    recibo = construir_recibo()
    check("recibo_sello", verificar_sello(recibo))
    check("recibo_consistencia", recibo["consistencia"]["todas"])

    # --- orden superior (v0.2.0) ----------------------------------------
    from .sistema import hipergrafo_ternario
    from . import orden_superior

    rp2 = coh.validar_rp2()
    check("rp2_d_cuadrado_cero", rp2["d1_d2_cero"])
    check("rp2_betti_Q", rp2["betti_Q"] == [1, 0, 0])
    check("rp2_betti_F2", rp2["betti_F2"] == [1, 1, 1])
    check("rp2_copa_alpha_no_nula", rp2["copa_no_nula"])
    check("rp2_residuo_mod2_una_cara",
          sum(rp2["copa_residuo_mod2"]) == 1)

    borromeo = coh.validar_borromeo()
    check("borromeo_dim_H",
          borromeo["dim_H"] == [1, 3, 8, 12, 8, 3, 1])
    check("borromeo_d_cuadrado_cero", borromeo["d_cuadrado_cero"])
    check("borromeo_pares_exactos", borromeo["pares_todos_exactos"])
    check("borromeo_massey_no_nulo", borromeo["massey"]["no_nulo"])
    check("borromeo_massey_no_indeterminado",
          not borromeo["massey"]["en_indeterminacion"])

    tern = frontera_entera.analizar_hipergrafo(hipergrafo_ternario())
    check("ternario_smith_1_1_1_3", tern["invariantes_smith"] == [1, 1, 1, 3])
    check("ternario_torsion_3", tern["orden_torsion"] == 3)
    check("ternario_sin_solucion_entera", not tern["tiene_solucion_entera"])
    check("ternario_propios_consistentes",
          tern["todos_subconjuntos_propios_consistentes"])
    check("ternario_relajacion_unica", tern["relajacion_unica_no_entera"])

    jc3 = jk.juego_consistencia(fam["ciclo_3_frustrado"])
    jc4 = jk.juego_consistencia(fam["ciclo_4_consistente"])
    jt = jk.juego_consistencia(hipergrafo_ternario())
    check("consistencia_C3_orden_3",
          jk.orden_interaccion(jc3) == 3)
    check("consistencia_C4_orden_0",
          jk.orden_interaccion(jc4) == 0)
    check("consistencia_ternario_orden_4",
          jk.orden_interaccion(jt) == 4)
    check("consistencia_C3_dividendo_maximo",
          jk.dividendos_harsanyi(jc3)["soporte"] == {0: 1, 7: -1})

    dual3 = jk.dualidad_least_core(j3)
    check("dualidad_C3_identidad", dual3.get("identidad_dual") is True)
    check("dualidad_C3_holgura_media", dual3.get("holgura_media_igual_maxima"))
    check("dualidad_C3_core_vacio_ssi_eps",
          dual3.get("eps_no_positivo_ssi_core") is True)

    leyes = orden_superior.construir_orden_superior()["leyes"]
    check("H_UNI_5", leyes["H_UNI_5"]["se_cumple"])
    check("H_UNI_6", leyes["H_UNI_6"]["se_cumple"])
    check("H_UNI_7", leyes["H_UNI_7"]["se_cumple"])
    check("leyes_todas", leyes["todas"])

    # --- complejo de consistencia y torre (v0.3.0) -----------------------
    from . import complejo_consistencia as cc

    c3 = fam["ciclo_3_frustrado"]
    c4 = fam["ciclo_4_consistente"]
    arb = fam["arbol_abierto"]
    tern = hipergrafo_ternario()

    comp3 = cc.complejo_de_consistencia(c3)
    check("complejo_C3_f_vector", comp3["f_vector"] == [3, 3, 0])
    check("complejo_C3_betti", comp3["betti"] == [1, 1, 0])
    check("complejo_C3_no_simplex", not comp3["es_simplex_completo"])
    check("complejo_C3_euler_0", comp3["euler"] == 0)
    check("complejo_C4_simplex", cc.complejo_de_consistencia(c4)[
        "es_simplex_completo"])
    check("complejo_arbol_simplex", cc.complejo_de_consistencia(arb)[
        "es_simplex_completo"])
    comp_tern = cc.complejo_de_consistencia(tern)
    check("complejo_ternario_f_vector", comp_tern["f_vector"] == [4, 6, 4, 0])
    check("complejo_ternario_betti", comp_tern["betti"] == [1, 0, 1, 0])

    pol3 = cc.polinomio_obstruccion(c3)
    check("polinomio_C3_1_0_0_m1", pol3["coeficientes"] == [1, 0, 0, -1])
    check("polinomio_C3_grado_3", pol3["grado"] == 3)
    check("polinomio_C3_forma_binomio", pol3["forma"] == "binomio 1 - t^3")
    check("polinomio_C4_constante",
          cc.polinomio_obstruccion(c4)["coeficientes"] == [1, 0, 0, 0, 0])
    pol_tern = cc.polinomio_obstruccion(tern)
    check("polinomio_ternario_1_0_0_0_m1",
          pol_tern["coeficientes"] == [1, 0, 0, 0, -1])
    check("polinomio_ternario_grado_4", pol_tern["grado"] == 4)

    for clave, inst in (("ciclo_3_frustrado", c3),
                        ("ciclo_4_consistente", c4),
                        ("arbol_abierto", arb),
                        ("hipergrafo_ternario", tern)):
        check("%s_mobius_euler" % clave,
              cc.mobius_topologico(inst)["coinciden"])

    t3 = cc.torre(c3)
    check("torre_C3_esfera", t3["topologico"]["es_esfera"])
    check("torre_C3_grado_homologico_1",
          t3["topologico"]["grado_homologico"] == 1)
    check("torre_C3_dof_suma_1",
          t3["algebraico"]["dof"] + t3["topologico"]["dof"] == 1)
    check("torre_C3_umbral_2", t3["umbral_aridad"] == 2)
    check("torre_C3_orden_3", t3["orden"] == 3)

    t4 = cc.torre(c4)
    check("torre_C4_contratil", t4["topologico"]["es_simplex_completo"])
    check("torre_C4_dof_suma_1",
          t4["algebraico"]["dof"] + t4["topologico"]["dof"] == 1)
    check("torre_arbol_umbral_none",
          cc.torre(arb)["umbral_aridad"] is None)

    tt = cc.torre(tern)
    check("torre_ternario_esfera", tt["topologico"]["es_esfera"])
    check("torre_ternario_grado_homologico_2",
          tt["topologico"]["grado_homologico"] == 2)
    check("torre_ternario_umbral_3", tt["umbral_aridad"] == 3)
    check("torre_ternario_orden_4", tt["orden"] == 4)

    torre = cc.construir_torre()
    torre_leyes = torre["leyes"]
    check("torre_todas", torre_leyes["todas"])
    for nombre in ("H_UNI_8", "H_UNI_9", "H_UNI_10", "H_UNI_11", "H_UNI_12"):
        check(nombre, torre_leyes[nombre]["se_cumple"])

    # --- persistencia de la consistencia (v0.4.0) ------------------------
    from . import persistencia as per

    d3 = per.diagrama_persistencia(c3)
    check("persistencia_C3_finitas", d3["finitas_por_grado"] == [2, 0, 0])
    check("persistencia_C3_esenciales",
          d3["esenciales_por_grado"] == [1, 1, 0])
    check("persistencia_C3_orden", d3["orden_persistente"] == 3)
    check("persistencia_C3_nacimiento", d3["nacimiento_obstruccion"] == 2)
    check("persistencia_C3_dof", d3["dof_topologico"] == 1)
    check("persistencia_C3_uniforme", d3["uniforme"])

    dt = per.diagrama_persistencia(tern)
    check("persistencia_ternario_finitas",
          dt["finitas_por_grado"] == [3, 3, 0, 0])
    check("persistencia_ternario_esenciales",
          dt["esenciales_por_grado"] == [1, 0, 1, 0])
    check("persistencia_ternario_orden", dt["orden_persistente"] == 4)
    check("persistencia_ternario_nacimiento",
          dt["nacimiento_obstruccion"] == 3)

    d4 = per.diagrama_persistencia(c4)
    check("persistencia_C4_finitas", d4["finitas_por_grado"] == [3, 3, 1, 0])
    check("persistencia_C4_sin_esencial_positiva", d4["dof_topologico"] == 0)
    check("persistencia_C4_orden_0", d4["orden_persistente"] == 0)

    da = per.diagrama_persistencia(arb)
    check("persistencia_arbol_finitas", da["finitas_por_grado"] == [2, 1, 0])
    check("persistencia_arbol_orden_0", da["orden_persistente"] == 0)

    for clave, inst in (
        ("ciclo_3_frustrado", c3),
        ("ciclo_4_consistente", c4),
        ("arbol_abierto", arb),
        ("hipergrafo_ternario", tern),
    ):
        d = per.diagrama_persistencia(inst)
        check("%s_esencial_igual_betti" % clave,
              all(d["esenciales_por_grado"][i] == d["betti"][i]
                  for i in range(d["vertices"])))

    persistencia = per.construir_persistencia()
    per_leyes = persistencia["leyes"]
    check("persistencia_todas", per_leyes["todas"])
    for nombre in ("H_UNI_13", "H_UNI_14", "H_UNI_15", "H_UNI_16"):
        check(nombre, per_leyes[nombre]["se_cumple"])

    # --- dualidad de Alexander (v0.5.0) ----------------------------------
    from . import alexander as ax

    a3 = ax.analizar_testigo(c3)
    check("alexander_C3_propio", a3["propio"])
    check("alexander_C3_dual_una_cara", a3["dual"]["caras"] == 1)
    check("alexander_C3_dual_betti", a3["dual"]["betti_reducida"] == [1, 0, 0, 0])
    check("alexander_C3_betti", a3["complejo"]["betti_reducida"] == [0, 0, 1, 0])
    check("alexander_C3_euler", a3["euler"]["se_cumple"])
    check("alexander_C3_euler_valor", a3["euler"]["reducida_K"] == -1)
    check("alexander_C3_minimal", a3["dual"]["minimales_no_caras"] == [7])
    check("alexander_C3_facetas", a3["dual"]["facetas"] == [0])
    check("alexander_C3_biyeccion", a3["dual"]["biyeccion_ok"])
    check("alexander_C3_reparacion", a3["reparacion"]["se_cumple"])
    check("alexander_C3_coste", a3["reparacion"]["emparejamiento"][
        "coste_total"] == 1)

    at = ax.analizar_testigo(tern)
    check("alexander_ternario_propio", at["propio"])
    check("alexander_ternario_dual_betti",
          at["dual"]["betti_reducida"] == [1, 0, 0, 0, 0])
    check("alexander_ternario_euler", at["euler"]["se_cumple"])
    check("alexander_ternario_reparacion", at["reparacion"]["se_cumple"])

    a4 = ax.analizar_testigo(c4)
    check("alexander_C4_simplex", not a4["propio"])
    check("alexander_C4_sin_dual", a4["dual"] is None)
    aa = ax.analizar_testigo(arb)
    check("alexander_arbol_simplex", not aa["propio"])

    dos = ax.analizar_testigo(ax._dos_triangulos())
    check("alexander_dos_betti", dos["complejo"]["betti_reducida"]
          == [0, 0, 0, 0, 1, 0, 0])
    check("alexander_dos_dual_betti", dos["dual"]["betti_reducida"]
          == [0, 1, 0, 0, 0, 0, 0])
    check("alexander_dos_biyeccion", dos["dual"]["biyeccion_ok"])
    check("alexander_dos_euler", dos["euler"]["se_cumple"])
    check("alexander_dos_no_uniforme", not dos["uniforme"])

    contra = ax.contraejemplo_dos_triangulos()
    check("alexander_contraejemplo", contra["se_cumple"])
    check("alexander_contraejemplo_dof", contra["dof_inicial"] == 1
          and all(r["dof_despues"] == 2 for r in contra["reparaciones"]))

    dualidad = ax.construir_dualidad()
    ax_leyes = dualidad["leyes"]
    check("alexander_leyes_todas", ax_leyes["todas"])
    for nombre in ("H_UNI_17", "H_UNI_18", "H_UNI_19", "H_UNI_20"):
        check(nombre, ax_leyes[nombre]["se_cumple"])
    check("alexander_todas", dualidad["todas"])

    # --- joins y reparacion secuencial (v0.6.0) --------------------------
    from . import joins as jn

    base = jn._complejos_base()
    n3, caras3 = base["ciclo_3_frustrado"]
    nt, carast = base["hipergrafo_ternario"]
    n33, caras33 = jn.join_simplicial(n3, caras3, n3, caras3)
    check("join_vertices", n33 == 6)
    check("join_caras_incluye_vacio", 0 in caras33)
    check("join_C3_C3_betti", jn._betti(n33, caras33) == [0, 0, 0, 0, 1, 0, 0])
    check("join_C3_C3_kuneth",
          jn._betti(n33, caras33)
          == jn._kuneth(n3, jn._betti(n3, caras3),
                        n3, jn._betti(n3, caras3)))
    check("join_C3_C3_minimales",
          jn._minimales(n33, caras33) == [7, 56])
    check("join_C3_C3_euler", jn._euler(n33, caras33) == -1)
    check("join_C3_C3_dof", ax._dof(jn._barras(n33, caras33)) == 1)

    n3t, caras3t = jn.join_simplicial(n3, caras3, nt, carast)
    check("join_C3_ternario_betti",
          jn._betti(n3t, caras3t) == [0, 0, 0, 0, 0, 1, 0, 0])
    check("join_C3_ternario_euler", jn._euler(n3t, caras3t) == 1)

    ntt, carastt = jn.join_simplicial(nt, carast, nt, carast)
    check("join_ternario_ternario_betti",
          jn._betti(ntt, carastt) == [0, 0, 0, 0, 0, 0, 1, 0, 0])
    check("join_ternario_ternario_euler", jn._euler(ntt, carastt) == -1)

    t3 = jn.trayectoria_reparacion_secundaria(n3, caras3)
    check("reparacion_C3_trayectoria", t3["trayectoria"] == [1, 0])
    check("reparacion_C3_se_cumple", t3["se_cumple"])
    t33 = jn.trayectoria_reparacion_secundaria(n33, caras33)
    check("reparacion_C3_C3_trayectoria", t33["trayectoria"] == [1, 2, 3])
    check("reparacion_C3_C3_se_cumple", t33["se_cumple"])
    tdos = jn.trayectoria_reparacion_secundaria(
        *jn._caras_de_instancia(ax._dos_triangulos()))
    check("reparacion_dos_triangulos_trayectoria",
          tdos["trayectoria"] == [1, 2, 3])
    check("reparacion_dos_triangulos_suben",
          all(p["delta_dof"] == 1 for p in tdos["pasos"]))

    f_dual = jn.ley_f_vector_dual()
    check("f_vector_dual_C3",
          f_dual["testigos"]["ciclo_3_frustrado"]["pares"][0]["suma"] == 3)
    check("f_vector_dual_todas", f_dual["se_cumple"])

    bloque_joins = jn.construir_joins()
    jn_leyes = bloque_joins["leyes"]
    check("joins_leyes_todas", jn_leyes["todas"])
    for nombre in ("H_UNI_21", "H_UNI_22", "H_UNI_23", "H_UNI_24"):
        check(nombre, jn_leyes[nombre]["se_cumple"])
    check("joins_todas", bloque_joins["todas"])

    # --- homologia entera, h-vector y dualidad entera (v0.7.0) -----------
    from . import torsion as ts

    nr, carasr = ts._complejo_rp2()
    homr = ts.homologia_entera_smith(nr, carasr)
    check("torsion_rp2_vertices", homr["vertices"] == 6)
    check("torsion_rp2_betti", homr["betti_reducida"] == [0] * 7)
    check("torsion_rp2_z2", homr["torsion"] == [[], [], [2], [], [], [], []])
    check("torsion_rp2_smith", homr["smith_ok"] and homr["euler_ok"]
          and homr["divisibilidad"])

    hr = ts.h_vector_stanley_reisner(nr, carasr)
    check("h_vector_rp2", hr["h"] == [1, 3, 6, 0])
    check("h_vector_rp2_suma", hr["suma"] == hr["f_dim"] == 10)
    check("h_vector_rp2_inversion", hr["inversion_ok"])
    check("h_vector_rp2_sin_simetria", hr["simetria"] is False)
    check("h_vector_rp2_evaluacion", hr["evaluacion_menos_uno"] == 4
          and hr["evaluacion_f"] == 4)

    n3, caras3 = ts._complejos_torsion()["ciclo_3_frustrado"]
    h3 = ts.h_vector_stanley_reisner(n3, caras3)
    check("h_vector_C3", h3["h"] == [1, 1, 1])
    check("h_vector_C3_simetria", h3["simetria"] is True)
    hom3 = ts.homologia_entera_smith(n3, caras3)
    check("torsion_C3_trivial",
          hom3["torsion"] == [[], [], [], []])

    clase_c3 = ts.orden_clase(n3, caras3, (1 << n3) - 1)
    check("orden_C3_infinito", clase_c3["orden"] is None)
    minimales_rp2 = sorted(ts.ax._minimales_no_caras(nr, carasr),
                           key=lambda S: (ts._bits(S), S))
    clase_rp2 = ts.orden_clase(nr, carasr, minimales_rp2[0])
    check("orden_rp2_dos", clase_rp2["orden"] == 2)

    dualr = ts.analizar_dualidad_entera("rp2", nr, carasr)
    check("dualidad_entera_rp2", dualr["se_cumple"])
    check("dualidad_entera_rp2_autodual", dualr["autodual"] is True)
    check("dualidad_entera_rp2_betti", dualr["betti_ok"])
    check("dualidad_entera_rp2_torsion", dualr["torsion_ok"])

    reparacion_rp2 = ts.auditar_mayer_vietoris_reparacion(nr, carasr)
    check("mayer_vietoris_rp2", reparacion_rp2["se_cumple"])
    check("mayer_vietoris_rp2_torsion",
          reparacion_rp2["pasos"][0]["regimen"] == "torsion_finita"
          and reparacion_rp2["pasos"][0]["orden_clase"] == 2)

    bloque_torsion = ts.construir_torsion()
    ts_leyes = bloque_torsion["leyes"]
    check("torsion_leyes_todas", ts_leyes["todas"])
    for nombre in ("H_UNI_25", "H_UNI_26", "H_UNI_27", "H_UNI_28"):
        check(nombre, ts_leyes[nombre]["se_cumple"])
    check("torsion_todas", bloque_torsion["todas"])

    from . import cohomologia_entera as ce

    bloque_cohomologia = ce.construir_cohomologia()
    ce_leyes = bloque_cohomologia["leyes"]
    check("cohomologia_leyes_todas", ce_leyes["todas"])
    for nombre in ("H_UNI_29", "H_UNI_30", "H_UNI_31", "H_UNI_32"):
        check(nombre, ce_leyes[nombre]["se_cumple"])
    check("cohomologia_todas", bloque_cohomologia["todas"])

    rp2_cohomologia = bloque_cohomologia["cohomologias"]["rp2"]
    grupos_rp2 = {g["grado"]: g for g in rp2_cohomologia["cohomologia"]}
    check("rp2_H1_libre", grupos_rp2[1]["rango_libre"] == 0)
    check("rp2_H2_torsion_z2", grupos_rp2[2]["torsion"] == [2])
    check("rp2_uct_coincide", rp2_cohomologia["cohomologia_ok"])
    check("rp2_euler", rp2_cohomologia["euler_ok"])
    check("cohomologia_conmutatividad_rp2",
          bloque_cohomologia["conmutatividad"]["rp2"]["se_cumple"])
    check("cohomologia_h_unidad",
          bloque_cohomologia["h_algebra"]["unidad"]["es_uno"])
    check("cohomologia_h_join",
          bloque_cohomologia["h_algebra"]["unidad_join"]["iguales"])
    check("cohomologia_h_multiplicativo",
          bloque_cohomologia["h_algebra"]["productos_ok"])

    # --- Stanley-Reisner, Reisner y Morse (v0.9.0) -----------------------
    from . import morse_reisner as mr

    complejos_sr = ts._complejos_torsion()
    check("sr_ocho_testigos", set(complejos_sr) == set(_SR_TESTIGOS))
    for nombre, (n, caras) in complejos_sr.items():
        hil = mr.auditar_hilbert(n, caras)
        check("%s_hilbert" % nombre,
              hil["N"] == n + 2
              and hil["identidad_ok"] is True
              and hil["h_ok"] is True
              and hil["se_cumple"] is True)
        rei = mr.auditar_reisner(n, caras)
        check("%s_reisner_Q" % nombre, rei["cm_Q"] is True)
        check("%s_reisner_F3" % nombre, rei["cm_F3"] is True)
        check("%s_reisner_F2" % nombre,
              rei["cm_F2"] is (nombre != "rp2"))
        check("%s_flag" % nombre,
              mr.auditar_flag(n, caras)["es_flag"] is _SR_FLAG[nombre])
        mor = mr.morse_discreto_forman(caras, n)
        check("%s_morse_valido" % nombre,
              mor["emparejamiento_valido"] is True
              and mor["aciclico"] is True
              and mor["morse_ok"] is True)
        check("%s_morse_critico" % nombre,
              mor["vector_critico"] == _SR_CRITICO[nombre])
        dua = mr.auditar_dualidad_morse_alexander(nombre, n, caras)
        check("%s_morse_alexander" % nombre, dua["se_cumple"] is True)
        check("%s_morse_autodual" % nombre,
              dua.get("autodual", False) == (nombre == "rp2"))

    bloque_sr = mr.construir_stanley_reisner()
    sr_leyes = bloque_sr["leyes"]
    check("sr_leyes_todas", sr_leyes["todas"])
    for nombre in ("H_UNI_33", "H_UNI_34", "H_UNI_35", "H_UNI_36"):
        check(nombre, sr_leyes[nombre]["se_cumple"])
    check("sr_todas", bloque_sr["todas"])

    # --- Hochster, Morse diferencial y copa (v0.10.0) --------------------
    from . import hochster_morse as hm

    complejos_hm = hm.testigos()
    check("hm_cinco_testigos", set(complejos_hm) == set(_HM_TESTIGOS))
    for nombre, (n, _, facetas) in complejos_hm.items():
        hoc = hm.betti_hochster_stanley_reisner(facetas, n)
        check("%s_hochster_pdim" % nombre,
              hoc["vertices"] == n
              and hoc["pdim_max"] == max(_HM_PDIM[nombre].values())
              and all(hoc["campos"][etiqueta]["pdim"] == esperado
                      for etiqueta, esperado in _HM_PDIM[nombre].items()))
        check("%s_hochster_identidad" % nombre,
              all(campo["identidad_ok"] is True
                  for campo in hoc["campos"].values())
              and hoc["se_cumple"] is True)
        mor = hm.complejo_diferencial_morse(facetas, n)
        check("%s_morse_diferencial" % nombre,
              mor["d_cuadrado"] is True
              and mor["homologia_ok"] is True
              and mor["euler_ok"] is True
              and mor["se_cumple"] is True)
        check("%s_morse_holgura" % nombre,
              mor["vector_critico"] == _HM_VECTOR[nombre]
              and mor["betti_Morse"] == _HM_BETTI[nombre])
        cop = hm.longitud_copa_y_ls(facetas, n)
        check("%s_copa_longitud" % nombre,
              cop["se_cumple"] is True
              and all(cop["campos"][etiqueta]["longitud"] == esperado
                      for etiqueta, esperado in _HM_COPA[nombre].items()))

    rp2_hm = hm.complejo_diferencial_morse(
        complejos_hm["rp2"][2], complejos_hm["rp2"][0])
    matrices_rp2_hm = {m["grado"]: m["matriz"] for m in rp2_hm["matrices"]}
    check("rp2_morse_z2",
          matrices_rp2_hm.get(1) == [[0]] and matrices_rp2_hm.get(2) == [[2]])
    check("rp2_hochster_f2_pdim4",
          hm.betti_hochster_stanley_reisner(
              complejos_hm["rp2"][2], complejos_hm["rp2"][0]
          )["campos"]["F_2"]["pdim"] == 4)

    bloque_hm = hm.construir_hochster_morse()
    hm_leyes = bloque_hm["leyes"]
    check("hm_leyes_todas", hm_leyes["todas"])
    for nombre in ("H_UNI_37", "H_UNI_38", "H_UNI_39", "H_UNI_40"):
        check(nombre, hm_leyes[nombre]["se_cumple"])
    check("hm_todas", bloque_hm["todas"])

    # --- Auslander-Buchsbaum, Terai, colapso y UCT (v0.11.0) -------------
    from . import auslander_terai as at

    for nombre, (n, _, facetas) in at.testigos().items():
        aus = at.auditar_auslander_terai_duality(facetas, n)
        check("%s_auslander" % nombre,
              aus["vertices"] == n
              and aus["aplica_dual"] is True
              and aus["se_cumple"] is True
              and all(campo["pdim"] == _AT_PDIM[nombre][etiqueta]
                      and campo["delta_cm"] == _AT_DCM[nombre][etiqueta]
                      and campo["pdim_dual"]
                      == _AT_PDIM_DUAL[nombre][etiqueta]
                      and campo["reg_ideal_dual"]
                      == _AT_REG_DUAL[nombre][etiqueta]
                      and campo["auslander_buchsbaum"] is True
                      and campo["terai"] is True
                      and campo["eagon_reiner"] is True
                      for etiqueta, campo in aus["campos"].items()))
        uct = at.auditar_coeficientes_universales(facetas, n)
        esperado_uct = _AT_UCT[nombre]
        check("%s_uct" % nombre,
              uct["betti_Q"] == esperado_uct[0]
              and uct["campos"]["F_2"]["betti_F_p"] == esperado_uct[1]
              and uct["campos"]["F_3"]["betti_F_p"] == esperado_uct[2]
              and uct["campos"]["F_2"]["salto_pdim"] == esperado_uct[3]
              and uct["campos"]["F_3"]["salto_pdim"] == esperado_uct[4]
              and uct["se_cumple"] is True)

    for nombre, (n, _, facetas) in at.testigos_colapso().items():
        col = at.jerarquia_colapso_whitehead_morse(facetas, n)
        caras, nucleo, pasos, morse, betti = _AT_COLAPSO[nombre]
        check("%s_colapso" % nombre,
              col["caras"] == caras
              and col["nucleo"] == nucleo
              and col["colapsos"] == pasos
              and col["morse_suma"] == morse
              and col["betti_suma"] == betti
              and col["cadena"] == [caras, nucleo, morse, betti]
              and col["se_cumple"] is True)

    rp2_aus = at.auditar_auslander_terai_duality(
        at.testigos()["rp2"][2], at.testigos()["rp2"][0])
    check("rp2_auslander_f2_no_cm",
          rp2_aus["campos"]["F_2"]["delta_cm"] == 1
          and rp2_aus["campos"]["Q"]["delta_cm"] == 0
          and rp2_aus["campos"]["F_2"]["pdim"] == 4)
    check("disco_3_colapso_total",
          at.jerarquia_colapso_whitehead_morse(
              at._disco_3()[2], at._disco_3()[0])["colapsos"] == 7)

    bloque_at = at.construir_auslander_terai()
    at_leyes = bloque_at["leyes"]
    check("at_leyes_todas", at_leyes["todas"])
    for nombre in ("H_UNI_41", "H_UNI_42", "H_UNI_43", "H_UNI_44"):
        check(nombre, at_leyes[nombre]["se_cumple"])
    check("at_todas", bloque_at["todas"])

    # --- BEH, Dehn-Sommerville y Hodge combinatorio (v0.12.0) -----------
    from . import beh_hodge as bh

    for nombre, (n, _, facetas) in bh.testigos().items():
        datos = bh.auditar_beh_y_gorenstein(facetas, n)
        beh = datos["beh"]["campos"]
        gor = datos["gorenstein"]
        esperado = _BEH_GORENSTEIN[nombre]
        check("%s_beh" % nombre,
              datos["vertices"] == n
              and datos["se_cumple"] is True
              and all(
                  beh[etiqueta]["pdim"] == _BEH_PDIM[nombre][etiqueta]
                  and beh[etiqueta]["betti_totales"]
                  == _BEH_BETTI[nombre][etiqueta]
                  and beh[etiqueta]["cota_ok"] is True
                  and beh[etiqueta]["suma_ok"] is True
                  and beh[etiqueta]["alternada_ok"] is True
                  and beh[etiqueta]["interseccion_completa"]
                  is _BEH_INTERSECCION[nombre]
                  for etiqueta in ("Q", "F_2", "F_3")))
        check("%s_gorenstein" % nombre,
              gor["h"] == esperado["h"]
              and gor["g"] == esperado["g"]
              and gor["simetria_dehn_sommerville"] is esperado["simetria"]
              and gor["gorenstein"] is esperado["gorenstein"])

    for nombre, (n, _, facetas) in bh.testigos_hodge().items():
        datos = bh.auditar_laplaciano_eckmann_hodge(facetas, n)
        esperado = _BEH_HODGE[nombre]
        grados = datos["grados"]
        check("%s_hodge" % nombre,
              datos["vertices"] == n
              and datos["dimension"] == esperado["dimension"]
              and [g["traza"] for g in grados] == esperado["trazas"]
              and [g["nulidad"] for g in grados] == esperado["nulidades"]
              and [g["betti_Q"] for g in grados] == esperado["betti"]
              and datos["energia_total"] == esperado["energia"]
              and datos["hodge_global"] is True
              and datos["trazas_ok"] is True
              and datos["euler_ok"] is True
              and datos["se_cumple"] is True)

    rp2_beh = bh.auditar_beh_y_gorenstein(
        bh.testigos()["rp2"][2], bh.testigos()["rp2"][0])
    check("rp2_beh_f2_exceso",
          rp2_beh["beh"]["campos"]["F_2"]["pdim"] == 4
          and rp2_beh["beh"]["campos"]["F_2"]["interseccion_completa"]
          is False
          and rp2_beh["gorenstein"]["simetria_dehn_sommerville"] is False)
    check("toro_beh_exceso",
          bh.auditar_beh_y_gorenstein(
              bh.testigos()["toro_7"][2],
              bh.testigos()["toro_7"][0])["gorenstein"]["h"]
          == [1, 4, 10, -1])

    bloque_bh = bh.construir_beh_hodge()
    bh_leyes = bloque_bh["leyes"]
    check("bh_leyes_todas", bh_leyes["todas"])
    for nombre in ("H_UNI_45", "H_UNI_46", "H_UNI_47", "H_UNI_48"):
        check(nombre, bh_leyes[nombre]["se_cumple"])
    check("bh_todas", bloque_bh["todas"])

    # --- Kirchhoff-Cheeger, Froberg y Macaulay (v0.13.0) -----------------
    from . import kirchhoff_froberg as kf

    for nombre, (n, _, facetas) in kf.testigos_espectro().items():
        datos = kf.auditar_espectro_kirchhoff_cheeger(facetas, n)
        esperado = _KF_ESPECTRO[nombre]
        grados = datos["grados"]
        check("%s_kirchhoff" % nombre,
              datos["vertices"] == n
              and datos["tau_comb"] == _KF_TAU_COMB[nombre]
              and datos["tau_grafo"] == _KF_TAU_GRAFO[nombre]
              and datos["det_l0"] == _KF_DET_L0[nombre]
              and datos["matriz_arbol_ok"] is True
              and datos["se_cumple"] is True
              and all(
                  g["filas"] == fila
                  and g["beta"] == beta
                  and g["pseudo_determinante"] == pseudo
                  and g["traza_inversa"] == traza
                  and g["ceros_ok"] is True
                  and g["monico_ok"] is True
                  and g["traza_ok"] is True
                  for g, (fila, beta, pseudo, traza)
                  in zip(grados, esperado)))

    for nombre in sorted(kf.testigos()):
        n, _, facetas = kf.testigos()[nombre]
        datos = kf.auditar_froberg_y_macaulay(facetas, n)
        froberg = datos["froberg"]
        esperado_f = _KF_FROBERG[nombre]
        check("%s_froberg" % nombre,
              froberg["dual_facetas"] == esperado_f["dual_facetas"]
              and froberg["aristas"] == esperado_f["aristas"]
              and froberg["grafo_cordal"] is esperado_f["grafo_cordal"]
              and froberg["complemento_cordal"]
              is esperado_f["complemento_cordal"]
              and froberg["resolucion_lineal"] is esperado_f["lineal"]
              and froberg["equivalencia_ok"] is True
              and all(froberg["campos"][etiqueta]["reg"]
                      == esperado_f["reg"]
                      for etiqueta in ("Q", "F_2", "F_3"))
              and froberg["se_cumple"] is True)

    for nombre, (n, _, facetas) in kf.testigos_espectro().items():
        datos = kf.auditar_froberg_y_macaulay(facetas, n)["macaulay"]
        esperado_m = _KF_MACAULAY[nombre]
        check("%s_macaulay" % nombre,
              datos["h"] == esperado_m["h"]
              and datos["D"] == esperado_m["D"]
              and datos["macaulay_ok"] is esperado_m["ok"]
              and datos["h_0_uno"] is True)

    bloque_kf = kf.construir_kirchhoff_froberg()
    kf_leyes = bloque_kf["leyes"]
    check("kf_leyes_todas", kf_leyes["todas"])
    for nombre in ("H_UNI_49", "H_UNI_50", "H_UNI_51", "H_UNI_52"):
        check(nombre, kf_leyes[nombre]["se_cumple"])
    check("kf_todas", bloque_kf["todas"])

    # --- Hodge racional, Forman-Ricci, Reisner y Eagon-Reiner (v0.14.0) --
    from . import hodge_forman_reisner as hf

    for nombre, (n, _, facetas) in hf.testigos_hodge().items():
        datos = hf.auditar_proyectores_hodge(facetas, n)
        grados = datos["grados"]
        esperado = _HFR_PROYECTORES[nombre]
        check("%s_hodge" % nombre,
              datos["vertices"] == n
              and datos["dimension"] == _HFR_DIM[nombre]
              and datos["f_vector"][:len(_HFR_F[nombre])] == _HFR_F[nombre]
              and datos["beta"] == _HFR_BETA[nombre]
              and datos["se_cumple"] is True
              and len(grados) == len(esperado)
              and all(
                  g["traza_harm"] == traza
                  and g["rango_exacto"] == rango_e
                  and g["rango_coexacto"] == rango_c
                  and g["idempotencia_ok"] is True
                  and g["simetria_ok"] is True
                  and g["ortogonalidad_ok"] is True
                  and g["particion_ok"] is True
                  and g["traza_ok"] is True
                  and g["pitagoras_ok"] is True
                  and g["minimalidad_ok"] is True
                  for g, (traza, rango_e, rango_c)
                  in zip(grados, esperado)))

    ciclo = hf.testigos_hodge()["ciclo_3_frustrado"]
    datos_ciclo = hf.auditar_proyectores_hodge(
        ciclo[2], ciclo[0], matrices=True)
    check("ciclo_3_proyectores_ratonales",
          all(grado["proyectores"] == hf._PROYECTORES_CICLO3[grado["grado"]]
              for grado in datos_ciclo["grados"]))

    for nombre, (n, _, facetas) in hf.testigos_hodge().items():
        datos = hf.auditar_forman_ricci(facetas, n)
        esperado = _HFR_FORMAN[nombre]
        grados = datos["grados"]
        check("%s_forman" % nombre,
              datos["vertices"] == n
              and datos["se_cumple"] is True
              and [g["min"] for g in grados] == esperado["min"]
              and [g["max"] for g in grados] == esperado["max"]
              and [g["beta"] for g in grados] == esperado["beta"]
              and all(
                  g["aristas_formula_ok"] is True
                  and g["bochner_ok"] is True
                  and g["obstruccion_ok"] is True
                  and g["aplica_bochner"] is (g["grado"] >= 1)
                  for g in grados))

    # Identidades puntuales de la curvatura de Forman-Ricci.
    esfera = hf.testigos_hodge()["esfera_2"]
    ric_esfera = hf._ricci_forman(
        esfera[0], hf.hm._cerrar(esfera[2]), 1)
    check("forman_esfera_aristas_cuatro",
          [valor for _, valor in ric_esfera] == [4] * 6)
    toro = hf.testigos_hodge()["toro_7"]
    ric_toro = hf._ricci_forman(toro[0], hf.hm._cerrar(toro[2]), 1)
    check("forman_toro_min_negativo",
          min(valor for _, valor in ric_toro) == -2)

    familias = hf.ley_forman_bochner()["familias"]
    check("forman_familias_ciclos",
          all(familias["ciclos"][str(n)]["min_ric"] == 0
              and familias["ciclos"][str(n)]["beta1"] == 1
              for n in range(3, 9)))
    check("forman_familias_simplices",
          all(familias["simplices"][str(n)]["min_ric"] == n
              and familias["simplices"][str(n)]["beta1"] == 0
              for n in range(3, 9)))

    for nombre, (n, _, facetas) in hf.testigos_hodge().items():
        datos = hf.auditar_reisner_shelling(facetas, n)
        esperado = _HFR_REISNER[nombre]
        campos = datos["reisner"]["campos"]
        shelling = datos["shelling"]
        check("%s_reisner_shelling" % nombre,
              datos["vertices"] == n
              and datos["h"] == esperado["h"]
              and datos["se_cumple"] is True
              and all(campos[etiqueta]["cm"] is esperado[etiqueta]
                      for etiqueta in ("Q", "F_2", "F_3"))
              and shelling["shellable"] is esperado["shellable"]
              and shelling["motivo"] == esperado["motivo"]
              and shelling["restricciones"] == esperado["restricciones"]
              and (shelling["coincide_h"] is True
                   if esperado["shellable"] else True))

    for nombre in sorted(hf.testigos()):
        n, _, facetas = hf.testigos()[nombre]
        datos = hf.auditar_eagon_reiner(facetas, n)
        esperado = _HFR_EAGON[nombre]
        campos = datos["campos"]
        check("%s_eagon_reiner" % nombre,
              datos["vertices"] == n
              and datos["se_cumple"] is True
              and all(
                  (campos[etiqueta]["cm"],
                   campos[etiqueta]["reg_ideal_dual"],
                   campos[etiqueta]["objetivo"],
                   campos[etiqueta]["pdim_dual"]) == esperado[etiqueta]
                  and campos[etiqueta]["lineal"] is esperado[etiqueta][0]
                  and campos[etiqueta]["eagon_reiner"] is True
                  for etiqueta in ("Q", "F_2", "F_3")))

    rp2 = hf.testigos()["rp2"]
    rp2_eagon = hf.auditar_eagon_reiner(rp2[2], rp2[0])
    check("rp2_eagon_ruptura_mod2",
          rp2_eagon["campos"]["Q"]["lineal"] is True
          and rp2_eagon["campos"]["F_3"]["lineal"] is True
          and rp2_eagon["campos"]["F_2"]["lineal"] is False
          and rp2_eagon["campos"]["F_2"]["reg_ideal_dual"] == 4
          and rp2_eagon["campos"]["F_2"]["objetivo"] == 3
          and rp2_eagon["ruptura_dependiente_del_cuerpo"] is True)

    bloque_hfr = hf.construir_hodge_forman_reisner()
    hfr_leyes = bloque_hfr["leyes"]
    check("hfr_leyes_todas", hfr_leyes["todas"])
    for nombre in ("H_UNI_53", "H_UNI_54", "H_UNI_55", "H_UNI_56",
                   "H_UNI_57"):
        check(nombre, hfr_leyes[nombre]["se_cumple"])
    check("hfr_limites_cinco", len(bloque_hfr["limites"]) == 5)
    check("hfr_todas", bloque_hfr["todas"])

    # --- Betti, calor, Ollivier y rigidez (v0.15.0) ----------------------
    from . import betti_calor_ollivier_rigidez as bcr

    for nombre, (n, caras, facetas) in bcr.testigos_hodge().items():
        datos = bcr.auditar_betti(n, facetas)
        check("%s_betti_grados" % nombre,
              datos["vertices"] == n
              and datos["dimension"] == _BCO_DIM[nombre]
              and datos["krull"] == _BCO_DIM[nombre] + 1
              and datos["se_cumple"] is True
              and all(
                  datos["campos"][etiqueta]["pdim"]
                  == _BCO_PDIM[nombre][etiqueta]
                  and datos["campos"][etiqueta]["profundidad"]
                  == n - _BCO_PDIM[nombre][etiqueta]
                  and datos["campos"][etiqueta]["cohen_macaulay"]
                  is _BCO_CM[nombre][etiqueta]
                  and [tuple(fila)
                       for fila in datos["campos"][etiqueta]["tabla"]]
                  == _BCO_BETTI[nombre][etiqueta]
                  and datos["campos"][etiqueta]["total_betti"]
                  == _BCO_TOTAL[nombre][etiqueta]
                  and datos["campos"][etiqueta]["identidad_hilbert_ok"]
                  is True
                  for etiqueta in ("Q", "F_2", "F_3")))

    for nombre, (n, caras, _) in bcr.testigos_hodge().items():
        datos = bcr.auditar_calor(n, caras)
        esperado = _BCO_MOMENTOS[nombre]
        check("%s_calor_momentos" % nombre,
              datos["se_cumple"] is True
              and datos["mckean_singer"] == [Fraction(0)] * 3
              and datos["euler_hodge"] == datos["euler_combinatoria"]
              and [
                  (g["grado"], g["filas"]) for g in datos["grados"]
              ] == [(k, filas) for k, filas, _ in esperado]
              and [
                  [tuple(momento) for momento in g["momentos"]]
                  for g in datos["grados"]
              ] == [[tuple(t) for t in triples] for _, _, triples
                    in esperado]
              and [fstr(g["traza_green"]) for g in datos["grados"]]
              == _BCO_GREEN[nombre]
              and all(g["traza_cerrada_ok"] and g["aditividad_ok"]
                      and g["determinante_ok"] and g["hodge_ok"]
                      for g in datos["grados"]))

    for nombre, (n, caras, _) in bcr.testigos_hodge().items():
        datos = bcr.auditar_ollivier(n, caras)
        vertices, aristas, min0, max0, min12, max12 = _BCO_OLIVIER[nombre]
        check("%s_ollivier" % nombre,
              datos["vertices"] == vertices
              and datos["aristas"] == aristas
              and fstr(datos["alfa_0"]["min"]) == min0
              and fstr(datos["alfa_0"]["max"]) == max0
              and fstr(datos["alfa_1_2"]["min"]) == min12
              and fstr(datos["alfa_1_2"]["max"]) == max12
              and datos["alfa_0"]["lichnerowicz_ok"] is True
              and datos["alfa_1_2"]["lichnerowicz_ok"] is True
              and datos["se_cumple"] is True)

    familias_oll = bcr.ley_ollivier_ricci()["familias"]
    check("ollivier_familias_ciclos",
          all(familias_oll["ciclos"][str(n)]["kappa_min"]
              == ("1/2" if n == 3 else "0/1")
              for n in range(3, 9)))
    check("ollivier_familias_simplices",
          all(familias_oll["simplices"][str(n)]["kappa_min"]
              == fstr(Fraction(n - 2, n - 1))
              for n in range(3, 9)))

    for nombre in sorted(_BCO_RIG):
        n, aristas = bcr._vigas_de_testigo(nombre)
        datos = bcr.auditar_rigidez(n, aristas, bcr.puntos_momento(n))
        vertices, aristas_n, rango, dof, tension = _BCO_RIG[nombre]
        check("%s_rigidez" % nombre,
              datos["vertices"] == vertices
              and datos["aristas"] == aristas_n
              and datos["rango"] == rango
              and datos["dof_flex"] == dof
              and datos["autotension"] == tension
              and datos["se_cumple"] is True)

    for n in range(4, 9):
        aristas = sorted((i, (i + 1) % n) for i in range(n))
        datos = bcr.auditar_rigidez(n, aristas, bcr.puntos_momento(n))
        check("ciclo_%d_rigidez" % n,
              datos["rango"] == n
              and datos["dof_flex"] == 2 * n - 6
              and datos["autotension"] == 0)

    bloque_bcr = bcr.construir_betti_calor_ollivier_rigidez()
    bcr_leyes = bloque_bcr["leyes"]
    check("bcr_leyes_todas", bcr_leyes["todas"])
    for nombre in ("H_UNI_58", "H_UNI_59", "H_UNI_60", "H_UNI_61",
                   "H_UNI_62"):
        check(nombre, bcr_leyes[nombre]["se_cumple"])
    check("bcr_limites_cinco", len(bloque_bcr["limites"]) == 5)
    check("bcr_todas", bloque_bcr["todas"])

    # --- nucleo fraccionario de obstruccion (v0.16.0) -------------------
    from . import nucleo_fraccionario_obstruccion as nfo

    propios = nfo.testigos_propios()
    check("nuc_siete_testigos", len(propios) == 7)
    esperado = {
        "ciclo_3_frustrado": (1, "0"),
        "esfera_2": (1, "0"),
        "hipergrafo_ternario": (1, "0"),
        "c3_join_c3": (2, "1/2"),
        "dos_triangulos": (2, "1/2"),
        "rp2": (2, "1/2"),
        "toro_7": ("7/3", "4/7"),
    }
    for nombre, (n, caras, facetas) in propios.items():
        datos = nfo.analizar(nombre, n, caras, facetas)
        tau, eps = esperado[nombre]
        check("%s: nuc_tau_eps" % nombre,
              datos["tau"] == str(tau) and datos["eps"] == eps)
        check("%s: nuc_certificado" % nombre,
              datos["primal_ok"] and datos["dual_ok"]
              and datos["dualidad_ok"] and datos["producto"] == "1")
        check("%s: nuc_veto" % nombre, datos["veto_ok"])
        check("%s: nuc_eps_formula" % nombre, datos["eps_ok"])

    c3 = nfo.analizar("c3", *propios["ciclo_3_frustrado"])
    check("nuc_c3_veto_total", c3["jugadores_veto"] == [0, 1, 2])
    dos = nfo.analizar("dos", *propios["dos_triangulos"])
    check("nuc_s3_repartido", dos["tau"] == "2" and dos["eps"] == "1/2")

    esqueletos = nfo._esqueletos()
    check("nuc_veintisiete_esqueletos", len(esqueletos) == 27)
    check("nuc_esqueletos_ok", all(e["se_cumple"] for e in esqueletos))
    check("nuc_esqueleto_n4_k0", nfo.analizar(
        "e", 4, nfo._esqueleto(4, 0))["eps"] == "1/2")

    auditoria = nfo.auditoria_exhaustiva(4)
    check("nuc_auditoria_188", auditoria["propios"] == 188)
    check("nuc_auditoria_ok", auditoria["se_cumple"])
    monotona = nfo.auditoria_monotona(4)
    check("nuc_monotona_486", monotona["reparaciones"] == 486)
    check("nuc_monotona_sin_subidas", monotona["sube"] == 0)

    bloque_nuc = nfo.construir_nucleo_fraccionario_obstruccion()
    check("nuc_leyes_todas", bloque_nuc["leyes"]["todas"])
    for nombre in ("H_UNI_63", "H_UNI_64", "H_UNI_65", "H_UNI_66",
                   "H_UNI_67"):
        check(nombre, bloque_nuc["leyes"][nombre]["se_cumple"])
    check("nuc_contraste",
          bloque_nuc["contraste_c3"]["eps_juego_capacidad"] == "1/3"
          and bloque_nuc["contraste_c3"]["eps_juego_canonico"] == "0")
    check("nuc_todas", bloque_nuc["todas"])

    # --- independencia, nervio y evasividad (v0.17.0) -------------------
    from . import independencia_nervio_evasividad as ine

    propios = ine._testigos_propios()
    controles = ine.controles_propios()
    check("ine_siete_testigos", len(propios) == 7)
    check("ine_tres_controles", len(controles) == 3)
    for nombre in sorted(propios):
        datos = ine.analizar(nombre, *propios[nombre])
        check("%s: ine_se_cumple" % nombre, datos["se_cumple"])
        check("%s: ine_polinomio" % nombre,
              datos["polinomio_en_uno"] == datos["caras"]
              and datos["polinomio_en_menos_uno"]
              == 1 - datos["euler"])
        check("%s: ine_nervio" % nombre,
              datos["nervio"]["identidad_ok"]
              and datos["nervio"]["lema_nervio_ok"])
        check("%s: ine_fraccionario" % nombre,
              datos["fraccionario"]["dualidad_ok"]
              and datos["fraccionario"]["sandwich_ok"])
        check("%s: ine_evasividad" % nombre, datos["evasividad"]["se_cumple"])
    rp2 = ine.analizar("rp2", *propios["rp2"])
    check("ine_rp2_sin_euler",
          rp2["euler_reducida"] == 0
          and rp2["evasividad"]["evasiva"] is True
          and rp2["evasividad"]["caras_libres_iniciales"] == 0)
    toro = ine.analizar("toro_7", *propios["toro_7"])
    check("ine_toro_nervio_lema",
          toro["nervio"]["modo"] == "nerve_lemma"
          and toro["nervio"]["caras"] == 27483
          and toro["nervio"]["lema_nervio_ok"])
    for nombre in sorted(controles):
        datos = ine.analizar(nombre, *controles[nombre])
        check("%s: ine_control_no_evasivo" % nombre,
              datos["se_cumple"] is True
              and datos["evasividad"]["evasiva"] is False)

    auditoria = ine.auditoria_exhaustiva(4)
    check("ine_auditoria_188", auditoria["propios"] == 188)
    check("ine_auditoria_ok", auditoria["se_cumple"])

    bloque_ine = ine.construir_independencia_nervio_evasividad()
    check("ine_leyes_todas", bloque_ine["leyes"]["todas"])
    for nombre in ("H_UNI_68", "H_UNI_69", "H_UNI_70", "H_UNI_71",
                   "H_UNI_72"):
        check(nombre, bloque_ine["leyes"][nombre]["se_cumple"])
    check("ine_limites_cinco", len(bloque_ine["limites"]) == 5)
    check("ine_todas", bloque_ine["todas"])

    # --- ortogonal, dual y curvatura (v0.18.0) ---------------------------
    from . import ortogonal_dual_curvatura as odc

    propios_odc = odc.testigos()
    check("odc_siete_testigos", len(propios_odc) == 7)
    for nombre in sorted(propios_odc):
        n, caras, facetas = propios_odc[nombre]
        datos = odc.analizar(nombre, n, caras, facetas)
        check("%s: odc_se_cumple" % nombre, datos["se_cumple"])
        check("%s: odc_ortogonal" % nombre,
              datos["ortogonal"]["se_cumple"]
              and datos["ortogonal"]["cuadrado_cero"])
        check("%s: odc_hochster" % nombre,
              datos["hochster_dual"]["se_cumple"])
        check("%s: odc_forman" % nombre, datos["forman"]["se_cumple"])
        check("%s: odc_sintesis" % nombre, datos["sintesis"]["se_cumple"])
    esfera = odc.analizar("esfera_2", *propios_odc["esfera_2"])
    check("odc_esfera_f_vector", esfera["f_vector"] == [4, 6, 4, 0, 0])
    check("odc_esfera_grados",
          [g["beta"] for g in esfera["ortogonal"]["grados"]] == [1, 0, 1]
          and [g["traza"] for g in esfera["ortogonal"]["grados"]]
          == [12, 24, 12])
    check("odc_esfera_morse",
          esfera["sintesis"]["morse"]["vector"] == [1, 0, 1, 0])
    rp2 = odc.analizar("rp2", *propios_odc["rp2"])
    torsion_rp2 = {k: f for k, f in rp2["sintesis"]["torsion"]["C"]}
    check("odc_rp2_torsion", torsion_rp2.get(1) == [2])
    check("odc_rp2_eagon",
          rp2["sintesis"]["campos"]["Q"]["cm"] is True
          and rp2["sintesis"]["campos"]["F2"]["cm"] is False
          and rp2["sintesis"]["campos"]["F3"]["cm"] is True
          and rp2["sintesis"]["campos"]["Q"]["lineal"] is True
          and rp2["sintesis"]["campos"]["F2"]["lineal"] is False
          and rp2["sintesis"]["campos"]["F3"]["lineal"] is True)
    check("odc_rp2_morse",
          rp2["sintesis"]["morse"]["vector"] == [1, 1, 1, 0, 0, 0]
          and rp2["sintesis"]["morse"]["f2_apretado"])
    toro = odc.analizar("toro_7", *propios_odc["toro_7"])
    check("odc_toro_morse",
          toro["sintesis"]["morse"]["vector"] == [1, 2, 1, 0, 0, 0, 0])
    grafos_odc = odc.grafos_control()
    check("odc_trece_grafos", len(grafos_odc) == 13)
    defectos = {}
    for nombre in sorted(grafos_odc):
        n, caras, facetas = grafos_odc[nombre]
        datos = odc.analizar_grafo(nombre, n, caras, facetas)
        defectos[nombre] = datos["defecto"]
        check("%s: odc_grafo" % nombre, datos["se_cumple"])
    check("odc_defectos",
          defectos["camino_4"] == "1/3"
          and defectos["camino_6"] == "4/15"
          and defectos["estrella_5"] == "9/5"
          and all(defectos["ciclo_%d" % d] == "0" for d in range(3, 8)))
    auditoria_odc = odc.auditoria_exhaustiva(4)
    check("odc_auditoria_188", auditoria_odc["propios"] == 188)
    check("odc_auditoria_ok", auditoria_odc["se_cumple"])

    bloque_odc = odc.construir_ortogonal_dual_curvatura()
    check("odc_leyes_todas", bloque_odc["leyes"]["H_UNI_78"]["se_cumple"])
    for nombre in ("H_UNI_73", "H_UNI_74", "H_UNI_75", "H_UNI_76",
                   "H_UNI_77", "H_UNI_78"):
        check(nombre, bloque_odc["leyes"][nombre]["se_cumple"])
    check("odc_limites_seis", len(bloque_odc["limites"]) == 6)
    check("odc_todas", bloque_odc["todas"])

    # --- Moore-Penrose, polinomio-K y Morse (v0.19.0) --------------------
    from . import moore_penrose_k_polinomio as mpk

    propios_mpk = mpk.testigos()
    check("mpk_diez_testigos", len(propios_mpk) == 10)
    for nombre in sorted(propios_mpk):
        n, caras, facetas = propios_mpk[nombre]
        datos = mpk.analizar(nombre, n, caras, facetas)
        check("%s: mpk_se_cumple" % nombre, datos["se_cumple"])
        check("%s: mpk_moore_penrose" % nombre,
              datos["moore_penrose"]["se_cumple"])
        check("%s: mpk_k_polinomio" % nombre,
              datos["k_polinomio"]["se_cumple"])
        check("%s: mpk_morse" % nombre,
              datos["morse_reducido"]["se_cumple"])
        check("%s: mpk_sintesis" % nombre,
              datos["sintesis"]["se_cumple"])
    rp2_mpk = mpk.analizar("rp2", *propios_mpk["rp2"])
    grados_rp2 = {g["grado"]: g for g in rp2_mpk["moore_penrose"]["grados"]}
    check("mpk_rp2_armonico",
          grados_rp2[1]["traza_harm"] == "0"
          and grados_rp2[1]["beta"] == 0
          and grados_rp2[1]["mp_ok"]
          and grados_rp2[1]["pitagoras_ok"]
          and grados_rp2[1]["proyeccion_ok"])
    check("mpk_rp2_k",
          rp2_mpk["k_polinomio"]["campos"]["Q"]["K"]
          == rp2_mpk["k_polinomio"]["campos"]["F2"]["K"]
          == rp2_mpk["k_polinomio"]["campos"]["F3"]["K"])
    check("mpk_rp2_morse",
          rp2_mpk["morse_reducido"]["vector_critico"]
          == [1, 1, 1, 0, 0, 0]
          and rp2_mpk["morse_reducido"]["torsion_Morse"][2] == [2])
    toro_mpk = mpk.analizar("toro_7", *propios_mpk["toro_7"])
    check("mpk_toro_armonico",
          {g["grado"]: g["traza_harm"]
           for g in toro_mpk["moore_penrose"]["grados"]}.get(1) == "2")
    check("mpk_toro_morse",
          toro_mpk["morse_reducido"]["vector_critico"]
          == [1, 2, 1, 0, 0, 0, 0])
    auditoria_mpk = mpk.auditoria_exhaustiva(4)
    check("mpk_auditoria_188", auditoria_mpk["propios"] == 188)
    check("mpk_auditoria_ok", auditoria_mpk["se_cumple"])

    bloque_mpk = mpk.construir_moore_penrose_k_polinomio()
    for nombre in ("H_UNI_79", "H_UNI_80", "H_UNI_81", "H_UNI_82",
                   "H_UNI_83"):
        check(nombre, bloque_mpk["leyes"][nombre]["se_cumple"])
    check("mpk_limites_seis", len(bloque_mpk["limites"]) == 6)
    check("mpk_todas", bloque_mpk["todas"])

    # --- rigidez, Laman y geometria platonica (v0.21.0) ----------------
    from . import rigidez_grados_libertad_platonica as rgp

    tabla_rgp = rgp.tabla_rigidez()
    check("rgp_siete_testigos", len(tabla_rgp) == 7)
    check("rgp_icosaedro_isostatico",
          tabla_rgp["icosaedro"]["isostatico_3d"] is True
          and tabla_rgp["icosaedro"]["rango_3d"] == 30)
    check("rgp_dodecaedro_flexible",
          tabla_rgp["dodecaedro"]["libertad_3d"] == 24
          and tabla_rgp["dodecaedro"]["isostatico_3d"] is False)
    check("rgp_cubo_flexible",
          tabla_rgp["cubo"]["libertad_3d"] == 6)
    check("rgp_16celda_redundante",
          tabla_rgp["16celda"]["redundantes_3d"] == 6)
    barrido_rgp = rgp.rigidez_dos_dimensiones(5)
    check("rgp_laman_108",
          barrido_rgp["laman"] == 108
          and barrido_rgp["no_laman"] == 20)
    check("rgp_libertad_minima", barrido_rgp["libertad_minima"] == 0)
    especiales = {t["nombre"]: t for t in barrido_rgp["testigos_2d"]}
    check("rgp_k33_conica",
          especiales["K33"]["rango"] == 9
          and especiales["K33_conica"]["rango"] == 8)
    check("rgp_prisma_desargues",
          especiales["prisma"]["rango"] == 9
          and especiales["prisma_desargues"]["rango"] == 8)
    refuerzos_rgp = rgp.refuerzos_3d()
    check("rgp_cubo_refuerzo",
          refuerzos_rgp["cubo"]["aristas"] == 18
          and refuerzos_rgp["cubo"]["isostatico"])
    check("rgp_dodecaedro_refuerzo",
          refuerzos_rgp["dodecaedro"]["aristas"] == 54
          and refuerzos_rgp["dodecaedro"]["isostatico"])
    geometria_rgp = rgp.geometria_platonica()
    check("rgp_phi_identidades",
          geometria_rgp["identidades"]["norma_phi"] == "-1"
          and geometria_rgp["identidades"]["traza_phi"] == "1")
    check("rgp_doce_pentagonos",
          geometria_rgp["dodecaedro"]["pentagonos_regulares"] == 12)
    check("rgp_dualidad", geometria_rgp["dualidad"]["ok"])
    triangulaciones_rgp = rgp.triangulaciones()
    check("rgp_maxwell_euler",
          all(t["maxwell"] == 3 * (t["h"][1] + 1)
              and t["suma_h"] == t["f"][2]
              for t in triangulaciones_rgp.values()))
    bloque_rgp = rgp.construir_rigidez_grados_libertad_platonica()
    for nombre in ("H_UNI_89", "H_UNI_90", "H_UNI_91", "H_UNI_92",
                   "H_UNI_93"):
        check(nombre, bloque_rgp["leyes"][nombre]["se_cumple"])
    check("rgp_todas", bloque_rgp["todas"])

    # --- Laplaciano, Cauchy-Dehn y dualidad polar (v0.22.0) ------------
    from . import laplaciano_rigidez_cauchy_dualidad as lrc

    lap_lrc = lrc.analisis_laplaciano()
    check("lrc_siete_casos", len(lap_lrc) == 7)
    check("lrc_cubo_flexible",
          lap_lrc["cubo"]["nucleo"] == 12
          and lap_lrc["cubo"]["grados_internos"] == 6
          and lap_lrc["cubo"]["modos_cuenta"] == 6)
    check("lrc_dodecaedro_flexible",
          lap_lrc["dodecaedro"]["nucleo"] == 30
          and lap_lrc["dodecaedro"]["grados_internos"] == 24)
    check("lrc_refuerzos_rigidos",
          lap_lrc["cubo_refuerzo"]["nucleo"] == 6
          and lap_lrc["dodecaedro_refuerzo"]["nucleo"] == 6)
    check("lrc_kernel_rigidez",
          all(d["rango_laplaciano"] == d["rango_rigidez"]
              and d["trivial"] == 6 and d["trivial_anula"]
              for d in lap_lrc.values()))
    check("lrc_modos_dimension",
          all(len(lap_lrc[nombre]["modos_internos"]) == cuenta
              and all(len(m) == 3 * lap_lrc[nombre]["vertices"]
                      and any(x != "0" for x in m)
                      for m in lap_lrc[nombre]["modos_internos"])
              for nombre, cuenta in (("cubo", 6), ("dodecaedro", 24))))
    cauchy_lrc = lrc.cauchy_dehn()
    check("lrc_cauchy_cinco",
          len(cauchy_lrc) == 5
          and all(d["caida"] == 1 and d["grados_internos"] == 1
                  and d["rango_sin_arista"] == d["rango"] - 1
                  for d in cauchy_lrc.values()))
    check("lrc_cauchy_mecanismo",
          all(d["mecanismo"] and any(x != "0" for x in d["mecanismo"])
              for d in cauchy_lrc.values()))
    k33_lrc = lrc.contraste_k33()
    check("lrc_k33_generico",
          k33_lrc["generico"]["rango_2d"] == 9
          and k33_lrc["generico"]["grados_internos_3d"] == 3)
    check("lrc_k33_conica",
          k33_lrc["conica"]["rango_2d"] == 8
          and k33_lrc["conica"]["rango_3d"] == 8
          and k33_lrc["conica"]["grados_internos_3d"] == 4)
    check("lrc_k33_planos",
          k33_lrc["planos_paralelos"]["rango_3d"] == 9
          and k33_lrc["planos_paralelos"]["grados_internos_3d"] == 3)
    gram_lrc = lrc.gram_platonico()
    check("lrc_gram_rango",
          all(d["rango_gram"] == 3 and d["radio_constante"]
              for d in gram_lrc.values()))
    check("lrc_gram_cosenos",
          gram_lrc["icosaedro"]["cosenos"] ==
          ["-1", "-1/5*r5", "1", "1/5*r5"]
          and gram_lrc["dodecaedro"]["radio2"] == "3")
    dual_lrc = lrc.dualidad_polar()
    check("lrc_dualidad_recuentos",
          (dual_lrc["cubo"]["vertices_dual"],
           dual_lrc["cubo"]["aristas_dual"],
           dual_lrc["cubo"]["caras_dual"]) == (6, 12, 8)
          and (dual_lrc["icosaedro"]["vertices_dual"],
               dual_lrc["icosaedro"]["aristas_dual"],
               dual_lrc["icosaedro"]["caras_dual"]) == (20, 30, 12))
    bloque_lrc = lrc.construir_laplaciano_rigidez_cauchy_dualidad()
    for nombre in ("H_UNI_94", "H_UNI_95", "H_UNI_96", "H_UNI_97"):
        check(nombre, bloque_lrc["leyes"][nombre]["se_cumple"])
    check("lrc_limites_diez", len(bloque_lrc["limites"]) == 10)
    check("lrc_todas", bloque_lrc["todas"])

    # --- Maxwell-Calladine y prestress (v0.23.0) ------------------------
    from . import maxwell_calladine_prestress as mcp

    mcp_casos = mcp.casos_nuevos()
    check("mcp_cinco_casos", len(mcp_casos) == 5)
    bloque_mcp = mcp.construir_maxwell_calladine_prestress(lap_lrc)
    mcp_maxwell = bloque_mcp["maxwell"]
    mcp_dimensiones = {"k33_2d": 2}
    check("mcp_diecisiete_casos", len(mcp_maxwell) == 17)
    check("mcp_identidad_maxwell", all(
        d["grados_internos"] - d["autotensiones"]
        == (mcp_dimensiones.get(nombre, 3) * d["vertices"]
            - mcp_dimensiones.get(nombre, 3)
            * (mcp_dimensiones.get(nombre, 3) + 1) // 2
            - d["aristas"])
        for nombre, d in mcp_maxwell.items()))
    check("mcp_testigos_maxwell",
          mcp_maxwell.get("cubo", {}).get("grados_internos") == 6
          and mcp_maxwell.get("dodecaedro", {}).get("grados_internos") == 24
          and mcp_maxwell.get("k33_conica", {}).get("grados_internos") == 4
          and mcp_maxwell.get("k33_conica", {}).get("autotensiones") == 1
          and mcp_maxwell.get("k5", {}).get("autotensiones") == 1
          and mcp_maxwell.get("k6", {}).get("autotensiones") == 3)
    check("mcp_suprimidos", len(mcp.casos_suprimidos()) == 5
          and all(mcp_maxwell.get(nombre, {}).get("grados_internos") == 1
                  and mcp_maxwell.get(nombre, {}).get("autotensiones") == 0
                  and mcp_maxwell.get(nombre, {}).get("aristas")
                  == 3 * mcp_maxwell.get(nombre, {}).get("vertices", 0)
                  - 7
                  for nombre in mcp.casos_suprimidos()))
    mcp_tensiones = bloque_mcp["tensiones"]
    check("mcp_tensiones_tres", set(mcp_tensiones)
          == {"k33_conica", "k5", "k6"})
    check("mcp_tensiones_anula", all(
        base["simetrica"] and base["anula_unos"] and base["anula_puntos"]
        and base["equilibrio"] and base["omega_no_nula"] and base["cota_ok"]
        and base["incidencia_ok"] and base["menores_total"] > 0
        and base["psd_menores"] == (base["menores_negativos"] == 0)
        for dato in mcp_tensiones.values() for base in dato["base"]))
    check("mcp_cota_afin",
          mcp_tensiones.get("k33_conica", {}).get("cota_rango") == 3
          and mcp_tensiones.get("k33_conica", {}).get("rangos") == [3]
          and mcp_tensiones.get("k5", {}).get("cota_rango") == 1
          and mcp_tensiones.get("k5", {}).get("rangos") == [1]
          and mcp_tensiones.get("k6", {}).get("cota_rango") == 2
          and mcp_tensiones.get("k6", {}).get("rangos") == [1, 2, 1])
    mcp_gale = bloque_mcp["gale"]
    check("mcp_gale",
          mcp_gale.get("gale_ok") is True
          and mcp_gale.get("coincide_gramo") is True
          and mcp_gale.get("semidefinida") is True
          and mcp_gale.get("rango") == 1
          and mcp_gale.get("inercia") == [1, 0, 4]
          and mcp_gale.get("menores_total") == 31
          and mcp_gale.get("menores_negativos") == 0
          and mcp_gale.get("gale") == ["2", "-1", "-1", "-1", "1"])
    mcp_k6 = bloque_mcp["prestress"]["k6"]
    check("mcp_prestress_k6",
          mcp_k6["omega_cuadrado_12_omega"] is True
          and mcp_k6["traza"] == "24" and mcp_k6["rango"] == 2
          and mcp_k6["inercia"] == [2, 0, 4]
          and mcp_k6["menores_total"] == 63
          and mcp_k6["menores_negativos"] == 0
          and mcp_k6["psd_menores"] is True
          and mcp_k6["semidefinida"] is True)
    mcp_conica = bloque_mcp["prestress"]["conica"]
    check("mcp_conica_indefinida",
          mcp_conica["autotensiones"] == 1
          and mcp_conica["inercias"] == [[2, 1, 3]]
          and mcp_conica["indefinida"] is True
          and mcp_conica["menores_negativos"] == [35]
          and mcp_conica["psd_menores"] == [False])
    check("mcp_contraste_h95",
          bloque_mcp["prestress"]["contraste_h95"] == {
              "planos_paralelos": {"rango": 9, "grados_internos": 3,
                                   "autotensiones": 0},
              "conica": {"rango": 8, "grados_internos": 4,
                         "autotensiones": 1},
              "ok": True})
    for nombre in ("H_UNI_98", "H_UNI_99", "H_UNI_100", "H_UNI_101",
                   "H_UNI_102"):
        check(nombre, bloque_mcp["leyes"][nombre]["se_cumple"])
    check("mcp_limites_siete", len(bloque_mcp["limites"]) == 7)
    check("mcp_todas", bloque_mcp["todas"])

    # --- Rigidez 4D y teorema sin-PSD (v0.24.0) ------------------------
    from . import rigidez_4d_simetria_no_psd as r4d

    r4d_geometria = r4d.realizaciones_4d()
    check("r4d_tres_politopos",
          len(r4d_geometria) == 3
          and len(r4d_geometria["teseracto"]["puntos"]) == 16
          and len(r4d_geometria["teseracto"]["aristas"]) == 32
          and len(r4d_geometria["dieciseis_celdas"]["puntos"]) == 8
          and len(r4d_geometria["dieciseis_celdas"]["aristas"]) == 24
          and len(r4d_geometria["veinticuatro_celdas"]["puntos"]) == 24
          and len(r4d_geometria["veinticuatro_celdas"]["aristas"]) == 96)
    bloque_r4d = r4d.construir_rigidez_4d_simetria_no_psd()
    r4d_maxwell = bloque_r4d["maxwell"]
    check("r4d_maxwell",
          r4d_maxwell["dieciseis_celdas"]["rango"] == 22
          and r4d_maxwell["dieciseis_celdas"]["autotensiones"] == 2
          and r4d_maxwell["teseracto"]["grados_internos"] == 22
          and r4d_maxwell["teseracto"]["autotensiones"] == 0
          and r4d_maxwell["veinticuatro_celdas"]["rango"] == 86
          and r4d_maxwell["veinticuatro_celdas"]["autotensiones"] == 10
          and all(d["grados_internos"] - d["autotensiones"]
                  == 4 * d["vertices"] - 10 - d["aristas"]
                  for d in r4d_maxwell.values()))
    r4d_tensiones = bloque_r4d["tensiones"]
    check("r4d_tensiones",
          r4d_tensiones["dieciseis_celdas"]["cota_rango"] == 3
          and r4d_tensiones["dieciseis_celdas"]["rangos"] == [2, 2]
          and r4d_tensiones["teseracto"]["cota_rango"] == 11
          and r4d_tensiones["teseracto"]["rangos"] == []
          and r4d_tensiones["veinticuatro_celdas"]["cota_rango"] == 19
          and r4d_tensiones["veinticuatro_celdas"]["rangos"]
          == [10, 10, 10, 8, 10, 14, 10, 10, 10, 16]
          and all(d["anula_uno"] and d["anula_puntos"]
                  and d["cota_respetada"] and d["simetria"]
                  for d in r4d_tensiones.values()))
    r4d_simetria = bloque_r4d["simetria"]
    check("r4d_simetria",
          r4d_simetria["dieciseis_celdas"]["frecuencias"]
          == {"-1": 128, "0": 192, "2": 64}
          and r4d_simetria["dieciseis_celdas"]["auto"] == 1
          and r4d_simetria["dieciseis_celdas"]["trivial"] == 0
          and r4d_simetria["veinticuatro_celdas"]["trivial"] == 0
          and r4d_simetria["veinticuatro_celdas"]["lambda2"] == 1
          and r4d_simetria["veinticuatro_celdas"]["std_det"] == 1
          and r4d_simetria["dieciseis_celdas"]["caracteres_coinciden"] is False
          and r4d_simetria["veinticuatro_celdas"]["caracteres_coinciden"] is True
          and all(d["descomposicion_ok"] and d["preserva_aristas"]
                  and d["ortogonal"] and d["promedio_nulo"]
                  for d in r4d_simetria.values()))
    check("r4d_no_psd",
          bloque_r4d["no_psd"]["sin_psd"] is True
          and bloque_r4d["no_psd"]["se_cumple"] is True
          and set(bloque_r4d["no_psd"]["detalle"])
          == {"dieciseis_celdas", "veinticuatro_celdas"}
          and all(c["multiplicidad_trivial"] == 0
                  and all(i[1] > 0 for i in c["inercias"])
                  for c in bloque_r4d["no_psd"]["detalle"].values()))
    for nombre in ("H_UNI_103", "H_UNI_104", "H_UNI_105", "H_UNI_106",
                   "H_UNI_107"):
        check(nombre, bloque_r4d["leyes"][nombre]["se_cumple"])
    check("r4d_limites",
          bloque_r4d["limites"]["vertices_max"] == 24
          and bloque_r4d["limites"]["aristas_max"] == 96
          and bloque_r4d["limites"]["autotensiones"] == 12)
    check("r4d_todas", bloque_r4d["todas"])

    # --- Atlas estructural del prestress (v0.24.0) ---------------------
    from . import atlas_prestress_estructural as ape

    bloque_ape = ape.construir_atlas_prestress_estructural()
    check("ape_claves",
          set(bloque_ape) == {"codim2", "bisagra", "k6_espectral", "conica",
                              "escalera", "mecanismos", "leyes", "todas",
                              "limites"})
    check("ape_codim2",
          set(bloque_ape["codim2"]) == {"d2", "d3", "d4"}
          and all(d["omega_igual_ggt"] and d["cuadrado_identidad"]
                  and d["proyector_idempotente"] and d["rango"] == 1
                  and d["semidefinida"] and d["autotensiones"] == 1
                  for d in bloque_ape["codim2"].values())
          and bloque_ape["codim2"]["d2"]["norma_cuadrado"] == "4"
          and bloque_ape["codim2"]["d3"]["norma_cuadrado"] == "8"
          and bloque_ape["codim2"]["d4"]["norma_cuadrado"] == "14")
    check("ape_bisagra",
          bloque_ape["bisagra"]["arista_opuesta"] == "2,3"
          and bloque_ape["bisagra"]["grados_internos_base"] == 1
          and bloque_ape["bisagra"]["pares"]["2,3"]["grados_internos"] == 0
          and all(d["grados_internos"] == 1
                  for clave, d in bloque_ape["bisagra"]["pares"].items()
                  if clave != "2,3"))
    check("ape_k6",
          bloque_ape["k6_espectral"]["descomposicion"] is True
          and bloque_ape["k6_espectral"]["cuadrado_12"] is True
          and bloque_ape["k6_espectral"]["traza"] == "24"
          and bloque_ape["k6_espectral"]["rango"] == 2
          and bloque_ape["k6_espectral"]["inercia"] == [2, 0, 4]
          and bloque_ape["k6_espectral"]["anula_afin"] is True
          and bloque_ape["k6_espectral"]["rango_afin"] == 4
          and bloque_ape["k6_espectral"]["proyector_doceavos"] is True)
    check("ape_conica",
          bloque_ape["conica"]["saturacion"]["rango"] == 3
          and bloque_ape["conica"]["saturacion"]["satura_cota"] is True
          and bloque_ape["conica"]["saturacion"]["inercia"] == [2, 1, 3]
          and bloque_ape["conica"]["saturacion"]["menores_negativos"] == 35
          and bloque_ape["conica"]["reetiquetado"]["factor"] == "-2/3"
          and bloque_ape["conica"]["biparticiones"]["total"] == 10
          and bloque_ape["conica"]["biparticiones"]["etiquetas_psd"]
          == ["ABABAB"])
    check("ape_escalera",
          bloque_ape["escalera"]["grados_internos"] == [3, 4, 7]
          and bloque_ape["escalera"]["autotensiones"] == [0, 1, 4]
          and bloque_ape["escalera"]["invariante_dof_menos_s"] is True)
    check("ape_mecanismos",
          len(bloque_ape["mecanismos"]) == 5
          and all(d["dimension_interna"] == 1 and d["global"]
                  for d in bloque_ape["mecanismos"].values())
          and bloque_ape["mecanismos"]["dodecaedro_refuerzo_sin_arista"]
          ["vertices_moviles"] == 19)
    for nombre in ("H_UNI_108", "H_UNI_109", "H_UNI_110", "H_UNI_111",
                   "H_UNI_112", "H_UNI_113"):
        check(nombre, bloque_ape["leyes"][nombre]["se_cumple"])
    check("ape_limites",
          bloque_ape["limites"]["leyes"] == 6
          and bloque_ape["limites"]["dimensiones_codim2"] == 3
          and bloque_ape["limites"]["biparticiones"] == 10
          and bloque_ape["limites"]["casos_suprimidos"] == 5)
    check("ape_todas", bloque_ape["todas"])

    # --- Estratos afin/escalar/gauge (v0.25.0) -------------------------
    from . import estratos_gauge_afin as ega

    bloque_est = ega.construir_estratos_gauge_afin()
    check("est_claves",
          set(bloque_est) == {"afin", "soporte", "escalar", "gauge",
                              "rango_uno", "h5", "leyes", "todas",
                              "limites"})
    check("est_afin",
          all(d["identidad_rigidez"] and d["base_identica"]
              and d["omega_identicas"] and d["determinante"] == 3
              and d["rango"] == d["rango_imagen"]
              and d["autotensiones"] == d["autotensiones_imagen"]
              for d in bloque_est["afin"].values())
          and {k: d["rango"] for k, d in bloque_est["afin"].items()}
          == {"k5": 9, "k6": 12, "conica": 8,
              "dieciseis_celdas": 22, "veinticuatro_celdas": 86})
    check("est_soporte",
          bloque_est["soporte"]["base"]["moviles"] == list(range(19))
          and bloque_est["soporte"]["base"]["fijos"] == [19]
          and bloque_est["soporte"]["diag_2_1_1"]["moviles"]
          == list(range(20))
          and all(d["rango"] == 53 for d in bloque_est["soporte"].values()
                  if isinstance(d, dict)))
    check("est_escalar",
          bloque_est["escalar"]["casos"]["k5"]["tau"] == ["4"]
          and bloque_est["escalar"]["casos"]["k5"]["inercias"]
          == [[1, 0, 4]]
          and bloque_est["escalar"]["casos"]["k5"]["todas_psd"] is True
          and bloque_est["escalar"]["casos"]["dieciseis_celdas"]["tau_nulo"]
          is True
          and bloque_est["escalar"]["casos"]["veinticuatro_celdas"]
          ["todas_indefinidas"] is True
          and bloque_est["escalar"]["k6_uniforme"]["inercia"] == [2, 0, 4])
    check("est_gauge",
          bloque_est["gauge"]["censo"]["automorfismos"] == 36
          and bloque_est["gauge"]["censo"]["menores"]
          == {"17": 16, "35": 20}
          and bloque_est["gauge"]["censo"]["inercias"]
          == {"1,2,3": 16, "2,1,3": 20}
          and bloque_est["gauge"]["proyector"]["k5"]["cumple"] is True
          and bloque_est["gauge"]["proyector"]["conica"]["cumple"] is False
          and all(d["rango_invariante"] and d["inercia_esperada"]
                  for d in bloque_est["gauge"]["escala"].values()))
    check("est_rango_uno",
          bloque_est["rango_uno"]["k6"]["aisladas"] == 3
          and bloque_est["rango_uno"]["k6"]["soportes"]
          == [[0, 1, 2, 3], [0, 1, 4, 5], [2, 3, 4, 5]]
          and bloque_est["rango_uno"]["k6"]["infinitas"] is True
          and len(bloque_est["rango_uno"]["k6"]["familias"]) == 1
          and bloque_est["rango_uno"]["k6"]["familias"][0]["dependencias"] == 2
          and bloque_est["rango_uno"]["k6"]["generan_S"] is True
          and bloque_est["rango_uno"]["k6"]["tuplas_con_cero"]
          == {"5": 6, "6": 1})
    check("est_h5",
          bloque_est["h5"]["mismo_atlas"] is True
          and bloque_est["h5"]["ninguna_afin"] is True
          and len(bloque_est["h5"]["variantes"]) == 3
          and all(not d["afin_equivalente"] and d["rango"] == 11
                  for d in bloque_est["h5"]["variantes"].values()))
    for nombre in ("H_UNI_114", "H_UNI_115", "H_UNI_116", "H_UNI_117",
                   "H_UNI_118", "H_UNI_119"):
        check(nombre, bloque_est["leyes"][nombre]["se_cumple"])
    check("est_limites",
          bloque_est["limites"] == {"casos_afines": 5, "casos_escalar": 5,
                                    "automorfismos": 36,
                                    "direcciones_aisladas": 3,
                                    "familias_rango_uno": 1,
                                    "variantes_h5": 3, "leyes": 6})
    check("est_todas", bloque_est["todas"])

    # --- Gale-Veronese (v0.26.0) ---------------------------------------
    from . import gale_veronese as gv

    bloque_gv = gv.construir_gale_veronese()
    check("gv_claves",
          set(bloque_gv) == {"fusion", "veronese", "puente", "invariancia",
                             "rango_uno", "leyes", "todas", "limites"})
    check("gv_fusion",
          all(d["fusion"] and d["rango_fusionado"] == d["k"]
              and d["relacion_unica"] and d["pares_no_arista"]
              for d in bloque_gv["fusion"].values()))
    check("gv_veronese",
          bloque_gv["veronese"]["beta_2"]["s_veronese"] == 0
          and bloque_gv["veronese"]["beta_2"]["excepcion_d2"] is True
          and all(bloque_gv["veronese"]["beta_%d" % d]["s_veronese"]
                  == d * (d - 3) // 2 for d in range(3, 9)))
    check("gv_puente",
          {k: d["s_rigidez"] for k, d in bloque_gv["puente"].items()}
          == {"beta_3": 0, "beta_4": 2, "beta_5": 5, "beta_6": 9,
              "dieciseis_celdas": 2, "veinticuatro_celdas": 10}
          and bloque_gv["puente"]["veinticuatro_celdas"]["rango_rigidez"] == 86
          and all(d["dof"] == 0 for d in bloque_gv["puente"].values()))
    check("gv_invariancia",
          all(d["invariante"] and d["cambio_no_trivial"]
              for d in bloque_gv["invariancia"].values())
          and bloque_gv["invariancia"]["veinticuatro_celdas"]["rango_phi"]
          == 180)
    check("gv_rango_uno",
          bloque_gv["rango_uno"]["beta_4"]["clique_maximo"] == 4
          and bloque_gv["rango_uno"]["beta_8"]["clique_maximo"] == 8
          and bloque_gv["rango_uno"]["veinticuatro_celdas"]["clique_maximo"]
          == 3
          and all(d["direcciones_rango_uno"] == 0
                  for d in bloque_gv["rango_uno"].values()))
    for nombre in ("H_UNI_120", "H_UNI_121", "H_UNI_122", "H_UNI_123",
                   "H_UNI_124"):
        check(nombre, bloque_gv["leyes"][nombre]["se_cumple"])
    check("gv_limites",
          bloque_gv["limites"] == {
              "casos_fusion": 7, "casos_veronese": 7, "casos_puente": 6,
              "casos_invariancia": 5, "casos_rango_uno": 7,
              "s_dieciseis_celdas": 2, "s_veinticuatro_celdas": 10,
              "clique_veinticuatro_celdas": 3, "leyes": 5})
    check("gv_todas", bloque_gv["todas"])

    # --- 600-celdas, cota universal y cables (v0.28.0) ------------------
    from . import sesenta_celdas_y_cables as scc

    bloque_scc = scc.construir_sesenta_celdas_y_cables()
    check("scc_claves",
          set(bloque_scc) == {"cota_universal", "sesenta_celdas", "cables",
                              "leyes", "todas", "limites"})
    cota_scc = bloque_scc["cota_universal"]
    check("scc_cota_universal",
          cota_scc["formula"] == "rank R <= d n - C(d+1, 2)"
          and len(cota_scc["casos"]) == 10
          and cota_scc["igualdades"] == [
              "celda24_r4", "k4_r2", "k5_r2", "k6_r3", "octaedro_r3",
              "ortoplex_r4", "sesenta_celdas"]
          and cota_scc["degenerados"] == ["colineal_r3", "coplanar_r3"]
          and cota_scc["contraejemplos"] == []
          and all(c["se_cumple"] and c["en_nucleo"]
                  and c["rankR"] <= c["cota"]
                  and (c["degenerada"] or c["rankR"] <= c["cota_maxwell"])
                  for c in cota_scc["casos"].values())
          and cota_scc["casos"]["sesenta_celdas"]["rankR"] == 470
          and cota_scc["casos"]["sesenta_celdas"]["cota_maxwell"] == 470
          and cota_scc["casos"]["cubo_r4"]["holgura_maxwell"] == 22
          and cota_scc["casos"]["coplanar_r3"]["rankR"] == 7
          and cota_scc["casos"]["colineal_r3"]["rango_movimientos"] == 5
          and cota_scc["casos"]["colineal_r3"]["transversal"] is False)
    seis_scc = bloque_scc["sesenta_celdas"]
    check("scc_sesenta_celdas",
          seis_scc["vertices"] == 120 and seis_scc["aristas"] == 720
          and seis_scc["grado"] == [12]
          and seis_scc["pares_antipodales"] == 60
          and seis_scc["sin_puntos_fijos"] is True
          and seis_scc["involucion"] is True
          and seis_scc["aristas_antipodales"] is True
          and seis_scc["rango_homogeneo"] == 5
          and seis_scc["dim_afin"] == 4
          and seis_scc["dim_W"] == 115
          and seis_scc["dim_W_antipodal"] == 55
          and seis_scc["movimientos"] == 10
          and seis_scc["movimientos_independientes"] == 10
          and seis_scc["movimientos_en_nucleo"] is True
          and seis_scc["cota_maxwell"] == 470
          and seis_scc["rango_modular_maximo"] == 470
          and seis_scc["rango_exacto"] == 470
          and seis_scc["s"] == 250
          and sorted(seis_scc["rangos_modulares"]) == [
              "11", "19", "29", "31", "41", "59", "61"]
          and all(r == 470 for r in seis_scc["rangos_modulares"].values()))
    cables_scc = bloque_scc["cables"]
    check("scc_cables",
          cables_scc["cota_simplejo"] == "d + 1"
          and len(cables_scc["certificados"]) == 11
          and all(c["se_cumple"] and c["unico_maximo"]
                  and c["rty_no_negativo"] and c["rty_no_nulo"]
                  for c in cables_scc["certificados"].values())
          and cables_scc["certificados"]["sesenta_celdas"]["s"] == 250
          and len(cables_scc["simplejos"]) == 3
          and all(c["se_cumple"] and c["gram_negativa"] and c["diagonal"]
                  and c["suma_nula"] and c["rango"] == c["d"]
                  and c["n"] == c["d"] + 1
                  for c in cables_scc["simplejos"].values()))
    for nombre in ("H_UNI_135", "H_UNI_136", "H_UNI_137"):
        ley = bloque_scc["leyes"][nombre]
        check(nombre, ley["se_cumple"] and ley["sin_float"]
              and ley["sin_rutas_absolutas"])
    check("scc_limites",
          bloque_scc["limites"] == {
              "casos_cota": 10, "igualdades_cota": 7, "degenerados_cota": 2,
              "contraejemplos_cota": 0, "vertices_600": 120,
              "aristas_600": 720, "rango_600": 470, "s_600": 250,
              "dim_W_600": 115, "dim_W_antipodal_600": 55, "primos_600": 7,
              "casos_cables": 11, "simplejos": 3, "leyes": 3})
    check("scc_todas", bloque_scc["todas"])

    # --- Puente matroidal y doble banana (v0.29.0) ---------------------
    from . import puente_matroidal as pm

    bloque_pm = pm.construir_puente_matroidal()
    check("pm_claves",
          set(bloque_pm) == {"complejos_canonicos", "dualidad_matroidal",
                             "rp2_no_matroidal", "doble_banana", "leyes",
                             "todas", "limites"})
    can_pm = bloque_pm["complejos_canonicos"]
    check("pm_canonicos",
          can_pm["identificacion"] == "Ind(U_{n-1,n}) = d Delta^{n-1}"
          and all(c["es_esfera"] and c["es_matroid"]
                  and c["h_vector"] == [1] * (int(n))
                  and c["dimension"] == int(n) - 2
                  and all(campos["cohen_macaulay"]
                          for campos in c["campos"].values())
                  for n, c in can_pm["casos"].items())
          and can_pm["corpus"]["ciclo_3_frustrado"][
              "igual_a_uniforme"] is True
          and can_pm["corpus"]["hipergrafo_ternario"][
              "igual_a_uniforme"] is True)
    dual_pm = bloque_pm["dualidad_matroidal"]
    check("pm_dualidad",
          all(d["todos"] for d in dual_pm["dualidad"].values())
          and dual_pm["refutacion"]["coinciden"] is False
          and dual_pm["refutacion"]["testigo_en_Ind_M_dual"] is True
          and all(t["dual_invertido"] for t in dual_pm["tutte"].values()
                  if "dual_invertido" in t)
          and dual_pm["tutte"]["U_{2,3} + U_{1,3}"]["multiplicativo"]
          and dual_pm["tutte"]["U_{2,3} + U_{2,3}"]["multiplicativo"])
    rp2_pm = bloque_pm["rp2_no_matroidal"]
    check("pm_rp2",
          rp2_pm["datos"]["vertices"] == 6
          and rp2_pm["datos"]["aristas"] == 15
          and rp2_pm["datos"]["triangulos"] == 10
          and rp2_pm["datos"]["campos"]["Q"]["cohen_macaulay"] is True
          and rp2_pm["datos"]["campos"]["F_2"]["cohen_macaulay"] is False
          and rp2_pm["datos"]["campos"]["F_2"]["betti_reducida"]
          == [0, 0, 1, 1, 0, 0, 0]
          and rp2_pm["clase_caracteristica"] == 1)
    banana_pm = bloque_pm["doble_banana"]
    check("pm_banana",
          banana_pm["datos"]["vertices"] == 8
          and banana_pm["datos"]["aristas"] == 18
          and banana_pm["datos"]["sparsity"]["tight"] is True
          and banana_pm["datos"]["sparsity"]["fallos"] == 0
          and banana_pm["datos"]["rango_rigidez"] == 17
          and banana_pm["datos"]["s"] == 1
          and banana_pm["datos"]["dof"] == 7
          and banana_pm["datos"]["flex_en_nucleo"] is True
          and banana_pm["datos"]["flex_no_trivial"] is True)
    for nombre in ("H_UNI_138", "H_UNI_139", "H_UNI_140", "H_UNI_141"):
        ley = bloque_pm["leyes"][nombre]
        check(nombre, ley["se_cumple"] and ley["sin_float"]
              and ley["sin_rutas_absolutas"])
    check("pm_limites",
          bloque_pm["limites"] == {
              "casos_uniformes": 5, "desplazamientos": 25,
              "casos_tutte": 6, "rp2_vertices": 6, "rp2_aristas": 15,
              "rp2_triangulos": 10, "banana_vertices": 8,
              "banana_aristas": 18, "banana_rango": 17, "banana_s": 1,
              "leyes": 4})
    check("pm_todas", bloque_pm["todas"])

    # --- Representacion icosiana de las 600-celdas (v0.30.0) -----------
    from . import representacion_icosiana as ri

    bloque_ri = ri.construir_representacion_icosiana()
    check("ri_claves",
          set(bloque_ri) == {"grupo_binario_icosaedrico", "grafo_cayley",
                             "personajes", "autotensiones", "raices_e8",
                             "leyes", "todas", "limites"})
    grupo_ri = bloque_ri["grupo_binario_icosaedrico"]
    check("ri_grupo",
          grupo_ri["elementos"] == 120
          and grupo_ri["cerrado"] is True
          and grupo_ri["tamanos"] == [1, 1, 20, 30, 12, 12, 20, 12, 12]
          and grupo_ri["ordenes"] == [1, 2, 3, 4, 5, 5, 6, 10, 10]
          and grupo_ri["centro"] == 2
          and grupo_ri["cociente"] == 60
          and grupo_ri["automorfismo_exterior"]["biyectiva"] is True)
    grafo_ri = bloque_ri["grafo_cayley"]
    check("ri_grafo",
          grafo_ri["generadores"] == 12
          and grafo_ri["orden_generadores"] == [10]
          and grafo_ri["cerrado_inversos"] is True
          and grafo_ri["aristas"] == 720
          and grafo_ri["grado"] == [12]
          and grafo_ri["coincide_aristas_distancia"] is True
          and grafo_ri["orbitas_aristas"] == 6
          and grafo_ri["tamanos_orbitas"] == [120] * 6
          and grafo_ri["producto_arista"] == "1/4+1/4*r5")
    per_ri = bloque_ri["personajes"]
    check("ri_personajes",
          per_ri["ortogonal"] is True
          and per_ri["completa"] is True
          and per_ri["suma_cuadrados"] == 120
          and sum(d * d for d in per_ri["dimensiones"].values()) == 120
          and len(per_ri["tabla"]) == 9)
    ten_ri = bloque_ri["autotensiones"]
    check("ri_autotensiones",
          ten_ri["grado"] == 250
          and ten_ri["norma"] == 534
          and ten_ri["multiplicidades"] == {
              "1": 5, "2a": 6, "3a": 7, "4odd": 8, "5": 10,
              "2b": 4, "3b": 6, "4par": 8, "6": 12}
          and ten_ri["antipoda"] == {"traza": "2", "par": 126, "impar": 124}
          and all(ten_ri["identidades"].values())
          and ten_ri["concordancia_v028"]["rango_600"] == 470)
    raiz_ri = bloque_ri["raices_e8"]
    check("ri_raices_e8",
          raiz_ri["elementos"] == 240
          and raiz_ri["disjuntas"] is True
          and raiz_ri["normas"] == [4]
          and raiz_ri["productos"] == {"-4": 120, "-2": 6720, "0": 15120,
                                       "2": 6720, "4": 240}
          and raiz_ri["rango"] == 8
          and raiz_ri["indice"] == 16
          and raiz_ri["det_gram"] == 256
          and raiz_ri["par"] is True
          and raiz_ri["todos_en_red"] is True)
    for nombre in ("H_UNI_142", "H_UNI_143", "H_UNI_144"):
        ley = bloque_ri["leyes"][nombre]
        check(nombre, ley["se_cumple"] and ley["sin_float"]
              and ley["sin_rutas_absolutas"])
    check("ri_limites",
          bloque_ri["limites"] == {
              "clases": 9, "generadores": 12, "aristas": 720,
              "orbitas_aristas": 6, "irreps": 9, "dim_autotensiones": 250,
              "norma_autotensiones": 534, "raices": 240, "rango_e8": 8,
              "leyes": 3})
    check("ri_todas", bloque_ri["todas"])

    # --- Serie theta icosiana y W(H4) (v0.31.0) ------------------------
    from . import icosianos_e8 as ie

    bloque_ie = ie.construir_icosianos_e8()
    check("ie_claves",
          set(bloque_ie) == {"serie_theta", "celdas_combinatorias",
                             "grupo_simetria", "leyes", "todas", "limites"})
    theta_ie = bloque_ie["serie_theta"]
    check("ie_theta",
          theta_ie["raices"] == 240
          and theta_ie["unidades"] == 120
          and theta_ie["phi_unidades"] == 120
          and theta_ie["disjuntas"] is True
          and theta_ie["normas"] == [4]
          and theta_ie["indice"] == 16
          and theta_ie["invariantes"] == [1, 1, 1, 1, 2, 2, 2, 2]
          and theta_ie["clases"] == 16
          and theta_ie["clases_por_nivel"] == [8, 8, 8, 8]
          and theta_ie["niveles"] == [4, 8, 12, 16]
          and theta_ie["r8"] == [1136, 9328, 31808, 74864]
          and theta_ie["minimales_cero"] == 240)
    celdas_ie = bloque_ie["celdas_combinatorias"]
    check("ie_celdas",
          celdas_ie["f_vector"] == [120, 720, 1200, 600]
          and celdas_ie["euler"] == 0
          and celdas_ie["regular"] is True
          and celdas_ie["celdas_por_vertice"] == [20]
          and celdas_ie["celdas_por_arista"] == [5]
          and celdas_ie["celdas_por_triangulo"] == [2])
    sim_ie = bloque_ie["grupo_simetria"]
    check("ie_simetria",
          sim_ie["orden"] == 14400
          and sim_ie["imagen"] == 7200
          and sim_ie["nucleo"] == 2
          and sim_ie["reflexion_fuera"] is True
          and sim_ie["normaliza"] is True
          and sim_ie["reflexiones_raiz"] == 120
          and sim_ie["exponentes"] == [1, 11, 19, 29]
          and sim_ie["orden_por_exponentes"] == 14400)
    for nombre in ("H_UNI_145", "H_UNI_146", "H_UNI_147"):
        ley = bloque_ie["leyes"][nombre]
        check(nombre, ley["se_cumple"] and ley["sin_float"]
              and ley["sin_rutas_absolutas"])
    check("ie_limites",
          bloque_ie["limites"] == {
              "clases": 16, "indice": 16, "raices": 240, "aristas": 720,
              "triangulos": 1200, "tetraedros": 600,
              "celdas_por_arista": 5, "orden_W_H4": 14400,
              "puntos_bola": 306049, "leyes": 3})
    check("ie_todas", bloque_ie["todas"])

    # --- Clases por norma (v0.32.0) ------------------------------------
    from . import clases_por_norma as cn

    bloque_cn = cn.construir_clases_por_norma()
    check("cn_claves",
          set(bloque_cn) == {"acoplamiento", "reparto", "leyes", "todas",
                             "limites"})
    acopla_cn = bloque_cn["acoplamiento"]
    check("cn_acoplamiento",
          acopla_cn["clases"] == 16
          and acopla_cn["indice"] == 16
          and acopla_cn["invariantes"] == [1, 1, 1, 1, 2, 2, 2, 2]
          and acopla_cn["funcional_lineal"] is True
          and acopla_cn["acoplamiento"] is True
          and acopla_cn["paridades_probadas"] == 256
          and acopla_cn["subgrupo_orden"] == 8
          and acopla_cn["subgrupo_indice"] == 2
          and acopla_cn["subgrupo_cerrado"] is True
          and len(acopla_cn["subgrupo"]) == 8
          and len(acopla_cn["coset"]) == 8)
    reparto_cn = bloque_cn["reparto"]
    check("cn_reparto",
          reparto_cn["cota"] == 96
          and reparto_cn["niveles_verificados"] == 96
          and reparto_cn["soporte_por_nivel"] is True
          and reparto_cn["conteo_constante"] is True
          and reparto_cn["theta_clase_cero"] is True
          and reparto_cn["identidades"] is True
          and reparto_cn["r8_formula"] is True
          and reparto_cn["puntos_cota"] == 353210705)
    check("cn_niveles",
          reparto_cn["niveles"]["4"] == {
              "clases": 8, "clase_cero": 240, "por_clase": 128,
              "r8": 1136, "theta": 240}
          and reparto_cn["niveles"]["20"] == {
              "clases": 8, "clase_cero": 30240, "por_clase": 16128,
              "r8": 143136, "theta": 30240})
    check("cn_nivel_20",
          reparto_cn["nivel_20"] == {
              "theta": 30240, "por_clase": 16128, "total": 143136,
              "clases": 8, "coset": 0, "identidad": True})
    ley_cn = bloque_cn["leyes"]["H_UNI_148"]
    check("H_UNI_148", ley_cn["se_cumple"] and ley_cn["sin_float"]
          and ley_cn["sin_rutas_absolutas"])
    check("cn_limites",
          bloque_cn["limites"] == {
              "clases": 16, "subgrupo_orden": 8, "cota": 96,
              "puntos_cota": 353210705, "nivel_20_por_clase": 16128,
              "nivel_20_total": 143136, "leyes": 1})
    check("cn_todas", bloque_cn["todas"])

    # --- Galois icosiano (v0.33.0) -------------------------------------
    from . import galois_icosiano as gi

    bloque_gi = gi.construir_galois_icosiano()
    check("gi_claves",
          set(bloque_gi) == {"involucion", "torre", "clases_norma",
                             "leyes", "todas", "limites"})
    inv_gi = bloque_gi["involucion"]
    check("gi_involucion",
          inv_gi["determinante"] in (1, -1)
          and inv_gi["involucion"] is True
          and inv_gi["preserva_2z8"] is True
          and inv_gi["invariantes_sigma_l"] == [1, 1, 1, 1, 2, 2, 2, 2]
          and inv_gi["indice_sigma_l"] == 16
          and inv_gi["det_gram_sigma_l"] == 256
          and inv_gi["det_forma_sigma_l"] == 1
          and inv_gi["par_sigma_l"] is True
          and inv_gi["definida_positiva"] is True
          and inv_gi["norma_minima_sigma_l"] == 4
          and inv_gi["raices_sigma_l"] == 240
          and inv_gi["normas_imagen_raices"] == {"4": 120, "8": 120})
    torre_gi = bloque_gi["torre"]
    check("gi_torre",
          torre_gi["dim_l"] == 4
          and torre_gi["dim_sigma_l"] == 4
          and torre_gi["dim_interseccion"] == 2
          and torre_gi["dim_suma"] == 6
          and torre_gi["indice_l"] == 16
          and torre_gi["indice_suma"] == 4
          and torre_gi["indice_interseccion"] == 64
          and torre_gi["indice_l_interseccion"] == 4
          and torre_gi["orden_pegado"] == 16
          and torre_gi["estructura_pegado"] == "(Z/2)^4"
          and torre_gi["interseccion_ortogonal_suma"] is True
          and torre_gi["forma_rango"] == 4
          and torre_gi["forma_no_degenerada"] is True)
    clases_gi = bloque_gi["clases_norma"]
    check("gi_clases_norma",
          clases_gi["cota"] == 20
          and clases_gi["cosets_pegado"] == [[0, 0, 0, 0], [0, 1, 0, 1],
                                             [1, 0, 1, 0], [1, 1, 1, 1]]
          and clases_gi["cosets_en_activo"] == 4
          and clases_gi["cosets_subconjunto_activo"] is True
          and clases_gi["subgrupo_activo_orden"] == 8
          and clases_gi["theta_l"] == [1, 0, 0, 0, 240, 0, 0, 0, 2160, 0,
                                       0, 0, 6720, 0, 0, 0, 17520, 0, 0, 0,
                                       30240]
          and clases_gi["theta_interseccion"][4] == 48
          and clases_gi["norma_minima_interseccion"] == 4
          and clases_gi["norma_minima_suma"] == 2)
    for nombre in ("H_UNI_149", "H_UNI_150", "H_UNI_151"):
        ley = bloque_gi["leyes"][nombre]
        check(nombre, ley["se_cumple"] and ley["sin_float"]
              and ley["sin_rutas_absolutas"])
    check("gi_limites",
          bloque_gi["limites"] == {
              "dimension": 8, "cota": 20, "indice_l": 16,
              "indice_interseccion": 64, "indice_suma": 4,
              "orden_pegado": 16, "raices_sigma_l": 240, "leyes": 3})
    check("gi_todas", bloque_gi["todas"])

    # --- Polarizacion de Galois (v0.34.0) ------------------------------
    from . import polarizacion_galois as pg

    bloque_pg = pg.construir_polarizacion_galois()
    check("pg_claves",
          set(bloque_pg) == {"autoespacios", "polarizacion", "simetria",
                             "leyes", "todas", "limites"})
    aut_pg = bloque_pg["autoespacios"]
    check("pg_autoespacios",
          aut_pg["dim_plus"] == 4
          and aut_pg["dim_minus"] == 4
          and aut_pg["l_plus_rango"] == 4
          and aut_pg["l_plus_norma4"] == 24
          and aut_pg["l_plus_det_gram"] == 64
          and aut_pg["l_minus_rango"] == 4
          and aut_pg["l_minus_norma4"] == 0
          and aut_pg["l_minus_norma_minima"] == 20
          and aut_pg["ortogonales"] is False
          and aut_pg["indice_lint_plus_minus"] == 16
          and aut_pg["minimos_interseccion"] == 48
          and aut_pg["minimos_fijos"] == 24
          and aut_pg["minimos_mixtos"] == 24
          and aut_pg["mixtas_192"] == 192
          and [f["tamano"] for f in aut_pg["cosets"]] == [48, 64, 64, 64]
          and aut_pg["cada_coset_balanceado"] is True)
    pol_pg = bloque_pg["polarizacion"]
    check("pg_polarizacion",
          pol_pg["w_orden"] == 16
          and pol_pg["q_ceros"] == 10
          and pol_pg["q_unos"] == 6
          and pol_pg["arf"] == 0
          and pol_pg["bien_definida"] is True
          and pol_pg["lbar_isotropo"] is True
          and pol_pg["sigmalbar_isotropo"] is True
          and pol_pg["complementarios"] is True)
    sim_pg = bloque_pg["simetria"]
    check("pg_simetria",
          sim_pg["orden_2t"] == 24
          and sim_pg["cerrado"] is True
          and sim_pg["perfil_ordenes"] == {"1": 1, "2": 1, "3": 8, "4": 6,
                                           "6": 8}
          and sim_pg["sigma_preserva_2i"] is False
          and sim_pg["interseccion_2i_sigma"] == 24
          and sim_pg["orbitas_240"] == 10
          and sim_pg["orbitas_48"] == 2
          and sim_pg["orbitas_192"] == 8
          and sim_pg["tamano_orbita"] == 24)
    for nombre in ("H_UNI_152", "H_UNI_153", "H_UNI_154"):
        ley = bloque_pg["leyes"][nombre]
        check(nombre, ley["se_cumple"] and ley["sin_float"]
              and ley["sin_rutas_absolutas"])
    check("pg_limites",
          bloque_pg["limites"] == {
              "dimension": 8, "cota": 20, "indice_lint": 64,
              "orden_2t": 24, "orbitas_240": 10, "leyes": 3})
    check("pg_todas", bloque_pg["todas"])

    # --- Modulo 2T y cosets (v0.35.0) ----------------------------------
    from . import modulo_2t_cosets as mtc

    bloque_mtc = mtc.construir_modulo_2t_cosets()
    check("mtc_claves",
          set(bloque_mtc) == {"isometria", "modulo_2t", "incidencia",
                              "leyes", "todas", "limites"})
    iso_mtc = bloque_mtc["isometria"]
    check("mtc_isometria",
          iso_mtc["d4"]["det"] == 64
          and iso_mtc["d4"]["raices"] == 24
          and iso_mtc["l_plus"]["rango"] == 4
          and iso_mtc["l_plus"]["det"] == 64
          and iso_mtc["l_plus"]["raices"] == 24
          and iso_mtc["l_plus"]["verificada"] is True
          and iso_mtc["l_plus"]["det_matriz"] in (1, -1)
          and iso_mtc["o_mix"]["rango"] == 4
          and iso_mtc["o_mix"]["det"] == 64
          and iso_mtc["o_mix"]["raices"] == 24
          and iso_mtc["o_mix"]["verificada"] is True
          and iso_mtc["o_mix"]["det_matriz"] in (1, -1)
          and iso_mtc["l_plus"]["espectro"] == iso_mtc["d4"]["espectro"]
          == iso_mtc["o_mix"]["espectro"]
          and iso_mtc["minimos"] == 48
          and iso_mtc["fijos"] == 24
          and iso_mtc["mixtos"] == 24)
    mod_mtc = bloque_mtc["modulo_2t"]
    check("mtc_modulo",
          mod_mtc["orden_2t"] == 24
          and mod_mtc["orden_q8"] == 8
          and mod_mtc["perfil_q8"] == {"1": 1, "2": 1, "4": 6}
          and mod_mtc["q8_normal"] is True
          and mod_mtc["cosets_q8"] == 3
          and mod_mtc["cosets_l"] == [48, 64, 64, 64]
          and mod_mtc["accion"]["imagen_orden"] == 3
          and mod_mtc["accion"]["nucleo_es_q8"] is True
          and mod_mtc["accion"]["accion_c3"] is True
          and all(fila["raices"] == 64 and fila["orbitas"] == 8
                  and fila["por_norma"] == {"4": 4, "8": 4}
                  for fila in mod_mtc["orbitas_q8"]))
    inc_mtc = bloque_mtc["incidencia"]
    check("mtc_incidencia",
          inc_mtc["bloques"] == 10
          and inc_mtc["capas"]["4"]["columnas"] == [24, 32, 32, 32]
          and inc_mtc["capas"]["8"]["columnas"] == [24, 32, 32, 32]
          and inc_mtc["alineadas"]["4"]["es_fijos"] is True
          and inc_mtc["alineadas"]["8"]["es_mixtos"] is True
          and inc_mtc["permutaciones_2i_bloques"] == 5
          and inc_mtc["estabilizador_bloque"] == 24)
    for nombre in ("H_UNI_155", "H_UNI_156", "H_UNI_157"):
        ley = bloque_mtc["leyes"][nombre]
        check(nombre, ley["se_cumple"] and ley["sin_float"]
              and ley["sin_rutas_absolutas"])
    check("mtc_limites",
          bloque_mtc["limites"] == {
              "dimension": 8, "cota": 20, "rango_d4": 4, "det_d4": 64,
              "raices_d4": 24, "orden_2t": 24, "orden_q8": 8,
              "bloques": 10, "leyes": 3})
    check("mtc_todas", bloque_mtc["todas"])

    # --- Teorema de polarizacion de Galois (v0.36.0) --------------------
    from . import teorema_polarizacion_galois as tpg

    bloque_tpg = tpg.construir_teorema_polarizacion_galois()
    check("tpg_claves",
          set(bloque_tpg) == {"polarizacion", "triality",
                              "veinticuatro_celdas", "leyes", "todas",
                              "limites"})
    pol_tpg = bloque_tpg["polarizacion"]
    check("tpg_polarizacion",
          pol_tpg["suma"]["det"] == 16
          and pol_tpg["suma"]["raices_norma2"] == 48
          and pol_tpg["suma"]["verificada"] is True
          and pol_tpg["suma"]["theta_ok"] is True
          and pol_tpg["suma"]["tamanos_componentes"] == [24, 24]
          and pol_tpg["interseccion"]["det"] == 4096
          and pol_tpg["interseccion"]["raices_norma4"] == 48
          and pol_tpg["interseccion"]["verificada"] is True
          and pol_tpg["interseccion"]["theta_ok"] is True
          and pol_tpg["interseccion"]["ortogonales_cruzados"] == 576
          and pol_tpg["indices"]["suma_sobre_L"] == 4
          and pol_tpg["indices"]["L_sobre_interseccion"] == 4
          and pol_tpg["indices"]["suma_sobre_interseccion"] == 16
          and pol_tpg["indices"]["interseccion_sobre_2suma"] == 16)
    tri_tpg = bloque_tpg["triality"]
    check("tpg_triality",
          tri_tpg["es_F2_2"] is True
          and tri_tpg["raices_trivial"] == 48
          and tri_tpg["raices_no_trivial"] == [64, 64, 64]
          and tri_tpg["refinamiento_identico"] is True
          and tri_tpg["imagen_orden"] == 3
          and tri_tpg["es_gl_2_2"] is True)
    vc_tpg = bloque_tpg["veinticuatro_celdas"]
    check("tpg_24_celdas",
          vc_tpg["bloques"] == 10
          and vc_tpg["todas_24_celdas"] is True
          and vc_tpg["capas"]["4"]["bloques"] == 5
          and vc_tpg["capas"]["8"]["bloques"] == 5
          and vc_tpg["capas"]["4"]["alineado_es_fijos"] is True
          and vc_tpg["capas"]["8"]["alineado_es_mixtos"] is True
          and vc_tpg["accion_A5_transitiva"] is True)
    for nombre in ("H_UNI_158", "H_UNI_159", "H_UNI_160"):
        ley = bloque_tpg["leyes"][nombre]
        check(nombre, ley["se_cumple"] and ley["sin_float"]
              and ley["sin_rutas_absolutas"])
    check("tpg_limites",
          bloque_tpg["limites"] == {
              "dimension": 8, "cota": 20, "rango_d4": 4,
              "det_d4_suma": 16, "det_d4_interseccion": 4096,
              "raices_d4": 24, "indice_L": 16, "bloques": 10, "leyes": 3})
    check("tpg_todas", bloque_tpg["todas"])

    # --- Capas de Galois y 600-celdas (v0.37.0) ------------------------
    from . import capas_galois_600 as c600

    bloque_c600 = c600.construir_capas_galois_600()
    check("c600_claves",
          set(bloque_c600) == {"capas_600", "galois_2I", "octaedros",
                               "theta", "leyes", "todas", "limites"})
    cap_c = bloque_c600["capas_600"]
    check("c600_capas",
          cap_c["capa4"] == 120 and cap_c["capa8"] == 120
          and cap_c["capa4_es_2I"] is True
          and cap_c["capa8_es_phi2I"] is True
          and cap_c["bloques_2I"] == 5 and cap_c["bloques_phi2I"] == 5
          and cap_c["o_fix"] == 24 and cap_c["o_mix"] == 24
          and cap_c["o_fix_es_2T"] is True
          and cap_c["o_mix_es_phi2T"] is True)
    gal_c = bloque_c600["galois_2I"]
    check("c600_galois",
          gal_c["sigma_fija_2T"] is True
          and gal_c["imagenes_2I_en_2I"] == 24
          and gal_c["imagenes_2I_en_phi2I"] == 0
          and gal_c["sigma_preserva_2I"] is False
          and gal_c["automorfismo_A5"] is False)
    octs_c = bloque_c600["octaedros"]
    check("c600_octaedros",
          octs_c["por_bloque"] == [12]
          and octs_c["vertices"] == [6]
          and octs_c["total"] == 120
          and octs_c["es_2_a_1"] is True
          and octs_c["cruce_fix"]["reparto"] == [[6, 6, 6, 6]]
          and octs_c["cruce_fix"]["ortogonal_alineado"] == [24]
          and octs_c["cruce_simetrico"] is True)
    th_c = bloque_c600["theta"]
    check("c600_theta",
          th_c["identidad_1"] is False and th_c["identidad_2"] is False
          and th_c["testigo_1_valor"] == 240 and th_c["testigo_2_valor"] == 240)
    for nombre in ("H_UNI_161", "H_UNI_162", "H_UNI_163", "H_UNI_164"):
        ley = bloque_c600["leyes"][nombre]
        check(nombre, ley["se_cumple"] and ley["sin_float"]
              and ley["sin_rutas_absolutas"])
    check("c600_limites",
          bloque_c600["limites"] == {
              "dimension": 8, "cota": 20, "capa4": 120, "capa8": 120,
              "bloques": 10, "leyes": 4})
    check("c600_todas", bloque_c600["todas"])

    # --- Descenso de Galois (v0.38.0) ----------------------------------
    from . import descenso_galois as dg

    bloque_dg = dg.construir_descenso_galois()
    check("dg_claves",
          set(bloque_dg) == {"involucion", "dos_cinco", "leyes", "todas",
                             "limites"})
    inv_dg = bloque_dg["involucion"]
    check("dg_involucion",
          inv_dg["l_plus_det"] == 64 and inv_dg["l_plus_raices"] == 24
          and inv_dg["l_minus_det"] == 40000 and inv_dg["l_minus_min"] == 20
          and inv_dg["l_minus_raices"] == 0
          and inv_dg["forma_minus_escalar"] == 5
          and inv_dg["p_es_sqrt2d4"] is True
          and inv_dg["det_ratio"] == 625 and inv_dg["min_ratio"] == 5)
    dc_dg = bloque_dg["dos_cinco"]
    check("dg_dos_cinco",
          dc_dg["covol_plus_minus"] == 1024
          and dc_dg["indices"] == {
              "L_sobre_inter": 4, "suma_sobre_L": 4,
              "suma_sobre_inter": 16, "inter_sobre_plus_minus": 16,
              "L_sobre_plus_minus": 64, "suma_sobre_plus_minus": 256}
          and dc_dg["todos_potencia_2"] is True
          and dc_dg["ninguno_multiplo_5"] is True)
    for nombre in ("H_UNI_165", "H_UNI_166"):
        ley = bloque_dg["leyes"][nombre]
        check(nombre, ley["se_cumple"] and ley["sin_float"]
              and ley["sin_rutas_absolutas"])
    check("dg_limites",
          bloque_dg["limites"] == {
              "dimension": 8, "cota": 20, "dim_plus": 4, "dim_minus": 4,
              "leyes": 2})
    check("dg_todas", bloque_dg["todas"])

    # --- Conexion de Galois (v0.39.0) ----------------------------------
    from . import conexion_galois as cg

    bloque_cg = cg.construir_conexion_galois()
    check("cg_claves",
          set(bloque_cg) == {"kronecker", "sandwich", "reparto",
                             "refutaciones", "leyes", "todas", "limites"})
    kr_cg = bloque_cg["kronecker"]
    check("cg_kronecker",
          kr_cg["G8_es_K_tensor_G0"] is True
          and kr_cg["det_G0"] == 64 and kr_cg["det_K"] == 4
          and kr_cg["det_G8"] == 1048576 and kr_cg["log2_det_G8"] == 20
          and kr_cg["covol_plus_minus"] == 1024
          and kr_cg["indice_L_sum"] == 64)
    sa_cg = bloque_cg["sandwich"]
    check("cg_sandwich",
          sa_cg["2inter_en_plusminus"] is True
          and sa_cg["plusminus_en_inter"] is True
          and sa_cg["indice_inter_plusminus"] == 16
          and sa_cg["indice_inter_2inter"] == 256
          and sa_cg["dim_imagen_F2"] == 4)
    rp_cg = bloque_cg["reparto"]
    check("cg_reparto",
          rp_cg["pares"] == {"16,0": 24, "6,10": 96, "14,10": 96,
                             "4,20": 24}
          and rp_cg["suma_16"] == 120 and rp_cg["suma_24"] == 120
          and rp_cg["raices_en_int"] == 48
          and rp_cg["phi2_normas"] == [8] and rp_cg["paralelogramo"] is True)
    rf_cg = bloque_cg["refutaciones"]
    check("cg_refutaciones",
          rf_cg["identidad_16_para_toda_raiz"] is False
          and rf_cg["testigos_suma_24"] == 120
          and rf_cg["phi2_norma_ge_20"] is False
          and rf_cg["pi_en_Lpm_para_toda_raiz"] is False)
    for nombre in ("H_UNI_167", "H_UNI_168"):
        ley = bloque_cg["leyes"][nombre]
        check(nombre, ley["se_cumple"] and ley["sin_float"]
              and ley["sin_rutas_absolutas"])
    check("cg_limites",
          bloque_cg["limites"] == {
              "dimension": 8, "cota": 20, "leyes": 2})
    check("cg_todas", bloque_cg["todas"])

    # --- Conexion coordenada (v0.40.0) ---------------------------------
    from . import conexion_coordenada as cc

    bloque_cc = cc.construir_conexion_coordenada()
    check("cc_claves",
          set(bloque_cc) == {"linea_lambda", "torre", "coordenada",
                             "leyes", "todas", "limites"})
    ln_cc = bloque_cc["linea_lambda"]
    check("cc_linea_lambda",
          ln_cc["soluciones"] == [[-2, 1], [0, 1], [1, 2]]
          and ln_cc["soluciones_enteras"] == [-2, 0]
          and ln_cc["factor_menos_2"] == 5
          and ln_cc["norma_menos_sqrt5"] == -5)
    to_cc = bloque_cc["torre"]
    check("cc_torre",
          to_cc["paso"] == {"suma_sobre_L": 4, "L_sobre_inter": 4,
                            "inter_sobre_plus_minus": 16}
          and to_cc["acumulado"] == {"plus_minus": 1, "inter": 16,
                                     "L": 64, "suma": 256})
    co_cc = bloque_cc["coordenada"]
    check("cc_coordenada",
          co_cc["sigma_ab"] is True
          and co_cc["Q_z_menos_sigma_5b2"] is True
          and co_cc["defecto_formula"] is True
          and co_cc["b2_valores"] == [0, 2, 4]
          and co_cc["phi_2T_es_phi2I_entra"] is True
          and co_cc["phi_2I_2T_es_phi2I_sale"] is True
          and co_cc["phi2_normas"] == [8])
    for nombre in ("H_UNI_169", "H_UNI_170"):
        ley = bloque_cc["leyes"][nombre]
        check(nombre, ley["se_cumple"] and ley["sin_float"]
              and ley["sin_rutas_absolutas"])
    check("cc_limites",
          bloque_cc["limites"] == {
              "dimension": 8, "cota": 20, "leyes": 2})
    check("cc_todas", bloque_cc["todas"])

    # --- Marcos D4 + D4 (v0.41.0) --------------------------------------
    from . import marcos_d4 as md

    bloque_md = md.construir_marcos_d4()
    check("md_claves",
          set(bloque_md) == {"celdas", "marcos", "phi", "refutaciones",
                             "redes", "operadores", "leyes", "todas",
                             "limites"})
    ce_md = bloque_md["celdas"]
    check("md_celdas",
          ce_md["total"] == 10 and ce_md["por_capa"] == {"4": 5, "8": 5}
          and ce_md["pares_unicos"] is True and ce_md["cubren_240"] is True
          and ce_md["puros"] is True
          and ce_md["clases_por_capa"] == {
              "4": {"2,2,-1": 4, "4,0,0": 1},
              "8": {"0,4,0": 1, "2,2,1": 4}})
    ma_md = bloque_md["marcos"]
    check("md_marcos",
          ma_md["total"] == 5 and ma_md["raices"] == 48
          and ma_md["censo"] == {"-4": 24, "-2": 192, "0": 720, "2": 192}
          and ma_md["censo_identico"] is True
          and ma_md["marco_0_es_interseccion"] is True)
    ph_md = bloque_md["phi"]
    rf_md = bloque_md["refutaciones"]
    check("md_phi",
          ph_md["phi_2I_raices"] == 120 and ph_md["phi_2I_normas"] == [4]
          and ph_md["phi2_2I_vectores"] == 120
          and ph_md["phi2_2I_normas"] == [8]
          and ph_md["interseccion_phi_phi2"] == 0
          and ph_md["union_240"] is True
          and ph_md["capa4_a_capa8"] == 5 and ph_md["capa4_a_mate"] == 5
          and ph_md["capa8_a_norma8"] == 5
          and rf_md["phi2_2I_cubre_240_norma8"] is False
          and rf_md["union_phi_phi2"] == 240
          and rf_md["phi_permuta_las_10_celdas"] is False)
    re_md = bloque_md["redes"]
    check("md_redes",
          re_md["P_det"] == 8 and re_md["P_gram_det"] == 64
          and re_md["P_plus_P_covol"] == 64
          and re_md["P_plus_P_es_interseccion"] is True
          and re_md["L_plus_menos_covol"] == 1024
          and re_md["L_plus_menos_es_P_2P"] is True
          and re_md["phi_Lplus_menos_es_2P_P"] is True
          and re_md["interseccion_es_2P_2P"] is True
          and re_md["suma_es_P_plus_P"] is True
          and re_md["indice_suma_interseccion"] == 16)
    op_md = bloque_md["operadores"]
    check("md_operadores",
          op_md["M_phi"] == [[0, 1], [1, 1]]
          and op_md["M_sigma"] == [[1, 1], [0, -1]]
          and op_md["matrices_en_P_plus_P"] is True
          and op_md["sigma_conjuga_phi_en_1_menos_phi"] is True
          and op_md["M_phi2_mas_M_phi_mas_I_mod2_cero"] is True
          and op_md["orden_mod2"] == 3
          and op_md["orbitas_F2_8"] == {"elementos": 256, "orbitas": 86,
                                        "fijas": 1, "de_tres": 85})
    for nombre in ("H_UNI_171", "H_UNI_172"):
        ley = bloque_md["leyes"][nombre]
        check(nombre, ley["se_cumple"] and ley["sin_float"]
              and ley["sin_rutas_absolutas"])
    check("md_limites",
          bloque_md["limites"] == {
              "dimension": 8, "cota": 20, "rango_d4": 4, "celdas": 10,
              "marcos": 5, "leyes": 2})
    check("md_todas", bloque_md["todas"])

    # --- Accion de Galois en celdas (v0.42.0) ---------------------------
    from . import accion_galois_celdas as agc

    bloque_agc = agc.construir_accion_galois_celdas()
    check("agc_claves",
          set(bloque_agc) == {"sigma_celdas", "raices_comunes", "conjugacion",
                              "clases_pp", "orbitas", "cosets", "norma8",
                              "refutaciones", "leyes", "todas", "limites"})
    sc_agc = bloque_agc["sigma_celdas"]
    check("agc_173_celdas",
          sc_agc["total"] == 10
          and sc_agc["estables_setwise"] == [0]
          and sc_agc["fuera_de_L"] == [1, 2, 3, 4, 5, 6, 7, 8]
          and sc_agc["norma8_en_L"] == [9]
          and sc_agc["claves_en_PP"] == [0, 9]
          and [m["sig_en_L"] for m in sc_agc["por_marco"]]
          == [48, 0, 0, 0, 0])
    rc_agc = bloque_agc["raices_comunes"]
    co_agc = bloque_agc["conjugacion"]
    check("agc_173_conjugacion",
          rc_agc["total"] == 48
          and rc_agc["clases"] == {"0,4,0": 24, "4,0,0": 24}
          and rc_agc["sigma_2I_en_L"] == 24
          and rc_agc["sigma_phi2I_en_L"] == 24
          and rc_agc["interseccion_2I_sigma2I"] == 24
          and rc_agc["raices_en_sigmaL"] == 48
          and co_agc["I_menos_phi_2I"] == 120
          and co_agc["I_menos_phi_normas"] == [8]
          and co_agc["I_menos_phi_en_L"] == 120
          and co_agc["I_menos_phi_clases"] == {"4,4,-4": 24, "6,2,-3": 96}
          and co_agc["sigma_phi_2I_clases"] == co_agc["I_menos_phi_clases"]
          and co_agc["sigma_phi_2I_en_L"] == 24
          and co_agc["interseccion"] == 24
          and co_agc["igualdad"] is False
          and co_agc["identidad_operador"] is True)
    cp_agc = bloque_agc["clases_pp"]
    ob_agc = bloque_agc["orbitas"]
    cs_agc = bloque_agc["cosets"]
    n8_agc = bloque_agc["norma8"]
    check("agc_174_clases",
          cp_agc["raices_en_PP"] == 48
          and cp_agc["raices_fuera_PP"] == 192
          and cp_agc["celdas_en_PP"] == [0, 9]
          and cp_agc["orden_P_2P"] == 16 and cp_agc["raices_P"] == 24
          and cp_agc["clases_P_2P"] == 12
          and cp_agc["cero_en_P_2P"] is False
          and cp_agc["pares_antipodales"] == 12
          and cp_agc["cosets"] == [48, 64, 64, 64])
    check("agc_174_orbitas",
          ob_agc["elementos"] == 256 and ob_agc["total"] == 86
          and ob_agc["fijas"] == 1 and ob_agc["de_tres"] == 85
          and ob_agc["clases_2T"] == 12 and ob_agc["orbitas_2T"] == 12
          and ob_agc["tamanos_orbitas_2T"] == [3]
          and ob_agc["cero_en_orbitas_2T"] is False
          and ob_agc["clases_phi2T"] == 12
          and ob_agc["clases_frame0"] == 24
          and ob_agc["orbitas_frame0"] == 12
          and ob_agc["tamanos_orbitas_frame0"] == [3]
          and ob_agc["clases_phi2_2T"] == 12
          and ob_agc["vectores_phi2_2T"] == 24
          and ob_agc["normas_phi2_2T"] == [8]
          and ob_agc["tercer_vertice_ok"] is True)
    check("agc_174_cosets_norma8",
          cs_agc["tamanos"] == [48, 64, 64, 64]
          and cs_agc["marco0_es_trivial"] is True
          and cs_agc["reparto_celdas_no_triviales"] == [8, 8, 8]
          and cs_agc["todos_repartos_8_8_8"] is True
          and cs_agc["celdas_no_triviales"] == 8
          and n8_agc["phi2_2I"] == 120 and n8_agc["phi2_phi2I"] == 120
          and n8_agc["phi2_phi2I_norma"] == [20]
          and n8_agc["norma8_total_phi2_E8"] == 120)
    for nombre in ("H_UNI_173", "H_UNI_174"):
        ley = bloque_agc["leyes"][nombre]
        check(nombre, ley["se_cumple"] and ley["sin_float"]
              and ley["sin_rutas_absolutas"])
    check("agc_limites",
          bloque_agc["limites"] == {
              "dimension": 8, "cota": 20, "celdas": 10,
              "marcos": 5, "leyes": 2})
    check("agc_todas", bloque_agc["todas"])

    # --- Trialidad de cosets (v0.43.0) ---------------------------------
    from . import trialidad_cosets as tc

    bloque_tc = tc.construir_trialidad_cosets()
    check("tc_claves",
          set(bloque_tc) == {"cosets", "phi_celdas_capa4",
                             "phi_celdas_capa8", "conjugacion", "filtracion",
                             "sigma_cosets", "refutaciones", "leyes",
                             "todas", "limites"})
    co_tc = bloque_tc["cosets"]
    check("tc_175_cosets",
          co_tc["total"] == 4
          and co_tc["tamanos"] == [48, 64, 64, 64]
          and co_tc["trivial"] == 0 and co_tc["trivial_es_marco0"] is True
          and co_tc["phi_fija_trivial"] is True
          and co_tc["phi_3_ciclo"] is True
          and len(co_tc["phi_ciclo"]) == 3
          and len(set(co_tc["phi_ciclo"])) == 3)
    p4_tc = bloque_tc["phi_celdas_capa4"]
    p8_tc = bloque_tc["phi_celdas_capa8"]
    cj_tc = bloque_tc["conjugacion"]
    check("tc_175_celdas",
          p4_tc["celdas"] == [0, 5, 6, 7, 8]
          and p4_tc["no_alineadas"] == [5, 6, 7, 8]
          and p4_tc["todas_phi_mate"] is True
          and p4_tc["identidad_8_ok"] is True
          and p8_tc["celdas"] == [1, 2, 3, 4, 9]
          and p8_tc["raices_en_imagen"] == 0
          and p8_tc["todas_norma8"] is True)
    check("tc_175_conjugacion",
          cj_tc["coinciden"] == 24 and cj_tc["discrepan"] == 96
          and cj_tc["coinciden_son_2T"] is True
          and cj_tc["coinciden_fijos_sigma"] is True
          and cj_tc["discrepan_fijos_sigma"] == 0
          and cj_tc["interseccion_es_imagen_2T"] is True)
    fi_tc = bloque_tc["filtracion"]
    si_tc = bloque_tc["sigma_cosets"]
    rf_tc = bloque_tc["refutaciones"]
    check("tc_176_filtracion",
          fi_tc["P_2P"]["raices"] == 24 and fi_tc["P_2P"]["celdas"] == [0]
          and fi_tc["P_2P"]["es_2T"] is True
          and fi_tc["2P_P"]["raices"] == 24
          and fi_tc["2P_P"]["celdas"] == [9]
          and fi_tc["2P_P"]["es_phi2T"] is True
          and fi_tc["2P_2P"]["raices"] == 0
          and fi_tc["2P_2P"]["celdas"] == []
          and fi_tc["P_P"]["raices"] == 48
          and fi_tc["P_P"]["celdas"] == [0, 9])
    check("tc_176_sigma",
          si_tc["trivial_tamano"] == 48
          and si_tc["trivial_imagenes_en_L"] == 48
          and si_tc["trivial_imagen"] == 0
          and len(si_tc["no_triviales"]) == 3
          and all(x["tamano"] == 64 and x["imagenes_en_L"] == 0
                  for x in si_tc["no_triviales"])
          and si_tc["imagenes_distintas"] is True
          and si_tc["imagenes_fuera_de_L"] is True
          and si_tc["induce_biyeccion"] is True
          and si_tc["actua_sobre_cociente_L"] is False
          and rf_tc["phi_identidad_en_capa8"] is False
          and rf_tc["phi_capa8_raices_en_imagen"] == 0
          and rf_tc["sigma_permuta_3_cosets"] is False
          and rf_tc["sigma_involucion_sobre_F2_2"] is False
          and rf_tc["sigma_no_triviales_imagenes_en_L"] == 0
          and rf_tc["sigma_cosets"] == 3)
    for nombre in ("H_UNI_175", "H_UNI_176"):
        ley = bloque_tc["leyes"][nombre]
        check(nombre, ley["se_cumple"] and ley["sin_float"]
              and ley["sin_rutas_absolutas"])
    check("tc_limites",
          bloque_tc["limites"] == {
              "dimension": 8, "cota": 20, "celdas": 10,
              "marcos": 5, "leyes": 2})
    check("tc_todas", bloque_tc["todas"])

    # --- Turyn / Leech (v0.44.0) ---------------------------------------
    from . import turyn_leech as tl

    bloque_tl = tl.construir_turyn_leech()
    check("tl_claves",
          set(bloque_tl) == {"interseccion", "sigma_normas", "turyn",
                             "refutaciones", "leyes", "todas", "limites"})
    in_tl = bloque_tl["interseccion"]
    sg_tl = bloque_tl["sigma_normas"]
    check("tl_177",
          in_tl["det_l"] == 16 and in_tl["det_sigma_l"] == 16
          and in_tl["det_suma"] == 4
          and in_tl["det_interseccion"] == 64
          and in_tl["indice_en_l"] == 4 and in_tl["generadores"] == 8
          and in_tl["m_en_l"] is True and in_tl["m_en_sigma_l"] is True
          and in_tl["es_p_mas_p"] is True
          and in_tl["raices"] == 48 and in_tl["raices_extra"] == 0
          and sg_tl["tamanos"] == [48, 64, 64, 64]
          and sg_tl["norma4"] == 96 and sg_tl["norma8"] == 96
          and all(x["norma4"] == 32 and x["norma8"] == 32
                  for x in sg_tl["no_triviales"]))
    tu_tl = bloque_tl["turyn"]
    rf_tl = bloque_tl["refutaciones"]
    check("tl_178",
          tu_tl["cosets"] == 4
          and tu_tl["tamanos"] == [48, 64, 64, 64]
          and tu_tl["norma2"] == 0 and tu_tl["norma4"] == 0
          and tu_tl["norma8"] == 144 and tu_tl["norma12"] == 13056
          and tu_tl["minimo"] == 8
          and tu_tl["familias"] == [48, 48, 48]
          and tu_tl["det"] == 2 ** 22 and tu_tl["dim_h"] == 6
          and tu_tl["es_leech"] is False and tu_tl["capa_norma4"] == 0
          and rf_tl["raices_extra_interseccion"] == 0
          and rf_tl["capa_norma4"] == 0 and rf_tl["norma2"] == 0
          and rf_tl["minos_es_leech"] is False
          and rf_tl["minimo_8"] == 8)
    for nombre in ("H_UNI_177", "H_UNI_178"):
        ley = bloque_tl["leyes"][nombre]
        check(nombre, ley["se_cumple"] and ley["sin_float"]
              and ley["sin_rutas_absolutas"])
    check("tl_limites",
          bloque_tl["limites"] == {
              "dimension": 8, "cota": 20, "cosets": 4, "leyes": 2})
    check("tl_todas", bloque_tl["todas"])

    # --- Densidad exacta (v0.45.0, H_UNI_179) --------------------------
    from . import densidad_reticulo as dr

    bloque_dr = dr.construir_densidad_reticulo()
    check("dr_claves",
          set(bloque_dr) == {"tabla", "leyes", "todas", "limites",
                             "sin_float", "sin_rutas_absolutas"})
    check("dr_tabla",
          len(bloque_dr["tabla"]) == 10
          and sum(1 for f in bloque_dr["tabla"] if f["rc"] == 0) == 9
          and sum(1 for f in bloque_dr["tabla"] if f["rc"] == 2) == 1
          and all(f["cumple"] is True for f in bloque_dr["tabla"]
                  if f["rc"] == 0)
          and any(f["nombre"] == "imposible_24_8_2_11"
                  and f["delta2"] == 4 and f["cota"] == 1
                  and f["rc"] == 2 for f in bloque_dr["tabla"]))
    ley_dr = bloque_dr["leyes"]["H_UNI_179"]
    check("H_UNI_179", ley_dr["se_cumple"] is True)
    check("dr_limites",
          bloque_dr["limites"] == {
              "casos": 10,
              "dimensiones_exactas": [1, 2, 3, 4, 8, 24],
              "leyes": 1})
    check("dr_todas", bloque_dr["todas"] is True)

    # --- Particion L/2L (v0.45.0, H_UNI_180) --------------------------
    from . import particion_l2 as pl

    bloque_pl = pl.construir_particion_l2()
    check("pl_claves",
          set(bloque_pl) == {"resumen", "distribucion", "leyes", "todas",
                             "limites", "sin_float", "sin_rutas_absolutas"})
    re_pl = bloque_pl["resumen"]
    di_pl = bloque_pl["distribucion"]
    check("pl_136_120",
          re_pl["cosets"] == 256 and re_pl["q0"] == 136
          and re_pl["q4"] == 120
          and re_pl["raices_cosets"] == 120
          and re_pl["norma8_cosets"] == 135
          and re_pl["q0_cero_mas_norma8"] is True
          and re_pl["q4_raices"] is True
          and re_pl["solapamiento_raices_norma8"] == 0)
    check("pl_pesos",
          sum(di_pl.values()) == 2 ** 24
          and di_pl["4"] + di_pl["8"] + di_pl["12"] == 1869165
          and di_pl["0"] + di_pl["16"] + di_pl["20"] + di_pl["24"]
          == 2 ** 24 - 1869165)
    ley_pl = bloque_pl["leyes"]["H_UNI_180"]
    check("H_UNI_180", ley_pl["se_cumple"] is True)
    check("pl_limites",
          bloque_pl["limites"] == {
              "dimension": 8, "cosets": 256, "q0": 136, "q4": 120,
              "marcos": 135, "raices_cosets": 120, "leyes": 1})
    check("pl_todas", bloque_pl["todas"] is True)

    # --- Leech positivo (v0.45.0, H_UNI_181) --------------------------
    from . import leech as lc

    bloque_lc = lc.construir_leech()
    check("leech_claves",
          set(bloque_lc) == {"codigo", "gram", "capa_minima", "densidad",
                             "golay", "leyes", "todas", "limites",
                             "sin_float", "sin_rutas_absolutas"})
    co_lc = bloque_lc["codigo"]
    gr_lc = bloque_lc["gram"]
    cap_lc = bloque_lc["capa_minima"]
    den_lc = bloque_lc["densidad"]
    gol_lc = bloque_lc["golay"]
    check("leech_c",
          co_lc["dim_d"] == 8 and co_lc["dim_e"] == 4
          and co_lc["dim_c"] == 12 and co_lc["clases"] == 4096
          and co_lc["q_cero"] is True and co_lc["min_peso"] == 16
          and co_lc["pesos"] == {"16": 2925, "24": 1170})
    check("leech_gram",
          gr_lc["det_gamma"] == 1 and gr_lc["det_2gamma"] == 2 ** 24
          and gr_lc["covol"] == 1 and gr_lc["diagonal_par"] is True
          and gr_lc["min_diagonal"] == 4 and len(gr_lc["diagonal"]) == 24)
    check("leech_capa",
          cap_lc["pegamento"] == 195840 and cap_lc["raices_l3"] == 720
          and cap_lc["total"] == 196560
          and cap_lc["desglose_estandar"] == {
              "forma_4_4": 1104, "forma_octad": 97152,
              "forma_3_1": 98304, "total": 196560, "coincide": True})
    check("leech_densidad",
          den_lc["rc"] == 0 and den_lc["delta2"] == 1
          and den_lc["cumple"] is True and den_lc["tipo"] == "exacta")
    check("leech_golay",
          gol_lc["se_cumple"] is True
          and gol_lc["agrupamiento_natural"]["clases_peso8"] == 9
          and gol_lc["agrupamiento_natural"]["clases_peso12"] == 464
          and gol_lc["trio"]["peso_unos"] in (4, 8)
          and gol_lc["trio"]["trios"] == 3795)
    ley_lc = bloque_lc["leyes"]["H_UNI_181"]
    check("H_UNI_181", ley_lc["se_cumple"] is True)
    check("leech_limites",
          bloque_lc["limites"] == {
              "dimension": 24, "minimo": 4, "covol": 1,
              "clases": 4096, "vectores_minimos": 196560, "leyes": 1})
    check("leech_todas", bloque_lc["todas"] is True)

    # --- Indice progresivo (v0.45.0, H_UNI_179-181) --------------------
    import json
    import os

    from . import estado_progresivo as epg

    base = epg.estructura()
    check("indice_estructura",
          base["versiones"] == ["v0.%d.0" % i for i in range(1, 46)]
          and base["leyes"] == ["H_UNI_%d" % i for i in range(1, 182)]
          and base["conteos"]["versiones"] == 45
          and base["conteos"]["leyes"] == 181
          and base["conteos"]["fundacionales"] == 4
          and base["conteos"]["teoremas"] == 177)
    raiz = os.path.dirname(os.path.dirname(os.path.dirname(
        os.path.abspath(__file__))))
    ruta_indice = os.path.join(raiz, "ESTADO_PROGRESIVO_PUENTE.json")
    disco = None
    if os.path.exists(ruta_indice):
        with open(ruta_indice, "r", encoding="utf-8") as fh:
            texto = fh.read()
        try:
            disco = json.loads(texto)
        except ValueError:
            disco = None
        canonico_ok = disco is not None and texto == json_canonico(disco) + "\n"
    else:
        texto = ""
        canonico_ok = False
    check("indice_en_disco", isinstance(disco, dict))
    check("indice_canonico", canonico_ok)
    if not isinstance(disco, dict):
        disco = {}
    conteos_disco = disco.get("conteos", {})
    check("indice_estructura_disco",
          all(disco.get(clave) == base[clave]
              for clave in ("esquema", "version", "versiones", "leyes",
                            "fundacionales"))
          and all(conteos_disco.get(clave) == valor
                  for clave, valor in base["conteos"].items())
          and conteos_disco.get("leyes_verificadas") == 181
          and disco.get("conteos", {}).get("sin_duplicados") is True
          and disco.get("conteos", {}).get("sin_huecos") is True)
    check("indice_sin_float", not contiene_float(disco))
    check("indice_sin_rutas", not contiene_ruta_absoluta(disco))

    return {
        "ok": all(c["se_cumple"] for c in comprobaciones),
        "total": len(comprobaciones),
        "comprobaciones": comprobaciones,
    }
