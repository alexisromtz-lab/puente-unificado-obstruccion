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

    return {
        "ok": all(c["se_cumple"] for c in comprobaciones),
        "comprobaciones": comprobaciones,
    }


def verificar_por_recomputo(recibo):
    reconstruido = construir_recibo()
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

    return {
        "ok": all(c["se_cumple"] for c in comprobaciones),
        "total": len(comprobaciones),
        "comprobaciones": comprobaciones,
    }
