"""Interfaz de linea de comandos del Puente Unificado.

Uso::

    python3 -B puente.py --self-test
    python3 -B puente.py --generar [ruta]
    python3 -B puente.py --verificar [ruta]
    python3 -B puente.py --mutacion

Codigos de salida:

* ``0`` exito (auto-prueba, generacion, verificacion).
* ``1`` fallo de verificacion o mutacion no detectada; ``--mutacion``
  devuelve ``1`` **por diseno** cuando el verificador rechaza la mutacion.
* ``2`` error de uso.
"""

from __future__ import annotations

import argparse
import json
import os
import sys

from . import __version__
from .exacto import json_canonico, sellar
from .recibo import construir_recibo
from .verificador import self_test, verificar

NOMBRE_POR_DEFECTO = "RECIBO_UNIFICADO_CORPUS.json"
NOMBRE_ESTADO = "ESTADO_PROGRESIVO_PUENTE.json"


def _ruta(ruta):
    return ruta if ruta else NOMBRE_POR_DEFECTO


def generar(ruta=NOMBRE_POR_DEFECTO):
    recibo = construir_recibo(cache=False)
    texto = json_canonico(recibo) + "\n"
    with open(ruta, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(texto)
    return recibo, ruta


def generar_estado(ruta=NOMBRE_ESTADO):
    """Genera el indice progresivo ``ESTADO_PROGRESIVO_PUENTE.json``."""
    from .estado_progresivo import estado_progresivo

    indice = estado_progresivo(construir_recibo())
    texto = json_canonico(indice) + "\n"
    with open(ruta, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(texto)
    return indice, ruta


def leer(ruta=NOMBRE_POR_DEFECTO):
    with open(ruta, "r", encoding="utf-8") as fh:
        return json.load(fh)


def _resumen_verificacion(resultado):
    lineas = []
    lineas.append("verificacion: %s" % ("OK" if resultado["ok"] else "FALLO"))
    estructura = resultado["estructura"]
    fallidas = [c for c in estructura["comprobaciones"] if not c["se_cumple"]]
    lineas.append("comprobaciones estructura: %d, fallidas: %d"
                  % (len(estructura["comprobaciones"]), len(fallidas)))
    for c in fallidas:
        lineas.append("  FALLA: %s (%r)" % (c["comprobacion"], c["detalle"]))
    if "recomputo" in resultado:
        rec = resultado["recomputo"]
        lineas.append("recomputo canonico: %s"
                      % ("OK" if rec["ok"] else "FALLO"))
        if not rec["ok"]:
            lineas.append("  declarado:   %s" % (rec["sha256_declarado"],))
            lineas.append("  recomputado: %s" % (rec["sha256_recomputado"],))
    return "\n".join(lineas)


def _mutar(recibo):
    """Devuelve una copia alterada y **re-sellada**: el sello es valido para
    el cuerpo falso, de modo que solo el recomputo matematico lo detecta.

    Se alteran veinticinco capas: una lente primaria de ``v0.1.0``, un testigo del
    bloque ``orden_superior`` de ``v0.2.0``, la ``torre_obstruccion`` de
    ``v0.3.0``, la ``persistencia_consistencia`` de ``v0.4.0``, la
    ``dualidad_alexander`` de ``v0.5.0``, el bloque
    ``joins_y_reparacion_secuencial`` de ``v0.6.0``, el bloque
    ``torsion_y_h_vector_dual`` de ``v0.7.0``, el bloque
    ``cohomologia_uct_y_h_algebra`` de ``v0.8.0``, el bloque
    ``stanley_reisner_y_morse`` de ``v0.9.0``, el bloque
    ``hochster_morse_complejo_y_ls`` de ``v0.10.0``, el bloque
    ``auslander_terai_uct_y_colapso`` de ``v0.11.0``, el bloque
    ``beh_gorenstein_y_hodge_combinatorio`` de ``v0.12.0``, el bloque
    ``kirchhoff_froberg_y_macaulay`` de ``v0.13.0``, el bloque
    ``hodge_forman_reisner`` de ``v0.14.0`` y el bloque
    ``betti_graduados_calor_ollivier_y_rigidez`` de ``v0.15.0`` y el bloque
    ``nucleo_fraccionario_obstruccion`` de ``v0.16.0`` y el bloque
    ``independencia_nervio_y_evasividad`` de ``v0.17.0`` y el bloque
    ``ortogonal_dual_curvatura`` de ``v0.18.0`` y el bloque
    ``moore_penrose_k_polinomio`` de ``v0.19.0`` y el bloque
    ``morse_betti_determinante_dehn`` de ``v0.20.0``, el bloque
    ``rigidez_grados_libertad_platonica`` de ``v0.21.0`` y el bloque
    ``laplaciano_rigidez_cauchy_dualidad`` de ``v0.22.0`` y el bloque
    ``maxwell_calladine_prestress`` de ``v0.23.0``, el bloque
    ``rigidez_4d_simetria_no_psd`` de ``v0.24.0`` y el bloque
    ``atlas_prestress_estructural`` de ``v0.24.0`` y el bloque
    ``estratos_gauge_afin`` de ``v0.25.0``, el bloque ``gale_veronese``
    de ``v0.26.0``, el bloque ``gale_afin_circuitos`` de ``v0.27.0``, el
    bloque ``sesenta_celdas_y_cables`` de ``v0.28.0``, el bloque
    ``puente_matroidal`` de ``v0.29.0``, el bloque
    ``representacion_icosiana`` de ``v0.30.0``, el bloque
    ``icosianos_e8`` de ``v0.31.0`` y el bloque ``clases_por_norma`` de
    ``v0.32.0``.
    El sello
    re-hecho es correcto, asi que la unica defensa posible es recalcular
    las matematicas.
    """
    copia = json.loads(json_canonico(recibo))
    objetivo = copia["instancias"]["ciclo_3_frustrado"]["lentes"][
        "frontera_entera"]
    objetivo["delta_global"] = 0
    copia["orden_superior"]["rp2"]["copa_no_nula"] = False
    copia["orden_superior"]["ternario"]["orden_torsion"] = 1
    copia["torre_obstruccion"]["testigos"]["ciclo_3_frustrado"][
        "topologico"]["betti"] = [1, 0, 0]
    copia["torre_obstruccion"]["testigos"]["hipergrafo_ternario"][
        "polinomio"]["grado"] = 0
    persistencia = copia["persistencia_consistencia"]["testigos"]
    persistencia["ciclo_3_frustrado"]["esenciales_por_grado"] = [1, 0, 0]
    persistencia["ciclo_3_frustrado"]["dof_topologico"] = 0
    persistencia["hipergrafo_ternario"]["orden_persistente"] = 0
    dualidad = copia["dualidad_alexander"]
    dualidad["testigos"]["ciclo_3_frustrado"]["dual"]["betti_reducida"] = [
        0, 0, 0, 0]
    dualidad["testigos"]["ciclo_3_frustrado"]["reparacion"][
        "dof_despues"] = 1
    dualidad["testigos"]["hipergrafo_ternario"]["euler"][
        "diferencia"] = 1
    dualidad["contraejemplo_dos_triangulos"]["dof_inicial"] = 0
    joins = copia["joins_y_reparacion_secuencial"]
    joins["testigos"]["c3_join_c3"]["caras"] += 1
    joins["trayectorias"]["ciclo_3_frustrado"]["pasos"][0]["tamano"] = 99
    joins["leyes"]["H_UNI_21"]["testigos"]["c3_join_c3"]["kuneth"][4] = 2
    joins["leyes"]["H_UNI_24"]["testigos"]["c3_join_c3"][
        "euler_esperada"] = 0
    torsion = copia["torsion_y_h_vector_dual"]
    torsion["testigos"]["rp2"]["torsion"] = [[], [], [], [], [], [], []]
    torsion["testigos"]["ciclo_3_frustrado"]["h_vector"] = [1, 0, 0]
    torsion["reparaciones"]["rp2"]["pasos"][0]["orden_clase"] = 1
    torsion["dualidad"]["rp2"]["torsion_ok"] = False
    cohomologia = copia["cohomologia_uct_y_h_algebra"]
    cohomologia["cohomologias"]["rp2"]["cohomologia"][2]["torsion"] = []
    cohomologia["conmutatividad"]["rp2"]["pasos"][0]["conmutan"] = False
    cohomologia["h_algebra"]["productos"]["c3_join_c3"][
        "multiplicativo"] = False
    cohomologia["leyes"]["H_UNI_30"]["se_cumple"] = False
    stanley = copia["stanley_reisner_y_morse"]
    stanley["hilbert"]["ciclo_3_frustrado"]["identidad_ok"] = False
    stanley["reisner"]["rp2"]["cm_F2"] = True
    stanley["morse"]["c3_join_c3"]["vector_critico"][3] = 2
    stanley["dualidad"]["rp2"]["se_cumple"] = False
    stanley["leyes"]["H_UNI_34"]["se_cumple"] = False
    hochster = copia["hochster_morse_complejo_y_ls"]
    hochster["hochster"]["rp2"]["campos"]["F_2"]["pdim"] = 3
    hochster["morse"]["rp2"]["d_cuadrado"] = False
    hochster["copa"]["toro_7"]["campos"]["Q"]["longitud"] = 1
    hochster["leyes"]["H_UNI_37"]["se_cumple"] = False
    auslander = copia["auslander_terai_uct_y_colapso"]
    auslander["auslander_terai"]["rp2"]["campos"]["F_2"]["delta_cm"] = 0
    auslander["colapso"]["disco_3"]["colapsos"] = 0
    auslander["uct"]["rp2"]["campos"]["F_2"]["salto_pdim"] = 0
    auslander["leyes"]["H_UNI_41"]["se_cumple"] = False
    beh = copia["beh_gorenstein_y_hodge_combinatorio"]
    beh["beh"]["rp2"]["campos"]["F_2"]["pdim"] = 3
    beh["gorenstein"]["toro_7"]["g"] = [1, 4]
    beh["hodge"]["esfera_2"]["grados"][1]["nulidad"] = 1
    beh["leyes"]["H_UNI_45"]["se_cumple"] = False
    kf = copia["kirchhoff_froberg_y_macaulay"]
    kf["espectro"]["rp2"]["grados"][1]["pseudo_determinante"] = 1
    kf["espectro"]["toro_7"]["tau_comb"] = "1/1"
    kf["froberg"]["c3_join_c3"]["resolucion_lineal"] = True
    kf["macaulay"]["toro_7"]["macaulay_ok"] = True
    kf["leyes"]["H_UNI_49"]["se_cumple"] = False
    kf["leyes"]["H_UNI_50"]["se_cumple"] = False
    kf["leyes"]["H_UNI_51"]["se_cumple"] = False
    hfr = copia["hodge_forman_reisner"]
    hfr["hodge"]["rp2"]["grados"][1]["traza_harm"] = "1/1"
    hfr["hodge"]["esfera_2"]["grados"][2]["rango_coexacto"] = 2
    hfr["forman"]["toro_7"]["grados"][1]["min"] = 0
    hfr["forman"]["c3_join_c3"]["grados"][2]["max"] = 4
    hfr["reisner"]["rp2"]["reisner"]["campos"]["F_2"]["cm"] = True
    hfr["reisner"]["toro_7"]["shelling"]["shellable"] = True
    hfr["reisner"]["disco_3"]["h"] = [1, 1, 0, 0, 0]
    hfr["eagon_reiner"]["rp2"]["campos"]["F_2"]["reg_ideal_dual"] = 3
    hfr["eagon_reiner"]["toro_7"]["campos"]["Q"]["objetivo"] = 5
    hfr["leyes"]["H_UNI_53"]["se_cumple"] = False
    hfr["leyes"]["H_UNI_54"]["se_cumple"] = False
    hfr["leyes"]["H_UNI_55"]["se_cumple"] = False
    hfr["leyes"]["H_UNI_56"]["se_cumple"] = False
    hfr["leyes"]["H_UNI_57"]["se_cumple"] = False
    bcr = copia["betti_graduados_calor_ollivier_y_rigidez"]
    bcr["betti"]["testigos"]["rp2"]["profundidad"]["F_2"] = 3
    bcr["betti"]["rp2"]["beta_4_6"]["F_2"] = 0
    bcr["calor"]["testigos"]["toro_7"]["grados"][1]["traza_green"] = "1/1"
    bcr["calor"]["testigos"]["esfera_2"]["mckean_singer"][0] = "1/1"
    bcr["ollivier"]["testigos"]["ciclo_3_frustrado"]["alfa_0"]["min"] = "0/1"
    bcr["ollivier"]["familias"]["ciclos"]["5"]["kappa_min"] = "1/2"
    bcr["ollivier"]["familias"]["simplices"]["4"]["kappa_min"] = "1/1"
    bcr["rigidez"]["marcos"]["toro_7"]["autotension"] = 0
    bcr["rigidez"]["marcos"]["icosaedro"]["rango"] = 29
    bcr["rigidez"]["ciclos"]["5"]["dof_flex"] = 0
    bcr["leyes"]["H_UNI_58"]["se_cumple"] = False
    bcr["leyes"]["H_UNI_59"]["se_cumple"] = False
    bcr["leyes"]["H_UNI_60"]["se_cumple"] = False
    bcr["leyes"]["H_UNI_61"]["se_cumple"] = False
    bcr["leyes"]["H_UNI_62"]["se_cumple"] = False
    nuc = copia["nucleo_fraccionario_obstruccion"]
    nuc["testigos"]["toro_7"]["tau"] = "2"
    nuc["testigos"]["toro_7"]["eps"] = "1/2"
    nuc["testigos"]["rp2"]["x"][0] = "1/2"
    nuc["testigos"]["dos_triangulos"]["z"]["7"] = "1"
    nuc["esqueletos"][0]["eps"] = "0"
    nuc["contraste_c3"]["eps_juego_canonico"] = "1/3"
    nuc["reparaciones"]["toro_7"]["casos"][0]["eps_despues"] = "1"
    nuc["auditoria_exhaustiva"]["propios"] = 187
    for nombre in ("H_UNI_63", "H_UNI_64", "H_UNI_65", "H_UNI_66",
                   "H_UNI_67"):
        nuc["leyes"][nombre]["se_cumple"] = False
    nuc["todas"] = False
    ine = copia["independencia_nervio_y_evasividad"]
    ine["testigos"]["toro_7"]["nervio"]["betti"]["Q"][2] = 0
    ine["testigos"]["rp2"]["f_vector"][3] = 9
    ine["testigos"]["rp2"]["fraccionario"]["chi_f"] = "7"
    ine["testigos"]["toro_7"]["evasividad"]["profundidad"] = 6
    ine["auditoria_exhaustiva"]["propios"] = 187
    for nombre in ("H_UNI_68", "H_UNI_69", "H_UNI_70", "H_UNI_71",
                   "H_UNI_72"):
        ine["leyes"][nombre]["se_cumple"] = False
    ine["todas"] = False
    odc = copia["ortogonal_dual_curvatura"]
    odc["testigos"]["esfera_2"]["ortogonal"]["grados"][0]["traza"] = 11
    odc["testigos"]["toro_7"]["hochster_dual"]["campos"]["Q"]["alta_ok"] = False
    odc["testigos"]["rp2"]["forman"]["grados"][1]["total"] = 0
    odc["testigos"]["rp2"]["sintesis"]["morse"]["vector"][1] = 0
    odc["testigos"]["toro_7"]["sintesis"]["campos"]["F2"]["lineal"] = True
    odc["controles_grafos"]["camino_4"]["defecto"] = "0"
    odc["auditoria_exhaustiva"]["propios"] = 187
    for nombre in ("H_UNI_73", "H_UNI_74", "H_UNI_75", "H_UNI_76",
                   "H_UNI_77", "H_UNI_78"):
        odc["leyes"][nombre]["se_cumple"] = False
    odc["todas"] = False
    mpk = copia["moore_penrose_k_polinomio"]
    mpk["testigos"]["esfera_2"]["moore_penrose"]["grados"][0][
        "traza_harm"] = "2"
    mpk["testigos"]["toro_7"]["moore_penrose"]["grados"][1][
        "traza_pseudoinverso"] = "0"
    mpk["testigos"]["rp2"]["k_polinomio"]["campos"]["F2"]["K"][5] = 1
    mpk["testigos"]["rp2"]["morse_reducido"]["torsion_Morse"][2] = []
    mpk["testigos"]["rp2"]["morse_reducido"]["matrices"][1][
        "matriz"][0][0] = 1
    mpk["testigos"]["ciclo_3_frustrado"]["sintesis"]["grados"][1][
        "beta"] = 0
    mpk["auditoria_exhaustiva"]["propios"] = 187
    for nombre in ("H_UNI_79", "H_UNI_80", "H_UNI_81", "H_UNI_82",
                   "H_UNI_83"):
        mpk["leyes"][nombre]["se_cumple"] = False
    mpk["todas"] = False
    mbd = copia["morse_betti_determinante_dehn"]
    mbd["testigos"]["rp2"]["morse_betti"]["campos"]["F2"]["Q"][1] = 1
    mbd["testigos"]["rp2"]["pseudo_determinante"]["grados"][1][
        "det_estrella"] = "1"
    mbd["testigos"]["toro_7"]["pseudo_determinante"]["grados"][1][
        "traza_pseudoinverso"] = "0"
    mbd["testigos"]["esfera_2"]["dehn_sommerville"]["h"][1] = 2
    mbd["testigos"]["esfera_2"]["dehn_sommerville"]["simetria"] = False
    mbd["testigos"]["triangulo_con_arista"]["dehn_sommerville"][
        "defecto_ok"] = False
    mbd["testigos"]["c3_join_c3"]["sintesis"]["grados"][0]["ok"] = False
    mbd["auditoria_exhaustiva"]["propios"] = 187
    for nombre in ("H_UNI_84", "H_UNI_85", "H_UNI_86", "H_UNI_87",
                   "H_UNI_88"):
        mbd["leyes"][nombre]["se_cumple"] = False
    mbd["todas"] = False
    rgp = copia["rigidez_grados_libertad_platonica"]
    rgp["testigos"]["icosaedro"]["rango_3d"] = 29
    rgp["barrido_2d"]["laman"] = 107
    for testigo in rgp["barrido_2d"]["testigos_2d"]:
        if testigo["nombre"] == "K33_conica":
            testigo["rango"] = 9
    rgp["geometria"]["aurea"]["cociente_aristas2"] = "2"
    rgp["geometria"]["identidades"]["norma_phi"] = "1"
    rgp["fronteras"]["icosaedro"]["h"][1] = 8
    rgp["leyes"]["H_UNI_90"]["refuerzos"]["cubo"]["rango"] = 17
    rgp["leyes"]["H_UNI_92"]["triangulaciones"]["icosaedro"]["h"][1] = 8
    for nombre in ("H_UNI_89", "H_UNI_90", "H_UNI_91", "H_UNI_92",
                   "H_UNI_93"):
        rgp["leyes"][nombre]["se_cumple"] = False
    rgp["todas"] = False
    lrc = copia["laplaciano_rigidez_cauchy_dualidad"]
    lrc["laplaciano"]["cubo"]["nucleo"] = 11
    lrc["laplaciano"]["icosaedro"]["rango_laplaciano"] = 29
    lrc["laplaciano"]["dodecaedro"]["modos_internos"][0][0] = "0"
    lrc["cauchy_dehn"]["tetraedro"]["caida"] = 2
    lrc["cauchy_dehn"]["octaedro"]["mecanismo"] = []
    lrc["k33"]["conica"]["grados_internos_3d"] = 3
    lrc["gram"]["icosaedro"]["cosenos"][0] = "-1/3"
    lrc["dualidad"]["cubo"]["aristas_dual"] = 8
    lrc["leyes"]["H_UNI_94"]["detalle"]["cubo"]["nucleo"] = 11
    lrc["leyes"]["H_UNI_97"]["modos_totales"] = 29
    for nombre in ("H_UNI_94", "H_UNI_95", "H_UNI_96", "H_UNI_97"):
        lrc["leyes"][nombre]["se_cumple"] = False
    lrc["todas"] = False
    mcp = copia["maxwell_calladine_prestress"]
    mcp["maxwell"]["k33_conica"]["grados_internos"] = 3
    mcp["maxwell"]["k5"]["autotensiones"] = 0
    mcp["tensiones"]["k6"]["rangos"] = [1, 1, 1]
    mcp["tensiones"]["k33_conica"]["cota_rango"] = 2
    mcp["gale"]["inercia"] = [2, 0, 3]
    mcp["prestress"]["k6"]["traza"] = "36"
    mcp["prestress"]["conica"]["inercias"] = [[2, 0, 4]]
    for nombre in ("H_UNI_98", "H_UNI_99", "H_UNI_100", "H_UNI_101",
                   "H_UNI_102"):
        mcp["leyes"][nombre]["se_cumple"] = False
    mcp["todas"] = False
    r4d = copia["rigidez_4d_simetria_no_psd"]
    r4d["maxwell"]["dieciseis_celdas"]["rango"] = 23
    r4d["maxwell"]["teseracto"]["grados_internos"] = 21
    r4d["tensiones"]["veinticuatro_celdas"]["rangos"] = [10] * 10
    r4d["tensiones"]["dieciseis_celdas"]["cota_rango"] = 2
    r4d["simetria"]["veinticuatro_celdas"]["trivial"] = 1
    r4d["no_psd"]["sin_psd"] = False
    r4d["no_psd"]["contraste"]["inercia"] = [3, 0, 3]
    for nombre in ("H_UNI_103", "H_UNI_104", "H_UNI_105",
                   "H_UNI_106", "H_UNI_107"):
        r4d["leyes"][nombre]["se_cumple"] = False
    r4d["todas"] = False
    ape = copia["atlas_prestress_estructural"]
    ape["codim2"]["d4"]["norma_cuadrado"] = "18"
    ape["bisagra"]["pares"]["2,3"]["grados_internos"] = 1
    ape["k6_espectral"]["rango"] = 3
    ape["conica"]["saturacion"]["inercia"] = [3, 0, 3]
    ape["escalera"]["grados_internos"] = [3, 3, 3]
    ape["mecanismos"]["dodecaedro_refuerzo_sin_arista"][
        "vertices_moviles"] = 0
    for nombre in ("H_UNI_108", "H_UNI_109", "H_UNI_110", "H_UNI_111",
                   "H_UNI_112", "H_UNI_113"):
        ape["leyes"][nombre]["se_cumple"] = False
    ape["todas"] = False
    est = copia["estratos_gauge_afin"]
    est["afin"]["k5"]["rango"] = 10
    est["soporte"]["base"]["moviles"] = list(range(20))
    est["escalar"]["casos"]["k5"]["tau"] = ["5"]
    est["gauge"]["escala"]["k6"]["rango_invariante"] = False
    est["gauge"]["censo"]["automorfismos"] = 35
    est["rango_uno"]["k6"]["direcciones"] = 4
    est["h5"]["base"]["rango"] = 12
    for nombre in ("H_UNI_114", "H_UNI_115", "H_UNI_116", "H_UNI_117",
                   "H_UNI_118", "H_UNI_119"):
        est["leyes"][nombre]["se_cumple"] = False
    est["todas"] = False
    gv = copia["gale_veronese"]
    gv["fusion"]["4"]["rango_fusionado"] = 2
    gv["veronese"]["beta_5"]["s_veronese"] = 4
    gv["puente"]["veinticuatro_celdas"]["rango_rigidez"] = 85
    gv["invariancia"]["beta_4"]["invariante"] = False
    gv["rango_uno"]["veinticuatro_celdas"]["clique_maximo"] = 4
    for nombre in ("H_UNI_120", "H_UNI_121", "H_UNI_122", "H_UNI_123",
                   "H_UNI_124"):
        gv["leyes"][nombre]["se_cumple"] = False
    gv["todas"] = False
    gac = copia["gale_afin_circuitos"]
    gac["forma_gale"]["censo_total"] = 755
    gac["circuitos"]["censo"]["4"] = 4
    gac["diamante"]["fallos"] = 1
    for nombre in ("H_UNI_125", "H_UNI_126", "H_UNI_127", "H_UNI_128",
                   "H_UNI_129", "H_UNI_130", "H_UNI_131", "H_UNI_132",
                   "H_UNI_133", "H_UNI_134"):
        gac["leyes"][nombre]["se_cumple"] = False
    gac["todas"] = False
    scc = copia["sesenta_celdas_y_cables"]
    scc["cota_universal"]["casos"]["k4_r2"]["rankR"] = 4
    scc["sesenta_celdas"]["rango_exacto"] = 469
    scc["sesenta_celdas"]["s"] = 251
    scc["cables"]["certificados"]["k4_r2"]["s"] = 1
    for nombre in ("H_UNI_135", "H_UNI_136", "H_UNI_137"):
        scc["leyes"][nombre]["se_cumple"] = False
    scc["todas"] = False
    pm = copia["puente_matroidal"]
    pm["complejos_canonicos"]["casos"]["4"]["h_vector"] = [1, 0, 1, 1]
    pm["dualidad_matroidal"]["refutacion"]["coinciden"] = True
    pm["rp2_no_matroidal"]["datos"]["campos"]["F_2"][
        "cohen_macaulay"] = True
    pm["doble_banana"]["datos"]["rango_rigidez"] = 18
    pm["doble_banana"]["datos"]["s"] = 0
    for nombre in ("H_UNI_138", "H_UNI_139", "H_UNI_140", "H_UNI_141"):
        pm["leyes"][nombre]["se_cumple"] = False
    pm["todas"] = False
    ri = copia["representacion_icosiana"]
    ri["grupo_binario_icosaedrico"]["tamanos"][0] = 2
    ri["grafo_cayley"]["aristas"] = 719
    ri["autotensiones"]["grado"] = 251
    ri["autotensiones"]["norma"] = 535
    ri["raices_e8"]["det_gram"] = 255
    ri["raices_e8"]["indice"] = 32
    for nombre in ("H_UNI_142", "H_UNI_143", "H_UNI_144"):
        ri["leyes"][nombre]["se_cumple"] = False
    ri["todas"] = False
    ie = copia["icosianos_e8"]
    ie["serie_theta"]["raices"] = 239
    ie["serie_theta"]["indice"] = 32
    ie["serie_theta"]["clases_por_nivel"] = [8, 8, 8, 9]
    ie["celdas_combinatorias"]["f_vector"] = [120, 720, 1200, 601]
    ie["celdas_combinatorias"]["euler"] = 1
    ie["grupo_simetria"]["orden"] = 7200
    ie["grupo_simetria"]["imagen"] = 3600
    for nombre in ("H_UNI_145", "H_UNI_146", "H_UNI_147"):
        ie["leyes"][nombre]["se_cumple"] = False
    ie["todas"] = False
    return sellar(copia)


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="puente.py",
        description="Puente unificado de obstrucciones de frontera (v%s)."
                    % __version__,
    )
    parser.add_argument("--self-test", action="store_true",
                        help="prueba las seis lentes, la torre, la persistencia, la dualidad, los joins, la homologia entera, Stanley-Reisner/Morse, Hochster/Morse/copa, Auslander-Terai/colapso/UCT, BEH/Gorenstein/Hodge, Kirchhoff/Froberg/Macaulay, Hodge/Forman/Reisner, Betti/calor/Ollivier/rigidez, el nucleo fraccionario, independencia/nervio/evasividad, ortogonal/dual/curvatura Moore-Penrose/polinomio-K/Morse-Betti/Dehn-Sommerville, rigidez/Laman/geometria platonica y Laplaciano de rigidez/Cauchy-Dehn/dualidad polar y Maxwell-Calladine/autotensiones/prestress, rigidez 4D/simetria/no-PSD atlas estructural del prestress, estratos afin/escalar/gauge, dualidad de Gale-Veronese, capa afin/Gale/circuitos cierre de las 600-celdas, cota universal y cables, puente matroidal/doble banana, representacion icosiana/raices de E8, serie theta icosiana/W(H4) y clases por norma/acoplamiento con la paridad")
    parser.add_argument("--generar", nargs="?", const=NOMBRE_POR_DEFECTO,
                        default=None, metavar="RUTA",
                        help="genera el recibo sellado (por defecto %s)"
                             % NOMBRE_POR_DEFECTO)
    parser.add_argument("--verificar", nargs="?", const=NOMBRE_POR_DEFECTO,
                        default=None, metavar="RUTA",
                        help="verifica sello, estructura y recomputo")
    parser.add_argument("--estado", nargs="?", const=NOMBRE_ESTADO,
                        default=None, metavar="RUTA",
                        help="genera el indice progresivo (por defecto %s)"
                             % NOMBRE_ESTADO)
    parser.add_argument("--mutacion", action="store_true",
                        help="prueba que una mutacion del recibo se rechaza (RC 1)")
    args = parser.parse_args(argv)

    if args.self_test:
        resultado = self_test()
        print("self-test: %s (%d comprobaciones)"
              % ("OK" if resultado["ok"] else "FALLO", resultado["total"]))
        for c in resultado["comprobaciones"]:
            if not c["se_cumple"]:
                print("  FALLA: %s" % (c["comprobacion"],))
        return 0 if resultado["ok"] else 1

    if args.estado is not None and args.generar is None \
            and args.verificar is None:
        indice, ruta = generar_estado(_ruta(args.estado))
        print("estado generado: %s" % (ruta,))
        print("leyes: %d" % (len(indice["leyes"]),))
        return 0

    if args.generar is not None and args.verificar is None:
        recibo, ruta = generar(_ruta(args.generar))
        print("recibo generado: %s" % (ruta,))
        print("sha256: %s" % (recibo["sha256"],))
        return 0

    if args.verificar is not None:
        ruta = _ruta(args.verificar)
        if not os.path.exists(ruta):
            print("no existe el recibo: %s" % (ruta,))
            return 1
        recibo = leer(ruta)
        resultado = verificar(recibo, recalcular=True)
        print(_resumen_verificacion(resultado))
        return 0 if resultado["ok"] else 1

    if args.mutacion:
        recibo = construir_recibo(cache=False)
        mutado = _mutar(recibo)
        resultado = verificar(mutado, recalcular=True)
        detectada = not resultado["ok"]
        print("mutacion: %s" % ("detectada" if detectada else "NO detectada"))
        if not resultado["estructura"]["ok"]:
            print("  fallo adicional de estructura")
        if "recomputo" in resultado and not resultado["recomputo"]["ok"]:
            print("  recomputo: %s != %s"
                  % (resultado["recomputo"]["sha256_recomputado"],
                     resultado["recomputo"]["sha256_declarado"]))
        return 1 if detectada else 0

    parser.print_help()
    return 0


if __name__ == "__main__":
    sys.exit(main())
