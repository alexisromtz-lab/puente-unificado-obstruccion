"""Indice progresivo del corpus (``v0.43.0``, ``H_UNI_175``-``H_UNI_176``).

El indice ``ESTADO_PROGRESIVO_PUENTE.json`` publica, de forma determinista,
la lista de versiones ``v0.1.0``-``v0.43.0``, la lista completa de leyes
``H_UNI_1``-``H_UNI_176``, el reparto de leyes por version y los conteos e
invariantes clave del corpus.  Se construye desde el recibo (solo nombres y
estructura, nunca valores de sello) y no contiene ``float``, red, reloj ni
rutas absolutas.
"""

from . import __version__

ESQUEMA = "ESTADO_PROGRESIVO_PUENTE"
VERSIONES = tuple("v0.%d.0" % i for i in range(1, 44))
LEYES = tuple("H_UNI_%d" % i for i in range(1, 177))
FUNDACIONALES = tuple("H_UNI_%d" % i for i in range(1, 5))

#: Reparto aditivo: version -> claves de primer nivel del recibo.
BLOQUES = {
    "v0.1.0": ("instancias",),
    "v0.2.0": ("orden_superior",),
    "v0.3.0": ("torre_obstruccion",),
    "v0.4.0": ("persistencia_consistencia",),
    "v0.5.0": ("dualidad_alexander",),
    "v0.6.0": ("joins_y_reparacion_secuencial",),
    "v0.7.0": ("torsion_y_h_vector_dual",),
    "v0.8.0": ("cohomologia_uct_y_h_algebra",),
    "v0.9.0": ("stanley_reisner_y_morse",),
    "v0.10.0": ("hochster_morse_complejo_y_ls",),
    "v0.11.0": ("auslander_terai_uct_y_colapso",),
    "v0.12.0": ("beh_gorenstein_y_hodge_combinatorio",),
    "v0.13.0": ("kirchhoff_froberg_y_macaulay",),
    "v0.14.0": ("hodge_forman_reisner",),
    "v0.15.0": ("betti_graduados_calor_ollivier_y_rigidez",),
    "v0.16.0": ("nucleo_fraccionario_obstruccion",),
    "v0.17.0": ("independencia_nervio_y_evasividad",),
    "v0.18.0": ("ortogonal_dual_curvatura",),
    "v0.19.0": ("moore_penrose_k_polinomio",),
    "v0.20.0": ("morse_betti_determinante_dehn",),
    "v0.21.0": ("rigidez_grados_libertad_platonica",),
    "v0.22.0": ("laplaciano_rigidez_cauchy_dualidad",),
    "v0.23.0": ("maxwell_calladine_prestress",),
    "v0.24.0": ("rigidez_4d_simetria_no_psd",
                "atlas_prestress_estructural"),
    "v0.25.0": ("estratos_gauge_afin",),
    "v0.26.0": ("gale_veronese",),
    "v0.27.0": ("gale_afin_circuitos",),
    "v0.28.0": ("sesenta_celdas_y_cables",),
    "v0.29.0": ("puente_matroidal",),
    "v0.30.0": ("representacion_icosiana",),
    "v0.31.0": ("icosianos_e8",),
    "v0.32.0": ("clases_por_norma",),
    "v0.33.0": ("galois_icosiano",),
    "v0.34.0": ("polarizacion_galois",),
    "v0.35.0": ("modulo_2t_cosets",),
    "v0.36.0": ("teorema_polarizacion_galois",),
    "v0.37.0": ("capas_galois_600",),
    "v0.38.0": ("descenso_galois",),
    "v0.39.0": ("conexion_galois",),
    "v0.40.0": ("conexion_coordenada",),
    "v0.41.0": ("marcos_d4",),
    "v0.42.0": ("accion_galois_celdas",),
    "v0.43.0": ("trialidad_cosets",),
}

#: Invariantes exactos del bloque ``v0.28.0`` (constantes del corpus).
INVARIANTES = {
    "aritmetica": "int, Fraction y Q(sqrt 5); sin float, red ni reloj",
    "casos_afines": 5,
    "automorfismos_k33": 36,
    "censo_menores": {"17": 16, "35": 20},
    "direcciones_aisladas_k6": 3,
    "familias_rango_uno_k6": 1,
    "variantes_h5": 3,
    "casos_fusion": 7,
    "casos_veronese": 7,
    "casos_puente": 6,
    "s_dieciseis_celdas": 2,
    "s_veinticuatro_celdas": 10,
    "clique_veinticuatro_celdas": 3,
    "censo_psi_octaedro": 27,
    "censo_psi_rejilla": 729,
    "soportes_octaedro": {"4": 3, "6": 1},
    "pares_k5_contraejemplo": 15,
    "psi_definidas_positivas_k6": 10,
    "psi_todas_negativas_k6": 0,
    "clases_afines_bisagra": 4,
    "pares_separados_bisagra": 6,
    "grado_estrella_pentagonal": 4,
    "casos_dualidad": 14,
    "casos_diamante": 22,
    "fallos_diamante": 0,
    "transformadas_proyectivas": 12,
    "casos_defecto_afin": 17,
    "casos_pegado_vertice": 9,
    "espejo_dual_refutado": {"16_celdas": 2, "8_celdas_dof": 22,
                             "24_celdas_s": 10, "24_celdas_dof": 0},
    "rango_600": 470,
    "s_600": 250,
    "dim_W_600": 115,
    "dim_W_antipodal_600": 55,
    "casos_cota_universal": 10,
    "igualdades_cota_universal": 7,
    "degenerados_cota_universal": 2,
    "casos_cables_universal": 11,
    "simplejos_negativos": 3,
    "casos_uniformes": 5,
    "desplazamientos_alexander": 25,
    "casos_tutte": 6,
    "rp2_vertices": 6,
    "rp2_aristas": 15,
    "rp2_triangulos": 10,
    "banana_vertices": 8,
    "banana_aristas": 18,
    "banana_rango": 17,
    "banana_s": 1,
    "elementos_2I": 120,
    "clases_2I": 9,
    "tamanos_clases_2I": [1, 1, 20, 30, 12, 12, 20, 12, 12],
    "ordenes_clases_2I": [1, 2, 3, 4, 5, 5, 6, 10, 10],
    "generadores_cayley": 12,
    "orbitas_aristas_600": 6,
    "irreps_2I": 9,
    "suma_cuadrados_irreps_2I": 120,
    "multiplicidades_autotensiones_2I": [5, 6, 7, 8, 10, 4, 6, 8, 12],
    "dim_autotensiones_2I": 250,
    "norma_autotensiones_2I": 534,
    "plegado_antipodal_2I": [126, 124],
    "rango_filas_virtual_2I": 470,
    "raices_e8": 240,
    "det_gram_e8_doblada": 256,
    "indice_e8_z8": 16,
    "raices_icosianas_e8": 240,
    "clases_cociente_e8": 16,
    "clases_por_nivel_theta": [8, 8, 8, 8],
    "niveles_theta": [4, 8, 12, 16],
    "serie_r8": [1136, 9328, 31808, 74864],
    "f_vector_600": [120, 720, 1200, 600],
    "euler_600": 0,
    "celdas_por_arista_600": 5,
    "orden_W_H4": 14400,
    "imagen_W_H4_unidades": 7200,
    "nucleo_W_H4": 2,
    "exponentes_H4": [1, 11, 19, 29],
    "puntos_bola_theta": 306049,
    "clases_por_norma": 16,
    "subgrupo_clases_par": 8,
    "indice_subgrupo_clases": 2,
    "cota_clases_por_norma": 96,
    "puntos_cota_clases_por_norma": 353210705,
    "theta_e8_nivel_20": 30240,
    "b_nivel_20": 16128,
    "r8_nivel_20": 143136,
    "galois_indice_sigma_l": 16,
    "galois_det_gram_sigma_l": 256,
    "galois_raices_sigma_l": 240,
    "galois_dim_interseccion": 2,
    "galois_dim_suma": 6,
    "galois_indice_interseccion": 64,
    "galois_indice_suma": 4,
    "galois_orden_pegado": 16,
    "galois_cota": 20,
    "galois_theta_interseccion_nivel_4": 48,
    "pg_l_plus_norma4": 24,
    "pg_l_minus_norma_minima": 20,
    "pg_indice_lint_plus_minus": 16,
    "pg_minimos_interseccion": 48,
    "pg_minimos_fijos": 24,
    "pg_minimos_mixtos": 24,
    "pg_q_ceros": 10,
    "pg_q_unos": 6,
    "pg_arf": 0,
    "pg_orden_2t": 24,
    "pg_orbitas_240": 10,
    "mtc_det_d4": 64,
    "mtc_raices_d4": 24,
    "mtc_l_plus_det_matriz": -1,
    "mtc_o_mix_det_matriz": 1,
    "mtc_pares_adyacentes": 96,
    "mtc_pares_ortogonales": 72,
    "mtc_pares_opuestos": 96,
    "mtc_pares_antipodales": 12,
    "mtc_minimos": 48,
    "mtc_fijos": 24,
    "mtc_mixtos": 24,
    "mtc_orden_q8": 8,
    "mtc_cosets_q8": 3,
    "mtc_orbitas_q8": 8,
    "mtc_bloques": 10,
    "mtc_columnas_incidencia": [24, 32, 32, 32],
    "mtc_estabilizador": 24,
    "tpg_suma_det": 16,
    "tpg_suma_raices_norma2": 48,
    "tpg_suma_det_matriz": 1,
    "tpg_interseccion_det": 4096,
    "tpg_interseccion_raices_norma4": 48,
    "tpg_interseccion_det_matriz": 1,
    "tpg_ortogonales_cruzados": 576,
    "tpg_indice_suma_L": 4,
    "tpg_indice_L_interseccion": 4,
    "tpg_indice_suma_interseccion": 16,
    "tpg_indice_interseccion_2suma": 16,
    "tpg_cociente_triality": 4,
    "tpg_cosets_no_triviales": [64, 64, 64],
    "tpg_refinamiento": [32, 32],
    "tpg_celdas_24": 10,
    "tpg_bloques_por_capa": 5,
    "tpg_f_vector_24": [24, 96, 96, 24],
    "cg6_capa4": 120,
    "cg6_capa8": 120,
    "cg6_o_fix": 24,
    "cg6_o_mix": 24,
    "cg6_bloques_2I": 5,
    "cg6_bloques_phi2I": 5,
    "cg6_sigma_imagenes_2I": 24,
    "cg6_octaedros": 120,
    "cg6_cruce_total": 24,
    "cg6_cruce_reparto": [6, 6, 6, 6],
    "cg6_testigo_1": 240,
    "cg6_testigo_2": 240,
    "dg_forma_plus": 1,
    "dg_forma_minus": 5,
    "dg_l_plus_det": 64,
    "dg_l_minus_det": 40000,
    "dg_l_minus_min": 20,
    "dg_l_minus_raices": 0,
    "dg_det_ratio": 625,
    "dg_min_ratio": 5,
    "dg_indice_L_sum": 64,
    "dg_indice_inter_sum": 16,
    "dg_indice_suma_sum": 256,
    "dg_covol_plus_minus": 1024,
    "cg_det_K": 4,
    "cg_det_G8": 1048576,
    "cg_log2_det_G8": 20,
    "cg_covol_plus_minus": 1024,
    "cg_indice_L_sum": 64,
    "cg_indice_inter_plusminus": 16,
    "cg_dim_imagen_F2": 4,
    "cg_pares_16_0": 24,
    "cg_pares_6_10": 96,
    "cg_pares_14_10": 96,
    "cg_pares_4_20": 24,
    "cg_suma_16": 120,
    "cg_suma_24": 120,
    "cg_raices_en_int": 48,
    "cg_phi2_min": 8,
    "cg_testigos_suma_24": 120,
    "cc_lambda_soluciones": 3,
    "cc_lambda_enteras": 2,
    "cc_lambda_unica_no_trivial": -2,
    "cc_factor_menos_2": 5,
    "cc_paso_suma_L": 4,
    "cc_paso_L_inter": 4,
    "cc_paso_inter_plusminus": 16,
    "cc_acum_L": 64,
    "cc_acum_suma": 256,
    "cc_clase_2T": 24,
    "cc_clase_2I_2T": 96,
    "cc_clase_phi_entra": 24,
    "cc_clase_phi_sale": 96,
    "cc_phi2_norma": 8,
    "md_celdas": 10,
    "md_marcos": 5,
    "md_raices_marco": 48,
    "md_censo_marco": {"-4": 24, "-2": 192, "0": 720, "2": 192},
    "md_clase_capa4": {"4,0,0": 1, "2,2,-1": 4},
    "md_clase_capa8": {"0,4,0": 1, "2,2,1": 4},
    "md_phi_2I": 120,
    "md_phi2_2I": 120,
    "md_phi2_norma": 8,
    "md_union_phi_phi2": 240,
    "md_P_det": 8,
    "md_P_gram_det": 64,
    "md_P_plus_P_covol": 64,
    "md_L_plus_menos_covol": 1024,
    "md_indice_suma_interseccion": 16,
    "md_orden_mod2_phi": 3,
    "md_orbitas_F2_8": 86,
    "agc_raices_comunes": 48,
    "agc_sigma_2I_en_L": 24,
    "agc_sigma_phi2I_en_L": 24,
    "agc_interseccion_2I_sigma2I": 24,
    "agc_celdas_fuera_L": 8,
    "agc_celdas_setwise": 1,
    "agc_I_menos_phi": 120,
    "agc_I_menos_phi_interseccion": 24,
    "agc_raices_en_PP": 48,
    "agc_clases_P_2P": 12,
    "agc_orbitas_2T": 12,
    "agc_clases_frame0": 24,
    "agc_vectores_phi2_2T": 24,
    "agc_norma8_phi2": 120,
    "agc_clases_mod_2_P_2P": 256,
    "agc_cosets": [48, 64, 64, 64],
    "tc_cosets": 4,
    "tc_tamanos": [48, 64, 64, 64],
    "tc_phi_fija_trivial": 1,
    "tc_phi_ciclo": 3,
    "tc_capa4": 5,
    "tc_capa8": 5,
    "tc_capa8_raices": 0,
    "tc_conjugacion_coinciden": 24,
    "tc_conjugacion_discrepan": 96,
    "tc_P_2P": 24,
    "tc_2P_P": 24,
    "tc_2P_2P": 0,
    "tc_P_P": 48,
    "tc_sigma_trivial_en_L": 48,
    "tc_sigma_no_triviales_en_L": 0,
    "tc_sigma_cosets_fuera": 3,
    "bloque_ultimo": "trialidad_cosets",
}


def _numero(nombre):
    return int(nombre.rsplit("_", 1)[1])


def _leyes_de(recibo, clave):
    bloque = recibo.get(clave) if isinstance(recibo, dict) else None
    if not isinstance(bloque, dict):
        return []
    leyes = bloque.get("leyes")
    if not isinstance(leyes, dict):
        return []
    return sorted((n for n in leyes if isinstance(n, str)
                   and n.startswith("H_UNI_")), key=_numero)


def estructura():
    """Parte del indice independiente del recibo (conteos y listas)."""
    total = len(LEYES)
    fundacionales = len(FUNDACIONALES)
    return {
        "esquema": ESQUEMA,
        "version": __version__,
        "versiones": list(VERSIONES),
        "leyes": list(LEYES),
        "fundacionales": list(FUNDACIONALES),
        "conteos": {
            "versiones": len(VERSIONES),
            "leyes": total,
            "fundacionales": fundacionales,
            "teoremas": total - fundacionales,
            "bloques_aditivos": sum(len(v) for v in BLOQUES.values()),
        },
    }


def estado_progresivo(recibo):
    """Construye el indice completo a partir del recibo ensamblado."""
    por_version = {}
    bloques = {}
    for version, claves in BLOQUES.items():
        bloques[version] = list(claves)
        if version == "v0.1.0":
            por_version[version] = list(FUNDACIONALES)
            continue
        leyes = []
        for clave in claves:
            leyes.extend(_leyes_de(recibo, clave))
        por_version[version] = leyes
    todas = [ley for lista in por_version.values() for ley in lista]
    sin_duplicados = len(todas) == len(set(todas))
    sin_huecos = sorted(set(todas), key=_numero) == list(LEYES)
    indice = estructura()
    indice["bloques"] = bloques
    indice["leyes_por_version"] = por_version
    indice["conteos"]["leyes_verificadas"] = len(todas)
    indice["conteos"]["sin_duplicados"] = sin_duplicados
    indice["conteos"]["sin_huecos"] = sin_huecos
    indice["invariantes"] = dict(INVARIANTES)
    return indice


__all__ = [
    "ESQUEMA",
    "VERSIONES",
    "LEYES",
    "FUNDACIONALES",
    "BLOQUES",
    "INVARIANTES",
    "estructura",
    "estado_progresivo",
]
