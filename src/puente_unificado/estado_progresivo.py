"""Indice progresivo del corpus (``v0.27.0``, ``H_UNI_134``).

El indice ``ESTADO_PROGRESIVO_PUENTE.json`` publica, de forma determinista,
la lista de versiones ``v0.1.0``-``v0.27.0``, la lista completa de leyes
``H_UNI_1``-``H_UNI_134``, el reparto de leyes por version y los conteos e
invariantes clave del corpus.  Se construye desde el recibo (solo nombres y
estructura, nunca valores de sello) y no contiene ``float``, red, reloj ni
rutas absolutas.
"""

from . import __version__

ESQUEMA = "ESTADO_PROGRESIVO_PUENTE"
VERSIONES = tuple("v0.%d.0" % i for i in range(1, 28))
LEYES = tuple("H_UNI_%d" % i for i in range(1, 135))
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
}

#: Invariantes exactos del bloque ``v0.27.0`` (constantes del corpus).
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
    "bloque_ultimo": "gale_afin_circuitos",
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
