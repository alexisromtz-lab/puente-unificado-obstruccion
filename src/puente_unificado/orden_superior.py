"""Capa de obstrucciones de orden superior (v0.2.0).

La familia de ``v0.1.0`` mide una obstruccion **primaria**: una clase de
``H^1`` sobre ``F_2``.  Aqui se anaden testigos donde la obstruccion no es
una clase primaria sino una **interaccion de orden superior**:

* ``RP^2``: aciclico sobre ``Q`` pero con una clase ``alpha`` cuyo cuadrado
  ``alpha ^ alpha`` es no nulo sobre ``F_2`` (torsion 2, secundaria).
* Par de **Borromeo**: los tres productos por pares son exactos, pero el
  producto de Massey ``<a,b,c>`` es no nulo (enlace triple).
* **Hipergrafo ternario** ``J - I``: todo subconjunto propio de las cuatro
  restricciones ternarias es entero-consistente, pero el sistema completo
  tiene torsion ``Z/3``.

Sobre estos testigos se formulan tres leyes cruzadas nuevas
(``H_UNI_5``-``H_UNI_7``) que conectan nulidad entera, algebra booleana,
juegos cooperativos y control.  Todo es determinista y exacto.
"""

from fractions import Fraction

from . import algebra_fp, cohomologia_stokes, frontera_entera, juegos_kkt
from .exacto import resolver_entero, resolver_fracciones, resolver_mod_p
from .sistema import familia, hipergrafo_ternario, juego_capacidad


TESTIGOS_ORDEN_SUPERIOR = (
    "ciclo_3_frustrado",
    "ciclo_4_consistente",
    "arbol_abierto",
    "hipergrafo_ternario",
)


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------

def _instancia_testigo(clave):
    if clave == "hipergrafo_ternario":
        return hipergrafo_ternario()
    return familia()[clave]


def _juego_capacidad_testigo(clave):
    """Juego de mayoria ponderada que acompana a cada testigo.

    Para la familia canonica es el juego ya usado en ``v0.1.0``.  Para el
    hipergrafo ternario se usa ``(1,1,1,1; 3)``: una coalicion gana cuando
    contiene una terna, es decir, cuando ``|S| >= 3``.  Es la lectura
    cooperativa minima que distingue las ternas de los pares.
    """
    if clave == "hipergrafo_ternario":
        return {
            "jugadores": 4,
            "pesos": (1, 1, 1, 1),
            "cuota": 3,
            "descripcion": (
                "Mayoria (1,1,1,1; 3): gana toda coalicion que contenga una "
                "terna; detecta la obstruccion de orden ternario."
            ),
        }
    return juego_capacidad(clave)


def _flags_nulidad(instancia):
    """Cuatro lecturas de consistencia de ``A x = b``, todas exactas."""
    A = instancia.matriz_paridad()
    b = instancia.vector_b()
    racional = resolver_fracciones(A, b)[0] is not None
    entera = resolver_entero(A, b) is not None
    mod2 = resolver_mod_p(A, b, 2)["consistente"]
    mod101 = resolver_mod_p(A, b, 101)["consistente"]
    certificado = algebra_fp.certificado_nullstellensatz(instancia, 101)
    booleana = not certificado["existe"]
    return {
        "consistente_racional": racional,
        "consistente_entera": entera,
        "consistente_mod2": mod2,
        "consistente_mod101": mod101,
        "booleana_satisfacible": booleana,
        # La obstruccion es la negacion de la consistencia.
        "obstruccion_entera": not entera,
        "obstruccion_booleana": not booleana,
    }


def _distancia2(a, b):
    return sum((Fraction(x) - Fraction(y)) ** 2 for x, y in zip(a, b))


# ---------------------------------------------------------------------------
# H_UNI_5: nulidad unificada (con testigo secundario mod 2)
# ---------------------------------------------------------------------------

def ley_nulidad_unificada():
    testigos = {}
    for clave in TESTIGOS_ORDEN_SUPERIOR:
        instancia = _instancia_testigo(clave)
        flags = _flags_nulidad(instancia)
        juego = _juego_capacidad_testigo(clave)
        eps = juegos_kkt.least_core(juego)["eps"]
        flags.update({
            "eps_least_core": eps,
            "obstruccion_juego": bool(eps is not None and eps > 0),
        })
        # Las tres lecturas refinadas deben coincidir.
        refinadas = {
            flags["obstruccion_entera"],
            flags["obstruccion_booleana"],
            flags["obstruccion_juego"],
        }
        flags["refinadas_coinciden"] = len(refinadas) == 1
        # La lectura mod 2 puede no ver una torsion impar.
        flags["mod2_ve_obstruccion"] = not flags["consistente_mod2"]
        testigos[clave] = flags

    acuerdo = all(t["refinadas_coinciden"] for t in testigos.values())
    secundarios = [
        clave for clave, t in testigos.items()
        if t["obstruccion_entera"] and not t["mod2_ve_obstruccion"]
    ]
    mod2_acompana = all(
        t["mod2_ve_obstruccion"] == t["obstruccion_entera"]
        for clave, t in testigos.items() if clave not in secundarios
    )
    return {
        "nombre": "H_UNI_5",
        "ley": (
            "Nulidad unificada: la obstruccion entera, la insatisfacibilidad "
            "booleana y el precio del least core (eps* > 0) coinciden en "
            "todos los testigos.  La cohomologia mod 2 acompana salvo en el "
            "testigo secundario, cuya torsion Z/3 es invisible a mod 2."
        ),
        "testigos": testigos,
        "refinadas_coinciden": acuerdo,
        "mod2_acompana_salvo_secundario": mod2_acompana,
        "testigos_secundarios": secundarios,
        "secundario_esperado": ["hipergrafo_ternario"],
        "se_cumple": (
            acuerdo
            and mod2_acompana
            and secundarios == ["hipergrafo_ternario"]
        ),
    }


# ---------------------------------------------------------------------------
# H_UNI_6: orden de Mobius / Harsanyi de la interaccion
# ---------------------------------------------------------------------------

def ley_orden_interaccion():
    testigos = {}
    for clave in TESTIGOS_ORDEN_SUPERIOR:
        instancia = _instancia_testigo(clave)
        juego = juegos_kkt.juego_consistencia(instancia)
        dividendo = juegos_kkt.dividendos_harsanyi(juego)
        orden = dividendo["orden_interaccion"]
        soporte = dividendo["soporte"]
        grados = sorted({bin(S).count("1") for S in soporte})
        # Un detector limpio solo tiene dividendo constante (grado 0) y,
        # si hay obstruction, el grado maximo; los intermedios se anulan.
        intermedios = [g for g in grados if 0 < g < orden]
        testigos[clave] = {
            "orden_interaccion": orden,
            "grados_soporte": grados,
            "dividendos_intermedios_nulos": not intermedios,
            "soporte": {str(S): v for S, v in sorted(soporte.items())},
            "tabla": {str(S): v for S, v in sorted(juego["tabla"].items())},
            "constante": orden == 0,
        }
    obstruidos = [
        clave for clave, t in testigos.items() if not t["constante"]
    ]
    # En los testigos obstruidos el dividendo vive en el grado maximo, que
    # es el numero de piezas acopladas (3 en C_3, 4 en el hipergrafo).
    orden_maximo = all(
        testigos[clave]["orden_interaccion"] == familia()[clave].vertices
        if clave != "hipergrafo_ternario"
        else testigos[clave]["orden_interaccion"]
        == hipergrafo_ternario().vertices
        for clave in obstruidos
    )
    intermedios_nulos = all(
        t["dividendos_intermedios_nulos"] for t in testigos.values()
    )
    borromeo = cohomologia_stokes.validar_borromeo()
    return {
        "nombre": "H_UNI_6",
        "ley": (
            "El orden de la obstruccion es el mayor grado con dividendo de "
            "Harsanyi no nulo; los grados intermedios se anulan.  Un testigo "
            "consistente da un juego constante (orden 0); uno obstruido da "
            "un unico dividendo en el grado maximo."
        ),
        "testigos": testigos,
        "obstruidos": obstruidos,
        "intermedios_nulos": intermedios_nulos,
        "orden_igual_numero_de_piezas": orden_maximo,
        "analogia_massey": {
            "borromeo_piezas": 3,
            "borromeo_grado_massey": borromeo["massey"]["grado"],
            "borromeo_massey_no_nulo": borromeo["massey"]["no_nulo"],
            "lectura": (
                "El par de Borromeo realiza la misma ley en cohomologia: tres "
                "piezas acopladas producen una clase secundaria de grado 2."
            ),
        },
        "se_cumple": intermedios_nulos and orden_maximo and borromeo[
            "massey"]["no_nulo"],
    }


# ---------------------------------------------------------------------------
# H_UNI_7: dualidad de Bondareva-KKT y descomposicion pitagorica
# ---------------------------------------------------------------------------

def ley_bondareva_kkt():
    testigos = {}
    for clave in TESTIGOS_ORDEN_SUPERIOR:
        juego = _juego_capacidad_testigo(clave)
        dual = juegos_kkt.dualidad_least_core(juego)
        ls = juegos_kkt.least_core(juego)
        phi = juegos_kkt.shapley(juego)
        proyeccion = juegos_kkt.proyeccion_shapley(juego)
        x_estrella = ls["x"]
        p = proyeccion["punto"]
        if x_estrella is None or p is None:
            pitagoras = False
            d_phi_p = d_p_x = d_phi_x = None
        else:
            d_phi_p = _distancia2(phi, p)
            d_p_x = _distancia2(p, x_estrella)
            d_phi_x = _distancia2(phi, x_estrella)
            pitagoras = d_phi_p + d_p_x == d_phi_x
        testigos[clave] = {
            "eps_primal": dual.get("eps_primal"),
            "eps_dual": dual.get("eps_dual"),
            "identidad_dual": bool(dual.get("identidad_dual")),
            "holgura_media_igual_maxima": bool(
                dual.get("holgura_media_igual_maxima")),
            "complementariedad": bool(dual.get("complementariedad")),
            "estacionariedad": bool(dual.get("estacionariedad")),
            "core_vacio": bool(dual.get("core_vacio")),
            "eps_positivo_ssi_core_vacio": bool(
                dual.get("eps_no_positivo_ssi_core")),
            "bondareva_balanceado": bool(dual.get("bondareva_balanceado")),
            "distancia2_phi_proyeccion": d_phi_p,
            "distancia2_proyeccion_least_core": d_p_x,
            "distancia2_phi_least_core": d_phi_x,
            "pitagoras": pitagoras,
        }
    identidad = all(t["identidad_dual"] for t in testigos.values())
    holgura = all(t["holgura_media_igual_maxima"] for t in testigos.values())
    complementariedad = all(t["complementariedad"] for t in testigos.values())
    estacionariedad = all(t["estacionariedad"] for t in testigos.values())
    bondareva = all(t["eps_positivo_ssi_core_vacio"] for t in testigos.values())
    pitagoras = all(t["pitagoras"] for t in testigos.values())
    return {
        "nombre": "H_UNI_7",
        "ley": (
            "Bondareva-KKT exacto: eps* primal = eps* dual, la media dual "
            "de los excesos coincide con el exceso maximo, hay "
            "complementariedad y estacionariedad, nucleo vacio <=> eps* > 0, "
            "y la distancia al least core se descompone de forma pitagorica."
        ),
        "testigos": testigos,
        "identidad_primal_dual": identidad,
        "holgura_media_igual_maxima": holgura,
        "complementariedad": complementariedad,
        "estacionariedad": estacionariedad,
        "criterio_bondareva": bondareva,
        "pitagoras": pitagoras,
        "se_cumple": (
            identidad and holgura and complementariedad and estacionariedad
            and bondareva and pitagoras
        ),
    }


# ---------------------------------------------------------------------------
# Bloque completo
# ---------------------------------------------------------------------------

def construir_orden_superior():
    """Construye el bloque ``orden_superior`` del recibo, determinista."""
    rp2 = cohomologia_stokes.validar_rp2()
    borromeo = cohomologia_stokes.validar_borromeo()
    ternario = frontera_entera.analizar_hipergrafo(hipergrafo_ternario())
    leyes = [
        ley_nulidad_unificada(),
        ley_orden_interaccion(),
        ley_bondareva_kkt(),
    ]
    return {
        "rp2": {
            "modelo": rp2["modelo"],
            "vertices": rp2["vertices"],
            "aristas": rp2["aristas"],
            "caras": rp2["caras"],
            "d1_d2_cero": rp2["d1_d2_cero"],
            "betti_Q": rp2["betti_Q"],
            "betti_F2": rp2["betti_F2"],
            "cociclo_alpha": rp2["cociclo_alpha"],
            "copa_residuo_mod2": rp2["copa_residuo_mod2"],
            "copa_no_nula": rp2["copa_no_nula"],
            "nucleo_entero_trivial": rp2["nucleo_entero_trivial"],
            "orientable": rp2["orientable"],
            "lectura": (
                "RP^2 es aciclico sobre Q y su clase alpha^alpha es no nula "
                "sobre F_2: obstruccion secundaria de torsion 2."
            ),
        },
        "borromeo": {
            "modelo": borromeo["modelo"],
            "dim_H": borromeo["dim_H"],
            "d_cuadrado_cero": borromeo["d_cuadrado_cero"],
            "pares_todos_exactos": borromeo["pares_todos_exactos"],
            "massey_definido": borromeo["massey"]["definido"],
            "massey_no_nulo": borromeo["massey"]["no_nulo"],
            "massey_grado": borromeo["massey"]["grado"],
            "massey_en_indeterminacion": borromeo["massey"][
                "en_indeterminacion"],
            "lectura": (
                "Tres anillos, ningun par enlazado; <a,b,c> != 0 delata el "
                "enlace triple como obstruccion secundaria."
            ),
        },
        "ternario": {
            "modelo": "hipergrafo_ternario",
            "vertices": ternario["vertices"],
            "aristas": ternario["aristas"],
            "invariantes_smith": ternario["invariantes_smith"],
            "orden_torsion": ternario["orden_torsion"],
            "delta_global": ternario["delta_global"],
            "solucion_racional": ternario["solucion_racional"],
            "tiene_solucion_entera": ternario["tiene_solucion_entera"],
            "subconjuntos_propios_fallidos": ternario[
                "subconjuntos_propios_fallidos"],
            "todos_subconjuntos_propios_consistentes": ternario[
                "todos_subconjuntos_propios_consistentes"],
            "consistente_mod2": ternario["consistente_mod2"],
            "consistente_mod101": ternario["consistente_mod101"],
            "relajacion_unica_no_entera": ternario[
                "relajacion_unica_no_entera"],
            "aridad_maxima": ternario["aridad_maxima"],
            "orden_obstruccion": ternario["orden_obstruccion"],
            "lectura": (
                "Todo subconjunto propio de las cuatro ternas cierra, pero "
                "el sistema completo tiene torsion Z/3: obstruccion global "
                "de orden ternario."
            ),
        },
        "leyes": {
            "H_UNI_5": leyes[0],
            "H_UNI_6": leyes[1],
            "H_UNI_7": leyes[2],
            "todas": all(ley["se_cumple"] for ley in leyes),
        },
    }
