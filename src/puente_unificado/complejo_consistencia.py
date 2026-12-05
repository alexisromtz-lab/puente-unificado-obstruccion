"""El complejo de consistencia y la torre de la obstruccion (v0.3.0).

La familia canonica de ``v0.1.0`` es un sistema de restricciones.  Para cada
subconjunto ``S`` de vertices, el subsistema inducido por ``S`` es consistente
o no; como la consistencia es **hereditaria hacia abajo** (todo subconjunto de
un sistema consistente lo es), las coaliciones consistentes forman un complejo
simplicial ``K`` sobre ``N``: el **complejo de consistencia**.

Este modulo extrae tres capas exactas de esa geometria:

1. **Forma.** ``K`` y su homologacion sobre ``Q`` (numeros de Betti exactos,
   sin ``float``).  Si el sistema es globalmente consistente, ``K`` es el
   simplex completo y es contractil.  Si solo falla el total, ``K`` es la
   frontera ``d Delta^{n-1}``, es decir una esfera ``S^{n-2}``: la clase
   fundamental de esa esfera es la **forma** de la obstruccion.
2. **Orden.** La transformada de Mobius / dividendos de Harsanyi del juego de
   consistencia.  Se demuestra y verifica la identidad

       mu(S) = (-1)^{|S|} (1 - chi(K[S])),

   donde ``K[S]`` es el subcomplejo inducido sobre ``S``.  El grado maximo con
   dividendo no nulo es el **orden de interaccion** de la obstruccion.
3. **Aritmetica.** La forma normal de Smith de la matriz de restricciones: la
   torsion ``Z/2`` de ``C_3``, la torsion ``Z/3`` del hipergrafo ternario y el
   defecto ``Delta = L_Z - L_Q``.

La ``torre`` combina las tres capas con los grados de libertad:

    dof_algebraico + dof_topologico = 1

para los cuatro testigos canonicos: el grado de libertad colectivo se realiza
o bien en el espacio de soluciones racionales, o bien como clase topologica
esencial del complejo de consistencia.  La obstruccion es la sombra topologica
de un grado de libertad que no puede realizarse algebraicamente.

Todo es ``int`` / ``Fraction``; cero red, cero reloj, cero dependencias.
"""

from .exacto import combinar, rref_fracciones, resolver_entero
from .frontera_entera import analizar, analizar_hipergrafo
from .juegos_kkt import dividendos_harsanyi, juego_consistencia
from .sistema import Hipergrafo, familia, hipergrafo_ternario


# ---------------------------------------------------------------------------
# Utilidades combinatorias exactas
# ---------------------------------------------------------------------------

def _bits(mascara):
    return bin(mascara).count("1")


def _caras(n, tabla):
    """Mascaras no vacias de las coaliciones consistentes."""
    return [S for S in range(1 << n) if S and tabla[S] == 1]


def _f_vector(n, tabla):
    """``f[i]`` = numero de caras de dimension ``i`` (tamano ``i+1``)."""
    f = [0] * n
    for S in _caras(n, tabla):
        f[_bits(S) - 1] += 1
    return f


def _rango_frontera(n, tabla, i):
    """Rango sobre ``Q`` de ``d_i: C_i -> C_{i-1}``.

    ``C_i`` son las caras de tamano ``i+1``.  La orientacion se fija por el
    orden natural de los vertices: al eliminar la posicion ``p`` aparece el
    signo ``(-1)^p``.
    """
    superiores = [S for S in _caras(n, tabla) if _bits(S) == i + 1]
    inferiores = [S for S in _caras(n, tabla) if _bits(S) == i]
    if not superiores or not inferiores:
        return 0
    indice = {S: j for j, S in enumerate(inferiores)}
    A = [[0] * len(superiores) for _ in inferiores]
    for j, S in enumerate(superiores):
        vertices = [v for v in range(n) if (S >> v) & 1]
        for pos, v in enumerate(vertices):
            A[indice[S & ~(1 << v)]][j] = 1 if pos % 2 == 0 else -1
    return rref_fracciones(A)[2]


def _betti(n, tabla):
    """Numeros de Betti exactos de ``K`` sobre ``Q``."""
    f = _f_vector(n, tabla)
    rangos = {i: _rango_frontera(n, tabla, i) for i in range(1, n + 1)}
    betti = []
    for i in range(n):
        # b_i = (f_i - rango d_i) - rango d_{i+1}; d_0 no existe.
        r_i = 0 if i == 0 else rangos.get(i, 0)
        r_siguiente = rangos.get(i + 1, 0)
        betti.append((f[i] - r_i) - r_siguiente)
    return betti


def _euler_inducido(n, tabla, S):
    """Euler caracteristica ordinaria de ``K[S]`` (0 si no hay caras)."""
    caras = [
        T for T in range(1 << n)
        if T and (T & ~S) == 0 and tabla[T] == 1
    ]
    if not caras:
        return 0
    return sum((-1) ** (_bits(T) - 1) for T in caras)


def _aridades(instancia):
    if isinstance(instancia, Hipergrafo):
        return [len(h) for h in instancia.aristas]
    return [2] * instancia.m


# ---------------------------------------------------------------------------
# Complejo, polinomio y filtracion
# ---------------------------------------------------------------------------

def complejo_de_consistencia(instancia):
    """Complejo simplicial de las coaliciones consistentes."""
    n = instancia.vertices
    tabla = juego_consistencia(instancia)["tabla"]
    f = _f_vector(n, tabla)
    betti = _betti(n, tabla)
    inconsistentes = [S for S in range(1 << n) if tabla[S] == 0]
    return {
        "vertices": n,
        "caras": len(_caras(n, tabla)),
        "f_vector": f,
        "dimension": max((i for i, fi in enumerate(f) if fi), default=-1),
        "euler": sum((-1) ** i * fi for i, fi in enumerate(f)),
        "betti": betti,
        "es_simplex_completo": tabla[(1 << n) - 1] == 1,
        "mascara_inconsistente_minima": (
            min(inconsistentes) if inconsistentes else None
        ),
        "tabla": tabla,
    }


def mobius_topologico(instancia):
    """Contrasta los dividendos de Harsanyi con la Euler de ``K[S]``.

    Identidad verificada para todo ``S`` (incluido ``S = vacio``):

        mu(S) = (-1)^{|S|} (1 - chi(K[S])).

    Es una lectura topologica de la transformada de Mobius: el dividendo mide
    la Euler reducida del subcomplejo inducido por la coalicion.
    """
    comp = complejo_de_consistencia(instancia)
    n = comp["vertices"]
    tabla = comp["tabla"]
    mu = dividendos_harsanyi(juego_consistencia(instancia))["dividendos"]
    fallos = []
    for S in range(1 << n):
        predicho = ((-1) ** _bits(S)) * (1 - _euler_inducido(n, tabla, S))
        if mu.get(S, 0) != predicho:
            fallos.append(S)
    return {
        "coinciden": not fallos,
        "verificados": 1 << n,
        "fallos": fallos,
        "dividendos": mu,
    }


def polinomio_obstruccion(instancia):
    """``P(t) = sum_S mu(S) t^{|S|}``, el polinomio de la obstruccion.

    ``P(1) = v(N)`` por inversion de Mobius: vale ``1`` si el sistema global
    es consistente y ``0`` si no.  Para los testigos con "solo falla el total"
    el polinomio es el binomio ``1 - t^n``.
    """
    n = instancia.vertices
    mu = dividendos_harsanyi(juego_consistencia(instancia))["dividendos"]
    coeficientes = [0] * (n + 1)
    for S, valor in mu.items():
        coeficientes[_bits(S)] += valor
    grado = max(
        (i for i, c in enumerate(coeficientes) if c != 0), default=-1
    )
    if grado < 0:
        forma = "cero"
    elif grado == 0 and coeficientes[0] == 1:
        forma = "constante 1"
    elif (coeficientes[0] == 1
          and all(c == 0 for c in coeficientes[1:-1])
          and coeficientes[-1] == -1):
        forma = "binomio 1 - t^%d" % grado
    else:
        forma = "general"
    return {
        "coeficientes": coeficientes,
        "grado": grado,
        "evaluacion_1": sum(coeficientes),
        "derivada_1": sum(i * c for i, c in enumerate(coeficientes)),
        "forma": forma,
    }


def _tabla_aridad(instancia, aridad_maxima):
    """Tabla de consistencia usando solo restricciones de aridad <= k."""
    n = instancia.vertices
    A = instancia.matriz_paridad()
    b = instancia.vector_b()
    aridades = _aridades(instancia)
    tabla = {}
    for S in range(1 << n):
        indices = [
            e for e in instancia.aristas_en(S) if aridades[e] <= aridad_maxima
        ]
        if not indices:
            tabla[S] = 1
        else:
            filas = [A[e] for e in indices]
            rhs = [b[e] for e in indices]
            tabla[S] = 1 if resolver_entero(filas, rhs) is not None else 0
    return tabla


def filtracion_aridad(instancia):
    """Progresion de la obstruccion al subir la aridad de las restricciones.

    En ``k = 0`` no hay restricciones y el sistema es consistente.  Al subir
    ``k`` se incorporan las restricciones de aridad ``k``.  Para los testigos
    obstruidos existe un **umbral** ``k* = aridad_maxima`` a partir del cual el
    sistema global falla; el orden de interaccion es ``k* + 1``.
    """
    n = instancia.vertices
    aridades = _aridades(instancia)
    maxima = max(aridades) if aridades else 0
    etapas = []
    umbral = None
    for k in range(0, maxima + 1):
        tabla = _tabla_aridad(instancia, k)
        global_consistente = tabla[(1 << n) - 1] == 1
        if not global_consistente and umbral is None:
            umbral = k
        etapas.append({
            "aridad": k,
            "restricciones_incluidas": sum(1 for a in aridades if a <= k),
            "global_consistente": global_consistente,
        })
    return {
        "aridades": sorted(set(aridades)),
        "aridad_maxima": maxima,
        "umbral": umbral,
        "etapas": etapas,
    }


# ---------------------------------------------------------------------------
# La torre: algebraico, topologico, aritmetico y orden
# ---------------------------------------------------------------------------

def _aritmetica(instancia):
    if isinstance(instancia, Hipergrafo):
        r = analizar_hipergrafo(instancia)
    else:
        r = analizar(instancia)
    return {
        "invariantes_smith": r["invariantes_smith"],
        "factores_torsion": r["factores_torsion"],
        "orden_torsion": r["orden_torsion"],
        "L_Z": r["L_Z"],
        "L_Q": r["L_Q"],
        "delta_global": r["delta_global"],
        "rango_racional": r["rango_racional"],
    }


def torre(instancia):
    """Las tres capas de un testigo, con su orden y su filtracion."""
    comp = complejo_de_consistencia(instancia)
    pol = polinomio_obstruccion(instancia)
    fil = filtracion_aridad(instancia)
    mob = mobius_topologico(instancia)
    arit = _aritmetica(instancia)
    n = comp["vertices"]
    esperado_esfera = [combinar(n, i + 1) for i in range(n - 1)] + [0]
    es_esfera = (
        not comp["es_simplex_completo"]
        and comp["f_vector"] == esperado_esfera
    )
    dof_topologico = comp["betti"][n - 2] if es_esfera and n >= 2 else 0
    dof_algebraico = n - arit["rango_racional"]
    return {
        "clave": instancia.clave,
        "vertices": n,
        "obstruccion": not comp["es_simplex_completo"],
        "orden": pol["grado"],
        "umbral_aridad": fil["umbral"],
        "algebraico": {
            "rango": arit["rango_racional"],
            "dof": dof_algebraico,
        },
        "topologico": {
            "caras": comp["caras"],
            "f_vector": comp["f_vector"],
            "dimension": comp["dimension"],
            "euler": comp["euler"],
            "betti": comp["betti"],
            "es_simplex_completo": comp["es_simplex_completo"],
            "es_esfera": es_esfera,
            "grado_homologico": (n - 2 if es_esfera else None),
            "dof": dof_topologico,
        },
        "aritmetico": arit,
        "polinomio": pol,
        "filtracion": fil,
        "mobius_euler": {
            "coinciden": mob["coinciden"],
            "verificados": mob["verificados"],
        },
    }


def _testigos():
    testigos = dict(familia())
    testigos["hipergrafo_ternario"] = hipergrafo_ternario()
    return testigos


# ---------------------------------------------------------------------------
# Leyes H_UNI_8 - H_UNI_12
# ---------------------------------------------------------------------------

def ley_mobius_euler():
    """H_UNI_8: dividendos de Harsanyi = Euler reducida de ``K[S]``."""
    testigos = {}
    for clave, instancia in _testigos().items():
        mob = mobius_topologico(instancia)
        testigos[clave] = {
            "coinciden": mob["coinciden"],
            "verificados": mob["verificados"],
            "fallos": mob["fallos"],
        }
    return {
        "nombre": "H_UNI_8",
        "ley": (
            "Para toda coalicion S, el dividendo de Harsanyi vale "
            "mu(S) = (-1)^|S| (1 - chi(K[S])), con K el complejo de "
            "consistencia.  El orden es el mayor grado con dividendo no nulo."
        ),
        "testigos": testigos,
        "se_cumple": all(t["coinciden"] for t in testigos.values()),
    }


def ley_polinomio_obstruccion():
    """H_UNI_9: ``P(1) = v(N)`` y ``P = 1 - t^n`` si solo falla el total."""
    testigos = {}
    for clave, instancia in _testigos().items():
        comp = complejo_de_consistencia(instancia)
        pol = polinomio_obstruccion(instancia)
        n = comp["vertices"]
        global_consistente = comp["es_simplex_completo"]
        esperado_1 = 1 if global_consistente else 0
        if global_consistente:
            forma_ok = pol["forma"] == "constante 1"
        else:
            forma_ok = (
                pol["forma"] == "binomio 1 - t^%d" % n
                and pol["coeficientes"] == [1] + [0] * (n - 1) + [-1]
            )
        testigos[clave] = {
            "evaluacion_1": pol["evaluacion_1"],
            "grado": pol["grado"],
            "forma": pol["forma"],
            "se_cumple": pol["evaluacion_1"] == esperado_1 and forma_ok,
        }
    return {
        "nombre": "H_UNI_9",
        "ley": (
            "El polinomio de obstruccion P(t)=sum_S mu(S) t^|S| cumple "
            "P(1)=v(N): 1 si el sistema global cierra, 0 si no.  Cuando solo "
            "falla el total, P(t)=1-t^n y su grado es el orden de interaccion."
        ),
        "testigos": testigos,
        "se_cumple": all(t["se_cumple"] for t in testigos.values()),
    }


def ley_forma_esferica():
    """H_UNI_10: si solo falla el total, ``K`` es la esfera ``S^{n-2}``."""
    testigos = {}
    for clave, instancia in _testigos().items():
        comp = complejo_de_consistencia(instancia)
        n = comp["vertices"]
        if comp["es_simplex_completo"]:
            betti_ok = (
                comp["betti"][0] == 1
                and all(b == 0 for b in comp["betti"][1:])
            )
            forma = "contratil"
            se_cumple = betti_ok
        else:
            esperado = [combinar(n, i + 1) for i in range(n - 1)] + [0]
            betti_ok = (
                comp["betti"][0] == 1
                and comp["betti"][n - 2] == 1
                and all(
                    comp["betti"][i] == 0
                    for i in range(n)
                    if i not in (0, n - 2)
                )
            )
            forma = "esfera S^%d" % (n - 2)
            se_cumple = comp["f_vector"] == esperado and betti_ok
        testigos[clave] = {
            "forma": forma,
            "f_vector": comp["f_vector"],
            "betti": comp["betti"],
            "se_cumple": se_cumple,
        }
    return {
        "nombre": "H_UNI_10",
        "ley": (
            "Si todas las coaliciones propias cierran y solo falla N, el "
            "complejo de consistencia es la frontera del simplex, "
            "K = d Delta^{n-1} = S^{n-2}: su clase fundamental en grado n-2 "
            "es la forma geometrica de la obstruccion."
        ),
        "testigos": testigos,
        "se_cumple": all(t["se_cumple"] for t in testigos.values()),
    }


def ley_progresion_aridad():
    """H_UNI_11: umbral de aridad = orden - 1 en los testigos obstruidos."""
    testigos = {}
    for clave, instancia in _testigos().items():
        comp = complejo_de_consistencia(instancia)
        pol = polinomio_obstruccion(instancia)
        fil = filtracion_aridad(instancia)
        obstruido = not comp["es_simplex_completo"]
        if obstruido:
            umbral = fil["umbral"]
            etapas_ok = all(
                e["global_consistente"]
                for e in fil["etapas"]
                if e["aridad"] < umbral
            )
            se_cumple = (
                umbral == fil["aridad_maxima"]
                and pol["grado"] == umbral + 1
                and etapas_ok
            )
        else:
            se_cumple = fil["umbral"] is None and pol["grado"] == 0
        testigos[clave] = {
            "umbral": fil["umbral"],
            "aridad_maxima": fil["aridad_maxima"],
            "orden": pol["grado"],
            "etapas": fil["etapas"],
            "se_cumple": se_cumple,
        }
    return {
        "nombre": "H_UNI_11",
        "ley": (
            "La obstruccion nace al alcanzar la aridad maxima: el umbral k* "
            "es la mayor aridad de las restricciones y el orden de "
            "interaccion vale k*+1.  Por debajo del umbral todo subconjunto "
            "cierra; el fallo es una transicion discreta en la aridad."
        ),
        "testigos": testigos,
        "se_cumple": all(t["se_cumple"] for t in testigos.values()),
    }


def ley_conservacion_grado_libertad():
    """H_UNI_12: ``dof_algebraico + dof_topologico = 1`` y torsion/defecto."""
    testigos = {}
    for clave, instancia in _testigos().items():
        t = torre(instancia)
        dof_alg = t["algebraico"]["dof"]
        dof_top = t["topologico"]["dof"]
        arit = t["aritmetico"]
        se_cumple = (
            dof_alg + dof_top == 1
            and (dof_top == 1) == t["obstruccion"]
            and arit["delta_global"] == arit["orden_torsion"] - 1
            and (arit["orden_torsion"] > 1) == t["obstruccion"]
        )
        testigos[clave] = {
            "dof_algebraico": dof_alg,
            "dof_topologico": dof_top,
            "suma": dof_alg + dof_top,
            "orden_torsion": arit["orden_torsion"],
            "delta_global": arit["delta_global"],
            "se_cumple": se_cumple,
        }
    return {
        "nombre": "H_UNI_12",
        "ley": (
            "El grado de libertad colectivo se conserva: "
            "dof_algebraico + dof_topologico = 1.  El dof topologico es la "
            "clase esencial de K en grado n-2; la obstruccion aparece "
            "exactamente cuando el grado de libertad no se realiza "
            "algebraicamente.  Ademas Delta = orden_torsion - 1."
        ),
        "testigos": testigos,
        "se_cumple": all(t["se_cumple"] for t in testigos.values()),
    }


def construir_torre():
    """Bloque completo de la torre, determinista y verificable."""
    testigos = {clave: torre(inst) for clave, inst in _testigos().items()}
    leyes = {
        "H_UNI_8": ley_mobius_euler(),
        "H_UNI_9": ley_polinomio_obstruccion(),
        "H_UNI_10": ley_forma_esferica(),
        "H_UNI_11": ley_progresion_aridad(),
        "H_UNI_12": ley_conservacion_grado_libertad(),
    }
    leyes["todas"] = all(leyes[n]["se_cumple"] for n in (
        "H_UNI_8", "H_UNI_9", "H_UNI_10", "H_UNI_11", "H_UNI_12"))
    return {
        "testigos": testigos,
        "leyes": leyes,
        "lectura": (
            "La obstruccion tiene forma (esfera S^{n-2}), orden (grado de "
            "Mobius/Harsanyi) y aritmetica (torsion de Smith).  Las tres "
            "capas son independientes entre si y se acoplan en una sola "
            "torre; el grado de libertad no realizado algebraicamente "
            "reaparece como clase topologica esencial."
        ),
    }
