"""Nucleo fraccionario de obstruccion y certificados primal-dual (``v0.16.0``).

Hasta ``v0.15.0`` la lente 4 se calculaba sobre un **juego de capacidad**
``v(S) = [peso(S) >= cuota]`` con pesos y cuota elegidos a mano
(``(2,2,1;3)`` para ``C_3``).  Esos pesos no son funcion del complejo de
consistencia ``K``: dos instancias con el mismo ``K`` pueden producir valores
distintos de ``eps*``.  Esta capa sustituye ese juego externo por el unico
juego que ``K`` determina:

    v(S) = 1  si y solo si  S no es cara de K   (coalicion inconsistente).

Es el **complemento** del juego de consistencia de ``juegos_kkt`` (alli
``v(S) = 1`` si el subsistema cierra).  Con ``v(N) = 1`` el least core es

    eps*(K) = min { eps >= 0 : existe x >= 0, sum x = 1,
                    x(M) >= 1 - eps  para toda cara minimal no facial M }.

El resultado exacto es una identidad de dualidad LP.  Sea

    tau*(K) = min { sum z_i : z >= 0,  z(M) >= 1  para todo M minimal },

el numero fraccionario de transversal del hipergrafo de coaliciones
inconsistentes minimales.  Entonces

    eps*(K) = 1 - 1 / tau*(K).                                   (H_UNI_63)

En efecto, ``max_x min_M x(M) = 1 / tau*`` por dualidad: si ``x`` es factible
para el maximo con valor ``t``, entonces ``z = x / t`` recubre y
``sum z = 1 / t``; reciprocamente ``x = z / sum z`` da ``t >= 1 / sum z``.

Un **certificado primal-dual racional** ``(x, Z)`` demuestra la optimalidad
sin resolver ningun LP:

* primal: ``x >= 0``, ``sum x = 1`` y ``t = min_M x(M)``;
* dual: ``Z >= 0`` sobre los minimales, ``sum_{M contiene i} Z_M <= 1`` y
  ``sum_M Z_M = tau*``;
* dualidad fuerte: ``t * sum Z = 1``.

De ahi ``t = 1 / tau*`` y ``eps* = 1 - t``, sin depender de un solver.  El
verificador autonomo comprueba estas desigualdades exactas en tiempo lineal.

Consecuencias exactas, todas verificadas aqui:

* ``eps*(K) = 0`` si y solo si ``tau*(K) = 1`` si y solo si
  ``interseccion de los minimales != vacio`` si y solo si hay un jugador
  **veto** ``i`` con ``N \\ {i}`` en ``K`` (``K`` es un cono sobre ``i``).
* La obstruccion **uniforme** ``K = dDelta^{n-1}`` tiene un solo minimal
  ``N``, luego ``tau* = 1`` y ``eps* = 0``.  El least core canonico es ciego
  a la obstruccion uniforme; el ``1/3`` de ``v0.1.0`` era un artefacto del
  juego de capacidad externo.
* Para el esqueleto ``k`` de ``Delta^{n-1}`` (caras de tamano <= ``k+1``),
  ``0 <= k <= n-2``, los minimales son las caras de tamano ``k+2``, la
  cobertura uniforme da ``tau* = n / (k+2)`` y ``eps* = 1 - (k+2)/n``.
* En ``S^3 = dDelta^2 * dDelta^2`` hay dos minimales disjuntos: ``tau* = 2``
  y ``eps* = 1/2``.  Reparar una cara elimina un minimal pero crea los
  minimales ``M + {i}``, de modo que ``eps*`` baja a ``2/5`` y sigue
  positivo, mientras el ``dof`` topologico sube de ``1`` a ``2``.
* **Monotonia de la reparacion** (``H_UNI_66``): al anadir una cara minimal
  no facial ``M``, las restricciones de cobertura pasan de ``z(M) >= 1`` a
  ``z(M + {i}) >= 1``, que son mas debiles; el poliedro de transversales
  crece, ``tau*`` no aumenta y ``eps*`` nunca aumenta.

Todo es ``int`` / ``Fraction``; cero ``float``, cero red, cero reloj.
"""

from fractions import Fraction

from .alexander import (
    _bits,
    _barras_desde_caras,
    _caras_de_instancia,
    _dof,
    _dos_triangulos,
    _minimales_no_caras,
)
from .exacto import contiene_float, contiene_ruta_absoluta, lp_min
from .hochster_morse import testigos as _testigos_hochster
from .sistema import hipergrafo_ternario


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------

def _s(valor):
    """Serializa un racional exacto como ``"p/q"`` (o ``"p"``)."""
    return str(Fraction(valor))


def _fraccion(texto):
    return Fraction(texto)


def _facetas_de_caras(n, caras):
    """Caras maximales por inclusion (facetas) de un complejo simplicial."""
    return sorted(
        S for S in caras
        if not any(S != T and (S & T) == S for T in caras)
    )


def _caras_desde_facetas(facetas):
    """Cierra un antichain de facetas: todas las caras del complejo."""
    caras = {0}
    for F in facetas:
        S = F
        while True:
            caras.add(S)
            if S == 0:
                break
            S = (S - 1) & F
    return caras


def _esqueleto(n, k):
    """Caras de dimension ``<= k`` del simplex ``Delta^{n-1}``."""
    return {S for S in range(1 << n) if _bits(S) <= k + 1}


# ---------------------------------------------------------------------------
# El juego y sus programas lineales exactos
# ---------------------------------------------------------------------------

def juego_inconsistencia(n, caras, descripcion=None):
    """``v(S) = 1`` si ``S`` no es cara de ``K``; ``v(N) = 1`` si es propio."""
    tabla = {S: (0 if S in caras else 1) for S in range(1 << n)}
    return {
        "jugadores": n,
        "tabla": tabla,
        "pesos": None,
        "cuota": None,
        "descripcion": descripcion or (
            "Juego canonico de inconsistencia: v(S)=1 si la coalicion S no "
            "es cara del complejo de consistencia K.  Es el complemento del "
            "juego de consistencia y queda determinado por K."
        ),
    }


def transversal_fraccionario(n, minimales):
    """``tau* = min sum z_i`` con ``z >= 0`` y ``z(M) >= 1`` en cada minimal."""
    A = []
    b = []
    for i in range(n):
        fila = [0] * n
        fila[i] = -1
        A.append(fila)
        b.append(0)
    for M in minimales:
        A.append([-1 if (M >> i) & 1 else 0 for i in range(n)])
        b.append(-1)
    tau, z = lp_min([1] * n, A, b)
    z = list(z or [])
    cobertura_ok = bool(z) and all(
        sum(z[i] for i in range(n) if (M >> i) & 1) >= 1
        for M in minimales
    )
    return {
        "tau": tau,
        "z": z,
        "cobertura_ok": cobertura_ok,
    }


def empaquetamiento_fraccionario(n, minimales):
    """Dual de ``tau*``: ``max sum Z_M`` con carga ``<= 1`` en cada vertice."""
    m = len(minimales)
    A = []
    b = []
    for i in range(n):
        A.append([1 if (M >> i) & 1 else 0 for M in minimales])
        b.append(1)
    for j in range(m):
        fila = [0] * m
        fila[j] = -1
        A.append(fila)
        b.append(0)
    valor, Z = lp_min([-1] * m, A, b)
    Z = list(Z or [])
    tau = -valor if valor is not None else None
    cargas = [
        sum(Z[j] for j in range(m) if (minimales[j] >> i) & 1)
        for i in range(n)
    ]
    return {
        "tau": tau,
        "Z": Z,
        "cargas": cargas,
        "carga_max": max(cargas) if cargas else Fraction(0),
        "suma": sum(Z, Fraction(0)),
        "factible": bool(Z) and all(c <= 1 for c in cargas),
    }


def least_core_canonico(n, minimales):
    """``eps*`` y un punto ``x`` del least core canonico, con ``eps >= 0``.

    El ``least_core`` de ``juegos_kkt`` excluye la coalicion total de las
    restricciones y por eso admite ``eps`` negativos cuando ``v(S) = 0`` en
    coaliciones propias.  Aqui se usa la definicion estandar: el maximo
    exceso incluye ``S = N``, cuyo exceso es ``0``, de modo que ``eps >= 0``.
    """
    A = [[1] * n + [0]]
    b = [1]
    A.append([-1] * n + [0])
    b.append(-1)
    for i in range(n):
        fila = [0] * (n + 1)
        fila[i] = -1
        A.append(fila)
        b.append(0)
    fila = [0] * (n + 1)
    fila[n] = -1
    A.append(fila)
    b.append(0)
    for M in minimales:
        A.append([-1 if (M >> i) & 1 else 0 for i in range(n)] + [-1])
        b.append(-1)
    eps, sol = lp_min([0] * n + [1], A, b)
    if sol is None:
        return {"eps": None, "x": None, "activas": [], "factible": False}
    x = sol[:n]
    activas = [
        M for M in minimales
        if sum(x[i] for i in range(n) if (M >> i) & 1) + eps == 1
    ]
    factible = (
        all(v >= 0 for v in x)
        and sum(x) == 1
        and all(
            sum(x[i] for i in range(n) if (M >> i) & 1) + eps >= 1
            for M in minimales
        )
    )
    return {
        "eps": eps,
        "x": x,
        "activas": activas,
        "factible": factible,
    }


# ---------------------------------------------------------------------------
# Analisis de un complejo propio
# ---------------------------------------------------------------------------

def analizar(nombre, n, caras, facetas=None):
    """Identidad, certificados, criterio de veto y monotonia de un ``K``."""
    N = (1 << n) - 1
    if N in caras:
        return {
            "clave": nombre,
            "aplica": False,
            "motivo": "K es el simplex completo: no hay inconsistencia",
            "se_cumple": True,
        }

    caras = frozenset(caras)
    if facetas is None:
        facetas = _facetas_de_caras(n, caras)
    facetas = sorted(facetas)
    minimales = _minimales_no_caras(n, caras)
    cover = transversal_fraccionario(n, minimales)
    pack = empaquetamiento_fraccionario(n, minimales)
    lc = least_core_canonico(n, minimales)

    interseccion = N
    for M in minimales:
        interseccion &= M
    veto = [i for i in range(n) if (N ^ (1 << i)) in caras]

    tau = cover["tau"]
    tau_dual = pack["tau"]
    tau_ok = tau is not None and tau == tau_dual

    if tau == 1 and (veto or interseccion != 0):
        # Certificado canonico del caso cono: x = e_v y Z = e_{M0}.
        v = veto[0] if veto else (interseccion.bit_length() - 1)
        x = [Fraction(0)] * n
        x[v] = Fraction(1)
        Z = [Fraction(0)] * len(minimales)
        Z[0] = Fraction(1)
    else:
        x = list(lc["x"] or [])
        Z = list(pack["Z"])

    if not x or not Z:
        return {
            "clave": nombre,
            "aplica": True,
            "vertices": n,
            "facetas": facetas,
            "caras": len(caras),
            "minimales_no_caras": minimales,
            "tau": tau,
            "eps": None,
            "x": [],
            "z": {},
            "jugadores_veto": veto,
            "se_cumple": False,
            "motivo": "sin solucion exacta",
        }

    t = min(
        sum(x[i] for i in range(n) if (M >> i) & 1)
        for M in minimales
    )
    suma_x = sum(x, Fraction(0))
    cargas = [
        sum(Z[j] for j in range(len(minimales)) if (minimales[j] >> i) & 1)
        for i in range(n)
    ]
    suma_z = sum(Z, Fraction(0))
    producto = t * suma_z

    eps_formula = Fraction(1) - Fraction(1, 1) / tau
    eps_lc = lc["eps"]
    primal_ok = (
        all(v >= 0 for v in x)
        and suma_x == 1
        and t > 0
    )
    dual_ok = all(v >= 0 for v in Z) and all(c <= 1 for c in cargas)
    dualidad_ok = producto == 1
    eps_ok = (
        eps_lc is not None
        and eps_lc == eps_formula
        and eps_lc == Fraction(1) - t
    )
    veto_ok = (
        (eps_lc == 0) == (tau == 1)
        and (tau == 1) == (interseccion != 0)
        and (interseccion != 0) == bool(veto)
    )

    return {
        "clave": nombre,
        "aplica": True,
        "vertices": n,
        "facetas": facetas,
        "caras": len(caras),
        "minimales_no_caras": minimales,
        "tau": _s(tau),
        "tau_dual": _s(tau_dual) if tau_dual is not None else None,
        "tau_ok": tau_ok,
        "z": {str(M): _s(Z[j]) for j, M in enumerate(minimales)},
        "carga_max": _s(max(cargas) if cargas else 0),
        "suma_z": _s(suma_z),
        "eps": _s(eps_lc) if eps_lc is not None else None,
        "eps_formula": _s(eps_formula),
        "x": [_s(v) for v in x],
        "min_exceso": _s(t),
        "producto": _s(producto),
        "primal_ok": primal_ok,
        "dual_ok": dual_ok,
        "dualidad_ok": dualidad_ok,
        "eps_ok": eps_ok,
        "jugadores_veto": veto,
        "interseccion": interseccion,
        "veto_ok": veto_ok,
        "se_cumple": (
            tau_ok and cover["cobertura_ok"] and pack["factible"]
            and lc["factible"] and primal_ok and dual_ok and dualidad_ok
            and eps_ok and veto_ok
        ),
    }


# ---------------------------------------------------------------------------
# Testigos propios del corpus
# ---------------------------------------------------------------------------

def _testigos_propios():
    """Los complejos propios del corpus: ``nombre -> (n, caras, facetas)``."""
    testigos = {}
    for nombre, (n, caras, facetas) in _testigos_hochster().items():
        testigos[nombre] = (int(n), frozenset(caras), sorted(facetas))
    for nombre, instancia in (
            ("hipergrafo_ternario", hipergrafo_ternario()),
            ("dos_triangulos", _dos_triangulos())):
        n, caras = _caras_de_instancia(instancia)
        caras = frozenset(caras)
        testigos[nombre] = (int(n), caras, _facetas_de_caras(n, caras))
    return {
        nombre: datos for nombre, datos in testigos.items()
        if ((1 << datos[0]) - 1) not in datos[1]
    }


def testigos_propios():
    """Los testigos propios, ordenados, con sus facetas."""
    datos = _testigos_propios()
    return {nombre: datos[nombre] for nombre in sorted(datos)}


# ---------------------------------------------------------------------------
# Leyes H_UNI_63 - H_UNI_67
# ---------------------------------------------------------------------------

def ley_identidad(testigos=None, esqueletos=None):
    """``H_UNI_63``: ``eps* = 1 - 1/tau*`` y las predicciones de esqueletos."""
    testigos = testigos if testigos is not None else {
        nombre: analizar(nombre, n, caras, facetas)
        for nombre, (n, caras, facetas) in testigos_propios().items()
    }
    esqueletos = esqueletos if esqueletos is not None else _esqueletos()
    ok_testigos = all(
        datos.get("aplica") and datos.get("eps_ok")
        for datos in testigos.values()
    )
    ok_esqueletos = all(e["se_cumple"] for e in esqueletos)
    return {
        "nombre": "H_UNI_63",
        "testigos_ok": ok_testigos,
        "esqueletos_ok": ok_esqueletos,
        "se_cumple": ok_testigos and ok_esqueletos,
        "enunciado": (
            "Para K propio sobre [n], eps*(K) = 1 - 1/tau*(K), donde tau* es "
            "el numero fraccionario de transversal de las caras minimales no "
            "faciales.  Los esqueletos k de Delta^{n-1} dan "
            "eps* = 1 - (k+2)/n."
        ),
    }


def _esqueletos(n_max=8):
    salida = []
    for n in range(3, n_max + 1):
        for k in range(0, n - 1):
            datos = analizar("esqueleto_%d_%d" % (n, k), n, _esqueleto(n, k))
            predicho = Fraction(1) - Fraction(k + 2, n)
            ok = (
                datos["aplica"]
                and datos["se_cumple"]
                and _fraccion(datos["eps"]) == predicho
                and _fraccion(datos["tau"]) == Fraction(n, k + 2)
            )
            salida.append({
                "n": n,
                "k": k,
                "tau": datos["tau"],
                "eps": datos["eps"],
                "predicho": _s(predicho),
                "se_cumple": ok,
            })
    return salida


def ley_certificados(testigos=None):
    """``H_UNI_64``: todo testigo emite ``(x, Z)`` con ``t * sum Z = 1``."""
    testigos = testigos if testigos is not None else {
        nombre: analizar(nombre, n, caras, facetas)
        for nombre, (n, caras, facetas) in testigos_propios().items()
    }
    ok = all(
        datos.get("primal_ok")
        and datos.get("dual_ok")
        and datos.get("dualidad_ok")
        and datos.get("producto") == "1"
        for datos in testigos.values()
    )
    return {
        "nombre": "H_UNI_64",
        "certificados_ok": ok,
        "se_cumple": ok,
        "enunciado": (
            "Cada K propio emite x >= 0 con sum x = 1 y t = min_M x(M), y "
            "Z >= 0 sobre los minimales con cargas sum_{M contiene i} Z_M <= 1 "
            "y sum Z = tau*; la igualdad t * sum Z = 1 certifica optimalidad "
            "exacta sin solver."
        ),
    }


def ley_veto(testigos=None):
    """``H_UNI_65``: ``eps* = 0`` sii hay vertice veto sii hay cono."""
    testigos = testigos if testigos is not None else {
        nombre: analizar(nombre, n, caras, facetas)
        for nombre, (n, caras, facetas) in testigos_propios().items()
    }
    detalle = {}
    for nombre, datos in testigos.items():
        eps = _fraccion(datos["eps"])
        tau = _fraccion(datos["tau"])
        interseccion = datos["interseccion"]
        veto = datos["jugadores_veto"]
        detalle[nombre] = {
            "eps_cero": eps == 0,
            "tau_uno": tau == 1,
            "interseccion_no_vacia": interseccion != 0,
            "hay_veto": bool(veto),
            "coherente": (
                (eps == 0) == (tau == 1)
                and (tau == 1) == (interseccion != 0)
                and (interseccion != 0) == bool(veto)
            ),
        }
    ok = all(d["coherente"] for d in detalle.values())
    return {
        "nombre": "H_UNI_65",
        "detalle": detalle,
        "veto_ok": ok,
        "se_cumple": ok,
        "enunciado": (
            "eps*(K) = 0 sii tau*(K) = 1 sii la interseccion de los "
            "minimales no es vacia sii existe un jugador veto i con "
            "N \\ {i} en K (K es un cono sobre i)."
        ),
    }


def auditar_reparaciones(nombre, n, caras, facetas, antes):
    """Repara cada minimal no facial y comprueba ``eps`` y ``tau`` no suben."""
    casos = []
    ok = True
    for M in antes["minimales_no_caras"]:
        caras_nuevas = frozenset(caras | {M})
        if ((1 << n) - 1) in caras_nuevas:
            continue
        facetas_nuevas = sorted(set(facetas) | {M})
        despues = analizar(nombre + "_reparado", n, caras_nuevas,
                           facetas_nuevas)
        monotono = (
            _fraccion(despues["tau"]) <= _fraccion(antes["tau"])
            and _fraccion(despues["eps"]) <= _fraccion(antes["eps"])
        )
        casos.append({
            "anadida": M,
            "tau_antes": antes["tau"],
            "tau_despues": despues["tau"],
            "eps_antes": antes["eps"],
            "eps_despues": despues["eps"],
            "dof_antes": _dof(_barras_desde_caras(n, caras)),
            "dof_despues": _dof(_barras_desde_caras(n, caras_nuevas)),
            "monotono": monotono,
            "despues": despues,
        })
        ok = ok and monotono and despues["se_cumple"]
    return {
        "clave": nombre,
        "casos": casos,
        "se_cumple": ok,
    }


def contraste_c3(testigos):
    """``H_UNI_66``: el ``1/3`` de ``C_3`` es del juego externo, no de ``K``."""
    from .juegos_kkt import least_core
    from .sistema import juego_capacidad

    capacidad = least_core(juego_capacidad("ciclo_3_frustrado"))
    canonico = testigos["ciclo_3_frustrado"]
    return {
        "complejo": "ciclo_3_frustrado",
        "eps_juego_capacidad": _s(capacidad["eps"]),
        "eps_juego_canonico": canonico["eps"],
        "tau_juego_canonico": canonico["tau"],
        "coinciden": capacidad["eps"] == _fraccion(canonico["eps"]),
        "se_cumple": (
            capacidad["eps"] == Fraction(1, 3)
            and _fraccion(canonico["eps"]) == 0
            and _fraccion(canonico["tau"]) == 1
        ),
        "lectura": (
            "El mismo K = dDelta^2 da eps* = 1/3 con el juego de capacidad "
            "(2,2,1;3) y eps* = 0 con el juego canonico de inconsistencia.  "
            "El 1/3 es un dato del juego externo, no de la obstruccion."
        ),
    }


def _todas_las_leyes(testigos, esqueletos, reparaciones, contraste):
    return {
        "H_UNI_63": ley_identidad(testigos, esqueletos),
        "H_UNI_64": ley_certificados(testigos),
        "H_UNI_65": ley_veto(testigos),
        "H_UNI_66": {
            "nombre": "H_UNI_66",
            "reparaciones_ok": all(
                r["se_cumple"] for r in reparaciones.values()),
            "contraste_ok": contraste["se_cumple"],
            "se_cumple": (
                all(r["se_cumple"] for r in reparaciones.values())
                and contraste["se_cumple"]
            ),
            "enunciado": (
                "Reparar una cara minimal no facial nunca aumenta tau* ni "
                "eps*.  En C_3 el juego canonico da eps* = 0 y el juego de "
                "capacidad externo da 1/3: no son el mismo juego."
            ),
        },
    }


def ley_cierre(bloque, leyes):
    """``H_UNI_67``: cierre aditivo del Bloque 22."""
    sin_float = not contiene_float(bloque)
    sin_rutas = not contiene_ruta_absoluta(bloque)
    corpus_ok = all(
        datos.get("se_cumple") and datos.get("aplica")
        for datos in bloque["testigos"].values()
    )
    nombres = ("H_UNI_63", "H_UNI_64", "H_UNI_65", "H_UNI_66")
    leyes_ok = all(leyes[nombre]["se_cumple"] for nombre in nombres)
    return {
        "nombre": "H_UNI_67",
        "sin_float": sin_float,
        "sin_rutas_absolutas": sin_rutas,
        "corpus_ok": corpus_ok,
        "leyes_ok": leyes_ok,
        "se_cumple": sin_float and sin_rutas and corpus_ok and leyes_ok,
        "enunciado": (
            "El Bloque 22 es aditivo, determinista, sin float ni rutas "
            "absolutas, y las cuatro leyes H_UNI_63-H_UNI_66 se cumplen en "
            "todo el corpus propio."
        ),
    }


# ---------------------------------------------------------------------------
# Auditoria exhaustiva (prueba, no recibo)
# ---------------------------------------------------------------------------

def _complejos_facetas(n):
    """Todas las antichains de subconjuntos no vacios = facetas de un K."""
    mascaras = list(range(1, 1 << n))
    salida = []
    facetas = []

    def recorrer(i):
        if i == len(mascaras):
            salida.append(tuple(facetas))
            return
        recorrer(i + 1)
        M = mascaras[i]
        if all((M & F) != F and (M & F) != M for F in facetas):
            facetas.append(M)
            recorrer(i + 1)
            facetas.pop()

    recorrer(0)
    return salida


def auditoria_exhaustiva(n_max=4):
    """Identidad y veto en todos los ``K`` propios de ``n <= n_max``."""
    por_n = []
    fallos = []
    total = 0
    for n in range(2, n_max + 1):
        complejos = _complejos_facetas(n)
        propios = 0
        fallos_n = 0
        for facetas in complejos:
            caras = _caras_desde_facetas(facetas)
            if ((1 << n) - 1) in caras:
                continue
            propios += 1
            datos = analizar("c%d" % propios, n, caras)
            if not datos["se_cumple"]:
                fallos_n += 1
                if len(fallos) < 10:
                    fallos.append({
                        "n": n,
                        "facetas": list(facetas),
                        "eps": datos.get("eps"),
                        "tau": datos.get("tau"),
                    })
        total += propios
        por_n.append({
            "n": n,
            "complejos": len(complejos),
            "propios": propios,
            "fallos": fallos_n,
        })
    return {
        "n_max": n_max,
        "por_n": por_n,
        "propios": total,
        "fallos": fallos,
        "se_cumple": not fallos,
    }


def auditoria_monotona(n_max=4):
    """Todas las reparaciones de todos los ``K`` propios de ``n <= n_max``."""
    casos = 0
    sube = 0
    baja = 0
    igual = 0
    fallos = []
    for n in range(2, n_max + 1):
        for facetas in _complejos_facetas(n):
            caras = _caras_desde_facetas(facetas)
            if ((1 << n) - 1) in caras:
                continue
            antes = analizar("antes", n, caras, facetas)
            for M in antes["minimales_no_caras"]:
                despues = analizar("despues", n, caras | {M},
                                   sorted(set(facetas) | {M}))
                if not despues["aplica"]:
                    continue
                casos += 1
                if _fraccion(despues["eps"]) > _fraccion(antes["eps"]):
                    sube += 1
                    if len(fallos) < 10:
                        fallos.append({
                            "n": n,
                            "anadida": M,
                            "eps_antes": antes["eps"],
                            "eps_despues": despues["eps"],
                        })
                elif _fraccion(despues["eps"]) < _fraccion(antes["eps"]):
                    baja += 1
                else:
                    igual += 1
    return {
        "n_max": n_max,
        "reparaciones": casos,
        "sube": sube,
        "baja": baja,
        "igual": igual,
        "fallos": fallos,
        "se_cumple": sube == 0 and casos > 0,
    }


# ---------------------------------------------------------------------------
# Bloque del recibo
# ---------------------------------------------------------------------------

def construir_nucleo_fraccionario_obstruccion():
    """Bloque ``nucleo_fraccionario_obstruccion``, determinista."""
    datos = {
        nombre: analizar(nombre, n, caras, facetas)
        for nombre, (n, caras, facetas) in testigos_propios().items()
    }
    esqueletos = _esqueletos()
    reparaciones = {}
    for nombre, (n, caras, facetas) in testigos_propios().items():
        reparaciones[nombre] = auditar_reparaciones(
            nombre, n, caras, facetas, datos[nombre])
    contraste = contraste_c3(datos)
    auditoria = auditoria_exhaustiva(4)

    leyes = _todas_las_leyes(datos, esqueletos, reparaciones, contraste)
    bloque = {
        "testigos": datos,
        "esqueletos": esqueletos,
        "contraste_c3": contraste,
        "reparaciones": reparaciones,
        "auditoria_exhaustiva": auditoria,
        "leyes": leyes,
        "todas": False,
        "limites": {
            "corpus": (
                "El recibo certifica los siete testigos propios y los "
                "esqueletos; la auditoria exhaustiva n<=5 vive en las pruebas."
            ),
            "dualidad": (
                "La optimalidad se certifica con (x, Z) y t*sum Z=1; el "
                "verificador autonomo no resuelve ningun programa lineal."
            ),
            "juego": (
                "v(S)=1 sii S no es cara de K.  El juego de capacidad "
                "(2,2,1;3) no es funcion de K y se conserva solo como "
                "contraste historico."
            ),
            "reparacion": (
                "La monotonia se comprueba reparando cada minimal no facial; "
                "las reparaciones que completan el simplex no aplican."
            ),
        },
        "lectura": (
            "La lente 4 canonica no es un detector de obstruccion sino de "
            "dispersion: eps* mide cuan repartida esta la inconsistencia "
            "entre sus coaliciones minimales.  La obstruccion uniforme es "
            "invisible al least core y el 1/3 historico pertenece al juego "
            "de capacidad elegido a mano.  El par (x, Z) hace la optimalidad "
            "verificable sin solver."
        ),
    }
    leyes["H_UNI_67"] = ley_cierre(bloque, leyes)
    bloque["leyes"] = leyes
    nombres = ("H_UNI_63", "H_UNI_64", "H_UNI_65", "H_UNI_66", "H_UNI_67")
    bloque["todas"] = (
        auditoria["se_cumple"]
        and all(leyes[nombre]["se_cumple"] for nombre in nombres)
    )
    leyes["todas"] = bloque["todas"]
    return bloque
