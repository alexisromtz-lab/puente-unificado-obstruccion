"""Independencia, nervio de no caras y evasividad (``v0.17.0``).

La lente topologica de ``v0.16.0`` miraba el complejo de consistencia como un
juego.  Esta capa mira su **combinatoria de caras** y produce cinco leyes
exactas que conectan el polinomio de independencia, el nervio de las caras
minimales no faciales, el numero cromatico fraccionario del 1-esqueleto y la
complejidad de decision (evasividad).

Polinomio de independencia
--------------------------

Para un complejo simplicial propio ``Delta`` sobre ``V = [n]`` sea
``f_s`` el numero de caras de tamano ``s`` (con ``f_0 = 1`` para la cara
vacia y ``f_s = 0`` para ``s > n``).  Se define

    I_Delta(t) = sum_{k >= 0} f_{k-1} t^k = sum_{k >= 0} f_k t^k
               = 1 + t + f_1 t^2 + ... + f_n t^{n+1},

donde ``f_{-1} = 1`` es la cara vacia.  Es un polinomio de ``Z[t]`` con
coeficientes enteros.  Sus dos evaluaciones notables son identidades
exactas:

* ``I_Delta(1) = |Delta|``, el numero total de caras contando la vacia;
* ``I_Delta(-1) = 1 - chi(Delta) = -chi~(Delta)``, con
  ``chi(Delta) = f_1 - f_2 + f_3 - ...`` la caracteristica de Euler
  (sin la cara vacia) y ``chi~ = chi - 1`` la reducida.

La **dualidad de bloqueadores** relaciona ``Delta`` con su hipergrafo de
caras minimales no faciales ``M(Delta)``:

    S en Delta  <=>  V \\ S es transversal de M(Delta)
                <=>  para todo M en M(Delta),  (V \\ S) interseccion M != vacio.

Nervio de las caras minimales no faciales
-----------------------------------------

Sea ``M(Delta) = {M_1, ..., M_m}`` y sea ``Delta* = {V \\ S : S no en
Delta}`` el dual de Alexander.  Las caras de ``Delta*`` son exactamente los
subconjuntos de algun ``V \\ M_j``, de modo que los ``2^{V \\ M_j}`` forman un
recubrimiento de ``Delta*`` cuyas intersecciones finitas son
``2^{V \\ (M_{j_1} union ... union M_{j_r})}``: o vacias, o simples, luego
contratiles.  El nervio de ese recubrimiento es

    N = { sigma subconjunto M(Delta) : union_{M en sigma} M != V }.

Por el lema del nervio ``N ~ Delta*``; por dualidad de Alexander
``beta~_k(Delta*) = beta~_{n-k-3}(Delta)``.  Por tanto, para ``Delta`` propio
y ``0 <= k <= n-3``,

    beta~_k(N; K) = beta~_{n-k-3}(Delta; K),   K en {Q, F_2, F_3}.(H_UNI_69)

Si ``Delta`` es un cono sobre ``v``, ningun minimal no facial contiene ``v``;
entonces ``union M != V`` para todo ``sigma`` y ``N`` es el simplejo lleno
sobre ``m`` vertices, luego contratil.

Numero cromatico fraccionario del 1-esqueleto
---------------------------------------------

Sea ``G_Delta`` el 1-esqueleto de ``Delta`` (vertices ``[n]``, aristas = caras
de tamano 2).  El numero cromatico fraccionario es

    chi_f(G) = min { sum_S y_S : y >= 0,  sum_{S contiene v} y_S >= 1 },

con ``S`` recorriendo los conjuntos independientes maximales de ``G``.  Su
dual es el numero de clique fraccionario

    omega_f(G) = max { sum_v w_v : w >= 0,  sum_{v en S} w_v <= 1 }

y por dualidad fuerte ``chi_f(G) = omega_f(G)``.  El par exacto ``(y, w)``
certifica la igualdad sin resolver ningun LP en la verificacion.  Ademas,
para todo grafo, ``omega(G) <= chi_f(G) <= chi(G)``: el numero de clique
entero da un dual factible ``1_K`` y el cromatico entero un primal factible.

Evasividad
----------

El juego de decision pregunta, para una cara desconocida ``sigma``, si es
cara de ``Delta``.  Su profundidad minima ``D(Delta)`` se calcula por
programacion dinamica exacta sobre estados ``(O, U)`` (vertices confirmados y
vertices sin preguntar); ``Delta`` es **evasiva** si ``D(Delta) = n``.  El
teorema de Kahn-Saks-Sturtevant da

    chi~(Delta) != 0  =>  Delta es evasiva                     (H_UNI_71)

El reciproco es falso: ``RP^2`` tiene ``chi~ = 0`` y es evasiva.  El teorema
tambien dice que un complejo **no evasivo** es colapsable (el reciproco no
vale: el complejo vacio es colapsable y evasivo).  La ausencia de caras
libres certifica que un complejo con ``chi~ = 0`` **no** es colapsable.

Todo es ``int`` / ``Fraction`` y homologia sobre ``Q``, ``F_2`` y ``F_3``;
cero ``float``, cero red, cero reloj.
"""

from fractions import Fraction

from .alexander import _bits, _dual_alexander, _minimales_no_caras
from .exacto import contiene_float, contiene_ruta_absoluta, lp_min
from .morse_reisner import _betti_reducida
from .nucleo_fraccionario_obstruccion import (
    _caras_desde_facetas,
    _complejos_facetas,
    testigos_propios as _testigos_nucleo,
)


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------

def _s(valor):
    """Serializa un racional exacto como ``"p/q"`` (o ``"p"``)."""
    return str(Fraction(valor))


def _fr(texto):
    return Fraction(texto)


def _facetas(n, caras):
    """Caras maximales por inclusion."""
    return sorted(
        S for S in caras
        if not any(S != T and (S & T) == S for T in caras)
    )


def _testigos_propios():
    """Los siete testigos del corpus, con sus facetas."""
    return _testigos_nucleo()


def controles_propios():
    """Controles no evasivos: simples agujereados y un disco con arista."""
    salida = {}
    for n in (3, 4):
        caras = frozenset(S for S in range(1 << n) if not (S >> 0) & 1)
        salida["agujereado_%d" % n] = (
            n, caras, _facetas(n, set(caras)))
    facetas = [0b0111, 0b1100]  # triangulo 012 y arista 23 unida en 2
    caras = frozenset(_caras_desde_facetas(facetas))
    salida["triangulo_con_arista"] = (4, caras, _facetas(4, set(caras)))
    return {nombre: salida[nombre] for nombre in sorted(salida)}


# ---------------------------------------------------------------------------
# H_UNI_68: polinomio de independencia y bloqueadores
# ---------------------------------------------------------------------------

def polinomio(n, caras):
    """``I_Delta(t) = sum f_k t^k`` con ``f_k`` el numero de caras de tamano k."""
    f = [0] * (n + 1)
    for S in caras:
        f[_bits(S)] += 1
    euler = sum((-1) ** (s - 1) * f[s] for s in range(1, n + 1))
    return {
        "coeficientes": f,
        "en_uno": sum(f),
        "en_menos_uno": sum((-1) ** k * f[k] for k in range(n + 1)),
        "euler": euler,
        "euler_reducida": euler - 1,
    }


def bloqueador(n, caras, minimales=None):
    """``S en Delta`` sii ``V \\ S`` corta todo minimal no facial."""
    if minimales is None:
        minimales = _minimales_no_caras(n, caras)
    total = (1 << n) - 1
    discrepancias = []
    for S in range(1 << n):
        transversal = all((M & (total ^ S)) != 0 for M in minimales)
        if (S in caras) != transversal:
            discrepancias.append(S)
    return {
        "minimales_no_caras": sorted(minimales),
        "discrepancias": discrepancias,
        "se_cumple": not discrepancias,
    }


# ---------------------------------------------------------------------------
# H_UNI_69: nervio de las caras minimales no faciales
# ---------------------------------------------------------------------------

def _betti_baja(m, caras, p, grado_max):
    """``beta~_k`` para ``0 <= k <= grado_max`` usando el esqueleto adecuado.

    ``beta~_k`` solo depende del ``(k+1)``-esqueleto, luego basta conservar las
    caras de tamano ``<= k + 2``.
    """
    filtradas = {S for S in caras if _bits(S) <= grado_max + 2}
    crudo = _betti_reducida(m, filtradas, p)
    salida = []
    for k in range(grado_max + 1):
        indice = k + 1
        salida.append(crudo[indice] if indice < len(crudo) else 0)
    return salida


def _uniones(m, minimales):
    total = [0] * (1 << m)
    for mascara in range(1, 1 << m):
        bit = mascara & -mascara
        j = bit.bit_length() - 1
        total[mascara] = total[mascara ^ bit] | minimales[j]
    return total


def nervio(n, caras, grado_max=None):
    """Nervio del recubrimiento de ``Delta*`` por los ``2^{V \\ M}``."""
    if grado_max is None:
        grado_max = max(0, n - 3)
    minimales = _minimales_no_caras(n, caras)
    m = len(minimales)
    total = (1 << n) - 1
    uniones = _uniones(m, minimales)
    caras_nervio = {
        mascara for mascara in range(1 << m) if uniones[mascara] != total
    }
    cubierto = 0
    for M in minimales:
        cubierto |= M
    cono = [v for v in range(n) if not (cubierto >> v) & 1]
    lleno = len(caras_nervio) == (1 << m)

    dual = _dual_alexander(n, caras)
    cubierta = {
        T for T in range(1 << n)
        if any((M & T) == 0 for M in minimales)
    }
    facetas_dual = _facetas(n, dual)
    facetas_esperadas = sorted(total ^ M for M in minimales)
    lema_ok = (
        cubierta == dual
        and facetas_dual == facetas_esperadas
    )

    if m <= 12:
        modo = "directo"
        betti = {
            p: _betti_baja(m, caras_nervio, p, grado_max)
            for p in (0, 2, 3)
        }
    else:
        modo = "nerve_lemma"
        betti = {
            p: _betti_baja(n, dual, p, grado_max) for p in (0, 2, 3)
        }
    estrella = {
        p: _betti_baja(n, dual, p, grado_max) for p in (0, 2, 3)
    }
    delta = {
        p: _betti_baja(n, caras, p, grado_max) for p in (0, 2, 3)
    }
    identidad = {}
    for p in (0, 2, 3):
        identidad["F2" if p == 2 else ("F3" if p == 3 else "Q")] = all(
            betti[p][k] == delta[p][n - k - 3]
            for k in range(0, n - 2)
        )
    acorde_estrella = all(
        betti[p] == estrella[p] for p in (0, 2, 3))
    return {
        "vertices": m,
        "caras": len(caras_nervio),
        "f_vector": [
            sum(1 for S in caras_nervio if _bits(S) == s)
            for s in range(m + 1)
        ],
        "modo": modo,
        "grado_max": grado_max,
        "betti": {
            "Q": betti[0], "F2": betti[2], "F3": betti[3],
        },
        "delta_estrella": {
            "caras": len(dual),
            "facetas": len(facetas_dual),
            "betti": {
                "Q": estrella[0], "F2": estrella[2], "F3": estrella[3],
            },
        },
        "delta": {
            "betti": {
                "Q": delta[0], "F2": delta[2], "F3": delta[3],
            },
        },
        "identidad": identidad,
        "identidad_ok": all(identidad.values()),
        "lema_nervio_ok": lema_ok,
        "acorde_delta_estrella": acorde_estrella,
        "cono": cono,
        "lleno": lleno,
        "cono_implica_lleno": (not cono) or lleno,
        "contratil_lleno": (not cono) or all(
            v == 0 for p in (0, 2, 3) for v in betti[p]
        ),
    }


# ---------------------------------------------------------------------------
# H_UNI_70: numero cromatico fraccionario del 1-esqueleto
# ---------------------------------------------------------------------------

def _independientes(n, caras):
    salida = [0]
    for v in range(n):
        nuevos = []
        for S in salida:
            if all(
                ((1 << v) | (1 << u)) not in caras
                for u in range(n) if (S >> u) & 1
            ):
                nuevos.append(S | (1 << v))
        salida = salida + nuevos
    return sorted(salida)


def _maximales(independientes):
    return [
        S for S in independientes
        if not any(T != S and (S & T) == S for T in independientes)
    ]


def _omega(n, caras):
    mejor = 0
    for S in range(1 << n):
        vertices = [v for v in range(n) if (S >> v) & 1]
        if len(vertices) <= mejor:
            continue
        if all(
            ((1 << a) | (1 << b)) in caras
            for i, a in enumerate(vertices) for b in vertices[i + 1:]
        ):
            mejor = len(vertices)
    return mejor


def _cromatico(n, independientes):
    inf = 1 << 30
    dp = [inf] * (1 << n)
    dp[0] = 0
    utiles = [S for S in independientes if S]
    for mascara in range(1 << n):
        if dp[mascara] >= inf:
            continue
        for S in utiles:
            if mascara & S:
                continue
            nueva = mascara | S
            if dp[nueva] > dp[mascara] + 1:
                dp[nueva] = dp[mascara] + 1
    return dp[(1 << n) - 1]


def fraccionario(n, caras):
    """``chi_f(G_Delta) = omega_f(G_Delta)`` con certificado primal-dual."""
    independientes = _independientes(n, caras)
    maximales = _maximales(independientes)
    k = len(maximales)

    A = [[-1 if (S >> v) & 1 else 0 for S in maximales]
         for v in range(n)]
    b = [-1] * n
    for j in range(k):
        fila = [0] * k
        fila[j] = -1
        A.append(fila)
        b.append(0)
    valor, y = lp_min([1] * k, A, b)

    A2 = [[1 if (S >> v) & 1 else 0 for v in range(n)]
          for S in maximales]
    b2 = [1] * k
    for v in range(n):
        fila = [0] * n
        fila[v] = -1
        A2.append(fila)
        b2.append(0)
    valor2, w = lp_min([-1] * n, A2, b2)

    omega_f = None if valor2 is None else -valor2
    y = list(y or [])
    w = list(w or [])
    cubre = bool(y) and all(
        sum(y[j] for j, S in enumerate(maximales) if (S >> v) & 1) >= 1
        for v in range(n)
    )
    dual_ok = bool(w) and all(
        sum(w[v] for v in range(n) if (S >> v) & 1) <= 1
        for S in maximales
    )
    primal_ok = bool(y) and all(v >= 0 for v in y) and sum(y) == valor
    igualdad = (
        valor is not None and omega_f is not None and valor == omega_f
    )
    acorde = bool(
        primal_ok and cubre and dual_ok
        and all(v >= 0 for v in w)
        and igualdad
        and sum(w) == omega_f
    )
    omega = _omega(n, caras)
    cromatico = _cromatico(n, independientes)
    return {
        "independientes": len(independientes),
        "maximales": maximales,
        "chi_f": _s(valor) if valor is not None else None,
        "omega_f": _s(omega_f) if omega_f is not None else None,
        "omega": omega,
        "chi_grafo": cromatico,
        "y": [_s(v) for v in y],
        "w": [_s(v) for v in w],
        "primal_ok": primal_ok,
        "cubre": cubre,
        "dual_ok": dual_ok,
        "dualidad_ok": igualdad,
        "sandwich_ok": bool(
            valor is not None and omega <= valor <= cromatico),
        "se_cumple": acorde and omega <= (valor if valor is not None else -1)
        <= cromatico,
    }


# ---------------------------------------------------------------------------
# H_UNI_71: evasividad y colapso
# ---------------------------------------------------------------------------

def profundidad(n, caras):
    """Profundidad exacta del arbol de decision sobre estados ``(O, U)``."""
    memo = {}

    def decidir(observado, pendiente):
        if (observado | pendiente) in caras:
            return 0
        if observado not in caras:
            return 0
        clave = (observado, pendiente)
        if clave in memo:
            return memo[clave]
        mejor = None
        resto = pendiente
        while resto:
            bit = resto & -resto
            si = decidir(observado | bit, pendiente ^ bit)
            no = decidir(observado, pendiente ^ bit)
            valor = 1 + (si if si > no else no)
            if mejor is None or valor < mejor:
                mejor = valor
            resto ^= bit
        memo[clave] = mejor
        return mejor

    return decidir(0, (1 << n) - 1), len(memo)


def _caras_libres(n, caras, facetas):
    libres = []
    for F in facetas:
        vertices = [v for v in range(n) if (F >> v) & 1]
        if len(vertices) <= 1:
            continue
        for v in vertices:
            sigma = F & ~(1 << v)
            if sum(1 for G in facetas if (sigma & G) == sigma) == 1:
                libres.append((sigma, F))
    return libres


def colapso(n, caras):
    """Colapso elemental voraz; devuelve la secuencia y si llega a un punto."""
    actual = set(caras)
    secuencia = []
    while True:
        facetas = _facetas(n, actual)
        libres = _caras_libres(n, actual, facetas)
        if not libres:
            break
        sigma, F = libres[0]
        actual.discard(sigma)
        actual.discard(F)
        secuencia.append([sigma, F])
    return {
        "pasos": len(secuencia),
        "caras_finales": len(actual),
        "vertices_finales": sum(1 for S in actual if S),
        "colapsable": sum(1 for S in actual if S) <= 1,
        "secuencia": secuencia,
    }


def evasividad(n, caras, pol=None):
    if pol is None:
        pol = polinomio(n, caras)
    euler_reducida = pol["euler_reducida"]
    depth, estados = profundidad(n, caras)
    evasiva = depth == n
    col = colapso(n, caras)
    facetas = _facetas(n, caras)
    libres = _caras_libres(n, caras, facetas)
    if evasiva:
        clase = (
            "evasiva_por_euler" if euler_reducida != 0
            else "evasiva_sin_euler"
        )
    else:
        clase = (
            "no_evasiva_colapsable" if col["colapsable"]
            else "no_evasiva_no_colapsable"
        )
    euler_ok = euler_reducida == 0 or evasiva
    # Kahn-Saks-Sturtevant: no evasiva => colapsable (el reciproco no vale).
    # Un complejo evasivo con chi~ = 0 puede tener caras libres; el colapso
    # voraz las elimina y se detiene sin caras libres, certificando la no
    # colapsabilidad cuando quedan al menos dos vertices.
    clase_ok = evasiva or col["colapsable"]
    return {
        "profundidad": depth,
        "estados": estados,
        "evasiva": evasiva,
        "euler_reducida": euler_reducida,
        "euler_implica_ok": euler_ok,
        "caras_libres_iniciales": len(libres),
        "colapso": col,
        "clase": clase,
        "clase_ok": clase_ok,
        "se_cumple": euler_ok and clase_ok,
    }


# ---------------------------------------------------------------------------
# Analisis de un complejo
# ---------------------------------------------------------------------------

def analizar(nombre, n, caras, facetas=None):
    """Todas las leyes sobre un complejo propio ``Delta`` sobre ``[n]``."""
    caras = frozenset(caras)
    if facetas is None:
        facetas = _facetas(n, set(caras))
    propio = ((1 << n) - 1) not in caras
    if not propio:
        return {
            "clave": nombre,
            "aplica": False,
            "vertices": n,
            "facetas": sorted(facetas),
        }
    pol = polinomio(n, caras)
    minimos = _minimales_no_caras(n, caras)
    bloq = bloqueador(n, caras, minimos)
    nerv = nervio(n, caras)
    frac = fraccionario(n, caras)
    evas = evasividad(n, caras, pol)
    return {
        "clave": nombre,
        "aplica": True,
        "vertices": n,
        "facetas": sorted(facetas),
        "caras": len(caras),
        "f_vector": pol["coeficientes"],
        "polinomio_en_uno": pol["en_uno"],
        "polinomio_en_menos_uno": pol["en_menos_uno"],
        "euler": pol["euler"],
        "euler_reducida": pol["euler_reducida"],
        "minimales_no_caras": minimos,
        "bloqueador_ok": bloq["se_cumple"],
        "nervio": nerv,
        "fraccionario": frac,
        "evasividad": evas,
        "se_cumple": (
            pol["en_uno"] == len(caras)
            and pol["en_menos_uno"] == 1 - pol["euler"]
            and bloq["se_cumple"]
            and nerv["identidad_ok"]
            and nerv["lema_nervio_ok"]
            and nerv["cono_implica_lleno"]
            and frac["se_cumple"]
            and evas["se_cumple"]
        ),
    }


# ---------------------------------------------------------------------------
# Leyes H_UNI_68 - H_UNI_72
# ---------------------------------------------------------------------------

def _analisis(testigos):
    return {
        nombre: analizar(nombre, n, caras, facetas)
        for nombre, (n, caras, facetas) in testigos.items()
    }


def ley_polinomio(testigos=None):
    """``H_UNI_68``: ``I(1)=|Delta|``, ``I(-1)=1-chi`` y bloqueadores."""
    testigos = testigos if testigos is not None else _analisis(
        _testigos_propios())
    detalle = {}
    for nombre, datos in testigos.items():
        if not datos.get("aplica"):
            detalle[nombre] = False
            continue
        detalle[nombre] = bool(
            datos["polinomio_en_uno"] == datos["caras"]
            and datos["polinomio_en_menos_uno"] == 1 - datos["euler"]
            and datos["bloqueador_ok"]
        )
    return {
        "nombre": "H_UNI_68",
        "detalle": detalle,
        "se_cumple": all(detalle.values()),
        "enunciado": (
            "I_Delta(t) = sum_k f_{k-1} t^k en Z[t] cumple I(1) = |Delta| y "
            "I(-1) = 1 - chi(Delta) = -chi~(Delta).  Ademas S es cara sii "
            "V\\S es transversal de las caras minimales no faciales."
        ),
    }


def ley_nervio(testigos=None):
    """``H_UNI_69``: ``beta~_k(N)=beta~_{n-k-3}(Delta)`` y conos."""
    testigos = testigos if testigos is not None else _analisis(
        _testigos_propios())
    detalle = {}
    for nombre, datos in testigos.items():
        if not datos.get("aplica"):
            detalle[nombre] = False
            continue
        nerv = datos["nervio"]
        detalle[nombre] = {
            "identidad": nerv["identidad"],
            "lema_nervio": nerv["lema_nervio_ok"],
            "cono_implica_lleno": nerv["cono_implica_lleno"],
            "lleno": nerv["lleno"],
            "modo": nerv["modo"],
            "se_cumple": bool(
                nerv["identidad_ok"]
                and nerv["lema_nervio_ok"]
                and nerv["cono_implica_lleno"]
            ),
        }
    return {
        "nombre": "H_UNI_69",
        "detalle": detalle,
        "se_cumple": all(d["se_cumple"] for d in detalle.values()),
        "enunciado": (
            "Para Delta propio y 0 <= k <= n-3, beta~_k(N;K) = "
            "beta~_{n-k-3}(Delta;K) con K en {Q, F_2, F_3}; N es el nervio "
            "de los 2^{V\\M}.  Si Delta es un cono, N es el simplejo lleno."
        ),
    }


def ley_fraccionario(testigos=None):
    """``H_UNI_70``: ``chi_f = omega_f`` y ``omega <= chi_f <= chi``."""
    testigos = testigos if testigos is not None else _analisis(
        _testigos_propios())
    detalle = {}
    for nombre, datos in testigos.items():
        if not datos.get("aplica"):
            detalle[nombre] = False
            continue
        frac = datos["fraccionario"]
        detalle[nombre] = {
            "chi_f": frac["chi_f"],
            "omega_f": frac["omega_f"],
            "omega": frac["omega"],
            "chi_grafo": frac["chi_grafo"],
            "dualidad": frac["dualidad_ok"],
            "sandwich": frac["sandwich_ok"],
            "se_cumple": frac["se_cumple"],
        }
    return {
        "nombre": "H_UNI_70",
        "detalle": detalle,
        "se_cumple": all(d["se_cumple"] for d in detalle.values()),
        "enunciado": (
            "En el 1-esqueleto G_Delta se tiene chi_f(G) = omega_f(G) con un "
            "par primal-dual exacto (y, w), y omega(G) <= chi_f(G) <= "
            "chi(G) sin recurrir a un solver externo."
        ),
    }


def ley_evasividad(testigos=None, controles=None):
    """``H_UNI_71``: ``chi~ != 0`` implica evasiva; colapso y caras libres."""
    testigos = testigos if testigos is not None else _analisis(
        _testigos_propios())
    controles = controles if controles is not None else _analisis(
        controles_propios())
    detalle = {}
    for nombre, datos in list(testigos.items()) + list(controles.items()):
        if not datos.get("aplica"):
            detalle[nombre] = False
            continue
        evas = datos["evasividad"]
        detalle[nombre] = {
            "euler_reducida": evas["euler_reducida"],
            "profundidad": evas["profundidad"],
            "evasiva": evas["evasiva"],
            "clase": evas["clase"],
            "caras_libres": evas["caras_libres_iniciales"],
            "se_cumple": evas["se_cumple"],
        }
    corpus_ok = all(d["se_cumple"] for d in detalle.values())
    euler_ok = all(
        d["euler_reducida"] == 0 or d["evasiva"] for d in detalle.values())
    controles_ok = all(
        (not d["evasiva"]) for nombre, d in detalle.items()
        if nombre in controles)
    rp2 = detalle.get("rp2", {})
    return {
        "nombre": "H_UNI_71",
        "detalle": detalle,
        "euler_implica": euler_ok,
        "controles_no_evasivos": controles_ok,
        "rp2_sin_caras_libres": rp2.get("caras_libres") == 0,
        "rp2_evasiva": rp2.get("evasiva") is True,
        "se_cumple": corpus_ok and euler_ok and controles_ok,
        "enunciado": (
            "Si chi~(Delta) != 0 entonces Delta es evasiva (Kahn-Saks-"
            "Sturtevant): la profundidad del arbol de decision es n.  El "
            "reciproco falla: RP^2 tiene chi~ = 0, carece de caras libres y "
            "es evasiva.  Los controles agujereados son no evasivos."
        ),
    }


def ley_cierre(bloque, leyes):
    """``H_UNI_72``: cierre aditivo del Bloque 23."""
    sin_float = not contiene_float(bloque)
    sin_rutas = not contiene_ruta_absoluta(bloque)
    corpus_ok = all(
        datos.get("aplica") and datos.get("se_cumple")
        for datos in bloque["testigos"].values()
    ) and all(
        datos.get("aplica") and datos.get("se_cumple")
        for datos in bloque["controles"].values()
    )
    nombres = ("H_UNI_68", "H_UNI_69", "H_UNI_70", "H_UNI_71")
    leyes_ok = all(leyes[nombre]["se_cumple"] for nombre in nombres)
    return {
        "nombre": "H_UNI_72",
        "sin_float": sin_float,
        "sin_rutas_absolutas": sin_rutas,
        "corpus_ok": corpus_ok,
        "leyes_ok": leyes_ok,
        "se_cumple": sin_float and sin_rutas and corpus_ok and leyes_ok,
        "enunciado": (
            "El Bloque 23 es aditivo, determinista, sin float ni rutas "
            "absolutas, y las cuatro leyes H_UNI_68-H_UNI_71 se cumplen en "
            "todo el corpus propio y en los controles."
        ),
    }


# ---------------------------------------------------------------------------
# Auditoria exhaustiva (prueba, no recibo a n=5)
# ---------------------------------------------------------------------------

def auditoria_exhaustiva(n_max=4):
    """Todas las leyes en todos los ``Delta`` propios de ``n <= n_max``."""
    por_n = []
    fallos = []
    total = 0
    for n in range(2, n_max + 1):
        complejos = _complejos_facetas(n)
        propios = 0
        evasivas = 0
        no_evasivas = 0
        euler_no_nulo = 0
        fallos_n = 0
        for facetas in complejos:
            caras = _caras_desde_facetas(facetas)
            if ((1 << n) - 1) in caras:
                continue
            propios += 1
            datos = analizar("c%d" % propios, n, caras, facetas)
            if not datos.get("se_cumple"):
                fallos_n += 1
                if len(fallos) < 10:
                    fallos.append({
                        "n": n,
                        "facetas": list(facetas),
                        "clave": datos.get("clave"),
                    })
            if datos["evasividad"]["evasiva"]:
                evasivas += 1
            else:
                no_evasivas += 1
            if datos["euler_reducida"] != 0:
                euler_no_nulo += 1
        total += propios
        por_n.append({
            "n": n,
            "complejos": len(complejos),
            "propios": propios,
            "evasivas": evasivas,
            "no_evasivas": no_evasivas,
            "euler_no_nulo": euler_no_nulo,
            "fallos": fallos_n,
        })
    return {
        "n_max": n_max,
        "por_n": por_n,
        "propios": total,
        "fallos": fallos,
        "se_cumple": not fallos,
    }


# ---------------------------------------------------------------------------
# Bloque del recibo
# ---------------------------------------------------------------------------

def construir_independencia_nervio_evasividad():
    """Bloque ``independencia_nervio_y_evasividad``, determinista."""
    testigos = _analisis(_testigos_propios())
    controles = _analisis(controles_propios())
    auditoria = auditoria_exhaustiva(4)

    leyes = {
        "H_UNI_68": ley_polinomio(testigos),
        "H_UNI_69": ley_nervio(testigos),
        "H_UNI_70": ley_fraccionario(testigos),
        "H_UNI_71": ley_evasividad(testigos, controles),
    }
    bloque = {
        "testigos": testigos,
        "controles": controles,
        "auditoria_exhaustiva": auditoria,
        "leyes": leyes,
        "todas": False,
        "limites": {
            "corpus": (
                "El recibo certifica los siete testigos propios y tres "
                "controles; la auditoria exhaustiva n<=4 vive en el bloque y "
                "la de n<=5 en las pruebas."
            ),
            "nervio": (
                "Cuando el nervio tiene m <= 12 vertices su homologia se "
                "calcula directamente; para toro_7 (m = 21) se usa el lema "
                "del nervio N ~ Delta* y la dualidad de Alexander, "
                "comprobando el recubrimiento y sus facetas."
            ),
            "fraccionario": (
                "El par (y, w) sobre los independientes maximales certifica "
                "chi_f = omega_f; el verificador autonomo no resuelve "
                "ningun programa lineal."
            ),
            "evasividad": (
                "La profundidad se calcula por programacion dinamica exacta "
                "sobre estados (O, U); el colapso se certifica con una "
                "secuencia explicita de caras libres."
            ),
            "aritmetica": (
                "Todo es int, Fraction y homologia sobre Q, F_2 y F_3; cero "
                "float, cero red, cero reloj y cero rutas absolutas."
            ),
        },
        "lectura": (
            "El polinomio de independencia resume el f-vector y detecta la "
            "obstruccion por su evaluacion en -1: chi~ != 0 vuelve el "
            "complejo evasivo.  El nervio de las caras minimales no faciales "
            "es el dual topologico exacto, y el 1-esqueleto da un certificado "
            "primal-dual de chi_f = omega_f sin solver.  RP^2 separa los dos "
            "fenomenos: chi~ = 0 y, sin embargo, evasivo por ausencia de "
            "caras libres."
        ),
    }
    leyes["H_UNI_72"] = ley_cierre(bloque, leyes)
    bloque["leyes"] = leyes
    nombres = ("H_UNI_68", "H_UNI_69", "H_UNI_70", "H_UNI_71", "H_UNI_72")
    bloque["todas"] = (
        auditoria["se_cumple"]
        and all(leyes[nombre]["se_cumple"] for nombre in nombres)
    )
    leyes["todas"] = bloque["todas"]
    return bloque
