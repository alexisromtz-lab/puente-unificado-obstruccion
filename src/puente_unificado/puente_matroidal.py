"""El puente matroidal: complejos canonicos, dualidad y la doble banana
(``v0.29.0``).

El corpus certifica que, cuando todas las coaliciones propias cierran y solo
falla la total, el complejo de consistencia es la frontera ``d Delta^{n-1}``.
Este bloque identifica esa esfera con un complejo de independencia y separa
con cuidado los dos niveles que la intuicion suele confundir:

* ``H_UNI_138`` (**los complejos canonicos son matroidales**).  El complejo
  de coaliciones consistentes de un testigo que solo falla en el total es
  ``Ind(U_{n-1,n})``, no ``Ind(U_{n-2,n})``: las caras son *todos* los
  subconjuntos propios, de tamanos ``1..n-1``.  Es la frontera
  ``d Delta^{n-1}``, una esfera de dimension ``n-2``, Cohen-Macaulay sobre
  todo cuerpo, con ``h``-vector ``(1,...,1)`` y un unico no-cara minimal:
  el conjunto total.  El esqueleto ``Ind(U_{n-2,n})``, en cambio, excluye
  las ``(n-1)``-caras y no es una esfera (para ``n = 4`` es el 1-esqueleto
  de ``Delta^3``, con ``H_1`` de rango 3); la ley documenta el contraste.
* ``H_UNI_139`` (**desplazamiento de rango en la dualidad de Alexander**).
  Para todo ``0 <= r <= n-1``,

      Ind(U_{r,n})^v = Ind(U_{n-r-1,n}),

  de modo que la dualidad de Alexander **no** conmuta con el dual
  matroidal: ``Ind(U_{r,n})^v != Ind(U_{r,n}^*)`` en general.  El testigo
  minimo es ``U_{2,3}``: su dual de Alexander es ``{vacio}`` mientras que
  ``Ind(U_{1,3})`` son tres vertices aislados.  La invariancia exacta vive
  en el polinomio de Tutte: ``T_{M^*}(x,y) = T_M(y,x)`` y
  ``T_{M + N} = T_M T_N``.
* ``H_UNI_140`` (**``RP^2`` no es matroidal**).  Un complejo de
  independencia de matroide es Cohen-Macaulay sobre *todo* cuerpo.  La
  triangulacion minimal de ``RP^2`` (6 vertices, 15 aristas, 10 triangulos)
  es Cohen-Macaulay sobre ``Q`` y ``F_3`` pero falla sobre ``F_2``:
  ``H_1(RP^2; F_2) = F_2``.  Luego no existe matroide ``M`` con
  ``Ind(M) = RP^2``.
* ``H_UNI_141`` (**la doble banana**).  La esparsidad ``(3,6)`` **no** es
  la rigidez generica en ``R^3``.  La doble banana (dos copias de
  ``K5`` menos una arista, pegadas por los dos vertices de la arista
  ausente) tiene ``n = 8``, ``|E| = 18 = 3n - 6``, es ``(3,6)``-tight en
  todos sus subconjuntos, y sin embargo ``rango R = 17 < 18``: las dos
  mitades giran libremente alrededor de la recta que une los vertices
  compartidos, con ``s = 1``.  Es el contraejemplo minimal que impide
  llamar "matroide de rigidez" al matroide de esparsidad en ``d = 3``.

Todo se calcula con ``int``, ``Fraction`` y aritmetica modular exacta; sin
``float``, red, reloj ni rutas absolutas dentro del bloque construido.
"""

import copy
import itertools
import math
from fractions import Fraction

from .exacto import (contiene_float, contiene_ruta_absoluta, rango_mod_p,
                     rref_fracciones)

_CACHE = []
_MEMO = {}

_UNIFORMES = (3, 4, 5, 6, 7)
_PRIMOS = (2, 3)


def _memo(func):
    """Cachea resultados por nombre y argumentos inmutables."""

    def envuelto(*args):
        clave = (func.__name__, args)
        if clave not in _MEMO:
            _MEMO[clave] = func(*args)
        return _MEMO[clave]

    return envuelto


# ---------------------------------------------------------------------------
# Complejos como mascaras de bits
# ---------------------------------------------------------------------------

def _bits(mascara):
    return bin(mascara).count("1")


def _binom(n, k):
    if k < 0 or k > n:
        return 0
    return math.comb(n, k)


def _caras_uniforme(n, r):
    """Caras de ``Ind(U_{r,n})``: subconjuntos de tamano ``<= r``."""
    return {S for S in range(1 << n) if _bits(S) <= r}


def _caras_cerradas(n, facetas):
    """Clausura simplicial de una lista de facetas (mascaras)."""
    caras = {0}
    for faceta in facetas:
        vertices = [v for v in range(n) if (faceta >> v) & 1]
        for tamano in range(1, len(vertices) + 1):
            for combinacion in itertools.combinations(vertices, tamano):
                caras.add(sum(1 << v for v in combinacion))
    return caras


def _dimension(caras):
    return max((_bits(S) for S in caras), default=0) - 1


def _f_vector(n, caras):
    f = [0] * n
    for S in caras:
        if S:
            f[_bits(S) - 1] += 1
    return f


def _f_visible(n, caras):
    """``f``-vector sin ceros finales, para la salida JSON."""
    f = _f_vector(n, caras)
    while f and f[-1] == 0:
        f.pop()
    return f


def _link(caras, F):
    return {G & ~F for G in caras if (G & F) == F}


def _dual_alexander(n, caras):
    """Caras del dual de Alexander respecto del conjunto total ``[n]``."""
    completo = (1 << n) - 1
    no_caras = (S for S in range(1 << n) if S not in caras)
    return {completo & ~S for S in no_caras}


def _rango_frontera(n, caras, grado, p=0):
    """Rango de ``d_grado`` sobre ``Q`` (``p = 0``) o ``F_p``."""
    superiores = sorted(S for S in caras if _bits(S) == grado + 1)
    inferiores = sorted(S for S in caras if _bits(S) == grado)
    if not superiores or not inferiores:
        return 0
    indice = {S: j for j, S in enumerate(inferiores)}
    A = [[0] * len(superiores) for _ in inferiores]
    for j, S in enumerate(superiores):
        vertices = [v for v in range(n) if (S >> v) & 1]
        for posicion, v in enumerate(vertices):
            A[indice[S & ~(1 << v)]][j] = 1 if posicion % 2 == 0 else -1
    if p:
        return rango_mod_p(A, p)
    return rref_fracciones(A)[2]


def _betti(n, caras, p=0):
    f = _f_vector(n, caras)
    rangos = {i: _rango_frontera(n, caras, i, p)
              for i in range(1, n + 1)}
    betti = []
    for i in range(n):
        r_i = 0 if i == 0 else rangos.get(i, 0)
        betti.append(f[i] - r_i - rangos.get(i + 1, 0))
    return betti


def _betti_reducida(n, caras, p=0):
    """Betti reducidos con indice ``grado + 1`` (``[0]`` nunca se usa)."""
    if len(caras) == 1:
        reducida = [0] * (n + 1)
        reducida[0] = 1
        return reducida
    betti = _betti(n, caras, p)
    reducida = [0] * (n + 1)
    reducida[1] = betti[0] - 1
    for i in range(1, n):
        reducida[i + 1] = betti[i]
    return reducida


def _es_cm(n, caras, p):
    """Criterio de Reisner sobre ``F_p``: todos los enlaces aciclicos."""
    for F in caras:
        enlace = _link(caras, F)
        dimension = _dimension(enlace)
        if dimension < 0:
            continue
        reducida = _betti_reducida(n, enlace, p)
        for i in range(dimension):
            if reducida[i + 1] != 0:
                return False
    return True


def _h_vector(n, caras):
    """``h``-vector de Stanley-Reisner por la identidad de la ``f``-vector."""
    d = _dimension(caras) + 1
    if d <= 0:
        return [1]
    f = _f_vector(n, caras)
    h = []
    for i in range(d + 1):
        total = 0
        for j in range(i + 1):
            cantidad = 1 if j == 0 else f[j - 1]
            total += ((-1) ** (i - j)) * _binom(d - j, i - j) * cantidad
        h.append(total)
    return h


def _es_independencia(caras, n):
    """Axioma de intercambio de matroide sobre el sistema de independencia."""
    for A in range(1 << n):
        if A not in caras:
            continue
        for B in range(1 << n):
            if B not in caras or _bits(A) >= _bits(B):
                continue
            if not any((B & (1 << v)) and ((A | (1 << v)) in caras)
                       for v in range(n) if (B >> v) & 1):
                return False
    return True


# ---------------------------------------------------------------------------
# H_UNI_138: el complejo canonico es una esfera matroidal
# ---------------------------------------------------------------------------

@_memo
def _casos_esfera():
    casos = {}
    for n in _UNIFORMES:
        caras = _caras_uniforme(n, n - 1)
        dimension = _dimension(caras)
        campos = {}
        for p in (0,) + _PRIMOS:
            etiqueta = "Q" if p == 0 else "F_%d" % p
            campos[etiqueta] = {
                "betti_reducida": _betti_reducida(n, caras, p),
                "cohen_macaulay": _es_cm(n, caras, p),
            }
        esfera = (
            len(caras) == (1 << n) - 1
            and _h_vector(n, caras) == [1] * n
            and all(campos[etiqueta]["betti_reducida"][n - 1] == 1
                    and sum(campos[etiqueta]["betti_reducida"]) == 1
                    for etiqueta in campos)
            and all(campos[etiqueta]["cohen_macaulay"]
                    for etiqueta in campos)
        )
        casos[str(n)] = {
            "r": n - 1,
            "caras": len(caras),
            "f_vector": _f_visible(n, caras),
            "dimension": dimension,
            "h_vector": _h_vector(n, caras),
            "campos": campos,
            "no_caras_minimales": [((1 << n) - 1)],
            "es_matroid": _es_independencia(caras, n),
            "es_esfera": bool(esfera),
        }
    return casos


def _testigos_corpus():
    """Complejos de consistencia que solo fallan en el conjunto total."""
    from .complejo_consistencia import complejo_de_consistencia
    from .sistema import familia, hipergrafo_ternario

    instancias = dict(familia())
    instancias["hipergrafo_ternario"] = hipergrafo_ternario()
    testigos = {}
    for clave in sorted(instancias):
        comp = complejo_de_consistencia(instancias[clave])
        n = comp["vertices"]
        tabla = comp["tabla"]
        caras = {S for S in range(1 << n) if tabla[S] == 1}
        solo_total = (
            not comp["es_simplex_completo"]
            and all(tabla[S] == 1 for S in range(1 << n)
                    if S != (1 << n) - 1)
        )
        testigos[clave] = {
            "vertices": n,
            "caras": len(caras),
            "solo_falla_total": bool(solo_total),
            "igual_a_uniforme": bool(
                solo_total and caras == _caras_uniforme(n, n - 1)),
            "h_vector": _h_vector(n, caras),
        }
    return testigos


@_memo
def _contraste_esqueleto():
    """``Ind(U_{n-2,n})`` es matroidal pero no la esfera canonica.

    Es el ``(n-3)``-esqueleto de ``Delta^{n-1}``: le faltan las
    ``(n-1)``-caras, su homologia no se concentra en el grado topico y su
    ``h``-vector no es todo unos.  Sigue siendo matroidal (es un complejo
    de independencia), pero no es el complejo de consistencia.
    """
    salida = {}
    for n in (4, 5):
        caras = _caras_uniforme(n, n - 2)
        reducida = _betti_reducida(n, caras, 0)
        salida[str(n)] = {
            "caras": len(caras),
            "f_vector": _f_visible(n, caras),
            "h_vector": _h_vector(n, caras),
            "dimension": _dimension(caras),
            "betti_reducida_Q": reducida,
            "betti_reducida_F2": _betti_reducida(n, caras, 2),
            "cohen_macaulay_Q": _es_cm(n, caras, 0),
            "cohen_macaulay_F2": _es_cm(n, caras, 2),
            "es_esfera": bool(sum(reducida) == 1
                               and reducida[_dimension(caras) + 1] == 1),
            "h_todo_unos": bool(_h_vector(n, caras) == [1] * n),
        }
    return salida


def ley_complejos_canonicos():
    """``H_UNI_138``: ``Ind(U_{n-1,n}) = d Delta^{n-1}`` es matroidal."""
    casos = _casos_esfera()
    corpus = _testigos_corpus()
    contraste = _contraste_esqueleto()
    corpus_ok = all(
        (not t["solo_falla_total"]) or t["igual_a_uniforme"]
        for t in corpus.values())
    contraste_ok = all(
        not c["es_esfera"] and not c["h_todo_unos"]
        and c["dimension"] == n - 3
        for n, c in ((int(k), c) for k, c in contraste.items()))
    ok = (all(c["es_esfera"] and c["es_matroid"] for c in casos.values())
          and corpus_ok and contraste_ok)
    return {
        "nombre": "H_UNI_138",
        "casos": casos,
        "corpus": corpus,
        "contraste_esqueleto": contraste,
        "identificacion": "Ind(U_{n-1,n}) = d Delta^{n-1}",
        "identificacion_erronea": "Ind(U_{n-2,n})",
        "se_cumple": bool(ok),
        "enunciado": (
            "El complejo de coaliciones consistentes de un testigo que solo "
            "falla en el total es Ind(U_{n-1,n}) = d Delta^{n-1}: todas las "
            "caras propias, un unico no-cara minimal (el total), dimension "
            "n-2, h-vector (1,...,1) y Cohen-Macaulay sobre todo cuerpo.  "
            "No es Ind(U_{n-2,n}): ese esqueleto excluye las (n-1)-caras, "
            "para n=4 es el 1-esqueleto de Delta^3 con H_1 de rango 3, su "
            "homologia no se concentra en el grado topico y su h-vector no "
            "es todo unos; sigue siendo matroidal, pero no es el complejo "
            "de consistencia."),
    }


# ---------------------------------------------------------------------------
# H_UNI_139: dualidad de Alexander y Tutte
# ---------------------------------------------------------------------------

def _potencia(variable, exponente):
    """``(x - 1)^a`` o ``(y - 1)^a`` como dict ``grado -> coeficiente``."""
    salida = {}
    for i in range(exponente + 1):
        salida[i] = ((-1) ** (exponente - i)) * _binom(exponente, i)
    return salida


def _producto(a, b):
    """Producto de polinomios bigraduados ``(grado_x, grado_y) -> coef``."""
    salida = {}
    for (i, j), ca in a.items():
        for (k, l), cb in b.items():
            clave = (i + k, j + l)
            salida[clave] = salida.get(clave, 0) + ca * cb
    return {k: v for k, v in salida.items() if v}


def _tutte(rango, m):
    """Polinomio de Tutte exacto ``sum_A (x-1)^(r(E)-r(A)) (y-1)^(|A|-r(A))``."""
    completo = (1 << m) - 1
    r_total = rango(completo)
    polinomio = {}
    for A in range(1 << m):
        r_a = rango(A)
        px = {(i, 0): c for i, c in
              _potencia("x", r_total - r_a).items()}
        py = {(0, j): c for j, c in
              _potencia("y", _bits(A) - r_a).items()}
        for (i, j), coeficiente in _producto(px, py).items():
            polinomio[(i, j)] = polinomio.get((i, j), 0) + coeficiente
    return {k: v for k, v in polinomio.items() if v}


def _swap(polinomio):
    return {(j, i): v for (i, j), v in polinomio.items()}


def _escalar(polinomio, factor):
    return {k: v * factor for k, v in polinomio.items() if v * factor}


def _uniforme(r, n):
    def rango(A):
        return min(_bits(A), r)
    return rango


def _dual(r, n):
    def rango(A):
        return _bits(A) + min(_bits(((1 << n) - 1) ^ A), r) - r
    return rango


def _suma_directa(r1, n1, r2, n2):
    def rango(A):
        baja = A & ((1 << n1) - 1)
        alta = A >> n1
        return min(_bits(baja), r1) + min(_bits(alta), r2)
    return rango, n1 + n2


@_memo
def _casos_dualidad():
    salida = {}
    for n in _UNIFORMES:
        desplazamientos = []
        for r in range(0, n):
            dual = _dual_alexander(n, _caras_uniforme(n, r))
            esperado = _caras_uniforme(n, n - r - 1)
            desplazamientos.append({
                "r": r,
                "r_dual": n - r - 1,
                "coincide": bool(dual == esperado),
                "caras_dual": len(dual),
            })
        salida[str(n)] = {
            "desplazamientos": desplazamientos,
            "todos": bool(all(d["coincide"] for d in desplazamientos)),
        }
    return salida


@_memo
def _refutacion_dual():
    n = 3
    caras_23 = _caras_uniforme(n, 2)
    dual_23 = _dual_alexander(n, caras_23)
    caras_13 = _caras_uniforme(n, 1)
    testigo = 1
    return {
        "n": n,
        "M": "U_{2,3}",
        "M_dual": "U_{1,3}",
        "caras_Ind_M": len(caras_23),
        "caras_dual_Alexander": len(dual_23),
        "caras_Ind_M_dual": len(caras_13),
        "testigo": testigo,
        "testigo_en_dual_alexander": bool(testigo in dual_23),
        "testigo_en_Ind_M_dual": bool(testigo in caras_13),
        "coinciden": bool(dual_23 == caras_13),
        "desplazamiento": 1,
    }


@_memo
def _casos_tutte():
    casos = {}
    for (r, n) in ((2, 3), (1, 3), (2, 4), (3, 4)):
        polinomio = _tutte(_uniforme(r, n), n)
        dual = _tutte(_dual(r, n), n)
        casos["U_{%d,%d}" % (r, n)] = {
            "terminos": len(polinomio),
            "coeficientes": {"%d,%d" % k: v
                             for k, v in sorted(polinomio.items())},
            "dual_invertido": bool(dual == _swap(polinomio)),
            "dual_terminos": len(dual),
        }
    suma, total = _suma_directa(2, 3, 1, 3)
    producto = _producto(_tutte(_uniforme(2, 3), 3),
                         _tutte(_uniforme(1, 3), 3))
    suma2, total2 = _suma_directa(2, 3, 2, 3)
    producto2 = _producto(_tutte(_uniforme(2, 3), 3),
                          _tutte(_uniforme(2, 3), 3))
    casos["U_{2,3} + U_{1,3}"] = {
        "elementos": total,
        "rango": 3,
        "multiplicativo": bool(_tutte(suma, total) == producto),
        "terminos": len(producto),
    }
    casos["U_{2,3} + U_{2,3}"] = {
        "elementos": total2,
        "rango": 4,
        "multiplicativo": bool(_tutte(suma2, total2) == producto2),
        "terminos": len(producto2),
    }
    return casos


def ley_dualidad_grado():
    """``H_UNI_139``: ``Ind(U_{r,n})^v = Ind(U_{n-r-1,n})`` y Tutte."""
    dualidad = _casos_dualidad()
    refutacion = _refutacion_dual()
    tutte = _casos_tutte()
    ok = (all(d["todos"] for d in dualidad.values())
          and not refutacion["coinciden"]
          and refutacion["testigo_en_Ind_M_dual"]
          and not refutacion["testigo_en_dual_alexander"]
          and all(t["dual_invertido"] for t in tutte.values()
                  if "dual_invertido" in t)
          and tutte["U_{2,3} + U_{1,3}"]["multiplicativo"]
          and tutte["U_{2,3} + U_{2,3}"]["multiplicativo"])
    return {
        "nombre": "H_UNI_139",
        "dualidad": dualidad,
        "refutacion": refutacion,
        "tutte": tutte,
        "se_cumple": bool(ok),
        "enunciado": (
            "Para 0 <= r <= n-1, el dual de Alexander del complejo de "
            "independencia uniforme desplaza el rango una unidad: "
            "Ind(U_{r,n})^v = Ind(U_{n-r-1,n}).  Por eso Ind(M)^v no "
            "coincide con Ind(M^*): en U_{2,3}, el dual de Alexander es "
            "{vacio} mientras que Ind(U_{1,3}) son tres vertices aislados.  "
            "La invariancia exacta es la del polinomio de Tutte, "
            "T_{M^*}(x,y) = T_M(y,x), multiplicativo bajo suma directa."),
    }


# ---------------------------------------------------------------------------
# H_UNI_140: RP^2 no es matroidal
# ---------------------------------------------------------------------------

@_memo
def _datos_rp2():
    from .cohomologia_stokes import complejo_rp2

    _, _, triangulos, aristas, _ = complejo_rp2()
    n = 6
    facetas = [sum(1 << v for v in triangulo) for triangulo in triangulos]
    caras = _caras_cerradas(n, facetas)
    campos = {}
    for p in (0,) + _PRIMOS:
        etiqueta = "Q" if p == 0 else "F_%d" % p
        campos[etiqueta] = {
            "betti_reducida": _betti_reducida(n, caras, p),
            "cohen_macaulay": _es_cm(n, caras, p),
        }
    return {
        "vertices": n,
        "aristas": len(aristas),
        "triangulos": len(triangulos),
        "dimension": _dimension(caras),
        "f_vector": _f_visible(n, caras),
        "campos": campos,
        "h_vector": _h_vector(n, caras),
        "matroidal": False,
    }


def ley_rp2_no_matroidal():
    """``H_UNI_140``: ``RP^2`` falla Cohen-Macaulay sobre ``F_2``."""
    datos = _datos_rp2()
    f2 = datos["campos"]["F_2"]
    q = datos["campos"]["Q"]
    f3 = datos["campos"]["F_3"]
    clase_f2 = f2["betti_reducida"][2]
    ok = bool(
        datos["vertices"] == 6
        and datos["aristas"] == 15
        and datos["triangulos"] == 10
        and datos["dimension"] == 2
        and q["cohen_macaulay"]
        and f3["cohen_macaulay"]
        and not f2["cohen_macaulay"]
        and clase_f2 == 1
        and q["betti_reducida"] == [0] * 7
        and f2["betti_reducida"] == [0, 0, 1, 1, 0, 0, 0])
    return {
        "nombre": "H_UNI_140",
        "datos": datos,
        "clase_caracteristica": clase_f2,
        "razon": (
            "Un complejo de independencia de matroide es Cohen-Macaulay "
            "sobre todo cuerpo.  RP^2 es CM sobre Q y F_3 pero no sobre "
            "F_2, donde H_1 = F_2; luego no existe matroide M con "
            "Ind(M) = RP^2."),
        "se_cumple": ok,
        "enunciado": (
            "La triangulacion minimal de RP^2 (6 vertices, 15 aristas, 10 "
            "triangulos) tiene H_1(RP^2; F_2) = F_2 y H_1(RP^2; Q) = 0.  "
            "El criterio de Reisner en la cara vacia la declara no "
            "Cohen-Macaulay sobre F_2; como todo complejo matroidal es "
            "Cohen-Macaulay sobre todo cuerpo, RP^2 no es matroidal."),
    }


# ---------------------------------------------------------------------------
# H_UNI_141: la doble banana
# ---------------------------------------------------------------------------

def _puntos_banana():
    return [
        (Fraction(0), Fraction(0), Fraction(0)),   # 0 = u
        (Fraction(1), Fraction(0), Fraction(0)),   # 1 = v
        (Fraction(0), Fraction(1), Fraction(0)),   # 2
        (Fraction(0), Fraction(0), Fraction(1)),   # 3
        (Fraction(1), Fraction(1), Fraction(1)),   # 4
        (Fraction(0), Fraction(-1), Fraction(0)),  # 5
        (Fraction(0), Fraction(0), Fraction(-1)),  # 6
        (Fraction(1), Fraction(-1), Fraction(-1)), # 7
    ]


def _aristas_banana():
    primera = [(i, j) for i in range(5) for j in range(i + 1, 5)
               if (i, j) != (0, 1)]
    segunda = [(0, j) for j in range(5, 8)] + \
              [(1, j) for j in range(5, 8)] + \
              [(i, j) for i in range(5, 8) for j in range(i + 1, 8)]
    return primera + segunda


def _rigidez(puntos, aristas, dim):
    n = len(puntos)
    filas = []
    for i, j in aristas:
        fila = [Fraction(0)] * (dim * n)
        for t in range(dim):
            fila[dim * i + t] = puntos[i][t] - puntos[j][t]
            fila[dim * j + t] = puntos[j][t] - puntos[i][t]
        filas.append(fila)
    return filas


def _triviales(puntos, dim):
    n = len(puntos)
    campos = []
    for k in range(dim):
        campos.append([Fraction(1) if t == k else Fraction(0)
                       for _ in range(n) for t in range(dim)])
    for a in range(dim):
        for b in range(a + 1, dim):
            campo = [Fraction(0)] * (dim * n)
            for i, p in enumerate(puntos):
                campo[dim * i + a] = p[b]
                campo[dim * i + b] = -p[a]
            campos.append(campo)
    return campos


def _sparsity(puntos, aristas, dim):
    n = len(puntos)
    incidencias = {i: [] for i in range(n)}
    for i, j in aristas:
        incidencias[i].append(j)
        incidencias[j].append(i)
    maximo = 0
    fallos = []
    for S in range(1, 1 << n):
        k = _bits(S)
        # La convencion (3,6) cuenta subconjuntos con al menos 3 vertices:
        # para k = 2 la cota 3k - 6 seria 0 y prohibiria cualquier arista.
        if k < 3:
            continue
        e = sum(1 for i, j in aristas
                if (S >> i) & 1 and (S >> j) & 1)
        exceso = e - (dim * k - _binom(dim + 1, 2))
        maximo = max(maximo, exceso)
        if exceso > 0:
            fallos.append(S)
    return {
        "subconjuntos": (1 << n) - 1,
        "exceso_maximo": maximo,
        "fallos": len(fallos),
        "tight": bool(maximo == 0),
    }


@_memo
def _datos_banana():
    puntos = _puntos_banana()
    aristas = _aristas_banana()
    dim = 3
    n = len(puntos)
    filas = _rigidez(puntos, aristas, dim)
    rango = rref_fracciones(filas)[2]
    triviales = _triviales(puntos, dim)
    rango_trivial = rref_fracciones(triviales)[2]

    flex = [Fraction(0)] * (dim * n)
    for indice in (5, 6, 7):
        x, y, z = puntos[indice]
        flex[dim * indice + 0] = Fraction(0)
        flex[dim * indice + 1] = -z
        flex[dim * indice + 2] = y
    r_por_flex = []
    for i, j in aristas:
        total = Fraction(0)
        for t in range(dim):
            total += ((puntos[i][t] - puntos[j][t])
                      * (flex[dim * i + t] - flex[dim * j + t]))
        r_por_flex.append(total)
    rango_con_flex = rref_fracciones(triviales + [flex])[2]
    grados = [0] * n
    for i, j in aristas:
        grados[i] += 1
        grados[j] += 1

    return {
        "vertices": n,
        "aristas": len(aristas),
        "grados": sorted(grados),
        "dimension": dim,
        "maxwell": dim * n - _binom(dim + 1, 2),
        "sparsity": _sparsity(puntos, aristas, dim),
        "rango_rigidez": rango,
        "s": len(aristas) - rango,
        "dof": dim * n - rango,
        "rango_trivial": rango_trivial,
        "triviales_independientes": bool(rango_trivial == _binom(dim + 1, 2)),
        "flex_en_nucleo": bool(all(v == 0 for v in r_por_flex)),
        "flex_no_nulo": bool(any(v != 0 for v in flex)),
        "flex_no_trivial": bool(rango_con_flex == rango_trivial + 1),
        "rango_con_flex": rango_con_flex,
        "flex": [str(v) for v in flex],
    }


def ley_doble_banana():
    """``H_UNI_141``: ``(3,6)``-tight con ``s = 1`` en ``R^3``."""
    datos = _datos_banana()
    ok = bool(
        datos["vertices"] == 8
        and datos["aristas"] == 18
        and datos["maxwell"] == 18
        and datos["sparsity"]["tight"]
        and datos["sparsity"]["fallos"] == 0
        and datos["rango_rigidez"] == 17
        and datos["s"] == 1
        and datos["dof"] == 7
        and datos["triviales_independientes"]
        and datos["flex_en_nucleo"]
        and datos["flex_no_nulo"]
        and datos["flex_no_trivial"])
    return {
        "nombre": "H_UNI_141",
        "datos": datos,
        "construccion": (
            "Dos copias de K5 menos la arista {u,v}, identificadas en u y v; "
            "u y v no son adyacentes en ninguna copia."),
        "se_cumple": ok,
        "enunciado": (
            "La doble banana (n=8, |E|=18=3n-6) es (3,6)-tight en todos sus "
            "subconjuntos, pero su matriz de rigidez en R^3 tiene rango 17: "
            "s = 18-17 = 1 y dof = 7 = 6 triviales + 1 flexion.  Las dos "
            "mitades giran libremente alrededor de la recta uv.  Por tanto "
            "el matroide de esparsidad (3,6) no es el matroide de rigidez "
            "generica en d=3: tight no implica rigido fuera de d=2."),
    }


# ---------------------------------------------------------------------------
# Construccion
# ---------------------------------------------------------------------------

def construir_puente_matroidal():
    """Construye el bloque ``v0.29.0`` del recibo."""
    if _CACHE:
        return copy.deepcopy(_CACHE[0])
    canonicos = ley_complejos_canonicos()
    dualidad = ley_dualidad_grado()
    rp2 = ley_rp2_no_matroidal()
    banana = ley_doble_banana()
    leyes = {
        "H_UNI_138": canonicos,
        "H_UNI_139": dualidad,
        "H_UNI_140": rp2,
        "H_UNI_141": banana,
    }
    bloque = {
        "complejos_canonicos": canonicos,
        "dualidad_matroidal": dualidad,
        "rp2_no_matroidal": rp2,
        "doble_banana": banana,
        "leyes": leyes,
        "todas": bool(all(ley["se_cumple"] for ley in leyes.values())),
        "limites": {
            "casos_uniformes": len(_UNIFORMES),
            "desplazamientos": sum(len(d["desplazamientos"])
                                   for d in dualidad["dualidad"].values()),
            "casos_tutte": len(dualidad["tutte"]),
            "rp2_vertices": rp2["datos"]["vertices"],
            "rp2_aristas": rp2["datos"]["aristas"],
            "rp2_triangulos": rp2["datos"]["triangulos"],
            "banana_vertices": banana["datos"]["vertices"],
            "banana_aristas": banana["datos"]["aristas"],
            "banana_rango": banana["datos"]["rango_rigidez"],
            "banana_s": banana["datos"]["s"],
            "leyes": len(leyes),
        },
    }
    sin_float = not contiene_float(bloque)
    sin_rutas = not contiene_ruta_absoluta(bloque)
    for ley in bloque["leyes"].values():
        ley["sin_float"] = sin_float
        ley["sin_rutas_absolutas"] = sin_rutas
    bloque["todas"] = bool(bloque["todas"] and sin_float and sin_rutas)
    _CACHE[:] = [copy.deepcopy(bloque)]
    return bloque


__all__ = [
    "ley_complejos_canonicos",
    "ley_dualidad_grado",
    "ley_rp2_no_matroidal",
    "ley_doble_banana",
    "construir_puente_matroidal",
]
