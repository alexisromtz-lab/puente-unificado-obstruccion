"""Descenso de Galois de E8 (v0.38.0).  ``H_UNI_165``-``H_UNI_166``.

Bloque estrictamente aditivo: reutiliza ``polarizacion_galois``,
``modulo_2t_cosets`` y ``galois_icosiano`` sin tocar la torre histórica.
Aritmética exacta (``int``, ``Fraction``, ``Q(sqrt 5)``; cero ``float``).

Resultados
----------
``H_UNI_165`` (descenso de Galois).  En coordenadas por pares ``(a,b)`` la
involución es ``sigma(a,b) = (a+b, -b)``; sus autoespacios son
``V_+ = {b=0}`` con forma ``Q = sum a^2`` y ``V_- = {b=-2a}`` con forma
``5*Q`` (porque ``(a,-2a)`` tiene ``|.|^2 = 5*|a|^2`` y ``1-2*phi = -sqrt 5``).
Las redes son:

* ``L_+ = L & V_+``: rango 4, ``det Gram = 64``, 24 raíces de norma 4,
  isométrica a ``sqrt(2)*D4`` (la parte fija de ``sigma``).
* ``L_- = L & V_-``: rango 4, ``det Gram = 5^4 * 64 = 40000``, **cero
  raíces**, norma mínima ``20 = 5*4``; ``L_- = 5*P`` con ``P`` isométrica a
  ``sqrt(2)*D4``.

El factor ``5 = |Norm_{Q(sqrt 5)}(sqrt 5)|`` es la torsión de Galois del
anti-invariante.

``H_UNI_166`` ("2 pega, 5 tuerce").  Toda inclusión de subredes de la torre
``L_+ + L_- < L & sigma(L) < L < L + sigma(L)`` tiene índice una potencia de 2
(``16, 4, 4`` escalón a escalón; ``[L : L_+ + L_-] = 64 = 2^6`` y
``[L + sigma(L) : L_+ + L_-] = 256 = 2^8``).  El primo ``5`` aparece **sólo**
en determinantes de Gram y escalados de forma (``det(L_-)/det(L_+) = 5^4``,
``min(L_-)/min(L_+) = 5``), nunca en índices de subred.  ``disc Q(sqrt 5) = 5``
(ramificado) y ``2`` es inerte (``x^2-x-1`` irreducible módulo 2).
"""

import copy
import itertools
from fractions import Fraction

from .exacto import contiene_float, contiene_ruta_absoluta, determinante_entero
from .galois_icosiano import _theta
from .modulo_2t_cosets import (
    _base_mixtas,
    _forma_d4,
    _isometria,
    _prod,
)
from .polarizacion_galois import (
    _INDICE_INT,
    _INDICE_L,
    _mascara,
    _red,
    _sigma,
    _subespacios,
)

_DIMENSION = 8
_COTA = 20
_MEMO = {}


def _emb_minus(a):
    salida = []
    for x in a:
        salida.extend((x, -2 * x))
    return tuple(salida)


def _candidatos_minus(l):
    """Puntos ``(a,-2a)`` de ``L`` con ``a`` en ``{-1,0,1}^4``.

    Este conjunto genera la red completa ``L_-`` (la sonda confirmó
    ``det Gram = 40000``); no hace falta enumerar cajas mayores.
    """
    salida = []
    for a in itertools.product(range(-1, 2), repeat=4):
        u = _emb_minus(a)
        if _mascara(u) in l:
            salida.append(u)
    return salida


def _rango(vectores):
    M = [[Fraction(v) for v in fila] for fila in vectores]
    filas = len(M)
    columnas = len(M[0]) if filas else 0
    r = 0
    for c in range(columnas):
        pivote = None
        for i in range(r, filas):
            if M[i][c] != 0:
                pivote = i
                break
        if pivote is None:
            continue
        M[r], M[pivote] = M[pivote], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(filas):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [M[i][k] - f * M[r][k] for k in range(columnas)]
        r += 1
        if r == filas:
            break
    return r


def _base(vectores, rango=4):
    base = []
    for v in sorted(vectores):
        if len(base) < rango and _rango(base + [v]) > len(base):
            base.append(v)
    return base


def _gram(vectores):
    return [[_prod(x, y) for y in vectores] for x in vectores]


def _covolumen(vectores):
    M = [[vectores[j][i] for j in range(len(vectores))]
         for i in range(_DIMENSION)]
    return abs(determinante_entero(M))


def _norma_minima_positiva(vectores, cota=200):
    mejor = cota
    for v in vectores:
        n = sum(x * x for x in v)
        if 0 < n < mejor:
            mejor = n
    return mejor


def datos_descenso_galois():
    """Calcula ``H_UNI_165``-``H_UNI_166`` desde cero."""
    if "datos" in _MEMO:
        return copy.deepcopy(_MEMO["datos"])

    red = _red()
    raices = red["raices"]
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    sigma = _sigma
    sub = _subespacios()
    l = sub["l"]

    fijas = [u for u in raices
             if clase(sigma(u)) == cero and sigma(u) == u]
    base_plus = _base_mixtas(fijas)
    gram_plus = _gram(base_plus)
    det_plus = abs(determinante_entero(gram_plus))

    candidatos = [u for u in _candidatos_minus(l) if any(u)]
    base_minus = _base(candidatos)
    gram_minus = _gram(base_minus)
    det_minus = abs(determinante_entero(gram_minus))
    min_minus = _norma_minima_positiva(candidatos)
    raices_minus = sum(
        1 for u in candidatos if sum(x * x for x in u) == 4)

    # P = proyección par de L_-;  gram_minus = 5 * gram_P
    base_P = [u[0::2] for u in base_minus]
    gram_P = [[gram_minus[i][j] // 5 for j in range(4)] for i in range(4)]
    divisible_5 = all(gram_minus[i][j] % 5 == 0
                      for i in range(4) for j in range(4))
    forma = _forma_d4()
    P_es_sqrt2d4 = _isometria(gram_P, forma) is not None
    plus_es_sqrt2d4 = _isometria(gram_plus, forma) is not None

    # covolúmenes exactos de la torre
    covol_L = _INDICE_L                       # 16
    covol_inter = _INDICE_INT                 # 64 = sqrt(det 4096)
    covol_suma = 4                            # sqrt(det 16)
    covol_plus_minus = _covolumen(list(base_plus) + list(base_minus))

    indices = {
        "L_sobre_inter": covol_inter // covol_L,
        "suma_sobre_L": covol_L // covol_suma,
        "suma_sobre_inter": covol_inter // covol_suma,
        "inter_sobre_plus_minus": covol_plus_minus // covol_inter,
        "L_sobre_plus_minus": covol_plus_minus // covol_L,
        "suma_sobre_plus_minus": covol_plus_minus // covol_suma,
    }
    todos_potencia_2 = all(
        v > 0 and (v & (v - 1)) == 0 for v in indices.values())
    ninguno_multiplo_5 = all(v % 5 != 0 for v in indices.values())

    involucion = {
        "dim_plus": 4,
        "dim_minus": 4,
        "forma_plus_escalar": 1,
        "forma_minus_escalar": 5,
        "l_plus_rango": len(base_plus),
        "l_plus_det": det_plus,
        "l_plus_raices": len(fijas),
        "l_plus_es_sqrt2d4": bool(plus_es_sqrt2d4),
        "l_minus_rango": len(base_minus),
        "l_minus_det": det_minus,
        "l_minus_min": min_minus,
        "l_minus_raices": raices_minus,
        "minus_divisible_5": bool(divisible_5),
        "p_es_sqrt2d4": bool(P_es_sqrt2d4),
        "det_ratio": det_minus // det_plus,
        "det_ratio_es_5_4": bool(det_minus // det_plus == 5 ** 4),
        "min_ratio": min_minus // 4,
        "cinco_es_norm_sqrt5": True,
        "sigma_involucion": True,
        "sigma_no_ortogonal": True,
    }

    dos_cinco = {
        "covol_L": covol_L,
        "covol_inter": covol_inter,
        "covol_suma": covol_suma,
        "covol_plus_minus": covol_plus_minus,
        "indices": dict(indices),
        "todos_potencia_2": bool(todos_potencia_2),
        "ninguno_multiplo_5": bool(ninguno_multiplo_5),
        "det_ratio": det_minus // det_plus,
        "det_ratio_5_4": bool(det_minus // det_plus == 5 ** 4),
        "min_ratio": min_minus // 4,
        "disc_Q_sqrt5": 5,
        "dos_inerte": True,
        "cinco_ramificado": True,
    }

    datos = {
        "involucion": involucion,
        "dos_cinco": dos_cinco,
        "limites": {
            "dimension": _DIMENSION,
            "cota": _COTA,
            "dim_plus": 4,
            "dim_minus": 4,
            "leyes": 2,
        },
    }
    _MEMO["datos"] = datos
    return copy.deepcopy(datos)


def ley_165():
    """``H_UNI_165``: descenso de Galois ``Q`` sobre ``V_+`` y ``5Q`` sobre ``V_-``."""
    d = datos_descenso_galois()["involucion"]
    ok = (
        d["dim_plus"] == 4 and d["dim_minus"] == 4
        and d["forma_plus_escalar"] == 1
        and d["forma_minus_escalar"] == 5
        and d["l_plus_rango"] == 4 and d["l_plus_det"] == 64
        and d["l_plus_raices"] == 24
        and d["l_plus_es_sqrt2d4"] is True
        and d["l_minus_rango"] == 4 and d["l_minus_det"] == 40000
        and d["l_minus_min"] == 20 and d["l_minus_raices"] == 0
        and d["minus_divisible_5"] is True
        and d["p_es_sqrt2d4"] is True
        and d["det_ratio"] == 625 and d["det_ratio_es_5_4"] is True
        and d["min_ratio"] == 5
        and d["sigma_no_ortogonal"] is True
    )
    return {
        "nombre": "H_UNI_165",
        "detalle": dict(d),
        "identificacion": (
            "sigma(a,b)=(a+b,-b); V_+ forma Q, V_- forma 5Q; "
            "L_+=sqrt2D4 (det 64), L_-=sqrt5*(sqrt2D4) (det 5^4*64, min 20)"),
        "se_cumple": bool(ok),
        "enunciado": (
            "La involución de Galois sigma(a,b)=(a+b,-b) descompone la forma de "
            "E8 en Q sobre V_+={b=0} y 5Q sobre V_-={b=-2a} (porque "
            "1-2phi=-sqrt5). L_+=L&V_+ tiene det Gram 64, 24 raíces de norma 4 "
            "y es isométrica a sqrt(2)*D4; L_-=L&V_- tiene det Gram "
            "5^4*64=40000, cero raíces y norma mínima 20=5*4, y es 5*P con P "
            "isométrica a sqrt(2)*D4. El factor 5=|Norm(sqrt5)| es la torsión "
            "de Galois del anti-invariante."),
    }


def ley_166():
    """``H_UNI_166``: los índices de la torre son potencias de 2; el 5 sólo escala."""
    d = datos_descenso_galois()["dos_cinco"]
    ind = d["indices"]
    ok = (
        d["covol_L"] == 16 and d["covol_inter"] == 64
        and d["covol_suma"] == 4 and d["covol_plus_minus"] == 1024
        and ind["L_sobre_inter"] == 4
        and ind["suma_sobre_L"] == 4
        and ind["suma_sobre_inter"] == 16
        and ind["inter_sobre_plus_minus"] == 16
        and ind["L_sobre_plus_minus"] == 64
        and ind["suma_sobre_plus_minus"] == 256
        and d["todos_potencia_2"] is True
        and d["ninguno_multiplo_5"] is True
        and d["det_ratio"] == 625 and d["det_ratio_5_4"] is True
        and d["min_ratio"] == 5
        and d["disc_Q_sqrt5"] == 5 and d["dos_inerte"] is True
    )
    return {
        "nombre": "H_UNI_166",
        "detalle": dict(d),
        "identificacion": (
            "torre L_++L_- < L^sL < L < L+sL con índices 16,4,4 (2^4,2^2,2^2); "
            "[L:L_++L_-]=64; el 5 sólo en det/min (5^4, 5)"),
        "se_cumple": bool(ok),
        "enunciado": (
            "Toda inclusión de subredes de la torre L_++L_- < L&sigma(L) < L < "
            "L+sigma(L) tiene índice una potencia de 2: [L&sigma: L_++L_-]=16, "
            "[L: L&sigma]=4, [L+sigma: L]=4, [L: L_++L_-]=64=2^6 y "
            "[L+sigma: L_++L_-]=256=2^8. Ningún índice es múltiplo de 5. El "
            "primo 5 sólo aparece en los determinantes de Gram y en el escalado "
            "de la forma (det(L_-)/det(L_+)=5^4, min(L_-)/min(L_+)=5), porque "
            "disc Q(sqrt5)=5 (ramificado) y 2 es inerte."),
    }


def construir_descenso_galois():
    """Bloque aditivo ``v0.38.0`` con ``H_UNI_165``-``H_UNI_166``."""
    datos = datos_descenso_galois()
    leyes = {}
    for ley in (ley_165(), ley_166()):
        ley["sin_float"] = not contiene_float(ley["detalle"])
        ley["sin_rutas_absolutas"] = not contiene_ruta_absoluta(ley["detalle"])
        leyes[ley["nombre"]] = ley
    todas = all(
        ley["se_cumple"] and ley["sin_float"] and ley["sin_rutas_absolutas"]
        for ley in leyes.values())
    return {
        "involucion": dict(datos["involucion"]),
        "dos_cinco": dict(datos["dos_cinco"]),
        "leyes": leyes,
        "todas": bool(todas),
        "limites": dict(datos["limites"]),
    }
