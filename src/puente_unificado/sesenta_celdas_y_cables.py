"""Cierre de las 600-celdas, cota universal y cables (``v0.28.0``).

Bloque aditivo sobre el puente unificado.  El bloque ``v0.27.0``
(``gale_afin_circuitos``) dejo la conjetura ``s = 250`` de las 600-celdas
apoyada en un solo primo y un censo de cables en ``K6/R^3``.  Este bloque
la cierra con tres leyes y un banco comun:

* ``H_UNI_135`` (**cota universal del rango**).  Si ``n`` puntos generan
  afinmente ``R^d``, los ``d`` campos de traslacion y los ``C(d, 2)``
  campos de rotacion de ``so(d)`` son ``C(d+1, 2)`` vectores linealmente
  independientes y viven en el nucleo de la matriz de rigidez ``R``
  (``|E| x dn``); luego ``rango R <= d n - C(d+1, 2)``.  La igualdad se
  alcanza en ``K4/R^2``, ``K5/R^2``, ``K6/R^3``, el octaedro ``R^3``,
  el 24-celdas ``R^4`` y las 600-celdas ``R^4``.  En configuraciones
  degeneradas (rango afin ``r < d``) el numero de movimientos
  independientes puede bajar y la cota se usa entonces con su valor
  real ``dn - rango(movimientos)``; la diferencia con el conteo de
  Maxwell se documenta y **no** se retoca el enunciado.
* ``H_UNI_136`` (**cierre de las 600-celdas**).  Cota superior
  ``rango R <= 4 * 120 - 10 = 470`` por los movimientos triviales y cota
  inferior por rango modular exacto sobre ``F_p`` (``sqrt 5 -> r``,
  ``r^2 = 5``) para ``p = 11, 19, 29, 31, 41, 59, 61``: ``rango R = 470``.
  Por el puente ``H_UNI_122``, ``s = 720 - 470 = 250``; el plegado
  antipodal da ``dim W = 115`` y ``dim W_+ = 55``.  La conjetura
  ``s = 250`` de ``H_UNI_124`` queda resuelta.
* ``H_UNI_137`` (**teorema universal de cables**).  No existe autotension
  no nula ``Omega`` con ``Omega_e < 0`` en todas las aristas.  El
  certificado es la alternativa de Gordan: un funcional entero generico
  ``l`` en un vertice extremo produce ``y = e_i (x) l`` con
  ``R y >= 0`` y ``R y != 0``; como ``R^T Omega = 0`` implicaria
  ``Omega . (R y) = 0`` con todos los sumandos estrictamente negativos,
  se contradice.  En ``R^d`` el maximo numero de direcciones con
  productos escalares dos a dos negativos es ``d + 1``, alcanzado por el
  simplejo regular.

Todo se calcula con ``int``, ``Fraction`` y ``Q(sqrt 5)``; sin ``float``,
red, reloj ni rutas absolutas dentro del bloque construido.
"""

import copy
import itertools
from fractions import Fraction

from .exacto import (contiene_float, contiene_ruta_absoluta,
                     rref_fracciones)
from .rigidez_grados_libertad_platonica import _F5, _rango5, _signo5, _texto5

_CACHE = []
_MEMO = {}

#: Primos con ``5`` residuo cuadratico y denominadores ``2``, ``4``
#: invertibles.  Cada uno aporta una cota inferior del rango sobre
#: ``Q(sqrt 5)``.
_PRIMOS = (11, 19, 29, 31, 41, 59, 61)

_DIMENSION = 4
_VERTICES = 120
_ARISTAS = 720
_GRADO = 12
_MOVIMIENTOS = 10


# ---------------------------------------------------------------------------
# Utilidades exactas y aritmetica de campo generica
# ---------------------------------------------------------------------------

def _memo(func):
    """Cachea resultados por nombre y argumentos inmutables."""

    def envuelto(*args):
        clave = (func.__name__, args)
        if clave not in _MEMO:
            _MEMO[clave] = func(*args)
        return _MEMO[clave]

    return envuelto


def _binom(n, k):
    """Coeficiente binomial exacto."""
    if k < 0 or k > n:
        return 0
    resultado = 1
    for i in range(k):
        resultado = resultado * (n - i) // (i + 1)
    return resultado


def _rango(filas):
    """Rango sobre ``Q`` por RREF exacta."""
    if not filas:
        return 0
    return rref_fracciones(filas)[2]


def _es_q5(puntos):
    """``True`` si las coordenadas viven en ``Q(sqrt 5)``."""
    return bool(puntos) and isinstance(puntos[0][0], _F5)


def _cero(q5):
    return _F5(0) if q5 else Fraction(0)


def _uno(q5):
    return _F5(1) if q5 else Fraction(1)


def _elem(valor, q5):
    return _F5(valor) if q5 else Fraction(valor)


def _signo(valor, q5):
    if q5:
        return _signo5(valor)
    return (valor > 0) - (valor < 0)


def _texto(valor, q5):
    return _texto5(valor) if q5 else str(valor)


# ---------------------------------------------------------------------------
# Rigidez, movimientos triviales y cota universal
# ---------------------------------------------------------------------------

def _rigidez(puntos, aristas, dim, q5=False):
    """Filas de la matriz de rigidez ``R`` (``|E| x dim*n``)."""
    cero = _cero(q5)
    n = len(puntos)
    filas = []
    for i, j in aristas:
        fila = [cero] * (dim * n)
        for t in range(dim):
            fila[dim * i + t] = puntos[i][t] - puntos[j][t]
            fila[dim * j + t] = puntos[j][t] - puntos[i][t]
        filas.append(fila)
    return filas


def _rango_rigidez(puntos, aristas, dim, q5=False):
    filas = _rigidez(puntos, aristas, dim, q5)
    if q5:
        return _rango5(filas, dim * len(puntos))
    return _rango(filas)


def _movimientos(puntos, dim, q5=False):
    """Los ``C(d+1, 2)`` campos triviales: ``d`` traslaciones y giros."""
    cero = _cero(q5)
    uno = _uno(q5)
    n = len(puntos)
    campos = []
    for k in range(dim):
        campos.append([uno if t == k else cero
                       for _ in range(n) for t in range(dim)])
    for a in range(dim):
        for b in range(a + 1, dim):
            campo = [cero] * (dim * n)
            for i, p in enumerate(puntos):
                campo[dim * i + a] = p[b]
                campo[dim * i + b] = -p[a]
            campos.append(campo)
    return campos


def _en_nucleo(puntos, aristas, campo, dim, q5=False):
    """Comprueba ``R . campo = 0`` fila a fila."""
    cero = _cero(q5)
    for i, j in aristas:
        total = cero
        for t in range(dim):
            total = total + ((puntos[i][t] - puntos[j][t])
                             * (campo[dim * i + t] - campo[dim * j + t]))
        if total != cero:
            return False
    return True


def _rango_afin(puntos, dim, q5=False):
    """Rango afin: rango de las coordenadas homogeneas menos uno."""
    if q5:
        homogeneas = [[_F5(1)] + list(p) for p in puntos]
        return _rango5(homogeneas, dim + 1) - 1
    homogeneas = [[Fraction(1)] + [Fraction(x) for x in p] for p in puntos]
    return _rango(homogeneas) - 1


def _datos_cota(puntos, aristas, dim):
    """Datos exactos de una configuracion racional para ``H_UNI_135``."""
    n = len(puntos)
    campos = _movimientos(puntos, dim)
    rango_movimientos = _rango(campos)
    cota_movimientos = _binom(dim + 1, 2)
    en_nucleo = all(_en_nucleo(puntos, aristas, campo, dim)
                    for campo in campos)
    rango_r = _rango_rigidez(puntos, aristas, dim)
    afin = _rango_afin(puntos, dim)
    degenerada = afin < dim
    cota = dim * n - rango_movimientos
    cota_maxwell = dim * n - cota_movimientos
    transversal = (not degenerada) and rango_movimientos == cota_movimientos
    valido = bool(
        en_nucleo
        and rango_r <= cota
        and (degenerada or (transversal and rango_r <= cota_maxwell))
    )
    return {
        "n": n,
        "d": dim,
        "E": len(aristas),
        "r": afin,
        "cota_movimientos": cota_movimientos,
        "rango_movimientos": rango_movimientos,
        "transversal": bool(transversal),
        "en_nucleo": bool(en_nucleo),
        "rankR": rango_r,
        "cota": cota,
        "cota_maxwell": cota_maxwell,
        "holgura": cota - rango_r,
        "holgura_maxwell": cota_maxwell - rango_r,
        "igualdad": bool(transversal and rango_r == cota_maxwell),
        "degenerada": bool(degenerada),
        "s": len(aristas) - rango_r,
        "se_cumple": valido,
    }


def _puntos(lista):
    return [tuple(Fraction(x) for x in p) for p in lista]


def _completo(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def _octaedro(d):
    return [tuple(Fraction(1) if t == i else Fraction(0) for t in range(d))
            for i in range(d)] + \
           [tuple(Fraction(-1) if t == i else Fraction(0) for t in range(d))
            for i in range(d)]


def _cubo(d):
    return [tuple(Fraction(1 if (mascara >> t) & 1 else -1)
                  for t in range(d)) for mascara in range(1 << d)]


def _celda24():
    vistos = set()
    salida = []
    for a in range(4):
        for b in range(4):
            if a == b:
                continue
            for sa in (-1, 1):
                for sb in (-1, 1):
                    vector = [0, 0, 0, 0]
                    vector[a] = sa
                    vector[b] = sb
                    clave = tuple(vector)
                    if clave not in vistos:
                        vistos.add(clave)
                        salida.append(tuple(Fraction(x) for x in clave))
    return salida


def _aristas_por_distancia(puntos, cuadrado):
    salida = []
    for i in range(len(puntos)):
        for j in range(i + 1, len(puntos)):
            distancia = sum((puntos[i][t] - puntos[j][t]) ** 2
                            for t in range(len(puntos[i])))
            if distancia == cuadrado:
                salida.append((i, j))
    return salida


@_memo
def _casos_cota():
    """Banco determinista de configuraciones para ``H_UNI_135``."""
    k4 = _puntos(((0, 0), (1, 0), (0, 1), (1, 1)))
    k5 = _puntos(((0, 0), (1, 0), (0, 1), (1, 1), (2, 3)))
    k6 = _puntos(((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1),
                  (1, 1, 1), (2, 3, 5)))
    octa3 = _octaedro(3)
    octa4 = _octaedro(4)
    cubo4 = _cubo(4)
    celda = _celda24()
    coplanar = _puntos(((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0),
                        (2, 3, 0)))
    colineal = _puntos(((0, 0, 0), (1, 0, 0), (2, 0, 0), (3, 0, 0)))
    return {
        "k4_r2": (k4, _completo(4), 2),
        "k5_r2": (k5, _completo(5), 2),
        "k6_r3": (k6, _completo(6), 3),
        "octaedro_r3": (octa3, _aristas_por_distancia(octa3, 2), 3),
        "ortoplex_r4": (octa4, _aristas_por_distancia(octa4, 2), 4),
        "cubo_r4": (cubo4, _aristas_por_distancia(cubo4, 4), 4),
        "celda24_r4": (celda, _aristas_por_distancia(celda, 2), 4),
        "coplanar_r3": (coplanar, _completo(5), 3),
        "colineal_r3": (colineal, [(i, i + 1) for i in range(3)], 3),
    }


def ley_cota_universal(casos, sesenta=None):
    """``H_UNI_135``: ``rango R <= d n - C(d+1, 2)``."""
    detalle = {}
    igualdades = []
    degenerados = []
    contraejemplos = []
    ok = True
    for nombre in sorted(casos):
        puntos, aristas, dim = casos[nombre]
        datos = _datos_cota(puntos, aristas, dim)
        if datos["igualdad"]:
            igualdades.append(nombre)
        if datos["degenerada"]:
            degenerados.append(nombre)
            if datos["rankR"] > datos["cota_maxwell"]:
                contraejemplos.append(nombre)
        ok = ok and datos["se_cumple"]
        detalle[nombre] = datos

    if sesenta is not None:
        movimientos = sesenta["movimientos_independientes"]
        cota_movimientos = _binom(_DIMENSION + 1, 2)
        cota_maxwell = _DIMENSION * sesenta["vertices"] - cota_movimientos
        rango_r = sesenta["rango_exacto"]
        afin = sesenta["dim_afin"]
        datos = {
            "n": sesenta["vertices"],
            "d": _DIMENSION,
            "E": sesenta["aristas"],
            "r": afin,
            "cota_movimientos": cota_movimientos,
            "rango_movimientos": movimientos,
            "transversal": bool(movimientos == cota_movimientos),
            "en_nucleo": bool(sesenta["movimientos_en_nucleo"]),
            "rankR": rango_r,
            "cota": _DIMENSION * sesenta["vertices"] - movimientos,
            "cota_maxwell": cota_maxwell,
            "holgura": (_DIMENSION * sesenta["vertices"] - movimientos
                        - rango_r),
            "holgura_maxwell": cota_maxwell - rango_r,
            "igualdad": bool(rango_r == cota_maxwell),
            "degenerada": bool(afin < _DIMENSION),
            "s": sesenta["s"],
            "se_cumple": bool(
                sesenta["movimientos_en_nucleo"]
                and movimientos == cota_movimientos
                and rango_r == cota_maxwell),
        }
        detalle["sesenta_celdas"] = datos
        if datos["igualdad"]:
            igualdades.append("sesenta_celdas")
        ok = ok and datos["se_cumple"]

    return {
        "nombre": "H_UNI_135",
        "casos": detalle,
        "igualdades": igualdades,
        "degenerados": degenerados,
        "contraejemplos": contraejemplos,
        "formula": "rank R <= d n - C(d+1, 2)",
        "movimientos_maxwell": "d + C(d, 2) = C(d+1, 2)",
        "se_cumple": bool(ok and not contraejemplos),
        "enunciado": (
            "Si n puntos generan afinmente R^d, los d campos de traslacion "
            "y los C(d,2) giros de so(d) son C(d+1,2) campos independientes "
            "en ker R; luego rango R <= d n - C(d+1,2).  La igualdad se "
            "alcanza en K4/R^2, K5/R^2, K6/R^3, el octaedro R^3, el "
            "24-celdas R^4 y las 600-celdas R^4 (470 = 4*120 - 10).  En "
            "configuraciones degeneradas el rango de los movimientos puede "
            "ser menor que C(d+1,2): la cota se usa con su valor real "
            "d n - rango(movimientos) y la diferencia con el conteo de "
            "Maxwell se documenta sin retocar el enunciado."),
    }


# ---------------------------------------------------------------------------
# 600-celdas: vertices, aristas y rango exacto
# ---------------------------------------------------------------------------

def _permutaciones_pares():
    """Las ``12`` permutaciones pares de ``S_4``."""
    salida = []
    for p in itertools.permutations(range(4)):
        inversiones = sum(1 for i in range(4) for j in range(i + 1, 4)
                          if p[i] > p[j])
        if inversiones % 2 == 0:
            salida.append(p)
    return salida


def _vertices():
    """Las ``120`` vertices de las 600-celdas sobre ``Q(sqrt 5)``.

    Tres orbitas: ``8`` vertices ``+-e_a``, ``16`` con todas las
    coordenadas ``+-1/2`` y ``96`` obtenidos de ``(phi/2, 1/2,
    1/(2 phi), 0)`` por permutaciones pares y cambios de signo.
    """
    phi = _F5(1, 1) / _F5(2)
    medio = _F5(1) / _F5(2)
    inv2phi = (phi - _F5(1)) / _F5(2)
    vertices = []
    for posicion in range(_DIMENSION):
        for signo in (1, -1):
            v = [_F5(0)] * _DIMENSION
            v[posicion] = _F5(signo)
            vertices.append(tuple(v))
    for signos in itertools.product((1, -1), repeat=_DIMENSION):
        vertices.append(tuple(_F5(s) * medio for s in signos))
    base = (phi * medio, medio, inv2phi, _F5(0))
    for permutacion in _permutaciones_pares():
        for signos in itertools.product((1, -1), repeat=3):
            v = [_F5(0)] * _DIMENSION
            for i in range(3):
                v[permutacion[i]] = base[i] * _F5(signos[i])
            vertices.append(tuple(v))
    return vertices


def _distancia2(x, y):
    total = _F5(0)
    for k in range(_DIMENSION):
        d = x[k] - y[k]
        total = total + d * d
    return total


def _aristas(vertices):
    """Las ``720`` aristas: pares a distancia cuadrada minima."""
    minimo = None
    n = len(vertices)
    for i in range(n):
        for j in range(i + 1, n):
            valor = _distancia2(vertices[i], vertices[j])
            if _signo5(valor) <= 0:
                continue
            if minimo is None or _signo5(valor - minimo) < 0:
                minimo = valor
    aristas = []
    for i in range(n):
        for j in range(i + 1, n):
            if _distancia2(vertices[i], vertices[j]) == minimo:
                aristas.append((i, j))
    return aristas


def _involucion(vertices):
    """Indice del vertice antipodal ``-v`` para cada vertice ``v``."""
    indice = {v: i for i, v in enumerate(vertices)}
    return [indice[tuple(-c for c in v)] for v in vertices]


def _raiz5(p):
    for r in range(p):
        if (r * r) % p == 5:
            return r
    return None


def _mod(x, p, r):
    """Reduce ``a + b sqrt 5`` a ``F_p`` con ``sqrt 5 -> r``."""
    a, b = x.a, x.b
    na = (a.numerator % p) * pow(a.denominator % p, p - 2, p) % p
    nb = (b.numerator % p) * pow(b.denominator % p, p - 2, p) % p
    return (na + nb * r) % p


def _rango_mod(filas, n_columnas, p):
    matriz = [list(fila) for fila in filas]
    n_filas = len(matriz)
    rango = 0
    for columna in range(n_columnas):
        pivote = None
        for i in range(rango, n_filas):
            if matriz[i][columna]:
                pivote = i
                break
        if pivote is None:
            continue
        matriz[rango], matriz[pivote] = matriz[pivote], matriz[rango]
        fila_pivote = matriz[rango]
        inverso = pow(fila_pivote[columna], p - 2, p)
        for j in range(columna, n_columnas):
            fila_pivote[j] = fila_pivote[j] * inverso % p
        for i in range(rango + 1, n_filas):
            fila = matriz[i]
            factor = fila[columna]
            if factor:
                for j in range(columna, n_columnas):
                    fila[j] = (fila[j] - factor * fila_pivote[j]) % p
        rango += 1
        if rango == n_filas:
            break
    return rango


def _rango_modular(vertices, aristas, p):
    raiz = _raiz5(p)
    if raiz is None:
        return None
    n = len(vertices)
    coords = [[_mod(c, p, raiz) for c in v] for v in vertices]
    filas = []
    for i, j in aristas:
        fila = [0] * (_DIMENSION * n)
        for k in range(_DIMENSION):
            fila[_DIMENSION * i + k] = (coords[i][k] - coords[j][k]) % p
            fila[_DIMENSION * j + k] = (coords[j][k] - coords[i][k]) % p
        filas.append(fila)
    return _rango_mod(filas, _DIMENSION * n, p)


@_memo
def _marco_600():
    vertices = _vertices()
    return vertices, _aristas(vertices)


@_memo
def datos_600():
    """Recomputa todos los invariantes exactos de las 600-celdas."""
    vertices, aristas = _marco_600()
    sigma = _involucion(vertices)
    movimientos = _movimientos(vertices, _DIMENSION, q5=True)
    n = len(vertices)

    grados = [0] * n
    for i, j in aristas:
        grados[i] += 1
        grados[j] += 1

    representantes = sorted({min(i, sigma[i]) for i in range(n)})
    rango_afin = _rango_afin(vertices, _DIMENSION, q5=True)
    rango_reps = _rango5(
        [[_F5(1)] + list(vertices[r]) for r in representantes],
        _DIMENSION + 1)

    rango_movimientos = _rango5([list(m) for m in movimientos],
                                _DIMENSION * n)

    rangos = {}
    for p in _PRIMOS:
        rangos[str(p)] = _rango_modular(vertices, aristas, p)

    cota = _DIMENSION * n - _MOVIMIENTOS
    rango_modular_maximo = max(rangos.values())
    rango_exacto = (rango_modular_maximo
                    if rango_modular_maximo == cota else None)

    return {
        "vertices": n,
        "aristas": len(aristas),
        "grado": sorted(set(grados)),
        "pares_antipodales": len(representantes),
        "sin_puntos_fijos": all(sigma[i] != i for i in range(n)),
        "involucion": all(sigma[sigma[i]] == i for i in range(n)),
        "aristas_antipodales": all(
            (min(sigma[i], sigma[j]), max(sigma[i], sigma[j]))
            in set(aristas) for i, j in aristas),
        "rango_homogeneo": rango_afin + 1,
        "dim_afin": rango_afin,
        "rango_representantes": rango_reps,
        "dim_W": n - (rango_afin + 1),
        "dim_W_antipodal": len(representantes) - rango_reps,
        "movimientos": len(movimientos),
        "movimientos_independientes": rango_movimientos,
        "movimientos_en_nucleo": all(
            _en_nucleo(vertices, aristas, m, _DIMENSION, q5=True)
            for m in movimientos),
        "cota_maxwell": cota,
        "rangos_modulares": rangos,
        "rango_modular_maximo": rango_modular_maximo,
        "rango_exacto": rango_exacto,
        "s": None if rango_exacto is None else len(aristas) - rango_exacto,
    }


def ley_cierre_600(datos):
    """``H_UNI_136``: cierre exacto de la conjetura ``s = 250``."""
    ok = bool(
        datos["vertices"] == _VERTICES
        and datos["aristas"] == _ARISTAS
        and datos["grado"] == [_GRADO]
        and datos["pares_antipodales"] == _VERTICES // 2
        and datos["sin_puntos_fijos"]
        and datos["involucion"]
        and datos["aristas_antipodales"]
        and datos["rango_homogeneo"] == _DIMENSION + 1
        and datos["dim_afin"] == _DIMENSION
        and datos["dim_W"] == _VERTICES - (_DIMENSION + 1)
        and datos["dim_W_antipodal"] == _VERTICES // 2 - (_DIMENSION + 1)
        and datos["movimientos"] == _MOVIMIENTOS
        and datos["movimientos_independientes"] == _MOVIMIENTOS
        and datos["movimientos_en_nucleo"]
        and datos["cota_maxwell"] == _DIMENSION * _VERTICES - _MOVIMIENTOS
        and all(r == datos["cota_maxwell"]
                for r in datos["rangos_modulares"].values())
        and datos["rango_exacto"] == datos["cota_maxwell"]
        and datos["s"] == _ARISTAS - datos["cota_maxwell"])
    return {
        "nombre": "H_UNI_136",
        "detalle": datos,
        "cotas": {
            "superior": datos["cota_maxwell"],
            "inferior_modular": datos["rango_modular_maximo"],
            "primos": list(_PRIMOS),
            "rango": datos["rango_exacto"],
            "s": datos["s"],
        },
        "conjetura_resuelta": {
            "nombre": "600-celdas",
            "s": 250,
            "resuelta": True,
            "referencia": "H_UNI_124",
            "metodo": ("cota universal de movimientos triviales + rango "
                       "modular exacto en siete primos"),
        },
        "se_cumple": ok,
        "enunciado": (
            "Las 600-celdas (120 vertices, 720 aristas, 12-regular) "
            "admiten 10 movimientos triviales independientes en ker R, "
            "luego rango R <= 470; la reduccion exacta modulo 11, 19, 29, "
            "31, 41, 59 y 61 da rango R = 470.  Por H_UNI_122, "
            "s = 720 - 470 = 250, dim W = 115 y dim W_+ = 55."),
    }


# ---------------------------------------------------------------------------
# H_UNI_137: cables universales (alternativa de Gordan)
# ---------------------------------------------------------------------------

def _cota_absoluta(valor, q5):
    """Cota racional exacta de ``|valor|`` en el campo usado."""
    if q5:
        return abs(valor.a) + 3 * abs(valor.b)
    return abs(valor)


def _techo(valor):
    """Menor entero ``>= valor`` para un ``Fraction``."""
    return -((-valor.numerator) // valor.denominator)


def _base_funcional(puntos, dim, factor):
    """Base entera ``M`` que separa lexicograficamente los puntos."""
    q5 = _es_q5(puntos)
    maximo = Fraction(0)
    for p in puntos:
        for t in range(dim):
            cota = _cota_absoluta(p[t], q5)
            if cota > maximo:
                maximo = cota
    return factor * (_techo(maximo) + 1)


def _testigo_gordan(puntos, aristas, dim):
    """Certificado ``y = e_i (x) l`` con ``R y >= 0`` y ``R y != 0``."""
    q5 = _es_q5(puntos)
    cero = _cero(q5)
    n = len(puntos)
    grados = [0] * n
    for a, b in aristas:
        grados[a] += 1
        grados[b] += 1
    intentos = []
    for factor in (16, 128, 1024, 8192):
        base = _base_funcional(puntos, dim, factor)
        coefs = [base ** t for t in range(dim)]
        valores = []
        for p in puntos:
            total = cero
            for t in range(dim):
                total = total + _elem(coefs[t], q5) * p[t]
            valores.append(total)
        indice = 0
        for i in range(1, n):
            if _signo(valores[i] - valores[indice], q5) > 0:
                indice = i
        maximo = valores[indice]
        unico = all(_signo(maximo - valores[i], q5) > 0
                    for i in range(n) if i != indice)
        intentos.append(bool(unico))
        if not unico:
            continue
        y = [cero] * (dim * n)
        for t in range(dim):
            y[dim * indice + t] = _elem(coefs[t], q5)
        rty = []
        for a, b in aristas:
            total = cero
            for t in range(dim):
                total = total + ((puntos[a][t] - puntos[b][t])
                                 * y[dim * a + t]
                                 + (puntos[b][t] - puntos[a][t])
                                 * y[dim * b + t])
            rty.append(total)
        no_negativo = all(_signo(valor, q5) >= 0 for valor in rty)
        estrictos = sum(1 for valor in rty if _signo(valor, q5) > 0)
        return {
            "vertice": indice,
            "funcional": coefs,
            "base": base,
            "maximo": _texto(maximo, q5),
            "unico_maximo": True,
            "intentos": len(intentos),
            "grado_vertice": grados[indice],
            "rty_no_negativo": bool(no_negativo),
            "rty_no_nulo": bool(estrictos > 0),
            "rty_estrictos": estrictos,
            "se_cumple": bool(no_negativo and estrictos > 0),
        }
    return {
        "unico_maximo": False,
        "intentos": len(intentos),
        "se_cumple": False,
    }


def _simplex_negativo(d):
    """``d+1`` direcciones del simplejo regular en el hiperplano suma cero."""
    m = d + 1
    media = Fraction(1, m)
    vectores = [tuple((_uno(False) if k == i else _cero(False)) - media
                      for k in range(m)) for i in range(m)]
    gram = [[sum((a * b for a, b in zip(v, w)), _cero(False))
             for w in vectores] for v in vectores]
    negativos = all(gram[i][j] < 0
                    for i in range(m) for j in range(m) if i != j)
    diagonal = all(gram[i][i] == Fraction(d, m) for i in range(m))
    rango = _rango([list(v) for v in vectores])
    return {
        "d": d,
        "n": m,
        "rango": rango,
        "pares": m * (m - 1) // 2,
        "gram_negativa": bool(negativos),
        "diagonal": bool(diagonal),
        "suma_nula": all(sum(v, _cero(False)) == 0 for v in vectores),
        "se_cumple": bool(negativos and diagonal and rango == d),
    }


def _caso_k33():
    """``K3,3`` plano: testigo con ``s = 1`` y sin rigidez (``H_UNI_133``)."""
    puntos = _puntos(((0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (2, 1)))
    aristas = [(i, j) for i in range(3) for j in range(3, 6)]
    return puntos, aristas, 2


def ley_cables(casos, vertices, aristas, sesenta):
    """``H_UNI_137``: no hay autotension no nula de solo cables."""
    certificados = {}
    ok = True
    for nombre in sorted(casos):
        puntos, aristas_caso, dim = casos[nombre]
        testigo = _testigo_gordan(puntos, aristas_caso, dim)
        testigo["n"] = len(puntos)
        testigo["d"] = dim
        testigo["E"] = len(aristas_caso)
        testigo["s"] = len(aristas_caso) - _rango_rigidez(
            puntos, aristas_caso, dim)
        ok = ok and testigo["se_cumple"]
        certificados[nombre] = testigo

    k33, aristas33, dim33 = _caso_k33()
    testigo33 = _testigo_gordan(k33, aristas33, dim33)
    testigo33["n"] = len(k33)
    testigo33["d"] = dim33
    testigo33["E"] = len(aristas33)
    testigo33["s"] = len(aristas33) - _rango_rigidez(k33, aristas33, dim33)
    ok = ok and testigo33["se_cumple"]
    certificados["k3_3_plano"] = testigo33

    testigo600 = _testigo_gordan(vertices, aristas, _DIMENSION)
    testigo600["n"] = len(vertices)
    testigo600["d"] = _DIMENSION
    testigo600["E"] = len(aristas)
    testigo600["s"] = sesenta["s"]
    ok = ok and testigo600["se_cumple"]
    certificados["sesenta_celdas"] = testigo600

    simplejos = {}
    for d in (2, 3, 4):
        caso = _simplex_negativo(d)
        simplejos[str(d)] = caso
        ok = ok and caso["se_cumple"]

    return {
        "nombre": "H_UNI_137",
        "certificados": certificados,
        "simplejos": simplejos,
        "cota_simplejo": "d + 1",
        "alternativa": "Gordan: R.T Omega = 0 con Omega > 0  o  R y >= 0, R y != 0",
        "se_cumple": bool(ok),
        "enunciado": (
            "No existe autotension no nula con Omega_e < 0 en todas las "
            "aristas: si la hubiera, -Omega > 0 viviria en ker R^T y "
            "contradiria la alternativa de Gordan certificada por "
            "y = e_i (x) l, con l entero generico en un vertice extremo, "
            "R y >= 0 y R y != 0.  En R^d el maximo numero de direcciones "
            "con productos escalares dos a dos negativos es d+1, "
            "alcanzado por el simplejo regular (Gram de rango d con "
            "entradas no diagonales -1/(d+1))."),
    }


# ---------------------------------------------------------------------------
# Construccion
# ---------------------------------------------------------------------------

def construir_sesenta_celdas_y_cables():
    """Construye el bloque ``v0.28.0`` del recibo."""
    if _CACHE:
        return copy.deepcopy(_CACHE[0])
    datos = datos_600()
    vertices, aristas = _marco_600()
    casos = _casos_cota()
    cota = ley_cota_universal(casos, sesenta=datos)
    cierre = ley_cierre_600(datos)
    cables = ley_cables(casos, vertices, aristas, datos)
    leyes = {
        "H_UNI_135": cota,
        "H_UNI_136": cierre,
        "H_UNI_137": cables,
    }
    bloque = {
        "cota_universal": cota,
        "sesenta_celdas": datos,
        "cables": cables,
        "leyes": leyes,
        "todas": bool(all(ley["se_cumple"] for ley in leyes.values())),
        "limites": {
            "casos_cota": len(cota["casos"]),
            "igualdades_cota": len(cota["igualdades"]),
            "degenerados_cota": len(cota["degenerados"]),
            "contraejemplos_cota": len(cota["contraejemplos"]),
            "vertices_600": datos["vertices"],
            "aristas_600": datos["aristas"],
            "rango_600": datos["rango_exacto"],
            "s_600": datos["s"],
            "dim_W_600": datos["dim_W"],
            "dim_W_antipodal_600": datos["dim_W_antipodal"],
            "primos_600": len(_PRIMOS),
            "casos_cables": len(cables["certificados"]),
            "simplejos": len(cables["simplejos"]),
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
    "datos_600",
    "ley_cota_universal",
    "ley_cierre_600",
    "ley_cables",
    "construir_sesenta_celdas_y_cables",
]
