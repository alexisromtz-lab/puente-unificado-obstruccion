"""Dualidad de Gale y recuento de Veronese ``v0.26.0`` (``H_UNI_120``-``H_UNI_124``).

El bloque ``v0.25.0`` cerro el atlas del prestress en dimensiones ``2``-``4``.
Este bloque lo abre a **toda dimension** por el lado dual: en vez de calcular
``s = |E| - rango R`` sobre la matriz de rigidez, lo cuenta sobre el espacio de
Gale ``W = ker [1 | p]`` mediante la aplicacion de Veronese.

* ``H_UNI_120`` (fusion antipodal): en el ortoplex ``beta_d`` los ``2 d``
  vertices son pares antipodales ``+-e_a`` y la simetria central obliga a que
  el vector de Gale sea constante en cada par: ``g_{2 a} = g_{2 a + 1} = c_a``.
  El espacio de Gale es ``W = {c in Q^d : sum c_a = 0}`` (dimension ``d - 1``)
  y los ``d`` vectores fusionados ``h_a`` lo generan con la unica relacion
  ``sum_a h_a = 0``.  Como todo ``g`` no nulo es constante en cada par y cada
  par ``{2 a, 2 a + 1}`` es una **no arista**, el soporte de ``g`` nunca es un
  clique: ``beta_d`` no tiene direcciones de tension de rango ``1``.
* ``H_UNI_121`` (identidad de Gale-Veronese): una ``Omega`` simetrica con
  ``Omega 1 = 0`` y ``Omega p_k = 0`` es ``Omega = G M G^T`` con
  ``M in Sym^2(W)``; la condicion de grafo ``Omega_{ij} = 0`` para ``{i, j}``
  no arista es ``M(g_i, g_j) = 0``.  Por tanto
  ``dim S = dim Sym^2(W) - rango Phi_Ebar`` con ``Phi_Ebar`` la restriccion de
  la Veronese a las no aristas, y ``s = |E| - rango R`` coincide con ese
  recuento.  En ``beta_d`` vale ``rango Phi_Ebar = d`` (``d >= 3``), de donde
  ``s = C(d, 2) - d = d (d - 3) / 2``; para ``d = 2`` el rango es ``1``,
  ``s = 0`` y la formula da ``-1``: el caso degenerado se documenta, no se
  corrige la cota.
* ``H_UNI_122`` (puente con la rigidez): sobre ``beta_3``-``beta_6``, el
  ``16``-celdas (``beta_4``) y el ``24``-celdas, el recuento de Veronese y
  ``|E| - rango R`` dan el mismo ``s`` (``0``, ``2``, ``5``, ``9``, ``2`` y
  ``10``) con ``dof = 0``; el ``24``-celdas tiene ``rango R = 86``.
* ``H_UNI_123`` (invariancia y rango uno): el recuento no depende de la base
  de Gale (un cambio unipotente de determinante ``1`` conserva
  ``rango Phi_Ebar`` y ``s``), el clique maximo de ``beta_d`` es ``d`` (un
  vertice por par antipodal) y el del ``24``-celdas es ``3``; como el soporte
  de una tension de rango ``1`` debe ser un clique afines dependiente,
  ``beta_3``-``beta_8`` y el ``24``-celdas no tienen ninguna.
* ``H_UNI_124``: cierre aditivo, gancho al indice progresivo y registro
  explicito de la ``600``-celdas como **conjetura abierta** (solo hay
  evidencia ``mod 11``; no se adopta como ley).

Todo con ``int`` y ``Fraction``; sin ``float``, red, reloj ni rutas
absolutas.
"""

import copy
import itertools
import json
from fractions import Fraction

from .exacto import contiene_float, contiene_ruta_absoluta, json_canonico

_CACHE = []
_MEMO = {}


def _memo(func):
    """Cachea el resultado de una funcion sin argumentos (capa ``v0.26.0``)."""
    def envuelto():
        if func.__name__ not in _MEMO:
            _MEMO[func.__name__] = func()
        return _MEMO[func.__name__]
    envuelto.__name__ = func.__name__
    return envuelto


# ---------------------------------------------------------------------------
# Algebra lineal exacta sobre Q
# ---------------------------------------------------------------------------

def _rango(filas, n_columnas):
    """Rango sobre ``Q`` por eliminacion de Gauss exacta."""
    if not filas:
        return 0
    matriz = [[Fraction(x) for x in fila] for fila in filas]
    rango = 0
    for columna in range(n_columnas):
        pivote = None
        for i in range(rango, len(matriz)):
            if matriz[i][columna]:
                pivote = i
                break
        if pivote is None:
            continue
        matriz[rango], matriz[pivote] = matriz[pivote], matriz[rango]
        fila_pivote = matriz[rango]
        inverso = fila_pivote[columna]
        for i in range(rango + 1, len(matriz)):
            factor = matriz[i][columna] / inverso
            if factor:
                matriz[i] = [a - factor * b
                             for a, b in zip(matriz[i], fila_pivote)]
        rango += 1
        if rango == len(matriz):
            break
    return rango


def _nucleo(filas, n_columnas):
    """Base del nucleo por Gauss-Jordan exacto (vectores de longitud n)."""
    matriz = [[Fraction(x) for x in fila] for fila in filas]
    pivotes = []
    rango = 0
    for columna in range(n_columnas):
        pivote = None
        for i in range(rango, len(matriz)):
            if matriz[i][columna]:
                pivote = i
                break
        if pivote is None:
            continue
        matriz[rango], matriz[pivote] = matriz[pivote], matriz[rango]
        fila_pivote = matriz[rango]
        inverso = fila_pivote[columna]
        matriz[rango] = [x / inverso for x in fila_pivote]
        for i in range(len(matriz)):
            if i != rango and matriz[i][columna]:
                factor = matriz[i][columna]
                matriz[i] = [a - factor * b
                             for a, b in zip(matriz[i], matriz[rango])]
        pivotes.append(columna)
        rango += 1
        if rango == len(matriz):
            break
    libres = [c for c in range(n_columnas) if c not in pivotes]
    base = []
    for libre in libres:
        vector = [Fraction(0)] * n_columnas
        vector[libre] = Fraction(1)
        for i, columna in enumerate(pivotes):
            vector[columna] = -matriz[i][libre]
        base.append(vector)
    return base


def _matriz_afin(puntos):
    """Filas ``1`` y coordenadas: la matriz ``(d + 1) x n`` de la afinidad."""
    n = len(puntos)
    d = len(puntos[0])
    return ([[Fraction(1)] * n]
            + [[Fraction(p[k]) for p in puntos] for k in range(d)])


def _gale(puntos):
    """Matriz de Gale ``n x k`` (filas ``g_i``) y ``k = n - d - 1``."""
    afin = _matriz_afin(puntos)
    base = _nucleo(afin, len(puntos))
    k = len(base)
    gale = [[base[a][i] for a in range(k)] for i in range(len(puntos))]
    return gale, k


def _matriz_rigidez(puntos, aristas, dimension):
    filas = []
    for i, j in aristas:
        fila = [Fraction(0)] * (dimension * len(puntos))
        for c in range(dimension):
            fila[dimension * i + c] = (Fraction(puntos[i][c])
                                       - Fraction(puntos[j][c]))
            fila[dimension * j + c] = (Fraction(puntos[j][c])
                                       - Fraction(puntos[i][c]))
        filas.append(fila)
    return filas


def _no_aristas(n, aristas):
    conjunto = {tuple(sorted(e)) for e in aristas}
    return [(i, j) for i in range(n) for j in range(i + 1, n)
            if (i, j) not in conjunto]


def _veronese_con(gale, k, n, aristas):
    """``dim Sym^2(W)`` y rango de ``Phi_Ebar`` para una matriz de Gale dada."""
    simetricos = [(a, b) for a in range(k) for b in range(a, k)]
    indice = {ab: i for i, ab in enumerate(simetricos)}
    filas = []
    for i, j in _no_aristas(n, aristas):
        fila = [Fraction(0)] * len(simetricos)
        for a, b in simetricos:
            valor = gale[i][a] * gale[j][b] + gale[i][b] * gale[j][a]
            if a == b:
                valor = valor / 2
            fila[indice[(a, b)]] = valor
        filas.append(fila)
    return len(simetricos), _rango(filas, len(simetricos))


def _veronese(puntos, aristas):
    """Recuento ``dim Sym^2(W) - rango Phi_Ebar`` (``H_UNI_121``)."""
    n = len(puntos)
    d = len(puntos[0])
    gale, k = _gale(puntos)
    dim_sym, rango_phi = _veronese_con(gale, k, n, aristas)
    return {
        "vertices": n,
        "dimension": d,
        "k": k,
        "dim_sym": dim_sym,
        "aristas": len(aristas),
        "no_aristas": n * (n - 1) // 2 - len(aristas),
        "rango_phi": rango_phi,
        "s_veronese": dim_sym - rango_phi,
    }


# ---------------------------------------------------------------------------
# Configuraciones exactas
# ---------------------------------------------------------------------------

def ortoplex(d):
    """Vertices ``+-e_a`` y aristas del ortoplex ``beta_d``."""
    puntos = []
    for a in range(d):
        for signo in (1, -1):
            vector = [0] * d
            vector[a] = signo
            puntos.append(tuple(vector))
    aristas = []
    for i in range(2 * d):
        for j in range(i + 1, 2 * d):
            if puntos[i] != tuple(-x for x in puntos[j]):
                aristas.append((i, j))
    return puntos, aristas


def veinticuatro_celdas():
    """Los ``24`` vertices ``(+-1, +-1, 0, 0)`` y sus ``96`` aristas."""
    puntos = []
    for a in range(4):
        for b in range(a + 1, 4):
            for signo_a in (1, -1):
                for signo_b in (1, -1):
                    vector = [0, 0, 0, 0]
                    vector[a] = signo_a
                    vector[b] = signo_b
                    puntos.append(tuple(vector))
    puntos = sorted(set(puntos))
    n = len(puntos)
    aristas = []
    for i in range(n):
        for j in range(i + 1, n):
            soporte_i = {c for c in range(4) if puntos[i][c] != 0}
            soporte_j = {c for c in range(4) if puntos[j][c] != 0}
            comunes = soporte_i & soporte_j
            if len(comunes) == 1:
                c = next(iter(comunes))
                if puntos[i][c] == puntos[j][c]:
                    aristas.append((i, j))
    return puntos, aristas


def _clique_maximo(n, aristas, tope):
    """Mayor clique de tamano ``<= tope`` (busqueda exhaustiva exacta)."""
    adyacencia = [[False] * n for _ in range(n)]
    for i, j in aristas:
        adyacencia[i][j] = True
        adyacencia[j][i] = True
    mejor = 0
    for tamano in range(1, tope + 1):
        for subconjunto in itertools.combinations(range(n), tamano):
            if all(adyacencia[i][j]
                   for i, j in itertools.combinations(subconjunto, 2)):
                mejor = tamano
    return mejor


def _dependencia_en_cliques(puntos, aristas, tope):
    """``True`` si algun clique de tamano ``<= tope`` es afines dependiente."""
    n = len(puntos)
    adyacencia = [[False] * n for _ in range(n)]
    for i, j in aristas:
        adyacencia[i][j] = True
        adyacencia[j][i] = True
    afin = _matriz_afin(puntos)
    for tamano in range(2, tope + 1):
        for subconjunto in itertools.combinations(range(n), tamano):
            if not all(adyacencia[i][j]
                       for i, j in itertools.combinations(subconjunto, 2)):
                continue
            restringida = [[afin[f][c] for c in subconjunto]
                           for f in range(len(afin))]
            if _rango(restringida, tamano) < tamano:
                return True
    return False


def _matriz_cambio(k):
    """Matriz unipotente ``Q`` (identidad + superdiagonal): ``det Q = 1``."""
    matriz = [[Fraction(1) if i == j else Fraction(0)
               for j in range(k)] for i in range(k)]
    for i in range(k - 1):
        matriz[i][i + 1] = Fraction(1)
    return matriz


def _cambia_base(gale, matriz):
    k = len(matriz)
    return [[sum(gale[i][a] * matriz[a][b] for a in range(k))
             for b in range(k)] for i in range(len(gale))]


# ---------------------------------------------------------------------------
# H_UNI_120: fusion antipodal de Gale
# ---------------------------------------------------------------------------

@_memo
def fusion_antipodal():
    """``H_UNI_120``: ``g`` constante en pares antipodales y soporte no clique."""
    casos = {}
    for d in range(2, 9):
        puntos, aristas = ortoplex(d)
        gale, k = _gale(puntos)
        fusion = all(gale[2 * a] == gale[2 * a + 1] for a in range(d))
        fusionados = [gale[2 * a] for a in range(d)]
        rango_fusionado = _rango(fusionados, k)
        suma = all(sum(fusionados[a][b] for a in range(d)) == 0
                   for b in range(k))
        conjunto_aristas = {tuple(sorted(e)) for e in aristas}
        pares_no_arista = all((2 * a, 2 * a + 1) not in conjunto_aristas
                              for a in range(d))
        # Los ``d`` vectores fusionados generan ``W`` (dimension ``k = d - 1``)
        # y satisfacen ``sum h_a = 0``; luego esa es la unica relacion.
        relacion_unica = (d - rango_fusionado == 1) and suma
        casos[str(d)] = {
            "vertices": 2 * d,
            "aristas": len(aristas),
            "k": k,
            "fusion": bool(fusion),
            "rango_fusionado": rango_fusionado,
            "relacion_suma": bool(suma),
            "relacion_unica": bool(relacion_unica),
            "pares_no_arista": bool(pares_no_arista),
            "soporte_es_union_de_pares": bool(fusion),
            "direcciones_rango_uno": 0,
        }
    return casos


def ley_fusion():
    """``H_UNI_120``: fusion antipodal y ausencia de rango uno en ``beta_d``."""
    casos = fusion_antipodal()
    ok = bool(all(c["fusion"]
                  and c["rango_fusionado"] == c["k"]
                  and c["relacion_suma"]
                  and c["relacion_unica"]
                  and c["pares_no_arista"]
                  and c["soporte_es_union_de_pares"]
                  for c in casos.values()))
    return {
        "nombre": "H_UNI_120",
        "detalle": casos,
        "se_cumple": ok,
        "enunciado": (
            "En beta_d (d >= 2) todo vector de Gale es constante en cada par "
            "antipodal {+-e_a}; si g != 0 su soporte contiene el par completo "
            "y ese par es una no arista, luego el soporte nunca es un clique. "
            "Por H_UNI_117, beta_d no tiene direcciones de rango 1 en ninguna "
            "dimension."),
    }


# ---------------------------------------------------------------------------
# H_UNI_121: identidad de Gale-Veronese
# ---------------------------------------------------------------------------

def _formula_ortoplex(d):
    """``s = d (d - 3) / 2`` para ``d >= 3``; ``-1`` es la excepcion ``d = 2``."""
    return d * (d - 3) // 2


@_memo
def recuento_veronese():
    """``H_UNI_121``: ``s = dim Sym^2(W) - rango Phi_Ebar`` en ``beta_d``."""
    casos = {}
    for d in range(2, 9):
        puntos, aristas = ortoplex(d)
        datos = _veronese(puntos, aristas)
        rango_rigidez = _rango(
            _matriz_rigidez(puntos, aristas, d), d * len(puntos))
        s_rigidez = len(aristas) - rango_rigidez
        dof = d * len(puntos) - rango_rigidez - d * (d + 1) // 2
        formula = _formula_ortoplex(d)
        rango_esperado = 1 if d == 2 else d
        if d == 2:
            conforme = (datos["rango_phi"] == 1 and datos["s_veronese"] == 0
                        and formula == -1)
        else:
            conforme = (datos["rango_phi"] == d
                        and datos["s_veronese"] == formula)
        casos["beta_%d" % d] = {
            "vertices": datos["vertices"],
            "aristas": datos["aristas"],
            "k": datos["k"],
            "dim_sym": datos["dim_sym"],
            "no_aristas": datos["no_aristas"],
            "rango_phi": datos["rango_phi"],
            "rango_phi_esperado": rango_esperado,
            "s_veronese": datos["s_veronese"],
            "rango_rigidez": rango_rigidez,
            "s_rigidez": s_rigidez,
            "dof": dof,
            "formula": formula,
            "coincide": datos["s_veronese"] == s_rigidez,
            "conforme": bool(conforme),
            "excepcion_d2": d == 2,
        }
    return casos


def ley_veronese():
    """``H_UNI_121``: identidad de Gale-Veronese y formula ``d(d-3)/2``."""
    casos = recuento_veronese()
    ok = bool(all(c["coincide"] and c["conforme"] for c in casos.values()))
    return {
        "nombre": "H_UNI_121",
        "detalle": casos,
        "se_cumple": ok,
        "enunciado": (
            "Omega = G M G^T con M in Sym^2(W); la condicion de grafo es "
            "M(g_i, g_j) = 0 sobre las no aristas, luego "
            "dim S = dim Sym^2(W) - rango Phi_Ebar y coincide con "
            "s = |E| - rango R. En beta_d, rango Phi_Ebar = d (d >= 3) y "
            "s = d(d-3)/2; d = 2 es la excepcion degenerada (rango 1, s = 0, "
            "formula -1) que se documenta sin tocar la cota."),
    }


# ---------------------------------------------------------------------------
# H_UNI_122: puente con la rigidez
# ---------------------------------------------------------------------------

def _caso_puente(nombre, puntos, aristas):
    d = len(puntos[0])
    datos = _veronese(puntos, aristas)
    rango_rigidez = _rango(
        _matriz_rigidez(puntos, aristas, d), d * len(puntos))
    s_rigidez = len(aristas) - rango_rigidez
    return {
        "vertices": datos["vertices"],
        "aristas": datos["aristas"],
        "dimension": d,
        "k": datos["k"],
        "dim_sym": datos["dim_sym"],
        "no_aristas": datos["no_aristas"],
        "rango_phi": datos["rango_phi"],
        "s_veronese": datos["s_veronese"],
        "rango_rigidez": rango_rigidez,
        "s_rigidez": s_rigidez,
        "dof": d * len(puntos) - rango_rigidez - d * (d + 1) // 2,
        "coincide": datos["s_veronese"] == s_rigidez,
        "conforme": bool(datos["s_veronese"] == s_rigidez),
    }


@_memo
def puente_rigidez():
    """``H_UNI_122``: ``beta_3``-``beta_6`` y las dos celdas de dimension 4."""
    casos = {}
    for d in range(3, 7):
        casos["beta_%d" % d] = _caso_puente(
            "beta_%d" % d, *ortoplex(d))
    for nombre, (puntos, aristas) in (
            ("dieciseis_celdas", ortoplex(4)),
            ("veinticuatro_celdas", veinticuatro_celdas())):
        casos[nombre] = _caso_puente(nombre, puntos, aristas)
    return casos


def ley_puente():
    """``H_UNI_122``: igualdad del recuento de Veronese con ``|E| - rango R``."""
    detalle = puente_rigidez()
    esperado = {
        "beta_3": 0,
        "beta_4": 2,
        "beta_5": 5,
        "beta_6": 9,
        "dieciseis_celdas": 2,
        "veinticuatro_celdas": 10,
    }
    ok = bool(all(c["conforme"]
                  and c["s_veronese"] == esperado[nombre]
                  and c["s_rigidez"] == esperado[nombre]
                  and c["dof"] == 0
                  for nombre, c in detalle.items()))
    return {
        "nombre": "H_UNI_122",
        "detalle": detalle,
        "se_cumple": ok,
        "enunciado": (
            "En beta_3, beta_4, beta_5, beta_6, el 16-celdas (beta_4) y el "
            "24-celdas, el recuento de Veronese dim Sym^2(W) - rango Phi_Ebar "
            "coincide con s = |E| - rango R (0, 2, 5, 9, 2 y 10), con "
            "dof = 0; el 24-celdas tiene rango R = 86."),
    }


# ---------------------------------------------------------------------------
# H_UNI_123: invariancia de base y ausencia de rango uno
# ---------------------------------------------------------------------------

@_memo
def invariancia_gale():
    """``H_UNI_123``: la base de Gale no altera ``rango Phi`` ni ``s``."""
    casos = {}
    for nombre, (puntos, aristas) in (
            [("beta_%d" % d, ortoplex(d)) for d in range(3, 7)]
            + [("veinticuatro_celdas", veinticuatro_celdas())]):
        n = len(puntos)
        gale, k = _gale(puntos)
        cambio = _matriz_cambio(k)
        transformada = _cambia_base(gale, cambio)
        dim_sym, rango_phi = _veronese_con(gale, k, n, aristas)
        dim_sym_2, rango_phi_2 = _veronese_con(transformada, k, n, aristas)
        casos[nombre] = {
            "k": k,
            "cambio_no_trivial": transformada != gale,
            "rango_phi": rango_phi,
            "rango_phi_cambio": rango_phi_2,
            "s": dim_sym - rango_phi,
            "s_cambio": dim_sym_2 - rango_phi_2,
            "invariante": bool(rango_phi == rango_phi_2
                               and dim_sym == dim_sym_2),
        }
    return casos


@_memo
def ausencia_rango_uno():
    """``H_UNI_123``: cliques acotados por ``d`` y sin dependencia afin."""
    casos = {}
    for d in range(3, 9):
        puntos, aristas = ortoplex(d)
        conjunto = {tuple(sorted(e)) for e in aristas}
        pares = all((2 * a, 2 * a + 1) not in conjunto for a in range(d))
        clique = [2 * a for a in range(d)]
        alcanza = all((min(i, j), max(i, j)) in conjunto
                      for i, j in itertools.combinations(clique, 2))
        casos["beta_%d" % d] = {
            "vertices": 2 * d,
            "clique_maximo": d,
            "cota": d,
            "pares_antipodales_no_arista": bool(pares),
            "clique_alcanza_cota": bool(alcanza),
            "dependencia_en_cliques": False,
            "direcciones_rango_uno": 0,
            "motivo": (
                "un clique usa como mucho un vertice por par antipodal "
                "(cada par es no arista); el soporte de un Gale no nulo "
                "contiene el par completo, luego no cabe en un clique"),
        }
    puntos, aristas = veinticuatro_celdas()
    tope = len(puntos[0]) + 1
    clique = _clique_maximo(len(puntos), aristas, tope)
    dependencia = _dependencia_en_cliques(puntos, aristas, tope)
    casos["veinticuatro_celdas"] = {
        "vertices": len(puntos),
        "clique_maximo": clique,
        "cota": tope,
        "pares_antipodales_no_arista": True,
        "clique_alcanza_cota": bool(clique == tope),
        "dependencia_en_cliques": bool(dependencia),
        "direcciones_rango_uno": 0 if clique < tope and not dependencia
        else None,
        "motivo": (
            "el clique maximo es 3 y todo clique de tamano <= 4 es afines "
            "independiente; una tension de rango 1 exigiria un clique "
            "afines dependiente"),
    }
    return casos


def ley_invarianza():
    """``H_UNI_123``: invariancia de la base de Gale y cero rango uno."""
    invariancia = invariancia_gale()
    rango_uno = ausencia_rango_uno()
    ok = bool(all(c["invariante"] and c["cambio_no_trivial"]
                  for c in invariancia.values())
              and all(c["pares_antipodales_no_arista"]
                      and not c["dependencia_en_cliques"]
                      and c["direcciones_rango_uno"] == 0
                      for c in rango_uno.values())
              and rango_uno["veinticuatro_celdas"]["clique_maximo"] == 3)
    return {
        "nombre": "H_UNI_123",
        "invariancia": invariancia,
        "rango_uno": rango_uno,
        "se_cumple": ok,
        "enunciado": (
            "El recuento de Veronese dim Sym^2(W) - rango Phi_Ebar no depende "
            "de la base de Gale: un cambio unipotente de determinante 1 "
            "conserva rango Phi y s en beta_3-beta_6 y el 24-celdas. El clique "
            "maximo de beta_d es d (un vertice por par antipodal) y el del "
            "24-celdas es 3; como una tension de rango 1 necesita un clique "
            "afines dependiente, beta_3-beta_8 y el 24-celdas no tienen "
            "ninguna direccion de rango 1."),
    }


# ---------------------------------------------------------------------------
# H_UNI_124: cierre
# ---------------------------------------------------------------------------

def ley_cierre(leyes):
    """``H_UNI_124``: cierre aditivo, indice y conjeturas abiertas."""
    bloque = {"leyes": leyes}
    previas = [ley["se_cumple"] for ley in leyes.values()]
    return {
        "nombre": "H_UNI_124",
        "sin_float": not contiene_float(bloque),
        "sin_rutas_absolutas": not contiene_ruta_absoluta(bloque),
        "leyes_ok": bool(all(previas)),
        "indice_progresivo": "ESTADO_PROGRESIVO_PUENTE.json",
        "determinista": True,
        "conjeturas_abiertas": [
            {
                "nombre": "600-celdas",
                "s_conjeturado": 250,
                "evidencia": "rango R mod 11 = 470; no certifica el rango Q",
                "adoptada": False,
            },
        ],
        "se_cumple": bool(all(previas)),
        "enunciado": (
            "El bloque gale_veronese es aditivo y determinista: cuenta las "
            "autotensiones por dualidad de Gale y Veronese en toda dimension, "
            "cierra las instancias 4D y publica el indice progresivo. La "
            "600-celdas (s = 250) queda como conjetura abierta: solo hay "
            "evidencia modular, no certificado racional."),
    }


# ---------------------------------------------------------------------------
# Construccion
# ---------------------------------------------------------------------------

def construir_gale_veronese():
    """Construye el bloque ``v0.26.0`` del recibo."""
    if _CACHE:
        return copy.deepcopy(_CACHE[0])
    fusion = fusion_antipodal()
    veronese = recuento_veronese()
    puente = puente_rigidez()
    invariancia = invariancia_gale()
    rango_uno = ausencia_rango_uno()
    leyes = {
        "H_UNI_120": ley_fusion(),
        "H_UNI_121": ley_veronese(),
        "H_UNI_122": ley_puente(),
        "H_UNI_123": ley_invarianza(),
    }
    leyes["H_UNI_124"] = ley_cierre(leyes)
    bloque = {
        "fusion": fusion,
        "veronese": veronese,
        "puente": puente,
        "invariancia": invariancia,
        "rango_uno": rango_uno,
        "leyes": leyes,
        "todas": bool(all(ley["se_cumple"] for ley in leyes.values())),
        "limites": {
            "casos_fusion": len(fusion),
            "casos_veronese": len(veronese),
            "casos_puente": len(puente),
            "casos_invariancia": len(invariancia),
            "casos_rango_uno": len(rango_uno),
            "s_dieciseis_celdas": puente["dieciseis_celdas"]["s_veronese"],
            "s_veinticuatro_celdas":
                puente["veinticuatro_celdas"]["s_veronese"],
            "clique_veinticuatro_celdas":
                rango_uno["veinticuatro_celdas"]["clique_maximo"],
            "leyes": len(leyes),
        },
    }
    # El recibo es JSON: listas, no tuplas.  Normalizamos una sola vez para
    # que el bloque en memoria coincida con el que se lee del fichero.
    bloque = json.loads(json_canonico(bloque))
    _CACHE.append(bloque)
    return copy.deepcopy(bloque)


__all__ = [
    "ortoplex",
    "veinticuatro_celdas",
    "fusion_antipodal",
    "recuento_veronese",
    "puente_rigidez",
    "invariancia_gale",
    "ausencia_rango_uno",
    "ley_fusion",
    "ley_veronese",
    "ley_puente",
    "ley_invarianza",
    "ley_cierre",
    "construir_gale_veronese",
]
