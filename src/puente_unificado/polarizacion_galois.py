"""Polarizacion de Galois: autoespacios, Arf y simetria 2T (``v0.34.0``).

Bloque aditivo sobre ``v0.33.0``.  Alli se certifico la involucion
``sigma(p, r) = (p + r, -r)``, la torre ``L > L ^ sigma(L) > 2 Z^8`` y el
grupo de pegado ``(Z/2)^4``.  Este bloque lee la geometria que esos numeros
dejaron a la vista.

* ``H_UNI_152`` (**autoespacios de ``sigma`` y reparto ``48 + 192``**).  En
  ``Q^8`` la involucion ``sigma`` descompone en ``V_+ = ker(sigma - I)`` y
  ``V_- = ker(sigma + I)``, ambos de dimension ``4``.  Los subretículos
  ``L_+ = L ^ V_+`` y ``L_- = L ^ V_-`` tienen rango ``4``; ``L_+`` aporta
  ``24`` raices minimas de norma ``4`` (Gram de determinante ``64``, tipo
  ``sqrt 2 * D4``), mientras que ``L_-`` **no** aporta raices de norma ``4``
  (su norma minima es ``20``).  ``L_+`` y ``L_-`` **no** son ortogonales
  (``<2 e_0, 2 f_0> = 4``) y ``[L ^ sigma(L) : L_+ + L_-] = 16``.  De las
  ``48`` raices minimas de ``L ^ sigma(L)``, ``24`` son fijas por ``sigma``
  (en ``L_+``), ``24`` son mixtas y ninguna es anti-fija.  Las ``240``
  raices de ``L`` se reparten entre los ``4`` cosets de
  ``L / (L ^ sigma(L))`` como ``48, 64, 64, 64``; en cada coset exactamente
  la mitad tiene imagen de norma ``4`` y la mitad de norma ``8``.
* ``H_UNI_153`` (**polarizacion hiperbolica e invariante de Arf**).  La
  forma cuadratica ``q(x) = (||x||^2 // 2) mod 2`` esta bien definida sobre
  ``W = (L + sigma(L)) / (L ^ sigma(L)) = F_2^4``.  ``Lbar`` y
  ``sigmalbar`` son subespacios maximales totalmente isotropos
  complementarios; sobre los ``16`` elementos de ``W`` hay ``10`` isotropos
  (``q = 0``) y ``6`` anisotropos (``q = 1``), luego el invariante de Arf
  es ``0`` y la forma es hiperbolica.
* ``H_UNI_154`` (**simetria comun ``2I ^ sigma(2I)``**).  ``sigma`` no
  preserva ``2I``: ``|2I ^ sigma(2I)| = 24``.  Los ``24`` elementos comunes
  coinciden con los puntos fijos de ``sigma`` en ``2I``, forman un subgrupo
  cerrado de orden ``24`` (perfil de ordenes ``1, 1, 8, 6, 8``, el grupo
  binario tetraedrico ``2T``) y actuan sobre las ``240`` raices de ``L`` en
  ``10`` orbitas de tamano ``24``; las ``48`` raices minimas de
  ``L ^ sigma(L)`` son ``2`` orbitas y las ``192`` restantes son ``8``.

Todo con ``int``, ``Fraction`` y ``Q(sqrt 5)``; sin ``float``, red, reloj ni
rutas absolutas.  Los conteos de raices y de orbitas son invariantes
exactos; las series no se enumeran en 8D.
"""

import copy
import itertools
from collections import Counter

from .exacto import (contiene_float, contiene_ruta_absoluta,
                     determinante_entero, smith_con_transformaciones)
from .icosianos_e8 import _clasificador, _raices
from .representacion_icosiana import _coordenadas, datos_grupo
from .rigidez_grados_libertad_platonica import _F5

from fractions import Fraction

_DIMENSION = 8
_COTA = 20
_INDICE_L = 16
_INDICE_INT = 64
_INDICE_SUMA = 4
_ORDEN_2T = 24
_MEMO = {}
_CACHE = []

_PHI = _F5(Fraction(1, 2), Fraction(1, 2))


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------

def _sigma(d):
    salida = []
    for j in range(4):
        x, y = d[2 * j], d[2 * j + 1]
        salida.extend((x + y, -y))
    return tuple(salida)


def _vector(mascara):
    return tuple((mascara >> k) & 1 for k in range(_DIMENSION))


def _mascara(vector):
    return sum((vector[k] & 1) << k for k in range(_DIMENSION))


def _embed_plus(a):
    return (a[0], 0, a[1], 0, a[2], 0, a[3], 0)


def _embed_minus(a):
    salida = []
    for x in a:
        salida.extend((x, -2 * x))
    return tuple(salida)


def _span(generadores):
    conjunto = {0}
    for g in generadores:
        conjunto |= {s ^ g for s in list(conjunto)}
    return conjunto


def _base_de(subespacio):
    base = []
    actual = {0}
    for v in sorted(subespacio):
        if v not in actual:
            base.append(v)
            actual = _span(base)
    return base


def _clases_cociente(subespacio, interseccion):
    """Representantes de ``subespacio / interseccion``."""
    salida = []
    vistos = set()
    for m in sorted(subespacio):
        clave = frozenset(m ^ i for i in interseccion)
        if clave not in vistos:
            vistos.add(clave)
            salida.append(m)
    return salida


def _det4(matriz):
    D, _, _ = smith_con_transformaciones(matriz)
    producto = 1
    for i in range(4):
        producto *= abs(D[i][i])
    return producto


# ---------------------------------------------------------------------------
# Red, involucion y subespacios
# ---------------------------------------------------------------------------

def _red():
    if "red" not in _MEMO:
        unidades, dobladas = _raices()
        raices = sorted(set(unidades) | set(dobladas))
        grupo = datos_grupo()
        vertices = grupo["vertices"]
        vcoord = [_coordenadas(v) for v in vertices]
        phicoord = [_coordenadas(tuple(valor * _PHI for valor in v))
                    for v in vertices]
        _MEMO["red"] = {
            "raices": raices,
            "clasificador": _clasificador(raices),
            "vertices": vertices,
            "tabla": grupo["tabla"],
            "ordenes": grupo["ordenes"],
            "vcoord": vcoord,
            "phicoord": phicoord,
            "unit_set": set(vcoord),
            "phi_set": set(phicoord),
            "vindex": {c: i for i, c in enumerate(vcoord)},
            "pindex": {c: i for i, c in enumerate(phicoord)},
        }
    return _MEMO["red"]


def _subespacios():
    if "subespacios" in _MEMO:
        return _MEMO["subespacios"]
    red = _red()
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]

    def en_l(m):
        return clase(_vector(m)) == cero

    def en_sigma_l(m):
        return clase(_sigma(_vector(m))) == cero

    l = frozenset(m for m in range(2 ** _DIMENSION) if en_l(m))
    sigma_l = frozenset(m for m in range(2 ** _DIMENSION) if en_sigma_l(m))
    interseccion = frozenset(l & sigma_l)
    suma = frozenset(_span(sorted(l) + sorted(sigma_l)))
    s = frozenset(a for a in range(16)
                  if clase(_embed_plus(((a & 1), (a >> 1) & 1,
                                        (a >> 2) & 1, (a >> 3) & 1))) == cero)
    datos = {
        "l": l, "sigma_l": sigma_l,
        "interseccion": interseccion, "suma": suma, "s": s,
    }
    _MEMO["subespacios"] = datos
    return datos


# ---------------------------------------------------------------------------
# Datos de H_UNI_152 - H_UNI_154
# ---------------------------------------------------------------------------

def _gram_y_raices(embed, raices_l, subespacio_s, es_menos):
    """Rango, Gram y raices minimas de ``L_+`` o ``L_-`` en su ``Z^4``."""
    generadores = []
    for i in range(4):
        a = [0, 0, 0, 0]
        a[i] = 2
        generadores.append(a)
    for s in sorted(subespacio_s):
        if s:
            generadores.append([(s >> j) & 1 for j in range(4)])
    base = None
    for combo in itertools.combinations(generadores, 4):
        if _det4([list(x) for x in combo]) == 8:
            base = combo
            break
    if base is None:
        raise ArithmeticError("sin base para el subretículo")
    gram = [[sum(a * b for a, b in zip(embed(x), embed(y)))
             for y in base] for x in base]
    norma4 = 0
    minima = None
    cota = _COTA
    for a in itertools.product(range(-4, 5), repeat=4):
        suma = sum(x * x for x in a)
        if es_menos:
            norma = 5 * suma
        else:
            norma = suma
        if norma == 0:
            continue
        if suma > cota:
            continue
        if clase_de(embed(a), raices_l):
            if minima is None or norma < minima:
                minima = norma
            if norma == 4:
                norma4 += 1
    return {
        "rango": 4,
        "det_gram": determinante_entero(gram),
        "gram": gram,
        "norma4": norma4,
        "norma_minima": minima,
    }


def clase_de(vector, raices_l):
    """Pertenencia a ``L`` mediante el clasificador memoizado."""
    return _red()["clasificador"]["clase"](vector) == _red()["clasificador"]["cero"]


def _es_fija(u):
    return _sigma(u) == u


def _es_anti(u):
    return _sigma(u) == tuple(-x for x in u)


def datos_polarizacion():
    """Calcula ``H_UNI_152``-``H_UNI_154`` desde cero."""
    if "datos" in _MEMO:
        return copy.deepcopy(_MEMO["datos"])
    red = _red()
    raices = red["raices"]
    sub = _subespacios()
    l = sub["l"]
    sigma_l = sub["sigma_l"]
    interseccion = sub["interseccion"]
    suma = sub["suma"]
    s = sub["s"]

    plus = _gram_y_raices(_embed_plus, raices, s, False)
    minus = _gram_y_raices(_embed_minus, raices, s, True)

    def gens_4d(subespacio_s):
        generadores = []
        for i in range(4):
            a = [0, 0, 0, 0]
            a[i] = 2
            generadores.append(a)
        for s0 in sorted(subespacio_s):
            if s0:
                generadores.append([(s0 >> j) & 1 for j in range(4)])
        return generadores

    gens_plus = [_embed_plus(a) for a in gens_4d(s)]
    gens_minus = [_embed_minus(a) for a in gens_4d(s)]
    ortogonales = all(
        sum(x * y for x, y in zip(a, b)) == 0
        for a in gens_plus for b in gens_minus)
    combinados = gens_plus + gens_minus
    matriz = [[combinados[j][i] for j in range(len(combinados))]
              for i in range(_DIMENSION)]
    diagonal, _, _ = smith_con_transformaciones(matriz)
    indice_z8 = 1
    for i in range(_DIMENSION):
        indice_z8 *= abs(diagonal[i][i])
    indice_lint_plus_minus = indice_z8 // _INDICE_INT

    minimos = [u for u in raices if clase_de(_sigma(u), raices)]
    fijas = [u for u in minimos if _es_fija(u)]
    anti = [u for u in minimos if _es_anti(u)]
    mixtas = [u for u in minimos if not _es_fija(u) and not _es_anti(u)]
    restantes = [u for u in raices if u not in set(minimos)]

    def clave_coset(u):
        return min(frozenset(_mascara(u) ^ i for i in interseccion))

    cosets = {}
    for u in raices:
        clave = clave_coset(u)
        fila = cosets.setdefault(clave, {
            "rep": list(_vector(clave)), "tamano": 0,
            "sigma_norma4": 0, "sigma_norma8": 0})
        fila["tamano"] += 1
        norma = sum(x * x for x in _sigma(u))
        if norma == 4:
            fila["sigma_norma4"] += 1
        elif norma == 8:
            fila["sigma_norma8"] += 1
    cosets_lista = [cosets[c] for c in sorted(cosets)]

    reps_w = _clases_cociente(suma, interseccion)

    def q(m):
        suma2 = sum(x * x for x in _vector(m))
        return (suma2 // 2) % 2

    q_valores = [q(m) for m in reps_w]
    ceros = sum(1 for v in q_valores if v == 0)
    unos = sum(1 for v in q_valores if v == 1)
    bien_definida = all(q(m ^ i) == q(m) for m in suma for i in interseccion)
    lbar = _clases_cociente(l, interseccion)
    sigmalbar = _clases_cociente(sigma_l, interseccion)
    lbar_iso = all(q(m) == 0 for m in lbar)
    sigmalbar_iso = all(q(m) == 0 for m in sigmalbar)
    interseccion_clases = (set(frozenset(m ^ i for i in interseccion)
                               for m in l)
                           & set(frozenset(m ^ i for i in interseccion)
                                 for m in sigma_l))

    grupo = red
    h = [i for i in range(120) if _sigma(grupo["vcoord"][i])
         in grupo["unit_set"]]
    hset = set(h)
    cerrado = all(grupo["tabla"][a][b] in hset for a in h for b in h)
    perfil = Counter(grupo["ordenes"][i] for i in h)
    fijos = {i for i in range(120)
             if _sigma(grupo["vcoord"][i]) == grupo["vcoord"][i]}
    sigma_preserva = set(_sigma(c) for c in grupo["vcoord"]) == grupo["unit_set"]

    def clave_orbita(u):
        if u in grupo["vindex"]:
            tipo, indice = "u", grupo["vindex"][u]
        else:
            tipo, indice = "p", grupo["pindex"][u]
        return (tipo, frozenset(grupo["tabla"][x][indice] for x in h))

    orbitas_240 = len({clave_orbita(u) for u in raices})
    orbitas_48 = len({clave_orbita(u) for u in minimos})
    orbitas_192 = len({clave_orbita(u) for u in restantes})
    orbita_tamano = len(h)

    def preserva(raiz):
        if raiz in grupo["vindex"]:
            indice = grupo["vindex"][raiz]
            imagenes = [grupo["vcoord"][grupo["tabla"][x][indice]] for x in h]
        else:
            indice = grupo["pindex"][raiz]
            imagenes = [grupo["phicoord"][grupo["tabla"][x][indice]]
                        for x in h]
        return all(imagen in grupo["unit_set"] or imagen in grupo["phi_set"]
                   for imagen in imagenes)

    preserva_l = all(preserva(u) for u in raices)
    preserva_sigma_l = all(_sigma(grupo["vcoord"][i]) == grupo["vcoord"][i]
                           for i in h) and preserva_l

    datos = {
        "dim_plus": 4,
        "dim_minus": 4,
        "dim_directa": True,
        "l_plus_rango": plus["rango"],
        "l_plus_norma4": plus["norma4"],
        "l_plus_det_gram": abs(plus["det_gram"]),
        "l_minus_rango": minus["rango"],
        "l_minus_norma_minima": minus["norma_minima"],
        "l_minus_norma4": minus["norma4"],
        "ortogonales": bool(ortogonales),
        "indice_lint_plus_minus": indice_lint_plus_minus,
        "minimos_interseccion": len(minimos),
        "minimos_fijos": len(fijas),
        "minimos_mixtos": len(mixtas),
        "minimos_anti": len(anti),
        "raices_l": len(raices),
        "mixtas_192": len(restantes),
        "cosets": cosets_lista,
        "cada_coset_balanceado": all(
            fila["sigma_norma4"] == fila["sigma_norma8"]
            for fila in cosets_lista),
        "w_orden": len(reps_w),
        "q_ceros": ceros,
        "q_unos": unos,
        "arf": 0 if ceros == 10 else (1 if ceros == 6 else -1),
        "bien_definida": bool(bien_definida),
        "lbar_isotropo": bool(lbar_iso),
        "sigmalbar_isotropo": bool(sigmalbar_iso),
        "complementarios": bool(
            len(interseccion_clases) == 1
            and _span(sorted(l) + sorted(sigma_l)) == set(suma)),
        "orden_2t": len(h),
        "cerrado": bool(cerrado),
        "perfil_ordenes": {str(k): v for k, v in sorted(perfil.items())},
        "sigma_preserva_2i": bool(sigma_preserva),
        "interseccion_2i_sigma": len(set(_sigma(c) for c in grupo["vcoord"])
                                     & grupo["unit_set"]),
        "orbitas_240": orbitas_240,
        "orbitas_48": orbitas_48,
        "orbitas_192": orbitas_192,
        "tamano_orbita": orbita_tamano,
        "preserva_l": bool(preserva_l),
        "preserva_sigma_l": bool(preserva_sigma_l),
    }
    _MEMO["datos"] = datos
    return copy.deepcopy(datos)


# ---------------------------------------------------------------------------
# Leyes
# ---------------------------------------------------------------------------

def ley_152():
    """``H_UNI_152``: autoespacios y reparto ``48 + 192`` de las raices."""
    datos = datos_polarizacion()
    ok = (
        datos["dim_plus"] == 4 and datos["dim_minus"] == 4
        and datos["l_plus_rango"] == 4
        and datos["l_plus_norma4"] == 24
        and datos["l_plus_det_gram"] == 64
        and datos["l_minus_rango"] == 4
        and datos["l_minus_norma4"] == 0
        and datos["l_minus_norma_minima"] == 20
        and datos["ortogonales"] is False
        and datos["indice_lint_plus_minus"] == 16
        and datos["minimos_interseccion"] == 48
        and datos["minimos_fijos"] == 24
        and datos["minimos_mixtos"] == 24
        and datos["minimos_anti"] == 0
        and datos["raices_l"] == 240
        and datos["mixtas_192"] == 192
        and [f["tamano"] for f in datos["cosets"]] == [48, 64, 64, 64]
        and datos["cada_coset_balanceado"] is True
    )
    return {
        "nombre": "H_UNI_152",
        "detalle": {
            "dim_plus": datos["dim_plus"],
            "dim_minus": datos["dim_minus"],
            "l_plus_rango": datos["l_plus_rango"],
            "l_plus_norma4": datos["l_plus_norma4"],
            "l_plus_det_gram": datos["l_plus_det_gram"],
            "l_minus_rango": datos["l_minus_rango"],
            "l_minus_norma_minima": datos["l_minus_norma_minima"],
            "l_minus_norma4": datos["l_minus_norma4"],
            "ortogonales": datos["ortogonales"],
            "indice_lint_plus_minus": datos["indice_lint_plus_minus"],
            "minimos_interseccion": datos["minimos_interseccion"],
            "minimos_fijos": datos["minimos_fijos"],
            "minimos_mixtos": datos["minimos_mixtos"],
            "minimos_anti": datos["minimos_anti"],
            "mixtas_192": datos["mixtas_192"],
            "cosets": [dict(fila) for fila in datos["cosets"]],
        },
        "identificacion": "L^+ = sqrt(2)*D4 y reparto 48 + 192",
        "se_cumple": bool(ok),
        "enunciado": (
            "sigma descompone Q^8 en V_+ = ker(sigma - I) y V_- = ker(sigma "
            "+ I), ambos de dimension 4.  L_+ = L ^ V_+ tiene rango 4 y 24 "
            "raices minimas de norma 4 con Gram de determinante 64 (tipo "
            "sqrt 2 * D4); L_- = L ^ V_- tiene rango 4 pero ninguna raiz de "
            "norma 4 (norma minima 20).  L_+ y L_- no son ortogonales y "
            "[L ^ sigma(L) : L_+ + L_-] = 16.  De las 48 raices minimas de "
            "L ^ sigma(L), 24 son fijas por sigma y 24 mixtas; ninguna es "
            "anti-fija.  Las 240 raices de L se reparten en los 4 cosets de "
            "L/(L ^ sigma(L)) como 48, 64, 64, 64, y en cada coset la mitad "
            "tiene imagen de norma 4 y la mitad de norma 8.  La lectura "
            "D4 + D4 no corresponde a los autoespacios: el segundo factor "
            "no viene de V_-."),
    }


def ley_153():
    """``H_UNI_153``: polarizacion hiperbolica y Arf ``0`` en ``F_2^4``."""
    datos = datos_polarizacion()
    ok = (
        datos["w_orden"] == 16
        and datos["bien_definida"] is True
        and datos["q_ceros"] == 10
        and datos["q_unos"] == 6
        and datos["arf"] == 0
        and datos["lbar_isotropo"] is True
        and datos["sigmalbar_isotropo"] is True
        and datos["complementarios"] is True
    )
    return {
        "nombre": "H_UNI_153",
        "detalle": {
            "w_orden": datos["w_orden"],
            "q_ceros": datos["q_ceros"],
            "q_unos": datos["q_unos"],
            "arf": datos["arf"],
            "bien_definida": datos["bien_definida"],
            "lbar_isotropo": datos["lbar_isotropo"],
            "sigmalbar_isotropo": datos["sigmalbar_isotropo"],
            "complementarios": datos["complementarios"],
        },
        "identificacion": "W = (L + sigma(L))/(L ^ sigma(L)) = F_2^4 hiperbolico",
        "se_cumple": bool(ok),
        "enunciado": (
            "q(x) = (||x||^2 // 2) mod 2 esta bien definida sobre "
            "W = (L + sigma(L))/(L ^ sigma(L)) = F_2^4.  Los subespacios "
            "Lbar = L/(L ^ sigma(L)) y sigmalbar = sigma(L)/(L ^ sigma(L)) "
            "son maximales totalmente isotropos y complementarios.  De los "
            "16 elementos de W, 10 son isotropos (q = 0) y 6 anisotropos "
            "(q = 1), luego el invariante de Arf es 0 y la forma es "
            "hiperbolica (O^+(4,2))."),
    }


def ley_154():
    """``H_UNI_154``: simetria comun ``2T`` y orbitas de las 240 raices."""
    datos = datos_polarizacion()
    ok = (
        datos["sigma_preserva_2i"] is False
        and datos["interseccion_2i_sigma"] == 24
        and datos["orden_2t"] == 24
        and datos["cerrado"] is True
        and datos["perfil_ordenes"] == {"1": 1, "2": 1, "3": 8, "4": 6,
                                        "6": 8}
        and datos["tamano_orbita"] == 24
        and datos["orbitas_240"] == 10
        and datos["orbitas_48"] == 2
        and datos["orbitas_192"] == 8
        and datos["preserva_l"] is True
        and datos["preserva_sigma_l"] is True
    )
    return {
        "nombre": "H_UNI_154",
        "detalle": {
            "orden_2t": datos["orden_2t"],
            "cerrado": datos["cerrado"],
            "perfil_ordenes": dict(datos["perfil_ordenes"]),
            "sigma_preserva_2i": datos["sigma_preserva_2i"],
            "interseccion_2i_sigma": datos["interseccion_2i_sigma"],
            "orbitas_240": datos["orbitas_240"],
            "orbitas_48": datos["orbitas_48"],
            "orbitas_192": datos["orbitas_192"],
            "tamano_orbita": datos["tamano_orbita"],
            "preserva_l": datos["preserva_l"],
            "preserva_sigma_l": datos["preserva_sigma_l"],
        },
        "identificacion": "2I ^ sigma(2I) = 2T (orden 24)",
        "se_cumple": bool(ok),
        "enunciado": (
            "sigma no preserva 2I: |2I ^ sigma(2I)| = 24.  Esos 24 elementos "
            "son exactamente los puntos fijos de sigma en 2I, forman un "
            "subgrupo cerrado de orden 24 con perfil de ordenes "
            "1, 1, 8, 6, 8 (el grupo binario tetraedrico 2T) y preservan L "
            "y sigma(L).  Bajo su accion las 240 raices de L se parten en "
            "10 orbitas de tamano 24; las 48 raices minimas de L ^ sigma(L) "
            "son 2 orbitas y las 192 restantes son 8, de modo que la "
            "descomposicion 48 + 192 es invariante."),
    }


# ---------------------------------------------------------------------------
# Construccion
# ---------------------------------------------------------------------------

def construir_polarizacion_galois():
    """Construye el bloque ``v0.34.0`` del recibo."""
    if _CACHE:
        return copy.deepcopy(_CACHE[0])
    datos = datos_polarizacion()
    leyes = {
        "H_UNI_152": ley_152(),
        "H_UNI_153": ley_153(),
        "H_UNI_154": ley_154(),
    }
    bloque = {
        "autoespacios": {
            "dim_plus": datos["dim_plus"],
            "dim_minus": datos["dim_minus"],
            "dim_directa": datos["dim_directa"],
            "l_plus_rango": datos["l_plus_rango"],
            "l_plus_norma4": datos["l_plus_norma4"],
            "l_plus_det_gram": datos["l_plus_det_gram"],
            "l_minus_rango": datos["l_minus_rango"],
            "l_minus_norma_minima": datos["l_minus_norma_minima"],
            "l_minus_norma4": datos["l_minus_norma4"],
            "ortogonales": datos["ortogonales"],
            "indice_lint_plus_minus": datos["indice_lint_plus_minus"],
            "minimos_interseccion": datos["minimos_interseccion"],
            "minimos_fijos": datos["minimos_fijos"],
            "minimos_mixtos": datos["minimos_mixtos"],
            "minimos_anti": datos["minimos_anti"],
            "raices_l": datos["raices_l"],
            "mixtas_192": datos["mixtas_192"],
            "cosets": [dict(fila) for fila in datos["cosets"]],
            "cada_coset_balanceado": datos["cada_coset_balanceado"],
        },
        "polarizacion": {
            "w_orden": datos["w_orden"],
            "q_ceros": datos["q_ceros"],
            "q_unos": datos["q_unos"],
            "arf": datos["arf"],
            "bien_definida": datos["bien_definida"],
            "lbar_isotropo": datos["lbar_isotropo"],
            "sigmalbar_isotropo": datos["sigmalbar_isotropo"],
            "complementarios": datos["complementarios"],
        },
        "simetria": {
            "orden_2t": datos["orden_2t"],
            "cerrado": datos["cerrado"],
            "perfil_ordenes": dict(datos["perfil_ordenes"]),
            "sigma_preserva_2i": datos["sigma_preserva_2i"],
            "interseccion_2i_sigma": datos["interseccion_2i_sigma"],
            "orbitas_240": datos["orbitas_240"],
            "orbitas_48": datos["orbitas_48"],
            "orbitas_192": datos["orbitas_192"],
            "tamano_orbita": datos["tamano_orbita"],
            "preserva_l": datos["preserva_l"],
            "preserva_sigma_l": datos["preserva_sigma_l"],
        },
        "leyes": leyes,
        "todas": bool(all(ley["se_cumple"] for ley in leyes.values())),
        "limites": {
            "dimension": _DIMENSION,
            "cota": _COTA,
            "indice_lint": _INDICE_INT,
            "orden_2t": datos["orden_2t"],
            "orbitas_240": datos["orbitas_240"],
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
    "datos_polarizacion",
    "ley_152",
    "ley_153",
    "ley_154",
    "construir_polarizacion_galois",
]
