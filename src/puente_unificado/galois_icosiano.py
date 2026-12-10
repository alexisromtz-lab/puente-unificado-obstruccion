"""Involucion de Galois icosiana y torre ``L > L^s > 2 Z^8`` (``v0.33.0``).

Bloque aditivo sobre ``v0.32.0``.  Alli se cerro el acoplamiento entre la
clase en ``Z^8 / L`` y la paridad de la norma.  Este bloque lee la simetria
de Galois del anillo icosiano -- la conjugacion ``sqrt 5 -> -sqrt 5``, que
en coordenadas ``x = p + r phi`` actua como ``sigma(p, r) = (p + r, -r)`` --
sobre la red ``L`` de las ``240`` raices de ``E8``.

* ``H_UNI_149`` (**involucion unimodular y segunda copia de E8**).  En las
  coordenadas dobladas ``d = 2 (p, r)`` de ``v0.31.0`` el automorfismo de
  Galois es el mapa entero que sobre cada par ``(x, y) = (2p, 2r)`` hace
  ``(x + y, -y)``.  Se comprueba que es una involucion (``sigma^2 = Id``),
  unimodular (``det = 1``) y que preserva ``2 Z^8``.  Aunque ``sigma`` no es
  una isometria de la forma estandar -- lleva ``120`` raices a norma ``4`` y
  ``120`` a norma ``8`` -- la imagen ``sigma(L)`` es otra copia de ``E8``:
  sus invariantes de Smith son ``(1,1,1,1,2,2,2,2)``, su indice en ``Z^8``
  es ``16``, una base tiene Gram de determinante ``256`` con entradas pares
  (la forma dividida ``G/2`` es entera, par, unimodular y definida positiva)
  y sus ``240`` vectores minimales tienen norma ``4``.
* ``H_UNI_150`` (**torre exacta y grupo de pegado**).  Como todo ocurre
  modulo ``2 Z^8``, las subredes se leen en ``F_2^8``: ``L`` y ``sigma(L)``
  dan subespacios de dimension ``4``.  La interseccion tiene dimension
  ``2`` y la suma ``6``, de donde ``[L : L ^ sigma(L)] = 4``,
  ``[Z^8 : L ^ sigma(L)] = 64``, ``[Z^8 : L + sigma(L)] = 4`` y el grupo de
  pegado ``(L + sigma(L)) / (L ^ sigma(L))`` tiene orden ``16``; es
  ``(Z/2)^4`` y la forma bilineal ``<x, y> mod 2`` induce en el una forma
  no degenerada de rango ``4``.  La interseccion es exactamente el radical
  de la suma, de modo que la forma esta bien definida.
* ``H_UNI_151`` (**cruce con las clases de norma**).  Los ``4`` cosets de
  ``(L + sigma(L)) / L`` se proyectan en las ``16`` clases de
  ``Z^8 / L`` de ``v0.32.0`` como
  ``{(0,0,0,0), (0,1,0,1), (1,0,1,0), (1,1,1,1)}``, todos de peso par y por
  tanto dentro del subgrupo activo de indice ``2`` (normas ``= 0 mod 4``).
  La dinamica de ``v0.32.0`` sobre ``(suma de cuadrados, mascara de
  paridad)`` da las series de representacion de ``L ^ sigma(L)`` y de
  ``L + sigma(L)`` hasta nivel ``20`` sin enumerar la bola de ``Z^8``.

Todo con ``int``, ``Fraction`` y ``Q(sqrt 5)``; sin ``float``, red, reloj ni
rutas absolutas.  Los numeros se publican como invariantes exactos o como
datos de un rango declarado (``0 <= n <= 20``).
"""

import copy
from collections import Counter

from .exacto import (contiene_float, contiene_ruta_absoluta,
                     determinante_entero, smith_con_transformaciones)
from .icosianos_e8 import _bola, _clasificador, _raices

_DIMENSION = 8
_COTA = 20
_INDICE_L = 16
_ORDEN_PEGADO = 16
_INVARIANTES = (1, 1, 1, 1, 2, 2, 2, 2)
_MEMO = {}
_CACHE = []


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------

def _sigma(d):
    """Involucion de Galois sobre coordenadas dobladas: ``(x, y) -> (x+y, -y)``."""
    salida = []
    for j in range(4):
        x, y = d[2 * j], d[2 * j + 1]
        salida.extend((x + y, -y))
    return tuple(salida)


def _base_estandar():
    return [[1 if i == k else 0 for k in range(_DIMENSION)]
            for i in range(_DIMENSION)]


def _sigma_matriz():
    """Matriz entera ``M`` con ``sigma(d) = M d``."""
    columnas = [_sigma(tuple(e)) for e in _base_estandar()]
    return [[columnas[j][i] for j in range(_DIMENSION)]
            for i in range(_DIMENSION)]


def _vector(mascara):
    return tuple((mascara >> k) & 1 for k in range(_DIMENSION))


def _producto_mod2(a, b):
    return sum(((a >> k) & 1) * ((b >> k) & 1)
               for k in range(_DIMENSION)) % 2


def _rango_mod2(filas, columnas):
    """Pivotes del rango sobre ``F_2`` de una lista de filas enteras."""
    matriz = [[int(valor) % 2 for valor in fila] for fila in filas]
    pivotes = []
    r = 0
    for c in range(columnas):
        piv = None
        for i in range(r, len(matriz)):
            if matriz[i][c]:
                piv = i
                break
        if piv is None:
            continue
        matriz[r], matriz[piv] = matriz[piv], matriz[r]
        for i in range(r + 1, len(matriz)):
            if matriz[i][c]:
                matriz[i] = [(a - b) % 2
                             for a, b in zip(matriz[i], matriz[r])]
        pivotes.append(c)
        r += 1
        if r == len(matriz):
            break
    return pivotes


def _span(generadores):
    """Subespacio de ``F_2^8`` generado por una lista de mascaras."""
    conjunto = {0}
    for g in generadores:
        conjunto |= {s ^ g for s in list(conjunto)}
    return conjunto


def _base_de(subespacio):
    """Base de un subespacio dado como conjunto de mascaras, en orden."""
    base = []
    actual = {0}
    for v in sorted(subespacio):
        if v not in actual:
            base.append(v)
            actual = _span(base)
    return base


def _base_cociente(suma, interseccion):
    """Base de ``suma / interseccion`` levantada a mascaras."""
    generadores = list(_base_de(interseccion))
    actual = _span(generadores)
    base = []
    for v in sorted(suma):
        if v not in actual:
            base.append(v)
            generadores.append(v)
            actual = _span(generadores)
    return base


# ---------------------------------------------------------------------------
# Datos de la red, del automorfismo y de la torre
# ---------------------------------------------------------------------------

def _red():
    """Las ``240`` raices y el clasificador de ``Z^8 / L`` de ``v0.31.0``."""
    if "red" not in _MEMO:
        unidades, dobladas = _raices()
        raices = sorted(set(unidades) | set(dobladas))
        _MEMO["red"] = {
            "raices": raices,
            "clasificador": _clasificador(raices),
        }
    return _MEMO["red"]


def _subespacios():
    """``L``, ``sigma(L)``, interseccion y suma leidos en ``F_2^8``."""
    if "subespacios" in _MEMO:
        return _MEMO["subespacios"]
    red = _red()
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]

    def pertenece_l(mascara):
        return clase(_vector(mascara)) == cero

    def pertenece_sigma_l(mascara):
        return clase(_sigma(_vector(mascara))) == cero

    l = frozenset(m for m in range(2 ** _DIMENSION) if pertenece_l(m))
    sigma_l = frozenset(m for m in range(2 ** _DIMENSION)
                        if pertenece_sigma_l(m))
    interseccion = frozenset(l & sigma_l)
    suma = frozenset(_span(sorted(l) + sorted(sigma_l)))
    datos = {
        "l": l,
        "sigma_l": sigma_l,
        "interseccion": interseccion,
        "suma": suma,
        "base_cociente": _base_cociente(suma, interseccion),
        "ortogonal": all(_producto_mod2(a, b) == 0
                         for a in interseccion for b in suma),
    }
    _MEMO["subespacios"] = datos
    return datos


def _theta(subespacio, cota=_COTA):
    """Serie de representacion de una subred dada por su subespacio ``F_2^8``.

    Como ``2 Z^8`` esta contenida en la subred, la pertenencia de ``u`` solo
    depende de ``u mod 2``; se cuenta por dinamica sobre
    ``(suma de cuadrados, mascara de paridad)`` sin enumerar la bola.
    """
    aceptadas = frozenset(subespacio)
    estados = {(0, 0): 1}
    for k in range(_DIMENSION):
        nuevo = Counter()
        for (suma, mascara), cuantos in estados.items():
            tope = 0
            while (tope + 1) * (tope + 1) <= cota - suma:
                tope += 1
            for x in range(-tope, tope + 1):
                nuevo[(suma + x * x, mascara | ((x & 1) << k))] += cuantos
        estados = nuevo
    serie = []
    for n in range(cota + 1):
        serie.append(sum(cuantos for (nivel, mascara), cuantos
                         in estados.items()
                         if nivel == n and mascara in aceptadas))
    return serie


def _gram_sigma_l(raices):
    """Gram de una base de ``sigma(L)`` y forma dividida ``G/2``."""
    imagenes = [_sigma(r) for r in raices]
    pivotes = _rango_mod2([list(v) for v in imagenes], _DIMENSION)
    seleccion = []
    for vector in imagenes:
        if len(_rango_mod2([list(v) for v in seleccion] + [list(vector)],
                           _DIMENSION)) > len(seleccion):
            seleccion.append(list(vector))
        if len(seleccion) == len(pivotes):
            break
    base = [tuple(v) for v in seleccion]
    for c in range(_DIMENSION):
        if c not in pivotes:
            base.append(tuple(2 if k == c else 0 for k in range(_DIMENSION)))
    gram = [[sum(a * b for a, b in zip(x, y)) for y in base] for x in base]
    mitad = [[valor // 2 for valor in fila] for fila in gram]
    menores = all(determinante_entero([fila[:k] for fila in mitad[:k]]) > 0
                  for k in range(1, _DIMENSION + 1))
    return {
        "gram": gram,
        "det_gram": determinante_entero(gram),
        "par": all(valor % 2 == 0 for fila in gram for valor in fila),
        "det_forma": determinante_entero(mitad),
        "definida_positiva": bool(menores),
    }


def datos_galois():
    """Calcula ``H_UNI_149``-``H_UNI_151`` desde cero."""
    if "datos" in _MEMO:
        return copy.deepcopy(_MEMO["datos"])
    red = _red()
    raices = red["raices"]
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    clasif_sigma = _clasificador([_sigma(r) for r in raices])
    subespacios = _subespacios()
    l = subespacios["l"]
    sigma_l = subespacios["sigma_l"]
    interseccion = subespacios["interseccion"]
    suma = subespacios["suma"]

    matriz = _sigma_matriz()
    determinante = determinante_entero(matriz)
    involucion = all(_sigma(_sigma(tuple(e))) == tuple(e)
                     for e in _base_estandar())
    preserva_dos = all(all(c % 2 == 0 for c in _sigma(tuple(2 * x for x in e)))
                       for e in _base_estandar())

    normas_sigma = Counter(sum(x * x for x in _sigma(r)) for r in raices)
    gram_sigma = _gram_sigma_l(raices)

    bola4 = _bola(4)
    norma_minima = None
    for vector, norma in sorted(bola4, key=lambda par: par[1]):
        if norma == 0:
            continue
        if clase(_sigma(vector)) == cero:
            norma_minima = norma
            break
    raices_sigma = sum(1 for vector, norma in bola4
                       if norma == 4 and clase(_sigma(vector)) == cero)

    dim_l = len(_base_de(l))
    dim_sigma_l = len(_base_de(sigma_l))
    dim_interseccion = len(_base_de(interseccion))
    dim_suma = len(_base_de(suma))
    indice_l = 2 ** (_DIMENSION - dim_l)
    indice_sigma_l = clasif_sigma["indice"]
    indice_suma = 2 ** (_DIMENSION - dim_suma)
    indice_interseccion = 2 ** (_DIMENSION - dim_interseccion)
    base_cociente = subespacios["base_cociente"]
    forma = [[_producto_mod2(a, b) for b in base_cociente]
             for a in base_cociente]
    rango_forma = len(_rango_mod2(forma, len(forma)))

    todas_clases = sorted(set(red["clasificador"]["por_paridad"].values()))
    activo = [c for c in todas_clases if sum(c) % 2 == 0]
    cosets = sorted({clase(_vector(m)) for m in suma})

    theta_l = _theta(l)
    theta_interseccion = _theta(interseccion)
    theta_suma = _theta(suma)

    def primera_norma(serie):
        for n in range(1, len(serie)):
            if serie[n]:
                return n
        return None

    nivel_20 = _COTA

    datos = {
        "matriz": matriz,
        "determinante": determinante,
        "involucion": bool(involucion),
        "preserva_2z8": bool(preserva_dos),
        "invariantes_sigma_l": list(clasif_sigma["invariantes"]),
        "indice_sigma_l": indice_sigma_l,
        "gram_sigma_l": gram_sigma["gram"],
        "det_gram_sigma_l": gram_sigma["det_gram"],
        "det_forma_sigma_l": gram_sigma["det_forma"],
        "par_sigma_l": gram_sigma["par"],
        "definida_positiva": gram_sigma["definida_positiva"],
        "normas_imagen_raices": {str(k): v for k, v in
                                 sorted(normas_sigma.items())},
        "norma_minima_sigma_l": norma_minima,
        "raices_sigma_l": raices_sigma,
        "dim_l": dim_l,
        "dim_sigma_l": dim_sigma_l,
        "dim_interseccion": dim_interseccion,
        "dim_suma": dim_suma,
        "indice_l": indice_l,
        "indice_suma": indice_suma,
        "indice_interseccion": indice_interseccion,
        "indice_l_interseccion": indice_interseccion // indice_l,
        "orden_pegado": indice_interseccion // indice_suma,
        "estructura_pegado": "(Z/2)^%d" % (dim_suma - dim_interseccion),
        "interseccion_ortogonal_suma": subespacios["ortogonal"],
        "forma_bilineal": forma,
        "forma_rango": rango_forma,
        "forma_no_degenerada": bool(rango_forma == len(forma)
                                    and len(forma) == dim_suma
                                    - dim_interseccion),
        "subespacios": {
            "l": len(l),
            "sigma_l": len(sigma_l),
            "interseccion": len(interseccion),
            "suma": len(suma),
        },
        "cota": _COTA,
        "nivel_20": nivel_20,
        "cosets_pegado": [list(c) for c in cosets],
        "cosets_en_activo": len(set(cosets) & set(activo)),
        "subgrupo_activo_orden": len(activo),
        "cosets_subconjunto_activo": set(cosets) <= set(activo),
        "theta_l": theta_l,
        "theta_interseccion": theta_interseccion,
        "theta_suma": theta_suma,
        "norma_minima_interseccion": primera_norma(theta_interseccion),
        "norma_minima_suma": primera_norma(theta_suma),
        "puntos_l": sum(theta_l),
        "puntos_interseccion": sum(theta_interseccion),
        "puntos_suma": sum(theta_suma),
    }
    _MEMO["datos"] = datos
    return copy.deepcopy(datos)


# ---------------------------------------------------------------------------
# H_UNI_149
# ---------------------------------------------------------------------------

def ley_149():
    """``H_UNI_149``: ``sigma`` es involucion unimodular y ``sigma(L) = E8``."""
    datos = datos_galois()
    ok = (
        datos["determinante"] in (1, -1)
        and datos["involucion"] is True
        and datos["preserva_2z8"] is True
        and datos["invariantes_sigma_l"] == list(_INVARIANTES)
        and datos["indice_sigma_l"] == _INDICE_L
        and datos["det_gram_sigma_l"] == 256
        and datos["det_forma_sigma_l"] == 1
        and datos["par_sigma_l"] is True
        and datos["definida_positiva"] is True
        and datos["norma_minima_sigma_l"] == 4
        and datos["raices_sigma_l"] == 240
    )
    return {
        "nombre": "H_UNI_149",
        "detalle": {
            "matriz": [list(fila) for fila in datos["matriz"]],
            "determinante": datos["determinante"],
            "involucion": datos["involucion"],
            "preserva_2z8": datos["preserva_2z8"],
            "invariantes_sigma_l": datos["invariantes_sigma_l"],
            "indice_sigma_l": datos["indice_sigma_l"],
            "det_gram_sigma_l": datos["det_gram_sigma_l"],
            "det_forma_sigma_l": datos["det_forma_sigma_l"],
            "par_sigma_l": datos["par_sigma_l"],
            "definida_positiva": datos["definida_positiva"],
            "normas_imagen_raices": dict(datos["normas_imagen_raices"]),
            "norma_minima_sigma_l": datos["norma_minima_sigma_l"],
            "raices_sigma_l": datos["raices_sigma_l"],
        },
        "identificacion": "sigma(L) = E8",
        "se_cumple": bool(ok),
        "enunciado": (
            "En coordenadas dobladas d = 2(p, r) el automorfismo de Galois "
            "sqrt 5 -> -sqrt 5 actua sobre cada par (x, y) = (2p, 2r) como "
            "(x + y, -y).  Es una involucion (sigma^2 = Id), entera y "
            "unimodular (det = 1), y preserva 2 Z^8.  No es una isometria de "
            "la forma estandar: lleva 120 raices a norma 4 y 120 a norma 8.  "
            "Sin embargo sigma(L) es otra copia de E8: invariantes de Smith "
            "(1,1,1,1,2,2,2,2), indice 16 en Z^8, base con Gram de "
            "determinante 256 y entradas pares, de modo que G/2 es entera, "
            "par, unimodular y definida positiva; sus 240 vectores minimos "
            "tienen norma 4."),
    }


# ---------------------------------------------------------------------------
# H_UNI_150
# ---------------------------------------------------------------------------

def ley_150():
    """``H_UNI_150``: torre exacta y grupo de pegado ``(Z/2)^4``."""
    datos = datos_galois()
    ok = (
        datos["dim_l"] == 4
        and datos["dim_sigma_l"] == 4
        and datos["dim_interseccion"] == 2
        and datos["dim_suma"] == 6
        and datos["indice_l"] == _INDICE_L
        and datos["indice_sigma_l"] == _INDICE_L
        and datos["indice_suma"] == 4
        and datos["indice_interseccion"] == 64
        and datos["indice_l_interseccion"] == 4
        and datos["orden_pegado"] == _ORDEN_PEGADO
        and datos["estructura_pegado"] == "(Z/2)^4"
        and datos["interseccion_ortogonal_suma"] is True
        and datos["forma_rango"] == 4
        and datos["forma_no_degenerada"] is True
    )
    return {
        "nombre": "H_UNI_150",
        "detalle": {
            "dim_l": datos["dim_l"],
            "dim_sigma_l": datos["dim_sigma_l"],
            "dim_interseccion": datos["dim_interseccion"],
            "dim_suma": datos["dim_suma"],
            "indice_l": datos["indice_l"],
            "indice_suma": datos["indice_suma"],
            "indice_interseccion": datos["indice_interseccion"],
            "indice_l_interseccion": datos["indice_l_interseccion"],
            "orden_pegado": datos["orden_pegado"],
            "estructura_pegado": datos["estructura_pegado"],
            "interseccion_ortogonal_suma": datos[
                "interseccion_ortogonal_suma"],
            "forma_bilineal": [list(fila) for fila in datos["forma_bilineal"]],
            "forma_rango": datos["forma_rango"],
            "forma_no_degenerada": datos["forma_no_degenerada"],
            "subespacios": dict(datos["subespacios"]),
        },
        "identificacion": "(L + sigma(L)) / (L ^ sigma(L)) = (Z/2)^4",
        "se_cumple": bool(ok),
        "enunciado": (
            "Como 2 Z^8 esta contenida en L y en sigma(L), la torre se lee "
            "en F_2^8 = Z^8 / 2 Z^8: L y sigma(L) dan subespacios de "
            "dimension 4, la interseccion tiene dimension 2 y la suma 6.  "
            "Por tanto [L : L ^ sigma(L)] = 4, [Z^8 : L ^ sigma(L)] = 64, "
            "[Z^8 : L + sigma(L)] = 4 y (L + sigma(L)) / (L ^ sigma(L)) "
            "tiene orden 16, es (Z/2)^4.  La interseccion es el radical de "
            "la suma para <x,y> mod 2, de modo que la forma bilineal inducida "
            "esta bien definida y es no degenerada de rango 4."),
    }


# ---------------------------------------------------------------------------
# H_UNI_151
# ---------------------------------------------------------------------------

def ley_151():
    """``H_UNI_151``: cruce con las clases de norma y series hasta 20."""
    datos = datos_galois()
    ok = (
        datos["cota"] == _COTA
        and len(datos["cosets_pegado"]) == 4
        and datos["cosets_subconjunto_activo"] is True
        and datos["cosets_en_activo"] == 4
        and datos["subgrupo_activo_orden"] == 8
        and datos["norma_minima_interseccion"] == 4
        and datos["norma_minima_suma"] == 2
        and datos["theta_l"] == [1, 0, 0, 0, 240, 0, 0, 0, 2160, 0, 0, 0,
                                 6720, 0, 0, 0, 17520, 0, 0, 0, 30240]
        and datos["theta_interseccion"][4] == 48
        and len(datos["theta_interseccion"]) == _COTA + 1
        and len(datos["theta_suma"]) == _COTA + 1
    )
    return {
        "nombre": "H_UNI_151",
        "detalle": {
            "cota": datos["cota"],
            "niveles": list(range(_COTA + 1)),
            "cosets_pegado": [list(c) for c in datos["cosets_pegado"]],
            "cosets_en_activo": datos["cosets_en_activo"],
            "subgrupo_activo_orden": datos["subgrupo_activo_orden"],
            "cosets_subconjunto_activo": datos["cosets_subconjunto_activo"],
            "theta_l": list(datos["theta_l"]),
            "theta_interseccion": list(datos["theta_interseccion"]),
            "theta_suma": list(datos["theta_suma"]),
            "norma_minima_interseccion": datos["norma_minima_interseccion"],
            "norma_minima_suma": datos["norma_minima_suma"],
            "puntos_l": datos["puntos_l"],
            "puntos_interseccion": datos["puntos_interseccion"],
            "puntos_suma": datos["puntos_suma"],
        },
        "identificacion": "cosets de (L + sigma(L)) / L dentro de Z^8 / L",
        "se_cumple": bool(ok),
        "enunciado": (
            "Los 4 cosets de (L + sigma(L)) / L se proyectan en las 16 "
            "clases de Z^8 / L como {(0,0,0,0), (0,1,0,1), (1,0,1,0), "
            "(1,1,1,1)}; los cuatro tienen peso par y caen dentro del "
            "subgrupo activo de indice 2 (el de las normas = 0 mod 4).  La "
            "dinamica sobre (suma de cuadrados, mascara de paridad) da las "
            "series de representacion de L ^ sigma(L) y de L + sigma(L) "
            "hasta nivel 20 sin enumerar la bola: la interseccion empieza en "
            "norma 4 y la suma en norma 2."),
    }


# ---------------------------------------------------------------------------
# Construccion
# ---------------------------------------------------------------------------

def construir_galois_icosiano():
    """Construye el bloque ``v0.33.0`` del recibo."""
    if _CACHE:
        return copy.deepcopy(_CACHE[0])
    datos = datos_galois()
    leyes = {
        "H_UNI_149": ley_149(),
        "H_UNI_150": ley_150(),
        "H_UNI_151": ley_151(),
    }
    bloque = {
        "involucion": {
            "matriz": [list(fila) for fila in datos["matriz"]],
            "determinante": datos["determinante"],
            "involucion": datos["involucion"],
            "preserva_2z8": datos["preserva_2z8"],
            "invariantes_sigma_l": list(datos["invariantes_sigma_l"]),
            "indice_sigma_l": datos["indice_sigma_l"],
            "gram_sigma_l": [list(fila) for fila in datos["gram_sigma_l"]],
            "det_gram_sigma_l": datos["det_gram_sigma_l"],
            "det_forma_sigma_l": datos["det_forma_sigma_l"],
            "par_sigma_l": datos["par_sigma_l"],
            "definida_positiva": datos["definida_positiva"],
            "normas_imagen_raices": dict(datos["normas_imagen_raices"]),
            "norma_minima_sigma_l": datos["norma_minima_sigma_l"],
            "raices_sigma_l": datos["raices_sigma_l"],
        },
        "torre": {
            "dim_l": datos["dim_l"],
            "dim_sigma_l": datos["dim_sigma_l"],
            "dim_interseccion": datos["dim_interseccion"],
            "dim_suma": datos["dim_suma"],
            "indice_l": datos["indice_l"],
            "indice_suma": datos["indice_suma"],
            "indice_interseccion": datos["indice_interseccion"],
            "indice_l_interseccion": datos["indice_l_interseccion"],
            "orden_pegado": datos["orden_pegado"],
            "estructura_pegado": datos["estructura_pegado"],
            "interseccion_ortogonal_suma": datos[
                "interseccion_ortogonal_suma"],
            "forma_bilineal": [list(fila) for fila in datos["forma_bilineal"]],
            "forma_rango": datos["forma_rango"],
            "forma_no_degenerada": datos["forma_no_degenerada"],
            "subespacios": dict(datos["subespacios"]),
        },
        "clases_norma": {
            "cota": datos["cota"],
            "nivel_20": datos["nivel_20"],
            "cosets_pegado": [list(c) for c in datos["cosets_pegado"]],
            "cosets_en_activo": datos["cosets_en_activo"],
            "subgrupo_activo_orden": datos["subgrupo_activo_orden"],
            "cosets_subconjunto_activo": datos["cosets_subconjunto_activo"],
            "theta_l": list(datos["theta_l"]),
            "theta_interseccion": list(datos["theta_interseccion"]),
            "theta_suma": list(datos["theta_suma"]),
            "norma_minima_interseccion": datos["norma_minima_interseccion"],
            "norma_minima_suma": datos["norma_minima_suma"],
            "puntos_l": datos["puntos_l"],
            "puntos_interseccion": datos["puntos_interseccion"],
            "puntos_suma": datos["puntos_suma"],
        },
        "leyes": leyes,
        "todas": bool(all(ley["se_cumple"] for ley in leyes.values())),
        "limites": {
            "dimension": _DIMENSION,
            "cota": _COTA,
            "indice_l": datos["indice_l"],
            "indice_interseccion": datos["indice_interseccion"],
            "indice_suma": datos["indice_suma"],
            "orden_pegado": datos["orden_pegado"],
            "raices_sigma_l": datos["raices_sigma_l"],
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
    "datos_galois",
    "ley_149",
    "ley_150",
    "ley_151",
    "construir_galois_icosiano",
]
