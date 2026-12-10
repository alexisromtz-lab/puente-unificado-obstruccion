"""Serie theta de E8, 600-celdas combinatorias y grupo ``W(H4)`` (``v0.31.0``).

Bloque aditivo sobre ``v0.30.0``.  Alli se identificaron los ``120``
vertices de las 600-celdas con el grupo binario icosaedrico ``2I`` y las
``240`` raices de ``E8`` con ``U + phi U`` (``U = 2I``).  Este bloque
exprime esa identificacion en tres lecturas que no dependen de ningun
ajuste numerico:

* ``H_UNI_145`` (**serie theta y reparto por clases**).  En coordenadas
  dobladas ``d = 2 (p, r)`` del modelo ``(1, phi)`` las ``240`` raices
  tienen ``sum d_k^2 = 4`` y generan una red ``L`` de rango ``8`` y
  indice ``16`` en ``Z^8``, con invariantes de Smith
  ``(1,1,1,1,2,2,2,2)``; como ``2 Z^8 <= L``, la clase de un entero
  depende solo de su paridad.  Clasificando los enteros de
  ``sum d_k^2 <= 16`` por su clase en ``Z^8 / L`` resulta que en los
  niveles ``4, 8, 12, 16`` aparecen exactamente ``8`` de las ``16``
  clases: la clase cero aporta la serie theta de ``E8``
  ``(240, 2160, 6720, 17520)`` y cada una de las otras siete aporta
  ``(128, 1024, 3584, 8192)``.  Por tanto
  ``r_8(4k) = theta_E8(4k) + 7 b_k``, identidad que se contrasta con la
  formula exacta ``r_8(n) = 16 sum_{d|n} (-1)^(n+d) d^3``.  Los ``240``
  vectores minimales de la clase cero son exactamente las raices.
* ``H_UNI_146`` (**reconstruccion combinatoria de las 600-celdas**).  Los
  vertices son los ``120`` icosianos; las ``720`` aristas son los pares
  del grafo de Cayley; los ``1200`` triangulos y los ``600`` tetraedros
  son los cliques de tamano ``3`` y ``4``.  Cada tetraedro es regular
  (sus ``6`` productos internos valen ``phi/2``) y la incidencia es la de
  una ``3``-esfera triangulada: ``20`` celdas por vertice, ``5`` por
  arista y ``2`` por triangulo, con ``f``-vector ``(120, 720, 1200, 600)``
  y caracteristica de Euler ``0``.
* ``H_UNI_147`` (**orden de ``W(H4)``**).  La accion izquierda-derecha de
  ``2I x 2I`` sobre los ``120`` vertices tiene imagen de orden ``7200`` y
  nucleo de orden ``2`` (el centro diagonal: ``(1,1)`` y ``(-1,-1)``).
  La reflexion ``r(x) = -conj(x)`` (matriz ``diag(-1,1,1,1)``) preserva
  el conjunto de vertices, normaliza la imagen y no pertenece a ella
  porque invierte la orientacion; luego
  ``W(H4) = (2I x 2I) / {+-1} : C2`` tiene orden ``14400``.  Las ``120``
  reflexiones ``s_v(x) = x - 2 <x,v> v`` en las raices estan todas en
  ese grupo, de modo que el grupo es el de Coxeter ``H4``, cuyo orden
  ``(1+1)(11+1)(19+1)(29+1) = 14400`` coincide.

Todo se calcula con ``int``, ``Fraction`` y ``Q(sqrt 5)``; sin ``float``,
red, reloj ni rutas absolutas dentro del bloque construido.
"""

import copy
from collections import Counter
from fractions import Fraction

from .exacto import (contiene_float, contiene_ruta_absoluta,
                     determinante_entero, smith_con_transformaciones)
from .representacion_icosiana import (_coordenadas, _q_conj, _q_mul, _q_re,
                                      datos_grafo, datos_grupo,
                                      datos_raices_e8)
from .rigidez_grados_libertad_platonica import _F5, _texto5

_CACHE = []
_MEMO = {}

_CERO = _F5(0)
_UNO = _F5(1)
_PHI = _F5(Fraction(1, 2), Fraction(1, 2))
_PHI_MEDIO = _PHI * _F5(Fraction(1, 2))

_DIMENSION = 8
_VERTICES = 120
_ARISTAS = 720
_TRIANGULOS = 1200
_CELDAS = 600
_COTA = 16
_NIVELES = (4, 8, 12, 16)
_THETA_E8 = (240, 2160, 6720, 17520)
_THETA_OTRAS = (128, 1024, 3584, 8192)
_CLASES = 16
_CLASES_NIVEL = 8
_EXPONENTES_H4 = (1, 11, 19, 29)
_ORDEN_W_H4 = 14400


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------

def _memo(func):
    """Cachea resultados por nombre y argumentos inmutables."""

    def envuelto(*args):
        clave = (func.__name__, args)
        if clave not in _MEMO:
            _MEMO[clave] = func(*args)
        return _MEMO[clave]

    return envuelto


def _r8(n):
    """``r_8(n) = 16 sum_{d|n} (-1)^(n+d) d^3``, formula exacta."""
    total = 0
    for d in range(1, n + 1):
        if n % d == 0:
            total += (-1) ** (n + d) * d ** 3
    return 16 * total


def _raices():
    """Las ``240`` raices en coordenadas dobladas ``d = 2 (p, r)``."""
    vertices = datos_grupo()["vertices"]
    unidades = sorted({_coordenadas(v) for v in vertices})
    dobladas = sorted({_coordenadas(tuple(valor * _PHI for valor in v))
                       for v in vertices})
    return unidades, dobladas


def _producto_interno(a, b):
    """``<v_a, v_b> = Re(v_b conj(v_a))`` para icosianos unitarios."""
    return _q_re(_q_mul(b, _q_conj(a)))


# ---------------------------------------------------------------------------
# H_UNI_145: serie theta y clases de Z^8 / L
# ---------------------------------------------------------------------------

def _clasificador(raices):
    """Invariantes de Smith de la red de raices y su mapa de clases."""
    matriz = [[u[i] for u in raices] for i in range(_DIMENSION)]
    smith, transformacion, _ = smith_con_transformaciones(matriz)
    if determinante_entero(transformacion) not in (1, -1):
        raise ArithmeticError("transformacion no unimodular")
    invariantes = [smith[i][i] for i in range(_DIMENSION)]
    if any(valor == 0 for valor in invariantes):
        raise ArithmeticError("red de rango incompleto")
    indice = 1
    for valor in invariantes:
        indice *= valor
    pivotes = [i for i in range(_DIMENSION) if invariantes[i] != 1]

    def clase(u):
        w = [sum(transformacion[i][k] * u[k] for k in range(_DIMENSION))
             for i in range(_DIMENSION)]
        return tuple(w[i] % invariantes[i] for i in pivotes)

    cero = (0,) * len(pivotes)
    distintos = {m: clase(tuple((m >> k) & 1 for k in range(_DIMENSION)))
                 for m in range(2 ** _DIMENSION)}
    dos_en_red = all(
        clase(tuple(2 if k == i else 0 for k in range(_DIMENSION))) == cero
        for i in range(_DIMENSION))
    return {
        "invariantes": invariantes,
        "indice": indice,
        "pivotes": pivotes,
        "cero": cero,
        "clase": clase,
        "por_paridad": distintos,
        "dos_en_red": bool(dos_en_red),
        "paridad_biyectiva": len(set(distintos.values())) == 2 ** len(pivotes),
    }


def _bola(cota):
    """Vectores enteros de ``sum u_k^2 <= cota`` con poda exacta."""
    salida = []
    valores = [0] * _DIMENSION

    def recorrer(k, suma):
        if k == _DIMENSION:
            salida.append((tuple(valores), suma))
            return
        tope = 0
        while (tope + 1) * (tope + 1) <= cota - suma:
            tope += 1
        for x in range(-tope, tope + 1):
            valores[k] = x
            recorrer(k + 1, suma + x * x)

    recorrer(0, 0)
    return salida


@_memo
def datos_theta():
    """``H_UNI_145``: serie theta de la red y reparto de ``r_8``."""
    unidades, dobladas = _raices()
    raices = sorted(set(unidades) | set(dobladas))
    disjuntas = len(set(unidades) & set(dobladas)) == 0
    normas = sorted({sum(x * x for x in u) for u in raices})

    datos = _clasificador(raices)
    clase = datos["clase"]
    cero = datos["cero"]
    paridad = datos["por_paridad"]

    conteo = Counter()
    valores = [0] * _DIMENSION

    def recorrer(k, suma, mascara):
        if k == _DIMENSION:
            conteo[(suma, paridad[mascara])] += 1
            return
        tope = 0
        while (tope + 1) * (tope + 1) <= _COTA - suma:
            tope += 1
        for x in range(-tope, tope + 1):
            valores[k] = x
            recorrer(k + 1, suma + x * x, mascara | ((x & 1) << k))

    recorrer(0, 0, 0)

    theta_cero = [conteo.get((nivel, cero), 0) for nivel in _NIVELES]
    presentes = {clave[1] for clave in conteo if clave[0] in _NIVELES}
    otras = {clase_presente: [conteo.get((nivel, clase_presente), 0)
                             for nivel in _NIVELES]
             for clase_presente in presentes if clase_presente != cero}
    clases_por_nivel = [len({clave[1] for clave in conteo
                             if clave[0] == nivel}) for nivel in _NIVELES]
    valores_otras = sorted({tuple(fila) for fila in otras.values()})
    r8 = [sum(conteo[clave] for clave in conteo if clave[0] == nivel)
          for nivel in _NIVELES]
    r8_formula = [_r8(nivel) for nivel in _NIVELES]

    minimales = {u for u, nivel in _bola(4)
                 if nivel == 4 and clase(u) == cero}
    raices_conjunto = set(raices)

    identidad = all(
        r8[k] == theta_cero[k] + len(otras) * _THETA_OTRAS[k]
        for k in range(len(_NIVELES)))
    return {
        "unidades": len(unidades),
        "phi_unidades": len(dobladas),
        "raices": len(raices),
        "disjuntas": bool(disjuntas),
        "normas": normas,
        "invariantes": datos["invariantes"],
        "indice": datos["indice"],
        "clases": datos["indice"],
        "clase_cero": list(cero),
        "dos_en_red": datos["dos_en_red"],
        "paridad_biyectiva": datos["paridad_biyectiva"],
        "niveles": list(_NIVELES),
        "clases_por_nivel": clases_por_nivel,
        "theta_e8": list(_THETA_E8),
        "theta_clase_cero": theta_cero,
        "theta_otras": [list(fila) for fila in valores_otras],
        "otras_cuentas": len(otras),
        "r8": r8,
        "r8_formula": r8_formula,
        "identidad": bool(identidad),
        "minimales_cero": len(minimales),
        "minimales_iguales": bool(minimales == raices_conjunto),
        "puntos_bola": sum(conteo.values()),
        "concordancia_v030": {
            "indice": datos_raices_e8()["indice"],
            "det_gram": datos_raices_e8()["det_gram"],
            "referencia": "H_UNI_144",
        },
    }


def ley_theta():
    """``H_UNI_145``: ``theta_L = theta_E8`` y reparto de ``r_8``."""
    datos = datos_theta()
    ok = (
        datos["unidades"] == _VERTICES
        and datos["phi_unidades"] == _VERTICES
        and datos["raices"] == 2 * _VERTICES
        and datos["disjuntas"] is True
        and datos["normas"] == [4]
        and datos["invariantes"] == [1, 1, 1, 1, 2, 2, 2, 2]
        and datos["indice"] == 16
        and datos["clases"] == _CLASES
        and datos["clase_cero"] == [0, 0, 0, 0]
        and datos["dos_en_red"] is True
        and datos["paridad_biyectiva"] is True
        and datos["clases_por_nivel"] == [8, 8, 8, 8]
        and datos["theta_clase_cero"] == list(_THETA_E8)
        and datos["theta_otras"] == [list(_THETA_OTRAS)]
        and datos["otras_cuentas"] == 7
        and datos["r8"] == datos["r8_formula"]
        and datos["identidad"] is True
        and datos["minimales_cero"] == 2 * _VERTICES
        and datos["minimales_iguales"] is True
    )
    return {
        "nombre": "H_UNI_145",
        "detalle": {
            "raices": datos["raices"],
            "invariantes": datos["invariantes"],
            "indice": datos["indice"],
            "clases": datos["clases"],
            "clases_por_nivel": datos["clases_por_nivel"],
            "niveles": datos["niveles"],
            "theta_clase_cero": datos["theta_clase_cero"],
            "theta_otras": datos["theta_otras"],
            "otras_cuentas": datos["otras_cuentas"],
            "r8": datos["r8"],
            "r8_formula": datos["r8_formula"],
            "minimales_cero": datos["minimales_cero"],
            "puntos_bola": datos["puntos_bola"],
            "concordancia_v030": dict(datos["concordancia_v030"]),
            "formula_r8": "r_8(n) = 16 sum_{d|n} (-1)^(n+d) d^3",
        },
        "identificacion": "theta_L = theta_E8",
        "se_cumple": bool(ok),
        "enunciado": (
            "En coordenadas dobladas d = 2(p, r) del modelo (1, phi) las "
            "240 raices U + phi*U tienen sum d_k^2 = 4 y generan una red L "
            "de rango 8 e indice 16 en Z^8 con invariantes de Smith "
            "(1,1,1,1,2,2,2,2).  Como 2 Z^8 esta contenida en L, la clase "
            "de un entero modulo L depende solo de su paridad.  "
            "Clasificando los enteros de sum d_k^2 <= 16 por clase, en los "
            "niveles 4, 8, 12 y 16 aparecen exactamente 8 de las 16 "
            "clases: la clase cero aporta la serie theta de E8 "
            "(240, 2160, 6720, 17520) y cada una de las otras siete aporta "
            "(128, 1024, 3584, 8192).  Por tanto "
            "r_8(4k) = theta_E8(4k) + 7 b_k, identidad que se comprueba "
            "con la formula exacta r_8(n) = 16 sum_{d|n} (-1)^(n+d) d^3.  "
            "Los 240 vectores minimales de la clase cero son exactamente "
            "las raices."),
    }


# ---------------------------------------------------------------------------
# H_UNI_146: reconstruccion combinatoria de las 600-celdas
# ---------------------------------------------------------------------------

@_memo
def datos_celdas():
    """``H_UNI_146``: aristas, triangulos y tetraedros desde ``2I``."""
    datos = datos_grupo()
    vertices = datos["vertices"]
    n = len(vertices)
    aristas = tuple(datos_grafo()["aristas"])

    adyacencia = [set() for _ in range(n)]
    for i, j in aristas:
        adyacencia[i].add(j)
        adyacencia[j].add(i)

    triangulos = []
    for i, j in aristas:
        for k in adyacencia[i] & adyacencia[j]:
            if k > j:
                triangulos.append((i, j, k))
    triangulos.sort()

    celdas = []
    for i, j, k in triangulos:
        for l in adyacencia[i] & adyacencia[j] & adyacencia[k]:
            if l > k:
                celdas.append((i, j, k, l))
    celdas.sort()

    regular = all(
        _producto_interno(vertices[celda[a]], vertices[celda[b]])
        == _PHI_MEDIO
        for celda in celdas
        for a in range(4) for b in range(a + 1, 4))

    distribucion = Counter()
    for i in range(n):
        for j in range(i + 1, n):
            valor = _producto_interno(vertices[i], vertices[j])
            distribucion[_texto5(valor)] += 1

    por_vertice = Counter()
    por_arista = Counter()
    por_triangulo = Counter()
    for celda in celdas:
        for v in celda:
            por_vertice[v] += 1
        for a in range(4):
            for b in range(a + 1, 4):
                por_arista[(celda[a], celda[b])] += 1
        for a in range(4):
            for b in range(a + 1, 4):
                for c in range(b + 1, 4):
                    por_triangulo[(celda[a], celda[b], celda[c])] += 1

    return {
        "vertices": n,
        "aristas": len(aristas),
        "triangulos": len(triangulos),
        "tetraedros": len(celdas),
        "regular": bool(regular),
        "producto_arista": _texto5(_PHI_MEDIO),
        "distribucion": {clave: distribucion[clave]
                         for clave in sorted(distribucion)},
        "f_vector": [n, len(aristas), len(triangulos), len(celdas)],
        "euler": n - len(aristas) + len(triangulos) - len(celdas),
        "celdas_por_vertice": sorted(set(por_vertice.values())),
        "celdas_por_arista": sorted(set(por_arista.values())),
        "celdas_por_triangulo": sorted(set(por_triangulo.values())),
        "vertices_cubiertos": len(por_vertice),
        "aristas_cubiertas": len(por_arista),
        "triangulos_cubiertos": len(por_triangulo),
        "triangulos_exactos": set(por_triangulo) == set(triangulos),
        "aristas_exactas": set(por_arista) == set(aristas),
    }


def ley_celdas():
    """``H_UNI_146``: las 600-celdas se reconstruyen desde el grupo."""
    datos = datos_celdas()
    ok = (
        datos["vertices"] == _VERTICES
        and datos["aristas"] == _ARISTAS
        and datos["triangulos"] == _TRIANGULOS
        and datos["tetraedros"] == _CELDAS
        and datos["regular"] is True
        and datos["f_vector"] == [_VERTICES, _ARISTAS, _TRIANGULOS, _CELDAS]
        and datos["euler"] == 0
        and datos["celdas_por_vertice"] == [20]
        and datos["celdas_por_arista"] == [5]
        and datos["celdas_por_triangulo"] == [2]
        and datos["vertices_cubiertos"] == _VERTICES
        and datos["aristas_cubiertas"] == _ARISTAS
        and datos["triangulos_cubiertos"] == _TRIANGULOS
        and datos["triangulos_exactos"] is True
        and datos["aristas_exactas"] is True
    )
    return {
        "nombre": "H_UNI_146",
        "detalle": {
            "vertices": datos["vertices"],
            "aristas": datos["aristas"],
            "triangulos": datos["triangulos"],
            "tetraedros": datos["tetraedros"],
            "regular": datos["regular"],
            "producto_arista": datos["producto_arista"],
            "f_vector": datos["f_vector"],
            "euler": datos["euler"],
            "celdas_por_vertice": datos["celdas_por_vertice"],
            "celdas_por_arista": datos["celdas_por_arista"],
            "celdas_por_triangulo": datos["celdas_por_triangulo"],
            "distribucion": dict(datos["distribucion"]),
        },
        "identificacion": "600-celdas = cliques del grafo de Cayley",
        "se_cumple": bool(ok),
        "enunciado": (
            "Los vertices son los 120 icosianos unitarios y las 720 aristas "
            "el grafo de Cayley Cay(2I, S).  Los 1200 triangulos son los "
            "3-cliques y los 600 tetraedros los 4-cliques; cada tetraedro "
            "es regular porque sus 6 productos internos valen phi/2.  La "
            "incidencia es la de una 3-esfera triangulada: 20 celdas por "
            "vertice, 5 por arista y 2 por triangulo, con f-vector "
            "(120, 720, 1200, 600) y caracteristica de Euler 0."),
    }


# ---------------------------------------------------------------------------
# H_UNI_147: orden de W(H4)
# ---------------------------------------------------------------------------

def _cierre(generadores, n=_VERTICES):
    """Clausura de un conjunto de permutaciones (``bytes``) por composicion."""
    identidad = bytes(range(n))
    visto = {identidad}
    frontera = [identidad]
    while frontera:
        nueva = []
        for x in frontera:
            for g in generadores:
                y = bytes(map(g.__getitem__, x))
                if y not in visto:
                    visto.add(y)
                    nueva.append(y)
        frontera = nueva
    return visto


@_memo
def datos_simetria():
    """``H_UNI_147``: ``|W(H4)| = 14400`` por clausura exacta."""
    datos = datos_grupo()
    vertices = datos["vertices"]
    tabla = datos["tabla"]
    ordenes = datos["ordenes"]
    indice = datos["indice"]
    e = datos["identidad"]
    n = len(vertices)

    def subgrupo(generadores):
        visto = {e}
        frontera = [e]
        while frontera:
            nueva = []
            for x in frontera:
                for g in generadores:
                    y = tabla[g][x]
                    if y not in visto:
                        visto.add(y)
                        nueva.append(y)
            frontera = nueva
        return visto

    candidatos_6 = [g for g in range(n) if ordenes[g] == 6]
    candidatos_10 = [g for g in range(n) if ordenes[g] == 10]
    generadores = None
    for g1 in candidatos_6:
        for g2 in candidatos_10:
            if len(subgrupo((g1, g2))) == n:
                generadores = (g1, g2)
                break
        if generadores is not None:
            break
    if generadores is None:
        raise ArithmeticError("no se hallaron dos generadores")

    izquierda = [bytes(tabla[g][i] for i in range(n)) for g in generadores]
    derecha = [bytes(tabla[i][g] for i in range(n)) for g in generadores]

    imagen = _cierre(izquierda + derecha)
    if len(imagen) * 2 != n * n:
        raise ArithmeticError("la imagen no tiene orden 7200")

    centro = datos["centro"]
    if len(centro) != 2:
        raise ArithmeticError("centro inesperado")
    antipoda = next(c for c in centro if c != e)

    def reflejo(i):
        a, b, c, d = vertices[i]
        return indice[(-a, b, c, d)]

    reflexion = bytes(reflejo(i) for i in range(n))
    normaliza = all(bytes(map(reflexion.__getitem__,
                             bytes(map(p.__getitem__, reflexion))))
                    in imagen for p in imagen)
    fuera = reflexion not in imagen

    grupo = _cierre(izquierda + derecha + [reflexion])
    if len(grupo) != 2 * len(imagen):
        raise ArithmeticError("el orden del grupo no se duplica")

    def espejo(i, j):
        """Reflexion ``s_v`` con ``v = vertices[j]`` aplicada a ``vertices[i]``."""
        x = vertices[i]
        v = vertices[j]
        escala = 2 * _producto_interno(x, v)
        return (x[0] - escala * v[0], x[1] - escala * v[1],
                x[2] - escala * v[2], x[3] - escala * v[3])

    reflexiones = 0
    for j in range(n):
        permutacion = bytes(indice[espejo(i, j)] for i in range(n))
        if permutacion in grupo:
            reflexiones += 1

    return {
        "orden_unidades": n,
        "generadores": [int(g) for g in generadores],
        "ordenes_generadores": [ordenes[g] for g in generadores],
        "imagen": len(imagen),
        "nucleo": (n * n) // len(imagen),
        "antipoda": antipoda,
        "reflexion": "diag(-1,1,1,1) = -conj",
        "reflexion_fuera": bool(fuera),
        "normaliza": bool(normaliza),
        "orden": len(grupo),
        "cociente": len(grupo) // len(imagen),
        "reflexiones_raiz": reflexiones,
        "todas_reflexiones": reflexiones == n,
        "exponentes": list(_EXPONENTES_H4),
        "orden_por_exponentes": _orden_por_exponentes(),
    }


def _orden_por_exponentes():
    """``prod (e_j + 1) = 2*12*20*30 = |W(H4)|`` (identidad de Coxeter)."""
    total = 1
    for e in _EXPONENTES_H4:
        total *= e + 1
    return total


def ley_simetria():
    """``H_UNI_147``: orden ``14400`` del grupo de simetria ``W(H4)``."""
    datos = datos_simetria()
    ok = (
        datos["orden_unidades"] == _VERTICES
        and datos["ordenes_generadores"] == [6, 10]
        and datos["imagen"] == 7200
        and datos["nucleo"] == 2
        and datos["reflexion_fuera"] is True
        and datos["normaliza"] is True
        and datos["orden"] == _ORDEN_W_H4
        and datos["cociente"] == 2
        and datos["todas_reflexiones"] is True
        and datos["orden_por_exponentes"] == _ORDEN_W_H4
    )
    return {
        "nombre": "H_UNI_147",
        "detalle": {
            "orden_unidades": datos["orden_unidades"],
            "ordenes_generadores": datos["ordenes_generadores"],
            "imagen": datos["imagen"],
            "nucleo": datos["nucleo"],
            "reflexion": datos["reflexion"],
            "reflexion_fuera": datos["reflexion_fuera"],
            "normaliza": datos["normaliza"],
            "orden": datos["orden"],
            "cociente": datos["cociente"],
            "reflexiones_raiz": datos["reflexiones_raiz"],
            "exponentes": datos["exponentes"],
            "orden_por_exponentes": datos["orden_por_exponentes"],
            "formula": "|W(H4)| = |2I|^2 / 2 * 2 = 14400",
        },
        "identificacion": "W(H4)",
        "se_cumple": bool(ok),
        "enunciado": (
            "La accion izquierda-derecha de 2I x 2I sobre los 120 vertices "
            "icosianos tiene imagen de orden 7200 y nucleo de orden 2, el "
            "centro diagonal {(1,1), (-1,-1)}; por tanto "
            "(2I x 2I)/{+-1} tiene orden 7200.  La reflexion "
            "r(x) = -conj(x), de matriz diag(-1,1,1,1), preserva el "
            "conjunto de vertices, normaliza la imagen y no pertenece a "
            "ella porque invierte la orientacion, luego "
            "W(H4) = (2I x 2I)/{+-1} : C2 tiene orden 2 * 7200 = 14400.  "
            "Las 120 reflexiones s_v(x) = x - 2<x,v> v en las raices "
            "pertenecen al grupo, de modo que este es el grupo de Coxeter "
            "H4, cuyo orden es (1+1)(11+1)(19+1)(29+1) = 14400."),
    }


# ---------------------------------------------------------------------------
# Construccion
# ---------------------------------------------------------------------------

def construir_icosianos_e8():
    """Construye el bloque ``v0.31.0`` del recibo."""
    if _CACHE:
        return copy.deepcopy(_CACHE[0])
    theta = datos_theta()
    celdas = datos_celdas()
    simetria = datos_simetria()
    leyes = {
        "H_UNI_145": ley_theta(),
        "H_UNI_146": ley_celdas(),
        "H_UNI_147": ley_simetria(),
    }
    bloque = {
        "serie_theta": {
            "raices": theta["raices"],
            "unidades": theta["unidades"],
            "phi_unidades": theta["phi_unidades"],
            "disjuntas": theta["disjuntas"],
            "normas": theta["normas"],
            "invariantes": theta["invariantes"],
            "indice": theta["indice"],
            "clases": theta["clases"],
            "clases_por_nivel": theta["clases_por_nivel"],
            "niveles": theta["niveles"],
            "theta_clase_cero": theta["theta_clase_cero"],
            "theta_otras": theta["theta_otras"],
            "otras_cuentas": theta["otras_cuentas"],
            "r8": theta["r8"],
            "r8_formula": theta["r8_formula"],
            "minimales_cero": theta["minimales_cero"],
            "puntos_bola": theta["puntos_bola"],
            "dos_en_red": theta["dos_en_red"],
        },
        "celdas_combinatorias": {
            "vertices": celdas["vertices"],
            "aristas": celdas["aristas"],
            "triangulos": celdas["triangulos"],
            "tetraedros": celdas["tetraedros"],
            "regular": celdas["regular"],
            "producto_arista": celdas["producto_arista"],
            "f_vector": celdas["f_vector"],
            "euler": celdas["euler"],
            "celdas_por_vertice": celdas["celdas_por_vertice"],
            "celdas_por_arista": celdas["celdas_por_arista"],
            "celdas_por_triangulo": celdas["celdas_por_triangulo"],
            "distribucion": dict(celdas["distribucion"]),
        },
        "grupo_simetria": {
            "orden_unidades": simetria["orden_unidades"],
            "ordenes_generadores": simetria["ordenes_generadores"],
            "imagen": simetria["imagen"],
            "nucleo": simetria["nucleo"],
            "reflexion": simetria["reflexion"],
            "reflexion_fuera": simetria["reflexion_fuera"],
            "normaliza": simetria["normaliza"],
            "orden": simetria["orden"],
            "cociente": simetria["cociente"],
            "reflexiones_raiz": simetria["reflexiones_raiz"],
            "exponentes": simetria["exponentes"],
            "orden_por_exponentes": simetria["orden_por_exponentes"],
        },
        "leyes": leyes,
        "todas": bool(all(ley["se_cumple"] for ley in leyes.values())),
        "limites": {
            "raices": theta["raices"],
            "indice": theta["indice"],
            "clases": theta["clases"],
            "puntos_bola": theta["puntos_bola"],
            "aristas": celdas["aristas"],
            "triangulos": celdas["triangulos"],
            "tetraedros": celdas["tetraedros"],
            "celdas_por_arista": celdas["celdas_por_arista"][0],
            "orden_W_H4": simetria["orden"],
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
    "datos_theta",
    "ley_theta",
    "datos_celdas",
    "ley_celdas",
    "datos_simetria",
    "ley_simetria",
    "construir_icosianos_e8",
]
