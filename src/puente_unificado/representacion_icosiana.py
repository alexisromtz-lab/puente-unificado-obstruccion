"""Representacion icosiana de las 600-celdas (``v0.30.0``).

Bloque aditivo sobre el puente unificado.  ``v0.28.0`` cerro el rango de
las 600-celdas con ``s = 250`` (``H_UNI_136``) mediante rango modular y
describio el espacio de autotensiones solo por su dimension.  Este bloque
lo describe como modulo del grupo binario icosaedrico ``2I``, con su tabla
de caracteres exacta, y cierra ademas la lectura aritmetica de las ``240``
raices de ``E8``.

* ``H_UNI_142`` (**las 600-celdas son el grafo de Cayley de 2I**).  Los
  ``120`` vertices publicados en ``v0.28.0`` son exactamente los ``120``
  icosianos unitarios, es decir el grupo binario icosaedrico
  ``2I < SU(2)``, y el producto de cuaterniones restringido a ellos es
  cerrado.  Los ``12`` elementos con parte real ``phi/2`` forman una clase
  de conjugacion, tienen orden ``10`` y son cerrados por inverso; las
  ``720`` aristas de las 600-celdas son exactamente los pares ``{g, g s}``
  con ``s`` en esa clase (``Cay(2I, S)``), y en toda arista el producto
  ``w * conj(v)`` tiene parte real ``phi/2``.  El grupo actua libremente:
  hay ``6`` orbitas de aristas de tamano ``120`` (estabilizadores
  triviales), luego el caracter de vertices es ``chi_reg`` y el de aristas
  ``6 chi_reg``.
* ``H_UNI_143`` (**descomposicion del modulo de autotensiones**).  Con
  ``K = Lambda^2(R^4)`` el modulo de rotaciones infinitesimales, se
  verifica ``chi_4 = 2 chi_2a``, ``chi_L2 = 3 * 1 + chi_3a``,
  ``chi_K = chi_4 + chi_L2`` y ``chi_S = chi_E - chi_V chi_4 + chi_K
  = 2 chi_reg + chi_K``.  Por tanto
  ``S = 2 R[2I] + 2 V_2a + 3 * 1 + V_3a``, con ``dim S = 250`` (coincide
  con ``H_UNI_136``) y ``<chi_S, chi_S> = 534``; las multiplicidades son
  ``(5,6,7,8,10,4,6,8,12)``.  El caracter en la antipoda vale
  ``chi_S(-1) = 2``, luego el plegado antipodal parte ``250 = 126 + 124``.
  El caracter virtual de filas ``4 chi_reg - chi_K`` tiene grado ``470``,
  el rango de ``H_UNI_136``.
* ``H_UNI_144`` (**las raices de E8 son 2I junto con phi * 2I**).  En
  coordenadas dobladas ``d = 2 (p, r)`` del modelo ``(1, phi)``, los ``240``
  vectores ``U + phi * U`` (con ``U = 2I``) son disjuntos, tienen todos
  norma ``4`` y productos escalares en ``{0, +-2, +-4}``.  Los ``240``
  vectores estan en la red ``L`` que generan, con base de ``8`` elementos,
  Gram entera de determinante ``256`` y entradas pares: la forma dividida
  ``G/2`` es entera, par, unimodular y definida positiva de rango ``8``,
  luego ``L`` es isometrica a ``E8`` por el teorema de clasificacion de
  redes pares unimodulares, y las ``240`` raices exhibidas son todas las
  raices de ``E8``.  El indice de ``L`` en ``Z^8`` es ``16``.

Todo se calcula con ``int``, ``Fraction`` y ``Q(sqrt 5)``; sin ``float``,
red, reloj ni rutas absolutas dentro del bloque construido.
"""

import copy
from fractions import Fraction

from .exacto import (contiene_float, contiene_ruta_absoluta,
                     determinante_entero)
from .rigidez_grados_libertad_platonica import _F5, _texto5
from .sesenta_celdas_y_cables import _marco_600

_CACHE = []
_MEMO = {}

_CERO = _F5(0)
_UNO = _F5(1)
_MEDIO = _F5(Fraction(1, 2))
_PHI = _F5(Fraction(1, 2), Fraction(1, 2))
_PHI_MEDIO = _PHI * _MEDIO

_DIMENSION = 4
_ELEMENTOS = 120
_ARISTAS = 720
_GENERADORES = 12
_GRADO_600 = 12

#: Orden de publicacion de las nueve irreps de ``2I``.
_ORDEN = ("1", "2a", "3a", "4odd", "5", "2b", "3b", "4par", "6")
_TABLA = ("1", "2a", "2b", "3a", "3b", "4odd", "4par", "5", "6")
_DIMENSIONES = {
    "1": 1,
    "2a": 2,
    "2b": 2,
    "3a": 3,
    "3b": 3,
    "4odd": 4,
    "4par": 4,
    "5": 5,
    "6": 6,
}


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


def _q_mul(x, y):
    """Producto de Hamilton de dos cuaterniones con coeficientes exactos."""
    a, b, c, d = x
    e, f, g, h = y
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g + c * e + d * f - b * h,
        a * h + d * e + b * g - c * f,
    )


def _q_conj(x):
    return (x[0], -x[1], -x[2], -x[3])


def _q_re(x):
    return x[0]


def _texto(valor):
    return _texto5(valor)


# ---------------------------------------------------------------------------
# 2I como grupo de cuaterniones y clases de conjugacion
# ---------------------------------------------------------------------------

@_memo
def tabla_productos():
    """Tabla ``i, j -> indice(i * j)`` de los ``120`` icosianos unitarios."""
    vertices = tuple(_marco_600()[0])
    indice = {v: k for k, v in enumerate(vertices)}
    faltan = 0
    tabla = []
    for i in range(len(vertices)):
        fila = []
        for j in range(len(vertices)):
            k = indice.get(_q_mul(vertices[i], vertices[j]))
            if k is None:
                faltan += 1
                k = -1
            fila.append(k)
        tabla.append(tuple(fila))
    return vertices, indice, tuple(tabla), faltan


def _identidad(indice):
    return indice[(_UNO, _CERO, _CERO, _CERO)]


def _inversos(tabla, e):
    """Indice del inverso de cada elemento mediante la tabla del grupo."""
    n = len(tabla)
    inversos = [-1] * n
    for i in range(n):
        fila = tabla[i]
        for j in range(n):
            if fila[j] == e and tabla[j][i] == e:
                inversos[i] = j
                break
    return tuple(inversos)


def _ordenes(tabla, e):
    """Orden de cada elemento por multiplicacion repetida."""
    ordenes = []
    for i in range(len(tabla)):
        x = i
        k = 1
        while x != e:
            x = tabla[x][i]
            k += 1
        ordenes.append(k)
    return tuple(ordenes)


def _clases(tabla, inversos):
    """Clases de conjugacion ``{x g x^-1}`` en orden de aparicion."""
    n = len(tabla)
    vistos = set()
    clases = []
    for i in range(n):
        if i in vistos:
            continue
        clase = sorted({tabla[tabla[x][i]][inversos[x]] for x in range(n)})
        vistos.update(clase)
        clases.append(clase)
    return tuple(tuple(c) for c in clases)


@_memo
def datos_grupo():
    """Estructura de ``2I``: clases, ordenes, parte real y centro."""
    vertices, indice, tabla, faltan = tabla_productos()
    e = _identidad(indice)
    inversos = _inversos(tabla, e)
    ordenes = _ordenes(tabla, e)
    clases = _clases(tabla, inversos)
    centro = tuple(i for i in range(len(vertices))
                   if all(tabla[i][j] == tabla[j][i]
                          for j in range(len(vertices))))
    return {
        "vertices": vertices,
        "indice": indice,
        "tabla": tabla,
        "faltan": faltan,
        "identidad": e,
        "inversos": inversos,
        "ordenes": ordenes,
        "clases": clases,
        "centro": centro,
    }


def _reparto_clases(datos):
    """Clases ordenadas por ``(orden, parte real)`` con sus descriptores."""
    vertices = datos["vertices"]
    ordenes = datos["ordenes"]
    reparto = []
    for clase in datos["clases"]:
        g = clase[0]
        reparto.append({
            "representante": g,
            "orden": ordenes[g],
            "parte_real": _q_re(vertices[g]),
            "tamano": len(clase),
        })
    reparto.sort(key=lambda c: (c["orden"], _texto(c["parte_real"]),
                                c["tamano"], c["representante"]))
    return reparto


# ---------------------------------------------------------------------------
# Automorfismo exterior de 2I via SL(2, 5)
# ---------------------------------------------------------------------------

def _mod5(valor):
    """Reduccion exacta de ``Q(sqrt 5)`` a ``F_5`` con ``sqrt 5 -> 0``."""
    a = valor.a
    denominador = a.denominator
    if denominador % 5 == 0:
        raise ZeroDivisionError("denominador no invertible modulo 5")
    return (a.numerator % 5) * pow(denominador % 5, -1, 5) % 5


def _psi(g):
    """Imagen de ``g`` en ``SL(2, 5)``: natural con ``i -> 2``, ``sqrt5 -> 0``."""
    a, b, c, d = g
    return (
        ((_mod5(a) + 2 * _mod5(b)) % 5, (_mod5(c) + 2 * _mod5(d)) % 5),
        ((-_mod5(c) + 2 * _mod5(d)) % 5, (_mod5(a) - 2 * _mod5(b)) % 5),
    )


def _mat5_mul(A, B):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(2)) % 5
                       for j in range(2)) for i in range(2))


def _mat5_conj(D, M, Dinv):
    return _mat5_mul(_mat5_mul(D, M), Dinv)


@_memo
def automorfismo_exterior():
    """``outer(g)`` por conjugacion con ``diag(1, 2)`` en ``SL(2, 5)``."""
    vertices, indice, tabla, _ = tabla_productos()
    n = len(vertices)
    imagenes = {}
    for i, v in enumerate(vertices):
        imagenes[_psi(v)] = i
    homomorfo = True
    for i in range(n):
        pi = _psi(vertices[i])
        for j in range(n):
            if _mat5_mul(pi, _psi(vertices[j])) != _psi(vertices[tabla[i][j]]):
                homomorfo = False
                break
        if not homomorfo:
            break
    doble = ((1, 0), (0, 2))
    inversa = ((1, 0), (0, 3))
    exterior = [imagenes.get(_mat5_conj(doble, _psi(vertices[i]), inversa), -1)
                for i in range(n)]
    return {
        "imagenes": len(imagenes),
        "homomorfo": bool(homomorfo),
        "exterior": tuple(exterior),
        "biyectiva": len(set(exterior)) == n and -1 not in exterior,
        "matriz": "diag(1, 2)",
    }


# ---------------------------------------------------------------------------
# Caracteres de 2I
# ---------------------------------------------------------------------------

def _caracter(nombre, t, s):
    """Valor del caracter ``nombre`` con ``t = 2 Re g`` y ``s = t(outer g)``.

    Las potencias simetricas de una matriz de ``SU(2)`` de traza ``t`` y
    determinante ``1`` cumplen ``h_k = t h_{k-1} - h_{k-2}``.
    """
    if nombre == "1":
        return _UNO
    if nombre == "2a":
        return t
    if nombre == "2b":
        return s
    if nombre == "3a":
        return t * t - _UNO
    if nombre == "3b":
        return s * s - _UNO
    if nombre == "4odd":
        return t * t * t - 2 * t
    if nombre == "4par":
        return t * s
    if nombre == "5":
        tt = t * t
        return tt * tt - 3 * tt + _UNO
    if nombre == "6":
        return t * (s * s - _UNO)
    raise KeyError(nombre)


def _valores_clase(nombre, reparto, vertices, exterior):
    """Fila del caracter ``nombre`` sobre las clases del reparto."""
    fila = []
    for clase in reparto:
        g = clase["representante"]
        t = 2 * _q_re(vertices[g])
        s = 2 * _q_re(vertices[exterior[g]])
        fila.append(_caracter(nombre, t, s))
    return tuple(fila)


@_memo
def tabla_caracteres():
    """Tabla de caracteres exacta de las nueve irreps de ``2I``."""
    datos = datos_grupo()
    vertices = datos["vertices"]
    exterior = automorfismo_exterior()["exterior"]
    reparto = _reparto_clases(datos)
    valores = {nombre: _valores_clase(nombre, reparto, vertices, exterior)
               for nombre in _TABLA}
    ortogonal = True
    for a in _TABLA:
        for b in _TABLA:
            total = _CERO
            for k, clase in enumerate(reparto):
                total = total + _F5(clase["tamano"]) * valores[a][k] * valores[b][k]
            if total / _F5(_ELEMENTOS) != (_UNO if a == b else _CERO):
                ortogonal = False
    suma = sum(_DIMENSIONES[nombre] ** 2 for nombre in _TABLA)
    return {
        "orden": tuple(_ORDEN),
        "tabla": valores,
        "reparto": tuple(reparto),
        "ortogonal": bool(ortogonal),
        "suma_cuadrados": suma,
        "completa": bool(ortogonal and suma == _ELEMENTOS),
    }


# ---------------------------------------------------------------------------
# Grafo de Cayley de las 600-celdas
# ---------------------------------------------------------------------------

@_memo
def datos_grafo():
    """``S``, aristas, orbitas y caracteres de vertices y aristas."""
    datos = datos_grupo()
    vertices = datos["vertices"]
    tabla = datos["tabla"]
    n = len(vertices)
    generadores = [g for g in range(n)
                   if _q_re(vertices[g]) == _PHI_MEDIO]
    aristas_geometricas = {tuple(sorted(par)) for par in _marco_600()[1]}

    aristas = set()
    for i in range(n):
        for s in generadores:
            j = tabla[i][s]
            if j < 0:
                continue
            aristas.add((i, j) if i < j else (j, i))
    aristas = tuple(sorted(aristas))

    grados = [0] * n
    for i, j in aristas:
        grados[i] += 1
        grados[j] += 1

    def accion(g, arista):
        a, b = arista
        x, y = tabla[g][a], tabla[g][b]
        return (x, y) if x < y else (y, x)

    orbitas = []
    pendientes = set(aristas)
    for arista in aristas:
        if arista not in pendientes:
            continue
        orbita = set()
        for g in range(n):
            orbita.add(accion(g, arista))
        orbitas.append(tuple(sorted(orbita)))
        pendientes -= orbita

    fijos_vertices = tuple(sum(1 for i in range(n) if tabla[g][i] == i)
                          for g in range(n))
    fijos_aristas = tuple(
        sum(1 for a, b in aristas
            if (tabla[g][a] == a and tabla[g][b] == b)
            or (tabla[g][a] == b and tabla[g][b] == a))
        for g in range(n))

    productos = {_q_mul(vertices[b], _q_conj(vertices[a]))[0]
                 for a, b in aristas}
    return {
        "generadores": tuple(generadores),
        "aristas": aristas,
        "aristas_geometricas": tuple(sorted(aristas_geometricas)),
        "coincide_distancia": set(aristas) == aristas_geometricas,
        "grados": tuple(grados),
        "orbitas": tuple(orbitas),
        "fijos_vertices": fijos_vertices,
        "fijos_aristas": fijos_aristas,
        "productos_arista": productos,
        "orden_generadores": tuple({datos["ordenes"][g] for g in generadores}),
        "inversos_generadores": set(datos["inversos"][g]
                                    for g in generadores) == set(generadores),
    }


# ---------------------------------------------------------------------------
# Autotensiones: caracter y descomposicion
# ---------------------------------------------------------------------------

def datos_autotensiones():
    """``chi_S``, multiplicidades, plegado antipodal y caracter de filas."""
    datos = datos_grupo()
    vertices = datos["vertices"]
    ordenes = datos["ordenes"]
    tabla = datos["tabla"]
    e = datos["identidad"]
    exterior = automorfismo_exterior()["exterior"]
    caracteres = tabla_caracteres()
    reparto = caracteres["reparto"]
    grafo = datos_grafo()
    indice_e = next(k for k, clase in enumerate(reparto) if clase["orden"] == 1)
    indice_antipoda = next(k for k, clase in enumerate(reparto)
                           if clase["orden"] == 2
                           and clase["parte_real"] == -_UNO)

    chi4 = []
    chi_lambda = []
    chi_k = []
    chi_s = []
    chi_reg = []
    chi_v = []
    chi_e = []
    for k, clase in enumerate(reparto):
        g = clase["representante"]
        t = 2 * _q_re(vertices[g])
        cuadrado = 2 * t
        g2 = tabla[g][g]
        traza_g2 = 2 * _q_re(vertices[g2])
        lam = (cuadrado * cuadrado - 2 * traza_g2) / _F5(2)
        fijos_v = grafo["fijos_vertices"][g]
        fijos_e = grafo["fijos_aristas"][g]
        chi4.append(cuadrado)
        chi_lambda.append(lam)
        chi_k.append(cuadrado + lam)
        chi_s.append(_F5(fijos_e) - _F5(fijos_v) * cuadrado + cuadrado + lam)
        chi_reg.append(_F5(_ELEMENTOS) if ordenes[g] == 1 else _CERO)
        chi_v.append(_F5(fijos_v))
        chi_e.append(_F5(fijos_e))

    identidades = {
        "chi_4 = 2*chi_2a": all(
            chi4[k] == 2 * _caracter(
                "2a", 2 * _q_re(vertices[clase["representante"]]),
                2 * _q_re(vertices[exterior[clase["representante"]]]))
            for k, clase in enumerate(reparto)),
        "chi_L2 = 3*1 + chi_3a": all(
            chi_lambda[k] == 3 * _UNO + _caracter(
                "3a", 2 * _q_re(vertices[clase["representante"]]),
                2 * _q_re(vertices[exterior[clase["representante"]]]))
            for k, clase in enumerate(reparto)),
        "chi_S = 2*chi_reg + chi_K": all(
            chi_s[k] == 2 * chi_reg[k] + chi_k[k]
            for k in range(len(reparto))),
        "chi_V = chi_reg": tuple(chi_v) == tuple(chi_reg),
        "chi_E = 6*chi_reg": all(chi_e[k] == 6 * chi_reg[k]
                                 for k in range(len(reparto))),
        "chi_K = chi_4 + chi_L2": all(
            chi_k[k] == chi4[k] + chi_lambda[k]
            for k in range(len(reparto))),
    }
    filas = [chi_e[k] - chi_s[k] for k in range(len(reparto))]
    identidades["chi_filas = 4*chi_reg - chi_K"] = all(
        filas[k] == 4 * chi_reg[k] - chi_k[k]
        for k in range(len(reparto)))

    multiplicidades = {}
    for nombre in _ORDEN:
        total = _CERO
        for k, clase in enumerate(reparto):
            valor = _caracter(
                nombre,
                2 * _q_re(vertices[clase["representante"]]),
                2 * _q_re(vertices[exterior[clase["representante"]]]))
            total = total + _F5(clase["tamano"]) * chi_s[k] * valor
        media = total / _F5(_ELEMENTOS)
        if media.b != 0 or media.a.denominator != 1:
            raise ArithmeticError("multiplicidad no entera")
        multiplicidades[nombre] = media.a.numerator

    grado = sum(multiplicidades[nombre] * _DIMENSIONES[nombre]
                for nombre in _ORDEN)
    norma = sum(multiplicidades[nombre] ** 2 for nombre in _ORDEN)
    correcciones = {"1": 3, "2a": 2, "3a": 1}
    previstas = {nombre: 2 * _DIMENSIONES[nombre]
                 + correcciones.get(nombre, 0) for nombre in _ORDEN}
    identidades["multiplicidades_previstas"] = multiplicidades == previstas
    identidades["suma_m*dim = 250"] = grado == 250
    identidades["suma_m^2 = 534"] = norma == 534

    traza_antipoda = chi_s[indice_antipoda]
    if traza_antipoda.b != 0 or traza_antipoda.a.denominator != 1:
        raise ArithmeticError("traza antipodal no entera")
    traza = traza_antipoda.a.numerator
    if (grado + traza) % 2 or (grado - traza) % 2:
        raise ArithmeticError("plegado antipodal no entero")
    identidades["chi_S(-1) = 2"] = traza == 2
    identidades["chi_S(1) = 250"] = chi_s[indice_e] == _F5(250)
    identidades["chi_filas(1) = 470"] = filas[indice_e] == _F5(470)

    pares = {"1", "3a", "3b", "4par", "5"}
    par = sum(multiplicidades[n] * _DIMENSIONES[n] for n in _ORDEN
              if n in pares)
    impar = sum(multiplicidades[n] * _DIMENSIONES[n] for n in _ORDEN
                if n not in pares)
    identidades["plegado_126_124"] = (par, impar) == (126, 124)
    return {
        "caracter_S": tuple(chi_s),
        "caracter_K": tuple(chi_k),
        "caracter_filas": tuple(filas),
        "multiplicidades": multiplicidades,
        "grado": grado,
        "norma": norma,
        "antipoda": {
            "traza": traza_antipoda,
            "par": (grado + traza) // 2,
            "impar": (grado - traza) // 2,
        },
        "reparto_ordenes": tuple(clase["orden"] for clase in reparto),
        "identidades": identidades,
    }


# ---------------------------------------------------------------------------
# Raices de E8: U + phi * U
# ---------------------------------------------------------------------------

def _partes(valor):
    """Descompone ``valor = p + r phi`` con ``p, r`` en ``Q`` (exacto)."""
    a, b = valor.a, valor.b
    r = 2 * b
    p = a - b
    if p + r * _PHI != valor:
        raise ArithmeticError("descomposicion (1, phi) invalida")
    return p, r


def _coordenadas(v):
    """Coordenadas enteras dobladas ``d = 2(p, r)`` de un cuaternion."""
    salida = []
    for valor in v:
        p, r = _partes(valor)
        for parte in (2 * p, 2 * r):
            if parte.denominator != 1:
                raise ArithmeticError("coordenada no entera")
            salida.append(parte.numerator)
    return tuple(salida)


def _producto_escalar(x, y):
    return sum(a * b for a, b in zip(x, y))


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


def _inversa_racional(A):
    """Inversa exacta de una matriz cuadrada con ``Fraction``."""
    n = len(A)
    M = [[Fraction(valor) for valor in fila]
         + [Fraction(int(i == j)) for j in range(n)]
         for i, fila in enumerate(A)]
    for c in range(n):
        piv = None
        for i in range(c, n):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            raise ArithmeticError("matriz singular")
        M[c], M[piv] = M[piv], M[c]
        factor = M[c][c]
        M[c] = [valor / factor for valor in M[c]]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[c])]
    return [fila[n:] for fila in M]


@_memo
def datos_raices_e8():
    """Las ``240`` raices ``U + phi U``, su red y su forma de Gram."""
    datos = datos_grupo()
    vertices = datos["vertices"]
    unidades = [_coordenadas(v) for v in vertices]
    dobladas = [_coordenadas(tuple(valor * _PHI for valor in v))
                for v in vertices]
    conjunto = sorted(set(unidades) | set(dobladas))
    disjuntas = len({tuple(v) for v in unidades}
                    & {tuple(v) for v in dobladas}) == 0

    conteo = {}
    for i in range(len(conjunto)):
        for j in range(i, len(conjunto)):
            valor = _producto_escalar(conjunto[i], conjunto[j])
            conteo[valor] = conteo.get(valor, 0) + 1
    productos = {int(k): v for k, v in sorted(conteo.items())}
    normas = sorted({_producto_escalar(v, v) for v in conjunto})

    pivotes = _rango_mod2([list(v) for v in conjunto], 8)
    seleccion = []
    for vector in conjunto:
        if len(_rango_mod2([list(v) for v in seleccion] + [list(vector)], 8))\
                > len(seleccion):
            seleccion.append(list(vector))
        if len(seleccion) == len(pivotes):
            break
    base = [tuple(v) for v in seleccion]
    for c in range(8):
        if c not in pivotes:
            base.append(tuple(2 if k == c else 0 for k in range(8)))
    gram = [[_producto_escalar(a, b) for b in base] for a in base]
    det_gram = determinante_entero(gram)
    inversa = _inversa_racional(gram)
    todos_en_red = True
    for vector in conjunto:
        lado = [_producto_escalar(b, vector) for b in base]
        for fila in inversa:
            valor = sum(f * x for f, x in zip(fila, lado))
            if valor.denominator != 1:
                todos_en_red = False
                break
        if not todos_en_red:
            break

    return {
        "elementos": len(conjunto),
        "unidades": len(set(unidades)),
        "phi_unidades": len(set(dobladas)),
        "disjuntas": bool(disjuntas),
        "normas": normas,
        "productos": productos,
        "rango": len(pivotes) + (8 - len(pivotes)),
        "rango_mod2": len(pivotes),
        "indice": 2 ** (8 - len(pivotes)),
        "base": [list(v) for v in base],
        "gram": [list(fila) for fila in gram],
        "det_gram": det_gram,
        "det_forma": Fraction(det_gram, 2 ** 8),
        "par": all(valor % 2 == 0 for fila in gram for valor in fila),
        "diagonal": all(gram[i][i] == 4 for i in range(8)),
        "definida_positiva": _det_menores(gram),
        "todos_en_red": bool(todos_en_red),
        "minimales": len(conjunto),
    }


def _det_menores(gram):
    """True si todos los menores principales de ``gram`` son positivos."""
    n = len(gram)
    for k in range(1, n + 1):
        menor = [fila[:k] for fila in gram[:k]]
        if determinante_entero(menor) <= 0:
            return False
    return True


# ---------------------------------------------------------------------------
# Leyes
# ---------------------------------------------------------------------------

def ley_identificacion():
    """``H_UNI_142``: 600-celdas = ``Cay(2I, S)``."""
    datos = datos_grupo()
    reparto = _reparto_clases(datos)
    grafo = datos_grafo()
    generadores = grafo["generadores"]
    tamanos = [clase["tamano"] for clase in reparto]
    ordenes = [clase["orden"] for clase in reparto]
    e = datos["identidad"]
    ok = (
        datos["faltan"] == 0
        and len(datos["vertices"]) == _ELEMENTOS
        and len(reparto) == 9
        and tamanos == [1, 1, 20, 30, 12, 12, 20, 12, 12]
        and ordenes == [1, 2, 3, 4, 5, 5, 6, 10, 10]
        and len(generadores) == _GENERADORES
        and grafo["orden_generadores"] == (10,)
        and grafo["inversos_generadores"] is True
        and len(grafo["aristas"]) == _ARISTAS
        and set(grafo["grados"]) == {_GRADO_600}
        and grafo["coincide_distancia"] is True
        and len(grafo["orbitas"]) == 6
        and all(len(orbita) == _ELEMENTOS for orbita in grafo["orbitas"])
        and grafo["productos_arista"] == {_PHI_MEDIO}
        and grafo["fijos_vertices"][e] == _ELEMENTOS
        and grafo["fijos_aristas"][e] == _ARISTAS
        and all(grafo["fijos_vertices"][g] == 0
                for g in range(_ELEMENTOS) if g != e)
        and all(grafo["fijos_aristas"][g] == 0
                for g in range(_ELEMENTOS) if g != e)
        and len(datos["centro"]) == 2
    )
    return {
        "nombre": "H_UNI_142",
        "detalle": {
            "elementos": len(datos["vertices"]),
            "clases": len(reparto),
            "tamanos": tamanos,
            "ordenes": ordenes,
            "partes_reales": [_texto(clase["parte_real"])
                              for clase in reparto],
            "centro": len(datos["centro"]),
            "generadores": len(generadores),
            "orden_generadores": sorted(grafo["orden_generadores"]),
            "aristas": len(grafo["aristas"]),
            "grado": sorted(set(grafo["grados"])),
            "orbitas": len(grafo["orbitas"]),
            "tamano_orbitas": [len(orbita) for orbita in grafo["orbitas"]],
        },
        "identificacion": "600-celdas = Cay(2I, S)",
        "se_cumple": bool(ok),
        "enunciado": (
            "Los 120 vertices de las 600-celdas son los 120 icosianos "
            "unitarios (el grupo binario icosaedrico 2I) y el producto de "
            "cuaterniones es cerrado sobre ellos.  Los 12 elementos con "
            "parte real phi/2 forman una clase de orden 10 cerrada por "
            "inverso, y las 720 aristas son exactamente los pares "
            "{g, g s}, s en esa clase.  El grupo actua libremente: 6 "
            "orbitas de aristas de tamano 120, con caracter de vertices "
            "chi_reg y de aristas 6 chi_reg."),
    }


def ley_descomposicion():
    """``H_UNI_143``: descomposicion de ``chi_S`` en irreps de ``2I``."""
    datos = datos_autotensiones()
    caracteres = tabla_caracteres()
    reparto = caracteres["reparto"]
    ok = (
        caracteres["completa"] is True
        and caracteres["suma_cuadrados"] == _ELEMENTOS
        and all(datos["identidades"].values())
        and datos["grado"] == 250
        and datos["norma"] == 534
        and datos["multiplicidades"] == {
            "1": 5, "2a": 6, "3a": 7, "4odd": 8, "5": 10,
            "2b": 4, "3b": 6, "4par": 8, "6": 12}
        and datos["antipoda"]["traza"] == 2
        and datos["antipoda"]["par"] == 126
        and datos["antipoda"]["impar"] == 124
    )
    return {
        "nombre": "H_UNI_143",
        "detalle": {
            "grado": datos["grado"],
            "norma": datos["norma"],
            "multiplicidades": dict(datos["multiplicidades"]),
            "escalera": [
                "chi_4 = 2*chi_2a",
                "chi_L2 = 3*1 + chi_3a",
                "chi_S = chi_E - chi_V*chi_4 + chi_K = 2*chi_reg + chi_K",
                "chi_filas = 4*chi_reg - chi_K",
            ],
            "antipoda": {
                "traza": _texto(datos["antipoda"]["traza"]),
                "par": datos["antipoda"]["par"],
                "impar": datos["antipoda"]["impar"],
            },
            "clases": len(reparto),
            "irreps": len(_TABLA),
            "suma_cuadrados_irreps": caracteres["suma_cuadrados"],
            "identidades": dict(datos["identidades"]),
        },
        "descomposicion": "S = 2*R[2I] + 2*V_2a + 3*1 + V_3a",
        "se_cumple": bool(ok),
        "enunciado": (
            "Con chi_K = chi_4 + chi_L2 (rotaciones infinitesimales) se "
            "verifica chi_4 = 2 chi_2a, chi_L2 = 3*1 + chi_3a y "
            "chi_S = chi_E - chi_V chi_4 + chi_K = 2 chi_reg + chi_K.  "
            "Luego S = 2 R[2I] + 2 V_2a + 3*1 + V_3a, dim S = 250 y "
            "<chi_S,chi_S> = 534, con multiplicidades "
            "(5,6,7,8,10,4,6,8,12).  La antipoda actua con traza 2 y "
            "parte el espacio como 250 = 126 + 124; el caracter virtual "
            "de filas 4 chi_reg - chi_K tiene grado 470."),
    }


def ley_raices_e8():
    """``H_UNI_144``: ``U + phi U`` son las 240 raices de ``E8``."""
    datos = datos_raices_e8()
    esperado = {-4: 120, -2: 6720, 0: 15120, 2: 6720, 4: 240}
    ok = (
        datos["elementos"] == 240
        and datos["unidades"] == 120
        and datos["phi_unidades"] == 120
        and datos["disjuntas"] is True
        and datos["normas"] == [4]
        and datos["productos"] == esperado
        and datos["rango"] == 8
        and datos["rango_mod2"] == 4
        and datos["indice"] == 16
        and datos["det_gram"] == 256
        and datos["det_forma"] == 1
        and datos["par"] is True
        and datos["diagonal"] is True
        and datos["definida_positiva"] is True
        and datos["todos_en_red"] is True
        and datos["minimales"] == 240
    )
    return {
        "nombre": "H_UNI_144",
        "detalle": {
            "elementos": datos["elementos"],
            "norma": datos["normas"][0] if datos["normas"] else None,
            "productos": {str(valor): cuenta
                          for valor, cuenta in datos["productos"].items()},
            "rango": datos["rango"],
            "rango_mod2": datos["rango_mod2"],
            "indice": datos["indice"],
            "det_gram": datos["det_gram"],
            "det_forma": _texto(_F5(datos["det_forma"])),
            "minimales": datos["minimales"],
            "disjuntas": datos["disjuntas"],
            "todos_en_red": datos["todos_en_red"],
        },
        "identificacion": "L = E8",
        "se_cumple": bool(ok),
        "enunciado": (
            "En coordenadas dobladas d = 2(p, r) del modelo (1, phi), los "
            "240 vectores U + phi*U (U = 2I) son disjuntos, de norma 4 y "
            "con productos escalares en {0, +-2, +-4}.  Generan una red de "
            "rango 8 con Gram entera de determinante 256, entradas pares y "
            "diagonal 4; la forma dividida G/2 es entera, par, unimodular y "
            "definida positiva, luego la red es E8 por el teorema de "
            "clasificacion de redes pares unimodulares y los 240 vectores "
            "son todas sus raices.  El indice en Z^8 es 16."),
    }


# ---------------------------------------------------------------------------
# Construccion
# ---------------------------------------------------------------------------

def construir_representacion_icosiana():
    """Construye el bloque ``v0.30.0`` del recibo."""
    if _CACHE:
        return copy.deepcopy(_CACHE[0])
    datos = datos_grupo()
    grafo = datos_grafo()
    caracteres = tabla_caracteres()
    exterior = automorfismo_exterior()
    tensiones = datos_autotensiones()
    raices = datos_raices_e8()
    reparto = caracteres["reparto"]
    leyes = {
        "H_UNI_142": ley_identificacion(),
        "H_UNI_143": ley_descomposicion(),
        "H_UNI_144": ley_raices_e8(),
    }
    bloque = {
        "grupo_binario_icosaedrico": {
            "elementos": len(datos["vertices"]),
            "cerrado": datos["faltan"] == 0,
            "clases": [
                {
                    "orden": clase["orden"],
                    "parte_real": _texto(clase["parte_real"]),
                    "tamano": clase["tamano"],
                }
                for clase in reparto
            ],
            "tamanos": [clase["tamano"] for clase in reparto],
            "ordenes": [clase["orden"] for clase in reparto],
            "partes_reales": [_texto(clase["parte_real"])
                              for clase in reparto],
            "centro": len(datos["centro"]),
            "cociente": len(datos["vertices"]) // len(datos["centro"]),
            "automorfismo_exterior": {
                "imagenes_sl2_5": exterior["imagenes"],
                "homomorfo": exterior["homomorfo"],
                "biyectiva": exterior["biyectiva"],
                "matriz": exterior["matriz"],
            },
        },
        "grafo_cayley": {
            "generadores": len(grafo["generadores"]),
            "orden_generadores": sorted(grafo["orden_generadores"]),
            "cerrado_inversos": grafo["inversos_generadores"],
            "aristas": len(grafo["aristas"]),
            "grado": sorted(set(grafo["grados"])),
            "coincide_aristas_distancia": grafo["coincide_distancia"],
            "producto_arista": _texto(_PHI_MEDIO),
            "orbitas_vertices": 1,
            "orbitas_aristas": len(grafo["orbitas"]),
            "tamanos_orbitas": [len(orbita) for orbita in grafo["orbitas"]],
            "estabilizadores_triviales": all(
                len(orbita) == _ELEMENTOS for orbita in grafo["orbitas"]),
            "caracter_vertices": "chi_reg",
            "caracter_aristas": "6*chi_reg",
        },
        "personajes": {
            "irreps": list(_TABLA),
            "orden": list(caracteres["orden"]),
            "dimensiones": {nombre: _DIMENSIONES[nombre]
                            for nombre in _TABLA},
            "tabla": {nombre: [_texto(valor)
                               for valor in caracteres["tabla"][nombre]]
                      for nombre in _TABLA},
            "ortogonal": caracteres["ortogonal"],
            "completa": caracteres["completa"],
            "suma_cuadrados": caracteres["suma_cuadrados"],
            "clases": [clase["orden"] for clase in reparto],
            "partes_reales": [_texto(clase["parte_real"])
                              for clase in reparto],
        },
        "autotensiones": {
            "caracter_S": [_texto(valor) for valor in tensiones["caracter_S"]],
            "caracter_K": [_texto(valor) for valor in tensiones["caracter_K"]],
            "caracter_filas": [_texto(valor)
                               for valor in tensiones["caracter_filas"]],
            "grado": tensiones["grado"],
            "norma": tensiones["norma"],
            "multiplicidades": dict(tensiones["multiplicidades"]),
            "descomposicion": leyes["H_UNI_143"]["descomposicion"],
            "antipoda": {
                "traza": _texto(tensiones["antipoda"]["traza"]),
                "par": tensiones["antipoda"]["par"],
                "impar": tensiones["antipoda"]["impar"],
            },
            "identidades": dict(tensiones["identidades"]),
            "concordancia_v028": {
                "s_600": tensiones["grado"],
                "rango_600": int(tensiones["caracter_filas"][
                    next(k for k, c in enumerate(reparto)
                         if c["orden"] == 1)].a),
                "referencia": "H_UNI_136",
            },
        },
        "raices_e8": {
            "elementos": raices["elementos"],
            "unidades": raices["unidades"],
            "phi_unidades": raices["phi_unidades"],
            "disjuntas": raices["disjuntas"],
            "normas": list(raices["normas"]),
            # Claves de texto: el bloque se sella como JSON, donde toda clave
            # es una cadena; asi el diccionario en memoria coincide con el
            # recibo y con su recomputo canonico.
            "productos": {str(valor): cuenta
                          for valor, cuenta in raices["productos"].items()},
            "rango": raices["rango"],
            "rango_mod2": raices["rango_mod2"],
            "indice": raices["indice"],
            "base": raices["base"],
            "gram": raices["gram"],
            "det_gram": raices["det_gram"],
            "det_forma": _texto(_F5(raices["det_forma"])),
            "par": raices["par"],
            "todos_en_red": raices["todos_en_red"],
            "minimales": raices["minimales"],
            "identificacion": "E8",
        },
        "leyes": leyes,
        "todas": bool(all(ley["se_cumple"] for ley in leyes.values())),
        "limites": {
            "clases": len(reparto),
            "generadores": len(grafo["generadores"]),
            "aristas": len(grafo["aristas"]),
            "orbitas_aristas": len(grafo["orbitas"]),
            "irreps": len(_TABLA),
            "dim_autotensiones": tensiones["grado"],
            "norma_autotensiones": tensiones["norma"],
            "raices": raices["elementos"],
            "rango_e8": raices["rango"],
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
    "tabla_productos",
    "datos_grupo",
    "automorfismo_exterior",
    "tabla_caracteres",
    "datos_grafo",
    "datos_autotensiones",
    "datos_raices_e8",
    "ley_identificacion",
    "ley_descomposicion",
    "ley_raices_e8",
    "construir_representacion_icosiana",
]
