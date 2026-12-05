"""Formula de Hochster, complejo diferencial de Morse y longitud de copa.

Esta capa cierra el paso de la homologia combinatoria a la **resolucion
libre minimal** y a la **categoria de Lusternik-Schnirelmann**.  Trabaja
sobre un complejo simplicial finito ``K`` con ``n`` vertices y anade cuatro
leyes exactas:

1. **Formula de Hochster y Betti bigraduados** (``H_UNI_37``).  Si
   ``S = k[x_1, ..., x_n]`` e ``I_K`` es el ideal de Stanley-Reisner, los
   numeros de Betti bigraduados de ``S / I_K`` son

       beta_{i,j}(S / I_K)
           = suma_{W subconjunto [n], |W| = j} dim_k H~_{j-i-1}(K_W; k),

   donde ``K_W`` es el subcomplejo inducido por ``W``.  Se incluye el
   subconjunto vacio (``W = 0``), que aporta ``beta_{0,0} = 1``: el termino
   ``F_0 = S`` de la resolucion.  La **profundidad proyectiva** es

       pdim(S / I_K) = max { i : beta_{i,j} != 0 },

   y se contrasta la identidad de Hilbert

       suma_{i,j} (-1)^i beta_{i,j} t^j = (1 - t)^{n - d - 1} h(t),

   con ``d = dim K`` y ``h`` el h-vector de Stanley-Reisner.  Se evalua
   sobre ``Q``, ``F_2`` y ``F_3``; ``RP^2`` distingue ``F_2`` (aparecen
   ``beta_{3,6} = beta_{4,6} = 1`` y ``pdim = 4`` frente a ``pdim = 3``).

2. **Complejo diferencial de Morse** (``H_UNI_38``).  Con el campo de Morse
   canonico de ``v0.9.0`` (pares ``(T, S)`` con ``T`` faceta de ``S``), un
   **V-camino** alterna bajadas ``S -> T`` y subidas ``T -> V(T)``.  El
   diferencial de Morse entre celdas criticas es

       d_M(A) = suma_{caminos A -> B} (-1)^{bajadas}
                * producto de las incidencias de todos los pasos,

   donde el signo de una incidencia es el de la faceta eliminada en el
   orden de vertices.  Se comprueba exactamente que ``d_M^2 = 0`` y que la
   homologia del complejo de Morse (calculada por la forma de Smith entera)
   coincide con ``H_*(K; Z)``.  En ``RP^2`` aparece ``d_2 = [[2]]`` y
   ``d_1 = [[0]]``: la torsion ``Z/2`` es un diferencial que se anula
   modulo ``2``.

3. **Producto copa y longitud de Lusternik-Schnirelmann** (``H_UNI_39``).
   Se construye el complejo de cocadenas simplicial con el producto copa de
   Alexander-Whitney

       (a cup b)(sigma) = a(sigma[0..p]) * b(sigma[p..p+q]),

   se calcula una base exacta de ``H^p(K; k)`` y se define

       cup_p(K) = max { L : existen clases positivas con producto != 0 }.

   La cota de Lusternik-Schnirelmann

       cat(K) >= max_p cup_p(K)

   se enuncia y se contrasta la finitud ``0 <= cup_p <= dim K``; no se
   calcula ``cat(K)``.  ``RP^2`` da ``cup_Q = cup_{F_3} = 0`` y
   ``cup_{F_2} = 2`` porque ``a cup a != 0`` solo en caracteristica ``2``;
   el toro minimal da ``cup = 2`` en los tres cuerpos.

4. **Cierre aditivo y verificacion autonoma** (``H_UNI_40``).  El bloque
   nuevo solo anade claves al recibo: no reescribe ningun bloque anterior,
   no contiene ``float`` ni rutas absolutas y sus tres secciones cubren el
   mismo conjunto de testigos.  La comprobacion es estructural y exacta.

Testigos propios de esta capa: ``C_3`` (``ciclo_3_frustrado``), la esfera
``dDelta^3`` (``esfera_2``), el join ``C_3 * C_3``, ``RP^2`` y el **toro
minimal** de 7 vertices y 14 triangulos.  Todo es ``int`` y
``fractions.Fraction``; cero ``float``, cero red, cero reloj.
"""

import itertools
from fractions import Fraction

from . import morse_reisner as mr
from . import torsion as ts
from .exacto import contiene_float, contiene_ruta_absoluta
from .exacto import rango_mod_p, rref_fracciones, rref_mod_p

# Orden fijo de cuerpos: etiqueta -> caracteristica (0 = Q).
_CAMPOS = (("Q", 0), ("F_2", 2), ("F_3", 3))

# Caras maximales de dDelta^3 (los cuatro triangulos del borde del 3-simplex).
_ESFERA_FACETAS = frozenset(15 & ~(1 << v) for v in range(4))


def _bits(mascara):
    return bin(mascara).count("1")


def _signo(grado):
    return 1 if grado % 2 == 0 else -1


def _cerrar(facetas):
    """Cierre por caras de una familia de caras maximales."""
    caras = set()
    for F in facetas:
        F = int(F)
        S = F
        while True:
            caras.add(S)
            if S == 0:
                break
            S = (S - 1) & F
    return frozenset(caras)


def _facetas(n, caras):
    """Caras maximales de un complejo ya cerrado."""
    return frozenset(
        S for S in caras
        if S and not any(
            (S | (1 << v)) in caras
            for v in range(n) if not (S >> v) & 1))


def _toro_facetas():
    """Toro minimal: 7 vertices y 14 triangulos (dos familias mod 7)."""
    facetas = set()
    for i in range(7):
        facetas.add((1 << i) | (1 << ((i + 1) % 7)) | (1 << ((i + 3) % 7)))
        facetas.add((1 << i) | (1 << ((i + 2) % 7)) | (1 << ((i + 3) % 7)))
    return frozenset(facetas)


def testigos():
    """Los cinco testigos de esta capa: ``nombre -> (n, caras, facetas)``."""
    base = ts._complejos_torsion()
    salida = {}
    for nombre in ("ciclo_3_frustrado", "c3_join_c3", "rp2"):
        n, caras = base[nombre]
        caras = frozenset(caras)
        salida[nombre] = (int(n), caras, _facetas(n, caras))
    salida["esfera_2"] = (
        4, _cerrar(_ESFERA_FACETAS), _ESFERA_FACETAS)
    facetas_toro = _toro_facetas()
    salida["toro_7"] = (7, _cerrar(facetas_toro), facetas_toro)
    return {nombre: salida[nombre] for nombre in sorted(salida)}


_CACHE = {}


def _cache(clave, funcion):
    valor = _CACHE.get(clave)
    if valor is None:
        valor = funcion()
        _CACHE[clave] = valor
    return valor


# ---------------------------------------------------------------------------
# H_UNI_37: formula de Hochster, Betti bigraduados y pdim
# ---------------------------------------------------------------------------

def _tabla_hochster(n, caras, p):
    """``beta_{i,j}`` sobre ``F_p`` (``p = 0`` para ``Q``) como diccionario."""
    tabla = {}
    for W in range(1 << n):
        j = _bits(W)
        sub = frozenset(S for S in caras if S & ~W == 0)
        reducida = mr._betti_reducida(n, sub, p)
        for grado in range(-1, n):
            beta = reducida[grado + 1]
            if beta:
                i = j - grado - 1
                if i >= 0:
                    tabla[(i, j)] = tabla.get((i, j), 0) + beta
    return tabla


def _producto_polinomios(a, b):
    salida = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            salida[i + j] += x * y
    return salida


def _identidad_hilbert(n, caras, tabla):
    """Comprueba ``suma (-1)^i beta_{i,j} t^j = (1-t)^{n-d-1} h(t)``."""
    dimension = ts._dimension(n, caras)
    h = list(ts.h_vector_stanley_reisner(n, caras)["h"])
    lado_betti = [0] * (n + 2)
    for (i, j), beta in tabla.items():
        lado_betti[j] += _signo(i) * beta
    lado_hilbert = [1]
    for _ in range(max(0, n - dimension - 1)):
        lado_hilbert = _producto_polinomios(lado_hilbert, [1, -1])
    lado_hilbert = _producto_polinomios(lado_hilbert, h)
    largo = max(len(lado_betti), len(lado_hilbert))
    lado_betti += [0] * (largo - len(lado_betti))
    lado_hilbert += [0] * (largo - len(lado_hilbert))
    while len(lado_betti) > 1 and lado_betti[-1] == 0 \
            and lado_hilbert[-1] == 0:
        lado_betti.pop()
        lado_hilbert.pop()
    return {
        "ok": lado_betti == lado_hilbert,
        "betti": list(lado_betti),
        "hilbert": list(lado_hilbert),
        "h": h,
    }


def _betti_hochster(n, caras):
    dimension = ts._dimension(n, caras)
    campos = {}
    tablas = {}
    for etiqueta, p in _CAMPOS:
        tabla = _tabla_hochster(n, caras, p)
        tablas[etiqueta] = tabla
        identidad = _identidad_hilbert(n, caras, tabla)
        filas = [
            {"i": i, "j": j, "betti": tabla[(i, j)]}
            for (i, j) in sorted(tabla)
        ]
        pdim = max((fila["i"] for fila in filas), default=0)
        campos[etiqueta] = {
            "campo": etiqueta,
            "tabla": filas,
            "filas": len(filas),
            "pdim": pdim,
            "identidad_ok": identidad["ok"],
            "identidad": {
                "betti": identidad["betti"],
                "hilbert": identidad["hilbert"],
            },
        }
    pdim_max = max(campo["pdim"] for campo in campos.values())
    distintos = len({
        tuple((fila["i"], fila["j"], fila["betti"])
              for fila in campo["tabla"])
        for campo in campos.values()}) > 1
    consistente = all(
        campo["identidad_ok"]
        and campo["pdim"] == max(
            (fila["i"] for fila in campo["tabla"]), default=0)
        and all(fila["betti"] > 0 for fila in campo["tabla"])
        for campo in campos.values())
    return {
        "vertices": n,
        "caras": len(caras),
        "dimension": dimension,
        "campos": campos,
        "pdim_max": pdim_max,
        "dependiente_del_cuerpo": distintos,
        "se_cumple": consistente,
    }


def betti_hochster_stanley_reisner(caras_max, n):
    """Betti bigraduados de ``S / I_K`` y profundidad proyectiva."""
    caras = _cerrar(caras_max)
    return _cache(
        ("hochster", n, caras),
        lambda: _betti_hochster(n, caras))


# ---------------------------------------------------------------------------
# H_UNI_38: complejo diferencial de Morse
# ---------------------------------------------------------------------------

def _signo_incidencia(upper, lower):
    """Signo de ``lower`` como faceta de ``upper`` en el orden de vertices."""
    vertices = [v for v in range(upper.bit_length()) if (upper >> v) & 1]
    eliminado = upper & ~lower
    return -1 if vertices.index(eliminado.bit_length() - 1) % 2 else 1


def _contribuciones_morse(n, celda, emparejado, criticas, tope):
    salida = {}

    def dfs(cell, coef, visitadas):
        vertices = [v for v in range(n) if (cell >> v) & 1]
        for posicion, vertice in enumerate(vertices):
            baja = cell & ~(1 << vertice)
            if baja in visitadas:
                continue
            signo_bajada = -1 if posicion % 2 else 1
            if baja in criticas:
                salida[baja] = salida.get(baja, 0) - coef * signo_bajada
            else:
                sube = emparejado.get(baja)
                if sube is not None and _bits(sube) == tope + 1:
                    dfs(
                        sube,
                        coef * (-signo_bajada) * _signo_incidencia(sube, baja),
                        visitadas | {baja, sube})

    dfs(celda, 1, {celda})
    return salida


def _morse_diferencial(n, caras):
    pares, criticas = mr._emparejamiento(n, caras)
    emparejado = {}
    for inferior, superior in pares:
        emparejado[inferior] = superior
        emparejado[superior] = inferior
    conjunto_critico = set(criticas)
    maxd = max((_bits(S) - 1 for S in criticas), default=-1)

    matrices = {}
    for k in range(1, maxd + 1):
        filas = [S for S in criticas if _bits(S) == k]
        columnas = [S for S in criticas if _bits(S) == k + 1]
        indice = {S: i for i, S in enumerate(filas)}
        matriz = [[0] * len(columnas) for _ in filas]
        for j, celda in enumerate(columnas):
            contribuciones = _contribuciones_morse(
                n, celda, emparejado, conjunto_critico, k)
            for celda_baja, valor in contribuciones.items():
                if celda_baja in indice:
                    matriz[indice[celda_baja]][j] += valor
        matrices[k] = (len(filas), len(columnas), matriz)

    d_cuadrado = True
    for k in range(1, maxd):
        filas_k, _, izquierda = matrices.get(k, (0, 0, []))
        _, _, derecha = matrices.get(k + 1, (0, 0, []))
        if not izquierda or not derecha or not derecha[0]:
            continue
        for r in range(filas_k):
            for c in range(len(derecha[0])):
                if sum(izquierda[r][t] * derecha[t][c]
                       for t in range(len(derecha))) != 0:
                    d_cuadrado = False

    dims = [0] * n
    for S in criticas:
        dims[_bits(S) - 1] += 1

    rangos = {}
    factores = {}
    for k in range(1, maxd + 1):
        _, _, matriz = matrices.get(k, (0, 0, []))
        if matriz and matriz[0]:
            datos = ts._smith_entero(matriz)
            rangos[k] = datos["rango"]
            factores[k] = list(datos["factores"])
        else:
            rangos[k] = 0
            factores[k] = []

    betti = [0] * (n + 1)
    torsion = [[] for _ in range(n + 1)]
    for k in range(maxd + 1):
        rango_k = rangos.get(k, 0)
        rango_k1 = rangos.get(k + 1, 0)
        beta = dims[k] - rango_k - rango_k1
        torsion[k + 1] = factores.get(k + 1, [])
        if k == 0:
            betti[1] = beta - 1
        else:
            betti[k + 1] = beta
    if maxd < 0:
        betti[0] = 1

    referencia = ts.homologia_entera_smith(n, caras)
    euler = sum(_signo(k) * dims[k] for k in range(n))
    euler_betti = 1 + sum(_signo(k) * betti[k + 1] for k in range(n))
    homologia_ok = (
        betti == referencia["betti_reducida"]
        and torsion == referencia["torsion"])
    return {
        "vertices": n,
        "caras": len(caras),
        "dimension": ts._dimension(n, caras),
        "pares": len(pares),
        "criticas": [S for S in criticas],
        "vector_critico": list(dims),
        "matrices": [
            {
                "grado": k,
                "filas": matrices[k][0],
                "columnas": matrices[k][1],
                "matriz": matrices[k][2],
            }
            for k in sorted(matrices)
        ],
        "d_cuadrado": d_cuadrado,
        "betti_K": list(referencia["betti_reducida"]),
        "torsion_K": [list(t) for t in referencia["torsion"]],
        "betti_Morse": list(betti),
        "torsion_Morse": [list(t) for t in torsion],
        "homologia_ok": homologia_ok,
        "euler": euler,
        "euler_betti": euler_betti,
        "euler_ok": euler == euler_betti,
        "se_cumple": d_cuadrado and homologia_ok and euler == euler_betti,
    }


def complejo_diferencial_morse(caras_max, n):
    """Diferencial de Morse por V-caminos y su homologia entera."""
    caras = _cerrar(caras_max)
    return _cache(
        ("morse_diferencial", n, caras),
        lambda: _morse_diferencial(n, caras))


# ---------------------------------------------------------------------------
# H_UNI_39: producto copa y longitud de Lusternik-Schnirelmann
# ---------------------------------------------------------------------------

def _es_cero(valor, p):
    return valor == 0 if p == 0 else valor % p == 0


def _rref(matriz, p):
    if p == 0:
        return rref_fracciones(
            [[Fraction(x) for x in fila] for fila in matriz])
    return rref_mod_p(matriz, p)


def _rango(vector, p):
    vector = [v for v in vector if any(not _es_cero(x, p) for x in v)]
    if not vector:
        return 0
    return _rref(vector, p)[2]


def _nulidad(matriz, columnas, p):
    if not matriz:
        return [
            [1 if i == j else 0 for j in range(columnas)]
            for i in range(columnas)
        ]
    R, pivotes, _ = _rref(matriz, p)
    base = []
    for libre in range(columnas):
        if libre in pivotes:
            continue
        vector = [0] * columnas
        vector[libre] = 1
        for fila, columna in enumerate(pivotes):
            if p == 0:
                vector[columna] = -R[fila][libre]
            else:
                vector[columna] = (-R[fila][libre]) % p
        base.append(vector)
    return base


def _base_imagen(matriz, p):
    if not matriz:
        return []
    transpuesta = [list(columna) for columna in zip(*matriz)]
    R, _, _ = _rref(transpuesta, p)
    return [fila for fila in R if any(not _es_cero(x, p) for x in fila)]


def _complejo_cocadenas(n, caras):
    dimension = ts._dimension(n, caras)
    caras_por_grado = {
        k: sorted(S for S in caras if _bits(S) == k + 1)
        for k in range(-1, dimension + 1)
    }
    indice = {
        k: {S: i for i, S in enumerate(caras_por_grado[k])}
        for k in caras_por_grado
    }
    delta = {}
    for p in range(0, dimension + 1):
        superiores = caras_por_grado.get(p + 1, [])
        inferiores = caras_por_grado.get(p, [])
        matriz = [[0] * len(inferiores) for _ in superiores]
        for r, sigma in enumerate(superiores):
            vertices = [v for v in range(n) if (sigma >> v) & 1]
            for posicion in range(len(vertices)):
                tau = sigma & ~(1 << vertices[posicion])
                if tau in indice[p]:
                    matriz[r][indice[p][tau]] = \
                        1 if posicion % 2 == 0 else -1
        delta[p] = matriz
    return caras_por_grado, indice, delta


def _base_cohomologia(grado, p, delta, caras_por_grado):
    columnas = len(caras_por_grado.get(grado, []))
    if columnas == 0:
        return []
    ciclos = _nulidad(delta.get(grado, []), columnas, p)
    if grado >= 1 and delta.get(grado - 1):
        fronteras = _base_imagen(delta[grado - 1], p)
    else:
        fronteras = []
    actual = list(fronteras)
    rango_actual = _rango(actual, p) if actual else 0
    representantes = []
    for ciclo in ciclos:
        if _rango(actual + [ciclo], p) > rango_actual:
            actual.append(ciclo)
            representantes.append(ciclo)
            rango_actual += 1
    return representantes


def _copa(a, b, p, q, n, caras_por_grado, indice):
    salida = [0] * len(caras_por_grado.get(p + q, []))
    for r, sigma in enumerate(caras_por_grado.get(p + q, [])):
        vertices = [v for v in range(n) if (sigma >> v) & 1]
        delante = 0
        for v in vertices[:p + 1]:
            delante |= 1 << v
        detras = 0
        for v in vertices[p:]:
            detras |= 1 << v
        salida[r] = a[indice[p][delante]] * b[indice[q][detras]]
    return salida


def _es_coborde(cadena, grado, p, delta):
    if grado == 0:
        return all(_es_cero(x, p) for x in cadena)
    diferencial = delta.get(grado - 1, [])
    if not diferencial:
        return all(_es_cero(x, p) for x in cadena)
    rango = _rango(diferencial, p)
    aumentada = [
        list(diferencial[i]) + [cadena[i]]
        for i in range(len(diferencial))
    ]
    return _rango(aumentada, p) == rango


def _longitud_campo(n, caras, p):
    caras_por_grado, indice, delta = _complejo_cocadenas(n, caras)
    dimension = ts._dimension(n, caras)
    clases = {
        d: _base_cohomologia(d, p, delta, caras_por_grado)
        for d in range(1, dimension + 1)
    }
    longitud = 0
    for largo in range(1, dimension + 1):
        encontrado = False
        grados = [d for d in range(1, dimension + 1) if clases[d]]
        for combinacion in itertools.product(grados, repeat=largo):
            if sum(combinacion) > dimension:
                continue
            for tupla in itertools.product(
                    *[clases[d] for d in combinacion]):
                acumulado = tupla[0]
                grado = combinacion[0]
                for t in range(1, largo):
                    acumulado = _copa(
                        acumulado, tupla[t], grado, combinacion[t],
                        n, caras_por_grado, indice)
                    grado += combinacion[t]
                if p != 0:
                    acumulado = [x % p for x in acumulado]
                if not _es_coborde(acumulado, grado, p, delta):
                    encontrado = True
                    break
            if encontrado:
                break
        if encontrado:
            longitud = largo
    conteo = {
        str(d): len(vector)
        for d, vector in sorted(clases.items()) if vector
    }
    return longitud, conteo


def _copa_ls(n, caras):
    dimension = ts._dimension(n, caras)
    campos = {}
    for etiqueta, p in _CAMPOS:
        longitud, clases = _longitud_campo(n, caras, p)
        campos[etiqueta] = {
            "campo": etiqueta,
            "longitud": longitud,
            "clases": clases,
            "clases_totales": sum(clases.values()),
        }
    longitudes = {campo["longitud"] for campo in campos.values()}
    cotas_ok = all(
        0 <= campo["longitud"] <= dimension
        and (campo["longitud"] == 0) == (campo["clases_totales"] == 0)
        for campo in campos.values())
    return {
        "vertices": n,
        "dimension": dimension,
        "campos": campos,
        "dependiente_del_cuerpo": len(longitudes) > 1,
        "cota": "cat(K) >= max_p cup_p(K)",
        "cota_ok": cotas_ok,
        "se_cumple": cotas_ok,
    }


def longitud_copa_y_ls(caras_max, n):
    """Longitudes de copa sobre ``Q``, ``F_2`` y ``F_3`` y cota de LS."""
    caras = _cerrar(caras_max)
    return _cache(
        ("copa_ls", n, caras),
        lambda: _copa_ls(n, caras))


# ---------------------------------------------------------------------------
# Patrones exactos de los cinco testigos
# ---------------------------------------------------------------------------

_HOCHSTER_ESPERADO = {
    "ciclo_3_frustrado": {
        "Q": [(0, 0, 1), (1, 3, 1)],
        "F_2": [(0, 0, 1), (1, 3, 1)],
        "F_3": [(0, 0, 1), (1, 3, 1)],
    },
    "esfera_2": {
        "Q": [(0, 0, 1), (1, 4, 1)],
        "F_2": [(0, 0, 1), (1, 4, 1)],
        "F_3": [(0, 0, 1), (1, 4, 1)],
    },
    "c3_join_c3": {
        "Q": [(0, 0, 1), (1, 3, 2), (2, 6, 1)],
        "F_2": [(0, 0, 1), (1, 3, 2), (2, 6, 1)],
        "F_3": [(0, 0, 1), (1, 3, 2), (2, 6, 1)],
    },
    "rp2": {
        "Q": [(0, 0, 1), (1, 3, 10), (2, 4, 15), (3, 5, 6)],
        "F_2": [
            (0, 0, 1), (1, 3, 10), (2, 4, 15), (3, 5, 6),
            (3, 6, 1), (4, 6, 1),
        ],
        "F_3": [(0, 0, 1), (1, 3, 10), (2, 4, 15), (3, 5, 6)],
    },
    "toro_7": {
        "Q": [
            (0, 0, 1), (1, 3, 21), (2, 4, 49), (3, 5, 42),
            (4, 6, 14), (4, 7, 1), (5, 7, 2),
        ],
        "F_2": [
            (0, 0, 1), (1, 3, 21), (2, 4, 49), (3, 5, 42),
            (4, 6, 14), (4, 7, 1), (5, 7, 2),
        ],
        "F_3": [
            (0, 0, 1), (1, 3, 21), (2, 4, 49), (3, 5, 42),
            (4, 6, 14), (4, 7, 1), (5, 7, 2),
        ],
    },
}

_MORSE_ESPERADO = {
    "ciclo_3_frustrado": {
        "vector": [1, 1, 0],
        "betti": [0, 0, 1, 0],
        "torsion": [[], [], [], []],
        "matrices": {1: (1, 1, [[0]])},
    },
    "esfera_2": {
        "vector": [1, 0, 1, 0],
        "betti": [0, 0, 0, 1, 0],
        "torsion": [[], [], [], [], []],
        "matrices": {1: (1, 0, [[]]), 2: (0, 1, [])},
    },
    "c3_join_c3": {
        "vector": [1, 0, 0, 1, 0, 0],
        "betti": [0, 0, 0, 0, 1, 0, 0],
        "torsion": [[], [], [], [], [], [], []],
        "matrices": {1: (1, 0, [[]]), 2: (0, 0, []), 3: (0, 1, [])},
    },
    "rp2": {
        "vector": [1, 1, 1, 0, 0, 0],
        "betti": [0, 0, 0, 0, 0, 0, 0],
        "torsion": [[], [], [2], [], [], [], []],
        "matrices": {1: (1, 1, [[0]]), 2: (1, 1, [[2]])},
    },
    "toro_7": {
        "vector": [1, 2, 1, 0, 0, 0, 0],
        "betti": [0, 0, 2, 1, 0, 0, 0, 0],
        "torsion": [[], [], [], [], [], [], [], []],
        "matrices": {1: (1, 2, [[0, 0]]), 2: (2, 1, [[0], [0]])},
    },
}

_COPA_ESPERADA = {
    "ciclo_3_frustrado": {"Q": 1, "F_2": 1, "F_3": 1},
    "esfera_2": {"Q": 1, "F_2": 1, "F_3": 1},
    "c3_join_c3": {"Q": 1, "F_2": 1, "F_3": 1},
    "rp2": {"Q": 0, "F_2": 2, "F_3": 0},
    "toro_7": {"Q": 2, "F_2": 2, "F_3": 2},
}


# ---------------------------------------------------------------------------
# Leyes H_UNI_37 - H_UNI_40
# ---------------------------------------------------------------------------

def ley_hochster_betti(hochster=None):
    """H_UNI_37: formula de Hochster, Betti bigraduados y pdim."""
    if hochster is None:
        hochster = {
            nombre: betti_hochster_stanley_reisner(facetas, n)
            for nombre, (n, _, facetas) in testigos().items()
        }
    resumen = {}
    patron_global = True
    for nombre, datos in hochster.items():
        esperado = _HOCHSTER_ESPERADO.get(nombre, {})
        campos = {}
        patron = True
        for etiqueta, campo in datos["campos"].items():
            tabla = [
                (fila["i"], fila["j"], fila["betti"])
                for fila in campo["tabla"]
            ]
            coincide = tabla == [
                tuple(fila) for fila in esperado.get(etiqueta, [])
            ]
            pdim_ok = campo["pdim"] == max(
                (i for i, _, _ in tabla), default=0)
            campos[etiqueta] = {
                "campo": etiqueta,
                "pdim": campo["pdim"],
                "filas": campo["filas"],
                "identidad_ok": campo["identidad_ok"],
                "patron_ok": coincide and pdim_ok,
            }
            patron = patron and coincide and pdim_ok
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "dimension": datos["dimension"],
            "pdim_max": datos["pdim_max"],
            "dependiente_del_cuerpo": datos["dependiente_del_cuerpo"],
            "campos": campos,
            "patron_ok": patron,
            "se_cumple": datos["se_cumple"] and patron,
        }
        patron_global = patron_global and patron
    rp2 = hochster.get("rp2")
    patron_rp2 = True
    if rp2 is not None:
        patron_rp2 = (
            rp2["campos"]["Q"]["pdim"] == 3
            and rp2["campos"]["F_2"]["pdim"] == 4
            and rp2["campos"]["F_3"]["pdim"] == 3
            and rp2["dependiente_del_cuerpo"] is True)
    return {
        "nombre": "H_UNI_37",
        "ley": (
            "Formula de Hochster: beta_{i,j}(S/I_K) = suma sobre W de "
            "dim H~_{j-i-1}(K_W; k), incluyendo W vacio (beta_{0,0} = 1). "
            "Se calcula la tabla bigraduada sobre Q, F_2 y F_3, se toma "
            "pdim = max { i : beta_{i,j} != 0 } y se verifica la identidad "
            "de Hilbert suma (-1)^i beta_{i,j} t^j = (1-t)^{n-d-1} h(t). "
            "RP^2 separa F_2 (pdim 4) de Q y F_3 (pdim 3)."
        ),
        "testigos": resumen,
        "patron_global_ok": patron_global,
        "patron_rp2_ok": patron_rp2,
        "se_cumple": (
            all(t["se_cumple"] for t in resumen.values())
            and patron_global
            and patron_rp2
        ),
    }


def ley_morse_diferencial(morse=None):
    """H_UNI_38: diferencial de Morse por V-caminos y homologia entera."""
    if morse is None:
        morse = {
            nombre: complejo_diferencial_morse(facetas, n)
            for nombre, (n, _, facetas) in testigos().items()
        }
    resumen = {}
    patron_global = True
    for nombre, datos in morse.items():
        esperado = _MORSE_ESPERADO.get(nombre, {})
        matrices = {
            matriz["grado"]: (
                matriz["filas"], matriz["columnas"], matriz["matriz"])
            for matriz in datos["matrices"]
        }
        esperadas = {
            grado: tuple(valor)
            for grado, valor in esperado.get("matrices", {}).items()
        }
        patron = (
            matrices == esperadas
            and datos["vector_critico"] == esperado.get("vector")
            and datos["betti_Morse"] == esperado.get("betti")
            and datos["torsion_Morse"] == esperado.get("torsion")
        )
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "dimension": datos["dimension"],
            "pares": datos["pares"],
            "d_cuadrado": datos["d_cuadrado"],
            "homologia_ok": datos["homologia_ok"],
            "euler_ok": datos["euler_ok"],
            "vector_critico": list(datos["vector_critico"]),
            "matrices": [
                {"grado": grado, "filas": filas,
                 "columnas": columnas, "matriz": matriz}
                for grado, (filas, columnas, matriz) in sorted(
                    matrices.items())
            ],
            "betti_Morse": list(datos["betti_Morse"]),
            "torsion_Morse": [list(t) for t in datos["torsion_Morse"]],
            "patron_ok": patron,
            "se_cumple": datos["se_cumple"] and patron,
        }
        patron_global = patron_global and patron
    rp2 = morse.get("rp2")
    patron_rp2 = True
    if rp2 is not None:
        matrices_rp2 = {
            matriz["grado"]: matriz["matriz"]
            for matriz in rp2["matrices"]
        }
        patron_rp2 = (
            matrices_rp2.get(1) == [[0]]
            and matrices_rp2.get(2) == [[2]])
    return {
        "nombre": "H_UNI_38",
        "ley": (
            "Complejo diferencial de Morse: con el emparejamiento canonico, "
            "cada celda critica de dimension k se deriva sumando sobre los "
            "V-caminos a celdas criticas de dimension k-1 el signo "
            "(-1)^{bajadas} por el producto de las incidencias de todos los "
            "pasos.  Se verifica exactamente d^2 = 0 y que la homologia del "
            "complejo de Morse, calculada por la forma de Smith entera, "
            "coincide con H_*(K; Z).  En RP^2, d_2 = [[2]] y d_1 = [[0]]."
        ),
        "testigos": resumen,
        "patron_global_ok": patron_global,
        "patron_rp2_ok": patron_rp2,
        "se_cumple": (
            all(t["se_cumple"] for t in resumen.values())
            and patron_global
            and patron_rp2
        ),
    }


def ley_copa_ls(copa=None):
    """H_UNI_39: longitudes de copa exactas y cota cat(K) >= cup(K)."""
    if copa is None:
        copa = {
            nombre: longitud_copa_y_ls(facetas, n)
            for nombre, (n, _, facetas) in testigos().items()
        }
    resumen = {}
    patron_global = True
    for nombre, datos in copa.items():
        esperado = _COPA_ESPERADA.get(nombre, {})
        longitudes = {
            etiqueta: campo["longitud"]
            for etiqueta, campo in datos["campos"].items()
        }
        patron = longitudes == esperado
        resumen[nombre] = {
            "vertices": datos["vertices"],
            "dimension": datos["dimension"],
            "longitudes": longitudes,
            "clases": {
                etiqueta: dict(campo["clases"])
                for etiqueta, campo in datos["campos"].items()
            },
            "dependiente_del_cuerpo": datos["dependiente_del_cuerpo"],
            "cota": datos["cota"],
            "cota_ok": datos["cota_ok"],
            "patron_ok": patron,
            "se_cumple": datos["se_cumple"] and patron,
        }
        patron_global = patron_global and patron
    rp2 = copa.get("rp2")
    patron_rp2 = True
    if rp2 is not None:
        longitudes = {
            etiqueta: campo["longitud"]
            for etiqueta, campo in rp2["campos"].items()
        }
        patron_rp2 = (
            longitudes.get("Q") == 0
            and longitudes.get("F_2") == 2
            and longitudes.get("F_3") == 0
            and rp2["dependiente_del_cuerpo"] is True)
    toro = copa.get("toro_7")
    patron_toro = True
    if toro is not None:
        patron_toro = all(
            campo["longitud"] == 2
            for campo in toro["campos"].values())
    return {
        "nombre": "H_UNI_39",
        "ley": (
            "Producto copa de Alexander-Whitney sobre cocadenas simpliciales "
            "y longitud de copa en cohomologia reducida positiva.  Se "
            "calcula una base exacta de H^p(K; k) y se define cup_p(K) como "
            "el maximo numero de clases positivas con producto no nulo.  Se "
            "contrasta 0 <= cup_p <= dim K y se enuncia la cota de "
            "Lusternik-Schnirelmann cat(K) >= max_p cup_p(K) sin calcular "
            "cat(K).  RP^2 da 0 sobre Q y F_3 y 2 sobre F_2; el toro da 2 en "
            "los tres cuerpos."
        ),
        "testigos": resumen,
        "patron_global_ok": patron_global,
        "patron_rp2_ok": patron_rp2,
        "patron_toro_ok": patron_toro,
        "se_cumple": (
            all(t["se_cumple"] for t in resumen.values())
            and patron_global
            and patron_rp2
            and patron_toro
        ),
    }


def ley_cierre_hochster(secciones, leyes_previas):
    """H_UNI_40: bloque aditivo, exacto y con testigos coherentes."""
    conjuntos = {
        seccion: set(secciones[seccion])
        for seccion in ("hochster", "morse", "copa")
    }
    testigos_coherentes = (
        conjuntos["hochster"] == conjuntos["morse"]
        == conjuntos["copa"])
    leyes_ok = all(
        leyes_previas[nombre]["se_cumple"]
        for nombre in ("H_UNI_37", "H_UNI_38", "H_UNI_39"))
    sin_float = not contiene_float(secciones)
    sin_rutas = not contiene_ruta_absoluta(secciones)
    return {
        "nombre": "H_UNI_40",
        "ley": (
            "Cierre aditivo: el bloque hochster_morse_complejo_y_ls solo "
            "anade claves al recibo, sus tres secciones cubren los mismos "
            "cinco testigos, no contiene float ni rutas absolutas y las "
            "leyes H_UNI_37, H_UNI_38 y H_UNI_39 se cumplen.  La "
            "verificacion es estructural y exacta."
        ),
        "testigos": sorted(conjuntos["hochster"]),
        "testigos_coherentes": testigos_coherentes,
        "sin_float": sin_float,
        "sin_rutas_absolutas": sin_rutas,
        "leyes_ok": leyes_ok,
        "se_cumple": (
            testigos_coherentes and sin_float and sin_rutas and leyes_ok),
    }


# ---------------------------------------------------------------------------
# Bloque del recibo
# ---------------------------------------------------------------------------

def construir_hochster_morse():
    """Bloque ``hochster_morse_complejo_y_ls`` del recibo, determinista."""
    complejos = testigos()
    hochster = {
        nombre: betti_hochster_stanley_reisner(facetas, n)
        for nombre, (n, _, facetas) in complejos.items()
    }
    morse = {
        nombre: complejo_diferencial_morse(facetas, n)
        for nombre, (n, _, facetas) in complejos.items()
    }
    copa = {
        nombre: longitud_copa_y_ls(facetas, n)
        for nombre, (n, _, facetas) in complejos.items()
    }
    leyes = {
        "H_UNI_37": ley_hochster_betti(hochster),
        "H_UNI_38": ley_morse_diferencial(morse),
        "H_UNI_39": ley_copa_ls(copa),
    }
    leyes["H_UNI_40"] = ley_cierre_hochster(
        {"hochster": hochster, "morse": morse, "copa": copa}, leyes)
    nombres = ("H_UNI_37", "H_UNI_38", "H_UNI_39", "H_UNI_40")
    leyes["todas"] = all(leyes[nombre]["se_cumple"] for nombre in nombres)

    return {
        "hochster": hochster,
        "morse": morse,
        "copa": copa,
        "leyes": leyes,
        "todas": leyes["todas"],
        "limites": {
            "hochster_campos": (
                "la formula de Hochster se evalua sobre Q, F_2 y F_3; no "
                "se afirma para cuerpos de caracteristica arbitraria."
            ),
            "resolucion_no_construida": (
                "se calculan los Betti bigraduados y pdim, pero no se "
                "construye la resolucion libre minimal completa."
            ),
            "morse_v_caminos": (
                "el diferencial se calcula por V-caminos del emparejamiento "
                "canonico; no se enumeran todos los campos de Morse."
            ),
            "copa_sin_cat": (
                "la longitud de copa se calcula en cohomologia reducida "
                "positiva y se enuncia cat(K) >= max_p cup_p(K); cat(K) no "
                "se calcula."
            ),
            "testigos_finitos": (
                "las cuatro leyes se verifican en cinco testigos; el toro "
                "minimal usa 7 vertices y 14 triangulos."
            ),
        },
        "lectura": (
            "Hochster abre la caja negra de la resolucion: cada subcomplejo "
            "inducido aporta un sumando a los Betti bigraduados y, en el "
            "toro, pdim 5 delata depth 2.  El diferencial de Morse explica "
            "la torsion de RP^2 como un 2 que sobrevive a la reduccion "
            "celular y desaparece modulo 2.  El producto copa mide cuantas "
            "clases positivas pueden multiplicarse sin anularse: 2 en el "
            "toro y en RP^2 sobre F_2, 0 en RP^2 sobre Q y F_3.  La cota de "
            "Lusternik-Schnirelmann queda enunciada; la capa no pretende "
            "calcular la categoria, solo la longitud de copa exacta."
        ),
    }
