"""Descomposicion ortogonal, dualidad de Alexander-Hochster y curvatura.

``v0.17.0`` cerro la combinatoria de caras (independencia, nervio,
evasividad).  Esta capa cierra tres identidades que quedaban abiertas entre
lentes: la **descomposicion ortogonal exacta** del Laplaciano de
Eckmann-Hodge, la **dualidad de Alexander-Hochster** entre los Betti
bigraduados del dual y la homologia de los enlaces, y la **curvatura de
Forman-Ricci global** con su defecto fraccionario de regularidad.

Descomposicion ortogonal (H_UNI_73)
-----------------------------------

Sea ``K`` un complejo simplicial sobre ``[n]`` y ``d_k: C_k -> C_{k-1}`` la
frontera entera (con ``d_0 = 0`` en la convencion reducida).  El Laplaciano
de Eckmann-Hodge es

    L_k = d_{k+1} d_{k+1}^T + d_k^T d_k            (matriz entera f_k x f_k).

Como ``d_k d_{k+1} = 0``, las imagenes ``im d_{k+1}`` e ``im d_k^T`` son
subespacios **ortogonales** de ``Q^{f_k}`` y el teorema de Hodge da la suma
directa ortogonal

    C_k = im d_{k+1}  +  im d_k^T  +  ker L_k,
    f_k = r_{k+1} + r_k + beta_k,        r_i = rango_Q(d_i).

Las tres dimensiones se certifican con rangos exactos, y la traza se obtiene
por doble conteo de las entradas no nulas de las matrices de frontera:

    tr L_k = (k+2) f_{k+1} + (k+1) f_k        (k >= 1),
    tr L_0 = 2 f_1                             (d_0 = 0).

Ademas ``ker L_k`` es exactamente el espacio armonico, de dimension
``beta_k``; por tanto ``rango(L_k) = f_k - beta_k``.

Dualidad de Alexander-Hochster (H_UNI_74)
-----------------------------------------

Sea ``K* = {V \\ S : S no esta en K}`` el dual de Alexander y sea
``I_{K*}`` su ideal de Stanley-Reisner.  Aplicando la formula de Hochster a
``K*`` y usando que ``K*[W]`` es el dual (dentro de ``W``) del enlace
``link_K(V \\ W)``, la dualidad de Alexander de los enlaces da

    beta_{i,j}(R/I_{K*}) = sum_{|W| = j} dim H~_{i-2}(link_K(V \\ W))

para ``i >= 2`` y todo ``j``.  La fila de generadores es exacta por
definicion:

    beta_{1,j}(R/I_{K*}) = #(caras minimales no faciales de K* de tamano j),

y ``beta_{0,j}(R/I_{K*}) = [j = 0]``.  Todo se comprueba sobre ``Q``,
``F_2`` y ``F_3``.

Curvatura de Forman-Ricci global (H_UNI_75, H_UNI_76)
-----------------------------------------------------

Con la curvatura aumentada de Forman para pesos unidad,

    F(sigma^k) = (k+1) + #cofaces(sigma)
                 - sum_{rho < sigma, dim rho = k-1} (c(rho) - 1 - #cofaces(sigma)),

donde ``c_k(rho)`` es el numero de ``k``-simplices que contienen a ``rho``.
Sumando por doble conteo, para ``k >= 1``:

    sum_{sigma^k} F(sigma)
        = 2 (k+1) f_k + (k+2)^2 f_{k+1} - sum_{rho^{k-1}} c_k(rho)^2,

y en grado cero ``sum_v F(v) = 2 f_0 + 4 f_1 - f_0^2`` (la implementacion
de ``v0.14.0`` cuenta la cara vacia como cara de dimension ``-1``, de donde
``F(v) = 2 + 2 deg(v) - f_0``).  Para un grafo (``k = 1``) la
identidad se lee ``sum_e F(e) = 4E + 9T - sum_v d_v^2`` con ``T`` triangulos.
Si el grafo es libre de triangulos, Cauchy-Schwarz da

    media(F) = (4E - sum_v d_v^2)/E <= 4 - 4E/V,

con igualdad sii el 1-esqueleto es regular.  El **defecto fraccionario de
regularidad**

    delta = (4 - 4E/V) - media(F)  en  Q,   delta >= 0,

mide exactamente la irregularidad, y para un grafo ``d``-regular libre de
triangulos la curvatura es constante ``F(e) = 4 - 2d``.

Sintesis torsion-caracteristica-Morse (H_UNI_77)
-----------------------------------------------

La dualidad de Alexander se certifica tambien en homologia entera: si
``T_i = Tors H_i(K; Z)`` y ``T_i^* = Tors H_i(K*; Z)``, entonces

    T_i(K) = T_{n-4-i}(K*),

y los Betti sobre ``F_p`` se reconstruyen desde los factores de Smith por
el teorema universal de coeficientes.  El criterio de Reisner sobre ``K``
equivale, cuerpo a cuerpo, a la linealidad de la resolucion minimal de
``I_{K*}`` (Eagon-Reiner): la tabla de Hochster del dual tiene una sola
diagonal ``j - i`` sii ``K`` es Cohen-Macaulay sobre ese cuerpo.  En
``rp2`` la 2-torsion ``Z/2`` de ``H_1`` se manifiesta simultaneamente como
fallo de Reisner y de linealidad solo sobre ``F_2``, y como exceso del
vector critico de Morse.

El campo de Morse canonico de ``K`` produce un vector ``c`` que satisface

    sum_k (-1)^k c_k = chi(K),    c_k >= beta_k(K; F_p),
    sum_{j<=k} (-1)^{k-j} c_j >= sum_{j<=k} (-1)^{k-j} beta_j(K; F_p),

y en todo el corpus resulta apretado sobre ``F_2``: ``c_k = beta_k(K; F_2)``.
La sintesis ``H_UNI_77`` comprueba las tres capas a la vez, de modo que la
torsion, la caracteristica del cuerpo y el emparejamiento de Forman no son
certificados independientes sino una sola identidad.

Cierre (H_UNI_78)
-----------------

El bloque es aditivo: no modifica ningun bloque previo, no usa ``float``,
red, reloj ni rutas absolutas, y las leyes ``H_UNI_73``-``H_UNI_78`` se cumplen en
todo el corpus y en los controles.
"""

from fractions import Fraction

from . import alexander as ax
from . import beh_hodge as bh
from . import hochster_morse as hm
from . import morse_reisner as mr
from . import torsion as ts
from .exacto import contiene_float, contiene_ruta_absoluta, rref_fracciones
from .nucleo_fraccionario_obstruccion import (
    _caras_desde_facetas,
    _complejos_facetas,
    testigos_propios as _testigos_nucleo,
)


# ---------------------------------------------------------------------------
# Utilidades exactas
# ---------------------------------------------------------------------------

def _bits(x):
    total = 0
    while x:
        total += 1
        x &= x - 1
    return total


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


def _f_vector(n, caras):
    f = [0] * (n + 1)
    for S in caras:
        if S:
            f[_bits(S) - 1] += 1
    return f


def testigos():
    """Los siete testigos propios del corpus, con sus facetas."""
    return _testigos_nucleo()


def _k_simplices(n, caras, k):
    return sorted(S for S in caras if _bits(S) == k + 1)


def _cofaces_inferiores(n, caras, k):
    """``c_k(rho)``: numero de ``k``-simplices que contienen a ``rho``."""
    superiores = _k_simplices(n, caras, k)
    salida = {}
    for rho in _k_simplices(n, caras, k - 1):
        salida[rho] = sum(
            1 for sigma in superiores if (rho & ~sigma) == 0)
    return salida


def _producto_cero(n, caras, k):
    """``d_k d_{k+1} = 0`` como igualdad de matrices enteras (``k >= 1``)."""
    if k < 1:
        return True
    inferior = ts._matriz_frontera(n, caras, k)[0]
    superior = ts._matriz_frontera(n, caras, k + 1)[0]
    if not inferior or not superior or not inferior[0]:
        return True
    filas = len(inferior)
    columnas = len(superior[0])
    medios = len(superior)
    if len(inferior[0]) != medios:
        return False
    for i in range(filas):
        for j in range(columnas):
            total = sum(inferior[i][c] * superior[c][j]
                        for c in range(medios))
            if total != 0:
                return False
    return True


# ---------------------------------------------------------------------------
# H_UNI_73: descomposicion ortogonal exacta de Eckmann-Hodge
# ---------------------------------------------------------------------------

def _grado_ortogonal(n, caras, f, beta, k):
    filas = f[k] if k < len(f) else 0
    rango_superior = ax._rango_frontera(n, caras, k + 1)
    rango_inferior = ax._rango_frontera(n, caras, k) if k >= 1 else 0
    laplaciano = bh._laplaciano(n, caras, k)
    rango_laplaciano = (
        rref_fracciones(laplaciano)[2] if laplaciano and laplaciano[0]
        else 0)
    traza = sum(laplaciano[i][i] for i in range(len(laplaciano)))
    traza_superior = (k + 2) * (f[k + 1] if k + 1 < len(f) else 0)
    traza_inferior = (k + 1) * f[k] if k >= 1 else 0
    traza_esperada = traza_superior + traza_inferior
    dimension_ok = filas == rango_superior + rango_inferior + beta
    nucleo_ok = rango_laplaciano == filas - beta
    traza_ok = traza == traza_esperada
    return {
        "grado": k,
        "filas": filas,
        "rango_superior": rango_superior,
        "rango_inferior": rango_inferior,
        "beta": beta,
        "rango_laplaciano": rango_laplaciano,
        "traza": traza,
        "traza_superior": traza_superior,
        "traza_inferior": traza_inferior,
        "traza_esperada": traza_esperada,
        "dimension_ok": dimension_ok,
        "nucleo_ok": nucleo_ok,
        "traza_ok": traza_ok,
        "se_cumple": dimension_ok and nucleo_ok and traza_ok,
    }


def analizar_ortogonal(n, caras):
    """H_UNI_73 sobre un complejo: rangos, nucleo y traza por grado."""
    f = _f_vector(n, caras)
    dimension = ts._dimension(n, caras)
    betti = mr._betti_ordinario(n, caras, 0)
    grados = []
    for k in range(dimension + 1):
        beta = betti[k] if k < len(betti) else 0
        grados.append(_grado_ortogonal(n, caras, f, beta, k))
    cuadrado_cero = all(_producto_cero(n, caras, k)
                        for k in range(1, dimension + 1))
    return {
        "dimension": dimension,
        "f_vector": f,
        "grados": grados,
        "cuadrado_cero": cuadrado_cero,
        "se_cumple": cuadrado_cero
        and all(grado["se_cumple"] for grado in grados),
    }


# ---------------------------------------------------------------------------
# H_UNI_74: dualidad de Alexander-Hochster
# ---------------------------------------------------------------------------

def _tabla_a_lista(tabla):
    return [[int(i), int(j), int(b)]
            for (i, j), b in sorted(tabla.items())]


def _link(n, caras, W):
    """``link_K(V \\ W)`` como conjunto de caras (subconjunto de ``W``)."""
    total = (1 << n) - 1
    T = total ^ W
    return frozenset(
        A for A in range(1 << n)
        if (A & ~W) == 0 and (T | A) in caras)


def _minimales_no_caras(n, caras):
    total = (1 << n) - 1
    fuera = [S for S in range(1 << n) if S not in caras]
    return sorted(
        S for S in fuera
        if not any(S != T and (S & T) == S for T in fuera)
    )


def _hochster_dual_campo(n, caras, p):
    """Comprueba la formula de Alexander-Hochster sobre un cuerpo ``p``."""
    dual = frozenset(ax._dual_alexander(n, caras))
    tabla = hm._tabla_hochster(n, dual, p)
    rhs = {}
    for W in range(1 << n):
        j = _bits(W)
        enlace = _link(n, caras, W)
        reducida = mr._betti_reducida(n, enlace, p)
        for i in range(2, n + 1):
            indice = i - 1
            b = reducida[indice] if indice < len(reducida) else 0
            if b:
                rhs[(i, j)] = rhs.get((i, j), 0) + b
    alto = {k: v for k, v in tabla.items() if k[0] >= 2}
    alta_ok = alto == rhs
    fila_cero = {k: v for k, v in tabla.items() if k[0] == 0}
    cero_ok = fila_cero == {(0, 0): 1}
    # Los generadores minimales de ``I_{K*}`` son los complementos de las
    # caras maximales de ``K``: ``V \ F`` con ``F`` faceta de ``K``, de
    # grado ``n - |F|``.
    generadores = {}
    for F in _facetas(n, caras):
        j = n - _bits(F)
        generadores[j] = generadores.get(j, 0) + 1
    fila_uno = {k: v for k, v in tabla.items() if k[0] == 1}
    generadores_ok = fila_uno == {
        (1, j): cuenta for j, cuenta in generadores.items() if cuenta}
    return {
        "tabla": _tabla_a_lista(tabla),
        "enlaces": _tabla_a_lista(rhs),
        "generadores": [[j, generadores[j]] for j in sorted(generadores)],
        "alta_ok": alta_ok,
        "cero_ok": cero_ok,
        "generadores_ok": generadores_ok,
        "se_cumple": alta_ok and cero_ok and generadores_ok,
    }


def analizar_hochster_dual(n, caras):
    """H_UNI_74: Betti del dual via enlaces de ``K`` en tres cuerpos."""
    campos = {
        "Q": _hochster_dual_campo(n, caras, 0),
        "F2": _hochster_dual_campo(n, caras, 2),
        "F3": _hochster_dual_campo(n, caras, 3),
    }
    return {
        "campos": campos,
        "se_cumple": all(campo["se_cumple"] for campo in campos.values()),
    }


# ---------------------------------------------------------------------------
# H_UNI_75: curvatura de Forman-Ricci por doble conteo
# ---------------------------------------------------------------------------

def _forman_grado(n, caras, f, k):
    valores = [valor for _, valor in
               hf_ricci(n, caras, k)]
    filas = f[k] if k < len(f) else 0
    total = sum(valores)
    if k == 0:
        # ``_ricci_forman`` incluye la cara vacia como cara de dimension
        # ``-1``, de modo que resta ``f_0 - 1 - deg(v)`` en cada vertice:
        # ``F(v) = 2 + 2 deg(v) - f_0`` y ``sum_v F(v) = 2f_0 + 4f_1 - f_0^2``.
        esperado = 2 * f[0] + 4 * (f[1] if len(f) > 1 else 0) - f[0] * f[0]
        cuadrado = 0
    else:
        cofaces = _cofaces_inferiores(n, caras, k)
        cuadrado = sum(c * c for c in cofaces.values())
        esperado = (
            2 * (k + 1) * (f[k] if k < len(f) else 0)
            + (k + 2) * (k + 2) * (f[k + 1] if k + 1 < len(f) else 0)
            - cuadrado)
    return {
        "grado": k,
        "simplices": filas,
        "total": total,
        "esperado": esperado,
        "cuadrado_cofaces": cuadrado,
        "min": min(valores) if valores else 0,
        "max": max(valores) if valores else 0,
        "negativos": sum(1 for valor in valores if valor < 0),
        "se_cumple": total == esperado,
    }


def hf_ricci(n, caras, k):
    """Curvatura aumentada de Forman-Ricci, tomada del bloque ``v0.14.0``."""
    from . import hodge_forman_reisner as hf
    return hf._ricci_forman(n, caras, k)


def analizar_forman(n, caras):
    """H_UNI_75: suma exacta de la curvatura de Forman por grado."""
    f = _f_vector(n, caras)
    dimension = ts._dimension(n, caras)
    grados = [_forman_grado(n, caras, f, k)
              for k in range(dimension + 1)]
    return {
        "grados": grados,
        "se_cumple": all(grado["se_cumple"] for grado in grados),
    }


# ---------------------------------------------------------------------------
# H_UNI_77: sintesis torsion de Smith, caracteristica y Morse
# ---------------------------------------------------------------------------

def _torsion_por_grado(homologia, n):
    """Factores invariantes ``> 1`` de ``H_k`` para ``k = 0..n-1``."""
    return [[k, list(homologia["torsion"][k + 1])] for k in range(n)]


def _betti_uct(homologia, n, p):
    """Betti ordinarios sobre ``F_p`` predichos por el teorema universal.

    ``beta_k(F_p) = rango H_k(Z) + dim(T_k tensor F_p)
    + dim(Tor(T_{k-1}, F_p))``.  Un factor ``d`` contribuye con uno si
    ``p`` divide a ``d``.
    """
    def cuenta(grado):
        if grado < 0 or grado >= n:
            return 0
        return sum(1 for d in homologia["torsion"][grado + 1]
                   if d % p == 0)

    salida = []
    for k in range(n):
        rango = homologia["betti_reducida"][k + 1]
        if k == 0 and homologia["betti_reducida"][0] == 0:
            rango += 1
        salida.append(rango + cuenta(k) + cuenta(k - 1))
    return salida


def _campo_sintesis(n, caras, dual, homologia, p):
    """Datos de un cuerpo: dualidad, Reisner, linealidad y UCT."""
    reducida = mr._betti_reducida(n, caras, p)
    reducida_dual = mr._betti_reducida(n, dual, p)
    pares = []
    dualidad_ok = True
    for i in range(-1, n - 1):
        j = n - 3 - i
        valor = reducida[i + 1]
        esperado = (reducida_dual[j + 1]
                    if -1 <= j <= n - 1 else 0)
        ok = valor == esperado
        dualidad_ok = dualidad_ok and ok
        pares.append([i, j, valor, esperado, ok])

    etiqueta = {0: "Q", 2: "F_2", 3: "F_3"}[p]
    reisner = mr.auditar_reisner(n, caras)["campos"][etiqueta]
    cm = reisner["cm"]

    tabla = hm._tabla_hochster(n, dual, p)
    diagonales = sorted({
        j - i for (i, j), valor in tabla.items() if i >= 1 and valor})
    lineal = len(diagonales) <= 1
    eagon_reiner = cm == lineal

    betti = mr._betti_ordinario(n, caras, p)
    if p == 0:
        uct = list(betti)
        uct_ok = True
    else:
        uct = _betti_uct(homologia, n, p)
        uct_ok = uct == list(betti)
    return {
        "betti": list(betti),
        "betti_dual": list(mr._betti_ordinario(n, dual, p)),
        "dualidad": pares,
        "dualidad_ok": dualidad_ok,
        "cm": bool(cm),
        "lineal": bool(lineal),
        "diagonales": diagonales,
        "eagon_reiner_ok": bool(eagon_reiner),
        "betti_uct": uct,
        "uct_ok": uct_ok,
        "se_cumple": bool(dualidad_ok and eagon_reiner and uct_ok),
    }


def analizar_sintesis(n, caras):
    """H_UNI_77: torsion entera, sensibilidad caracteristica y Morse."""
    dual = frozenset(ax._dual_alexander(n, caras))
    homologia = ts.homologia_entera_smith(n, caras)
    homologia_dual = ts.homologia_entera_smith(n, dual)

    campos = {
        "Q": _campo_sintesis(n, caras, dual, homologia, 0),
        "F2": _campo_sintesis(n, caras, dual, homologia, 2),
        "F3": _campo_sintesis(n, caras, dual, homologia, 3),
    }

    torsion_c = _torsion_por_grado(homologia, n)
    torsion_dual = _torsion_por_grado(homologia_dual, n)
    pares_torsion = []
    dualidad_torsion = True
    for i in range(n):
        j = n - 4 - i
        factores = torsion_c[i][1]
        esperados = (torsion_dual[j][1] if 0 <= j < n else [])
        ok = factores == esperados
        dualidad_torsion = dualidad_torsion and ok
        pares_torsion.append([i, j, list(factores),
                              list(esperados), ok])

    morse = mr._morse_discreto(n, caras)
    vector = list(morse["vector_critico"])
    betti = {
        "Q": list(morse["betti_Q"]),
        "F2": list(morse["betti_F2"]),
        "F3": mr._betti_ordinario(n, caras, 3),
    }
    morse_campos = {}
    morse_ok = True
    for etiqueta, beta in betti.items():
        debil = all(vector[k] >= beta[k] for k in range(n))
        fuerte = all(
            sum((-1) ** (k - j) * vector[j] for j in range(k + 1))
            >= sum((-1) ** (k - j) * beta[j] for j in range(k + 1))
            for k in range(n))
        ok = bool(debil and fuerte)
        morse_ok = morse_ok and ok
        morse_campos[etiqueta] = {
            "betti": beta,
            "exceso": [vector[k] - beta[k] for k in range(n)],
            "debil_ok": bool(debil),
            "fuerte_ok": bool(fuerte),
            "se_cumple": ok,
        }

    euler = sum(
        (1 if (_bits(S) - 1) % 2 == 0 else -1)
        for S in caras if S)
    euler_critico = sum(
        (1 if k % 2 == 0 else -1) * vector[k] for k in range(n))
    f2_apretado = vector == betti["F2"]
    libre_torsion = all(not factores for _, factores in torsion_c)
    sintesis_ok = bool(
        all(campo["se_cumple"] for campo in campos.values())
        and dualidad_torsion
        and morse["emparejamiento_valido"]
        and morse["aciclico"]
        and euler == euler_critico
        and morse_ok)

    return {
        "vertices": int(n),
        "dimension": ts._dimension(n, caras),
        "campos": campos,
        "torsion": {
            "C": torsion_c,
            "dual": torsion_dual,
            "pares": pares_torsion,
            "dualidad_ok": bool(dualidad_torsion),
            "libre": bool(libre_torsion),
        },
        "morse": {
            "vector": vector,
            "emparejamiento_valido": bool(morse["emparejamiento_valido"]),
            "aciclico": bool(morse["aciclico"]),
            "euler": euler,
            "euler_critico": euler_critico,
            "campos": morse_campos,
            "f2_apretado": bool(f2_apretado),
            "se_cumple": bool(
                morse["emparejamiento_valido"] and morse["aciclico"]
                and euler == euler_critico and morse_ok),
        },
        "se_cumple": sintesis_ok,
    }


# ---------------------------------------------------------------------------
# H_UNI_76: defecto fraccionario de regularidad sobre grafos
# ---------------------------------------------------------------------------

def _ciclo(n):
    facetas = frozenset(
        (1 << i) | (1 << ((i + 1) % n)) for i in range(n))
    return n, frozenset(_caras_desde_facetas(facetas)), sorted(facetas)


def _completo(n):
    facetas = [((1 << i) | (1 << j)) for i in range(n) for j in range(i)]
    return n, frozenset(_caras_desde_facetas(facetas)), sorted(facetas)


def _camino(n):
    facetas = [(1 << i) | (1 << (i + 1)) for i in range(n - 1)]
    return n, frozenset(_caras_desde_facetas(facetas)), facetas


def _estrella(n):
    facetas = [(1 << 0) | (1 << i) for i in range(1, n)]
    return n, frozenset(_caras_desde_facetas(facetas)), facetas


def _k33():
    facetas = [
        (1 << i) | (1 << (3 + j)) for i in range(3) for j in range(3)]
    return 6, frozenset(_caras_desde_facetas(facetas)), facetas


def _petersen():
    facetas = []
    for i in range(5):
        facetas.append((1 << i) | (1 << ((i + 1) % 5)))
        facetas.append((1 << i) | (1 << (5 + (2 * i) % 5)))
        facetas.append((1 << (5 + i)) | (1 << (5 + (i + 2) % 5)))
    return 10, frozenset(_caras_desde_facetas(facetas)), sorted(facetas)


def grafos_control():
    """Grafos con estructura conocida para el defecto de regularidad."""
    salida = {}
    for n in (3, 4, 5, 6, 7):
        salida["ciclo_%d" % n] = _ciclo(n)
    for n in (3, 4, 5):
        salida["completo_%d" % n] = _completo(n)
    salida["camino_4"] = _camino(4)
    salida["camino_6"] = _camino(6)
    salida["estrella_5"] = _estrella(5)
    salida["k33"] = _k33()
    salida["petersen"] = _petersen()
    return {nombre: salida[nombre] for nombre in sorted(salida)}


def analizar_grafo(nombre, n, caras, facetas):
    """H_UNI_76 sobre un grafo: identidad, media, cota y defecto."""
    f = _f_vector(n, caras)
    vertices, aristas, triangulos = f[0], f[1], f[2]
    grados = [0] * n
    for S in _k_simplices(n, caras, 1):
        for v in range(n):
            if (S >> v) & 1:
                grados[v] += 1
    suma_grados_cuadrado = sum(d * d for d in grados)
    ricci = sorted(hf_ricci(n, caras, 1))
    por_arista = [[int(S), int(valor)] for S, valor in ricci]
    total = sum(valor for _, valor in ricci)
    cerrado = 4 * aristas + 9 * triangulos - suma_grados_cuadrado
    media = Fraction(total, aristas) if aristas else Fraction(0)
    cota = Fraction(4) - Fraction(4 * aristas, vertices) if vertices else Fraction(0)
    defecto = cota - media
    regular = len(set(grados)) <= 1
    libre_triangulos = triangulos == 0
    constante = None
    constante_ok = True
    if regular and libre_triangulos and aristas:
        constante = 4 - 2 * grados[0]
        constante_ok = all(valor == constante for _, valor in ricci)
    negativas = sum(1 for _, valor in ricci if valor < 0)
    ceros = sum(1 for _, valor in ricci if valor == 0)
    return {
        "clave": nombre,
        "vertices": vertices,
        "facetas": sorted(int(F) for F in facetas),
        "aristas": aristas,
        "triangulos": triangulos,
        "grados": grados,
        "suma_grados_cuadrado": suma_grados_cuadrado,
        "por_arista": por_arista,
        "total": total,
        "total_cerrado": cerrado,
        "media": _s(media),
        "cota": _s(cota),
        "defecto": _s(defecto),
        "regular": regular,
        "libre_triangulos": libre_triangulos,
        "defecto_nulo": defecto == 0,
        "defecto_no_negativo": defecto >= 0,
        "defecto_cero_sii_regular": (
            (defecto == 0) == regular) if libre_triangulos else True,
        "constante": constante,
        "constante_ok": constante_ok,
        "negativas": negativas,
        "ceros": ceros,
        "fraccion_negativa": _s(Fraction(negativas, aristas)
                                if aristas else Fraction(0)),
        "identidad_ok": total == cerrado,
        "se_cumple": (
            total == cerrado
            and (defecto >= 0 if libre_triangulos else True)
            and (((defecto == 0) == regular) if libre_triangulos else True)
            and constante_ok
        ),
    }


# ---------------------------------------------------------------------------
# Analisis de un testigo completo
# ---------------------------------------------------------------------------

def analizar(nombre, n, caras, facetas):
    """Reune H_UNI_73, H_UNI_74, H_UNI_75 y H_UNI_77 para un testigo."""
    ortogonal = analizar_ortogonal(n, caras)
    hochster = analizar_hochster_dual(n, caras)
    forman = analizar_forman(n, caras)
    sintesis = analizar_sintesis(n, caras)
    return {
        "clave": nombre,
        "vertices": int(n),
        "facetas": sorted(int(F) for F in facetas),
        "f_vector": _f_vector(n, caras),
        "ortogonal": ortogonal,
        "hochster_dual": hochster,
        "forman": forman,
        "sintesis": sintesis,
        "se_cumple": bool(
            ortogonal["se_cumple"]
            and hochster["se_cumple"]
            and forman["se_cumple"]
            and sintesis["se_cumple"]),
    }


def _analisis(testigos):
    salida = {}
    for nombre, (n, caras, facetas) in testigos.items():
        datos = analizar(nombre, n, caras, facetas)
        datos["se_cumple"] = bool(
            datos["ortogonal"]["se_cumple"]
            and datos["hochster_dual"]["se_cumple"]
            and datos["forman"]["se_cumple"]
            and datos["sintesis"]["se_cumple"])
        salida[nombre] = datos
    return salida


def _analisis_grafos(grafos=None):
    grafos = grafos if grafos is not None else grafos_control()
    return {
        nombre: analizar_grafo(nombre, n, caras, facetas)
        for nombre, (n, caras, facetas) in grafos.items()
    }


# ---------------------------------------------------------------------------
# Auditoria exhaustiva (prueba, no recibo a n=5)
# ---------------------------------------------------------------------------

def auditoria_exhaustiva(n_max=4):
    """Las leyes 73-76 sobre todos los complejos propios de ``n <= n_max``."""
    por_n = []
    fallos = []
    total = 0
    for n in range(2, n_max + 1):
        complejos = _complejos_facetas(n)
        propios = 0
        fallos_n = 0
        for facetas in complejos:
            caras = frozenset(_caras_desde_facetas(facetas))
            if ((1 << n) - 1) in caras:
                continue
            propios += 1
            ortogonal = analizar_ortogonal(n, caras)
            forman = analizar_forman(n, caras)
            hochster = analizar_hochster_dual(n, caras)
            sintesis = analizar_sintesis(n, caras)
            ok = (ortogonal["se_cumple"] and forman["se_cumple"]
                  and hochster["se_cumple"] and sintesis["se_cumple"])
            if not ok:
                fallos_n += 1
                if len(fallos) < 10:
                    fallos.append({
                        "n": n,
                        "facetas": list(facetas),
                        "ortogonal": ortogonal["se_cumple"],
                        "hochster": hochster["se_cumple"],
                        "forman": forman["se_cumple"],
                        "sintesis": sintesis["se_cumple"],
                    })
        total += propios
        por_n.append({
            "n": n,
            "complejos": len(complejos),
            "propios": propios,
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
# Leyes H_UNI_73 - H_UNI_78
# ---------------------------------------------------------------------------

def ley_ortogonal(testigos=None):
    """``H_UNI_73``: suma directa ortogonal y traza exacta de ``L_k``."""
    testigos = testigos if testigos is not None else _analisis(testigos())
    detalle = {}
    for nombre, datos in testigos.items():
        ort = datos["ortogonal"]
        detalle[nombre] = {
            "cuadrado_cero": ort["cuadrado_cero"],
            "grados": len(ort["grados"]),
            "se_cumple": ort["se_cumple"],
        }
    return {
        "nombre": "H_UNI_73",
        "detalle": detalle,
        "se_cumple": all(d["se_cumple"] for d in detalle.values()),
        "enunciado": (
            "C_k = im d_{k+1} + im d_k^T + ker L_k es suma directa "
            "ortogonal sobre Q: f_k = r_{k+1} + r_k + beta_k, "
            "rango(L_k) = f_k - beta_k y tr L_k = (k+2) f_{k+1} + "
            "(k+1) f_k para k >= 1, con tr L_0 = 2 f_1."
        ),
    }


def ley_hochster_dual(testigos=None):
    """``H_UNI_74``: Betti del dual via enlaces de ``K``."""
    testigos = testigos if testigos is not None else _analisis(testigos())
    detalle = {}
    for nombre, datos in testigos.items():
        hd = datos["hochster_dual"]
        detalle[nombre] = {
            "Q": hd["campos"]["Q"]["se_cumple"],
            "F2": hd["campos"]["F2"]["se_cumple"],
            "F3": hd["campos"]["F3"]["se_cumple"],
            "se_cumple": hd["se_cumple"],
        }
    return {
        "nombre": "H_UNI_74",
        "detalle": detalle,
        "se_cumple": all(d["se_cumple"] for d in detalle.values()),
        "enunciado": (
            "Para todo cuerpo K en {Q, F_2, F_3}, "
            "beta_{i,j}(R/I_{K*}) = sum_{|W|=j} dim H~_{i-2}"
            "(link_K(V\\W)) para i >= 2; beta_{1,j} cuenta las caras "
            "minimales no faciales del dual y beta_{0,j} = [j = 0]."
        ),
    }


def ley_forman(testigos=None):
    """``H_UNI_75``: suma exacta de la curvatura de Forman por grado."""
    testigos = testigos if testigos is not None else _analisis(testigos())
    detalle = {}
    for nombre, datos in testigos.items():
        forman = datos["forman"]
        detalle[nombre] = {
            "grados": len(forman["grados"]),
            "totales": [grado["total"] for grado in forman["grados"]],
            "se_cumple": forman["se_cumple"],
        }
    return {
        "nombre": "H_UNI_75",
        "detalle": detalle,
        "se_cumple": all(d["se_cumple"] for d in detalle.values()),
        "enunciado": (
            "Con F la curvatura aumentada de Forman, para k >= 1 se tiene "
            "sum_{sigma^k} F(sigma) = 2(k+1) f_k + (k+2)^2 f_{k+1} - "
            "sum_{rho^{k-1}} c_k(rho)^2, y en grado cero "
            "sum_v F(v) = 2f_0 + 4f_1 - f_0^2."
        ),
    }


def ley_sintesis(testigos=None):
    """``H_UNI_77``: torsion de Smith, Eagon-Reiner y Morse discreto."""
    testigos = testigos if testigos is not None else _analisis(testigos())
    detalle = {}
    for nombre, datos in testigos.items():
        sin = datos["sintesis"]
        detalle[nombre] = {
            "torsion": [list(f) for _, f in sin["torsion"]["C"]
                        if f],
            "dualidad_torsion": sin["torsion"]["dualidad_ok"],
            "libre": sin["torsion"]["libre"],
            "cm": {campo: datos_campo["cm"]
                   for campo, datos_campo in sin["campos"].items()},
            "lineal": {campo: datos_campo["lineal"]
                       for campo, datos_campo in sin["campos"].items()},
            "dualidad_campos": all(
                datos_campo["dualidad_ok"]
                for datos_campo in sin["campos"].values()),
            "eagon_reiner": all(
                datos_campo["eagon_reiner_ok"]
                for datos_campo in sin["campos"].values()),
            "uct": all(datos_campo["uct_ok"]
                       for datos_campo in sin["campos"].values()),
            "vector_morse": list(sin["morse"]["vector"]),
            "f2_apretado": sin["morse"]["f2_apretado"],
            "morse_ok": sin["morse"]["se_cumple"],
            "se_cumple": bool(
                sin["se_cumple"] and sin["morse"]["f2_apretado"]),
        }
    return {
        "nombre": "H_UNI_77",
        "detalle": detalle,
        "se_cumple": all(d["se_cumple"] for d in detalle.values()),
        "enunciado": (
            "La dualidad de Alexander transporta los Betti reducidos "
            "(beta~_i(K) = beta~_{n-3-i}(K*)) y la torsion entera "
            "(T_i(K) = T_{n-4-i}(K*)); el criterio de Reisner equivale a "
            "la linealidad de I_{K*} en cada cuerpo (Eagon-Reiner); y el "
            "vector critico de Morse satisface Euler-Forman, las "
            "desigualdades debil y fuerte, y es apretado sobre F_2."
        ),
    }


def ley_regularidad(grafos=None):
    """``H_UNI_76``: media, cota de Cauchy-Schwarz y defecto fraccionario."""
    grafos = grafos if grafos is not None else _analisis_grafos()
    detalle = {}
    for nombre, datos in grafos.items():
        detalle[nombre] = {
            "media": datos["media"],
            "cota": datos["cota"],
            "defecto": datos["defecto"],
            "regular": datos["regular"],
            "defecto_nulo": datos["defecto_nulo"],
            "constante": datos["constante"],
            "se_cumple": datos["se_cumple"],
        }
    return {
        "nombre": "H_UNI_76",
        "detalle": detalle,
        "se_cumple": all(d["se_cumple"] for d in detalle.values()),
        "enunciado": (
            "En un grafo, sum_e F(e) = 4E + 9T - sum_v d_v^2.  Si T = 0, "
            "media(F) <= 4 - 4E/V con igualdad sii el grafo es regular; el "
            "defecto delta = (4 - 4E/V) - media(F) es un racional >= 0, y "
            "para un grafo d-regular libre de triangulos F(e) = 4 - 2d."
        ),
    }


def ley_cierre(bloque, leyes):
    """``H_UNI_78``: cierre aditivo del Bloque 24."""
    sin_float = not contiene_float(bloque)
    sin_rutas = not contiene_ruta_absoluta(bloque)
    corpus_ok = all(
        datos.get("se_cumple") for datos in bloque["testigos"].values()
    ) and all(
        datos.get("se_cumple")
        for datos in bloque["controles_grafos"].values())
    nombres = ("H_UNI_73", "H_UNI_74", "H_UNI_75", "H_UNI_76",
               "H_UNI_77")
    leyes_ok = all(leyes[nombre]["se_cumple"] for nombre in nombres)
    return {
        "nombre": "H_UNI_78",
        "sin_float": sin_float,
        "sin_rutas_absolutas": sin_rutas,
        "corpus_ok": corpus_ok,
        "leyes_ok": leyes_ok,
        "se_cumple": sin_float and sin_rutas and corpus_ok and leyes_ok,
        "enunciado": (
            "El Bloque 24 es aditivo, determinista, sin float ni rutas "
            "absolutas, y las leyes H_UNI_73-H_UNI_77 se cumplen en todo el "
            "corpus propio y en los grafos de control."
        ),
    }


# ---------------------------------------------------------------------------
# Bloque del recibo
# ---------------------------------------------------------------------------

def construir_ortogonal_dual_curvatura():
    """Bloque ``ortogonal_dual_curvatura``, determinista."""
    analisis_testigos = _analisis(testigos())
    analisis_grafos = _analisis_grafos()
    auditoria = auditoria_exhaustiva(4)

    leyes = {
        "H_UNI_73": ley_ortogonal(analisis_testigos),
        "H_UNI_74": ley_hochster_dual(analisis_testigos),
        "H_UNI_75": ley_forman(analisis_testigos),
        "H_UNI_76": ley_regularidad(analisis_grafos),
        "H_UNI_77": ley_sintesis(analisis_testigos),
    }
    bloque = {
        "testigos": analisis_testigos,
        "controles_grafos": analisis_grafos,
        "auditoria_exhaustiva": auditoria,
        "leyes": leyes,
        "todas": False,
        "limites": {
            "ortogonal": (
                "Los rangos y el nucleo se calculan sobre Q con eliminacion "
                "exacta de fracciones; la traza se contrasta con el doble "
                "conteo de entradas no nulas de las matrices de frontera."
            ),
            "dual": (
                "La formula de Alexander-Hochster se comprueba sobre Q, F_2 "
                "y F_3 recorriendo los 2^n subconjuntos W y calculando la "
                "homologia reducida del enlace link_K(V\\W)."
            ),
            "forman": (
                "La curvatura aumentada de Forman se toma del bloque "
                "v0.14.0 y se suma por grado; el cuadrado de las cofaces "
                "c_k(rho)^2 se calcula por doble conteo."
            ),
            "regularidad": (
                "Los grafos de control cubren ciclos, completos, caminos, "
                "estrella, K_{3,3} y Petersen; el defecto se expresa como "
                "fraccion exacta y la cota de Cauchy-Schwarz es tight solo "
                "en los grafos regulares libres de triangulos."
            ),
            "sintesis": (
                "La torsion entera se obtiene de los factores de Smith de "
                "las fronteras; la linealidad de I_{K*} se lee en la tabla "
                "de Hochster del dual y se contrasta con Reisner en Q, F_2 "
                "y F_3; el campo de Morse canonico se audita con Euler, las "
                "desigualdades debil y fuerte y la cota F_2."
            ),
            "aritmetica": (
                "Todo es int, Fraction y homologia sobre Q, F_2 y F_3; cero "
                "float, cero red, cero reloj y cero rutas absolutas."
            ),
        },
        "lectura": (
            "La descomposicion ortogonal muestra que la obstruccion "
            "beta_k es la dimension del espacio armonico de L_k; la "
            "dualidad de Alexander-Hochster la transporta al ideal del "
            "complejo dual via los enlaces; la curvatura de Forman mide "
            "el mismo defecto de regularidad que la cota fraccionaria; y "
            "la sintesis final acopla la torsion de Smith, la bifurcacion "
            "caracteristica de Eagon-Reiner y el vector critico de Morse."
        ),
    }
    leyes["H_UNI_78"] = ley_cierre(bloque, leyes)
    bloque["leyes"] = leyes
    nombres = ("H_UNI_73", "H_UNI_74", "H_UNI_75", "H_UNI_76",
               "H_UNI_77", "H_UNI_78")
    bloque["todas"] = (
        auditoria["se_cumple"]
        and all(leyes[nombre]["se_cumple"] for nombre in nombres)
    )
    return bloque
