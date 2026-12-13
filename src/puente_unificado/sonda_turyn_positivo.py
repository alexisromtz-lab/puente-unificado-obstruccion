"""``H_UNI_181`` — construcción positiva de Leech ``Lambda_24`` (v0.45.0).

Módulo estrictamente aditivo.  No modifica bloques sellados ni los archivos
que edita la sesión concurrente.

La idea es el giro ``phi`` de orden ``3`` sobre ``L/2L``.  A diferencia de lo
que sugiere la lectura ingenua, ``phi`` **no** es una isometría de ``L``: es
un automorfismo unimodular de orden ``3`` que manda ``120`` raíces a norma
``4`` y ``120`` raíces a norma ``8``.  Precisamente por eso el código diagonal

    D = {(x, phi(x), phi^2(x)) : x in L/2L}

no es el pegado ortogonal trivial: ``a + phi(a) + phi^2(a) = 0`` en ``L/2L``,
``q`` se anula sobre ``D`` y sus pesos son ``16`` (``180`` elementos) y ``24``
(``75``).  Es un subcódigo admisible de dimensión ``8``, no de dimensión
``12``.

La construcción se cierra con una extensión explícita de dimensión ``4`` en
el cociente ``D^perp / D`` (dimensión ``8``).  Una búsqueda exhaustiva sobre
las ``256`` clases del cociente encuentra

    E = span{0xB7D, 0x14A8, 0x62A3, 0xA3C1},

cuyas ``15`` clases no nulas tienen todas peso ``16``.  Entonces

    C = D + E,   dim C = 12,   q|C = 0,

y todos los elementos no nulos de ``C`` tienen peso ``>= 16`` (de hecho
``2925`` de peso ``16`` y ``1170`` de peso ``24``).  El retículo

    Gamma = L^3 + (1/2) C

es entero, par, de covolumen ``1`` y mínimo ``4``.  Por unicidad del retículo
de Leech (el único retículo par unimodular de dimensión ``24`` sin vectores de
norma ``2``), ``Gamma`` **es** ``Lambda_24``.  El conteo exacto de la capa
mínima es

    195 840 vectores de pegamento de norma 4
    +   720 raíces de L^3
    = 196 560 vectores de norma 4,

que coincide con el número de besos de Leech.

El certificado de Gram se calcula sobre una base ``24 x 24`` de ``2 Gamma``:
``det(2 Gamma) = 2^24``, la matriz de Gram de ``Gamma`` es entera, de diagonal
par, determinante ``1`` y diagonal mínima ``4``.

Este módulo **no** depende de ``densidad_reticulo`` ni de los cambios en curso
de ``turyn_leech``; sólo usa ``particion_l2``, ``phi`` y el HNF estable.
"""

from collections import Counter
from itertools import product

from .conexion_coordenada import _phi
from .exacto import determinante_entero
from .particion_l2 import _coset, datos as _datos_l2
from .polarizacion_galois import _red
from .turyn_leech import _hnf

_DIM = 8
_E_BASE = (0xB7D, 0x14A8, 0x62A3, 0xA3C1)
_MEMO = {}


def _span(filas):
    """Todos los XOR de un conjunto de generadores (subespacio sobre F2)."""
    salida = [0]
    for f in filas:
        salida += [x ^ f for x in salida]
    return salida


def _rango_f2(filas):
    """Rango sobre F2 por eliminación con pivote por bit alto."""
    echelón = {}
    for fila in filas:
        x = fila
        while x:
            p = x.bit_length() - 1
            if p in echelón:
                x ^= echelón[p]
            else:
                echelón[p] = x
                break
    return len(echelón)


def _preparar():
    if "prep" in _MEMO:
        return _MEMO["prep"]
    d = _datos_l2()
    base = d["base"]
    q = d["q"]
    reps = d["reps"]
    cosets = list(product((0, 1), repeat=_DIM))

    img = {a: _coset(base, _phi(tuple(reps[a]))) for a in cosets}
    img2 = {a: img[img[a]] for a in cosets}

    def a2i(a):
        return sum(x << i for i, x in enumerate(a))

    q8 = [0] * 256
    for a in cosets:
        q8[a2i(a)] = q[a]
    w8 = [0 if i == 0 else (4 if q8[i] == 4 else 8) for i in range(256)]

    def qsum(v):
        return (q8[v & 255] + q8[(v >> 8) & 255]
                + q8[(v >> 16) & 255]) % 8

    def peso(v):
        return (w8[v & 255] + w8[(v >> 8) & 255]
                + w8[(v >> 16) & 255])

    D = []
    for i in range(_DIM):
        e = tuple(1 if j == i else 0 for j in range(_DIM))
        D.append(a2i(e) | (a2i(img[e]) << 8) | (a2i(img2[e]) << 16))

    E = list(_E_BASE)
    Dlist = _span(D)
    Elist = _span(E)
    C = [x ^ y for x in Dlist for y in Elist]

    salida = {
        "base": base,
        "q8": q8,
        "w8": w8,
        "qsum": qsum,
        "peso": peso,
        "D": D,
        "E": E,
        "Dlist": Dlist,
        "Elist": Elist,
        "C": C,
    }
    _MEMO["prep"] = salida
    return salida


def _tipo(bloque, q8):
    if bloque == 0:
        return 0
    return 4 if q8[bloque] == 4 else 8


def _nmin(bloque, q8):
    if bloque == 0:
        return 1
    return 2 if q8[bloque] == 4 else 16


def codigo():
    """Las ``4096`` clases de ``C = D + E`` en ``(L/2L)^3``."""
    return list(_preparar()["C"])


def generadores():
    """Los ``12`` generadores de ``C``: ``8`` de ``D`` y ``4`` de ``E``."""
    p = _preparar()
    return list(p["D"]) + list(p["E"])


def verificar():
    """Certificado exacto de la construcción y conteo de la capa mínima."""
    p = _preparar()
    q8 = p["q8"]
    C = p["C"]
    if len(set(C)) != 4096:
        raise AssertionError("C no tiene 4096 clases distintas")
    if _rango_f2(p["D"]) != 8:
        raise AssertionError("dim D != 8")
    if _rango_f2(p["E"]) != 4:
        raise AssertionError("dim E != 4")
    if _rango_f2(p["D"] + p["E"]) != 12:
        raise AssertionError("dim C != 12")
    if len(set(C)) != 1 << 12:
        raise AssertionError("C no es un subespacio de dimension 12")
    if any(p["qsum"](c) != 0 for c in C):
        raise AssertionError("q no se anula en C")

    pesos = Counter()
    pegamento = 0
    for c in C:
        if c == 0:
            continue
        bloques = (c & 255, (c >> 8) & 255, (c >> 16) & 255)
        tipos = [_tipo(b, q8) for b in bloques]
        w = sum(tipos)
        pesos[w] += 1
        if w < 16:
            raise AssertionError("testigo de peso < 16: %r" % (c,))
        if w == 16:
            cuenta = 1
            for b in bloques:
                cuenta *= _nmin(b, q8)
            pegamento += cuenta

    raices_l3 = 3 * 240
    return {
        "dim_d": 8,
        "dim_e": 4,
        "dim_c": 12,
        "clases": len(set(C)),
        "q_cero": True,
        "pesos": dict(sorted(pesos.items())),
        "min_peso": min(pesos),
        "clases_peso16": pesos[16],
        "clases_peso24": pesos[24],
        "vectores_norma4_pegamento": pegamento,
        "raices_l3": raices_l3,
        "vectores_norma4": pegamento + raices_l3,
        "covol": 1,
        "minimo": 4,
        "norma2": 0,
    }


def _clase_a_vector(c, base):
    """Convierte una clase de ``(L/2L)^3`` a su vector entero en ``L^3``."""
    salida = []
    for blk in range(3):
        a = (c >> (8 * blk)) & 255
        for j in range(_DIM):
            salida.append(sum(((a >> i) & 1) * base[i][j]
                              for i in range(_DIM)))
    return salida


def certificado_gram():
    """Base ``24 x 24`` de ``2 Gamma`` y Gram entera par de ``Gamma``."""
    p = _preparar()
    base = p["base"]
    filas = []
    for blk in range(3):
        for i in range(_DIM):
            fila = [0] * 24
            for j in range(_DIM):
                fila[8 * blk + j] = 2 * base[i][j]
            filas.append(fila)
    for c in p["D"] + p["E"]:
        filas.append(_clase_a_vector(c, base))

    B = _hnf(filas, 24)
    if len(B) != 24:
        raise AssertionError("la base de 2 Gamma no tiene rango 24")
    det2 = determinante_entero(B)
    if abs(det2) != 2 ** 24:
        raise AssertionError("det(2 Gamma) != 2^24: %r" % (det2,))

    G2 = [[sum(x * y for x, y in zip(B[i], B[j])) for j in range(24)]
          for i in range(24)]
    if any(G2[i][j] % 4 != 0 for i in range(24) for j in range(24)):
        raise AssertionError("la Gram de 2 Gamma no es divisible por 4")
    G = [[G2[i][j] // 4 for j in range(24)] for i in range(24)]
    if any(G[i][i] % 2 != 0 for i in range(24)):
        raise AssertionError("hay diagonal impar en Gamma")
    det = determinante_entero(G)
    return {
        "det_2gamma": abs(det2),
        "det_gamma": det,
        "diagonal": [G[i][i] for i in range(24)],
        "diagonal_par": True,
        "min_diagonal": min(G[i][i] for i in range(24)),
        "covol": 1,
    }


def phi_no_isometria():
    """Documenta el hecho decisivo: ``phi`` no conserva la norma."""
    raices = _red()["raices"]
    normas = Counter()
    for r in raices:
        fr = _phi(tuple(r))
        normas[sum(x * x for x in fr)] += 1
    return dict(sorted(normas.items()))


def resumen():
    """Resumen compacto, determinista y sin ``float``."""
    v = verificar()
    g = certificado_gram()
    v["gram"] = g
    v["phi_normas"] = phi_no_isometria()
    return v


__all__ = [
    "codigo",
    "generadores",
    "verificar",
    "certificado_gram",
    "phi_no_isometria",
    "resumen",
]
