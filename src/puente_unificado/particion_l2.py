"""Partición exacta de ``L/2L`` y criterio de pegado par (preparación ``v0.45.0``).

Módulo aditivo para ``v0.45.0``.  No modifica bloques sellados ni entra aún en
el recibo.

Sea ``L`` el retículo de ``v0.44.0`` (``sqrt(2)*E8``, covolumen ``16``) y
``q(x) = ||x||_L**2 mod 8``.  Como ``L`` es 2-par, ``q`` está bien definida en
``L/2L`` y toma sólo los valores ``0`` y ``4``.  La partición exacta es:

* ``q = 0``: **136** cosets.  El cero (norma ``0``) y **135** cosets cuyo
  mínimo es ``8`` (las ``2160`` sumas de dos raíces ortogonales, ``16`` por
  coset).
* ``q = 4``: **120** cosets, todos de raíces.  Las ``240`` raíces forman
  ``120`` parejas ``{r, -r}``, y ``r - (-r) = 2r in 2L``: cada pareja es un
  solo coset.  Por eso no son ``240`` cosets.

En total ``1 + 135 + 120 = 256 = |L/2L| = 2**8``.

La forma ``b(x, y) = <x, y>_L / 2 mod 2`` es bilineal, no degenerada (rango
``8``), y ``q`` es su refinamiento cuadrático:

    q(x + y) = q(x) + q(y) + 4*b(x, y)   (mod 8).

**Criterio de pegado par.**  Si ``Gamma`` es un retículo par con
``L**3 subset Gamma`` e índice ``2**12``, entonces ``C = Gamma / L**3`` es un
subespacio de dimensión ``12`` de ``V = (L/2L)**3`` que es totalmente
isótropo para ``b`` y totalmente singular para ``q`` (``q|C = 0``).  El peso
de un coset es ``w(0)=0``, ``w(raiz)=4``, ``w(marco)=8``; el mínimo de
``Gamma`` es ``min_{c in C, c != 0} (w(c1)+w(c2)+w(c3)) / 4``.  Para
``min(Gamma) >= 4`` hace falta que todo ``c != 0`` de ``C`` tenga peso
``>= 16``.  Son inadmisibles, por tanto, los cosets de peso ``4``, ``8`` o
``12``: una coordenada sola, dos raíces, raíz más marco, o tres raíces.

Este módulo **no** afirma que tal ``C`` no exista; construirla o refutarla es
el paso siguiente de ``v0.45.0``.  Lo que fija es la partición y el criterio
exacto que cualquier pegado mod ``2`` debe cumplir.
"""

from collections import Counter
from itertools import product
from math import factorial

from .exacto import (
    contiene_float,
    contiene_ruta_absoluta,
    determinante_entero,
)
from .polarizacion_galois import _red
from .turyn_leech import _coords, _hnf

_DIM = 8
_MOD = 8
_MEMO = {}


def _base():
    return _hnf(_red()["raices"])


def _rep(base, a):
    return [sum(a[i] * base[i][j] for i in range(_DIM)) for j in range(_DIM)]


def _coset(base, v):
    c = _coords(base, list(v))
    if c is None or any(x.denominator != 1 for x in c):
        raise ValueError("vector fuera de L")
    return tuple(int(x) % 2 for x in c)


def _norma2(v):
    return sum(x * x for x in v)


def _punto(u, v):
    return sum(x * y for x, y in zip(u, v))


def datos():
    """Estructura completa de ``L/2L``: ``q``, representantes y cosets."""
    if "datos" in _MEMO:
        return _MEMO["datos"]
    base = _base()
    q = {}
    reps = {}
    for a in product((0, 1), repeat=_DIM):
        r = _rep(base, a)
        reps[a] = r
        q[a] = _norma2(r) % _MOD

    raices = _red()["raices"]
    cos_de_raiz = {tuple(r): _coset(base, r) for r in raices}
    cos_raices = set(cos_de_raiz.values())

    vec8 = set()
    cos8 = set()
    for r in raices:
        cr = cos_de_raiz[tuple(r)]
        for s in raices:
            if _punto(r, s) == 0:
                v = tuple(r[j] + s[j] for j in range(_DIM))
                if _norma2(v) != 8:
                    raise AssertionError("suma de raices ortogonales no da 8")
                vec8.add(v)
                cs = cos_de_raiz[tuple(s)]
                cos8.add(tuple(x ^ y for x, y in zip(cr, cs)))

    cero = (0,) * _DIM
    salida = {
        "base": base,
        "det_l": determinante_entero(base),
        "q": q,
        "reps": reps,
        "raices": raices,
        "cos_raices": cos_raices,
        "vec8": vec8,
        "cos8": cos8,
        "cero": cero,
    }
    _MEMO["datos"] = salida
    return salida


def resumen():
    """Conteos exactos y comprobaciones de la partición."""
    d = datos()
    q0 = {a for a, v in d["q"].items() if v == 0}
    q4 = {a for a, v in d["q"].items() if v == 4}
    return {
        "dim": _DIM,
        "cosets": len(d["q"]),
        "q0": len(q0),
        "q4": len(q4),
        "cero": 1,
        "raices_vectores": len(d["raices"]),
        "raices_cosets": len(d["cos_raices"]),
        "norma8_vectores": len(d["vec8"]),
        "norma8_cosets": len(d["cos8"]),
        "q0_cero_mas_norma8": q0 == (d["cos8"] | {d["cero"]}),
        "q4_raices": q4 == d["cos_raices"],
        "solapamiento_raices_norma8": len(d["cos_raices"] & d["cos8"]),
        "det_l": d["det_l"],
    }


def matriz_bilineal():
    """Matriz ``8x8`` de ``b(e_i, e_j) = <base_i, base_j>/2 mod 2``."""
    d = datos()
    base = d["base"]
    return [[(_punto(base[i], base[j]) // 2) % 2 for j in range(_DIM)]
            for i in range(_DIM)]


def rango_f2(matriz):
    """Rango sobre ``F2`` por eliminación gaussiana exacta."""
    filas = [list(map(lambda x: x % 2, fila)) for fila in matriz]
    rango = 0
    columnas = len(filas[0]) if filas else 0
    for col in range(columnas):
        piv = next((i for i in range(rango, len(filas)) if filas[i][col]),
                   None)
        if piv is None:
            continue
        filas[rango], filas[piv] = filas[piv], filas[rango]
        for i in range(len(filas)):
            if i != rango and filas[i][col]:
                filas[i] = [x ^ y for x, y in zip(filas[i], filas[rango])]
        rango += 1
    return rango


def _b(a, ap, matriz):
    return sum(a[i] * ap[j] * matriz[i][j]
               for i in range(_DIM) for j in range(_DIM)) % 2


def refinamiento_cuadratico():
    """Comprueba ``q(a+a') = q(a)+q(a')+4b(a,a') mod 8`` en todo ``L/2L``."""
    d = datos()
    m = matriz_bilineal()
    for a in product((0, 1), repeat=_DIM):
        for ap in product((0, 1), repeat=_DIM):
            suma = tuple(x ^ y for x, y in zip(a, ap))
            if (d["q"][suma] - d["q"][a] - d["q"][ap]
                    - 4 * _b(a, ap, m)) % _MOD != 0:
                return False
    return True


def peso_coset(a):
    """Peso de un coset: ``0``, ``4`` (raíz) u ``8`` (marco)."""
    d = datos()
    a = tuple(a)
    if a == d["cero"]:
        return 0
    if a in d["cos_raices"]:
        return 4
    if a in d["cos8"]:
        return 8
    raise ValueError("coset sin clasificar: %r" % (a,))


def peso_tupla(c):
    """Peso de ``(c1, c2, c3)`` en ``(L/2L)**3``."""
    if len(c) != 3:
        raise ValueError("se esperan tres coordenadas")
    return sum(peso_coset(x) for x in c)


def admisible(c):
    """``True`` para el cero o para un coset de peso ``>= 16``.

    El cero siempre pertenece a un subespacio; la condición de mínimo se
    aplica a los elementos no nulos.
    """
    peso = peso_tupla(c)
    return peso == 0 or peso >= 16


def distribucion_pesos():
    """Conteo combinatorio de las ``2**24`` tuplas por peso."""
    d = datos()
    marcos = len(d["cos8"])
    raices = len(d["cos_raices"])
    cero = 1
    pesos = Counter()
    for r in range(4):
        for f in range(4 - r):
            z = 3 - r - f
            peso = 4 * r + 8 * f
            mult = factorial(3) // (
                factorial(r) * factorial(f) * factorial(z))
            pesos[peso] += mult * (raices ** r) * (marcos ** f) * (cero ** z)
    return dict(sorted(pesos.items()))


def construir_particion_l2():
    """Bloque aditivo ``v0.45.0`` con la ley ``H_UNI_180``.

    Certifica la partición exacta ``1 + 135 + 120 = 256`` de ``L/2L``, la
    forma bilineal de rango ``8``, el refinamiento cuadrático y el criterio
    de pegado ``min w(c) >= 16`` para el superretículo par de índice
    ``2**12``.
    """
    r = resumen()
    dist = distribucion_pesos()
    m = matriz_bilineal()
    ley = {
        "nombre": "H_UNI_180",
        "identificacion": (
            "L/2L se parte en 1 cero + 135 marcos (peso 8) + 120 raíces "
            "(peso 4); b tiene rango 8 y q(x+y)=q(x)+q(y)+4b(x,y); un "
            "superretículo par de índice 2**12 exige min w(c) >= 16"),
        "detalle": {
            "resumen": r,
            "distribucion": dist,
            "matriz_bilineal": m,
            "rango_bilineal": rango_f2(m),
            "refinamiento": refinamiento_cuadratico(),
            "inadmisibles": dist[4] + dist[8] + dist[12],
            "admisibles": (dist[0] + dist[16] + dist[20] + dist[24]),
            "total": sum(dist.values()),
        },
        "se_cumple": bool(
            r["cosets"] == 256
            and r["q0"] == 136
            and r["q4"] == 120
            and r["raices_vectores"] == 240
            and r["raices_cosets"] == 120
            and r["norma8_vectores"] == 2160
            and r["norma8_cosets"] == 135
            and r["q0_cero_mas_norma8"] is True
            and r["q4_raices"] is True
            and r["solapamiento_raices_norma8"] == 0
            and r["det_l"] == 16
            and rango_f2(m) == 8
            and refinamiento_cuadratico() is True
            and sum(dist.values()) == 2 ** 24
            and dist[4] + dist[8] + dist[12] == 1869165
            and dist[0] + dist[16] + dist[20] + dist[24]
            == 2 ** 24 - 1869165
        ),
    }
    leyes = {"H_UNI_180": ley}
    bloque = {
        "resumen": r,
        "distribucion": dist,
        "leyes": leyes,
        "todas": all(x["se_cumple"] for x in leyes.values()),
        "limites": {
            "dimension": _DIM,
            "cosets": 256,
            "q0": 136,
            "q4": 120,
            "marcos": 135,
            "raices_cosets": 120,
            "leyes": 1,
        },
    }
    bloque["sin_float"] = not contiene_float(bloque)
    bloque["sin_rutas_absolutas"] = not contiene_ruta_absoluta(bloque)
    return bloque


__all__ = [
    "construir_particion_l2",
    "datos",
    "resumen",
    "matriz_bilineal",
    "rango_f2",
    "refinamiento_cuadratico",
    "peso_coset",
    "peso_tupla",
    "admisible",
    "distribucion_pesos",
]
