"""Código de Golay binario ``G_24`` y obstrucción del pegado directo.

Módulo aditivo de ``v0.45.0``.  No modifica bloques sellados.

``G_24`` se construye como la extensión por paridad del código de residuo
cuadrático de longitud ``23``.  El código resultante es ``[24, 12, 8]``,
autodual, con distribución de pesos

    1 + 759 q^8 + 2576 q^12 + 759 q^16 + q^24.

La conexión con ``particion_l2`` es la siguiente.  Si ``C`` fuera el cociente
``Gamma / L^3`` de un superretículo par de covolumen ``1``, cada palabra no
nula de ``C`` tendría que tener peso ``>= 16`` (peso por bloques ``0/4/8``).
El agrupamiento natural ``3 x 8`` de ``G_24`` **no** cumple ese criterio:
produce ``9`` palabras de peso ``8`` (patrón raíz--cero--raíz) y ``464`` de
peso ``12``.  Más aún, si los tres bloques son un trio de octads de ``G_24``,
cada octad es una palabra soportada en un solo bloque y su peso es ``4`` u
``8``; por tanto ningún pegado alineado con un trio puede usar ``G_24`` como
cociente.  La construcción positiva de ``H_UNI_181`` usa otro código ``C``
(véase ``leech.py``), no ``G_24``.
"""

from .exacto import contiene_float, contiene_ruta_absoluta
from .particion_l2 import (
    distribucion_pesos,
    peso_coset,
    resumen as _resumen_l2,
)

_DIM = 24
_P = 23
_Q = tuple(sorted({pow(i, 2, _P) for i in range(1, _P)}))
_MEMO = {}


def _bit(fila, j):
    return (fila >> j) & 1


def _peso(fila):
    return bin(fila).count("1")


def _rref(rows, n):
    """Base reducida sobre ``F2`` de una lista de enteros de ``n`` bits."""
    pivotes = {}
    for fila in rows:
        x = fila
        while x:
            p = x.bit_length() - 1
            if p in pivotes:
                x ^= pivotes[p]
            else:
                pivotes[p] = x
                break
    # eliminación hacia atrás para una base reducida determinista
    base = [pivotes[p] for p in sorted(pivotes, reverse=True)]
    for i, fila in enumerate(base):
        x = fila
        for j in range(i + 1, len(base)):
            p = base[j].bit_length() - 1
            if (x >> p) & 1:
                x ^= base[j]
        base[i] = x
    return base


def _qr_23():
    """Filas del código QR de longitud ``23`` (12-dimensional, ``d = 7``)."""
    filas = []
    for desplazamiento in range(_P):
        fila = 0
        for j in range(_P):
            if ((j - desplazamiento) % _P) in _Q:
                fila |= 1 << j
        filas.append(fila)
    return _rref(filas, _P)


def _extension_paridad(filas):
    """Añade el bit de paridad en la posición ``23``."""
    salida = []
    for fila in filas:
        paridad = _peso(fila) & 1
        salida.append(fila | (paridad << _P))
    return _rref(salida, _DIM)


def _span(basis):
    """Las ``2^12`` palabras del código, como enteros de ``24`` bits."""
    palabras = [0]
    for fila in basis:
        palabras += [x ^ fila for x in palabras]
    return palabras


def _datos():
    if "datos" in _MEMO:
        return _MEMO["datos"]
    base23 = _qr_23()
    base24 = _extension_paridad(base23)
    if len(base23) != 12 or len(base24) != 12:
        raise AssertionError("G_24 no tiene dimensión 12")
    palabras = _span(base24)
    if len(set(palabras)) != 1 << 12:
        raise AssertionError("las palabras de G_24 no son independientes")
    distribucion = {}
    for c in palabras:
        w = _peso(c)
        distribucion[w] = distribucion.get(w, 0) + 1
    autodual = all(
        (_peso(base24[i] & base24[j]) & 1) == 0
        for i in range(12) for j in range(12)
    ) and all((_peso(c) & 1) == 0 for c in palabras)
    octads = sorted(c for c in palabras if _peso(c) == 8)
    datos = {
        "base23": base23,
        "base24": base24,
        "palabras": palabras,
        "distribucion": dict(sorted(distribucion.items())),
        "autodual": autodual,
        "octads": octads,
        "min_distancia": min(w for w in distribucion if w),
    }
    _MEMO["datos"] = datos
    return datos


def _bloque(bits):
    return tuple((bits >> i) & 1 for i in range(8))


def _peso_palabra(c):
    return (peso_coset(_bloque(c))
            + peso_coset(_bloque(c >> 8))
            + peso_coset(_bloque(c >> 16)))


def agrupamiento_natural():
    """Peso por bloques ``3 x 8`` de ``G_24`` en el orden canónico."""
    if "natural" in _MEMO:
        return _MEMO["natural"]
    d = _datos()
    histograma = {}
    testigos = []
    for c in d["palabras"]:
        if c == 0:
            continue
        w = _peso_palabra(c)
        histograma[w] = histograma.get(w, 0) + 1
        if w == 8:
            testigos.append(c)
    salida = {
        "min_peso": min(histograma),
        "histograma": dict(sorted(histograma.items())),
        "testigos_peso8": list(testigos),
        "clases_peso8": len(testigos),
        "clases_peso12": histograma.get(12, 0),
        "admisible": min(histograma) >= 16,
    }
    _MEMO["natural"] = salida
    return salida


def _formatear_palabra(c):
    return "".join("1" if (c >> j) & 1 else "0" for j in range(24))


def _trio():
    """Un trio explícito de octads disjuntos que cubre las ``24`` posiciones."""
    if "trio" in _MEMO:
        return _MEMO["trio"]
    d = _datos()
    octads = d["octads"]
    conjunto = set(octads)
    completo = (1 << 24) - 1
    trios = []
    for i, a in enumerate(octads):
        if _peso(a) != 8:
            continue
        for b in octads[i + 1:]:
            if a & b:
                continue
            c = completo ^ a ^ b
            if c in conjunto and b < c:
                trios.append((a, b, c))
    if not trios:
        raise AssertionError("G_24 no contiene ningún trio de octads")
    a, b, c = trios[0]
    # Peso del octad dentro de su propio bloque: vector de ocho unos.
    peso_unos = peso_coset((1,) * 8)
    bloques = []
    for nombre, octad in (("O1", a), ("O2", b), ("O3", c)):
        bloques.append({
            "nombre": nombre,
            "palabra": _formatear_palabra(octad),
            "peso_octad": _peso(octad),
            "peso_en_su_bloque": peso_unos,
        })
    salida = {
        "octads": [_formatear_palabra(x) for x in (a, b, c)],
        "bloques": bloques,
        "trios": len(trios),
        "peso_unos": peso_unos,
        "min_peso_alineado": peso_unos,
        "admisible": peso_unos >= 16,
    }
    _MEMO["trio"] = salida
    return salida


def obstruccion():
    """Certificado de que ``G_24`` no puede ser el cociente ``C`` alineado."""
    d = _datos()
    natural = agrupamiento_natural()
    trio = _trio()
    criterio = _resumen_l2()
    distribucion = distribucion_pesos()
    prohibidos = distribucion[4] + distribucion[8] + distribucion[12]
    return {
        "golay": {
            "longitud": 24,
            "dimension": len(d["base24"]),
            "min_distancia": d["min_distancia"],
            "autodual": d["autodual"],
            "distribucion": d["distribucion"],
            "octads": len(d["octads"]),
        },
        "agrupamiento_natural": {
            "min_peso": natural["min_peso"],
            "histograma": natural["histograma"],
            "clases_peso8": natural["clases_peso8"],
            "clases_peso12": natural["clases_peso12"],
            "testigos_peso8": [_formatear_palabra(c)
                               for c in natural["testigos_peso8"]],
            "admisible": natural["admisible"],
        },
        "trio": trio,
        "criterio": {
            "min_peso_requerido": 16,
            "golay_inadmisibles": (natural["clases_peso8"]
                                   + natural["clases_peso12"]),
            "tuplas_inadmisibles": prohibidos,
            "total_cosets": criterio["cosets"],
            "q0": criterio["q0"],
            "q4": criterio["q4"],
        },
        "se_cumple": bool(
            d["autodual"]
            and d["min_distancia"] == 8
            and natural["min_peso"] == 8
            and natural["clases_peso8"] == 9
            and natural["clases_peso12"] == 464
            and not natural["admisible"]
            and trio["peso_unos"] in (4, 8)
            and not trio["admisible"]
        ),
    }


def construir_golay():
    """Bloque aditivo para el recibo (sin ley propia; detalle de H_UNI_181)."""
    bloque = obstruccion()
    bloque["sin_float"] = not contiene_float(bloque)
    bloque["sin_rutas_absolutas"] = not contiene_ruta_absoluta(bloque)
    bloque["limites"] = {
        "longitud": 24,
        "dimension": 12,
        "distancia": 8,
        "octads": len(_datos()["octads"]),
    }
    return bloque


def resumen():
    """Resumen compacto y determinista de la obstrucción."""
    return obstruccion()


__all__ = [
    "agrupamiento_natural",
    "construir_golay",
    "obstruccion",
    "resumen",
]
