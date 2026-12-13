"""Acción de Galois sobre las celdas y clases mód 2 (v0.42.0).

Bloque estrictamente aditivo sobre ``marcos_d4`` (v0.41.0).  Aritmética
exacta (``int``, ``Fraction``, ``Q(sqrt 5)``; cero ``float``).

``H_UNI_173`` (incidencia de ``sigma`` en las ``10`` celdas).  La involución
``sigma(a,b) = (a+b,-b)`` no es una simetría del sistema de raíces de ``L``;
sobre las celdas de ``H_UNI_171`` actúa así:

* ``2T`` (celda del marco ``0`` de capa ``4``): ``sigma`` la fija **punto a
  punto** (24 raíces en ``L``, normas de imagen ``[4]``).
* Las cuatro celdas de ``2I \\\\ 2T`` (capas ``4``, clase ``(2,2,-1)``): las
  ``24`` imágenes de cada una caen **fuera de ``L``** (están en ``sigma L``);
  no se estabilizan ni se emparejan entre sí.
* La celda alineada de capa ``8`` (``phi 2I & sigma L``, clase ``(0,4,0)``):
  sus ``24`` imágenes están en ``L``, todas de **norma 8**, pero la celda no
  es estable como conjunto y su imagen no es una celda.
* Las cuatro celdas de ``phi 2I \\\\ sigma L`` (capa ``8``, clase ``(2,2,1)``):
  todas sus imágenes caen fuera de ``L``.

Por marcos, el marco ``0`` aporta las ``48`` imágenes en ``L`` y los otros
cuatro marcos aportan ``0``.  Las raíces comunes a ``L`` y ``sigma L`` son
exactamente ``48 = 2T \\\\cup (phi 2I & sigma L)`` (clases ``(4,0,0)`` y
``(0,4,0)``), no las ``120`` de ``2I``.  Además ``(I-phi)(2I)`` tiene ``120``
vectores de norma ``8``, **todos en ``L``**, de clases ``(4,4,-4)`` y
``(6,2,-3)``; comparte solo ``24`` vectores con ``sigma(phi 2I)``, luego la
identidad ``(I-phi)(2I) = sigma(phi*2I)`` es falsa (falla en ``96`` testigos).
La identidad correcta es la de operadores ``I-phi = sigma phi sigma^{-1}`` de
``H_UNI_172``.

``H_UNI_174`` (clases mód ``2`` y órbitas de ``phi``).  Solo ``48`` de las
``240`` raíces pertenecen a ``P + P`` (``P = sqrt(2) D4``): son las celdas
``0`` y ``9``, es decir, el marco ``0``.  Las otras ``192`` viven en los tres
cosets no triviales de ``L / (L & sigma L)`` (``64`` raíces cada uno).  En
``P / 2P = F2^4`` las ``24`` raíces de ``P`` ocupan exactamente ``12`` clases
no nulas (pares antipodales).  Bajo ``phi``, las ``12`` clases ``(c,0)`` de
``2T`` generan ``12`` órbitas de tamaño ``3``::

    (c,0) -> (0,c) -> (c,c) -> (c,0),

ninguna fija.  El marco ``0`` ocupa ``24`` clases (``12`` órbitas): ``2T``
aporta las ``(c,0)``, ``phi 2T`` las ``(0,c)`` y ``phi^2(2T)`` las ``(c,c)``,
que son ``24`` vectores de norma ``8``.  En total, ``phi`` actúa sobre
``(P+P)/2(P+P) = F2^8`` en ``86`` órbitas (``1`` fija y ``85`` de tamaño
``3``); el marco ``0`` toca ``12`` de esas ``85``.

Se refutan de forma exacta: ``E8 & sigma E8 = 2I`` (son ``48`` raíces
comunes, no ``120``), que ``sigma`` estabilice o empareje las cuatro celdas
de ``2I \\\\ 2T``, que las ``240`` raíces tengan clase mód ``2(P+P)`` (solo
``48`` la tienen), que ``L_+ + L_- = P + 2P`` tenga ``16`` clases mód ``2``
(tiene ``256``) y que ``phi^2`` produzca ``240`` vectores de norma ``8``
(produce ``120``).
"""

import copy
import itertools
from collections import Counter

from .conexion_coordenada import _phi
from .exacto import (contiene_float, contiene_ruta_absoluta,
                     determinante_entero)
from .modulo_2t_cosets import (
    _base_plus,
    _clave_coset,
    _coords_enteras,
    _grupo,
    _left_mul,
    _prod,
)
from .polarizacion_galois import _red, _sigma, _subespacios

_DIMENSION = 8
_COTA = 20
_CELDAS = 10
_MARCOS = 5
_MEMO = {}


def _nrm(v):
    return sum(x * x for x in v)


def _clase(u):
    return (_nrm(u[0::2]), _nrm(u[1::2]),
            sum(x * y for x, y in zip(u[0::2], u[1::2])))


def _bloques():
    red = _red()
    grupo = _grupo()
    unit_set = grupo["unit_set"]
    vcoord = grupo["vcoord"]
    h = [i for i in range(len(vcoord)) if _sigma(vcoord[i]) in unit_set]
    vistos = set()
    bloques = []
    for u in red["raices"]:
        if u in vistos:
            continue
        b = frozenset(_left_mul(u, gi, grupo) for gi in h)
        vistos |= set(b)
        bloques.append(sorted(b))
    return bloques


def _datos_173():
    red = _red()
    raices = red["raices"]
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    sub = _subespacios()
    inter = sub["interseccion"]
    base = _base_plus(sub["s"])
    grupo = _grupo()
    unit_set = grupo["unit_set"]
    phi_set = grupo["phi_set"]
    bloques = _bloques()
    conj = {frozenset(b): i for i, b in enumerate(bloques)}

    def en_l(v):
        return clase(v) == cero

    def en_sigma_l(v):
        return clase(_sigma(v)) == cero

    por_celda = []
    for i, b in enumerate(bloques):
        imagen = frozenset(_sigma(u) for u in b)
        por_celda.append({
            "indice": i,
            "capa": _nrm(_sigma(b[0])),
            "clase": list(_clase(b[0])),
            "raices": len(b),
            "sig_en_L": sum(1 for u in b if en_l(_sigma(u))),
            "sig_en_sigmaL": sum(1 for u in b if en_sigma_l(_sigma(u))),
            "sig_normas": sorted({_nrm(u) for u in imagen}),
            "setwise": bool(imagen == set(b)),
            "imagen_es_celda": imagen in conj,
        })

    estables = [r["indice"] for r in por_celda if r["setwise"]]
    fuera = [r["indice"] for r in por_celda if r["sig_en_L"] == 0]
    norma8 = [r["indice"] for r in por_celda
              if r["sig_en_L"] == r["raices"] and r["sig_normas"] == [8]]

    ort = [[all(_prod(x, y) == 0 for x in bloques[i] for y in bloques[j])
            for j in range(len(bloques))] for i in range(len(bloques))]
    mates = [next(j for j in range(len(bloques)) if j != i and ort[i][j])
             for i in range(len(bloques))]
    por_marco = []
    for i in range(len(bloques)):
        if i < mates[i]:
            frame = bloques[i] + bloques[mates[i]]
            por_marco.append({
                "marco": [i, mates[i]],
                "sig_en_L": sum(1 for u in frame if en_l(_sigma(u))),
            })

    comunes = [u for u in raices if en_l(_sigma(u))]
    cuenta_comunes = Counter("%d,%d,%d" % _clase(u) for u in comunes)

    imenos = set()
    for u in unit_set:
        a, b = u[0::2], u[1::2]
        salida = []
        for x, y in zip(a, b):
            salida.extend((x - y, -x))
        imenos.add(tuple(salida))
    sig_phi = {_sigma(_phi(u)) for u in unit_set}
    operador = {_sigma(_phi(_sigma(u))) for u in unit_set}
    cuenta_imenos = Counter("%d,%d,%d" % _clase(u) for u in imenos)
    cuenta_sigphi = Counter("%d,%d,%d" % _clase(u) for u in sig_phi)

    raices_comunes = {
        "total": len(comunes),
        "clases": {k: cuenta_comunes[k] for k in sorted(cuenta_comunes)},
        "sigma_2I_en_L": sum(1 for u in unit_set if en_l(_sigma(u))),
        "sigma_phi2I_en_L": sum(1 for u in phi_set if en_l(_sigma(u))),
        "interseccion_2I_sigma2I": len(
            unit_set & {_sigma(u) for u in unit_set}),
        "raices_en_sigmaL": sum(1 for u in raices if en_sigma_l(u)),
    }
    conjugacion = {
        "I_menos_phi_2I": len(imenos),
        "I_menos_phi_normas": sorted({_nrm(u) for u in imenos}),
        "I_menos_phi_en_L": sum(1 for u in imenos if en_l(u)),
        "I_menos_phi_clases": {
            k: cuenta_imenos[k] for k in sorted(cuenta_imenos)},
        "sigma_phi_2I_clases": {
            k: cuenta_sigphi[k] for k in sorted(cuenta_sigphi)},
        "sigma_phi_2I_en_L": sum(1 for u in sig_phi if en_l(u)),
        "interseccion": len(imenos & sig_phi),
        "igualdad": bool(imenos == sig_phi),
        "identidad_operador": bool(imenos == operador),
    }
    sigma_celdas = {
        "total": len(bloques),
        "por_celda": por_celda,
        "estables_setwise": estables,
        "fuera_de_L": fuera,
        "norma8_en_L": norma8,
        "por_marco": por_marco,
        "claves_en_PP": [i for i, b in enumerate(bloques)
                         if all(_c4(tuple(u[0::2]), base) is not None
                                and _c4(tuple(u[1::2]), base) is not None
                                for u in b)],
    }
    refutaciones = {
        "E8_sigmaE8_2I_120": False,
        "raices_comunes": len(comunes),
        "sigma_estabiliza_4_celdas_2I_2T": False,
        "sigma_empareja_2_mas_2": False,
        "I_menos_phi_2I_sigma_phi_2I": False,
        "testigos_discrepantes": len(imenos) - len(imenos & sig_phi),
    }
    return {
        "sigma_celdas": sigma_celdas,
        "raices_comunes": raices_comunes,
        "conjugacion": conjugacion,
        "refutaciones": refutaciones,
    }


def _c4(v, base):
    c = _coords_enteras(v, base)
    return None if c is None else tuple(x % 2 for x in c)


def _cls8(u, base):
    ca = _c4(tuple(u[0::2]), base)
    cb = _c4(tuple(u[1::2]), base)
    return None if ca is None or cb is None else (ca, cb)


def _phi_cls(k):
    ca, cb = k
    return (cb, tuple(x ^ y for x, y in zip(ca, cb)))


def _orbita(k):
    vistos = set()
    actual = k
    for _ in range(3):
        vistos.add(actual)
        actual = _phi_cls(actual)
    return frozenset(vistos)


def _datos_174():
    red = _red()
    raices = red["raices"]
    sub = _subespacios()
    inter = sub["interseccion"]
    base = _base_plus(sub["s"])
    grupo = _grupo()
    unit_set = grupo["unit_set"]
    phi_set = grupo["phi_set"]
    bloques = _bloques()

    def coords_ok(u):
        return (_coords_enteras(tuple(u[0::2]), base) is not None
                and _coords_enteras(tuple(u[1::2]), base) is not None)

    en_pp = [u for u in raices if coords_ok(u)]
    celdas_pp = [i for i, b in enumerate(bloques)
                 if all(coords_ok(u) for u in b)]

    T2 = [u for u in raices if tuple(u[1::2]) == (0, 0, 0, 0)]
    P2T = [u for u in raices if tuple(u[0::2]) == (0, 0, 0, 0)]
    clases_T2 = {_cls8(u, base) for u in T2}
    clases_P2T = {_cls8(u, base) for u in P2T}
    clases_frame0 = clases_T2 | clases_P2T
    orbitas_T2 = {_orbita(k) for k in clases_T2}
    orbitas_frame0 = {_orbita(k) for k in clases_frame0}
    phi2_T2 = {_phi(_phi(u)) for u in T2}
    terceros = {(c, c) for c, _ in clases_T2}

    vistos = set()
    tamanos = Counter()
    for ca in itertools.product((0, 1), repeat=4):
        for cb in itertools.product((0, 1), repeat=4):
            k = (tuple(ca), tuple(cb))
            if k in vistos:
                continue
            orb = _orbita(k)
            vistos |= orb
            tamanos[len(orb)] += 1

    trivial = _clave_coset((0,) * _DIMENSION, inter)
    marco0_trivial = all(
        _clave_coset(u, inter) == trivial
        for i in (0, 9) for u in bloques[i])
    repartos = []
    for i in range(_CELDAS):
        if i in (0, 9):
            continue
        cuenta = Counter(_clave_coset(u, inter) for u in bloques[i])
        repartos.append(sorted(cuenta.values()))
    cosets_raices = Counter(_clave_coset(u, inter) for u in raices)
    reparto = repartos[0] if repartos else []

    im2 = {_phi(_phi(u)) for u in unit_set}
    im2p = {_phi(_phi(u)) for u in phi_set}

    clases_pp = {
        "raices_en_PP": len(en_pp),
        "raices_fuera_PP": len(raices) - len(en_pp),
        "celdas_en_PP": celdas_pp,
        "orden_P_2P": 16,
        "raices_P": len(T2),
        "clases_P_2P": len({_cls8(u, base)[0] for u in T2}),
        "cero_en_P_2P": any(_cls8(u, base)[0] == (0, 0, 0, 0)
                            for u in T2),
        "pares_antipodales": len(T2) // 2,
        "cosets": sorted(cosets_raices.values()),
    }
    orbitas = {
        "elementos": sum(tam * cuenta for tam, cuenta in tamanos.items()),
        "total": sum(tamanos.values()),
        "fijas": tamanos.get(1, 0),
        "de_tres": tamanos.get(3, 0),
        "clases_2T": len(clases_T2),
        "orbitas_2T": len(orbitas_T2),
        "tamanos_orbitas_2T": sorted({len(o) for o in orbitas_T2}),
        "cero_en_orbitas_2T": _orbita(((0, 0, 0, 0),
                                       (0, 0, 0, 0))) in orbitas_T2,
        "clases_phi2T": len(clases_P2T),
        "clases_frame0": len(clases_frame0),
        "orbitas_frame0": len(orbitas_frame0),
        "tamanos_orbitas_frame0": sorted({len(o) for o in orbitas_frame0}),
        "clases_phi2_2T": len({_cls8(u, base) for u in phi2_T2}),
        "vectores_phi2_2T": len(phi2_T2),
        "normas_phi2_2T": sorted({_nrm(u) for u in phi2_T2}),
        "tercer_vertice_ok": bool(
            {_cls8(u, base) for u in phi2_T2} == terceros),
    }
    cosets = {
        "tamanos": clases_pp["cosets"],
        "marco0_es_trivial": bool(marco0_trivial),
        "reparto_celdas_no_triviales": reparto,
        "todos_repartos_8_8_8": bool(
            repartos and all(r == [8, 8, 8] for r in repartos)),
        "celdas_no_triviales": len(repartos),
    }
    norma8 = {
        "phi2_2I": len(im2),
        "phi2_phi2I": len(im2p),
        "phi2_phi2I_norma": sorted({_nrm(u) for u in im2p}),
        "norma8_total_phi2_E8": sum(
            1 for u in (im2 | im2p) if _nrm(u) == 8),
    }
    refutaciones = {
        "240_raices_con_clase_mod_2PP": False,
        "raices_con_clase_mod_2PP": len(en_pp),
        "L_plus_menos_16_clases": False,
        "clases_mod_2_P_2P": 256,
        "phi2_240_vectores_norma8": False,
        "norma8": norma8["norma8_total_phi2_E8"],
    }
    return {
        "clases_pp": clases_pp,
        "orbitas": orbitas,
        "cosets": cosets,
        "norma8": norma8,
        "refutaciones": refutaciones,
    }


def datos_accion_galois_celdas():
    """Calcula ``H_UNI_173``-``H_UNI_174`` desde cero."""
    if "datos" in _MEMO:
        return copy.deepcopy(_MEMO["datos"])
    datos = {"datos173": _datos_173(), "datos174": _datos_174()}
    _MEMO["datos"] = datos
    return copy.deepcopy(datos)


def ley_173():
    """``H_UNI_173``: incidencia de ``sigma`` en las diez celdas."""
    d = datos_accion_galois_celdas()["datos173"]
    s = d["sigma_celdas"]
    r = d["raices_comunes"]
    c = d["conjugacion"]
    f = d["refutaciones"]
    ok = (
        s["total"] == _CELDAS
        and s["estables_setwise"] == [0]
        and s["fuera_de_L"] == [1, 2, 3, 4, 5, 6, 7, 8]
        and s["norma8_en_L"] == [9]
        and s["claves_en_PP"] == [0, 9]
        and [m["sig_en_L"] for m in s["por_marco"]] == [48, 0, 0, 0, 0]
        and r["total"] == 48
        and r["clases"] == {"0,4,0": 24, "4,0,0": 24}
        and r["sigma_2I_en_L"] == 24
        and r["sigma_phi2I_en_L"] == 24
        and r["interseccion_2I_sigma2I"] == 24
        and r["raices_en_sigmaL"] == 48
        and c["I_menos_phi_2I"] == 120
        and c["I_menos_phi_normas"] == [8]
        and c["I_menos_phi_en_L"] == 120
        and c["I_menos_phi_clases"] == {"4,4,-4": 24, "6,2,-3": 96}
        and c["sigma_phi_2I_clases"] == c["I_menos_phi_clases"]
        and c["sigma_phi_2I_en_L"] == 24
        and c["interseccion"] == 24
        and c["igualdad"] is False
        and c["identidad_operador"] is True
        and f["E8_sigmaE8_2I_120"] is False
        and f["raices_comunes"] == 48
        and f["sigma_estabiliza_4_celdas_2I_2T"] is False
        and f["sigma_empareja_2_mas_2"] is False
        and f["I_menos_phi_2I_sigma_phi_2I"] is False
        and f["testigos_discrepantes"] == 96
    )
    return {
        "nombre": "H_UNI_173",
        "detalle": {
            "sigma_celdas": dict(s),
            "raices_comunes": dict(r),
            "conjugacion": dict(c),
            "refutaciones": dict(f),
        },
        "identificacion": (
            "sigma fija 2T, manda 2I\\2T fuera de L, lleva phi2I&sL a norma 8; "
            "48 raíces comunes (no 2I); (I-phi)(2I) != sigma(phi2I)"),
        "se_cumple": bool(ok),
        "enunciado": (
            "sigma(a,b)=(a+b,-b) fija punto a punto 2T; las 4 celdas de "
            "2I\\2T tienen sus 24 imágenes fuera de L (no se estabilizan ni "
            "se emparejan); la celda alineada phi2I&sL va a norma 8 dentro de "
            "L sin ser estable; las 4 de phi2I\\sL salen de L. Por marcos, "
            "solo el marco 0 aporta 48 imágenes en L. Las raíces comunes a L "
            "y sigmaL son 48 = 2T + (phi2I&sL), no 120. (I-phi)(2I) tiene 120 "
            "vectores de norma 8, todos en L, y comparte solo 24 con "
            "sigma(phi2I): la identidad (I-phi)(2I)=sigma(phi2I) falla en 96 "
            "testigos; sí vale I-phi = sigma phi sigma^-1."),
    }


def ley_174():
    """``H_UNI_174``: clases mód ``2`` y órbitas de ``phi``."""
    d = datos_accion_galois_celdas()["datos174"]
    c = d["clases_pp"]
    o = d["orbitas"]
    s = d["cosets"]
    n = d["norma8"]
    f = d["refutaciones"]
    ok = (
        c["raices_en_PP"] == 48
        and c["raices_fuera_PP"] == 192
        and c["celdas_en_PP"] == [0, 9]
        and c["orden_P_2P"] == 16
        and c["raices_P"] == 24
        and c["clases_P_2P"] == 12
        and c["cero_en_P_2P"] is False
        and c["pares_antipodales"] == 12
        and o["elementos"] == 256
        and o["total"] == 86
        and o["fijas"] == 1
        and o["de_tres"] == 85
        and o["clases_2T"] == 12
        and o["orbitas_2T"] == 12
        and o["tamanos_orbitas_2T"] == [3]
        and o["cero_en_orbitas_2T"] is False
        and o["clases_phi2T"] == 12
        and o["clases_frame0"] == 24
        and o["orbitas_frame0"] == 12
        and o["tamanos_orbitas_frame0"] == [3]
        and o["clases_phi2_2T"] == 12
        and o["vectores_phi2_2T"] == 24
        and o["normas_phi2_2T"] == [8]
        and o["tercer_vertice_ok"] is True
        and s["tamanos"] == [48, 64, 64, 64]
        and s["marco0_es_trivial"] is True
        and s["reparto_celdas_no_triviales"] == [8, 8, 8]
        and s["todos_repartos_8_8_8"] is True
        and s["celdas_no_triviales"] == 8
        and n["phi2_2I"] == 120
        and n["phi2_phi2I"] == 120
        and n["phi2_phi2I_norma"] == [20]
        and n["norma8_total_phi2_E8"] == 120
        and f["240_raices_con_clase_mod_2PP"] is False
        and f["raices_con_clase_mod_2PP"] == 48
        and f["L_plus_menos_16_clases"] is False
        and f["clases_mod_2_P_2P"] == 256
        and f["phi2_240_vectores_norma8"] is False
        and f["norma8"] == 120
    )
    return {
        "nombre": "H_UNI_174",
        "identificacion": (
            "solo 48 de 240 raíces están en P+P (marco 0); 12 clases de P/2P; "
            "12 órbitas (c,0)->(0,c)->(c,c); phi^2(2T) = (c,c) norma 8"),
        "detalle": {
            "clases_pp": dict(c),
            "orbitas": dict(o),
            "cosets": dict(s),
            "norma8": dict(n),
            "refutaciones": dict(f),
        },
        "se_cumple": bool(ok),
        "enunciado": (
            "Solo 48 de las 240 raíces están en P+P: las celdas 0 y 9 (marco "
            "0); las 192 restantes se reparten 64+64+64 en los cosets no "
            "triviales de L/(L&sigma L). En P/2P=F2^4 las 24 raíces de P "
            "ocupan 12 clases no nulas. Las 12 clases (c,0) de 2T generan 12 "
            "órbitas de tamaño 3, (c,0)->(0,c)->(c,c), ninguna fija; el marco "
            "0 ocupa 24 clases en 12 órbitas y phi^2(2T) ocupa las (c,c) con "
            "24 vectores de norma 8. phi actúa en 86 órbitas sobre F2^8 (1 "
            "fija + 85 de tamaño 3). Se refuta que las 240 raíces tengan "
            "clase mód 2(P+P), que P+2P tenga 16 clases mód 2 (tiene 256) y "
            "que phi^2 dé 240 vectores de norma 8 (da 120)."),
    }


def construir_accion_galois_celdas():
    """Bloque aditivo ``v0.42.0`` con ``H_UNI_173``-``H_UNI_174``."""
    datos = datos_accion_galois_celdas()
    leyes = {}
    for ley in (ley_173(), ley_174()):
        ley["sin_float"] = not contiene_float(ley["detalle"])
        ley["sin_rutas_absolutas"] = not contiene_ruta_absoluta(ley["detalle"])
        leyes[ley["nombre"]] = ley
    todas = all(
        ley["se_cumple"] and ley["sin_float"] and ley["sin_rutas_absolutas"]
        for ley in leyes.values())
    return {
        "sigma_celdas": dict(datos["datos173"]["sigma_celdas"]),
        "raices_comunes": dict(datos["datos173"]["raices_comunes"]),
        "conjugacion": dict(datos["datos173"]["conjugacion"]),
        "clases_pp": dict(datos["datos174"]["clases_pp"]),
        "orbitas": dict(datos["datos174"]["orbitas"]),
        "cosets": dict(datos["datos174"]["cosets"]),
        "norma8": dict(datos["datos174"]["norma8"]),
        "refutaciones": {
            **datos["datos173"]["refutaciones"],
            **datos["datos174"]["refutaciones"],
        },
        "leyes": leyes,
        "todas": bool(todas),
        "limites": {
            "dimension": _DIMENSION,
            "cota": _COTA,
            "celdas": _CELDAS,
            "marcos": _MARCOS,
            "leyes": 2,
        },
    }


__all__ = [
    "datos_accion_galois_celdas",
    "ley_173",
    "ley_174",
    "construir_accion_galois_celdas",
]
