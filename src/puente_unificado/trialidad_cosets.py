"""Trialidad de cosets y filtración ``2P+2P ⊂ P+2P ⊂ P+P`` (v0.43.0).

Bloque estrictamente aditivo sobre ``accion_galois_celdas`` (v0.42.0).
Aritmética exacta; cero ``float``.

``H_UNI_175`` (acción de ``phi`` sobre ``L/(P+P)``).  El retículo ``P+P`` es
``phi``-estable y ``phi(L)=L``, luego ``phi`` actúa sobre los cuatro cosets de
``L/(P+P) = F2^2``.  Fija el coset trivial ``P+P`` (el marco ``0``, ``48``
raíces) y permuta los tres cosets no triviales (``64`` raíces cada uno) en un
único ``3``-ciclo.  Para las cinco celdas de capa ``4`` (``0,5,6,7,8``) se
cumple ``phi(C)=C^perp``; en las cuatro no alineadas (``5,6,7,8``) cada coset
no trivial aporta ``8`` raíces y

    phi(C_m & c_j) = C_m^perp & phi(c_j)      (8 = 8),

mientras que la celda alineada ``0`` (``2T``) vive entera en el coset trivial.
Las cinco celdas de capa ``8`` (``1,2,3,4,9``) **no** cumplen la identidad:
``phi(C)` consta de ``24`` vectores de norma ``8`` y ninguno es raíz
(``0`` imágenes en ``L``), de modo que el enunciado con ``m in {1..4}`` es
falso.

La coincidencia de ``H_UNI_173`` queda caracterizada: para ``x in 2I``,
``(I-phi)(x) = sigma(phi(x))`` si y solo si ``sigma(x)=x``, y los puntos fijos
de ``sigma`` en ``2I`` son exactamente ``2T`` (``b=0``, ``24`` raíces); las
``96`` raíces con ``b != 0`` son las ``96`` discrepancias.  La intersección de
los dos conjuntos de ``120`` vectores es exactamente la imagen de ``2T``.

``H_UNI_176`` (filtración y acción de ``sigma``).  Las intersecciones exactas
con el sistema de raíces son::

    E8 & (P+2P) = 2T        (24, celda 0)
    E8 & (2P+P) = phi(2T)   (24, celda 9)
    E8 & (2P+2P) = vacio    (0)
    E8 & (P+P)  = marco 0   (48, celdas 0 y 9)

``sigma`` fija el coset trivial (sus ``48`` raíces vuelven a ``L``) y manda
**fuera de ``L``** las ``192`` raíces de los tres cosets no triviales (``0``
imágenes en ``L``).  Como ``sigma(L) != L``, ``sigma`` **no** actúa sobre
``L/(P+P)``: induce una biyección entre ``L/(P+P)`` y ``sigma L/(P+P)`` que
fija el coset trivial y empareja los tres cosets no triviales con tres cosets
no triviales de ``sigma L``.  Se refuta que ``sigma`` permute los tres cosets
como una involución sobre ``F2^2``.
"""

import copy

from .accion_galois_celdas import _bloques, _nrm
from .conexion_coordenada import _phi
from .exacto import contiene_float, contiene_ruta_absoluta
from .modulo_2t_cosets import (
    _base_plus,
    _clave_coset,
    _coords_enteras,
    _grupo,
    _prod,
)
from .polarizacion_galois import _red, _sigma, _subespacios

_DIMENSION = 8
_COTA = 20
_CELDAS = 10
_MARCOS = 5
_MEMO = {}


def _clave(u, inter):
    return _clave_coset(u, inter)


def _datos():
    if "datos" in _MEMO:
        return copy.deepcopy(_MEMO["datos"])
    red = _red()
    raices = red["raices"]
    clase = red["clasificador"]["clase"]
    cero = red["clasificador"]["cero"]
    sub = _subespacios()
    inter = sub["interseccion"]
    base = _base_plus(sub["s"])
    grupo = _grupo()
    unit_set = grupo["unit_set"]
    bloques = _bloques()

    claves = {}
    for u in raices:
        claves.setdefault(_clave(u, inter), []).append(u)
    trivial = _clave((0,) * _DIMENSION, inter)
    orden = sorted(claves, key=lambda k: (k != trivial, k))
    indice = {k: i for i, k in enumerate(orden)}

    phi_de = {}
    for k in orden:
        imagenes = {_clave(_phi(u), inter) for u in claves[k]}
        phi_de[k] = imagenes
    phi_map = {indice[k]: indice[next(iter(v))] for k, v in phi_de.items()}

    # ciclo de phi sobre los tres cosets no triviales
    no_triviales = [k for k in orden if k != trivial]
    ciclo = []
    actual = no_triviales[0]
    for _ in range(3):
        ciclo.append(indice[actual])
        actual = next(iter(phi_de[actual]))
    ciclo_ok = (len(set(ciclo)) == 3 and actual == no_triviales[0]
                and all(len(phi_de[k]) == 1 for k in no_triviales))

    # phi sobre las celdas
    ort = [[all(_prod(x, y) == 0 for x in bloques[i] for y in bloques[j])
            for j in range(_CELDAS)] for i in range(_CELDAS)]
    mate = [next(j for j in range(_CELDAS) if j != i and ort[i][j])
            for i in range(_CELDAS)]

    capa4 = [i for i, b in enumerate(bloques) if _nrm(_sigma(b[0])) == 4]
    capa8 = [i for i, b in enumerate(bloques) if _nrm(_sigma(b[0])) == 8]
    alineada = [i for i in capa4 if all(_clave(u, inter) == trivial
                                         for u in bloques[i])]
    no_alineadas = [i for i in capa4 if i not in alineada]

    celdas4 = []
    for i in capa4:
        imagen = {_phi(u) for u in bloques[i]}
        entrada = {
            "indice": i,
            "mate": mate[i],
            "phi_es_mate": bool(imagen == set(bloques[mate[i]])),
            "coset_trivial": bool(all(_clave(u, inter) == trivial
                                      for u in bloques[i])),
            "reparto": [],
            "identidad_8": True,
        }
        if i in no_alineadas:
            for k in no_triviales:
                origen = [u for u in bloques[i] if _clave(u, inter) == k]
                destino = [u for u in bloques[mate[i]]
                           if _clave(u, inter) == next(iter(phi_de[k]))]
                igual = {_phi(u) for u in origen} == set(destino)
                entrada["reparto"].append({
                    "origen": len(origen),
                    "destino": len(destino),
                    "iguales": bool(igual),
                })
                entrada["identidad_8"] = (entrada["identidad_8"] and igual
                                          and len(origen) == 8
                                          and len(destino) == 8)
        celdas4.append(entrada)

    celdas8 = []
    raices_set = set(raices)
    for i in capa8:
        imagen = {_phi(u) for u in bloques[i]}
        celdas8.append({
            "indice": i,
            "mate": mate[i],
            "imagenes_en_L": sum(1 for u in imagen
                                 if clase(u) == cero),
            "raices_en_imagen": sum(1 for u in imagen
                                    if u in raices_set),
            "normas": sorted({_nrm(u) for u in imagen}),
            "phi_es_mate": bool(imagen == set(bloques[mate[i]])),
        })

    # coincidencia (I-phi)(2I) = sigma(phi(2I)) exactamente en 2T
    coinciden = []
    discrepan = []
    for u in unit_set:
        a, b = u[0::2], u[1::2]
        salida = []
        for x, y in zip(a, b):
            salida.extend((x - y, -x))
        if tuple(salida) == _sigma(_phi(u)):
            coinciden.append(u)
        else:
            discrepan.append(u)
    T2 = {u for u in raices if tuple(u[1::2]) == (0, 0, 0, 0)}
    imagen_T2 = set()
    for u in T2:
        a, b = u[0::2], u[1::2]
        salida = []
        for x, y in zip(a, b):
            salida.extend((x - y, -x))
        imagen_T2.add(tuple(salida))
    interseccion = set()
    for u in unit_set:
        a, b = u[0::2], u[1::2]
        salida = []
        for x, y in zip(a, b):
            salida.extend((x - y, -x))
        interseccion.add(tuple(salida))
    interseccion &= {_sigma(_phi(u)) for u in unit_set}
    conjugacion = {
        "coinciden": len(coinciden),
        "discrepan": len(discrepan),
        "coinciden_son_2T": bool(all(tuple(u[1::2]) == (0, 0, 0, 0)
                                     for u in coinciden)),
        "coinciden_fijos_sigma": bool(all(_sigma(u) == u
                                          for u in coinciden)),
        "discrepan_fijos_sigma": sum(1 for u in discrepan
                                     if _sigma(u) == u),
        "interseccion_es_imagen_2T": bool(interseccion == imagen_T2),
    }

    # filtracion P+2P, 2P+P, 2P+2P
    def coords(v):
        return _coords_enteras(v, base)

    def en_p(v):
        return coords(v) is not None

    def en_2p(v):
        c = coords(v)
        return c is not None and all(x % 2 == 0 for x in c)

    def conjunto(pred):
        return [u for u in raices
                if pred(tuple(u[0::2]), tuple(u[1::2]))]

    filtros = {
        "P_2P": lambda a, b: en_p(a) and en_2p(b),
        "2P_P": lambda a, b: en_2p(a) and en_p(b),
        "2P_2P": lambda a, b: en_2p(a) and en_2p(b),
        "P_P": lambda a, b: en_p(a) and en_p(b),
    }
    filtracion = {}
    for nombre, pred in filtros.items():
        S = conjunto(pred)
        filtracion[nombre] = {
            "raices": len(S),
            "celdas": [i for i, b in enumerate(bloques)
                       if all(pred(tuple(u[0::2]), tuple(u[1::2]))
                              for u in b)],
            "es_2T": bool(set(S) == T2),
            "es_phi2T": bool(set(S) == {u for u in raices
                                        if tuple(u[0::2]) == (0, 0, 0, 0)}),
        }

    # sigma sobre los cosets
    sigma_cosets = {
        "trivial_tamano": len(claves[trivial]),
        "trivial_imagenes_en_L": sum(1 for u in claves[trivial]
                                     if clase(_sigma(u)) == cero),
        "trivial_imagen": indice[next(iter({_clave(_sigma(u), inter)
                                            for u in claves[trivial]}))],
        "no_triviales": [],
        "imagenes_fuera_de_L": True,
    }
    imagenes = []
    for k in no_triviales:
        imgs = {_clave(_sigma(u), inter) for u in claves[k]}
        img = next(iter(imgs))
        imagenes.append(img)
        sigma_cosets["no_triviales"].append({
            "coset": indice[k],
            "tamano": len(claves[k]),
            "imagenes_en_L": sum(1 for u in claves[k]
                                 if clase(_sigma(u)) == cero),
            "imagen": img,
            "imagen_es_coset_L": img in indice,
        })
        sigma_cosets["imagenes_fuera_de_L"] = (
            sigma_cosets["imagenes_fuera_de_L"] and img not in indice)
    sigma_cosets["imagenes_distintas"] = len(set(imagenes)) == 3
    sigma_cosets["induce_biyeccion"] = bool(
        sigma_cosets["trivial_imagen"] == indice[trivial]
        and len(imagenes) == 3 and len(set(imagenes)) == 3
        and all(r["imagenes_en_L"] == 0
                for r in sigma_cosets["no_triviales"]))
    sigma_cosets["actua_sobre_cociente_L"] = bool(
        all(r["imagen_es_coset_L"] for r in sigma_cosets["no_triviales"]))

    datos = {
        "cosets": {
            "total": len(orden),
            "tamanos": [len(claves[k]) for k in orden],
            "trivial": indice[trivial],
            "trivial_es_marco0": bool(
                all(_clave(u, inter) == trivial
                    for i in (0, 9) for u in bloques[i])),
            "phi_fija_trivial": bool(phi_de[trivial] == {trivial}),
            "phi_ciclo": ciclo,
            "phi_3_ciclo": bool(ciclo_ok),
            "phi_map": [phi_map[i] for i in range(len(orden))],
        },
        "phi_celdas_capa4": {
            "celdas": capa4,
            "alineada": alineada,
            "no_alineadas": no_alineadas,
            "por_celda": celdas4,
            "todas_phi_mate": all(c["phi_es_mate"] for c in celdas4),
            "identidad_8_ok": all(c["identidad_8"] for c in celdas4
                                  if c["indice"] in no_alineadas),
        },
        "phi_celdas_capa8": {
            "celdas": capa8,
            "por_celda": celdas8,
            "imagenes_en_L": sum(c["imagenes_en_L"] for c in celdas8),
            "raices_en_imagen": sum(c["raices_en_imagen"]
                                    for c in celdas8),
            "todas_norma8": all(c["normas"] == [8] for c in celdas8),
        },
        "conjugacion": conjugacion,
        "filtracion": filtracion,
        "sigma_cosets": sigma_cosets,
        "refutaciones": {
            "phi_identidad_en_capa8": False,
            "phi_capa8_raices_en_imagen": sum(c["raices_en_imagen"]
                                              for c in celdas8),
            "sigma_permuta_3_cosets": False,
            "sigma_involucion_sobre_F2_2": False,
            "sigma_no_triviales_imagenes_en_L": sum(
                r["imagenes_en_L"] for r in sigma_cosets["no_triviales"]),
            "sigma_cosets": len(sigma_cosets["no_triviales"]),
        },
    }
    _MEMO["datos"] = datos
    return copy.deepcopy(datos)


def _ley_175(d):
    c = d["cosets"]
    p4 = d["phi_celdas_capa4"]
    p8 = d["phi_celdas_capa8"]
    cj = d["conjugacion"]
    ok = (
        c["total"] == 4
        and c["tamanos"] == [48, 64, 64, 64]
        and c["trivial"] == 0
        and c["trivial_es_marco0"] is True
        and c["phi_fija_trivial"] is True
        and c["phi_3_ciclo"] is True
        and len(c["phi_ciclo"]) == 3 and len(set(c["phi_ciclo"])) == 3
        and p4["celdas"] == [0, 5, 6, 7, 8]
        and p4["no_alineadas"] == [5, 6, 7, 8]
        and p4["todas_phi_mate"] is True
        and p4["identidad_8_ok"] is True
        and all(all(r["origen"] == 8 and r["destino"] == 8
                    and r["iguales"] for r in cel["reparto"])
                for cel in p4["por_celda"] if cel["indice"] in (5, 6, 7, 8))
        and p8["celdas"] == [1, 2, 3, 4, 9]
        and p8["raices_en_imagen"] == 0
        and p8["todas_norma8"] is True
        and cj["coinciden"] == 24
        and cj["discrepan"] == 96
        and cj["coinciden_son_2T"] is True
        and cj["coinciden_fijos_sigma"] is True
        and cj["discrepan_fijos_sigma"] == 0
        and cj["interseccion_es_imagen_2T"] is True
    )
    return {
        "nombre": "H_UNI_175",
        "identificacion": (
            "phi fija P+P y hace un 3-ciclo sobre los 3 cosets no triviales; "
            "phi(C)=C^perp y 8=8 solo en capa 4; en capa 8 phi(C) no son "
            "raíces; (I-phi)(2I)=sigma(phi 2I) exactamente en 2T"),
        "detalle": {
            "cosets": dict(c),
            "phi_celdas_capa4": dict(p4),
            "phi_celdas_capa8": dict(p8),
            "conjugacion": dict(cj),
        },
        "se_cumple": bool(ok),
        "enunciado": (
            "P+P es phi-estable y phi(L)=L, así que phi actúa sobre "
            "L/(P+P)=F2^2: fija el coset trivial (marco 0, 48 raíces) y "
            "permuta los 3 cosets no triviales (64 raíces cada uno) en un "
            "3-ciclo. En las 5 celdas de capa 4 phi(C)=C^perp; en las 4 no "
            "alineadas cada coset no trivial aporta 8 raíces y "
            "phi(C_m&c_j)=C_m^perp&phi(c_j) (8=8). En las 5 celdas de capa 8 "
            "phi(C) son 24 vectores de norma 8 y ninguno es raíz, de modo que "
            "la identidad no se cumple allí. Para x en 2I, "
            "(I-phi)(x)=sigma(phi(x)) si y solo si sigma(x)=x, es decir b=0: "
            "las 24 raíces de 2T; las 96 con b!=0 son las discrepancias y la "
            "intersección es exactamente la imagen de 2T."),
    }


def _ley_176(d):
    f = d["filtracion"]
    s = d["sigma_cosets"]
    r = d["refutaciones"]
    ok = (
        f["P_2P"]["raices"] == 24
        and f["P_2P"]["celdas"] == [0]
        and f["P_2P"]["es_2T"] is True
        and f["2P_P"]["raices"] == 24
        and f["2P_P"]["celdas"] == [9]
        and f["2P_P"]["es_phi2T"] is True
        and f["2P_2P"]["raices"] == 0
        and f["2P_2P"]["celdas"] == []
        and f["P_P"]["raices"] == 48
        and f["P_P"]["celdas"] == [0, 9]
        and s["trivial_tamano"] == 48
        and s["trivial_imagenes_en_L"] == 48
        and s["trivial_imagen"] == 0
        and len(s["no_triviales"]) == 3
        and all(x["tamano"] == 64 and x["imagenes_en_L"] == 0
                for x in s["no_triviales"])
        and s["imagenes_distintas"] is True
        and s["imagenes_fuera_de_L"] is True
        and s["induce_biyeccion"] is True
        and s["actua_sobre_cociente_L"] is False
        and r["phi_identidad_en_capa8"] is False
        and r["phi_capa8_raices_en_imagen"] == 0
        and r["sigma_permuta_3_cosets"] is False
        and r["sigma_involucion_sobre_F2_2"] is False
        and r["sigma_no_triviales_imagenes_en_L"] == 0
        and r["sigma_cosets"] == 3
    )
    return {
        "nombre": "H_UNI_176",
        "identificacion": (
            "E8&(P+2P)=2T, E8&(2P+P)=phi2T, E8&(2P+2P)=vacio; sigma fija el "
            "coset trivial y lleva los 3 no triviales fuera de L (biyección "
            "L/(P+P)->sigmaL/(P+P), no involución sobre F2^2)"),
        "detalle": {
            "filtracion": dict(f),
            "sigma_cosets": dict(s),
            "refutaciones": dict(r),
        },
        "se_cumple": bool(ok),
        "enunciado": (
            "Las intersecciones exactas con las raíces son E8&(P+2P)=2T (24, "
            "celda 0), E8&(2P+P)=phi(2T) (24, celda 9), E8&(2P+2P)=vacío y "
            "E8&(P+P)=marco 0 (48, celdas 0 y 9). sigma fija el coset trivial "
            "(48 raíces que vuelven a L) y manda fuera de L las 192 raíces de "
            "los 3 cosets no triviales (0 imágenes en L); induce una biyección "
            "entre L/(P+P) y sigmaL/(P+P) que fija el trivial y empareja los "
            "3 no triviales con 3 cosets no triviales de sigmaL. No actúa "
            "sobre L/(P+P), luego no es una involución sobre F2^2."),
    }


def construir_trialidad_cosets():
    """Bloque aditivo ``v0.43.0`` con ``H_UNI_175``-``H_UNI_176``."""
    d = _datos()
    leyes = {}
    for ley in (_ley_175(d), _ley_176(d)):
        ley["sin_float"] = not contiene_float(ley["detalle"])
        ley["sin_rutas_absolutas"] = not contiene_ruta_absoluta(ley["detalle"])
        leyes[ley["nombre"]] = ley
    todas = all(ley["se_cumple"] and ley["sin_float"]
                and ley["sin_rutas_absolutas"] for ley in leyes.values())
    return {
        "cosets": dict(d["cosets"]),
        "phi_celdas_capa4": dict(d["phi_celdas_capa4"]),
        "phi_celdas_capa8": dict(d["phi_celdas_capa8"]),
        "conjugacion": dict(d["conjugacion"]),
        "filtracion": dict(d["filtracion"]),
        "sigma_cosets": dict(d["sigma_cosets"]),
        "refutaciones": dict(d["refutaciones"]),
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
    "construir_trialidad_cosets",
]
